// Written for solidcorex. Apache-2.0.
//! The pin's crossing-loop scenario added at pin 303f928276 (its
//! `offset_executive::crossing_loops`, #26597), against its closed form.
//!
//! - #26597 (solidcraft #25317): a chamfered through-hole near a block's corner, its chamfer
//!   moved out past both side walls (two lenses on the one chamfer cone) and past the corner
//!   edge (one lens over both walls); a move leaving a pinch narrower than the resolution is
//!   refused as walls that touch.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn up(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &up(o),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    scx_make::cylinder(
        &up(o),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The 32-point Gauss-Legendre rule on `[a, b]` of `f`, by Newton on the Legendre roots,
/// composed over `n` equal pieces.
fn gauss(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    const N: usize = 32;
    let mut nodes = [(0.0, 0.0); N / 2];
    for (i, node) in nodes.iter_mut().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let mut x = cos(PI * (i as f64 + 0.75) / (N as f64 + 0.5));
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=N {
                #[allow(clippy::cast_precision_loss)]
                let k = k as f64;
                let p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                p0 = p1;
                p1 = p2;
            }
            #[allow(clippy::cast_precision_loss)]
            let m = N as f64;
            dp = m * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        *node = (x, 2.0 / ((1.0 - x * x) * dp * dp));
    }
    #[allow(clippy::cast_precision_loss)]
    let h = (b - a) / n as f64;
    let mut sum = 0.0;
    for j in 0..n {
        #[allow(clippy::cast_precision_loss)]
        let mid = a + h * (j as f64 + 0.5);
        for &(x, w) in &nodes {
            sum += w * (f(mid + 0.5 * h * x) + f(mid - 0.5 * h * x));
        }
    }
    sum * 0.5 * h
}

/// The block `[-15, 15]^2 x [0, 10]` less a through hole of radius 3 about `(10, 10)`, its top
/// rim chamfered 1 (a 45 degree cone from radius 3 at z = 9 to radius 4 at the top), and the
/// chamfer's face.
fn chamfered_hole_near_corner() -> (Brep, FaceId) {
    let b = op(
        &block([-15.0, -15.0, 0.0], [30.0, 30.0, 10.0]),
        &cylinder([10.0, 10.0, -1.0], 3.0, 12.0),
        BooleanOp::Subtract,
    );
    let rim = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [interval.min(), interval.mid()]
                .iter()
                .map(|&t| curve.point(t))
                .all(|p| {
                    (p.z - 10.0).abs() < 1e-9
                        && (((p.x - 10.0) * (p.x - 10.0) + (p.y - 10.0) * (p.y - 10.0)).sqrt()
                            - 3.0)
                            .abs()
                            < 1e-9
                }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    let chamfer = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id();
    (b, chamfer)
}

/// #26597's volume: the block less the hole and its chamfer moved `d` (radius `R = 4 - d
/// sqrt 2` at the top), the cone's part past the hole's cylinder at each radius `r` the area
/// of the disc of radius `r` about the hole's axis within the block (`x, y <= 5` from the
/// axis), so `9000 - 90 pi - integral_3^R (area(r) - 9 pi) dr`.
fn chamfered_hole_volume(d: f64) -> f64 {
    let a = 5.0_f64;
    let big = 4.0 - d * 2.0_f64.sqrt();
    let area = |r: f64| -> f64 {
        let full = PI * r * r;
        if r <= a {
            return full;
        }
        let seg = r * r * acos(a / r) - a * (r * r - a * a).sqrt();
        if r <= a * 2.0_f64.sqrt() {
            return full - 2.0 * seg;
        }
        let b = (r * r - a * a).sqrt();
        let anti = |x: f64| 0.5 * x * (r * r - x * x).sqrt() + 0.5 * r * r * asin(x / r) - a * x;
        full - 2.0 * seg + anti(b) - anti(a)
    };
    let mut ends = vec![3.0];
    for k in [a, a * 2.0_f64.sqrt()] {
        if k > 3.0 && k < big {
            ends.push(k);
        }
    }
    ends.push(big);
    // The segment's area has a (r - a)^{3/2} start at each break: the pieces are split there,
    // and the substitution r = lo + (hi - lo) s^2 smooths it.
    let removed: f64 = ends
        .windows(2)
        .map(|w| {
            let (lo, hi) = (w[0], w[1]);
            gauss(0.0, 1.0, 16, |s| {
                (area(lo + (hi - lo) * s * s) - 9.0 * PI) * 2.0 * s * (hi - lo)
            })
        })
        .sum();
    9000.0 - 90.0 * PI - removed
}

/// #26597 (solidcraft #25317): the chamfer moved 1.6 and 2.0 out crosses each side wall in a
/// lens of its own (two lenses cutting one cone), and 2.5 out crosses the corner edge (one
/// lens over both walls). Each builds a solid at the closed form. Moved 0.7071 out, the
/// chamfer's rim (radius 4.99999) passes 9.6e-6 from each wall: the pin refuses that pinch,
/// narrower than its tolerance, as walls that touch.
#[test]
// The pin's distance as written, not 1/sqrt 2: the rim stops 9.6e-6 short of the walls.
#[allow(clippy::approx_constant)]
fn a_chamfered_hole_near_a_corner_moved_past_its_walls_and_corner() {
    let mut failures = Vec::new();
    for d in [-1.6, -2.0, -2.5] {
        let (b, chamfer) = chamfered_hole_near_corner();
        match with_cx(|cx| offset_faces(&b, &[(chamfer, mm(d))], Join::Extend, cx)) {
            Ok(done) => {
                let (got, want) = (vol(&done.body), chamfered_hole_volume(d));
                if (got - want).abs() > 1e-8 * want {
                    failures.push(format!("d {d}: volume {got} vs {want}"));
                }
                let c = class(&done.body);
                if c != Class::Solid {
                    failures.push(format!("d {d}: {c:?}"));
                }
            }
            Err(e) => failures.push(format!("d {d}: {e:?}")),
        }
    }
    let (b, chamfer) = chamfered_hole_near_corner();
    match with_cx(|cx| offset_faces(&b, &[(chamfer, mm(-0.7071))], Join::Extend, cx)) {
        Err(OffsetError::WallsTouch { .. }) => {}
        other => failures.push(format!("-0.7071: {:?}", other.map(|d| vol(&d.body)))),
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// [`chamfered_hole_near_corner`] with the hole a prism on two half circles (the pin's
/// `use_extrude` variant: `Loop2::circle` extruded, its wall two half cylinders meeting at
/// `(13, 10)` and `(7, 10)`), each half's top rim chamfered 1: two cone faces.
fn chamfered_half_holes_near_corner() -> (Brep, [FaceId; 2]) {
    use scx_planar::{Region, Segment, Sense};
    let doc = Document::default();
    let p = |x: f64, y: f64| scx_num::vector2d::Point2::new(x, y);
    let c = p(10.0, 10.0);
    let segs = vec![
        Segment::arc(c, p(13.0, 10.0), p(7.0, 10.0), Sense::Forward),
        Segment::arc(c, p(7.0, 10.0), p(13.0, 10.0), Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let tool = scx_make::extrude(
        &region,
        &up([0.0, 0.0, -1.0]),
        scx_make::Span::new(mm(0.0), mm(12.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = op(
        &block([-15.0, -15.0, 0.0], [30.0, 30.0, 10.0]),
        &tool,
        BooleanOp::Subtract,
    );
    let rims: Vec<EdgeId> = [[10.0, 13.0, 10.0], [10.0, 7.0, 10.0]]
        .iter()
        .map(|&q| edge_at(&b, q))
        .collect();
    let ask = BlendAsk {
        edges: rims,
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    let cone_at = |y: f64| {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Cone(_)))
            .find(|f| {
                f.uses().any(|u| match u.edge().shape() {
                    EdgeShape::Curve { curve, interval } => {
                        let q = curve.point(interval.mid());
                        (q.y - 10.0) * (y - 10.0) > 1.0
                    }
                    EdgeShape::Collapsed => false,
                })
            })
            .unwrap()
            .id()
    };
    let cones = [cone_at(13.5), cone_at(6.5)];
    (b, cones)
}

/// #26597's two-half variant (the pin's `use_extrude`): the chamfer, two cone faces meeting at
/// `(13, 10)`, moved 1.6 and 2.0 out crosses each side wall in a lens of its own, the one
/// past `x = 15` over both cones; 2.5 out crosses the corner edge in one lens whose two
/// stretches each run along two walls (both side walls, both cones). The pin builds each at
/// the closed form (its test `offset_chamfered_hole_near_corner_past_adjacent_walls_and_corner`);
/// moved 0.7071 out, the pinch narrower than the resolution is walls that touch, as the pin
/// refuses it.
#[test]
// The pin's distance as written, not 1/sqrt 2: the rim stops 9.6e-6 short of the walls.
#[allow(clippy::approx_constant)]
fn chamfered_half_holes_near_a_corner_moved_past_their_walls_and_corner() {
    let mut failures = Vec::new();
    for d in [-1.6, -2.0, -2.5] {
        let (b, cones) = chamfered_half_holes_near_corner();
        let asks: Vec<_> = cones.iter().map(|&f| (f, mm(d))).collect();
        match with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)) {
            Ok(done) => {
                let (got, want) = (vol(&done.body), chamfered_hole_volume(d));
                if (got - want).abs() > 1e-8 * want {
                    failures.push(format!("d {d}: volume {got} vs {want}"));
                }
                let c = class(&done.body);
                if c != Class::Solid {
                    failures.push(format!("d {d}: {c:?}"));
                }
            }
            Err(e) => failures.push(format!("d {d}: {e:?}")),
        }
    }
    let (b, cones) = chamfered_half_holes_near_corner();
    let asks: Vec<_> = cones.iter().map(|&f| (f, mm(-0.7071))).collect();
    match with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)) {
        Err(OffsetError::WallsTouch { .. }) => {}
        other => failures.push(format!("-0.7071: {:?}", other.map(|d| vol(&d.body)))),
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// The area of the disc of radius `r` where `y > c` and `|x| < a`.
fn strip(r: f64, c: f64, a: f64) -> f64 {
    if c >= r {
        return 0.0;
    }
    let x = a.min((r * r - c * c).sqrt());
    let half = |x: f64| 0.5 * (x * (r * r - x * x).max(0.0).sqrt() + r * r * asin(x / r));
    2.0 * (half(x) - c * x)
}

/// #26798 (solidcraft #26773, stress corpus S7832): a cylinder of radius 1.5 and height 4, its
/// top rim rounded 0.3, less the notch `|x| <= 0.18, 1.32 <= y <= 1.68, z >= 2.5` through the
/// round, shelled 0.15 inward open at the top. The notch's inner wall inset (y = 1.17) runs on
/// past the round's inset into the step up to the opening (radius 1.2 from z = 3.85). The pin's
/// closed form by z slices (its test `a_notch_through_a_round_under_the_open_top_shells_to_its_
/// closed_form`): 6.3517218615 with the thickened wall carried up to the open top, or
/// 6.3501179435 with it ended at z = 3.85 (the pin's answer). The shell is held to the first,
/// the extended offset's: the cavity is the rounded cup's inset less the notch grown by the
/// wall (`scx_offset::features`, a notch across the round and the side).
#[test]
fn a_notch_through_a_round_under_the_open_top_shells_to_its_closed_form() {
    let corner =
        2.0 * PI * (0.3 * (1.5 * 1.5 - 1.2 * 1.2) / 2.0 - 0.027 / 3.0 - 1.2 * PI * 0.09 / 4.0);
    let round_z = |r: f64| 3.7 + (0.09 - (r - 1.2) * (r - 1.2)).sqrt();
    let r_out = |z: f64| 1.2 + (0.09 - (z - 3.7) * (z - 3.7)).max(0.0).sqrt();
    // The slices' areas have square-root starts at the pieces' ends: z = lo + (hi - lo) s^2,
    // and from the top, z = hi - (hi - lo) s^2, on each half.
    let integral = |lo: f64, hi: f64, f: &dyn Fn(f64) -> f64| {
        let m = 0.5 * (lo + hi);
        gauss(0.0, 1.0, 16, |s| {
            f(lo + (m - lo) * s * s) * 2.0 * s * (m - lo)
        }) + gauss(0.0, 1.0, 16, |s| {
            f(hi - (hi - m) * s * s) * 2.0 * s * (hi - m)
        })
    };
    let side = round_z((0.18_f64 * 0.18 + 1.32 * 1.32).sqrt());
    let notch = 1.2 * strip(1.5, 1.32, 0.18)
        + integral(3.7, side, &|z| strip(r_out(z), 1.32, 0.18))
        + integral(side, round_z(1.32), &|z| strip(r_out(z), 1.32, 0.18));
    let part = PI * 2.25 * 4.0 - corner - notch;
    let t: f64 = 0.15;
    let hollow = PI * 1.35 * 1.35 * 3.55
        + PI * (1.44 * t + 0.6 * PI * t * t + 2.0 * t * t * t / 3.0)
        + PI * 1.44 * t;
    let r_in = |z: f64| 1.2 + (t * t - (z - 3.7) * (z - 3.7)).max(0.0).sqrt();
    let lean = (0.33_f64 * 0.33 + 1.17 * 1.17).sqrt() - 1.2;
    let ring_side = 3.7 + (t * t - lean * lean).sqrt();
    let sliver = strip(1.2, 1.17, 0.33) * t;
    let back = 1.35 * strip(1.35, 1.17, 0.33)
        + integral(3.7, ring_side, &|z| strip(r_in(z), 1.17, 0.33))
        + integral(ring_side, 3.85, &|z| strip(r_in(z), 1.17, 0.33))
        + sliver;
    let hand = part - hollow + back;
    assert!((part - 28.011_759_006_7).abs() < 1e-8, "{part}");
    assert!((hand - 6.351_721_861_5).abs() < 1e-8, "{hand}");
    assert!((sliver - 0.001_603_918_0).abs() < 1e-9, "{sliver}");

    let b = cylinder([0.0; 3], 1.5, 4.0);
    let rim = edge_at(&b, [0.0, -1.5, 4.0]);
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Radius(mm(0.3)),
        section: Section::Circle,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    let b = op(
        &b,
        &block([-0.18, 1.32, 2.5], [0.36, 0.36, 1.5]),
        BooleanOp::Subtract,
    );
    let got = vol(&b);
    assert!((got - part).abs() < 1e-9 * part, "part {got} vs {part}");
    let top = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                s.frame().z().as_vec().z.abs() > 1.0 - 1e-12
                    && (s.frame().origin().z - 4.0).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    let done = with_cx(|cx| shell(&b, &[top], mm(-t), Join::Extend, cx)).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let got = vol(&done.body);
    // The pin builds `hand - sliver` (6.3501179371): its merge ends the notch wall's inset
    // at the round's, leaving the wall under the asked thickness beside the notch (docs/12
    // `shell-notch-wall-ends-at-step`). The extended offset carries it up to the open top.
    assert!(
        (got - hand).abs() < 1e-12 * hand,
        "{got} vs {hand} (the pin's {})",
        hand - sliver
    );
}

/// The edge whose midpoint is nearest `q`.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(((curve.point(interval.mid()) - q).length(), e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The block `[-15, 15]^2 x [0, 10]` less a through hole of radius `r` whose axis leans `0.3`
/// radians from `z` towards `x` through `(10, 0, 5)`, and the hole's face: the top and the
/// bottom meet the hole in whole ellipses.
fn leaning_hole(r: f64) -> (Brep, FaceId) {
    let (s, c) = (0.3_f64.sin(), 0.3_f64.cos());
    let axis = Frame::new(
        Point3::new(10.0 - 20.0 * s, 0.0, 5.0 - 20.0 * c),
        Vec3::new(s, 0.0, c),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let hole = scx_make::cylinder(
        &axis,
        mm(r),
        mm(40.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let b = op(
        &block([-15.0, -15.0, 0.0], [30.0, 30.0, 10.0]),
        &hole,
        BooleanOp::Subtract,
    );
    let face = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    (b, face)
}

/// [`leaning_hole`]'s volume with the hole of radius `r`: at height `z` the hole is the
/// ellipse of semi-axes `a = r / cos 0.3` (along `x`) and `r` about `x = 10 + (z - 5) tan 0.3`,
/// cut by the side `x = 15` where it reaches past it (the segment of the unit disc at
/// `h = (15 - x) / a`), so `9000 - integral_0^10 a r (pi - acos h + h sqrt(1 - h^2)) dz`.
fn leaning_hole_volume(r: f64) -> f64 {
    let (a, t) = (r / 0.3_f64.cos(), 0.3_f64.tan());
    let area = |z: f64| {
        let h = ((15.0 - (10.0 + (z - 5.0) * t)) / a).clamp(-1.0, 1.0);
        a * r * (PI - acos(h) + h * (1.0 - h * h).sqrt())
    };
    // The hole reaches the side from `z0` up, with a (z - z0)^{3/2} start: the pieces are
    // split there and the substitution z = z0 + (hi - z0) s^2 smooths it.
    let z0 = (5.0 + (5.0 - a) / t).clamp(0.0, 10.0);
    let below = gauss(0.0, z0, 4, area);
    let above = gauss(0.0, 1.0, 16, |s| {
        area(z0 + (10.0 - z0) * s * s) * 2.0 * s * (10.0 - z0)
    });
    9000.0 - below - above
}

/// A leaning hole near the block's side, widened until it breaks through the side at the top:
/// the top's hole loop, a whole ellipse, crosses its outer loop (the pin's
/// `cut_at_crossings_refusing_touch` finding a line and an ellipse crossing, which scx's
/// closed-form line and circle meets did not). The pin builds both depths, 8476.001183277564
/// and 8048.276617573947, the closed form's to 1e-9; widened by 4 the hole also reaches the
/// bottom's side and both refuse.
#[test]
fn a_leaning_hole_widened_through_the_side_cuts_the_tops_ellipse() {
    let mut failures = Vec::new();
    for (d, pin) in [(-1.0, 8476.001183277564), (-2.5, 8048.276617573947)] {
        let (b, hole) = leaning_hole(3.0);
        match with_cx(|cx| offset_faces(&b, &[(hole, mm(d))], Join::Extend, cx)) {
            Ok(done) => {
                let (got, want) = (vol(&done.body), leaning_hole_volume(3.0 - d));
                if (got - want).abs() > 1e-9 * want || (got - pin).abs() > 1e-9 * pin {
                    failures.push(format!("d {d}: volume {got} vs {want} (pin {pin})"));
                }
                let c = class(&done.body);
                if c != Class::Solid {
                    failures.push(format!("d {d}: {c:?}"));
                }
            }
            Err(e) => failures.push(format!("d {d}: {e:?}")),
        }
    }
    let (b, hole) = leaning_hole(3.0);
    match with_cx(|cx| offset_faces(&b, &[(hole, mm(-4.0))], Join::Extend, cx)) {
        Err(OffsetError::Unsupported(_)) => {}
        other => failures.push(format!("-4: {:?}", other.map(|d| vol(&d.body)))),
    }
    assert!(failures.is_empty(), "{failures:#?}");
}
