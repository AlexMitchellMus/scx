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
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, asin, cos};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces};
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
