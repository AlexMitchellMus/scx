// Written for solidcorex. Apache-2.0.
//! The pin's solidcraft#20980 case (`a_capped_tube_s_foot_rounds_across_a_crease_beside_its_cap_s_seam_edge`,
//! the pin's #25421): a block whose front y = 0 meets its slope z = 25 + y / 2 in a sharp
//! convex crease along x at z = 25, and a tube of radius 3 along x from 20 to 80 on the axis
//! (y, z) = (0.5, 25), capped by half spheres. The tube's foot on each face is rounded r 1.
//!
//! The pin read its part from a SolidCraft file whose far cap is two faces of one sphere, split
//! along its seam meridian from the slope's rim to the pole at (80, 0.5, 28). The split cuts
//! a piece 0.56 long off the slope's rim beside the crease. The pin joins the two faces across
//! the split (`sphere_seam_split`, `edges_arc_off_axis`) before it blends. scx's union leaves
//! each cap one face, so the split is made here by splitting the far cap on the plane
//! y = 0.5. scx blends across the split as it is: the rail is handed across the split edge
//! (`handoff`, row `BL9o`), and the pole's collapsed edge between the two faces is a point no
//! ball rolls over (`tangent_roll::decide`).
//!
//! Truth: the pin's closed forms, derived by parts (the axis lies d = 0.5 inside the front and
//! 1 / sqrt(20) inside the slope). Along the tube's 60, the section [`TubeFoot`] (by
//! quadrature). About each cap, the same section revolved about the face's normal through the
//! cap's centre (Pappus), from the tube's end up to where the round ends. A round alone ends on
//! the other face's plane at the crease, so it keeps the part of its revolved section on the
//! far side: the front's below the slope's plane, `cos(phi) >= h / 2s`, and the slope's at
//! y >= 0, `cos(phi) >= (h - 0.4 sqrt5) / 2s`. Front alone 6.754238, slope alone 8.450961.
//! Rounded together, the two concave rounds turn at the sharp convex crease (a Mitre): each
//! runs on past the crease, and the round's material is also the part where both run-ons
//! overlap, in the air beyond the crease ([`CapRound`]): 0.0350748 a cap, 15.275349 in all (the
//! pin states 15.275350; its test compares with the quadrature, within 2e-6).
//! scx refuses that (row `PF1887`, the mitre at the crease).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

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
        RelAccuracy::new(1e-9).unwrap(),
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

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The block and the capped tube, united; with `split`, the far cap split on the plane
/// y = 0.5 along its seam meridian from the slope's rim to its pole, as the pin's part is.
fn part(split: bool) -> Brep {
    let ps = [
        Point2::new(0.0, 0.0),
        Point2::new(20.0, 0.0),
        Point2::new(20.0, 35.0),
        Point2::new(0.0, 25.0),
    ];
    let segs = ps
        .iter()
        .zip(ps.iter().cycle().skip(1))
        .map(|(&p, &q)| Segment::line(p, q))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = Span {
        start: mm(0.0),
        end: mm(100.0),
    };
    let block = with_cx(|cx| scx_make::extrude(&region, &frame, span, cx))
        .unwrap()
        .body;
    let axis = Frame::new(Point3::new(20.0, 0.5, 25.0), Vec3::X, Vec3::Z).unwrap();
    let tube = with_cx(|cx| scx_make::cylinder(&axis, mm(3.0), mm(60.0), cx))
        .unwrap()
        .body;
    let cap = |x: f64, seam: Vec3| {
        let f = Frame::new(Point3::new(x, 0.5, 25.0), Vec3::Z, seam).unwrap();
        with_cx(|cx| scx_make::sphere(&f, mm(3.0), cx))
            .unwrap()
            .body
    };
    let whole = union(
        &union(&union(&block, &tube), &cap(20.0, -Vec3::X)),
        &cap(80.0, Vec3::X),
    );
    if !split {
        return whole;
    }
    let far = whole
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(s) if (s.frame().origin().x - 80.0).abs() < 1e-9))
        .unwrap()
        .id();
    let meridian = Surface::Plane(Plane::new(
        Frame::new(Point3::new(80.0, 0.5, 25.0), Vec3::Y, Vec3::X).unwrap(),
    ));
    let body = with_cx(|cx| split_faces(&whole, &[far], &[Tool::Surface(&meridian)], cx))
        .unwrap()
        .body;
    // the pin's split: an edge between two faces of the sphere from the slope's rim to the pole
    let spheres = |e: &scx_brep::Edge<'_>| {
        e.fins().count() == 2
            && e.fins().all(|f| {
                matches!(
                    body.face(f.face).map(scx_brep::Face::surface),
                    Some(Surface::Sphere(_))
                )
            })
    };
    let pole = Point3::new(80.0, 0.5, 28.0);
    assert!(body.edges().any(|e| {
        spheres(&e)
            && matches!(e.shape(), EdgeShape::Curve { .. })
            && [e.start().point(), e.end().point()]
                .iter()
                .any(|p| (*p - pole).length() < 1e-9)
    }));
    body
}

/// The face's normal, where it is a plane.
fn plane_normal(b: &Brep, f: FaceId) -> Option<Vec3> {
    match b.face(f)?.surface() {
        Surface::Plane(p) => Some(*p.frame().z()),
        _ => None,
    }
}

/// The tube's foot on the plane face of normal `n`: the edges between it and a curved face.
fn foot(b: &Brep, n: Vec3) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            fs.iter()
                .any(|&f| plane_normal(b, f).is_some_and(|m| m.dot(n).abs() > 1.0 - 1e-9))
                && fs.iter().any(|&f| plane_normal(b, f).is_none())
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// A concave round of radius `r` at the foot of a tube of radius `tube` whose axis lies
/// `depth` inside a plane face, in the section square to the face through the tube's axis.
/// Coordinates: `s` along the face away from the axis, `h` up from the face. The tube's circle
/// is centred at (0, -depth); the ball, `r` over the face and `tube + r` from that centre, at
/// (`sc`, r) with `sc^2 = (tube + r)^2 - (r + depth)^2`. The region at height h runs from the
/// tube, `s = sqrt(tube^2 - (h + depth)^2)`, out to the ball, `s = sc - sqrt(r^2 - (r - h)^2)`,
/// for h from 0 up to the ball's touch on the tube, `(r + depth) tube / (tube + r) - depth`.
#[derive(Clone, Copy)]
struct TubeFoot {
    tube: f64,
    depth: f64,
    r: f64,
}

impl TubeFoot {
    /// The integral of `weight(s, h)` over the region: the midpoint rule in `t = sqrt(h / top)`
    /// (which takes the ball's square-root foot at h = 0 out of the integrand) and in s, `n`
    /// steps each.
    fn integral(self, n: u32, weight: impl Fn(f64, f64) -> f64) -> f64 {
        let Self { tube, depth, r } = self;
        let sc = ((tube + r) * (tube + r) - (r + depth) * (r + depth)).sqrt();
        let top = (r + depth) * tube / (tube + r) - depth;
        let mut sum = 0.0;
        for i in 0..n {
            let t = (f64::from(i) + 0.5) / f64::from(n);
            let h = top * t * t;
            let dh = 2.0 * top * t / f64::from(n);
            let lo = (tube * tube - (h + depth) * (h + depth)).sqrt();
            let hi = sc - (r * r - (r - h) * (r - h)).max(0.0).sqrt();
            let ds = (hi - lo) / f64::from(n);
            for j in 0..n {
                let s = lo + (f64::from(j) + 0.5) * ds;
                sum += weight(s, h) * ds * dh;
            }
        }
        sum
    }

    /// Richardson's step on `n` and `2n` (the midpoint rule is second order).
    fn quad(self, n: u32, weight: impl Fn(f64, f64) -> f64) -> f64 {
        (4.0 * self.integral(2 * n, &weight) - self.integral(n, &weight)) / 3.0
    }
}

impl TubeFoot {
    /// Whether the point (s, h) lies in the section's region.
    fn holds(self, s: f64, h: f64) -> bool {
        let Self { tube, depth, r } = self;
        let sc = ((tube + r) * (tube + r) - (r + depth) * (r + depth)).sqrt();
        let top = (r + depth) * tube / (tube + r) - depth;
        if !(0.0..=top).contains(&h) {
            return false;
        }
        let lo = (tube * tube - (h + depth) * (h + depth)).sqrt();
        let hi = sc - (r * r - (r - h) * (r - h)).max(0.0).sqrt();
        (lo..=hi).contains(&s)
    }
}

/// A round on one face about the far cap: the face's [`TubeFoot`], the cap's centre `o`, and
/// the frame the meridians turn in: `along`, the face's direction square to the tube's axis
/// away from it (angle 0, where the cap meets the tube's straight part), `out`, the tube's
/// axis out of the cap, and `up`, the face's outward normal.
#[derive(Clone, Copy)]
struct CapRound {
    foot: TubeFoot,
    o: Vec3,
    along: Vec3,
    out: Vec3,
    up: Vec3,
}

impl CapRound {
    /// The point at (s, h) of the meridian at angle `phi` from `along` towards `out`.
    fn point(self, s: f64, h: f64, phi: f64) -> Vec3 {
        let (sin, cos) = fmath::sin_cos(phi);
        self.o + (self.along * cos + self.out * sin) * s + self.up * (h + self.foot.depth)
    }

    /// Whether `p` lies in the round run on about the cap from angle 0 to `phi_max`.
    fn holds(self, p: Vec3, phi_max: f64) -> bool {
        let d = p - self.o;
        let h = d.dot(self.up) - self.foot.depth;
        let (a, x) = (d.dot(self.along), d.dot(self.out));
        let phi = fmath::atan2(x, a);
        (0.0..=phi_max).contains(&phi) && self.foot.holds(fmath::hypot(a, x), h)
    }
}

/// Where the two run-ons overlap about one cap: along each meridian of the front's run-on (to
/// 110 degrees, past the overlap; 110/115 and 125/130 give the same to 1e-6), the angles in
/// the slope's run-on (to 115), sampled with each change of side found by bisection; over the
/// section, Richardson's step on n / 2 and n.
fn overlap(front: TubeFoot, slope: TubeFoot, n: u32) -> f64 {
    let s5 = 5.0_f64.sqrt();
    let o = Vec3::new(80.0, 0.5, 25.0);
    let out = Vec3::new(1.0, 0.0, 0.0);
    let front_round = CapRound {
        foot: front,
        o,
        along: Vec3::new(0.0, 0.0, -1.0),
        out,
        up: Vec3::new(0.0, -1.0, 0.0),
    };
    let slope_round = CapRound {
        foot: slope,
        o,
        along: Vec3::new(0.0, 2.0 / s5, 1.0 / s5),
        out,
        up: Vec3::new(0.0, -1.0 / s5, 2.0 / s5),
    };
    let (front_on, slope_on) = (110.0_f64.to_radians(), 115.0_f64.to_radians());
    let along = |s: f64, h: f64| {
        let inside = |phi: f64| slope_round.holds(front_round.point(s, h, phi), slope_on);
        let steps = 800;
        let at = |i: u32| front_on * f64::from(i) / f64::from(steps);
        let (mut length, mut from) = (0.0, inside(0.0).then_some(0.0));
        let mut was = inside(0.0);
        for i in 1..=steps {
            let now = inside(at(i));
            if now != was {
                let (mut a, mut z) = (at(i - 1), at(i));
                for _ in 0..50 {
                    let m = 0.5 * (a + z);
                    if inside(m) == was {
                        a = m;
                    } else {
                        z = m;
                    }
                }
                let cross = 0.5 * (a + z);
                match from.take() {
                    Some(f) => length += cross - f,
                    None => from = Some(cross),
                }
                was = now;
            }
        }
        if let Some(f) = from {
            length += front_on - f;
        }
        s * length
    };
    (4.0 * front.integral(n, along) - front.integral(n / 2, along)) / 3.0
}

/// What rounding each foot alone adds: 60 of the section and the two caps' revolved parts.
const FRONT: TubeFoot = TubeFoot {
    tube: 3.0,
    depth: 0.5,
    r: 1.0,
};

/// The slope's foot: the axis lies 1 / sqrt(20) inside the slope.
fn slope_foot() -> TubeFoot {
    TubeFoot {
        tube: 3.0,
        depth: 1.0 / 20.0_f64.sqrt(),
        r: 1.0,
    }
}

fn alone() -> (f64, f64) {
    let s5 = 5.0_f64.sqrt();
    let (front, slope) = (FRONT, slope_foot());
    let n = 300;
    let front_cap = front.quad(n, |s, h| s * fmath::acos((h / (2.0 * s)).min(1.0)));
    let slope_cap = slope.quad(n, |s, h| {
        s * fmath::acos(((h - 0.4 * s5) / (2.0 * s)).clamp(-1.0, 1.0))
    });
    (
        60.0 * front.quad(n, |_, _| 1.0) + 2.0 * front_cap,
        60.0 * slope.quad(n, |_, _| 1.0) + 2.0 * slope_cap,
    )
}

fn added(b: &Brep, edges: Vec<EdgeId>) -> f64 {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let out = with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body;
    assert_eq!(class(&out), Class::Solid);
    vol(&out) - vol(b)
}

#[test]
fn a_capped_tube_s_foot_rounds_on_either_face_beside_its_cap_s_seam_split() {
    let (front, slope) = alone();
    assert!((front - 6.754_238).abs() < 1e-6, "{front}");
    assert!((slope - 8.450_961).abs() < 1e-6, "{slope}");
    let s5 = 5.0_f64.sqrt();
    let (front_n, slope_n) = (
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, -1.0 / s5, 2.0 / s5),
    );
    for split in [false, true] {
        let b = part(split);
        let got = added(&b, foot(&b, front_n));
        assert!(
            (got - front).abs() < 2e-6,
            "front, split {split}: {got} want {front}"
        );
        let got = added(&b, foot(&b, slope_n));
        assert!(
            (got - slope).abs() < 2e-6,
            "slope, split {split}: {got} want {slope}"
        );
    }
}

#[test]
fn a_capped_tube_s_feet_rounded_together_mitre_at_the_crease() {
    let (front, slope) = alone();
    let both = front + slope + 2.0 * overlap(FRONT, slope_foot(), 300);
    assert!((both - 15.275_349).abs() < 1e-6, "{both}");
    let s5 = 5.0_f64.sqrt();
    let (front_n, slope_n) = (
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, -1.0 / s5, 2.0 / s5),
    );
    for split in [false, true] {
        let b = part(split);
        let edges = [foot(&b, front_n), foot(&b, slope_n)].concat();
        let got = added(&b, edges);
        assert!(
            (got - both).abs() < 2e-6,
            "split {split}: {got} want {both}"
        );
    }
}

/// [`part`] with the far cap split (`part(true)`) and the tube split too, along the generator
/// `arc` (along its circle) from the slope's rim on the tube's side above the slope, as the
/// pin's issue body is (solidcraft#20980: the tube is two faces of one cylinder split 0.224
/// from the slope's rim). The split runs from cap to cap, so it cuts each side edge at the
/// rim's ends (the tube's circle onto its cap) `arc` from the rim. The tube is split by a
/// half-plane sheet from its axis out, which meets it along that one generator.
fn part_tube_split(arc: f64) -> Brep {
    let body = part(true);
    let tube = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    // the slope's rim on the tube: (y, z) = (0.5, 25) + 3 (cos a, sin a) on z = 25 + y / 2,
    // so 3 sin a - 1.5 cos a = 0.25; the tube is above the slope past it
    let rim = fmath::atan2(1.5, 3.0) + fmath::asin(0.25 / 11.25_f64.sqrt());
    let (s, c) = fmath::sin_cos(rim + arc / 3.0);
    let frame = Frame::new(Point3::new(15.0, 0.5, 25.0), Vec3::new(0.0, -s, c), Vec3::X).unwrap();
    let doc = Document::default();
    let ps = [
        Point2::new(0.0, 0.0),
        Point2::new(70.0, 0.0),
        Point2::new(70.0, 6.0),
        Point2::new(0.0, 6.0),
    ];
    let segs = ps
        .iter()
        .zip(ps.iter().cycle().skip(1))
        .map(|(&p, &q)| Segment::line(p, q))
        .collect();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let sheet = with_cx(|cx| scx_make::sheet(&[region], &frame, cx))
        .unwrap()
        .body;
    let facing = sheet.faces().next().unwrap().id();
    let split = with_cx(|cx| {
        split_faces(
            &body,
            &[tube],
            &[Tool::Sheet {
                sheet: &sheet,
                facing,
            }],
            cx,
        )
    })
    .unwrap()
    .body;
    let tubes = split
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .count();
    assert_eq!(tubes, 2, "the tube in two faces");
    split
}

/// The pin's `seam_pieces::splits_beside` (solidcraft#20980): with the tube also two faces
/// split 0.224 from the slope's rim, the slope's round, the front's and both together build
/// as on the part whose tube is one face (the pin's closed forms, within 2e-6). The pin joins
/// the tube's two faces across the split before it blends: the side edges at the rim's ends
/// are cut 0.224 long by the split, shorter than the round reaches, and its rail ran on past
/// them. scx blends across the split as it is: the rail is handed across the split edge
/// (`handoff`, row `BL9o`) and the corner's rails end on the side edge's continuation.
#[test]
fn a_capped_tube_s_feet_round_beside_its_tube_s_split() {
    let (front, slope) = alone();
    let both = front + slope + 2.0 * overlap(FRONT, slope_foot(), 300);
    let s5 = 5.0_f64.sqrt();
    let (front_n, slope_n) = (
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, -1.0 / s5, 2.0 / s5),
    );
    let b = part_tube_split(0.224);
    for (name, edges, want) in [
        ("slope", foot(&b, slope_n), slope),
        ("front", foot(&b, front_n), front),
        (
            "both",
            [foot(&b, front_n), foot(&b, slope_n)].concat(),
            both,
        ),
    ] {
        let got = added(&b, edges);
        assert!((got - want).abs() < 2e-6, "{name}: {got} want {want}");
    }
}
