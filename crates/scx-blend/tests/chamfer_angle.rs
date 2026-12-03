// Written for solidcorex. Apache-2.0.
//! Distance-and-angle chamfers whose other face is curved end on that face (row `BL30`; the
//! pin's do not: `bug:distance-angle-chamfer-foot-on-tangent-plane`).
//!
//! Each rim below is a circle on an axis, between a face whose meridian is a line (a plane
//! square to the axis, or a cone on it: the face the distance and angle are measured on)
//! and a sphere centred on the axis. In the meridian half-plane `(rho, h)` the chamfer's
//! line starts `d` back from the rim's point `p` along the first face's line, at the foot
//! `a`, makes the angle `θ` with it, and ends where it first meets the sphere's circle, at
//! `f`: one quadratic, solved here by hand for each case. The chamfer is that line turned
//! about the axis (a cone), and the material it adds or removes is the region `a → p` (the
//! line), `p → f` (the sphere's arc), `f → a` (the chamfer), turned: its volume is
//! `π |∮ rho² dh|` (Green's theorem; Pappus), in closed form on lines and arcs.
//!
//! The straight case is a D-shaped prism's edge between its flat side and its half cylinder:
//! the same triangle-and-segment area times the length.
//!
//! Each built body passes the check as a solid and the contract, repeats bit for bit, and has
//! the closed form's volume to `1e-9` relative.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Span, cone, cylinder, extrude, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

fn ball() -> Brep {
    sphere(
        &Frame::WORLD,
        mm(5.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The ball of radius 5 above `z = 0`.
fn hemisphere() -> Brep {
    let doc = Document::default();
    let cap = scx_make::block(
        &at(-6.0, -6.0, 0.0),
        [mm(12.0), mm(12.0), mm(6.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    op(&ball(), &cap, BooleanOp::Intersect)
}

/// A plate of radius 8 from `z = -6` to `0` with the ball of radius 5 on it.
fn ball_on_plate() -> Brep {
    let doc = Document::default();
    let plate = cylinder(
        &at(0.0, 0.0, -6.0),
        mm(8.0),
        mm(6.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    op(&plate, &ball(), BooleanOp::Union)
}

/// The ball inside the cone from the origin of half angle `acos 0.6`: rim at `(4, 3)`.
fn sector() -> Brep {
    let doc = Document::default();
    let k = cone(
        &Frame::WORLD,
        [mm(0.0), mm(20.0 / 3.0)],
        mm(5.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    op(&ball(), &k, BooleanOp::Intersect)
}

/// The half disc of radius 5 above `y = 0`, from `z = 0` to `10`.
fn d_prism() -> Brep {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(-5.0, 0.0), p(5.0, 0.0)),
        Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn circle(body: &Brep, rho: f64, h: f64) -> Vec<EdgeId> {
    edges(body, |q| {
        ((q.x * q.x + q.y * q.y).sqrt() - rho).abs() < 1e-9 && (q.z - h).abs() < 1e-9
    })
}

/// The face of the edge whose surface `which` holds for.
fn face_of(body: &Brep, e: EdgeId, which: impl Fn(&Surface) -> bool) -> FaceId {
    body.edge(e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| which(body.face(*f).unwrap().surface()))
        .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn asks(edges: Vec<EdgeId>, d: f64, deg: f64, along: FaceId) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(d),
            angle: deg.to_radians(),
            along,
        }),
        section: Section::Chord,
    }]
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Brep, String> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, &BlendOptions::default(), &mut cx)
        .map(|b| b.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn built(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let a = run(body, asks).unwrap();
    let b = run(body, asks).unwrap();
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

fn close(got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{got} != {want} ({:e})",
        (got - want) / want
    );
}

// ---------------------------------------------------------------- the closed forms

type P = (f64, f64);

/// `∫ rho² dh` along the line from `p` to `q`.
fn line_term(p: P, q: P) -> f64 {
    let (r0, dr, dh) = (p.0, q.0 - p.0, q.1 - p.1);
    dh * (r0 * r0 + r0 * dr + dr * dr / 3.0)
}

/// `∫ rho² dh` along the arc of the circle about `c` of radius `r` from angle `t0` to `t1`
/// (`rho = c.0 + r cos t`, `h = c.1 + r sin t`).
fn arc_term(c: P, r: f64, t0: f64, t1: f64) -> f64 {
    let g = |t: f64| {
        let (s, co) = fmath::sin_cos(t);
        r * (c.0 * c.0 * s
            + 2.0 * c.0 * r * (t / 2.0 + s * co / 2.0)
            + r * r * (s - s * s * s / 3.0))
    };
    g(t1) - g(t0)
}

/// The volume the region `a → p` (line), `p → f` (the arc about `c`, radius `r`), `f → a`
/// sweeps about the axis.
fn ring(a: P, p: P, f: P, c: P, r: f64) -> f64 {
    let ang = |x: P| fmath::atan2(x.1 - c.1, x.0 - c.0);
    let (t0, mut t1) = (ang(p), ang(f));
    // the short way round
    if t1 - t0 > PI {
        t1 -= 2.0 * PI;
    } else if t0 - t1 > PI {
        t1 += 2.0 * PI;
    }
    (PI * (line_term(a, p) + arc_term(c, r, t0, t1) + line_term(f, a))).abs()
}

/// The area of the same region in the plane (the straight class's section).
fn area(a: P, p: P, f: P, r: f64) -> f64 {
    // the triangle a, p, f and the circular segment between the chord p f and the arc
    let tri = 0.5 * ((p.0 - a.0) * (f.1 - a.1) - (f.0 - a.0) * (p.1 - a.1)).abs();
    let chord = ((f.0 - p.0) * (f.0 - p.0) + (f.1 - p.1) * (f.1 - p.1)).sqrt();
    let phi = 2.0 * fmath::asin(chord / (2.0 * r));
    tri + 0.5 * r * r * (phi - fmath::sin(phi))
}

/// The first crossing past `a` of the line along `u` with the circle about the origin of
/// radius `r`: the smaller positive root of `|a + s u|² = r²`.
fn hit(a: P, u: P, r: f64) -> P {
    let b = a.0 * u.0 + a.1 * u.1;
    let c = a.0 * a.0 + a.1 * a.1 - r * r;
    let disc = (b * b - c).sqrt();
    let s = [-b - disc, -b + disc]
        .into_iter()
        .filter(|s| *s > 0.0)
        .fold(f64::INFINITY, f64::min);
    (a.0 + s * u.0, a.1 + s * u.1)
}

// ---------------------------------------------------------------- the cases

/// The hemisphere's rim, measured along its base: the line from `(5 - d, 0)` up at 45°.
#[test]
fn a_hemisphere_rim_chamfer_ends_on_the_ball() {
    let body = hemisphere();
    let rim = circle(&body, 5.0, 0.0);
    assert_eq!(rim.len(), 1);
    let base = face_of(&body, rim[0], |s| matches!(s, Surface::Plane(_)));
    for d in [1.0, 2.0] {
        let a = (5.0 - d, 0.0);
        let h = 0.5_f64.sqrt();
        let f = hit(a, (h, h), 5.0);
        let want = 2.0 / 3.0 * PI * 125.0 - ring(a, (5.0, 0.0), f, (0.0, 0.0), 5.0);
        let got = vol(&built(&body, &asks(rim.clone(), d, 45.0, base)));
        close(got, want, 1e-9);
    }
}

/// The concave rim where the ball sits on the plate, measured along the plate: the line
/// from `(5 + d, 0)` back over the ball at `θ`; material is added.
#[test]
fn a_ball_on_a_plate_rim_chamfer_ends_on_the_ball() {
    let body = ball_on_plate();
    let rim = circle(&body, 5.0, 0.0);
    assert_eq!(rim.len(), 1);
    let plate = face_of(&body, rim[0], |s| matches!(s, Surface::Plane(_)));
    let v0 = PI * 64.0 * 6.0 + 2.0 / 3.0 * PI * 125.0;
    for (d, deg) in [(2.0, 45.0), (1.0, 50.0)] {
        let a = (5.0 + d, 0.0);
        let (s, c) = fmath::sin_cos(f64::to_radians(deg));
        let f = hit(a, (-c, s), 5.0);
        if deg == 45.0 {
            // the case's own reading (research 74 §79): the line ends at (4, 3)
            assert!((f.0 - 4.0).abs() < 1e-12 && (f.1 - 3.0).abs() < 1e-12);
        }
        let want = v0 + ring(a, (5.0, 0.0), f, (0.0, 0.0), 5.0);
        let got = vol(&built(&body, &asks(rim.clone(), d, deg, plate)));
        close(got, want, 1e-9);
    }
}

/// The sector's rim at `(4, 3)`, measured down the cone towards the apex.
#[test]
fn a_spherical_sector_rim_chamfer_ends_on_the_ball() {
    let body = sector();
    let rim = circle(&body, 4.0, 3.0);
    assert_eq!(rim.len(), 1);
    let side = face_of(&body, rim[0], |s| matches!(s, Surface::Cone(_)));
    let v0 = 2.0 / 3.0 * PI * 125.0 * (1.0 - 0.6);
    let (d, deg) = (1.0, 45.0);
    // into the cone (-0.8, -0.6); into the ball (-0.6, 0.8), square to it
    let a = (4.0 - 0.8 * d, 3.0 - 0.6 * d);
    let (s, c) = fmath::sin_cos(f64::to_radians(deg));
    let u = (0.8 * c - 0.6 * s, 0.6 * c + 0.8 * s);
    let f = hit(a, u, 5.0);
    let want = v0 - ring(a, (4.0, 3.0), f, (0.0, 0.0), 5.0);
    let got = vol(&built(&body, &asks(rim, d, deg, side)));
    close(got, want, 1e-9);
}

/// A straight edge between a flat side and a half cylinder: the section's area times the
/// length.
#[test]
fn a_straight_edge_beside_a_cylinder_chamfer_ends_on_the_cylinder() {
    let body = d_prism();
    let e = edges(&body, |q| (q.x - 5.0).abs() < 1e-9 && q.y.abs() < 1e-9);
    assert_eq!(e.len(), 1);
    let flat = face_of(&body, e[0], |s| matches!(s, Surface::Plane(_)));
    let (d, deg) = (1.0, 45.0);
    let a = (4.0, 0.0);
    let h = 0.5_f64.sqrt();
    let f = hit(a, (h, h), 5.0);
    let want = 12.5 * PI * 10.0 - area(a, (5.0, 0.0), f, 5.0) * 10.0;
    let got = vol(&built(&body, &asks(e, d, deg, flat)));
    close(got, want, 1e-9);
}

/// Measured along the ball, the distance has no settled reading: refused by name.
#[test]
fn a_distance_along_the_ball_is_refused_by_name() {
    let body = hemisphere();
    let rim = circle(&body, 5.0, 0.0);
    let cap = face_of(&body, rim[0], |s| matches!(s, Surface::Sphere(_)));
    let err = run(&body, &asks(rim, 1.0, 45.0, cap)).unwrap_err();
    assert!(err.contains("AlongCurved"), "{err}");
}
