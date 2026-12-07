// Written for solidcorex. Apache-2.0.
//! A whole circle centred on a straight path's line keeps its wall exactly under a twist and
//! an end scale (KC-4, SolidCraft's `straight_axis` / `circle_on_axis`): the twist turns it
//! onto itself, so its wall is a cylinder, or a cone under an end scale; the rest of the
//! profile goes on the procedural walls as before.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Made, Orientation, Path, PathFrame, Piece, Shape, SweepFaces, Wall, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn doc() -> Document {
    Document::default()
}

const LENGTH: f64 = 40.0;

/// The straight path `LENGTH` up `+z` from the origin.
fn up() -> Path {
    let pieces = [Piece::Line {
        from: Point3::ORIGIN,
        to: Point3::new(0.0, 0.0, LENGTH),
    }];
    Path::new(&pieces, doc().resolution()).unwrap()
}

fn swept(profile: &Region, twist: f64, end_scale: f64) -> Made<SweepFaces> {
    let frame = PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        twist,
        end_scale,
    });
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    sweep(profile, &at, &up(), &frame, &mut PlainCx::new().cx(&doc())).unwrap()
}

fn circle(x: f64, r: f64) -> Segment {
    Segment::circle(Point2::new(x, 0.0), r, Sense::Forward)
}

fn square(a: f64) -> Vec<Segment> {
    let p = [[-a, -a], [a, -a], [a, a], [-a, a]];
    (0..4)
        .map(|i| {
            let (s, e) = (p[i], p[(i + 1) % 4]);
            Segment::line(Point2::new(s[0], s[1]), Point2::new(e[0], e[1]))
        })
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn volume(b: &Brep, accuracy: f64) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(accuracy).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// `scx_check` at import scope: a clean solid.
fn checked(b: &Brep) {
    let d = doc();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&d);
    let report = scx_check::check(b, cx, scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// The surface kind of loop `l`'s segment `i` wall.
fn kind(made: &Made<SweepFaces>, l: usize, i: usize) -> &'static str {
    let Wall::Face(f) = made.faces.walls[0][l][i] else {
        panic!("{:?}", made.faces.walls[0][l][i]);
    };
    match made.body.face(f).unwrap().surface() {
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Procedural(_) => "procedural",
        _ => "other",
    }
}

/// SolidCraft's case: a square with a round hole on the path's line, twisted a quarter turn.
/// The hole's wall is the exact cylinder; the square's walls are procedural. Each section is
/// the profile turned, so the volume is its area times the length.
#[test]
fn a_twisted_square_keeps_its_bore_a_cylinder() {
    let made = swept(
        &region(square(5.0), vec![vec![circle(0.0, 2.0)]]),
        FRAC_PI_2,
        1.0,
    );
    assert_eq!(kind(&made, 1, 0), "cylinder");
    assert_eq!(kind(&made, 0, 0), "procedural");
    let want = (100.0 - PI * 4.0) * LENGTH;
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    checked(&made.body);
}

/// A ring twisted and doubled in size: both walls are cones, the volume the two frustums'
/// difference, `pi L / 3 (R0^2 + R0 R1 + R1^2)` each.
#[test]
fn a_twisted_scaled_ring_is_two_cones() {
    let made = swept(
        &region(vec![circle(0.0, 5.0)], vec![vec![circle(0.0, 2.0)]]),
        1.0,
        2.0,
    );
    assert_eq!(kind(&made, 0, 0), "cone");
    assert_eq!(kind(&made, 1, 0), "cone");
    let frustum = |r0: f64, r1: f64| PI * LENGTH / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    let want = frustum(5.0, 10.0) - frustum(2.0, 4.0);
    let got = volume(&made.body, 1e-12);
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    checked(&made.body);
}

/// A hole off the path's line turns about it: its wall stays procedural.
#[test]
fn a_bore_off_the_line_is_swept_as_before() {
    let made = swept(
        &region(square(5.0), vec![vec![circle(2.0, 1.0)]]),
        FRAC_PI_2,
        1.0,
    );
    assert_eq!(kind(&made, 1, 0), "procedural");
    let want = (100.0 - PI) * LENGTH;
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

/// The point at `deg` degrees on the circle of radius `r` about the origin.
fn polar(r: f64, deg: f64) -> Point2 {
    let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
    Point2::new(r * c, r * s)
}

/// An annulus sector from 10 to 130 degrees between radii 2 and 5: two arcs of a third of a
/// turn (not whole quarter arcs) and two radial lines.
fn sector() -> Region {
    let (a, b, c, d) = (
        polar(2.0, 10.0),
        polar(5.0, 10.0),
        polar(5.0, 130.0),
        polar(2.0, 130.0),
    );
    let o = Point2::new(0.0, 0.0);
    region(
        vec![
            Segment::line(a, b),
            Segment::arc(o, b, c, Sense::Forward),
            Segment::line(c, d),
            Segment::arc(o, d, a, Sense::Reversed),
        ],
        Vec::new(),
    )
}

/// PF1758: an arc of any extent keeps its closed form on the procedural walls: each arc's
/// wall holds the conic (not a rational NURBS generator), and the twisted sweep's volume is
/// the sector's area times the length (every section is the profile turned).
#[test]
fn twisted_part_arcs_keep_their_conic() {
    let made = swept(&sector(), 0.5, 1.0);
    for i in [1, 3] {
        let Wall::Face(f) = made.faces.walls[0][0][i] else {
            panic!("wall {i}");
        };
        let Surface::Procedural(p) = made.body.face(f).unwrap().surface() else {
            panic!("wall {i} is not procedural");
        };
        let scx_surface::Definition::Sweep(s) = p.definition() else {
            panic!("wall {i} is not a sweep");
        };
        assert!(
            matches!(s.generator(), scx_surface::Generator::Conic { .. }),
            "wall {i}: {:?}",
            s.generator()
        );
    }
    let want = (120.0_f64.to_radians() / 2.0) * (25.0 - 4.0) * LENGTH;
    let got = volume(&made.body, 1e-9);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    checked(&made.body);
}
