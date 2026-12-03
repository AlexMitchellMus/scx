// Written for solidcorex. Apache-2.0.
//! A made body is a record (research 63 RE5): `block` at assorted frames and sizes, and a
//! made block after an edit, round trip to the bit through both encodings of `scx-record`,
//! each record its own fixed point, binary → text → binary the same bytes. A decoded block
//! is the made one: the same vertices and the same counts.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::{Span, block, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_record::{Limits, decode, encode, read_text, write_text};

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], x: [f64; 3], y: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(x[0], x[1], x[2]),
        Vec3::new(y[0], y[1], y[2]),
    )
    .unwrap()
}

fn made(f: &Frame, s: [f64; 3]) -> Brep {
    block(f, s.map(Length::from_mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// Both encodings keep the body: the same points, the same counts, each record its own
/// fixed point, and the two encodings the same record.
fn check(b: &Brep, what: &str) {
    let bytes = encode(b).unwrap();
    let back = decode(&bytes, &doc(), Limits::default()).unwrap();
    assert_eq!(encode(&back).unwrap(), bytes, "{what}: binary");
    let text = write_text(b).unwrap();
    let back_text = read_text(&text, &doc(), Limits::default()).unwrap();
    assert_eq!(write_text(&back_text).unwrap(), text, "{what}: text");
    assert_eq!(encode(&back_text).unwrap(), bytes, "{what}: text -> binary");
    assert_eq!(write_text(&back).unwrap(), text, "{what}: binary -> text");
    for other in [&back, &back_text] {
        assert_eq!(
            (
                other.faces().len(),
                other.edges().len(),
                other.vertices().len()
            ),
            (b.faces().len(), b.edges().len(), b.vertices().len()),
            "{what}"
        );
        for (p, q) in b.vertices().zip(other.vertices()) {
            let (p, q) = (p.point(), q.point());
            assert_eq!(
                [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()],
                [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()],
                "{what}"
            );
        }
    }
}

#[test]
fn blocks_round_trip() {
    let frames = [
        frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        frame([3.0, -2.0, 7.5], [1.0, 2.0, 2.0], [2.0, -1.0, 0.0]),
        frame([1e4, 1e4, 1e4], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        frame([-0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [-1.0, 1.0, 0.0]),
    ];
    let sizes = [
        [1.0, 1.0, 1.0],
        [3.0, 5.0, 0.75],
        [1e-3, 2e-3, 3e-3],
        [1e3, 2e3, 5e2],
        [0.1, 0.2, 0.3],
    ];
    for (i, f) in frames.iter().enumerate() {
        for (j, s) in sizes.iter().enumerate() {
            check(&made(f, *s), &format!("frame {i} size {j}"));
        }
    }
}

#[test]
fn a_made_block_edited_round_trips() {
    let f = frame([3.0, -2.0, 7.5], [1.0, 2.0, 2.0], [2.0, -1.0, 0.0]);
    let b = made(&f, [3.0, 5.0, 0.75]);
    let maps = [
        Affine::rotation(Point3::new(0.3, -1.2, 0.7), Vec3::new(1.0, 2.0, -0.5), 0.9).unwrap(),
        Affine::reflection(Point3::new(0.5, 1.0, -2.0), Vec3::new(0.3, -1.0, 0.8)).unwrap(),
        Affine::uniform_scaling(Point3::new(1.5, -0.25, 2.0), 7.0).unwrap(),
        Affine::translation(Vec3::new(1e6, 0.0, -1e6)),
    ];
    for (i, a) in maps.iter().enumerate() {
        let mut d = b.edit();
        d.transform(a, &doc()).unwrap();
        let moved = d.finish(&doc()).unwrap().0;
        check(&moved, &format!("map {i}"));
    }
}

/// A 9 x 13 rectangle extruded 12 on a plane whose x axis is a unit vector with no exact
/// components (the pin's tilted slot). Its record round trips through both encodings, it has
/// the counts of a box (6 faces, 12 edges, 8 vertices), and the decoded body has the box's
/// volume, 9 x 13 x 12.
#[test]
fn an_extruded_rectangle_on_a_tilted_plane_round_trips() {
    let x = Vec3::new(0.834_847_761_451_999_1, 0.0, 0.550_480_894_490_068_3);
    let f = Frame::new(
        Point3::new(3.302_884, 0.0, -5.009_087),
        Vec3::new(-x.z, 0.0, x.x),
        x,
    )
    .unwrap();
    let p =
        [(159.2, -6.5), (168.2, -6.5), (168.2, 6.5), (159.2, 6.5)].map(|(a, b)| Point2::new(a, b));
    let r = Region::new(
        (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect(),
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(12.0));
    let b = extrude(&r, &f, span, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (6, 12, 8)
    );
    check(&b, "tilted extrusion");
    let back = decode(&encode(&b).unwrap(), &doc(), Limits::default()).unwrap();
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(f.origin());
    let m = mass(
        &back,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let want = 9.0 * 13.0 * 12.0;
    assert!((m.volume - want).abs() <= 1e-9 * want, "{}", m.volume);
}

/// A circular segment's arc wall is a cylinder about the arc's own axis, through the record
/// and back, however short the arc (pin `a_short_arcs_wall_is_a_cylinder_in_the_record`,
/// solidcore#23236, from solidcraft#3383: the pin recognised the wall from a circle fitted
/// through three of its points, whose centre a short arc throws off the axis, and recorded
/// the wall as a rational spline). The radius is the arc's to rounding and the axis passes through its centre.
#[test]
fn a_short_arcs_wall_is_a_cylinder_in_the_record() {
    for (radius, deg) in [
        (10.0_f64, 90.0_f64),
        (10.0, 2.0),
        (10.0, 1.0),
        (1000.0, 5.0),
        (1000.0, 2.0),
        (1000.0, 1.0),
        (1000.0, 0.1),
        (1e4, 1.0),
        (1e5, 0.01),
    ] {
        let half = deg.to_radians() / 2.0;
        let start = core::f64::consts::FRAC_PI_2 - half;
        let at = |t: f64| {
            Point2::new(
                radius * scx_num::fmath::cos(t),
                radius * scx_num::fmath::sin(t),
            )
        };
        let (a, b) = (at(start), at(start + 2.0 * half));
        let segs = vec![
            Segment::arc(Point2::new(0.0, 0.0), a, b, scx_num::frame::Sense::Forward),
            Segment::line(b, a),
        ];
        let what = format!("r {radius}, {deg} deg");
        let region = Region::new(segs, vec![], doc().resolution()).unwrap();
        let body = extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
        check(&body, &what);
        let back = decode(&encode(&body).unwrap(), &doc(), Limits::default()).unwrap();
        let cylinders: Vec<_> = back
            .faces()
            .filter_map(|f| match f.surface() {
                scx_surface::Surface::Cylinder(c) => Some(*c),
                _ => None,
            })
            .collect();
        assert_eq!(cylinders.len(), 1, "{what}: one cylinder wall");
        // The radius is the mean of the arc's ends' distances from its centre, to rounding.
        let r = cylinders[0].radius().mm();
        assert!(
            (r - radius).abs() <= 4.0 * f64::EPSILON * radius,
            "{what}: radius {r}"
        );
        let o = cylinders[0].frame().origin();
        assert!(
            o.x.abs() <= 1e-12 * radius && o.y.abs() <= 1e-12 * radius,
            "{what}: axis through the arc's centre: {o:?}"
        );
        assert_eq!(
            back.faces().count(),
            4,
            "{what}: the arc wall, the chord's plane and two caps"
        );
    }
}
