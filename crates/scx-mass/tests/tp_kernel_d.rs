// Written for solidcorex. Apache-2.0.
//! Mass properties of bodies with a very flat arc wall (TP-kernel-d, 81 §49), judged against
//! closed forms. A wall of an arc of a huge circle runs near the body and is a radius from
//! its circle's centre: its points carry the radius's rounding, not the body's.
//!
//! - a 3 x 10 block whose top is an arc of radius 1e6 (the pin's `measure` case, a STEP file
//!   there): the volume and the centroid are the block's plus the circular segment's, the
//!   centroid inside the body;
//! - a 12 x 30 x 2 slab whose one side bows out by 8e-5 (an arc of radius 225 m), at the
//!   origin and a thousand mm and more from it: the same volume wherever it stands.
#![allow(
    clippy::disallowed_methods, // test fixtures' closed forms; the tested paths use fmath
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn measured(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The region of `outer` (counter-clockwise) extruded `length` along `axis` from `origin`,
/// its `x` along `across`.
fn prism(outer: Vec<Segment>, origin: Vec3, axis: Vec3, across: Vec3, length: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(origin.x, origin.y, origin.z), axis, across).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(length)),
        &doc,
    )
    .unwrap()
    .body
}

#[test]
fn a_block_with_an_arc_top_of_radius_1e6_has_its_centroid_inside_it() {
    // The section in (y, z): from (0, 0) to (w, 0), up to the arc's ends at z = zt, over the
    // arc (centre (w / 2, h - r), radius r, top at z = h) back. Along x for 3.
    let (l, w, h, r) = (3.0_f64, 10.0_f64, 3.0_f64, 1.0e6_f64);
    let zc = h - r;
    let zt = zc + (r * r - w * w / 4.0).sqrt();
    let outer = vec![
        Segment::line(p2(0.0, 0.0), p2(w, 0.0)),
        Segment::line(p2(w, 0.0), p2(w, zt)),
        Segment::arc(p2(w / 2.0, zc), p2(w, zt), p2(0.0, zt), Sense::Forward),
        Segment::line(p2(0.0, zt), p2(0.0, 0.0)),
    ];
    let body = prism(
        outer,
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        l,
    );
    // The segment over the chord w and sagitta s = h - zt: the parabola's two thirds of
    // chord x sag, exact to (s / w)^2; its centroid is 2/5 of the sag above the chord.
    let s = h - zt;
    let seg = 2.0 / 3.0 * w * s;
    let m = measured(&body);
    let area = w * zt + seg;
    assert!(
        (m.volume - area * l).abs() <= 1e-9 * area * l,
        "{} vs {}",
        m.volume,
        area * l
    );
    let c = m.about + m.first / m.volume;
    let cz = (w * zt * zt / 2.0 + seg * (zt + 0.4 * s)) / area;
    assert!((c.x - l / 2.0).abs() < 1e-9, "{c:?}");
    assert!((c.y - w / 2.0).abs() < 1e-9, "{c:?}");
    assert!((c.z - cz).abs() < 1e-9, "{} vs {cz}", c.z);
    assert!(c.z > 0.0 && c.z < zt, "inside the body: {c:?}");
}

/// A 12 x 30 x 2 slab at `o` whose y = 0 side bows out by `bow` (an arc through (6, -bow)),
/// and its volume: the slab plus the circular segment, times 2.
fn bowed_slab(o: Vec3, bow: f64) -> (Brep, f64) {
    let r = (36.0 + bow * bow) / (2.0 * bow);
    let centre = p2(6.0, r - bow);
    let outer = vec![
        Segment::line(p2(0.0, 0.0), p2(0.0, 30.0)),
        Segment::line(p2(0.0, 30.0), p2(12.0, 30.0)),
        Segment::line(p2(12.0, 30.0), p2(12.0, 0.0)),
        Segment::arc(centre, p2(12.0, 0.0), p2(0.0, 0.0), Sense::Reversed),
    ];
    let slab = prism(
        outer,
        o,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        2.0,
    );
    // For a flat arc the circular segment's difference of nearly equal terms loses its
    // digits; the parabola's two thirds of chord x sag is exact to (sag / chord)^2.
    let half = (6.0 / r).asin();
    let segment = if bow < 1e-3 {
        2.0 / 3.0 * 12.0 * bow
    } else {
        r * r * (half - half.sin() * half.cos())
    };
    (slab, (360.0 + segment) * 2.0)
}

#[test]
fn a_hair_of_bow_has_the_slab_plus_segment_volume_wherever_it_stands() {
    for o in [
        [0.0, 0.0, 0.0],
        [1000.0, 500.0, 0.0],
        [-1238.4, 4.0, 14.0],
        [1.0e5, -2.0e5, 3.0e4],
        [0.0, 0.0, 1000.0],
    ] {
        for bow in [8e-5, 1e-6, 0.5] {
            let (slab, want) = bowed_slab(Vec3::new(o[0], o[1], o[2]), bow);
            let m = measured(&slab);
            assert!(
                (m.volume - want).abs() <= 1e-9 * want,
                "{o:?} {bow}: {} vs {want}",
                m.volume
            );
        }
    }
}
