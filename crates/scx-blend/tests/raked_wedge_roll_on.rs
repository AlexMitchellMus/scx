// Written for solidcorex. Apache-2.0.
//! Row PF1602 (the pin's `round_on_noisy_cylinders::rounds_as_the_exact_wedge_does`,
//! SolidCraft's raked wedge): the r 0.854 round of the outline of both ends of a wedge whose
//! long edges are rounded r 1.2 and r 1.5 and whose four corner edges are rounded r 4.
//!
//! Where the end round runs along the edge between the r 1.2 round and an r 4 corner round,
//! its rail on the r 1.2 round crosses that round's smooth seam onto the top plane `z = 22`
//! part way along. Past the crossing the ball on the r 1.2 round continued meets a limit point
//! of the edge's sections, where the march stalls; the ball rolls on onto the plane instead,
//! and the piece from the crossing runs on the plane and the corner round to the join with
//! the next link of the outline (the pin's curve trace and its recovery). Main refused it
//! `trace_stalled`.
//!
//! The truth is the pin's recorded volume of the same call on the same wedge
//! (`fillets_pin_tests_pin.txt`, `pt-97156f8c1b6acdad`), within the pin test's own bound, and
//! the check finds nothing wrong and a solid.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The pin's volume of the rounded wedge (f64 bits `412215452da7a483`).
const PIN_VOLUME: f64 = 592_546.589_169_636_7;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

/// The round of the edges nearest `points` at radius `r`, with `chain` the tangent chains
/// through them (within half a degree, as the pin test's).
fn round(b: &Brep, points: &[[f64; 3]], r: f64, chain: bool) -> Brep {
    let seeds: Vec<EdgeId> = points.iter().map(|&p| edge_at(b, p)).collect();
    let edges = if chain {
        let c = scx_bodyq::tangent_edge_chain(
            b,
            &seeds,
            &[],
            scx_bodyq::ChainAngles::one(0.5f64.to_radians()),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(c.undecided.is_empty(), "{:?}", c.undecided);
        c.edges
    } else {
        seeds
    };
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).unwrap().done.body
}

/// The top's `y` at `z = 60`: the back face leans 10 degrees.
fn top() -> f64 {
    60.0 - 60.0 * scx_num::fmath::tan(10f64.to_radians())
}

/// The wedge with its first four rounds: the profile in `x = -69`, extruded 138 along `x`.
fn exact_wedge() -> Brep {
    let profile = [
        (-60.0, 0.0),
        (60.0, 0.0),
        (top(), 60.0),
        (38.0, 60.0),
        (-22.0, 22.0),
        (-60.0, 22.0),
    ];
    let doc = Document::default();
    let segs = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the profile's (y, z) on the frame's (x, y), extruded along the world's x
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let span = scx_make::Span::new(mm(-69.0), mm(69.0));
    let b = scx_make::prism(&[region], &frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = round(&b, &[[0.0, -60.0, 22.0]], 1.2, true);
    let b = round(&b, &[[0.0, -22.0, 22.0]], 1.5, true);
    let b = round(&b, &[[0.0, 38.0, 60.0]], 1.5, true);
    let back = (60.0 + top()) / 2.0;
    round(
        &b,
        &[
            [-69.0, -60.0, 12.0],
            [69.0, -60.0, 12.0],
            [-69.0, back, 30.0],
            [69.0, back, 30.0],
        ],
        4.0,
        false,
    )
}

#[test]
fn the_end_round_rolls_on_past_the_seam_and_takes_the_pin_s_volume() {
    let b = exact_wedge();
    let mut ends = Vec::new();
    for x in [-69.0, 69.0] {
        ends.extend([
            [x, -41.0, 22.0],
            [x, 8.0, 41.0],
            [x, f64::midpoint(38.0, top()), 60.0],
        ]);
    }
    let rounded = round(&b, &ends, 0.854, true);
    let found = with_cx(|cx| scx_check::check(&rounded, cx, Scope::Full)).unwrap();
    // nothing wrong found and a solid (what it leaves undecided is not asserted, as elsewhere here)
    assert!(found.list.is_empty(), "{:?}", found.list);
    assert_eq!(found.class, Class::Solid);
    let v = volume(
        &rounded,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // the pin test's bound between its noisy and exact wedges
    assert!(
        ((v - PIN_VOLUME) / PIN_VOLUME).abs() < 1e-7,
        "{v} against the pin's {PIN_VOLUME}"
    );
}
