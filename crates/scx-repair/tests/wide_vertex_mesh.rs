// Written for solidcorex. Apache-2.0.
//! A body whose curves stop short of a corner, held there by the corner's recorded accuracy as a
//! repair of an imported part leaves it, is meshed whole and closed (the pin's #37861).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_tess::{Mesh, TessSpec, tessellate};

/// Half a disc of radius 4, 5 high.
fn half_round() -> Brep {
    let (a, b) = (Point2::new(4.0, 0.0), Point2::new(-4.0, 0.0));
    let outline = vec![
        Segment::Arc {
            centre: Point2::ORIGIN,
            start: a,
            end: b,
            sense: Sense::Forward,
        },
        Segment::Line { start: b, end: a },
    ];
    let region = Region::new(outline, Vec::new(), Document::default().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::ZERO, Length::from_mm(5.0)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// `body` with its corner at (4, 0, 0) put `turn` rad on past the arc's start and its accuracy
/// raised to the gap; and that corner.
fn short(body: &Brep, turn: f64) -> (Brep, Point3) {
    let from = Point3::new(4.0, 0.0, 0.0);
    let to = Point3::new(4.0 * cos(turn), -4.0 * sin(turn), 0.0);
    let v = body
        .vertices()
        .find(|v| v.point().distance(from) < 1e-9)
        .unwrap()
        .id();
    let mut d = body.edit();
    let rec = d.vertex_mut(v).unwrap();
    rec.point = to;
    rec.accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(from.distance(to) * (1.0 + 1e-9))).unwrap(),
        basis: Basis::Measured,
    }));
    (
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0,
        to,
    )
}

/// The volume the triangles enclose, each side of them run back by one other.
fn closed_volume(mesh: &Mesh) -> f64 {
    let mut sides = BTreeMap::new();
    let mut six = 0.0;
    for t in &mesh.triangles {
        for k in 0..3 {
            *sides.entry((t[k], t[(k + 1) % 3])).or_insert(0) += 1;
        }
        let [a, b, c] = t.map(|i| mesh.positions[i as usize].to_vec());
        six += a.dot(b.cross(c));
    }
    let run_back = |(&(a, b), &n): (&(u32, u32), &i32)| n == 1 && sides.contains_key(&(b, a));
    assert!(sides.iter().all(run_back), "open");
    six / 6.0
}

/// A corner 0.2 mm off its arc's start, at a chord of 0.01: the mesh, plain and with shaped triangles, is
/// closed and has the corner itself. It takes off or adds less than the gap over the whole surface.
#[test]
fn a_corner_held_by_its_accuracy_is_meshed_closed() {
    let doc = Document::default();
    let (body, corner) = short(&half_round(), 0.05);
    let plain = TessSpec::new(Length::from_mm(0.01), doc.resolution()).unwrap();
    let shaped = plain.clone().with_min_angle(25.0_f64.to_radians()).unwrap();
    // Two half discs, the round wall and the flat one.
    let surface = 16.0 * PI + 20.0 * PI + 40.0;
    for spec in [plain, shaped] {
        let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(mesh.positions.contains(&corner));
        let off = closed_volume(&mesh) - 40.0 * PI;
        assert!(off.abs() < 0.21 * surface, "{off}");
    }
}
