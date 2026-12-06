// Written for solidcorex. Apache-2.0.
//! A face read on its surface and trims (PF1397): ported from solidcore 303f928276's
//! `measure.rs` tests `trimmed_face_spans_keep_both_sides_of_a_round_hole` and
//! `trimmed_face_samples_curvature_and_outward_normal_on_a_cylinder`, with the box's
//! rectangular trim, the refusals and a sphere's poles.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;

use along_common::doc;
use scx_bodyq::{BodyqError, BodyqRefusal, trimmed_face};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_testkit::bodies::made::{Hole, block, cylinder, plate, sphere};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn spans(f: &scx_bodyq::TrimmedFace<'_>, u: f64) -> Vec<[f64; 2]> {
    f.v_spans(u, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .iter()
        .map(|s| [s.min(), s.max()])
        .collect()
}

#[test]
fn trimmed_face_spans_keep_both_sides_of_a_round_hole() {
    let hole = Hole {
        centre: [5.0, 5.0],
        radius: 2.0,
    };
    let m = plate(&Frame::WORLD, [10.0, 10.0], mm(1.0), &[hole], &doc()).unwrap();
    let f = trimmed_face(&m.body, m.faces.end).unwrap();
    let b = f.uv_bounds();
    let u = b.mid().x;
    let s = spans(&f, u);
    let [[low, near_hole], [far_hole, high]] = s.as_slice() else {
        panic!("expected two spans, got {s:?}");
    };
    for v in [*near_hole, *far_hole] {
        let x = f.sample(Point2::new(u, v)).unwrap();
        let (dx, dy) = (x.point.x - 5.0, x.point.y - 5.0);
        assert!((dx * dx + dy * dy - 4.0).abs() < 4e-6, "{x:?}");
        assert!((x.point.z - 1.0).abs() < 1e-9, "{x:?}");
        assert!((x.jacobian - 1.0).abs() < 1e-9, "{x:?}");
        assert!(x.normal.unwrap().z > 1.0 - 1e-9, "{x:?}");
    }
    assert!((near_hole - low - 3.0).abs() < 1e-6, "{s:?}");
    assert!((high - far_hole - 3.0).abs() < 1e-6, "{s:?}");
    // Four sides and the hole's circle, three points each.
    let pts = f.boundary_samples(3, &Stop::new()).unwrap();
    assert_eq!(pts.len(), 5 * 3, "{pts:?}");
    // Past the hole, one span across the plate.
    let side = spans(&f, b.min().x + 1.0);
    assert_eq!(side.len(), 1, "{side:?}");
    assert!((side[0][1] - side[0][0] - 10.0).abs() < 1e-9, "{side:?}");
}

#[test]
fn trimmed_face_samples_curvature_and_outward_normal_on_a_cylinder() {
    let m = cylinder(&Frame::WORLD, mm(6.0), mm(4.0), &doc()).unwrap();
    let f = trimmed_face(&m.body, m.faces.wall).unwrap();
    let b = f.uv_bounds();
    let (umin, umax) = (b.min().x, b.max().x);
    for fraction in [0.2, 0.4, 0.6] {
        let u = umin + fraction * (umax - umin);
        let s = spans(&f, u);
        let [[lo, hi]] = s.as_slice() else {
            panic!("expected a single span, got {s:?}");
        };
        let x = f.sample(Point2::new(u, 0.5 * (lo + hi))).unwrap();
        let p = x.point;
        assert!((p.x * p.x + p.y * p.y - 36.0).abs() < 1.2e-8, "{x:?}");
        assert!((p.z - 2.0).abs() < 1e-9, "{x:?}");
        let n = x.normal.unwrap();
        assert!((n.x - p.x / 6.0).abs() < 1e-9, "{x:?}");
        assert!((n.y - p.y / 6.0).abs() < 1e-9, "{x:?}");
        assert!(n.z.abs() < 1e-9, "{x:?}");
        assert!(x.jacobian > 0.0, "{x:?}");
    }
}

#[test]
fn a_rectangular_trim_is_its_whole_box_and_a_bottom_faces_down() {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    let f = trimmed_face(&m.body, m.faces.bottom).unwrap();
    let b = f.uv_bounds();
    let u = b.mid().x;
    assert_eq!(spans(&f, u), vec![[b.min().y, b.max().y]]);
    assert!(spans(&f, b.max().x + 1.0).is_empty());
    let x = f.sample(b.mid()).unwrap();
    assert!(x.normal.unwrap().z < -1.0 + 1e-12, "{x:?}");
    assert!((x.point.z).abs() < 1e-12, "{x:?}");
    let pts = f.boundary_samples(2, &Stop::new()).unwrap();
    assert_eq!(pts.len(), 4 * 2);
    // Each use's samples start where the one before ended: the trims run in their sense.
    for w in pts.chunks(2).collect::<Vec<_>>().windows(2) {
        assert!(w[0][1].distance(w[1][0]) < 1e-12, "{pts:?}");
    }
}

#[test]
fn bad_requests_are_refused() {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    let f = trimmed_face(&m.body, m.faces.top).unwrap();
    for n in [0, 1, 258] {
        assert_eq!(
            f.boundary_samples(n, &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::Items {
                given: usize::from(n)
            }))
        );
    }
    assert_eq!(
        f.v_spans(f64::NAN, &mut Budget::unlimited(), &Stop::new()),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    assert_eq!(
        f.sample(Point2::new(f64::INFINITY, 0.0)),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    let c = cylinder(&Frame::WORLD, mm(6.0), mm(4.0), &doc()).unwrap();
    let wall = trimmed_face(&c.body, c.faces.wall).unwrap();
    // A cylinder's u is periodic; its v is a line: every parameter is in its domain.
    assert!(wall.sample(Point2::new(100.0, -50.0)).is_ok());
    let s = sphere(&Frame::WORLD, mm(3.0), &doc()).unwrap();
    let face = s.faces.face;
    let ball = trimmed_face(&s.body, face).unwrap();
    // Past the sphere's latitude range.
    assert_eq!(
        ball.sample(Point2::new(0.0, 4.0)),
        Err(BodyqError::Refused(BodyqRefusal::OutOfRange))
    );
}

#[test]
fn a_sphere_has_no_area_at_its_poles_and_its_normal_there_points_out() {
    let s = sphere(&Frame::WORLD, mm(3.0), &doc()).unwrap();
    let face = s.faces.face;
    let f = trimmed_face(&s.body, face).unwrap();
    let b = f.uv_bounds();
    for v in [b.min().y, b.max().y] {
        let x = f.sample(Point2::new(b.mid().x, v)).unwrap();
        assert!(x.jacobian.abs() < 1e-12, "{x:?}");
        let n = x.normal.unwrap();
        assert!(
            (n.z.abs() - 1.0).abs() < 1e-12 && n.z * x.point.z > 0.0,
            "{x:?}"
        );
    }
    let s = spans(&f, b.mid().x);
    assert_eq!(s.len(), 1, "{s:?}");
}
