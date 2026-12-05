// Written for solidcorex. Apache-2.0.
//! `PathSeg::of_segment` carries a sketch's hyperbola arc and Bezier past degree 3 onto its
//! plane as the same curve (area-sweep-surf3 slice 2: the pin's `PathSeg::Curve` holds its
//! `Seg2::Conic` and `Seg2::Bezier` as they are).

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::PathSeg;
use scx_planar::Segment;

fn frame() -> Frame {
    Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap()
}

fn placed(f: &Frame, q: Point2) -> Point3 {
    f.origin() + f.x().as_vec() * q.x + f.y().as_vec() * q.y
}

fn same_curve(s: Segment) {
    let f = frame();
    let Some(PathSeg::Bezier(b)) = PathSeg::of_segment(&f, &s) else {
        panic!("{s:?}")
    };
    for t in [0.0, 0.2, 0.5, 0.75, 1.0] {
        let got = b.point(t).unwrap();
        let want = placed(&f, s.point_at(t));
        assert!((got - want).length() < 1e-12, "{t}: {got:?} vs {want:?}");
    }
}

#[test]
fn a_hyperbola_arc_and_a_bezier_carry_onto_their_plane() {
    same_curve(
        Segment::hyperbola(
            Point2::new(3.0, 0.0),
            Point2::new(3.0, 1.0),
            Point2::new(0.0, 1.0),
            2.0,
        )
        .unwrap(),
    );
    same_curve(
        Segment::bezier(&[
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 2.0),
            Point2::new(2.0, 3.0),
            Point2::new(3.0, 3.0),
            Point2::new(4.0, 2.0),
            Point2::new(5.0, 0.0),
        ])
        .unwrap(),
    );
}
