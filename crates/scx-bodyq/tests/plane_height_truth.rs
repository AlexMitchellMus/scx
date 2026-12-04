// Written for solidcorex. Apache-2.0.
//! The plane-height tests on values that are not finite, and on which corner is off (research
//! 81 §44, TP-geom-d). The pin answers `false` for a value that is not finite; here it is a
//! refusal, so a caller cannot read "not on the plane" out of a NaN. A face is on the plane
//! only when every corner is, whichever corner it is that is off.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

#[path = "along_common/mod.rs"]
mod along_common;

use along_common::doc;
use scx_bodyq::{
    BodyqError, Near, PlaneAt, is_face_on_plane, is_point_on_plane, is_square_plane_at_height,
};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn near(reach: f64) -> Near {
    Near::of(
        doc().resolution(),
        Accuracy::ZERO,
        Accuracy::ZERO,
        mm(reach),
    )
    .unwrap()
}

const BAD: [f64; 3] = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY];

/// Every number the three tests read, made not finite one at a time, is refused: never
/// answered `false`, never `true`.
#[test]
fn a_value_that_is_not_finite_is_refused_wherever_it_is() {
    let n = near(100.0);
    let z = v(0.0, 0.0, 1.0);
    let face = PlaneAt {
        origin: p(1.0, 2.0, 5.0),
        normal: z,
    };
    let ok = |r: Result<bool, BodyqError>| r.unwrap();
    assert!(ok(is_square_plane_at_height(
        &face,
        p(0.0, 0.0, 0.0),
        z,
        mm(5.0),
        &n
    )));
    for bad in BAD {
        // the face's origin, in each coordinate; its normal
        for k in 0..3 {
            let mut o = [1.0, 2.0, 5.0];
            o[k] = bad;
            let f = PlaneAt {
                origin: p(o[0], o[1], o[2]),
                normal: z,
            };
            assert!(is_square_plane_at_height(&f, p(0.0, 0.0, 0.0), z, mm(5.0), &n).is_err());
            let mut nv = [0.0, 0.0, 1.0];
            nv[k] = bad;
            let f = PlaneAt {
                origin: face.origin,
                normal: v(nv[0], nv[1], nv[2]),
            };
            assert!(is_square_plane_at_height(&f, p(0.0, 0.0, 0.0), z, mm(5.0), &n).is_err());
            // the direction and the height
            assert!(
                is_square_plane_at_height(
                    &face,
                    p(0.0, 0.0, 0.0),
                    v(nv[0], nv[1], nv[2]),
                    mm(5.0),
                    &n
                )
                .is_err()
            );
            // a point, a direction, a corner
            let mut q = [3.0, 4.0, 5.0];
            q[k] = bad;
            assert!(is_point_on_plane(p(q[0], q[1], q[2]), z, mm(5.0), &n).is_err());
            assert!(
                is_point_on_plane(p(3.0, 4.0, 5.0), v(nv[0], nv[1], nv[2]), mm(5.0), &n).is_err()
            );
            let corners = [p(0.0, 0.0, 5.0), p(q[0], q[1], q[2]), p(9.0, 9.0, 5.0)];
            assert!(is_face_on_plane(z, &corners, z, mm(5.0), &n).is_err());
            assert!(
                is_face_on_plane(v(nv[0], nv[1], nv[2]), &corners[..1], z, mm(5.0), &n).is_err()
            );
        }
        assert!(is_square_plane_at_height(&face, p(0.0, 0.0, 0.0), z, mm(bad), &n).is_err());
        assert!(is_point_on_plane(p(3.0, 4.0, 5.0), z, mm(bad), &n).is_err());
        assert!(is_face_on_plane(z, &[p(0.0, 0.0, 5.0)], z, mm(bad), &n).is_err());
    }
}

/// A point on the plane is within the reach of it on either side alike; a face is on the
/// plane only when every corner is, so lifting any one of its corners, the first or the last,
/// takes it off.
#[test]
fn lifting_any_one_corner_takes_a_face_off_the_plane() {
    let n = near(1000.0);
    let z = v(0.0, 0.0, 1.0);
    for side in [-1.0, 1.0] {
        assert!(is_point_on_plane(p(1.0, 2.0, 10.0 + side * 1e-7), z, mm(10.0), &n).unwrap());
        assert!(!is_point_on_plane(p(1.0, 2.0, 10.0 + side * 0.5), z, mm(10.0), &n).unwrap());
    }
    let flat = [
        p(0.0, 0.0, 10.0),
        p(1000.0, 0.0, 10.0),
        p(1000.0, 1000.0, 10.0),
        p(0.0, 1000.0, 10.0),
    ];
    assert!(is_face_on_plane(z, &flat, z, mm(10.0), &n).unwrap());
    for i in 0..flat.len() {
        for lift in [-0.5, 0.5] {
            let mut c = flat;
            c[i] = p(c[i].x, c[i].y, 10.0 + lift);
            assert!(
                !is_face_on_plane(z, &c, z, mm(10.0), &n).unwrap(),
                "{i} {lift}"
            );
        }
    }
    // the same corners in another order
    let mut rev = flat;
    rev.reverse();
    assert!(is_face_on_plane(z, &rev, z, mm(10.0), &n).unwrap());
}
