// Written for solidcorex. Apache-2.0.
//! Truth tests for the map between two frames and for a translation's inverse (research 81
//! §44, TP-geom-d). The pin's `Axis2Placement::from_to` has no function of its own here: the
//! map taking one frame onto another is `G.to_affine() * F.to_affine().inverse()`, and what
//! must hold of it is what a frame-to-frame map means. No number is read from the pin.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

fn near(a: Point3, b: Point3, tol: f64) -> bool {
    (a - b).length() <= tol
}

/// The map from frame `f` to frame `g`.
fn from_to(f: &Frame, g: &Frame) -> Affine {
    g.to_affine() * f.to_affine().inverse().unwrap()
}

/// A point at coordinates `(a, b, c)` of a frame is at `origin + a x + b y + c z`. The map
/// from `f` to `g` sends the world place of coordinates `(a, b, c)` in `f` to the world place
/// of the same coordinates in `g`, sends `f`'s origin to `g`'s, is rigid (both frames are
/// right-handed and orthonormal), and its inverse is the map from `g` to `f`.
#[test]
fn the_map_from_one_frame_to_another_keeps_every_coordinate() {
    let frames = [
        // a frame turned a quarter about z and moved: x -> y, y -> -x
        Frame::new(Point3::new(1.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Frame::new(Point3::new(0.0, 5.0, 0.0), Vec3::Z, Vec3::Y).unwrap(),
        Frame::new(
            Point3::new(-2.0, 3.0, 7.0),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::X,
        )
        .unwrap(),
        Frame::new(
            Point3::new(4.0, -1.0, 0.5),
            Vec3::new(-1.0, 0.0, 1.0),
            Vec3::Y,
        )
        .unwrap(),
        Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, -1.0), Vec3::X).unwrap(),
    ];
    let coordinates = [
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (0.0, 2.5, 0.0),
        (0.0, 0.0, -3.0),
        (2.0, -7.0, 4.5),
    ];
    for f in &frames {
        for g in &frames {
            let m = from_to(f, g);
            assert!(m.is_rigid(1e-12));
            assert!(near(m.apply(f.origin()), g.origin(), 1e-12));
            let place = |h: &Frame, (a, b, c): (f64, f64, f64)| {
                h.origin() + h.x().as_vec() * a + h.y().as_vec() * b + h.z().as_vec() * c
            };
            for c in coordinates {
                assert!(near(m.apply(place(f, c)), place(g, c), 1e-12), "{c:?}");
            }
            // the axes go to the axes
            assert!((m.apply_vec(f.x().as_vec()) - g.x().as_vec()).length() <= 1e-12);
            assert!((m.apply_vec(f.z().as_vec()) - g.z().as_vec()).length() <= 1e-12);
            // and back
            let back = from_to(g, f);
            for c in coordinates {
                let p = place(f, c);
                assert!(near(back.apply(m.apply(p)), p, 1e-12));
            }
        }
    }
    // A frame to itself is the identity map.
    for f in &frames {
        let m = from_to(f, f);
        for c in coordinates {
            let p = f.origin() + f.x().as_vec() * c.0 + f.y().as_vec() * c.1 + f.z().as_vec() * c.2;
            assert!(near(m.apply(p), p, 1e-12));
        }
    }
}

/// A translation by `t` has the translation by `-t` for its inverse, and the two compose to
/// the identity exactly (adding and subtracting one number is exact when the sum is, and a
/// zero is written where the other row of the matrix has none).
#[test]
fn a_translations_inverse_is_the_opposite_translation_exactly() {
    for t in [
        Vec3::new(2.0, -3.0, 0.5),
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(1e6, -1e-6, 0.25),
        Vec3::new(-0.125, 4.0, 1024.0),
    ] {
        let m = Affine::translation(t);
        let inv = m.inverse().unwrap();
        assert_eq!(inv, Affine::translation(-t), "{t:?}");
        assert_eq!(m * inv, Affine::IDENTITY, "{t:?}");
        assert_eq!(inv * m, Affine::IDENTITY, "{t:?}");
        let p = Point3::new(1.5, -2.0, 8.0);
        assert_eq!(inv.apply(m.apply(p)), p);
    }
}
