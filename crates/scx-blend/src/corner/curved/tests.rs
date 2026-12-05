// Written for solidcorex. Apache-2.0.
//! The faces' distance fields.

use super::*;

/// The gradient is the distance's: by central differences on a plane, a cylinder, a cone
/// (both signs) and a sphere, at points off each surface, to 1e-8; on a cone off its surface
/// it is not the implicit form's normal there.
#[test]
fn the_gradient_is_the_distance_s() {
    let (o, z) = (Vec3::new(0.5, -0.25, 1.0), Vec3::new(0.0, 0.6, 0.8));
    let forms = [
        Quadric::Plane {
            o,
            n: Vec3::new(0.0, 0.0, 1.0),
        },
        Quadric::Round {
            o,
            z,
            r: 5.0,
            k: 0.0,
            sign: -1.0,
        },
        Quadric::Round {
            o,
            z,
            r: 4.0,
            k: 1.0,
            sign: -1.0,
        },
        Quadric::Round {
            o,
            z,
            r: 4.0,
            k: -0.5,
            sign: 1.0,
        },
        Quadric::Sphere {
            o,
            r: 5.0,
            sign: 1.0,
        },
    ];
    let h = 1e-5;
    for (i, q) in forms.iter().enumerate() {
        for x in [
            Vec3::new(6.0, 1.0, 2.0),
            Vec3::new(3.5, 0.5, 2.5),
            Vec3::new(-2.0, 5.0, 0.5),
        ] {
            let g = gradient(q, x).unwrap();
            assert!((g.length() - 1.0).abs() < 1e-12, "{i}");
            let d = |e: Vec3| (distance(q, x + e * h) - distance(q, x - e * h)) / (2.0 * h);
            let fd = Vec3::new(
                d(Vec3::new(1.0, 0.0, 0.0)),
                d(Vec3::new(0.0, 1.0, 0.0)),
                d(Vec3::new(0.0, 0.0, 1.0)),
            );
            assert!((g - fd).length() < 1e-8, "{i} {x:?}: {g:?} {fd:?}");
        }
    }
    // on the cone, 1 off its surface: the implicit form's normal is not the gradient
    let cone = forms[2];
    let x = Vec3::new(0.5, -0.25, 1.0) + Vec3::new(1.0, 0.0, 0.0) * 5.0;
    let (g, n) = (gradient(&cone, x).unwrap(), cone.normal(x).unwrap());
    assert!(distance(&cone, x).abs() > 0.1);
    assert!((g - n).length() > 1e-3, "{g:?} {n:?}");
}

/// `H a` and its turn are the distance's second and third derivatives: by central
/// differences of the gradient and of `H a`, to 1e-7, on each kind of face.
#[test]
fn the_hessian_and_its_turn_are_the_distance_s() {
    let (o, z) = (Vec3::new(0.5, -0.25, 1.0), Vec3::new(0.0, 0.6, 0.8));
    let forms = [
        Quadric::Plane {
            o,
            n: Vec3::new(0.0, 0.0, 1.0),
        },
        Quadric::Round {
            o,
            z,
            r: 5.0,
            k: 0.0,
            sign: 1.0,
        },
        Quadric::Round {
            o,
            z,
            r: 4.0,
            k: 1.0,
            sign: -1.0,
        },
        Quadric::Sphere {
            o,
            r: 5.0,
            sign: -1.0,
        },
    ];
    let (a, b) = (Vec3::new(0.3, -0.7, 0.2), Vec3::new(-0.4, 0.1, 0.9));
    let h = 1e-5;
    for (i, q) in forms.iter().enumerate() {
        for x in [Vec3::new(6.0, 1.0, 2.0), Vec3::new(-2.0, 5.0, 0.5)] {
            let fd =
                (gradient(q, x + a * h).unwrap() - gradient(q, x - a * h).unwrap()) * (0.5 / h);
            let ha = hessian_times(q, x, a).unwrap();
            assert!((ha - fd).length() < 1e-7, "{i}: {ha:?} {fd:?}");
            let fd = (hessian_times(q, x + b * h, a).unwrap()
                - hessian_times(q, x - b * h, a).unwrap())
                * (0.5 / h);
            let t = hessian_turn(q, x, a, b).unwrap();
            assert!((t - fd).length() < 1e-7, "{i}: {t:?} {fd:?}");
        }
    }
}

/// At a convex corner of a plane `z = 0` over a cone about `z` (radius `5 + z / 2`, the
/// material inside both), the round along their circle set back 1 has its ball's feet on
/// both faces, to 1e-9: each foot is the centre less its distance along the distance's
/// gradient. Taken along the implicit form's normal (before 4c-6) the cone's foot missed
/// the cone by about `r (1 - cos a)`, some 7e-4 here.
#[test]
fn a_round_s_feet_on_a_cone_lie_on_it() {
    use scx_curve::Circle;
    use scx_num::frame::{Frame, Sense};
    let at = Point3::new(5.0, 0.0, 0.0);
    let o = Point3::ORIGIN - at;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let plane = Quadric::Plane { o, n: z };
    let cone = Quadric::Round {
        o,
        z,
        r: 5.0,
        k: 0.5,
        sign: 1.0,
    };
    let frame = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let circle = Circle::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
    let ring = Ring {
        at,
        sides: vec![
            Side {
                id: FaceId::from_raw(0),
                form: plane,
            },
            Side {
                id: FaceId::from_raw(1),
                form: cone,
            },
        ],
        rounds: vec![Round {
            edge: EdgeId::from_raw(0),
            faces: [0, 1],
            radius: 0.5,
            curve: Curve::Circle(circle),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
            forward: true,
        }],
        s: 1.0,
    };
    let (centre, _, feet, _, _) = ring.end_at(0, 1.0, 1e-9).unwrap();
    for q in [&plane, &cone] {
        assert!((distance(q, centre) + 0.5).abs() < 1e-12);
    }
    for (q, foot) in [&plane, &cone].into_iter().zip(feet) {
        assert!(
            distance(q, foot).abs() < 1e-9,
            "{q:?}: {}",
            distance(q, foot)
        );
    }
}
