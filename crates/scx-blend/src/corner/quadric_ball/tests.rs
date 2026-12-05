// Written for solidcorex. Apache-2.0.
//! The ball's centre about the corner's vertex, on faces set by hand.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::{Quadric, centre};
use scx_num::vector3d::Vec3;

fn sq(x: f64) -> f64 {
    x * x
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn plane(n: Vec3) -> Quadric {
    Quadric::Plane {
        o: v(0.0, 0.0, 0.0),
        n: n.normalized().unwrap().as_vec(),
    }
}

/// The vertex is on a cylinder of radius 5, a cone of half slope 3/4 and a sphere of 5.
fn rounds() -> [Quadric; 3] {
    [
        Quadric::Round {
            o: v(-3.0, -4.0, 7.0),
            z: v(0.0, 0.0, 1.0),
            r: 5.0,
            k: 0.0,
            sign: 1.0,
        },
        Quadric::Round {
            o: v(0.0, -5.0, -4.0),
            z: v(0.0, 0.0, 1.0),
            r: 2.0,
            k: 0.75,
            sign: -1.0,
        },
        Quadric::Sphere {
            o: v(0.0, 3.0, 4.0),
            r: 5.0,
            sign: 1.0,
        },
    ]
}

/// An offset by `d` is `d` along the normal, and has the same normal there.
#[test]
fn an_offset_is_along_the_normal() {
    let o = v(0.0, 0.0, 0.0);
    let all = rounds().into_iter().chain([plane(v(1.0, 2.0, 3.0))]);
    for q in all {
        assert!(q.form([0.0_f64; 3]).0.abs() < 1e-12, "{q:?}");
        let n = q.normal(o).unwrap();
        for d in [1.5, -1.5] {
            let (at, off) = (o + n * d, q.offset(d));
            assert!(off.form([at.x, at.y, at.z]).0.abs() < 1e-12, "{q:?} {d}");
            assert!((off.normal(at).unwrap() - n).length() < 1e-14, "{q:?} {d}");
        }
    }
}

/// With two planes, one and none, the centre is at `d` from each of the three.
#[test]
fn the_centre_is_on_the_three_offsets() {
    let [a, b, c] = rounds();
    let (x, z) = (plane(v(1.0, 0.1, 0.0)), plane(v(0.0, 0.2, 1.0)));
    for of in [
        [x, z, a],
        [x, b, z],
        [c, x, z],
        [z, a, c],
        [b, c, x],
        [a, b, c],
        [x, z, plane(v(0.1, 1.0, 0.0))],
    ] {
        for d in [0.05, -0.05] {
            let off = of.map(|q| q.offset(d));
            let Some(at) = centre(&off) else {
                panic!("{of:?} {d}");
            };
            assert!(at.length() < 3.0, "{of:?} {d}: {at:?}");
            for (q, o) in of.iter().zip(off) {
                let foot = at - o.normal(at).unwrap() * d;
                let far = q.form([foot.x, foot.y, foot.z]).0;
                assert!(far.abs() < 1e-11, "{of:?} {d}: {far}");
            }
        }
    }
}

/// Where the offsets do not meet, or touch, there is no centre to prove.
#[test]
fn offsets_that_do_not_meet_or_only_touch_have_no_centre() {
    let ball = |x: f64| Quadric::Sphere {
        o: v(x, 0.0, 0.0),
        r: 1.0,
        sign: 1.0,
    };
    let z = plane(v(0.0, 0.0, 1.0));
    // the spheres' plane section is apart, touching, and crossing at y = +-0.6
    assert!(centre(&[z, ball(-1.5), ball(1.5)]).is_none());
    assert!(centre(&[z, ball(-1.0), ball(1.0)]).is_none());
    let lifted = |y: f64| {
        [-0.8, 0.8].map(|x| Quadric::Sphere {
            o: v(x, y, 0.0),
            r: 1.0,
            sign: 1.0,
        })
    };
    let [p, q] = lifted(0.5);
    let at = centre(&[z, p, q]).unwrap();
    assert!((at - v(0.0, -0.1, 0.0)).length() < 1e-12, "{at:?}");
    // two planes whose line misses the sphere
    let y = Quadric::Plane {
        o: v(0.0, 1.5, 0.0),
        n: v(0.0, 1.0, 0.0),
    };
    assert!(centre(&[z, y, ball(0.0)]).is_none());
}

/// On its axis, its centre and a cone's other nappe a surface has no normal to go along.
#[test]
fn no_normal_on_the_axis_or_the_other_nappe() {
    let [a, b, c] = rounds();
    assert!(a.normal(v(-3.0, -4.0, 1.0)).is_none());
    assert!(c.normal(v(0.0, 3.0, 4.0)).is_none());
    assert!(b.normal(v(1.0, -5.0, -7.0)).is_none());
    assert!(b.normal(v(1.0, -5.0, -6.0)).is_some());
}

/// The torus about z through (0, 0, 0.5), radii 1 and 0.6, about its point `at` on the box's
/// corner line x = y = 1 (row `PF1144`): the ball of radius `r` inside both planes x = 1,
/// y = 1 and the tube has its centre at `(1 - r, 1 - r, 0.5 - d)`,
/// `d = sqrt((0.6 - r)^2 - (sqrt(2) (1 - r) - 1)^2)` (the pin's #20314 closed form), and
/// its feet on the three faces.
#[test]
fn a_torus_corner_s_centre_is_the_closed_form() {
    use super::Support;
    let s2 = 2.0_f64.sqrt();
    let z0 = 0.5 - (0.36 - sq(s2 - 1.0)).sqrt();
    let at = v(1.0, 1.0, z0);
    let torus = Support::Torus {
        o: v(0.0, 0.0, 0.5) - at,
        z: v(0.0, 0.0, 1.0),
        major: 1.0,
        minor: 0.6,
        sign: 1.0,
    };
    assert!(torus.form([0.0_f64; 3]).0.abs() < 1e-12);
    let faces = [
        Support::Quadric(plane(v(1.0, 0.0, 0.0))),
        Support::Quadric(plane(v(0.0, 1.0, 0.0))),
        torus,
    ];
    for r in [0.05, 0.09, 0.095] {
        let off = faces.map(|f| f.offset(-r));
        let c = super::proved(&off).unwrap();
        let d = (sq(0.6 - r) - sq(s2 * (1.0 - r) - 1.0)).sqrt();
        let want = v(1.0 - r, 1.0 - r, 0.5 - d) - at;
        assert!((c - want).length() < 1e-12, "r {r}: {c:?} against {want:?}");
        // the foot on the tube is r from the centre, along the torus's normal there
        let n = off[2].normal(c).unwrap();
        let foot = c + n * r;
        assert!(
            torus.form([foot.x, foot.y, foot.z]).0.abs() < 1e-12,
            "r {r}"
        );
    }
}
