// Written for solidcorex. Apache-2.0.
//! Frames along a NURBS trajectory against closed forms: on a circle the carried normal is the
//! screw frame's, the closed frame meets itself, and the frame's rate is its derivative.

use core::f64::consts::{FRAC_1_SQRT_2, TAU};

use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use super::{
    CurveFrameError, FrameRate, Neighbours, NormalSource, SweepMotion, cross_tangent, curve_frames,
    frame_rate,
};
use crate::frames::{Path, Piece, Stop, frames};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn v(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// The circle of radius `r` about z through the origin, rational quadratic on nine points.
fn circle(r: f64) -> NurbsCurve<3> {
    let s = FRAC_1_SQRT_2;
    let xy = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        xy.iter().map(|[x, y]| [r * x, r * y, 0.0]).collect(),
        Some(vec![1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0]),
    )
    .unwrap()
}

/// A cubic loop out of plane, closed with one tangent at the seam.
fn loop_curve() -> NurbsCurve<3> {
    let p0 = [2.0, 0.0, 0.0];
    let p1 = [2.0, 1.0, 0.6];
    let points = vec![
        p0,
        p1,
        [0.5, 2.5, 1.2],
        [-2.0, 1.5, -0.4],
        [-2.0, -1.5, 0.8],
        [0.5, -2.5, -1.0],
        [
            2.0 * p0[0] - p1[0],
            2.0 * p0[1] - p1[1],
            2.0 * p0[2] - p1[2],
        ],
        p0,
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.0, 1.0, 1.0];
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

fn line() -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [3.0, 1.0, 2.0]],
        None,
    )
    .unwrap()
}

fn spaced(n: u32, lo: f64, hi: f64) -> Vec<f64> {
    (0..=n)
        .map(|i| lo + (hi - lo) * f64::from(i) / f64::from(n))
        .collect()
}

fn close(a: Vec3, b: Vec3, tol: f64) -> bool {
    (a - b).length() <= tol
}

#[test]
fn frames_on_a_circle_are_the_screw_frames() {
    let r = 2.0;
    let c = circle(r);
    let arc = Piece::Arc {
        centre: Point3::new(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        start: Point3::new(r, 0.0, 0.0),
        angle: TAU * 0.999,
    };
    let path = Path::new(&[arc], res()).unwrap();
    let at = spaced(40, 0.0, 0.99);
    for start in [Vec3::Z, Vec3::X, Vec3::new(1.0, 0.0, 1.0)] {
        let f = curve_frames(&c, start, &at, res()).unwrap();
        assert!(!f.closed);
        assert_eq!(
            f.basis,
            Basis::Sampled {
                owed: Owed::SpineFrame
            }
        );
        let n0 = f.stations.first().unwrap().normal.as_vec();
        for s in &f.stations {
            let angle = fmath::atan2(s.at.y, s.at.x).rem_euclid(TAU);
            let [screw] = frames(&path, &[Stop::At(angle / (TAU * 0.999))]).unwrap()[..] else {
                panic!()
            };
            assert!(close(s.tangent.as_vec(), screw.tangent.as_vec(), 1e-12));
            assert!(
                close(s.normal.as_vec(), screw.turn.apply(n0), 1e-12),
                "{}",
                s.param
            );
            assert!(s.normal.as_vec().dot(s.tangent.as_vec()).abs() < 1e-14);
        }
    }
}

#[test]
fn the_whole_circle_closes_on_itself() {
    let f = curve_frames(
        &circle(1.0),
        Vec3::new(1.0, 0.0, 1.0),
        &spaced(16, 0.0, 1.0),
        res(),
    )
    .unwrap();
    assert!(f.closed);
    let (a, b) = (f.stations.first().unwrap(), f.stations.last().unwrap());
    assert_eq!(a.normal, b.normal);
}

#[test]
fn a_loop_out_of_plane_spreads_its_closing_angle() {
    let c = loop_curve();
    let at = spaced(64, 0.0, 1.0);
    let open = curve_frames(&c, Vec3::Z, &at[..64], res()).unwrap();
    assert!(!open.closed);
    let f = curve_frames(&c, Vec3::Z, &at, res()).unwrap();
    assert!(f.closed);
    let first = f.stations.first().unwrap();
    assert_eq!(f.stations.last().unwrap().normal, first.normal);
    // The carried normal before the spread misses the first: there was an angle to spread.
    let before = open.stations.last().unwrap();
    let [p, d] = c.derivs::<2>(1.0, Approach::Above).unwrap();
    let carried = crate::frames::reflect(
        before.normal.as_vec(),
        before.at,
        before.tangent.as_vec(),
        Point3::new(p[0], p[1], p[2]),
        v(d).normalized().unwrap().as_vec(),
    )
    .unwrap();
    let gap = (carried - first.normal.as_vec()).length();
    assert!(gap > 1e-3, "{gap}");
    // Spread evenly: neighbouring normals never jump, every normal square to its tangent.
    for w in f.stations.windows(2) {
        let [a, b] = w else { panic!() };
        assert!((a.normal.as_vec() - b.normal.as_vec()).length() < 0.25);
        assert!(b.normal.as_vec().dot(b.tangent.as_vec()).abs() < 1e-14);
    }
}

#[test]
fn normals_on_a_line_stay_constant() {
    // The pin's `b_vectors_on_a_line_stay_constant`.
    let n = Vec3::new(1.0, -3.0, 0.0);
    let f = curve_frames(&line(), n, &spaced(5, 0.0, 1.0), res()).unwrap();
    let n0 = f.stations.first().unwrap().normal;
    assert!(n0.as_vec().dot(n).abs() > 0.99 * n.length());
    for s in &f.stations {
        assert!(close(s.normal.as_vec(), n0.as_vec(), 1e-15));
    }
}

#[test]
fn refusals() {
    let c = line();
    let r = res();
    assert_eq!(
        curve_frames(&c, Vec3::Z, &[], r).unwrap_err(),
        CurveFrameError::Parameters { index: 0 }
    );
    assert_eq!(
        curve_frames(&c, Vec3::Z, &[0.0, 0.5, 0.5], r).unwrap_err(),
        CurveFrameError::Parameters { index: 2 }
    );
    assert_eq!(
        curve_frames(&c, Vec3::Z, &[0.0, f64::NAN], r).unwrap_err(),
        CurveFrameError::Parameters { index: 1 }
    );
    assert_eq!(
        curve_frames(&c, Vec3::Z, &[0.0, 1.5], r).unwrap_err(),
        CurveFrameError::Outside { at: 1.5 }
    );
    assert_eq!(
        curve_frames(&c, Vec3::new(3.0, 1.0, 2.0), &[0.0, 1.0], r).unwrap_err(),
        CurveFrameError::Normal
    );
    assert_eq!(
        frame_rate(&c, 0.5, NormalSource::Up(Vec3::new(6.0, 2.0, 4.0))).unwrap_err(),
        CurveFrameError::NoNormal
    );
    let z = Vec3::Z;
    assert_eq!(
        frame_rate(
            &c,
            0.5,
            NormalSource::Samples {
                z,
                near: Neighbours::Before((z, 0.5))
            }
        )
        .unwrap_err(),
        CurveFrameError::Neighbour
    );
    assert_eq!(CurveFrameError::Neighbour.name(), "curve_frame_neighbour");
    // The pin's `rotation_rate_requires_neighbours`: one neighbour after, z constant.
    let x = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.0; 3], [1.0, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let r = frame_rate(
        &x,
        0.5,
        NormalSource::Samples {
            z,
            near: Neighbours::After((z, 0.6)),
        },
    )
    .unwrap();
    assert_eq!(r.rate[2], Vec3::new(0.0, 0.0, 0.0));
}

/// The central difference of the frame at `u`.
fn difference(f: impl Fn(f64) -> FrameRate, u: f64) -> [Vec3; 3] {
    let h = 1e-5;
    let (a, b) = (f(u + h).frame, f(u - h).frame);
    core::array::from_fn(|k| (a[k] - b[k]) * (0.5 / h))
}

#[test]
fn the_upright_rate_is_the_frames_derivative() {
    // The pin's test on a loop out of plane, up = z.
    let c = loop_curve();
    for u in [0.1, 0.33, 0.5, 0.71, 0.9] {
        let rate = frame_rate(&c, u, NormalSource::Up(Vec3::Z)).unwrap();
        let fd = difference(|w| frame_rate(&c, w, NormalSource::Up(Vec3::Z)).unwrap(), u);
        let [x, y, z] = rate.frame;
        assert!(x.dot(y).abs() < 1e-14 && y.dot(z).abs() < 1e-14 && z.dot(x).abs() < 1e-14);
        for (a, b) in rate.rate.iter().zip(fd) {
            assert!(close(*a, b, 1e-5), "{u}: {a:?} {b:?}");
        }
    }
}

#[test]
fn the_curve_sourced_rate_is_the_frames_derivative() {
    let c = loop_curve();
    let zc = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.2, 0.0, 1.0], [0.0, 0.5, 2.0], [-0.3, 0.1, 1.0]],
        None,
    )
    .unwrap();
    for u in [0.25, 0.5, 0.85] {
        let rate = frame_rate(&c, u, NormalSource::Curve(&zc)).unwrap();
        let fd = difference(|w| frame_rate(&c, w, NormalSource::Curve(&zc)).unwrap(), u);
        for (a, b) in rate.rate.iter().zip(fd) {
            assert!(close(*a, b, 1e-5), "{u} {a:?} {b:?}");
        }
    }
}

#[test]
fn the_rotation_minimising_rate_is_the_carried_frames_derivative() {
    let c = loop_curve();
    let (u, h) = (0.45, 1e-4);
    let at = [0.0, 0.1, 0.2, 0.3, u - h, u, u + h];
    let f = curve_frames(&c, Vec3::Z, &at, res()).unwrap();
    let [.., before, mid, after] = &f.stations[..] else {
        panic!()
    };
    let z = mid.normal.as_vec();
    let rate = frame_rate(&c, u, NormalSource::RotationMinimising(z)).unwrap();
    let fd = (after.normal.as_vec() - before.normal.as_vec()) * (0.5 / h);
    assert!(close(rate.rate[2], fd, 1e-5), "{:?} {fd:?}", rate.rate[2]);
    // The sampled source with both neighbours is the same central difference.
    let near = Neighbours::Both(
        (after.normal.as_vec(), u + h),
        (before.normal.as_vec(), u - h),
    );
    let sampled = frame_rate(&c, u, NormalSource::Samples { z, near }).unwrap();
    assert!(close(sampled.rate[2], fd, 1e-12));
}

#[test]
fn the_cross_tangent_is_the_sections_affine_image() {
    let c = loop_curve();
    let section = circle(0.5);
    let frame = frame_rate(&c, 0.3, NormalSource::Up(Vec3::Z)).unwrap();
    let [_, d] = c.derivs::<2>(0.3, Approach::Above).unwrap();
    let motion = SweepMotion {
        velocity: v(d),
        frame,
        scale: [1.0, 2.0, 0.5],
        scale_rate: [0.0, -1.0, 3.0],
    };
    let ct = cross_tangent(&section, &motion).unwrap();
    assert_eq!(ct.weights(), section.weights());
    for u in spaced(20, 0.0, 1.0) {
        let p = section.point(u, Approach::Above).unwrap();
        let want = motion.cross_tangent_at(p);
        // The row by hand: T' + sum_j (s_j f_j' + s_j' f_j) p_j.
        let mut hand = v(d);
        for j in 0..3 {
            hand +=
                (frame.rate[j] * motion.scale[j] + frame.frame[j] * motion.scale_rate[j]) * p[j];
        }
        assert!(close(want, hand, 1e-13));
        assert!(
            close(v(ct.point(u, Approach::Above).unwrap()), want, 1e-12),
            "{u}"
        );
    }
}

/// The sweep `S(u, v) = T(v) + M(v) C(u)` at one point, the frame the upright source's and the
/// scales polynomials in `v`: the surface the cross tangent is the `v`-derivative of.
fn swept(c: &NurbsCurve<3>, section: &NurbsCurve<3>, u: f64, v: f64) -> Vec3 {
    let frame = frame_rate(c, v, NormalSource::Up(Vec3::Z)).unwrap().frame;
    let scale = scales(v).0;
    let p = section.point(u, Approach::Above).unwrap();
    let [t, ..] = c.derivs::<1>(v, Approach::Above).unwrap();
    let mut s = self::v(t);
    for j in 0..3 {
        s += frame[j] * (scale[j] * p[j]);
    }
    s
}

/// The scales of the frame's axes and their derivatives at `v`.
fn scales(v: f64) -> ([f64; 3], [f64; 3]) {
    (
        [1.0 + 0.5 * v, 2.0 - v * v, 0.5 + 3.0 * v],
        [0.5, -2.0 * v, 3.0],
    )
}

#[test]
fn the_cross_tangent_is_the_swept_surfaces_derivative() {
    // TG6 (parameters off the path's knots, where T''' jumps and a difference of the frame is first order): the cross tangent against central differences of a surface built from the same
    // motion, the section rational (the circle) and the path out of plane.
    let c = loop_curve();
    let section = circle(0.5);
    let h = 1e-5;
    for v0 in [0.12, 0.33, 0.5, 0.71, 0.9] {
        let frame = frame_rate(&c, v0, NormalSource::Up(Vec3::Z)).unwrap();
        let [_, d] = c.derivs::<2>(v0, Approach::Above).unwrap();
        let (scale, scale_rate) = scales(v0);
        let motion = SweepMotion {
            velocity: v(d),
            frame,
            scale,
            scale_rate,
        };
        let ct = cross_tangent(&section, &motion).unwrap();
        for u in spaced(16, 0.0, 1.0) {
            let fd = (swept(&c, &section, u, v0 + h) - swept(&c, &section, u, v0 - h)) * (0.5 / h);
            let p = section.point(u, Approach::Above).unwrap();
            assert!(
                close(motion.cross_tangent_at(p), fd, 1e-6),
                "{v0} {u} {:?} {fd:?}",
                motion.cross_tangent_at(p)
            );
            assert!(
                close(v(ct.point(u, Approach::Above).unwrap()), fd, 1e-6),
                "{v0} {u}"
            );
        }
    }
}

/// A helix `(r cos t, r sin t, p t)` on `[0, 2]` through 61 points of degree 7: its parameter is
/// the closed form's to about 1e-9.
fn helix_curve(r: f64, p: f64) -> NurbsCurve<3> {
    let t = spaced(60, 0.0, 2.0);
    let pts: Vec<[f64; 3]> = t
        .iter()
        .map(|&t| [r * fmath::cos(t), r * fmath::sin(t), p * t])
        .collect();
    interpolate(&pts, &t, 7, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap()
}

/// The rotation-minimising normal of the helix `(r cos t, r sin t, p t)` that starts as the
/// principal normal: `z = cos(phi) N + sin(phi) B`, `phi = -p t / L`, `L = sqrt(r^2 + p^2)`
/// (the frame turns against the torsion, which is what keeps it from turning about the tangent).
fn helix_z(r: f64, p: f64, t: f64) -> Vec3 {
    let l = scx_num::vector3d::sqrt(r * r + p * p);
    let x = Vec3::new(-r * fmath::sin(t), r * fmath::cos(t), p) * (1.0 / l);
    let n = Vec3::new(-fmath::cos(t), -fmath::sin(t), 0.0);
    let phi = -p * t / l;
    n * fmath::cos(phi) + x.cross(n) * fmath::sin(phi)
}

#[test]
fn the_rotation_minimising_rate_on_a_helix_is_the_closed_form_frames() {
    // TG7. The closed form's own derivative is the principal part of the helix's frame: dz/dt
    // = -(r / L) cos(phi) x, and dx/dt = (-r cos t, -r sin t, 0) / L.
    let (r, p) = (2.0, 0.7);
    let l = scx_num::vector3d::sqrt(r * r + p * p);
    let c = helix_curve(r, p);
    for t in [0.2, 0.7, 1.1, 1.6, 1.9] {
        let z = helix_z(r, p, t);
        let rate = frame_rate(&c, t, NormalSource::RotationMinimising(z)).unwrap();
        let x = Vec3::new(-r * fmath::sin(t), r * fmath::cos(t), p) * (1.0 / l);
        let phi = -p * t / l;
        let want_dz = x * (-(r / l) * fmath::cos(phi));
        let want_dx = Vec3::new(-r * fmath::cos(t), -r * fmath::sin(t), 0.0) * (1.0 / l);
        assert!(close(rate.frame[0], x, 1e-7), "{t}");
        assert!(close(rate.rate[0], want_dx, 1e-5), "{t}");
        assert!(
            close(rate.rate[2], want_dz, 1e-5),
            "{t}: {:?}",
            rate.rate[2]
        );
        assert!(close(rate.frame[1], z.cross(x), 1e-7), "{t}");
        // And the closed form's derivative is a central difference of its own z.
        let h = 1e-6;
        let fd = (helix_z(r, p, t + h) - helix_z(r, p, t - h)) * (0.5 / h);
        assert!(close(want_dz, fd, 1e-8), "{t}");
    }
}

#[test]
fn carried_rotation_minimising_normals_on_a_helix_meet_the_closed_form() {
    // TG7: curve_frames from the closed form's start, against the closed form along the helix.
    let (r, p) = (2.0, 0.7);
    let c = helix_curve(r, p);
    let at = spaced(40, 0.0, 2.0);
    let f = curve_frames(&c, helix_z(r, p, 0.0), &at, res()).unwrap();
    for s in &f.stations {
        let want = helix_z(r, p, s.param);
        assert!(close(s.normal.as_vec(), want, 1e-5), "{}", s.param);
    }
}

/// A closed square of side 2 as a degree-1 curve: one point at the seam, two tangents there.
fn square() -> NurbsCurve<3> {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 2.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
        None,
    )
    .unwrap()
}

/// TG5 (#18117): the closing angle is spread only where the curve closes by every test, so a
/// closed rational circle whose stations stop short of an end, a closed curve with two
/// tangents at the seam, an open curve, and two stations alone all stay open.
#[test]
fn a_closed_curve_is_closed_only_when_all_its_conditions_hold() {
    let c = circle(1.0);
    let n = Vec3::new(1.0, 0.0, 1.0);
    let whole = curve_frames(&c, n, &spaced(16, 0.0, 1.0), res()).unwrap();
    assert!(whole.closed);
    // Stations short of the last end, or starting after the first, do not cover the domain.
    for at in [
        spaced(16, 0.0, 0.999),
        spaced(16, 0.001, 1.0),
        spaced(16, 0.25, 0.75),
    ] {
        let f = curve_frames(&c, n, &at, res()).unwrap();
        assert!(!f.closed, "{at:?}");
        assert_eq!(f.stations.len(), at.len());
    }
    // The stations it shares with the whole run are the same: nothing was spread on a circle.
    let part = curve_frames(&c, n, &spaced(16, 0.0, 1.0)[..9], res()).unwrap();
    for (a, b) in part.stations.iter().zip(&whole.stations) {
        assert!(close(a.normal.as_vec(), b.normal.as_vec(), 1e-9));
    }
    // Two stations are never a closed frame, though they sit at the ends.
    let two = curve_frames(&c, n, &[0.0, 1.0], res()).unwrap();
    assert!(!two.closed);
    // Closed in position but with a corner at the seam: the tangents differ.
    let sq = curve_frames(&square(), Vec3::Z, &[0.0, 0.25, 0.5, 0.75, 1.0], res()).unwrap();
    assert!(!sq.closed);
    // An open curve whose ends are apart.
    let open = curve_frames(&line(), Vec3::Z, &spaced(4, 0.0, 1.0), res()).unwrap();
    assert!(!open.closed);
}
