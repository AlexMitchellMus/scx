// Written for solidcorex. Apache-2.0.
//! What the two sides beside a cylinder show it to be may not depend on where the body stands
//! (PF9505, review 1319T). One zone is 1e-5.
#![allow(clippy::unwrap_used)]
use super::{Run, Sides, sides};
use scx_num::fmath::{cos, powi, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3 as P, Vec3 as V};
use scx_surface::{Cylinder, Plane, Surface};

const ZONE: f64 = 1e-5;

/// The plane through `at` along the axis Z and `on`.
fn side(at: P, on: V) -> Surface {
    let normal = V::Z.cross(on);
    Surface::Plane(Plane::new(Frame::new(at, normal, V::Z).unwrap()))
}

/// A wall's ruling, the way it runs on and its plane.
type Wall = (P, V, Surface);

/// Reads the sides beside `c` in both orders, and gives the one answer.
fn read(c: &Cylinder, walls: &[Wall; 2]) -> Sides {
    let [a, b] = walls.each_ref().map(|(at, on, side)| Run {
        ends: [*at, *at + V::Z * 20.],
        on: *on,
        side,
    });
    let one = sides(c, &[a, b], ZONE);
    let other = sides(c, &[b, a], ZONE);
    assert_eq!(
        core::mem::discriminant(&one),
        core::mem::discriminant(&other)
    );
    one
}

fn cylinder(at: P, r: f64) -> Cylinder {
    let frame = Frame::new(at, V::Z, V::X).unwrap();
    Cylinder::new(frame, Length::from_mm(r), Sense::Reversed).unwrap()
}

/// A bore cut deep by one side and touched by the other, their corner 1.13211e-5 past its circle:
/// more than a zone wherever it stands.
#[test]
fn a_corner_past_the_zone_is_past_it_far_out() {
    let u = 0.00075_f64;
    let r = (16. + u * u).sqrt();
    let a = 4. - 5. * powi(2., -19);
    let y = (r * r - a * a).sqrt();
    let way = *V::new(u, 4., 0.).normalized().unwrap();
    for h in [0., 1e6, powi(2., 29), powi(2., 34)] {
        let c = cylinder(P::new(h, 0., 0.), r);
        let (p, q) = (P::new(h + 4., -u, 0.), P::new(h - a, y, 0.));
        let walls = [(p, way, side(p, way)), (q, V::X, side(q, V::X))];
        let got = read(&c, &walls);
        assert!(matches!(got, Sides::Apart), "{h}: {got:?}");
    }
}

/// A round of sqrt(18) its two walls touch, 0.006 radians apart, their corner 1.90920e-5 past the
/// circle. One wall's plane is given by a point far along it, which leaves the plane as it is.
#[test]
fn a_round_is_one_whatever_point_gives_its_wall() {
    let r = 18_f64.sqrt();
    let m = *V::new(1., 1., 0.).normalized().unwrap();
    let (sn, cs) = (sin(0.006), cos(0.006));
    let n = V::new(m.x * cs + m.y * sn, m.y * cs - m.x * sn, 0.);
    let (p, q) = (P::new(3., 3., 0.), P::ORIGIN + n * r);
    let c = cylinder(P::ORIGIN, r);
    let (on, back) = (m.cross(V::Z), V::Z.cross(n));
    for h in [0., 1., 1e6, powi(2., 29), powi(2., 40)] {
        let far = P::new(3. + h, 3. - h, 0.);
        let walls = [(p, on, side(far, on)), (q, back, side(q, back))];
        let got = read(&c, &walls);
        assert!(matches!(got, Sides::Round(_)), "{h}: {got:?}");
    }
}

/// A circle of 4 put through the corner of two walls 0.05 degrees apart, touching the second wall
/// there and dipping 1.5e-6 into the first. Far out its stored corner lies past the stored circle,
/// if by 1e-11, and it is a bore still: the first wall runs into the circle and out again.
#[test]
fn a_bore_through_the_corner_itself_is_one_far_out() {
    let slope = 0.05_f64.to_radians();
    let (sn, cs) = (sin(slope), cos(slope));
    // the second wall falls and the axis lies in the material, or it rises and the axis lies out
    for (fall, y) in [(1., 10. - 4. * cs), (-1., 10. + 4. * cs)] {
        for h in [0., 1e6, powi(2., 29)] {
            let at = |x: f64, y: f64| P::new(h + x, h + y, 0.);
            let c = cylinder(at(10. - 4. * sn, y), 4.);
            let (p, q) = (at(10. - 8. * sn, 10.), at(10., 10.));
            let back = V::new(-cs, fall * sn, 0.);
            let walls = [(p, V::X, side(p, V::X)), (q, back, side(q, back))];
            let got = read(&c, &walls);
            assert!(matches!(got, Sides::Bore), "{fall} {h}: {got:?}");
        }
    }
}

/// Two walls 0.002 radians apart, each cutting a circle of 4 by less than the zone: a round while
/// their corner is past the circle at all, else a bore.
#[test]
fn a_shallow_pair_is_a_bore_once_its_corner_is_in_the_circle() {
    let (r, half) = (4_f64, 0.001_f64);
    let c = cylinder(P::ORIGIN, r);
    for (cut, bore) in [(0., false), (1e-6, false), (3e-6, true)] {
        let d = r - cut;
        let walls = [1., -1.].map(|k| {
            let n = V::new(k * sin(half), cos(half), 0.);
            let on = V::new(-k * cos(half), sin(half), 0.);
            let at = P::ORIGIN + n * d - on * (r * r - d * d).sqrt();
            (at, on, side(at, on))
        });
        let got = read(&c, &walls);
        assert_eq!(matches!(got, Sides::Bore), bore, "{cut}: {got:?}");
        assert_eq!(matches!(got, Sides::Round(_)), !bore, "{cut}: {got:?}");
    }
}
