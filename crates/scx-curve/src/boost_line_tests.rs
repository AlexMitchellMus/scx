// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used)]

use super::*;
use crate::curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn hyperbola() -> Hyperbola {
    let f = Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(0.0, 0.6, 0.8),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Hyperbola::new(
        f,
        Length::from_mm(2.0),
        Length::from_mm(3.5),
        Sense::Reversed,
    )
    .unwrap()
}

fn close(a: Point3, b: Point3, scale: f64) -> bool {
    (a - b).length() <= 1e-13 * scale
}

/// The pin's count (`ceil(width / step)`, at least one), refused past the cap.
#[test]
fn covering_counts_the_pins_pieces() {
    let r = |a, b| Extent1d::new(a, b).unwrap();
    assert_eq!(Boosts::covering(r(0.0, 2.5), 1.0, 64).unwrap().pieces(), 3);
    assert_eq!(Boosts::covering(r(0.0, 2.0), 1.0, 64).unwrap().pieces(), 2);
    assert_eq!(Boosts::covering(r(0.0, 0.1), 1.0, 64).unwrap().pieces(), 1);
    assert!(Boosts::covering(r(0.0, 64.5), 1.0, 64).is_none());
    assert!(Boosts::covering(r(0.0, 1.0), 0.0, 64).is_none());
    let b = Boosts::new(-1.0, 1.9, 3).unwrap();
    assert_eq!(b.at(0), -1.0);
    assert_eq!(b.at(3), 1.9);
    assert!(Boosts::new(1.0, 1.0, 2).is_err());
    assert!(Boosts::new(0.0, 1.0, 0).is_err());
}

/// The spline at the map of `t` is the hyperbola at `t`, on every piece and past the ends
/// (the end pieces run on); the map is the identity at the breaks, and its inverse undoes it.
#[test]
fn the_spline_at_the_map_is_the_hyperbola() {
    let h = hyperbola();
    for b in [
        Boosts::new(-1.3, 2.2, 4).unwrap(),
        Boosts::new(0.0, 0.4, 1).unwrap(),
    ] {
        let n = b.spline(&h).unwrap();
        assert_eq!(Boosts::of_spline(&n), Some(b));
        let scale = h.point(b.start()).to_vec().length() + h.point(b.end()).to_vec().length();
        for k in 0..=b.pieces() as usize {
            let s = b.parameter(b.at(k));
            assert!((s - b.at(k)).abs() <= 4.0 * f64::EPSILON * b.at(k).abs().max(1.0));
        }
        for i in 0..=40 {
            let t = b.start() - 0.3 + (b.end() - b.start() + 0.6) * f64::from(i) / 40.0;
            let s = b.parameter(t);
            let on = Point3::from_array(n.point(s, Approach::Above).unwrap());
            assert!(close(on, h.point(t), scale), "{t}: {on:?} {:?}", h.point(t));
            assert!((b.angle(s).unwrap() - t).abs() <= 1e-13 * t.abs().max(1.0));
        }
    }
}

/// The map's jet by the chain rule: `H' = N' s'` and `H'' = N'' s'^2 + N' s''`, `N` the
/// spline, on both sides of a break.
#[test]
fn the_maps_jet_follows_the_chain_rule() {
    let h = hyperbola();
    let b = Boosts::new(-1.3, 2.2, 4).unwrap();
    let n = b.spline(&h).unwrap();
    let mut ts: Vec<f64> = (0..23).map(|i| -1.2 + 0.15 * f64::from(i)).collect();
    ts.extend((1..4).map(|k| b.at(k)));
    for t in ts {
        for side in [Approach::Above, Approach::Below] {
            let (s, [d1, d2]) = b.parameter_jet::<f64, 2>(t, side);
            // At a break the map is the identity to rounding; the spline's second derivative
            // jumps there, so it is read at the knot itself.
            let s = if (1..4).any(|k| b.at(k) == t) { t } else { s };
            let (_, [n1, n2]) = n.jet::<2>(s, side).unwrap();
            let (n1, n2) = (Vec3::from_array(n1), Vec3::from_array(n2));
            let want = h.jet::<2>(t, side);
            let g1 = n1 * d1;
            let g2 = n2 * (d1 * d1) + n1 * d2;
            let scale = 10.0 * want.d[1].length().max(1.0);
            assert!((g1 - want.d[0]).length() <= 1e-12 * scale, "{t} {side:?}");
            assert!((g2 - want.d[1]).length() <= 1e-11 * scale, "{t} {side:?}");
        }
    }
}

/// An interval's enclosure holds the map's values at points inside it, across breaks.
#[test]
fn an_interval_enclosure_holds_its_points() {
    let b = Boosts::new(-1.3, 2.2, 4).unwrap();
    for (lo, hi) in [(-2.0, -1.0), (-0.5, 1.4), (0.1, 0.2), (1.9, 3.0)] {
        let (v, [d]) = b.parameter_jet::<Ivl, 1>(Ivl::new(lo, hi), Approach::Above);
        for i in 0..=50 {
            let t = lo + (hi - lo) * f64::from(i) / 50.0;
            let (x, [dx]) = b.parameter_jet::<f64, 1>(t, Approach::Above);
            assert!(v.lo <= x && x <= v.hi, "{t}: {x} not in {v:?}");
            assert!(d.lo <= dx && dx <= d.hi, "{t}: {dx} not in {d:?}");
        }
    }
}

/// A spline with other knots is no run of pieces.
#[test]
fn other_splines_are_not_pieces() {
    let h = hyperbola();
    let n = Boosts::new(0.0, 2.0, 2).unwrap().spline(&h).unwrap();
    let mut knots = n.knots().to_vec();
    knots[3] = 0.9;
    knots[4] = 0.9;
    let moved = NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        n.points().to_vec(),
        n.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    assert!(Boosts::of_spline(&moved).is_none());
}

/// The line's point, reversal and shift, and its closed-form foot at no rate; a rate or a
/// point past the reach is unsupported.
#[test]
fn a_boost_lines_points_and_feet() {
    let b = Boosts::new(-1.3, 2.2, 4).unwrap();
    for sense in [Sense::Forward, Sense::Reversed] {
        let l = BoostLine2::new(b, AngleAxis::V, 0.4, sense, 0.25, 0.0).unwrap();
        let c = Curve2::BoostLine(l);
        for t in [-1.0, 0.0, 0.7, 1.6] {
            let p = l.point(t);
            assert_eq!(p.x, 0.25);
            assert_eq!(p.y, b.parameter(0.4 + sense.sign() * t));
            assert_eq!(l.reversed().point(-t), p);
            let moved = l.shifted(0.5).point(t + 0.5);
            assert!((moved - p).length() <= 4.0 * f64::EPSILON);
            let off = Point2::new(p.x + 0.125, p.y);
            let Closest::One(f) = l.closest(off).unwrap() else {
                panic!("one foot")
            };
            assert!((f.at - t).abs() <= 1e-13, "{t} {}", f.at);
            assert!((f.distance - 0.125).abs() <= 1e-13);
            let inv = c
                .invert(off, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            assert!((inv.foot().at - t).abs() <= 1e-13);
        }
        // Far past the last piece's reach.
        assert!(l.closest(Point2::new(0.0, 1e6)).is_err());
        let slanted = BoostLine2::new(b, AngleAxis::V, 0.4, sense, 0.25, 1.0).unwrap();
        assert!(slanted.closest(Point2::new(0.0, 0.0)).is_err());
    }
}
