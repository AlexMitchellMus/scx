// Written for solidcorex. Apache-2.0.
//! The curve image rules against the map itself: each image, at the new parameter, holds the
//! map of the source's point at the old one; the domain refusals; chains composing their
//! parameters; and the stretch bound holding the Jacobian.

use std::sync::Arc;

use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::*;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame leaning off every world axis.
fn skew() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(1.0, 1.0, 2.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap()
}

fn bend(d: f64) -> VolumeMap {
    VolumeMap::Bend(Bend::new(skew(), mm(d)).unwrap())
}

fn unbend(d: f64) -> VolumeMap {
    VolumeMap::Unbend(Bend::new(skew(), mm(d)).unwrap())
}

fn twist(p: f64) -> VolumeMap {
    VolumeMap::Twist(Twist::new(skew(), mm(p)).unwrap())
}

/// The point at the skew frame's local coordinates.
fn at(c: [f64; 3]) -> Point3 {
    to_world(&skew(), c)
}

/// The vector of the skew frame's local components.
fn along(c: [f64; 3]) -> Vec3 {
    dir_world(&skew(), c)
}

fn line(o: [f64; 3], t: [f64; 3]) -> Curve {
    Curve::Line(Line::new(at(o), along(t)).unwrap())
}

fn circle(c: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, sense: Sense) -> Curve {
    let f = Frame::new(at(c), along(z), along(x)).unwrap();
    Curve::Circle(Circle::new(f, mm(r), sense).unwrap())
}

fn over(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The image is exact and holds the map of the source at each of a few parameters; returns
/// the new parameter.
#[track_caller]
fn holds(m: &VolumeMap, c: &Curve, iv: Extent1d) -> (Curve, Reparam) {
    let CurveImage::Exact {
        curve,
        interval,
        param,
    } = m.curve_image(c, iv)
    else {
        panic!("{c:?} under {m:?}: {:?}", m.curve_image(c, iv));
    };
    assert!(param.scale() > 0.0);
    assert_eq!(Some(interval), param.extent(iv));
    for k in 0..=8 {
        let t = iv.min() + (iv.max() - iv.min()) * f64::from(k) / 8.0;
        let want = m.map(c.point(t));
        let got = curve.point(param.apply(t));
        assert!(
            got.distance(want) <= 1e-12 * (1.0 + want.to_vec().length()),
            "{c:?} under {m:?} at {t}: {got:?} vs {want:?}"
        );
    }
    (curve, param)
}

#[track_caller]
fn refused_as(m: &VolumeMap, c: &Curve, iv: Extent1d, why: NotExact) {
    assert_eq!(m.curve_image(c, iv), CurveImage::NotExact(why), "{c:?}");
}

#[test]
fn bend_rules_hold_the_map() {
    let m = bend(2.0);
    // A line in the plane v = 1.5, leaning in u and w.
    let (_, p) = holds(&m, &line([3.0, 1.5, 0.2], [0.5, 0.0, 1.0]), over(-1.0, 2.0));
    assert!(p.is_same());
    // Along +y and -y: circles about the axis, the angle v / d.
    let (c, p) = holds(
        &m,
        &line([3.0, 0.5, -1.0], [0.0, 2.0, 0.0]),
        over(-1.0, 1.5),
    );
    assert!(matches!(c, Curve::Circle(k) if k.sense() == Sense::Forward));
    assert!(
        (p.scale() - 1.0).abs() <= 1e-15 && (p.shift() - 0.25).abs() <= 1e-15,
        "{p:?}"
    );
    let (c, p) = holds(
        &m,
        &line([3.0, 0.5, -1.0], [0.0, -2.0, 0.0]),
        over(-1.0, 1.5),
    );
    assert!(matches!(c, Curve::Circle(k) if k.sense() == Sense::Reversed));
    assert!(
        (p.scale() - 1.0).abs() <= 1e-15 && (p.shift() + 0.25).abs() <= 1e-15,
        "{p:?}"
    );
    // A circle in the plane v = -2, its centre off the axis by more than its radius.
    for sense in [Sense::Forward, Sense::Reversed] {
        let k = circle(
            [4.0, -2.0, 1.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 1.0],
            1.5,
            sense,
        );
        let (_, p) = holds(&m, &k, over(0.3, 0.3 + TAU));
        assert!(p.is_same());
    }
}

#[test]
fn bend_refuses_the_axis_and_past_pi_d() {
    let m = bend(1.0);
    // Crossing u = 0 in the plane v = 0.
    refused_as(
        &m,
        &line([1.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        over(-2.0, 0.5),
        NotExact::MeetsAxis,
    );
    // Along y at u = 0.
    refused_as(
        &m,
        &line([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        over(-1.0, 1.0),
        NotExact::MeetsAxis,
    );
    // Along y past v = pi d.
    refused_as(
        &m,
        &line([2.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        over(0.0, 3.5),
        NotExact::OutsideDomain,
    );
    // A circle in v = 0 reaching through the axis: its least u is 0.5 - 1.
    refused_as(
        &m,
        &circle(
            [0.5, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            1.0,
            Sense::Forward,
        ),
        over(0.0, TAU),
        NotExact::MeetsAxis,
    );
    // The arc of it kept to u > 0 is exact: t in [-1, 1] about the x direction.
    holds(
        &m,
        &circle(
            [0.5, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            1.0,
            Sense::Forward,
        ),
        over(-1.0, 1.0),
    );
    // A line leaning in both u and v bends to a spiral: no rule.
    refused_as(
        &m,
        &line([2.0, 0.0, 0.0], [1.0, 1.0, 0.0]),
        over(0.0, 1.0),
        NotExact::NoRule,
    );
}

#[test]
fn unbend_rules_hold_the_map() {
    let m = unbend(2.0);
    // A circle about the axis, square to it, either sense and either way up, on arcs off
    // the cut, among them one past a whole turn of parameter.
    for (z, sense) in [
        ([0.0, 0.0, 1.0], Sense::Forward),
        ([0.0, 0.0, 1.0], Sense::Reversed),
        ([0.0, 0.0, -1.0], Sense::Forward),
    ] {
        let k = circle([0.0, 0.0, 0.7], z, [0.0, 1.0, 0.0], 3.0, sense);
        holds(&m, &k, over(-1.0, 1.0));
        holds(&m, &k, over(5.5, 7.5));
    }
    // A line in the half-plane at 2 rad, leaning off the axis.
    let (sn, cs) = fmath::sin_cos(2.0);
    let e = [cs, sn];
    let l = line([e[0], e[1], 0.0], [e[0], e[1], 1.0]);
    holds(&m, &l, over(0.0, 3.0));
    // A line parallel to the axis.
    holds(
        &m,
        &line([-1.0, -1.0, 0.0], [0.0, 0.0, 2.0]),
        over(-1.0, 1.0),
    );
    // A circle in the half-plane at -1 rad, off the axis.
    let (sn, cs) = fmath::sin_cos(-1.0);
    let e = [cs, sn];
    let k = circle(
        [3.0 * e[0], 3.0 * e[1], 0.0],
        [-e[1], e[0], 0.0],
        [e[0], e[1], 0.0],
        1.0,
        Sense::Reversed,
    );
    holds(&m, &k, over(0.0, TAU));
}

#[test]
fn unbend_refuses_the_cut_and_the_axis() {
    let m = unbend(1.0);
    let whole = circle(
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        2.0,
        Sense::Forward,
    );
    refused_as(&m, &whole, over(0.0, TAU), NotExact::OnCut);
    // An arc across the cut at pi.
    refused_as(&m, &whole, over(3.0, 3.3), NotExact::OnCut);
    // A line through the axis.
    refused_as(
        &m,
        &line([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]),
        over(0.0, 2.0),
        NotExact::MeetsAxis,
    );
    // A line in the half-plane on the cut.
    refused_as(
        &m,
        &line([-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        over(0.0, 2.0),
        NotExact::OnCut,
    );
    // A line square to the axis, off it: its image is no line.
    refused_as(
        &m,
        &line([1.0, -1.0, 0.0], [0.0, 1.0, 0.0]),
        over(0.0, 2.0),
        NotExact::NoRule,
    );
}

#[test]
fn twist_rules_hold_the_map() {
    let m = twist(5.0);
    let (c, _) = holds(&m, &line([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]), over(-2.0, 2.0));
    assert_eq!(c, line([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]));
    holds(
        &m,
        &line([1.0, 2.0, 1.3], [1.0, -0.5, 0.0]),
        over(-2.0, 2.0),
    );
    holds(
        &m,
        &circle(
            [1.0, 2.0, -0.4],
            [0.0, 0.0, -1.0],
            [1.0, 1.0, 0.0],
            0.8,
            Sense::Forward,
        ),
        over(0.0, 4.0),
    );
    // Parallel to the axis, off it: a helix.
    refused_as(
        &m,
        &line([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        over(0.0, 1.0),
        NotExact::NoRule,
    );
}

#[test]
fn chains_compose_and_bend_then_unbend_is_the_identity() {
    let there_and_back = VolumeMap::Chain(Arc::from([bend(2.0), unbend(2.0)]));
    for (c, iv) in [
        (line([3.0, 0.5, -1.0], [0.0, -2.0, 0.0]), over(-1.0, 1.5)),
        (line([3.0, 1.5, 0.2], [0.5, 0.0, 1.0]), over(-1.0, 2.0)),
        (
            circle(
                [4.0, -2.0, 1.0],
                [0.0, 1.0, 0.0],
                [1.0, 0.0, 1.0],
                1.5,
                Sense::Forward,
            ),
            over(0.0, 6.0),
        ),
    ] {
        // Each point back where it was (`holds` checks the map; this checks the map is
        // the identity), at the composed parameter.
        let (back, p) = holds(&there_and_back, &c, iv);
        for t in [iv.min(), iv.mid(), iv.max()] {
            assert!(back.point(p.apply(t)).distance(c.point(t)) <= 1e-12);
        }
    }
    // A step with no rule refuses the chain.
    let chain = VolumeMap::Chain(Arc::from([twist(3.0), bend(2.0)]));
    refused_as(
        &chain,
        &line([3.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        over(0.0, 1.0),
        NotExact::NoRule,
    );
}

#[test]
fn stretch_bounds_the_jacobian() {
    let b = Extent3d::from_bounds(0.5, -3.0, -1.0, 4.0, 2.0, 3.0).unwrap();
    let maps = [
        bend(1.5),
        twist(-2.0),
        VolumeMap::Chain(Arc::from([bend(2.0), twist(3.0)])),
    ];
    let dirs = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt()),
        Vec3::new(1.0, -2.0, 0.5) * (1.0 / 5.25_f64.sqrt()),
    ];
    for m in &maps {
        let k = m.stretch(&b).unwrap();
        for i in 0..=4 {
            for j in 0..=4 {
                let s = f64::from(i) / 4.0;
                let r = f64::from(j) / 4.0;
                let q = Point3::new(0.5 + 3.5 * s, -3.0 + 5.0 * r, -1.0 + 4.0 * s * r);
                for d in dirs {
                    assert!(m.push(q, d).length() <= k * (1.0 + 1e-12), "{m:?} at {q:?}");
                }
            }
        }
    }
    // The unbend's stretch grows as the box nears its axis, and has none on it.
    let near = Extent3d::from_bounds(-0.1, -0.1, 0.0, 0.1, 0.1, 1.0).unwrap();
    let world = |d: f64| VolumeMap::Unbend(Bend::new(Frame::WORLD, mm(d)).unwrap());
    assert_eq!(world(1.0).stretch(&near), None);
    let on_axis = Extent3d::from_point(at([0.0, 0.0, 0.3])).and_then(|b| b.expanded(0.01));
    assert_eq!(unbend(1.0).stretch(&on_axis.unwrap()), None);
    let off = Extent3d::from_bounds(1.0, 1.0, 1.0, 2.0, 2.0, 2.0).unwrap();
    let k = world(3.0).stretch(&off).unwrap();
    assert!((k - 3.0 / 2.0_f64.sqrt()).abs() <= 1e-12, "{k}");
}
