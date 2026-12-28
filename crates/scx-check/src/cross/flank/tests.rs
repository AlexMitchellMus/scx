// Written for solidcorex. Apache-2.0.
//! What the reads of a long thread's walls cost, and how they stop (row `PF10904`).

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Curve, Line, Line2};
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Procedural, RadialLaw};

use super::*;

fn over(lo: f64, hi: f64) -> Extent1d {
    Extent1d::new(lo, hi).unwrap()
}

/// A screw about z that moves outward by `out` over its `turns`.
fn moving(turns: f64, out: f64) -> Screw {
    let t = turns * TAU;
    let law = RadialLaw::new(Vec3::X, vec![0.0, t], vec![0.0, out]).unwrap();
    let turn = over(0.0, t);
    Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        2.0,
        turn,
        Some(law),
        Resolution::DEFAULT,
    )
    .unwrap()
}

fn swept(generator: &Curve, screw: &Screw) -> Surface {
    let sweep = Sweep::new(generator, over(0.0, 1.0), screw.clone()).unwrap();
    Surface::from(Procedural::new(sweep).unwrap())
}

/// The flank square to the axis, a millimetre out from radius `r`.
fn flank(screw: &Screw, r: f64) -> Surface {
    swept(
        &Curve::Line(Line::new(Point3::new(r, 0.0, 0.0), Vec3::X).unwrap()),
        screw,
    )
}

/// The same section as a spline of two spans.
fn spline() -> Curve {
    let points = vec![[5.0, 0.0, 0.0], [5.4, 0.0, 0.1], [6.0, 0.0, 0.0]];
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// The plane square to x: square to a flank everywhere, near enough.
fn upright() -> Surface {
    Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
    ))
}

fn straight() -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
}

/// The line `(t, 0)` over `[0, hi]` in `spans` spans.
fn dense(hi: f64, spans: u32) -> Curve2 {
    let at: Vec<f64> = (0..=spans)
        .map(|k| hi * f64::from(k) / f64::from(spans))
        .collect();
    let knots = [&[0.0], &at[..], &[hi]].concat();
    let points = at.iter().map(|&t| [t, 0.0]).collect();
    let curve = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None);
    Curve2::Nurbs(Arc::new(curve.unwrap()))
}

/// The edge is shown transverse for `units` and any grant above, exactly those paid; with a unit
/// less, or none, the budget is what ran out; and a set stop ends it before anything is paid.
fn costs(units: u64, uses: [Use<'_>; 2]) {
    for grant in [units, 10 * units, u64::MAX] {
        let mut budget = Budget::new(grant);
        let shown = transverse_screw_edge(uses, &mut budget, &Stop::new());
        assert!(matches!(shown, Ok(true)), "{grant}: {shown:?}");
        assert_eq!(budget.used(), units, "{grant}");
    }
    for grant in [0, 1, units - 1] {
        let short = transverse_screw_edge(uses, &mut Budget::new(grant), &Stop::new());
        assert!(matches!(short, Err(Halt::Exhausted)), "{grant}: {short:?}");
    }
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    stop.set();
    let stopped = transverse_screw_edge(uses, &mut budget, &stop);
    assert!(matches!(stopped, Err(Halt::Cancelled)), "{stopped:?}");
    assert_eq!(budget.used(), 0);
}

#[test]
fn a_dense_pcurve_is_paid_by_the_span_before_it_is_read() {
    let screw = moving(2.0, 1.0);
    let (wall, plane, line) = (flank(&screw, 5.0), upright(), straight());
    let end = 0.5 * screw.stations()[1];
    let curve = dense(end, 5000);
    // A span each of the pcurve, one of the line, one part of either normal.
    costs(
        5000 + 1 + 2,
        [
            (&curve, over(0.0, end), &wall),
            (&line, over(0.0, end), &plane),
        ],
    );
}

#[test]
fn a_tiny_stretch_of_a_long_screw_is_paid_by_the_stations_inside_it() {
    let screw = moving(100.0, 1.0);
    let (wall, plane, line) = (flank(&screw, 5.0), upright(), straight());
    let s = screw.stations();
    assert!(s.len() > 10_000, "{}", s.len());
    let k = s.len() / 2;
    let mid = |i: usize| 0.5 * (s[i] + s[i + 1]);
    // From within a span to within a span: a box that ends on a station is rounded past it.
    for (lo, hi, parts) in [
        (0.75 * s[k] + 0.25 * s[k + 1], mid(k), 1),
        (mid(k), mid(k + 2), 3),
    ] {
        let t = over(lo, hi);
        costs(2 + parts + 1, [(&line, t, &wall), (&line, t, &plane)]);
    }
    assert!(inside(s, s[k], s[k]).is_empty());
    assert_eq!(inside(s, s[k - 1], s[k + 1]), &s[k..=k]);
}

#[test]
fn a_second_face_of_many_pieces_is_paid_whole_or_not_read() {
    // Far enough out for a part of READ spans to turn by a few degrees only.
    let screw = moving(2.0, 40.0);
    let (wall, plane, line) = (flank(&screw, 500.0), upright(), straight());
    let s = screw.stations();
    let last = s.len() - 1;
    let t = over(0.5 * s[1], 0.5 * (s[last - 1] + s[last]));
    let spans = last as u64;
    assert!(spans > 2_000, "{spans}");
    costs(2 + 1 + spans, [(&line, t, &plane), (&line, t, &wall)]);

    // No count of its pieces, so no read of either face: nothing is paid, even with nothing left.
    let short = moving(1.0, 1.0);
    let spline = swept(&spline(), &short);
    let Surface::Procedural(p) = &wall else {
        panic!("{wall:?}")
    };
    let net = Surface::Nurbs(Arc::new(p.net().clone()));
    for other in [&spline, &net] {
        for uses in [
            [(&line, t, &wall), (&line, t, other)],
            [(&line, t, other), (&line, t, &wall)],
        ] {
            let mut budget = Budget::new(0);
            let shown = transverse_screw_edge(uses, &mut budget, &Stop::new());
            assert!(matches!(shown, Ok(false)), "{shown:?}");
            assert_eq!(budget.used(), 0);
        }
    }
}

/// A stop set while the first part is read ends the walk before the second, on the normals of a
/// long wall as on its speeds; no part is over [`READ`] spans, and the parts cover the stretch.
#[test]
fn a_stop_during_a_long_walk_ends_it_at_the_next_part() {
    let screw = moving(20.0, 1.0);
    let wall = flank(&screw, 5.0);
    let (s, t) = (screw.stations(), screw.turn());
    let cuts = inside(s, t.min(), t.max());
    let part = |a: f64, b: f64| {
        assert!(inside(s, a, b).len() < READ);
        Extent2d::from_bounds(a, 0.0, b, 1.0)
    };
    let stop = Stop::new();
    let mut reads = 0;
    let walk = in_reads(
        (t.min(), t.max()),
        cuts,
        &stop,
        |a, b| {
            reads += 1;
            stop.set();
            wall.normal_over(part(a, b)?)
        },
        |a, _| a,
    );
    assert!(matches!(walk, Err(Halt::Cancelled)), "{walk:?}");
    assert_eq!(reads, 1);

    let mut at = t.min();
    let walk = in_reads(
        (t.min(), t.max()),
        cuts,
        &Stop::new(),
        |a, b| {
            assert!(a == at && part(a, b).is_some());
            at = b;
            Some(1)
        },
        |a, b| a + b,
    );
    assert!(
        matches!(walk, Ok(Some(n)) if n == s.len().div_ceil(READ)),
        "{walk:?}"
    );
    assert_eq!(at, t.max());
}

/// A wall's speeds in parts are the whole read's, paid before the first part.
#[test]
fn a_walls_speeds_are_paid_by_the_span_before_they_are_read() {
    let screw = moving(20.0, 1.0);
    let wall = flank(&screw, 5.0);
    let t = screw.turn();
    let uv = Extent2d::from_bounds(t.min(), 0.0, t.max(), 1.0).unwrap();
    let units = SPEED_UNITS * (screw.stations().len() as u64 - 1);
    let whole = band::axis_speeds(&wall, uv).unwrap();
    for grant in [units, u64::MAX] {
        let mut budget = Budget::new(grant);
        let read = speeds(&wall, uv, &mut budget, &Stop::new());
        let Ok(Some(read)) = read else {
            panic!("{grant}: {read:?}")
        };
        assert_eq!(budget.used(), units);
        for (r, w) in read.iter().flatten().zip(whole.iter().flatten()) {
            assert!((r - w).abs() <= 1e-9 * (1.0 + w), "{read:?} {whole:?}");
        }
    }
    for grant in [0, units - 1] {
        let short = speeds(&wall, uv, &mut Budget::new(grant), &Stop::new());
        assert!(matches!(short, Err(Halt::Exhausted)), "{grant}: {short:?}");
    }
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    stop.set();
    let stopped = speeds(&wall, uv, &mut budget, &stop);
    assert!(matches!(stopped, Err(Halt::Cancelled)), "{stopped:?}");
    assert_eq!(budget.used(), 0);
}
