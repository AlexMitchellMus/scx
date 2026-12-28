// Written for solidcorex. Apache-2.0.
//! The pieces of a screw's sweep against the surface's own jet in `f64` (row PF10146).
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::procedural::{Generator, Lines, Meridian, Procedural, RadialLaw, Screw, Sweep};

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// Two turns and a bit at pitch 1 about a leaning axis off the origin.
fn screw(law: Option<RadialLaw>) -> Screw {
    Screw::new(
        Point3::new(0.5, -1.0, 2.0),
        Vec3::new(0.0, 0.6, 0.8),
        1.0,
        ext(0.3, 0.3 + 2.2 * TAU),
        law,
        Resolution::DEFAULT,
    )
    .unwrap()
}

/// Every partial to order 4 the surface reads at places of the box lies in what its piece gives
/// over the box, and is what it gives at a place, tightly.
fn holds(s: &Procedural, piece: [(f64, f64); 2], [u, v]: [(f64, f64); 2]) {
    let j: SurfaceJet<[Ivl; 3], 4> = s
        .partials_over_piece(piece, [Ivl::new(u.0, u.1), Ivl::new(v.0, v.1)])
        .unwrap();
    for (i, k) in (0..=2).flat_map(|i| (0..=2).map(move |k| (i, k))) {
        let x = u.0 + (u.1 - u.0) * f64::from(i) / 2.0;
        let y = v.0 + (v.1 - v.0) * f64::from(k) / 2.0;
        let side = |x: f64, p: (f64, f64)| {
            if x < p.1 {
                Approach::Above
            } else {
                Approach::Below
            }
        };
        let at = s.jet::<4>(Point2::new(x, y), [side(x, piece[0]), side(y, piece[1])]);
        for (a, b) in (0..=4).flat_map(|a| (0..=4 - a).map(move |b| (a, b))) {
            let (got, want) = (j.get(a, b).unwrap(), at.get(a, b).unwrap().to_array());
            for (g, w) in got.into_iter().zip(want) {
                let slack = 1e-9 * w.abs().max(1.0);
                assert!(
                    g.lo - slack <= w && w <= g.hi + slack,
                    "({a}, {b}) at {x} {y}: {g:?}, {w}"
                );
                assert!(
                    u.0 < u.1 || v.0 < v.1 || g.hi - g.lo <= 1e-8 * w.abs().max(1.0),
                    "({a}, {b}) at {x} {y}: {g:?}"
                );
            }
        }
    }
}

/// Every line, the infinite ones too.
fn all(lines: &Lines<'_>) -> Vec<f64> {
    (0..).map_while(|i| lines.get(i)).collect()
}

/// The lines of `s` along one direction that cut `(lo, hi)`, with its two ends.
fn cut(lines: &[f64], (lo, hi): (f64, f64)) -> Vec<f64> {
    let mut out = vec![lo];
    out.extend(lines.iter().copied().filter(|&k| k > lo && k < hi));
    out.push(hi);
    out
}

/// A thread's flank (a line), an arc's groove, a bent cubic with a knot inside and the meridian
/// section of a round standing square to the axis, each on a screw with no law and on one whose
/// radius moves: boxes inside a piece, places at each of its ends, and places past the sweep.
#[test]
fn a_piece_encloses_a_screws_sweep() {
    let bent = {
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [3.0, 0.0, 0.0],
            [3.5, 0.0, 0.1],
            [4.0, 0.2, 0.2],
            [4.2, 0.1, 0.3],
            [4.0, 0.0, 0.5],
        ];
        Generator::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
    };
    let flank = Generator::Line {
        origin: Point3::new(3.0, 0.0, 0.0),
        direction: Vec3::new(1.0, 0.0, 0.5),
    };
    let arc = Generator::Conic {
        origin: Point3::new(4.0, 0.0, 0.0),
        a: Vec3::new(0.0, 0.0, 0.3),
        b: Vec3::new(0.3, 0.0, 0.0),
    };
    let law = RadialLaw::new(Vec3::X, vec![0.3, 5.0, 9.0], vec![0.0, 0.2, 0.1]).unwrap();
    for law in [None, Some(law)] {
        for (g, over) in [
            (&flank, (0.0, 1.0)),
            (&arc, (0.1, 0.45)),
            (&bent, (0.0, 1.0)),
        ] {
            let sweep = Sweep::from_generator(g, ext(over.0, over.1), screw(law.clone())).unwrap();
            let s = Procedural::new(sweep).unwrap();
            let [us, vs] = s.pieces().unwrap().map(|l| all(&l));
            assert!(
                us.len() > 4 && us[0] == f64::NEG_INFINITY && us[us.len() - 1] == f64::INFINITY
            );
            let (us, vs) = (cut(&us, (0.3, 0.3 + 2.2 * TAU)), cut(&vs, over));
            for p in us.windows(2).step_by(5) {
                for q in vs.windows(2) {
                    let piece = [(p[0], p[1]), (q[0], q[1])];
                    let [x, y] = piece.map(|(a, b)| move |t: f64| a + (b - a) * t);
                    holds(&s, piece, [(x(0.3), x(0.4)), (y(0.5), y(0.6))]);
                    holds(&s, piece, [(p[0], p[0]), (q[1], q[1])]);
                    holds(&s, piece, [(p[1], p[1]), (q[0], q[0])]);
                }
            }
            let across = (us[0], us[2]);
            let [u, v] = [Ivl::from(us[0]), Ivl::from(vs[0])];
            let two = s.partials_over_piece::<1>([across, (vs[0], vs[1])], [u, v]);
            assert!(two.is_none(), "two pieces have no one formula");
        }
    }
}

/// The ends of a sweep go on by their own formulas: past them a flank's piece is the one the
/// surface itself reads there.
#[test]
fn an_end_piece_goes_on_past_the_sweep() {
    let line =
        Curve::Line(Line::new(Point3::new(3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.5)).unwrap());
    let sweep = Sweep::new(&line, ext(0.0, 1.0), screw(None)).unwrap();
    let s = Procedural::new(sweep).unwrap();
    let [us, vs] = s.pieces().unwrap().map(|l| all(&l));
    assert_eq!(vs, [f64::NEG_INFINITY, f64::INFINITY]);
    let n = us.len();
    let v = (vs[0], vs[1]);
    holds(&s, [(us[0], us[1]), v], [(0.2, 0.25), (-0.2, -0.1)]);
    let end = 0.3 + 2.2 * TAU;
    holds(
        &s,
        [(us[n - 2], us[n - 1]), v],
        [(end + 0.1, end + 0.1), (1.2, 1.2)],
    );
}

/// A meridian section is read from the curve it is the section of: at a place it is the
/// section's own point and partials, to rounding, where its fit is up to the fit's bound away.
#[test]
fn a_meridian_section_is_read_from_its_source() {
    let screw = screw(None);
    let k = screw.axis().as_vec();
    let e = Vec3::X;
    let centre = screw.origin() + e * 6.0 + k * 0.4;
    let square = k.cross(e);
    let (_, _, c) = Generator::conic_arc(centre, e, square, ext(0.2, PI - 0.4)).unwrap();
    let source = Arc::new(c);
    let over = source.domain();
    let m = Meridian::new(&source, over, &screw, e.normalized().unwrap(), 1e-6, 0.0).unwrap();
    let shape = super::Shape::Meridian(Arc::new(m.clone()));
    let profile = super::Profile { shape, range: over };
    let lines = cut(&profile.pieces(None), (over.min(), over.max()));
    for p in lines.windows(2) {
        let w = 0.3 * p[0] + 0.7 * p[1];
        let got = profile
            .on_piece::<5, 4>(None, (p[0], p[1]), Ivl::from(w), 1)
            .unwrap();
        let j: SurfaceJet<[Ivl; 3], 4> = super::BoxJet::partials(&[got.x, got.y, got.z]);
        let own = m.jet::<4>(w, Approach::Above);
        for b in 0..=4 {
            let want = if b == 0 {
                own.point.to_vec()
            } else {
                own.d[b - 1]
            };
            for (g, w) in j.get(0, b).unwrap().into_iter().zip(want.to_array()) {
                let slack = 1e-9 * w.abs().max(1.0);
                assert!(g.lo - slack <= w && w <= g.hi + slack, "{b}: {g:?}, {w}");
                assert!(g.hi - g.lo <= 1e-8 * w.abs().max(1.0), "{b}: {g:?}");
            }
        }
    }
}

/// A stored list and its copy say the same: which piece a place is on, on either side of a line and
/// past the ends, its ends, and the lines between two places. A knot stored twice is one line.
#[test]
fn lines_are_found_in_place() {
    let inf = f64::INFINITY;
    let stored = [1.0, 2.0, 2.0, 5.0];
    let (a, b) = (
        Lines::Within(&stored),
        Lines::Listed(vec![-inf, 1.0, 2.0, 5.0, inf]),
    );
    let ends = |l: &Lines<'_>, x: f64, side| {
        let i = l.piece(x, side).unwrap();
        (l.get(i).unwrap(), l.get(i + 1).unwrap())
    };
    for x in [-3.0, 1.0, 1.5, 2.0, 4.0, 5.0, 9.0] {
        for side in [Approach::Above, Approach::Below] {
            assert_eq!(ends(&a, x, side), ends(&b, x, side), "{x} {side:?}");
        }
    }
    assert_eq!(ends(&a, 2.0, Approach::Above), (2.0, 5.0));
    assert_eq!(ends(&a, 2.0, Approach::Below), (1.0, 2.0));
    assert!(a.piece(inf, Approach::Above).is_none());
    for l in [&a, &b] {
        assert!(l.between(1.0, 2.0).is_empty());
        assert_eq!(l.between(-inf, 2.0), [1.0]);
        assert_eq!(l.between(2.0, inf), [5.0]);
    }
}
