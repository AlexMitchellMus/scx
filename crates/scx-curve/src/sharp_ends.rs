// Written for solidcorex. Apache-2.0.
//! A curve in space cut where test 14 of the curve check ([`ShapeTest::Radius`]) finds its
//! radius of curvature too small at an end, so that every piece passes that test with the
//! curve's own geometry (the pin's `BSplineCurve::split_sharp_ends`, #22184, with
//! `small_radius` and `cut_sharp_end`; research 81 §52's Open, closed here).
//!
//! The test reads the radius against a ten-thousandth of the curve's control box over its
//! parameter length (the pin's `bounded_scale`). A piece cut off at an end keeps the radius
//! there while its tolerance tends to a ten-thousandth of the speed at that end as the piece
//! shrinks, so a turn sharp only against the whole curve's speed passes once cut off. The
//! longest such piece found by halving (from half the curve towards the end) is cut off, and
//! the rest read again, at most [`SHARP_END_CUTS`] times.
//!
//! **Against the pin.** The pin reads the first solution of its sampled radius search; here
//! the certified check ([`ShapeCheck`]) decides whether test 14 fails at all (its failures
//! listed, [`ShapeCheck::failures`]), and a check that leaves a test undecided answers
//! `None` (the pin's analysis failing). The check reports where a failing stretch starts,
//! not where the radius is least, so the end to cut is the one whose own radius is below the
//! test's tolerance, the smaller first where both are (the pin's least solution); where
//! neither is, the least radius is inside and the answer is `None`, as the pin's. That reading
//! is in floating point, a choice of where to cut, not a certificate: every piece kept is
//! certified by the check. The cuts are exact ([`NurbsCurve::trimmed`]): no snap to a knot, no short span
//! dropped, so the pieces always meet at one parameter.

use std::sync::Arc;

use scx_num::Resolution;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};

use crate::cubic::polygon_box;
use crate::shape_check::box_diagonal;
use crate::{PropertyError, ShapeCheck, ShapeTest, ShapeVerdict};

/// The most ends cut off one curve (the pin's `SHARP_END_CUTS`).
pub const SHARP_END_CUTS: usize = 53;

/// How test 14 reads a curve's radius (the pin's `SmallRadius`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SmallRadius {
    /// Every test passes, or fails elsewhere than test 14.
    Nowhere,
    /// Test 14 fails at this end only (0: the start, 1: the end).
    End(usize),
    /// Test 14 fails inside the curve, or a test is undecided.
    Elsewhere,
}

/// `curve` cut where test 14 fails at an end, so that every piece passes it (module docs):
/// the pieces in order, each the curve over consecutive parts of its domain; `None` (the curve
/// is used as it is) when the test passes, when it fails inside the curve, or when no cuts make
/// every piece pass. The check is read as on a curve on no edge (no tangent ends), at `res`.
///
/// # Errors
///
/// The check's ([`ShapeCheck::run`]): the budget and the stop.
pub fn split_sharp_ends(
    curve: &NurbsCurve<3>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<NurbsCurve<3>>>, PropertyError> {
    let mut rest = curve.clone();
    // the pieces cut off the start, and off the end (the last cut the innermost)
    let (mut head, mut tail): (Vec<NurbsCurve<3>>, Vec<NurbsCurve<3>>) = (Vec::new(), Vec::new());
    for _ in 0..=SHARP_END_CUTS {
        match small_radius(&rest, res, budget, stop)? {
            SmallRadius::Nowhere if head.is_empty() && tail.is_empty() => return Ok(None),
            SmallRadius::Nowhere => {
                tail.reverse();
                return Ok(Some(head.into_iter().chain([rest]).chain(tail).collect()));
            }
            SmallRadius::End(end) => {
                let Some((piece, left)) = cut_sharp_end(&rest, end, res, budget, stop)? else {
                    return Ok(None);
                };
                if end == 0 {
                    head.push(piece);
                } else {
                    tail.push(piece);
                }
                rest = left;
            }
            SmallRadius::Elsewhere => return Ok(None),
        }
    }
    Ok(None)
}

/// How test 14 reads `c` (the pin's `small_radius`).
fn small_radius(
    c: &NurbsCurve<3>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SmallRadius, PropertyError> {
    let check = ShapeCheck {
        curve: Arc::new(c.clone()),
        tangent_ends: [false; 2],
        res,
    };
    match check.run(budget, stop)? {
        ShapeVerdict::Passes => return Ok(SmallRadius::Nowhere),
        ShapeVerdict::Undecided { .. } => return Ok(SmallRadius::Elsewhere),
        ShapeVerdict::Fails { .. } => {}
    }
    if !check
        .failures(budget, stop)?
        .iter()
        .any(|&(t, _)| t == ShapeTest::Radius)
    {
        return Ok(SmallRadius::Nowhere);
    }
    // the check reports where a failing stretch starts, not its least radius: an end fails
    // where its own radius is below the test's tolerance (read in floating point, a choice of
    // where to cut, which the pieces' own check then certifies)
    let domain = c.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let points: Vec<Point3> = c
        .points()
        .iter()
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect();
    let (blo, bhi) = polygon_box(&points);
    let tol = box_diagonal(c, blo, bhi) / domain.length() / 10_000.0;
    let r = [
        radius_at(c, lo, Approach::Above).unwrap_or(f64::INFINITY),
        radius_at(c, hi, Approach::Below).unwrap_or(f64::INFINITY),
    ];
    let fails = [r[0] < tol, r[1] < tol];
    Ok(match fails {
        [false, false] => SmallRadius::Elsewhere,
        // the end with the smaller radius first where both fail (the pin's least solution)
        [true, true] if r[1] < r[0] => SmallRadius::End(1),
        [false, true] => SmallRadius::End(1),
        _ => SmallRadius::End(0),
    })
}

/// The radius of curvature `|C'|^3 / |C' x C''|` at `u`, in floating point.
fn radius_at(c: &NurbsCurve<3>, u: f64, side: Approach) -> Option<f64> {
    let [_, d1, d2] = c.derivs::<3>(u, side).ok()?;
    let (a, b) = (
        Vec3::new(d1[0], d1[1], d1[2]),
        Vec3::new(d2[0], d2[1], d2[2]),
    );
    let s = a.length();
    let r = s * s * s / a.cross(b).length();
    (!r.is_nan()).then_some(r)
}

/// Whether test 14 reads no radius of `c` below its tolerance and no test is undecided
/// ([`small_radius`] is [`SmallRadius::Nowhere`]): the check's first answer alone where it
/// settles that (it passes, is undecided, or fails test 14 first), its failures listed only
/// where another test fails first.
fn passes_radius(
    c: &NurbsCurve<3>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PropertyError> {
    let check = ShapeCheck {
        curve: Arc::new(c.clone()),
        tangent_ends: [false; 2],
        res,
    };
    Ok(match check.run(budget, stop)? {
        ShapeVerdict::Passes => true,
        ShapeVerdict::Undecided { .. }
        | ShapeVerdict::Fails {
            test: ShapeTest::Radius,
            ..
        } => false,
        ShapeVerdict::Fails { .. } => !check
            .failures(budget, stop)?
            .iter()
            .any(|&(t, _)| t == ShapeTest::Radius),
    })
}

/// `c` cut in two where the longest piece at end `end` (0: the start, 1: the end) that
/// passes test 14 ends: the cut moved towards `end` by halving that piece's interval, from
/// half the curve, until the piece passes; `(piece, rest)`, or `None` once the piece's control
/// box is smaller than the zone (an edge that short is degenerate) or the interval halves no
/// more (the pin's `cut_sharp_end`).
fn cut_sharp_end(
    c: &NurbsCurve<3>,
    end: usize,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, NurbsCurve<3>)>, PropertyError> {
    let domain = c.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let zone = res.zone().mm();
    let mut len = domain.length();
    loop {
        len *= 0.5;
        let s = if end == 0 { lo + len } else { hi - len };
        if !(s > lo && s < hi) {
            return Ok(None);
        }
        let (Some(a), Some(b)) = (Extent1d::new(lo, s), Extent1d::new(s, hi)) else {
            return Ok(None);
        };
        let (cut, rest) = if end == 0 { (a, b) } else { (b, a) };
        let Ok(piece) = c.trimmed(cut) else {
            return Ok(None);
        };
        let points: Vec<Point3> = piece
            .points()
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect();
        let (blo, bhi) = polygon_box(&points);
        let size = (bhi - blo).length();
        if size.is_nan() || size < zone {
            return Ok(None);
        }
        if !passes_radius(&piece, res, budget, stop)? {
            continue;
        }
        let Ok(rest) = c.trimmed(rest) else {
            return Ok(None);
        };
        return Ok(Some((piece, rest)));
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_nurbs::KnotVector;

    fn bezier(points: [[f64; 3]; 4]) -> NurbsCurve<3> {
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        NurbsCurve::new(knots, points.to_vec(), None).unwrap()
    }

    fn passes(c: &NurbsCurve<3>) -> bool {
        let check = ShapeCheck {
            curve: Arc::new(c.clone()),
            tangent_ends: [false; 2],
            res: Resolution::DEFAULT,
        };
        check.run(&mut Budget::unlimited(), &Stop::new()).unwrap() == ShapeVerdict::Passes
    }

    fn split(c: &NurbsCurve<3>) -> Option<Vec<NurbsCurve<3>>> {
        split_sharp_ends(
            c,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// `(0,0) (5,0) (10,0) (10,0.01)` turns up over its last hundredth: its radius at the end,
    /// `|C'|^3 / |C' x C''| = 3e-5`, is below the whole curve's tolerance (about `1e-3`), and
    /// the least radius is there. An end piece is cut off; every piece passes, and they meet
    /// exactly, in order, over the curve's domain.
    #[test]
    fn a_sharp_end_is_cut_off() {
        let c = bezier([
            [0.0, 0.0, 0.0],
            [5.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.01, 0.0],
        ]);
        assert!(!passes(&c));
        let pieces = split(&c).unwrap();
        assert!(pieces.len() >= 2, "{}", pieces.len());
        let mut at = 0.0;
        for p in &pieces {
            assert!(passes(p));
            assert_eq!(p.domain().min(), at);
            at = p.domain().max();
        }
        assert_eq!(at, 1.0);
    }

    /// A curve that passes is left as it is, and so is one whose least radius is inside (the
    /// hairpin `(0,0) (0.7,h) (0.3,h) (1,0)` at `h = 2000`, its tip at the middle).
    #[test]
    fn no_sharp_end_no_cut() {
        let smooth = bezier([[0., 0., 0.], [1., 1., 0.], [2., 1., 0.], [3., 0., 0.]]);
        assert!(passes(&smooth));
        assert!(split(&smooth).is_none());
        let h = 2000.0;
        let hairpin = bezier([[0., 0., 0.], [0.7, h, 0.], [0.3, h, 0.], [1., 0., 0.]]);
        assert!(!passes(&hairpin));
        assert!(split(&hairpin).is_none());
    }
}
