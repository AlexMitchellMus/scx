// Written for solidcorex. Apache-2.0.
//! The straight parameter segment from a walk's anchor to a hole's start, proved inside the face
//! (ported from the pin's `develop/segment.rs`): no pcurve of a loop crosses it, and the curves
//! leaving its two ends leave on a side their tangent fixes.
//!
//! A pcurve's enclosure over a parameter interval is [`NurbsCurve::jet_over`] in intervals, so it
//! contains the curve's points and tangents over the interval. An interval is halved until its
//! enclosure is apart from the segment. A pcurve through an end of the segment is excluded from
//! its own end: the piece leaving the end is halved until the sign of its tangent against the
//! segment is proved.
//!
//! | pin (`develop/segment.rs`) | here |
//! |---|---|
//! | `segment_inside(&[Vec<Curve2>], a, b) -> Result<()>` | [`segment_inside`]`(pcurves, a, b) -> Result<(), SegmentCrossesLoop>` |
//! | `Pcurve::read`, `enclose`, `basis`, `indicator` (its own interval Cox-de Boor) | [`NurbsCurve::jet_over`]`::<Ivl, 1>` (the curve's own enclosure, joined over the pieces an interval meets) |
//! | `NotSpline` (a curve of degree 0 or with too few knots) | none: a `NurbsCurve` has degree at least 1 and positive weights |
//! | `SegmentCrossesLoop { t }` | [`SegmentCrossesLoop`] |
//!
//! References: L. Piegl, W. Tiller, *The NURBS Book* (1997), §2.2; R. E. Moore, *Interval
//! Analysis* (1966), for the enclosures.
//!
//! No recursion: the pieces are a stack, and each interval is halved at most [`MAX_LEVEL`] times.

use core::fmt;

use scx_num::certified::gamma;
use scx_num::interval::Ivl;
use scx_nurbs::{Approach, NurbsCurve};

/// The finest cut: an interval is halved at most this many times (the pin's
/// `develop::edge::MAX_LEVEL`, shared with the edge development).
pub(crate) const MAX_LEVEL: u32 = 10;

/// A pcurve meets the segment over `t`, or leaves an end of it parallel to it, and that is not
/// proved apart at the finest level.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SegmentCrossesLoop {
    /// The pcurve's parameter range not proved apart (a point at an end the curve leaves).
    pub(crate) t: [f64; 2],
}

impl fmt::Display for SegmentCrossesLoop {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let [a, b] = self.t;
        write!(
            f,
            "a loop's pcurve is not proved apart from the segment between {a} and {b}"
        )
    }
}

impl core::error::Error for SegmentCrossesLoop {}

/// The point and the tangent of the pcurve enclosed over `t`; `side` picks the piece at an end
/// of `t` that is a knot (the piece `t` lies on, so a corner's other tangent is not joined in).
fn enclose(pc: &NurbsCurve<2>, t: Ivl, side: Approach) -> ([Ivl; 2], [Ivl; 2]) {
    let (point, [tangent]) = pc.jet_over::<Ivl, 1>(t, side);
    (point, tangent)
}

/// Whether a point's enclosure is apart from the segment `a b`, by the separating axes of the box
/// (`x`, `y`) and of the segment's normal.
fn apart([px, py]: [Ivl; 2], [ax, ay]: [f64; 2], [bx, by]: [f64; 2]) -> bool {
    let (x0, x1) = (ax.min(bx), ax.max(bx));
    let (y0, y1) = (ay.min(by), ay.max(by));
    if px.lo > x1 || px.hi < x0 || py.lo > y1 || py.hi < y0 {
        return true;
    }
    let (nx, ny) = (-(by - ay), bx - ax);
    let proj = px * Ivl::from(nx) + py * Ivl::from(ny);
    let off = Ivl::from(ax) * Ivl::from(nx) + Ivl::from(ay) * Ivl::from(ny);
    proj.lo > off.hi || proj.hi < off.lo
}

/// Whether a pcurve's end `e` is the segment's end `p`: their distance is within the rounding of
/// both, one `gamma(1)` of each magnitude (a parameter's representation, or a rational end's
/// division).
fn is_end([ex, ey]: [f64; 2], [px, py]: [f64; 2]) -> bool {
    let gap = (ex - px).abs() + (ey - py).abs();
    gap <= gamma(1) * (ex.abs() + ey.abs() + px.abs() + py.abs())
}

/// The length of the piece at one end of a pcurve that leaves `end` in the direction `dir`: the
/// piece `[t0, t0 + h]` (or `[t1 - h, t1]` at the last end) halved until the sign of the
/// tangent's cross with `dir` is proved. No level proves it: the pcurve runs along the segment
/// there.
fn leave(
    pc: &NurbsCurve<2>,
    [t0, t1]: [f64; 2],
    [dx, dy]: [f64; 2],
    first: bool,
) -> Result<f64, SegmentCrossesLoop> {
    let mut h = t1 - t0;
    for _ in 0..=MAX_LEVEL {
        let (piece, side, sign) = if first {
            (Ivl::new(t0, t0 + h), Approach::Below, 1.0)
        } else {
            (Ivl::new(t1 - h, t1), Approach::Above, -1.0)
        };
        let (_, [tx, ty]) = enclose(pc, piece, side);
        let (tx, ty) = (Ivl::from(sign) * tx, Ivl::from(sign) * ty);
        let cross = tx * Ivl::from(dy) - ty * Ivl::from(dx);
        if cross.lo > 0.0 || cross.hi < 0.0 {
            return Ok(h);
        }
        h *= 0.5;
    }
    let at = if first { t0 } else { t1 };
    Err(SegmentCrossesLoop { t: [at, at] })
}

/// Whether the pcurve's pieces over `[lo, hi]` are apart from the segment `a b`: an interval that
/// meets it is halved, and one still meeting it at the finest level is refused.
fn apart_over(
    pc: &NurbsCurve<2>,
    [lo, hi]: [f64; 2],
    a: [f64; 2],
    b: [f64; 2],
) -> Result<(), SegmentCrossesLoop> {
    let mut stack = vec![([lo, hi], 0_u32)];
    while let Some(([t0, t1], level)) = stack.pop() {
        if t0 >= t1 {
            continue;
        }
        let (point, _) = enclose(pc, Ivl::new(t0, t1), Approach::Above);
        if apart(point, a, b) {
            continue;
        }
        // An interval holding a knot is split at it, not halved: only an interval within one
        // piece narrows with halving.
        if let Some(knot) = pc.knots().iter().copied().find(|&k| t0 < k && k < t1) {
            stack.push(([knot, t1], level));
            stack.push(([t0, knot], level));
            continue;
        }
        if level == MAX_LEVEL {
            return Err(SegmentCrossesLoop { t: [t0, t1] });
        }
        let mid = t0 + (t1 - t0) * 0.5;
        stack.push(([mid, t1], level + 1));
        stack.push(([t0, mid], level + 1));
    }
    Ok(())
}

/// The segment from `a` to `b` in the parameters is inside the face whose loops' pcurves are
/// `pcurves`: for each pcurve, the pieces that leave one of its ends are excluded from that end,
/// and the rest is apart from the segment.
///
/// # Errors
/// [`SegmentCrossesLoop`] for a piece not proved apart from the segment, or a tangent at an end
/// parallel to it.
pub(crate) fn segment_inside<'c>(
    pcurves: impl IntoIterator<Item = &'c NurbsCurve<2>>,
    a: [f64; 2],
    b: [f64; 2],
) -> Result<(), SegmentCrossesLoop> {
    for pc in pcurves {
        let domain = pc.domain();
        let ends = [domain.min(), domain.max()];
        let [mut lo, mut hi] = ends;
        for (end, other) in [(a, b), (b, a)] {
            let dir = [other[0] - end[0], other[1] - end[1]];
            if pc.points().first().is_some_and(|&e| is_end(e, end)) {
                lo = ends[0] + leave(pc, ends, dir, true)?;
            }
            if pc.points().last().is_some_and(|&e| is_end(e, end)) {
                hi = ends[1] - leave(pc, ends, dir, false)?;
            }
        }
        apart_over(pc, [lo, hi], a, b)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;

    fn seg(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![a, b],
            None,
        )
        .unwrap()
    }

    /// An outer loop whose last pcurve ends an ulp off the anchor is inside the segment from it.
    #[test]
    fn an_outer_loop_ending_an_ulp_off_the_anchor_is_inside() {
        let ulp = f64::from_bits(0.1_f64.to_bits() + 1);
        let outer = [
            seg([0.1, 0.2], [0.9, 0.2]),
            seg([0.9, 0.2], [0.9, 0.8]),
            seg([0.9, 0.8], [0.1, 0.8]),
            seg([0.1, 0.8], [ulp, 0.2]),
        ];
        segment_inside(&outer, [0.1, 0.2], [0.5, 0.5]).unwrap();
    }

    /// A pcurve across the segment is refused where it meets it; one beside it is apart.
    #[test]
    fn a_pcurve_across_the_segment_is_refused() {
        let across = seg([0.3, 0.0], [0.3, 1.0]);
        let got = segment_inside([&across], [0.1, 0.2], [0.5, 0.5]);
        // It meets the segment at (0.3, 0.35), t = 0.35.
        let [t0, t1] = got.expect_err("crosses").t;
        assert!(
            t0 <= 0.35 && 0.35 <= t1 && t1 - t0 <= 1.0 / 1024.0,
            "[{t0}, {t1}]"
        );
        let beside = seg([0.0, 0.9], [1.0, 0.9]);
        segment_inside([&beside], [0.1, 0.2], [0.5, 0.5]).unwrap();
    }

    /// A pcurve leaving an end of the segment along it is refused at that end.
    #[test]
    fn a_pcurve_leaving_along_the_segment_is_refused() {
        let along = seg([0.1, 0.2], [0.9, 0.8]);
        let got = segment_inside([&along], [0.1, 0.2], [0.5, 0.5]);
        assert_eq!(got, Err(SegmentCrossesLoop { t: [0.0, 0.0] }));
    }

    /// A pcurve with a corner at its knot keeps each piece's tangent there: the piece leaving
    /// the anchor is proved at the knot, its own piece's tangent alone, though the next piece
    /// turns to the other side of the segment's direction.
    #[test]
    fn a_corner_does_not_join_the_tangents_of_its_pieces() {
        let pc = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
            vec![[0.1, 0.2], [0.6, 0.2], [0.6, 0.9]],
            None,
        )
        .unwrap();
        let (a, b) = ([0.1, 0.2], [0.5, 0.5]);
        assert_eq!(
            leave(&pc, [0.0, 1.0], [b[0] - a[0], b[1] - a[1]], true),
            Ok(0.5)
        );
        segment_inside([&pc], a, b).unwrap();
    }
}
