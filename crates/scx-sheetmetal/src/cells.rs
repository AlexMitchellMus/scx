// Written for solidcorex. Apache-2.0.
//! The parts of a pcurve piece, each on one knot cell of the surface it is drawn on, or a sliver
//! about a crossing (ported from the pin's `develop/cells.rs`): where an edge developed on a
//! certified-flat B-spline surface ([`crate::certify_flat`]) is cut so that each part is
//! developed on one cell's polynomial.
//!
//! Each part lies on one closed knot cell `[ku, kv]` (the closed cell holds its boundary, so a
//! curve that runs along a knot line is in the lower cell, or the lowest certified one). A
//! crossing of a knot line leaves a sliver: a part with no cell, of width below rounding, about
//! the crossing, which reaches the spans on both sides.
//!
//! The cut is decided per coordinate with interval enclosures of the curve's value and its
//! derivative on its own piece ([`NurbsCurve::jet_on_piece`]): a coordinate is monotone on an
//! interval when its derivative's enclosure keeps one sign, and the cut is refined until it is,
//! at most [`crate::LINE_LEVELS`] times. Each crossing is located by bisection to the last
//! parameter certainly before the line and the first certainly past it. The curve's control
//! hull (the convex hull property) decides the common case with no derivative at all.
//!
//! | pin (`develop/cells.rs`) | here |
//! |---|---|
//! | `parts(k, &NurbsCurve, piece, t0, t1, &Nurbs, certified) -> Result<Vec<Part>>` | [`parts`]`(&NurbsCurve<2>, piece, [t0, t1], &NurbsSurface<3>, certified) -> Result<Vec<Part>, CellRefusal>` |
//! | `curve_derivs_over(pc, t, order, Some(piece))` | [`NurbsCurve::jet_on_piece`] |
//! | `NotFinite`, `NotSpline` (a piece that is not a span), `OffSurface`, `KnotLine` | [`CellRefusal`] |
//! | `k.check_cancelled` per level | none: at most `2^6` cuts a level, six levels, and this layer has no context to cancel |
//! | `Piece = (f64, f64, Option<usize>, [usize; 2])` | [`Piece`], named fields |
//!
//! References: R. E. Moore, *Interval Analysis* (1966); L. Piegl, W. Tiller, *The NURBS Book*
//! (1997), the convex hull property of a B-spline curve's control points.

use core::fmt;

use scx_num::eft::two_prod;
use scx_num::interval::Ivl;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::spline_flat::LINE_LEVELS;

/// A part of a pcurve's parameter: on one closed knot cell of the surface, or a sliver
/// (`cell: None`) about a crossing of a knot line, where the curve is on one cell or the other
/// within rounding.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Part {
    /// The parameter range `[start, end]` of the part.
    pub(crate) t: [f64; 2],
    /// The closed knot cell `[ku, kv]` holding the part, or `None` for a sliver.
    pub(crate) cell: Option<[usize; 2]>,
    /// For u and for v, the lowest and highest knot span the part may lie on: its own cell's
    /// span for a part on one cell, both sides of every line a sliver crosses.
    pub(crate) reach: [[usize; 2]; 2],
}

/// Why [`parts`] does not cut a pcurve piece into cells.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum CellRefusal {
    /// An end of the parameter range is not finite.
    NotFinite,
    /// `piece` is not a knot span of the pcurve.
    NotAPiece {
        /// The span asked for.
        piece: usize,
    },
    /// The curve leaves the surface's knot range over `t`.
    OffSurface {
        /// The parameter range.
        t: [f64; 2],
    },
    /// Over `t` the curve touches a knot line, or is not proved on one piece by the last level.
    KnotLine {
        /// The parameter range.
        t: [f64; 2],
    },
}

impl fmt::Display for CellRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::NotFinite => f.write_str("the pcurve's parameter range is not finite"),
            Self::NotAPiece { piece } => write!(f, "span {piece} is not a piece of the pcurve"),
            Self::OffSurface { t: [a, b] } => {
                write!(
                    f,
                    "the pcurve leaves the surface's knots between {a} and {b}"
                )
            }
            Self::KnotLine { t: [a, b] } => write!(
                f,
                "the pcurve touches a knot line between {a} and {b}, or is not proved on one cell there"
            ),
        }
    }
}

impl core::error::Error for CellRefusal {}

/// One coordinate's part.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Piece {
    a: f64,
    b: f64,
    /// The span it lies on; `None` for a sliver.
    span: Option<usize>,
    /// The lowest and highest span it may lie on.
    reach: [usize; 2],
}

/// A piece on the one span `s`.
const fn on_span(a: f64, b: f64, s: usize) -> Piece {
    Piece {
        a,
        b,
        span: Some(s),
        reach: [s, s],
    }
}

/// One direction of the surface's knots: the knots, the degree and the control count.
#[derive(Clone, Copy)]
struct Knots<'k> {
    at: &'k [f64],
    p: usize,
    n: usize,
}

impl Knots<'_> {
    /// The distinct knots strictly inside the knot range `[knots[p], knots[n]]`, ascending.
    fn lines(self) -> Vec<f64> {
        let (Some(&lo), Some(&hi)) = (self.at.get(self.p), self.at.get(self.n)) else {
            return Vec::new();
        };
        let mut out: Vec<f64> = Vec::new();
        for &x in self.at {
            if lo < x && x < hi && out.last() != Some(&x) {
                out.push(x);
            }
        }
        out
    }

    /// The first span `k` in `p..n` (`knots[k] < knots[k + 1]`) whose ends satisfy `pred`.
    fn span_where(self, pred: impl Fn(f64, f64) -> bool) -> Option<usize> {
        (self.p..self.n).find(|&k| match (self.at.get(k), self.at.get(k + 1)) {
            (Some(&a), Some(&b)) => a < b && pred(a, b),
            _ => false,
        })
    }

    /// The span ending at the knot `x`.
    fn span_ending_at(self, x: f64) -> Option<usize> {
        self.span_where(|_, b| b == x)
    }

    /// The span starting at the knot `x`.
    fn span_starting_at(self, x: f64) -> Option<usize> {
        self.span_where(|a, _| a == x)
    }

    /// The lowest span whose closed range holds `[lo, hi]`, first clamped to the knot range
    /// (the caller has proved the curve inside it, so an enclosure past an end is rounding);
    /// among those, the lowest `certified` one, else the lowest.
    fn closed_span(self, lo: f64, hi: f64, certified: impl Fn(usize) -> bool) -> Option<usize> {
        let first = *self.at.get(self.p)?;
        let last = *self.at.get(self.n)?;
        let (lo, hi) = (lo.max(first), hi.min(last));
        let holding: Vec<usize> = (self.p..self.n)
            .filter(|&k| match (self.at.get(k), self.at.get(k + 1)) {
                (Some(&a), Some(&b)) => a < b && a <= lo && hi <= b,
                _ => false,
            })
            .collect();
        holding
            .iter()
            .copied()
            .find(|&k| certified(k))
            .or_else(|| holding.first().copied())
    }

    /// The span on the near side of the knot `x`, going up or down the coordinate.
    fn near_side(self, x: f64, up: bool) -> Option<usize> {
        if up {
            self.span_ending_at(x)
        } else {
            self.span_starting_at(x)
        }
    }

    /// The span on the far side of the knot `x`, going up or down the coordinate.
    fn far_side(self, x: f64, up: bool) -> Option<usize> {
        self.near_side(x, !up)
    }
}

/// Whether the control coordinate `c` of weight `w` is exactly within `[first, last] w`, by
/// the error-free product `x w = prod + err`.
fn inside(c: f64, w: f64, first: f64, last: f64) -> bool {
    let ((pf, ef), (pl, el)) = (two_prod(first, w), two_prod(last, w));
    (c > pf || (c == pf && ef <= 0.0)) && (c < pl || (c == pl && el >= 0.0))
}

/// The span `span`, or the refusal when the knots have none there.
fn span_or_refuse(span: Option<usize>, t: [f64; 2]) -> Result<usize, CellRefusal> {
    span.ok_or(CellRefusal::KnotLine { t })
}

/// The last `t` in `[lo, hi]` where `pred` holds, given it holds at `lo` and fails at `hi`:
/// halved until no double lies strictly between (at most one halving per bit).
fn last_true(
    mut pred: impl FnMut(f64) -> Result<bool, CellRefusal>,
    mut lo: f64,
    mut hi: f64,
) -> Result<f64, CellRefusal> {
    loop {
        let m = lo + 0.5 * (hi - lo);
        if !(m > lo && m < hi) {
            return Ok(lo);
        }
        if pred(m)? {
            lo = m;
        } else {
            hi = m;
        }
    }
}

/// The first `t` in `[lo, hi]` where `pred` holds, given it fails at `lo` and holds at `hi`.
fn first_true(
    mut pred: impl FnMut(f64) -> Result<bool, CellRefusal>,
    mut lo: f64,
    mut hi: f64,
) -> Result<f64, CellRefusal> {
    loop {
        let m = lo + 0.5 * (hi - lo);
        if !(m > lo && m < hi) {
            return Ok(hi);
        }
        if pred(m)? {
            hi = m;
        } else {
            lo = m;
        }
    }
}

/// The pcurve on its piece: its control coordinates and the enclosures of its value and slope.
struct OnPiece<'c> {
    pc: &'c NurbsCurve<2>,
    piece: usize,
}

impl OnPiece<'_> {
    /// The enclosure of coordinate `d` of the curve's value over `t`, on the piece.
    fn value(&self, d: usize, t: Ivl) -> Result<Ivl, CellRefusal> {
        let (x, []) = self
            .pc
            .jet_on_piece::<Ivl, 0>(self.piece, t)
            .ok_or(CellRefusal::NotAPiece { piece: self.piece })?;
        x.get(d)
            .copied()
            .ok_or(CellRefusal::NotAPiece { piece: self.piece })
    }

    /// The enclosures of coordinate `d` of the value and the first derivative over `[a, b]`.
    fn value_and_slope(&self, d: usize, a: f64, b: f64) -> Result<(Ivl, Ivl), CellRefusal> {
        let (x, [x1]) = self
            .pc
            .jet_on_piece::<Ivl, 1>(self.piece, Ivl::new(a, b))
            .ok_or(CellRefusal::NotAPiece { piece: self.piece })?;
        match (x.get(d), x1.get(d)) {
            (Some(&x), Some(&x1)) => Ok((x, x1)),
            _ => Err(CellRefusal::NotAPiece { piece: self.piece }),
        }
    }

    /// The piece's control coordinates `d` as stored, `(c w, w)` (`w = 1` for a polynomial).
    fn controls(&self, d: usize) -> Result<Vec<(f64, f64)>, CellRefusal> {
        let not_a_piece = CellRefusal::NotAPiece { piece: self.piece };
        let first = self
            .piece
            .checked_sub(self.pc.degree())
            .ok_or(not_a_piece)?;
        let range = first..=self.piece;
        let controls: Option<Vec<(f64, f64)>> = match (self.pc.weighted_points(), self.pc.weights())
        {
            (Some(wp), Some(w)) => wp.get(range.clone()).zip(w.get(range)).and_then(|(p, w)| {
                p.iter()
                    .zip(w)
                    .map(|(q, &w)| q.get(d).map(|&c| (c, w)))
                    .collect()
            }),
            _ => self
                .pc
                .points()
                .get(range)
                .and_then(|p| p.iter().map(|q| q.get(d).map(|&c| (c, 1.0))).collect()),
        };
        controls.ok_or(not_a_piece)
    }
}

/// The parts of the pcurve's piece `piece` over `t = [t0, t1]`, in order, end to end, against
/// the knots of `surface`. `certified` are the surface's certified cells
/// ([`crate::SplineFlat::cells`]): a curve on a shared knot takes a span some certified cell
/// has, the lower one when both have.
///
/// # Errors
/// [`CellRefusal::NotFinite`] when an end of `t` is not finite; [`CellRefusal::NotAPiece`] when
/// `piece` is not a span of the pcurve; [`CellRefusal::OffSurface`] where the curve leaves the
/// surface's knot range; [`CellRefusal::KnotLine`] where it touches a knot line or is not
/// proved on one piece there.
pub(crate) fn parts(
    pc: &NurbsCurve<2>,
    piece: usize,
    t: [f64; 2],
    surface: &NurbsSurface<3>,
    certified: &[[usize; 2]],
) -> Result<Vec<Part>, CellRefusal> {
    let [t0, t1] = t;
    if !(t0.is_finite() && t1.is_finite()) {
        return Err(CellRefusal::NotFinite);
    }
    let on = OnPiece { pc, piece };
    let knots = |axis| {
        let kv = surface.knot_vector(axis);
        Knots {
            at: kv.knots(),
            p: kv.degree(),
            n: kv.point_count(),
        }
    };
    let pu = coordinate_parts(&on, t, knots(ParamAxis::U), 0, certified)?;
    let pv = coordinate_parts(&on, t, knots(ParamAxis::V), 1, certified)?;
    merge(&pu, &pv, t)
}

/// The intervals of the monotone cut, each with the enclosures of the coordinate and its
/// slope there: the first level (at most [`LINE_LEVELS`]) where every interval whose value
/// may meet a cut line keeps one sign of slope.
fn monotone_cut(
    on: &OnPiece<'_>,
    [t0, t1]: [f64; 2],
    d: usize,
    cut_lines: &[f64],
) -> Result<Vec<(f64, f64, Ivl, Ivl)>, CellRefusal> {
    let mut level: u32 = 0;
    loop {
        let cuts = 1_u32 << level;
        let mut found: Vec<(f64, f64, Ivl, Ivl)> = Vec::new();
        let mut failing: Option<[f64; 2]> = None;
        for i in 0..cuts {
            let a = t0 + (t1 - t0) * f64::from(i) / f64::from(cuts);
            let b = if i + 1 == cuts {
                t1
            } else {
                t0 + (t1 - t0) * f64::from(i + 1) / f64::from(cuts)
            };
            let (x, x1) = on.value_and_slope(d, a, b)?;
            let has_line = cut_lines.iter().any(|&l| x.lo <= l && l <= x.hi);
            if has_line && !(x1.lo > 0.0 || x1.hi < 0.0) && failing.is_none() {
                failing = Some([a, b]);
            }
            found.push((a, b, x, x1));
        }
        match failing {
            None => return Ok(found),
            Some(t) if level == LINE_LEVELS => return Err(CellRefusal::KnotLine { t }),
            Some(_) => level += 1,
        }
    }
}

/// One coordinate (`d`: 0 for u, 1 for v) of the pcurve's piece over `t`: its parts, in order,
/// end to end.
fn coordinate_parts(
    on: &OnPiece<'_>,
    t: [f64; 2],
    k: Knots<'_>,
    d: usize,
    cells: &[[usize; 2]],
) -> Result<Vec<Piece>, CellRefusal> {
    let [t0, t1] = t;
    let certified = |s: usize| cells.iter().any(|c| c.get(d) == Some(&s));
    let (Some(&first_knot), Some(&last_knot)) = (k.at.get(k.p), k.at.get(k.n)) else {
        return Err(CellRefusal::OffSurface { t });
    };

    // 1. The control hull decides a curve inside one span with no derivative.
    let controls = on.controls(d)?;
    // A control past an end decides nothing: the curve's own enclosures decide below.
    let ends_open = !controls
        .iter()
        .all(|&(c, w)| inside(c, w, first_knot, last_knot));
    let all_unit = controls.iter().all(|&(_, w)| w == 1.0);
    let hull = controls
        .iter()
        .map(|&(c, w)| {
            if all_unit {
                Ivl::from(c)
            } else {
                Ivl::from(c) / Ivl::from(w)
            }
        })
        .reduce(Ivl::hull);
    if let Some(h) = hull.filter(|_| !ends_open)
        && let Some(s) = k.closed_span(h.lo, h.hi, certified)
    {
        return Ok(vec![on_span(t0, t1, s)]);
    }

    // 2. The monotone cut.
    let lines = k.lines();
    let mut cut_lines = lines.clone();
    if ends_open {
        cut_lines.extend([first_knot, last_knot]);
    }
    let intervals = monotone_cut(on, t, d, &cut_lines)?;

    // 3. Each interval in order: the crossings of its candidate lines, bisected.
    let mut out: Vec<Piece> = Vec::new();
    for (a, b, x, x1) in intervals {
        if ends_open {
            let value = |t: f64| on.value(d, Ivl::from(t));
            // On a monotone interval the least value is at `a` going up and at `b` going down.
            let (at_min, at_max) = if x1.lo > 0.0 { (a, b) } else { (b, a) };
            let beyond = x.hi < first_knot
                || x.lo > last_knot
                || (x.lo < first_knot && value(at_min)?.hi < first_knot)
                || (x.hi > last_knot && value(at_max)?.lo > last_knot);
            if beyond {
                return Err(CellRefusal::OffSurface { t });
            }
        }
        let mut cands: Vec<f64> = lines
            .iter()
            .copied()
            .filter(|&l| x.lo <= l && l <= x.hi)
            .collect();
        if cands.is_empty() {
            let span = k.closed_span(x.lo, x.hi, certified);
            out.push(on_span(a, b, span_or_refuse(span, [a, b])?));
            continue;
        }
        let up = x1.lo > 0.0;
        cands.sort_by(f64::total_cmp);
        if !up {
            cands.reverse();
        }
        // The coordinate's value at `t`, certainly before or after `line` in the direction of
        // travel.
        let before = |t: f64, line: f64| -> Result<bool, CellRefusal> {
            let v = on.value(d, Ivl::from(t))?;
            Ok(if up { v.hi < line } else { v.lo > line })
        };
        let after = |t: f64, line: f64| -> Result<bool, CellRefusal> {
            let v = on.value(d, Ivl::from(t))?;
            Ok(if up { v.lo > line } else { v.hi < line })
        };
        let mut cursor = a;
        let mut passed: Option<f64> = None;
        let mut ahead: Option<f64> = None;
        for &line in &cands {
            if before(b, line)? {
                ahead = Some(line);
                break;
            }
            if after(cursor, line)? {
                passed = Some(line);
                continue;
            }
            let lo = if before(cursor, line)? {
                last_true(|t| before(t, line), cursor, b)?
            } else {
                cursor
            };
            let hi = if after(b, line)? {
                first_true(|t| after(t, line), lo, b)?
            } else {
                b
            };
            if lo > cursor {
                let near = k.near_side(line, up);
                out.push(on_span(cursor, lo, span_or_refuse(near, [cursor, lo])?));
            }
            let near = span_or_refuse(k.near_side(line, up), [lo, hi])?;
            let far = span_or_refuse(k.far_side(line, up), [lo, hi])?;
            out.push(Piece {
                a: lo,
                b: hi,
                span: None,
                reach: [near.min(far), near.max(far)],
            });
            cursor = hi;
            passed = Some(line);
        }
        if b > cursor {
            let span = match (passed, ahead) {
                (Some(line), _) => k.far_side(line, up),
                (None, Some(line)) => k.near_side(line, up),
                (None, None) => k.closed_span(x.lo, x.hi, certified),
            };
            out.push(on_span(cursor, b, span_or_refuse(span, [cursor, b])?));
        }
    }
    Ok(out)
}

/// The parts of the two coordinates' pieces, merged at their break points; slivers join, and
/// so do neighbours on one cell (a cut of the monotone search is not a part).
fn merge(pu: &[Piece], pv: &[Piece], [t0, t1]: [f64; 2]) -> Result<Vec<Part>, CellRefusal> {
    let mut breaks: Vec<f64> = pu.iter().chain(pv).flat_map(|p| [p.a, p.b]).collect();
    breaks.push(t0);
    breaks.push(t1);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();

    let span_at = |pieces: &[Piece], m: f64| {
        pieces
            .iter()
            .find(|p| p.a <= m && m <= p.b)
            .map(|p| (p.span, p.reach))
    };
    let mut out: Vec<Part> = Vec::new();
    for (&a, &b) in breaks.iter().zip(breaks.iter().skip(1)) {
        if a >= b {
            continue;
        }
        let m = 0.5 * (a + b);
        let (Some((su, ru)), Some((sv, rv))) = (span_at(pu, m), span_at(pv, m)) else {
            return Err(CellRefusal::KnotLine { t: [a, b] });
        };
        let cell = su.zip(sv).map(|(ku, kv)| [ku, kv]);
        let reach = [ru, rv];
        match (out.last_mut(), cell) {
            (Some(last), None) if last.cell.is_none() => {
                last.t[1] = b;
                for (l, r) in last.reach.iter_mut().zip(reach) {
                    let [l0, l1] = *l;
                    let [r0, r1] = r;
                    *l = [l0.min(r0), l1.max(r1)];
                }
            }
            (Some(last), Some(_)) if last.cell == cell => last.t[1] = b,
            _ => out.push(Part {
                t: [a, b],
                cell,
                reach,
            }),
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// A surface on the knots `u`, `v` (`half_cone()`'s, p = 2, q = 1, by default): `parts`
    /// reads only its knots, so its control points are placeholders.
    fn surface(u: &[f64], v: &[f64]) -> NurbsSurface<3> {
        let ku = KnotVector::new(2, u.to_vec()).unwrap();
        let kv = KnotVector::new(1, v.to_vec()).unwrap();
        let (nu, nv) = (ku.point_count(), kv.point_count());
        let pts = (0..nu * nv)
            .map(|i| {
                let (r, c) = (i / nv, i % nv);
                [
                    f64::from(u32::try_from(r).unwrap()),
                    f64::from(u32::try_from(c).unwrap()),
                    0.0,
                ]
            })
            .collect();
        NurbsSurface::new(ku, kv, Net::new(nu, nv, pts).unwrap(), None).unwrap()
    }

    const U: [f64; 8] = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    const V: [f64; 4] = [0.0, 0.0, 1.0, 1.0];
    /// `half_cone_cut_in_v()`'s v knots: v cut at 1/2 as well.
    const V_CUT: [f64; 5] = [0.0, 0.0, 0.5, 1.0, 1.0];

    /// A straight pcurve from `a` to `b` over `[0, 1]`.
    fn line(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![a, b],
            None,
        )
        .unwrap()
    }

    /// A quadratic over `[0, 1]` from homogeneous controls `(x w, y w, w)`.
    fn quadratic(h: [[f64; 3]; 3]) -> NurbsCurve<2> {
        NurbsCurve::from_homogeneous(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            h.iter().map(|&[x, y, _]| [x, y]).collect(),
            h.iter().map(|&[_, _, w]| w).collect(),
        )
        .unwrap()
    }

    /// Every knot cell index pair, all taken as certified.
    fn every_cell(s: &NurbsSurface<3>) -> Vec<[usize; 2]> {
        let nu = s.knot_vector(ParamAxis::U).point_count();
        let nv = s.knot_vector(ParamAxis::V).point_count();
        (0..nu)
            .flat_map(|ku| (0..nv).map(move |kv| [ku, kv]))
            .collect()
    }

    fn run(pc: &NurbsCurve<2>, piece: usize) -> Result<Vec<Part>, CellRefusal> {
        let s = surface(&U, &V);
        parts(pc, piece, [0.0, 1.0], &s, &every_cell(&s))
    }

    /// A part on one cell: it reaches that cell's spans only.
    fn part(t0: f64, t1: f64, cell: Option<[usize; 2]>) -> Part {
        let reach = cell.map_or([[0, 0], [0, 0]], |[ku, kv]| [[ku, ku], [kv, kv]]);
        Part {
            t: [t0, t1],
            cell,
            reach,
        }
    }

    #[test]
    fn a_curve_inside_one_cell_is_one_part() {
        let got = run(&line([0.1, 0.2], [0.9, 0.8]), 1).unwrap();
        assert_eq!(got, vec![part(0.0, 1.0, Some([2, 1]))]);
    }

    #[test]
    fn a_curve_on_a_shared_knot_takes_the_certified_cell() {
        let s = surface(&U, &V);
        let got = parts(&line([1.0, 0.2], [1.0, 0.8]), 1, [0.0, 1.0], &s, &[[4, 1]]).unwrap();
        assert_eq!(got, vec![part(0.0, 1.0, Some([4, 1]))]);
    }

    #[test]
    fn a_curve_ending_on_a_knot_line_is_in_the_closed_cell() {
        let left = run(&line([0.0, 0.5], [1.0, 0.5]), 1).unwrap();
        assert_eq!(left, vec![part(0.0, 1.0, Some([2, 1]))]);
        let right = run(&line([1.0, 0.5], [2.0, 0.5]), 1).unwrap();
        assert_eq!(right, vec![part(0.0, 1.0, Some([4, 1]))]);
    }

    #[test]
    fn a_curve_along_a_knot_line_is_in_the_lower_cell() {
        let got = run(&line([1.0, 0.0], [1.0, 1.0]), 1).unwrap();
        assert_eq!(got, vec![part(0.0, 1.0, Some([2, 1]))]);
    }

    #[test]
    fn a_crossing_leaves_a_sliver_between_its_cells() {
        let got = run(&line([0.5, 0.5], [1.5, 0.5]), 1).unwrap();
        assert_eq!(got.len(), 3, "{got:?}");
        assert_eq!(got.first().map(|p| p.cell), Some(Some([2, 1])));
        assert_eq!(got.get(1).map(|p| p.cell), Some(None));
        assert_eq!(got.get(1).map(|p| p.reach), Some([[2, 4], [1, 1]]));
        assert_eq!(got.get(2).map(|p| p.cell), Some(Some([4, 1])));
        let [lo, hi] = got.get(1).map_or([f64::NAN; 2], |p| p.t);
        assert!(
            lo < 0.5 && 0.5 < hi && hi - lo <= 1e-12,
            "sliver [{lo}, {hi}]"
        );
        assert_eq!(got.first().map(|p| p.t[0]), Some(0.0));
        assert_eq!(got.last().map(|p| p.t[1]), Some(1.0));
        for (p, q) in got.iter().zip(got.iter().skip(1)) {
            assert_eq!(p.t[1], q.t[0]);
        }
    }

    #[test]
    fn a_crossing_at_a_knot_corner_reaches_every_cell_about_it() {
        // The line crosses u = 1 and v = 1/2 at once, at t = 1/2: its sliver lies on any of
        // the four cells about the corner within rounding, so it reaches all four.
        let s = surface(&U, &V_CUT);
        let got = parts(
            &line([0.5, 0.25], [1.5, 0.75]),
            1,
            [0.0, 1.0],
            &s,
            &every_cell(&s),
        )
        .unwrap();
        let sliver = got.iter().find(|p| p.cell.is_none()).expect("a sliver");
        assert!(sliver.t[0] < 0.5 && 0.5 < sliver.t[1], "{got:?}");
        assert_eq!(sliver.reach, [[2, 4], [1, 2]], "{got:?}");
        assert_eq!(got.first().and_then(|p| p.cell), Some([2, 1]));
        assert_eq!(got.last().and_then(|p| p.cell), Some([4, 2]));
    }

    #[test]
    fn a_curve_ending_on_the_last_knot_is_on_the_end_cell() {
        // Both end exactly on u = 2, the surface's last knot: never refused for the rounding of
        // an enclosure that reaches past it.
        let straight = run(&line([1.5, 0.25], [2.0, 0.75]), 1).unwrap();
        assert_eq!(straight, vec![part(0.0, 1.0, Some([4, 1]))]);
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let arc = quadratic([[1.5, 0.5, 1.0], [1.75 * w, 0.75 * w, w], [2.0, 0.5, 1.0]]);
        assert_eq!(run(&arc, 2).unwrap(), vec![part(0.0, 1.0, Some([4, 1]))]);
    }

    #[test]
    fn an_arc_inside_the_knots_with_its_middle_control_past_them_is_accepted() {
        // A quarter arc about (1.6, 0.5) of radius 0.35 reaches u = 1.95, inside the last knot
        // 2, while its middle control lies at 1.6 + 0.35 sqrt 2 = 2.095, past it.
        let (c, r) = (1.6, 0.35);
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let d = r * w;
        let pc = quadratic([
            [c + d, 0.5 - d, 1.0],
            [(c + r / w) * w, 0.5 * w, w],
            [c + d, 0.5 + d, 1.0],
        ]);
        assert!(
            c + r / w > 2.0 && c + r < 2.0,
            "the middle control is past the end"
        );
        assert_eq!(run(&pc, 2).unwrap(), vec![part(0.0, 1.0, Some([4, 1]))]);
    }

    #[test]
    fn a_curve_past_the_knots_is_refused_not_extended() {
        let got = run(&line([2.5, 0.25], [3.0, 0.75]), 1);
        assert!(
            matches!(got, Err(CellRefusal::OffSurface { .. })),
            "{got:?}"
        );
    }

    #[test]
    fn a_curve_touching_a_knot_line_is_refused() {
        // u(t) = 0.5 + 2 t (1 - t) reaches the knot line u = 1 at t = 1/2 and turns back.
        let pc = quadratic([[0.5, 0.2, 1.0], [1.5, 0.5, 1.0], [0.5, 0.8, 1.0]]);
        let got = run(&pc, 2);
        assert!(matches!(got, Err(CellRefusal::KnotLine { .. })), "{got:?}");
    }

    #[test]
    fn a_rational_arc_inside_a_cell_is_one_part() {
        let w = 2.0;
        let pc = quadratic([[0.2, 0.2, 1.0], [0.8 * w, 0.2 * w, w], [0.8, 0.8, 1.0]]);
        assert_eq!(run(&pc, 2).unwrap(), vec![part(0.0, 1.0, Some([2, 1]))]);
    }

    #[test]
    fn refusals_of_the_input() {
        let pc = line([0.1, 0.2], [0.9, 0.8]);
        let s = surface(&U, &V);
        assert_eq!(
            parts(&pc, 1, [0.0, f64::NAN], &s, &[]),
            Err(CellRefusal::NotFinite)
        );
        assert_eq!(
            parts(&pc, 0, [0.0, 1.0], &s, &[]),
            Err(CellRefusal::NotAPiece { piece: 0 })
        );
    }
}
