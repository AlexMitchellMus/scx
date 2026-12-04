// Written for solidcorex. Apache-2.0.

//! Where a chamfer of unequal sizes takes its offsets on a chain of curved supports
//! (research 80 row `BL54b`).
//!
//! A chamfer's sizes are turned into fixed offsets once, at its chain's wedge
//! ([`crate::chain::measure_chain`]). On curved supports the wedge changes along the chain,
//! and the setbacks with it: measured at wedge `a`, the setback along the first face at wedge
//! `w` is `(d_1 - d_2 cos a + (d_2 - d_1 cos a) cos w) / (sin a sin w)`, which falls as `w`
//! grows. Equal sizes never fold, but unequal ones can reach zero, then turn negative, where
//! the wedge opens past the measured one. The chamfer is then measured at the least wedge past
//! the chain's at which no station folds, found from a certified upper bound on the widest
//! wedge along the chain ([`widest_wedge`]): the pin's rule, rewritten here over scx's
//! enclosures.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_brep::record::UseGeom;
use scx_brep::{Brep, EdgeId};
use scx_curve::Curve2;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::TraceError;
use crate::chain::{Chain, Measured, accuracy, curve_of};
use crate::size::Size;

/// The most pieces [`widest_wedge`] splits an edge into. A piece's enclosure narrows in
/// proportion to its length, so a bound that has not met its gap by then is taken as it
/// is: still proved, only less tight.
const MAX_PIECES: usize = 1 << 12;

/// How many of a chain's edge tolerances the smallest setback keeps at the widest wedge.
const FOLD_MARGIN: f64 = 1000.0;

/// `measured` with each link's chamfer wedge moved past where unequal sizes fold: every link
/// of unequal setbacks on a chain with no link between planes is measured at
/// [`unfolded_wedge`] of the chain's widest wedge. A link of unequal setbacks on a chain with
/// a planar link keeps the planar wedge, which the sizes must hold on the planes (the pin has
/// no fold check there either; a fold along the march is refused by its run). Every link
/// then takes fixed offsets at its wedge, except a conflicting link of equal setbacks, which
/// keeps its own wedge and is held (research 80, row `BL54c`). A link whose size does not convert
/// at its wedge is left as it is, for its run to refuse.
///
/// A chain of one closed edge has no point of its own but where its wedge is widest: its
/// middle is opposite the seam, which is the edge's parameterisation, not the body. Such a
/// rim is measured at its widest wedge ([`widest_wedge`]'s station), so the chamfer is the
/// same wherever the seam lies; measured there, no station opens past it to fold.
///
/// # Errors
///
/// [`TraceError::WedgeUnbounded`] where an edge's widest wedge cannot be bounded; the
/// budget's.
pub(crate) fn unfold(
    body: &Brep,
    chain: &Chain,
    asked: &Size,
    section: Section,
    mut measured: Vec<Measured>,
    budget: &mut Budget,
) -> Result<Vec<Measured>, TraceError> {
    // only a chamfer's sizes turn into offsets at a wedge
    if !matches!(asked, Size::Chamfer(_)) {
        return Ok(measured);
    }
    let zone = body.resolution().zone().mm();
    let planar = measured.iter().any(|m| m.between_planes);
    let links = chain.links();
    let tolerance = links
        .iter()
        .filter_map(|l| body.edge(l.edge()))
        .map(|e| accuracy(body, e))
        .fold(zone, f64::max);
    let margin = FOLD_MARGIN * tolerance;
    let ring = chain.is_closed() && links.len() == 1;
    let mut opens: Option<f64> = None;
    for (k, link) in links.iter().enumerate() {
        let Some(m) = measured.get(k).copied() else {
            continue;
        };
        let (Ok(reading), Some(mut wedge), false) = (m.reading, m.wedge, m.conflicting) else {
            continue;
        };
        let Ok(mut at) = asked.at_wedge(link.edge(), reading.faces, wedge, section) else {
            continue;
        };
        let moved = if ring && !planar {
            // the bound's gap moves the fold test's numerator by at most `|d_2 - d_1 cos a|
            // <= d_1 + d_2` times it: one tolerance, a thousandth of the margin
            let [d1, d2] = at.setbacks;
            let widest = widest_wedge(
                body,
                link.edge(),
                tolerance / (d1 + d2),
                true,
                &|_| false,
                budget,
            )?;
            wedge = widest.station.unwrap_or(wedge);
            let Ok(there) = asked.at_wedge(link.edge(), reading.faces, wedge, section) else {
                continue;
            };
            at = there;
            Some(unfolded_wedge(wedge, at.setbacks, widest.bound, margin))
        } else if at.setbacks[0] == at.setbacks[1] {
            Some(wedge)
        } else if planar {
            None
        } else {
            let [d1, d2] = at.setbacks;
            let widest = if let Some(w) = opens {
                w
            } else {
                // the chain's widest wedge, bounded once: every link is measured at the same
                // narrowest wedge. A link may stop as soon as its bound is clear of the fold:
                // the chain's is the widest of the links', and a bound past the fold is
                // brought to the gap.
                let clear = |w: f64| unfolded_wedge(wedge, [d1, d2], w, margin) <= wedge;
                let gap = tolerance / (d1 + d2);
                let mut w = wedge;
                for (j, l) in links.iter().enumerate() {
                    if measured.get(j).is_some_and(|o| o.wedge.is_some()) {
                        w = w.max(widest_wedge(body, l.edge(), gap, false, &clear, budget)?.bound);
                    }
                }
                opens = Some(w);
                w
            };
            Some(unfolded_wedge(wedge, [d1, d2], widest, margin))
        };
        if let (Some(slot), Some(w)) = (measured.get_mut(k), moved) {
            slot.wedge = Some(w);
        }
    }
    Ok(measured)
}

/// The wedge a chamfer of setbacks `setbacks` is measured at, on a chain measured at
/// `narrowest` whose faces open to at most `widest`: `narrowest`, or the least wedge past it
/// at which no setback falls below `margin`. Measured at `a`, the setback along a face at
/// wedge `w` is `(d_1 - d_2 cos a + (d_2 - d_1 cos a) cos w) / (sin a sin w)`, which falls as
/// `w` grows; `sin a <= 1`, so it is at least `margin` where the numerator is at least
/// `margin sin w`, a bound on `cos a` for each face. Equal setbacks never fold. The bound
/// stops at `widest`, where the setbacks are as asked.
pub(crate) fn unfolded_wedge(narrowest: f64, setbacks: [f64; 2], widest: f64, margin: f64) -> f64 {
    let [d1, d2] = setbacks;
    let (sin_w, cos_w) = (fmath::sin(widest), fmath::cos(widest));
    let mut most = 1.0_f64;
    for (a, b) in [(d1, d2), (d2, d1)] {
        let across = b + a * cos_w;
        if across > 0.0 {
            most = most.min((a + b * cos_w - margin * sin_w) / across);
        }
    }
    // clamp: constant bounds, the lower below the upper (cannot panic)
    let least = fmath::acos(most.clamp(-1.0, 1.0));
    narrowest.max(least.min(widest))
}

/// A piece of an edge's parameter with the lower end of its enclosed wedge cosine.
struct Piece {
    lo: f64,
    a: f64,
    z: f64,
}

impl PartialEq for Piece {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Piece {}

impl PartialOrd for Piece {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Piece {
    // the lowest cosine first: the widest wedge
    fn cmp(&self, other: &Self) -> Ordering {
        other.lo.total_cmp(&self.lo)
    }
}

/// The widest wedge along an edge, as [`widest_wedge`] finds it.
pub(crate) struct Widest {
    /// An upper bound on the wedge anywhere along the edge, rounded up.
    pub(crate) bound: f64,
    /// The wedge at its widest station, where it was asked for and found: the least of the
    /// cosines read at single parameters, refined in each run of pieces that may hold it.
    pub(crate) station: Option<f64>,
}

/// The widest wedge between the faces of edge `e` anywhere along it (radians, the angle
/// between the directions into the faces, as a reading's `into` give it).
///
/// Across the edge, the directions into the faces are the faces' normals turned a quarter
/// about the tangent, each by its use's sense, so the wedge's cosine is `s_0 s_1 n_0 . n_1 /
/// (|n_0| |n_1|)` with `n` the natural normals `S_u x S_v` and `s` the uses' senses. Each
/// piece of the edge's interval encloses it from the faces' normals over the box its
/// pcurves reach there ([`Surface::normal_direction_over`], [`Curve2::enclose_over`]); the
/// piece with the lowest lower end is halved until that end is within `gap` of the least cosine
/// enclosed at a single parameter, until `clear` holds of the bound so far, or until
/// [`MAX_PIECES`] are reached. The bound is the wedge of the lowest lower end, rounded up,
/// so it holds wherever along the edge the widest wedge lies.
///
/// With `station`, the pieces whose lower ends reach the least cosine read so far hold the
/// widest station; each contiguous run of them is searched (golden section on the cosine
/// read at single parameters) and the least found is the station's wedge. It depends on
/// the edge's geometry, not on where its parameter starts.
///
/// # Errors
///
/// [`TraceError::WedgeUnbounded`] for an edge without two pcurve uses, or one whose least
/// cosine is not enclosed above -1 (normals not enclosed clear of zero length in the pieces
/// allowed); the budget's (one unit per enclosure).
pub(crate) fn widest_wedge(
    body: &Brep,
    e: EdgeId,
    gap: f64,
    station: bool,
    clear: &dyn Fn(f64) -> bool,
    budget: &mut Budget,
) -> Result<Widest, TraceError> {
    let unbounded = TraceError::WedgeUnbounded { edge: e };
    let (_, [t0, t1]) = curve_of(body, e)?;
    let edge = body.edge(e).ok_or(TraceError::NoEdge { edge: e })?;
    let mut sides: Vec<(&Surface, &Curve2, Sense)> = Vec::with_capacity(2);
    for u in edge.uses() {
        let UseGeom::Pcurve { curve, .. } = u.geom() else {
            return Err(unbounded);
        };
        sides.push((u.face().surface(), curve, u.sense()));
    }
    let [(s0, p0, e0), (s1, p1, e1)] = sides.as_slice() else {
        return Err(unbounded);
    };
    let sign = if e0 == e1 { 1.0 } else { -1.0 };
    let (t0, t1) = (t0.min(t1), t0.max(t1));
    let mut cos_over = |a: f64, z: f64| -> Result<Ivl, TraceError> {
        budget.charge(1)?;
        let normal = |s: &Surface, p: &Curve2| {
            let uv = if a < z {
                p.enclose_over(a, z)
            } else {
                p.point_over(Ivl::from(a))
            };
            let box_of = |x: Ivl| Extent1d::new(x.lo, x.hi);
            let uv = match s {
                Surface::Procedural(_) => on_poles(p, uv),
                _ => uv,
            };
            s.normal_direction_over(Extent2d::from_intervals(box_of(uv.x)?, box_of(uv.y)?))
        };
        // a piece whose normals are not enclosed clear of zero length holds every cosine:
        // it is halved until they are, or the bound refuses
        let anything = Ivl::new(-1.0, 1.0);
        let (Some(n0), Some(n1)) = (normal(s0, p0), normal(s1, p1)) else {
            return Ok(anything);
        };
        let (l0, l1) = (length(n0), length(n1));
        if !(l0.lo > 0.0 && l1.lo > 0.0) {
            return Ok(anything);
        }
        let c = n0.dot(n1) / (l0 * l1);
        Ok(if sign > 0.0 { c } else { -c })
    };
    let bound_of = |lo: f64| round_up(fmath::acos(lo.max(-1.0))).min(std::f64::consts::PI);
    // the least cosine proved at one parameter: an upper bound on the least of all
    let mut most = cos_over(0.5 * (t0 + t1), 0.5 * (t0 + t1))?.hi;
    let mut pieces = BinaryHeap::new();
    pieces.push(Piece {
        lo: cos_over(t0, t1)?.lo,
        a: t0,
        z: t1,
    });
    while pieces.len() <= MAX_PIECES {
        let Some(piece) = pieces.pop() else {
            break;
        };
        let m = 0.5 * (piece.a + piece.z);
        // halved while it is past the gap, its bound not yet clear, and its middle splits it
        let open = most - piece.lo > gap && !clear(bound_of(piece.lo));
        if !(open && piece.a < m && m < piece.z) {
            pieces.push(piece);
            break;
        }
        most = most.min(cos_over(m, m)?.hi);
        for (a, z) in [(piece.a, m), (m, piece.z)] {
            pieces.push(Piece {
                lo: cos_over(a, z)?.lo,
                a,
                z,
            });
        }
    }
    let least = pieces.iter().fold(f64::INFINITY, |l, p| l.min(p.lo));
    // a cosine not enclosed above -1 leaves the wedge unbounded below pi
    if !(least.is_finite() && least > -1.0) {
        return Err(unbounded);
    }
    let bound = bound_of(least);
    if !station {
        return Ok(Widest {
            bound,
            station: None,
        });
    }
    // the runs of pieces that may hold the least cosine, in order along the edge
    let mut held: Vec<(f64, f64)> = pieces
        .into_iter()
        .filter(|p| p.lo <= most)
        .map(|p| (p.a, p.z))
        .collect();
    held.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for (a, z) in held {
        match runs.last_mut() {
            Some(run) if run.1 == a => run.1 = z,
            _ => runs.push((a, z)),
        }
    }
    let mut read = |t: f64| cos_over(t, t).map(|c| 0.5 * (c.lo + c.hi));
    let mut lowest = f64::INFINITY;
    for (a, z) in runs {
        lowest = lowest.min(golden(&mut read, a, z)?);
    }
    let wedge = fmath::acos(lowest.clamp(-1.0, 1.0)).min(bound);
    Ok(Widest {
        bound,
        station: wedge.is_finite().then_some(wedge),
    })
}

/// The least of `f` found on `[a, z]` by golden section, its ends included; the search
/// stops when the bracket no longer narrows in floating point.
fn golden(
    f: &mut dyn FnMut(f64) -> Result<f64, TraceError>,
    a: f64,
    z: f64,
) -> Result<f64, TraceError> {
    const R: f64 = 0.618_033_988_749_894_8;
    let (mut a, mut z) = (a, z);
    let (fa, fz) = (f(a)?, f(z)?);
    let (mut x, mut y) = (z - R * (z - a), a + R * (z - a));
    let (mut fx, mut fy) = (f(x)?, f(y)?);
    let mut least = fa.min(fz);
    // a cosine read the same to rounding at four points across the run is taken as level
    // there: any station in it reads that wedge
    let spread = fa.max(fz).max(fx).max(fy) - least.min(fx).min(fy);
    if spread <= 4.0 * f64::EPSILON {
        return Ok(least.min(fx).min(fy));
    }
    for _ in 0..200 {
        if !(a < x && x < y && y < z) {
            break;
        }
        if fx <= fy {
            z = y;
            (y, fy) = (x, fx);
            x = z - R * (z - a);
            fx = f(x)?;
        } else {
            a = x;
            (x, fx) = (y, fy);
            y = a + R * (z - a);
            fy = f(y)?;
        }
    }
    least = least.min(fx).min(fy);
    Ok(least)
}

/// `uv`, an enclosure of values of `p`, cut to the box of its poles, which holds them all where
/// the weights are positive: along a side of its surface's box the enclosure rounds past it,
/// and an offset has its normal from its base only over the box.
fn on_poles(p: &Curve2, uv: Point2<Ivl>) -> Point2<Ivl> {
    let Curve2::Nurbs(c) = p else {
        return uv;
    };
    if c.weights().is_some_and(|w| !w.iter().all(|&w| w > 0.0)) {
        return uv;
    }
    let cut = |x: Ivl, k: usize| {
        let poles = c.points().iter().filter_map(|q| q.get(k));
        let (lo, hi) = poles.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &q| {
            (l.min(q), h.max(q))
        });
        let (a, b) = (x.lo.max(lo), x.hi.min(hi));
        if a <= b { Ivl::new(a, b) } else { x }
    };
    Point2::new(cut(uv.x, 0), cut(uv.y, 1))
}

/// The length of `n`, enclosed: each component's square never below zero (`x * x` takes its
/// factors as independent, so where `x` holds zero its lower end would be negative).
fn length(n: Vec3<Ivl>) -> Ivl {
    let sq = |x: Ivl| {
        let (least, most) = (x.mig(), x.mag());
        Ivl::checked(least * least, most * most)
    };
    (sq(n.x) + sq(n.y) + sq(n.z)).sqrt()
}

#[cfg(test)]
mod tests {
    use super::unfolded_wedge;
    use scx_num::fmath::{cos, sin};

    /// The setback along the face of size `a` at wedge `w`, measured at `at`.
    fn setback(a: f64, b: f64, at: f64, w: f64) -> f64 {
        (a - b * cos(at) + (b - a * cos(at)) * cos(w)) / (sin(at) * sin(w))
    }

    #[test]
    fn equal_setbacks_keep_the_narrowest_wedge() {
        let (lo, hi) = (70f64.to_radians(), 110f64.to_radians());
        assert_eq!(unfolded_wedge(lo, [1.0, 1.0], hi, 1e-2), lo);
    }

    #[test]
    fn unequal_setbacks_move_past_where_they_fold() {
        // the tilted bar's rim: measured at 70 degrees the second setback is gone by 110
        let (lo, hi, margin) = (70f64.to_radians(), 110f64.to_radians(), 1e-2);
        assert!(setback(0.6, 1.0, lo, hi) < 0.0);
        let at = unfolded_wedge(lo, [1.0, 0.6], hi, margin);
        assert!(lo < at && at < hi, "{at}");
        for w in [lo, 0.5 * (lo + hi), hi] {
            for (a, b) in [(1.0, 0.6), (0.6, 1.0)] {
                assert!(setback(a, b, at, w) >= margin * (1.0 - 1e-12), "{w} {a}");
            }
        }
        // the least such wedge: the smaller setback's numerator meets the margin at the widest
        let met = setback(0.6, 1.0, at, hi) * sin(at) * sin(hi);
        assert!((met - margin * sin(hi)).abs() < 1e-9, "{met}");
    }
}
