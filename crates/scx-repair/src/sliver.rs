// Written for solidcorex. Apache-2.0.
//! Sliver collapse by certified coincidence (research 75 §7, RP3).
//!
//! A sliver is a face of one loop bounded by two different edges between the same two
//! vertices. When the two curves are certified within the kept edge's reach of each other,
//! the face is one curve the body records twice: the heal removes the face, merges the other
//! edge (`gone`) into the kept one, and gives each face across `gone` a use of the kept
//! edge in its place. Two places make one:
//!
//! - **Input slivers** ([`Sliver`] items): two-edge faces of the body, away from every
//!   short-edge cluster, whose curves' midpoints are within the larger of the two edges'
//!   reaches (the check's coincidence of two vertices, on the curves). A two-edge face
//!   farther apart (a half disc) is a face, not an item.
//! - **Slivers a cluster leaves**: a loop that a cluster would leave with two line uses
//!   between the same two vertices (the chamfer wall once both its ends are merged). The
//!   cluster's item collapses it, with both lines as it rebuilt them.
//!
//! **Certified, as RP1's edits are.** The collapse is done only when:
//!
//! - the two curves are within the kept edge's reach of each other ([`NotCoincident`]).
//!   Two lines are held at their ends: run over their own intervals in step, their
//!   difference is affine in the parameter, so its largest value is at an end, and both
//!   ends are enclosed in intervals; that bounds the Hausdorff distance both ways. Any other
//!   pair goes to `scx_surface::curve_curve_gap`, both ways, on a search budget of its own
//!   capped at 1024 units: a gap on the reach, which no bracket separates from it, is
//!   refused there with the bracket reached instead of spending the op's budget;
//! - the kept edge is a line, and each face across `gone` is a plane its new use (the
//!   line's projection over the kept edge's interval) lifts within the smaller of the kept
//!   edge's and the use's reach of the line ([`OffFace`]), as a re-ended edge's does.
//!
//! The kept edge is a line if one is; then the one of the larger reach; then the lower id.
//! No accuracy grows: the kept edge keeps its own and every use its own bound.
//!
//! [`NotCoincident`]: crate::HealCause::NotCoincident
//! [`OffFace`]: crate::HealCause::OffFace

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_surface::{Aim, Bracket, GapError, Plane, Short, curve_curve_gap};

use crate::heal::reach;

/// A two-edge face of the body to collapse onto one of its edges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct Sliver {
    /// The face: one loop, two uses of two edges between the same two vertices.
    pub face: FaceId,
    /// The edge kept: a line if one is, then of the larger reach, then the lower id.
    pub keep: EdgeId,
    /// The edge merged into it.
    pub gone: EdgeId,
    /// `gone` runs from `keep`'s end to its start: its uses change sense as they move.
    pub reversed: bool,
}

/// An edge of a sliver as the collapse sees it: its curve over its interval, its ends and
/// its reach.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Side<'c> {
    pub(crate) id: EdgeId,
    pub(crate) curve: &'c Curve,
    pub(crate) over: Extent1d,
    pub(crate) ends: [VertexId; 2],
    pub(crate) reach: f64,
}

impl Side<'_> {
    fn line(&self) -> Option<&Line> {
        match self.curve {
            Curve::Line(l) => Some(l),
            _ => None,
        }
    }
}

/// `a` and `b` as `(keep, gone)` by the keep rule.
pub(crate) fn keep_first<'c>(a: Side<'c>, b: Side<'c>) -> (Side<'c>, Side<'c>) {
    let rank = |s: &Side<'_>| (s.line().is_some(), s.reach);
    let (ra, rb) = (rank(&a), rank(&b));
    let a_first = match ra.0.cmp(&rb.0) {
        std::cmp::Ordering::Greater => true,
        std::cmp::Ordering::Less => false,
        std::cmp::Ordering::Equal if ra.1 > rb.1 => true,
        std::cmp::Ordering::Equal if ra.1 < rb.1 => false,
        std::cmp::Ordering::Equal => a.id < b.id,
    };
    if a_first { (a, b) } else { (b, a) }
}

/// Whether `gone` runs the other way from `keep`; `None` unless both run between the
/// same two different vertices.
pub(crate) fn reversed(keep: &Side<'_>, gone: &Side<'_>) -> Option<bool> {
    let [a, b] = keep.ends;
    if a == b {
        return None;
    }
    if gone.ends == [a, b] {
        Some(false)
    } else if gone.ends == [b, a] {
        Some(true)
    } else {
        None
    }
}

/// The edge `id` of `body` as a [`Side`]; `None` unless it has a curve.
pub(crate) fn side(body: &Brep, id: EdgeId) -> Option<Side<'_>> {
    let e = body.edge(id)?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    Some(Side {
        id,
        curve,
        over: *interval,
        ends: e.ends(),
        reach: reach(e.accuracy(), body.resolution()),
    })
}

/// The body's input slivers in face id order, none at a vertex of `at`.
pub(crate) fn slivers(body: &Brep, at: &BTreeSet<VertexId>) -> Vec<Sliver> {
    let mut faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    faces.sort_unstable();
    faces
        .into_iter()
        .filter_map(|f| sliver(body, f, at))
        .collect()
}

/// The face `f` as an input sliver, if it is one.
fn sliver(body: &Brep, f: FaceId, at: &BTreeSet<VertexId>) -> Option<Sliver> {
    let face = body.face(f)?;
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return None;
    };
    let mut uses = lp.uses();
    let (Some(u0), Some(u1), None) = (uses.next(), uses.next(), uses.next()) else {
        return None;
    };
    let (e0, e1) = (u0.edge().id(), u1.edge().id());
    if e0 == e1 {
        return None;
    }
    let (keep, gone) = keep_first(side(body, e0)?, side(body, e1)?);
    let reversed = reversed(&keep, &gone)?;
    if keep.ends.iter().any(|v| at.contains(v)) {
        return None;
    }
    // The check's coincidence on the curves: their midpoints within the larger reach.
    let mid = |s: &Side<'_>| s.curve.point(s.over.mid());
    let d = (mid(&keep) - mid(&gone)).length();
    (d <= keep.reach.max(gone.reach)).then_some(Sliver {
        face: f,
        keep: keep.id,
        gone: gone.id,
        reversed,
    })
}

/// How a coincidence certificate ended.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Apart {
    /// The curves are within the allowance of each other.
    Within,
    /// They are not certified within it: the bound reached.
    Beyond(Bracket),
    /// The budget ran out or the caller stopped.
    Short,
    /// A curve or the bound overflows.
    NotFinite,
}

/// The units one coincidence search may spend, both ways together. The search spends about
/// 75 units per decade a gap sits closer to the allowance (a D sliver: 107 units at 0.9 of
/// it, 397 at 0.99999), so this decides gaps to about `1e-12` of the allowance. A gap the
/// search cannot tell from the allowance (one on it) spends this and is refused with the
/// bracket it reached, where uncapped it spent the op's whole budget.
pub(crate) const SEARCH: u64 = 1024;

/// Whether `keep` and `gone` are within `allowed` of each other (both ways).
pub(crate) fn apart(
    keep: &Side<'_>,
    gone: &Side<'_>,
    reversed: bool,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Apart {
    if let (Some(a), Some(b)) = (keep.line(), gone.line()) {
        if budget.charge(2).is_err() {
            return Apart::Short;
        }
        return match lines_apart(a, keep.over, b, gone.over, reversed) {
            Some(bound) => judge(bound, allowed),
            None => Apart::NotFinite,
        };
    }
    // A line kept against a curve: the curve's midpoint off the line's carrier is a floor
    // under the gap, in closed form. Past the allowance it refuses at once, where the
    // search would spend its budget proving the same from below.
    if let Some(line) = keep.line() {
        if budget.charge(1).is_err() {
            return Apart::Short;
        }
        match off_line(line, gone) {
            Some(floor) if floor > allowed => {
                return Bracket::new(floor, f64::INFINITY).map_or(Apart::NotFinite, Apart::Beyond);
            }
            Some(_) => {}
            None => return Apart::NotFinite,
        }
    }
    // The search charges a budget of its own, capped at [`SEARCH`] units and at what the
    // op has left. A gap sitting on the allowance keeps the bracket straddling it however
    // finely it is cut: at the cap the bracket reached is the answer, and it is not within.
    let mut search = Budget::new(SEARCH.min(budget.remaining()));
    let mut worst: Option<Bracket> = None;
    let mut capped = false;
    for (a, b) in [(keep, gone), (gone, keep)] {
        let found = curve_curve_gap(
            a.curve,
            &a.over,
            b.curve,
            &b.over,
            Aim::Against(allowed),
            &mut search,
            stop,
        );
        let bound = match found {
            Ok(bound) => bound,
            Err(GapError::Undecided { reached, why }) => match why {
                Short::Exhausted(_) => {
                    capped = true;
                    reached
                }
                Short::Stopped => return Apart::Short,
                _ => reached,
            },
            Err(_) => return Apart::NotFinite,
        };
        worst = Some(match worst {
            None => bound,
            Some(w) => {
                match Bracket::new(w.lower().max(bound.lower()), w.upper().max(bound.upper())) {
                    Some(b) => b,
                    None => return Apart::NotFinite,
                }
            }
        });
        if capped || worst.is_some_and(|w| w.exceeds(allowed) != Some(false)) {
            break;
        }
    }
    // The op pays for the search. When that runs it out, the search stopped on the op's
    // budget, not the cap: short, as any other charge.
    if budget.charge(search.used()).is_err() {
        return Apart::Short;
    }
    worst.map_or(Apart::NotFinite, |w| judge(w, allowed))
}

fn judge(bound: Bracket, allowed: f64) -> Apart {
    if bound.exceeds(allowed) == Some(false) {
        Apart::Within
    } else {
        Apart::Beyond(bound)
    }
}

/// The largest distance between the lines `a` over `ia` and `b` over `ib`, run in step
/// (`b` backwards when `reversed`): the larger of the two ends' enclosed gaps, since the
/// difference is affine in the common parameter. It bounds the Hausdorff distance both
/// ways. `None` when it overflows.
pub(crate) fn lines_apart(
    a: &Line,
    ia: Extent1d,
    b: &Line,
    ib: Extent1d,
    reversed: bool,
) -> Option<Bracket> {
    let (b0, b1) = if reversed {
        (ib.max(), ib.min())
    } else {
        (ib.min(), ib.max())
    };
    let at = |s: f64, t: f64| norm(a.point_over(Ivl::from(s)) - b.point_over(Ivl::from(t)));
    let (g0, g1) = (at(ia.min(), b0)?, at(ia.max(), b1)?);
    Bracket::new(0.0, g0.max(g1))
}

/// A lower bound on the distance from `side`'s curve at its parameter midpoint to the
/// carrier of `line`, enclosed; `None` when it overflows. No point of the line is nearer,
/// so it is a floor under the gap both ways.
fn off_line(line: &Line, side: &Side<'_>) -> Option<f64> {
    let half = Ivl::from(0.5);
    let mid = Ivl::from(side.over.min()) * half + Ivl::from(side.over.max()) * half;
    let w = side.curve.point_over(mid) - line.point_over(Ivl::from(0.0));
    let d = line.direction().map(Ivl::from);
    let c = scx_num::vector3d::Vec3::new(
        w.y * d.z - w.z * d.y,
        w.z * d.x - w.x * d.z,
        w.x * d.y - w.y * d.x,
    );
    let len = |v: scx_num::vector3d::Vec3<Ivl>| (v.x * v.x + v.y * v.y + v.z * v.z).sqrt();
    let n = len(c) / len(d);
    (n.lo.is_finite() && n.hi.is_finite()).then_some(n.lo.max(0.0))
}

/// The enclosed length of `v`'s upper end; `None` when it overflows.
fn norm(v: scx_num::vector3d::Vec3<Ivl>) -> Option<f64> {
    let n = (v.x * v.x + v.y * v.y + v.z * v.z).sqrt();
    n.hi.is_finite().then_some(n.hi)
}

/// The pcurve of `line` over `over` on `plane` (its projection, in the same parameter) and
/// the larger of its lift's gaps from the line at the interval's ends; `None` when it
/// overflows or the line projects to a point. The gap is affine in the parameter, so the
/// larger end bounds it everywhere.
pub(crate) fn lift_line(plane: &Plane, line: &Line, over: Extent1d) -> Option<(Line2, Bracket)> {
    let f = plane.frame();
    let (o, x, y) = (f.origin(), *f.x(), *f.y());
    let d = line.origin() - o;
    let dir = line.direction();
    let pcurve = Line2::new(
        Point2::new(d.dot(x), d.dot(y)),
        scx_num::vector2d::Vec2::new(dir.dot(x), dir.dot(y)),
    )
    .ok()?;
    let near = Point2::new(0.0, 0.0);
    let gap_at = |t: f64| {
        let t = Ivl::from(t);
        let uv = pcurve.point_over(t);
        let s = plane.eval(uv.x, uv.y, near);
        norm(s - line.point_over(t))
    };
    let g = gap_at(over.min())?.max(gap_at(over.max())?);
    Some((pcurve, Bracket::new(0.0, g)?))
}

/// A collapse as certified: the sliver, and the kept edge's pcurve on each face across
/// `gone`, with the interval it runs over.
#[derive(Debug, Clone)]
pub(crate) struct Collapse {
    pub(crate) face: FaceId,
    pub(crate) keep: EdgeId,
    pub(crate) gone: EdgeId,
    pub(crate) reversed: bool,
    pub(crate) pcurves: BTreeMap<FaceId, (Line2, Extent1d)>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector3d::{Point3, Vec3};

    fn line(p: Point3, d: Vec3) -> Line {
        Line::new(p, d).unwrap_or_else(|_| unreachable!())
    }

    fn unit() -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap_or_else(|| unreachable!())
    }

    #[test]
    fn two_lines_apart_by_their_ends() {
        let a = line(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let b = line(Point3::new(0.0, 1e-6, 0.0), Vec3::new(1.0, 2e-6, 0.0));
        let g = lines_apart(&a, unit(), &b, unit(), false).unwrap_or_else(|| unreachable!());
        assert!(g.upper() >= 3e-6 && g.upper() <= 3e-6 * (1.0 + 1e-9));
        // Reversed, b runs from its end: the same segment, the same bound.
        let r = line(Point3::new(1.0, 3e-6, 0.0), Vec3::new(-1.0, -2e-6, 0.0));
        let h = lines_apart(&a, unit(), &r, unit(), true).unwrap_or_else(|| unreachable!());
        assert!((h.upper() - g.upper()).abs() <= 1e-15);
    }
}
