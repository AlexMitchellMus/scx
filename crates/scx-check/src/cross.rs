// Written for solidcorex. Apache-2.0.
//! Faces crossing (research 74 §3.3, task `CF3`): under [`Scope::Full`](crate::Scope), two
//! analytic faces of one body whose intersection runs into both further than coincidence.
//!
//! **Which pairs.** Each face's box ([`Face::bounding_box`], grown by its accuracy and the
//! resolution) against the box tree ([`Brep::faces_meeting`]); every pair whose boxes meet
//! is asked once, the lower id first. A pair with a NURBS or procedural face is
//! [`Undecided::NeedsSsi`]: its intersection is the general intersector's (`CF4`).
//!
//! **The contact classifier first** (74 F8). Each edge the pair shares, with one fin on
//! each, is read by CK3's leaving test ([`fold`]): faces that leave it in directions apart
//! (a crease or a smooth joint) meet along it; a fold whose bends part separates at second
//! order; a fold whose bends tie is [`Undecided::FacesTangent`], and the pair is not
//! searched. A tangent joint (a blend on its support) is so decided from the edge alone.
//!
//! **The intersection** is `scx_ssi::analytic::intersect` over the faces' uv boxes at the
//! pair's coincidence `allowed = coincident(res, acc_a, acc_b)`, the tolerance every
//! operation intersects these faces to. [`Closed::General`] is [`Undecided::NeedsSsi`]: no
//! box test here proves such a pair apart (the no-touch proof lives above this crate).
//! Tangent curves and points (the SSI's strip rule: surfaces that part by no more than the
//! tolerance between two crossings are one tangent piece) and transversal points (a
//! crossing no longer than the tolerance) are contacts, not crossings.
//!
//! **Depth.** The intersection's points are scored by `f(p) = min(sd_a(p), sd_b(p))`, `sd`
//! the signed distance in space from `p` to the face's boundary edges (positive inside the
//! face, by [`Face::contains_uv`] at `p`'s foot): a curve that runs into both faces past
//! `allowed` is a crossing; one that leaves either face is not. The depth is the largest
//! `f` over the transversal curves, bracketed by a best-first search over pieces of each
//! curve: a piece's lower bound is `f` at its middle, its upper bound that plus the
//! farthest the piece's certified box reaches from the middle (`f` is 1-Lipschitz, up to
//! the curve's distance from the surfaces at the point, added). A piece that bound would
//! cut is also bounded by its one-sided Hausdorff distance to the boundary edge found
//! nearest its middle on either face (`scx_surface::curve_curve_gap`): no point lies
//! further from a face's boundary than from one of its edges, so a crossing that runs
//! beside an edge at the allowance is decided whole, not cut to the allowance's length.
//! Each edge distance is
//! `scx_surface::point_curve_gap`'s bracket, edges taken nearest box first and skipped once
//! their box is past the nearest distance found. The spans of a curve that follow an edge
//! the pair shares are not scored: there the faces meet along their common boundary, and
//! whether that edge lies on both faces is the gap check's question (`CF2a`).
//!
//! **Coincident surfaces** (two planes, two equal spheres, one cylinder): the faces cross
//! where one face's boundary runs inside the other, so each face's edges that the pair does
//! not share are scored against the other face's `sd`. Two faces of one surface whose
//! boundaries are all shared are one region or its complement (two lunes of a sphere): the
//! complement when the classifier found them leaving a shared edge apart, and then clean;
//! else undecided ([`Why::Enclosure`]).
//!
//! **The short-cut in uv** (task `CF3b`) comes before the search and settles a pair only
//! when it proves every item scores within the allowance; otherwise the search runs on
//! every item as if it had not been tried, so a pair it does not settle gets the same
//! verdict and bracket. An item is scored against the faces whose `sd` bounds it (both for
//! an intersection curve, the other face for a boundary edge). Each end of the item that
//! lies within the allowance of a boundary end of such a face is cut off as far as every
//! point of the piece cut stays within the allowance of that boundary point: `sd` is no
//! more than the distance to any boundary point. The rest is cut into cells (at most
//! [`UV_CELLS`] an item) and each cell read in the face's uv by
//! [`Face::side_of_cell`]; a cell outside one such face scores at most zero there. A
//! plane's cell is the item's box projected on the plane's frame: the feet themselves,
//! so a cell outside the face is `sd` below zero by its definition. On one surface in one
//! parameterization (the two faces' surfaces equal) a boundary edge's cell is its
//! pcurve's: each pcurve point lies outside the other face, and the edge lies within its
//! use's bound of it (at most the face's accuracy, so within the allowance), which `sd`
//! being 1-Lipschitz carries. A cell inside, or one still near the boundary at the cap,
//! sends the pair to the search.
//!
//! **Verdict** (74 R2): a lower bound past `allowed` is [`Finding::FacesCross`] with its
//! witness; an upper bound within it is clean; a bracket that closes to within
//! [`NEAR`]` allowed` still holding it is [`Why::AtAllowance`]; a piece that cannot be cut
//! finer is [`Why::Precision`]; a share of the budget spent, or [`PIECES`] pieces held, is
//! [`Why::Exhausted`].
//!
//! **Budget** (74 R6): each pair in order gets an equal share of what is left; each piece
//! scored costs one unit and the foot and edge searches inside it charge their own.

use core::cmp::Ordering;
use std::collections::{BTreeSet, BinaryHeap};

use scx_bodyq::{BodyqError, face_uv};
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, UseGeom, UvSide};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length, coincident};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Contact, Intersection};
use scx_surface::{
    Aim, Bracket, Closed, GapError, Short, Surface, curve_curve_gap, point_curve_gap,
};

use crate::error::CheckError;
use crate::findings::{Finding, Undecided, Why};
use crate::gaps::{Found, NEAR};
use crate::{Fold, fold};

/// The most pieces one pair's search holds: past it the pair is undecided
/// ([`Why::Exhausted`]), as if its share had run out. A curve that runs along another
/// face's boundary without sharing its edge keeps `f` near zero over its whole length and
/// would otherwise be cut to the allowance (lengths over `2^16` allowances).
pub(crate) const PIECES: usize = 1 << 16;

/// The samples of a shared edge that must lie on an intersection curve for the curve to be
/// taken to follow the edge there.
const FOLLOW_SAMPLES: usize = 9;

/// The most uv cells one item is cut into by the short-cut in uv before the pair goes to
/// the search in space.
const UV_CELLS: usize = 64;

/// Every crossing of two faces of `body` (see the module doc). Never a false finding, and
/// never an error but the stop.
pub(crate) fn run(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Found, CheckError> {
    let mut out = Found {
        list: Vec::new(),
        undecided: Vec::new(),
    };
    let pairs = pairs(body);
    let n = pairs.len();
    for (i, &(a, b)) in pairs.iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let (Some(fa), Some(fb)) = (body.face(a), body.face(b)) else {
            continue;
        };
        let share = budget.remaining() / (n - i) as u64;
        let mut sub = Budget::new(share);
        pair(body, fa, fb, &mut sub, stop, &mut out)?;
        // A share is at most what is left, so this charge fits.
        let _ = budget.charge(sub.used().min(share));
    }
    Ok(out)
}

/// The pairs whose boxes meet, and every pair with a face that has no box, each once, the
/// lower id first, in order.
fn pairs(body: &Brep) -> Vec<(FaceId, FaceId)> {
    let mut set = BTreeSet::new();
    let mut unboxed = Vec::new();
    for a in body.faces() {
        let Some(bx) = a.bounding_box() else {
            unboxed.push(a.id());
            continue;
        };
        for b in body.faces_meeting(bx) {
            let (x, y) = (a.id(), b.id());
            if x != y {
                set.insert((x.min(y), x.max(y)));
            }
        }
    }
    for (i, &x) in unboxed.iter().enumerate() {
        for &y in unboxed.iter().skip(i + 1) {
            set.insert((x.min(y), x.max(y)));
        }
    }
    set.into_iter().collect()
}

/// A boundary edge of a face: its curve, interval and certified box, and its pcurve on the
/// face (over the same interval).
struct Bound<'a> {
    edge: EdgeId,
    curve: &'a Curve,
    over: Extent1d,
    bx: [Ivl; 3],
    uv: Option<&'a Curve2>,
}

/// The face's boundary edges: every edge with a curve that is not a seam (both of its uses
/// on this face), each once. `None` when one cannot be enclosed.
fn bounds(face: Face<'_>) -> Option<Vec<Bound<'_>>> {
    let mut out: Vec<Bound<'_>> = Vec::new();
    for l in face.loops() {
        for u in l.uses() {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if out.iter().any(|b| b.edge == e.id()) || e.uses().all(|w| w.face().id() == face.id())
            {
                continue;
            }
            let p = curve.enclose_over(interval.min(), interval.max());
            let bx = [p.x, p.y, p.z];
            if !bx.iter().all(|c| c.is_finite()) {
                return None;
            }
            let uv = match u.geom() {
                UseGeom::Pcurve { curve, .. } => Some(curve),
                UseGeom::Point(_) => None,
            };
            out.push(Bound {
                edge: e.id(),
                curve,
                over: *interval,
                bx,
                uv,
            });
        }
    }
    Some(out)
}

/// Whether a face is one `scx_ssi::analytic` takes.
const fn analytic(s: &Surface) -> bool {
    !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_))
}

/// The pair `(a, b)`, `a` the lower id.
fn pair(
    body: &Brep,
    a: Face<'_>,
    b: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let (ia, ib) = (a.id(), b.id());
    let accs = [a, b].map(|f| f.accuracy().unwrap_or(Accuracy::ZERO));
    let res = body.resolution();
    let allowed = coincident(res, accs[0], accs[1]).mm();
    let open = |why| Undecided::FacesCross {
        a: ia,
        b: ib,
        depth: whole(),
        allowed: Length::from_mm(allowed),
        why,
    };
    if !(analytic(a.surface()) && analytic(b.surface())) {
        out.undecided.push(Undecided::NeedsSsi { a: ia, b: ib });
        return Ok(());
    }
    let (Some(ea), Some(eb), Some(ba), Some(bb)) = (a.uv_box(), b.uv_box(), bounds(a), bounds(b))
    else {
        out.undecided.push(open(Why::Enclosure));
        return Ok(());
    };
    // The contact classifier on each edge the pair shares.
    let zone = res.zone().mm();
    let shared: Vec<EdgeId> = ba
        .iter()
        .filter(|x| bb.iter().any(|y| y.edge == x.edge))
        .map(|x| x.edge)
        .collect();
    let mut apart = false;
    for &e in &shared {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        if edge.fins().len() != 2 {
            continue;
        }
        match fold(edge, zone) {
            Some(Fold::Apart) => apart = true,
            Some(Fold::Parted) => {}
            Some(Fold::Tied) | None => {
                out.undecided.push(Undecided::FacesTangent {
                    a: ia,
                    b: ib,
                    edge: e,
                });
                return Ok(());
            }
        }
    }
    // The closed-form intersection: one unit.
    if budget.charge(1).is_err() {
        out.undecided.push(open(Why::Exhausted));
        return Ok(());
    }
    let x = analytic::intersect(a.surface(), &ea, b.surface(), &eb, accs, res);
    let Closed::Solved(x) = x else {
        out.undecided.push(Undecided::NeedsSsi { a: ia, b: ib });
        return Ok(());
    };
    let pair = Pair {
        body,
        faces: [a, b],
        bounds: [ba, bb],
        caps: [a, b].map(span_of),
        width: (NEAR * allowed * 0.25).max(f64::MIN_POSITIVE),
        allowed,
    };
    let items: Vec<Item<'_>> = match &x {
        Intersection::Pieces { curves, .. } => {
            let shared_bounds: Vec<&Bound<'_>> = pair.bounds[0]
                .iter()
                .filter(|x| shared.contains(&x.edge))
                .collect();
            curves
                .iter()
                .filter(|c| c.contact == Contact::Transversal)
                .flat_map(|c| {
                    unshared(&c.curve, c.span, &shared_bounds, 2.0 * allowed)
                        .into_iter()
                        .map(move |(s0, s1)| Item {
                            curve: &c.curve,
                            s0,
                            s1,
                            target: Target::Both,
                            uv: None,
                        })
                })
                .collect()
        }
        Intersection::Coincident(_) => {
            let mut items = Vec::new();
            for (k, other) in [(0, 1), (1, 0)] {
                let mine = pair.bounds.get(k).map_or(&[][..], |v| &v[..]);
                for bd in mine.iter().filter(|x| !shared.contains(&x.edge)) {
                    items.push(Item {
                        curve: bd.curve,
                        s0: bd.over.min(),
                        s1: bd.over.max(),
                        target: Target::Against(other),
                        uv: bd.uv,
                    });
                }
            }
            if items.is_empty() {
                // One surface, the same edges bounding both: the faces are one region or
                // its complement, and faces that leave a shared edge apart are not one.
                if !apart {
                    out.undecided.push(open(Why::Enclosure));
                }
                return Ok(());
            }
            items
        }
        _ => Vec::new(),
    };
    if items.is_empty() {
        return Ok(());
    }
    // The short-cut in uv first; the search in space where it does not settle every item.
    stop.check().map_err(|_| CheckError::Cancelled)?;
    match pair.outside(&items, budget) {
        Ok(true) => return Ok(()),
        Ok(false) => {}
        Err(Halt::Cancelled) => return Err(CheckError::Cancelled),
        Err(Halt::Exhausted) => {
            out.undecided.push(open(Why::Exhausted));
            return Ok(());
        }
        Err(Halt::Enclosure) => {
            out.undecided.push(open(Why::Enclosure));
            return Ok(());
        }
    }
    match pair.search(&items, allowed, budget, stop)? {
        Outcome::Clean => {}
        Outcome::Over { witness, depth } => out.list.push(Finding::FacesCross {
            a: ia,
            b: ib,
            witness,
            depth,
            allowed: Length::from_mm(allowed),
        }),
        Outcome::Open { depth, why } => out.undecided.push(Undecided::FacesCross {
            a: ia,
            b: ib,
            depth,
            allowed: Length::from_mm(allowed),
            why,
        }),
    }
    Ok(())
}

/// `[0, inf)`: nothing known.
fn whole() -> Bracket {
    Bracket::new(0.0, f64::INFINITY).unwrap_or_else(|| unreachable!())
}

/// The largest side of a face's box: the depth credited to a point of a face with no
/// boundary edge (a whole sphere or torus), from which every point is that deep at least.
fn span_of(f: Face<'_>) -> f64 {
    f.bounding_box()
        .map_or(f64::INFINITY, |b| b.max_dimension())
}

/// The parts of `span` of the intersection curve `c` that follow none of the `shared` edges:
/// an edge is followed where all of its samples lie within `tol` of `c`, over the span of
/// `c`'s parameter their feet run through (unwrapped by whole turns on a circle or an
/// ellipse).
fn unshared(c: &Curve, span: Extent1d, shared: &[&Bound<'_>], tol: f64) -> Vec<(f64, f64)> {
    let mut left = vec![(span.min(), span.max())];
    let periodic = matches!(c, Curve::Circle(_) | Curve::Ellipse(_));
    let turn = core::f64::consts::TAU;
    for bd in shared {
        let (t0, t1) = (bd.over.min(), bd.over.max());
        let mut feet: Vec<f64> = Vec::with_capacity(FOLLOW_SAMPLES);
        let mut on = true;
        for i in 0..FOLLOW_SAMPLES {
            let t = t0 + (t1 - t0) * i as f64 / (FOLLOW_SAMPLES - 1) as f64;
            let Ok(inv) = c.invert(bd.curve.point(t), None) else {
                on = false;
                break;
            };
            let foot = inv.foot();
            if foot.distance.is_nan() || foot.distance > tol {
                on = false;
                break;
            }
            let at = match feet.last() {
                Some(&prev) if periodic => {
                    prev + (foot.at - prev + 0.5 * turn).rem_euclid(turn) - 0.5 * turn
                }
                _ => foot.at,
            };
            feet.push(at);
        }
        if !on {
            continue;
        }
        let lo = feet.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = feet.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if periodic {
            let k0 = ((span.min() - hi) / turn).floor() as i64;
            let k1 = ((span.max() - lo) / turn).ceil() as i64;
            for k in k0..=k1 {
                let shift = k as f64 * turn;
                left = cut(&left, lo + shift, hi + shift);
            }
        } else {
            left = cut(&left, lo, hi);
        }
    }
    left
}

/// `parts` less `[lo, hi]`.
fn cut(parts: &[(f64, f64)], lo: f64, hi: f64) -> Vec<(f64, f64)> {
    let mut out = Vec::with_capacity(parts.len() + 1);
    for &(a, b) in parts {
        if hi <= a || b <= lo {
            out.push((a, b));
            continue;
        }
        if a < lo {
            out.push((a, lo));
        }
        if hi < b {
            out.push((hi, b));
        }
    }
    out
}

/// What a piece's points are scored against.
#[derive(Clone, Copy)]
enum Target {
    /// `min(sd_a, sd_b)`: a point of the intersection.
    Both,
    /// The `sd` of face `k` (0 for `a`, 1 for `b`): a point of the other face's boundary.
    Against(usize),
}

/// A span of a curve to score, and its pcurve where it is a face's boundary edge.
struct Item<'a> {
    curve: &'a Curve,
    s0: f64,
    s1: f64,
    target: Target,
    uv: Option<&'a Curve2>,
}

/// Where the short-cut in uv reads a piece of an item in a face's uv.
#[derive(Clone, Copy)]
enum Chart<'a> {
    /// The face is a plane: the feet of the piece's points, its box projected on the
    /// plane's frame.
    Plane(&'a Frame),
    /// Both faces lie on one surface in one parameterization: the piece's pcurve.
    Pcurve(&'a Curve2),
}

impl Chart<'_> {
    /// The uv cell holding the piece `[t0, t1]` of `curve` (of its pcurve on the one
    /// surface); `None` when it cannot be enclosed.
    fn cell(self, curve: &Curve, t0: f64, t1: f64) -> Option<Extent2d> {
        match self {
            Self::Plane(f) => {
                let [x, y, z] = boxed(curve.enclose_over(t0, t1));
                let o = f.origin();
                let d = [x - Ivl::from(o.x), y - Ivl::from(o.y), z - Ivl::from(o.z)];
                let dot = |a: Vec3| {
                    let [dx, dy, dz] = d;
                    dx * Ivl::from(a.x) + dy * Ivl::from(a.y) + dz * Ivl::from(a.z)
                };
                let (u, v) = (dot(f.x().as_vec()), dot(f.y().as_vec()));
                // The inverter's own rounding: a few ulps of the coordinates.
                let grow = 16.0
                    * f64::EPSILON
                    * [u.lo, u.hi, v.lo, v.hi, o.x, o.y, o.z]
                        .iter()
                        .fold(1.0, |m: f64, c| m.max(c.abs()));
                Extent2d::from_bounds(u.lo - grow, v.lo - grow, u.hi + grow, v.hi + grow)
            }
            Self::Pcurve(pc) => {
                let c = pc.enclose_over(t0, t1);
                Extent2d::from_bounds(c.x.lo, c.y.lo, c.x.hi, c.y.hi)
            }
        }
    }
}

/// A scored piece, in the search's heap by its upper bound.
struct Piece {
    upper: f64,
    item: usize,
    s0: f64,
    s1: f64,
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
    // The largest upper bound first; ties by item and start, the lowest first, so the
    // order is the same on every run.
    fn cmp(&self, other: &Self) -> Ordering {
        self.upper
            .total_cmp(&other.upper)
            .then_with(|| other.item.cmp(&self.item))
            .then_with(|| other.s0.total_cmp(&self.s0))
    }
}

/// How a search ended.
enum Outcome {
    Clean,
    Over { witness: Point3, depth: Bracket },
    Open { depth: Bracket, why: Why },
}

/// Why a score could not be had.
enum Halt {
    Exhausted,
    Cancelled,
    Enclosure,
}

impl From<BodyqError> for Halt {
    fn from(e: BodyqError) -> Self {
        match e {
            BodyqError::Exhausted { .. } => Self::Exhausted,
            BodyqError::Cancelled => Self::Cancelled,
            _ => Self::Enclosure,
        }
    }
}

/// The pair's faces, their boundaries and the inner searches' width.
struct Pair<'a> {
    body: &'a Brep,
    faces: [Face<'a>; 2],
    bounds: [Vec<Bound<'a>>; 2],
    caps: [f64; 2],
    width: f64,
    allowed: f64,
}

impl Pair<'_> {
    /// Whether every item is proved to score no more than the allowance in uv (see the
    /// module doc): its ends within the allowance of a boundary end of a face it is scored
    /// against cut off, and the rest in cells that lie outside such a face. `false` sends
    /// the pair to the search in space. One unit per end cut and per cell asked;
    /// [`Halt::Exhausted`] when the budget runs out.
    fn outside(&self, items: &[Item<'_>], budget: &mut Budget) -> Result<bool, Halt> {
        // Each face's boundary ends: points of its boundary, from which no point lies
        // further inside it than from them.
        let ends: [Vec<[Ivl; 3]>; 2] = self.bounds.each_ref().map(|bs| {
            bs.iter()
                .flat_map(|b| [(b.curve, b.over.min()), (b.curve, b.over.max())])
                .map(|(c, t)| boxed(c.point_over(Ivl::new(t, t))))
                .collect()
        });
        for it in items {
            // The faces whose `sd` bounds the item's score, and their charts.
            let scored: &[usize] = match it.target {
                Target::Both => &[0, 1],
                Target::Against(0) => &[0],
                Target::Against(_) => &[1],
            };
            let mut charts: Vec<(Face<'_>, Chart<'_>)> = Vec::with_capacity(2);
            for &k in scored {
                let Some(&face) = self.faces.get(k) else {
                    return Ok(false);
                };
                let chart = match (face.surface(), it.uv) {
                    (Surface::Plane(p), _) => Chart::Plane(p.frame()),
                    (s, Some(pc)) if self.faces.iter().all(|f| f.surface() == s) => {
                        Chart::Pcurve(pc)
                    }
                    _ => continue,
                };
                charts.push((face, chart));
            }
            if charts.is_empty() {
                return Ok(false);
            }
            let near: Vec<[Ivl; 3]> = scored
                .iter()
                .filter_map(|&k| ends.get(k))
                .flatten()
                .copied()
                .collect();
            let s0 = match self.trim(it.curve, (it.s0, it.s1), true, &near, budget)? {
                Some(t) => t,
                None => it.s0,
            };
            let s1 = match self.trim(it.curve, (s0, it.s1), false, &near, budget)? {
                Some(t) => t,
                None => it.s1,
            };
            if s0 >= s1 {
                continue;
            }
            let mut cells = vec![(s0, s1)];
            let mut asked = 0;
            while let Some((t0, t1)) = cells.pop() {
                if asked == UV_CELLS {
                    return Ok(false);
                }
                asked += 1;
                budget.charge(1).map_err(|_| Halt::Exhausted)?;
                let mut inside = true;
                let mut out = false;
                for (face, chart) in &charts {
                    let side = chart
                        .cell(it.curve, t0, t1)
                        .and_then(|cell| face.side_of_cell(cell));
                    match side {
                        Some(UvSide::Outside) => out = true,
                        Some(UvSide::Inside) => {}
                        Some(UvSide::Near) | None => inside = false,
                    }
                }
                if out {
                    continue;
                }
                let m = 0.5 * (t0 + t1);
                if inside || !(t0 < m && m < t1) {
                    return Ok(false);
                }
                cells.push((m, t1));
                cells.push((t0, m));
            }
        }
        Ok(true)
    }

    /// The end of `span` of `curve` at its start (`from_start`) or its end, when that end
    /// lies within the allowance of one of `ends`: the parameter that cuts off the longest
    /// end piece (halving from the whole span) every point of which lies within the
    /// allowance of that end, and so reaches no further into the face it bounds. One unit
    /// when an end is near.
    fn trim(
        &self,
        curve: &Curve,
        (s0, s1): (f64, f64),
        from_start: bool,
        ends: &[[Ivl; 3]],
        budget: &mut Budget,
    ) -> Result<Option<f64>, Halt> {
        let t = if from_start { s0 } else { s1 };
        let p = boxed(curve.point_over(Ivl::new(t, t)));
        let Some(x) = ends
            .iter()
            .map(|x| (boxes_far(&p, x), x))
            .filter(|(d, _)| *d <= self.allowed)
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, x)| x)
        else {
            return Ok(None);
        };
        budget.charge(1).map_err(|_| Halt::Exhausted)?;
        let mut h = s1 - s0;
        while h > 0.0 {
            let (a, b) = if from_start {
                (s0, s0 + h)
            } else {
                (s1 - h, s1)
            };
            if a.partial_cmp(&b) != Some(Ordering::Less) {
                break;
            }
            if boxes_far(&boxed(curve.enclose_over(a, b)), x) <= self.allowed {
                return Ok(Some(if from_start { b } else { a }));
            }
            h *= 0.5;
        }
        Ok(None)
    }

    /// The signed distance from `p` to face `k`'s boundary, `p`'s distance from the face's
    /// surface, and the boundary edge found nearest.
    fn sd(
        &self,
        k: usize,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, Option<usize>), Halt> {
        let (Some(face), Some(bounds), Some(&cap)) =
            (self.faces.get(k), self.bounds.get(k), self.caps.get(k))
        else {
            return Err(Halt::Enclosure);
        };
        let foot = face_uv(self.body, face.id(), p, budget, stop)?;
        let mut order: Vec<(f64, usize)> = bounds
            .iter()
            .enumerate()
            .map(|(i, b)| (box_lower(p, &b.bx), i))
            .collect();
        order.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
        let mut nearest = None;
        let (mut lo, mut hi) = if bounds.is_empty() {
            (cap, f64::INFINITY)
        } else {
            (f64::INFINITY, f64::INFINITY)
        };
        for (lb, i) in order {
            if lb >= hi {
                // Every edge left is at least `lb` away.
                lo = lo.min(lb);
                break;
            }
            let Some(b) = bounds.get(i) else {
                continue;
            };
            let r = match point_curve_gap(p, b.curve, &b.over, Aim::Width(self.width), budget, stop)
            {
                Ok(r) => r,
                Err(GapError::Undecided {
                    reached,
                    why: Short::Precision,
                }) => reached,
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                }) => return Err(Halt::Exhausted),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(Halt::Cancelled),
                Err(_) => return Err(Halt::Enclosure),
            };
            lo = lo.min(r.lower().max(lb));
            if r.upper() < hi {
                hi = r.upper();
                nearest = Some(i);
            }
        }
        let signed = match foot.side {
            Some(UvSide::Inside) => Ivl::new(lo, hi),
            Some(UvSide::Outside) => Ivl::new(-hi, -lo),
            Some(UvSide::Near) | None => Ivl::new(-hi, hi),
        };
        Ok((signed, foot.gap.mm(), nearest))
    }

    /// The score of `p` for `target`, the slack its Lipschitz bound needs, and each
    /// scored face's boundary edge found nearest.
    fn score(
        &self,
        p: Point3,
        target: Target,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Ivl, f64, [Option<usize>; 2]), Halt> {
        match target {
            Target::Both => {
                let (sa, ga, na) = self.sd(0, p, budget, stop)?;
                let (sb, gb, nb) = self.sd(1, p, budget, stop)?;
                Ok((
                    Ivl::new(sa.lo.min(sb.lo), sa.hi.min(sb.hi)),
                    2.0 * ga.max(gb),
                    [na, nb],
                ))
            }
            Target::Against(k) => {
                let (s, g, n) = self.sd(k, p, budget, stop)?;
                let mut near = [None; 2];
                if let Some(x) = near.get_mut(k) {
                    *x = n;
                }
                Ok((s, 2.0 * g, near))
            }
        }
    }

    /// An upper bound on the score over the piece `[s0, s1]` of `curve`: no point of it
    /// lies further from face `k`'s boundary than from its edge `near[k]`, so the one-sided
    /// Hausdorff distance from the piece to that edge bounds `sd_k` over the piece. Where the
    /// piece runs beside an edge (a crossing at the allowance) this is the distance to the
    /// edge, not the piece's length; `INFINITY` where it cannot be had.
    fn beside(
        &self,
        curve: &Curve,
        (s0, s1): (f64, f64),
        near: [Option<usize>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Halt> {
        let Some(over) = Extent1d::new(s0, s1) else {
            return Ok(f64::INFINITY);
        };
        let aim = Aim::Decide {
            allowance: self.allowed,
            width: self.width,
        };
        let mut best = f64::INFINITY;
        for (k, n) in near.iter().enumerate() {
            let Some(b) = n.and_then(|i| self.bounds.get(k)?.get(i)) else {
                continue;
            };
            match curve_curve_gap(curve, &over, b.curve, &b.over, aim, budget, stop) {
                Ok(r)
                | Err(GapError::Undecided {
                    reached: r,
                    why: Short::Precision,
                }) => best = best.min(r.upper()),
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                }) => return Err(Halt::Exhausted),
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                }) => return Err(Halt::Cancelled),
                Err(_) => {}
            }
        }
        Ok(best)
    }

    /// The piece `[s0, s1]` of item `i`: its lower bound and witness, and its upper bound.
    fn piece(
        &self,
        items: &[Item<'_>],
        i: usize,
        s0: f64,
        s1: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, Point3, Piece), Halt> {
        let Some(it) = items.get(i) else {
            return Err(Halt::Enclosure);
        };
        budget.charge(1).map_err(|_| Halt::Exhausted)?;
        let m = 0.5 * (s0 + s1);
        let p = it.curve.point(m);
        let (v, slack, near) = self.score(p, it.target, budget, stop)?;
        let q = it.curve.enclose_over(s0, s1);
        let bx = [q.x, q.y, q.z];
        if !bx.iter().all(|c| c.is_finite()) {
            return Err(Halt::Enclosure);
        }
        let mut upper = v.hi + box_far(p, &bx) + slack;
        // Only a piece that would be cut asks the finer bound, and only below a finding.
        if upper > self.allowed && v.lo <= self.allowed {
            upper = upper.min(self.beside(it.curve, (s0, s1), near, budget, stop)?);
        }
        Ok((
            v.lo,
            p,
            Piece {
                upper,
                item: i,
                s0,
                s1,
            },
        ))
    }

    /// The largest score over `items`, against `allowed` (see the module doc).
    fn search(
        &self,
        items: &[Item<'_>],
        allowed: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Outcome, CheckError> {
        let mut heap = BinaryHeap::new();
        // The highest lower bound found, and its point.
        let mut best: Option<(f64, Point3)> = None;
        let floor = |b: Option<(f64, Point3)>| b.map_or(f64::NEG_INFINITY, |x| x.0);
        let near = NEAR * allowed;
        let bracket = |lo: f64, hi: f64| {
            let lo = lo.max(0.0);
            Bracket::new(lo, hi.max(lo)).unwrap_or_else(whole)
        };
        let halted = |h: Halt, lo: f64, hi: f64| match h {
            Halt::Cancelled => Err(CheckError::Cancelled),
            Halt::Exhausted => Ok(Outcome::Open {
                depth: bracket(lo, hi),
                why: Why::Exhausted,
            }),
            Halt::Enclosure => Ok(Outcome::Open {
                depth: bracket(lo, f64::INFINITY),
                why: Why::Enclosure,
            }),
        };
        for (i, it) in items.iter().enumerate() {
            match self.piece(items, i, it.s0, it.s1, budget, stop) {
                Ok((lo, p, pc)) => {
                    if lo > floor(best) {
                        best = Some((lo, p));
                    }
                    heap.push(pc);
                }
                Err(h) => return halted(h, floor(best), f64::INFINITY),
            }
        }
        loop {
            stop.check().map_err(|_| CheckError::Cancelled)?;
            let top = heap.peek().map_or(f64::NEG_INFINITY, |p| p.upper);
            if let Some((lo, witness)) = best
                && lo > allowed
            {
                return Ok(Outcome::Over {
                    witness,
                    depth: bracket(lo, top),
                });
            }
            let lo = floor(best);
            if top <= allowed {
                return Ok(Outcome::Clean);
            }
            if top - lo.max(0.0) <= near {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: Why::AtAllowance,
                });
            }
            if heap.len() >= PIECES {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: Why::Exhausted,
                });
            }
            let Some(pc) = heap.pop() else {
                return Ok(Outcome::Clean);
            };
            let m = 0.5 * (pc.s0 + pc.s1);
            if !(pc.s0 < m && m < pc.s1) {
                return Ok(Outcome::Open {
                    depth: bracket(lo, top),
                    why: Why::Precision,
                });
            }
            for (s0, s1) in [(pc.s0, m), (m, pc.s1)] {
                match self.piece(items, pc.item, s0, s1, budget, stop) {
                    Ok((v, p, next)) => {
                        if v > floor(best) {
                            best = Some((v, p));
                        }
                        heap.push(next);
                    }
                    Err(h) => return halted(h, floor(best), top),
                }
            }
        }
    }
}

/// A point box as three intervals.
fn boxed(p: Point3<Ivl>) -> [Ivl; 3] {
    [p.x, p.y, p.z]
}

/// An upper bound on the distance between any point of `a` and any point of `b`.
fn boxes_far(a: &[Ivl; 3], b: &[Ivl; 3]) -> f64 {
    let far = |x: Ivl, y: Ivl| (x.hi - y.lo).abs().max((y.hi - x.lo).abs());
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    let [fx, fy, fz] = [far(*ax, *bx), far(*ay, *by), far(*az, *bz)];
    let d = (fx * fx + fy * fy + fz * fz).sqrt();
    d * (1.0 + 4.0 * f64::EPSILON)
}

/// A lower bound on the distance from `p` to the box `bx`.
fn box_lower(p: Point3, bx: &[Ivl; 3]) -> f64 {
    let gap = |c: f64, i: Ivl| (i.lo - c).max(c - i.hi).max(0.0);
    let [x, y, z] = bx;
    let [gx, gy, gz] = [gap(p.x, *x), gap(p.y, *y), gap(p.z, *z)];
    let d = (gx * gx + gy * gy + gz * gz).sqrt();
    d * (1.0 - 4.0 * f64::EPSILON)
}

/// An upper bound on the distance from `p` to any point of the box `bx`.
fn box_far(p: Point3, bx: &[Ivl; 3]) -> f64 {
    let far = |c: f64, i: Ivl| (c - i.lo).abs().max((i.hi - c).abs());
    let [x, y, z] = bx;
    let [fx, fy, fz] = [far(p.x, *x), far(p.y, *y), far(p.z, *z)];
    let d = (fx * fx + fy * fy + fz * fz).sqrt();
    d * (1.0 + 4.0 * f64::EPSILON)
}
