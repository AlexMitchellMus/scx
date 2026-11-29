// Written for solidcorex. Apache-2.0.
//! The field path (research 73 §4.5, row SM6a): where one side has an implicit form `f`
//! ([`Implicit`]), the intersection is the zero set of `g = f(x(s, t))` over the other
//! side's pieces, a polynomial in rational Bernstein form ([`Net`], [`Implicit::field`]),
//! traced in that side's uv; the field side's uv comes from its own closed-form chart
//! inverse ([`Surface::invert`]).
//!
//! # The two proofs and the tolerance
//!
//! With `L` and `m` bounds of `|grad f|` above and below over the region (the piece's box
//! grown by twice the distance below) and `d = tol + shift + delta` (the coincidence, the
//! form's [`Implicit::shift`] and the net's [`Net::delta`](Net)):
//!
//! - **Apart** ([`apart`]): a net point within `d` of the form's zero set has `|g| <= L d
//!   W^k` (mean value along the segment), so `g - c W^k > 0` or `g + c W^k < 0` with `c =
//!   L d` (every Bernstein coefficient past its rounding bound) proves no point of the piece
//!   within the coincidence of the field side's surface.
//! - **Coincident**: `|g| <= m (tol - shift - delta) W^k` puts every point of the piece within
//!   the coincidence of that surface (`|f| / m` bounds the distance to the zero set where
//!   the gradient is at least `m` along the way).
//!
//! # The trace
//!
//! Each net piece (a Bézier cell of the other side that a surviving pair names) is cut into
//! dyadic squares of its unit square. A square is dropped by its box (more than the
//! coincidence from every box of the field side it was paired with) or by the sign proof,
//! taken whole when coincident (only a whole piece is: a smaller square within the
//! coincidence is a touch or a tangency, [`SsiError::Unresolved`] until row `SM6b`), kept as a
//! **graph cell** when `g_t` (or `g_s`) is strictly
//! signed (the zero set is then a graph over the other parameter: one root per column), and
//! otherwise split. A square at the resolution that must still split is
//! [`SsiError::Unresolved`] where it lies.
//!
//! The crossings of the zero set with the squares' edges are found once per **edge
//! segment** (the finest pieces the squares on both sides cut the line into), from the
//! piece's polynomial restricted to the segment ([`bernstein_roots`]), and their parity is
//! made to agree with one sign per grid point (zero counted positive), so the squares on the
//! two sides of a segment see the same crossings at the same bits. A graph cell's arcs then
//! follow from a sweep along the graph's parameter: each crossing of the bottom or top edge
//! toggles whether the arc is present. Roots within the coincidence of an edge's end, or a
//! cluster of roots no wider than that (an edge the curve touches), are taken at the end or
//! as one root per the parity: topology is claimed up to the coincidence (04 R73, Q3).
//!
//! Each arc is a polyline in the net side's uv: its vertices are column roots, as many as
//! the chord's sag needs to stay within half the caller's bar, at most the coincidence (a
//! bound of the curve's second derivative from those of `g` and of the surface). The polylines link through their
//! crossings into chains, and the chains are cut where the field side's inverse leaves its
//! extent (bisection on the chord: [`Rim`]) and where it crosses a periodic seam
//! ([`NodeKind::Seam`]).
//!
//! A coincident piece is clipped to the field side's extent in the net side's uv, as the
//! closed forms clip an overlap: with positive area when the extents overlap, else a
//! zero-width piece along the edge where they abut (the field side's extent grown by the
//! uv distance its derivative bound gives the coincidence, then clamped back into it).

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_algo::bernstein::Bounded;
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::invert::Inversion;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{About, ParamAxis};
use scx_surface::Surface;

use super::implicit::Implicit;
use super::net::{Net, up};
use super::pieces::{Candidates, boxes_apart};
use super::traced::{Branch, Certificate, End, Ends, Node, NodeKind, OnSurface, Rim, Traced};
use super::zeros::{
    Cell, Chain, Halt, Open, Rules, Screen, Square, StallAt, StallWhy, derivative_bounds, lerp,
    link, rim, strict_sign, trace_cell,
};
use crate::analytic::{Contact, Overlap};
use crate::error::SsiError;

/// The steps of the bisection that places a clip point on a chord.
const CLIP_STEPS: usize = 40;

/// A box grown by `r` on every side, rounded outward.
fn grow(b: &Extent3d, r: f64) -> Option<Extent3d> {
    let dn = |x: f64| (Ivl::from(x) - Ivl::from(r)).lo;
    let upp = |x: f64| (Ivl::from(x) + Ivl::from(r)).hi;
    Extent3d::from_bounds(
        dn(b.x_min()),
        dn(b.y_min()),
        dn(b.z_min()),
        upp(b.x_max()),
        upp(b.y_max()),
        upp(b.z_max()),
    )
}

fn unresolved(b: &Extent3d) -> SsiError {
    SsiError::Unresolved {
        at: b.mid(),
        size: Length::from_mm(b.max_length()),
    }
}

fn unresolved_at(p: Point3, size: f64) -> SsiError {
    SsiError::Unresolved {
        at: p,
        size: Length::from_mm(size),
    }
}

// ---------------------------------------------------------------------------------------
// The constants of one net piece against the form.

/// The bounds the proofs of one piece use (module docs).
struct Bounds {
    /// `c` of the apart proof: `L (tol + shift + delta)`.
    drop: f64,
    /// `m (tol - shift - delta)`, or 0 when the coincidence is no larger than the shifts.
    coincident: f64,
    /// `L (shift + delta)`: how far `g` of the exact surfaces may be from the computed one's
    /// zero, in units of `W^k`.
    exact: f64,
}

/// The bounds over a piece with box `bbox` of a net with distance `delta` (module docs).
fn bounds(form: &Implicit, bbox: &Extent3d, delta: f64, tol: f64) -> Option<Bounds> {
    let pre = up(tol + delta);
    let wide = grow(bbox, 4.0 * pre)?;
    let shift = form.shift(form.reach(&wide));
    if shift > pre {
        return None;
    }
    let d = up(pre + shift);
    let (l, m) = form.gradient(&wide)?;
    let margin = (Ivl::from(tol) - Ivl::from(shift) - Ivl::from(delta)).lo;
    Some(Bounds {
        drop: up(l * d),
        coincident: if margin > 0.0 {
            (Ivl::from(m) * Ivl::from(margin)).lo * (1.0 - gamma(2))
        } else {
            0.0
        },
        exact: up(l * up(shift + delta)),
    })
}

/// Whether the piece of `s` over `uv` (box `bbox`) is proved more than `tol` from the zero
/// set of `form` by the sign of the field (module docs). `false` is "not proved".
pub(crate) fn apart(
    form: &Implicit,
    s: &Surface,
    uv: &Extent2d,
    bbox: &Extent3d,
    tol: f64,
) -> bool {
    let proved = || -> Option<bool> {
        let net = Net::of(s, uv)?;
        let g = form.field(&net)?;
        let wk = net.weight_power(form.degree())?;
        let b = bounds(form, bbox, net.delta, tol)?;
        Some(signed_past(&g, &wk, b.drop))
    };
    proved().unwrap_or(false)
}

/// Whether `g - c W^k > 0` or `g + c W^k < 0` over the square.
fn signed_past(g: &Bounded, wk: &Bounded, c: f64) -> bool {
    g.add_scaled(wk, -c)
        .is_ok_and(|p| strict_sign(&p) == Some(1))
        || g.add_scaled(wk, c)
            .is_ok_and(|p| strict_sign(&p) == Some(-1))
}

/// Whether `|g| < c W^k` over the square.
fn within(g: &Bounded, wk: &Bounded, c: f64) -> bool {
    c > 0.0
        && wk.scale(c).sub(g).is_ok_and(|p| strict_sign(&p) == Some(1))
        && g.add_scaled(wk, c)
            .is_ok_and(|p| strict_sign(&p) == Some(1))
}

// ---------------------------------------------------------------------------------------
// The side choice.

/// The field side and its form: of the sides with an implicit form, the one whose field
/// has the least degree (`k` times the other side's degrees); on a tie the form of least
/// degree `k`, then the first. `None` when neither side has a form.
pub(crate) fn field_side(s: [&Surface; 2], e: [&Extent2d; 2]) -> Option<(usize, Implicit)> {
    let [a, b] = s;
    let [ae, be] = e;
    let cost = |form: Option<Implicit>, other: &Surface, ext: &Extent2d| {
        form.map(|f| {
            let degrees = other.to_nurbs(ext).map_or(usize::MAX / 8, |n| {
                n.degree(ParamAxis::U) + n.degree(ParamAxis::V)
            });
            (f.degree().saturating_mul(degrees), f)
        })
    };
    match (cost(Implicit::of(a), b, be), cost(Implicit::of(b), a, ae)) {
        (Some((x, f)), Some((y, g))) => Some(if (y, g.degree()) < (x, f.degree()) {
            (1, g)
        } else {
            (0, f)
        }),
        (Some((_, f)), None) => Some((0, f)),
        (None, Some((_, g))) => Some((1, g)),
        (None, None) => None,
    }
}

// ---------------------------------------------------------------------------------------
// One net piece: the field path's rules for the shared trace ([`super::zeros`]).

/// The field path's side of one piece's trace: the screen by boxes and the sign proofs,
/// the coincident patch, and the margins of the rim test and the vertex bounds.
struct FieldRules<'a> {
    ns: &'a Surface,
    fs: &'a Surface,
    fe: &'a Extent2d,
    partners: Vec<Extent3d>,
    tol: f64,
    floor: f64,
    b: Bounds,
    /// The coincidence in the field side's uv (over an upper bound of its first partials),
    /// the slack of a piece of no width; 0 when no bound is found.
    field_slack: f64,
}

impl Rules for FieldRules<'_> {
    type Error = SsiError;

    fn screen(
        &self,
        cell: &Cell<'_, Self>,
        q: &Square,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Screen, Halt<SsiError>> {
        let Some(uv) = cell.square_uv(q) else {
            return Ok(Screen::Split(None));
        };
        let Some(bbox) = self.ns.box_over(uv) else {
            return Ok(Screen::Split(None));
        };
        let Some(wk) = &q.wk else {
            return Ok(Screen::Split(Some(bbox)));
        };
        if self
            .partners
            .iter()
            .all(|p| boxes_apart(&bbox, p, self.tol))
            || signed_past(&q.g, wk, self.b.drop)
        {
            return Ok(Screen::Drop);
        }
        if within(&q.g, wk, self.b.coincident) {
            // A whole piece within the coincidence is a coincident patch; a part of one is
            // where the surfaces touch or run tangent within it (row SM6b), refused here.
            if q.level > 0 {
                return Err(cell.stall(StallWhy::EdgeOn, q, Some(bbox)));
            }
            if let Some(o) = self.overlap(&uv, budget, stop).map_err(Halt::Rule)? {
                return Ok(Screen::Take(o));
            }
        }
        Ok(Screen::Keep(Some(bbox)))
    }

    fn exact(&self) -> f64 {
        self.b.exact
    }

    fn rim_within(&self, g: &Bounded, wk: Option<&Bounded>) -> bool {
        wk.is_some_and(|wk| within(g, wk, self.b.coincident))
    }

    fn at_floor(&self, _: f64, bbox: Option<&Extent3d>) -> bool {
        bbox.is_none_or(|b| b.max_length() <= self.floor)
    }
}

/// The error of a halted piece: a stall at its box when it has one, else at the piece's
/// middle at the piece's size.
fn piece_error(h: Halt<SsiError>, ns: &Surface, uv: &Extent2d) -> SsiError {
    match h {
        Halt::Stall(StallAt { bbox: Some(b), .. }) => unresolved(&b),
        Halt::Stall(StallAt { bbox: None, .. }) => {
            unresolved_at(ns.point(uv.mid()), uv.x_length().max(uv.y_length()))
        }
        Halt::Exhausted(e) => e.into(),
        Halt::Stopped => SsiError::Stopped,
        Halt::Rule(e) => e,
    }
}

impl FieldRules<'_> {
    /// The coincident region over the square `uv` in both surfaces' uv, clipped to the
    /// field side's extent: the field side's uv is affine in the net side's over the square
    /// (checked at the corners, the edges' middles and the centre to half the coincidence),
    /// else `None` (the square is split). An empty list: the square lies beside the extent.
    fn overlap(
        &self,
        uv: &Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Overlap>>, SsiError> {
        let (lo, hi) = (uv.min(), uv.max());
        let foot = |p: Point2, budget: &mut Budget| -> Result<Point2, SsiError> {
            let x = self.ns.point(p);
            let inv = self
                .fs
                .invert(x, None, None, budget, stop)
                .map_err(|_| unresolved_at(x, 0.0))?;
            Ok(inv.into_foot().at)
        };
        let periods = [self.fs.domain().u.period(), self.fs.domain().v.period()];
        let unwrap = |q: Point2, near: Point2| {
            let fix =
                |x: f64, n: f64, p: Option<f64>| p.map_or(x, |p| x - p * fmath_round((x - n) / p));
            let [pu, pv] = periods;
            Point2::new(fix(q.x, near.x, pu), fix(q.y, near.y, pv))
        };
        let q0 = foot(lo, budget)?;
        let q1 = unwrap(foot(Point2::new(hi.x, lo.y), budget)?, q0);
        let q3 = unwrap(foot(Point2::new(lo.x, hi.y), budget)?, q0);
        let (e1, e3) = (q1 - q0, q3 - q0);
        let map = |s: f64, t: f64| q0 + e1 * s + e3 * t;
        for (s, t) in [
            (1.0, 1.0),
            (0.5, 0.0),
            (1.0, 0.5),
            (0.5, 1.0),
            (0.0, 0.5),
            (0.5, 0.5),
        ] {
            let p = self
                .ns
                .point(Point2::new(lerp(lo.x, hi.x, s), lerp(lo.y, hi.y, t)));
            if (self.fs.point(map(s, t)) - p).length() > 0.5 * self.tol {
                return Ok(None);
            }
        }
        let det = e1.x * e3.y - e1.y * e3.x;
        if det == 0.0 || !det.is_finite() {
            return Ok(None);
        }
        let to_n = |q: Point2| {
            let d = q - q0;
            let s = (d.x * e3.y - d.y * e3.x) / det;
            let t = (e1.x * d.y - e1.y * d.x) / det;
            Point2::new(
                lerp(lo.x, hi.x, s.clamp(0.0, 1.0)),
                lerp(lo.y, hi.y, t.clamp(0.0, 1.0)),
            )
        };
        let poly = [q0, map(1.0, 0.0), map(1.0, 1.0), map(0.0, 1.0)];
        let shifts =
            |p: Option<f64>| -> Vec<f64> { p.map_or_else(|| vec![0.0], |p| vec![-p, 0.0, p]) };
        let [pu, pv] = periods;
        let (su, sv) = (shifts(pu), shifts(pv));
        let moved = |du: f64, dv: f64| -> Vec<Point2> {
            poly.iter()
                .map(|q| Point2::new(q.x + du, q.y + dv))
                .collect()
        };
        let piece = |clipped: &[Point2], du: f64, dv: f64| Overlap {
            on_a: clipped
                .iter()
                .map(|q| to_n(Point2::new(q.x - du, q.y - dv)))
                .collect(),
            on_b: clipped.to_vec(),
        };
        let mut out = Vec::new();
        for &du in &su {
            for &dv in &sv {
                let clipped = clip_rect(&moved(du, dv), self.fe);
                if clipped.len() >= 3 && polygon_area(&clipped) > 0.0 {
                    out.push(piece(&clipped, du, dv));
                }
            }
        }
        // No overlap of positive area: where the square's image touches the extent within
        // the coincidence (a neighbour on the same surface), a piece of no width there, as
        // the closed forms give (its vertices clamped into the extent).
        if out.is_empty() && self.field_slack > 0.0 {
            let r = self.field_slack;
            let fe = self.fe;
            if let Some(grown) = Extent2d::from_bounds(
                fe.x_min() - r,
                fe.y_min() - r,
                fe.x_max() + r,
                fe.y_max() + r,
            ) {
                for &du in &su {
                    for &dv in &sv {
                        let clipped = clip_rect(&moved(du, dv), &grown);
                        if clipped.len() >= 3 {
                            let flat: Vec<Point2> =
                                clipped.iter().map(|q| clamp_to(*q, fe)).collect();
                            out.push(piece(&flat, du, dv));
                        }
                    }
                }
            }
        }
        Ok(Some(out))
    }
}

/// `x` rounded to the nearest integer (half away from zero), in plain arithmetic.
fn fmath_round(x: f64) -> f64 {
    x.round()
}

/// The convex polygon `poly` clipped to the rectangle `r` (Sutherland-Hodgman).
fn clip_rect(poly: &[Point2], r: &Extent2d) -> Vec<Point2> {
    let mut out = poly.to_vec();
    let sides: [(usize, f64, bool); 4] = [
        (0, r.x_min(), true),
        (0, r.x_max(), false),
        (1, r.y_min(), true),
        (1, r.y_max(), false),
    ];
    for (axis, c, keep_above) in sides {
        let coord = |p: &Point2| if axis == 0 { p.x } else { p.y };
        let inside = |p: &Point2| {
            if keep_above {
                coord(p) >= c
            } else {
                coord(p) <= c
            }
        };
        let input = std::mem::take(&mut out);
        let n = input.len();
        for k in 0..n {
            let (Some(&a), Some(&b)) = (input.get(k), input.get((k + 1) % n)) else {
                continue;
            };
            let (ia, ib) = (inside(&a), inside(&b));
            if ia {
                out.push(a);
            }
            if ia != ib {
                let t = (c - coord(&a)) / (coord(&b) - coord(&a));
                let mut p = a + (b - a) * t;
                if axis == 0 {
                    p.x = c;
                } else {
                    p.y = c;
                }
                out.push(p);
            }
        }
    }
    out
}

fn polygon_area(p: &[Point2]) -> f64 {
    let n = p.len();
    let mut a = 0.0;
    for k in 0..n {
        if let (Some(x), Some(y)) = (p.get(k), p.get((k + 1) % n)) {
            a += x.x * y.y - y.x * x.y;
        }
    }
    0.5 * a.abs()
}

// ---------------------------------------------------------------------------------------
// Placing and output.

/// A vertex of a chain with the field side placed.
#[derive(Clone, Copy, Debug)]
struct Placed {
    uv: Point2,
    p: Point3,
    q: Point2,
    inside: bool,
    /// The distance bound to the intersection (3D).
    err: f64,
    /// The foot's distance from the point on the field side.
    residual: f64,
}

/// How an output branch ends before it is oriented.
#[derive(Clone, Copy, Debug)]
enum Cut {
    RimNet,
    RimField,
    Seam(usize),
}

/// The context of the output stage.
struct Out<'a> {
    ns: &'a Surface,
    fs: &'a Surface,
    fe: &'a Extent2d,
    nside: usize,
}

impl Out<'_> {
    fn place(
        &self,
        uv: Point2,
        err: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Placed, SsiError> {
        let p = self.ns.point(uv);
        let inv = self
            .fs
            .invert(p, None, Some(self.fe), budget, stop)
            .map_err(|_| unresolved_at(p, 0.0))?;
        let inside = matches!(inv, Inversion::Inside(_));
        let foot = inv.into_foot();
        Ok(Placed {
            uv,
            p,
            q: clamp_to(foot.at, self.fe),
            inside,
            err,
            residual: foot.distance,
        })
    }

    /// The last inside point on the chord from `a` (inside) to `b` (outside), by
    /// bisection; its field uv clamped to the extent.
    fn clip(
        &self,
        a: &Placed,
        b: &Placed,
        sag: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Placed, SsiError> {
        let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
        let at = |x: f64| a.uv + (b.uv - a.uv) * x;
        let err = up(a.err.max(b.err) + sag);
        let mut best = *a;
        for _ in 0..CLIP_STEPS {
            let mid = 0.5 * (lo + hi);
            let p = self.place(at(mid), err, budget, stop)?;
            if p.inside {
                lo = mid;
                best = p;
            } else {
                hi = mid;
            }
        }
        best.err = err;
        Ok(best)
    }
}

fn clamp_to(q: Point2, e: &Extent2d) -> Point2 {
    Point2::new(
        q.x.clamp(e.x_min(), e.x_max()),
        q.y.clamp(e.y_min(), e.y_max()),
    )
}

/// A run of placed vertices, how it starts and ends, and whether it closes on itself.
type Run = (Vec<Placed>, [Cut; 2], bool);

/// The pieces of a chain inside the field side's extent, cut at its seams: each a run of
/// placed vertices and how it starts and ends.
fn runs(
    out: &Out<'_>,
    chain: &Chain,
    nodes: &mut Vec<Node>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Run>, SsiError> {
    let mut placed = Vec::with_capacity(chain.verts.len());
    for &(uv, err) in &chain.verts {
        budget.charge(1)?;
        stop.check()?;
        placed.push(out.place(uv, err, budget, stop)?);
    }
    let closed = chain.ends.is_none();
    // A loop with a vertex outside is read from that vertex, as an open chain.
    if closed && let Some(k) = placed.iter().position(|v| !v.inside) {
        placed.rotate_left(k);
        if let Some(&first) = placed.first() {
            placed.push(first);
        }
    }
    let all_inside = placed.iter().all(|v| v.inside);
    let ends = chain.ends.unwrap_or([Open::Loose; 2]);
    // Runs of inside vertices, clipped at each transition.
    let mut pieces: Vec<(Vec<Placed>, [Cut; 2])> = Vec::new();
    if closed && all_inside {
        pieces.push((placed.clone(), [Cut::RimField; 2]));
    } else {
        let mut cur: Vec<Placed> = Vec::new();
        let mut start = Cut::RimField;
        for (k, v) in placed.iter().enumerate() {
            if v.inside {
                if cur.is_empty() {
                    if k == 0 {
                        if ends.first() == Some(&Open::Loose) && !closed {
                            return Err(unresolved_at(v.p, 0.0));
                        }
                        start = Cut::RimNet;
                    } else if let Some(prev) = placed.get(k - 1) {
                        cur.push(out.clip(v, prev, chain.sag, budget, stop)?);
                        start = Cut::RimField;
                    }
                }
                cur.push(*v);
            } else if !cur.is_empty() {
                if let Some(last) = cur.last().copied() {
                    cur.push(out.clip(&last, v, chain.sag, budget, stop)?);
                }
                pieces.push((std::mem::take(&mut cur), [start, Cut::RimField]));
            }
        }
        if !cur.is_empty() {
            if ends.last() == Some(&Open::Loose) && !closed {
                let at = cur.last().map_or(Point3::new(0.0, 0.0, 0.0), |v| v.p);
                return Err(unresolved_at(at, 0.0));
            }
            pieces.push((cur, [start, Cut::RimNet]));
        }
    }
    // Seams.
    let periods = [out.fs.domain().u.period(), out.fs.domain().v.period()];
    let mut result = Vec::new();
    for (mut vs, ends) in pieces {
        let jumps = seam_jumps(&vs, periods);
        if jumps.is_empty() {
            result.push((vs, ends, closed && all_inside));
            continue;
        }
        if closed && all_inside {
            // Read the loop from its first seam: drop the repeated end.
            let first = jumps.first().copied().unwrap_or(0);
            vs.rotate_left(first + 1);
            if let Some(&f) = vs.first() {
                vs.push(f);
            }
        }
        let jumps = seam_jumps(&vs, periods);
        let mut cur: Vec<Placed> = Vec::new();
        let mut start = ends.first().copied().unwrap_or(Cut::RimField);
        let mut first_node = None;
        for (k, v) in vs.iter().enumerate() {
            cur.push(*v);
            if jumps.contains(&k)
                && let Some(next) = vs.get(k + 1)
            {
                let (end_v, start_v) = seam_cut(out, v, next, periods, chain.sag)?;
                let node = nodes.len();
                let uvs = if out.nside == 0 {
                    [end_v.uv, end_v.q]
                } else {
                    [end_v.q, end_v.uv]
                };
                nodes.push(Node {
                    point: end_v.p,
                    uv: uvs,
                    kind: NodeKind::Seam,
                });
                first_node.get_or_insert(node);
                cur.push(end_v);
                result.push((std::mem::take(&mut cur), [start, Cut::Seam(node)], false));
                cur.push(start_v);
                start = Cut::Seam(node);
            }
        }
        if !cur.is_empty() {
            let end = if closed && all_inside {
                first_node.map_or(Cut::RimField, Cut::Seam)
            } else {
                ends.last().copied().unwrap_or(Cut::RimField)
            };
            if closed
                && all_inside
                && let Some(f) = result.first_mut()
                && f.1.first().is_some_and(|c| matches!(c, Cut::RimField))
            {
                // The loop's first piece starts where the last ends: join them.
                let mut joined = std::mem::take(&mut cur);
                joined.extend(f.0.iter().skip(1).copied());
                f.0 = joined;
                f.1 = [start, f.1.last().copied().unwrap_or(end)];
            } else {
                result.push((cur, [start, end], false));
            }
        }
    }
    Ok(result)
}

/// The indices `k` where the field uv jumps by more than half a period from vertex `k` to
/// `k + 1`.
fn seam_jumps(vs: &[Placed], periods: [Option<f64>; 2]) -> Vec<usize> {
    let [pu, pv] = periods;
    vs.windows(2)
        .enumerate()
        .filter(|(_, w)| {
            matches!(w, [a, b] if pu.is_some_and(|p| (b.q.x - a.q.x).abs() > 0.5 * p)
                || pv.is_some_and(|p| (b.q.y - a.q.y).abs() > 0.5 * p))
        })
        .map(|(k, _)| k)
        .collect()
}

/// The two sides of the seam crossing between `a` and `b`: the end of the piece before (on
/// `a`'s side of the seam) and the start of the piece after, at one point.
fn seam_cut(
    out: &Out<'_>,
    a: &Placed,
    b: &Placed,
    periods: [Option<f64>; 2],
    sag: f64,
) -> Result<(Placed, Placed), SsiError> {
    let [pu, pv] = periods;
    let unwrap =
        |x: f64, near: f64, p: Option<f64>| p.map_or(x, |p| x - p * ((x - near) / p).round());
    let bq = Point2::new(unwrap(b.q.x, a.q.x, pu), unwrap(b.q.y, a.q.y, pv));
    let shift = b.q - bq;
    // The seam line crossed, in a's frame: the extent's boundary nearest the jump.
    let fe = out.fe;
    let lam = |x0: f64, x1: f64, lo: f64, hi: f64| -> Option<f64> {
        let bound = if x1 > x0 { hi } else { lo };
        let d = x1 - x0;
        (d != 0.0).then(|| ((bound - x0) / d).clamp(0.0, 1.0))
    };
    let t = if pu.is_some() && shift.x != 0.0 {
        lam(a.q.x, bq.x, fe.x_min(), fe.x_max())
    } else {
        lam(a.q.y, bq.y, fe.y_min(), fe.y_max())
    }
    .ok_or_else(|| unresolved_at(a.p, 0.0))?;
    let uv = a.uv + (b.uv - a.uv) * t;
    let q = a.q + (bq - a.q) * t;
    // Too large a step in the field's uv for its chord: a pole, not a seam.
    let step = (bq - a.q).length();
    if pu.is_some_and(|p| step > 0.125 * p) || pv.is_some_and(|p| step > 0.125 * p) {
        return Err(unresolved_at(a.p, (b.p - a.p).length()));
    }
    let p = out.ns.point(uv);
    let err = up(a.err.max(b.err) + sag);
    let residual = a.residual.max(b.residual);
    let end = Placed {
        uv,
        p,
        q: clamp_to(q, fe),
        inside: true,
        err,
        residual,
    };
    let start = Placed {
        q: clamp_to(q + shift, fe),
        ..end
    };
    Ok((end, start))
}

/// The second-partial bound of the field side over the uv box of `qs`.
fn field_d2(fs: &Surface, fe: &Extent2d, qs: &[Point2]) -> Option<f64> {
    let b = Extent2d::hull(qs.iter().copied())?;
    let n = fs.to_nurbs(fe).ok()?;
    let jet = n
        .partials_over::<2>(
            [
                Ivl::new(b.x_min(), b.x_max()),
                Ivl::new(b.y_min(), b.y_max()),
            ],
            0,
            About::Middle,
        )
        .ok()?;
    let norm = |v: Option<[Ivl; 3]>| v.map(|[x, y, z]| Vec3::new(x, y, z).norm().hi);
    let d2 = norm(jet.get(2, 0))?
        .max(norm(jet.get(1, 1))?)
        .max(norm(jet.get(0, 2))?);
    d2.is_finite().then_some(up(d2))
}

/// One output branch from a run (module docs): oriented along `n_a x n_b`, on a chord-length
/// parameter, with its certificate.
fn branch(
    out: &Out<'_>,
    run: Vec<Placed>,
    cuts: [Cut; 2],
    closed: bool,
    chain: &Chain,
) -> Result<Option<Branch>, SsiError> {
    let mut vs: Vec<Placed> = Vec::with_capacity(run.len());
    for v in run {
        if vs
            .last()
            .is_none_or(|l: &Placed| (v.p - l.p).length() > 0.0)
        {
            vs.push(v);
        }
    }
    if closed
        && vs.len() > 2
        && let Some(&f) = vs.first()
    {
        vs.push(f);
    }
    if vs.len() < 2 {
        return Ok(None);
    }
    let field_rim = if out.nside == 0 { Rim::B } else { Rim::A };
    let net_rim = if out.nside == 0 { Rim::A } else { Rim::B };
    let to_end = |c: Cut| match c {
        Cut::RimNet => End::Rim(net_rim),
        Cut::RimField => End::Rim(field_rim),
        Cut::Seam(n) => End::Node(n),
    };
    let mut ends = cuts.map(to_end);
    // The orientation, at the middle chord.
    let m = (vs.len() - 1) / 2;
    if let (Some(a), Some(b)) = (vs.get(m), vs.get(m + 1)) {
        let nn = out.ns.normal(a.uv, [Approach::Above; 2]);
        let nf = out.fs.normal(a.q, [Approach::Above; 2]);
        if let (Some(nn), Some(nf)) = (nn, nf) {
            let (na, nb) = if out.nside == 0 {
                (nn.as_vec(), nf.as_vec())
            } else {
                (nf.as_vec(), nn.as_vec())
            };
            if (b.p - a.p).dot(na.cross(nb)) < 0.0 {
                vs.reverse();
                ends.reverse();
            }
        }
    }
    let at = vs.first().map_or(Point3::new(0.0, 0.0, 0.0), |v| v.p);
    let bad = |_| unresolved_at(at, 0.0);
    let mut knots = vec![0.0, 0.0];
    let mut t = 0.0_f64;
    for w in vs.windows(2) {
        if let [a, b] = w {
            t += (b.p - a.p).length();
            knots.push(t);
        }
    }
    knots.push(t);
    let kv = KnotVector::new(1, knots).map_err(bad)?;
    let p3: Vec<[f64; 3]> = vs.iter().map(|v| [v.p.x, v.p.y, v.p.z]).collect();
    let pn: Vec<[f64; 2]> = vs.iter().map(|v| [v.uv.x, v.uv.y]).collect();
    let pf: Vec<[f64; 2]> = vs.iter().map(|v| [v.q.x, v.q.y]).collect();
    let curve = NurbsCurve::new(kv.clone(), p3, None).map_err(bad)?;
    let cn = NurbsCurve::new(kv.clone(), pn, None).map_err(bad)?;
    let cf = NurbsCurve::new(kv, pf, None).map_err(bad)?;
    let reach = vs.iter().fold(0.0_f64, |r, v| {
        r.max(v.p.x.abs()).max(v.p.y.abs()).max(v.p.z.abs())
    });
    let round = up(gamma(64) * reach);
    let err = vs.iter().fold(0.0_f64, |e, v| e.max(v.err));
    let step = |f: &dyn Fn(&Placed) -> Point2| {
        vs.windows(2).fold(0.0_f64, |m, w| match w {
            [a, b] => {
                let d = f(b) - f(a);
                m.max(d.x.abs() + d.y.abs())
            }
            _ => m,
        })
    };
    let hn = step(&|v| v.uv);
    let on_n = up(0.125 * hn * hn * chain.d2 + round);
    let qs: Vec<Point2> = vs.iter().map(|v| v.q).collect();
    let d2f = field_d2(out.fs, out.fe, &qs).ok_or_else(|| unresolved_at(at, 0.0))?;
    let residual = vs.iter().fold(0.0_f64, |e, v| e.max(v.residual));
    let hf = step(&|v| v.q);
    let on_f = up(residual + 0.125 * hf * hf * d2f + round);
    let to_intersection = up(err + chain.sag + round);
    let (pa, pb, oa, ob) = if out.nside == 0 {
        (cn, cf, on_n, on_f)
    } else {
        (cf, cn, on_f, on_n)
    };
    let ends = match ends {
        [a, b] if closed && matches!((a, b), (End::Rim(_), End::Rim(_))) => Ends::Closed,
        [start, end] => Ends::Open { start, end },
    };
    Ok(Some(Branch {
        curve: Arc::new(curve),
        pcurves: [Curve2::Nurbs(Arc::new(pa)), Curve2::Nurbs(Arc::new(pb))],
        contact: Contact::Transversal,
        ends,
        certificate: Certificate {
            to_intersection: Length::from_mm(to_intersection),
            on_surface: [
                OnSurface::Within(Length::from_mm(oa)),
                OnSurface::Within(Length::from_mm(ob)),
            ],
        },
    }))
}

/// Where the surfaces meet, by the field path (module docs), when a side has an implicit
/// form; `Ok(None)` when neither has one. The chords' sag is kept within half of `bar`
/// (taken at most the coincidence).
pub(crate) fn trace(
    found: &Candidates<'_>,
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    floor: f64,
    bar: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let Some((f, form)) = field_side(surfaces, extents) else {
        return Ok(None);
    };
    let nside = 1 - f;
    let ([sa, sb], [ea, eb]) = (surfaces, extents);
    let (ns, fs, ne, fe) = if nside == 0 {
        (sa, sb, ea, eb)
    } else {
        (sb, sa, eb, ea)
    };
    let tol = found.tolerance();
    let bar = bar.min(tol);
    // The pieces of the net side the pairs name, in order of first appearance, each with
    // its partners' boxes.
    let mut order: Vec<(Extent2d, Extent3d, Vec<Extent3d>)> = Vec::new();
    let mut at: BTreeMap<[u64; 4], usize> = BTreeMap::new();
    for pair in found.pairs() {
        let (np, fp) = if nside == 0 {
            (pair.a, pair.b)
        } else {
            (pair.b, pair.a)
        };
        let key = [
            np.uv.x_min().to_bits(),
            np.uv.y_min().to_bits(),
            np.uv.x_max().to_bits(),
            np.uv.y_max().to_bits(),
        ];
        let k = *at.entry(key).or_insert_with(|| {
            order.push((np.uv, np.bbox, Vec::new()));
            order.len() - 1
        });
        if let Some(c) = order.get_mut(k) {
            c.2.push(fp.bbox);
        }
    }
    let field_slack = derivative_bounds(fs, fe).map_or(0.0, |([ju, jv], _)| {
        let j = ju.max(jv);
        if j > 0.0 {
            (Ivl::from(tol) / Ivl::from(j)).lo
        } else {
            0.0
        }
    });
    let mut arcs = Vec::new();
    let mut ports = BTreeMap::new();
    let mut overlaps = Vec::new();
    for (id, (uv, bbox, partners)) in order.into_iter().enumerate() {
        let refuse = || unresolved(&bbox);
        let net = Net::of(ns, &uv).ok_or_else(refuse)?;
        let g = form.field(&net).ok_or_else(refuse)?;
        let wk = net.weight_power(form.degree()).ok_or_else(refuse)?;
        let b = bounds(&form, &bbox, net.delta, tol).ok_or_else(refuse)?;
        let (j, d2) = derivative_bounds(ns, &uv).ok_or_else(refuse)?;
        let piece = FieldRules {
            ns,
            fs,
            fe,
            partners,
            tol,
            floor,
            b,
            field_slack,
        };
        let cell = Cell {
            id,
            uv,
            tol,
            bar,
            g,
            j,
            d2,
            rim: rim(&uv, ne),
            rules: &piece,
        };
        let o = trace_cell(&cell, Some(wk), budget, stop).map_err(|h| piece_error(h, ns, &uv))?;
        arcs.extend(o.arcs);
        ports.extend(o.ports);
        overlaps.extend(o.overlaps);
    }
    let chains = link(ne, &arcs, &ports).map_err(|s| unresolved_at(ns.point(s.uv), s.size))?;
    let out = Out { ns, fs, fe, nside };
    let mut traced = Traced::default();
    for chain in &chains {
        if chain.verts.len() < 2 {
            continue;
        }
        for (run, cuts, closed) in runs(&out, chain, &mut traced.nodes, budget, stop)? {
            if let Some(b) = branch(&out, run, cuts, closed, chain)? {
                traced.branches.push(b);
            }
        }
    }
    traced.coincident = overlaps
        .into_iter()
        .map(|o| {
            if nside == 0 {
                o
            } else {
                Overlap {
                    on_a: o.on_b,
                    on_b: o.on_a,
                }
            }
        })
        .collect();
    Ok(Some(traced))
}
