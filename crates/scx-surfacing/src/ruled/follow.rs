// Written for solidcorex. Apache-2.0.
//! The far edge of a free strip that follows its rulings' ends (row `PF10352`; the pin's
//! `followed`, SolidCraft #40705), and whether a strip folds or lies on itself.
//!
//! **The far curve** ([`followed`]) is the least-squares fit of the rulings' ends on its edge's
//! own basis, from corner to corner, and nothing else: no fairness, end tangents or joint terms.
//! Those pull the far curve straight by as much however narrow the strip is: a strip 0.5 wide
//! off a wavy edge came out up to 2.9 times too large. While the curve strays past the tolerance
//! the edge is taken with more knots (the same curve, exactly). A far curve that cannot follow
//! is refused, never built wide or narrow.
//!
//! **The knots** ([`rung`]). Round `k` cuts every span of the edge in `2^k`, and, unlike the
//! pin's halving, closes in on each knot the edge has: the direction square to an edge is one
//! order less smooth there than the edge is, so an even halving gains a fourth of the error a
//! round there (a half where the edge's curvature jumps, which the pin ends off the rulings)
//! while it gains a sixteenth elsewhere. The rounds depend on the edge alone, never on the strip's
//! width or angle, so a list of handles still finds its knots by its length when those change
//! ([`knots_for`]).
//!
//! **Folds** ([`folds`]) are read on the control points, not at samples: a Bezier piece's tangent
//! lies in the cone of its control polygon's legs (its weights being positive), so where every
//! leg of the far edge runs forward with every leg of the edge, no ruling there crosses its
//! neighbour. A piece that shows neither is halved.
//!
//! **A strip on itself** ([`crossing`]) that folds nowhere: a flat strip is embedded where its
//! outline does not cross itself, so its outline is asked; any other strip's surface is
//! ([`NurbsSurface::crosses_itself`]: a proof when it finds one, a search by samples when not).

use std::sync::Arc;

use scx_bodyq::BodyqError;
use scx_curve::{Curve, Meeting};
use scx_make::{MakeError, RuledError};
use scx_num::banded::solve_banded_many;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::{bezier_spans, split};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError};

use super::{
    CLOSE_PER_SPAN, Edge, Field, MAX_FREE, Reading, Strip, StripError, StripRefusal, point,
    rational_basis, refused, with_points,
};

/// Rounds of more knots. The pin's `MAX_HALVINGS`, 6, are of a far curve within `1e-5` of the body's
/// size; this one is held to the approximation tolerance.
const ROUNDS: u32 = 9;
/// Rounds that close in on the knots: past them the spans there would be shorter than rounding.
const CLOSING: u32 = 6;
/// How many halvings a round closes in on a knot by, over halving the spans: there the error falls
/// with the span's length alone, elsewhere with its fourth power.
const CLOSER: u32 = 3;
/// The least share of the largest diagonal number a pivot of the fit may be.
const LEAST_PIVOT: f64 = 1e-14;
/// Halvings of a piece whose legs show neither a fold nor none, past which its chords say.
const FOLD_DEPTH: u32 = 24;
/// The legs of one stretch of a flat outline turn less than this (radians): a stretch, or two
/// that follow each other, then never cross themselves.
const STRETCH_TURN: f64 = 1.5;
/// Halvings of a piece that turns more than [`STRETCH_TURN`].
const STRETCH_DEPTH: u32 = 24;

/// Work paid and polled before it is done.
fn pay(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), StripError> {
    stop.check().map_err(BodyqError::from)?;
    Ok(budget.charge(units as u64).map_err(BodyqError::from)?)
}

/// The interior knots `c` has to be closed in on: those it is smooth at (not a corner of it, at
/// its degree), and its spans.
fn joints_and_spans(c: &NurbsCurve<3>) -> (Vec<f64>, Vec<[f64; 2]>) {
    let d = c.domain();
    let breaks: Vec<(f64, usize)> = c.knot_vector().breakpoints().collect();
    let joints = breaks
        .iter()
        .filter(|&&(t, m)| t > d.min() && t < d.max() && m < c.degree())
        .map(|&(t, _)| t)
        .collect();
    let spans = breaks
        .windows(2)
        .filter_map(|w| match *w {
            [(a, _), (z, _)] if a >= d.min() && z <= d.max() => Some([a, z]),
            _ => None,
        })
        .collect();
    (joints, spans)
}

/// How often round `k` halves the part beside a knot towards it.
fn closings(k: u32) -> u32 {
    CLOSER * k.min(CLOSING)
}

/// How many control points [`rung`] `k` has.
fn rung_count(c: &NurbsCurve<3>, k: u32, close_in: bool) -> usize {
    let (joints, spans) = joints_and_spans(c);
    let near = if close_in {
        2 * closings(k) as usize * joints.len()
    } else {
        0
    };
    c.points().len() + spans.len() * ((1_usize << k) - 1) + near
}

/// `c` with each span cut in `2^k` even parts, and, to `close_in` on its knots, the part on
/// either side of each knot it is smooth at halved [`closings`] times towards it (Boehm's
/// insertion: the same curve).
fn rung(
    c: &NurbsCurve<3>,
    k: u32,
    close_in: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<3>, StripError> {
    let (joints, spans) = joints_and_spans(c);
    let parts = 1_u32 << k;
    let mut knots: Vec<f64> = Vec::new();
    for [a, z] in spans {
        let part = (z - a) / f64::from(parts);
        let end = |at: f64| close_in && joints.contains(&at);
        for halving in (1..=closings(k)).rev().filter(|_| end(a)) {
            knots.push(a + part * fmath::powi(0.5, halving as i32));
        }
        knots.extend((1..parts).map(|i| a + (z - a) * f64::from(i) / f64::from(parts)));
        for halving in (1..=closings(k)).filter(|_| end(z)) {
            knots.push(z - part * fmath::powi(0.5, halving as i32));
        }
    }
    let mut out = c.clone();
    for t in knots {
        pay(1 + out.points().len() / 64, budget, stop)?;
        out = out.insert_knot(t, 1)?;
    }
    Ok(out)
}

/// The edge a list of handles for `count` control points was given for, by its length alone: the
/// edge as it is (`own`), then `needed` (its joints less those it does not need) with its spans
/// halved evenly, as the pin lists them, then one of [`followed`]'s rounds. `None` for a length
/// none of them has.
pub(super) fn knots_for(
    own: &NurbsCurve<3>,
    needed: &NurbsCurve<3>,
    count: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NurbsCurve<3>>, StripError> {
    if own.points().len() == count {
        return Ok(Some(own.clone()));
    }
    for close_in in [false, true] {
        for k in 0..=ROUNDS {
            if rung_count(needed, k, close_in) == count {
                return rung(needed, k, close_in, budget, stop).map(Some);
            }
        }
    }
    Ok(None)
}

/// Whether [`knots_for`] would read a list of handles for round `k` as another edge's.
fn taken(own: &NurbsCurve<3>, needed: &NurbsCurve<3>, k: u32) -> bool {
    let count = rung_count(needed, k, true);
    k > 0
        && (own.points().len() == count
            || (rung_count(needed, k, false) != count
                && (0..=ROUNDS).any(|j| rung_count(needed, j, false) == count)))
}

/// A free strip to be followed.
pub(super) struct Free<'a> {
    pub(super) edge: &'a Edge<'a>,
    pub(super) field: &'a Field,
    /// The strip's place in the chain.
    pub(super) place: usize,
    /// Its first and last reading: the far edge runs from the one's ruling end to the other's.
    pub(super) ends: [Reading; 2],
    /// Fractions of the edge the far curve is measured at, besides those in its spans.
    pub(super) watch: &'a [f64],
}

impl Free<'_> {
    fn end_at(
        &self,
        base: &NurbsCurve<3>,
        f: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point3, StripError> {
        let r = self.edge.at(base, self.field, f, budget, stop)?;
        Ok(r.p + r.ruling * self.field.distance)
    }
}

/// The strip's edge on the knots its far curve needs, and that far curve: within `tol` of the
/// rulings' ends at [`CLOSE_PER_SPAN`] places a span and at every place watched (module docs).
/// Sampled between them ([`scx_num::cert::Owed::RuledFarCurve`]).
///
/// More knots by a stated rule while a measured distance is past its bound, not a retry; past
/// [`ROUNDS`] or [`MAX_FREE`] the strip is refused ([`StripRefusal::FarStrays`]).
// perf: some tens of ms for a wavy edge of four spans, one or two before (PF10352), when it missed.
// Each round reads the face at some 13 places a span; a round costs about twice the one
// before it. The fit is banded: its cost runs with the control points.
pub(super) fn followed(
    free: &Free<'_>,
    own: &NurbsCurve<3>,
    needed: &NurbsCurve<3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsCurve<3>, NurbsCurve<3>), StripError> {
    for k in (0..=ROUNDS).filter(|&k| !taken(own, needed, k)) {
        let count = rung_count(needed, k, true);
        if count > MAX_FREE {
            if k == 0 {
                return refused(StripRefusal::TooManyFree(count));
            }
            break;
        }
        let base = rung(needed, k, true, budget, stop)?;
        let top = fitted(free, &base, budget, stop)?;
        if !strays(free, &base, &top, tol, budget, stop)? {
            return Ok((base, top));
        }
    }
    refused(StripRefusal::FarStrays {
        strip: free.place,
        tol,
    })
}

/// The far curve on `base`'s knots and weights nearest the rulings' ends in least squares, at the
/// Greville abscissae and [`CLOSE_PER_SPAN`] places inside each span; its ends the rulings' own.
fn fitted(
    free: &Free<'_>,
    base: &NurbsCurve<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<3>, StripError> {
    let singular = || StripError::Refused(StripRefusal::Singular);
    let [a, b] = free.ends.map(|r| r.p + r.ruling * free.field.distance);
    let (count, p, d) = (base.points().len(), base.degree(), base.domain());
    let m = count.saturating_sub(2);
    if m == 0 {
        return with_points(base, &[a, b]);
    }
    let mut at: Vec<f64> = (0..count)
        .map(|i| base.knots().iter().skip(i + 1).take(p).sum::<f64>() / p.max(1) as f64)
        .collect();
    for [a, z] in joints_and_spans(base).1 {
        at.extend(
            (0..CLOSE_PER_SPAN).map(|q| a + (z - a) * (q as f64 + 0.5) / CLOSE_PER_SPAN as f64),
        );
    }
    let width = 2 * p + 1;
    let mut rows = vec![0.0; m * width];
    let mut right = vec![[0.0; 3]; m];
    for t in at {
        let t = t.clamp(d.min(), d.max());
        pay(1, budget, stop)?;
        let mut rest = free
            .end_at(base, (t - d.min()) / (d.max() - d.min()), budget, stop)?
            .to_vec();
        let mut unknown: Vec<(usize, f64)> = Vec::with_capacity(p + 1);
        for (i, [r, ..]) in rational_basis(base, t).ok_or_else(singular)? {
            if i == 0 {
                rest -= a.to_vec() * r;
            } else if i > m {
                rest -= b.to_vec() * r;
            } else {
                unknown.push((i - 1, r));
            }
        }
        for &(i, ri) in &unknown {
            for &(j, rj) in &unknown {
                if let Some(x) = rows.get_mut(i * width + j + p - i) {
                    *x += ri * rj;
                }
            }
            if let Some(x) = right.get_mut(i) {
                for (x, r) in x.iter_mut().zip([rest.x, rest.y, rest.z]) {
                    *x += ri * r;
                }
            }
        }
    }
    pay(m, budget, stop)?;
    let x = solve_banded_many(m, p, &rows, &right, LEAST_PIVOT).map_err(|_| singular())?;
    let points: Vec<Point3> = core::iter::once(a)
        .chain(x.into_iter().map(Point3::from_array))
        .chain([b])
        .collect();
    with_points(base, &points)
}

/// Whether `top` is more than `tol` from a ruling's end where it is measured ([`followed`]):
/// between the places the fit read, and at the knots.
fn strays(
    free: &Free<'_>,
    base: &NurbsCurve<3>,
    top: &NurbsCurve<3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, StripError> {
    let d = base.domain();
    let inside = joints_and_spans(base).1.into_iter().flat_map(|[a, z]| {
        (0..CLOSE_PER_SPAN).map(move |q| a + (z - a) * q as f64 / CLOSE_PER_SPAN as f64)
    });
    let at = free
        .watch
        .iter()
        .copied()
        .chain(inside.map(|t| (t - d.min()) / (d.max() - d.min())));
    for f in at {
        pay(1, budget, stop)?;
        let end = free.end_at(base, f, budget, stop)?;
        let on = point(top, f).ok_or(StripError::Refused(StripRefusal::NoTangent(free.edge.id)))?;
        // a distance that is not a number strays
        if on.distance(end).partial_cmp(&tol) != Some(core::cmp::Ordering::Less) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A surface's fault as the strip's: what ran out or was stopped as such.
fn sheet_fault(e: NurbsSurfaceError) -> StripError {
    match e {
        NurbsSurfaceError::Exhausted(e) => BodyqError::from(e).into(),
        NurbsSurfaceError::Stopped(e) => BodyqError::from(e).into(),
        e => RuledError::Surface(e).into(),
    }
}

/// A Bezier piece's homogeneous control points.
type Piece4 = Vec<[f64; 4]>;

fn pieces(c: &NurbsCurve<3>) -> Result<Vec<Piece4>, StripError> {
    Ok(bezier_spans(c)
        .ok_or(StripError::Check(
            scx_surface::ruled_strip::StripError::NotEvaluated,
        ))?
        .into_iter()
        .map(|s| {
            s.into_iter()
                .map(|([x, y, z], w)| [x, y, z, w])
                .collect::<Piece4>()
        })
        .collect())
}

fn place(h: &[f64; 4]) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// The legs of a piece's control polygon, those of no length left out.
fn legs(c: &[[f64; 4]]) -> Vec<Vec3> {
    c.iter()
        .zip(c.iter().skip(1))
        .map(|(a, b)| place(b) - place(a))
        .filter(|l| l.length() > 0.0)
        .collect()
}

/// Whether the strip between `base` and `top`, on one parameter and one set of weights, folds
/// over itself: its far edge stands still or runs back against its edge somewhere, where the
/// rulings between them have crossed (module docs). `still`: a far edge no longer than this
/// stands still.
pub(super) fn folds(
    base: &NurbsCurve<3>,
    top: &NurbsCurve<3>,
    still: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, StripError> {
    let mut left: Vec<(Piece4, Piece4, u32)> = pieces(base)?
        .into_iter()
        .zip(pieces(top)?)
        .map(|(b, t)| (b, t, 0))
        .collect();
    while let Some((b, t, depth)) = left.pop() {
        pay(1, budget, stop)?;
        let (along, far) = (legs(&b), legs(&t));
        let runs = |way: f64| {
            along
                .iter()
                .all(|a| far.iter().all(|f| a.dot(*f) * way > 0.0))
        };
        let long = |legs: &[Vec3]| legs.iter().map(|l| l.length()).sum::<f64>();
        if long(&along) <= still {
            // shorter than anything: what it does is seen on the pieces beside it
            continue;
        }
        if long(&far) <= still * 1e-3 || runs(-1.0) {
            return Ok(true);
        }
        if runs(1.0) {
            continue;
        }
        if depth >= FOLD_DEPTH {
            let chord = |c: &Piece4| c.first().zip(c.last()).map(|(a, z)| place(z) - place(a));
            if let (Some(a), Some(f)) = (chord(&b), chord(&t))
                && a.dot(f) <= 0.0
            {
                return Ok(true);
            }
            continue;
        }
        let ((b0, b1), (t0, t1)) = (split(&b, 0.5)?, split(&t, 0.5)?);
        left.push((b1, t1, depth + 1));
        left.push((b0, t0, depth + 1));
    }
    Ok(false)
}

/// A range of a curve and a box round it.
#[derive(Clone, Copy)]
struct Stretch {
    over: Extent1d,
    room: Extent3d,
}

/// The ranges of `c`, a curve in the plane square to `normal`, each turning by less than
/// [`STRETCH_TURN`], in order.
fn stretches(
    c: &NurbsCurve<3>,
    normal: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Stretch>, StripError> {
    let spans = joints_and_spans(c).1;
    let mut left: Vec<(Piece4, [f64; 2], u32)> = pieces(c)?
        .into_iter()
        .zip(spans)
        .map(|(p, s)| (p, s, 0))
        .rev()
        .collect();
    let mut out: Vec<Stretch> = Vec::new();
    // the stretch being gathered, with its first leg and how far its legs turn from it
    let mut now: Option<(Vec3, [f64; 2], Stretch)> = None;
    while let Some((piece, [a, z], depth)) = left.pop() {
        pay(1, budget, stop)?;
        let legs = legs(&piece);
        let turned = |from: Vec3, had: [f64; 2]| {
            legs.iter().fold(had, |[lo, hi], l| {
                let by = fmath::atan2(from.cross(*l).dot(normal), from.dot(*l));
                [lo.min(by), hi.max(by)]
            })
        };
        let Some(&first) = legs.first() else { continue };
        let own = turned(first, [0.0; 2]);
        if own[1] - own[0] >= STRETCH_TURN && depth < STRETCH_DEPTH {
            let (p, q) = split(&piece, 0.5)?;
            let mid = 0.5 * (a + z);
            left.push((q, [mid, z], depth + 1));
            left.push((p, [a, mid], depth + 1));
            continue;
        }
        let (Some(over), Some(room)) =
            (Extent1d::new(a, z), Extent3d::hull(piece.iter().map(place)))
        else {
            return Err(StripError::Check(
                scx_surface::ruled_strip::StripError::NotANumber,
            ));
        };
        now = Some(match now {
            Some((from, had, was)) => {
                let with = turned(from, had);
                if with[1] - with[0] < STRETCH_TURN {
                    let both = Stretch {
                        over: was.over.union(over),
                        room: was.room.union(room),
                    };
                    (from, with, both)
                } else {
                    out.push(was);
                    (first, own, Stretch { over, room })
                }
            }
            None => (first, own, Stretch { over, room }),
        });
    }
    out.extend(now.map(|(_, _, s)| s));
    Ok(out)
}

/// A place where the strip lies on or passes through itself; `None` where none is found (module
/// docs). `closed`: its edge ends where it starts. Meetings nearer than `reach` count.
pub(super) fn crossing(
    s: &Strip,
    closed: bool,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, StripError> {
    let Some((_, along, ruling)) = s.plane else {
        let mut rows = Vec::with_capacity(2 * s.base.points().len());
        for (p, q) in s.base.points().iter().zip(s.top.points()) {
            rows.extend([*p, *q]);
        }
        let count = s.base.points().len();
        let weights = s
            .base
            .weights()
            .map(|w| Net::new(count, 2, w.iter().flat_map(|w| [*w, *w]).collect()))
            .transpose()
            .map_err(sheet_fault)?;
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?;
        let sheet = NurbsSurface::new(
            s.base.knot_vector().clone(),
            across,
            Net::new(count, 2, rows).map_err(sheet_fault)?,
            weights,
        )
        .map_err(sheet_fault)?;
        let found = sheet
            .crosses_itself(zone, budget, stop)
            .map_err(sheet_fault)?;
        return Ok(found.map(|c| {
            sheet
                .point(c.at[0], [Approach::Above; 2])
                .map_or(s.start.at, Point3::from_array)
        }));
    };
    // nearer than the resolution, not at it: what is exactly as wide stays
    let reach = zone * (1.0 - 1e-6);
    let normal = along.cross(ruling);
    let curve = |c: &NurbsCurve<3>| Curve::Nurbs(Arc::new(c.clone()));
    let (base, top) = (curve(&s.base), curve(&s.top));
    let (on_base, on_top) = (
        stretches(&s.base, normal, budget, stop)?,
        stretches(&s.top, normal, budget, stop)?,
    );
    let side = |a: Point3, b: Point3| -> Result<(Curve, Stretch), StripError> {
        let line = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?,
            vec![a.to_array(), b.to_array()],
            None,
        )?;
        let room = Extent3d::hull([a, b]).ok_or(StripError::Check(
            scx_surface::ruled_strip::StripError::NotANumber,
        ))?;
        let over = line.domain();
        Ok((curve(&line), Stretch { over, room }))
    };
    let corners = [s.start.at, s.start.top, s.end.at, s.end.top];
    let sides = [side(s.start.at, s.start.top)?, side(s.end.at, s.end.top)?];
    let mut ask = |a: (&Curve, Stretch), b: (&Curve, Stretch), joined: bool| {
        pay(1, budget, stop)?;
        if a.1.room.min_distance(&b.1.room) > reach {
            return Ok(None);
        }
        let met =
            a.0.meetings(a.1.over, b.0, b.1.over, reach, budget, stop)
                .map_err(MakeError::from)?;
        Ok::<_, StripError>(met.meets.iter().find_map(|m| {
            let (at, run) = match m {
                Meeting::Point { t, .. } => (a.0.point(t[0]), false),
                Meeting::Overlap { over, .. } => (a.0.point(over[0].mid()), true),
            };
            let corner = joined && !run && corners.iter().any(|c| c.distance(at) <= 4.0 * zone);
            (!corner).then_some(at)
        }))
    };
    for &t in &on_top {
        for &b in &on_base {
            if let Some(p) = ask((&top, t), (&base, b), false)? {
                return Ok(Some(p));
            }
        }
    }
    // stretches that follow each other turn less than a half turn together and cannot meet again
    let last = on_top.len().saturating_sub(1);
    for (i, &t) in on_top.iter().enumerate() {
        for (j, &u) in on_top.iter().enumerate().skip(i + 2) {
            let joined = closed && i == 0 && j == last;
            if let Some(p) = ask((&top, t), (&top, u), joined)? {
                return Ok(Some(p));
            }
        }
    }
    for (line, over) in &sides {
        for (c, on) in [(&base, &on_base), (&top, &on_top)] {
            for &t in on {
                if let Some(p) = ask((line, *over), (c, t), true)? {
                    return Ok(Some(p));
                }
            }
        }
    }
    if !closed {
        let [(a, over_a), (b, over_b)] = &sides;
        return ask((a, *over_a), (b, *over_b), false);
    }
    Ok(None)
}
