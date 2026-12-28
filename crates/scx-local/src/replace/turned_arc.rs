// Written for solidcorex. Apache-2.0.
//! The new run of an edge whose ends the move carries far round (row `PF10146`).
//!
//! A thread's groove ends on a flat top. The flat cuts the groove's floor and the bore along arcs of
//! circles and its two flanks along short curves between them. A top moved up by half the pitch
//! goes round the groove by half a turn, and the ends of all four with it, and of the helices
//! that come up to it: each edge still runs on from its first corner to its second, but the way
//! from the one to the other points elsewhere. Read by the chord, or by each end's move as less
//! than half a turn, its ends have passed each other.
//!
//! - **An edge of a cylinder** goes round the axis by what its pcurve does. A corner on a flank
//!   goes round by what the flank's own parameter tells: a screw's sweep is the generator turned by
//!   the angle of `u`, which counts whole turns, and a flank moved along its normal is a sweep of the
//!   moved generator by the same screw. The new run round is the old one and the second end's
//!   way less the first's ([`Work::run_round`]), and the edge runs on where that goes the way it did.
//! - **Any other edge** of a flank runs along the cross product of their normals, the same
//!   way about on the new faces as on the old: where that points on from the first new end to the
//!   second, at both, the edge still runs that way ([`Work::still_runs`]). Asked only where a flank of
//!   the two, the same one, tells the turn of both corners.
//!
//! A seam cuts a rim in two arcs, and its end stays while the groove's corners may go past it
//! more than once, round the whole rim. Which turn the seam's end is counted on is free: it moves
//! as much run from the one arc to the other ([`Work::beside_seams`]).
//!
//! A flank's straight generator, run on far enough, passes through the axis, and its sweep beyond
//! is the flank of another thread, half a turn on. The moved groove's top and floor may meet that
//! sheet nearer the old corner than its own. A place there is told by the same parameter: it went
//! round by half a turn and more against the generator that carries it, and is no corner
//! ([`Work::past_axis`]). So only beside a flank whose own generator, over all its range, is on one
//! side of the axis: the sheet past it is then the extension's alone. Where the generator itself runs
//! through the axis, as a helicoid's does, the other half is as much the face's surface as this one.
//! A whole section is past the axis where both its ends are and it stays clear of the axis from the
//! one to the other, by one and the same flank: a sheet runs over into its opposite one at the axis alone
//! ([`Work::this_side`], [`clear_of`]).
//!
//! **Which flanks tell it** ([`turned`]). A screw's sweep in general does not: a straight line that
//! passes beside the axis turns by nearly half a turn from its one end to its other and is on one
//! sheet, and the same surface may be charted a turn off, its generator a pitch lower. What is
//! asked, and proved to the tolerance at the very two places compared:
//!
//! - the old generator lies in one plane through the axis, as a thread's flank does, its stored
//!   points and its place there; the corner is on one side of the axis, which is this side;
//! - both screws are about the one axis, and their pitches part by less than the tolerance over
//!   all the turns told;
//! - the new generator is the old one moved by the face's own distance along its normal at the same
//!   `(u, v)`, as an offset flank is made: so the two count their turns from one place. Both are
//!   read at the old corner's turn, and the screw's one rigid motion carries them to the others;
//! - one turn of the sheet stands off the next, along its normal, by more than four times all that
//!   the places, their feet and the nets the two flanks are read from may be off by together: else a
//!   chart a whole turn off, or a foot on the next turn, looks the same;
//! - all of it with the rounding of the coordinates counted in ([`enclosed`]): far out along the axis
//!   that may be more than a pitch, and nothing is told;
//! - the new place's `(u, v)` is on the old generator's side or past the axis, and so is the moved
//!   point there, each by more than the place's own slack.
//!
//! Any other flank, and any place in doubt, tells nothing: it is read as if there were no screw.
//! So is a corner whose flanks do not agree.
//!
//! Any other edge, and a corner on no screw's sweep, is read as it was: by the chord and by each
//! end's move as less than half a turn.

use core::f64::consts::{FRAC_PI_2, TAU};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_ssi::analytic::IntersectionCurve;
use scx_surface::{
    Cylinder, Definition, Generator, Motion, Screw, Surface, Sweep, as_screw_within,
};

use self::enclosed::{Across, exactly, from as from_axis, place, rad, reached, trial};
use super::joints::PER_UNIT;
use super::{SIDES, Work, absent, turn};
use crate::error::LocalError;

/// The screw a surface is the sweep of.
fn screw(s: &Surface) -> Option<&Screw> {
    let Surface::Procedural(p) = s else {
        return None;
    };
    match p.definition() {
        Definition::Sweep(s) => match s.motion() {
            Motion::Screw(screw) => Some(screw),
            _ => None,
        },
        _ => None,
    }
}

/// A thread's flank as its screw tells it.
#[derive(Debug, Clone)]
pub(super) struct Flank {
    /// The sweep, with no radial law and a pitch.
    surface: Surface,
    /// The unit direction square to the axis of the half-plane the generator lies in where the
    /// screw has not turned; `None` where it lies in no plane through the axis.
    half: Option<Vec3>,
    /// Whether the whole generator, over its range, is on one side of the axis, by more than the
    /// tolerance.
    one_side: bool,
    /// How far the net the sweep was read from may stand off it; nought for a sweep given as one.
    gap: f64,
}

/// The points whose hull a generator over its range lies in, in as many blocks as there are to pay
/// for.
enum Hull {
    /// A line's two ends, or a conic's box, enclosed.
    Few(Vec<Vec3<Ivl>>),
    /// A NURBS curve's control points, whose weights are positive, and how far the generator may be
    /// off that curve.
    Controls(Arc<NurbsCurve<3>>, f64),
}

impl Hull {
    /// `None` for a generator of no kind known here.
    fn of(s: &Sweep) -> Option<Self> {
        Some(match s.generator() {
            Generator::Line { origin, direction } => {
                let over = s.range();
                let at = |t: f64| {
                    exactly(origin.to_vec()) + exactly(direction).map(|d| d * Ivl::from(t))
                };
                Self::Few([over.min(), over.max()].map(at).to_vec())
            }
            Generator::Conic { origin, a, b } => {
                let (o, a, b) = (exactly(origin.to_vec()), exactly(a), exactly(b));
                Self::Few(vec![o + a + b, o + a - b, o - a + b, o - a - b])
            }
            Generator::Nurbs(n) => Self::Controls(n, 0.0),
            Generator::Meridian { fit, aim, .. } => Self::Controls(fit, aim),
            _ => return None,
        })
    }
}

impl Flank {
    /// `s` as a thread's flank ([`as_screw_within`]): its generator within `tol` of a plane through
    /// the axis or not, and on one side of it or not. What is read is paid for before it is.
    fn of(
        s: &Surface,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LocalError> {
        let Some((surface, gap)) = as_screw_within(s, budget, stop)? else {
            return Ok(None);
        };
        let Some(own) = screw(&surface).filter(|m| m.pitch() != 0.0) else {
            return Ok(None);
        };
        let axis = (own.origin(), own.axis().as_vec());
        let (half, one_side) = match sweep(&surface).and_then(Hull::of) {
            Some(Hull::Few(p)) => half_plane(p.iter().copied(), axis, [tol; 2], budget, stop)?,
            Some(Hull::Controls(n, off)) => {
                let controls = (n.points().iter()).map(|&p| exactly(Vec3::from_array(p)));
                half_plane(controls, axis, [tol, tol + off], budget, stop)?
            }
            None => return Ok(None),
        };
        let gap = gap.unwrap_or(0.0);
        Ok(Some(Self {
            surface,
            half,
            one_side,
            gap,
        }))
    }
}

/// The unit direction, square to the axis through `o` along `z`, of the half-plane `points` lie in
/// to `most`, the farthest of them ahead; `None` where they are not shown to lie in one plane through
/// the axis. With it whether all of them are shown to be ahead, by more than `least`. Two walks, each
/// paid for and the stop looked at block by block.
fn half_plane(
    points: impl Iterator<Item = Vec3<Ivl>> + Clone,
    (o, z): (Point3, Vec3),
    [most, least]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Option<Vec3>, bool), LocalError> {
    let mut far = Vec3::ZERO;
    for (i, p) in points.clone().enumerate() {
        if i % PER_UNIT == 0 {
            turn(1, budget, stop)?;
        }
        let r = trial(p.map(Ivl::mid).to_point(), (o, z));
        if r.length() > far.length() {
            far = r;
        }
    }
    let Some(e) = far.normalized().map(UnitVec3::as_vec) else {
        return Ok((None, false));
    };
    let (Some(ahead), Some(aside)) = (Across::near(e, z), Across::new(e, z)) else {
        return Ok((None, false));
    };
    let mut one_side = true;
    for (i, p) in points.enumerate() {
        if i % PER_UNIT == 0 {
            turn(1, budget, stop)?;
        }
        let w = reached(o, p);
        if !aside.within(w, most) {
            return Ok((None, false));
        }
        one_side &= ahead.beyond(w, least);
    }
    Ok((Some(e), one_side))
}

/// Whether `curve` over `span` stays farther than `least` from the axis through `o` along `z`: the
/// controls of each of its pieces there are shown to lie beyond one plane along the axis that far
/// off. `false`
/// where that is not shown, and for no NURBS curve. A unit for each piece, with a look at the stop.
fn clear_of(
    curve: &Curve,
    span: Extent1d,
    (o, z): (Point3, Vec3),
    least: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let Curve::Nurbs(n) = curve else {
        return Ok(false);
    };
    let (points, knots, degree) = (n.points(), n.knots(), n.degree());
    let mut found = false;
    for (i, controls) in points.windows(degree + 1).enumerate() {
        turn(controls.len(), budget, stop)?;
        // these are the controls of the piece between the knots `i + degree` and the next
        let (Some(&from), Some(&to)) = (knots.get(i + degree), knots.get(i + degree + 1)) else {
            return Ok(false);
        };
        if !(from < to && from < span.max() && to > span.min()) {
            continue;
        }
        let at = |p: &[f64; 3]| Point3::from_array(*p);
        let middle = (controls.iter())
            .map(|p| trial(at(p), (o, z)))
            .fold(Vec3::ZERO, |a, b| a + b);
        let Some(e) = middle
            .normalized()
            .and_then(|e| Across::near(e.as_vec(), z))
        else {
            return Ok(false);
        };
        if !controls
            .iter()
            .all(|p| e.beyond(from_axis(o, at(p)), least))
        {
            return Ok(false);
        }
        found = true;
    }
    let d = n.domain();
    Ok(found && d.min() <= span.min() && span.max() <= d.max())
}

/// The sweep a surface is by its definition.
fn sweep(s: &Surface) -> Option<&Sweep> {
    let Surface::Procedural(p) = s else {
        return None;
    };
    match p.definition() {
        Definition::Sweep(s) => Some(s),
        _ => None,
    }
}

/// The circle an edge runs on.
fn circle(e: Edge<'_>) -> Option<&Circle> {
    match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => Some(c),
        _ => None,
    }
}

/// Whether two circles, one to `tol`, run the same way about; `None` for two that are not one.
fn same_circle(a: &Circle, b: &Circle, tol: f64) -> Option<bool> {
    let (f, g, r) = (a.frame(), b.frame(), a.radius().mm());
    let (z, w) = (f.z().as_vec(), g.z().as_vec());
    let one = f.origin().distance(g.origin()) <= tol
        && (r - b.radius().mm()).abs() <= tol
        && z.cross(w).length() * r <= tol;
    // which way a circle runs is its frame's turn and its own sense
    one.then(|| (z.dot(w) > 0.0) == (a.sense() == b.sense()))
}

/// How a flank turns between two of its places ([`turned`]).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Turned {
    /// The way round, whole turns counted.
    way: f64,
    /// Whether the second place is past the axis from the first on the generator.
    past_axis: bool,
}

impl Turned {
    /// What the flanks of one corner tell together: `None` where two of them do not agree.
    fn agreed(told: &[Self]) -> Option<Self> {
        let (&first, rest) = told.split_first()?;
        let same =
            |t: &Self| t.past_axis == first.past_axis && (t.way - first.way).abs() <= FRAC_PI_2;
        rest.iter().all(same).then_some(first)
    }
}

/// The flanks that tell of both of two places that they are past the axis (`past`), or that they are
/// not, of what the flanks at each `told`: none where those at one place do not agree
/// ([`Turned::agreed`]), and none where one flank tells the one place and another the other.
fn witnesses([first, last]: [&[(FaceId, Turned)]; 2], past: bool) -> Vec<FaceId> {
    let so = |told: &[(FaceId, Turned)]| {
        let all: Vec<Turned> = told.iter().map(|(_, t)| *t).collect();
        Turned::agreed(&all).is_some_and(|t| t.past_axis == past)
    };
    if !(so(first) && so(last)) {
        return Vec::new();
    }
    (first.iter().map(|(f, _)| *f))
        .filter(|f| last.iter().any(|(g, _)| g == f))
        .collect()
}

/// How the flank `was`, moved by `by` along its normal to `now`, turns about the axis through `o`
/// along `k` between the corner `old` and the place `to`, whose feet on the one and the other are
/// `feet`, each with its distance; `None` wherever that is not proved (module docs, **Which
/// flanks tell it**).
fn turned(
    [was, now]: [&Flank; 2],
    by: f64,
    (o, k): (Point3, Vec3),
    [old, to]: [Point3; 2],
    [(from, off), (at, miss)]: [(Point2, f64); 2],
    tol: f64,
) -> Option<Turned> {
    let (sa, sb) = (screw(&was.surface)?, screw(&now.surface)?);
    let half = was.half?;
    // each about the axis over the way between the places; with it which way about it its turn is
    let far = old.distance(o).max(to.distance(o));
    let about = |s: &Screw| {
        let (w, z) = (s.origin() - o, s.axis().as_vec());
        let axis = exactly(k);
        let long = axis.norm();
        let off = from_axis(o, s.origin()).cross(axis).norm() / long;
        let lean = axis.cross(exactly(z)).norm() / long * Ivl::from(far.max(w.length()));
        (off.hi <= tol && lean.hi <= tol).then(|| z.dot(k).signum())
    };
    let (za, zb) = (about(sa)?, about(sb)?);
    let (first, last) = (sa.turn_at(from.x), sb.turn_at(at.x));
    // of one pitch over all the turns there are to count, to the first place and to the last
    let turns = first.abs().max(last.abs()) / TAU + 1.0;
    if za != zb || (sa.pitch() - sb.pitch()).abs() * turns > tol {
        return None;
    }
    // What the two nets may stand off their sweeps, and what is told of a place at all.
    let gaps = was.gap + now.gap;
    // each foot's distance as it was found, or as its place encloses it where that is more
    let mut feet = off.max(miss);
    for (s, uv, p) in [(&was.surface, from, old), (&now.surface, at, to)] {
        feet = feet.max(reached(p, place(s, uv)?.0).norm().hi);
    }
    let slack = tol + gaps + feet;
    let near = sa.pitch().abs() / 16.0 + tol + gaps;
    // How far out along the half-plane the old generator's point at `v` is, and the new one's: the
    // same place moved by `by`, or the two are not charted alike. Both are read at the old corner's
    // own turn: the one rigid motion carries them to every other. All of it is enclosed, so where
    // the places' own rounding is as large as what is asked nothing is told.
    let z = sa.axis().as_vec();
    let (sin, cos) = fmath::sin_cos(first);
    let e = half * cos + z.cross(half) * sin;
    let (ahead, aside) = (Across::near(e, z)?, Across::new(e, z)?);
    let out = |v: f64| {
        let uv = Point2::new(from.x, v);
        let ((p, n), (q, _)) = (place(&was.surface, uv)?, place(&now.surface, uv)?);
        // the way the face's own normal goes, by which its move is counted
        let way = was.surface.normal(uv, SIDES)?.as_vec().dot(n.map(Ivl::mid));
        // The next turn stands off along the normal by this much, and a chart a turn off by no less:
        // a place, its foot or a chart is known for this turn's own only well within it.
        let next = Ivl::from(sa.pitch()) * n.dot(exactly(z));
        let own = 4.0 * (slack + p.map(|x| Ivl::from(rad(x))).norm().hi) < next.mig();
        let shift = Ivl::from(if way < 0.0 { -by } else { by });
        let off = p + n.map(|n| n * shift) - q;
        let (p, q) = (reached(sa.origin(), p), reached(sa.origin(), q));
        (own && off.norm().hi <= tol && aside.within(p, tol))
            .then(|| [ahead.along(p), ahead.along(q)])
    };
    let ([was_out, _], [there, moved]) = (out(from.y)?, out(at.y)?);
    let side = if was_out.lo > near {
        1.0
    } else if was_out.hi < -near {
        -1.0
    } else {
        return None;
    };
    let past_axis = match [there, moved].map(|x| x * Ivl::from(side)) {
        [a, b] if a.lo > near && b.lo > near => false,
        // The old generator is on this side over all its range, so a place past the axis is on the
        // extension; on a generator that runs through the axis it may be the face's own.
        [a, b] if was.one_side && a.hi < -near && b.hi < -near => true,
        _ => return None,
    };
    let by = last * zb - first * za;
    // The places from the axis, each turned by a right angle about it: the angle is the same.
    let square = |p: Point3| exactly(k).cross(from_axis(o, p));
    let (a, b) = (square(old), square(to));
    let (sin, cos) = (a.cross(b).dot(exactly(k)), a.dot(b));
    // known by its place to the tolerance
    let round = a.norm().hi.max(b.norm().hi);
    if (rad(sin) + rad(cos)) * round > 0.5 * tol * (a.norm() * b.norm()).lo {
        return None;
    }
    // but for whole turns
    let seen = fmath::atan2(sin.mid(), cos.mid());
    // the generator's own point went round by the rest: a small part of a turn, or half a turn
    // or so where the place is one the generator has past the axis
    let way = seen + ((by - seen) / TAU).round() * TAU;
    let across = (way - by).abs() >= FRAC_PI_2;
    (across == past_axis).then_some(Turned { way, past_axis })
}

/// The two arcs of one rim that meet at `v`, the end of a cylinder's own seam, in the order
/// the rim's other face goes along them ([`Work::beside_seams`]).
fn rim_at(
    body: &Brep,
    v: VertexId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[EdgeId; 2]>, LocalError> {
    let mut seam = None;
    let mut rest = Vec::new();
    for e in (body.vertex(v).ok_or_else(|| absent(v.into()))?).edges() {
        turn(1, budget, stop)?;
        let mut on = e.fins();
        let (Some(f), Some(g), None) = (on.next(), on.next(), on.next()) else {
            return Ok(None);
        };
        if f.face == g.face {
            if seam.replace(f.face).is_some() {
                return Ok(None);
            }
        } else {
            rest.push((e, [f, g]));
        }
    }
    let Some(wall) = seam else {
        return Ok(None);
    };
    if !matches!(
        body.face(wall).map(scx_brep::Face::surface),
        Some(Surface::Cylinder(_))
    ) {
        return Ok(None);
    }
    // the edges of the wall here, each with its fin on the other face
    let on_wall: Vec<_> = (rest.iter())
        .filter_map(|(e, fins)| match fins {
            [f, g] if f.face == wall => Some((*e, *g)),
            [f, g] if g.face == wall => Some((*e, *f)),
            _ => None,
        })
        .collect();
    let &[(a, on_a), (b, on_b)] = on_wall.as_slice() else {
        return Ok(None);
    };
    let of_top = (rest.iter()).filter(|(_, fins)| fins.iter().any(|x| x.face == on_a.face));
    if on_a.face != on_b.face || of_top.count() != 2 {
        return Ok(None);
    }
    let (Some(ca), Some(cb)) = (circle(a), circle(b)) else {
        return Ok(None);
    };
    // both the same way about the one circle as the other face goes along them
    let way = same_circle(ca, cb, tol);
    if way != Some(on_a.sense == on_b.sense) {
        return Ok(None);
    }
    let starts = |e: Edge<'_>, sense: Sense| {
        let [from, to] = e.ends();
        (if sense == Sense::Forward { from } else { to }) == v
    };
    Ok(match (starts(a, on_a.sense), starts(b, on_b.sense)) {
        (false, true) => Some([a.id(), b.id()]),
        (true, false) => Some([b.id(), a.id()]),
        _ => None,
    })
}

impl Work<'_, '_> {
    /// The runs of the two arcs of a rim either side of a seam's end, for each such pair among
    /// `told`, the arcs whose runs are known in whole turns, each with its period: the end counted
    /// on the turn where neither arc is passed, else on the one where the least is. What the two run
    /// together is the rim's, and stays. Only the ends of `told` are looked at.
    ///
    /// The two are parts of that rim, one after the other: both between the seam's own cylinder and
    /// one other face, which has no other edge at the seam's end; that face's outline comes up
    /// to it by the one and goes on by the other, the same way about one circle; and their new
    /// curves, `circles`, are one circle again. An arc beside two such ends is left as it is.
    ///
    /// # Errors
    ///
    /// Where the budget runs out or the stop is set.
    pub(super) fn beside_seams(
        &mut self,
        told: &BTreeMap<EdgeId, (f64, f64)>,
        circles: &BTreeMap<EdgeId, (f64, Circle)>,
    ) -> Result<Vec<(EdgeId, f64)>, LocalError> {
        let body = self.body;
        let mut seen: BTreeSet<VertexId> = BTreeSet::new();
        let mut pairs: Vec<[EdgeId; 2]> = Vec::new();
        for &e in told.keys() {
            turn(1, self.budget, self.stop)?;
            for v in body.edge(e).ok_or_else(|| absent(e.into()))?.ends() {
                if seen.insert(v)
                    && let Some(pair) = rim_at(body, v, self.tol, self.budget, self.stop)?
                    && pair.iter().all(|e| told.contains_key(e))
                {
                    pairs.push(pair);
                }
            }
        }
        let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
        for e in pairs.iter().flatten() {
            *uses.entry(*e).or_default() += 1;
        }
        let mut out = Vec::new();
        for [a, b] in pairs {
            let (Some(&(ra, per)), Some(&(rb, other))) = (told.get(&a), told.get(&b)) else {
                continue;
            };
            let one_circle = match (circles.get(&a), circles.get(&b)) {
                (Some((_, a)), Some((_, b))) => same_circle(a, b, self.tol).is_some(),
                _ => false,
            };
            let alone = [a, b].iter().all(|e| uses.get(e) == Some(&1));
            if !(alone && one_circle && per.total_cmp(&other).is_eq()) {
                continue;
            }
            let (mut one, total) = (ra.rem_euclid(per), ra + rb);
            // the seam's end is in the groove's mouth: past the nearer of its two sides
            if total < one && per - one < one - total {
                one -= per;
            }
            out.extend([(a, one), (b, total - one)]);
        }
        Ok(out)
    }

    /// The face `f`, before the move or after (`moved`), as a thread's flank, its own sweep or the one
    /// a net is read as. Each surface is read once and paid for by what is stored of it, whether it
    /// is one or not, and found again by where it is kept.
    ///
    /// # Errors
    ///
    /// Where the budget runs out or the stop is set.
    fn flank(&mut self, f: FaceId, moved: bool) -> Result<Option<Arc<Flank>>, LocalError> {
        turn(1, self.budget, self.stop)?;
        let s = if moved {
            self.surface(f)
        } else {
            self.body.face(f).map(scx_brep::Face::surface)
        };
        let (at, s) = match s {
            Some(s @ Surface::Procedural(p)) => (Arc::as_ptr(p).addr(), s.clone()),
            Some(s @ Surface::Nurbs(n)) => (Arc::as_ptr(n).addr(), s.clone()),
            _ => return Ok(None),
        };
        if let Some((_, read)) = self.moves.flanks.get(&at) {
            return Ok(read.clone());
        }
        let read = Flank::of(&s, self.tol, self.budget, self.stop)?.map(Arc::new);
        // the surface is kept with it, so no other one comes to be there
        self.moves.flanks.insert(at, (s, read.clone()));
        Ok(read)
    }

    /// The cylinder the edge `e` lies on, one of its faces', before and after, where they have one
    /// axis to the tolerance, and how far the edge goes round it in radians, right-handed about the
    /// axis: what its pcurve there does, whole turns and all.
    fn on_cylinder(&self, e: EdgeId) -> Result<Option<(Cylinder, f64)>, LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        for u in edge.uses().take(2) {
            let face = u.face();
            let (Surface::Cylinder(old), Some(Surface::Cylinder(new))) =
                (face.surface(), self.surface(face.id()))
            else {
                continue;
            };
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                continue;
            };
            let (a, b) = (old.frame(), new.frame());
            let (k, w) = (a.z().as_vec(), b.origin() - a.origin());
            let off = (w - k * w.dot(k)).length();
            // over as far as the body reaches from the axis's point
            let far = w.length() + edge.start().point().distance(a.origin());
            let lean = k.cross(b.z().as_vec()).length() * far;
            if off <= self.tol && lean <= self.tol && k.dot(b.z().as_vec()) > 0.0 {
                let angle = |t| old.to_step(curve.point(t)).x;
                let round = angle(interval.max()) - angle(interval.min());
                return Ok(Some((*old, round)));
            }
        }
        Ok(None)
    }

    /// How the flank `f` turns about the axis through `o` along `k` between its place `old` and the
    /// place `to` on its new surface; `None` where it does not tell ([`turned`]), and where how
    /// far the faces move is not known.
    fn turned_on(
        &mut self,
        f: FaceId,
        axis: (Point3, Vec3),
        [old, to]: [Point3; 2],
    ) -> Result<Option<Turned>, LocalError> {
        if self.moves.along.is_empty() {
            return Ok(None);
        }
        let by = self.moves.along.get(&f).copied().unwrap_or(0.0);
        let (Some(was), Some(now)) = (self.flank(f, false)?, self.flank(f, true)?) else {
            return Ok(None);
        };
        if was.half.is_none() {
            return Ok(None);
        }
        let feet = [self.foot(&was.surface, old)?, self.foot(&now.surface, to)?];
        Ok(turned([&was, &now], by, axis, [old, to], feet, self.tol))
    }

    /// What each of the flanks among `faces`, about its own axis, tells of the way between the place
    /// `old` of a corner of theirs and the place `p` on the new ones ([`turned`]).
    fn flanks_tell(
        &mut self,
        faces: &[FaceId],
        old: Point3,
        p: Point3,
    ) -> Result<Vec<(FaceId, Turned)>, LocalError> {
        let mut told = Vec::new();
        for &f in faces {
            let Some(now) = self.flank(f, true)? else {
                continue;
            };
            let Some(axis) = screw(&now.surface).map(|s| (s.origin(), s.axis().as_vec())) else {
                continue;
            };
            told.extend(self.turned_on(f, axis, [old, p])?.map(|t| (f, t)));
        }
        Ok(told)
    }

    /// Whether the place `p`, met for a corner of the faces `faces` that was at `old`, is on a
    /// flank past its screw's axis: the straight generator of a flank that is on one side of the axis,
    /// run on far enough, passes through it, and its sweep beyond is another thread's, half a turn on.
    /// No groove reaches there.
    ///
    /// # Errors
    ///
    /// Where the budget runs out or the stop is set.
    pub(super) fn past_axis(
        &mut self,
        faces: &[FaceId],
        old: Point3,
        p: Point3,
    ) -> Result<bool, LocalError> {
        let told = self.flanks_tell(faces, old, p)?;
        Ok(!witnesses([&told, &told], true).is_empty())
    }

    /// Of the sections `ps` of the faces `fins`, for an edge that ended at `old`, those not shown to be
    /// past the axis of one and the same flank among them over their whole span; `None` where that is all or none.
    ///
    /// # Errors
    ///
    /// Where the budget runs out or the stop is set.
    pub(super) fn this_side(
        &mut self,
        ps: &[IntersectionCurve],
        fins: &[FaceId],
        old: Point3,
    ) -> Result<Option<Vec<IntersectionCurve>>, LocalError> {
        if ps.len() < 2 {
            return Ok(None);
        }
        let mut kept = Vec::with_capacity(ps.len());
        for p in ps {
            turn(1, self.budget, self.stop)?;
            let [a, b] = [p.span.min(), p.span.max()].map(|t| p.curve.point(t));
            let first = self.flanks_tell(fins, old, a)?;
            let last = if first.is_empty() {
                Vec::new()
            } else {
                self.flanks_tell(fins, old, b)?
            };
            // how far the curve may be off the sheet
            let off = p.on_surfaces.unwrap_or(p.near).max(p.near).mm();
            let mut past = false;
            for f in witnesses([&first, &last], true) {
                let Some(now) = self.flank(f, true)? else {
                    continue;
                };
                let Some(s) = screw(&now.surface) else {
                    continue;
                };
                let axis = (s.origin(), s.axis().as_vec());
                let least = self.tol + now.gap + off;
                past = past || clear_of(&p.curve, p.span, axis, least, self.budget, self.stop)?;
            }
            if !past {
                kept.push(p.clone());
            }
        }
        Ok((!kept.is_empty() && kept.len() < ps.len()).then_some(kept))
    }

    /// The way round the axis of `about` the corner `v` goes to its new place `to`, in radians,
    /// right-handed about it, whole turns counted: known on a screw's sweep about that axis
    /// (module docs), and at the end of the cylinder's own seam, which stays where it is.
    /// With it whether a screw told it.
    fn end_turned(
        &mut self,
        v: VertexId,
        about: &Cylinder,
        to: Point3,
    ) -> Result<Option<(f64, bool)>, LocalError> {
        let vx = self.body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        let (o, k) = (about.frame().origin(), about.frame().z().as_vec());
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        let mut on_seam = false;
        for e in vx.edges() {
            turn(1, self.budget, self.stop)?;
            let around = self.around(e.id())?;
            on_seam |= matches!(around.as_slice(), &[f, g] if f == g
                && matches!(self.body.face(f).map(scx_brep::Face::surface), Some(Surface::Cylinder(c)) if c == about));
            faces.extend(around);
        }
        let mut told = Vec::new();
        for f in faces {
            told.extend(self.turned_on(f, (o, k), [old, to])?);
        }
        if !told.is_empty() {
            let t = Turned::agreed(&told).filter(|t| !t.past_axis);
            return Ok(t.map(|t| (t.way, true)));
        }
        let across = |p: Point3| {
            let w = p - o;
            w - k * w.dot(k)
        };
        let (a, b) = (across(old), across(to));
        let seen = fmath::atan2(a.cross(b).dot(k), a.dot(b));
        Ok((on_seam && seen.abs() < FRAC_PI_2).then_some((seen, false)))
    }

    /// How far the edge `e` of a cylinder goes round it, in radians, and how far it does with its
    /// ends moved to `ends`: the other way about where they have passed each other. `None` for an
    /// edge of no cylinder that keeps its axis, or where the way of an end is not known.
    ///
    /// # Errors
    ///
    /// Where the budget runs out or the stop is set.
    pub(super) fn run_round(
        &mut self,
        e: EdgeId,
        ends: [Point3; 2],
    ) -> Result<Option<[f64; 2]>, LocalError> {
        let Some((about, old)) = self.on_cylinder(e)? else {
            return Ok(None);
        };
        let [v0, v1] = self.body.edge(e).ok_or_else(|| absent(e.into()))?.ends();
        let (Some((a, s)), Some((b, t))) = (
            self.end_turned(v0, &about, ends[0])?,
            self.end_turned(v1, &about, ends[1])?,
        ) else {
            return Ok(None);
        };
        // on a body with no screw there every edge is read as before
        Ok((s || t).then_some([old, old + b - a]))
    }

    /// Whether the edge `e` between the faces `pair`, moved to the ends `ends`, still runs on from
    /// the first to the second (module docs). `false` where that is not told.
    ///
    /// # Errors
    ///
    /// Where the budget runs out or the stop is set.
    pub(super) fn still_runs(
        &mut self,
        e: EdgeId,
        pair: [FaceId; 2],
        ends: [Point3; 2],
    ) -> Result<bool, LocalError> {
        if let Some([was, now]) = self.run_round(e, ends)? {
            // a run round shorter than the tolerance is no way to go
            let least = self.tol / ends[0].distance(ends[1]).max(self.tol);
            if was.abs() > least {
                return Ok(now * was.signum() > least);
            }
        }
        // The way along a flank says nothing of an edge whose corners are not known, by that one flank,
        // to be the old ones gone round: such an edge is read as any other.
        let mut told = [Vec::new(), Vec::new()];
        let corners = self.body.edge(e).ok_or_else(|| absent(e.into()))?.ends();
        for ((v, to), told) in corners.into_iter().zip(ends).zip(&mut told) {
            let old = (self.body.vertex(v).ok_or_else(|| absent(v.into()))?).point();
            *told = self.flanks_tell(&pair, old, to)?;
            if told.is_empty() {
                return Ok(false);
            }
        }
        let [first, last] = &told;
        if witnesses([first, last], false).is_empty() {
            return Ok(false);
        }
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        let (at, way) = (
            curve.point(interval.min()),
            curve.jet::<1>(interval.min(), Approach::Above).d[0],
        );
        let olds = pair.map(|f| self.body.face(f).map(|f| f.surface().clone()));
        let [Some(oa), Some(ob)] = olds else {
            return Ok(false);
        };
        let Some(was) = self.meets_along(&oa, &ob, at)? else {
            return Ok(false);
        };
        let sense = was.dot(way);
        let (na, nb) = (
            self.surface_of(pair[0])?.clone(),
            self.surface_of(pair[1])?.clone(),
        );
        let on = ends[1] - ends[0];
        for p in ends {
            let Some(now) = self.meets_along(&na, &nb, p)? else {
                return Ok(false);
            };
            // a NaN tells nothing
            let ahead = now.dot(on) * sense > 0.0;
            if !ahead {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// The direction two surfaces meet along at `p`: the cross product of their normals there.
    fn meets_along(
        &mut self,
        a: &Surface,
        b: &Surface,
        p: Point3,
    ) -> Result<Option<Vec3>, LocalError> {
        let (ua, _) = self.foot(a, p)?;
        let (ub, _) = self.foot(b, p)?;
        Ok(a.normal(ua, SIDES)
            .zip(b.normal(ub, SIDES))
            .map(|(m, n): (UnitVec3, UnitVec3)| m.as_vec().cross(n.as_vec())))
    }
}

mod enclosed;
#[cfg(test)]
mod tests;
