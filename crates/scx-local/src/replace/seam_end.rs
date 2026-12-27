// Written for solidcorex. Apache-2.0.
//! A seam's end the move passes on its rim goes on to the edge the seam now ends at (row
//! `PF9303`, the pin's `periodic_boundary_end` and `reconstruct_periodic_boundaries`, #19714,
//! #22792, #38484).
//!
//! A cup with a notch in its rim, near the wall's seam. The wall is bounded there by the
//! rim's arc up to the notch, the notch's side and its floor. The seam ends on the rim, where
//! it cuts the rim's circle in two arcs. A wall moved in with the notch grown brings the
//! notch's corner past the seam: the short arc between them is gone, and the seam, coming up
//! the wall, meets the notch's floor. The other way round, a seam that ends on the floor ends
//! on the rim once the notch has shrunk past it.
//!
//! So too where the seam ended at a corner, the notch's side standing on it: the moved corner
//! leaves the seam, which ends on the notch's floor or on the rim.
//!
//! And where a corner the seam did not end at passes it, between its ends: the outline now
//! crosses the seam before the old end, which stays behind as a plain place on its edge.
//!
//! A thread's groove in a bore (row `PF9743`) that starts on the bore's seam has all of them: with
//! a turn or more the wall has one seam below the groove and one above, on one line, and that
//! line crosses the groove's edges once a turn. Each seam ends at the first edge it crosses,
//! coming from the end that stays: up to there it lies in the face, so it is a cut of it whatever
//! the line meets beyond ([`first_exit`]).
//!
//! A seam is a cut of the face's chart and bounds nothing, so its end is wherever it first
//! meets the face's outline. The rim's two arcs become one, from the corner that passed, and
//! the edge the seam meets is cut there. The seam's curve is not turned: it is the moved
//! surface's own.
//!
//! Decided before anything is built, from the moved curves and corners: which arcs have lost
//! their whole length to a corner that passed ([`Work::signed_runs`]), and where the seam's
//! curve, going the way the old seam ran from its other end, first meets the outline. Two
//! answers count:
//!
//! - a crossing inside an edge that comes before every other meeting and stands clear of them,
//!   of the edge's own ends and of the end that stays. Every boundary of the face is asked, the
//!   run round the end that stays and the face's other loops too, and what is not known to be
//!   clear leaves this answer out;
//! - else the one place it meets the rest of its outline at all. A notch's side that lies along
//!   the seam is one such place, from its floor's corner up.
//!
//! A touch is neither: one meeting stands there for two crossings as far apart as the tolerance
//! lets a flat bend reach, so where the seam leaves the face is not known. With no answer
//! nothing is changed and the arc is refused as before
//! ([`ReplaceRefusal::SeamPassed`](super::ReplaceRefusal)). So is every seam but a ruling (a
//! straight one): on a circle both ways round lead to the old end.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Absent, Brep, Draft, EdgeId, EdgeShape, EdgeUse, FaceId, SplitError, VertexId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Contact, CurveSurfaceHit};

use super::{GapCause, NewCurve, SignedRuns, Work, absent, flip};
use crate::error::{LocalDefect, LocalError};

/// Where a seam ends now.
#[derive(Clone, Copy)]
enum Onto {
    /// At a corner of the outline.
    Corner(VertexId),
    /// Inside an edge of the outline, at its curve's parameter.
    Edge(EdgeId, f64),
}

/// A meeting of a seam's line with its face's outline.
#[derive(Clone, Copy)]
struct Meet {
    /// How far along the line from the end that stays, in mm.
    d: f64,
    /// How far along the line the meeting may stand from `d`, in mm: the tolerance over the sine
    /// of the angle the two meet at.
    reach: f64,
    /// Where the seam can end there, if it can.
    onto: Option<Onto>,
}

impl Meet {
    /// Whether this one comes before `o`, wherever the two stand in their reaches.
    fn clear_of(&self, o: &Self) -> bool {
        self.d + self.reach < o.d - o.reach
    }
}

/// The line of a seam, ahead of the end that stays.
struct Ahead {
    line: Curve,
    /// Where the end that stays is.
    start: Point3,
    /// The way the seam runs from there, of length 1.
    along: Vec3,
}

impl Ahead {
    /// How far along `p` is, in mm.
    fn of(&self, p: Point3) -> f64 {
        (p - self.start).dot(self.along)
    }

    /// The line's point `d` mm along.
    fn at(&self, d: f64) -> Point3 {
        self.start + self.along * d
    }

    /// The meeting with a corner at `p`, where it stands on the line past its start.
    fn corner(&self, p: Point3, onto: Option<Onto>, tol: f64) -> Option<Meet> {
        let d = self.of(p);
        (p.distance(self.at(d)) <= tol && d > tol).then_some(Meet {
            d,
            reach: 2.0 * tol,
            onto,
        })
    }
}

/// An edge a seam's line is asked to meet, as it is after the move.
struct Asked<'a> {
    edge: EdgeId,
    run: (&'a Curve, &'a Extent1d),
    /// Its corners' places.
    ends: [Point3; 2],
    /// Whether a seam may end inside it: it moved.
    cut: bool,
}

/// What [`Work::meets_edge`] finds.
struct Found {
    at: Vec<Meet>,
    /// Whether the line only touches the edge somewhere.
    touch: bool,
    /// Whether these are all the meetings there can be.
    sure: bool,
}

/// The curve and run of `edge` after the move, its own where it has no new one.
fn run_of(
    edge: scx_brep::Edge<'_>,
    edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
) -> Option<(Curve, Extent1d)> {
    match (edges.get(&edge.id()), edge.shape()) {
        (Some(new), _) => Some(new.clone()),
        (None, EdgeShape::Curve { curve, interval }) => Some((curve.clone(), *interval)),
        (None, EdgeShape::Collapsed) => None,
    }
}

/// Whether the first of `met` is a place inside an edge that a seam can be ended at whatever its
/// line meets beyond: clear of the end that stays, of every other meeting and of `far`, the
/// meetings with the face's other boundaries, and with no seam of `taken` (from and to, along the
/// line) lying on the run up to it. `met` is in order.
fn first_exit(met: &[Meet], far: &[Meet], taken: &[[f64; 2]], tol: f64) -> Option<Onto> {
    let (first, others) = met.split_first()?;
    let onto = first.onto.filter(|o| matches!(o, Onto::Edge(..)))?;
    let alone = first.d - first.reach > tol
        && others.iter().chain(far).all(|o| first.clear_of(o))
        && taken
            .iter()
            .all(|&[a, b]| b <= tol || a >= first.d - first.reach);
    alone.then_some(onto)
}

/// The two ends of the stretch `run` of the straight `own`, where the whole of it lies on `line`
/// within `tol`, the points' rounding counted: a straight stretch does where its ends do.
/// Asked of the stretch itself, so however `own` is parametrised.
fn lies_on(line: &Curve, own: &Curve, run: [f64; 2], tol: f64) -> Option<[Point3; 2]> {
    let (Curve::Line(_), Curve::Line(_)) = (line, own) else {
        return None;
    };
    let (o, way) = (line.point(0.0), line.jet::<1>(0.0, Approach::Above).d[0]);
    let ends = run.map(|t| own.point(t));
    let on = |p: &Point3| {
        let w = *p - o;
        let off = (w - way * (w.dot(way) / way.dot(way))).length();
        let size = (*p - Point3::ORIGIN).length() + (o - Point3::ORIGIN).length();
        off + 16.0 * f64::EPSILON * size <= tol
    };
    ends.iter().all(on).then_some(ends)
}

/// One end of a seam that goes on along its face's outline (module docs).
pub(super) struct SeamEnd {
    face: FaceId,
    seam: EdgeId,
    /// The seam's end; it moves with the seam.
    end: VertexId,
    /// The rim it cut in two arcs; `None` where it ended at a corner, which stays.
    rim: Option<Rim>,
    onto: Onto,
}

impl SeamEnd {
    /// The arc that is gone, if one is.
    pub(super) fn gone(&self) -> Option<EdgeId> {
        self.rim.map(|r| r.gone)
    }
}

/// The two arcs in which a seam's end cuts a rim: `gone` has lost its length, and `stays` runs
/// from `corner`, the other end of `gone`.
#[derive(Clone, Copy)]
struct Rim {
    gone: EdgeId,
    stays: EdgeId,
    corner: VertexId,
}

impl Rim {
    /// Whether the two take an arc from one another.
    fn touches(&self, o: &Self) -> bool {
        o.stays == self.gone || o.gone == self.stays || o.stays == self.stays
    }
}

/// A seam's end that leaves the place it had in its face's outline.
struct Loose {
    face: FaceId,
    seam: EdgeId,
    end: VertexId,
    rim: Option<Rim>,
    /// The gap left where the seam meets nothing; `None` where the arc's own run says it
    /// ([`SignedRuns::refusal`](super::SignedRuns)).
    gap: Option<GapCause>,
}

/// The arc `gone` of `body`, one of the two in which the end of a straight seam cuts a rim: three
/// edges meet there, the seam and two arcs between the seam's face and one other.
fn lost(body: &Brep, gone: EdgeId) -> Option<(Loose, Rim)> {
    let arc = body.edge(gone)?;
    let of = |e: scx_brep::Edge<'_>| {
        let mut fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.sort_unstable();
        fs
    };
    let sides = of(arc);
    let ends = arc.ends();
    let mut found = None;
    for (end, corner) in [(ends[0], ends[1]), (ends[1], ends[0])] {
        let mut seam = None;
        let mut stays = None;
        let round: BTreeSet<EdgeId> = body.vertex(end)?.edges().map(scx_brep::Edge::id).collect();
        if round.len() != 3 || end == corner {
            continue;
        }
        for &e in round.iter().filter(|&&e| e != gone) {
            let fs = of(body.edge(e)?);
            match fs.as_slice() {
                [f, g] if f == g && sides.contains(f) => {
                    let ruled = matches!(body.edge(e)?.shape(), EdgeShape::Curve { curve, .. }
                        if matches!(curve, Curve::Line(_)));
                    seam = ruled.then_some((e, *f));
                }
                _ if fs == sides => stays = Some(e),
                _ => {}
            }
        }
        if let (Some((seam, face)), Some(stays)) = (seam, stays) {
            // an arc between two seams' ends has no corner that passed
            if found.is_some() {
                return None;
            }
            let rim = Rim {
                gone,
                stays,
                corner,
            };
            let loose = Loose {
                face,
                seam,
                end,
                rim: Some(rim),
                gap: None,
            };
            found = Some((loose, rim));
        }
    }
    found
}

/// Adds `l`, whose rim lost an arc, to `loose`, in place of what a corner that passed the seam
/// between its ends said of the same end. Both look for the seam's new end the same way, from the
/// end that stays. They differ in the old end alone: where both its arcs keep some length it is a
/// plain place on the outline still, and where one is gone it is off the outline, whatever shape
/// the notch has, and the two arcs must become one.
fn instead(loose: &mut Vec<Loose>, l: Loose) {
    loose.retain(|o| o.rim.is_some() || o.gap.is_some() || (o.seam, o.end) != (l.seam, l.end));
    loose.push(l);
}

/// `uses`, one round of a loop, parted at the end `end` of `seam`: the run from the use that
/// leaves it along the seam to the one that comes back, and the rest of the outline.
fn parted(
    uses: &[EdgeUse],
    seam: EdgeId,
    leaves: impl Fn(&EdgeUse) -> bool,
) -> Option<(Vec<EdgeUse>, Vec<EdgeUse>)> {
    let first = uses.iter().position(|u| u.edge == seam && leaves(u))?;
    let mut round: Vec<EdgeUse> = uses.iter().skip(first).cloned().collect();
    round.extend(uses.iter().take(first).cloned());
    let back = round.iter().position(|u| u.edge == seam && !leaves(u))?;
    let rest = round.split_off(back + 1);
    Some((round, rest))
}

/// What the replacement has worked out when the seams' ends are decided.
#[derive(Clone, Copy)]
pub(super) struct Moved<'a> {
    /// The arcs' new runs.
    pub(super) runs: &'a SignedRuns,
    /// The changed edges' new curves.
    pub(super) curves: &'a BTreeMap<EdgeId, NewCurve>,
    /// The vertices another change places.
    pub(super) decided: &'a BTreeSet<VertexId>,
    /// The box the new surfaces are met in.
    pub(super) corners: Option<&'a [Point3; 8]>,
}

/// The seams' ends their corners left ([`Work::left_corners`]).
pub(super) struct Left(Vec<Loose>);

impl Left {
    /// Whether `seam` is met only once its end is found.
    pub(super) fn holds(&self, seam: EdgeId) -> bool {
        self.0.iter().any(|l| l.seam == seam)
    }
}

impl Work<'_, '_> {
    /// The straight seams among `touched` whose end at a corner of their face's outline is left by the
    /// corner (module docs), each with that end: three faces or more place the corner, off
    /// the seam's moved curve.
    // perf: nothing but its edges' fins read for a seam that ends on a rim or on another
    // seam; else one foot on the seam's curve.
    pub(super) fn left_corners(
        &mut self,
        touched: &BTreeSet<EdgeId>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        decided: &BTreeSet<VertexId>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Left, LocalError> {
        let body = self.body;
        let mut out = Vec::new();
        for &seam in touched {
            let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
            let mut fins = edge.fins().map(|f| f.face);
            let (Some(face), Some(other), None) = (fins.next(), fins.next(), fins.next()) else {
                continue;
            };
            let [v0, v1] = edge.ends();
            if face != other || v0 == v1 {
                continue;
            }
            let line = match (curves.get(&seam), edge.shape()) {
                (Some(NewCurve::Seam(c)), _) => c.clone(),
                (None, EdgeShape::Curve { curve, .. }) => curve.clone(),
                _ => continue,
            };
            if !matches!(line, Curve::Line(_)) {
                continue;
            }
            let before = out.len();
            for end in [v0, v1] {
                let Some(&p) = vertices.get(&end).filter(|_| !decided.contains(&end)) else {
                    continue;
                };
                let at = body.vertex(end).ok_or_else(|| absent(end.into()))?;
                let mut beyond = BTreeSet::new();
                let mut sides = 0;
                for e in at.edges().filter(|e| e.id() != seam) {
                    let mut on = e.fins().map(|f| f.face);
                    match (on.next(), on.next(), on.next()) {
                        (Some(f), Some(g), None) if f != g => {
                            sides += usize::from(f == face || g == face);
                            beyond.extend([f, g]);
                        }
                        // another seam, or an edge of a sheet, ends there too
                        _ => sides = usize::MAX / 2,
                    }
                }
                if sides != 2 || beyond.len() < 3 {
                    continue;
                }
                let inv = self.feet.invert(&line, p, None, self.budget, self.stop)?;
                let foot = inv.foot();
                if foot.distance > self.tol {
                    out.push(Loose {
                        face,
                        seam,
                        end,
                        rim: None,
                        gap: Some(GapCause::NoPoint { vertex: end }),
                    });
                }
            }
            // a corner that left its own seam says what becomes of that end
            if out.len() > before {
                continue;
            }
            if let Some(end) = self.passed_by(face, (seam, [v0, v1]), &line, vertices)? {
                out.push(Loose {
                    face,
                    seam,
                    end,
                    rim: None,
                    gap: None,
                });
            }
        }
        Ok(Left(out))
    }

    /// The end of the straight `seam` of `face` that is worth looking for anew: a corner of the
    /// outline on that end's side, on neither end, seems to have passed the seam's line between
    /// its two ends, its offsets from the line before and after more than a right angle apart.
    /// That proves neither that it passed nor on which way round: where the seam ends is
    /// [`Self::seam_meets`]' to say, which must find the outline crossed before the old end.
    /// `None` where no corner says so, or corners on both ends' sides do.
    // perf: two feet on lines for each moved corner of the outline.
    fn passed_by(
        &mut self,
        face: FaceId,
        (seam, ends): (EdgeId, [VertexId; 2]),
        line: &Curve,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Option<VertexId>, LocalError> {
        let body = self.body;
        let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
        let EdgeShape::Curve { curve: old, .. } = edge.shape() else {
            return Ok(None);
        };
        let rec = body.face(face).ok_or_else(|| absent(face.into()))?.record();
        let mut run = [0.0; 2];
        for (t, v) in run.iter_mut().zip(ends) {
            let p = self.place(v, vertices)?;
            *t = self
                .feet
                .invert(line, p, None, self.budget, self.stop)?
                .foot()
                .at;
        }
        let run = [run[0].min(run[1]), run[0].max(run[1])];
        let mut claimed = None;
        for end in ends {
            let leaves = |u: &EdgeUse| (u.sense == Sense::Forward) == (ends[0] == end);
            let Some((_, rest)) = rec
                .loops
                .iter()
                .find_map(|lp| parted(&lp.uses, seam, leaves))
            else {
                return Ok(None);
            };
            let mut corners = BTreeSet::new();
            for u in &rest {
                corners.extend(
                    body.edge(u.edge)
                        .ok_or_else(|| absent(u.edge.into()))?
                        .ends(),
                );
            }
            let mut claims = false;
            for v in corners.into_iter().filter(|v| !ends.contains(v)) {
                let Some(&now) = vertices.get(&v) else {
                    continue;
                };
                let was = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                let a = self
                    .feet
                    .invert(old, was, None, self.budget, self.stop)?
                    .foot()
                    .at;
                let b = self
                    .feet
                    .invert(line, now, None, self.budget, self.stop)?
                    .foot()
                    .at;
                let (off, to) = (was - old.point(a), now - line.point(b));
                let apart = off.length() > self.tol && to.length() > self.tol;
                if apart && off.dot(to) < 0.0 && b > run[0] && b < run[1] {
                    claims = true;
                    break;
                }
            }
            if claims && claimed.replace(end).is_some() {
                return Ok(None);
            }
        }
        Ok(claimed)
    }

    /// The arcs among `touched` on a closed curve, between a seam's end and a corner
    /// ([`lost`]), whose two ends the move brings to one place: the corner has just reached
    /// the seam.
    // perf: one distance per open arc on a closed curve; the vertices' edges only where it is
    // within the zone.
    pub(super) fn met_arcs(
        &self,
        touched: &BTreeSet<EdgeId>,
        decided: &BTreeSet<VertexId>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<BTreeSet<EdgeId>, LocalError> {
        let mut out = BTreeSet::new();
        for &e in touched {
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.ends();
            let turns = matches!(edge.shape(), EdgeShape::Curve { curve, .. }
                if curve.domain().period().is_some());
            if v0 == v1 || !turns || decided.contains(&v0) || decided.contains(&v1) {
                continue;
            }
            let apart = self
                .place(v0, vertices)?
                .distance(self.place(v1, vertices)?);
            if apart <= self.res.zone().mm() && lost(self.body, e).is_some() {
                out.insert(e);
            }
        }
        Ok(out)
    }

    /// The seams' ends that go on (module docs), with `vertices` and `edges` brought to them:
    /// each gone arc is taken out, and the seam and the arc that stays run to their new ends.
    /// An end in `decided` is another change's. A seam in `left` that meets nothing leaves the
    /// gap refused.
    // perf: nothing where no arc lost its length and no corner left its seam; else, per such
    // end, the seam's meetings with each edge of the outline.
    pub(super) fn seam_ends(
        &mut self,
        left: Left,
        met: &BTreeSet<EdgeId>,
        moved: &Moved<'_>,
        vertices: &mut BTreeMap<VertexId, Point3>,
        edges: &mut BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Vec<SeamEnd>, LocalError> {
        let body = self.body;
        let &Moved {
            runs,
            curves,
            decided,
            corners,
        } = moved;
        let mut loose = left.0;
        let mut rims: Vec<Rim> = Vec::new();
        for (&gone, &(run, speed)) in &runs.open {
            if run * speed > self.tol {
                continue;
            }
            let Some((l, rim)) = lost(body, gone) else {
                continue;
            };
            let clash = rims.iter().any(|o| rim.touches(o));
            let stays = runs.open.get(&rim.stays).map_or(0.0, |r| r.0);
            if clash
                || decided.contains(&l.end)
                || decided.contains(&rim.corner)
                || (stays + run) * speed <= self.tol
            {
                continue;
            }
            rims.push(rim);
            instead(&mut loose, l);
        }
        for &gone in met {
            let vanishes = GapCause::EdgeVanishes { edge: gone };
            let turns = |w: &mut Self| -> Result<Option<Loose>, LocalError> {
                let Some((mut l, rim)) = lost(body, gone) else {
                    return Ok(None);
                };
                let Some((curve, _)) = edges.get(&rim.stays) else {
                    return Ok(None);
                };
                let Some(per) = curve.domain().period() else {
                    return Ok(None);
                };
                let [v0, v1] = body.edge(gone).ok_or_else(|| absent(gone.into()))?.ends();
                let mut now = [0.0; 2];
                for (t, v) in now.iter_mut().zip([v0, v1]) {
                    let p = w.place(v, vertices)?;
                    *t = w.feet.invert(curve, p, None, w.budget, w.stop)?.foot().at;
                }
                // its ends are one place: it has nothing left, or has grown to the whole turn
                let run = w.signed_run(gone, (curve, per), now)?;
                l.gap = Some(vanishes);
                Ok((run.abs() < 0.5 * per).then_some(l))
            };
            let clash = |l: &Loose| rims.iter().any(|o| l.rim.is_some_and(|r| r.touches(o)));
            let Some(l) = turns(self)?.filter(|l| !clash(l)) else {
                return Err(super::gap(self.around(gone)?, vanishes).into());
            };
            rims.extend(l.rim);
            instead(&mut loose, l);
        }
        // where each seam's ends are now, both of one seam together
        let mut now: BTreeMap<EdgeId, BTreeMap<VertexId, Point3>> = BTreeMap::new();
        let mut out: Vec<SeamEnd> = Vec::new();
        for l in loose {
            // an edge another seam already cuts holds no second cut
            let free = |onto: &Onto| {
                !matches!(onto, Onto::Edge(e, _)
                    if out.iter().any(|o| matches!(o.onto, Onto::Edge(x, _) if x == *e)))
            };
            let met = self.seam_meets(&l, curves, corners, vertices, edges)?;
            let Some(onto) = met.filter(free) else {
                let Some(cause) = l.gap else {
                    // a seam a corner passed keeps its end, and its loop is judged as it is
                    if l.rim.is_none() {
                        let seam = self.edge(l.seam, curves.get(&l.seam), vertices)?;
                        edges.insert(l.seam, seam);
                    }
                    continue;
                };
                return Err(super::gap(vec![l.face], cause).into());
            };
            let at = match onto {
                Onto::Corner(v) => self.place(v, vertices)?,
                Onto::Edge(e, t) => edges.get(&e).ok_or_else(|| absent(e.into()))?.0.point(t),
            };
            if let Some(rim) = l.rim {
                let mut rewired = vertices.clone();
                rewired.insert(l.end, self.place(rim.corner, vertices)?);
                let stays = self.edge(rim.stays, curves.get(&rim.stays), &rewired)?;
                edges.insert(rim.stays, stays);
                edges.remove(&rim.gone);
                vertices.insert(l.end, at);
            }
            let ends = now.entry(l.seam).or_default();
            ends.insert(l.end, at);
            let mut placed = vertices.clone();
            placed.extend(ends.iter().map(|(v, p)| (*v, *p)));
            let seam = self.edge(l.seam, curves.get(&l.seam), &placed)?;
            edges.insert(l.seam, seam);
            out.push(SeamEnd {
                face: l.face,
                seam: l.seam,
                end: l.end,
                rim: l.rim,
                onto,
            });
        }
        Ok(out)
    }

    /// Where vertex `v` stands: its new place, or its own.
    fn place(
        &self,
        v: VertexId,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<Point3, LocalError> {
        match vertices.get(&v) {
            Some(&p) => Ok(p),
            None => Ok(self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
        }
    }

    /// Where `l`'s straight seam ends now, going from the seam's other end the way the old seam
    /// ran: the [`first_exit`]; else the one place it meets the rest of its face's outline: a
    /// corner, a place inside an edge, or the first corner of a stretch of the outline that lies
    /// along the seam, each corner joined to the next by a straight edge. `None` where it meets
    /// none, touches the outline anywhere, meets first an edge that did not move or another
    /// boundary of the face, or meets first a corner and then the outline anywhere else; and for
    /// an end no corner left and no rim lost, where the outline is not met before that end.
    // perf: the seam's line met with the surface beyond each edge of the face, once per end.
    fn seam_meets(
        &mut self,
        l: &Loose,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: Option<&[Point3; 8]>,
        vertices: &BTreeMap<VertexId, Point3>,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Option<Onto>, LocalError> {
        let body = self.body;
        let Some(corners) = corners else {
            return Ok(None);
        };
        let seam = body.edge(l.seam).ok_or_else(|| absent(l.seam.into()))?;
        let line = match (curves.get(&l.seam), seam.shape()) {
            (Some(NewCurve::Seam(c)), _) => c.clone(),
            (None, EdgeShape::Curve { curve, .. }) => curve.clone(),
            _ => return Ok(None),
        };
        let [v0, v1] = seam.ends();
        if v0 == v1 || !matches!(line, Curve::Line(_)) {
            return Ok(None);
        }
        let other = if v0 == l.end { v1 } else { v0 };
        let from = {
            let p = self.place(other, vertices)?;
            let inv = self.feet.invert(&line, p, None, self.budget, self.stop)?;
            inv.foot().at
        };
        // the way the old seam ran from its other end to this one
        let old = |v: VertexId| body.vertex(v).ok_or_else(|| absent(v.into()));
        let ran = old(l.end)?.point() - old(other)?.point();
        let rate = line.jet::<1>(from, Approach::Above).d[0];
        let towards = ran.dot(rate);
        // square to its old way, to the tolerance, the line shows no side to go on to; nor does a
        // rate that is not a number
        let square = self.tol * rate.length();
        if towards.is_nan() || towards.abs() <= square {
            return Ok(None);
        }
        let ahead = Ahead {
            start: line.point(from),
            along: rate * (towards.signum() / rate.length()),
            line,
        };
        let face = body.face(l.face).ok_or_else(|| absent(l.face.into()))?;
        let leaves = |u: &EdgeUse| (u.sense == Sense::Forward) == (v0 == l.end);
        let loops = &face.record().loops;
        let Some((at, (kept, rest))) = loops
            .iter()
            .enumerate()
            .find_map(|(i, lp)| Some((i, parted(&lp.uses, l.seam, leaves)?)))
        else {
            return Ok(None);
        };
        let gone = |e: EdgeId| l.rim.is_some_and(|r| r.gone == e);
        let stays = |e: EdgeId| l.rim.is_some_and(|r| r.stays == e);
        let named = |v: VertexId| l.rim.filter(|_| v == l.end).map_or(v, |r| r.corner);
        let mut met: Vec<Meet> = Vec::new();
        // the meetings with the face's other boundaries, the seams on this one's line, and
        // whether every meeting that could come first is known
        let mut far: Vec<Meet> = Vec::new();
        let mut taken: Vec<[f64; 2]> = Vec::new();
        let mut sure = true;
        let mut seams = false;
        let mut round: BTreeMap<VertexId, usize> = BTreeMap::new();
        for u in rest.iter().filter(|u| !gone(u.edge)) {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            for v in edge.ends() {
                *round.entry(named(v)).or_default() += 1;
            }
        }
        let mut places = Vec::new();
        for (&v, &uses) in &round {
            let p = self.place(v, vertices)?;
            places.push(p);
            // a corner the outline passes twice says nothing of where the seam goes in
            let onto = (uses == 2).then_some(Onto::Corner(v));
            met.extend(ahead.corner(p, onto, self.tol));
        }
        // the straight edges that bound the face, by their ends
        let mut straight: Vec<[VertexId; 2]> = Vec::new();
        for u in rest.iter().filter(|u| !gone(u.edge) && !stays(u.edge)) {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            if edge.fins().all(|f| f.face == l.face) {
                // a second seam in the outline says nothing of where this one goes, but one on
                // this seam's own line: a groove of a turn or more leaves the wall one below it
                // and one above
                let Some(run) = self.on_line(&ahead, edge, curves, vertices, edges)? else {
                    return Ok(None);
                };
                taken.push(run);
                seams = true;
                continue;
            }
            let Some((curve, ivl)) = run_of(edge, edges) else {
                continue;
            };
            if matches!(curve, Curve::Line(_)) {
                straight.push(edge.ends());
            }
            let ends = edge.ends().map(|v| self.place(named(v), vertices));
            let [a, b] = ends;
            let asked = Asked {
                edge: u.edge,
                run: (&curve, &ivl),
                ends: [a?, b?],
                cut: edges.contains_key(&u.edge),
            };
            let Some(found) = self.meets_edge(&ahead, l.face, &asked, &places, corners)? else {
                return Ok(None);
            };
            // where it only touches the outline, whether it left the face there is not known
            if found.touch {
                return Ok(None);
            }
            sure &= found.sure;
            met.extend(found.at);
        }
        // the face's other boundaries: the run round the end that stays, the rim's arc as it will
        // be, and the other loops
        let mut others: BTreeSet<EdgeId> = kept.iter().map(|u| u.edge).collect();
        for (_, lp) in loops.iter().enumerate().filter(|(i, _)| *i != at) {
            others.extend(lp.uses.iter().map(|u| u.edge));
        }
        others.remove(&l.seam);
        let mut aside = BTreeSet::new();
        for &e in &others {
            aside.extend(body.edge(e).ok_or_else(|| absent(e.into()))?.ends());
        }
        aside.remove(&other);
        for v in aside {
            if !round.contains_key(&named(v)) {
                let p = self.place(v, vertices)?;
                places.push(p);
                far.extend(ahead.corner(p, None, self.tol));
            }
        }
        others.extend(l.rim.map(|r| r.stays));
        for e in others {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            if edge.fins().all(|f| f.face == l.face) {
                match self.on_line(&ahead, edge, curves, vertices, edges)? {
                    Some(run) => taken.push(run),
                    None => sure = false,
                }
                continue;
            }
            let [a, b] = edge.ends().map(|v| self.place(named(v), vertices));
            let ends = [a?, b?];
            let run = if stays(e) {
                let mut rewired = vertices.clone();
                rewired.insert(l.end, self.place(named(l.end), vertices)?);
                // refused, it says nothing here: the caller asks it again
                self.edge(e, curves.get(&e), &rewired).ok()
            } else if matches!(edge.shape(), EdgeShape::Collapsed) {
                continue;
            } else {
                run_of(edge, edges)
            };
            let Some((curve, ivl)) = run else {
                sure = false;
                continue;
            };
            let asked = Asked {
                edge: e,
                run: (&curve, &ivl),
                ends,
                cut: false,
            };
            // what cannot be met is not known to be clear
            match self.meets_edge(&ahead, l.face, &asked, &places, corners) {
                Ok(Some(found)) => {
                    sure &= found.sure && !found.touch;
                    far.extend(found.at);
                }
                Ok(None) | Err(_) => sure = false,
            }
        }
        met.sort_by(|a, b| a.d.total_cmp(&b.d));
        let Some(&first) = met.first() else {
            return Ok(None);
        };
        // an end that is still a place on the outline is let go of only for one before it
        if l.rim.is_none() && l.gap.is_none() {
            let p = self.place(l.end, vertices)?;
            if first.d + first.reach >= ahead.of(p) - self.tol {
                return Ok(None);
            }
        }
        if sure && let Some(onto) = first_exit(&met, &far, &taken, self.tol) {
            return Ok(Some(onto));
        }
        // no first exit is known: the outline met in one place only, and no other boundary before
        if seams || far.iter().any(|o| !first.clear_of(o)) {
            return Ok(None);
        }
        // past a corner the outline may only go on along the seam, corner to corner: a line that
        // touches a corner and crosses farther on need not end at the corner
        let one = met.windows(2).all(|w| match w {
            [
                Meet {
                    onto: Some(Onto::Corner(a)),
                    ..
                },
                Meet {
                    onto: Some(Onto::Corner(b)),
                    ..
                },
            ] => straight.iter().any(|e| e == &[*a, *b] || e == &[*b, *a]),
            _ => false,
        });
        Ok(first.onto.filter(|_| one))
    }

    /// Where the seam `edge` lies along `ahead`'s line, from and to in mm, both its ends as they
    /// are now within the tolerance of it ([`lies_on`]); `None` where it does not.
    fn on_line(
        &mut self,
        ahead: &Ahead,
        edge: scx_brep::Edge<'_>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        vertices: &BTreeMap<VertexId, Point3>,
        edges: &BTreeMap<EdgeId, (Curve, Extent1d)>,
    ) -> Result<Option<[f64; 2]>, LocalError> {
        let (own, run) = match (edges.get(&edge.id()), curves.get(&edge.id()), edge.shape()) {
            (Some((c, ivl)), ..) => (c, Some([ivl.min(), ivl.max()])),
            (None, Some(NewCurve::Seam(c)), _) => (c, None),
            (None, None, EdgeShape::Curve { curve, .. }) => (curve, None),
            _ => return Ok(None),
        };
        if !matches!(own, Curve::Line(_)) {
            return Ok(None);
        }
        let run = if let Some(run) = run {
            run
        } else {
            let mut run = [0.0; 2];
            for (t, v) in run.iter_mut().zip(edge.ends()) {
                let p = self.place(v, vertices)?;
                *t = self
                    .feet
                    .invert(own, p, None, self.budget, self.stop)?
                    .foot()
                    .at;
            }
            run
        };
        Ok(lies_on(&ahead.line, own, run, self.tol).map(|ends| {
            let [a, b] = ends.map(|p| ahead.of(p));
            [a.min(b), a.max(b)]
        }))
    }

    /// Where `ahead`'s line meets the edge `asked` of `face`, past its start and away from the
    /// corners `places`. `None` where the surface beyond is not met there, or the line lies on it
    /// other than beside the edge.
    fn meets_edge(
        &mut self,
        ahead: &Ahead,
        face: FaceId,
        asked: &Asked<'_>,
        places: &[Point3],
        corners: &[Point3; 8],
    ) -> Result<Option<Found>, LocalError> {
        let body = self.body;
        let edge = body
            .edge(asked.edge)
            .ok_or_else(|| absent(asked.edge.into()))?;
        let Some(beyond) = edge.fins().map(|f| f.face).find(|&f| f != face) else {
            return Ok(None);
        };
        let surface = self.surface_of(beyond)?.clone();
        let near = places.first().copied().unwrap_or(corners[0]);
        let Some(hits) = self.curve_hits(&ahead.line, &surface, near, corners)? else {
            return Ok(None);
        };
        let (curve, ivl) = asked.run;
        // where the seam lies on the face beyond, a straight edge as far from it at both ends is
        // along it, or beside it and never meets it; of another nothing is known
        let [a, b] = asked.ends.map(|p| p - ahead.at(ahead.of(p)));
        let beside = matches!(curve, Curve::Line(_)) && (a - b).length() <= self.tol;
        let mut found = Found {
            at: Vec::new(),
            touch: false,
            sure: true,
        };
        for hit in hits {
            let CurveSurfaceHit::Point {
                t,
                point: p,
                contact,
                ..
            } = hit
            else {
                if beside {
                    continue;
                }
                return Ok(None);
            };
            let d = ahead.of(ahead.line.point(t));
            let touch = contact == Contact::Tangent;
            if d.abs() <= self.tol || places.iter().any(|q| q.distance(p) <= self.tol) {
                continue;
            }
            let inv = self.feet.invert(curve, p, None, self.budget, self.stop)?;
            let foot = inv.foot();
            if foot.distance > self.tol || !self.on_run(curve, ivl, foot.at) {
                // a touch off the edge may stand for a crossing on it
                found.sure &= !touch;
                continue;
            }
            if d < 0.0 {
                found.sure &= !touch;
                continue;
            }
            if touch {
                found.touch = true;
                found.at.push(Meet {
                    d,
                    reach: 0.0,
                    onto: None,
                });
                continue;
            }
            let at = curve.domain().period().map_or(foot.at, |per| {
                ivl.min() + (foot.at - ivl.min()).rem_euclid(per)
            });
            let goes = curve.jet::<1>(at, Approach::Above).d[0];
            let sine = goes.cross(ahead.along).length() / goes.length();
            let reach = 2.0 * self.tol / sine;
            // one that does not cross at an angle is as far off as may be
            let reach = if reach.is_finite() {
                reach
            } else {
                f64::INFINITY
            };
            // nearer an end of the edge than it may be off, it may be past it
            found.sure &= [ivl.min(), ivl.max()]
                .iter()
                .all(|&t| curve.point(t).distance(p) > reach);
            let inside = asked.cut && at > ivl.min() && at < ivl.max();
            found.at.push(Meet {
                d,
                reach,
                onto: inside.then_some(Onto::Edge(asked.edge, at)),
            });
        }
        Ok(Some(found))
    }
}

/// Writes the seams' new ends into `draft`, whose edges have their new curves and whose gone
/// arcs are already out: the arc that stays ends at the corner, the edge the seam meets is cut
/// there, and the seam's run is put into the outline at its end.
pub(super) fn build(draft: &mut Draft, ends: &[SeamEnd]) -> Result<(), LocalError> {
    for s in ends {
        if let Some(rim) = s.rim {
            flip::rewire(draft, s.end, rim.corner, Some(rim.stays))?;
        }
        let at = match s.onto {
            Onto::Corner(v) => {
                flip::rewire(draft, s.end, v, Some(s.seam))?;
                if s.rim.is_some() {
                    draft
                        .merge_vertex(s.end, v)
                        .ok_or_else(|| absent(s.end.into()))?;
                }
                v
            }
            Onto::Edge(e, t) => {
                let (cut, piece) = draft.split_edge(e, t).map_err(|why| match why {
                    SplitError::Full(t) => LocalDefect::Full(t),
                    _ => LocalDefect::Absent(Absent { entity: e.into() }),
                })?;
                if s.rim.is_some() {
                    for x in [e, piece] {
                        flip::rewire(draft, cut, s.end, Some(x))?;
                    }
                    draft
                        .merge_vertex(cut, s.end)
                        .ok_or_else(|| absent(cut.into()))?;
                    s.end
                } else {
                    flip::rewire(draft, s.end, cut, Some(s.seam))?;
                    cut
                }
            }
        };
        let ends_of = |draft: &Draft, e: EdgeId| {
            let edge = draft.edge(e).ok_or_else(|| absent(e.into()))?;
            Ok::<_, LocalError>(edge.geometry().ends)
        };
        let forward = ends_of(draft, s.seam)?[0] == at;
        let rec = draft
            .face(s.face)
            .ok_or_else(|| absent(s.face.into()))?
            .record();
        let mut placed = None;
        for (i, lp) in rec.loops.iter().enumerate() {
            let leaves = |u: &EdgeUse| (u.sense == Sense::Forward) == forward;
            let Some((run, mut rest)) = parted(&lp.uses, s.seam, leaves) else {
                continue;
            };
            let mut after = None;
            for (j, u) in rest.iter().enumerate() {
                let [a, b] = ends_of(draft, u.edge)?;
                if at == if u.sense == Sense::Forward { b } else { a } {
                    after = Some(j + 1);
                }
            }
            let j = after.ok_or_else(|| absent(at.into()))?;
            rest.splice(j..j, run);
            placed = Some((i, rest));
            break;
        }
        let (i, uses) = placed.ok_or_else(|| absent(s.seam.into()))?;
        let rec = draft
            .face_mut(s.face)
            .ok_or_else(|| absent(s.face.into()))?;
        rec.loops
            .get_mut(i)
            .ok_or_else(|| absent(s.face.into()))?
            .uses = uses;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;

    /// The arcs of a body a seam's end cuts from a rim ([`lost`]).
    fn arcs(body: &Brep) -> usize {
        body.edges()
            .filter(|e| lost(body, e.id()).is_some())
            .count()
    }

    fn notched(ball: bool, up: f64) -> Brep {
        let (d, mut cx) = (Document::default(), PlainCx::new());
        let mm = Length::from_mm;
        let at = |o: [f64; 3], z: f64| {
            let o = Point3::new(o[0], o[1], o[2]);
            Frame::new(o, Vec3::new(0.0, 0.0, z), Vec3::X).unwrap()
        };
        let mut cut = |a: &Brep, b: &Brep| {
            boolean(a, b, BooleanOp::Subtract, &mut cx.cx(&d))
                .unwrap()
                .body
        };
        let mut own = PlainCx::new();
        let body = if ball {
            let whole = scx_make::sphere(&at([0.0; 3], up), mm(10.0), &mut own.cx(&d));
            let above = scx_make::cylinder(&at([0.0; 3], 1.0), mm(20.0), mm(20.0), &mut own.cx(&d));
            cut(&whole.unwrap().body, &above.unwrap().body)
        } else {
            let foot = [0.0, 0.0, if up > 0.0 { -20.0 } else { 0.0 }];
            scx_make::cylinder(&at(foot, up), mm(10.0), mm(20.0), &mut own.cx(&d))
                .unwrap()
                .body
        };
        let (sin, cos) = fmath::sin_cos(9.0_f64.to_radians());
        let foot = [10.0 * cos, 10.0 * sin, -5.0];
        let tool = scx_make::cylinder(&at(foot, 1.0), mm(1.2), mm(10.0), &mut own.cx(&d));
        cut(&body, &tool.unwrap().body)
    }

    /// Only a straight seam's end goes on: beside a notch, a cylinder's ruling cuts its rim in
    /// two arcs either of which can go, whichever way its curve runs. A ball's seam is a
    /// circle, whose two ways round both lead to the old end: it is left to the refusal.
    #[test]
    fn a_rim_is_given_up_only_to_a_straight_seam() {
        for up in [1.0, -1.0] {
            assert_eq!(arcs(&notched(false, up)), 2, "cylinder {up}");
            assert_eq!(arcs(&notched(true, up)), 0, "ball {up}");
        }
    }

    /// Two generators through one apex, 5e-6 apart at 1 from it and 5e-4 at 100: one line over the
    /// first stretch and two over the second, however fast either is run along.
    #[test]
    fn a_second_seam_is_on_the_line_by_its_own_run() {
        let gen_at = |off: f64, speed: f64| {
            let way = Vec3::new(off, 0.0, 1.0) * speed;
            Curve::Line(scx_curve::Line::new(Point3::ORIGIN, way).unwrap())
        };
        for fast in [1.0, -3.0, 250.0] {
            for own in [1.0, -7.0, 1e-3] {
                let line = gen_at(0.0, fast);
                let other = gen_at(5e-6, own);
                let on = |a: f64, b: f64| lies_on(&line, &other, [a / own, b / own], 1e-5);
                assert!(on(0.1, 1.0).is_some(), "{fast} {own}");
                assert!(on(1.0, 100.0).is_none(), "{fast} {own}");
                assert!(on(100.0, 1.0).is_none(), "{fast} {own}");
            }
        }
    }

    /// The first exit gives way to a meeting that may come before it, to one of another boundary,
    /// to the end that stays and to a seam on its run; not to one farther on.
    #[test]
    fn a_first_exit_stands_clear() {
        let edge = notched(false, 1.0).edges().next().unwrap().id();
        let meet = |d: f64, reach: f64, ends: bool| Meet {
            d,
            reach,
            onto: ends.then_some(Onto::Edge(edge, 0.5)),
        };
        let exit = |met: &[Meet], far: &[Meet], taken: &[[f64; 2]]| {
            first_exit(met, far, taken, 1e-5).is_some()
        };
        let (win, on) = (meet(6.0, 2e-5, true), meet(9.0, 2e-5, true));
        assert!(exit(&[win], &[], &[]));
        assert!(exit(
            &[win, on],
            &[meet(8.0, 1.0, false)],
            &[[7.0, 20.0], [-5.0, 0.0]]
        ));
        assert!(!exit(&[meet(5.0, 2e-5, false), win], &[], &[]));
        assert!(!exit(&[win, meet(6.00003, 2e-5, true)], &[], &[]));
        assert!(!exit(&[win], &[meet(2.0, 2e-5, false)], &[]));
        assert!(!exit(&[win], &[meet(8.0, 3.0, false)], &[]));
        assert!(!exit(&[win], &[], &[[3.0, 20.0]]));
        assert!(!exit(&[meet(2e-5, 2e-5, true), on], &[], &[]));
    }
}
