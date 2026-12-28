// Written for solidcorex. Apache-2.0.
//! The lines of a flat floor a blend beside it reaches, taken out before the blend (rows `PF9587`,
//! `PF10768`; [`super`]'s "A floor in pieces" and "Any other foot in pieces").
//!
//! **The picks** ([`Picks`]) are indexed once: each picked edge with its ask, and at each vertex the
//! ends that lie there, both of a closed edge. An outline asked whole is walked end to end over the
//! picks beside one plane ([`ring`]), and goes on only where exactly one other end lies at the
//! vertex: a branch, or a free end, is no outline. An edge walked is not walked again, whatever came
//! of it.
//!
//! **What goes** ([`reached`]). Each outline starts on the faces beside it and crosses every split its
//! blend reaches, and every split another outline crosses, onto the face beyond. So what goes does not
//! hang on the order of the picks, and the body it leaves holds no more to take out.
//!
//! **One copy** ([`taken_out`]) loses the splits of every floor at once, so any number of floors is one
//! blend, and none is blended inside another. A pair of pieces that cannot merge, or that a pick lies
//! between, keeps its lines.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_boolean::Cut;
use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId, Fin, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::PutBack;
use super::zone::Zone;
use crate::InsertError;
use crate::corner::BlendOptions;
use crate::plan::BlendAsk;
use crate::split_support::finished;
use crate::swath::{Rim, Swath};

/// The splits a constant blend reaches on the flat floor of an outline asked whole, taken out (module
/// docs). Beside a circle asked whole what it reaches is the ring from the edge to its contact
/// ([`Swath`]), read in closed form in one section through the axis, the same all round
/// ([`crate::crease::turned_contact`]); beside any other outline, all within the blend's reach of it
/// ([`Zone::beside`]). `None` where none is reached or none can go.
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF9587, PF10768: the asked edges' ends indexed, uncharged as [`super::ahead`]'s reads are; only for
// an edge others go on from at both ends, the edges of the flat faces beside it once; only where one of
// those is a split, a unit for each pick, the ends at each vertex of its outline, and one section or the
// outline's wedges; where a split is reached, the merges and an imprint
pub(crate) fn floor_splits(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<PutBack>, InsertError> {
    let picks = Picks::of(body, asks, cx.stop)?;
    let mut walked: BTreeSet<(EdgeId, FaceId)> = BTreeSet::new();
    let mut parted: BTreeMap<FaceId, bool> = BTreeMap::new();
    let mut outlines: Vec<Outline> = Vec::new();
    for (&a, &i) in &picks.ask {
        let Some(ask) = asks.get(i) else { continue };
        if matches!(ask.size, crate::Size::Law(_)) || !picks.goes_on(body, a) {
            continue;
        }
        for floor in flat_floors(body, a) {
            if walked.contains(&(a, floor)) {
                continue;
            }
            // a floor in one piece has nothing to take out, and costs a request no more than its reading
            let split = if let Some(&split) = parted.get(&floor) {
                split
            } else {
                cx.stop.check()?;
                budget.charge(uses_of(body, floor))?;
                let split = splits_of(body, floor).next().is_some();
                parted.insert(floor, split);
                split
            };
            if !split {
                continue;
            }
            if walked.is_empty() {
                budget.charge(picks.ask.len() as u64)?;
            }
            let (steps, closed) = ring(body, &picks, (a, floor), &walked, budget, cx.stop)?;
            walked.extend(steps.iter().map(|s| (s.edge, s.face)));
            if !closed {
                continue;
            }
            let pieces: BTreeSet<FaceId> = steps.iter().map(|s| s.face).collect();
            let reach = if whole_circle(body, i, &steps) {
                crate::crease::turned_contact(body, (i, ask), a, floor, budget, cx)?
                    .and_then(|foot| band_to(body, a, foot))
                    .map(Reach::Ring)
            } else {
                Zone::beside(body, asks, &steps, budget, cx.stop)?.map(Reach::Zone)
            };
            if let Some(reach) = reach {
                outlines.push(Outline {
                    reach,
                    pieces,
                    clear: BTreeSet::new(),
                });
            }
        }
    }
    let crossed = reached(body, &mut outlines, budget, cx.stop)?;
    if crossed.is_empty() {
        return Ok(None);
    }
    let mut held = picks.edges();
    held.extend(opts.setbacks.iter().map(|s| s.edge));
    taken_out(body, asks, &crossed, &held, budget, cx)
}

/// The picked edges, each once, and where their ends lie (module docs).
struct Picks {
    /// The first ask of each.
    ask: BTreeMap<EdgeId, usize>,
    /// The ends at each vertex: the edge, and whether its start.
    at: BTreeMap<VertexId, Vec<(EdgeId, bool)>>,
}

impl Picks {
    /// Those of `asks` that `body` has.
    ///
    /// # Errors
    ///
    /// A stop.
    fn of(body: &Brep, asks: &[BlendAsk], stop: &Stop) -> Result<Self, InsertError> {
        let mut picks = Self {
            ask: BTreeMap::new(),
            at: BTreeMap::new(),
        };
        for (i, ask) in asks.iter().enumerate() {
            for &a in &ask.edges {
                stop.check()?;
                let Some(edge) = body.edge(a) else { continue };
                if picks.ask.contains_key(&a) {
                    continue;
                }
                picks.ask.insert(a, i);
                let [s, t] = edge.ends();
                picks.at.entry(s).or_default().push((a, true));
                picks.at.entry(t).or_default().push((a, false));
            }
        }
        Ok(picks)
    }

    /// Whether another end lies at both ends of `a`: no outline goes through it otherwise.
    fn goes_on(&self, body: &Brep, a: EdgeId) -> bool {
        let more = |v: &VertexId| self.at.get(v).is_some_and(|x| x.len() > 1);
        body.edge(a).is_some_and(|e| e.ends().iter().all(more))
    }

    fn edges(&self) -> BTreeSet<EdgeId> {
        self.ask.keys().copied().collect()
    }
}

/// An edge of an outline, in the order it is walked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Step {
    pub(super) edge: EdgeId,
    /// Its ask.
    pub(super) ask: usize,
    /// The piece of the floor beside it.
    pub(super) face: FaceId,
    /// Whether it is walked from its start.
    pub(super) forward: bool,
}

/// The picks beside the plane of `floor` that join end to end from `a`, and whether they come back to
/// it, just two ends at each vertex (module docs). An edge `walked` before is on an outline told
/// already, and ends the walk.
///
/// # Errors
///
/// A spent budget, a unit for each end at a vertex, and a stop.
fn ring(
    body: &Brep,
    picks: &Picks,
    (a, floor): (EdgeId, FaceId),
    walked: &BTreeSet<(EdgeId, FaceId)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Step>, bool), InsertError> {
    let plane = body.face(floor).map(scx_brep::Face::surface);
    let beside = |e: EdgeId| {
        body.edge(e)?
            .fins()
            .map(|x| x.face)
            .find(|&f| body.face(f).map(scx_brep::Face::surface) == plane)
    };
    let step = |edge: EdgeId, forward: bool| {
        Some(Step {
            edge,
            ask: *picks.ask.get(&edge)?,
            face: beside(edge)?,
            forward,
        })
    };
    let mut steps: Vec<Step> = step(a, true)
        .map(|s| Step { face: floor, ..s })
        .into_iter()
        .collect();
    while let Some(&last) = steps.last() {
        stop.check()?;
        let out = body.edge(last.edge).map(Edge::ends);
        let Some(v) = out.map(|[s, t]| if last.forward { t } else { s }) else {
            break;
        };
        let here = picks.at.get(&v).map_or(&[][..], Vec::as_slice);
        budget.charge(here.len() as u64)?;
        // the end it came by is `(last.edge, !last.forward)`
        let mut others = here
            .iter()
            .filter(|&&(e, start)| (e, start) != (last.edge, !last.forward))
            .filter_map(|&(e, start)| step(e, start));
        let (Some(next), None) = (others.next(), others.next()) else {
            break;
        };
        if next.edge == a {
            return Ok((steps, next.forward));
        }
        if walked.contains(&(next.edge, next.face)) {
            break;
        }
        steps.push(next);
    }
    Ok((steps, false))
}

/// What a blend reaches on its floor.
enum Reach {
    /// The ring beside a whole circle.
    Ring(Swath),
    /// All within a distance of another outline.
    Zone(Zone),
}

impl Reach {
    /// Whether some of the split `s` lies in it; so taken where that is not told.
    fn holds(&self, s: Edge<'_>, budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
        match self {
            Self::Ring(band) => Ok(met(band, s)),
            Self::Zone(z) => z.holds(s, budget, stop),
        }
    }
}

/// An outline asked whole on a floor in pieces.
struct Outline {
    reach: Reach,
    /// The pieces beside it.
    pieces: BTreeSet<FaceId>,
    /// The splits shown to be out of its reach.
    clear: BTreeSet<EdgeId>,
}

/// The splits the outlines' blends reach, in the order they are found (module docs).
///
/// # Errors
///
/// A spent budget, for each piece an outline is on the edges round it, and for each split crossed the
/// outlines on either side; and a stop.
fn reached(
    body: &Brep,
    outlines: &mut [Outline],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, InsertError> {
    let mut todo: VecDeque<(usize, FaceId)> = VecDeque::new();
    // the outlines on each piece
    let mut on: BTreeMap<FaceId, BTreeSet<usize>> = BTreeMap::new();
    for (k, o) in outlines.iter().enumerate() {
        for &f in &o.pieces {
            todo.push_back((k, f));
            on.entry(f).or_default().insert(k);
        }
    }
    let mut found = Vec::new();
    let mut crossed: BTreeSet<EdgeId> = BTreeSet::new();
    while let Some((k, f)) = todo.pop_front() {
        budget.charge(uses_of(body, f))?;
        for (s, sides) in splits_of(body, f) {
            stop.check()?;
            if !crossed.contains(&s.id()) {
                let Some(o) = outlines.get_mut(k) else {
                    continue;
                };
                if o.clear.contains(&s.id()) {
                    continue;
                }
                if !o.reach.holds(s, budget, stop)? {
                    o.clear.insert(s.id());
                    continue;
                }
                crossed.insert(s.id());
                found.push(s.id());
            }
            // it is open to every outline on either side
            let either: BTreeSet<usize> = sides
                .iter()
                .filter_map(|g| on.get(g))
                .flatten()
                .copied()
                .collect();
            budget.charge(either.len() as u64)?;
            for k in either {
                for g in sides {
                    if on.entry(g).or_default().insert(k) {
                        todo.push_back((k, g));
                    }
                }
            }
        }
    }
    Ok(found)
}

/// The copy of `body` with the pieces across each of `crossed` merged, and on each face they became the
/// curves of the edges that went. A merge takes every split the two pieces share, reached or not; one
/// that is not made, or would take an edge of `held`, leaves its splits. `None` where nothing went.
///
/// # Errors
///
/// A spent budget, for each merge the edges of the body and of `held`, which it reads, and a stop.
fn taken_out(
    body: &Brep,
    asks: &[BlendAsk],
    crossed: &[EdgeId],
    held: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<PutBack>, InsertError> {
    let whole = body.edges().count() as u64;
    budget.charge(whole)?;
    let mut draft = body.edit();
    let mut took: Vec<(FaceId, FaceId)> = Vec::new();
    let mut into: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    let mut gone: BTreeSet<EdgeId> = BTreeSet::new();
    let mut lines: Vec<(FaceId, Cut)> = Vec::new();
    for &s in crossed {
        // two pieces that meet along several splits merge across them all at once
        if gone.contains(&s) {
            continue;
        }
        cx.stop.check()?;
        budget.charge(whole + held.len() as u64)?;
        let Ok(made) = draft.merge_faces_across(s, held, cx.doc) else {
            continue;
        };
        for &e in &made.removed {
            gone.insert(e);
            if let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(Edge::shape) {
                lines.push((made.survivor, Cut::over(curve.clone(), *interval)));
            }
        }
        took.push((made.absorbed, made.survivor));
        into.insert(made.absorbed, made.survivor);
    }
    cx.stop.check()?;
    // each ask's faces are followed through every merge
    budget.charge(whole + (asks.len() * took.len()) as u64)?;
    let mut floors: BTreeMap<FaceId, Vec<Cut>> = BTreeMap::new();
    for (mut face, cut) in lines {
        while let Some(&next) = into.get(&face) {
            budget.charge(1)?;
            face = next;
        }
        floors.entry(face).or_default().push(cut);
    }
    Ok(finished(draft, &took, asks, cx).map(|on| PutBack {
        on,
        floors: floors.into_iter().collect(),
        may_go: true,
    }))
}

/// The flat faces beside the edge `a`.
fn flat_floors(body: &Brep, a: EdgeId) -> Vec<FaceId> {
    body.edge(a)
        .into_iter()
        .flat_map(Edge::fins)
        .map(|x| x.face)
        .filter(|&f| {
            body.face(f)
                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
        })
        .collect()
}

/// Whether the outline `steps` is one circle, all of it in the `i`-th ask.
fn whole_circle(body: &Brep, i: usize, steps: &[Step]) -> bool {
    let circle = |s: &Step| match body.edge(s.edge)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } if s.ask == i => Some((*c, *interval)),
        _ => None,
    };
    let Some((of, _)) = steps.first().and_then(circle) else {
        return false;
    };
    let zone = body.resolution().zone().mm();
    let axis = Vec3::from(of.frame().z());
    let mut turned = 0.0;
    for s in steps {
        let Some((c, over)) = circle(s) else {
            return false;
        };
        let same = (c.frame().origin() - of.frame().origin()).length() <= zone
            && (c.radius().mm() - of.radius().mm()).abs() <= zone
            && Vec3::from(c.frame().z()).cross(axis).length() <= crate::fill_past_rim::SQUARE;
        if !same {
            return false;
        }
        turned += over.max() - over.min();
    }
    (turned - core::f64::consts::TAU).abs() * of.radius().mm() <= zone
}

/// How many edges the loops of `f` run along, each once a use: the work of reading them.
fn uses_of(body: &Brep, f: FaceId) -> u64 {
    body.face(f).map_or(0, |f| f.uses().count() as u64)
}

/// The splits of `f`'s surface among its edges ([`crate::split_support::splits_at`]), each once a use,
/// with the two faces it lies between.
fn splits_of(body: &Brep, f: FaceId) -> impl Iterator<Item = (Edge<'_>, [FaceId; 2])> {
    body.face(f)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .filter_map(move |u| {
            let e = body.edge(u.record().edge)?;
            let fins: Vec<Fin> = e.fins().collect();
            let &[a, b] = fins.as_slice() else {
                return None;
            };
            let surface = |f: FaceId| body.face(f).map(scx_brep::Face::surface);
            (a.face != b.face && a.sense != b.sense && surface(a.face)? == surface(b.face)?)
                .then_some((e, [a.face, b.face]))
        })
}

/// The ring between the circular edge `a` and the circle about its axis through `foot`, in the
/// edge's plane.
fn band_to(body: &Brep, a: EdgeId, foot: Point3) -> Option<Swath> {
    let edge = body.edge(a)?;
    let EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    } = edge.shape()
    else {
        return None;
    };
    let tol = body.resolution().zone().mm();
    let (centre, axis) = (c.frame().origin(), Vec3::from(c.frame().z()));
    let foot = foot - axis * (foot - centre).dot(axis);
    Swath::new(centre, axis, (edge.start().point(), foot), None, tol)
}

/// Whether the split `s`, a line or a circle in the band's plane, enters `band`; so taken where
/// it is another curve.
fn met(band: &Swath, s: Edge<'_>) -> bool {
    let EdgeShape::Curve { curve, interval } = s.shape() else {
        return false;
    };
    let [a, m, b] = [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
    let trace = match curve {
        Curve::Line(_) => match band.line(a, b) {
            Some(t) => t,
            None => return false,
        },
        Curve::Circle(c) => {
            let closed = s.start().id() == s.end().id();
            band.circle((c.frame().origin(), c.radius().mm()), [a, m, b], closed)
        }
        _ => return true,
    };
    !matches!(band.met(&trace), Rim::Clear)
}

#[cfg(test)]
mod tests;
