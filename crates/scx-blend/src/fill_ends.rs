// Written for solidcorex. Apache-2.0.
//! Row `PF10809`: a chamfer along a straight edge between two planes, mitred at both its ends
//! with chamfers of the other convexity (the concave edges through a window's wall, each
//! between the chamfers of the rim outside and of the rim inside).
//!
//! The chamfers at its ends run on over its flat until the three meet ([`crate::turn::curved_apex`],
//! `corner::mixed_ends`), so what they leave of it is shortest off its rails. As the size grows
//! the two ends come together there, while the rails are still apart: in a flat wall at a third
//! of its thickness. Past that the ends cross and no flat bounds a body.
//!
//! **The flat.** An edge split where it runs straight on has a blend face a piece, each on the
//! one plane and joined to the next ([`FaceEnd::Join`]), and they become one face only after the
//! insert. So a flat is followed from the one mitred end over its joins to the other
//! ([`Flats`]), and both reads of its clearance are of the whole of it.
//!
//! **The clearance.** On each line of the flat along the edge, the way from the one end's
//! boundary to the other's; the least over the lines between its rails decides, not the way between the two
//! apexes, which in a tapered wall lie on different lines. The boundaries are the ends' ribs, a
//! line by its two ends, any other read at [`STEPS`] steps and taken straight between them. The
//! least is exact for those straight pieces, up to rounding; how far a rib stands off its pieces is
//! not bounded here, so near contact the answer is an estimate. A clearance taken for too much is
//! left to the insert and its checks.
//!
//! Every scan here is paid for and can be stopped, a unit for [`BLOCK`] items ([`Meter`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::BlendAsk;
use crate::corner::{self, BlendOptions, CornerError};
use crate::geom::{BlendFace, FaceEnd, NetPlan};
use crate::insert::{InsertError, spend};
use crate::plan::{CornerKind, Plan};

/// The steps a rib that is no line is read at.
const STEPS: u32 = 256;

/// The items a scan here passes for one unit of the budget and one look at the stop.
const BLOCK: u32 = 64;

/// One end's boundary on the flat: runs of points, each its way across the edge and along it.
type Runs = Vec<Vec<[f64; 2]>>;

/// The room a size named keeps from the limit, in the edge's accuracies. The limit is read from
/// the solved ends, not from a bound on them as the fits the pin's margin
/// ([`crate::plan::FIT_MARGIN`]) stands for, so a hundredth of that will do.
const MARGIN: f64 = 10.0;

/// [`InsertError::TooLarge`] on the first such chamfer whose ends stand no more than `reach`
/// apart; `None` where there is none.
///
/// The limit is where the clearance is gone. It is the flat's length at size 0 and was read at the
/// size asked; where it would be gone if it closed evenly between them, as it does in a flat
/// wall, the ends are solved once more, and the limit is estimated off the parabola through the
/// three. The size named is smaller, that estimate less [`MARGIN`]: under
/// [`crate::NamedFit::Built`] the caller builds it before it names it, under
/// [`crate::NamedFit::Estimated`] it is named as it is, not built.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`], from the scans and the second solve;
/// any other refusal of that leaves the first estimate.
// perf: PF10809, a unit for 64 corners and faces, and for 64 points of each wall bevel's ends; a
// refusal pays one more plan and the solve of one flat's two corners
#[allow(clippy::too_many_arguments)]
pub(crate) fn meeting(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    all: &[Vec<BlendFace>],
    opts: &BlendOptions,
    [reach, res]: [Length; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<InsertError>, InsertError> {
    let mut met = None;
    for flat in flats(plan, all, None, budget, cx.stop)? {
        let Some((least, length)) = clearance(body, all, &flat, budget, cx.stop)? else {
            continue;
        };
        if least <= reach.mm() {
            met = Some((flat, least, length));
            break;
        }
    }
    let Some((flat, least, length)) = met else {
        return Ok(None);
    };
    let asked = |(chain, at): (usize, usize)| {
        let size = asks.get(plan.chains().get(chain)?.ask())?.size.scale().mm();
        Some((all.get(chain)?.get(at)?.lead(), size))
    };
    let Some((lead, size)) = asked(flat.first) else {
        return Ok(None);
    };
    let Some(edge) = body.edge(lead) else {
        return Ok(None);
    };
    let margin = MARGIN * crate::chain::accuracy(body, edge);
    let even = size * length / (length - least);
    let mut limit = even;
    if size - even > margin
        && let Some(again) = solved_at(
            body,
            asks,
            opts,
            flat.ends,
            even / size,
            [reach, res],
            budget,
            cx,
        )?
    {
        // length + p s + q s^2 through both readings
        let [a, b] = [(again - length) / even, (least - length) / size];
        let q = (b - a) / (size - even);
        let p = a - q * even;
        let root = 2.0 * length / ((p * p - 4.0 * q * length).sqrt() - p);
        if root > 0.0 && root < size {
            limit = root;
        }
    }
    Ok(Some(InsertError::too_large(
        lead,
        (limit - margin).max(0.0),
    )))
}

/// The clearance of the flat between the corners `ends` with every ask at `by` its size: all
/// planned and traced, those two corners solved, nothing built. `None` where that size is refused on the way.
#[allow(clippy::too_many_arguments)]
fn solved_at(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    ends: [VertexId; 2],
    by: f64,
    [reach, res]: [Length; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<f64>, InsertError> {
    let Some(asks) = scaled(asks, by, &mut Meter::new(budget, cx.stop))? else {
        return Ok(None);
    };
    let tolerance = cx.doc.resolution().approx();
    let Some(res) = Resolution::new(res) else {
        return Ok(None);
    };
    let reads = opts.reads(cx.settings.proofs);
    let plan = match crate::plan::plan_beside(
        body,
        &asks,
        &[],
        tolerance,
        budget,
        cx.stop,
        reads,
        cx.promotes(),
    ) {
        Ok(plan) => plan,
        Err(e) => return ended(InsertError::Plan(e)),
    };
    let nets = NetPlan {
        stations: &[],
        turned: &[],
        proofs: cx.settings.proofs,
        balls: &[],
        small_turns: opts.small_turns,
    };
    let mut all = Vec::with_capacity(plan.chains().len());
    for chain in 0..plan.chains().len() {
        let made = crate::geom::chain_faces(
            body, &plan, chain, tolerance, opts.fit, nets, budget, cx.stop,
        );
        match made {
            Ok((faces, _)) => all.push(faces),
            Err(cause) => return ended(InsertError::Geom { chain, cause }),
        }
    }
    let at = both_ends(&all, ends, &mut Meter::new(budget, cx.stop))?;
    for (vertex, at) in ends.into_iter().zip(&at) {
        let reach = reach.mm();
        let solved = if corner::are_plane(&all, at) {
            corner::apex_of_ends(body, &mut all, vertex, at, reach, res)
        } else {
            let stop = cx.stop;
            crate::turn::curved_apex_of_ends(
                body, &plan, &mut all, vertex, at, reach, res, budget, stop,
            )
        };
        match solved {
            Ok(()) => {}
            Err(CornerError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(CornerError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        }
    }
    let found = flats(&plan, &all, Some(ends), budget, cx.stop)?;
    let Some(flat) = found.first() else {
        return Ok(None);
    };
    let read = clearance(body, &all, flat, budget, cx.stop)?;
    Ok(read.map(|(least, _)| least))
}

/// `asks` at `by` their size; `None` where one has no one scale. All are scaled before any pick is
/// copied, and each ask and each pick is paid for.
fn scaled(
    asks: &[BlendAsk],
    by: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<BlendAsk>>, InsertError> {
    let mut out = Vec::new();
    for a in asks {
        meter.item()?;
        let Some(size) = corner::scaled_size(&a.size, by) else {
            return Ok(None);
        };
        out.push(BlendAsk {
            edges: Vec::new(),
            size,
            section: a.section,
        });
    }
    for (a, to) in asks.iter().zip(&mut out) {
        for &e in &a.edges {
            meter.item()?;
            to.edges.push(e);
        }
    }
    Ok(Some(out))
}

/// The ends left to the corner solve at each of `vertices` ([`corner::ends_at`]), in one pass.
fn both_ends(
    all: &[Vec<BlendFace>],
    vertices: [VertexId; 2],
    meter: &mut Meter<'_>,
) -> Result<[Vec<corner::At>; 2], InsertError> {
    let mut out = [Vec::new(), Vec::new()];
    for (c, faces) in all.iter().enumerate() {
        for (r, f) in faces.iter().enumerate() {
            meter.item()?;
            for (k, end) in f.ends.iter().enumerate() {
                let FaceEnd::Corner { vertex } = end else {
                    continue;
                };
                for (at, v) in out.iter_mut().zip(vertices) {
                    if *vertex == v {
                        at.push((c, r, k));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// A spent budget or a stop as itself; any other refusal as no reading.
fn ended(refused: InsertError) -> Result<Option<f64>, InsertError> {
    match refused.kind() {
        ErrorKind::Exhausted | ErrorKind::Cancelled => Err(refused),
        _ => Ok(None),
    }
}

/// A scan's pay: a unit and a look at the stop for each [`BLOCK`] items, the first at once.
struct Meter<'a> {
    left: u32,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl<'a> Meter<'a> {
    const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            left: 0,
            budget,
            stop,
        }
    }

    /// One item more.
    fn item(&mut self) -> Result<(), InsertError> {
        if self.left == 0 {
            spend(self.budget, self.stop)?;
            self.left = BLOCK;
        }
        self.left -= 1;
        Ok(())
    }
}

/// A face among the chains' faces: its chain and its place there.
type At = (usize, usize);

/// The bevel of one straight wall edge, however many pieces the edge is in: from one mitred end
/// over smooth joins to the other.
struct Flat {
    /// The corners it ends at, the lesser first.
    ends: [VertexId; 2],
    /// Its face at the first of them.
    first: At,
    /// Its mitred ends, as `ends`: the face and which end of it.
    mitres: [(At, usize); 2],
}

/// Every plane bevel of `all` mitred at both its ends at corners of both convexities, followed over
/// the joins of its pieces; of `only`, given the corners of one, that one alone.
fn flats(
    plan: &Plan,
    all: &[Vec<BlendFace>],
    only: Option<[VertexId; 2]>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Flat>, InsertError> {
    // one chain meets no other: no corner of both convexities, and nothing to scan
    if plan.chains().len() < 2 {
        return Ok(Vec::new());
    }
    let mut meter = Meter::new(budget, stop);
    let mut mixed = BTreeSet::new();
    for c in plan.corners() {
        meter.item()?;
        if c.kind() == (CornerKind::Meet { bend: None }) {
            mixed.insert(c.vertex());
        }
    }
    let mut out = Vec::new();
    if mixed.is_empty() {
        return Ok(out);
    }
    // the plane bevels' mitred ends, and their joins by vertex
    let mut starts: Vec<(VertexId, At, usize)> = Vec::new();
    let mut joins: BTreeMap<VertexId, Vec<(At, usize)>> = BTreeMap::new();
    for (c, faces) in all.iter().enumerate() {
        for (r, f) in faces.iter().enumerate() {
            meter.item()?;
            if !matches!(f.surface, Surface::Plane(_)) {
                continue;
            }
            for (k, end) in f.ends.iter().enumerate() {
                match end {
                    FaceEnd::Mitred { vertex, .. } if mixed.contains(vertex) => {
                        starts.push((*vertex, (c, r), k));
                    }
                    FaceEnd::Join { vertex, .. } => {
                        joins.entry(*vertex).or_default().push(((c, r), k));
                    }
                    _ => {}
                }
            }
        }
    }
    for (from, first, k) in starts {
        let (mut at, mut entered) = (first, k);
        let end = loop {
            meter.item()?;
            let leaves = 1 - entered;
            match all.get(at.0).and_then(|f| f.get(at.1)).map(|f| &f.ends) {
                Some(ends) => match ends.get(leaves) {
                    Some(FaceEnd::Mitred { vertex, .. }) if mixed.contains(vertex) => {
                        break Some((*vertex, at, leaves));
                    }
                    Some(FaceEnd::Join { vertex, .. }) => {
                        // the one other piece there; a ring of one piece joins itself
                        let next = joins.get(vertex).map(Vec::as_slice);
                        let Some(&[a, b]) = next else { break None };
                        let next = if a == (at, leaves) { b } else { a };
                        if next.0 == at {
                            break None;
                        }
                        (at, entered) = next;
                    }
                    _ => break None,
                },
                None => break None,
            }
        };
        // found from both its ends: kept from the lesser
        if let Some((to, last, leaves)) = end
            && from < to
            && only.is_none_or(|ends| ends == [from, to])
        {
            out.push(Flat {
                ends: [from, to],
                first,
                mitres: [(first, k), (last, leaves)],
            });
            if only.is_some() {
                break;
            }
        }
    }
    Ok(out)
}

/// The least clearance between the two ends of `flat` along its edge, below 0 where they have
/// crossed, and its length; `None` where it has none to read.
fn clearance(
    body: &Brep,
    all: &[Vec<BlendFace>],
    flat: &Flat,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, InsertError> {
    let face = |(c, r): At| all.get(c).and_then(|f| f.get(r));
    let Some(Surface::Plane(plane)) = face(flat.first).map(|f| &f.surface) else {
        return Ok(None);
    };
    let n = Vec3::from(plane.normal(Point2::new(0.0, 0.0)));
    let [Some(from), Some(to)] = flat.ends.map(|v| body.vertex(v)) else {
        return Ok(None);
    };
    let way = to.point() - from.point();
    let length = way.length();
    if length.is_nan() || length <= 0.0 {
        return Ok(None);
    }
    let along = way * (1.0 / length);
    let across = n.cross(along);
    let on = |p: Point3| {
        let d = p - from.point();
        [d.dot(across), d.dot(along)]
    };
    let mut meter = Meter::new(budget, stop);
    let mut ends = [Runs::new(), Runs::new()];
    for (runs, (at, k)) in ends.iter_mut().zip(flat.mitres) {
        let Some(FaceEnd::Mitred { ribs, .. }) = face(at).and_then(|f| f.ends.get(k)) else {
            return Ok(None);
        };
        for (_, rib) in ribs {
            let steps = if matches!(rib.curve, Curve::Line(_)) {
                1
            } else {
                STEPS
            };
            let step = rib.over.length() / f64::from(steps);
            let mut run = Vec::new();
            for k in 0..=steps {
                meter.item()?;
                let t = if k == steps {
                    rib.over.max()
                } else {
                    rib.over.min() + f64::from(k) * step
                };
                run.push(on(rib.curve.point(t)));
            }
            runs.push(run);
        }
    }
    let least = least_between(&ends, &mut meter)?;
    Ok(least.map(|least| (least, length)))
}

/// The least way along the edge from the first end's runs to the second's, over the lines both
/// cross; `None` where they share none. Both are straight between their points, so the least is on
/// the line of a point of one of them.
fn least_between(
    [near, far]: &[Runs; 2],
    meter: &mut Meter<'_>,
) -> Result<Option<f64>, InsertError> {
    let mut lines = Vec::new();
    for p in near.iter().chain(far).flatten() {
        meter.item()?;
        if p[0].is_finite() {
            lines.push(p[0]);
        }
    }
    lines.sort_unstable_by(f64::total_cmp);
    lines.dedup();
    let past = reached(near, &lines, f64::NEG_INFINITY, f64::max, meter)?;
    let before = reached(far, &lines, f64::INFINITY, f64::min, meter)?;
    let mut least = f64::INFINITY;
    for (p, b) in past.iter().zip(&before) {
        meter.item()?;
        // a line one of them does not cross is infinitely far
        least = least.min(b - p);
    }
    Ok(least.is_finite().then_some(least))
}

/// How far along the edge `runs` reach on each of the sorted `lines` across it, by `most` of their
/// crossings; `none` where they do not cross it. Each step of a run visits only the lines it covers.
fn reached(
    runs: &Runs,
    lines: &[f64],
    none: f64,
    most: fn(f64, f64) -> f64,
    meter: &mut Meter<'_>,
) -> Result<Vec<f64>, InsertError> {
    let mut out = vec![none; lines.len()];
    for w in runs.iter().flat_map(|r| r.windows(2)) {
        meter.item()?;
        let &[[xa, ya], [xb, yb]] = w else { continue };
        let (lo, hi) = (xa.min(xb), xa.max(xb));
        let first = lines.partition_point(|x| *x < lo);
        for (x, o) in lines.iter().zip(&mut out).skip(first) {
            if *x > hi {
                break;
            }
            meter.item()?;
            // at its ends the step's own points; one along the line, both
            if *x == xa {
                *o = most(*o, ya);
            }
            if *x == xb {
                *o = most(*o, yb);
            }
            if *x > lo && *x < hi {
                *o = most(*o, ya + (yb - ya) * ((x - xa) / (xb - xa)));
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_brep::EdgeId;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{Document, EdgeShape};
    use scx_num::frame::Frame;
    use scx_surface::blend::Section;

    use super::*;
    use crate::{Chamfer, Size};

    /// Runs `f` with a context of its own.
    fn with<T>(stop: &Stop, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace))
    }

    /// A wall 3 thick with a window 12 by 5, and the window's edges.
    fn window() -> (Brep, Vec<EdgeId>) {
        let clear = Stop::new();
        let block = |at: [f64; 3], size: [f64; 3]| {
            let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
            let frame = Frame::new(Point3::new(at[0], at[1], at[2]), z, x).unwrap();
            with(&clear, |cx| {
                scx_make::block(&frame, size.map(Length::from_mm), cx)
                    .unwrap()
                    .body
            })
        };
        let wall = block([-10.0, 0.0, -10.0], [20.0, 3.0, 20.0]);
        let hole = block([-6.0, -1.0, -2.5], [12.0, 5.0, 5.0]);
        let body = with(&clear, |cx| {
            scx_boolean::boolean(&wall, &hole, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let edges = body.edges().filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            p.x.abs() < 6.5 && p.z.abs() < 3.0
        });
        let edges: Vec<EdgeId> = edges.map(scx_brep::Edge::id).collect();
        assert_eq!(edges.len(), 12);
        (body, edges)
    }

    /// The window's edges, all to be chamfered `d`.
    fn ask(edges: Vec<EdgeId>, d: f64) -> BlendAsk {
        BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        }
    }

    /// The reach of a corner's ends and the resolution they are solved to, as the blend's.
    fn reaches(cx: &Cx<'_>) -> [Length; 2] {
        let tolerance = cx.doc.resolution().approx();
        [tolerance * 4.0, tolerance * 2.0]
    }

    /// The plan of `asks` and its faces, their corners not solved.
    fn traced(body: &Brep, asks: &[BlendAsk], cx: &Cx<'_>) -> (Plan, Vec<Vec<BlendFace>>) {
        let (clear, opts) = (Stop::new(), BlendOptions::default());
        let mut free = Budget::unlimited();
        let tolerance = cx.doc.resolution().approx();
        let plan = crate::plan::plan(body, asks, tolerance, &mut free, &clear).unwrap();
        let nets = NetPlan {
            stations: &[],
            turned: &[],
            proofs: cx.settings.proofs,
            balls: &[],
            small_turns: opts.small_turns,
        };
        let all = (0..plan.chains().len())
            .map(|c| {
                crate::geom::chain_faces(
                    body, &plan, c, tolerance, opts.fit, nets, &mut free, &clear,
                )
                .unwrap()
                .0
            })
            .collect();
        (plan, all)
    }

    /// `all` with every corner of `plan` solved.
    fn solve(body: &Brep, plan: &Plan, all: &mut [Vec<BlendFace>], cx: &Cx<'_>) {
        let [reach, res] = reaches(cx).map(Length::mm);
        let res = Resolution::new(Length::from_mm(res)).unwrap();
        for c in plan.corners() {
            corner::apex(body, all, c.vertex(), reach, res).unwrap();
        }
    }

    /// [`meeting`] on the window chamfered `d`, its corners solved, under `limit` units; with the
    /// units used.
    fn met(d: f64, limit: u64, stop: &Stop) -> (Result<Option<InsertError>, InsertError>, u64) {
        let (body, edges) = window();
        let (asks, opts) = ([ask(edges, d)], BlendOptions::default());
        with(stop, |cx| {
            let (plan, mut all) = traced(&body, &asks, cx);
            solve(&body, &plan, &mut all, cx);
            let mut budget = Budget::new(limit);
            let to = reaches(cx);
            let out = meeting(&body, &plan, &asks, &all, &opts, to, &mut budget, cx);
            (out, budget.used())
        })
    }

    /// The second reading alone: what it reads, that a grant spent anywhere in it ends it, and that
    /// a request of many picks is paid for, and a stop heard, before the request is copied.
    #[test]
    fn the_second_reading_pays_for_its_preparation() {
        let (body, edges) = window();
        let opts = BlendOptions::default();
        let clear = Stop::new();
        let one = [ask(edges.clone(), 1.0)];
        let ends = with(&clear, |cx| {
            let (plan, mut all) = traced(&body, &one, cx);
            solve(&body, &plan, &mut all, cx);
            let found = flats(&plan, &all, None, &mut Budget::unlimited(), &clear).unwrap();
            // the eight rims' bevels end at the same corners; one of the four through the wall
            assert_eq!(found.len(), 12);
            let mut ends = found.iter().map(|f| f.ends);
            ends.find(|e| {
                let [p, q] = e.map(|v| body.vertex(v).unwrap().point());
                (p.y - q.y).abs() > 1.0
            })
            .unwrap()
        });
        let read = |asks: &[BlendAsk], limit: u64, stop: &Stop| {
            with(stop, |cx| {
                let mut budget = Budget::new(limit);
                let to = reaches(cx);
                let out = solved_at(&body, asks, &opts, ends, 0.9, to, &mut budget, cx);
                (out, budget.used())
            })
        };
        // the wall is 3 thick and each end 1.5 of the size deep
        let (out, used) = read(&one, u64::MAX, &clear);
        let least = out.unwrap().unwrap();
        assert!((least - 0.3).abs() < 1e-9, "{least}");
        for k in 0..32 {
            let limit = used * k / 32;
            let (out, _) = read(&one, limit, &clear);
            assert!(
                matches!(&out, Err(e) if e.kind() == ErrorKind::Exhausted),
                "{limit} of {used}: {out:?}"
            );
        }
        // the copy of 10,000 picks takes 157 units: a grant of 100 ends inside it
        let many = [ask(
            edges.iter().copied().cycle().take(10_000).collect(),
            1.0,
        )];
        let (out, used) = read(&many, 100, &clear);
        assert!(matches!(out, Err(InsertError::Exhausted(_))), "{out:?}");
        assert_eq!(used, 101);
        let stop = Stop::new();
        stop.set();
        let (out, used) = read(&many, u64::MAX, &stop);
        assert!(matches!(out, Err(InsertError::Stopped)), "{out:?}");
        assert_eq!(used, 0);
    }

    /// Among 10,000 other faces both corners' ends are found in one paid pass, as
    /// [`corner::ends_at`] finds each.
    #[test]
    fn both_corners_ends_are_found_in_one_paid_pass() {
        let (body, edges) = window();
        let clear = Stop::new();
        with(&clear, |cx| {
            let (plan, mut all) = traced(&body, &[ask(edges, 0.9)], cx);
            let ends = [0, 1].map(|k| plan.corners()[k].vertex());
            let mut other = all[0][0].clone();
            for end in &mut other.ends {
                *end = FaceEnd::Corner {
                    vertex: plan.corners()[2].vertex(),
                };
            }
            let faces = all.iter().map(Vec::len).sum::<usize>() + 10_000;
            all.push(vec![other; 10_000]);
            let mut budget = Budget::unlimited();
            let at = both_ends(&all, ends, &mut Meter::new(&mut budget, &clear)).unwrap();
            for (at, v) in at.iter().zip(ends) {
                assert_eq!(at.len(), 3);
                assert_eq!(*at, corner::ends_at(&all, v));
            }
            let used = u64::try_from(faces.div_ceil(64)).unwrap();
            assert_eq!(budget.used(), used);
            let mut short = Budget::new(used - 1);
            let out = both_ends(&all, ends, &mut Meter::new(&mut short, &clear));
            assert!(matches!(out, Err(InsertError::Exhausted(_))));
            let stop = Stop::new();
            stop.set();
            let out = both_ends(&all, ends, &mut Meter::new(&mut budget, &stop));
            assert!(matches!(out, Err(InsertError::Stopped)));
        });
    }

    /// Where the ends keep clear, where they meet, and past that, where they are solved once more:
    /// a grant short of what the reading takes is refused as spent, and a stop is heard.
    #[test]
    fn a_short_grant_and_a_stop_end_the_reading() {
        for (d, meets) in [(0.9, false), (1.0, true), (1.1, true)] {
            let clear = Stop::new();
            let (out, used) = met(d, u64::MAX, &clear);
            assert_eq!(
                matches!(out, Ok(Some(InsertError::TooLarge { .. }))),
                meets,
                "{d}: {out:?}"
            );
            assert!(meets || matches!(out, Ok(None)), "{d}: {out:?}");
            // a unit at least for the faces, and one for the points
            assert!(used >= 2, "{d}: {used}");
            for limit in [0, 1, used / 2, used - 1] {
                let (out, _) = met(d, limit, &clear);
                assert!(
                    matches!(&out, Err(e) if e.kind() == ErrorKind::Exhausted),
                    "{d} {limit} of {used}: {out:?}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let (out, _) = met(d, u64::MAX, &stop);
            assert!(matches!(out, Err(InsertError::Stopped)), "{d}: {out:?}");
        }
    }

    /// Two bent ends whose steps fall on different lines: the least clearance is on a line of
    /// one of them, and the pay grows with the points, not with their square.
    #[test]
    fn the_least_clearance_is_paid_for_by_the_point() {
        let stop = Stop::new();
        let bent = |n: u32, foot: f64, tip: f64| -> Runs {
            let at = |k: u32| {
                let x = f64::from(k) / f64::from(n);
                [x, foot + (tip - foot) * (1.0 - (2.0 * x - 1.0).abs())]
            };
            vec![(0..=n).map(at).collect()]
        };
        let mut used = Vec::new();
        for n in [500, 1000] {
            let mut budget = Budget::unlimited();
            let ends = [bent(n, 0.0, 1.0), bent(n + 2, 3.0, 1.5)];
            let mut meter = Meter::new(&mut budget, &stop);
            let least = least_between(&ends, &mut meter).unwrap().unwrap();
            assert!((least - 0.5).abs() < 1e-12, "{least}");
            used.push(budget.used());
        }
        assert!(used[1] < 3 * used[0], "{used:?}");
        // ends that share no line have no clearance to read
        let mut budget = Budget::unlimited();
        let apart = [
            vec![vec![[0.0, 0.0], [1.0, 0.0]]],
            vec![vec![[2.0, 0.0], [3.0, 0.0]]],
        ];
        let least = least_between(&apart, &mut Meter::new(&mut budget, &stop)).unwrap();
        assert_eq!(least, None);
    }
}
