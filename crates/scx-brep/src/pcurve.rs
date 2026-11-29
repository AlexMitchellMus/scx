// Written for solidcorex. Apache-2.0.
//! The exact pcurve writer (research 63 §6.5 BR5, §6.11): each use of a face gets the
//! closed-form pcurve [`pcurve_of`] gives its edge's curve on the face's surface, moved by
//! whole periods into the window its loop needs, and each collapsed edge at a pole the
//! pole's segment in uv. Where no closed form exists the writer refuses by name,
//! [`PcurveWriteError::NeedsFit`]: fitting is the fitted writer's (BR9), not this one's.
//!
//! What it writes is exact, so every use's `bound` is `None` (63 §6.2: exact kinds carry
//! no record and no proof). The one exception is [`Draft::write_pcurves_projecting`]'s
//! (research 74 §40): a use whose curve stands near the surface but not on it gets its
//! projection's pcurve, and its bound records the certified gap that leaves. Exact here means within the body's resolution: `pcurve_of`'s
//! lifting check runs at the approximation tolerance, half the zone, so the check's
//! sampling (9 parameters; a sinusoidal miss between two of them is at most
//! `1 / cos(pi / 8)` of the larger sampled one) still leaves the pcurve within the zone
//! everywhere.
//!
//! The rules it keeps (07 §3 rule 5, 63 §6.7, the checks of [`finish`](crate::finish)):
//!
//! - **Periods.** A loop's first use with a curve keeps `pcurve_of`'s base window; each
//!   next one is moved by the whole periods that close the gap to the use before. What a
//!   whole period cannot close (beyond the two ends' budgets, taken to uv by the surface's
//!   speed) is refused, [`PcurveWriteError::PoleNeedsEdge`] where the joint is at a pole
//!   and [`PcurveWriteError::LoopOpen`] elsewhere. A loop that comes back a whole period
//!   away winds round the surface and needs a seam edge, [`PcurveWriteError::Winds`].
//! - **Poles.** A collapsed edge whose vertex is a pole of the surface (a sphere's two, a
//!   cone's apex, a horn torus's touch on its axis) gets the segment along `u` at the pole's `v` from where the loop
//!   arrives to where it leaves, over `[0, 1]`, in the direction that keeps the face on
//!   the left: toward `-u` when the face lies below the `v` the loop arrives at, `+u` above. Its length
//!   is moved by whole periods into `(0, period]`, a zero gap being a whole turn. A pcurve
//!   never runs along a pole's line itself (no dog-leg) and never passes a pole inside a
//!   use (`pcurve_of` refuses a meridian across one, [`PcurveWriteError::CrossesPole`]).
//!   A collapsed edge elsewhere is the point where the loop stands.
//! - **Inner loops.** Each loop after the first is moved by whole periods so its centre is
//!   nearest the first loop's.

use core::fmt;
use std::sync::Arc;

use scx_curve::{AngleAxis, AngleLine2, AngleWave2, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::domain::UvDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{
    Aim, Bracket, GapError, PcurveError, Pole, Short, Surface, pcurve_edge_gap, pcurve_of,
    pcurve_of_projection,
};

use crate::document::Document;
use crate::draft::Draft;
use crate::error::Absent;
use crate::id::{EdgeId, FaceId};
use crate::record::{EdgeShape, EdgeUse, LoopRecord, UseGeom};

/// Why the writer gave no pcurves. Nothing is written when it errs.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PcurveWriteError {
    /// The draft holds no such face or edge.
    Absent(Absent),
    /// The edge's curve is not attached yet.
    Pending {
        /// The edge.
        edge: EdgeId,
    },
    /// The edge's curve lies on the surface but has no exact pcurve there (no closed form
    /// for the pair, or a near configuration the closed form misses, or a curve within
    /// the edge's reach of the surface but not within the approximation tolerance): it
    /// needs a fitted one (BR9).
    NeedsFit {
        /// The edge.
        edge: EdgeId,
    },
    /// The edge's curve leaves the surface: at its parameter `at`, the farthest sample, it is
    /// `miss` (mm) from it, beyond the edge's reach.
    OffSurface {
        /// The edge.
        edge: EdgeId,
        /// The curve's parameter.
        at: f64,
        /// The distance from the surface, in mm.
        miss: f64,
    },
    /// A sphere's meridian passes a pole at `at` inside the edge: split the edge there.
    CrossesPole {
        /// The edge.
        edge: EdgeId,
        /// The curve's parameter at the pole.
        at: f64,
    },
    /// `pcurve_of` refused the edge's arguments (an interval of no length).
    Pcurve {
        /// The edge.
        edge: EdgeId,
        /// Its cause.
        cause: PcurveError,
    },
    /// Use `at` of loop `lp` does not start where the use before it ends, by `gap` in uv,
    /// and no whole period closes it.
    LoopOpen {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
        /// The gap left, in uv (the larger coordinate).
        gap: f64,
    },
    /// Use `at` of loop `lp` meets the use before it at a pole across the pole's line: the
    /// loop needs a collapsed edge there (a pole is a vertex with a collapsed edge).
    PoleNeedsEdge {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
    },
    /// Loop `lp` comes back a whole period from where it starts: it winds round the
    /// surface and needs a seam edge.
    Winds {
        /// The loop.
        lp: usize,
    },
    /// Loop `lp` has no use with a curve, so nothing places it in uv.
    NoCurveUse {
        /// The loop.
        lp: usize,
    },
    /// Use `at` of loop `lp` is a collapsed edge after another one: the writer gives one
    /// pole segment per joint.
    CollapsedRun {
        /// The loop.
        lp: usize,
        /// The use.
        at: usize,
    },
    /// The gap a projected pcurve leaves from its edge's curve has no finite certified
    /// bound ([`Draft::write_pcurves_projecting`]): the search was stopped, or ended with
    /// nothing proved, or the geometry cannot be enclosed.
    Gap {
        /// The edge.
        edge: EdgeId,
        /// Its cause.
        cause: GapError,
    },
}

impl PcurveWriteError {
    /// [`ErrorKind::Unsupported`] for what a fitted or a further writer would give
    /// ([`Self::NeedsFit`], [`Self::NoCurveUse`], [`Self::CollapsedRun`]), and for a
    /// pcurve cause of that kind; [`ErrorKind::Refused`] for the rest, which the caller
    /// fixes in the topology (split, add a seam or a pole edge) or the geometry.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NeedsFit { .. } | Self::NoCurveUse { .. } | Self::CollapsedRun { .. } => {
                ErrorKind::Unsupported
            }
            Self::Pcurve { cause, .. } => cause.kind(),
            Self::Gap { cause, .. } => cause.kind(),
            Self::Absent(_)
            | Self::Pending { .. }
            | Self::OffSurface { .. }
            | Self::CrossesPole { .. }
            | Self::LoopOpen { .. }
            | Self::PoleNeedsEdge { .. }
            | Self::Winds { .. } => ErrorKind::Refused,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Absent(a) => a.name(),
            Self::Pending { .. } => "pcurve_edge_pending",
            Self::NeedsFit { .. } => "pcurve_needs_fit",
            Self::OffSurface { .. } => "pcurve_off_surface",
            Self::CrossesPole { .. } => "pcurve_crosses_pole",
            Self::Pcurve { cause, .. } => cause.name(),
            Self::LoopOpen { .. } => "pcurve_loop_open",
            Self::PoleNeedsEdge { .. } => "pcurve_pole_needs_edge",
            Self::Winds { .. } => "pcurve_loop_winds",
            Self::NoCurveUse { .. } => "pcurve_no_curve_use",
            Self::CollapsedRun { .. } => "pcurve_collapsed_run",
            Self::Gap { .. } => "pcurve_gap_unbounded",
        }
    }
}

impl fmt::Display for PcurveWriteError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Absent(a) => write!(f, "{a}"),
            Self::Pending { edge } => write!(f, "edge {edge} has no curve yet"),
            Self::NeedsFit { edge } => {
                write!(f, "edge {edge} has no exact pcurve: it needs a fitted one")
            }
            Self::OffSurface { edge, at, miss } => write!(
                f,
                "edge {edge} leaves the surface: {miss} mm from it at {at}"
            ),
            Self::CrossesPole { edge, at } => {
                write!(f, "edge {edge} crosses a pole at {at}: split it there")
            }
            Self::Pcurve { edge, cause } => write!(f, "edge {edge}: {cause}"),
            Self::LoopOpen { lp, at, gap } => write!(
                f,
                "loop {lp}: use {at} starts {gap} in uv from where the use before ends"
            ),
            Self::PoleNeedsEdge { lp, at } => write!(
                f,
                "loop {lp}: use {at} meets the use before across a pole: add a collapsed edge"
            ),
            Self::Winds { lp } => {
                write!(f, "loop {lp} winds round the surface: add a seam edge")
            }
            Self::NoCurveUse { lp } => write!(f, "loop {lp} has no use with a curve"),
            Self::CollapsedRun { lp, at } => {
                write!(f, "loop {lp}: use {at} is a second collapsed edge in a row")
            }
            Self::Gap { edge, cause } => write!(
                f,
                "edge {edge}: the gap of its projected pcurve has no certified bound: {cause}"
            ),
        }
    }
}

impl core::error::Error for PcurveWriteError {}

impl From<Absent> for PcurveWriteError {
    fn from(a: Absent) -> Self {
        Self::Absent(a)
    }
}

impl Draft {
    /// The loop records of a face on `surface` whose loops run through `loops`' edges in
    /// their senses (the first loop the outer one), every use given its exact pcurve as
    /// the [module](self) says, every `bound` `None`. For [`Draft::add_face`].
    ///
    /// # Errors
    ///
    /// [`PcurveWriteError`]: an edge the draft does not hold or whose curve is pending, an
    /// edge with no exact pcurve ([`PcurveWriteError::NeedsFit`], Unsupported) or off the
    /// surface, and a loop the rules cannot place in uv.
    pub fn exact_loops(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        doc: &Document,
    ) -> Result<Vec<LoopRecord>, PcurveWriteError> {
        let res = doc.resolution();
        let out = loops
            .iter()
            .enumerate()
            .map(|(lp, uses)| self.loop_uses(surface, lp, uses, res, None))
            .collect::<Result<Vec<_>, _>>()?;
        placed(surface, out)
    }

    /// One loop of a face on `surface` through `uses`' edges in their senses, written
    /// alone: as [`Draft::exact_loops`] writes it as a face's only loop, with the centre
    /// [`placed`] needs to set it among the face's other loops. So `exact_loops` of some
    /// loops is `placed` of each one's `exact_loop`, and a caller that needs each loop
    /// alone first (to sort loops into faces) writes each once.
    ///
    /// # Errors
    ///
    /// As [`Draft::exact_loops`] for one loop.
    pub fn exact_loop(
        &self,
        surface: &Surface,
        uses: &[(EdgeId, Sense)],
        doc: &Document,
    ) -> Result<ExactLoop, PcurveWriteError> {
        self.loop_uses(surface, 0, uses, doc.resolution(), None)
    }

    /// Writes every use of `face` with its exact pcurve from its edge, as
    /// [`Draft::exact_loops`] gives for the face's own surface, edges and senses; the
    /// uses' edges and senses, and so the fins, stay as they are. All or nothing.
    ///
    /// # Errors
    ///
    /// [`PcurveWriteError::Absent`] for a face the draft does not hold; otherwise as
    /// [`Draft::exact_loops`]. The face is unchanged on error.
    pub fn write_pcurves(&mut self, face: FaceId, doc: &Document) -> Result<(), PcurveWriteError> {
        let view = self.face(face).ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        let surface = view.surface().clone();
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let written = self.exact_loops(&surface, &loops, doc)?;
        // Through `edit_face`, so a loop written as it was keeps its boxes; the fins have
        // nothing to follow, the edges and senses being the same.
        self.edit_face(face, |rec| {
            for (l, w) in rec.loops.iter_mut().zip(written) {
                for (u, w) in l.uses.iter_mut().zip(w.uses) {
                    u.geom = w.geom;
                    u.bound = None;
                }
            }
        })
        .ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        Ok(())
    }

    /// Writes every use of `face` as [`Draft::write_pcurves`] does, except a use whose
    /// edge's curve has no exact pcurve on the face's surface but stands within `within`
    /// of it: that one gets the pcurve of the curve's closest-point projection onto the
    /// surface ([`pcurve_of_projection`]), and its bound records the certified gap the
    /// pcurve's image leaves from the curve, `|S(p(t)) - C(t)|` (the claim
    /// [`Claim::PcurveOnSurface`], by interval search, to a width of `1/64` of the zone).
    /// The face's geometry is not moved. Each such use is returned with its gap, in loop
    /// order; every other use is exact, its bound `None`, except one written again to the
    /// same bits, of an edge whose curve is the same bits, which keeps its certified bound
    /// and is not searched or returned again. A caller that proved the curve
    /// within `within` of the face (a stitch's coincidence) names that distance; whether a
    /// gap past the edge's reach is a raise is the caller's to say. All or nothing.
    ///
    /// A seam whose two exact pcurves, iso lines, would leave the face spanning more than
    /// a period (a surface's axis put slightly off the seam's line) is written as one iso
    /// line pair where the uses joining it stand. The pair is the seam's pcurves only to
    /// within a gap, so each of its two uses is certified and returned as a projected use is.
    ///
    /// The search runs on `budget`: one that runs out, or meets the precision floor, still
    /// leaves a certified bracket, and its upper end is what is recorded.
    ///
    /// # Errors
    ///
    /// As [`Draft::write_pcurves`], and [`PcurveWriteError::Gap`] where a projected use's
    /// gap has no finite certified bound (`stop` set, nothing proved, or a geometry the
    /// search cannot enclose). The face is unchanged on error.
    pub fn write_pcurves_projecting(
        &mut self,
        face: FaceId,
        doc: &Document,
        within: Length,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Projected>, PcurveWriteError> {
        let view = self.face(face).ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        let surface = view.surface().clone();
        let loops: Vec<Vec<(EdgeId, Sense)>> = view
            .record()
            .loops
            .iter()
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        // A use written again to the same bits, of an edge whose curve is the same bits,
        // keeps its certified bound: the gap is of the same curves.
        let before: Vec<Vec<Option<Bounded>>> = view
            .record()
            .loops
            .iter()
            .map(|l| {
                l.uses
                    .iter()
                    .map(|u| {
                        let b = u.bound.clone()?;
                        let Some(EdgeShape::Curve { curve, .. }) =
                            self.edge(u.edge).and_then(super::view::Edge::shape)
                        else {
                            return None;
                        };
                        Some((u.edge, curve.clone(), u.geom.clone(), b))
                    })
                    .collect()
            })
            .collect();
        let res = doc.resolution();
        let mut flags = Vec::with_capacity(loops.len());
        let mut alone = Vec::with_capacity(loops.len());
        for (lp, uses) in loops.iter().enumerate() {
            let mut l = self.loop_uses(&surface, lp, uses, res, Some(within.mm()))?;
            flags.push(core::mem::take(&mut l.projected));
            alone.push(l);
        }
        let mut written = placed(&surface, alone)?;
        for (lp, i) in seam_pair(&surface, &mut written) {
            if let Some(f) = flags.get_mut(lp).and_then(|f| f.get_mut(i)) {
                *f = true;
            }
        }
        let width = res.zone().mm() / 64.0;
        let mut out = Vec::new();
        let mut bounds: Vec<Vec<Option<Arc<Recorded>>>> = Vec::with_capacity(written.len());
        for ((l, flags), was) in written.iter().zip(&flags).zip(&before) {
            let mut lb = Vec::with_capacity(l.uses.len());
            for (i, (u, &projected)) in l.uses.iter().zip(flags).enumerate() {
                let (
                    true,
                    UseGeom::Pcurve {
                        curve: pc,
                        interval,
                    },
                ) = (projected, &u.geom)
                else {
                    lb.push(None);
                    continue;
                };
                let edge = u.edge;
                let Some(EdgeShape::Curve { curve, .. }) =
                    self.edge(edge).and_then(super::view::Edge::shape)
                else {
                    return Err(PcurveWriteError::Pending { edge });
                };
                if let Some(Some((e, c, g, b))) = was.get(i)
                    && *e == edge
                    && c == curve
                    && *g == u.geom
                {
                    lb.push(Some(Arc::clone(b)));
                    continue;
                }
                let gap = certified_gap(&surface, pc, curve, interval, width, budget, stop)
                    .map_err(|cause| PcurveWriteError::Gap { edge, cause })?;
                let bound = Length::from_mm(gap.upper());
                let acc = Accuracy::new(bound).ok_or(PcurveWriteError::Gap {
                    edge,
                    cause: GapError::NotFinite,
                })?;
                lb.push(Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Certified(Cert {
                        claim: Claim::PcurveOnSurface,
                        bound,
                        method: Method::Interval,
                        reads: Reads::NONE,
                    }),
                })));
                out.push(Projected { edge, gap });
            }
            bounds.push(lb);
        }
        self.edit_face(face, |rec| {
            for ((l, w), b) in rec.loops.iter_mut().zip(written).zip(bounds) {
                for ((u, w), b) in l.uses.iter_mut().zip(w.uses).zip(b) {
                    u.geom = w.geom;
                    u.bound = b;
                }
            }
        })
        .ok_or_else(|| Absent {
            entity: face.into(),
        })?;
        Ok(out)
    }

    /// Loop `lp`'s uses, and the centre of their starts in uv; with `project`, a use with
    /// no exact pcurve whose curve stands within that distance (mm) of the surface is
    /// given its projection's, and marked.
    fn loop_uses(
        &self,
        surface: &Surface,
        lp: usize,
        uses: &[(EdgeId, Sense)],
        res: Resolution,
        project: Option<f64>,
    ) -> Result<ExactLoop, PcurveWriteError> {
        let zone = res.zone().mm();
        let domain = surface.domain();
        let periods = [domain.u.period(), domain.v.period()];
        let items = uses
            .iter()
            .map(|&(edge, sense)| self.item(surface, edge, sense, res, project))
            .collect::<Result<Vec<_>, _>>()?;
        let n = items.len();
        let first = items
            .iter()
            .position(|i| matches!(i.kind, Kind::Curve { .. }))
            .ok_or(PcurveWriteError::NoCurveUse { lp })?;
        let mut placed: Vec<Option<(UseGeom, [Point2; 2])>> = vec![None; n];
        // Where the loop stands, the budget of the end that stands there, and the `v` of
        // the last pcurve's middle (which side of a pole the face lies on).
        let mut at: Option<(Point2, f64)> = None;
        let mut side_v = 0.0;
        for j in 0..n {
            let k = (first + j) % n;
            let Some(item) = items.get(k) else { continue };
            let geom = match &item.kind {
                Kind::Curve { pc, interval, .. } => {
                    let mut pc = pc.clone();
                    let [start, _] = use_ends(&pc, *interval, item.sense);
                    if let Some((end, budget)) = at {
                        let m = whole(end - start, periods);
                        if m != [0.0, 0.0] {
                            pc = shifted(&pc, m, periods)
                                .ok_or(PcurveWriteError::NeedsFit { edge: item.edge })?;
                        }
                        let [start, _] = use_ends(&pc, *interval, item.sense);
                        joint(surface, end, start, budget + item.start_budget, lp, k)?;
                    }
                    let ends = use_ends(&pc, *interval, item.sense);
                    side_v = pc.point(0.5 * (interval.min() + interval.max())).y;
                    at = Some((ends[1], item.end_budget));
                    (
                        UseGeom::Pcurve {
                            curve: pc,
                            interval: *interval,
                        },
                        ends,
                    )
                }
                Kind::Collapsed { pole } => {
                    let Some((start, _)) = at else {
                        return Err(PcurveWriteError::NoCurveUse { lp });
                    };
                    let next = (k + 1) % n;
                    let target = match (items.get(next).map(|i| &i.kind), placed.get(next)) {
                        (_, Some(Some((_, [s, _])))) => *s,
                        (Some(Kind::Curve { pc, interval, .. }), _) => {
                            let nx = items.get(next).map_or(Sense::Forward, |i| i.sense);
                            use_ends(pc, *interval, nx)[0]
                        }
                        _ => return Err(PcurveWriteError::CollapsedRun { lp, at: next }),
                    };
                    // The loop then stands at this use's end, with its budget, as `finish`
                    // measures the next joint.
                    if let (Some(_), Some(period)) = (pole, periods[0]) {
                        // Which side of the pole's line the face is on, against the `v` the
                        // loop arrives at: the pole's own, or a period from it where `v` is
                        // periodic (a horn torus's).
                        let sign = if side_v < start.y { -1.0 } else { 1.0 };
                        let du = toward(target.x - start.x, period, sign);
                        let end = start + Vec2::new(du, 0.0);
                        at = Some((end, item.end_budget));
                        (
                            pole_segment(start, end, item.sense, item.edge)?,
                            [start, end],
                        )
                    } else {
                        at = Some((start, item.end_budget));
                        (UseGeom::Point(start), [start, start])
                    }
                }
            };
            if let Some(slot) = placed.get_mut(k) {
                *slot = Some(geom);
            }
        }
        // The loop closes: the last end back at the first start, within no whole period.
        let first_start = placed
            .get(first)
            .and_then(|p| p.as_ref())
            .map(|(_, [s, _])| *s);
        if let (Some((end, budget)), Some(start)) = (at, first_start) {
            if whole(end - start, periods) != [0.0, 0.0] {
                return Err(PcurveWriteError::Winds { lp });
            }
            let b = items.get(first).map_or(zone, |i| i.start_budget);
            joint(surface, end, start, budget + b, lp, first)?;
        }
        let mut sum = Vec2::ZERO;
        let mut out = Vec::with_capacity(n);
        let mut projected = Vec::with_capacity(n);
        for (item, p) in items.iter().zip(placed) {
            let Some((geom, [s, _])) = p else { continue };
            sum += Vec2::new(s.x, s.y);
            out.push(EdgeUse::new(item.edge, item.sense, geom));
            projected.push(matches!(
                item.kind,
                Kind::Curve {
                    projected: true,
                    ..
                }
            ));
        }
        let centre = Point2::new(sum.x / n as f64, sum.y / n as f64);
        Ok(ExactLoop {
            record: LoopRecord::new(out),
            centre,
            projected,
        })
    }

    /// One use's edge, resolved: its raw pcurve or its pole, and its ends' budgets.
    fn item(
        &self,
        surface: &Surface,
        edge: EdgeId,
        sense: Sense,
        res: Resolution,
        project: Option<f64>,
    ) -> Result<Item, PcurveWriteError> {
        let zone = res.zone().mm();
        let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
        let view = self.edge(edge).ok_or_else(|| Absent {
            entity: edge.into(),
        })?;
        let shape = view.shape().ok_or(PcurveWriteError::Pending { edge })?;
        let re = reach(view.accuracy());
        let vertex = |v: Option<crate::view::Vertex<'_, crate::view::Drafting<'_>>>| {
            v.map(|v| (v.point(), reach(v.accuracy())))
        };
        let ends = match sense {
            Sense::Forward => [vertex(view.start()), vertex(view.end())],
            Sense::Reversed => [vertex(view.end()), vertex(view.start())],
        };
        // The use's own bound is `None`: its reach is the zone.
        let budget = |e: &Option<(Point3, f64)>| zone + re + e.map_or(0.0, |(_, rv)| rv);
        let (start_budget, end_budget) = (budget(&ends[0]), budget(&ends[1]));
        let kind = match shape {
            EdgeShape::Curve { curve, interval } => {
                let interval = *interval;
                let exact = pcurve_of(curve, surface, interval, res);
                let (pc, projected) = match (exact, project) {
                    (Ok(pc), _) => (pc, false),
                    (
                        Err(
                            PcurveError::NoClosedForm { .. }
                            | PcurveError::Inexact { .. }
                            | PcurveError::NotOnSurface { .. },
                        ),
                        Some(within),
                    ) => {
                        let within = Length::from_mm(within);
                        let pc = pcurve_of_projection(curve, surface, interval, res, within)
                            .map_err(|cause| refusal(edge, cause, re))?;
                        (pc, true)
                    }
                    (Err(cause), _) => return Err(refusal(edge, cause, re)),
                };
                Kind::Curve {
                    pc,
                    interval,
                    projected,
                }
            }
            EdgeShape::Collapsed => {
                let pole = ends[0].and_then(|(p, rv)| {
                    poles(surface)
                        .into_iter()
                        .flatten()
                        .find(|pole| (pole.point - p).length() <= zone + re + rv)
                });
                Kind::Collapsed { pole }
            }
        };
        Ok(Item {
            edge,
            sense,
            kind,
            start_budget,
            end_budget,
        })
    }
}

/// A use as the writer resolved it.
struct Item {
    edge: EdgeId,
    sense: Sense,
    kind: Kind,
    /// The 3-D budget of the use's start and of its end: its own reach (the zone), its
    /// edge's and its vertex's.
    start_budget: f64,
    end_budget: f64,
}

enum Kind {
    /// An edge with a curve: its pcurve as `pcurve_of` gives it, in the base window, or
    /// (`projected`) as `pcurve_of_projection` does.
    Curve {
        pc: Curve2,
        interval: Extent1d,
        projected: bool,
    },
    /// A collapsed edge, at `pole` when its vertex is one of the surface's.
    Collapsed { pole: Option<Pole> },
}

/// The writer's refusal for a pcurve cause on `edge`, whose reach is `re`: a curve near
/// the surface (within `re`) with no exact pcurve needs a fitted one; one farther leaves it.
fn refusal(edge: EdgeId, cause: PcurveError, re: f64) -> PcurveWriteError {
    match cause {
        PcurveError::NoClosedForm { .. } | PcurveError::Inexact { .. } => {
            PcurveWriteError::NeedsFit { edge }
        }
        PcurveError::NotOnSurface { miss, .. } if miss <= re => PcurveWriteError::NeedsFit { edge },
        PcurveError::NotOnSurface { at, miss } => PcurveWriteError::OffSurface { edge, at, miss },
        PcurveError::CrossesPole { at } => PcurveWriteError::CrossesPole { edge, at },
        cause => PcurveWriteError::Pcurve { edge, cause },
    }
}

/// The certified gap of a projected pcurve from its edge's curve, to `width`; a search
/// ended by the budget or the precision floor gives the bracket it reached, which is still
/// certified, while a stop or a bracket with no finite upper end is the error.
fn certified_gap(
    surface: &Surface,
    pc: &Curve2,
    curve: &scx_curve::Curve,
    over: &Extent1d,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    match pcurve_edge_gap(surface, pc, curve, over, Aim::Width(width), budget, stop) {
        Err(GapError::Undecided {
            reached,
            why: Short::Exhausted(_) | Short::Precision,
        }) if reached.upper().is_finite() => Ok(reached),
        r => r,
    }
}

/// A use's edge, the edge's curve, the use's geometry and its certified bound, as a face
/// was last written: a rewrite to the same bits keeps the bound.
type Bounded = (EdgeId, scx_curve::Curve, UseGeom, Arc<Recorded>);

/// A use [`Draft::write_pcurves_projecting`] gave its curve's projection, with the
/// certified gap its pcurve's image leaves from the curve (mm); its upper end is the use's
/// recorded bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Projected {
    /// The use's edge.
    pub edge: EdgeId,
    /// The gap's certified bracket.
    pub gap: Bracket,
}

/// The surface's poles: a sphere's two, a cone's apex, a horn torus's touch on its axis.
fn poles(surface: &Surface) -> [Option<Pole>; 2] {
    match surface {
        Surface::Sphere(s) => s.poles().map(Some),
        Surface::Cone(c) => [Some(c.pole()), None],
        Surface::Torus(t) => [t.pole(), None],
        _ => [None, None],
    }
}

/// Where a use in `sense` over `interval` of `pc` starts and ends.
fn use_ends(pc: &Curve2, interval: Extent1d, sense: Sense) -> [Point2; 2] {
    let (a, b) = (pc.point(interval.min()), pc.point(interval.max()));
    match sense {
        Sense::Forward => [a, b],
        Sense::Reversed => [b, a],
    }
}

/// A seam written as one iso line pair, where the face's uses would span more than a
/// period across it. A face that turns once round a closed direction meets itself along a
/// seam edge, used twice, once each way; where both its pcurves are lines across that
/// direction (constant there) but not a period apart, or not where the uses joining them
/// stand, the face spans more than a turn and the body's check refuses it. Such a pair is
/// put at `c` and `c` plus the whole periods between them, `c` the mean, over both uses,
/// of where the uses before and after each one meet it. Gives the moved uses as (loop,
/// use), for their gaps to be certified as a projection's are.
///
/// Only a face with such a pair has its uses' ends read, and only one that spans more than
/// `period (1 + WRAP_SLACK)` there (the check's own test) is moved: a face the check
/// passes is written as before.
fn seam_pair(surface: &Surface, loops: &mut [LoopRecord]) -> Vec<(usize, usize)> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let mut moved = Vec::new();
    for (d, period) in periods.iter().enumerate() {
        let Some(period) = *period else { continue };
        let iso = |g: &UseGeom| match g {
            UseGeom::Pcurve {
                curve: Curve2::Line(l),
                ..
            } => {
                let (o, v) = (l.origin(), l.direction());
                let (c, across) = if d == 0 { (o.x, v.x) } else { (o.y, v.y) };
                (across == 0.0).then_some(c)
            }
            _ => None,
        };
        // The seam pairs: (loop, use) of each of an edge's two uses, both iso.
        let mut pairs = Vec::new();
        for (lp, l) in loops.iter().enumerate() {
            for (i, a) in l.uses.iter().enumerate() {
                if iso(&a.geom).is_none() {
                    continue;
                }
                for (j, b) in l.uses.iter().enumerate().skip(i + 1) {
                    if b.edge == a.edge && b.sense != a.sense && iso(&b.geom).is_some() {
                        pairs.push((lp, i, j));
                    }
                }
            }
        }
        if pairs.is_empty() {
            continue;
        }
        let at = |p: Point2| if d == 0 { p.x } else { p.y };
        let ends = |u: &EdgeUse| match &u.geom {
            UseGeom::Point(p) => [*p, *p],
            UseGeom::Pcurve { curve, interval } => use_ends(curve, *interval, u.sense),
        };
        let all: Vec<Vec<[Point2; 2]>> = loops
            .iter()
            .map(|l| l.uses.iter().map(ends).collect())
            .collect();
        let (lo, hi) = all
            .iter()
            .flatten()
            .flatten()
            .map(|&p| at(p))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| {
                (lo.min(c), hi.max(c))
            });
        if hi - lo <= period * (1.0 + crate::check::WRAP_SLACK) {
            continue;
        }
        for (lp, i, j) in pairs {
            let Some(ends) = all.get(lp) else { continue };
            let n = ends.len();
            // Where the uses before and after use `k` meet it, in its own window.
            let met = |k: usize, c: f64| {
                let before = ends.get((k + n - 1) % n).map_or(c, |e| at(e[1]));
                let after = ends.get((k + 1) % n).map_or(c, |e| at(e[0]));
                let near = |x: f64| x - (((x - c) / period).round() * period);
                0.5 * (near(before) + near(after))
            };
            let Some(l) = loops.get_mut(lp) else { continue };
            let (Some(ci), Some(cj)) = (
                l.uses.get(i).and_then(|u| iso(&u.geom)),
                l.uses.get(j).and_then(|u| iso(&u.geom)),
            ) else {
                continue;
            };
            let k = ((cj - ci) / period).round() * period;
            let c = 0.5 * (met(i, ci) + met(j, cj) - k);
            for (idx, to) in [(i, c), (j, c + k)] {
                let Some(UseGeom::Pcurve {
                    curve: Curve2::Line(line),
                    ..
                }) = l.uses.get_mut(idx).map(|u| &mut u.geom)
                else {
                    continue;
                };
                let o = line.origin();
                let o = if d == 0 {
                    Point2::new(to, o.y)
                } else {
                    Point2::new(o.x, to)
                };
                if let Ok(n) = Line2::new(o, line.direction()) {
                    *line = n;
                    moved.push((lp, idx));
                }
            }
        }
    }
    moved
}

/// The whole periods nearest `gap`, per direction; 0 where a direction is not periodic.
fn whole(gap: Vec2, periods: [Option<f64>; 2]) -> [f64; 2] {
    let w = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
    [w(gap.x, periods[0]), w(gap.y, periods[1])]
}

/// `pc` moved by `m[i]` whole periods along u and v; `None` for a kind that has no exact
/// move here (one `pcurve_of` gives only on a plane, which has no period).
fn shifted(pc: &Curve2, m: [f64; 2], periods: [Option<f64>; 2]) -> Option<Curve2> {
    let tau = core::f64::consts::TAU;
    let d = Vec2::new(
        m[0] * periods[0].unwrap_or(0.0),
        m[1] * periods[1].unwrap_or(0.0),
    );
    match pc {
        Curve2::Line(l) => Line2::new(l.origin() + d, l.direction())
            .ok()
            .map(Curve2::Line),
        Curve2::AngleLine(a) => {
            // The angle moves by whole turns, the other coordinate by the period itself.
            let (turns, other) = match a.axis() {
                AngleAxis::U => (m[0], d.y),
                AngleAxis::V => (m[1], d.x),
            };
            AngleLine2::new(
                a.arcs(),
                a.axis(),
                a.start() + turns * tau,
                a.sense(),
                a.other() + other,
                a.rate(),
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        Curve2::AngleWave(w) => {
            let (c, s) = w.amplitudes();
            AngleWave2::new(
                w.arcs(),
                w.start() + m[0] * tau,
                w.sense(),
                w.mean() + d.y,
                c,
                s,
            )
            .ok()
            .map(Curve2::AngleWave)
        }
        // The chart's periods are the surface's.
        Curve2::OnChart(o) => o.shifted(m).ok().map(Curve2::from),
        _ => None,
    }
}

/// The joint from `end` to `start` holds within `budget` (3-D) taken to uv by the
/// surface's larger speed at `end`, as `finish` checks it; otherwise the use `at` of loop
/// `lp` is refused, across a pole's line when `end` lifts to a pole.
fn joint(
    surface: &Surface,
    end: Point2,
    start: Point2,
    budget: f64,
    lp: usize,
    at: usize,
) -> Result<(), PcurveWriteError> {
    let gap = (end.x - start.x).abs().max((end.y - start.y).abs());
    if gap == 0.0 {
        return Ok(());
    }
    let jet = surface.jet::<1>(end, [Approach::Above; 2]);
    let len = |d: Option<scx_num::vector3d::Vec3>| d.map_or(0.0, scx_num::vector3d::Vec3::length);
    let speed = len(jet.get(1, 0)).max(len(jet.get(0, 1)));
    let allowed = if speed > 0.0 { budget / speed } else { 0.0 };
    if gap <= allowed {
        return Ok(());
    }
    let p = surface.point(end);
    let at_pole = poles(surface)
        .into_iter()
        .flatten()
        .any(|pole| (pole.point - p).length() <= budget);
    Err(if at_pole {
        PcurveWriteError::PoleNeedsEdge { lp, at }
    } else {
        PcurveWriteError::LoopOpen { lp, at, gap }
    })
}

/// `gap` moved by whole `period`s to the sign of `sign`, in `(0, period]` in size: the
/// length of a pole segment.
fn toward(gap: f64, period: f64, sign: f64) -> f64 {
    let g = gap * sign;
    let mut m = g - period * (g / period).floor();
    // A gap a rounding short of a whole period is a whole period; one a rounding past zero
    // is zero, and a segment of zero is the whole turn.
    if m > period * (1.0 - 1e-12) || m < period * 1e-12 {
        m = period;
    }
    m * sign
}

/// The pole segment from `start` to `end` in the use's direction, over `[0, 1]`.
fn pole_segment(
    start: Point2,
    end: Point2,
    sense: Sense,
    edge: EdgeId,
) -> Result<UseGeom, PcurveWriteError> {
    let (origin, dir) = match sense {
        Sense::Forward => (start, end - start),
        Sense::Reversed => (end, start - end),
    };
    let line = Line2::new(origin, dir).map_err(|_| PcurveWriteError::NeedsFit { edge })?;
    let interval = Extent1d::new(0.0, 1.0).ok_or(PcurveWriteError::NeedsFit { edge })?;
    Ok(UseGeom::Pcurve {
        curve: Curve2::Line(line),
        interval,
    })
}

/// One loop's uses with their exact pcurves, written alone by [`Draft::exact_loop`], and
/// the centre of their starts in uv.
#[derive(Debug, Clone, PartialEq)]
pub struct ExactLoop {
    record: LoopRecord,
    centre: Point2,
    /// Which uses (in the record's order) carry a projection's pcurve.
    projected: Vec<bool>,
}

impl ExactLoop {
    /// The loop as written alone: a face's only loop.
    #[must_use]
    pub const fn record(&self) -> &LoopRecord {
        &self.record
    }

    /// The loop as written alone, owned.
    #[must_use]
    pub fn into_record(self) -> LoopRecord {
        self.record
    }
}

/// The loop records of a face on `surface` whose loops, each written alone, are `loops`
/// (the first the outer one): each loop after the first moved by whole periods so its
/// centre is nearest the first's, as [`Draft::exact_loops`] places them.
///
/// # Errors
///
/// [`PcurveWriteError::NeedsFit`] for a use whose pcurve cannot be moved by a period.
pub fn placed(
    surface: &Surface,
    mut loops: Vec<ExactLoop>,
) -> Result<Vec<LoopRecord>, PcurveWriteError> {
    nearest_first(&mut loops, &surface.domain())?;
    Ok(loops.into_iter().map(ExactLoop::into_record).collect())
}

/// Moves each loop after the first by whole periods so its centre is nearest the first's.
fn nearest_first(loops: &mut [ExactLoop], domain: &UvDomain) -> Result<(), PcurveWriteError> {
    let periods = [domain.u.period(), domain.v.period()];
    let Some(c0) = loops.first().map(|l| l.centre) else {
        return Ok(());
    };
    for ExactLoop {
        record: LoopRecord { uses },
        centre: c,
        ..
    } in loops.iter_mut().skip(1)
    {
        let m = whole(c0 - *c, periods);
        if m == [0.0, 0.0] {
            continue;
        }
        let d = Vec2::new(
            m[0] * periods[0].unwrap_or(0.0),
            m[1] * periods[1].unwrap_or(0.0),
        );
        for u in uses.iter_mut() {
            u.geom = match &u.geom {
                UseGeom::Point(p) => UseGeom::Point(*p + d),
                UseGeom::Pcurve { curve, interval } => UseGeom::Pcurve {
                    curve: shifted(curve, m, periods)
                        .ok_or(PcurveWriteError::NeedsFit { edge: u.edge })?,
                    interval: *interval,
                },
            };
        }
        *c += d;
    }
    Ok(())
}
