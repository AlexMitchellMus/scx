// Written for solidcorex. Apache-2.0.
//! A face's loops walked from one anchor (ported from the pin's `develop/walk.rs`): each loop
//! developed edge by edge, its closure proved.
//!
//! Each edge is developed from the pose the one before ends at; between two edges the walk
//! carries a [`Stand`], a point of the surface with its frame, along the parameter segment
//! joining the two vertices. A loop's own join within the loop's room joins; past the room but
//! within the target the level is short; past the target it is [`WalkRefusal::VertexGap`]. Only
//! a hole's start, which is not a join of the loop, is developed by a connector. A loop closes
//! when its developed end is proved to coincide with its start in point and heading; a loop
//! round a part of the surface that does not lie flat in one piece is
//! [`WalkRefusal::LoopOpen`].
//!
//! The walk does not prove that the surface is regular inside the face (a branch point inside a
//! loop winds twice and closes), nor that the flat loops do not cross: the region builder checks
//! those.
//!
//! | pin (`develop/walk.rs`) | here |
//! |---|---|
//! | `walk_face(k, &Flat, depth, &[Vec<Curve2>], &Pose, target) -> Result<WalkedFace>` | [`walk_face`]`(&SplineFlat, depth, &[Vec<NurbsCurve<2>>], &Pose, target) -> Result<WalkedFace, WalkRefusal>` |
//! | `Stand`, `WalkedLoop`, `WalkedFace` | [`Stand`], [`WalkedLoop`], [`WalkedFace`] |
//! | `ends` (`NotSpline` for an unclamped pcurve) | `ends` over the curve's homogeneous controls; [`WalkRefusal::NotClamped`] |
//! | `same` (error-free products by `mul_add`) | `same` by [`scx_num::eft::two_prod`] |
//! | `Singular`/`PastFocal`/`OffSurface { t }` of a box at a parameter point | [`WalkRefusal::Unproved`] naming the [`Unproved`] reason and the point |
//! | an edge's refusals | [`WalkRefusal::Edge`] |
//! | `k.check_cancelled` per edge and level | none: the work is bounded by the levels, and this layer has no context to cancel |
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §4-4 (the
//! development of a curve: its speed and geodesic curvature), §5-6 (covering maps, the holonomy
//! of a loop); R. E. Moore, *Interval Analysis* (1966), for the enclosures.
//!
//! No recursion. A loop's walk is a loop over its edges, and each level of the walk runs the
//! bounded level cuts of the edge development. A join's box that is not proved whole is
//! bisected on an explicit stack, each piece halved at most `MAX_LEVEL` times.

use core::fmt;

use scx_num::eft::two_prod;
use scx_num::interval::Ivl;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurfaceError;

use crate::segment::{MAX_LEVEL, segment_inside};
use crate::spline_edge::{
    AtLevel, DevelopedEdge, EdgeOn, EdgeRefusal, EndFrame, Pose, bound_sum, mid_rad, read_edge,
    turn,
};
use crate::spline_flat::SplineFlat;
use crate::spline_patch::{Unproved, patch};

/// Where a walk stands: the parameter point (homogeneous `[u w, v w, w]`), a space frame carried
/// to it, and the pose whose direction is the flat heading of `frame.tangent`. `slack` bounds
/// how far a unit tangent carried from the frame's own point to this one may differ from itself
/// in space.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stand {
    /// The parameter point, homogeneous.
    pub ctrl: [f64; 3],
    /// The space frame carried to the point.
    pub frame: EndFrame,
    /// How far a unit tangent carried to this point may differ from the frame's own, in space.
    pub slack: f64,
    /// The flat pose whose heading is the frame's tangent.
    pub pose: Pose,
}

/// A loop's edges developed in order; its developed end is proved within `closure` of its
/// start.
#[derive(Clone, Debug, PartialEq)]
pub struct WalkedLoop {
    /// The developed edges, in the loop's order.
    pub edges: Vec<DevelopedEdge>,
    /// The distance proved between the loop's developed end and its start.
    pub closure: f64,
}

/// A face's loops, all placed from `anchor`: the start of the first loop's first edge.
#[derive(Clone, Debug, PartialEq)]
pub struct WalkedFace {
    /// The loops, in the face's order.
    pub loops: Vec<WalkedLoop>,
    /// The stand at the start of the first loop's first edge.
    pub anchor: Stand,
}

/// Why a face's loops are not walked.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum WalkRefusal {
    /// No loop, or a loop with no edge.
    NoLoops,
    /// The depth or the start pose is not finite, or the target not positive.
    NotFinite,
    /// A pcurve does not start and end at its first and last controls (its knots not clamped).
    NotClamped {
        /// The loop's index in the face.
        loop_index: usize,
        /// The edge's index in the loop.
        edge: usize,
    },
    /// An edge's development (or a connector's) is refused.
    Edge(EdgeRefusal),
    /// A parameter box of a join or of a hole's segment has no proved bounds.
    Unproved {
        /// Why.
        why: Unproved,
        /// The box's lower corner in the parameters.
        uv: [f64; 2],
    },
    /// A loop's own join is longer than the target: its edges do not meet.
    VertexGap {
        /// The loop's index in the face.
        loop_index: usize,
        /// The index of the edge the join lies before (the edge count for the closing join).
        edge: usize,
        /// The bound of the join's flat length.
        gap: f64,
    },
    /// A loop's development does not close onto its start.
    LoopOpen {
        /// The loop's index in the face.
        index: usize,
        /// The least distance between its developed end and start.
        gap: f64,
        /// The least difference of their headings.
        turn: f64,
    },
    /// The parameter segment from the anchor to a hole's start is not proved inside the face.
    SegmentCrossesLoop {
        /// A pcurve's parameter range not proved apart from the segment.
        t: [f64; 2],
    },
    /// The surface's enclosure over a box is refused (its weights not proved positive there).
    Enclosure(NurbsSurfaceError),
}

impl fmt::Display for WalkRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoLoops => f.write_str("the face has no loop, or a loop has no edge"),
            Self::NotFinite => f.write_str("an input of the walk is not finite"),
            Self::NotClamped { loop_index, edge } => write!(
                f,
                "edge {edge} of loop {loop_index} does not start and end at its end controls"
            ),
            Self::Edge(e) => write!(f, "an edge is not developed: {e}"),
            Self::Unproved { why, uv: [u, v] } => write!(f, "{why} over a box from ({u}, {v})"),
            Self::VertexGap {
                loop_index,
                edge,
                gap,
            } => write!(
                f,
                "loop {loop_index} does not join before edge {edge}: its gap is within {gap}"
            ),
            Self::LoopOpen { index, gap, turn } => write!(
                f,
                "loop {index} does not close: its ends are at least {gap} apart and turned by {turn}"
            ),
            Self::SegmentCrossesLoop { t: [a, b] } => write!(
                f,
                "the segment to a hole is not proved apart from a loop between {a} and {b}"
            ),
            Self::Enclosure(e) => write!(f, "the surface is not enclosed over a box: {e}"),
        }
    }
}

impl core::error::Error for WalkRefusal {}

impl From<EdgeRefusal> for WalkRefusal {
    fn from(e: EdgeRefusal) -> Self {
        Self::Edge(e)
    }
}

impl From<NurbsSurfaceError> for WalkRefusal {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Enclosure(e)
    }
}

/// The refusal of a box or a step that is not proved, at the parameter point `uv`.
pub(crate) const fn refuse(why: Unproved, uv: [f64; 2]) -> WalkRefusal {
    WalkRefusal::Unproved { why, uv }
}

/// The first and last controls of a clamped pcurve, homogeneous, and its domain; `None` for a
/// pcurve whose ends are not its end controls.
fn ends(c: &NurbsCurve<2>) -> Option<([[f64; 3]; 2], [f64; 2])> {
    if !c.knot_vector().is_clamped() {
        return None;
    }
    let control = |i: usize| -> Option<[f64; 3]> {
        match (c.weighted_points(), c.weights()) {
            (Some(wp), Some(w)) => {
                let ([x, y], w) = (*wp.get(i)?, *w.get(i)?);
                Some([x, y, w])
            }
            _ => c.points().get(i).map(|&[x, y]| [x, y, 1.0]),
        }
    };
    let n = c.points().len();
    let domain = c.domain();
    Some((
        [control(0)?, control(n.checked_sub(1)?)?],
        [domain.min(), domain.max()],
    ))
}

/// Whether two homogeneous points are one point, exactly: `a.x b.w == b.x a.w` and likewise
/// `y`, each product compared as its error-free pair.
fn same(a: [f64; 3], b: [f64; 3]) -> bool {
    two_prod(a[0], b[2]) == two_prod(b[0], a[2]) && two_prod(a[1], b[2]) == two_prod(b[1], a[2])
}

/// The point of a homogeneous control, enclosed.
pub(crate) fn point(c: [f64; 3]) -> [Ivl; 2] {
    if c[2] == 1.0 {
        [Ivl::from(c[0]), Ivl::from(c[1])]
    } else {
        [
            Ivl::from(c[0]) / Ivl::from(c[2]),
            Ivl::from(c[1]) / Ivl::from(c[2]),
        ]
    }
}

/// The radius of a disc holding the pose's point.
pub(crate) fn radius(p: &Pose) -> f64 {
    mid_rad(p.point).1
}

/// The turn (cos, sin) from the stand's heading to the heading of the space tangent `b` at its
/// point.
fn heading(stand: &Stand, b: [Ivl; 3]) -> [Ivl; 2] {
    let len = (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt();
    let s = stand.slack;
    let bh = b.map(|x| x / len + Ivl::new(-s, s));
    turn(stand.frame.tangent, bh, stand.frame.normal)
}

/// The largest span bound a stand's carry or a loop's chain has, and the parameter of its span.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Worst {
    bound: f64,
    at: [f64; 2],
}

/// The larger of two worst spans.
fn worse(a: Option<Worst>, b: Option<Worst>) -> Option<Worst> {
    match (a, b) {
        (Some(x), Some(y)) => Some(if y.bound > x.bound { y } else { x }),
        (x, None) => x,
        (None, y) => y,
    }
}

/// A carried stand, and the worst span of the connector it was developed by, if one was.
pub(crate) struct Carried {
    pub(crate) stand: Stand,
    worst: Option<Worst>,
}

/// A join carried: its stand, or the short outcome of a connector's span that its level does
/// not prove within target (the next level may cure it).
pub(crate) enum Carry {
    Joined(Carried),
    Short(EdgeRefusal),
}

impl Carry {
    /// The carried stand; a short level is its refusal.
    pub(crate) fn joined(self) -> Result<Carried, WalkRefusal> {
        match self {
            Self::Joined(c) => Ok(c),
            Self::Short(e) => Err(WalkRefusal::Edge(e)),
        }
    }
}

/// A loop's edges read once, with the loop's index in its face.
struct ReadLoop<'f, 's, 'c> {
    index: usize,
    edges: Vec<ReadEdge<'f, 's, 'c>>,
}

/// An edge of a loop read once: its pcurve, its end controls and frames, its parameter interval.
struct ReadEdge<'f, 's, 'c> {
    on: EdgeOn<'f, 's, 'c>,
    controls: [[f64; 3]; 2],
    frames: [EndFrame; 2],
    interval: [f64; 2],
}

/// The room a join from `s` has: the target less the stand's radius. A join within it widens
/// the loop by at most that, so the loop stays within `target`. Not positive: the level is
/// short.
fn room(s: &Stand, a: f64, target: f64) -> Result<f64, EdgeRefusal> {
    let r = radius(&s.pose);
    let left = target - r;
    if left.is_nan() || left <= 0.0 {
        return Err(EdgeRefusal::NotCertified {
            t: [a, a],
            bound: r,
            target,
        });
    }
    Ok(left)
}

/// How a carry joins its two points. A loop's own join is within its room, or the level is
/// short (a finer level widens the room), or the loop is refused (`VertexGap` past the target);
/// a connector develops the gap instead, for a hole's start (at a level) or the inverse's target
/// (`level` `None`, within `budget` of the radius).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Join {
    /// A loop's own join, before its edge `edge` (the loop's closing join is `edge` = its edge
    /// count) at the parameter `at` of that edge's start.
    Own {
        loop_index: usize,
        edge: usize,
        at: f64,
        target: f64,
    },
    /// A connector between two points not within the room, developed at `level` (`None`: the
    /// inverse's budget).
    Connect { level: Option<u32> },
}

/// The flat run of a parameter segment: the bound of its flat length and the largest normal
/// curvature over its pieces.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Run {
    len: f64,
    bend: f64,
}

/// The parameter length of the box joining `a` and `b`, rounded up.
fn box_len(a: [Ivl; 2], b: [Ivl; 2]) -> f64 {
    let du = Ivl::from((b[0] - a[0]).mag());
    let dv = Ivl::from((b[1] - a[1]).mag());
    (du * du + dv * dv).sqrt().hi
}

/// Bounds the flat run of the parameter segment from `p` to `q`. The whole box is patched
/// first; an unproved box is bisected, each half patched in turn, up to `MAX_LEVEL` halvings.
/// The flat length is at most the stretch of each piece times its parameter length, summed. A
/// piece still unproved at that level is a singular point of the segment: its refusal is
/// returned with the piece's corner.
fn run_segment(
    flat: &SplineFlat<'_>,
    depth: f64,
    p: [Ivl; 2],
    q: [Ivl; 2],
) -> Result<Result<Run, (Unproved, [f64; 2])>, WalkRefusal> {
    let mut stack = vec![(p, q, 0_u32)];
    let mut len = Ivl::from(0.0);
    let mut bend = 0.0_f64;
    while let Some((a, b, level)) = stack.pop() {
        let bx = [a[0].hull(b[0]), a[1].hull(b[1])];
        match patch(flat, depth, bx)? {
            Ok(pt) => {
                len = len + Ivl::from(pt.stretch) * Ivl::from(box_len(a, b));
                bend = bend.max(pt.bend);
            }
            Err(_) if level < MAX_LEVEL => {
                let half = Ivl::from(0.5);
                let m = [(a[0] + b[0]) * half, (a[1] + b[1]) * half];
                stack.push((m, b, level + 1));
                stack.push((a, m, level + 1));
            }
            Err(why) => return Ok(Err((why, [bx[0].lo, bx[1].lo]))),
        }
    }
    Ok(Ok(Run { len: len.hi, bend }))
}

/// The straight connector from `from` to `to`, homogeneous controls, on `[0, 1]`.
fn connector(from: [f64; 3], to: [f64; 3]) -> Result<NurbsCurve<2>, WalkRefusal> {
    // The knots and controls are of a line: they fail only for a non-finite point.
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(|_| WalkRefusal::NotFinite)?;
    let curve = if from[2] == 1.0 && to[2] == 1.0 {
        NurbsCurve::new(kv, vec![[from[0], from[1]], [to[0], to[1]]], None)
    } else {
        NurbsCurve::from_homogeneous(
            kv,
            vec![[from[0], from[1]], [to[0], to[1]]],
            vec![from[2], to[2]],
        )
    };
    curve.map_err(|_| WalkRefusal::NotFinite)
}

/// The stand carried from `from` to the parameter point `to`, its point's radius grown by at
/// most `budget`. A connector is developed at `level` (`None`: within `budget` of the radius,
/// as the inverse takes it).
pub(crate) fn carry(
    flat: &SplineFlat<'_>,
    depth: f64,
    from: &Stand,
    to: [f64; 3],
    budget: f64,
    join: Join,
) -> Result<Carry, WalkRefusal> {
    if same(from.ctrl, to) {
        return Ok(Carry::Joined(Carried {
            stand: Stand { ctrl: to, ..*from },
            worst: None,
        }));
    }
    let run = run_segment(flat, depth, point(from.ctrl), point(to))?;
    let l = match &run {
        Ok(r) => r.len,
        Err(_) => f64::INFINITY,
    };
    if let Ok(r) = &run
        && l <= budget
    {
        let bend_slack = (Ivl::from(r.bend) * Ivl::from(l)).hi;
        let r = Ivl::new(-l, l);
        return Ok(Carry::Joined(Carried {
            stand: Stand {
                ctrl: to,
                frame: from.frame,
                slack: bound_sum(&[from.slack, bend_slack]),
                pose: Pose {
                    point: [from.pose.point[0] + r, from.pose.point[1] + r],
                    direction: from.pose.direction,
                },
            },
            worst: None,
        }));
    }
    let level = match join {
        Join::Own {
            loop_index,
            edge,
            at,
            target,
        } => {
            if let Err((why, uv)) = run {
                return Err(refuse(why, uv));
            }
            if l > target {
                return Err(WalkRefusal::VertexGap {
                    loop_index,
                    edge,
                    gap: l,
                });
            }
            return Ok(Carry::Short(EdgeRefusal::NotCertified {
                t: [at, at],
                bound: l,
                target,
            }));
        }
        Join::Connect { level } => level,
    };
    let c = connector(from.ctrl, to)?;
    let e = read_edge(flat, depth, &c, [0.0, 1.0])?;
    let [j0, j1] = e.frames()?;
    let p1 = from.pose.turned(heading(from, j0.tangent));
    let (end, worst) = match level {
        None => (
            e.develop(&p1, bound_sum(&[radius(&from.pose), budget]))?
                .end,
            None,
        ),
        Some(l) => match e.develop_at(&p1, l)? {
            AtLevel::Proved { edge, at } => (
                edge.end,
                Some(Worst {
                    bound: edge.bound,
                    at,
                }),
            ),
            AtLevel::Unproved(err) => return Ok(Carry::Short(err)),
        },
    };
    Ok(Carry::Joined(Carried {
        stand: Stand {
            ctrl: to,
            frame: j1,
            slack: 0.0,
            pose: end,
        },
        worst,
    }))
}

/// A hole's start is reached along the straight parameter segment from the anchor, so the cells
/// its box touches must have a proved non-zero normal (`patch`): a singular or unproved cell
/// refuses the segment, with the box's corner as its parameter point.
fn regular_segment(
    flat: &SplineFlat<'_>,
    depth: f64,
    from: [f64; 3],
    to: [f64; 3],
) -> Result<(), WalkRefusal> {
    let (p, q) = (point(from), point(to));
    let bx = [p[0].hull(q[0]), p[1].hull(q[1])];
    match patch(flat, depth, bx)? {
        Ok(_) => Ok(()),
        Err(why) => Err(refuse(why, [bx[0].lo, bx[1].lo])),
    }
}

/// A loop's chain at one level: its chain if every span is within `target`, else the level's
/// short outcome (the worst span not within it, or the refusal that stopped the level).
#[derive(Debug)]
enum LevelOutcome {
    Within(Chain),
    Short(EdgeRefusal),
}

/// A loop's chain: its developed edges, its first pose and its closing pose, and its worst span.
#[derive(Debug)]
struct Chain {
    edges: Vec<DevelopedEdge>,
    first: Pose,
    close: Pose,
    worst: Option<Worst>,
}

/// A loop's chain at one level: each edge developed from the pose the one before ends at, each
/// join carried at the same level, and the closing join back to the first edge.
fn chain_at(
    flat: &SplineFlat<'_>,
    depth: f64,
    lp: &ReadLoop<'_, '_, '_>,
    anchor: &Stand,
    target: f64,
    level: u32,
) -> Result<LevelOutcome, WalkRefusal> {
    let Some(first_edge) = lp.edges.first() else {
        return Err(WalkRefusal::NoLoops);
    };
    let mut s = *anchor;
    let mut worst = None;
    let mut developed = Vec::new();
    let mut first = None;
    for (edge, re) in lp.edges.iter().enumerate() {
        let join = if edge == 0 {
            Join::Connect { level: Some(level) }
        } else {
            Join::Own {
                loop_index: lp.index,
                edge,
                at: re.interval[0],
                target,
            }
        };
        let r = match room(&s, re.interval[0], target) {
            Ok(r) => r,
            Err(short) => return Ok(LevelOutcome::Short(short)),
        };
        let c = match carry(flat, depth, &s, re.controls[0], r, join)? {
            Carry::Joined(c) => c,
            Carry::Short(e) => return Ok(LevelOutcome::Short(e)),
        };
        worst = worse(worst, c.worst);
        s = c.stand;
        let pose = s.pose.turned(heading(&s, re.frames[0].tangent));
        if edge == 0 {
            first = Some(pose);
        }
        let de = match re.on.develop_at(&pose, level)? {
            AtLevel::Proved { edge, at } => {
                worst = worse(
                    worst,
                    Some(Worst {
                        bound: edge.bound,
                        at,
                    }),
                );
                edge
            }
            AtLevel::Unproved(e) => return Ok(LevelOutcome::Short(e)),
        };
        s = Stand {
            ctrl: re.controls[1],
            frame: re.frames[1],
            slack: 0.0,
            pose: de.end,
        };
        developed.push(de);
    }
    let Some(first) = first else {
        return Err(WalkRefusal::NoLoops);
    };
    let r = match room(&s, first_edge.interval[0], target) {
        Ok(r) => r,
        Err(short) => return Ok(LevelOutcome::Short(short)),
    };
    let closing = Join::Own {
        loop_index: lp.index,
        edge: lp.edges.len(),
        at: first_edge.interval[0],
        target,
    };
    let c = match carry(flat, depth, &s, first_edge.controls[0], r, closing)? {
        Carry::Joined(c) => c,
        Carry::Short(e) => return Ok(LevelOutcome::Short(e)),
    };
    worst = worse(worst, c.worst);
    let close = c
        .stand
        .pose
        .turned(heading(&c.stand, first_edge.frames[0].tangent));
    Ok(LevelOutcome::Within(Chain {
        edges: developed,
        first,
        close,
        worst,
    }))
}

/// A loop's chain at the first level whose every span is within `target`. A short level goes
/// on to the next; any other refusal ends the walk at once, and the finest level's short
/// outcome is the loop's refusal.
fn develop_loop(
    flat: &SplineFlat<'_>,
    depth: f64,
    lp: &ReadLoop<'_, '_, '_>,
    anchor: &Stand,
    target: f64,
) -> Result<Chain, WalkRefusal> {
    for level in 0..MAX_LEVEL {
        if let Ok(c) = settled(chain_at(flat, depth, lp, anchor, target, level)?, target) {
            return Ok(c);
        }
    }
    settled(
        chain_at(flat, depth, lp, anchor, target, MAX_LEVEL)?,
        target,
    )
    .map_err(WalkRefusal::Edge)
}

/// The chain of a level if every span of it is within `target`; else the level's short
/// outcome.
fn settled(outcome: LevelOutcome, target: f64) -> Result<Chain, EdgeRefusal> {
    match outcome {
        LevelOutcome::Within(c) => match c.worst {
            Some(w) if w.bound > target => Err(EdgeRefusal::NotCertified {
                t: w.at,
                bound: w.bound,
                target,
            }),
            _ => Ok(c),
        },
        LevelOutcome::Short(e) => Err(e),
    }
}

/// Every loop of a face on `flat` developed at `depth`. Each pcurve runs over its whole knot
/// range in its loop's direction; `start` is the pose of the first loop's first edge at its
/// start. Each loop is developed at the first cut level whose every span bound is within
/// `target`; its closure is tested only then.
///
/// # Errors
/// [`WalkRefusal::NoLoops`] for no loop or an empty one; [`WalkRefusal::NotFinite`] for a
/// non-finite depth or pose or a target not positive; [`WalkRefusal::NotClamped`] for a pcurve
/// that does not end at its end controls; [`WalkRefusal::SegmentCrossesLoop`] and
/// [`WalkRefusal::Unproved`] for a hole's segment from the anchor; [`WalkRefusal::VertexGap`]
/// for a loop's own join past the target; [`WalkRefusal::LoopOpen`] for a loop whose
/// development does not close; [`WalkRefusal::Edge`] for an edge's refusal, among them
/// `NotCertified` for the worst span of the finest level when it misses `target` (a
/// connector's span is in its own parameter `[0, 1]`).
pub fn walk_face(
    flat: &SplineFlat<'_>,
    depth: f64,
    loops: &[Vec<NurbsCurve<2>>],
    start: &Pose,
    target: f64,
) -> Result<WalkedFace, WalkRefusal> {
    if loops.is_empty() || loops.iter().any(Vec::is_empty) {
        return Err(WalkRefusal::NoLoops);
    }
    let finite_pose = start
        .point
        .iter()
        .chain(start.direction.iter())
        .all(|x| x.is_finite());
    if !(depth.is_finite() && target > 0.0 && finite_pose) {
        return Err(WalkRefusal::NotFinite);
    }
    let mut read: Vec<ReadLoop<'_, '_, '_>> = Vec::new();
    for (index, lp) in loops.iter().enumerate() {
        let mut edges = Vec::new();
        for (edge, c) in lp.iter().enumerate() {
            let (controls, interval) = ends(c).ok_or(WalkRefusal::NotClamped {
                loop_index: index,
                edge,
            })?;
            let on = read_edge(flat, depth, c, interval)?;
            let frames = on.frames()?;
            edges.push(ReadEdge {
                on,
                controls,
                frames,
                interval,
            });
        }
        read.push(ReadLoop { index, edges });
    }
    let anchor = match read.first().and_then(|l| l.edges.first()) {
        Some(re) => Stand {
            ctrl: re.controls[0],
            frame: re.frames[0],
            slack: 0.0,
            pose: *start,
        },
        None => return Err(WalkRefusal::NoLoops),
    };
    for lp in read.iter().skip(1) {
        let Some(first) = lp.edges.first() else {
            return Err(WalkRefusal::NoLoops);
        };
        regular_segment(flat, depth, anchor.ctrl, first.controls[0])?;
        let at = |c: [f64; 3]| [c[0] / c[2], c[1] / c[2]];
        segment_inside(
            loops.iter().flatten(),
            at(anchor.ctrl),
            at(first.controls[0]),
        )
        .map_err(|e| WalkRefusal::SegmentCrossesLoop { t: e.t })?;
    }
    let mut placed = Vec::new();
    for lp in &read {
        let chain = develop_loop(flat, depth, lp, &anchor, target)?;
        let g = [
            chain.close.point[0] - chain.first.point[0],
            chain.close.point[1] - chain.first.point[1],
        ];
        let h = [
            chain.close.direction[0] - chain.first.direction[0],
            chain.close.direction[1] - chain.first.direction[1],
        ];
        let holds = |x: Ivl| x.lo <= 0.0 && 0.0 <= x.hi;
        if g.iter().chain(h.iter()).all(|&x| holds(x)) {
            let (g0, g1) = (Ivl::from(g[0].mag()), Ivl::from(g[1].mag()));
            placed.push(WalkedLoop {
                edges: chain.edges,
                closure: (g0 * g0 + g1 * g1).sqrt().hi,
            });
        } else {
            let norm = |x: [Ivl; 2]| {
                let (a, b) = (Ivl::from(x[0].mig()), Ivl::from(x[1].mig()));
                (a * a + b * b).sqrt()
            };
            return Err(WalkRefusal::LoopOpen {
                index: lp.index,
                gap: norm(g).lo.max(0.0),
                turn: norm(h).lo.max(0.0),
            });
        }
    }
    Ok(WalkedFace {
        loops: placed,
        anchor,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spline_flat::certify_flat;
    use crate::test_surfaces::{AL, double_cone_cover, right_cone};
    use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};
    use scx_num::certified::gamma;
    use scx_num::fmath::{atan2, cos, hypot, sin, tan};
    use scx_num::vector2d::Point2;

    const TARGET: f64 = 1e-6;

    fn unit() -> [[f64; 2]; 2] {
        [[0.0, 1.0], [0.0, 1.0]]
    }

    pub(super) fn line(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(kv, vec![a, b], None).unwrap()
    }

    /// The four lines of the rectangle (u0, v0) -> (u1, v0) -> (u1, v1) -> (u0, v1) -> (u0, v0).
    pub(super) fn rect(u0: f64, u1: f64, v0: f64, v1: f64) -> Vec<NurbsCurve<2>> {
        vec![
            line([u0, v0], [u1, v0]),
            line([u1, v0], [u1, v1]),
            line([u1, v1], [u0, v1]),
            line([u0, v1], [u0, v0]),
        ]
    }

    /// The angle of `right_cone()`'s parameter u.
    pub(super) fn theta(u: f64) -> f64 {
        atan2(
            2.0 * u * (1.0 - u) * FRAC_1_SQRT_2 + u * u,
            (1.0 - u) * (1.0 - u) + 2.0 * u * (1.0 - u) * FRAC_1_SQRT_2,
        )
    }

    fn dist(a: Point2, b: Point2) -> f64 {
        hypot(b.x - a.x, b.y - a.y)
    }

    /// The length of an edge's chord, from its first span's start to its last span's end.
    fn chord(e: &DevelopedEdge) -> f64 {
        let (Some(first), Some(last)) = (e.spans.first(), e.spans.last()) else {
            return 0.0;
        };
        dist(first.p[0], last.p[1])
    }

    pub(super) fn start() -> Pose {
        Pose::at(Point2::ORIGIN, 0.0)
    }

    /// The distance from the cone's apex, in the flat, of the height `2 v` of `right_cone()`.
    fn rho(v: f64) -> f64 {
        (1.0 + 2.0 * v * tan(AL)) / sin(AL)
    }

    /// The first loop's chords: the four edges' on the cone of half angle AL.
    fn expected_chords() -> [f64; 4] {
        let phi = (theta(0.9) - theta(0.1)) * sin(AL);
        let slant = 1.2 / cos(AL);
        [
            2.0 * rho(0.2) * sin(phi / 2.0),
            slant,
            2.0 * rho(0.8) * sin(phi / 2.0),
            slant,
        ]
    }

    fn is_singular(e: &WalkRefusal) -> bool {
        matches!(
            e,
            WalkRefusal::Unproved {
                why: Unproved::Singular,
                ..
            } | WalkRefusal::Edge(EdgeRefusal::Singular { .. })
        )
    }

    /// A loop of a cone's sector closes onto its start, its edges' chords the closed forms.
    #[test]
    fn a_cones_loop_closes_onto_its_sector() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let w = walk_face(&flat, 0.0, &[rect(0.1, 0.9, 0.2, 0.8)], &start(), TARGET).unwrap();
        assert_eq!(w.loops.len(), 1);
        let l = &w.loops[0];
        assert_eq!(l.edges.len(), 4);
        assert!(l.closure <= 2.0 * TARGET);
        for (e, want) in l.edges.iter().zip(expected_chords()) {
            assert!((chord(e) - want).abs() <= 2.0 * e.bound + gamma(64) * 8.0);
        }
    }

    /// A loop whose second pcurve starts two units in the last place off the first's end closes.
    #[test]
    fn a_loop_whose_ends_differ_by_rounding_closes() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let mut lp = rect(0.1, 0.9, 0.2, 0.8);
        lp[1] = line([f64::from_bits(0.9_f64.to_bits() + 2), 0.2], [0.9, 0.8]);
        let w = walk_face(&flat, 0.0, &[lp], &start(), TARGET).unwrap();
        assert!(w.loops[0].closure <= 2.0 * TARGET);
        for (e, want) in w.loops[0].edges.iter().zip(expected_chords()) {
            assert!((chord(e) - want).abs() <= 2.0 * e.bound + gamma(64) * 8.0);
        }
    }

    /// A loop round a cone's apex is open: the holonomy turns by 2 pi (sqrt 2 - 1) about the
    /// apex.
    #[test]
    fn a_loop_round_an_apex_is_open() {
        let s = double_cone_cover();
        let flat = certify_flat(&s, [[-1.0, 1.0], [-1.0, 1.0]]).unwrap();
        let lp = vec![
            line([0.5, -0.5], [0.5, 0.5]),
            line([0.5, 0.5], [-0.5, 0.5]),
            line([-0.5, 0.5], [-0.5, -0.5]),
            line([-0.5, -0.5], [0.5, -0.5]),
        ];
        let err = walk_face(&flat, 0.0, &[lp], &start(), TARGET).unwrap_err();
        let WalkRefusal::LoopOpen { index, gap, turn } = err else {
            panic!("expected LoopOpen, got {err:?}");
        };
        let c = sin(PI * (SQRT_2 - 1.0));
        assert_eq!(index, 0);
        assert!(SQRT_2 * c - 4.0 * TARGET <= gap && gap <= SQRT_2 * c + gamma(64) * 4.0);
        assert!(0.0 < turn && turn <= 2.0 * c + gamma(64) * 4.0);
    }

    /// A hole is placed from the anchor: its first point is the sector's point of its
    /// parameters (the pin's test reads the cone's chart; here its closed form, the law of
    /// cosines about the apex).
    #[test]
    fn a_hole_is_placed_from_the_anchor() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let hole = vec![
            line([0.4, 0.4], [0.4, 0.6]),
            line([0.4, 0.6], [0.6, 0.6]),
            line([0.6, 0.6], [0.6, 0.4]),
            line([0.6, 0.4], [0.4, 0.4]),
        ];
        let outer = rect(0.1, 0.9, 0.2, 0.8);
        let w = walk_face(&flat, 0.0, &[outer, hole], &start(), TARGET).unwrap();
        assert!(w.loops[0].closure <= 2.0 * TARGET);
        assert!(w.loops[1].closure <= 4.0 * TARGET);
        let (r0, r1) = (rho(0.2), rho(0.4));
        let phi = (theta(0.4) - theta(0.1)) * sin(AL);
        let want = (r0 * r0 + r1 * r1 - 2.0 * r0 * r1 * cos(phi)).sqrt();
        let first = |i: usize| w.loops[i].edges[0].spans[0].p[0];
        let got = dist(first(0), first(1));
        let slack = w.loops[0].edges[0].bound + w.loops[1].edges[0].bound + gamma(64) * 8.0;
        assert!((got - want).abs() <= slack, "{got} {want}");
    }

    /// What cannot be walked is refused: no loop, a pcurve off the cells, one not clamped, a
    /// target not positive.
    #[test]
    fn what_cannot_be_walked_is_refused() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let walk = |loops: &[Vec<NurbsCurve<2>>], target: f64| {
            walk_face(&flat, 0.0, loops, &start(), target).unwrap_err()
        };
        assert_eq!(walk(&[], TARGET), WalkRefusal::NoLoops);
        assert_eq!(walk(&[vec![]], TARGET), WalkRefusal::NoLoops);
        let off = vec![line([0.5, 0.5], [1.5, 0.5])];
        assert!(matches!(
            walk(&[off], TARGET),
            WalkRefusal::Edge(EdgeRefusal::OffSurface { .. })
        ));
        let unclamped = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.5, 1.0, 1.5]).unwrap(),
            vec![[0.0, 0.0], [1.0, 1.0]],
            None,
        )
        .unwrap();
        assert_eq!(
            walk(&[vec![unclamped]], TARGET),
            WalkRefusal::NotClamped {
                loop_index: 0,
                edge: 0
            }
        );
        assert_eq!(
            walk(&[rect(0.1, 0.9, 0.2, 0.8)], 0.0),
            WalkRefusal::NotFinite
        );
    }

    /// A stand carried a rounding away widens its point by at most its length, and keeps its
    /// frame.
    #[test]
    fn a_stand_carried_a_rounding_away_widens_by_its_length() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let w = walk_face(&flat, 0.0, &[rect(0.1, 0.9, 0.2, 0.8)], &start(), TARGET).unwrap();
        let anchor = w.anchor;
        let to = [f64::from_bits(0.1_f64.to_bits() + 2), 0.2, 1.0];
        let st = carry(
            &flat,
            0.0,
            &anchor,
            to,
            TARGET,
            Join::Connect { level: None },
        )
        .unwrap()
        .joined()
        .unwrap()
        .stand;
        let widen = radius(&st.pose) - radius(&anchor.pose);
        assert!(widen <= 4.0 * f64::EPSILON * 0.1 * 2.5);
        assert!(st.slack > 0.0);
        assert_eq!(st.frame, anchor.frame);
    }

    /// A loop's edges each certify at the level, and the heading one edge hands on is carried by
    /// the level's bound, not by a per-edge share.
    #[test]
    fn an_edges_heading_is_carried_by_the_level_not_a_share() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let w = walk_face(&flat, 0.0, &[rect(0.1, 0.9, 0.2, 0.8)], &start(), 1e-9).unwrap();
        for e in &w.loops[0].edges {
            assert!(e.bound <= 1e-9);
        }
        assert!(w.loops[0].closure <= 2e-9);
    }

    /// A loop whose third edge is reversed does not join its second edge's end: refused at that
    /// gap.
    #[test]
    fn a_mis_joined_loop_is_refused_at_its_gap() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let mut lp = rect(0.1, 0.9, 0.2, 0.8);
        lp[2] = line([0.1, 0.8], [0.9, 0.8]);
        let err = walk_face(&flat, 0.0, &[lp], &start(), TARGET).unwrap_err();
        assert!(matches!(
            err,
            WalkRefusal::VertexGap {
                loop_index: 0,
                edge: 2,
                ..
            }
        ));
    }

    /// A join whose segment passes the double cone's apex (0, 0) is refused Singular, not a gap.
    #[test]
    fn a_join_across_a_singular_point_is_refused() {
        let s = double_cone_cover();
        let flat = certify_flat(&s, [[-1.0, 1.0], [-1.0, 1.0]]).unwrap();
        let mut lp = rect(-0.9, 0.9, -0.9, 0.9);
        lp[2] = line([-0.9, -0.9], [-0.9, 0.9]);
        let err = walk_face(&flat, 0.0, &[lp], &start(), TARGET).unwrap_err();
        assert!(is_singular(&err), "{err:?}");
    }

    /// A join refused on its own is the loop's refusal at the finest level, not a short level
    /// that the next level could cure.
    #[test]
    fn a_join_refusal_is_not_a_short_level() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let mut lp = rect(0.1, 0.9, 0.2, 0.8);
        lp[2] = line([0.1, 0.8], [0.9, 0.8]);
        let edges = lp
            .iter()
            .map(|c| {
                let (controls, interval) = ends(c).unwrap();
                let on = read_edge(&flat, 0.0, c, interval).unwrap();
                let frames = on.frames().unwrap();
                ReadEdge {
                    on,
                    controls,
                    frames,
                    interval,
                }
            })
            .collect();
        let lp = ReadLoop { index: 0, edges };
        let anchor = Stand {
            ctrl: lp.edges[0].controls[0],
            frame: lp.edges[0].frames[0],
            slack: 0.0,
            pose: start(),
        };
        let err = chain_at(&flat, 0.0, &lp, &anchor, TARGET, MAX_LEVEL).unwrap_err();
        assert!(matches!(err, WalkRefusal::VertexGap { edge: 2, .. }));
    }

    /// A loop's own join past its room but within the target is a short level, not a refusal:
    /// a finer level widens the room and may close it.
    #[test]
    fn a_join_past_its_room_within_target_is_a_short_level() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let w = walk_face(&flat, 0.0, &[rect(0.1, 0.9, 0.2, 0.8)], &start(), TARGET).unwrap();
        let to = [0.1 + 1e-9, 0.2, 1.0];
        let own = |target: f64| Join::Own {
            loop_index: 0,
            edge: 1,
            at: 0.1,
            target,
        };
        match carry(&flat, 0.0, &w.anchor, to, 1e-12, own(TARGET)) {
            Ok(Carry::Short(EdgeRefusal::NotCertified { .. })) => {}
            _ => panic!("a join past its room within the target was not a short level"),
        }
        let past = carry(&flat, 0.0, &w.anchor, to, 1e-12, own(1e-10));
        assert!(matches!(
            past.err(),
            Some(WalkRefusal::VertexGap { edge: 1, .. })
        ));
    }

    /// A hole whose anchor segment passes the double cone's apex is refused Singular: the
    /// segment's box holds a cell whose normal is not proved non-zero.
    #[test]
    fn a_hole_whose_anchor_segment_passes_a_singular_point_is_refused() {
        let s = double_cone_cover();
        let flat = certify_flat(&s, [[-1.0, 1.0], [-1.0, 1.0]]).unwrap();
        let outer = rect(-0.9, 0.9, -0.9, 0.9);
        let hole = vec![
            line([0.5, 0.5], [0.6, 0.5]),
            line([0.6, 0.5], [0.6, 0.6]),
            line([0.6, 0.6], [0.5, 0.6]),
            line([0.5, 0.6], [0.5, 0.5]),
        ];
        let err = walk_face(&flat, 0.0, &[outer, hole], &start(), TARGET).unwrap_err();
        assert!(is_singular(&err), "{err:?}");
    }

    /// A closed hole of one quadratic pcurve, round the parameter point (0.5, 0.5), starting and
    /// ending at (0.6, 0.5): its tangent there is vertical.
    fn curved_hole() -> Vec<NurbsCurve<2>> {
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.6, 0.5],
            [0.6, 0.6],
            [0.4, 0.6],
            [0.4, 0.4],
            [0.6, 0.4],
            [0.6, 0.5],
        ];
        vec![NurbsCurve::new(kv, points, None).unwrap()]
    }

    /// A segment leaving a curved hole transversally builds: its hole's start is reached along
    /// it.
    #[test]
    fn a_segment_leaving_a_curved_hole_transversally_builds() {
        let s = double_cone_cover();
        let flat = certify_flat(&s, [[-1.0, 1.0], [-1.0, 1.0]]).unwrap();
        let outer = vec![
            line([0.9, 0.5], [0.9, 0.9]),
            line([0.9, 0.9], [0.2, 0.9]),
            line([0.2, 0.9], [0.2, 0.2]),
            line([0.2, 0.2], [0.9, 0.2]),
            line([0.9, 0.2], [0.9, 0.5]),
        ];
        let w = walk_face(&flat, 0.0, &[outer, curved_hole()], &start(), TARGET).unwrap();
        assert_eq!(w.loops.len(), 2);
    }

    /// A segment tangent to a curved hole at its start is refused as a crossing: the pcurve
    /// runs along the segment there.
    #[test]
    fn a_segment_tangent_to_a_curved_hole_is_refused() {
        let s = double_cone_cover();
        let flat = certify_flat(&s, [[-1.0, 1.0], [-1.0, 1.0]]).unwrap();
        let outer = vec![
            line([0.6, 0.9], [0.2, 0.9]),
            line([0.2, 0.9], [0.2, 0.2]),
            line([0.2, 0.2], [0.9, 0.2]),
            line([0.9, 0.2], [0.9, 0.9]),
            line([0.9, 0.9], [0.6, 0.9]),
        ];
        let err = walk_face(&flat, 0.0, &[outer, curved_hole()], &start(), TARGET).unwrap_err();
        assert!(matches!(err, WalkRefusal::SegmentCrossesLoop { .. }));
    }

    /// A rational pcurve's end controls are read homogeneous, and its ends join exactly as the
    /// points they are: `same` compares `x w'` against `x' w` without rounding.
    #[test]
    fn a_rational_pcurves_ends_are_its_homogeneous_controls() {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let c =
            NurbsCurve::from_homogeneous(kv, vec![[0.2, 0.4], [0.9, 0.6]], vec![2.0, 3.0]).unwrap();
        let ([a, b], domain) = ends(&c).unwrap();
        assert_eq!(
            (a, b, domain),
            ([0.2, 0.4, 2.0], [0.9, 0.6, 3.0], [0.0, 1.0])
        );
        assert!(same(a, [0.1, 0.2, 1.0]));
        assert!(!same(a, [0.1, f64::from_bits(0.2_f64.to_bits() + 1), 1.0]));
    }
}
