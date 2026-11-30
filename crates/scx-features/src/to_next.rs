// Written for solidcorex. Apache-2.0.
//! [`to_next`]: walls, or a surface's extension, cut where they first run into other bodies
//! (research 86 §3.6, task FE2; the pin's `stop_at_bodies` and `stop_extension`).
//!
//! The walls are a sheet whose generators run `along` from its start edges. Each body in the
//! way is imprinted on them (`scx_boolean::imprint`, sections only), and a piece of the walls
//! is kept when it is reached from the start edges without crossing an edge a body cut.
//! Every edge a kept piece shares with a body must then be proved to have that piece behind
//! it, against `along` ([`side`](crate::side)): a piece that lies past a cut over any part of
//! it runs on beside the body, which a connected piece cannot express (the wall beside a
//! partial body runs on, the wall over it stops), so it is refused as
//! [`ToNextCause::PartialShadow`] rather than kept wrong. The feature computes no geometry
//! (R18): the cuts are the imprint's, the pieces are whole faces of it.
//!
//! The pin's caps (10 000 bodies, 100 000 start points) are the budget here: one unit per
//! body and per start edge, the imprints' own work, and one per piece of an edge enclosed.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanError, Imprint, NoItems, imprint};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, EdgeId, FaceId, Operand, Origin, RegionId, ShellId, VertexId};
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::vector3d::Vec3;

use crate::error::{Caused, FeatureError, Stage, StepName};
use crate::params::Feature;
use crate::side::{Side, Work, side};

/// Where the walls start and which way they run.
#[derive(Debug, Clone, Copy)]
pub struct Start<'a> {
    /// The walls' edges the generators start from (the profile's edges, or the edges of an
    /// extended surface it was not extended across). Each must be an edge of the walls with
    /// its faces past it.
    pub edges: &'a [EdgeId],
    /// The direction the generators run.
    pub along: Vec3<f64>,
}

/// What the walls are, which decides what a piece that reaches the walls' far end means.
#[derive(Debug, Clone, Copy)]
pub enum Reach<'a> {
    /// A surface extrude: a piece no body stops runs to the walls' end and stays.
    Walls,
    /// An extension of the sheet `original` (the walls before they were extended): the
    /// result is [`ToNext::Clear`] when any kept piece reaches the far end (part of the
    /// extension never meets a body), and a body that cuts `original` itself is refused.
    Extension {
        /// The surface before it was extended.
        original: &'a Brep,
    },
}

/// What [`to_next`] found.
#[derive(Debug, Clone)]
pub enum ToNext {
    /// No body stops the walls: none cuts them, or (for an extension) part of the extension
    /// runs to its far end. `work` is the budget used.
    Clear {
        /// The budget used.
        work: u64,
    },
    /// The walls cut where they first meet a body: a sheet of the kept pieces, its changes
    /// against the walls (operand `k + 1` is `bodies[k]`) and the report.
    Stopped(Box<Done<NoItems>>),
}

/// Why [`to_next`] gave no answer.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ToNextCause {
    /// `along` is zero or not finite.
    Direction,
    /// No start edge was given.
    NoStart,
    /// A start edge that is no edge of the walls.
    NotAStartEdge(EdgeId),
    /// A start edge with a face behind it (or one whose side was not proved): the walls do
    /// not run `along` from it.
    StartNotBehind(EdgeId),
    /// The imprint of `bodies[body]` (on the walls, or on the original for an extension).
    Imprint {
        /// Which body.
        body: usize,
        /// The imprint's error.
        cause: BooleanError,
    },
    /// A kept piece lies past this cut edge over part of it: the walls run on beside a body
    /// that stops only part of them. Splitting the walls along the generators there is not
    /// built (research 86, FE2 as built).
    PartialShadow(EdgeId),
    /// The side of a kept piece against this edge was not proved.
    SideUndecided(EdgeId),
    /// `bodies[body]` cuts the original surface of an extension.
    CutsOriginal {
        /// Which body.
        body: usize,
    },
    /// The kept pieces did not finish as a body.
    Build,
    /// The budget ran out.
    Exhausted,
    /// The caller's stop flag was set.
    Cancelled,
}

impl Caused for ToNextCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Direction | Self::NoStart | Self::NotAStartEdge(_) | Self::StartNotBehind(_) => {
                ErrorKind::Refused
            }
            Self::Imprint { cause, .. } => cause.kind(),
            Self::PartialShadow(_) | Self::SideUndecided(_) | Self::CutsOriginal { .. } => {
                ErrorKind::Unsupported
            }
            Self::Build => ErrorKind::Defect,
            Self::Exhausted => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Direction => "direction",
            Self::NoStart => "no_start",
            Self::NotAStartEdge(_) => "not_a_start_edge",
            Self::StartNotBehind(_) => "start_not_behind",
            Self::Imprint { cause, .. } => cause.name(),
            Self::PartialShadow(_) => "partial_shadow",
            Self::SideUndecided(_) => "side_undecided",
            Self::CutsOriginal { .. } => "cuts_original",
            Self::Build => "build",
            Self::Exhausted => "exhausted",
            Self::Cancelled => "cancelled",
        }
    }
}

type Error = FeatureError<ToNextCause>;

fn fail(stage: Stage, cause: ToNextCause) -> Error {
    FeatureError::Op {
        step: StepName::new(Feature::ToNext, stage),
        cause,
    }
}

fn spent(stage: Stage) -> impl Fn(Exhausted) -> Error {
    move |_| fail(stage, ToNextCause::Exhausted)
}

fn halted(stage: Stage) -> impl Fn(Stopped) -> Error {
    move |_| fail(stage, ToNextCause::Cancelled)
}

/// Cuts `walls` (a sheet) where its generators, running `start.along` from `start.edges`,
/// first meet one of `bodies`, and keeps what lies before. The inputs are unchanged.
///
/// Returns [`ToNext::Clear`] when nothing stops the walls (see [`Reach`]), else the kept
/// sheet. The result is a sheet, so it is a [`Done`], not a [`Featured`](crate::Featured):
/// the contract proves solids only (proposed ruling, research 86 FE2 as built).
///
/// # Errors
///
/// [`FeatureError::Op`] with a [`ToNextCause`]: refusals of the parameters at
/// [`Stage::Params`], the imprints' errors at [`Stage::Imprint`], and the side proof's
/// refusals, the build and the budget at [`Stage::Select`].
pub fn to_next(
    walls: &Brep,
    start: Start<'_>,
    reach: Reach<'_>,
    bodies: &[&Brep],
    cx: &mut Cx<'_>,
) -> Result<ToNext, Error> {
    let along = start.along;
    let len = along.dot(along).sqrt();
    if !(len.is_finite() && len > 0.0) {
        return Err(fail(Stage::Params, ToNextCause::Direction));
    }
    if start.edges.is_empty() {
        return Err(fail(Stage::Params, ToNextCause::NoStart));
    }
    if let Some(&e) = start.edges.iter().find(|&&e| walls.edge(e).is_none()) {
        return Err(fail(Stage::Params, ToNextCause::NotAStartEdge(e)));
    }
    let mut budget = cx.budget();
    let units = u64::try_from(bodies.len() + start.edges.len()).unwrap_or(u64::MAX);
    budget.charge(units).map_err(spent(Stage::Params))?;

    if let Reach::Extension { original } = reach {
        for (k, body) in bodies.iter().enumerate() {
            let done = imprint(original, body, Imprint::Edges, cx)
                .map_err(|cause| fail(Stage::Imprint, ToNextCause::Imprint { body: k, cause }))?;
            budget
                .charge(done.report.work)
                .map_err(spent(Stage::Imprint))?;
            if done
                .changes
                .edges
                .created
                .iter()
                .any(|(_, o)| tool_made(o.as_slice()))
            {
                return Err(fail(Stage::Imprint, ToNextCause::CutsOriginal { body: k }));
            }
        }
    }

    // One imprint per body, chained; `changes` stays against `walls`.
    let mut cur = walls.clone();
    let mut changes: Option<Changes> = None;
    for (k, body) in bodies.iter().enumerate() {
        cx.stop.check().map_err(halted(Stage::Imprint))?;
        let done = imprint(&cur, body, Imprint::Edges, cx)
            .map_err(|cause| fail(Stage::Imprint, ToNextCause::Imprint { body: k, cause }))?;
        budget
            .charge(done.report.work)
            .map_err(spent(Stage::Imprint))?;
        if done.changes.is_empty() {
            continue;
        }
        let raw = u32::try_from(k + 1).unwrap_or(u32::MAX);
        changes = Some(match changes {
            None => renumber(done.changes, &done.body, raw),
            Some(c) => c.then(done.changes, &done.body, |op| {
                if op.raw() == 1 {
                    Operand::from_raw(raw)
                } else {
                    op
                }
            }),
        });
        cur = done.body;
    }
    let Some(changes) = changes else {
        return Ok(ToNext::Clear {
            work: budget.used(),
        });
    };

    // A wall edge is an edge of `walls` or a piece of one; every other edge is a section.
    let from_walls = |e: EdgeId| {
        changes
            .edges
            .origins(e)
            .is_none_or(|o| o.as_slice().iter().any(|x| matches!(x, Origin::Edge(_))))
    };
    let starts: BTreeSet<EdgeId> = start.edges.iter().copied().collect();
    let is_start = |e: EdgeId| {
        starts.contains(&e)
            || changes.edges.origins(e).is_some_and(|o| {
                o.as_slice()
                    .iter()
                    .any(|x| matches!(x, Origin::Edge(s) if starts.contains(s)))
            })
    };

    // Faces joined across uncut edges, and the start faces.
    let mut joined: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    let mut seeds = Vec::new();
    let mut work = Work::default();
    for edge in cur.edges() {
        let id = edge.id();
        let faces: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        if is_start(id) {
            for (i, &f) in faces.iter().enumerate() {
                let s =
                    side(edge, i, along, &mut budget, &mut work).map_err(spent(Stage::Select))?;
                if s != Side::Past {
                    return Err(fail(Stage::Select, ToNextCause::StartNotBehind(id)));
                }
                seeds.push(f);
            }
        }
        if from_walls(id) {
            for &a in &faces {
                for &b in &faces {
                    if a != b {
                        joined.entry(a).or_default().push(b);
                    }
                }
            }
        }
    }
    let mut kept: BTreeSet<FaceId> = BTreeSet::new();
    while let Some(f) = seeds.pop() {
        if kept.insert(f) {
            seeds.extend(joined.get(&f).into_iter().flatten().copied());
        }
    }

    // Every cut a kept piece borders has it behind; an extension's kept piece must not
    // reach its far end.
    // An extension's kept piece that reaches its far end (a boundary edge with the piece
    // behind it) never meets a body: that is the answer, whatever the cuts say.
    if matches!(reach, Reach::Extension { .. }) {
        for edge in cur.edges() {
            let id = edge.id();
            if edge.uses().len() != 1 || !from_walls(id) || is_start(id) {
                continue;
            }
            for (i, u) in edge.uses().enumerate() {
                if !kept.contains(&u.face().id()) {
                    continue;
                }
                match side(edge, i, along, &mut budget, &mut work).map_err(spent(Stage::Select))? {
                    Side::Past | Side::Along => {}
                    Side::Behind | Side::Mixed => {
                        return Ok(ToNext::Clear {
                            work: budget.used(),
                        });
                    }
                    Side::Undecided => {
                        return Err(fail(Stage::Select, ToNextCause::SideUndecided(id)));
                    }
                }
            }
        }
    }
    for edge in cur.edges() {
        cx.stop.check().map_err(halted(Stage::Select))?;
        let id = edge.id();
        if from_walls(id) {
            continue;
        }
        for (i, u) in edge.uses().enumerate() {
            if !kept.contains(&u.face().id()) {
                continue;
            }
            match side(edge, i, along, &mut budget, &mut work).map_err(spent(Stage::Select))? {
                Side::Behind | Side::Along => {}
                Side::Past | Side::Mixed => {
                    return Err(fail(Stage::Select, ToNextCause::PartialShadow(id)));
                }
                Side::Undecided => {
                    return Err(fail(Stage::Select, ToNextCause::SideUndecided(id)));
                }
            }
        }
    }

    let (body, last) =
        without(&cur, &kept, *cx.doc).ok_or_else(|| fail(Stage::Select, ToNextCause::Build))?;
    let changes = changes.then(last, &body, |op| op);
    let report = Report::empty(budget.used());
    Ok(ToNext::Stopped(Box::new(Done::new(body, changes, report))))
}

/// Whether origins name an entity of the tool (operand 1 of one imprint).
fn tool_made(origins: &[Origin]) -> bool {
    origins
        .iter()
        .any(|o| matches!(o, Origin::Operand(op, _) if op.raw() == 1))
}

/// `changes` with the tool's operand 1 renamed `raw`.
fn renumber(changes: Changes, body: &Brep, raw: u32) -> Changes {
    if raw == 1 {
        return changes;
    }
    // An empty first step, chained: `then` renames the second step's operands.
    let empty = Changes::default();
    empty.then(changes, body, |op| {
        if op.raw() == 1 {
            Operand::from_raw(raw)
        } else {
            op
        }
    })
}

/// `body` without the faces not in `kept`, and what it held only through them; `None` when
/// what is left does not finish.
pub(crate) fn without(
    body: &Brep,
    kept: &BTreeSet<FaceId>,
    doc: scx_brep::Document,
) -> Option<(Brep, Changes)> {
    let mut draft = body.edit();
    let gone: Vec<FaceId> = body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !kept.contains(f))
        .collect();
    for f in gone {
        draft.remove_face(f);
    }
    let bare: Vec<EdgeId> = draft
        .edges()
        .filter(|e| e.fins().len() == 0)
        .map(scx_brep::Edge::id)
        .collect();
    for e in bare {
        draft.remove_edge(e);
    }
    let ends: BTreeSet<VertexId> = draft.edges().flat_map(|e| e.geometry().ends).collect();
    let lone: BTreeSet<VertexId> = draft
        .shells()
        .flat_map(|s| s.record().lone_vertices.clone())
        .collect();
    let loose: Vec<VertexId> = draft
        .vertices()
        .map(scx_brep::Vertex::id)
        .filter(|v| !ends.contains(v) && !lone.contains(v))
        .collect();
    for v in loose {
        draft.remove_vertex(v);
    }
    let used: BTreeSet<ShellId> = draft.faces().flat_map(|f| f.record().sides).collect();
    let empty: Vec<ShellId> = draft
        .shells()
        .filter(|s| {
            !used.contains(&s.id())
                && s.record().wires.is_empty()
                && s.record().lone_vertices.is_empty()
        })
        .map(scx_brep::Shell::id)
        .collect();
    for s in empty {
        draft.remove_shell(s);
    }
    let used: BTreeSet<RegionId> = draft.shells().map(|s| s.record().region).collect();
    let empty: Vec<RegionId> = draft
        .regions()
        .map(scx_brep::Region::id)
        .filter(|r| *r != RegionId::OUTSIDE && !used.contains(r))
        .collect();
    for r in empty {
        draft.remove_region(r);
    }
    draft.finish(&doc).ok()
}
