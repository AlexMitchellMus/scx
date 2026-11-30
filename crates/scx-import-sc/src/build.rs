// Written for solidcorex. Apache-2.0.
//! A body record as a kernel draft, by the kernel's checked constructors (research 86 §7,
//! `IS2`).
//!
//! [`build`] validates the record ([`Brep::validate`](crate::record::Brep::validate)), makes
//! every curve and surface ([`curve`], [`surface`]) and adds each entity to a
//! [`Draft`] in the record's order, so a record position is the entity's id
//! ([`Index`]): vertices, edges (each its curve over its interval, ends at the vertices), then
//! regions, shells and faces. It returns the draft unfinished: finishing it ([`Draft::finish`])
//! runs the kernel's structure and geometry checks, which is the opening's decision (`IS3`).
//!
//! What the record is mapped to, and what the kernel gives where the record is silent:
//!
//! - **Regions and shells.** Region 0 is the kernel's outside. A closed shell (listed by two
//!   regions) is two kernel shells, one in the region it encloses and one in the region around
//!   it; an open, wire or vertex shell is one. A face's two sides are those shells: its normal
//!   side is the region that is not material (the surrounding one for a solid, the void for a
//!   void), as the pin's `to_kernel` has it, turned by the oriented face's `forward`.
//! - **Loops.** Loops are kept as written, relative to the surface's natural normal; the first
//!   is the outer one. A vertex loop is a loop of one collapsed edge at that vertex.
//! - **Pcurves.** The record's pcurves are in the uv of its surface's form: a conic's NURBS
//!   form, a plane's `origin + u a + v b`, a spline's own knots. On a face the kernel holds as
//!   an analytic kind, that is not the kernel's uv, so the record's are not read: each use gets
//!   the kernel's exact pcurve from its edge and the surface ([`Draft::exact_loops`]), as
//!   `scx-step` does for a file's `PCURVE`s. A use with no exact pcurve (an edge that is a
//!   spline) is fitted ([`Draft::fitted_loops`]) under the caller's budget, and on a face whose
//!   geometry is a spline the record's own pcurve is handed to the fitter ([`Given`]) for each
//!   use whose edge has no form: there the record's uv is the kernel's and the edge's
//!   parameter the record's. Finishing the draft checks every pcurve against its edge. The
//!   record's structure check has already seen that each pcurve runs over its edge's interval.
//! - **Tolerances.** Neither the body's, an edge's nor a vertex's tolerance is stored in the
//!   draft: the kernel's checks run at the [`Document`]'s resolution. A form is proved on its
//!   label within the body's tolerance (a face) or the edge's.
//! - **Definitions.** A face whose record is a ball patch, a placed revolution or a blend
//!   keeps its form as the geometry, and its record is returned in [`Built::stored`] so the
//!   definition is not lost (86 Q13). An intersection curve has no constructor from its leader
//!   and is refused.

mod error;
mod geom;

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, FittedUse, Given,
    LoopRecord, PcurveWriteError, RegionId, ShellId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;

use crate::record::{self, Brep, Loop, Shell, Site, StructureCause};

pub use error::{BuildCause, BuildError};
pub use geom::{EdgeCurve, Kept, Why};

/// An edge's curve and interval as the kernel's: see the [module](self) for what is proved.
///
/// # Errors
///
/// [`BuildError`] at [`Site::Body`] for a curve whose numbers the kernel refuses, a form that is
/// not its label, or an intersection curve.
pub fn curve(edge: &record::Edge, allowance_mm: f64) -> Result<EdgeCurve, BuildError> {
    geom::edge_curve(edge, allowance_mm).map_err(|c| BuildError::at(Site::Body, c))
}

/// A face's surface as the kernel's, and whether its form is its geometry.
///
/// # Errors
///
/// As [`curve`], for a face.
pub fn surface(face: &record::Face, allowance_mm: f64) -> Result<(Surface, Kept), BuildError> {
    geom::surface(face, allowance_mm).map_err(|c| BuildError::at(Site::Body, c))
}

/// Where each record entity went: the id of the entity at each record position.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Index {
    /// Regions; the first is [`RegionId::OUTSIDE`].
    pub regions: Vec<RegionId>,
    /// Shells.
    pub shells: Vec<ShellIds>,
    /// Faces.
    pub faces: Vec<FaceId>,
    /// Edges (collapsed edges the build adds for vertex loops come after them, unnamed).
    pub edges: Vec<EdgeId>,
    /// Vertices.
    pub vertices: Vec<VertexId>,
}

/// The kernel shells of one record shell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ShellIds {
    /// The shell in the region the record shell encloses (a closed shell), or the one shell
    /// of an open, wire or vertex shell, in its region.
    pub inside: ShellId,
    /// A closed shell's other shell, in the region around it.
    pub outside: Option<ShellId>,
}

/// A face whose surface is its form, and why.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FormFace {
    /// The face's position in the record.
    pub face: u32,
    /// Why.
    pub why: Why,
}

/// A face's definition kept as data.
#[derive(Debug, Clone, PartialEq)]
pub struct Stored {
    /// The face's position in the record.
    pub face: u32,
    /// Its record surface: a ball patch, a placed revolution or a blend.
    pub surface: record::Surface,
}

/// A record built into a draft.
#[derive(Debug)]
pub struct Built {
    /// The draft, not yet finished.
    pub draft: Draft,
    /// Where each record entity went.
    pub index: Index,
    /// The faces whose geometry is their form.
    pub forms: Vec<FormFace>,
    /// The definitions kept as data.
    pub stored: Vec<Stored>,
    /// Each use the fitter wrote a pcurve for, with its face's position in the record.
    pub fitted: Vec<(u32, FittedUse)>,
}

/// The error for a position the record's tables do not hold: the structure check has seen that
/// every one does, so this is the type's way of not indexing.
fn missing(site: Site) -> BuildError {
    BuildError::at(site, BuildCause::Structure(StructureCause::Reference))
}

fn at<T: Copy>(table: &[T], i: u32, site: Site) -> Result<T, BuildError> {
    table.get(i as usize).copied().ok_or_else(|| missing(site))
}

fn full(site: Site) -> impl Fn(scx_brep::TableFull) -> BuildError {
    move |e| BuildError::at(site, BuildCause::TableFull(e))
}

/// Which shell lists what: the shells' kernel ids and how each face is used.
struct Plan {
    /// Per shell: the regions listing it, with whether it is that region's outer shell.
    listed: Vec<Vec<(usize, bool)>>,
}

fn plan(body: &Brep) -> Plan {
    let mut listed = vec![Vec::new(); body.shells.len()];
    for (r, region) in body.regions.iter().enumerate() {
        for (k, &s) in region.shells.iter().enumerate() {
            if let Some(l) = listed.get_mut(s as usize) {
                l.push((r, r > 0 && k == 0));
            }
        }
    }
    Plan { listed }
}

/// The body as a draft.
///
/// Fitting a pcurve is work: it is charged to `budget` and polled against `stop`.
///
/// # Errors
///
/// [`BuildError`]: the record is not well formed ([`BuildCause::Structure`]), a curve or
/// surface does not build, a pcurve cannot be written, a sheet's face is used backward or a face
/// is used by two shells (both [`Unsupported`](scx_num::error::ErrorKind::Unsupported)).
pub fn build(
    body: &Brep,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Built, BuildError> {
    body.validate()?;
    let mut draft = Draft::new();
    let mut index = Index::default();

    for (i, v) in body.vertices.iter().enumerate() {
        let id = draft
            .add_vertex(VertexRecord::new(p3(v.point)))
            .map_err(full(Site::Vertex(i as u32)))?;
        index.vertices.push(id);
    }
    let mut intervals: Vec<Extent1d> = Vec::with_capacity(body.edges.len());
    for (i, e) in body.edges.iter().enumerate() {
        let site = Site::Edge(i as u32);
        let made = geom::edge_curve(e, e.tolerance).map_err(|c| BuildError::at(site, c))?;
        let [a, z] = e.vertices;
        let ends = [at(&index.vertices, a, site)?, at(&index.vertices, z, site)?];
        let id = draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: made.curve,
                    interval: made.interval,
                },
                ends,
            ))
            .map_err(full(site))?;
        index.edges.push(id);
        intervals.push(made.interval);
    }

    // Regions: the first is the outside already in the draft.
    index.regions.push(RegionId::OUTSIDE);
    for (r, region) in body.regions.iter().enumerate().skip(1) {
        let id = draft
            .add_region(!region.void)
            .map_err(full(Site::Region(r as u32)))?;
        index.regions.push(id);
    }

    // Shells: a closed shell is one in each region that lists it.
    let plan = plan(body);
    for (s, shell) in body.shells.iter().enumerate() {
        let site = Site::Shell(s as u32);
        let listed = plan.listed.get(s).ok_or_else(|| missing(site))?;
        let mut make = |region: usize| -> Result<ShellId, BuildError> {
            let region_id = index
                .regions
                .get(region)
                .copied()
                .ok_or_else(|| missing(site))?;
            let mut rec = ShellRecord::new(region_id);
            if listed.len() == 1 || listed.iter().any(|&(r, outer)| r == region && outer) {
                let edges = |list: &[u32]| -> Result<Vec<EdgeId>, BuildError> {
                    list.iter().map(|&e| at(&index.edges, e, site)).collect()
                };
                match shell {
                    Shell::Faces { wires, .. } => rec.wires = edges(wires)?,
                    Shell::Wire { edges: list } => rec.wires = edges(list)?,
                    Shell::Vertex { vertex } => {
                        rec.lone_vertices = vec![at(&index.vertices, *vertex, site)?];
                    }
                }
            }
            draft.add_shell(rec).map_err(full(site))
        };
        let ids = if let [a, b] = listed.as_slice() {
            // Inside first: the region it is the outer shell of.
            let (inside, other) = if a.1 { (a.0, b.0) } else { (b.0, a.0) };
            let i = make(inside)?;
            let o = make(other)?;
            ShellIds {
                inside: i,
                outside: Some(o),
            }
        } else {
            let (region, _) = *listed.first().ok_or_else(|| missing(site))?;
            ShellIds {
                inside: make(region)?,
                outside: None,
            }
        };
        index.shells.push(ids);
    }

    // Each face's uses: the shells and their senses.
    let mut uses: Vec<Vec<(usize, bool)>> = vec![Vec::new(); body.faces.len()];
    for (s, shell) in body.shells.iter().enumerate() {
        if let Shell::Faces { faces, .. } = shell {
            for f in faces {
                if let Some(u) = uses.get_mut(f.face as usize) {
                    u.push((s, f.forward));
                }
            }
        }
    }

    let mut forms = Vec::new();
    let mut stored = Vec::new();
    let mut fitted = Vec::new();
    for (fi, f) in body.faces.iter().enumerate() {
        let site = Site::Face(fi as u32);
        let sides = match uses.get(fi).map(Vec::as_slice) {
            Some([(s, forward)]) => sides(body, &plan, &index, *s, *forward)
                .ok_or_else(|| BuildError::at(site, BuildCause::BackwardSheetFace))?,
            _ => return Err(BuildError::at(site, BuildCause::SharedFace)),
        };
        let (surf, kept) = geom::surface(f, body.tolerance).map_err(|c| BuildError::at(site, c))?;
        if let Kept::Form(why) = kept {
            forms.push(FormFace {
                face: fi as u32,
                why,
            });
            if matches!(
                f.surface,
                record::Surface::BallPatch { .. }
                    | record::Surface::PlacedRevolution { .. }
                    | record::Surface::Blend { .. }
            ) {
                stored.push(Stored {
                    face: fi as u32,
                    surface: f.surface.clone(),
                });
            }
        }
        let all = loops(&mut draft, &index, f, site)?;
        let edge_loops: Vec<Vec<(EdgeId, Sense)>> = all
            .iter()
            .filter_map(|l| match l {
                LoopIn::Edges(e) => Some(e.clone()),
                LoopIn::Vertex(..) => None,
            })
            .collect();
        let given = if matches!(surf, Surface::Nurbs(_)) {
            givens(body, &intervals, f, &edge_loops)
        } else {
            Vec::new()
        };
        let pc = |c| BuildError::at(site, BuildCause::Pcurve(c));
        let (written, used) =
            write_loops(&draft, &surf, &edge_loops, &given, *doc, budget, stop).map_err(pc)?;
        fitted.extend(used.into_iter().map(|u| (fi as u32, u)));
        let mut written = written.into_iter();
        let mut records = Vec::with_capacity(all.len());
        for l in &all {
            records.push(match l {
                LoopIn::Edges(_) => written
                    .next()
                    .ok_or_else(|| pc(PcurveWriteError::NoCurveUse { lp: 0 }))?,
                LoopIn::Vertex(c, v) => {
                    vertex_loop(&draft, &surf, *c, *v, budget, stop).map_err(pc)?
                }
            });
        }
        let id = draft
            .add_face(FaceRecord::new(surf, sides, records))
            .map_err(full(site))?;
        index.faces.push(id);
    }
    Ok(Built {
        draft,
        index,
        forms,
        stored,
        fitted,
    })
}

/// The two sides of a face the shell `s` uses `forward`: `[front, back]`, front the side its
/// natural normal points to. `None` for an open shell's face used backward.
fn sides(body: &Brep, plan: &Plan, index: &Index, s: usize, forward: bool) -> Option<[ShellId; 2]> {
    let ids = *index.shells.get(s)?;
    match ids.outside {
        None => forward.then_some([ids.inside, ids.inside]),
        Some(outside) => {
            // The normal points out of the material: out of a solid region the shell encloses
            // (into the region around it), into a void it encloses.
            let enclosed = plan.listed.get(s)?.iter().find(|l| l.1).map(|l| l.0)?;
            let into_void = body.regions.get(enclosed).is_some_and(|r| r.void);
            let (normal, other) = if into_void {
                (ids.inside, outside)
            } else {
                (outside, ids.inside)
            };
            Some(if forward {
                [normal, other]
            } else {
                [other, normal]
            })
        }
    }
}

/// A face's loop as the writer takes it, or a lone vertex.
enum LoopIn {
    Edges(Vec<(EdgeId, Sense)>),
    /// A vertex loop: its collapsed edge and its vertex.
    Vertex(EdgeId, VertexId),
}

/// A face's loops as edge ids and senses; a vertex loop gets a collapsed edge there.
fn loops(
    draft: &mut Draft,
    index: &Index,
    f: &record::Face,
    site: Site,
) -> Result<Vec<LoopIn>, BuildError> {
    let mut out = Vec::with_capacity(f.loops.len());
    for l in &f.loops {
        out.push(match l {
            Loop::Edges { edges } => LoopIn::Edges(
                edges
                    .iter()
                    .map(|u| {
                        let sense = if u.forward {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        };
                        Ok((at(&index.edges, u.edge, site)?, sense))
                    })
                    .collect::<Result<_, BuildError>>()?,
            ),
            Loop::Vertex { vertex } => {
                let v = at(&index.vertices, *vertex, site)?;
                let c = draft
                    .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
                    .map_err(full(site))?;
                LoopIn::Vertex(c, v)
            }
        });
    }
    Ok(out)
}

/// A vertex loop's record: the one collapsed use standing at the vertex's uv on the surface.
fn vertex_loop(
    draft: &Draft,
    surface: &Surface,
    edge: EdgeId,
    vertex: VertexId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<LoopRecord, PcurveWriteError> {
    let at = draft
        .vertex(vertex)
        .map(scx_brep::Vertex::point)
        .ok_or_else(|| {
            PcurveWriteError::Absent(scx_brep::Absent {
                entity: vertex.into(),
            })
        })?;
    let foot = surface
        .invert(at, None, None, budget, stop)
        .map_err(|_| PcurveWriteError::Pending { edge })?;
    Ok(LoopRecord::new(vec![EdgeUse::new(
        edge,
        Sense::Forward,
        UseGeom::Point(foot.foot().at),
    )]))
}

fn p3([x, y, z]: [f64; 3]) -> scx_num::vector3d::Point3 {
    scx_num::vector3d::Point3::new(x, y, z)
}

/// The face's loops written as the exact writer gives them; where it has no closed form, as the
/// fitter does, handed `given`.
fn write_loops(
    draft: &Draft,
    surface: &Surface,
    loops: &[Vec<(EdgeId, Sense)>],
    given: &[Given],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<LoopRecord>, Vec<FittedUse>), PcurveWriteError> {
    match draft.exact_loops(surface, loops, &doc) {
        Ok(r) => Ok((r, Vec::new())),
        Err(PcurveWriteError::NeedsFit { .. }) => {
            draft.fitted_loops(surface, loops, given, &doc, budget, stop)
        }
        Err(e) => Err(e),
    }
}

/// The record's pcurves of a face whose geometry is a spline, for each use whose edge has no
/// form (the record's parameter is the edge's): its uv is the kernel's.
fn givens(
    body: &Brep,
    intervals: &[Extent1d],
    f: &record::Face,
    loops: &[Vec<(EdgeId, Sense)>],
) -> Vec<Given> {
    let mut out = Vec::new();
    let edge_loops = f.loops.iter().filter_map(|l| match l {
        Loop::Edges { edges } => Some(edges),
        Loop::Vertex { .. } => None,
    });
    for (uses, edges) in edge_loops.zip(loops) {
        for (u, &(edge, sense)) in uses.iter().zip(edges) {
            let (Some(e), Some(&interval)) = (
                body.edges.get(u.edge as usize),
                intervals.get(u.edge as usize),
            ) else {
                continue;
            };
            if e.nurbs.is_some()
                || out
                    .iter()
                    .any(|g: &Given| g.edge == edge && g.sense == sense)
            {
                continue;
            }
            let Some(pcurve) = pcurve(&u.pcurve) else {
                continue;
            };
            out.push(Given {
                edge,
                sense,
                pcurve,
                interval,
                bound: None,
            });
        }
    }
    out
}

/// A record pcurve as the kernel's NURBS curve in uv; `None` where it is not one (the fitter
/// then fits the use).
fn pcurve(c: &record::Curve2) -> Option<Curve2> {
    let n = match c {
        record::Curve2::Spline { knots, points } => {
            let kv =
                KnotVector::new(knots.len().checked_sub(points.len() + 1)?, knots.clone()).ok()?;
            NurbsCurve::new(kv, points.clone(), None).ok()?
        }
        record::Curve2::RationalSpline { knots, homogeneous } => {
            let kv = KnotVector::new(
                knots.len().checked_sub(homogeneous.len() + 1)?,
                knots.clone(),
            )
            .ok()?;
            let weighted = homogeneous.iter().map(|h| [h[0], h[1]]).collect();
            let weights = homogeneous.iter().map(|h| h[2]).collect();
            NurbsCurve::from_homogeneous(kv, weighted, weights).ok()?
        }
    };
    Some(Curve2::Nurbs(Arc::new(n)))
}
