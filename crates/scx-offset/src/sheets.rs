// Written for solidcorex. Apache-2.0.
//! The offset surface as a body (research 80 row OF7, the pin's `offset_surface`): faces of a
//! body copied out at a distance, each on its surface's offset ([`offset_surfaces`]), then
//! joined where their edges meet.
//!
//! Each asked face becomes a sheet of one face on its offset surface. Its edges are the
//! source's moved with it: the image of an edge is the offset surface at the edge's pcurve
//! carried by the surface step's [`UvMap`](scx_surface::UvMap), a point
//! `S(p(t)) + d n(p(t))`. For the kinds the surface step gives in closed form that image is
//! a line or a circle (a plane's edge is translated, a cylinder's ruling and rim and a
//! sphere's circle are scaled about the axis or the centre), so the sheet's edge is one of
//! those, found from three points of the image and checked at nine more. The pcurves are
//! then the exact ones of [`Draft::exact_loops`](scx_brep::Draft::exact_loops) on the new
//! surface. The sheets are joined by [`scx_stitch::stitch`]: faces whose offsets meet along
//! an edge (neighbours moved to the same place) keep sharing it, across a sharp edge they
//! come apart, and a set of faces that closes up is a solid.
//!
//! A face whose offset is the [`Defined`](Route::Defined) or [`Identity`](Route::Identity)
//! route, and an edge whose image is neither a line nor a circle, are refused by name:
//! their edges need a curve-on-surface kind or a certified fit (research 77, `PK2`'s Open).

use std::collections::BTreeMap;

use core::fmt;

use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId,
    FaceRecord, FinishCause, LoopRecord, Operand, Origin, PcurveWriteError, RegionId, ShellRecord,
    TableFull, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2, Line};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{NoItems, SolidFault, StitchError, StitchRefusal, StitchReport, Want, stitch};

use crate::error::OffsetFacesError;
use crate::faces::{FaceOffset, offset_surfaces};
use crate::surface::Route;

/// How closely the three-point circle or line must hold at the nine points it is checked
/// at, relative to the size of the image (at least 1 mm).
const IMAGE: f64 = 1e-9;

/// One offset face in an [`OffsetSheets`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct SheetFace {
    /// The face's offset surface, with the distance, uv map and route that made it.
    pub offset: FaceOffset,
    /// The face in the result.
    pub face: FaceId,
}

/// Faces offset into a body ([`offset_sheets`]).
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct OffsetSheets {
    /// The body (sheets, or a solid when they close), its changes (sheet `i` is operand `i`)
    /// and the stitch's report.
    pub done: Done<NoItems>,
    /// Whether the faces close up into a solid: every edge has two faces and the body is
    /// oriented, its material inside.
    pub closed: bool,
    /// What the stitch joined.
    pub joined: StitchReport,
    /// Each asked face's offset and its face in the result, in the order asked.
    pub faces: Vec<SheetFace>,
}

/// Why an edge's image on the offset surface is no edge here.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EdgeImage {
    /// The edge's curve is neither a line nor a circle.
    Kind {
        /// The curve's kind.
        kind: &'static str,
    },
    /// The image of the line or circle is neither: the nine points checked are not on the
    /// line or circle through the first three (a cylinder's slanted section, an ellipse).
    Off {
        /// The farthest the image stands from the line or circle, mm.
        miss: f64,
    },
    /// The edge has a curve but its use on the face is a point, so there is no pcurve to carry:
    /// the source body's record is broken.
    NoPcurve,
}

/// Why faces have no offset body ([`offset_sheets`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OffsetSheetsError {
    /// No face asked.
    NoFaces,
    /// The `aim` is not finite and above zero.
    NotAim {
        /// The value.
        aim: f64,
    },
    /// A face has no offset surface ([`offset_surfaces`]).
    Faces(OffsetFacesError),
    /// The face's offset is a [`Route::Defined`] or [`Route::Identity`] surface: its edges
    /// need a curve on the surface (research 77, `PK2`'s Open).
    NeedsEdgeCurves {
        /// The face.
        face: FaceId,
        /// The route that made its surface.
        route: Route,
    },
    /// An edge of the face has no line or circle image on the offset surface.
    Edge {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
        /// Why.
        why: EdgeImage,
    },
    /// The edges' exact pcurves on the offset surface could not be written: the image stands
    /// off the surface or the loop does not close.
    Pcurves {
        /// The face.
        face: FaceId,
        /// Why.
        cause: PcurveWriteError,
    },
    /// The stitch refused or could not finish.
    Stitch(Box<StitchError>),
    /// The sheet's draft did not finish, a table ran out of ids, or the stitch lost a face:
    /// the operation's own fault.
    Defect(Box<DefectCause>),
}

/// The operation's own failures ([`OffsetSheetsError::Defect`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DefectCause {
    /// A sheet's draft did not finish.
    Finish(FinishCause),
    /// A table ran out of ids.
    Full,
    /// A source record is missing an entity it names.
    Absent,
    /// A result face of the stitch could not be found for a sheet.
    FaceLost {
        /// The sheet's place in the asked order.
        sheet: usize,
    },
}

impl OffsetSheetsError {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoFaces | Self::NotAim { .. } | Self::Pcurves { .. } => ErrorKind::Refused,
            Self::Faces(e) => e.kind(),
            Self::NeedsEdgeCurves { .. } | Self::Edge { .. } => ErrorKind::Unsupported,
            Self::Stitch(e) => stitch_kind(e),
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoFaces => "offset_sheets_no_faces",
            Self::NotAim { .. } => "offset_sheets_not_aim",
            Self::Faces(_) => "offset_sheets_faces",
            Self::NeedsEdgeCurves { .. } => "offset_sheets_needs_edge_curves",
            Self::Edge { .. } => "offset_sheets_edge_image",
            Self::Pcurves { .. } => "offset_sheets_pcurves",
            Self::Stitch(_) => "offset_sheets_stitch",
            Self::Defect(_) => "offset_sheets_defect",
        }
    }
}

const fn stitch_kind(e: &StitchError) -> ErrorKind {
    match e {
        StitchError::Refused(_) => ErrorKind::Refused,
        StitchError::Unsupported(_) => ErrorKind::Unsupported,
        StitchError::Exhausted { .. } => ErrorKind::Exhausted,
        StitchError::Cancelled => ErrorKind::Cancelled,
        _ => ErrorKind::Defect,
    }
}

impl fmt::Display for OffsetSheetsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFaces => f.write_str("no face to offset"),
            Self::NotAim { aim } => write!(f, "the aim {aim} is not finite and above zero"),
            Self::Faces(_) => f.write_str("a face has no offset surface"),
            Self::NeedsEdgeCurves { face, route } => write!(
                f,
                "face {face:?}: its offset is a {route:?} surface, whose edges need a curve on \
                 the surface"
            ),
            Self::Edge { face, edge, why } => match why {
                EdgeImage::Kind { kind } => write!(
                    f,
                    "face {face:?}, edge {edge:?}: a {kind} has no closed-form image"
                ),
                EdgeImage::Off { miss } => write!(
                    f,
                    "face {face:?}, edge {edge:?}: the image is not a line or circle (off by \
                     {miss})"
                ),
                EdgeImage::NoPcurve => {
                    write!(f, "face {face:?}, edge {edge:?}: no pcurve to carry")
                }
            },
            Self::Pcurves { face, .. } => {
                write!(f, "face {face:?}: no exact pcurves on the offset surface")
            }
            Self::Stitch(_) => f.write_str("the offset faces could not be stitched"),
            Self::Defect(c) => write!(f, "offset_sheets defect: {c:?}"),
        }
    }
}

impl std::error::Error for OffsetSheetsError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Faces(e) => Some(e),
            Self::Pcurves { cause, .. } => Some(cause),
            Self::Stitch(e) => Some(&**e),
            _ => None,
        }
    }
}

impl From<TableFull> for OffsetSheetsError {
    fn from(_: TableFull) -> Self {
        Self::Defect(Box::new(DefectCause::Full))
    }
}

fn absent() -> OffsetSheetsError {
    OffsetSheetsError::Defect(Box::new(DefectCause::Absent))
}

/// The faces `asks` of `body` copied out at their distances (away from the material, as
/// [`offset_surfaces`]) as one body: each on its offset surface, its edges moved with it, the
/// results joined and stitched where their edges lie within the document's coincidence.
///
/// Neighbours moved to the same place along their shared edge keep sharing it; across a
/// sharp edge they come apart (a block's two faces, moved by 1, have 8 edges and none
/// shared). A distance of zero copies the face. Faces that close up make a solid
/// ([`OffsetSheets::closed`]); otherwise the body is sheets. `body` is not changed.
///
/// `aim` is the fit tolerance [`offset_surfaces`] takes for the surfaces it has to fit; the
/// kinds taken here are closed forms and do not read it, but it must be finite and above
/// zero.
///
/// # Errors
///
/// - [`OffsetSheetsError::NoFaces`], [`OffsetSheetsError::NotAim`], before any work;
/// - [`OffsetSheetsError::Faces`] for a face with no offset surface, a repeated or absent
///   face, a collapse or fold (the first in the order asked);
/// - [`OffsetSheetsError::NeedsEdgeCurves`] and [`OffsetSheetsError::Edge`] (Unsupported)
///   for a face or edge this step does not carry yet;
/// - [`OffsetSheetsError::Pcurves`] where an image does not lie on its surface;
/// - [`OffsetSheetsError::Stitch`] for the stitch's refusals, budget and stop;
/// - [`OffsetSheetsError::Defect`] for the operation's own fault.
pub fn offset_sheets(
    body: &Brep,
    asks: &[(FaceId, Length)],
    aim: f64,
    cx: &mut Cx<'_>,
) -> Result<OffsetSheets, OffsetSheetsError> {
    if asks.is_empty() {
        return Err(OffsetSheetsError::NoFaces);
    }
    if !(aim.is_finite() && aim > 0.0) {
        return Err(OffsetSheetsError::NotAim { aim });
    }
    let mut budget = cx.budget();
    let made =
        offset_surfaces(body, asks, aim, &mut budget, cx.stop).map_err(OffsetSheetsError::Faces)?;
    let mut sheets = Vec::with_capacity(made.len());
    let mut sheet_faces = Vec::with_capacity(made.len());
    for m in &made {
        let (sheet, face) = sheet_of(body, m, *cx.doc)?;
        sheets.push(sheet);
        sheet_faces.push(face);
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    let (stitched, closed) = match stitch(&refs, Want::Solid, cx) {
        Ok(s) => (s, true),
        Err(StitchError::Refused(StitchRefusal::NotSolid {
            why: SolidFault::Open,
            ..
        })) => (
            stitch(&refs, Want::Sheets, cx).map_err(|e| OffsetSheetsError::Stitch(Box::new(e)))?,
            false,
        ),
        Err(e) => return Err(OffsetSheetsError::Stitch(Box::new(e))),
    };
    let mut faces = Vec::with_capacity(made.len());
    for (i, (offset, &sheet_face)) in made.into_iter().zip(&sheet_faces).enumerate() {
        let face = result_face(&stitched.done.changes, i, sheet_face).ok_or_else(|| {
            OffsetSheetsError::Defect(Box::new(DefectCause::FaceLost { sheet: i }))
        })?;
        faces.push(SheetFace { offset, face });
    }
    Ok(OffsetSheets {
        done: stitched.done,
        closed,
        joined: stitched.report,
        faces,
    })
}

/// Sheet `i`'s face in the stitched body: sheet 0 is edited in place and keeps its ids; the
/// others' faces are new, with the sheet's face as their operand origin.
fn result_face(changes: &Changes, i: usize, sheet_face: FaceId) -> Option<FaceId> {
    if i == 0 {
        return Some(sheet_face);
    }
    let operand = Operand::from_raw(u32::try_from(i).ok()?);
    changes
        .faces
        .created
        .iter()
        .find(|(_, o)| o.contains(Origin::Operand(operand, Entity::Face(sheet_face))))
        .map(|&(f, _)| f)
}

/// The face `made` of `body` as a sheet of one face on its offset surface, its edges moved
/// with it; the sheet and the face's id in it.
fn sheet_of(
    body: &Brep,
    made: &FaceOffset,
    doc: Document,
) -> Result<(Brep, FaceId), OffsetSheetsError> {
    let route = made.offset.route;
    if matches!(route, Route::Defined | Route::Identity) {
        return Err(OffsetSheetsError::NeedsEdgeCurves {
            face: made.face,
            route,
        });
    }
    let source = body.face(made.face).ok_or_else(absent)?;
    let rec = source.record();
    let mut sheet = Sheet {
        body,
        draft: Draft::new(),
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
    };
    let shell = sheet.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let mut loops: Vec<Vec<(EdgeId, Sense)>> = Vec::with_capacity(rec.loops.len());
    let mut copied: Vec<LoopRecord> = Vec::new();
    for lp in &rec.loops {
        let mut uses = Vec::with_capacity(lp.uses.len());
        let mut kept = Vec::with_capacity(lp.uses.len());
        for u in &lp.uses {
            let edge = match sheet.edges.get(&u.edge) {
                Some(&e) => e,
                None => sheet.edge_of(made, u)?,
            };
            uses.push((edge, u.sense));
            let mut moved = EdgeUse::new(edge, u.sense, u.geom.clone());
            moved.bound.clone_from(&u.bound);
            kept.push(moved);
        }
        loops.push(uses);
        copied.push(LoopRecord::new(kept));
    }
    let surface = made.offset.surface.clone();
    // A distance of zero keeps the surface, so the pcurves carry over as they are, whatever
    // the surface is; a moved one gets the exact pcurves of its new edges.
    let records = if route == Route::Unmoved {
        copied
    } else {
        sheet
            .draft
            .exact_loops(&surface, &loops, &doc)
            .map_err(|cause| OffsetSheetsError::Pcurves {
                face: made.face,
                cause,
            })?
    };
    let face = sheet
        .draft
        .add_face(FaceRecord::new(surface, [shell, shell], records))?;
    let (sheet, _) = sheet
        .draft
        .finish(&doc)
        .map_err(|u| OffsetSheetsError::Defect(Box::new(DefectCause::Finish(u.cause))))?;
    Ok((sheet, face))
}

/// A sheet being written: its draft and the source's vertices and edges as the draft has
/// them.
struct Sheet<'b> {
    body: &'b Brep,
    draft: Draft,
    vertices: BTreeMap<VertexId, VertexId>,
    edges: BTreeMap<EdgeId, EdgeId>,
}

impl Sheet<'_> {
    /// The vertex for source vertex `v`, made at `at` the first time.
    fn vertex(&mut self, v: VertexId, at: Point3) -> Result<VertexId, OffsetSheetsError> {
        if let Some(&w) = self.vertices.get(&v) {
            return Ok(w);
        }
        let w = self.draft.add_vertex(VertexRecord::new(at))?;
        self.vertices.insert(v, w);
        Ok(w)
    }

    /// The draft's edge for the source edge `use`d, moved with the surface: the source's
    /// own for a distance of zero, else its image.
    fn edge_of(&mut self, made: &FaceOffset, u: &EdgeUse) -> Result<EdgeId, OffsetSheetsError> {
        let geom = self.body.edge(u.edge).ok_or_else(absent)?.geometry();
        let fail = |why| OffsetSheetsError::Edge {
            face: made.face,
            edge: u.edge,
            why,
        };
        let moved = made.offset.route != Route::Unmoved;
        let image = |t: f64, pc: &Curve2| {
            let at = made.offset.map.apply(pc.point(t));
            made.offset.surface.point(at)
        };
        let new = match (&geom.shape, &u.geom) {
            (EdgeShape::Collapsed, use_geom) => {
                let p = match use_geom {
                    UseGeom::Point(p) => *p,
                    // A pole's edge runs along the surface's `u` at one `v`: one point in space.
                    UseGeom::Pcurve { curve, interval } => curve.point(interval.min()),
                };
                let at = if moved {
                    point_image(made, p)
                } else {
                    self.body
                        .vertex(geom.ends[0])
                        .ok_or_else(absent)?
                        .record()
                        .point
                };
                let v = self.vertex(geom.ends[0], at)?;
                EdgeGeom::new(EdgeShape::Collapsed, [v, v])
            }
            (EdgeShape::Curve { curve, interval }, use_geom) => {
                let (shape, ends) = if moved {
                    let UseGeom::Pcurve { curve: pc, .. } = use_geom else {
                        return Err(fail(EdgeImage::NoPcurve));
                    };
                    let (c, iv) = curve_image(curve, *interval, |t| image(t, pc)).map_err(fail)?;
                    let ends = [image(interval.min(), pc), image(interval.max(), pc)];
                    (
                        EdgeShape::Curve {
                            curve: c,
                            interval: iv,
                        },
                        ends,
                    )
                } else {
                    let ends = [curve.point(interval.min()), curve.point(interval.max())];
                    (geom.shape.clone(), ends)
                };
                let (a, b) = (geom.ends[0], geom.ends[1]);
                let va = self.vertex(a, self.start_point(moved, a, ends[0])?)?;
                let vb = if a == b {
                    va
                } else {
                    self.vertex(b, self.start_point(moved, b, ends[1])?)?
                };
                EdgeGeom::new(shape, [va, vb])
            }
        };
        let id = self.draft.add_edge(new)?;
        self.edges.insert(u.edge, id);
        Ok(id)
    }

    /// Where a vertex goes: the image's end for a moved face, the source's own point else.
    fn start_point(
        &self,
        moved: bool,
        v: VertexId,
        image: Point3,
    ) -> Result<Point3, OffsetSheetsError> {
        if moved {
            return Ok(image);
        }
        Ok(self.body.vertex(v).ok_or_else(absent)?.record().point)
    }
}

/// The offset surface's point for the source's `uv`.
fn point_image(made: &FaceOffset, uv: Point2) -> Point3 {
    made.offset.surface.point(made.offset.map.apply(uv))
}

/// The line or circle that `point_at` traces over `interval`, for a source `curve` of the
/// same kind, over `[0, 1]` for a line and `[0, span]` for a circle, from the image of the
/// interval's start towards its end.
fn curve_image(
    curve: &Curve,
    interval: Extent1d,
    point_at: impl Fn(f64) -> Point3,
) -> Result<(Curve, Extent1d), EdgeImage> {
    let (t0, t1) = (interval.min(), interval.max());
    let span = t1 - t0;
    let at = |f: f64| point_at(t0 + f * span);
    match curve {
        Curve::Line(_) => {
            let (p, q) = (at(0.0), at(1.0));
            let line = Line::new(p, q - p).map_err(|_| EdgeImage::Off { miss: f64::NAN })?;
            let scale = 1.0_f64.max(p.max_dimension()).max(q.max_dimension());
            check(|f| line.point(f), &at, scale)?;
            let unit = Extent1d::new(0.0, 1.0).ok_or(EdgeImage::Off { miss: f64::NAN })?;
            Ok((Curve::Line(line), unit))
        }
        Curve::Circle(_) => {
            // Three well-apart points: the ends and the middle of an arc to a half turn, a
            // third of the way and two thirds past it.
            let fs = if span <= core::f64::consts::PI {
                [0.0, 0.5, 1.0]
            } else {
                [0.0, 1.0 / 3.0, 2.0 / 3.0]
            };
            let [a, b, c] = fs.map(&at);
            let off = || EdgeImage::Off {
                miss: f64::INFINITY,
            };
            let circle = circle_through(a, b, c).ok_or_else(off)?;
            let scale = 1.0_f64
                .max(circle.radius().mm())
                .max(a.max_dimension())
                .max(circle.frame().origin().max_dimension());
            check(|f| circle.point(f * span), &at, scale)?;
            let iv = Extent1d::new(0.0, span).ok_or_else(off)?;
            Ok((Curve::Circle(circle), iv))
        }
        Curve::Ellipse(_) => Err(EdgeImage::Kind { kind: "ellipse" }),
        Curve::Parabola(_) => Err(EdgeImage::Kind { kind: "parabola" }),
        Curve::Hyperbola(_) => Err(EdgeImage::Kind { kind: "hyperbola" }),
        Curve::Nurbs(_) => Err(EdgeImage::Kind {
            kind: "nurbs curve",
        }),
        _ => Err(EdgeImage::Kind { kind: "curve" }),
    }
}

/// The nine fractions `k/8`: the candidate (`new`, over the same fraction) against the
/// image (`at`) within [`IMAGE`] times `scale`.
fn check(
    new: impl Fn(f64) -> Point3,
    at: &impl Fn(f64) -> Point3,
    scale: f64,
) -> Result<(), EdgeImage> {
    let mut miss = 0.0_f64;
    for k in 0..=8 {
        let f = f64::from(k) / 8.0;
        let m = (new(f) - at(f)).length();
        if m.is_nan() {
            return Err(EdgeImage::Off { miss: f64::NAN });
        }
        miss = miss.max(m);
    }
    if miss <= IMAGE * scale {
        Ok(())
    } else {
        Err(EdgeImage::Off { miss })
    }
}

/// The circle through `a`, `b`, `c` in that order, counter-clockwise about its axis, whose
/// angle is zero at `a`; `None` where they are collinear to rounding.
fn circle_through(a: Point3, b: Point3, c: Point3) -> Option<Circle> {
    let (ab, ac) = (b - a, c - a);
    let n = ab.cross(ac);
    let n2 = n.length_squared();
    let scale = ab.length_squared().max(ac.length_squared());
    if n2.is_nan() || n2 <= 1e-24 * scale * scale {
        return None;
    }
    let to_centre: Vec3 =
        (n.cross(ab) * ac.length_squared() + ac.cross(n) * ab.length_squared()) * (0.5 / n2);
    let centre = a + to_centre;
    let radius = to_centre.length();
    let frame = Frame::new(centre, n, a - centre)?;
    Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()
}
