// Written for solidcorex. Apache-2.0.
//! Deformations of bodies by closed-form maps (research 75 §5.5, 77 §5.1-§5.2): [`deform`]
//! moves a whole body by a [`VolumeMap`] (a bend, twist, unbend or a chain of them) where
//! every face and edge has an exact image by rule, and refuses by name where one has not.
//!
//! The topology is unchanged: the same ids, loops, uses, senses and shells, and nothing is
//! stitched. Each record is mapped by its kind's rule:
//!
//! - **Faces.** The surface by [`VolumeMap::image`], `near` the middle of the first edge of
//!   the face's outer loop that has a curve (a point of the face, fixed by the face alone).
//! - **Edges.** The curve by VM2's rules alone ([`VolumeMap::exact_image_curve`]), its
//!   interval by the image's [`CurveParam`](scx_surface::CurveParam). A rule checks the edge
//!   against the map's domain (the bend's `u > 0`, `|v| <= pi d`; the unbend's axis and
//!   cut). VM2's certified fit is not taken: a fitted edge has no pcurve the exact writer
//!   makes.
//! - **Vertices.** By [`VolumeMap::map`].
//! - **Pcurves.** Kept where the face's image keeps its uv ([`Uv::Same`]) and every edge of
//!   it keeps its parameter: then `S'(p(t)) = M(S(p(t))) = M(C(t)) = C'(t)`. Otherwise
//!   written again from the new edges by [`Draft::write_pcurves`](scx_brep::Draft).
//! - **Sides and fins.** Kept: every map keeps orientation (the Jacobian's determinant is
//!   `u / d`, `d / r` or one, all positive on the domain), so each face's front and each
//!   edge's radial order stay.
//! - **Accuracy.** A recorded bound grows by at most [`VolumeMap::stretch`] over the
//!   entity's box, as [`Draft::transform`](scx_brep::Draft) scales it: a bound within the
//!   resolution is kept as `None` unless the map stretches, a certificate becomes
//!   `Unproven`.
//!
//! Where a face or an edge leaves the domain the map is one to one on, the result would
//! fold or tear: [`DeformRefusal`] names the face (and the edge) and the cause. Checking the
//! boundary is enough: each domain is convex in the coordinates its rules read (`u > 0`,
//! `|v| <= pi d` is a half slab), and a loop winding round the unbend's axis crosses its
//! cut. Where no rule names an exact image, [`DeformUnsupported`] names it: the in-volume
//! procedural kind (PK4) is its answer, not built here.

use core::fmt;
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{
    Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, FinishCause, Finished, Loop,
    PcurveWriteError,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stopped};
use scx_num::cert::{Basis, Cert, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_surface::{CurveImage, CurveNot, CurveParam, Image, NotExact, Surface, Uv, VolumeMap};

/// A deformation has no items to skip: it finishes whole or fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

/// Why [`deform`] did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DeformError {
    /// The body leaves the domain the map is one to one on.
    Refused(DeformRefusal),
    /// The map is valid on the body and this method has no exact image for a part of it.
    Unsupported(DeformUnsupported),
    /// The budget ran out.
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The method failed on a valid body: a bug.
    Defect(DeformDefect),
}

/// Where the body leaves the map's domain. `edge` is the edge that does, `None` when the
/// face's surface alone shows it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum DeformRefusal {
    /// The face reaches the bend's or the unbend's axis.
    MeetsAxis {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: Option<EdgeId>,
    },
    /// The face lies on or across the unbend's cut, where its image splits in two.
    OnCut {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: Option<EdgeId>,
    },
    /// The face reaches past the bend's angular range `|v| <= pi d`.
    OutsideDomain {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: Option<EdgeId>,
    },
}

/// What has no exact image here.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DeformUnsupported {
    /// No rule names the face's surface's image: the in-volume kind (PK4) or a fit (VM2).
    Surface {
        /// The face.
        face: FaceId,
    },
    /// No rule names the edge's curve's image (a line the twist takes to a helix, say).
    Curve {
        /// The face whose loop met the edge first.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// An edge on no face (a wire) whose curve has no exact image, or leaves the domain.
    Wire {
        /// The edge.
        edge: EdgeId,
    },
    /// A face with no edge under a map with a bend or unbend step: its domain is checked
    /// from its boundary, which it has not.
    Loopless {
        /// The face.
        face: FaceId,
    },
    /// The moved face needs a pcurve the exact writer has no form for (a fitted one).
    Pcurve {
        /// The face.
        face: FaceId,
        /// The writer's cause, of kind `Unsupported`.
        cause: PcurveWriteError,
    },
}

/// The method's own failure on a valid body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DeformDefect {
    /// The exact pcurve writer refused a moved face whose edges are exact images.
    Pcurve {
        /// The face.
        face: FaceId,
        /// The writer's cause.
        cause: PcurveWriteError,
    },
    /// A point, interval or bound of the entity is not finite after the map.
    Overflow {
        /// The entity.
        entity: Entity,
    },
    /// The deformed draft did not finish.
    Finish(Box<FinishCause>),
}

impl DeformError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(DeformRefusal::MeetsAxis { .. }) => "meets_axis",
            Self::Refused(DeformRefusal::OnCut { .. }) => "on_cut",
            Self::Refused(DeformRefusal::OutsideDomain { .. }) => "outside_domain",
            Self::Unsupported(DeformUnsupported::Surface { .. }) => "surface_image_pending",
            Self::Unsupported(DeformUnsupported::Curve { .. }) => "curve_image_pending",
            Self::Unsupported(DeformUnsupported::Wire { .. }) => "wire_image_pending",
            Self::Unsupported(DeformUnsupported::Loopless { .. }) => "loopless_face",
            Self::Unsupported(DeformUnsupported::Pcurve { .. }) => "pcurve_pending",
            Self::Exhausted { .. } => "exhausted",
            Self::Cancelled => "cancelled",
            Self::Defect(DeformDefect::Pcurve { .. }) => "pcurve",
            Self::Defect(DeformDefect::Overflow { .. }) => "overflow",
            Self::Defect(DeformDefect::Finish(_)) => "finish",
        }
    }

    /// The face and edge a domain cause names, or the face alone.
    fn not_exact(why: Why, face: FaceId, edge: Option<EdgeId>) -> Self {
        match why {
            Why::MeetsAxis => Self::Refused(DeformRefusal::MeetsAxis { face, edge }),
            Why::OnCut => Self::Refused(DeformRefusal::OnCut { face, edge }),
            Why::OutsideDomain => Self::Refused(DeformRefusal::OutsideDomain { face, edge }),
            Why::NoRule => match edge {
                Some(edge) => Self::Unsupported(DeformUnsupported::Curve { face, edge }),
                None => Self::Unsupported(DeformUnsupported::Surface { face }),
            },
        }
    }
}

/// Why a face's or an edge's image is not taken: VM1's and VM2's causes, as [`deform`] reads
/// them.
#[derive(Clone, Copy, Debug)]
enum Why {
    MeetsAxis,
    OnCut,
    OutsideDomain,
    /// No rule names an exact image (or the span is not finite, which no finished edge has).
    NoRule,
}

impl From<NotExact> for Why {
    fn from(why: NotExact) -> Self {
        match why {
            NotExact::MeetsAxis => Self::MeetsAxis,
            NotExact::OnCut => Self::OnCut,
            NotExact::OutsideDomain => Self::OutsideDomain,
            // `NoRule`, and any cause VM1 adds later, is an image not built yet.
            _ => Self::NoRule,
        }
    }
}

impl From<CurveNot> for Why {
    fn from(why: CurveNot) -> Self {
        match why {
            CurveNot::MeetsAxis => Self::MeetsAxis,
            CurveNot::OnCut => Self::OnCut,
            CurveNot::OutsideDomain => Self::OutsideDomain,
            _ => Self::NoRule,
        }
    }
}

impl From<Exhausted> for DeformError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted { limit: e.limit }
    }
}

impl From<Stopped> for DeformError {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}

impl fmt::Display for DeformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let at = |f: &mut fmt::Formatter<'_>, face: &FaceId, edge: &Option<EdgeId>| match edge {
            Some(e) => write!(f, "deform: {face}, {e}: "),
            None => write!(f, "deform: {face}: "),
        };
        match self {
            Self::Refused(DeformRefusal::MeetsAxis { face, edge }) => {
                at(f, face, edge)?;
                f.write_str("reaches the map's axis")
            }
            Self::Refused(DeformRefusal::OnCut { face, edge }) => {
                at(f, face, edge)?;
                f.write_str("lies on or across the unbend's cut")
            }
            Self::Refused(DeformRefusal::OutsideDomain { face, edge }) => {
                at(f, face, edge)?;
                f.write_str("reaches past the bend's angular range")
            }
            Self::Unsupported(DeformUnsupported::Surface { face }) => {
                write!(f, "deform: {face}: no exact image of its surface")
            }
            Self::Unsupported(DeformUnsupported::Curve { face, edge }) => {
                write!(f, "deform: {face}, {edge}: no exact image of its curve")
            }
            Self::Unsupported(DeformUnsupported::Wire { edge }) => {
                write!(f, "deform: wire {edge}: no exact image in the map's domain")
            }
            Self::Unsupported(DeformUnsupported::Loopless { face }) => write!(
                f,
                "deform: {face}: no boundary to check against the bend's domain"
            ),
            Self::Unsupported(DeformUnsupported::Pcurve { face, cause }) => {
                write!(f, "deform: {face}: {cause}")
            }
            Self::Exhausted { limit } => write!(f, "deform: the budget of {limit} ran out"),
            Self::Cancelled => f.write_str("deform: stopped"),
            Self::Defect(DeformDefect::Pcurve { face, cause }) => {
                write!(f, "deform: {face}: the pcurve writer refused it: {cause}")
            }
            Self::Defect(DeformDefect::Overflow { entity }) => {
                write!(f, "deform: {entity} overflows")
            }
            Self::Defect(DeformDefect::Finish(cause)) => {
                write!(f, "deform: the body did not finish: {cause}")
            }
        }
    }
}

impl std::error::Error for DeformError {}

type Result<T> = core::result::Result<T, DeformError>;

/// The map has a bend or unbend step, whose domain a face is checked against.
fn has_domain(map: &VolumeMap) -> bool {
    match map {
        VolumeMap::Bend(_) | VolumeMap::Unbend(_) => true,
        VolumeMap::Chain(maps) => maps.iter().any(has_domain),
        VolumeMap::Twist(_) => false,
    }
}

/// A recorded bound after a map that stretches distances by at most `grow` (the rule of
/// `Draft::transform`): `None` (within the resolution `zone`) stays so unless the map
/// stretches; a bound scales, `None` again at or under the zone; a certificate read the old
/// geometry, so it is kept `Unproven`, scaled. `Err` where the scaled bound is not finite.
fn scaled(
    rec: Option<&Arc<Recorded>>,
    grow: f64,
    zone: Length,
) -> core::result::Result<Option<Arc<Recorded>>, ()> {
    let Some(rec) = rec else {
        if grow <= 1.0 {
            return Ok(None);
        }
        let acc = Accuracy::new(zone * grow).ok_or(())?;
        return Ok(Some(Arc::new(Recorded {
            acc,
            basis: Basis::Measured,
        })));
    };
    let certified = matches!(rec.basis, Basis::Certified(_));
    if grow <= 1.0 && !certified {
        return Ok(Some(Arc::clone(rec)));
    }
    let k = grow.max(1.0);
    let acc = rec.acc.length() * k;
    if acc.mm() <= zone.mm() {
        return Ok(None);
    }
    let up = |mut c: Cert| {
        c.bound = c.bound * k;
        c
    };
    let basis = match rec.basis {
        Basis::Certified(c) | Basis::Unproven(c) => Basis::Unproven(up(c)),
        b => b,
    };
    let acc = Accuracy::new(acc).ok_or(())?;
    Ok(Some(Arc::new(Recorded { acc, basis })))
}

/// An edge's new geometry.
struct EdgeImage {
    shape: EdgeShape,
    accuracy: Option<Arc<Recorded>>,
    /// Its parameter is kept.
    same: bool,
}

/// A face's new surface, and whether its pcurves are made again.
struct FaceImage {
    id: FaceId,
    surface: Surface,
    rewrite: bool,
}

/// The images of `body`'s edges, by slot, with each one's stretch bound.
struct Edges<'m> {
    map: &'m VolumeMap,
    zone: Length,
    images: Vec<Option<EdgeImage>>,
    grows: Vec<f64>,
}

impl Edges<'_> {
    /// Images `edge` if it is not yet; `refuse` names a cause.
    fn image(
        &mut self,
        edge: Edge<'_, Finished>,
        budget: &mut Budget,
        refuse: impl Fn(Why) -> DeformError,
    ) -> Result<bool> {
        let id = edge.id();
        let at = id.index();
        if let Some(Some(done)) = self.images.get(at) {
            return Ok(done.same);
        }
        budget.charge(1)?;
        let g = edge.geometry();
        let (shape, same) = match &g.shape {
            EdgeShape::Curve { curve, interval } => {
                match self.map.exact_image_curve(curve, *interval) {
                    Ok(Some(CurveImage::Exact { curve, over, param })) => {
                        forward(curve, over, param)
                    }
                    // No rule, or a kind of image VM2 adds later.
                    Ok(_) => return Err(refuse(Why::NoRule)),
                    Err(why) => return Err(refuse(why.into())),
                }
            }
            EdgeShape::Collapsed => (EdgeShape::Collapsed, true),
        };
        // A box the unbend has no bound on reaches its axis.
        // The edge's own enclosure in the map's frame first, since a world box of a small
        // edge turned back into a skew frame can reach an axis the edge does not; the world
        // box is the fallback.
        let own = match &g.shape {
            EdgeShape::Curve { curve, interval } => {
                let pad = g.accuracy.as_ref().map_or(0.0, |r| r.acc.length().mm()) + self.zone.mm();
                self.map
                    .stretch_curve(curve, *interval, pad * (1.0 + 4.0 * f64::EPSILON))
            }
            EdgeShape::Collapsed => None,
        };
        let grow = own
            .or_else(|| edge.bounding_box().and_then(|b| self.map.stretch(&b)))
            .ok_or_else(|| refuse(Why::MeetsAxis))?;
        let accuracy =
            scaled(g.accuracy.as_ref(), grow, self.zone).map_err(|()| overflow(id.into()))?;
        let (Some(slot), Some(g)) = (self.images.get_mut(at), self.grows.get_mut(at)) else {
            return Err(overflow(id.into()));
        };
        *slot = Some(EdgeImage {
            shape,
            accuracy,
            same,
        });
        *g = grow;
        Ok(same)
    }

    fn grow(&self, id: EdgeId) -> f64 {
        self.grows.get(id.index()).copied().unwrap_or(1.0)
    }
}

/// The edge's image running the edge's way: an image whose parameter runs against the
/// source's (`CurveParam::Affine` with a negative scale) is reversed, `C'(s) = C(-s)` over
/// the negated span, so the edge's vertices, senses and fins stay. The `bool` is whether
/// the parameter is the source's.
fn forward(curve: Curve, over: Extent1d, param: CurveParam) -> (EdgeShape, bool) {
    match param {
        CurveParam::Same => (
            EdgeShape::Curve {
                curve,
                interval: over,
            },
            true,
        ),
        CurveParam::Affine { scale, .. } if scale < 0.0 => (
            EdgeShape::Curve {
                curve: curve.reversed(),
                interval: over.negated(),
            },
            false,
        ),
        CurveParam::Affine { .. } => (
            EdgeShape::Curve {
                curve,
                interval: over,
            },
            false,
        ),
    }
}

fn overflow(entity: Entity) -> DeformError {
    DeformError::Defect(DeformDefect::Overflow { entity })
}

/// `body` moved by `map`, every face, edge and vertex by its exact image (module docs), in
/// `body.edit()`; the topology and ids are kept.
///
/// One unit of `cx`'s budget per face, edge and vertex, and one per use whose pcurve is
/// made again; the stop flag is polled per face.
///
/// # Errors
///
/// - [`DeformError::Refused`] where a face or edge leaves the map's domain (the axis, the
///   unbend's cut, past `pi d`), naming the face and the edge;
/// - [`DeformError::Unsupported`] where no rule names an exact image, or the moved face
///   needs a fitted pcurve;
/// - [`DeformError::Exhausted`], [`DeformError::Cancelled`];
/// - [`DeformError::Defect`] for an overflow or a draft that does not finish.
pub fn deform(body: &Brep, map: &VolumeMap, cx: &mut Cx<'_>) -> Result<Done<NoItems>> {
    let mut budget = cx.budget();
    let zone = cx.doc.resolution().zone();
    let bounded = has_domain(map);

    // Every image first, faces in id order and each face's edges in loop order: the first
    // face whose loop meets an edge is the one a refusal names.
    let mut edges = Edges {
        map,
        zone,
        images: Vec::new(),
        grows: vec![1.0; body.edge_slots()],
    };
    edges.images.resize_with(body.edge_slots(), || None);
    let mut faces = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        cx.stop.check()?;
        budget.charge(1)?;
        let id = face.id();
        let near = face
            .loops()
            .next()
            .into_iter()
            .flat_map(Loop::uses)
            .find_map(|u| match &u.edge().geometry().shape {
                EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
                EdgeShape::Collapsed => None,
            });
        let near = match near {
            Some(p) => p,
            None if bounded => {
                return Err(DeformError::Unsupported(DeformUnsupported::Loopless {
                    face: id,
                }));
            }
            // The twist's rules read no point.
            None => Point3::new(0.0, 0.0, 0.0),
        };
        let (surface, uv) = match map.image(face.surface(), near) {
            Image::Exact { surface, uv } => (surface, uv),
            Image::NotExact(why) => return Err(DeformError::not_exact(why.into(), id, None)),
        };
        let mut same = uv == Uv::Same;
        for u in face.uses() {
            let edge = u.edge();
            let eid = edge.id();
            same &= edges.image(edge, &mut budget, |why| {
                DeformError::not_exact(why, id, Some(eid))
            })?;
        }
        faces.push(FaceImage {
            id,
            surface,
            rewrite: !same,
        });
    }
    // Wire edges, on no face.
    for edge in body.edges() {
        let eid = edge.id();
        edges.image(edge, &mut budget, |_| {
            DeformError::Unsupported(DeformUnsupported::Wire { edge: eid })
        })?;
    }
    let mut vertices = Vec::with_capacity(body.vertices().len());
    for v in body.vertices() {
        budget.charge(1)?;
        let id = v.id();
        let point = map.map(v.point());
        if !point.is_finite() {
            return Err(overflow(id.into()));
        }
        let reach = v.accuracy().map_or(zone, |r| r.acc.length());
        let grow = Extent3d::from_point(v.point())
            .and_then(|b| b.expanded(reach.mm() + zone.mm()))
            .and_then(|b| map.stretch(&b))
            .ok_or_else(|| overflow(id.into()))?;
        let accuracy =
            scaled(v.record().accuracy.as_ref(), grow, zone).map_err(|()| overflow(id.into()))?;
        vertices.push((id, point, accuracy));
    }
    // The kept uses' bounds, scaled by their edges' stretch.
    let mut bounds = Vec::new();
    for f in faces.iter().filter(|f| !f.rewrite) {
        let mut b = Vec::new();
        for u in body.face(f.id).into_iter().flat_map(Face::uses) {
            let edge = u.edge().id();
            b.push(
                scaled(u.record().bound.as_ref(), edges.grow(edge), zone)
                    .map_err(|()| overflow(edge.into()))?,
            );
        }
        bounds.push((f.id, b));
    }

    // Write them: vertices, edges, each face's surface (and its uses' bounds where its
    // pcurves are kept), then the pcurves made again from the new edges.
    let mut draft = body.edit();
    for (id, point, accuracy) in vertices {
        if let Some(v) = draft.vertex_mut(id) {
            v.point = point;
            v.accuracy = accuracy;
        }
    }
    for edge in body.edges() {
        let id = edge.id();
        let Some(Some(image)) = edges.images.get_mut(id.index()).map(Option::take) else {
            continue;
        };
        if let Some(g) = draft.edge_mut(id) {
            g.shape = image.shape;
            g.accuracy = image.accuracy;
        }
    }
    for f in &faces {
        if let Some(rec) = draft.face_mut(f.id) {
            rec.surface = f.surface.clone();
        }
    }
    for (id, b) in bounds {
        if let Some(rec) = draft.face_mut(id) {
            let uses = rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut());
            for (u, b) in uses.zip(b) {
                u.bound = b;
            }
        }
    }
    for f in faces.iter().filter(|f| f.rewrite) {
        let uses = body.face(f.id).map_or(0, |v| v.uses().count());
        budget.charge(uses as u64)?;
        draft.write_pcurves(f.id, cx.doc).map_err(|cause| {
            if cause.kind() == ErrorKind::Unsupported {
                DeformError::Unsupported(DeformUnsupported::Pcurve { face: f.id, cause })
            } else {
                DeformError::Defect(DeformDefect::Pcurve { face: f.id, cause })
            }
        })?;
    }
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| DeformError::Defect(DeformDefect::Finish(Box::new(u.cause))))?;
    Ok(Done::new(out, changes, Report::empty(budget.used())))
}
