// Written for solidcorex. Apache-2.0.
//! A body moved by an affine map (research 63 §6.5 BR6, §6.12): [`Draft::transform`].
//!
//! Each record is mapped by its kind's own edit: a vertex's point by the map, an edge's
//! curve by `Curve::transformed` (CU5) and a face's surface by `Surface::transformed`
//! (SU7). The topology is kept: the same ids, loops, uses and senses. What follows the
//! map:
//!
//! - **Parameters.** An edge's interval moves by its curve's [`ParamShift`]. A use's
//!   pcurve is kept where its surface's [`UvMap`] is the identity and its edge's shift is
//!   none (a sphere, a torus or a NURBS face under any map it takes, a curve that keeps its
//!   parameter): `S'(p(t)) = A S(p(t)) = A C(t) = C'(t)`. Otherwise a line in uv (every
//!   planar line's and every ruling's pcurve, and a pole's segment) is mapped by the
//!   `UvMap`, an affine map of uv that keeps the line a line and its parameter; any other
//!   pcurve is made again by `pcurve_of` on the new curve and surface and moved by whole
//!   periods to start where the `UvMap` takes the old one's start, so the loop keeps its
//!   period window.
//! - **Orientation.** A map whose determinant is negative (a mirror) turns the surface's
//!   natural normal to the image of the old back side: `S_u' x S_v'` is `det(A) A^-T`
//!   times `S_u x S_v` over the `UvMap`'s determinant, positive for every kind. So each
//!   face's two sides swap, and each edge's radial order reverses (counter-clockwise about
//!   the direction becomes clockwise). The loops, use senses and pcurves stay: the uv
//!   orientation is the `UvMap`'s, which keeps it. This is the pin's mirror (the faceuse
//!   shells swap and the radial order of the edge uses reverses).
//! - **Accuracy.** A distance grows by at most the map's largest scale: for a similarity
//!   its scale, otherwise the Frobenius norm of its linear part (an upper bound). Every
//!   recorded bound is that times its reach (the recorded one, or the resolution for
//!   `None`), kept as `None` at or under the resolution. A certificate read the old
//!   geometry, so under any map but the identity it is kept as `Unproven`, scaled.
//!
//! - **Refit (04 row 128, FT6).** A cylinder, cone, sphere or torus under a map that is not
//!   a similarity has no image of its kind. Its face becomes the exact NURBS image
//!   `to_nurbs(box)` mapped by its control points, over the box of the face's uses (their
//!   pcurves' certified enclosures, padded by 1/64 of the width where the domain has
//!   room, at most a period in a turn, inside a half turn and on the apex's side of a cone),
//!   with the identity `UvMap`: the image keeps the kind's uv (63 D13). So a pcurve whose
//!   edge's parameter is unshifted is kept, `S'(p(t)) = A S(p(t)) = A C(t) = C'(t)`, and no
//!   pcurve is fitted for it. A shifted one (a circle become an ellipse on its principal
//!   axes) is moved onto the new parameter exactly where its kind allows (a line, an angle
//!   line or wave, a NURBS curve's knots); any other is fitted by `spline_pcurve` to the old
//!   curve on the old surface, through its closed-form inverse, and its knots moved. That
//!   fit's certified gap, scaled, is the use's bound, kept as `Unproven` (it read the old
//!   geometry). A procedural revolution stays refused (`map_not_similar`,
//!   [`ErrorKind::Unsupported`]; 04 PK1), as does a face with no loops whose domain is
//!   unbounded.
//!
//! The transform is all or nothing: every new record is made first and written only when
//! all are, through the draft's writes, so each face's and edge's cells are reset and
//! [`Draft::finish`] reports every moved record as `replaced` with `Touch::Geometry`.

use core::fmt;
use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_curve::{
    AngleAxis, AngleLine2, AngleWave2, Circle2, Curve2, CurveError, Ellipse2, Hyperbola2, Line2,
    ParamShift,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{
    PcurveAim, PcurveError, PcurveFitError, Surface, SurfaceError, UvMap, pcurve_of, spline_pcurve,
};

use super::Draft;
use crate::document::Document;
use crate::id::{EdgeId, Entity, FaceId};
use crate::record::{EdgeShape, EdgeUse, FaceRecord, LoopRecord, UseGeom};

/// Why [`Draft::transform`] refused. The draft is unchanged.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TransformError {
    /// The map has an entry that is not finite.
    MapNotFinite,
    /// The map is not proved regular: it may flatten a direction.
    MapSingular,
    /// An edge's curve is not attached yet.
    Pending {
        /// The edge.
        edge: EdgeId,
    },
    /// A face's surface refused the map, or its refit image could not be made: a procedural
    /// revolution under a map that is not a similarity is [`SurfaceError::NotSimilar`]
    /// (unsupported), as is an analytic face with no loops and an unbounded domain; a refit
    /// box `to_nurbs` refuses gives its cause.
    Surface {
        /// The face.
        face: FaceId,
        /// The surface's refusal.
        cause: SurfaceError,
    },
    /// An edge's curve refused the map.
    Curve {
        /// The edge.
        edge: EdgeId,
        /// The curve's refusal.
        cause: CurveError,
    },
    /// A use's pcurve could not be made on the moved face.
    Pcurve {
        /// The face.
        face: FaceId,
        /// The use's edge.
        edge: EdgeId,
        /// Why `pcurve_of` refused.
        cause: PcurveError,
    },
    /// A use's pcurve is of a kind that cannot follow the face's parameters: a pole's
    /// segment that is not a line, or a pcurve that must move by whole periods and is
    /// neither a line nor an angle line.
    PcurveKind {
        /// The face.
        face: FaceId,
        /// The use's edge.
        edge: EdgeId,
    },
    /// A use's pcurve on a refit image (a surface of revolution under a map that is not a
    /// similarity) could not be fitted: its edge's parameter moved and its pcurve's kind
    /// cannot follow it exactly, and `spline_pcurve` refused.
    Fit {
        /// The face.
        face: FaceId,
        /// The use's edge.
        edge: EdgeId,
        /// Why the fit refused.
        cause: PcurveFitError,
    },
    /// A face's use names an edge the draft does not hold (a dangling reference, which
    /// `finish` would also refuse).
    MissingEdge {
        /// The face.
        face: FaceId,
        /// The missing edge.
        edge: EdgeId,
    },
    /// A point, an interval or an accuracy of the entity overflows under the map.
    Overflow {
        /// The entity.
        entity: Entity,
    },
}

impl TransformError {
    /// The kind: the surface's, curve's or pcurve's own for theirs (so a surface of
    /// revolution under a map that is not a similarity is [`ErrorKind::Unsupported`]),
    /// [`ErrorKind::Unsupported`] for a pcurve kind, and [`ErrorKind::Refused`] otherwise.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Surface { cause, .. } => cause.kind(),
            Self::Curve { cause, .. } => cause.kind(),
            Self::Pcurve { cause, .. } => cause.kind(),
            Self::Fit { cause, .. } => cause.kind(),
            Self::PcurveKind { .. } => ErrorKind::Unsupported,
            Self::MapNotFinite
            | Self::MapSingular
            | Self::Pending { .. }
            | Self::MissingEdge { .. }
            | Self::Overflow { .. } => ErrorKind::Refused,
        }
    }

    /// The stable name: the cause's own where there is one (`map_not_similar` for a
    /// surface of revolution under a map that is not a similarity).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::MapNotFinite => "map_not_finite",
            Self::MapSingular => "map_singular",
            Self::Pending { .. } => "edge_pending",
            Self::Surface { cause, .. } => cause.name(),
            Self::Curve { cause, .. } => cause.name(),
            Self::Pcurve { cause, .. } => cause.name(),
            Self::Fit { cause, .. } => cause.name(),
            Self::PcurveKind { .. } => "pcurve_kind_unmapped",
            Self::MissingEdge { .. } => "use_edge_missing",
            Self::Overflow { .. } => "transform_overflow",
        }
    }
}

impl fmt::Display for TransformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MapNotFinite => f.write_str("transform: the map is not finite"),
            Self::MapSingular => f.write_str("transform: the map is not proved regular"),
            Self::Pending { edge } => write!(f, "transform: edge {edge} has no curve yet"),
            Self::Surface { face, cause } => write!(f, "transform: face {face}: {cause}"),
            Self::Curve { edge, cause } => write!(f, "transform: edge {edge}: {cause}"),
            Self::Pcurve { face, edge, cause } => {
                write!(f, "transform: face {face}, use of edge {edge}: {cause}")
            }
            Self::Fit { face, edge, cause } => {
                write!(f, "transform: face {face}, use of edge {edge}: {cause}")
            }
            Self::PcurveKind { face, edge } => write!(
                f,
                "transform: face {face}, use of edge {edge}: this pcurve kind cannot follow \
                 the face's parameters"
            ),
            Self::MissingEdge { face, edge } => {
                write!(
                    f,
                    "transform: face {face} uses edge {edge}, which is not in the draft"
                )
            }
            Self::Overflow { entity } => write!(f, "transform: {entity} overflows"),
        }
    }
}

impl core::error::Error for TransformError {}

type Result<T> = core::result::Result<T, TransformError>;

/// The roundings within which the map is taken as a similarity, as the curve and surface
/// edits take it (research 63 §3.9).
const SIMILAR: f64 = 16.0 * f64::EPSILON;

/// How far the map can stretch a distance: the scale of a similarity (one within
/// [`SIMILAR`] of one, so a rigid motion leaves every bound as it was), and otherwise the
/// Frobenius norm of the linear part, which is at least its largest singular value.
fn stretch(a: &Affine) -> f64 {
    let axes = [a.x_axis(), a.y_axis(), a.z_axis()];
    let similar = axes.iter().enumerate().all(|(i, p)| {
        axes.iter().skip(i + 1).all(|q| {
            let (pp, qq, pq) = (p.dot(*p), q.dot(*q), p.dot(*q));
            (pp - qq).abs() <= SIMILAR * (pp + qq) && pq.abs() <= SIMILAR * (pp + qq)
        })
    });
    if similar {
        let k = axes.iter().map(|v| v.length()).sum::<f64>() / 3.0;
        if (k - 1.0).abs() <= SIMILAR { 1.0 } else { k }
    } else {
        axes.iter().map(|v| v.dot(*v)).sum::<f64>().sqrt()
    }
}

/// The sign of the linear part's determinant, for a map proved regular.
fn mirrors(a: &Affine) -> bool {
    let (x, y, z): (Vec3, Vec3, Vec3) = (a.x_axis(), a.y_axis(), a.z_axis());
    x.dot(y.cross(z)) < 0.0
}

/// The recorded bounds after the map.
struct Bounds {
    grow: f64,
    zone: Length,
    /// `None`'s image where the map stretches: one record shared by every entity.
    widened_zone: Option<Arc<Recorded>>,
}

impl Bounds {
    fn new(grow: f64, zone: Length) -> Option<Self> {
        let widened = zone * grow;
        let widened_zone = if grow > 1.0 {
            Some(Arc::new(Recorded {
                acc: Accuracy::new(widened)?,
                basis: Basis::Measured,
            }))
        } else {
            None
        };
        Some(Self {
            grow,
            zone,
            widened_zone,
        })
    }

    /// `rec`'s image: `None` where it is within the resolution; `Overflow` naming `entity`
    /// where the scaled bound is not finite.
    fn map(&self, rec: Option<&Arc<Recorded>>, entity: Entity) -> Result<Option<Arc<Recorded>>> {
        let Some(rec) = rec else {
            return Ok(self.widened_zone.clone());
        };
        let certified = matches!(rec.basis, Basis::Certified(_));
        if self.grow == 1.0 && !certified {
            return Ok(Some(Arc::clone(rec)));
        }
        let acc = rec.acc.length() * self.grow;
        if acc.mm() <= self.zone.mm() {
            return Ok(None);
        }
        let scaled = |mut c: Cert| {
            c.bound = c.bound * self.grow;
            c
        };
        let basis = match rec.basis {
            Basis::Certified(c) | Basis::Unproven(c) => Basis::Unproven(scaled(c)),
            b => b,
        };
        let acc = Accuracy::new(acc).ok_or(TransformError::Overflow { entity })?;
        Ok(Some(Arc::new(Recorded { acc, basis })))
    }

    /// The length a bound reaches: the recorded one, or the resolution.
    fn reach(&self, rec: Option<&Arc<Recorded>>) -> Length {
        rec.map_or(self.zone, |r| r.acc.length())
    }
}

/// An edge's new geometry part, and how its parameter moved.
pub(super) struct EdgeImage {
    pub(super) id: EdgeId,
    pub(super) shape: EdgeShape,
    pub(super) accuracy: Option<Arc<Recorded>>,
    pub(super) shift: ParamShift,
}

impl Draft {
    /// Moves the whole body by `a`, in place: every vertex, edge and face mapped by its
    /// kind's edit, the topology kept, and under a mirror each face's sides swapped and each
    /// edge's radial order reversed (module docs). Recorded bounds scale with the map, the
    /// resolution taken from `doc` for those within it.
    ///
    /// The identity writes nothing. A [`Draft::finish`] after it reports every record the
    /// map moved as replaced with [`Touch::Geometry`](crate::Touch::Geometry).
    ///
    /// # Errors
    ///
    /// [`TransformError`], leaving the draft unchanged: a map not finite or not proved
    /// regular, an edge with no curve, and a record whose edit refuses the map, among them
    /// a procedural revolution under a map that is not a similarity (`map_not_similar`,
    /// unsupported), and a refit use whose fit refuses ([`TransformError::Fit`]).
    pub fn transform(&mut self, a: &Affine, doc: &Document) -> Result<()> {
        if *a == Affine::IDENTITY {
            return Ok(());
        }
        if !a.is_finite() {
            return Err(TransformError::MapNotFinite);
        }
        if !a.is_regular(0.0).is_yes() {
            return Err(TransformError::MapSingular);
        }
        if let Some(&edge) = self.pending.first() {
            return Err(TransformError::Pending { edge });
        }
        let mirror = mirrors(a);
        let zone = doc.resolution().zone();
        let bounds = Bounds::new(stretch(a), zone).ok_or(TransformError::MapNotFinite)?;

        // Make every new record first: nothing is written unless all are made.
        let vertices = self
            .t
            .vertices
            .iter()
            .map(|(id, v)| {
                let overflow = || TransformError::Overflow { entity: id.into() };
                let point = a.apply(v.point);
                if !point.is_finite() {
                    return Err(overflow());
                }
                let accuracy = bounds.map(v.accuracy.as_ref(), id.into())?;
                Ok((id, point, accuracy))
            })
            .collect::<Result<Vec<_>>>()?;
        let edges = self
            .t
            .edges
            .iter()
            .map(|(id, g)| {
                let overflow = || TransformError::Overflow { entity: id.into() };
                let (shape, shift) = match &g.shape {
                    EdgeShape::Curve { curve, interval } => {
                        let (curve, shift) = curve
                            .transformed(a)
                            .map_err(|cause| TransformError::Curve { edge: id, cause })?;
                        let interval = shift.extent(*interval).ok_or_else(overflow)?;
                        (EdgeShape::Curve { curve, interval }, shift)
                    }
                    EdgeShape::Collapsed => (EdgeShape::Collapsed, ParamShift::NONE),
                };
                let accuracy = bounds.map(g.accuracy.as_ref(), id.into())?;
                Ok(EdgeImage {
                    id,
                    shape,
                    accuracy,
                    shift,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let edge_image = |id: EdgeId| {
            edges
                .binary_search_by_key(&id, |e| e.id)
                .ok()
                .and_then(|i| edges.get(i))
        };
        let faces = self
            .t
            .faces
            .iter()
            .map(|(id, f)| {
                // A surface of revolution under a map that is not a similarity: its exact
                // NURBS image over the box of its uses, in the same uv (module docs, Refit).
                let (surface, uv, refit) = match f.surface.transformed(a) {
                    Ok((s, uv)) => (s, uv, false),
                    Err(SurfaceError::NotSimilar) => {
                        (refit_image(id, f, a)?, UvMap::IDENTITY, true)
                    }
                    Err(cause) => return Err(TransformError::Surface { face: id, cause }),
                };
                let [[p, q], [r, s]] = uv.matrix();
                let swap = mirror != (p * s - q * r < 0.0);
                let loops = f
                    .loops
                    .iter()
                    .map(|l| {
                        let uses = l
                            .uses
                            .iter()
                            .map(|u| {
                                let image =
                                    edge_image(u.edge).ok_or(TransformError::MissingEdge {
                                        face: id,
                                        edge: u.edge,
                                    })?;
                                let bound = bounds.map(u.bound.as_ref(), u.edge.into())?;
                                // The pcurve is made to the larger of the use's and
                                // the edge's bounds: either can part it from the surface.
                                let reach = bounds
                                    .reach(bound.as_ref())
                                    .max(bounds.reach(image.accuracy.as_ref()));
                                // `pcurve_of` reads the approximation tolerance, half the zone.
                                // A recorded bound is above the zone, so the fallback to the
                                // document's resolution never fires.
                                let res = Resolution::new(reach * 2.0)
                                    .unwrap_or_else(|| doc.resolution());
                                let (geom, bound) = if refit {
                                    let old = self.t.edges.get(u.edge).map(|g| &g.shape);
                                    let made = refit_use(id, u, image, old, &f.surface, *doc)?;
                                    let fitted = bounds.map(made.bound.as_ref(), u.edge.into())?;
                                    (made.geom, wider(bound, fitted))
                                } else {
                                    (use_image(id, u, image, &surface, &uv, res)?, bound)
                                };
                                let mut out = EdgeUse::new(u.edge, u.sense, geom);
                                out.bound = bound;
                                Ok(out)
                            })
                            .collect::<Result<Vec<_>>>()?;
                        Ok(LoopRecord::new(uses))
                    })
                    .collect::<Result<Vec<_>>>()?;
                let sides = if swap {
                    [f.sides[1], f.sides[0]]
                } else {
                    f.sides
                };
                Ok((id, FaceRecord::new(surface, sides, loops)))
            })
            .collect::<Result<Vec<_>>>()?;

        // Write them, through the writes that log each record and reset its cells.
        for (id, point, accuracy) in vertices {
            if let Some(v) = self.vertex_mut(id) {
                v.point = point;
                v.accuracy = accuracy;
            }
        }
        for e in edges {
            if let Some(g) = self.edge_mut(e.id) {
                g.shape = e.shape;
                g.accuracy = e.accuracy;
            }
            if mirror {
                self.touched.fins(&self.t, e.id);
            }
            if mirror && let Some(adj) = self.t.adjacency.get_mut(e.id) {
                adj.fins.reverse();
            }
        }
        for (id, record) in faces {
            self.put_face(id, record);
        }
        Ok(())
    }

    /// Puts `record` in the face's place as [`Draft::face_mut`] writes it, logged, with fresh
    /// cells, but without copying the record it replaces.
    fn put_face(&mut self, id: FaceId, record: FaceRecord) {
        self.touched.face(&self.t, id);
        if let Some(face) = self.t.faces.get_mut(id) {
            self.log.face_written(id, face);
            *face = Arc::new(record);
        }
    }
}

/// A use's image in its moved face's uv (module docs, Parameters).
pub(super) fn use_image(
    face: FaceId,
    u: &EdgeUse,
    edge: &EdgeImage,
    surface: &Surface,
    uv: &UvMap,
    res: Resolution,
) -> Result<UseGeom> {
    let kind = || TransformError::PcurveKind { face, edge: u.edge };
    let (curve, interval) = match &u.geom {
        UseGeom::Point(p) => return Ok(UseGeom::Point(uv.apply(*p))),
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    let unshifted = edge.shift == ParamShift::NONE;
    if unshifted && near_identity(uv) {
        return Ok(u.geom.clone());
    }
    if unshifted && let Curve2::Line(l) = curve {
        let [[p, q], [r, s]] = uv.matrix();
        let d = l.direction();
        let line = Line2::new(
            uv.apply(l.origin()),
            Vec2::new(p * d.x + q * d.y, r * d.x + s * d.y),
        )
        .map_err(|cause| TransformError::Curve {
            edge: u.edge,
            cause,
        })?;
        return Ok(UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval,
        });
    }
    if unshifted && let Some(mapped) = mapped(curve, uv, &surface.domain()) {
        return Ok(UseGeom::Pcurve {
            curve: mapped,
            interval,
        });
    }
    let EdgeShape::Curve {
        curve: moved,
        interval: over,
    } = &edge.shape
    else {
        return Err(kind());
    };
    let made = pcurve_of(moved, surface, *over, res).map_err(|cause| TransformError::Pcurve {
        face,
        edge: u.edge,
        cause,
    })?;
    let at = uv.apply(start(curve, interval, u.sense));
    let made = aligned(made, *over, u.sense, at, &surface.domain()).ok_or_else(kind)?;
    Ok(UseGeom::Pcurve {
        curve: made,
        interval: *over,
    })
}

/// `uv` applied to `curve` where the image is of the same kind with the same parameter
/// (FU1, 63 §6.12 open question 2), for an edge whose parameter the map kept: then the image
/// pcurve is `uv ∘ p`, exactly as for a line, and needs no `pcurve_of`.
///
/// - A circle, an ellipse or a hyperbola's branch under a uniform scale `(k, k)`, `k > 0`
///   (a plane under a similarity): the centre mapped, the semi-axes times `k`, the axes and
///   sense kept.
/// - An angle line or an angle wave under a diagonal map (a cylinder's `(k, k)`, a cone's
///   `(1, k)`): the angle coordinate keeps its angle, on the new surface's arcs, when its
///   scale is the ratio of the new period to the old to [`SIMILAR`] and it has no offset; the
///   other coordinate is mapped as a line's.
///
/// `None` for anything else (a parabola, whose parameter a scale stretches, so its edge is
/// shifted; a NURBS pcurve; a map with a shear), which `pcurve_of` makes again.
fn mapped(curve: &Curve2, uv: &UvMap, domain: &UvDomain) -> Option<Curve2> {
    let [[p, q], [r, s]] = uv.matrix();
    if q != 0.0 || r != 0.0 {
        return None;
    }
    let [cu, cv] = uv.offset();
    let uniform = p == s && p > 0.0;
    match curve {
        Curve2::Circle(c) if uniform => {
            let frame = c.frame().moved_to(uv.apply(c.frame().origin()))?;
            Circle2::new(frame, c.radius() * p, c.sense())
                .ok()
                .map(Curve2::Circle)
        }
        Curve2::Ellipse(e) if uniform => {
            let frame = e.frame().moved_to(uv.apply(e.frame().origin()))?;
            Ellipse2::new(frame, e.semi_x() * p, e.semi_y() * p, e.sense())
                .ok()
                .map(Curve2::Ellipse)
        }
        Curve2::Hyperbola(h) if uniform => {
            let frame = h.frame().moved_to(uv.apply(h.frame().origin()))?;
            Hyperbola2::new(frame, h.semi_x() * p, h.semi_y() * p, h.sense())
                .ok()
                .map(Curve2::Hyperbola)
        }
        Curve2::AngleLine(l) => {
            let (scale, shift, other, at, period) = match l.axis() {
                AngleAxis::U => (p, cu, s, cv, domain.u.period()),
                AngleAxis::V => (s, cv, p, cu, domain.v.period()),
            };
            let arcs = rescaled(l.arcs(), scale, shift, period)?;
            AngleLine2::new(
                arcs,
                l.axis(),
                l.start(),
                l.sense(),
                other * l.other() + at,
                other * l.rate(),
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        Curve2::AngleWave(w) => {
            let arcs = rescaled(w.arcs(), p, cu, domain.u.period())?;
            let (ac, asin) = w.amplitudes();
            AngleWave2::new(
                arcs,
                w.start(),
                w.sense(),
                s * w.mean() + cv,
                s * ac,
                s * asin,
            )
            .ok()
            .map(Curve2::AngleWave)
        }
        _ => None,
    }
}

/// The arcs of the new surface's angle direction, where the map scales that coordinate by
/// `scale` with no offset, and that is the ratio of its new period to the old (a turn), or
/// one (the sphere's half turn, which has no period).
fn rescaled(arcs: Arcs, scale: f64, shift: f64, period: Option<f64>) -> Option<Arcs> {
    if shift != 0.0 {
        return None;
    }
    if !arcs.is_turn() {
        return (scale == 1.0 && period.is_none()).then_some(arcs);
    }
    let period = period?;
    ((scale * arcs.length() - period).abs() <= SIMILAR * period).then(|| Arcs::turn(period))
}

/// Whether `uv` is the identity to [`SIMILAR`]: a rigid motion's, whose scale is the mean
/// of lengths each within rounding of one. The pcurve kept under it is off by at most
/// `16 eps |uv|`, under the rounding of evaluating the surface there; made again by
/// `pcurve_of` it would be no nearer, at twenty times the cost.
fn near_identity(uv: &UvMap) -> bool {
    let [[p, q], [r, s]] = uv.matrix();
    let near = |x: f64, to: f64| (x - to).abs() <= SIMILAR;
    near(p, 1.0) && near(s, 1.0) && near(q, 0.0) && near(r, 0.0) && uv.offset() == [0.0, 0.0]
}

/// Where a use in `sense` over `interval` starts on `curve`.
fn start(curve: &Curve2, interval: Extent1d, sense: Sense) -> Point2 {
    match sense {
        Sense::Forward => curve.point(interval.min()),
        Sense::Reversed => curve.point(interval.max()),
    }
}

/// `curve` moved by whole periods of `domain` so that a use in `sense` over `interval`
/// starts at `at`; `None` for a kind that cannot move.
fn aligned(
    curve: Curve2,
    interval: Extent1d,
    sense: Sense,
    at: Point2,
    domain: &UvDomain,
) -> Option<Curve2> {
    let gap = at - start(&curve, interval, sense);
    let whole = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
    let (pu, pv) = (domain.u.period(), domain.v.period());
    let m = [whole(gap.x, pu), whole(gap.y, pv)];
    if m == [0.0, 0.0] {
        return Some(curve);
    }
    crate::pcurve::shifted(&curve, m, [pu, pv])
}

/// How much of its width a refit image's box reaches past its uses' on each side, where
/// the kind's domain leaves room: slack for an edit that later works near the face's edge.
const PAD: f64 = 1.0 / 64.0;

/// How many pieces each use's pcurve is enclosed over, for its box: the first, and finer
/// where the box comes out wider than a turn.
const PIECES: [u32; 3] = [8, 64, 512];

/// The relative rounding past a period a box may have and still be one turn.
const TURN_SLACK: f64 = 1e-12;

/// The NURBS image under `a` of a face's cylinder, cone, sphere or torus (module docs,
/// Refit): `to_nurbs` over [`image_box`], in the kind's own uv, then the NURBS surface's
/// own transform. Any other kind keeps `NotSimilar` (a procedural revolution, PK1).
fn refit_image(face: FaceId, f: &FaceRecord, a: &Affine) -> Result<Surface> {
    let refuse = |cause| TransformError::Surface { face, cause };
    let analytic = matches!(
        f.surface,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    );
    if !analytic {
        return Err(refuse(SurfaceError::NotSimilar));
    }
    let over = image_box(f).ok_or_else(|| refuse(SurfaceError::NotSimilar))?;
    let n = f.surface.to_nurbs(&over).map_err(refuse)?;
    let (image, _) = Surface::Nurbs(Arc::new(n)).transformed(a).map_err(refuse)?;
    Ok(image)
}

/// The uv box a refit image covers: the certified enclosure of every use's pcurve and
/// point, padded by [`PAD`] of its width where the domain has room (a turn's box at most
/// one period, centred on the uses), and clamped to the domain's ends (a half turn's, a
/// cone's apex). A face with no loops covers its domain where that is bounded or periodic
/// in both directions; `None` where it is not (an unbounded face has no finite image).
fn image_box(f: &FaceRecord) -> Option<Extent2d> {
    let domain = f.surface.domain();
    let over_turn = |d: &ParamDomain, e: Ivl| match *d {
        ParamDomain::Periodic { period, .. } => e.hi - e.lo > period * (1.0 + TURN_SLACK),
        _ => false,
    };
    // The enclosure of a curved pcurve is loose by its pieces' width: where a periodic
    // direction comes out wider than a turn, cut finer (a face's true uv is at most one).
    let mut hull = None;
    for pieces in PIECES {
        hull = uses_hull(f, pieces);
        match hull {
            Some([x, y]) if over_turn(&domain.u, x) || over_turn(&domain.v, y) => {}
            _ => break,
        }
    }
    let Some([x, y]) = hull else {
        let whole = |d: &ParamDomain| match *d {
            ParamDomain::Bounded(e) => Some(e),
            ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
            _ => None,
        };
        return Some(Extent2d::from_intervals(
            whole(&domain.u)?,
            whole(&domain.v)?,
        ));
    };
    // Still wider than a turn: a loop that winds a whole turn (a cap's pole segment, a
    // seam's two uses) has its ends a period apart, and they are exact; the face's uv is
    // that turn.
    let ends = ends_hull(f);
    let turn = |d: &ParamDomain, e: Ivl, w: Option<Ivl>| match (*d, w) {
        (ParamDomain::Periodic { period, .. }, Some(w)) if over_turn(d, e) => {
            let width = w.hi - w.lo;
            if (width - period).abs() <= period * TURN_SLACK {
                w
            } else {
                e
            }
        }
        _ => e,
    };
    let (x, y) = (
        turn(&domain.u, x, ends.map(|e| e[0])),
        turn(&domain.v, y, ends.map(|e| e[1])),
    );
    Some(Extent2d::from_intervals(
        direction(&domain.u, x)?,
        direction(&domain.v, y)?,
    ))
}

/// The hull of every use's ends in uv (its point, or its pcurve's start and end).
fn ends_hull(f: &FaceRecord) -> Option<[Ivl; 2]> {
    let mut hull: Option<[Ivl; 2]> = None;
    let mut take = |p: Point2| {
        let (x, y) = (Ivl::from(p.x), Ivl::from(p.y));
        hull = Some(match hull {
            Some([hx, hy]) => [hx.hull(x), hy.hull(y)],
            None => [x, y],
        });
    };
    for u in f.loops.iter().flat_map(|l| &l.uses) {
        match &u.geom {
            UseGeom::Point(p) => take(*p),
            UseGeom::Pcurve { curve, interval } => {
                take(curve.point(interval.min()));
                take(curve.point(interval.max()));
            }
        }
    }
    hull
}

/// The hull of every use's point and of its pcurve's enclosures over `pieces` equal
/// pieces; `None` for a face with no uses.
fn uses_hull(f: &FaceRecord, pieces: u32) -> Option<[Ivl; 2]> {
    let mut hull: Option<[Ivl; 2]> = None;
    let mut take = |x: Ivl, y: Ivl| {
        hull = Some(match hull {
            Some([hx, hy]) => [hx.hull(x), hy.hull(y)],
            None => [x, y],
        });
    };
    for u in f.loops.iter().flat_map(|l| &l.uses) {
        match &u.geom {
            UseGeom::Point(p) => take(Ivl::from(p.x), Ivl::from(p.y)),
            UseGeom::Pcurve { curve, interval } => {
                let (lo, hi) = (interval.min(), interval.max());
                let at = |k: u32| lo + (hi - lo) * f64::from(k) / f64::from(pieces);
                for k in 0..pieces {
                    let b = curve.enclose_over(at(k), at(k + 1));
                    take(b.x, b.y);
                }
            }
        }
    }
    hull
}

/// One direction of [`image_box`]: the enclosure `e`, padded and clamped to `d`.
fn direction(d: &ParamDomain, e: Ivl) -> Option<Extent1d> {
    if !e.is_finite() {
        return None;
    }
    let (lo, hi) = (e.lo, e.hi);
    let pad = (hi - lo) * PAD;
    let (lo, hi) = match *d {
        ParamDomain::Periodic { period, .. } => {
            // At most a period, centred on the uses; a box wider than a period is left
            // for `to_nurbs` to refuse.
            let slack = (period - (hi - lo)).max(0.0);
            let grow = pad.min(0.5 * slack);
            let (a, b) = (lo - grow, hi + grow);
            if b - a <= period {
                (a, b)
            } else if hi - lo <= period * (1.0 + TURN_SLACK) {
                // A whole turn, past it only by rounding.
                (lo, lo + period)
            } else {
                (lo, hi)
            }
        }
        ParamDomain::Bounded(r) => ((lo - pad).max(r.min()), (hi + pad).min(r.max())),
        ParamDomain::AtLeast { from, .. } => ((lo - pad).max(from), hi + pad),
        ParamDomain::AtMost { to, .. } => (lo - pad, (hi + pad).min(to)),
        ParamDomain::Unbounded => (lo - pad, hi + pad),
    };
    Extent1d::new(lo, hi)
}

/// A use on a refit image, and the bound (on the old geometry) a fit made for it carries.
struct Refitted {
    geom: UseGeom,
    bound: Option<Arc<Recorded>>,
}

/// A use's image on its face's refit NURBS image, which keeps the old uv (module docs,
/// Refit): the pcurve kept where the edge's parameter is unshifted; moved onto the shifted
/// parameter exactly where its kind allows ([`reparametrized`]); otherwise fitted by
/// `spline_pcurve` to the old curve on the old surface over the use's interval (the
/// closed-form inverse, not the NURBS image's), moved by whole periods to start where the
/// old pcurve starts, and then onto the shifted parameter by its knots.
fn refit_use(
    face: FaceId,
    u: &EdgeUse,
    edge: &EdgeImage,
    old: Option<&EdgeShape>,
    surface: &Surface,
    doc: Document,
) -> Result<Refitted> {
    let kind = || TransformError::PcurveKind { face, edge: u.edge };
    let kept = |geom| Refitted { geom, bound: None };
    let (curve, interval) = match &u.geom {
        UseGeom::Point(_) => return Ok(kept(u.geom.clone())),
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    let shift = edge.shift;
    if shift == ParamShift::NONE {
        return Ok(kept(u.geom.clone()));
    }
    let moved = shift
        .extent(interval)
        .ok_or_else(|| TransformError::Overflow {
            entity: u.edge.into(),
        })?;
    if let Some(c) = reparametrized(curve, shift) {
        return Ok(kept(UseGeom::Pcurve {
            curve: c,
            interval: moved,
        }));
    }
    let Some(EdgeShape::Curve { curve: c3, .. }) = old else {
        return Err(kind());
    };
    let res = doc.resolution();
    let zone = res.zone().mm();
    // The use's reach on the old geometry: its bound's, the edge's is in the old record.
    let reach = u
        .bound
        .as_ref()
        .map_or(zone, |r| r.acc.length().mm().max(zone));
    let fit_err = |cause| TransformError::Fit {
        face,
        edge: u.edge,
        cause,
    };
    let (fit, proved) = match spline_pcurve(
        c3,
        surface,
        interval,
        PcurveAim::within(reach),
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    ) {
        Ok(fit) => (fit, true),
        Err(PcurveFitError::Missed { fit, .. }) if fit.bound.is_finite() => (*fit, false),
        Err(cause) => return Err(fit_err(cause)),
    };
    let domain = surface.domain();
    let at = start(curve, interval, u.sense);
    let fitted = aligned(fit.curve(), interval, u.sense, at, &domain).ok_or_else(kind)?;
    let fitted = reparametrized(&fitted, shift).ok_or_else(kind)?;
    let bound = Length::from_mm(fit.bound);
    let acc = Accuracy::new(bound).ok_or_else(|| TransformError::Overflow {
        entity: u.edge.into(),
    })?;
    let cert = Cert {
        claim: Claim::PcurveOnSurface,
        bound,
        method: Method::Interval,
        reads: Reads::NONE,
    };
    let basis = if proved {
        Basis::Certified(cert)
    } else {
        Basis::Unproven(cert)
    };
    Ok(Refitted {
        geom: UseGeom::Pcurve {
            curve: fitted,
            interval: moved,
        },
        bound: (!proved || bound.mm() > zone).then(|| Arc::new(Recorded { acc, basis })),
    })
}

/// The larger of two recorded bounds (`None` is the resolution, the least).
fn wider(a: Option<Arc<Recorded>>, b: Option<Arc<Recorded>>) -> Option<Arc<Recorded>> {
    match (a, b) {
        (Some(a), Some(b)) => Some(if b.acc.length().mm() > a.acc.length().mm() {
            b
        } else {
            a
        }),
        (a, None) => a,
        (None, b) => b,
    }
}

/// `curve` on the edge's shifted parameter: `p'(t') = p(stretch t' - by)`, where the
/// image's parameter is `t' = (t + by) / stretch` ([`ParamShift`]). Exact up to the
/// rounding of the new coefficients for a line (any stretch), an angle line or an angle
/// wave (stretch one: their angle runs at unit rate), and a NURBS curve (its knots
/// moved, where none two distinct meet); `None` for any other kind or case.
fn reparametrized(curve: &Curve2, shift: ParamShift) -> Option<Curve2> {
    let (by, k) = (shift.by(), shift.stretch());
    match curve {
        Curve2::Line(l) => {
            let d = l.direction();
            Line2::new(l.origin() - d * by, d * k)
                .ok()
                .map(Curve2::Line)
        }
        Curve2::AngleLine(l) if k == 1.0 => AngleLine2::new(
            l.arcs(),
            l.axis(),
            l.start() - l.sense().sign() * by,
            l.sense(),
            l.other() - l.rate() * by,
            l.rate(),
        )
        .ok()
        .map(Curve2::AngleLine),
        Curve2::AngleWave(w) if k == 1.0 => {
            // `c cos(t' - b) + d sin(t' - b)` in `cos t'` and `sin t'`.
            let (c, d) = w.amplitudes();
            let (cb, sb) = (fmath::cos(by), fmath::sin(by));
            AngleWave2::new(
                w.arcs(),
                w.start() - w.sense().sign() * by,
                w.sense(),
                w.mean(),
                c * cb - d * sb,
                c * sb + d * cb,
            )
            .ok()
            .map(Curve2::AngleWave)
        }
        Curve2::Nurbs(n) => {
            let knots: Vec<f64> = n.knots().iter().map(|&t| (t + by) / k).collect();
            let kept = n
                .knots()
                .windows(2)
                .zip(knots.windows(2))
                .all(|(a, b)| matches!((a, b), ([a0, a1], [b0, b1]) if (a0 < a1) == (b0 < b1)));
            if !kept {
                return None;
            }
            let kv = KnotVector::new(n.knot_vector().degree(), knots).ok()?;
            NurbsCurve::new(kv, n.points().to_vec(), n.weights().map(<[f64]>::to_vec))
                .ok()
                .map(|c| Curve2::Nurbs(Arc::new(c)))
        }
        _ => None,
    }
}
