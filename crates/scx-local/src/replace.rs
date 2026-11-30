// Written for solidcorex. Apache-2.0.
//! Faces given new surfaces with the body closed around them (research 78 LO3, R11, R12):
//! [`replace_faces`] for analytic faces among analytic neighbours.
//!
//! The faces, edges, vertices and loops stay; only geometry moves. With `G` the replaced
//! faces and `S'(f)` each face's surface after the replacement (the new one on `G`, the old
//! one elsewhere):
//!
//! 1. Each new surface is oriented by the old face: where its normal at the face's first
//!    vertex points against the old surface's, the new one is reversed (the pin's WR-777
//!    took the old face's middle; a vertex is on both closed forms here).
//! 2. Every edge with a fin on `G` gets its curve from the closed-form intersection of its
//!    two faces' new surfaces ([`scx_ssi::analytic::intersect`]) over a work box (the body's
//!    box grown by its diagonal and by how far the faces move). A seam of a cylinder or
//!    cone becomes the new surface's `u` start ruling.
//! 3. Every vertex of an edge so changed is put where one of its edges' curves meets a
//!    surface of one of its faces that the curve is not on ([`intersect_curve`]): an
//!    unchanged edge first, then a seam, then a new edge; the hit nearest the old point. It
//!    must then lie on every one of its faces' surfaces.
//! 4. Every edge of a moved vertex gets its interval between its new ends, its curve turned
//!    to run as the old one did; a closed edge takes a full turn.
//! 5. The touched faces get exact pcurves ([`Draft::write_pcurves`]), the edges touched are
//!    healed across ([`Draft::heal`], every other edge protected), and the draft finishes.
//!
//! Analytic extension is the identity, so the new surfaces need no extension and no
//! rounding bound on extrapolated points: that bound belongs to the NURBS form (`LO3n`). Each
//! stage checks its own result and says a [`LocalDefect`] when it fails; the result contract
//! is not run (research 78 R11). The input is read only, so a refusal leaves it as it was.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Absent, Brep, EdgeGeom, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_ssi::analytic::{self, Contact, Intersection, IntersectionCurve};
use scx_surface::{Closed, CurveSurfaceHit, Surface, intersect_curve};

use crate::error::{LocalDefect, LocalError, LocalRefusal};

/// Nothing is skipped by a replacement: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Replaced {}

/// Why a replacement is refused: the input asks for a body that cannot be closed.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ReplaceRefusal {
    /// A face is named twice.
    Repeated {
        /// The face.
        face: FaceId,
    },
    /// A vertex of the face would lie at or past its new cone's apex (the pin's #21188).
    ConePastApex {
        /// The face on the cone.
        face: FaceId,
    },
    /// The face has a seam and its new surface does not close around it.
    SeamOpens {
        /// The face.
        face: FaceId,
    },
    /// A closed edge between these faces would shrink to a point (the pin's #19904).
    ClosesBand {
        /// The edge's faces.
        faces: Vec<FaceId>,
    },
    /// The new surfaces do not meet these faces' neighbours where the edges and vertices
    /// can follow: no curve or point through the new ends, an edge whose ends cross, or a
    /// vertex off one of its surfaces.
    GapDoesNotClose {
        /// The faces around the gap.
        faces: Vec<FaceId>,
    },
}

/// What a replacement does not do yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ReplaceUnsupported {
    /// A replaced face, its new surface or a neighbour is not a plane, cylinder, cone,
    /// sphere or torus (a NURBS or procedural surface: `LO3n`).
    NotAnalytic {
        /// The face.
        face: FaceId,
    },
    /// The new surfaces meet tangent along an edge.
    TangentMeet {
        /// The edge.
        edge: EdgeId,
    },
    /// The pair has no closed-form intersection here.
    NoClosedForm {
        /// The edge.
        edge: EdgeId,
    },
    /// A collapsed edge (a pole) on a face that moves.
    Collapsed {
        /// The edge.
        edge: EdgeId,
    },
    /// An edge with other than one or two fins.
    NonManifold {
        /// The edge.
        edge: EdgeId,
    },
    /// A seam on a new sphere or torus.
    Seam {
        /// The face.
        face: FaceId,
    },
    /// The new surface stands square to the old one at the face's vertices, so neither
    /// sense follows the face.
    Orientation {
        /// The face.
        face: FaceId,
    },
}

/// `body` with each `(face, surface)` of `with` on its new surface and the body closed
/// around them (module docs). A pair whose surface is the face's own is no change; with no
/// change the body comes back as it was.
///
/// The work in the report is the closed-form surface intersections plus the curve-surface
/// intersections made.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
/// `cx.doc`'s, [`LocalRefusal::NoFace`] for a face the body does not hold, and
/// [`LocalRefusal::Replace`] for an input that cannot be closed ([`ReplaceRefusal`]);
/// [`LocalCause::Replace`](crate::LocalCause::Replace) for surfaces, edges or contacts not
/// built yet ([`ReplaceUnsupported`]); a [`LocalDefect`] when a stage's own postcondition
/// failed; [`LocalError::Stopped`] when the stop flag was set.
pub fn replace_faces(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Done<Replaced>, LocalError> {
    let res = cx.doc.resolution();
    if body.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut budget = cx.budget();
    let mut work = Work {
        body,
        new: BTreeMap::new(),
        res,
        tol: res.xsect().mm(),
        budget: &mut budget,
        stop: cx.stop,
        calls: 0,
    };
    for (face, surface) in with {
        let old = body.face(*face).ok_or(LocalRefusal::NoFace(*face))?;
        if work.new.contains_key(face) {
            return Err(ReplaceRefusal::Repeated { face: *face }.into());
        }
        if surface != old.surface() {
            work.new.insert(*face, surface.clone());
        }
    }
    if work.new.is_empty() {
        let (same, changes) = body
            .edit()
            .finish(cx.doc)
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        return Ok(Done::new(same, changes, Report::empty(0)));
    }
    let plan = work.plan()?;
    let mut draft = body.edit();
    for (face, surface) in &work.new {
        let rec = draft
            .face_mut(*face)
            .ok_or_else(|| absent((*face).into()))?;
        rec.surface = surface.clone();
    }
    for (v, p) in &plan.vertices {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        rec.point = *p;
        rec.accuracy = None;
    }
    for (e, (curve, interval)) in &plan.edges {
        let geom: &mut EdgeGeom = draft.edge_mut(*e).ok_or_else(|| absent((*e).into()))?;
        geom.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        geom.accuracy = None;
    }
    for f in &plan.faces {
        draft
            .write_pcurves(*f, cx.doc)
            .map_err(LocalDefect::Pcurves)?;
    }
    let protected: BTreeSet<EdgeId> = body
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|e| !plan.edges.contains_key(e))
        .collect();
    draft
        .heal(&protected, cx.doc)
        .map_err(LocalDefect::Absent)?;
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalDefect::Finish(u.cause))?;
    Ok(Done::new(made, changes, Report::empty(work.calls)))
}

/// What the replacement reads while it plans.
pub(crate) struct Work<'a, 'b> {
    pub(crate) body: &'a Brep,
    /// The replaced faces' new surfaces, oriented once planned.
    pub(crate) new: BTreeMap<FaceId, Surface>,
    pub(crate) res: Resolution,
    /// How far a computed point may stand from each surface it lies on.
    pub(crate) tol: f64,
    pub(crate) budget: &'b mut Budget,
    pub(crate) stop: &'b Stop,
    /// The intersections made.
    pub(crate) calls: u64,
}

/// The geometry the draft is given.
struct Plan {
    vertices: BTreeMap<VertexId, Point3>,
    edges: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// Every face with a fin on a changed edge, and the replaced faces.
    faces: BTreeSet<FaceId>,
}

/// An edge's curve after the replacement, before its piece is chosen.
pub(crate) enum NewCurve {
    /// The pieces of its faces' new surfaces' intersection, and whether it gave points only.
    Pieces(Vec<IntersectionCurve>, bool),
    /// A seam's new ruling.
    Seam(Curve),
    /// The surfaces are one.
    Coincident,
}

pub(crate) const fn is_analytic(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

const SIDES: [Approach; 2] = [Approach::Above, Approach::Above];

impl Work<'_, '_> {
    /// The face's surface after the replacement.
    fn surface(&self, f: FaceId) -> Option<&Surface> {
        self.new
            .get(&f)
            .or_else(|| self.body.face(f).map(scx_brep::Face::surface))
    }

    pub(crate) fn surface_of(&self, f: FaceId) -> Result<&Surface, LocalError> {
        self.surface(f).ok_or_else(|| absent(f.into()))
    }

    pub(crate) fn foot(&mut self, s: &Surface, p: Point3) -> Result<(Point2, f64), LocalError> {
        let inv = s.invert(p, None, None, self.budget, self.stop)?;
        let f = inv.foot();
        Ok((f.at, f.distance))
    }

    /// The edge's two faces, the same face twice for a seam.
    pub(crate) fn fins(&self, e: EdgeId) -> Result<[FaceId; 2], LocalError> {
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        match fins[..] {
            [a, b] => Ok([a, b]),
            _ => Err(ReplaceUnsupported::NonManifold { edge: e }.into()),
        }
    }

    fn plan(&mut self) -> Result<Plan, LocalError> {
        let body = self.body;
        // The replaced faces' edges, the neighbours and the supported kinds.
        let mut changed: BTreeSet<EdgeId> = BTreeSet::new();
        let mut seams: BTreeSet<EdgeId> = BTreeSet::new();
        let replaced: Vec<FaceId> = self.new.keys().copied().collect();
        for &g in &replaced {
            let face = body.face(g).ok_or_else(|| absent(g.into()))?;
            if !is_analytic(face.surface()) || !self.new.get(&g).is_some_and(is_analytic) {
                return Err(ReplaceUnsupported::NotAnalytic { face: g }.into());
            }
            for u in face.uses() {
                changed.insert(u.record().edge);
            }
        }
        for &e in &changed {
            let [a, b] = self.fins(e)?;
            for f in [a, b] {
                if !self.surface(f).is_some_and(is_analytic) {
                    return Err(ReplaceUnsupported::NotAnalytic { face: f }.into());
                }
            }
            if a == b {
                seams.insert(e);
                let s = self.surface_of(a)?;
                if s.domain().u.period().is_none() {
                    return Err(ReplaceRefusal::SeamOpens { face: a }.into());
                }
                if !matches!(s, Surface::Cylinder(_) | Surface::Cone(_)) {
                    return Err(ReplaceUnsupported::Seam { face: a }.into());
                }
            }
        }
        for &g in &replaced {
            self.orient(g)?;
        }
        // The vertices that move and every edge they end.
        let mut moved: BTreeSet<VertexId> = BTreeSet::new();
        for &e in &changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            moved.extend(edge.ends());
        }
        let mut touched: BTreeSet<EdgeId> = changed.clone();
        for &v in &moved {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            touched.extend(vx.edges().map(scx_brep::Edge::id));
        }
        for &e in &touched {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            if matches!(edge.geometry().shape, EdgeShape::Collapsed) {
                return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
            }
        }
        let corners = self.work_box(&moved)?;
        // The new curves of the replaced faces' edges.
        let mut curves: BTreeMap<EdgeId, NewCurve> = BTreeMap::new();
        for &e in &changed {
            let [a, b] = self.fins(e)?;
            let c = if seams.contains(&e) {
                NewCurve::Seam(self.seam(a)?)
            } else {
                self.section(e, a, b, &corners)?
            };
            curves.insert(e, c);
        }
        // The vertices.
        let mut vertices: BTreeMap<VertexId, Point3> = BTreeMap::new();
        let mut at_apex: Vec<FaceId> = Vec::new();
        for &v in &moved {
            let (p, apex) = self.vertex(v, &changed, &curves, &corners)?;
            vertices.insert(v, p);
            at_apex.extend(apex);
        }
        // The edges.
        let mut edges: BTreeMap<EdgeId, (Curve, Extent1d)> = BTreeMap::new();
        let mut faces: BTreeSet<FaceId> = self.new.keys().copied().collect();
        for &e in &touched {
            let new = self.edge(e, curves.get(&e), &vertices)?;
            edges.insert(e, new);
            faces.extend(self.fins(e)?);
        }
        if let Some(&face) = at_apex.first() {
            return Err(ReplaceRefusal::ConePastApex { face }.into());
        }
        Ok(Plan {
            vertices,
            edges,
            faces,
        })
    }

    /// Turns the new surface of `g` to face the way the old one does at the face's first
    /// vertex where both have a normal.
    fn orient(&mut self, g: FaceId) -> Result<(), LocalError> {
        let face = self.body.face(g).ok_or_else(|| absent(g.into()))?;
        let old = face.surface().clone();
        let Some(new) = self.new.get(&g).cloned() else {
            return Ok(());
        };
        let points: Vec<Point3> = face.uses().map(|u| u.start().point()).collect();
        for p in points {
            let (uo, _) = self.foot(&old, p)?;
            let (un, _) = self.foot(&new, p)?;
            let (Some(no), Some(nn)) = (old.normal(uo, SIDES), new.normal(un, SIDES)) else {
                continue;
            };
            let d = no.as_vec().dot(nn.as_vec());
            if d > SQUARE {
                return Ok(());
            }
            if d < -SQUARE {
                let (r, _) = new.reversed(ParamAxis::U);
                self.new.insert(g, r);
                return Ok(());
            }
            break;
        }
        Err(ReplaceUnsupported::Orientation { face: g }.into())
    }

    /// Eight corners of the work box: the body's box grown by its diagonal and twice the
    /// farthest a moving vertex stands from a new surface of its faces.
    pub(crate) fn work_box(
        &mut self,
        moved: &BTreeSet<VertexId>,
    ) -> Result<[Point3; 8], LocalError> {
        let b = self.body.bounding_box().ok_or(LocalDefect::NoBox)?;
        let (lo, hi) = (b.min(), b.max());
        let mut far = 0.0_f64;
        let news: Vec<(FaceId, Surface)> = self.new.iter().map(|(f, s)| (*f, s.clone())).collect();
        for &v in moved {
            let p = self.body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            for (_, s) in &news {
                let (_, d) = self.foot(s, p)?;
                far = far.max(d);
            }
        }
        let m = lo.distance(hi) + 2.0 * far + 1.0;
        let (lo, hi) = (
            Point3::new(lo.x - m, lo.y - m, lo.z - m),
            Point3::new(hi.x + m, hi.y + m, hi.z + m),
        );
        let mut out = [lo; 8];
        for (i, c) in out.iter_mut().enumerate() {
            *c = Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
        }
        Ok(out)
    }

    /// The part of `s`'s uv over the work box: a closed direction's whole turn, a bounded
    /// direction's range, and otherwise the corners' feet grown by the box's size, clipped
    /// to the domain (a cone's to its nappe).
    pub(crate) fn extent(
        &mut self,
        s: &Surface,
        corners: &[Point3; 8],
    ) -> Result<Extent2d, LocalError> {
        let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &c in corners {
            let (uv, _) = self.foot(s, c)?;
            lo = Point2::new(lo.x.min(uv.x), lo.y.min(uv.y));
            hi = Point2::new(hi.x.max(uv.x), hi.y.max(uv.y));
        }
        let m = corners[0].distance(corners[7]);
        let d = s.domain();
        let u = range(d.u, lo.x, hi.x, m);
        let v = range(d.v, lo.y, hi.y, m);
        match (u, v) {
            (Some(u), Some(v)) => Ok(Extent2d::from_intervals(u, v)),
            _ => Err(LocalDefect::NoBox.into()),
        }
    }

    /// Where the new surfaces of `a` and `b` meet over the work box.
    pub(crate) fn section(
        &mut self,
        e: EdgeId,
        a: FaceId,
        b: FaceId,
        corners: &[Point3; 8],
    ) -> Result<NewCurve, LocalError> {
        let (sa, sb) = (self.surface_of(a)?.clone(), self.surface_of(b)?.clone());
        let (ea, eb) = (self.extent(&sa, corners)?, self.extent(&sb, corners)?);
        self.calls += 1;
        match analytic::intersect(&sa, &ea, &sb, &eb, [Accuracy::ZERO; 2], self.res) {
            Closed::Solved(Intersection::Coincident(_)) => Ok(NewCurve::Coincident),
            Closed::Solved(Intersection::Pieces { curves, points }) => {
                let only_points = curves.is_empty() && !points.is_empty();
                Ok(NewCurve::Pieces(curves, only_points))
            }
            Closed::Solved(_) => Ok(NewCurve::Pieces(Vec::new(), false)),
            _ => Err(ReplaceUnsupported::NoClosedForm { edge: e }.into()),
        }
    }

    /// The new surface's `u` start ruling: the seam of a cylinder or cone on face `f`.
    fn seam(&self, f: FaceId) -> Result<Curve, LocalError> {
        let s = self.surface_of(f)?;
        let ParamDomain::Periodic { base: u0, .. } = s.domain().u else {
            return Err(ReplaceRefusal::SeamOpens { face: f }.into());
        };
        let (a, b) = match s {
            Surface::Cylinder(_) => (s.point(Point2::new(u0, 0.0)), s.point(Point2::new(u0, 1.0))),
            Surface::Cone(c) => {
                let apex = c.pole();
                let along = match s.domain().v {
                    ParamDomain::AtLeast { from, .. } => from + 1.0,
                    ParamDomain::AtMost { to, .. } => to - 1.0,
                    _ => apex.v + 1.0,
                };
                (apex.point, s.point(Point2::new(u0, along)))
            }
            _ => return Err(ReplaceUnsupported::Seam { face: f }.into()),
        };
        Ok(Line::through(a, b)?.into())
    }

    /// The new place of `v`, and the cone faces whose apex it lands on.
    fn vertex(
        &mut self,
        v: VertexId,
        changed: &BTreeSet<EdgeId>,
        curves: &BTreeMap<EdgeId, NewCurve>,
        corners: &[Point3; 8],
    ) -> Result<(Point3, Vec<FaceId>), LocalError> {
        let body = self.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        // Candidates in order: unchanged edges, seams, new sections.
        let mut cands: Vec<(u8, Curve, [FaceId; 2])> = Vec::new();
        for e in vx.edges() {
            let id = e.id();
            let fins = self.fins(id)?;
            faces.extend(fins);
            if !changed.contains(&id) {
                if let EdgeShape::Curve { curve, .. } = &e.geometry().shape {
                    cands.push((0, curve.clone(), fins));
                }
                continue;
            }
            match curves.get(&id) {
                Some(NewCurve::Seam(c)) => cands.push((1, c.clone(), fins)),
                Some(NewCurve::Pieces(ps, _)) => {
                    if let Some(c) = nearest_piece(ps, old) {
                        cands.push((2, c, fins));
                    }
                }
                _ => {}
            }
        }
        cands.sort_by_key(|c| c.0);
        let mut targets: Vec<FaceId> = faces.iter().copied().collect();
        targets.sort_by_key(|f| !self.new.contains_key(f));
        // Two hits as far from the old point as each other (a line cutting a circle either
        // side of its old tangent point) go to the round's side: the one nearer the vertices
        // of the curved faces around the vertex.
        let prefer = self.centroid(&faces);
        let mut found: Option<Point3> = None;
        'cands: for (_, c, fins) in &cands {
            for &t in &targets {
                if fins.contains(&t) {
                    continue;
                }
                let s = self.surface_of(t)?.clone();
                if let Some(p) = self.hit_toward(c, &s, old, prefer, corners)? {
                    found = Some(p);
                    break 'cands;
                }
            }
        }
        let all: Vec<FaceId> = faces.iter().copied().collect();
        let p = found.ok_or_else(|| gap(all.clone()))?;
        let mut apex = Vec::new();
        // A cone's other nappe first: a point there is off the cone's surface, but the
        // cause is the apex.
        for &f in &all {
            let s = self.surface_of(f)?.clone();
            if let Surface::Cone(c) = &s {
                let h = (p - c.frame().origin()).dot(c.frame().z().as_vec());
                let past = match s.domain().v {
                    ParamDomain::AtLeast { from, .. } => from - h,
                    ParamDomain::AtMost { to, .. } => h - to,
                    _ => f64::NEG_INFINITY,
                };
                if past > self.tol {
                    return Err(ReplaceRefusal::ConePastApex { face: f }.into());
                }
                if past > -self.tol {
                    apex.push(f);
                }
            }
        }
        for &f in &all {
            let s = self.surface_of(f)?.clone();
            let (_, d) = self.foot(&s, p)?;
            if d > self.tol {
                return Err(gap(all).into());
            }
        }
        Ok((p, apex))
    }

    /// Where a tie between hits is broken toward: the mean of the old corners of the curved
    /// analytic faces among `faces` (a round's side of a tangent point), else of the
    /// replaced ones.
    fn centroid(&self, faces: &BTreeSet<FaceId>) -> Option<Point3> {
        let mean = |keep: &dyn Fn(&FaceId) -> bool| -> Option<Point3> {
            let (mut sum, mut n) = (Vec3::ZERO, 0.0_f64);
            for f in faces.iter().filter(|f| keep(f)) {
                for u in self.body.face(*f)?.uses() {
                    sum += u.start().point().to_vec();
                    n += 1.0;
                }
            }
            (n > 0.0).then(|| (sum / n).to_point())
        };
        let curved = |f: &FaceId| {
            self.body.face(*f).is_some_and(|face| {
                is_analytic(face.surface()) && !matches!(face.surface(), Surface::Plane(_))
            })
        };
        mean(&curved).or_else(|| mean(&|f| self.new.contains_key(f)))
    }

    /// Where `c` crosses `s` nearest `old`, over the work box.
    pub(crate) fn hit(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        self.hit_toward(c, s, old, None, corners)
    }

    /// [`hit`](Self::hit), with hits as near `old` as the nearest one (within the tolerance)
    /// told apart by their distance to `prefer`, when given.
    pub(crate) fn hit_toward(
        &mut self,
        c: &Curve,
        s: &Surface,
        old: Point3,
        prefer: Option<Point3>,
        corners: &[Point3; 8],
    ) -> Result<Option<Point3>, LocalError> {
        let se = self.extent(s, corners)?;
        let ce = if let ParamDomain::Periodic { period, base, .. } = c.domain() {
            Extent1d::new(base, base + period)
        } else {
            let t = c.invert(old, None)?.foot().at;
            let speed = c.jet::<1>(t, Approach::Above).d[0].length();
            let m = corners[0].distance(corners[7]) / speed.max(f64::MIN_POSITIVE);
            Extent1d::new(t - m, t + m)
        };
        let Some(ce) = ce else {
            return Ok(None);
        };
        self.calls += 1;
        let hits = intersect_curve(c, &ce, s, &se, self.res, self.budget, self.stop)?;
        let points: Vec<Point3> = hits
            .iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { point, .. } => Some(*point),
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .collect();
        let near = points
            .iter()
            .map(|p| p.distance(old))
            .min_by(f64::total_cmp);
        let Some(near) = near else {
            return Ok(None);
        };
        let tied = points.iter().filter(|p| p.distance(old) <= near + self.tol);
        Ok(match prefer {
            Some(q) => tied
                .min_by(|a, b| a.distance(q).total_cmp(&b.distance(q)))
                .copied(),
            None => points
                .iter()
                .min_by(|a, b| a.distance(old).total_cmp(&b.distance(old)))
                .copied(),
        })
    }

    /// The new curve and interval of edge `e`.
    pub(crate) fn edge(
        &mut self,
        e: EdgeId,
        new: Option<&NewCurve>,
        vertices: &BTreeMap<VertexId, Point3>,
    ) -> Result<(Curve, Extent1d), LocalError> {
        let body = self.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let geom = edge.geometry();
        let EdgeShape::Curve {
            curve: old,
            interval: old_ivl,
        } = &geom.shape
        else {
            return Err(ReplaceUnsupported::Collapsed { edge: e }.into());
        };
        let [v0, v1] = geom.ends;
        let place = |v: VertexId| -> Result<Point3, LocalError> {
            match vertices.get(&v) {
                Some(p) => Ok(*p),
                None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
            }
        };
        let (p0, p1) = (place(v0)?, place(v1)?);
        let faces: Vec<FaceId> = self.fins(e)?.to_vec();
        let closed = v0 == v1;
        let (mut curve, may_turn) = match new {
            None => (old.clone(), false),
            Some(NewCurve::Seam(c)) => (c.clone(), true),
            Some(NewCurve::Coincident) => return Err(gap(faces).into()),
            Some(NewCurve::Pieces(ps, only_points)) => {
                let through: Vec<&IntersectionCurve> = ps
                    .iter()
                    .filter(|pc| {
                        [p0, p1].iter().all(|&p| {
                            pc.curve
                                .invert(p, None)
                                .is_ok_and(|i| i.foot().distance <= self.tol)
                        })
                    })
                    .collect();
                let Some(pc) = through.first() else {
                    if closed && *only_points {
                        return Err(ReplaceRefusal::ClosesBand { faces }.into());
                    }
                    return Err(gap(faces).into());
                };
                if pc.contact == Contact::Tangent {
                    return Err(ReplaceUnsupported::TangentMeet { edge: e }.into());
                }
                (pc.curve.clone(), true)
            }
        };
        let old_dir = old.jet::<1>(old_ivl.min(), Approach::Above).d[0];
        let mut t0 = curve.invert(p0, None)?.foot().at;
        if may_turn {
            let dir = curve.jet::<1>(t0, Approach::Above).d[0];
            if dir.dot(old_dir) < 0.0 {
                curve = curve.reversed();
                t0 = curve.invert(p0, None)?.foot().at;
            }
        }
        let period = curve.domain().period();
        let t1 = match period {
            Some(per) if closed => t0 + per,
            Some(per) => {
                let mut t1 = curve.invert(p1, None)?.foot().at;
                while t1 <= t0 {
                    t1 += per;
                }
                while t1 > t0 + per {
                    t1 -= per;
                }
                t1
            }
            None => curve.invert(p1, None)?.foot().at,
        };
        // An edge whose ends meet or cross has flipped: the gap does not close.
        if !closed && p0.distance(p1) <= self.tol {
            return Err(gap(faces).into());
        }
        match Extent1d::new(t0, t1) {
            Some(ivl) if t1 > t0 => Ok((curve, ivl)),
            _ => Err(gap(faces).into()),
        }
    }
}

/// Below this cosine the old and new normals are taken as square to each other.
const SQUARE: f64 = 1.0e-3;

pub(crate) fn absent(entity: scx_brep::Entity) -> LocalError {
    LocalDefect::Absent(Absent { entity }).into()
}

fn gap(faces: Vec<FaceId>) -> ReplaceRefusal {
    ReplaceRefusal::GapDoesNotClose { faces }
}

/// The piece whose curve passes nearest `p`.
fn nearest_piece(ps: &[IntersectionCurve], p: Point3) -> Option<Curve> {
    ps.iter()
        .filter_map(|pc| {
            let d = pc.curve.invert(p, None).ok()?.foot().distance;
            Some((d, &pc.curve))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .map(|(_, c)| c.clone())
}

/// A direction's working range over feet from `lo` to `hi`, grown by `m`.
fn range(d: ParamDomain, lo: f64, hi: f64, m: f64) -> Option<Extent1d> {
    match d {
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        ParamDomain::Bounded(e) => Some(e),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(from, (hi + m).max(from + m)),
        ParamDomain::AtMost { to, .. } => Extent1d::new((lo - m).min(to - m), to),
        ParamDomain::Unbounded => Extent1d::new(lo - m, hi + m),
    }
}
