// Written for solidcorex. Apache-2.0.
//! Lines and planes written as NURBS (research 80, row `BL16n`): the crease trim takes a line
//! edge between two planes, and a body made by a loft or a Boolean with a loft writes its flat
//! walls as NURBS surfaces and their edges as NURBS curves. Each is read as the line or plane
//! it lies on only where that is proved, never sampled:
//!
//! - **A curve** lies on the line through its ends where every control point does: with
//!   positive weights the curve is a convex combination of its control points (Piegl and
//!   Tiller, *The NURBS Book*, §4.2, the strong convex hull property), so its distance from
//!   the line is no more than theirs. Their projections along the line must also run one way,
//!   so the curve covers the segment between its ends once and no more.
//! - **A surface** is a plane where [`scx_surface::recognize`]'s certificate proves it over the
//!   face's uv box within the approximation tolerance. The Booleans cannot meet a NURBS face
//!   with a plane on it (the pair is not resolved), so before them the trim puts each face so
//!   read on its plane ([`scx_local::replace_faces`]: the edges between planes become their
//!   exact lines, every vertex moves by no more than the tolerance).
//!
//! Anything else is not read: the caller refuses it by name, as before.
//!
//! **Corners (row `BL60`).** A corner refused `NotPlanar` only because its rounds' edges are
//! NURBS lines between NURBS planes ([`corner_flats`]) is not curved: the blend puts those
//! faces on their planes first ([`flatten`], the same [`scx_local::replace_faces`] and the
//! same vertex-move bound) and blends the body so made, whose corner the closed forms take.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Recognized, Surface, SurfaceError, recognize};

use crate::{CornerRoute, InsertError, Plan, SetbackWhy};

/// The start and unit direction of the line `curve` lies on over `interval`, within `tol`:
/// a line as it is, or a NURBS curve with positive weights whose control points all lie
/// within `tol` of the line through its ends and run along it one way.
pub(crate) fn line_of(curve: &Curve, interval: Extent1d, tol: f64) -> Option<(Point3, Vec3)> {
    match curve {
        Curve::Line(l) => Some((l.point(interval.min()), unit(l.direction())?)),
        Curve::Nurbs(n) => {
            if n.weights()
                .is_some_and(|w| w.iter().any(|w| w.is_nan() || *w <= 0.0))
            {
                return None;
            }
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            let dir = unit(b - a)?;
            let mut last = f64::NEG_INFINITY;
            for p in n.points() {
                let w = Point3::new(p[0], p[1], p[2]) - a;
                let along = w.dot(dir);
                let off = (w - dir * along).length();
                if off.is_nan() || off > tol || along < last - tol {
                    return None;
                }
                last = last.max(along);
            }
            Some((a, dir))
        }
        _ => None,
    }
}

/// The planes the crease trim stands on, by face: a plane face's own, and a NURBS face's
/// where one is proved ([`Flats::plane`]). Each NURBS face is read once.
#[derive(Default)]
pub(crate) struct Flats {
    /// Each NURBS face read so far and the chain that asked first, with its plane where one
    /// was proved.
    read: BTreeMap<FaceId, (usize, Option<Plane>)>,
}

impl Flats {
    /// The plane `face`'s surface is, for `chain`: a plane as it is, or a NURBS surface
    /// proved within the approximation tolerance of one over the face's uv box (clipped to
    /// the surface's own domain). `None` where none is proved.
    ///
    /// # Errors
    ///
    /// [`InsertError`] where the budget runs out or the call is stopped.
    pub(crate) fn plane(
        &mut self,
        body: &Brep,
        face: FaceId,
        chain: usize,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<Plane>, InsertError> {
        let Some(f) = body.face(face) else {
            return Ok(None);
        };
        let s = f.surface();
        if let Surface::Plane(p) = s {
            return Ok(Some(*p));
        }
        if !matches!(s, Surface::Nurbs(_)) {
            return Ok(None);
        }
        if let Some((_, p)) = self.read.get(&face) {
            return Ok(*p);
        }
        let dom = s.domain();
        let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
            ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
            _ => (lo, hi),
        };
        let over = f.uv_box().and_then(|b| {
            let (u0, u1) = clip(b.x_min(), b.x_max(), dom.u);
            let (v0, v1) = clip(b.y_min(), b.y_max(), dom.v);
            Extent2d::from_bounds(u0, v0, u1, v1)
        });
        let (Some(over), Some(acc)) = (over, Accuracy::new(cx.doc.resolution().approx())) else {
            return Ok(None);
        };
        let p = match recognize(s, &over, acc, budget, cx.stop) {
            Ok(Some(Recognized {
                surface: Surface::Plane(p),
                deviation,
                ..
            })) if deviation <= acc.length() => Some(p),
            Err(SurfaceError::Exhausted(e)) => return Err(e.into()),
            Err(SurfaceError::Stopped) => {
                cx.stop.check()?;
                None
            }
            Ok(_) | Err(_) => None,
        };
        self.read.insert(face, (chain, p));
        Ok(p)
    }

    /// Whether `face` has been read, as a NURBS face.
    pub(crate) fn tried(&self, face: FaceId) -> bool {
        self.read.contains_key(&face)
    }

    /// The plane of `face`, a NURBS face read and proved one.
    pub(crate) fn get(&self, face: FaceId) -> Option<&Plane> {
        self.read.get(&face).and_then(|(_, p)| p.as_ref())
    }

    /// The NURBS faces proved planes, each with its plane, and the first chain that stood
    /// on one: the faces the trim puts on their planes before its Booleans.
    pub(crate) fn proved(&self) -> (Vec<(FaceId, Surface)>, Option<usize>) {
        let mut first = None;
        let mut with = Vec::new();
        for (f, (chain, p)) in &self.read {
            if let Some(p) = p {
                with.push((*f, Surface::Plane(*p)));
                first = Some(first.map_or(*chain, |c: usize| c.min(*chain)));
            }
        }
        (with, first)
    }
}

/// Whether a corner so routed is one the flattened body may build: sent to the setback as
/// `NotPlanar` (row `BL60`), or a turn no builder takes on its nets (row `PT8`: chamfers on
/// NURBS planes whose side rails reach the sharp edge apart, which the plane side-face turn
/// takes once the faces are on their planes).
pub(crate) fn flattens(route: &CornerRoute) -> bool {
    matches!(
        route,
        CornerRoute::ViaSetback {
            why: SetbackWhy::NotPlanar,
            ..
        } | CornerRoute::Unsupported {
            event: crate::CornerEvent::Turn(_),
            ..
        }
    )
}

/// The NURBS faces, each with its plane, at the corners of `plan` that `routes` send to the
/// setback as `NotPlanar` or refuse as a turn ([`flattens`]) where every round at the corner is a line edge between planes once
/// its NURBS curve is read as a line ([`line_of`]) and its NURBS faces as planes
/// ([`Flats::plane`]). A corner with a face or edge that is not so proved adds nothing, so
/// its refusal stands; a corner with no NURBS face adds nothing (it is refused for another
/// reason). Sorted by face, each once.
///
/// # Errors
///
/// [`InsertError`] where the budget runs out or the call is stopped.
pub(crate) fn corner_flats<R>(
    body: &Brep,
    plan: &Plan,
    routes: &[(R, CornerRoute)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<(FaceId, Surface)>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut flats = Flats::default();
    let mut with: BTreeMap<FaceId, Plane> = BTreeMap::new();
    for (corner, (_, route)) in plan.corners().iter().zip(routes) {
        if !flattens(route) {
            continue;
        }
        let mut found: Vec<(FaceId, Plane)> = Vec::new();
        let mut all = true;
        'edges: for &e in corner.blended() {
            let Some(edge) = body.edge(e) else {
                all = false;
                break;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                all = false;
                break;
            };
            let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
            if faces.len() != 2 || line_of(curve, *interval, tol).is_none() {
                all = false;
                break;
            }
            for face in faces {
                budget.charge(1)?;
                let Some(p) = flats.plane(body, face, 0, budget, cx)? else {
                    all = false;
                    break 'edges;
                };
                if flats.tried(face) {
                    found.push((face, p));
                }
            }
        }
        if all {
            with.extend(found);
        }
    }
    Ok(with
        .into_iter()
        .map(|(f, p)| (f, Surface::Plane(p)))
        .collect())
}

/// `body` with each face of `with` (from [`corner_flats`]) put on its plane, and the edit's
/// changes; `None` where a vertex of such a face would move past `tol` (two near-parallel
/// planes), so the corner keeps its refusal.
///
/// # Errors
///
/// The [`scx_local::LocalError`] of a replacement that does not finish.
pub(crate) fn flatten(
    body: &Brep,
    with: &[(FaceId, Surface)],
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes)>, scx_local::LocalError> {
    let done = scx_local::replace_faces(body, with, cx)?;
    if with
        .iter()
        .any(|(face, _)| crate::crease::moved(body, &done.body, *face, tol))
    {
        return Ok(None);
    }
    Ok(Some((done.body, done.changes)))
}

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}
