// Ported from solidcore `solidcore/crates/solidcore-blend/src/blend/weld_bead.rs` (`pair_angle`,
// `inside_corners`) and `solidcore-ops/src/bead.rs` (their forwarders) at pin 303f928276.
//! Where a bead can lie, read from a part without building one: the inside corners at an
//! edge ([`inside_corners`]) and the angle between a corner's two faces ([`pair_angle`]).
//! Both only read the body.
//!
//! Each corner is read at the middle of the edge, as the pin's `bead_pair` reads it, and as
//! [`bead`](crate::bead()) reads the corner it builds in: the direction from the edge into
//! each face square to the edge, each face's outer side (a sheet's face takes the side
//! toward the other face), the corner inside when each face rises on the other's outer side
//! past the angle zero, and no other face of the edge standing in it.

use core::fmt;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Exhausted};
use scx_num::fmath;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::bead::{Material, in_corner, sheet_side};
use crate::error::BeadError;
use crate::foot::{dropped, normal_at, use_into};

/// Why a joint query has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum JointError {
    /// The edge is not in the body.
    NoEdge {
        /// The edge asked.
        edge: EdgeId,
    },
    /// The edge has no curve, or no middle with a direction.
    NoCurve {
        /// The edge asked.
        edge: EdgeId,
    },
    /// A face uses the edge twice (a seam).
    Seam {
        /// The edge asked.
        edge: EdgeId,
    },
    /// A face of the pair asked is not a face of the edge on the void's side, or the two
    /// are the same face.
    NotOnEdge {
        /// The face.
        face: FaceId,
    },
    /// No pair was named and the edge does not have exactly two faces on the void's side.
    NoPair {
        /// The edge asked.
        edge: EdgeId,
    },
    /// The pair bounds no inside corner: an outside or tangent edge.
    NotInsideCorner {
        /// The edge asked.
        edge: EdgeId,
    },
    /// Another face of the edge stands in the pair's corner.
    FaceInCorner {
        /// The edge asked.
        edge: EdgeId,
        /// The face in the corner.
        face: FaceId,
    },
    /// A face's direction or normal could not be read at the middle of the edge (the point
    /// does not drop onto the face, or its normal or tangent is zero).
    Unread {
        /// The face.
        face: FaceId,
    },
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped,
}

impl JointError {
    /// The cause's name, stable for logs and tests.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoEdge { .. } => "no_edge",
            Self::NoCurve { .. } => "no_curve",
            Self::Seam { .. } => "seam",
            Self::NotOnEdge { .. } => "not_on_edge",
            Self::NoPair { .. } => "no_pair",
            Self::NotInsideCorner { .. } => "not_inside_corner",
            Self::FaceInCorner { .. } => "face_in_corner",
            Self::Unread { .. } => "unread",
            Self::Exhausted(_) => "exhausted",
            Self::Stopped => "stopped",
        }
    }
}

impl fmt::Display for JointError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "weld joint query: {}", self.name())
    }
}

impl std::error::Error for JointError {}

/// The reads this module makes return only these of a bead's errors.
fn from_read(e: &BeadError, face: FaceId) -> JointError {
    match *e {
        BeadError::Exhausted(x) => JointError::Exhausted(x),
        BeadError::Stopped => JointError::Stopped,
        _ => JointError::Unread { face },
    }
}

/// The middle of an edge: its point and unit tangent.
struct Middle {
    point: Point3,
    tangent: Vec3,
}

fn middle(body: &Brep, edge: EdgeId) -> Result<(scx_brep::Edge<'_>, Middle), JointError> {
    let e = body.edge(edge).ok_or(JointError::NoEdge { edge })?;
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(JointError::NoCurve { edge });
    };
    let t = 0.5 * (interval.min() + interval.max());
    let j = curve.jet::<1>(t, Approach::Above);
    let [d] = j.d;
    let tangent = d.normalized().ok_or(JointError::NoCurve { edge })?.as_vec();
    if !j.point.is_finite() {
        return Err(JointError::NoCurve { edge });
    }
    Ok((
        e,
        Middle {
            point: j.point,
            tangent,
        },
    ))
}

/// The faces of `edge` on the void's side (a face inside a solid is no side of a bead), in
/// the order of their fins; a seam is refused.
fn void_faces<'b>(edge: scx_brep::Edge<'b>) -> Result<Vec<scx_brep::Use<'b>>, JointError> {
    let mut uses: Vec<scx_brep::Use<'b>> = Vec::with_capacity(2);
    for u in edge.uses() {
        let face = u.face();
        if uses.iter().any(|v| v.face().id() == face.id()) {
            return Err(JointError::Seam { edge: edge.id() });
        }
        if Material::of(face) != Material::Both {
            uses.push(u);
        }
    }
    Ok(uses)
}

/// The directions into the two faces of `pair` from the edge at its middle when they bound
/// an inside corner with no other face of the edge in it (the pin's `bead_pair`).
fn corner(
    edge: scx_brep::Edge<'_>,
    at: &Middle,
    pair: [scx_brep::Use<'_>; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<[Vec3; 2], JointError> {
    let id = edge.id();
    let mut into = [Vec3::new(0.0, 0.0, 0.0); 2];
    let mut normal = [Vec3::new(0.0, 0.0, 0.0); 2];
    for ((u, i), n) in pair.iter().zip(&mut into).zip(&mut normal) {
        cx.stop.check().map_err(|_| JointError::Stopped)?;
        let face = u.face();
        let unread = JointError::Unread { face: face.id() };
        *i = use_into(*u, at.point, at.tangent, budget, cx)
            .map_err(|e| from_read(&e, face.id()))?
            .ok_or(unread)?;
        let surface = face.surface();
        *n = dropped(surface, at.point, None, budget, cx)
            .map_err(|e| from_read(&e, face.id()))?
            .and_then(|uv| normal_at(surface, uv))
            .ok_or(unread)?;
    }
    let [into1, into2] = into;
    let mut out = [Vec3::new(0.0, 0.0, 0.0); 2];
    for (k, (u, o)) in pair.iter().zip(&mut out).enumerate() {
        let (n, other) = if k == 0 {
            (normal[0], into2)
        } else {
            (normal[1], into1)
        };
        *o = match Material::of(u.face()) {
            Material::Back => n,
            Material::Front => -n,
            Material::Neither => {
                sheet_side(n, other).ok_or(JointError::NotInsideCorner { edge: id })?
            }
            Material::Both => {
                return Err(JointError::NotOnEdge {
                    face: u.face().id(),
                });
            }
        };
    }
    let [out1, out2] = out;
    // each face rises on the other one's outer side past the angle zero
    if out1.dot(into2) <= EFF_ZERO_RAD || out2.dot(into1) <= EFF_ZERO_RAD {
        return Err(JointError::NotInsideCorner { edge: id });
    }
    let [f1, f2] = pair.map(|u| u.face().id());
    for u in edge.uses() {
        let face = u.face();
        if face.id() == f1 || face.id() == f2 || Material::of(face) == Material::Both {
            continue;
        }
        let other = use_into(u, at.point, at.tangent, budget, cx)
            .map_err(|e| from_read(&e, face.id()))?
            .ok_or_else(|| JointError::Unread { face: face.id() })?;
        if in_corner(into1, into2, other) {
            return Err(JointError::FaceInCorner {
                edge: id,
                face: face.id(),
            });
        }
    }
    Ok(into)
}

/// The angle (radians, in `(0, π)`) between the two faces a bead on `edge` of `body` lies
/// between (`pair` when given, else the edge's two faces on the void's side), at the middle
/// of the edge: the angle between the directions from the edge into each face, square to
/// the edge (the pin's `pair_angle`). An application sizing a bead by its throat reads it
/// here.
///
/// # Errors
///
/// [`JointError::NoEdge`], [`JointError::NoCurve`], [`JointError::Seam`];
/// [`JointError::NotOnEdge`] for a face of `pair` not on the edge (or both the same);
/// [`JointError::NoPair`] with no pair named on an edge without exactly two faces;
/// [`JointError::NotInsideCorner`], [`JointError::FaceInCorner`], [`JointError::Unread`];
/// the budget's and the caller's stop.
pub fn pair_angle(
    body: &Brep,
    edge: EdgeId,
    pair: Option<[FaceId; 2]>,
    cx: &Cx<'_>,
) -> Result<f64, JointError> {
    let mut budget = cx.budget();
    let (e, at) = middle(body, edge)?;
    let uses = void_faces(e)?;
    let pair = match (pair, uses.as_slice()) {
        (Some([f, g]), _) if f == g => return Err(JointError::NotOnEdge { face: g }),
        (Some(faces), _) => {
            let mut got = Vec::with_capacity(2);
            for f in faces {
                got.push(
                    uses.iter()
                        .copied()
                        .find(|u| u.face().id() == f)
                        .ok_or(JointError::NotOnEdge { face: f })?,
                );
            }
            <[scx_brep::Use<'_>; 2]>::try_from(got).map_err(|_| JointError::NoPair { edge })?
        }
        (None, &[u, v]) => [u, v],
        (None, _) => return Err(JointError::NoPair { edge }),
    };
    let [a, b] = corner(e, &at, pair, &mut budget, cx)?;
    // from the sine and the cosine, so no rounding past 1 needs a clamp
    Ok(fmath::atan2(a.cross(b).length(), a.dot(b)))
}

/// The inside corners at `edge` of `body` a bead can lie in: every two different faces of
/// the edge (on the void's side) that bound an inside corner with no other face of the edge
/// standing in it, each pair in the order of the faces in the body's face list, the corners
/// in the order of their first face, then their second (the pin's `inside_corners`). An
/// edge between two faces gives one corner (none on an outside or tangent edge); a T of
/// sheets gives two, one each side of its stem.
///
/// Every face's direction and normal is read first: a face that cannot be read is this
/// call's error. After that a pair that bounds no corner is skipped.
///
/// # Errors
///
/// [`JointError::NoEdge`], [`JointError::NoCurve`], [`JointError::Seam`],
/// [`JointError::Unread`]; the budget's and the caller's stop.
pub fn inside_corners(
    body: &Brep,
    edge: EdgeId,
    cx: &Cx<'_>,
) -> Result<Vec<[FaceId; 2]>, JointError> {
    let mut budget = cx.budget();
    let (e, at) = middle(body, edge)?;
    let mut uses = void_faces(e)?;
    for u in &uses {
        let face = u.face();
        let unread = JointError::Unread { face: face.id() };
        use_into(*u, at.point, at.tangent, &mut budget, cx)
            .map_err(|x| from_read(&x, face.id()))?
            .ok_or(unread)?;
        dropped(face.surface(), at.point, None, &mut budget, cx)
            .map_err(|x| from_read(&x, face.id()))?
            .and_then(|uv| normal_at(face.surface(), uv))
            .ok_or(unread)?;
    }
    uses.sort_by_key(|u| body.faces().position(|f| f.id() == u.face().id()));
    let mut corners = Vec::new();
    for (i, &u) in uses.iter().enumerate() {
        for &v in uses.iter().skip(i + 1) {
            match corner(e, &at, [u, v], &mut budget, cx) {
                Ok(_) => corners.push([u.face().id(), v.face().id()]),
                Err(
                    JointError::NotInsideCorner { .. }
                    | JointError::FaceInCorner { .. }
                    | JointError::NotOnEdge { .. },
                ) => {}
                Err(x) => return Err(x),
            }
        }
    }
    Ok(corners)
}
