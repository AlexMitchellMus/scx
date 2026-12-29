// Written for solidcorex. Apache-2.0.
//! #2401: a constant ball between two extruded nets, on a straight spine parallel to
//! their rulings. Translating one section along the spine preserves both support normals,
//! the offset equations and the section plane. Each foot therefore runs on a fixed ruling.
//! It can lie along a smooth division of the wall, but cannot cross it. The two rims still
//! cut the rail, even when both feet lie on divisions.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::{cross3, difference3, dot3, vec3};
use scx_num::interval::Ivl;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Blend, Section, Size, Station};

use crate::TraceError;
use crate::leave::iso;

/// The parameter held fixed on each ruling. Compare the homogeneous control points
/// exactly. The paired weights must agree, but the translations need not have identical
/// lengths: positive combinations of parallel, co-directed displacements stay parallel.
/// This also covers a rational profile for which multiplying the height by each weight
/// rounded differently. A tapered, twisted or folded row fails the test.
fn profile(surface: &Surface, direction: Vec3) -> Option<usize> {
    let Surface::Nurbs(net) = surface else {
        return None;
    };
    let pairs = net.ruling_pairs()?;
    let &[(i, _), (j, _)] = pairs.first()?;
    let points = net.weighted_points().unwrap_or_else(|| net.points());
    let d = vec3(direction);
    let mut sense = None;
    for [(u, v), (s, t)] in pairs {
        if let Some(w) = net.weights() {
            let weight = *w.get(u, v)?;
            if weight <= 0.0 || weight != *w.get(s, t)? {
                return None;
            }
        }
        let a = Point3::from_array(*points.get(u, v)?);
        let b = Point3::from_array(*points.get(s, t)?);
        let step = difference3(b, a);
        let sign = dot3(&step, &d).sign();
        if sign == 0
            || sign != *sense.get_or_insert(sign)
            || cross3(&step, &d).iter().any(|x| x.sign() != 0)
        {
            return None;
        }
    }
    Some(usize::from(i != j))
}

/// A wall on a constant section, with the parameter correspondence required to
/// read its trims. A ruled extension retains the parameters of the face.
#[derive(Clone, Copy)]
pub(crate) struct Wall<'a> {
    surface: &'a Surface,
    ruled: bool,
    axis: usize,
    direction: Vec3,
    radius: f64,
}

/// Both nets must carry the section. A straight picked edge alone is insufficient.
pub(crate) fn sections(blend: &Blend, ruled: [bool; 2]) -> Option<[Wall<'_>; 2]> {
    let (Section::Circle, Size::Constant(r), Some(Curve::Line(line))) =
        (blend.section(), blend.size(), blend.spine().single())
    else {
        return None;
    };
    let direction = line.direction();
    let [a, b] = blend.supports();
    let [ra, rb] = ruled;
    let wall = |surface, ruled| {
        Some(Wall {
            surface,
            ruled,
            axis: profile(surface, direction)?,
            direction,
            radius: r.mm(),
        })
    };
    Some([wall(a.surface(), ra)?, wall(b.surface(), rb)?])
}

/// One smooth upright of a rectangular wall in parameter space. The inward direction is
/// used only to ask the region about the other parameter, never to move a station.
pub(crate) struct Division {
    pub(crate) edge: EdgeId,
    axis: usize,
    at: f64,
    opposite: f64,
}

impl Division {
    /// Bound the distance to the line by |(p-o) x d| / |d| plus the station error.
    /// By translation this holds for the entire rail. The body's zone is the most
    /// that counts as on the boundary, as in the trace's grazing test. Only move
    /// the region query, so nearby radii still give their own feet and volumes.
    pub(crate) fn inward(&self, body: &Brep, first: &Station, k: usize) -> Option<Vec2> {
        let EdgeShape::Curve {
            curve: Curve::Line(line),
            ..
        } = body.edge(self.edge)?.shape()
        else {
            return None;
        };
        let p = first.feet().get(k)?.to_vec();
        let o = line.origin().to_vec();
        let lift = |v: Vec3| Vec3::from_array(v.to_array().map(Ivl::from));
        let d = lift(line.direction());
        let gap = (lift(p) - lift(o)).cross(d).norm() / d.norm();
        let bound = Ivl::from(first.bound());
        if (gap + bound).hi <= body.resolution().zone().mm() {
            // Translating the profile interval halfway across the patch must
            // put it strictly between this side and its opposite.
            let by = (self.opposite - self.at) * 0.5;
            let x = first.proved().get(2 * k + self.axis).copied()?;
            if (x - Ivl::from(self.at)).mag() >= by.abs() {
                return None;
            }
            return Some(if self.axis == 0 {
                Vec2::new(by, 0.0)
            } else {
                Vec2::new(0.0, by)
            });
        }
        None
    }
}

/// Only a whole rectangular patch: no holes, partial divider or oblique trim whose
/// crossing could be changed by reading the region towards the middle of the profile.
fn rectangle(body: &Brep, face: FaceId, wall: Wall<'_>) -> Option<[(EdgeId, f64); 2]> {
    let f = body.face(face)?;
    if f.loops().len() != 1 || f.uses().count() != 4 || f.record().is_bounded_region() != Some(true)
    {
        return None;
    }
    let mut sides = Vec::new();
    let mut rims = Vec::new();
    for u in f.uses() {
        let e = u.record().edge;
        let (held, at) = iso::edge_iso_on(body, face, (wall.surface, wall.ruled), e)?;
        if held == wall.axis {
            sides.push((e, at));
        } else {
            rims.push(at);
        }
    }
    let ([(a, x), (b, y)], [lo, hi]) = (sides.as_slice(), rims.as_slice()) else {
        return None;
    };
    (x != y && lo != hi).then_some([(*a, *x), (*b, *y)])
}

/// The straight, smooth divisions that cannot be exits, independently on each wall.
/// Sharp edges and the two rims keep the usual crossing tests.
pub(crate) fn divisions(
    body: &Brep,
    face: FaceId,
    wall: Wall<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Division>, TraceError> {
    let Some([a, b]) = rectangle(body, face, wall) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for ((edge, at), (_, opposite)) in [(a, b), (b, a)] {
        let Some(EdgeShape::Curve {
            curve: Curve::Line(line),
            ..
        }) = body.edge(edge).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        if cross3(&vec3(wall.direction), &vec3(line.direction()))
            .iter()
            .any(|x| x.sign() != 0)
        {
            continue;
        }
        // The middle's smoothness test applies all along this edge only when
        // the adjacent wall also keeps its normal along the same ruling.
        let Some(across) = body
            .edge(edge)
            .and_then(|e| e.fins().find(|f| f.face != face))
            .and_then(|fin| body.face(fin.face))
        else {
            continue;
        };
        let Some(other_axis) = profile(across.surface(), wall.direction) else {
            continue;
        };
        if iso::edge_iso(body, across.id(), across.surface(), edge).map(|p| p.0) != Some(other_axis)
        {
            continue;
        }
        match crate::sides(body, edge, wall.radius, budget, stop) {
            Err(TraceError::Smooth { .. }) => out.push(Division {
                edge,
                axis: wall.axis,
                at,
                opposite,
            }),
            Err(e @ (TraceError::Exhausted(_) | TraceError::Stopped)) => return Err(e),
            _ => {}
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The end rulings alone cannot distinguish these patches. Change only the
    /// interior control pair of the rational quadratic, or its second weight.
    fn patch(tip: [f64; 3], weight: f64, transpose: bool) -> Surface {
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let (p, q, r, s, t) = (
            [0., 0., 0.],
            [0., 0., 10.],
            [1., 1., 0.],
            [2., 0., 0.],
            [2., 0., 10.],
        );
        let (a, b, rows, cols, points, w) = if transpose {
            (
                v,
                u,
                2,
                3,
                vec![p, r, s, q, tip, t],
                vec![1., 0.8, 1., 1., weight, 1.],
            )
        } else {
            (
                u,
                v,
                3,
                2,
                vec![p, q, r, tip, s, t],
                vec![1., 1., 0.8, weight, 1., 1.],
            )
        };
        let net = NurbsSurface::new(
            a,
            b,
            Net::new(rows, cols, points).unwrap(),
            Some(Net::new(rows, cols, w).unwrap()),
        )
        .unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    #[test]
    fn only_parallel_rulings_with_matching_weights_keep_a_fixed_profile() {
        for transpose in [false, true] {
            let wall = patch([1., 1., 9.], 0.8, transpose);
            assert_eq!(profile(&wall, -Vec3::Z), Some(usize::from(transpose)));
            assert_eq!(profile(&wall, Vec3::new(1e-15, 0., 1.)), None);
            let tilted = patch([1.0_f64.next_up(), 1., 10.], 0.8, transpose);
            assert_eq!(profile(&tilted, Vec3::Z), None);
            let reversed = patch([1., 1., -10.], 0.8, transpose);
            assert_eq!(profile(&reversed, Vec3::Z), None);
            let changed = patch([1., 1., 10.], 0.8_f64.next_up(), transpose);
            assert_eq!(profile(&changed, Vec3::Z), None);
        }
    }
}
