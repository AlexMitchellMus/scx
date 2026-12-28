// Written for solidcorex. Apache-2.0.
//! A single end has cleared its conical land. Where the cylinder has
//! one ruling seam, keep the entire opposite trim in the same chart.
use super::super::rim::{apart, dot, exact, height, xyz};
use super::{Brep, EPS, FaceId, FaceSide, Flat, Frame, Ivl, Surface, Vec3, norm};
use crate::{OffsetDefect, OffsetError};
use scx_brep::{Draft, EdgeGeom, EdgeId, EdgeShape, VertexId, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::{
    expansion::Expansion, extent1d::Extent1d, frame::Sense, math::Affine, vector3d::Point3,
};
use std::collections::BTreeSet;

pub(super) struct Disk {
    pub wall: FaceId,
    pub cap: FaceId,
    pub bevel: FaceId,
    pub centre: Point3,
    /// The plane the cap is asked to lie on, and the most the built one may stand off it.
    pub to: Flat,
    pub hair: f64,
}

pub(super) struct Cut {
    end: Disk,
    edges: BTreeSet<EdgeId>,
    vertices: BTreeSet<VertexId>,
    path: Vec<(EdgeId, Sense)>,
    split: usize,
    ring: Circle,
    at: Point3,
    interval: Extent1d,
    surface: Surface,
}

/// Where the seam `line` meets the new end: its parameter there and the corner to write. The end
/// is the disk of `radius` about `centre`, square to `n`.
///
/// What is stored is the line and the parameter, so the point they stand for is measured, not the
/// corner it is rounded to: a line that starts far off has parameters too coarse to stop on the
/// plane, and evaluating it hides that. `None` where that point, or the corner, is not surely
/// within `hair` of the rim.
fn corner(line: &Line, centre: Point3, n: Vec3, radius: f64, hair: f64) -> Option<(f64, Point3)> {
    let dir = line.direction();
    // By an exact sum: the line may start, and the cap's plane be stored, any distance away.
    let t = height((line.origin(), n), centre, Vec3::ZERO) / dot(exact(dir), exact(n));
    let t = t.mid();
    let at = line.point(t);
    if !(t.is_finite() && at.is_finite()) {
        return None;
    }
    let stray = |o: f64, d: f64, at: f64| {
        Expansion::difference(o, at)
            .add(&Expansion::of(d).mul(&Expansion::of(t)))
            .enclosure()
    };
    let o = line.origin();
    let stray = norm([
        stray(o.x, dir.x, at.x),
        stray(o.y, dir.y, at.y),
        stray(o.z, dir.z, at.z),
    ]);
    let off = norm(apart(xyz(at), xyz(centre))) - Ivl::from(radius);
    let up = height((centre, n), at, Vec3::ZERO);
    let within = |v: Ivl| (Ivl::from(v.mag()) + stray).hi <= hair;
    (within(off) && within(up)).then_some((t, at))
}

impl Disk {
    pub(super) fn cut(self, b: &Brep, tick: &mut dyn FnMut() -> Option<()>) -> Option<Cut> {
        let wall = b.face(self.wall)?;
        let cap = b.face(self.cap)?;
        let cone = b.face(self.bevel)?;
        let Surface::Cylinder(c) = wall.surface() else {
            return None;
        };
        let n = self.to.n;
        if wall.loops().len() != 1 {
            return None;
        }
        let mut edges = BTreeSet::new();
        let mut vertices = BTreeSet::new();
        for u in cap.uses().chain(cone.uses()) {
            tick()?;
            let edge = u.edge();
            if edge.fins().len() != 2
                || edge
                    .fins()
                    .any(|fin| ![self.cap, self.bevel, self.wall].contains(&fin.face))
            {
                return None;
            }
            edges.insert(edge.id());
            vertices.extend(edge.ends());
        }
        // Read the loop starting with the use that climbs to the old end.
        // A single run of departing edges lies between the two seam uses.
        let mut path = Vec::new();
        let mut first = None;
        for u in wall.uses() {
            tick()?;
            let e = u.edge();
            if !edges.contains(&e.id()) && vertices.contains(&u.end().id()) {
                if first.is_some() || e.fins().len() != 2 || e.fins().any(|f| f.face != self.wall) {
                    return None;
                }
                first = Some(path.len());
            }
            path.push((e.id(), u.sense()));
        }
        path.rotate_left(first?);
        let &(seam, sense) = path.first()?;
        let split = path.iter().skip(1).position(|(e, _)| !edges.contains(e))? + 1;
        let &(down, back) = path.get(split)?;
        if split < 2
            || down != seam
            || back == sense
            || path.iter().skip(split + 1).any(|(e, _)| edges.contains(e))
        {
            return None;
        }
        let edge = b.edge(seam)?;
        let EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        } = edge.shape()
        else {
            return None;
        };
        let dir = line.direction();
        if edge.accuracy().is_some() || dir.cross(n).length() > EPS * dir.length() {
            return None;
        }
        // What cannot be placed to a hair is built anew by the general construction.
        let (t, at) = corner(line, self.centre, n, c.radius().mm(), self.hair)?;
        // At last contact the seam may already terminate on the new
        // circle. Intersect its supporting line, retaining the fixed end.
        let interval = if sense == Sense::Forward {
            Extent1d::new(interval.min(), t)?
        } else {
            Extent1d::new(t, interval.max())?
        };
        if interval.length() * dir.length() <= b.resolution().zone().mm() {
            return None;
        }
        let frame = Frame::new(self.centre, n, at - self.centre)?;
        let ring = Circle::new(frame, c.radius(), Sense::Forward).ok()?;
        let moved = Affine::translation(n * self.to.lift.mid());
        let surface = cap.surface().transformed(&moved).ok()?.0;
        let Surface::Plane(plane) = &surface else {
            return None;
        };
        let stands = Flat {
            p: plane.frame().origin(),
            n,
            lift: Ivl::from(0.),
        };
        let off = stands.off(self.centre, n, 2. * c.radius().mm());
        if off.is_nan() || off > self.hair {
            return None;
        }
        Some(Cut {
            end: self,
            edges,
            vertices,
            path,
            split,
            ring,
            at,
            interval,
            surface,
        })
    }
}

impl Cut {
    pub(super) fn apply(self, b: &Brep, cx: &super::Cx<'_>) -> Result<Draft, OffsetError> {
        let Self {
            end,
            edges,
            vertices,
            mut path,
            split,
            ring,
            at,
            interval,
            surface,
        } = self;

        let absent = || OffsetError::Defect(OffsetDefect::Geometry);
        let doc = cx.doc;
        let &(seam, sense) = path.first().ok_or_else(absent)?;
        let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
        let pcurve = |e| OffsetError::Defect(OffsetDefect::Pcurve(e));
        let cap = b.face(end.cap).ok_or_else(absent)?;
        let wall = b.face(end.wall).ok_or_else(absent)?;
        let mut d = b.edit();
        let mut kept = d.kept_uses(end.wall, doc).ok_or_else(absent)?;
        kept.forget(seam);
        let v = d.add_vertex(VertexRecord::new(at)).map_err(table)?;
        let geom = d.edge_mut(seam).ok_or_else(absent)?;
        let [start, finish] = &mut geom.ends;
        if sense == Sense::Forward {
            *finish = v;
        } else {
            *start = v;
        }
        let EdgeShape::Curve { interval: new, .. } = &mut geom.shape else {
            return Err(absent());
        };
        *new = interval;
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(ring),
            interval: Extent1d::new(0., std::f64::consts::TAU).ok_or_else(absent)?,
        };
        let circle = d.add_edge(EdgeGeom::new(shape, [v, v])).map_err(table)?;
        let cap_sense = if cap.shell(FaceSide::Front).region().is_solid() {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let wall_sense = if wall.shell(FaceSide::Front).region().is_solid() {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        path.splice(1..split, [(circle, wall_sense)]);
        let loops = d
            .exact_loops_kept(wall.surface(), &[path], doc, &mut kept)
            .map_err(pcurve)?;
        d.edit_face(end.wall, |r| r.loops = loops)
            .ok_or_else(absent)?;
        let loops = d
            .exact_loops(&surface, &[vec![(circle, cap_sense)]], doc)
            .map_err(pcurve)?;
        d.edit_face(end.cap, |r| {
            r.surface = surface;
            r.loops = loops;
        })
        .ok_or_else(absent)?;
        d.remove_face(end.bevel).ok_or_else(absent)?;
        for e in edges {
            d.remove_edge(e).ok_or_else(absent)?;
        }
        for v in vertices {
            d.remove_vertex(v).ok_or_else(absent)?;
        }
        Ok(d)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The new corner is where the stored line stands at the stored parameter. One that starts
    /// 3 * 2^36 away has steps of 1.5e-5 there, and evaluates to a point right on the plane.
    #[test]
    fn a_corner_the_seams_parameter_cannot_reach_is_not_taken() {
        let centre = Point3::new(0., 0., 0.5);
        for way in [1., -1.] {
            for n in [Vec3::Z, -Vec3::Z] {
                let read = |far: f64| {
                    let dir = Vec3::new(0., 0., 3. * way);
                    let line = Line::new(Point3::new(10., 0., -3. * far * way), dir).unwrap();
                    (line, corner(&line, centre, n, 10., 1e-9))
                };
                let (line, near) = read(0.);
                let (t, at) = near.unwrap();
                assert_eq!(at, line.point(t));
                assert!((at - Point3::new(10., 0., 0.5)).length() < 1e-15);
                for far in [16_777_216., 68_719_476_736.] {
                    let (line, found) = read(far);
                    // The parameter nearest the plane, and the point it evaluates to.
                    let t = far + way / 6.;
                    assert!((line.point(t).z - 0.5).abs() < 1e-15, "{far} {way}");
                    let off = (3. * (t - far) * way - 0.5).abs();
                    assert!(off > 1e-9, "{far} {way} {off}");
                    assert!(found.is_none(), "{far} {way} {n:?}");
                }
            }
        }
    }
}
