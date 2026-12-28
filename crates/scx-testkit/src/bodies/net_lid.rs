// Written for solidcorex. Apache-2.0.
//! A face of a spline net cut along the net's own lines, alone or closed below by a plane: a
//! lid, for tests of a face with a crease inside it.

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::{GenError, Result};

const fn bad<E>(what: &'static str) -> impl Fn(E) -> GenError {
    move |_| GenError::Degenerate(what)
}

/// The body of the face of `net` inside the polygon `corners` of its uv, counter-clockwise,
/// each side along `u` or along `v`, not finished; and that face. With a `floor` the outline lies
/// in its plane, which closes the solid between the two: its normal is out of the solid, as
/// `S_u x S_v` is. With none the body is a sheet.
///
/// # Errors
///
/// A side along neither direction, or a part the draft refuses.
pub fn net_lid(
    net: &NurbsSurface<3>,
    corners: &[[f64; 2]],
    floor: Option<Frame>,
    doc: &Document,
) -> Result<(Draft, FaceId)> {
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let inside = match floor {
        Some(_) => {
            let region = d.add_region(true)?;
            d.add_shell(ShellRecord::new(region))?
        }
        None => outside,
    };
    let surface = Surface::Nurbs(Arc::new(net.clone()));
    let mut vertices = Vec::new();
    for &[u, v] in corners {
        let p: Point3 = surface.point(Point2::new(u, v));
        vertices.push(d.add_vertex(VertexRecord::new(p))?);
    }
    let mut uses = Vec::new();
    let mut ring = Vec::new();
    let next = |i: usize| (i + 1) % corners.len();
    for (i, (&[u0, v0], &a)) in corners.iter().zip(&vertices).enumerate() {
        let (Some(&[u1, v1]), Some(&b)) = (corners.get(next(i)), vertices.get(next(i))) else {
            return Err(GenError::Degenerate("corners"));
        };
        // the line of the net the side lies on, and its two ends along it
        let (held, at, [from, to]) = if u0.to_bits() == u1.to_bits() {
            (ParamAxis::U, u0, [v0, v1])
        } else if v0.to_bits() == v1.to_bits() {
            (ParamAxis::V, v0, [u0, u1])
        } else {
            return Err(GenError::Degenerate("a side along neither direction"));
        };
        let (sense, ends) = if from < to {
            (Sense::Forward, [a, b])
        } else {
            (Sense::Reversed, [b, a])
        };
        let interval =
            Extent1d::new(from.min(to), from.max(to)).ok_or(GenError::Degenerate("side"))?;
        let curve = Curve::Nurbs(Arc::new(net.iso(held, at).map_err(bad("line of the net"))?));
        let edge = d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))?;
        let (origin, along) = match held {
            ParamAxis::U => (Point2::new(at, 0.0), Vec2::new(0.0, 1.0)),
            ParamAxis::V => (Point2::new(0.0, at), Vec2::new(1.0, 0.0)),
        };
        let trim = UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(origin, along)?),
            interval,
        };
        uses.push(EdgeUse::new(edge, sense, trim));
        let back = match sense {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        };
        ring.push((edge, back));
    }
    let lid = d.add_face(FaceRecord::new(
        surface,
        [outside, inside],
        vec![LoopRecord::new(uses)],
    ))?;
    if let Some(frame) = floor {
        ring.reverse();
        let plane = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&plane, &[ring], doc).map_err(bad("loops"))?;
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))?;
    }
    Ok((d, lid))
}
