// Written for solidcorex. Apache-2.0.
//! A block whose flat top runs on into a spline patch, for tests of an edge that is smooth on a
//! part of its length only.

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::{GenError, Result};

const fn bad<E>(what: &'static str) -> impl Fn(E) -> GenError {
    move |_| GenError::Degenerate(what)
}

/// The block over `x` in `0..10`, `y` in `-strip..4`, up from `z = -10` to a flat top as far as `y = 0` and
/// from there to the patch `(10 u, v, -(v g(u) + v^2 / 8))`, not finished; its edge at `y = -strip` of the
/// top, and the joint at `y = 0`. `g` is the quadratic spline on `knots` with the coefficients `fall`:
/// where it is 0 the two faces are tangent along the joint, and elsewhere they fold by `atan g`.
///
/// # Errors
///
/// A spline its constructor refuses, or a part the draft refuses.
pub fn joined_block(
    strip: f64,
    knots: &[f64],
    fall: &[f64],
    doc: &Document,
) -> Result<(Draft, [EdgeId; 2])> {
    const WIDE: f64 = 4.0;
    let ku = KnotVector::new(2, knots.to_vec()).map_err(bad("knots"))?;
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, WIDE, WIDE, WIDE]).map_err(bad("knots"))?;
    let poles = (fall.iter().enumerate()).flat_map(|(i, g)| {
        // `10 u` has the means of the knots inside each pole's span for coefficients
        let mean = knots.iter().skip(i + 1).take(2).sum::<f64>() / 2.0;
        let z = [0.0, 0.5 * WIDE * g, WIDE * g + WIDE * WIDE / 8.0];
        [0.0, 0.5, 1.0]
            .into_iter()
            .zip(z)
            .map(move |(v, z)| [10.0 * mean, WIDE * v, -z])
    });
    let poles = Net::new(fall.len(), 3, poles.collect()).map_err(bad("net"))?;
    let net = NurbsSurface::new(ku, kv, poles, None).map_err(bad("patch"))?;
    let patch = Surface::Nurbs(Arc::new(net.clone()));
    let on = |u: f64, v: f64| patch.point(Point2::new(u, v));

    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let region = d.add_region(true)?;
    let inside = d.add_shell(ShellRecord::new(region))?;
    let at = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let places = [
        at(0.0, -strip, 0.0),
        at(10.0, -strip, 0.0),
        on(0.0, 0.0),
        on(1.0, 0.0),
        on(0.0, WIDE),
        on(1.0, WIDE),
        at(0.0, -strip, -10.0),
        at(10.0, -strip, -10.0),
        at(0.0, WIDE, -10.0),
        at(10.0, WIDE, -10.0),
    ];
    let mut v = Vec::new();
    for p in places {
        v.push(d.add_vertex(VertexRecord::new(p))?);
    }
    let [a, b, c, e, f, g, a1, b1, f1, g1] = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9];
    let vertex = |i: usize| v.get(i).copied().ok_or(GenError::Degenerate("vertex"));
    let place = |i: usize| places.get(i).copied().ok_or(GenError::Degenerate("vertex"));
    let unit = Extent1d::new(0.0, 1.0).ok_or(GenError::Degenerate("interval"))?;
    let wide = Extent1d::new(0.0, WIDE).ok_or(GenError::Degenerate("interval"))?;
    let mut add = |curve: Curve, interval: Extent1d, i: usize, j: usize| -> Result<EdgeId> {
        let shape = EdgeShape::Curve { curve, interval };
        Ok(d.add_edge(EdgeGeom::new(shape, [vertex(i)?, vertex(j)?]))?)
    };
    let mut line = |i: usize, j: usize| -> Result<EdgeId> {
        let (p, q) = (place(i)?, place(j)?);
        add(Curve::Line(Line::new(p, q - p)?), unit, i, j)
    };
    let front = [line(a, b)?, line(a, a1)?, line(b, b1)?, line(a1, b1)?];
    let back = [line(f, f1)?, line(g, g1)?, line(f1, g1)?];
    let along = [line(a, c)?, line(b, e)?, line(a1, f1)?, line(b1, g1)?];
    let mut iso = |held: ParamAxis, t: f64, over, i, j| -> Result<EdgeId> {
        let curve = net.iso(held, t).map_err(bad("line of the patch"))?;
        add(Curve::Nurbs(Arc::new(curve)), over, i, j)
    };
    let joint = iso(ParamAxis::V, 0.0, unit, c, e)?;
    let far = iso(ParamAxis::V, WIDE, unit, f, g)?;
    let left = iso(ParamAxis::U, 0.0, wide, c, f)?;
    let right = iso(ParamAxis::U, 1.0, wide, e, g)?;

    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let trim = |from: [f64; 2], along: [f64; 2], interval| -> Result<UseGeom> {
        let (from, along) = (Point2::new(from[0], from[1]), Vec2::new(along[0], along[1]));
        Ok(UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(from, along)?),
            interval,
        })
    };
    let uses = vec![
        EdgeUse::new(joint, fw, trim([0.0, 0.0], [1.0, 0.0], unit)?),
        EdgeUse::new(right, fw, trim([1.0, 0.0], [0.0, 1.0], wide)?),
        EdgeUse::new(far, rv, trim([0.0, WIDE], [1.0, 0.0], unit)?),
        EdgeUse::new(left, rv, trim([0.0, 0.0], [0.0, 1.0], wide)?),
    ];
    let ring = vec![LoopRecord::new(uses)];
    d.add_face(FaceRecord::new(patch, [outside, inside], ring))?;
    let [x, y, z] = [Vec3::X, Vec3::Y, Vec3::Z];
    let [ab, aa, bb, ab1] = front;
    let [ff, gg, fg1] = back;
    let [ac, be, af1, bg1] = along;
    let flats = [
        (a, z, vec![(ab, fw), (be, fw), (joint, rv), (ac, rv)]),
        (a, y * -1.0, vec![(ab1, fw), (bb, rv), (ab, rv), (aa, fw)]),
        (f, y, vec![(fg1, rv), (ff, rv), (far, fw), (gg, fw)]),
        (
            a,
            x * -1.0,
            vec![(af1, rv), (aa, rv), (ac, fw), (left, fw), (ff, fw)],
        ),
        (
            b,
            x,
            vec![(bg1, fw), (gg, rv), (right, rv), (be, rv), (bb, fw)],
        ),
        (
            a1,
            z * -1.0,
            vec![(af1, fw), (fg1, fw), (bg1, rv), (ab1, rv)],
        ),
    ];
    for (i, out, ring) in flats {
        let hint = if out.x.abs() > 0.5 { y } else { x };
        let frame = Frame::new(place(i)?, out, hint).ok_or(GenError::Degenerate("frame"))?;
        let plane = Surface::Plane(Plane::new(frame));
        let loops = d.exact_loops(&plane, &[ring], doc).map_err(bad("loops"))?;
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))?;
    }
    Ok((d, [ab, joint]))
}
