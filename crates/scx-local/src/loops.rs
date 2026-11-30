// Written for solidcorex. Apache-2.0.
//! A plane face's loops read back in the plane's own coordinates, so a stage can check that
//! they still bound a region (no two of their segments cross or touch). Shared by
//! [`extend`](crate::extend) and [`replace`](crate::replace).

use scx_brep::{EdgeShape, Face};
use scx_curve::Curve;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::Segment;
use scx_surface::Surface;

/// Face `face`'s loops as plane segments, outer first: `None` when the face is not on a plane,
/// or an edge is other than a line or a circle.
pub(crate) fn plane_loops(face: Face<'_>) -> Option<Vec<Vec<Segment>>> {
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let fr = pl.frame();
    let (o, x, y, z) = (
        fr.origin(),
        fr.x().as_vec(),
        fr.y().as_vec(),
        fr.z().as_vec(),
    );
    let at = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::new();
        for u in lp.uses() {
            let edge = u.edge();
            let (s, e) = (u.start().point(), u.end().point());
            let seg = match edge.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => Segment::line(at(s), at(e)),
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => {
                    let turn = c.frame().z().as_vec().dot(z) * c.sense().sign() * u.sense().sign();
                    let sense = if turn > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    let centre = at(c.frame().origin());
                    if u.start().id() == u.end().id() {
                        Segment::circle(centre, c.radius().mm(), sense)
                    } else {
                        Segment::arc(centre, at(s), at(e), sense)
                    }
                }
                _ => return None,
            };
            segs.push(seg);
        }
        loops.push(segs);
    }
    Some(loops)
}
