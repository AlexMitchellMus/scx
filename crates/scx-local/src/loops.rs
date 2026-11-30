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

/// A box `[x_lo, x_hi, y_lo, y_hi]` holding segment `seg`, grown by `pad`: an arc's or a
/// circle's whole circle, an ellipse's circle on its longer semi-axis, a cubic's control
/// points.
fn seg_box(seg: &Segment, pad: f64) -> [f64; 4] {
    let round = |c: Point2, r: f64| [c.x - r, c.x + r, c.y - r, c.y + r];
    let pts = |p: &[Point2]| {
        p.iter().fold(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, q| [b[0].min(q.x), b[1].max(q.x), b[2].min(q.y), b[3].max(q.y)],
        )
    };
    let b = match *seg {
        Segment::Line { start, end } => pts(&[start, end]),
        Segment::Arc { centre, start, .. } => round(centre, start.distance(centre)),
        Segment::Circle { centre, radius, .. } => round(centre, radius),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => round(centre, major.length() * ratio.max(1.0)),
        Segment::Cubic { start, c1, c2, end } => pts(&[start, c1, c2, end]),
        // A kind this box does not know: the whole plane, so nothing is cleared by it.
        _ => [
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
        ],
    };
    [b[0] - pad, b[1] + pad, b[2] - pad, b[3] + pad]
}

/// Whether boxes `a` and `b` share a point.
fn meet(a: &[f64; 4], b: &[f64; 4]) -> bool {
    a[0] <= b[1] && b[0] <= a[1] && a[2] <= b[3] && b[2] <= a[3]
}

/// Whether a plane face's loops (`loops`, outer first) are shown apart by boxes alone, so
/// that the exact planar check could find no two loops crossing or touching and no hole
/// outside the outer loop or inside another hole: the holes' boxes, grown by `pad`, meet no
/// other hole's box and no box of an outer segment, and each hole lies inside the outer
/// loop by a ray cast against it. Only an outer loop of lines is cast against. `false`
/// says nothing either way: the exact check decides.
pub(crate) fn loops_apart(loops: &[Vec<Segment>], pad: f64) -> bool {
    let Some((outer, holes)) = loops.split_first() else {
        return true;
    };
    let mut lines = Vec::with_capacity(outer.len());
    for seg in outer {
        let Segment::Line { start, end } = *seg else {
            return false;
        };
        lines.push((start, end));
    }
    let outer_boxes: Vec<[f64; 4]> = outer.iter().map(|s| seg_box(s, pad)).collect();
    let mut hole_boxes: Vec<[f64; 4]> = Vec::with_capacity(holes.len());
    for hole in holes {
        let Some(first) = hole.first() else {
            return false;
        };
        let b = hole.iter().map(|s| seg_box(s, pad)).fold(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, q| {
                [
                    b[0].min(q[0]),
                    b[1].max(q[1]),
                    b[2].min(q[2]),
                    b[3].max(q[3]),
                ]
            },
        );
        if outer_boxes.iter().any(|o| meet(o, &b)) || hole_boxes.iter().any(|h| meet(h, &b)) {
            return false;
        }
        // The hole meets no outer segment's box, so it lies wholly on one side of the outer
        // loop: one point of it decides which, by the parity of a ray cast along +x.
        let p = first.start();
        let mut inside = false;
        for &(a, c) in &lines {
            if (a.y > p.y) != (c.y > p.y) {
                let x = a.x + (p.y - a.y) / (c.y - a.y) * (c.x - a.x);
                if x > p.x {
                    inside = !inside;
                }
            }
        }
        if !inside {
            return false;
        }
        hole_boxes.push(b);
    }
    true
}
