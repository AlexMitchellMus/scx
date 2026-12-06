// Written for solidcorex. Apache-2.0.
//! A traced profile placed in a plane.
//!
//! The rig traces a profile as a list of pieces in space: `{"line": {start, end}}`,
//! `{"arc": {center, axis, radius, reference, start, end}}` (angles about `axis` from
//! `reference`) and `{"nurbs": {degree, knots, points}}` (homogeneous points `[x, y, z, w]`).
//! [`segments`] places them in a frame's `x, y` plane as [`Segment`]s.

use scx_import_sc::Value as Json;
use scx_num::fmath::sin_cos;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

use crate::json::{field, get, num};

use crate::Land;

/// The three numbers of `j`, as a point.
pub fn point(j: &Json) -> Option<Point3> {
    let a = j.as_array()?;
    match a {
        [x, y, z] => Some(Point3::new(num(x)?, num(y)?, num(z)?)),
        _ => None,
    }
}

/// The three numbers of `j`, as a vector.
pub fn vector(j: &Json) -> Option<Vec3> {
    point(j).map(|p| Vec3::new(p.x, p.y, p.z))
}

/// A traced arc: its circle's centre, axis and radius, and its ends in space.
struct Arc {
    centre: Point3,
    axis: Vec3,
    radius: f64,
    from: Point3,
    to: Point3,
    whole: bool,
}

fn arc(a: &Json) -> Option<Arc> {
    let (centre, axis, radius, reference) = (
        point(get(a, "center"))?,
        vector(get(a, "axis"))?.normalized()?.as_vec(),
        num(get(a, "radius"))?,
        vector(get(a, "reference"))?.normalized()?.as_vec(),
    );
    let (s, e) = (num(get(a, "start"))?, num(get(a, "end"))?);
    let side = axis.cross(reference);
    let at = |t: f64| {
        let (sin, cos) = sin_cos(t);
        centre + (reference * cos + side * sin) * radius
    };
    Some(Arc {
        centre,
        axis,
        radius,
        from: at(s),
        to: at(e),
        whole: ((e - s).abs() - core::f64::consts::TAU).abs() < 1e-9,
    })
}

/// Every point that fixes a piece's place: its ends and, for an arc, its centre; for a
/// NURBS, its control points.
pub fn points(profile: &Json) -> Vec<Point3> {
    let mut out = Vec::new();
    for piece in profile.as_array().into_iter().flatten() {
        if let Some(l) = field(piece, "line") {
            out.extend(
                [point(get(l, "start")), point(get(l, "end"))]
                    .into_iter()
                    .flatten(),
            );
        } else if let Some(a) = field(piece, "arc").and_then(arc) {
            out.extend([a.centre, a.from, a.to]);
        } else if let Some(n) = field(piece, "nurbs") {
            for p in get(n, "points").as_array().into_iter().flatten() {
                if let Some([x, y, z, w]) = p.as_array().and_then(|q| {
                    let v: Option<Vec<f64>> = q.iter().map(num).collect();
                    v.and_then(|v| <[f64; 4]>::try_from(v).ok())
                }) {
                    out.push(Point3::new(x / w, y / w, z / w));
                }
            }
        }
    }
    out
}

/// The pieces of `profile` in `frame`'s `x, y` plane: lines, arcs and whole circles whose
/// axis is the frame's z (either way), and single-span non-rational cubic NURBS.
///
/// # Errors
///
/// [`Land::Unsupported`] for a piece off the plane by more than `zone`, an arc about another
/// axis, or a NURBS other than one non-rational cubic span; [`Land::Input`] for a piece that
/// is not well formed.
pub fn segments(profile: &Json, frame: &Frame, zone: f64) -> Result<Vec<Segment>, Land> {
    let z = frame.z().as_vec();
    let y = z.cross(frame.x().as_vec());
    let off = |p: Point3| (p - frame.origin()).dot(z).abs() > zone;
    let flat = |p: Point3| {
        let d = p - frame.origin();
        Point2::new(d.dot(frame.x().as_vec()), d.dot(y))
    };
    let bad = |w: &str| Land::Input(format!("profile {w}"));
    let mut out = Vec::new();
    for piece in profile.as_array().ok_or_else(|| bad("not a list"))? {
        if let Some(l) = field(piece, "line") {
            let (a, b) = (
                point(get(l, "start")).ok_or_else(|| bad("line"))?,
                point(get(l, "end")).ok_or_else(|| bad("line"))?,
            );
            if off(a) || off(b) {
                return Err(Land::Unsupported("profile off its plane".into()));
            }
            out.push(Segment::line(flat(a), flat(b)));
        } else if let Some(a) = field(piece, "arc") {
            let a = arc(a).ok_or_else(|| bad("arc"))?;
            let along = a.axis.dot(z);
            if along.abs() < 1.0 - 1e-9 || off(a.centre) {
                return Err(Land::Unsupported("profile arc about another axis".into()));
            }
            let sense = if along > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            out.push(if a.whole {
                Segment::circle(flat(a.centre), a.radius, sense)
            } else {
                Segment::arc(flat(a.centre), flat(a.from), flat(a.to), sense)
            });
        } else if let Some(n) = field(piece, "nurbs") {
            out.push(cubic(n, &flat, &off)?);
        } else {
            return Err(Land::Unsupported("profile piece".into()));
        }
    }
    Ok(out)
}

/// One non-rational cubic Bezier span as a [`Segment::cubic`].
fn cubic(
    n: &Json,
    flat: &impl Fn(Point3) -> Point2,
    off: &impl Fn(Point3) -> bool,
) -> Result<Segment, Land> {
    let unsupported = || Land::Unsupported("profile nurbs other than one cubic span".into());
    let pts: Vec<[f64; 4]> = get(n, "points")
        .as_array()
        .into_iter()
        .flatten()
        .map(|p| {
            let v: Option<Vec<f64>> = p.as_array()?.iter().map(num).collect();
            v.and_then(|v| <[f64; 4]>::try_from(v).ok())
        })
        .collect::<Option<_>>()
        .ok_or_else(|| Land::Input("profile nurbs points".into()))?;
    if get(n, "degree").as_u64() != Some(3) || pts.len() != 4 || pts.iter().any(|p| p[3] != 1.0) {
        return Err(unsupported());
    }
    let q: Vec<Point3> = pts.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect();
    if q.iter().any(|&p| off(p)) {
        return Err(Land::Unsupported("profile off its plane".into()));
    }
    let [a, b, c, d] = q.as_slice() else {
        return Err(unsupported());
    };
    Ok(Segment::cubic(flat(*a), flat(*b), flat(*c), flat(*d)))
}
