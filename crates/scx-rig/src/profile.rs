// Written for solidcorex. Apache-2.0.
//! A traced profile placed in a plane.
//!
//! The rig traces a profile as a list of pieces in space: `{"line": {start, end}}`,
//! `{"arc": {center, axis, radius, reference, start, end}}` (angles about `axis` from
//! `reference`) and `{"nurbs": {degree, knots, points}}` (each point `[x, y, z, w]`: the control point in
//! space and its weight apart, as the pin hands them to SMLib, not `w` times the point).
//! [`segments`] places them in a frame's `x, y` plane as [`Segment`]s, a NURBS as its Bézier
//! spans ([`scx_planar::nurbs_segments`]); [`placed`] also gives the points where one curve's
//! spans meet, so a maker can make each curve one face again.

use scx_import_sc::Value as Json;
use scx_num::fmath::sin_cos;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Segment, nurbs_segments};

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
    mid: Point3,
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
        mid: at(0.5 * (s + e)),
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
                if let Some([x, y, z, _w]) = homogeneous(p) {
                    out.push(Point3::new(x, y, z));
                }
            }
        }
    }
    out
}

/// The pieces of `profile` in `frame`'s `x, y` plane ([`placed`] without the joints).
///
/// # Errors
///
/// As [`placed`].
pub fn segments(profile: &Json, frame: &Frame, zone: f64) -> Result<Vec<Segment>, Land> {
    placed(profile, frame, zone).map(|p| p.segments)
}

/// A profile placed in a plane: its segments, and the points where two spans of one NURBS
/// piece meet (and a closed NURBS piece's own start), where the segments are one curve.
#[derive(Debug, Clone, Default)]
pub struct Placed {
    /// The segments, in the pieces' order.
    pub segments: Vec<Segment>,
    /// The joints within one NURBS piece.
    pub joints: Vec<Point2>,
}

/// The midpoint of each arc of `profile`: with [`points`], the points that fix where a
/// profile reaches (an arc whose ends and centre lie on a line, as a half circle on a revolve's
/// axis, reaches off it at its middle).
pub fn arc_mids(profile: &Json) -> Vec<Point3> {
    profile
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|piece| field(piece, "arc").and_then(arc))
        .map(|a| a.mid)
        .collect()
}

/// The pieces of `profile` in `frame`'s `x, y` plane: lines, arcs and whole circles whose
/// axis is the frame's z (either way), and NURBS curves as their Bézier spans
/// ([`scx_planar::nurbs_segments`]: a line, a cubic, a Bézier or a conic arc each).
///
/// # Errors
///
/// [`Land::Unsupported`] for a piece off the plane by more than `zone`, an arc about another
/// axis; `nurbs_segments`' refusal for a NURBS it does not take; [`Land::Input`]
/// for a piece that is not well formed.
pub fn placed(profile: &Json, frame: &Frame, zone: f64) -> Result<Placed, Land> {
    let z = frame.z().as_vec();
    let y = z.cross(frame.x().as_vec());
    let off = |p: Point3| (p - frame.origin()).dot(z).abs() > zone;
    let flat = |p: Point3| {
        let d = p - frame.origin();
        Point2::new(d.dot(frame.x().as_vec()), d.dot(y))
    };
    let bad = |w: &str| Land::Input(format!("profile {w}"));
    let mut out = Vec::new();
    let mut joints = Vec::new();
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
            let spans = spans(n, &flat, &off)?;
            if let (Some(first), Some(last)) = (spans.first(), spans.last())
                && (first.start() - last.end()).length() <= zone
            {
                joints.push(first.start());
            }
            joints.extend(spans.iter().skip(1).map(Segment::start));
            out.extend(spans);
        } else {
            return Err(Land::Unsupported("profile piece".into()));
        }
    }
    Ok(Placed {
        segments: out,
        joints,
    })
}

/// The four numbers of a traced NURBS point.
fn homogeneous(p: &Json) -> Option<[f64; 4]> {
    let v: Option<Vec<f64>> = p.as_array()?.iter().map(num).collect();
    v.and_then(|v| <[f64; 4]>::try_from(v).ok())
}

/// A traced NURBS curve as its Bézier spans in the plane ([`scx_planar::nurbs_segments`]).
fn spans(
    n: &Json,
    flat: &impl Fn(Point3) -> Point2,
    off: &impl Fn(Point3) -> bool,
) -> Result<Vec<Segment>, Land> {
    let bad = || Land::Input("profile nurbs".into());
    let pts: Vec<[f64; 4]> = get(n, "points")
        .as_array()
        .into_iter()
        .flatten()
        .map(homogeneous)
        .collect::<Option<_>>()
        .ok_or_else(bad)?;
    let degree = get(n, "degree")
        .as_u64()
        .and_then(|d| usize::try_from(d).ok())
        .ok_or_else(bad)?;
    let knots: Vec<f64> = get(n, "knots")
        .as_array()
        .into_iter()
        .flatten()
        .map(num)
        .collect::<Option<_>>()
        .ok_or_else(bad)?;
    let q: Vec<Point3> = pts.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect();
    if q.iter().any(|&p| off(p)) {
        return Err(Land::Unsupported("profile off its plane".into()));
    }
    let plane: Vec<[f64; 2]> = q
        .iter()
        .map(|&p| {
            let f = flat(p);
            [f.x, f.y]
        })
        .collect();
    let w: Vec<f64> = pts.iter().map(|p| p[3]).collect();
    let weights = w.iter().any(|&x| x != 1.0).then_some(w);
    let knots = KnotVector::new(degree, knots).map_err(|_| bad())?;
    let curve = NurbsCurve::new(knots, plane, weights).map_err(|_| bad())?;
    nurbs_segments(&curve).map_err(|e| crate::landed(e.kind(), e.name()))
}
