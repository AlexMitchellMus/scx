// Written for solidcorex. Apache-2.0.
//! A traced profile as curves in space.
//!
//! [`crate::profile`] places a profile's pieces in a plane; a loft section that lies in no
//! plane, or a sweep's profile placed by stations, is read here as the pieces' own curves in
//! space ([`PatchSide`]s): a line from its start to its end, an arc on its circle over its
//! angles, a NURBS as its knots and points `[x, y, z, w]` (each point and its weight).

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Circle, Curve, Line};
use scx_import_sc::Value as Json;
use scx_make::PatchSide;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::Land;
use crate::json::{field, get, num, nums};
use crate::profile::{point, vector};

/// The pieces of `profile` as curves in space, in order.
///
/// # Errors
///
/// [`Land::Input`] for a piece that is not well formed (a line of no length, an arc of no
/// radius or with its reference along its axis, a NURBS whose knots or points do not make
/// one); [`Land::Unsupported`] for a piece of another kind.
pub fn sides(profile: &Json) -> Result<Vec<PatchSide>, Land> {
    let bad = |w: &str| Land::Input(format!("profile {w}"));
    let mut out = Vec::new();
    for piece in profile.as_array().ok_or_else(|| bad("not a list"))? {
        let side = if let Some(l) = field(piece, "line") {
            let (a, b) = (
                point(get(l, "start")).ok_or_else(|| bad("line"))?,
                point(get(l, "end")).ok_or_else(|| bad("line"))?,
            );
            let line = Line::through(a, b).map_err(|_| bad("line"))?;
            PatchSide::new(
                Curve::Line(line),
                Extent1d::new(0.0, 1.0).ok_or_else(|| bad("line"))?,
            )
        } else if let Some(a) = field(piece, "arc") {
            let (centre, axis, radius, reference, s, e) = (
                point(get(a, "center")).ok_or_else(|| bad("arc"))?,
                vector(get(a, "axis")).ok_or_else(|| bad("arc"))?,
                num(get(a, "radius")).ok_or_else(|| bad("arc"))?,
                vector(get(a, "reference")).ok_or_else(|| bad("arc"))?,
                num(get(a, "start")).ok_or_else(|| bad("arc"))?,
                num(get(a, "end")).ok_or_else(|| bad("arc"))?,
            );
            let frame = Frame::new(centre, axis, reference).ok_or_else(|| bad("arc"))?;
            let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)
                .map_err(|_| bad("arc"))?;
            let (s, e) = whole(s, e);
            let interval = Extent1d::new(s, e).ok_or_else(|| bad("arc"))?;
            PatchSide::new(Curve::Circle(circle), interval)
        } else if let Some(n) = field(piece, "nurbs") {
            let curve = nurbs(n).ok_or_else(|| bad("nurbs"))?;
            let d = curve.domain();
            PatchSide::new(Curve::Nurbs(Arc::new(curve)), d)
        } else {
            return Err(Land::Unsupported("profile piece".into()));
        };
        out.push(side);
    }
    Ok(out)
}

/// How near a traced angle must be to a whole turn (or a start to a whole number of turns), in
/// turns, to be read as it: SolidCraft traces whole circles with angle noise of about 1e-16.
const WHOLE: f64 = 1e-12;

/// The angles `(s, e)` of a traced arc, a whole turn read as exactly one (`e = s + 2 pi`) and its
/// start on a whole number of turns read as exactly that. A start a hair off the circle's
/// reference would leave its exact form a sliver span there, which a section's next does not
/// have.
fn whole(s: f64, e: f64) -> (f64, f64) {
    let near = |x: f64, to: f64| (x - to).abs() <= WHOLE * TAU;
    if !near((e - s).abs(), TAU) {
        return (s, e);
    }
    let turns = (s / TAU).round() * TAU;
    let s = if near(s, turns) { turns } else { s };
    (s, s + TAU.copysign(e - s))
}

/// A traced NURBS: its degree, its knots and its points `[x, y, z, w]` (the point and its
/// weight, as the pin's `Curve::Nurbs` holds them).
fn nurbs(n: &Json) -> Option<NurbsCurve<3>> {
    let degree = usize::try_from(get(n, "degree").as_u64()?).ok()?;
    let knots = KnotVector::new(degree, nums(get(n, "knots"))?).ok()?;
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for p in get(n, "points").as_array()? {
        let [x, y, z, w] = <[f64; 4]>::try_from(nums(p)?).ok()?;
        points.push([x, y, z]);
        weights.push(w);
    }
    let weights = (!weights.iter().all(|&w| w == 1.0)).then_some(weights);
    NurbsCurve::new(knots, points, weights).ok()
}

/// `sides` cut into its closed loops: a loop ends at the piece that comes back, within `zone`,
/// to where the loop started, and the pieces after it start the next. The loop reaching
/// farthest across (the outer loop of a section with holes) is put first, the others after
/// it in their order. A last loop that does not come back is kept as it is.
#[must_use]
pub fn loops(sides: Vec<PatchSide>, zone: f64) -> Vec<Vec<PatchSide>> {
    let at = |s: &PatchSide, t: f64| s.curve.point(t);
    let mut out: Vec<Vec<PatchSide>> = Vec::new();
    let mut open: Vec<PatchSide> = Vec::new();
    for s in sides {
        let end = at(&s, s.interval.max());
        let start = open
            .first()
            .map_or_else(|| at(&s, s.interval.min()), |f| at(f, f.interval.min()));
        open.push(s);
        if end.distance(start) <= zone {
            out.push(core::mem::take(&mut open));
        }
    }
    if !open.is_empty() {
        out.push(open);
    }
    let reach = |l: &Vec<PatchSide>| {
        let pts: Vec<_> = l
            .iter()
            .flat_map(|s| [at(s, s.interval.min()), at(s, s.interval.mid())])
            .collect();
        pts.iter()
            .flat_map(|p| pts.iter().map(move |q| p.distance(*q)))
            .fold(0.0, f64::max)
    };
    if let Some(k) = (0..out.len()).max_by(|&a, &b| {
        let (Some(a), Some(b)) = (out.get(a), out.get(b)) else {
            return core::cmp::Ordering::Equal;
        };
        reach(a).total_cmp(&reach(b))
    }) {
        let outer = out.remove(k);
        out.insert(0, outer);
    }
    out
}
