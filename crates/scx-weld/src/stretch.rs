// Written for solidcorex. Apache-2.0.
// Ports the pin's `stretches_on` (`solidcore-blend/src/blend/weld_bead.rs`, #27265).
//! The stretches of an edge that lie on another part's face: where a web longer than the
//! plate it stands on meets the plate ([`crate::joints_found_between`]).
//!
//! A line edge lying in a planar face's plane is read in closed form: the face's trims
//! (lines, circles, ellipses) meet the line at closed-form roots ([`crate::room`]), and each
//! piece between two of them lies on the face or off it as a whole, read once at its middle.
//! Every other edge is read as the pin reads it: at 65 evenly spaced stations, each
//! stretch's end placed between its run's last station and the next one off the face by 48
//! halvings and pulled back towards the run by the margin. A gap between two stations is
//! not seen there, so that route is recorded sampled, owed [`Owed::JointStretchSampled`].

use scx_bodyq::face_contains;
use scx_brep::Brep;
use scx_brep::FaceId;
use scx_brep::op::Cx;
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::error::BeadError;
use crate::onward::of_bodyq;
use crate::room::{Strip, crossings};

/// Stations an edge is read at on the sampled route (the pin's `STRETCH_STATIONS`, 64
/// steps).
const STRETCH_STATIONS: u32 = 64;

/// Halvings that place a sampled stretch's end between a station on the face and one off
/// it (the pin's `STRETCH_HALVINGS`): the end to `2^-48` of a station's step.
const STRETCH_HALVINGS: u32 = 48;

/// A stretch of an edge on another face: its parameter interval, and whether its start and
/// its end are where that face ends (not the edge's own ends).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Stretch {
    pub interval: Extent1d,
    pub ends: [bool; 2],
}

/// The stretches [`stretches_on`] found, in order along the edge, the margin a stretch's
/// end may lie inside the face by, and the proof owed where they were sampled.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Stretches {
    pub runs: Vec<Stretch>,
    pub margin: f64,
    pub owed: Option<Owed>,
}

/// The stretches of `curve` over `interval` (an edge's) that lie on face `face` of `body`
/// (the module docs; the pin's `stretches_on`), each as a parameter interval with whether
/// its ends are where the face ends. A stretch no longer than four margins (an edge that
/// only touches the face, or crosses it) is none. The margin is twice the resolution's
/// zone (the pin's twice the zone tolerance).
///
/// # Errors
///
/// [`BeadError::Exhausted`] and [`BeadError::Stopped`]; a defect where a point of the edge
/// cannot be classified on the face.
pub(crate) fn stretches_on(
    body: &Brep,
    face: FaceId,
    curve: &Curve,
    interval: Extent1d,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Stretches, BeadError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let margin = 2.0 * zone;
    // an edge whose enclosure lies apart from the face's box has no point on it: none,
    // certified, without a station read
    let e = curve.enclose_over(interval.min(), interval.max());
    let apart = body
        .face(face)
        .and_then(scx_brep::Face::bounding_box)
        .zip(Extent3d::from_corners(
            Point3::new(e.x.lo, e.y.lo, e.z.lo),
            Point3::new(e.x.hi, e.y.hi, e.z.hi),
        ))
        .is_some_and(|(f, c)| c.are_disjoint(&f, zone));
    if apart {
        return Ok(Stretches {
            runs: Vec::new(),
            margin,
            owed: None,
        });
    }
    if let Some(runs) = closed_form(body, face, curve, interval, margin, budget, cx)? {
        return Ok(Stretches {
            runs,
            margin,
            owed: None,
        });
    }
    let runs = sampled(body, face, curve, interval, margin, budget, cx)?;
    Ok(Stretches {
        runs,
        margin,
        owed: Some(Owed::JointStretchSampled),
    })
}

/// The closed-form route (the module docs): `None` for an edge that is not a line lying in
/// the plane of a planar face, or a face with a trim that is not a line, a circle or an
/// ellipse.
fn closed_form(
    body: &Brep,
    face: FaceId,
    curve: &Curve,
    interval: Extent1d,
    margin: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec<Stretch>>, BeadError> {
    let res = body.resolution();
    let zone = res.zone().mm();
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let Surface::Plane(plane) = f.surface() else {
        return Ok(None);
    };
    let Some((start, _)) = curve.line_within(interval, res.approx().mm()) else {
        return Ok(None);
    };
    let end = curve.point(interval.max());
    let normal = plane.frame().z().as_vec();
    let origin = plane.frame().origin();
    let len = (end - start).length();
    if len <= 4.0 * margin {
        return Ok(Some(Vec::new()));
    }
    // the line's height over the plane is affine along it, `d0` at its start and `d1` at
    // its end: it lies within the zone of the plane over `|d0 + (d1 - d0) s / len| <= zone`
    let [d0, d1] = [start, end].map(|p| (p - origin).dot(normal));
    if d0.abs() > zone || d1.abs() > zone {
        let rise = (d1 - d0) / len;
        let near = if rise == 0.0 {
            0.0
        } else {
            let [a, b] = [(-zone - d0) / rise, (zone - d0) / rise];
            (a.max(b).min(len) - a.min(b).max(0.0)).max(0.0)
        };
        // a line crossing the plane, or lying off it, has no stretch on the face longer than
        // four margins; a line nearly in the plane but not within its zone end to end is read
        // at stations, as the pin reads every edge
        return Ok((near <= 4.0 * margin).then(Vec::new));
    }
    let along = (end - start) * (1.0 / len);
    let strip = Strip {
        start,
        along,
        into: normal.cross(along),
        len,
        zone,
        slack: 0.0,
        approx: res.approx().mm(),
    };
    let Some(mut cuts) = crossings(f, &strip, budget)? else {
        return Ok(None);
    };
    cuts.retain(|&s| s > zone && s < len - zone);
    cuts.push(0.0);
    cuts.push(len);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|b, a| *b - *a <= zone);
    // the line's parameter at `s` along it: a line's (and a line-proved NURBS's) parameter
    // is affine in the distance from its start
    let param = |s: f64| interval.min() + (interval.max() - interval.min()) * (s / len);
    let mut runs: Vec<[f64; 2]> = Vec::new();
    for pair in cuts.windows(2) {
        let &[a, b] = pair else { continue };
        cx.stop.check()?;
        let mid = curve.point(param(0.5 * (a + b)));
        if !face_contains(body, face, mid, budget, cx.stop).map_err(of_bodyq)? {
            continue;
        }
        match runs.last_mut() {
            Some(last) if last[1] == a => last[1] = b,
            _ => runs.push([a, b]),
        }
    }
    Ok(Some(
        runs.into_iter()
            .filter(|[a, b]| b - a > 4.0 * margin)
            .filter_map(|[a, b]| {
                Extent1d::new(param(a), param(b)).map(|interval| Stretch {
                    interval,
                    ends: [a > 0.0, b < len],
                })
            })
            .collect(),
    ))
}

/// The pin's sampled route (the module docs): the runs of [`STRETCH_STATIONS`]` + 1`
/// stations on the face, each end placed by [`STRETCH_HALVINGS`] halvings, then pulled
/// back towards its run by `margin`.
// perf: 65 classifications and up to 96 more per stretch, as the pin reads them.
fn sampled(
    body: &Brep,
    face: FaceId,
    curve: &Curve,
    interval: Extent1d,
    margin: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Stretch>, BeadError> {
    let on = |t: f64, budget: &mut Budget| -> Result<bool, BeadError> {
        face_contains(body, face, curve.point(t), budget, cx.stop).map_err(of_bodyq)
    };
    let mut stations = Vec::new();
    for i in 0..=STRETCH_STATIONS {
        cx.stop.check()?;
        let t = interval.min()
            + (interval.max() - interval.min()) * (f64::from(i) / f64::from(STRETCH_STATIONS));
        stations.push((t, on(t, budget)?));
    }
    // the end between `off` (a parameter off the face) and `inside` (one on it), on the face
    let end = |mut off: f64, mut inside: f64, budget: &mut Budget| -> Result<f64, BeadError> {
        for _ in 0..STRETCH_HALVINGS {
            let mid = 0.5 * (off + inside);
            if on(mid, budget)? {
                inside = mid;
            } else {
                off = mid;
            }
        }
        Ok(inside)
    };
    let inward = |at: f64, toward: f64| -> f64 {
        let gap = curve.point(at).distance(curve.point(toward));
        if gap > 2.0 * margin {
            at + (toward - at) * (margin / gap)
        } else {
            at
        }
    };
    let mut runs = Vec::new();
    // the runs of stations on the face: (the station before, the first, the last)
    let mut run: Option<(Option<f64>, f64, f64)> = None;
    let mut before = None;
    for &(t, inside) in stations.iter().chain([&(f64::NAN, false)]) {
        match (inside, run) {
            (true, None) => run = Some((before, t, t)),
            (true, Some((b, first, _))) => run = Some((b, first, t)),
            (false, Some((b, first, last))) => {
                run = None;
                let lo = match b {
                    Some(off) => inward(end(off, first, budget)?, last),
                    None => interval.min(),
                };
                let hi = if t.is_nan() {
                    interval.max()
                } else {
                    inward(end(t, last, budget)?, first)
                };
                let long = curve.point(lo).distance(curve.point(hi)) > 4.0 * margin;
                if let (true, Some(interval)) = (hi > lo && long, Extent1d::new(lo, hi)) {
                    runs.push(Stretch {
                        interval,
                        ends: [b.is_some(), !t.is_nan()],
                    });
                }
            }
            (false, None) => {}
        }
        before = Some(t);
    }
    Ok(runs)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_curve::{Circle, Line};
    use scx_make::{Span, extrude};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_planar::{Region, Segment};

    use super::*;

    /// A plate 100 square and 10 thick from the origin, and its bottom face (z = 0).
    fn plate(doc: Document) -> (Brep, FaceId) {
        let p = Point2::new;
        let r = [p(0.0, 0.0), p(100.0, 0.0), p(100.0, 100.0), p(0.0, 100.0)];
        let outer = (0..4)
            .map(|i| Segment::Line {
                start: r[i],
                end: r[(i + 1) % 4],
            })
            .collect();
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let made = extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::ZERO, Length::from_mm(10.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let face = made.faces.start;
        (made.body, face)
    }

    /// The closed-form route: a line in the plate's plane from y = -20 to y = 120 lies on the
    /// bottom face over y in `[0, 100]`, its parameter `[20/140, 120/140]` exact to rounding,
    /// both ends where the face ends; owed nothing.
    #[test]
    fn a_line_in_a_planar_face_is_clipped_in_closed_form() {
        let doc = Document::default();
        let (body, face) = plate(doc);
        let line =
            Line::through(Point3::new(50.0, -20.0, 0.0), Point3::new(50.0, 120.0, 0.0)).unwrap();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let got = stretches_on(
            &body,
            face,
            &Curve::Line(line),
            Extent1d::new(0.0, 1.0).unwrap(),
            &mut Budget::unlimited(),
            &cx,
        )
        .unwrap();
        assert_eq!(got.owed, None);
        let [s] = &got.runs[..] else {
            panic!("{got:?}")
        };
        assert!((s.interval.min() - 20.0 / 140.0).abs() <= 1e-15, "{s:?}");
        assert!((s.interval.max() - 120.0 / 140.0).abs() <= 1e-15, "{s:?}");
        assert_eq!(s.ends, [true, true]);
    }

    /// The sampled route (the pin's, owed [`Owed::JointStretchSampled`]): a half circle of
    /// radius 30 about (50, -10, 0) in the plate's plane lies on the bottom face where
    /// `sin t >= 1/3`. The stretch found starts after `asin(1/3)` and ends before
    /// `π - asin(1/3)`, each within the margin's pull-back (twice the zone, a parameter step
    /// of under `1e-6` on this circle).
    #[test]
    fn an_arc_on_a_planar_face_is_read_at_stations() {
        let doc = Document::default();
        let (body, face) = plate(doc);
        let frame = Frame::new(Point3::new(50.0, -10.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let circle = Circle::new(frame, Length::from_mm(30.0), Sense::Forward).unwrap();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let got = stretches_on(
            &body,
            face,
            &Curve::Circle(circle),
            Extent1d::new(0.0, core::f64::consts::PI).unwrap(),
            &mut Budget::unlimited(),
            &cx,
        )
        .unwrap();
        assert_eq!(got.owed, Some(Owed::JointStretchSampled));
        let [s] = &got.runs[..] else {
            panic!("{got:?}")
        };
        let t0 = scx_num::fmath::asin(1.0 / 3.0);
        let t1 = core::f64::consts::PI - t0;
        assert!(
            s.interval.min() >= t0 && s.interval.min() - t0 <= 1e-6,
            "{s:?}"
        );
        assert!(
            s.interval.max() <= t1 && t1 - s.interval.max() <= 1e-6,
            "{s:?}"
        );
        assert_eq!(s.ends, [true, true]);
    }
}
