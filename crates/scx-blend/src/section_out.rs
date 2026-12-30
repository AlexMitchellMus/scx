// Written for solidcorex. Apache-2.0.
//! A smooth round whose section passes out through one of its two faces (issue #3382).
//!
//! Beside a face that bends across the round, a section of order 2 or more is drawn from how the feet
//! travel as well as from where they are, and is not held between the faces by its form. One that
//! passes a face leaves material outside the part at an outer edge, or takes some inside it at an
//! inner one. The body closes and checks clean, and its volume may even be about right.
//!
//! So the sections themselves are looked at, at both ends and the middle of each traced span: a point
//! of one that lies past a face by more than the resolution, on the side away from the ball, is a
//! witness, and the size is refused with it ([`SizeError::SectionLeavesFace`]). No size is refused
//! without such a point. One that leaves a face between two sections looked at only, or by no more than
//! the resolution, is not found. Between faces whose sections square to the edge are straight no
//! section can pass, and none is looked at.

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::SurfaceError;
use scx_surface::blend::{
    Blend, Fullness, Section, SectionMemo, Side, Station, StationCache, Support,
};

use crate::{Run, SizeError, TraceError};

/// The points read on a section, evenly over its parameter.
const POINTS: u32 = 32;

/// Whether `section` is one of those that may pass a face: a lead-in is refused beside every face that
/// bends (`crate::touching`).
const fn may_pass(section: Section) -> bool {
    matches!(
        section,
        Section::Smooth { fullness, .. } if !matches!(fullness, Fullness::LeadIn(_))
    )
}

/// The refusal of `run` where a section of it passes one of its faces by more than the resolution;
/// `None` where none is found to.
///
/// perf: for a smooth round beside a face that bends only, three stations a span and [`POINTS`] nearest
/// points a station and face.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn refused(
    body: &Brep,
    run: &Run,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TraceError>, TraceError> {
    if !may_pass(run.blend().section()) || !crate::touching::bends(body, run, budget, stop)? {
        return Ok(None);
    }
    let zone = body.resolution().zone().mm();
    let mut memo = SectionMemo::new();
    let mut look = |station: Option<Station>, budget: &mut Budget| match station {
        Some(s) => passed(run.blend(), &s, (zone, &mut memo), budget, stop),
        None => Ok(None),
    };
    let mut found = None;
    if run.spans().is_empty() {
        // one section carried along the edge, or turned about its axis
        let [[a, b], [c, d]] = run.rails();
        let t = 0.5 * (a.max(c) + b.min(d));
        let station = run.blend().station_in(t, &mut StationCache::new()).ok();
        found = look(station, budget)?;
    }
    for (i, span) in run.spans().iter().enumerate() {
        if found.is_some() {
            break;
        }
        let [lo, hi] = span.t();
        let first = (i == 0).then_some(lo);
        for t in first.into_iter().chain([0.5 * (lo + hi), hi]) {
            stop.check().map_err(|_| TraceError::Stopped)?;
            found = look(run.blend().station_on(t, span), budget)?;
            if found.is_some() {
                break;
            }
        }
    }
    Ok(found.and_then(|(j, by)| {
        let (edge, &face) = (run.lead(), run.faces().get(j)?);
        let cause = SizeError::SectionLeavesFace { edge, face, by };
        Some(TraceError::Size { edge, cause })
    }))
}

/// The support the section at `station` passes farthest and by how much, millimetres, where that is
/// more than `zone`.
fn passed(
    blend: &Blend,
    station: &Station,
    (zone, memo): (f64, &mut SectionMemo),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(usize, f64)>, TraceError> {
    let Ok(section) = blend.section_at(station, memo) else {
        return Ok(None);
    };
    let mut most: Option<(usize, f64)> = None;
    for k in 1..POINTS {
        budget.charge(1).map_err(TraceError::Exhausted)?;
        let u = f64::from(k) / f64::from(POINTS);
        let Ok([x, y, z]) = section.curve().point(u, Approach::Above) else {
            continue;
        };
        for (j, s) in blend.supports().iter().enumerate() {
            let Some(by) = past(s, Point3::new(x, y, z), zone, budget, stop)? else {
                continue;
            };
            if most.is_none_or(|(_, m)| by > m) {
                most = Some((j, by));
            }
        }
    }
    Ok(most)
}

/// How far `p` lies past the surface of `s`, on the side away from the ball, where that is more than
/// `zone` and square to the surface: past its border it lies past nothing.
fn past(
    s: &Support,
    p: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, TraceError> {
    let foot = match s.surface().invert(p, None, None, budget, stop) {
        Ok(found) => found.into_foot(),
        Err(SurfaceError::Exhausted(e)) => return Err(TraceError::Exhausted(e)),
        Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
        Err(_) => return Ok(None),
    };
    if foot.distance <= zone {
        return Ok(None);
    }
    let Some(n) = s.surface().normal(foot.at, [Approach::Above; 2]) else {
        return Ok(None);
    };
    let side: Side = s.side();
    let by = -side.sign() * (p - foot.point).dot(Vec3::from(n));
    Ok((by > zone && foot.distance - by <= 0.5 * zone).then_some(by))
}
