// Written for solidcorex. Apache-2.0.
//! The rolling ball's regularity along its edge, judged before the trace (row `PF1292`; the
//! pin's `ball_is_regular_scan`, `ball_regular.rs`, which `refuse_irregular_balls` asks of
//! every blend).
//!
//! The ball is judged at the middles of [`STEPS`] equal steps of the edge's parameter, each
//! station by the pin's `judge_ball_at`:
//!
//! 1. each face encloses the centre's offset off it, `1 - d k > -FOCAL` with `k` the face's
//!    largest curvature toward the centre ([`curvature_toward`]); else the station is
//!    [`Check::NotEnclosed`];
//! 2. for a ball (one constant radius), where both faces enclose it by more than the focal
//!    margin and its feet are apart, every point of its section is progressive
//!    ([`Blend::progress`]: over the feet, and over the arc for a circular section); else
//!    [`Check::Regressive`]: the balls' envelope folds back on itself.
//!
//! Where a station fails, the size that works is named: for unequal offsets (no ball) the
//! face's least radius of curvature there; for a ball its largest regular radius at that
//! station, halved from its own and then bisected [`BISECTIONS`] times (taking the face's
//! radius of curvature at the last regular radius where the face did not enclose it), least
//! over the failing stations, then minimized along the edge about the worst one: bracketed by
//! doubling steps either way while the limit stays under the ball's radius, then by golden
//! section ([`refine`]).
//!
//! A station whose section is not found is not judged (the pin's `Unjudged`), and proves
//! nothing. A varying law's balls are judged by [`Blend::balls_fold`] instead. Where the
//! trace's own first station is not found the scan adds nothing: the march refuses that
//! station as before (a ball wider than a face by its definition, else the station itself).
//!
//! Judged: one ball (a constant radius, a circular section) and unequal offsets (the pin's
//! constant-radius solver of two radii, judged by check 1 alone). A chamfer's setbacks or
//! chord width are the pin's constant-distance solver, whose offsets are its own and not
//! scx's: they are not judged here.
//!
//! Where every station is regular, each margin's least between the stations about its least
//! one is found by golden section and judged the same way. Where the section moves rigidly
//! along the edge ([`moves_rigidly`]) every section is the same, and the trace's first
//! station alone is judged (`// perf:` below).
//!
//! Sampled: both refusals are read in `f64` at stations, as the pin reads them
//! ([`TraceError::basis`]: `TooTight` owes [`Owed::BallNotEnclosed`], `BallFolds` owes
//! [`Owed::BallsFold`]). A ball found regular is not claimed regular here: the trace proves
//! its own run.
//!
//! Decided from the geometry before the trace; nothing here is retried. Two planes meet in a
//! straight edge, along which the ball's section moves rigidly and every station is the same
//! regular one: such a blend is not scanned (`// perf:` below).
//!
//! Not yet the pin's: the dip pass for a wedge that narrows between stations (`dip_pass`), and
//! the cap of a ball's limit by a face as wide as the ball along part of the edge
//! (`refuse_irregular_balls`, #2652): scx names the face's own least radius of curvature,
//! where the pin takes the fit margin off it.

use scx_brep::EdgeShape;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
#[cfg(doc)]
use scx_num::cert::Owed;
use scx_num::math::EFF_ZERO;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Blend, Section, Size, Station};
use scx_surface::{Surface, SurfaceError};

use super::{FOCAL, Tracer, curvature_toward, round_of};
use crate::TraceError;

/// The pin's `STEPS`: the stations of the scan along the edge.
const STEPS: usize = 32;

/// The pin's `lBisections`: the bisections of a station's largest regular radius, and half
/// the golden-section steps of its least along the edge.
const BISECTIONS: usize = 40;

/// The pin's `1.0e-6 * radius`: the trial radius is halved down to this share of the ball's.
const HALVING_FLOOR: f64 = 1e-6;

/// The first check of a station that fails (the pin's `BallCheck`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Check {
    /// No section found, a face with no normal, or a jet not had: not judged.
    Unjudged,
    /// Every check passes.
    Regular,
    /// A face curves tighter than the centre's offset off it (`1 - d k < -FOCAL`).
    NotEnclosed,
    /// A point of the ball's section is not progressive: the envelope folds.
    Regressive,
}

/// A station as judged (the pin's `BallStation`).
#[derive(Debug, Clone, Copy)]
struct Judged {
    check: Check,
    /// The offset judged: the ball's radius, or the offset of the face that encloses least.
    radius: f64,
    /// The face (0 or 1) that encloses least.
    face: usize,
    /// The least over the faces of `1 / k` (infinite where neither curves toward the centre).
    fits: f64,
    /// The least over the faces of `1 - d k` (infinite: not judged).
    enclosed: f64,
    /// The least progress over the section, over `|c'|^2` (infinite: not judged).
    progress: f64,
}

impl Judged {
    /// The pin's `regular` for a station judged at the blend's own size: unjudged counts.
    fn regular(&self) -> bool {
        matches!(self.check, Check::Regular | Check::Unjudged)
    }

    /// Its margin `m` (0: enclosed, 1: progress), as low as it gets where it fails.
    fn margin(&self, m: usize) -> f64 {
        if !self.regular() {
            return f64::NEG_INFINITY;
        }
        if m == 0 { self.enclosed } else { self.progress }
    }
}

/// What the scan names where a station fails.
pub(super) enum Irregular {
    /// A face curves tighter than the offset `offset` off it; an offset below `fits` fits.
    NotEnclosed { face: usize, offset: f64, fits: f64 },
    /// The ball of radius `radius` folds over itself; a radius below `fits` fits (`None`:
    /// no smaller ball is regular there either).
    Folds { radius: f64, fits: Option<f64> },
}

/// The station `s` of `blend` judged (the pin's `judge_ball_at`); `rolls` for one constant
/// ball, `tol` the feet's least distance apart for the progress to be judged.
fn judge(blend: &Blend, s: &Station, rolls: bool, tol: f64) -> Judged {
    let mut j = Judged {
        check: Check::Unjudged,
        radius: s.radius(),
        face: 0,
        fits: f64::INFINITY,
        enclosed: f64::INFINITY,
        progress: f64::INFINITY,
    };
    for (k, ((support, uv), (foot, offset))) in blend
        .supports()
        .iter()
        .zip(s.uv())
        .zip(s.feet().into_iter().zip(s.offsets()))
        .enumerate()
    {
        let kk = curvature_toward(support.surface(), uv, s.centre() - foot);
        let margin = 1.0 - offset * kk;
        if margin < j.enclosed {
            j.enclosed = margin;
            j.face = k;
            if !rolls {
                j.radius = offset;
            }
        }
        // a face that is a round by its definition names its radius from it (as
        // `wider_than_a_face` does), not one over its curvature read from its jets
        let fits = match round_of(support.surface(), foot, tol) {
            Some((_, radius)) if kk > 0.0 && (1.0 / kk - radius).abs() <= tol => radius,
            _ => 1.0 / kk,
        };
        if kk > 0.0 && fits < j.fits {
            j.fits = fits;
        }
    }
    if !j.enclosed.is_finite() {
        return j;
    }
    if j.enclosed < -FOCAL {
        j.check = Check::NotEnclosed;
        return j;
    }
    j.check = Check::Regular;
    let [f0, f1] = s.feet();
    // a focal station, or feet that meet, judge nothing further
    if !rolls || j.enclosed <= FOCAL || !((f1 - f0).length() > tol) {
        return j;
    }
    if let Some(p) = blend.progress(s, blend.section() == Section::Circle) {
        j.progress = p;
        if !(p > 0.0) {
            j.check = Check::Regressive;
        }
    }
    j
}

/// The station of `blend` at `t` (the pin's `ball_section_at`): Newton started at the edge's
/// point there dropped on each support, or at `near` on a support where it drops to no foot.
/// `None` where no section is found (not judged).
///
/// # Errors
///
/// The budget's and the stop's.
fn section_at(
    blend: &Blend,
    t: f64,
    near: [Point2; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Station>, TraceError> {
    let p = blend.spine().point(t);
    let mut seed = near;
    for (s, slot) in blend.supports().iter().zip(&mut seed) {
        budget.charge(1)?;
        match s.surface().invert(p, Some(*slot), None, budget, stop) {
            Ok(f) => *slot = f.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(TraceError::Stopped),
            // no foot: the guess's contact stands
            Err(_) => {}
        }
    }
    budget.charge(1)?;
    Ok(blend.station_from(t, seed).ok())
}

/// Whether the ball's section is one section moved along its edge (the pin's
/// `section_moves_rigidly`, #21435): a constant ball not continued past its faces, on two
/// analytic faces that the edge's motion carries onto themselves. A straight edge moves along
/// its line: planes along it and cylinders whose axes run along it. A circular edge turns
/// about its axis: planes square to it, and cylinders, cones, spheres and tori about it. Each
/// margin is then the same at every section, so none between the stations is lower.
fn moves_rigidly(tracer: &Tracer<'_>) -> bool {
    let blend = &tracer.blend;
    if !matches!(blend.size(), Size::Constant(_)) || tracer.past != [false; 2] {
        return false;
    }
    // a line moves along `dir`; a circle turns about the axis through `centre` along `dir`
    let (centre, dir, turns) = match blend.spine() {
        Curve::Line(l) => match l.direction().normalized() {
            Some(d) => (l.origin(), d.as_vec(), false),
            None => return false,
        },
        Curve::Circle(c) => (c.frame().origin(), c.frame().z().as_vec(), true),
        _ => return false,
    };
    // the axes' positions to the resolution their directions are judged to (the pin's
    // `EFF_ZERO`)
    let tol = EFF_ZERO * (1.0 + centre.to_vec().length());
    let off_axis = |p: Point3| {
        let w = p - centre;
        (w - dir * w.dot(dir)).length()
    };
    let along = |axis: Vec3| axis.cross(dir).length() <= EFF_ZERO;
    blend.supports().iter().all(|s| match (s.surface(), turns) {
        (Surface::Plane(p), false) => p.frame().z().as_vec().dot(dir).abs() <= EFF_ZERO,
        (Surface::Plane(p), true) => along(p.frame().z().as_vec()),
        (Surface::Cylinder(c), false) => along(c.frame().z().as_vec()),
        (Surface::Cylinder(c), true) => {
            along(c.frame().z().as_vec()) && off_axis(c.frame().origin()) <= tol
        }
        (Surface::Cone(c), true) => {
            along(c.frame().z().as_vec()) && off_axis(c.frame().origin()) <= tol
        }
        (Surface::Sphere(sp), true) => off_axis(sp.frame().origin()) <= tol,
        (Surface::Torus(t), true) => {
            along(t.frame().z().as_vec()) && off_axis(t.frame().origin()) <= tol
        }
        _ => false,
    })
}

/// The ball (`rolls`) or offsets of `tracer`'s blend judged along its edge (module docs):
/// `None` where every station is regular or unjudged, else what the worst station names.
/// `seeds` start the station nearest the edge's middle `tm`; each next one starts from the
/// last found.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn irregular(
    tracer: &Tracer<'_>,
    tm: f64,
    seeds: [Point2; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Irregular>, TraceError> {
    let blend = &tracer.blend;
    // one ball rolls where its radius is constant and its section is its circle (the pin's
    // `rolls_a_ball`); unequal offsets (the pin's constant-radius solver of two radii) roll
    // none and are judged by their offsets alone. A chamfer's setbacks or chord width are
    // the pin's constant-distance solver, whose offsets are not scx's: not judged here
    let rolls = match blend.size() {
        Size::Constant(_) if blend.section() == Section::Circle => true,
        Size::Offsets(_) => false,
        _ => return Ok(None),
    };
    // perf: two planes meet in a straight edge; the section moves rigidly along it and every
    // station is the same regular one (the pin scans it all the same: 32 station solves and
    // their progress series per blend, row PF1292)
    if blend
        .supports()
        .iter()
        .all(|s| matches!(s.surface(), Surface::Plane(_)))
    {
        return Ok(None);
    }
    // the trace's own first station: where none is found the march refuses it as before
    // (a ball wider than a face by its definition, else the station), and the scan has
    // nothing to add
    budget.charge(1)?;
    let Ok(first) = blend.station_from(tm, seeds) else {
        return Ok(None);
    };
    // perf: a section moved rigidly along the edge is the same at every station, so the
    // first station judges them all (the pin scans its 32 stations all the same)
    if moves_rigidly(tracer) {
        let at = judge(blend, &first, rolls, tracer.tol);
        let works = if at.regular() {
            return Ok(None);
        } else if rolls {
            limit_at(tracer, tm, &at, first.uv(), budget, stop)?
        } else if at.check == Check::NotEnclosed {
            at.fits
        } else {
            return Ok(None);
        };
        return Ok(Some(named(&at, works)));
    }
    let [ta, tb] = tracer.edge_t;
    let ts: Vec<f64> = (0..STEPS)
        .map(|j| ta + (tb - ta) * (j as f64 + 0.5) / STEPS as f64)
        .collect();
    // marched out from the station nearest the middle, each from the last one found
    let mid = ts
        .iter()
        .enumerate()
        .min_by(|a, b| (a.1 - tm).abs().total_cmp(&(b.1 - tm).abs()))
        .map_or(0, |(j, _)| j);
    let mut judged: Vec<Option<(Judged, [Point2; 2])>> = vec![None; STEPS];
    let mut from_mid = seeds;
    for (n, range) in [
        (mid..STEPS).collect::<Vec<_>>(),
        (0..mid).rev().collect::<Vec<_>>(),
    ]
    .into_iter()
    .enumerate()
    {
        let mut seed = if n == 0 { seeds } else { from_mid };
        for j in range {
            stop.check()?;
            let Some(&t) = ts.get(j) else { break };
            let Some(s) = section_at(blend, t, seed, budget, stop)? else {
                continue;
            };
            seed = s.uv();
            if j == mid {
                from_mid = seed;
            }
            if let Some(slot) = judged.get_mut(j) {
                *slot = Some((judge(blend, &s, rolls, tracer.tol), seed));
            }
        }
    }
    // the worst failing station: the least size that works
    let mut worst: Option<(Judged, f64, f64, [Point2; 2])> = None;
    let fail_at = |at: &Judged,
                   t: f64,
                   seed: [Point2; 2],
                   worst: &mut Option<(Judged, f64, f64, [Point2; 2])>,
                   budget: &mut Budget|
     -> Result<(), TraceError> {
        let works = if rolls {
            limit_at(tracer, t, at, seed, budget, stop)?
        } else if at.check == Check::NotEnclosed {
            at.fits
        } else {
            return Ok(());
        };
        if worst.is_none_or(|(_, w, _, _)| works < w) {
            *worst = Some((*at, works, t, seed));
        }
        Ok(())
    };
    for (&t, got) in ts.iter().zip(&judged) {
        let Some((at, seed)) = got else { continue };
        if !at.regular() {
            fail_at(at, t, *seed, &mut worst, budget)?;
        }
    }
    // the trace's own first station, at `tm` from the reading's feet, is judged too: a face
    // tighter than the offset there was refused before the scan (the march's focal test),
    // and still is, wherever the scan's stations found their sections
    let at = judge(blend, &first, rolls, tracer.tol);
    if at.check == Check::NotEnclosed {
        fail_at(&at, tm, first.uv(), &mut worst, budget)?;
    }
    // every station regular: each margin's least between the stations about its least one,
    // unless every section is the same one moved along the edge (pin lines 1360-1470)
    if worst.is_none() {
        let (lo_t, hi_t) = (ta.min(tb), ta.max(tb));
        for m in 0..2 {
            let least = judged
                .iter()
                .enumerate()
                .filter_map(|(j, got)| got.map(|(at, seed)| (j, at.margin(m), seed)))
                .min_by(|a, b| a.1.total_cmp(&b.1));
            let Some((j, value, seed)) = least else {
                continue;
            };
            if !value.is_finite() {
                continue;
            }
            let t_at = |j: usize, end: f64| ts.get(j).copied().unwrap_or(end);
            let (mut da, mut db) = (
                j.checked_sub(1).map_or(lo_t, |i| t_at(i, lo_t)),
                t_at(j + 1, hi_t),
            );
            let margin = |t: f64, budget: &mut Budget| -> Result<Option<Judged>, TraceError> {
                Ok(section_at(blend, t, seed, budget, stop)?
                    .map(|s| judge(blend, &s, rolls, tracer.tol)))
            };
            let value_of = |j: Option<Judged>| j.map_or(f64::INFINITY, |j| j.margin(m));
            let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
            let mut x1 = db - golden * (db - da);
            let mut x2 = da + golden * (db - da);
            let mut s1 = margin(x1, budget)?;
            let mut s2 = margin(x2, budget)?;
            let (mut f1, mut f2) = (value_of(s1), value_of(s2));
            let mut i = 0;
            while i < BISECTIONS && f1 > f64::NEG_INFINITY && f2 > f64::NEG_INFINITY {
                stop.check()?;
                if f1 < f2 {
                    db = x2;
                    x2 = x1;
                    f2 = f1;
                    s2 = s1;
                    x1 = db - golden * (db - da);
                    s1 = margin(x1, budget)?;
                    f1 = value_of(s1);
                } else {
                    da = x1;
                    x1 = x2;
                    f1 = f2;
                    s1 = s2;
                    x2 = da + golden * (db - da);
                    s2 = margin(x2, budget)?;
                    f2 = value_of(s2);
                }
                i += 1;
            }
            let (fail_t, fail) = if f1 <= f2 { (x1, s1) } else { (x2, s2) };
            if let Some(fail) = fail.filter(|f| !f.regular()) {
                fail_at(&fail, fail_t, seed, &mut worst, budget)?;
            }
        }
    }
    let Some((at, mut works, t, seed)) = worst else {
        return Ok(None);
    };
    if rolls && works > 0.0 {
        works = works.min(refine(tracer, at.radius, t, seed, budget, stop)?);
    }
    Ok(Some(named(&at, works)))
}

/// The refusal of the failing station `at`, whose size `works` works.
fn named(at: &Judged, works: f64) -> Irregular {
    match at.check {
        Check::Regressive => Irregular::Folds {
            radius: at.radius,
            fits: (works > 0.0).then_some(works),
        },
        _ => Irregular::NotEnclosed {
            face: at.face,
            offset: at.radius,
            fits: works,
        },
    }
}

/// The pin's `regular_at` at a trial radius: whether the ball of radius `radius` is regular
/// at `t` (a section not found is not one that works), and the station judged.
fn regular_at(
    tracer: &Tracer<'_>,
    t: f64,
    radius: f64,
    seed: [Point2; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(bool, Option<Judged>), TraceError> {
    budget.charge(1)?;
    let blend = &tracer.blend;
    let Ok(trial) = Blend::new(
        blend.supports().clone(),
        blend.spine().clone(),
        Size::Constant(Length::from_mm(radius)),
        blend.section(),
    ) else {
        return Ok((false, None));
    };
    let Some(s) = section_at(&trial, t, seed, budget, stop)? else {
        return Ok((false, None));
    };
    let j = judge(&trial, &s, true, tracer.tol);
    Ok((j.regular(), Some(j)))
}

/// A ball's largest regular radius at the station `t` judged `at` at its own radius (the pin's
/// `limit_at`): its own where regular; else halved from half of it until regular (down to
/// [`HALVING_FLOOR`] of it, else 0), then bisected [`BISECTIONS`] times; where the face did
/// not enclose the ball, the face's radius of curvature at the last regular radius.
fn limit_at(
    tracer: &Tracer<'_>,
    t: f64,
    at: &Judged,
    seed: [Point2; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, TraceError> {
    let radius = at.radius;
    if at.regular() {
        return Ok(radius);
    }
    let (mut lo, mut hi) = (0.0, radius);
    let mut s_lo: Option<Judged> = None;
    let mut tr = 0.5 * radius;
    while tr > HALVING_FLOOR * radius {
        stop.check()?;
        let (ok, st) = regular_at(tracer, t, tr, seed, budget, stop)?;
        if ok {
            lo = tr;
            s_lo = st;
            break;
        }
        hi = tr;
        tr *= 0.5;
    }
    let mut i = 0;
    while i < BISECTIONS && lo > 0.0 {
        stop.check()?;
        let mid = 0.5 * (lo + hi);
        let (ok, st) = regular_at(tracer, t, mid, seed, budget, stop)?;
        if ok {
            lo = mid;
            s_lo = st;
        } else {
            hi = mid;
        }
        i += 1;
    }
    if lo > 0.0
        && at.check == Check::NotEnclosed
        && let Some(s) = s_lo.filter(|s| s.fits.is_finite())
    {
        lo = s.fits;
    }
    Ok(lo)
}

/// The least of a ball's limit ([`limit_at`]) along the edge about the worst station `worst`
/// (the pin's `refine`): bracketed by steps doubling from a 64th of a station's spacing either
/// way (24 at most) while the limit stays under the ball's radius `own`, clamped to an open
/// edge's ends and wrapped round a closed one; then minimized by golden section, twice
/// [`BISECTIONS`] steps. Infinite where nothing below `own` is read.
fn refine(
    tracer: &Tracer<'_>,
    own: f64,
    worst: f64,
    seed: [Point2; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, TraceError> {
    let [ta, tb] = tracer.edge_t;
    let (lo_t, hi_t) = (ta.min(tb), ta.max(tb));
    let length = hi_t - lo_t;
    if !(length > 0.0) {
        return Ok(f64::INFINITY);
    }
    let closed = tracer.body.edge(tracer.edge).is_some_and(|e| {
        e.start().id() == e.end().id() && matches!(e.shape(), EdgeShape::Curve { .. })
    });
    let wrap = |t: f64| -> f64 {
        if !closed {
            return t.clamp(lo_t, hi_t);
        }
        lo_t + (t - lo_t).rem_euclid(length)
    };
    let limit = |t: f64, budget: &mut Budget| -> Result<f64, TraceError> {
        let t = wrap(t);
        let Some(s) = section_at(&tracer.blend, t, seed, budget, stop)? else {
            return Ok(f64::INFINITY);
        };
        let at = judge(&tracer.blend, &s, true, tracer.tol);
        limit_at(tracer, t, &at, s.uv(), budget, stop)
    };
    let (mut da, mut db) = (worst, worst);
    for side in [-1.0, 1.0] {
        let mut step = length / (64.0 * STEPS as f64);
        for _ in 0..24 {
            let next = worst + side * step;
            let end = if side < 0.0 { &mut da } else { &mut db };
            if !closed && (next < lo_t || next > hi_t) {
                *end = if side < 0.0 { lo_t } else { hi_t };
                break;
            }
            *end = next;
            if !(limit(next, budget)? < own) {
                break;
            }
            step *= 2.0;
        }
    }
    let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut x1 = db - golden * (db - da);
    let mut x2 = da + golden * (db - da);
    let mut f1 = limit(x1, budget)?;
    let mut f2 = limit(x2, budget)?;
    for _ in 0..2 * BISECTIONS {
        stop.check()?;
        if f1 < f2 {
            db = x2;
            x2 = x1;
            f2 = f1;
            x1 = db - golden * (db - da);
            f1 = limit(x1, budget)?;
        } else {
            da = x1;
            x1 = x2;
            f1 = f2;
            x2 = da + golden * (db - da);
            f2 = limit(x2, budget)?;
        }
    }
    let least = f1.min(f2);
    Ok(if least > 0.0 { least } else { f64::INFINITY })
}
