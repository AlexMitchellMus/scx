// Written for solidcorex. Apache-2.0.
//! A rational B-spline that is exactly a circle or an arc of one, read as that circle (the
//! pin's `topology::swept::spline_circle`, PF1123): an exporter's NURBS circle as the edge of a
//! circle ([`circle_edge`]) and as the profile of a swept surface (the `swept` module).

use core::f64::consts::{PI, TAU};

use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::certificate::{Proof, on_circle};

/// Samples a spline's angle round its circle is read at (the pin's `CIRCLE_SAMPLES`).
const CIRCLE_SAMPLES: u32 = 64;

/// The slack, in radians, of reading a spline's swept angle and an edge's arc on it (the
/// pin's `1e-9 * TAU` and `1e-9` per sample step).
const ANGLE_SLACK: f64 = 1e-9 * TAU;

/// A circle a spline is, its angle starting at the spline's start and running its way.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SplineCircle {
    /// The circle.
    pub(crate) circle: Circle,
    /// The angle the spline sweeps round it (a full turn or more for one that closes).
    pub(crate) swept: f64,
    /// The certified bound of every point of the spline from the circle, mm.
    pub(crate) bound: f64,
}

/// The rational B-spline `n` as the circle it is, or `None` for any other spline. The circle
/// is the one through the spline's points at the start and a third and two thirds of the way
/// along its domain. The whole spline lies on it to within 1e-9 of the spline's own size (its
/// samples' spread, the same wherever it lies), proved on its control points
/// ([`on_circle`], charged to `budget`), not at samples. The angle it sweeps is read at
/// [`CIRCLE_SAMPLES`] + 1 samples a fraction of a turn apart; a step back is not a circle. An
/// arc that bows out of its chord by no more than 1e-6 of the spline's size is not its
/// circle's: a spline that straight lies within the proof's reach of a circle of almost any
/// radius (the pin's #20805 and #21379 cases). The pin's constants, kept.
pub(crate) fn spline_circle(
    n: &NurbsCurve<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<SplineCircle> {
    if !n.is_rational() {
        return None;
    }
    let d = n.domain();
    let at = |s: f64| {
        let p = n.point(d.min() + d.length() * s, Approach::Above).ok()?;
        let p = Point3::new(p[0], p[1], p[2]);
        p.is_finite().then_some(p)
    };
    let samples: Vec<Point3> = (0..=CIRCLE_SAMPLES)
        .map(|k| at(f64::from(k) / f64::from(CIRCLE_SAMPLES)))
        .collect::<Option<_>>()?;
    let (a, m, c) = (at(0.0)?, at(1.0 / 3.0)?, at(2.0 / 3.0)?);
    let (ab, ac) = (m - a, c - a);
    let nrm = ab.cross(ac);
    let nn = nrm.dot(nrm);
    if nn.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    // The circumcentre of a, m and c.
    let centre = a + (nrm.cross(ab) * ac.dot(ac) + ac.cross(nrm) * ab.dot(ab)) * (0.5 / nn);
    let radius = (a - centre).length();
    let frame = Frame::new(centre, nrm, a - centre)?;
    let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()?;
    // The spline's own size: its samples' spread.
    let first = samples.first()?.to_vec();
    let (mut lo, mut hi) = (first, first);
    for p in &samples {
        let v = p.to_vec();
        lo = Vec3::new(lo.x.min(v.x), lo.y.min(v.y), lo.z.min(v.z));
        hi = Vec3::new(hi.x.max(v.x), hi.y.max(v.y), hi.z.max(v.z));
    }
    let size = (hi - lo).length();
    let reach = Accuracy::new(Length::from_mm(1e-9 * size))?;
    let bound = match on_circle(n, &circle, reach, budget, stop).ok()? {
        Proof::Proved { bound } => bound.mm(),
        Proof::Refuted { .. } | Proof::Undecided { .. } => return None,
    };
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let (mut swept, mut last) = (0.0, 0.0);
    for p in &samples {
        let w = *p - centre;
        let angle = fmath::atan2(w.dot(y), w.dot(x));
        let step = (angle - last + PI).rem_euclid(TAU) - PI;
        // Samples a fraction of a turn apart: a step back is not this spline's way round.
        if step.is_nan() || step < -1e-9 {
            return None;
        }
        swept += step;
        last = angle;
    }
    let sagitta = 2.0 * radius * fmath::powi(fmath::sin(0.25 * swept.min(PI)), 2);
    if sagitta.is_nan() || sagitta <= 1e-6 * size {
        return None;
    }
    Some(SplineCircle {
        circle,
        swept,
        bound,
    })
}

/// The circle of the edge from `ps` to `pe` on the NURBS curve `curve`, when the curve is a
/// rational spline that is exactly a circle sweeping at most one turn ([`spline_circle`]) and
/// the edge's arc lies on it (the pin's `topology::circle_edge`): a closed edge (`closed`, one
/// vertex at both ends) on a spline that closes in one turn, or an open one whose arc the
/// spline sweeps, run the way `same_sense` says. `None` otherwise: the edge stays on the
/// file's spline, which it is exactly.
pub(crate) fn circle_edge(
    curve: &Curve,
    [ps, pe]: [Point3; 2],
    same_sense: bool,
    closed: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Curve> {
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let SplineCircle { circle, swept, .. } = spline_circle(n, budget, stop)?;
    if swept.is_nan() || swept > TAU + ANGLE_SLACK {
        return None;
    }
    let f = circle.frame();
    let angle = |p: Point3| {
        let w = p - f.origin();
        fmath::atan2(w.dot(f.y().as_vec()), w.dot(f.x().as_vec())).rem_euclid(TAU)
    };
    let (ts, te) = (angle(ps), angle(pe));
    let turn = |d: f64| d.rem_euclid(TAU);
    let span = |from: f64, to: f64| if closed { TAU } else { turn(to - from) };
    let (lo, d) = if same_sense {
        (ts, span(ts, te))
    } else {
        (te, span(te, ts))
    };
    if d.is_nan() || d <= 0.0 {
        return None;
    }
    // The circle starts at the spline's start: the arc lies on the spline when it ends within
    // the angle the spline sweeps.
    let from = if lo > TAU - ANGLE_SLACK { lo - TAU } else { lo };
    let on = if closed {
        (swept - TAU).abs() <= ANGLE_SLACK
    } else {
        from + d <= swept + ANGLE_SLACK
    };
    on.then_some(Curve::Circle(circle))
}

#[cfg(test)]
mod tests;
