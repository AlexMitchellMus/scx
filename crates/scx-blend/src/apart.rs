// Written for solidcorex. Apache-2.0.
//! Crossings of a curve and a blend that stand too close together to be told apart at the
//! body's resolution (row `PF947`).
//!
//! [`intersect_curve`] answers one contact for a stretch of the curve that stays within the
//! zone of the surface, whatever crossings it holds: the place where the curve turns, or the
//! curve's end. Where a crease ends on a blend's support, its vertex can stand on the blend to
//! well within the zone, and the blend's own corner is a crossing beside it, hundreds of times
//! the zone away along the crease. A caller that needs the corner, not the contact, asks here.

use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_surface::{
    Aim, CurveSurfaceHit, GapError, Short, Surface, SurfaceError, curve_surface_gap,
    intersect_curve,
};

/// The resolution, mm, crossings within one contact are told apart at. A contact is split
/// where the curve leaves the surface by more than this between its crossings. The upright
/// round of `PF947` needs it to see 1.9e-8 (the radius 0.4175) to 1.0e-5 (0.4192, from where
/// the zone tells them apart), and its crease's old vertex stands 6.9e-9 to 7.9e-6 off the
/// round. Row `PF6164` needs it finer: a generator beside a round's end crosses the round
/// `sqrt(2 r h)` either side of it, `h` its distance off the round's rail plane, and at 2e-5
/// (four of the blend's tolerances, where the crossing is no longer the end) a radius of 3
/// makes `h` 6.7e-11. Below lies only rounding: a coordinate of 1e3 mm is held to 1e-13, and
/// its place on the surface to some times that.
const APART: f64 = 1e-11;

/// The crossings of `curve` over `over` with `surface` in `on` that the contact at `t` stands
/// for, which [`intersect_curve`] answered at `res`: those found at [`APART`] that the curve
/// reaches from `t` without leaving the surface by more than the zone (certified,
/// [`curve_surface_gap`]). Empty where there is none or the finer question is refused: the
/// contact then stands as it is.
///
/// # Errors
///
/// [`Open::Undecided`] where the search at [`APART`] ends undecided: the contact may stand for
/// crossings it does not name. [`Open::Exhausted`] where `budget` runs out in the search or in what
/// proves the curve stays: whose budget that is, the caller knows. [`Open::Stopped`] as `stop` says.
#[allow(clippy::too_many_arguments)]
pub(crate) fn crossings(
    curve: &Curve,
    over: &Extent1d,
    surface: &Surface,
    on: &Extent2d,
    t: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, Point3)>, Open> {
    let Some(fine) = Resolution::new(Length::from_mm(APART)) else {
        return Ok(Vec::new());
    };
    let hits = match intersect_curve(curve, over, surface, on, fine, budget, stop) {
        Ok(hits) => hits,
        Err(SurfaceError::Stopped) => return Err(Open::Stopped),
        Err(SurfaceError::Exhausted(x)) => return Err(Open::Exhausted(x)),
        Err(SurfaceError::Undecided { .. }) => return Err(Open::Undecided),
        Err(_) => return Ok(Vec::new()),
    };
    let mut points = Vec::with_capacity(hits.len());
    for h in hits {
        match h {
            CurveSurfaceHit::Point { t, point, .. } => points.push((t, point)),
            CurveSurfaceHit::Overlap { .. } => return Ok(Vec::new()),
        }
    }
    let (below, above): (Vec<_>, Vec<_>) = points.into_iter().partition(|(x, _)| *x < t);
    let mut found = Vec::new();
    for side in [below.into_iter().rev().collect::<Vec<_>>(), above] {
        let mut from = t;
        for (x, p) in side {
            if !stays(curve, [from, x], surface, res, budget, stop)? {
                break;
            }
            from = x;
            found.push((x, p));
        }
    }
    Ok(found)
}

/// Why [`crossings`] gave no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Open {
    /// The search is undecided.
    Undecided,
    /// The budget given ran out.
    Exhausted(Exhausted),
    /// Stopped.
    Stopped,
}

/// Whether `curve` between the parameters `ts` is proved within `res`'s zone of `surface`.
fn stays(
    curve: &Curve,
    ts: [f64; 2],
    surface: &Surface,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Open> {
    let [a, b] = ts;
    let Some(over) = Extent1d::new(a.min(b), a.max(b)).filter(|o| o.length() > 0.0) else {
        return Ok(true);
    };
    let zone = res.zone().mm();
    // decided or within [`scx_surface::NEAR`] of the zone: a straddle is not proved (PF1895)
    let aim = Aim::near(zone);
    match curve_surface_gap(curve, &over, surface, aim, budget, stop) {
        Ok(g) => Ok(g.upper() <= zone),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(Open::Stopped),
        Err(GapError::Undecided {
            why: Short::Exhausted(x),
            ..
        }) => Err(Open::Exhausted(x)),
        Err(_) => Ok(false),
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::Vec3;

    /// A line along `y` through a cylinder of radius 3 about `z`, `1e-9` inside its side: it crosses
    /// at `y = -/+sqrt(6e-9)`, one contact at the default resolution. The cylinder as itself and as its net.
    pub(crate) fn grazed() -> (Curve, Extent1d, [Surface; 2], Extent2d) {
        let z = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let round: Surface =
            scx_surface::Cylinder::new(frame, Length::from_mm(3.0), Sense::Forward)
                .unwrap()
                .into();
        let wide = Extent2d::from_bounds(-0.25, -1.0, 0.25, 1.0).unwrap();
        let net = Surface::from(round.to_nurbs(&wide).unwrap());
        let line =
            scx_curve::Line::new(Point3::new(3.0 - 1e-9, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
        let over = Extent1d::new(-0.5, 0.5).unwrap();
        (line.unwrap().into(), over, [round, net], wide)
    }

    /// A budget that runs out anywhere in the search is told, never read as no crossing (t2's review
    /// 1320V, PF9162): the answer with it or the budget's end, and nothing else.
    #[test]
    fn a_spent_budget_is_told_wherever_it_runs_out() {
        let (line, over, surfaces, on) = grazed();
        for s in &surfaces {
            let ask = |units: u64| {
                let mut budget = Budget::new(units);
                let got = crossings(
                    &line,
                    &over,
                    s,
                    &on,
                    0.0,
                    Resolution::default(),
                    &mut budget,
                    &Stop::new(),
                );
                (got, budget.used())
            };
            let (whole, units) = ask(1 << 30);
            let whole = whole.unwrap();
            let half = 6e-9_f64.sqrt();
            assert!(
                matches!(whole[..], [(a, _), (b, _)] if (a + half).abs() < 1e-8 && (b - half).abs() < 1e-8),
                "{whole:?}"
            );
            for short in 0..units {
                let got = ask(short).0;
                assert!(
                    matches!(got, Err(Open::Exhausted(_))),
                    "{short} of {units}: {got:?}"
                );
            }
            assert_eq!(ask(units).0.unwrap(), whole);
        }
    }
}
