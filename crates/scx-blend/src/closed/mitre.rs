// Written for solidcorex. Apache-2.0.

//! The closed-form run of a round over a mitre seam between two cylinders of one radius whose
//! axes meet (pin #26424, row `PF1862`; ruled 12-07).
//!
//! The ball of radius `R` between two such cylinders of radius `r` (both rounds convex, the
//! ball inside both) has its centre on the seam's ellipse scaled about the axes' meeting point
//! `O` by `k = 1 - R / r` ([`crate::trace`]'s `centre::mitre`, the run's spine). Its foot on
//! each cylinder is the centre moved radially out from that cylinder's axis by the factor
//! `1 / k`: with `w = c - O` and `z` the axis,
//!
//! `foot - O = B(w) = w + (1/k - 1) (w - (w . z) z)`,
//!
//! an affine map of the spine's point. So each rail is an ellipse, the image of the spine's
//! (centred at `O` on the axis, on the spine's own parameter), and its pcurve on the cylinder
//! is the closed form of an oblique section ([`scx_surface::pcurve_of`]). The seam's minor axis
//! is square to both axes, so `B` keeps the spine's two axes square: the rail's axes are the
//! images of the spine's. Nothing is marched: the pin traces the round on the supports'
//! offsets, whose meeting is the spine, and closes it with its tangent end piece; here the
//! round's rails are exact.
//!
//! The rails meet where the spine's point is square to both axes, the end of the seam where
//! the two cylinders touch: there the round vanishes
//! ([`TraceEnd::Vanishes`](crate::TraceEnd::Vanishes)), as the lune's tip ([`super::still`]).
//! The run is taken where one end of the edge is that tip and the other is joined, as the
//! lune is. At the tip the station system is singular (the feet meet), so the round's net is
//! certified up to a knot short of it and closed there by the pin's tangent piece
//! ([`close`]), the knot placed from the closed form. The bound is the closed form's at the rounding level (the module docs of
//! [`super`]): the largest distance, at the run's ends and middle and between, from a rail's
//! point to the exact foot of the centre on its cylinder, and how far that foot is off `R`.

use core::f64::consts::FRAC_PI_2;
use scx_brep::UvSide;
use scx_curve::{Curve, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{Blend, Section, Size, TangentClose};

use super::still::{Turned, on_rim};
use super::{Ask, ROUNDING, Rail3, Shape, foot_on, up};
use crate::TraceError;
use crate::chain::curve_of;

/// The points the bound is read at along the run, ends included.
const READS: usize = 9;

/// The mitre seam's closed-form run (module docs) with the end its round vanishes at, or
/// `None` where `ask` is no such run: its spine not an ellipse, its supports not two
/// cylinders of one radius whose axes pass through the ellipse's centre, the spine not the
/// centres of the ball of its size on them, no end the tip with the other joined, a rail's
/// middle not inside its face or its joined end not on its face's rim there.
pub(super) fn ellipse(
    ask: &Ask<'_, '_>,
    side: &impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Turned, usize)>, TraceError> {
    let (Section::Circle, Size::Constant(radius)) = (ask.blend.section(), ask.blend.size()) else {
        return Ok(None);
    };
    let ball = radius.mm();
    let Curve::Ellipse(spine) = ask.blend.spine() else {
        return Ok(None);
    };
    // the run is the edge's own interval (the asked limits reach past an unjoined end)
    let (_, lims) = curve_of(ask.body, ask.edge)?;
    let tm = 0.5 * (lims[0] + lims[1]);
    let supports = ask.blend.supports();
    let cylinders = supports.each_ref().map(|s| match s.surface() {
        Surface::Cylinder(c) => Some(*c),
        _ => None,
    });
    let [Some(c0), Some(c1)] = cylinders else {
        return Ok(None);
    };
    let r = c0.radius().mm();
    if !((r - c1.radius().mm()).abs() <= ask.tol && ball < r) {
        return Ok(None);
    }
    let o = spine.frame().origin();
    let axes = [c0, c1].map(|c| c.frame().z().as_vec());
    for (c, z) in [c0, c1].iter().zip(axes) {
        let w = o - c.frame().origin();
        if !((w - z * w.dot(z)).length() <= ask.tol) {
            return Ok(None);
        }
    }
    // the spine holds the centres: at its middle, `r - R` off each axis
    let k = 1.0 - ball / r;
    let mid = spine.point(tm) - o;
    for z in axes {
        if !(((mid - z * mid.dot(z)).length() - k * r).abs() <= ask.tol) {
            return Ok(None);
        }
    }
    // each rail: the spine's ellipse through the radial map out from its axis
    let f = spine.frame();
    let sign = spine.sense().sign();
    let semi = [
        f.x().as_vec() * spine.semi_x().mm(),
        f.y().as_vec() * (spine.semi_y().mm() * sign),
    ];
    let out = 1.0 / k - 1.0;
    let mut rails = Vec::with_capacity(2);
    for z in axes {
        let [x, y] = semi.map(|v| v + (v - z * v.dot(z)) * out);
        let (Some(xu), Some(zu)) = (x.normalized(), x.cross(y).normalized()) else {
            return Ok(None);
        };
        let Some(frame) = Frame::new(o, zu.as_vec(), xu.as_vec()) else {
            return Ok(None);
        };
        let Ok(e) = Ellipse::new(
            frame,
            Length::from_mm(x.length()),
            Length::from_mm(y.length()),
            Sense::Forward,
        ) else {
            return Ok(None);
        };
        rails.push(Curve::Ellipse(e));
    }
    let [Some(rail0), Some(rail1)] = [rails.first(), rails.get(1)] else {
        return Ok(None);
    };

    // the tip: the edge's end where the rails meet; the other end joined
    let Some(edge) = ask.body.edge(ask.edge) else {
        return Ok(None);
    };
    let vs = [edge.start(), edge.end()];
    let meets = |end: usize| {
        let (Some(&t), Some(v)) = (lims.get(end), vs.get(end)) else {
            return false;
        };
        (rail0.point(t) - rail1.point(t)).length() <= ask.tol
            && (rail0.point(t) - v.point()).length() <= ask.tol
    };
    let tip = match (meets(0), meets(1)) {
        (true, false) => 0,
        (false, true) => 1,
        _ => return Ok(None),
    };
    let joined = 1 - tip;
    let joins = |end: usize| ask.joins.get(end).copied().flatten();
    let (Some(v_joined), Some(&t_joined)) = (vs.get(joined), lims.get(joined)) else {
        return Ok(None);
    };
    if joins(joined).is_none() || joins(tip).is_some() {
        return Ok(None);
    }

    // the bound, closed form: each rail against the exact foot of the centre along the run
    let [lo, hi] = lims;
    let mut bound = 0.0_f64;
    let mut scale = o.to_vec().length() + r;
    for (j, (s, rail)) in supports.iter().zip(&rails).enumerate() {
        for i in 0..READS {
            let t = lo + (hi - lo) * (i as f64) / ((READS - 1) as f64);
            let c = spine.point(t);
            let p = rail.point(t);
            let Some(foot) = foot_on(s.surface(), c, None, budget, stop)? else {
                return Ok(None);
            };
            let off = ((foot.1 - c).length() - ball).abs();
            bound = bound.max((p - foot.1).length()).max(off);
            scale = scale.max(p.to_vec().length());
        }
        let near = ask.seeds.get(j).copied();
        let Some(at) = foot_on(s.surface(), rail.point(tm), near, budget, stop)? else {
            return Ok(None);
        };
        if side(j, at.0)? != UvSide::Inside {
            return Ok(None);
        }
        if !on_rim(ask, j, v_joined.id(), rail.point(t_joined), budget, stop)? {
            return Ok(None);
        }
    }
    let shape = Shape {
        rails: rails.into_iter().map(Rail3::Curve).collect(),
        bound: up(2.0 * bound + ROUNDING * (1.0 + scale)),
        round: None,
        pole: None,
        rim: None,
    };
    Ok(Some((
        Turned {
            centre: None,
            blend: ask.blend.clone(),
            lims,
            tm,
            shape,
            sampled: None,
        },
        tip,
    )))
}

/// The seam's closing piece at the tip (ruled 12-07, option (a)): the pin's tangent close
/// ([`Blend::tangent_close`]) from a knot `dt` short of the tip, the rails exact up to it.
///
/// The knot is placed up front from the closed form. Each rail runs on its cylinder at the
/// angle `phi = +-t + c` (its radial part is the cylinder's circle, so the ellipse's two
/// semi-axes' radial parts are square and of length `r`), its height `h(t)` along the axis
/// a sinusoid of amplitude `A = |(X . z, Y . z)|`. The piece is straight in the cylinder's
/// `(u, v)`, so it parts from the rail by at most `max|u''| dt^2 / 8` in `u` (`u(phi)` the
/// arcs map, `C^1` across its breaks, its second derivative enclosed over one arc,
/// [`Arcs::parameter_jet`]), which is at most `r * rates_most[0]` per unit of `u` on the
/// cylinder, and by at most `A dt^2 / 8` in `v`, the axial length. `dt` is the largest
/// whose sum stays within `room`, what the run's tolerance leaves past its bound (the rails
/// are certified within the tolerance, [`crate::Run`]); never more than half the run. A knot
/// closer to the tip is not certified on the near-radius seams (45 degrees, `R = 1.995`:
/// `Undecided` at `dt = 2e-4`, certified from `1e-3` out). Returned with the gap it adds to
/// the run's bound.
///
/// `None` where a rail is not an ellipse on a cylinder (not this module's run) or no room is
/// left.
///
/// # Errors
///
/// [`TraceError::Station`] where the knot's station is not certified, [`TraceError::Rail`]
/// where its rail knot or the closing piece is not; the budget's.
pub(super) fn close(
    ask: &Ask<'_, '_>,
    blend: &Blend,
    rails: &[Rail3],
    (tip, far): (f64, f64),
    room: f64,
) -> Result<Option<(TangentClose, f64)>, TraceError> {
    if !(room > 0.0) {
        return Ok(None);
    }
    let edge = ask.edge;
    let mut most = 0.0_f64;
    for (s, rail) in blend.supports().iter().zip(rails) {
        let (Surface::Cylinder(c), Rail3::Curve(Curve::Ellipse(e))) = (s.surface(), rail) else {
            return Ok(None);
        };
        // `|u''(phi)|` over one arc (the turn's arcs are copies), and `|S_u|` per unit `u`
        let arcs = c.arcs();
        let (_, [_, d2]) = arcs.parameter_jet::<Ivl, 2>(Ivl::new(0.0, FRAC_PI_2), Approach::Above);
        let z = c.frame().z().as_vec();
        let f = e.frame();
        let amp = fmath::hypot(
            f.x().as_vec().dot(z) * e.semi_x().mm(),
            f.y().as_vec().dot(z) * e.semi_y().mm(),
        );
        most = most.max(c.radius().mm() * arcs.rates_most()[0] * d2.mag() + amp);
    }
    let run = (tip - far).abs();
    let dt = (8.0 * room / most).sqrt().min(0.5 * run);
    if !(dt > 0.0) {
        return Ok(None);
    }
    let gap = up(most * dt * dt / 8.0);
    let t = if tip > far { tip - dt } else { tip + dt };
    let [s0, s1] = blend.supports();
    let at = |t: f64| [s0.rail().point(t), s1.rail().point(t)];
    let st = blend
        .station_from(t, at(t))
        .map_err(|cause| TraceError::Station { edge, cause })?;
    // the knot ends the net's run toward the tip
    let side = if tip > far {
        Approach::Below
    } else {
        Approach::Above
    };
    let knot = blend
        .rail_knot(&st, side)
        .map_err(|cause| TraceError::Rail { edge, cause })?;
    let piece = blend
        .tangent_close(&knot, tip, at(tip), ask.tol)
        .map_err(|cause| TraceError::Rail { edge, cause })?;
    Ok(Some((piece, gap)))
}
