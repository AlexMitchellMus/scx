// Written for solidcorex. Apache-2.0.
//! A ring torus and a cylinder whose axes are parallel, their extents on opposite sides of
//! the plane through both axes (row PF1586; the table in [`super`]).
//!
//! Both surfaces are mirror images of themselves across the plane `P` through the two axes,
//! and a point's side of `P` is the sign of `sin` of its angle about either axis, measured
//! from `P`'s half-plane towards the other surface's axis: about the torus's axis the point
//! is `rho (cos u, sin u)` with `rho > 0` (a ring torus), about the cylinder's it is the
//! cylinder's axis plus `r (cos w, sin w)`, and `P` holds both axes. So where the torus's
//! extent lies on one closed side of `P` and the cylinder's on the other, every point of
//! both extents' intersection lies on `P`, where the torus is its two meridian circles and
//! the cylinder its two rulings, at `d + r` and `d - r` from the torus's axis (`d` the axes'
//! distance) towards the cylinder's. Each ruling meets the meridian circle in its
//! half-plane twice (each crossing the foot of an intersection curve that leaves `P` square
//! to it, on the side neither extent holds past it: a crossing of no length inside the
//! extents, `Transversal`), touches it (`Tangent`, the surfaces tangent there) or misses
//! it, by the depth rule of [`super`]: a ruling no deeper into the circle than the
//! tolerance, or missing it by no more, is one touch at its foot. The points are clipped to
//! both extents.
//!
//! The pin's #22569 cusp (cut 2, `cusp_block`): a curved triangle's arc swept along the
//! block's top arc is a torus (R 56, r 30) touching the block's back-arc cylinder (r 18,
//! `d = 68 = R + r - 18`) at one point, the cusp, at a corner of both faces' extents, which
//! meet `P` there from either side. The full surfaces cross along a curve of degree four
//! through that point; the extents hold only the point.
//!
//! A side is held when the extent's angles pass `P` by no more than the coordinates'
//! rounding (the cusp's faces end on `P`, their angles a few steps of `f64` past it); past
//! that, or with the axes tilted by more than the tolerance over the cylinder's reach, the
//! pair is not this one. A miss between the tolerance and the tolerance widened by that
//! tilt is [`Closed::General`].

use core::f64::consts::{PI, TAU};

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_surface::Closed;

use super::Intersection;
use super::clip::{Clip, FULL_TURN};
use super::coaxial::{Depth, Form, Meet, Revolution, line_circle};

/// The side of `P` an angle range `[u0, u1]` lies on, `1.0` or `-1.0`, its angles measured
/// so that `sin (u - phi)` is the side; `None` when it lies on neither, past `slack` (an
/// angle).
fn side([u0, u1]: [f64; 2], phi: f64, slack: f64) -> Option<f64> {
    let width = u1 - u0;
    if width.is_nan() || width < 0.0 || width >= FULL_TURN {
        return None;
    }
    let mut t0 = (u0 - phi).rem_euclid(TAU);
    if t0 > TAU - slack {
        t0 -= TAU;
    }
    let t1 = t0 + width;
    if t0 >= -slack && t1 <= PI + slack {
        Some(1.0)
    } else if t0 >= PI - slack && t1 <= TAU + slack {
        Some(-1.0)
    } else {
        None
    }
}

/// A ring torus and a cylinder, either first, with parallel axes and their extents on
/// opposite sides of the plane through the axes (module docs): their points on that plane.
/// `None` when the pair is no such pair.
pub(super) fn opposite(
    ra: &Revolution,
    rb: &Revolution,
    clip: &Clip<'_>,
    tol: f64,
    zone: f64,
) -> Option<Closed<Intersection>> {
    let (torus, cyl) = match (ra.form, rb.form) {
        (Form::Torus { .. }, Form::Cylinder { .. }) => (ra, rb),
        (Form::Cylinder { .. }, Form::Torus { .. }) => (rb, ra),
        _ => return None,
    };
    let (Form::Torus { big, small }, Form::Cylinder { r }) = (torus.form, cyl.form) else {
        return None;
    };
    if big <= small {
        return None;
    }
    let (zt, zc) = (torus.axes.z, cyl.axes.z);
    let dir = zc.dot(zt).signum();
    // A tilt moving no point of the cylinder's extent by more than this (as two parallel
    // cylinders' `delta`).
    let delta = (zc - zt * dir).length() * cyl.reach;
    if delta > tol {
        return None;
    }
    let [x, y, _] = torus.axes.local(cyl.axes.o);
    let d = fmath::hypot(x, y);
    // The coordinates' rounding, a few steps of their size (as the sphere's touch).
    let size = (torus.axes.o - Point3::ORIGIN).length()
        + (cyl.axes.o - Point3::ORIGIN).length()
        + torus.reach
        + cyl.reach;
    let rounding = 64.0 * f64::EPSILON * size;
    if d <= rounding {
        // On one axis: `coaxial`'s.
        return None;
    }
    let phi = fmath::atan2(y, x);
    // `P`'s normal, towards the side of positive `sin (u - phi)` about the torus's axis.
    let n = torus.axes.vec([-y / d, x / d, 0.0]);
    let (a, b) = (cyl.axes.x.dot(n), cyl.axes.y.dot(n));
    // About the cylinder's axis the side is `a cos w + b sin w = sin (w - gamma)`.
    let gamma = -fmath::atan2(a, b);
    let s_torus = side(torus.around, phi, rounding / (big + small))?;
    let s_cyl = side(cyl.around, gamma, rounding / r)?;
    if s_torus == s_cyl {
        return None;
    }
    let slack = tol + delta;
    let depth = Depth::Zone {
        zone,
        moved: delta + rounding,
        copies: 0.0,
    };
    let mut out = Vec::new();
    for s in [d + r, d - r] {
        // The ruling at `|s|` in the torus's half-plane towards the cylinder's axis (`s`
        // positive) or away from it.
        let (rho, at) = if s >= 0.0 { (s, phi) } else { (-s, phi + PI) };
        let found = line_circle(
            Point2::new(rho, 0.0),
            Vec2::new(0.0, 1.0),
            None,
            Point2::new(big, 0.0),
            small,
            true,
            tol,
            slack,
            depth,
        );
        let Some(Meet::Points(points)) = found else {
            // Between the tolerance and its slack.
            return Some(Closed::General);
        };
        let (c, s) = (fmath::cos(at), fmath::sin(at));
        for (q, contact) in points {
            let p = torus.axes.point([q.x * c, q.x * s, q.y]);
            clip.point(p, contact, &mut out);
        }
    }
    Some(Closed::Solved(Intersection::pieces(Vec::new(), out)))
}

#[cfg(test)]
mod tests {
    use super::side;
    use core::f64::consts::{FRAC_PI_2, PI};

    #[test]
    fn a_range_lies_on_one_side_of_the_plane_or_neither() {
        let e = 1e-12;
        assert_eq!(side([0.0, 1.0], 0.0, e), Some(1.0));
        assert_eq!(side([-1.0, 0.0], 0.0, e), Some(-1.0));
        // a few steps past the plane on either end
        assert_eq!(side([-2e-15, 0.9], 0.0, e), Some(1.0));
        assert_eq!(side([0.2, 0.6 + 1e-15], 0.6, e), Some(-1.0));
        // past the slack, across it, or a whole turn
        assert_eq!(side([-1e-6, 0.9], 0.0, e), None);
        assert_eq!(side([-0.5, 0.5], 0.0, e), None);
        assert_eq!(side([0.0, 2.0 * PI], 0.0, e), None);
        // measured from another angle, across the turn's start
        assert_eq!(side([3.0, 3.0 + FRAC_PI_2], 2.9, e), Some(1.0));
        assert_eq!(side([-FRAC_PI_2, 0.0], -FRAC_PI_2, e), Some(1.0));
    }
}
