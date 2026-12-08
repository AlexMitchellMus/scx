// Written for solidcorex. Apache-2.0.
//! A screw sweep's own generator, at either end of the turn: a body edge on the wall of the
//! screw prism swept from it (row PF2053: the slanted rod's elliptic rim, and the other half of
//! that rim beside it, which the net reads only by sampling).
//!
//! **The surface.** A screw sweep of the generator `g(v)` over its range about the axis
//! through `A` along the unit `k`, with the lift `lambda = pitch / 2 pi` per radian and no
//! radial law, is `S(u, v) = A + k lambda u + R(u) (g(v) - A)` at the ends of the turn
//! (`u = theta` there: each end is a station, [`Screw::param_at`](crate::procedural::Screw::param_at)),
//! `R(u)` the turn about `k`. So its rim at `u = theta_e` is the generator moved rigidly by
//! the screw at `theta_e`.
//!
//! **A NURBS generator.** The rim is the NURBS curve with the same knots and weights whose
//! control points are the generator's moved (a rigid map commutes with the rational basis).
//! A NURBS curve `c` whose knots and weights are the generator's and whose control points are
//! the generator's moved, each to the rounding of their coordinates, and whose extent `ce`
//! lies in the generator's range, has `c(t) = S(theta_e, t)` for every `t` of `ce`: the whole
//! curve lies on the surface, so the answer is complete whatever else of the surface it
//! passes through. One [`CurveSurfaceHit::Overlap`] over `ce` where `theta_e` and `ce` lie in
//! the face's extent `se`; nothing where the rim lies outside `se`. A rim that runs out of
//! `se` part way is not taken here (an error, never empty).
//!
//! **A conic generator** `g(w) = o + a cos w + b sin w` (`w` the angle at the quarter-arc
//! `v`): a circle or ellipse `c(t) = c0 + X cos t + Y sin t` that is the moved conic as a set
//! (the same centre, and `X`, `Y` the moved conic's semi-diameters at an angle `off`, running
//! with the sign `s`: `c(t) = g'(s t + off)`, each to the rounding). Such a curve may run past
//! the generator's range (the rod's other half rim, from the vertex where the two halves
//! meet), so the rest of it is answered too:
//!
//! - The curve lies in the plane `P` of the moved conic, of unit normal `n`. A wall point
//!   `x(u) = S(u, v)` moves with the screw's velocity `t(x) = k x (x - A) + lambda k` per
//!   radian, so its height over `P` changes at `n . t(x) = (x - A) . (n x k) + lambda (n . k)`.
//!   The first term is at most `rho |n x k|` in size, `rho` the distance of `x` from the axis,
//!   which the screw keeps: `rho <= rho_max = |o - A|_flat + sqrt(|a|^2 + |b|^2)` (the
//!   conic's reach). Where `|lambda (n . k)| > rho_max |n x k|` (the lead outruns the
//!   conic's lean, the pin's `screw_prism_embeds` condition for the cap), the height is
//!   strictly monotone in `u` along every row and nought at `theta_e`: the wall meets `P`
//!   only on the rim. So the curve meets the wall exactly where it meets the rim: at the
//!   `t` whose `s t + off` lies in the angles of `range` and of `se`'s `v`, overlaps, closing
//!   to a point (a touch, as [`level_wall`](super::level_wall) reads the rod's level half
//!   rims) where the curve's extent and that window share an end only. Within the
//!   tolerance: the curve comes within `tol` of the wall only within
//!   `tol (1 + speed / rate)` of the rim (`speed` and `rate` the bounds on `|t(x)|` and
//!   `|n . t(x)|`), the tolerance read on the rim, as `level_wall` reads it in its plane.
//! - Where the lead does not outrun the lean, the pair is not taken here.
//!
//! **Where it is taken.** Decided up front from the definitions, as above. Any other curve
//! takes the surface's other arms as before. Closed forms: nothing is sampled.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;

use super::screw_wall::{rounding, turned};
use super::{Contact, CurveSurfaceHit};
use crate::error::SurfaceError;
use crate::procedural::{Definition, Generator, Motion, Procedural, TURN};

/// How the curve is the generator.
#[derive(Clone, Copy, Debug)]
enum Rim {
    /// The NURBS generator moved, over an extent inside its range.
    Nurbs,
    /// The conic generator moved: the curve's point at `t` is the generator's at the angle
    /// `sign t + off`; `range` is the generator's, `size` the least length of the curve's
    /// semi-diameters (the angle's reach per length).
    Conic {
        sign: f64,
        off: f64,
        range: Extent1d,
        size: f64,
    },
}

/// The pair, decided up front: the curve is the rim of the surface at `u`.
pub(super) struct OnGenerator<'a> {
    curve: &'a Curve,
    /// The turn's end the curve is the rim at (the surface's `u` there).
    u: f64,
    rim: Rim,
}

/// Whether `c`'s knots and weights are `g`'s and its control points `g`'s mapped by `map`, to
/// the rounding of their coordinates.
fn same(c: &NurbsCurve<3>, g: &NurbsCurve<3>, map: impl Fn(Point3) -> Point3) -> bool {
    if c.knots() != g.knots() || c.weights() != g.weights() || c.points().len() != g.points().len()
    {
        return false;
    }
    c.points().iter().zip(g.points()).all(|(p, q)| {
        let (p, q) = (Point3::from_array(*p), map(Point3::from_array(*q)));
        let size = (p - Point3::ORIGIN).length() + (q - Point3::ORIGIN).length();
        (p - q).length() <= rounding(size)
    })
}

/// Whether the screw about the line through `a` along the unit `k`, advancing `lambda` per
/// radian, carries the conic `c0 + x cos t + y sin t` off its plane at once at every point
/// within its reach of the axis: `|lambda (n . k)| > rho_max |n x k|` (module docs), so the
/// wall it sweeps from any arc of the conic meets the conic's plane only on that arc.
fn outruns_lean((c0, x, y): (Point3, Vec3, Vec3), a: Point3, k: Vec3, lambda: f64) -> bool {
    let Some(n) = x.cross(y).normalized() else {
        return false;
    };
    let n = n.as_vec();
    let flat = |v: Vec3| v - k * v.dot(k);
    let rho = flat(c0 - a).length() + (x.dot(x) + y.dot(y)).sqrt();
    let lead = (lambda * n.dot(k)).abs();
    let lean = rho * n.cross(k).length();
    lead - lean > rounding(lead + lean)
}

/// Whether a screw about the line through `origin` along the unit `axis`, advancing
/// `per_radian` along it per radian with no radial law, sweeps from the circle or ellipse `c`
/// (over `ce`)
/// a wall that [`intersect_curve`](super::intersect_curve) reads against `c` and the other
/// arcs of its conic by closed form: the lead outruns the conic's lean, so the wall meets the
/// conic's plane only on the arc swept (row PF2053). `false` for any other curve.
#[must_use]
pub fn screw_outruns_lean(
    c: &Curve,
    ce: &Extent1d,
    origin: Point3,
    axis: Vec3,
    per_radian: f64,
) -> bool {
    match super::Path::of(c, ce).map(|p| p.kind) {
        Some(super::PathKind::Conic { centre, a, b }) => {
            outruns_lean((centre, a, b), origin, axis, per_radian)
        }
        _ => false,
    }
}

/// For the conic `c0 + x cos t + y sin t` and the moved generator `o + a cos w + b sin w`,
/// the sign `s` and angle `off` with `x = a cos off + b sin off` and
/// `y = s (b cos off - a sin off)`, to `eps`: the curve's point at `t` is the generator's at
/// `s t + off`. `None` where the two are not one conic.
fn same_conic(
    (c0, x, y): (Point3, Vec3, Vec3),
    (o, a, b): (Point3, Vec3, Vec3),
    eps: f64,
) -> Option<(f64, f64)> {
    if !((c0 - o).length() <= eps) {
        return None;
    }
    // `x` in the basis `a`, `b`: the normal equations of the plane they span.
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    let det = aa * bb - ab * ab;
    if !(det > 0.0) {
        return None;
    }
    let (xa, xb) = (x.dot(a), x.dot(b));
    let off = fmath::atan2((aa * xb - ab * xa) / det, (bb * xa - ab * xb) / det);
    let (s, c) = fmath::sin_cos(off);
    if !((x - (a * c + b * s)).length() <= eps) {
        return None;
    }
    let d = b * c - a * s;
    [1.0, -1.0]
        .into_iter()
        .find(|&sign| (y - d * sign).length() <= eps)
        .map(|sign| (sign, off))
}

impl<'a> OnGenerator<'a> {
    /// The pair when `c` over `ce` and the procedural surface `q` take this route.
    pub(super) fn of(c: &'a Curve, ce: &Extent1d, q: &Procedural) -> Option<Self> {
        let Definition::Sweep(w) = q.definition() else {
            return None;
        };
        let Motion::Screw(m) = w.motion() else {
            return None;
        };
        if m.law().is_some_and(|l| !l.is_nought()) {
            return None;
        }
        let (a, k) = (m.origin(), m.axis().as_vec());
        let lambda = m.pitch() / TAU;
        if !lambda.is_finite() {
            return None;
        }
        let turn = m.turn();
        let moved =
            |theta: f64| move |p: Point3| a + k * (lambda * theta) + turned(p - a, k, theta);
        let ends = [turn.min(), turn.max()];
        let range = w.range();
        match (c, w.generator()) {
            (Curve::Nurbs(n), Generator::Nurbs(g)) => {
                if !(range.min() <= ce.min() && ce.max() <= range.max()) {
                    return None;
                }
                ends.into_iter()
                    .find(|&theta| same(n, &g, moved(theta)))
                    .map(|u| Self {
                        curve: c,
                        u,
                        rim: Rim::Nurbs,
                    })
            }
            (
                Curve::Circle(_) | Curve::Ellipse(_),
                Generator::Conic {
                    origin,
                    a: ga,
                    b: gb,
                },
            ) => {
                let super::PathKind::Conic { centre, a: x, b: y } = super::Path::of(c, ce)?.kind
                else {
                    return None;
                };
                let curve = (centre, x, y);
                // The lead outruns the conic's lean: the wall meets the conic's plane only on
                // the rim (module docs; the curve's lean is the generator's, turned).
                if !outruns_lean(curve, a, k, lambda) {
                    return None;
                }
                let size = |p: Point3| (p - Point3::ORIGIN).length();
                let reach = (ga.dot(ga) + gb.dot(gb)).sqrt();
                let rise = (lambda * turn.min().abs().max(turn.max().abs())).abs();
                let eps = rounding(size(curve.0) + size(origin) + size(a) + reach + rise);
                ends.into_iter().find_map(|theta| {
                    let mv = moved(theta);
                    let r = |v: Vec3| turned(v, k, theta);
                    let (sign, off) = same_conic(curve, (mv(origin), r(ga), r(gb)), eps)?;
                    let semi = curve.1.length().min(curve.2.length());
                    (semi > 0.0).then_some(Self {
                        curve: c,
                        u: theta,
                        rim: Rim::Conic {
                            sign,
                            off,
                            range,
                            size: semi,
                        },
                    })
                })
            }
            _ => None,
        }
    }

    /// Every place where the curve over `ce` meets the surface inside `se` (module docs).
    ///
    /// # Errors
    ///
    /// [`SurfaceError::NurbsIntersection`] where a NURBS rim runs out of `se` part way.
    pub(super) fn hits(
        &self,
        ce: &Extent1d,
        se: &Extent2d,
        res: Resolution,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let slack = 8.0 * f64::EPSILON * (1.0 + self.u.abs());
        if !se.x_interval().contains_value(self.u, slack) {
            return Ok(Vec::new());
        }
        let ve = se.y_interval();
        match self.rim {
            Rim::Nurbs => match ve.intersect(*ce) {
                None => Ok(Vec::new()),
                Some(on) if on == *ce => Ok(vec![CurveSurfaceHit::Overlap { t: *ce }]),
                Some(_) => Err(SurfaceError::NurbsIntersection),
            },
            Rim::Conic {
                sign,
                off,
                range,
                size,
            } => {
                let Some(ve) = ve.intersect(range) else {
                    return Ok(Vec::new());
                };
                let u = self.u.clamp(se.x_interval().min(), se.x_interval().max());
                self.conic_hits(sign, off, size, ce, ve, u, res)
            }
        }
    }

    /// [`Self::hits`] of a conic rim: the curve's `t` whose angle on the generator lies in
    /// the window of `ve`, overlaps or, where the curve's extent and the window share an end
    /// only, a touch there.
    #[expect(clippy::too_many_arguments, reason = "the rim's read-only facts")]
    fn conic_hits(
        &self,
        sign: f64,
        off: f64,
        size: f64,
        ce: &Extent1d,
        ve: Extent1d,
        u: f64,
        res: Resolution,
    ) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
        let tol = res.zone().mm();
        let reach = tol / size;
        let window = (TURN.angle(ve.min()), TURN.angle(ve.max()));
        // The window in the curve's `t`: `sign t + off` in it.
        let (lo, hi) = if sign > 0.0 {
            (window.0 - off, window.1 - off)
        } else {
            (off - window.1, off - window.0)
        };
        let mut hits = Vec::new();
        let mut n = ((ce.min() - reach - hi) / TAU).ceil();
        while lo + TAU * n <= ce.max() + reach {
            let (a, b) = ((lo + TAU * n).max(ce.min()), (hi + TAU * n).min(ce.max()));
            n += 1.0;
            if b - a > reach {
                let t = Extent1d::new(a, b).ok_or(SurfaceError::NurbsIntersection)?;
                hits.push(CurveSurfaceHit::Overlap { t });
            } else if b - a >= -reach {
                let t = (0.5 * (a + b)).clamp(ce.min(), ce.max());
                // The generator's angle there, moved into the window.
                let w = sign * t + off;
                let w = w + TAU * ((window.0 - reach - w) / TAU).ceil();
                let v = TURN
                    .parameter(w.clamp(window.0, window.1))
                    .clamp(ve.min(), ve.max());
                hits.push(CurveSurfaceHit::Point {
                    t,
                    uv: Point2::new(u, v),
                    point: self.curve.point(t),
                    contact: Contact::Tangent,
                });
            }
        }
        Ok(hits)
    }
}

#[cfg(test)]
mod tests;
