// Written for solidcorex. Apache-2.0.
//! Two tubes of one radius whose centre lines touch: a ring torus and a cylinder on a tangent
//! of its centre circle (a straight leg on a bend), or two ring tori on parallel axes in one
//! plane whose centre circles touch, outside or inside (two bends in a row). Row PF1571,
//! brep-bench's bull-nose run along a line and on round an arc: the corner's sweep along the
//! line is the cylinder, its sweep round the arc and the tool's own corner at the join are
//! tori, and each pair meets where the pieces join. [`meridian`] answers the pair where their
//! extents meet along the shared meridian alone.
//!
//! # The closed form
//!
//! Let `T` be the point where the centre lines touch, `e1` their common tangent there, `z` the
//! tori's axis direction, and `e0 = z x e1` turned to point out of the more curved line's
//! centre (the torus `A` of larger signed curvature: `1 / R` with its centre behind `T`, the
//! cylinder's `0`, a torus whose centre is ahead `-1 / R`). Both tubes have radius `r`. A point
//! is on a tube where its distance `d` from that tube's centre line (signed, out from the
//! line's centre; across `e0` for the cylinder) has `d^2 + w^2 = r^2`, `w` its height, so
//! on both where `d_A = +- d_B`:
//!
//! - `d_A = -d_B` (measured along `e0`, the same offset): the point lies over the segment of
//!   `e0` through `T` (for two tori, `rho_A + rho_B` or `rho_A - rho_B` is the centres'
//!   distance only on their line), so the meridian circle about `T` in the plane of `e0` and
//!   `z`, where the tubes are tangent (both normals in that plane, square to the circle);
//! - `d_A = d_B` across: a hyperbola's branch (tori outside each other), an ellipse (one
//!   inside the other) or a parabola (the cylinder) about `A`'s centre through `T`, on which
//!   `A`'s offset grows from `0` at `T` (`d_A = (k_A - k_B) t^2 / 4` near it, `t` along
//!   `e1`): a curve on `A`'s tube's half facing `+e0` and `B`'s facing `-e0`, through the
//!   meridian's top and bottom (`d = 0`, nodes), and nowhere else in the meridian's plane but
//!   (an ellipse) its far vertex, `R_B - R_A` out from `A`'s line.
//!
//! # When the meridian is the answer
//!
//! The extents meet along the meridian alone when no point of the second curve but the nodes
//! is in both, which holds when one of these does (each decided from the shapes, before any
//! solve):
//!
//! - `A`'s extent lies in its tube's half facing `-e0`;
//! - `B`'s extent lies in its tube's half facing `+e0`;
//! - the two extents lie on opposite sides of the meridian's plane (a point of the second
//!   curve is in both only in the plane: at the nodes, or at an ellipse's far vertex, ruled
//!   out where `R_B - R_A > r`, the vertex off the tube): the leg carrying the bend's end
//!   meridian straight on, as [`super::spindle::end_cylinder`] reads it for a spindle torus.
//!
//! An extent past a half by the angle `d` lets in the second curve only where it leaves its
//! node, within `2 sqrt(r sin d / (k_A - k_B))` of it; a half so missed is kept while that
//! reach is within the tolerance, where the node stands for the touch (the depth rule of
//! [`super`]). The meridian is clipped to both extents, each torus's tube angles its own sides
//! as the plane sections cut a torus's meridians.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Surface, Torus};

use super::clip::{Axes, Clip, FULL_TURN, Part, Raw, Shape, Side};
use super::section::{Found, clipped};
use super::{Contact, Intersection};

/// `a` over `ae` against `b` over `be` when they are two tubes of one radius whose centre lines
/// touch (module docs), within `tol`, and the extents keep out the second curve: the meridian
/// through the touch point, tangent, clipped to both extents.
///
/// `None` for any other pair, tubes off the touch or of other radii, or extents that may
/// hold the second curve.
pub(super) fn meridian(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    tol: f64,
) -> Option<Closed<Intersection>> {
    let (ta, tb) = (Tube::of(a, ae)?, Tube::of(b, be)?);
    let touch = Touch::of(&ta, &tb, tol)?;
    if !touch.keeps_out(&ta, &tb, tol) {
        return None;
    }
    let clip = Clip::new(Part::of(a, ae)?, Part::of(b, be)?, tol);
    let (m, e0, z, r) = (touch.m, touch.e0, touch.z, touch.small);
    let mut raw = Raw::new(
        Shape::Conic {
            c: m,
            a: e0 * r,
            b: z * r,
            circle: true,
        },
        Contact::Tangent,
    );
    for tube in [&ta, &tb] {
        tube.tube_sides(m, &mut raw);
    }
    let mut found = Found::default();
    found.raws.push(raw);
    Some(clipped(&clip, found, tol))
}

/// One surface of the pair over its extent.
enum Tube<'a> {
    Ring { t: &'a Torus, e: &'a Extent2d },
    Straight { c: &'a Cylinder, e: &'a Extent2d },
}

impl<'a> Tube<'a> {
    fn of(s: &'a Surface, e: &'a Extent2d) -> Option<Self> {
        match s {
            Surface::Torus(t) => Some(Self::Ring { t, e }),
            Surface::Cylinder(c) => Some(Self::Straight { c, e }),
            _ => None,
        }
    }

    fn radius(&self) -> f64 {
        match self {
            Self::Ring { t, .. } => t.minor().mm(),
            Self::Straight { c, .. } => c.radius().mm(),
        }
    }

    /// The torus's own axes (`z` times its sense) and angles over the extent: about the axis
    /// (`u`) and round the tube from the outer equator (`v`), STEP's.
    fn ring(t: &Torus, e: &Extent2d) -> (Axes, [f64; 2], [f64; 2]) {
        let lo = t.to_step(e.min());
        let hi = t.to_step(e.max());
        (Axes::new(t.frame(), t.sense()), [lo.x, hi.x], [lo.y, hi.y])
    }

    /// Whether the extent lies in the tube's half facing `g` at the touch point `m` (`g`
    /// square to the centre line there), past it by at most `slack` radians.
    fn in_half(&self, m: Point3, g: Vec3, slack: f64) -> bool {
        match self {
            Self::Ring { t, e } => {
                let (axes, _, v) = Self::ring(t, e);
                // The outer equator faces `out` at `m`; the inner the other way.
                let out = horizontal(&axes, m - axes.o);
                let centre = if out.dot(g) > 0.0 { 0.0 } else { PI };
                within_half(v, centre, slack)
            }
            Self::Straight { c, e } => {
                let ca = Axes::new(c.frame(), c.sense());
                let [gx, gy, _] = ca.local_vec(g);
                let lo = c.to_step(e.min());
                let hi = c.to_step(e.max());
                within_half([lo.x, hi.x], fmath::atan2(gy, gx), slack)
            }
        }
    }

    /// Whether the extent lies on the side of the plane through `m` square to `e1` that `e1`
    /// times `side` points to, past it by at most `tol` along the surface.
    fn on_side(&self, m: Point3, e1: Vec3, side: f64, tol: f64) -> bool {
        match self {
            Self::Ring { t, e } => {
                let (axes, u, _) = Self::ring(t, e);
                let [mx, my, _] = axes.local_vec(m - axes.o);
                let at = fmath::atan2(my, mx);
                // The way the angle about the axis grows at `m`, against `e1`.
                let ahead = axes.vec([-fmath::sin(at), fmath::cos(at), 0.0]).dot(e1);
                let turn = tol / (t.major().mm() + t.minor().mm());
                within_half(u, at + side * ahead.signum() * FRAC_PI_2, turn)
            }
            Self::Straight { c, e } => {
                let (cs, base) = (c.frame().z().as_vec(), c.frame().origin());
                let lo = c.to_step(e.min()).y;
                let hi = c.to_step(e.max()).y;
                let k = cs.dot(e1) * side;
                // Heights along the axis from `m`, towards `side`.
                let h0 = (base - m).dot(e1) * side;
                let [a, b] = [lo, hi].map(|h| h0 + k * h);
                a.min(b) >= -tol
            }
        }
    }

    /// The torus's tube-angle sides on the meridian about `m`: lines through `m` at the
    /// extent's ends (none for a cylinder or a whole tube).
    fn tube_sides(&self, m: Point3, raw: &mut Raw) {
        let Self::Ring { t, e } = self else {
            return;
        };
        let (axes, _, v) = Self::ring(t, e);
        if v[1] - v[0] >= FULL_TURN {
            return;
        }
        let out = horizontal(&axes, m - axes.o);
        // The meridian's centre `m` is on the torus's centre circle; the tube angle runs from
        // `out` up the frame's own `z`, as the torus's points do.
        let up = t.frame().z().as_vec();
        for psi in v {
            let (sn, cs) = fmath::sin_cos(psi);
            raw.sides.push(Side::through(up * cs - out * sn, m));
        }
    }
}

/// The unit direction of `w`'s part square to the axes' `z` (the zero vector on the axis).
fn horizontal(axes: &Axes, w: Vec3) -> Vec3 {
    let flat = w - axes.z * w.dot(axes.z);
    let l = flat.length();
    if l == 0.0 { flat } else { flat * (1.0 / l) }
}

/// Where the centre lines touch, as the module docs place it.
struct Touch {
    m: Point3,
    e0: Vec3,
    e1: Vec3,
    z: Vec3,
    small: f64,
    /// Which tube is `A` (the first when true).
    a_first: bool,
    /// `k_A - k_B`, above zero.
    bend: f64,
    /// Whether the plane test holds (module docs: not for an ellipse's far vertex on the
    /// tubes).
    plane_ok: bool,
}

impl Touch {
    fn of(ta: &Tube<'_>, tb: &Tube<'_>, tol: f64) -> Option<Self> {
        let small = ta.radius();
        if (tb.radius() - small).abs() > tol {
            return None;
        }
        match (ta, tb) {
            (Tube::Ring { t, .. }, Tube::Straight { c, e })
            | (Tube::Straight { c, e }, Tube::Ring { t, .. }) => {
                let a_first = matches!(ta, Tube::Ring { .. });
                Self::leg(t, c, e, small, a_first, tol)
            }
            (Tube::Ring { t: t0, .. }, Tube::Ring { t: t1, .. }) => Self::bends(t0, t1, small, tol),
            _ => None,
        }
    }

    /// A torus and a cylinder on a tangent of its centre circle.
    fn leg(
        t: &Torus,
        c: &Cylinder,
        ce: &Extent2d,
        small: f64,
        a_first: bool,
        tol: f64,
    ) -> Option<Self> {
        let axes = Axes::new(t.frame(), t.sense());
        let big = t.major().mm();
        let e1 = c.frame().z().as_vec();
        let base = c.frame().origin();
        // The foot of the torus's centre on the cylinder's axis.
        let m = base + e1 * (axes.o - base).dot(e1);
        let w = m - axes.o;
        let reach = w.length();
        if reach == 0.0 {
            return None;
        }
        // The extent's farthest height from `m`, over which a tilt out of the circle's plane
        // carries the axis off it.
        let [lo, hi] = [ce.y_min(), ce.y_max()].map(|v| c.to_step(Point2::new(ce.x_min(), v)).y);
        let h0 = (base - m).dot(e1);
        let far = (h0 + lo).abs().max((h0 + hi).abs()) + small;
        let off = w.dot(axes.z).abs() + e1.dot(axes.z).abs() * far + (reach - big).abs();
        (off <= tol).then(|| Self {
            m,
            e0: w * (1.0 / reach),
            e1,
            z: axes.z,
            small,
            a_first,
            bend: 1.0 / big,
            plane_ok: true,
        })
    }

    /// Two tori on parallel axes, centres level, whose centre circles touch outside or
    /// inside (not one circle).
    fn bends(t0: &Torus, t1: &Torus, small: f64, tol: f64) -> Option<Self> {
        let (x0, x1) = (
            Axes::new(t0.frame(), t0.sense()),
            Axes::new(t1.frame(), t1.sense()),
        );
        let (r0, r1) = (t0.major().mm(), t1.major().mm());
        let z = x0.z;
        let w = x1.o - x0.o;
        let lift = w.dot(z);
        let flat = w - z * lift;
        let d = flat.length();
        if d == 0.0 {
            return None;
        }
        let u = flat * (1.0 / d);
        // Parallel axes: the second's lean, carried over the tubes' reach.
        let lean = z.cross(x1.z).length() * (r0.max(r1) + small);
        let outside = (d - (r0 + r1)).abs();
        let inside = (d - (r0 - r1).abs()).abs();
        let base = lift.abs() + lean;
        if base + outside <= tol {
            // Outside: `A` either; the first, `e0` towards the second's centre.
            return Some(Self {
                m: x0.o + u * r0,
                e0: u,
                e1: z.cross(u),
                z,
                small,
                a_first: true,
                bend: 1.0 / r0 + 1.0 / r1,
                plane_ok: true,
            });
        }
        if base + inside <= tol {
            // Inside: `A` the smaller, `e0` out from both centres (away from the larger's,
            // through the smaller's).
            let a_first = r0 < r1;
            let (small_o, big_o, ra, rb) = if a_first {
                (x0.o, x1.o, r0, r1)
            } else {
                (x1.o, x0.o, r1, r0)
            };
            let e0 = horizontal(&x0, small_o - big_o);
            return Some(Self {
                m: big_o + e0 * rb,
                e0,
                e1: z.cross(e0),
                z,
                small,
                a_first,
                bend: 1.0 / ra - 1.0 / rb,
                plane_ok: rb - ra > small + tol,
            });
        }
        None
    }

    /// Whether the extents keep out the second curve (module docs), a half missed by at most
    /// the angle whose reach along the curve is `tol`.
    fn keeps_out(&self, ta: &Tube<'_>, tb: &Tube<'_>, tol: f64) -> bool {
        let (a, b) = if self.a_first { (ta, tb) } else { (tb, ta) };
        // `2 sqrt(r sin d / (k_A - k_B)) <= tol`.
        let slack = tol * tol * self.bend / (4.0 * self.small);
        let (m, e0, e1) = (self.m, self.e0, self.e1);
        if a.in_half(m, -e0, slack) || b.in_half(m, e0, slack) {
            return true;
        }
        self.plane_ok
            && [1.0, -1.0]
                .into_iter()
                .any(|side: f64| a.on_side(m, e1, side, tol) && b.on_side(m, e1, -side, tol))
    }
}

/// Whether the angles from `range[0]` up to `range[1]` lie in the half turn about `centre`,
/// past it by at most `slack` either way.
fn within_half([a0, a1]: [f64; 2], centre: f64, slack: f64) -> bool {
    let start = (a0 - (centre - FRAC_PI_2 - slack)).rem_euclid(TAU);
    start + (a1 - a0) <= PI + 2.0 * slack
}
