// Written for solidcorex. Apache-2.0.
//! [`Curve2::extent_over`]: the box a plane curve's points over a range actually reach, not
//! an enclosure of them (research 81 §45).
//!
//! [`Curve2::enclose_over`] is an outward-rounded enclosure: certified to hold every point,
//! but loose by its interval arithmetic (a pcurve through a cone's chart inverse overshoots
//! its range by a hundredth of a radian over a quarter of its interval). Where a caller
//! wants the range itself (a face restored to its loops' span), each side is found as the
//! largest value of one coordinate:
//!
//! - **Closed form** for a line and a boost line (their ends: each coordinate is monotone),
//!   a circle and an ellipse: a coordinate is
//!   `o + a cos t + b sin t`, stationary only at `atan2(b, a) + k pi`, so its extremes over
//!   `[lo, hi]` are among the ends and those angles in range.
//! - **Certified search** for every other kind (parabola, hyperbola, NURBS, the angle
//!   pcurves, a curve through a chart): branch and bound on [`Curve2::enclose_jet_over`]. A
//!   cell is dropped when its enclosure lies within `tol` of the best value found at a
//!   point, or when its derivative's enclosure excludes 0 (its largest value is at an end of
//!   the cell, which is evaluated); else it is halved and its middle evaluated.
//!
//! Each side returned is the coordinate of a point of the curve (an end, a stationary
//! angle, a sample), computed in `f64`, and the search proves no point of the range lies
//! more than `tol` beyond it. Where the search cannot prove that within its cell cap or
//! depth, that side is the largest enclosure left (a certified overshoot, never a silent
//! cut); where an enclosure is not finite after every halving, the answer is `None`.

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};

use scx_num::vector3d::Point3;

use crate::curve::{Curve, Curve2};

/// The most halvings of one cell before its enclosure is taken as it is.
const MAX_DEPTH: u32 = 60;
/// The most cells one side's search encloses before the rest are taken as they are.
const MAX_CELLS: u32 = 4096;

impl Curve2 {
    /// The box the curve's points over `[lo, hi]` reach: each side a coordinate of a point
    /// of the curve, within `tol` of the true extreme (closed form for a line, circle and
    /// ellipse; a certified search for the rest, see the module notes). A point when
    /// `lo == hi`. `None` when `lo > hi`, a bound or `tol` is not finite, or an enclosure
    /// stays infinite after every halving.
    #[must_use]
    pub fn extent_over(&self, lo: f64, hi: f64, tol: f64) -> Option<Extent2d> {
        if !(lo.is_finite() && hi.is_finite() && tol.is_finite() && lo <= hi) {
            return None;
        }
        let ends = [self.point(lo), self.point(hi)];
        let mut sides = [0.0; 4];
        let closed = match self {
            // Both coordinates monotone in `t` (the spline's map increases, the other is
            // affine): the ends.
            Self::Line(_) | Self::BoostLine(_) => Some([Vec::new(), Vec::new()]),
            Self::Circle(c) => {
                let r = c.radius().mm();
                Some(stationary(c.frame(), r, r * c.sense().sign(), lo, hi))
            }
            Self::Ellipse(e) => Some(stationary(
                e.frame(),
                e.semi_x().mm(),
                e.semi_y().mm() * e.sense().sign(),
                lo,
                hi,
            )),
            _ => None,
        };
        for (k, side) in sides.iter_mut().enumerate() {
            let (axis, sign) = (k / 2, if k % 2 == 0 { -1.0 } else { 1.0 });
            let f = |p: Point2| sign * if axis == 0 { p.x } else { p.y };
            let mut best = f(ends[0]).max(f(ends[1]));
            *side = match &closed {
                Some(ts) => {
                    for &t in ts.get(axis).into_iter().flatten() {
                        best = best.max(f(self.point(t)));
                    }
                    best
                }
                None if lo == hi => best,
                None => self.search(lo, hi, axis, sign, best, tol.abs())?,
            };
            if !side.is_finite() {
                return None;
            }
        }
        Extent2d::from_bounds(-sides[0], -sides[2], sides[1], sides[3])
    }

    /// The largest value of `sign` times coordinate `axis` over `[lo, hi]`, `best` the
    /// largest at a point so far: see the module notes.
    fn search(
        &self,
        lo: f64,
        hi: f64,
        axis: usize,
        sign: f64,
        mut best: f64,
        tol: f64,
    ) -> Option<f64> {
        let at = |t: f64| {
            let p = self.point(t);
            sign * if axis == 0 { p.x } else { p.y }
        };
        let pick = |p: Point2<Ivl>| signed(if axis == 0 { p.x } else { p.y }, sign);
        let pick_d = |d: Vec2<Ivl>| if axis == 0 { d.x } else { d.y };
        let mut over = f64::NEG_INFINITY;
        let mut cells = 0u32;
        let mut stack = vec![(lo, hi, 0u32)];
        while let Some((a, b, depth)) = stack.pop() {
            cells += 1;
            let j = self.enclose_jet_over(a, b);
            let e = pick(j.point);
            let finite = e.is_finite();
            if finite && e.hi <= best + tol {
                continue;
            }
            let m = 0.5 * (a + b);
            let can_split = depth < MAX_DEPTH && a < m && m < b;
            if finite {
                let d = pick_d(j.d[0]);
                if d.is_finite() && (d.lo > 0.0 || d.hi < 0.0) {
                    best = best.max(at(a)).max(at(b));
                    continue;
                }
                if !can_split || cells >= MAX_CELLS {
                    over = over.max(e.hi);
                    continue;
                }
            } else if !can_split {
                return None;
            }
            best = best.max(at(m));
            stack.push((m, b, depth + 1));
            stack.push((a, m, depth + 1));
        }
        Some(best.max(over))
    }
}

/// `v` or `-v` as `sign` says (exact).
fn signed(v: Ivl, sign: f64) -> Ivl {
    if sign < 0.0 {
        Ivl::new(-v.hi, -v.lo)
    } else {
        v
    }
}

/// The angles in `[lo, hi]` where each coordinate of `o + x a cos t + y b sin t` is
/// stationary (`x`, `y` the frame's axes): `atan2(b y_i, a x_i) + k pi`. A coordinate that
/// is constant has none. A range of a turn or more takes the two angles of one turn (their
/// values repeat).
fn stationary(f: &scx_num::frame::Frame2, a: f64, b: f64, lo: f64, hi: f64) -> [Vec<f64>; 2] {
    let (x, y) = (f.x().as_vec(), f.y().as_vec());
    [
        angles(a * x.x, b * y.x, lo, hi),
        angles(a * x.y, b * y.y, lo, hi),
    ]
}

/// The angles in `[lo, hi]` where `p cos t + q sin t` is stationary: `atan2(q, p) + k pi`
/// (none when both are 0; the two of one turn for a range of a turn or more).
fn angles(p: f64, q: f64, lo: f64, hi: f64) -> Vec<f64> {
    let pi = core::f64::consts::PI;
    if p == 0.0 && q == 0.0 {
        return Vec::new();
    }
    let t0 = fmath::atan2(q, p);
    if hi - lo >= 2.0 * pi {
        return vec![t0, t0 + pi];
    }
    let first = ((lo - t0) / pi).ceil();
    let last = ((hi - t0) / pi).floor();
    let mut out = Vec::new();
    let mut k = first;
    while k <= last && out.len() < 3 {
        out.push(t0 + k * pi);
        k += 1.0;
    }
    out
}

impl Curve {
    /// [`Curve::enclose_over`], tight for a circle or an ellipse: each coordinate,
    /// `o + a x_i cos t + b y_i sin t`, is enclosed over `[lo, hi]` by its enclosures at the
    /// ends and at its stationary angles in range ([`angles`]), where its extremes lie. The
    /// interval arithmetic of `enclose_over` takes `cos t` and `sin t` apart, so its box of
    /// an arc that is not along the axes reaches past the arc (a quarter ellipse at 45
    /// degrees by about a fifth of its radius).
    ///
    /// Certified to rounding: each candidate is the interval point at that angle. A
    /// stationary angle off by the rounding of `atan2` (or one taken as just outside the
    /// range, the true one being within that rounding of an end) moves the coordinate by
    /// the square of that rounding times the radius, far below the enclosures' own outward
    /// rounding. Any other curve, or a range that is not finite and in order, takes
    /// `enclose_over`.
    #[must_use]
    pub fn enclose_tight_over(&self, lo: f64, hi: f64) -> Point3<Ivl> {
        let (frame, a, b) = match self {
            Self::Circle(c) => {
                let r = c.radius().mm();
                (c.frame(), r, r * c.sense().sign())
            }
            Self::Ellipse(e) => (
                e.frame(),
                e.semi_x().mm(),
                e.semi_y().mm() * e.sense().sign(),
            ),
            _ => return self.enclose_over(lo, hi),
        };
        if !(lo.is_finite() && hi.is_finite() && lo < hi) {
            return self.enclose_over(lo, hi);
        }
        let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
        let at = |t: f64| self.point_over(Ivl::new(t, t));
        let (pl, ph) = (at(lo), at(hi));
        let axis = |cx: f64, cy: f64, of: fn(Point3<Ivl>) -> Ivl| {
            angles(a * cx, b * cy, lo, hi)
                .into_iter()
                .fold(of(pl).hull(of(ph)), |v, t| v.hull(of(at(t))))
        };
        Point3::new(
            axis(x.x, y.x, |p| p.x),
            axis(x.y, y.y, |p| p.y),
            axis(x.z, y.z, |p| p.z),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame2, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use crate::conic::Ellipse2;
    use crate::line::Line2;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * (1.0 + b.abs())
    }

    #[test]
    fn a_line_reaches_its_ends() {
        let l = Curve2::Line(Line2::new(Point2::new(1.0, 2.0), Vec2::new(3.0, -1.0)).unwrap());
        let e = l.extent_over(-1.0, 2.0, 1e-12).unwrap();
        let (a, b) = (l.point(-1.0), l.point(2.0));
        assert_eq!((e.min().x, e.max().x), (a.x.min(b.x), a.x.max(b.x)));
        assert_eq!((e.min().y, e.max().y), (a.y.min(b.y), a.y.max(b.y)));
    }

    #[test]
    fn a_tilted_ellipse_reaches_its_closed_form_span() {
        // Semi-axes 3 and 1, the x axis at 30 degrees: the full ellipse spans
        // ±sqrt(9 cos² + sin²) in x and ±sqrt(9 sin² + cos²) in y about the centre.
        let (s, c) = (0.5, 0.75_f64.sqrt());
        let frame = Frame2::new(Point2::new(2.0, -1.0), Vec2::new(c, s)).unwrap();
        let el = Curve2::Ellipse(
            Ellipse2::new(
                frame,
                Length::from_mm(3.0),
                Length::from_mm(1.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let hx = (9.0 * c * c + s * s).sqrt();
        let hy = (9.0 * s * s + c * c).sqrt();
        let e = el
            .extent_over(0.0, 2.0 * core::f64::consts::PI, 1e-12)
            .unwrap();
        assert!(
            close(e.min().x, 2.0 - hx) && close(e.max().x, 2.0 + hx),
            "{e:?}"
        );
        assert!(
            close(e.min().y, -1.0 - hy) && close(e.max().y, -1.0 + hy),
            "{e:?}"
        );
        // Against the enclosure: the interval form overshoots, the extent does not.
        let loose = el.enclose_over(0.0, 2.0 * core::f64::consts::PI);
        assert!(loose.x.hi > e.max().x + 0.1);
    }

    #[test]
    fn a_quadratic_nurbs_reaches_its_apex() {
        // (0,0), (1,2), (2,0): y(t) = 4 t (1 - t), largest 1 at t = 1/2; x runs 0..2.
        let n = NurbsCurve::<2>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [1.0, 2.0], [2.0, 0.0]],
            None,
        )
        .unwrap();
        let curve = Curve2::from(n);
        let e = curve.extent_over(0.0, 1.0, 1e-12).unwrap();
        assert!(close(e.max().y, 1.0) && e.max().y <= 1.0 + 1e-15, "{e:?}");
        assert_eq!((e.min().x, e.max().x, e.min().y), (0.0, 2.0, 0.0));
        // Over [0.6, 1]: y falls from 0.96, x rises from 1.2.
        let e = curve.extent_over(0.6, 1.0, 1e-12).unwrap();
        assert!(close(e.max().y, 0.96) && close(e.min().x, 1.2), "{e:?}");
    }
    #[test]
    fn a_turned_ellipse_arc_is_enclosed_by_its_extremes() {
        // The run-on spoke of fillet1019's top round (feature_executive single_face_fillet1019_8):
        // a plane's section of a cylinder, its axes at 45 degrees, over about 85 degrees.
        use crate::conic::Ellipse;
        use scx_num::frame::Frame;
        use scx_num::vector3d::Vec3;
        let frame = Frame::new(
            Point3::new(-18.078383171721395, -18.078383171721345, 25.4),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(1.0, 1.0, 0.0),
        )
        .unwrap();
        let el = Curve::Ellipse(
            Ellipse::new(
                frame,
                Length::from_mm(5.118735987807752),
                Length::from_mm(5.08),
                Sense::Forward,
            )
            .unwrap(),
        );
        let (lo, hi) = (2.4396640343374716, 3.9231927187139677);
        let tight = el.enclose_tight_over(lo, hi);
        let mut least = [f64::INFINITY; 3];
        let mut most = [f64::NEG_INFINITY; 3];
        let n = 20_000;
        for i in 0..=n {
            let p = el.point(lo + (hi - lo) * f64::from(i) / f64::from(n));
            for (k, (v, b)) in [(p.x, tight.x), (p.y, tight.y), (p.z, tight.z)]
                .into_iter()
                .enumerate()
            {
                assert!(b.lo <= v && v <= b.hi, "{k} {v} {b:?}");
                least[k] = least[k].min(v);
                most[k] = most[k].max(v);
            }
        }
        // Tight to the sampled extremes (the samples come within 1e-6 of a smooth extreme).
        for (k, b) in [tight.x, tight.y, tight.z].into_iter().enumerate() {
            assert!(
                least[k] - b.lo <= 1e-6 && b.hi - most[k] <= 1e-6,
                "{k} {b:?}"
            );
        }
        // The interval form takes cos and sin apart and reaches a fifth of the radius past it.
        let loose = el.enclose_over(lo, hi);
        assert!(loose.x.lo < tight.x.lo - 0.5, "{loose:?} {tight:?}");
    }
}
