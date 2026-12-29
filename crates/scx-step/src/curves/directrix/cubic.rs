// Written for solidcorex. Apache-2.0.
//! One polynomial Bézier span, in the direction in which the file uses it.

use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::taylor_model::Tm;
use scx_num::vector3d::Vec3;

use super::CurvePiece;

pub(crate) struct Cubic {
    points: [Vec3; 4],
    knots: [f64; 2],
    trim: [f64; 2],
}

impl Cubic {
    pub(crate) fn of(piece: &CurvePiece) -> Option<Self> {
        let Curve::Nurbs(n) = &piece.curve else {
            return None;
        };
        if n.degree() != 3
            || n.points().len() != 4
            || !n.knot_vector().is_clamped()
            || n.weights()
                .is_some_and(|w| w.windows(2).any(|p| matches!(p, [a, b] if a != b)))
        {
            return None;
        }
        let points: [[f64; 3]; 4] = n.points().try_into().ok()?;
        Some(Self {
            points: points.map(Vec3::from_array),
            knots: [n.domain().min(), n.domain().max()],
            trim: [piece.range.min(), piece.range.max()],
        })
    }

    /// Position and first two derivatives on [0,1] of the *cut*. Do the
    /// change of parameter in the same arithmetic as the evaluation, so
    /// even the rounding of an interior cut is included in a wall proof.
    pub(crate) fn jet<T: Ring>(&self, t: T) -> [Vec3<T>; 3] {
        let [a, b] = self.knots.map(T::lift);
        let [lo, hi] = self.trim.map(T::lift);
        let step = (hi - lo) / (b - a);
        let u = (lo - a) / (b - a) + t * step;
        let [p, q, r, s] = self.points.map(|p| p.map(T::lift));
        let (x, y, z) = (q - p, r - q, s - r);
        let (v, w) = (y - x, z - y);
        let d = w - v;
        let point = p + (x * T::lift(3.) + (v * T::lift(3.) + d * u) * u) * u;
        let speed = (x + (v * T::lift(2.) + d * u) * u) * (T::lift(3.) * step);
        let acceleration = (v + d * u) * (T::lift(6.) * step * step);
        [point, speed, acceleration]
    }

    /// The least speed over the cut, per unit of the curve's own parameter: 0 where it is not
    /// known to be more, as at a cusp.
    pub(crate) fn slowest(&self) -> f64 {
        let mut least = f64::INFINITY;
        for i in 0..64 {
            let t = Tm::from_points(&[(f64::from(i) + 0.5) / 64., 1. / 128.]);
            let [_, v, _] = self.jet(t);
            least = least.min(v.dot(v).range().lo);
        }
        let [lo, hi] = self.trim.map(Ivl::from);
        let own = Ivl::from(least.max(0.)).sqrt() / (hi - lo);
        if own.is_finite() { own.lo.max(0.) } else { 0. }
    }

    /// How far (mm) any point of the disc of `radius` goes at most over so much (`part`, 1 for all)
    /// of the cut at either end of it, or as much past that end, where it may run faster.
    ///
    /// A rim point travels at most |C'| + r |T'| per unit parameter,
    /// where T is the unit tangent. A stationary point can prevent a cut.
    pub(super) fn reach(&self, part: f64, radius: f64) -> Option<f64> {
        if part == 0. {
            return Some(0.);
        }
        let (from, all) = (Ivl::from(-part), Ivl::from(1.) + Ivl::from(2. * part));
        let mut most = 0.0_f64;
        for i in 0..16 {
            let t = from + Ivl::new(f64::from(i) / 16., f64::from(i + 1) / 16.) * all;
            let [_, v, a] = self.jet(t);
            let speed = v.norm();
            if speed.lo <= 0. {
                return None;
            }
            let by = (speed + Ivl::from(radius) * a.norm() / speed) * Ivl::from(part);
            if !by.is_finite() {
                return None;
            }
            most = most.max(by.hi);
        }
        Some(most)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// C(t) = (12t - 4t³, 12t², 0), of speed 12(1 + t²): past its end it runs faster than anywhere
    /// on it, and an end that a file puts there is that far off.
    #[test]
    fn a_reach_past_an_end_is_no_less_than_the_way_there() {
        let path = Cubic {
            points: [[0., 0.], [4., 0.], [8., 4.], [8., 12.]].map(|[x, y]| Vec3::new(x, y, 0.)),
            knots: [0., 1.],
            trim: [0., 1.],
        };
        assert!((11.5..=12.).contains(&path.slowest()), "{}", path.slowest());
        for part in [1e-6, 0.01, 0.25, 1.] {
            for (at, to) in [(0., -part), (0., part), (1., 1. - part), (1., 1. + part)] {
                let [p, _, _] = path.jet::<f64>(at);
                let [q, _, _] = path.jet::<f64>(to);
                let by = path.reach(part, 0.).unwrap();
                assert!(by >= (q - p).length(), "{part} {at} {to}: {by}");
            }
        }
    }
}
