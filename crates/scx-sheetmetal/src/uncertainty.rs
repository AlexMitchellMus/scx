// Written for solidcorex. Apache-2.0.
//! How far a face laid edge to edge against another may lie from where it truly lies (ported
//! from the pin's `develop/rigid.rs`, its `Uncertainty`, `l1` and `Rigid2::curve2`), and a
//! pcurve moved by a [`Rigid2`].
//!
//! | pin (`develop/rigid.rs`) | here |
//! |---|---|
//! | `Uncertainty { anchor, offset, lever }`, `NONE`, `at`, `laid` | [`Uncertainty`], [`Uncertainty::laid`] refusing with [`LaidRefusal`] |
//! | `l1` | `l1` |
//! | `Rigid2::curve2(&Curve2) -> Curve2` | [`moved_pcurve`]`(&Rigid2, &NurbsCurve<2>) -> Option<NurbsCurve<2>>` |
//! | `Rigid2::shifted(by)` (the pure shift), `shift` | `Rigid2::IDENTITY.`[`shifted`](Rigid2::shifted)`(by)`, [`Rigid2::shift`] (scx-num) |
//! | `Rigid2::cos`, `sin` (getters) | not needed: [`Rigid2::vector`] turns a vector, [`Rigid2::angle`] reads the turn |
//!
//! References: N. J. Higham, *Accuracy and Stability of Numerical Algorithms* (2002), §3.1
//! (`γ_n`).

use core::fmt;

use scx_num::certified::gamma;
use scx_num::motion2::Rigid2;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::NurbsCurve;

/// The sum of the magnitudes of a point's coordinates.
pub(crate) fn l1(p: Point2) -> f64 {
    p.x.abs() + p.y.abs()
}

/// The distance between two points.
fn dist(a: Point2, b: Point2) -> f64 {
    Vec2::new(b.x - a.x, b.y - a.y).length()
}

/// How far a laid face may lie from where it truly lies, relative to the first face laid: at a
/// flat point `q`, at most `offset + lever·|q − anchor|`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Uncertainty {
    /// The point the lever acts from.
    pub anchor: Point2,
    /// The bound at the anchor.
    pub offset: f64,
    /// The bound's growth per unit of distance from the anchor.
    pub lever: f64,
}

/// Why a face is not laid against another.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LaidRefusal {
    /// An end or a bound is not finite (or a bound below 0), or an edge's length overflows.
    NotFinite,
    /// An edge's ends coincide.
    EdgeNoLength,
}

impl fmt::Display for LaidRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotFinite => "an end or a bound of the laid edges is not finite",
            Self::EdgeNoLength => "a laid edge's ends coincide",
        })
    }
}

impl core::error::Error for LaidRefusal {}

impl Uncertainty {
    /// The first face's: exact.
    pub const NONE: Self = Self {
        anchor: Point2::ORIGIN,
        offset: 0.0,
        lever: 0.0,
    };

    /// The bound at `q`, its own rounding included.
    #[must_use]
    pub fn at(&self, q: Point2) -> f64 {
        // The difference, the length's (at most three), the product and the sum.
        (self.offset + self.lever * dist(self.anchor, q)) * (1.0 + gamma(6))
    }

    /// The uncertainty of a face laid by the motion that takes its edge's ends `from` onto the
    /// laid-against image's ends `to` (placed), against a face of uncertainty `self`; `to` with
    /// their bounds `to_bounds`, `from` with `from_bounds`.
    ///
    /// The laid motion and the true one differ at `q` by `|a0 − T0| + |b0 − S0| + ‖R − R*‖·|q −
    /// A|` (true ends `T`, `S`). A chord of length `l` whose ends move by `e0`, `e1` turns its
    /// unit direction by at most `2(e0 + e1)/l`, and turns compose by the triangle inequality,
    /// so the laid-against face's own lever adds. The rounding is the unit vectors, the cosine
    /// and sine, the differences (as a chord perturbation) and the shift.
    ///
    /// # Errors
    /// [`LaidRefusal::EdgeNoLength`] for an edge whose ends coincide;
    /// [`LaidRefusal::NotFinite`] for an end or bound that is not finite, or an edge whose
    /// length overflows.
    pub fn laid(
        &self,
        from: [Point2; 2],
        from_bounds: [f64; 2],
        to: [Point2; 2],
        to_bounds: [f64; 2],
    ) -> Result<Self, LaidRefusal> {
        let ends = [from[0], from[1], to[0], to[1]];
        let bounds = [from_bounds[0], from_bounds[1], to_bounds[0], to_bounds[1]];
        if !(ends.iter().all(|p| p.x.is_finite() && p.y.is_finite())
            && bounds.iter().all(|b| *b >= 0.0 && b.is_finite())
            && self.at(to[0]).is_finite())
        {
            return Err(LaidRefusal::NotFinite);
        }
        let lf = dist(from[0], from[1]);
        let lt = dist(to[0], to[1]);
        if !(lf.is_finite() && lt.is_finite()) {
            return Err(LaidRefusal::NotFinite);
        }
        if !(lf > 0.0 && lt > 0.0) {
            return Err(LaidRefusal::EdgeNoLength);
        }
        let [a, _] = to;
        let lever = self.lever
            + 2.0 * (to_bounds[0] + to_bounds[1]) / lt
            + 2.0 * (from_bounds[0] + from_bounds[1]) / lf
            + 2.0 * gamma(9)
            + 2.0 * gamma(1) * ((l1(from[0]) + l1(from[1])) / lf + (l1(to[0]) + l1(to[1])) / lt);
        let offset = self.at(a) + to_bounds[0] + from_bounds[0] + gamma(3) * (l1(a) + l1(from[0]));
        Ok(Self {
            anchor: a,
            offset,
            lever,
        })
    }
}

/// The pcurve moved by `m` through its control points: the knots kept, and a rational pcurve's
/// weights kept (the motion is affine, so the weighted controls move by the same map, the
/// shift scaled by each weight). `None` where a moved control overflows (the pin's `curve2`
/// does not check).
#[must_use]
pub fn moved_pcurve(m: &Rigid2, c: &NurbsCurve<2>) -> Option<NurbsCurve<2>> {
    let kv = c.knot_vector().clone();
    if let (Some(wp), Some(w)) = (c.weighted_points(), c.weights()) {
        let s = m.shift();
        let moved = wp
            .iter()
            .zip(w)
            .map(|(&[x, y], &wi)| {
                let t = m.vector(Vec2::new(x, y));
                [t.x + s.x * wi, t.y + s.y * wi]
            })
            .collect();
        NurbsCurve::from_homogeneous(kv, moved, w.to_vec()).ok()
    } else {
        let moved = c
            .points()
            .iter()
            .map(|&[x, y]| {
                let p = m.point(Point2::new(x, y));
                [p.x, p.y]
            })
            .collect();
        NurbsCurve::new(kv, moved, None).ok()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::FRAC_1_SQRT_2;
    use scx_nurbs::{Approach, KnotVector};

    /// The motion of the tests: a turn of 0.7 rad then a shift of (3, -2).
    fn motion() -> Rigid2 {
        Rigid2::new(0.7, Vec2::new(3.0, -2.0)).unwrap()
    }

    /// A rational pcurve moves by its weighted controls, a polynomial one by its points: each
    /// moved curve is the motion of the curve.
    #[test]
    fn a_rational_pcurve_moves_by_its_weighted_controls() {
        let m = motion();
        let h = FRAC_1_SQRT_2;
        let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let rational = NurbsCurve::from_homogeneous(
            kv.clone(),
            vec![[1.0, 0.0], [h, h], [0.0, 1.0]],
            vec![1.0, h, 1.0],
        )
        .unwrap();
        let polynomial = NurbsCurve::new(kv, vec![[1.0, 0.0], [h, h], [0.0, 1.0]], None).unwrap();
        for c in [rational, polynomial] {
            let moved = moved_pcurve(&m, &c).unwrap();
            assert_eq!(moved.knots(), c.knots());
            assert_eq!(moved.weights(), c.weights());
            for i in 0..=8 {
                let t = f64::from(i) / 8.0;
                let [sx, sy] = c.point(t, Approach::Below).unwrap();
                let [gx, gy] = moved.point(t, Approach::Below).unwrap();
                let want = m.point(Point2::new(sx, sy));
                let off = dist(Point2::new(gx, gy), want);
                assert!(off <= 1e-12 * l1(want).max(1.0), "{t}: {off}");
            }
        }
    }

    /// A face laid where its edge is longer than its partner's by the two bounds lies within
    /// the uncertainty at the far end, which the per-end allowance alone did not cover.
    #[test]
    fn a_laid_face_is_within_its_uncertainty_where_its_lengths_differ() {
        let to = [Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)];
        let to_bounds = [5e-7, 1e-12];
        let from = [Point2::new(5.0, 5.0), Point2::new(5.0, 15.0 + 1e-6)];
        let from_bounds = [5e-7, 1e-12];
        let dir = |e: [Point2; 2]| Vec2::new(e[1].x - e[0].x, e[1].y - e[0].y);
        let m = Rigid2::onto(from[0], dir(from), to[0], dir(to)).unwrap();
        let u = Uncertainty::NONE
            .laid(from, from_bounds, to, to_bounds)
            .unwrap();
        let gap = dist(m.point(from[1]), to[1]);
        assert!(gap <= to_bounds[1] + from_bounds[1] + u.at(to[1]), "{gap}");
        assert!(gap > to_bounds[1] + from_bounds[1], "{gap}");
    }

    /// The bound grows with the distance from its anchor; a zero-length edge cannot be laid, nor
    /// a bound below 0.
    #[test]
    fn an_uncertainty_grows_with_its_lever() {
        let u = Uncertainty {
            anchor: Point2::ORIGIN,
            offset: 1e-9,
            lever: 1e-6,
        };
        assert!((u.at(Point2::new(3.0, 4.0)) - (1e-9 + 5e-6)).abs() <= 1e-20);
        assert!(u.at(Point2::ORIGIN) >= 1e-9);
        let one = [Point2::new(1.0, 1.0); 2];
        let to = [Point2::ORIGIN, Point2::new(1.0, 0.0)];
        assert_eq!(
            Uncertainty::NONE.laid(one, [0.0; 2], to, [0.0; 2]),
            Err(LaidRefusal::EdgeNoLength)
        );
        assert_eq!(
            Uncertainty::NONE.laid(to, [-1.0, 0.0], to, [0.0; 2]),
            Err(LaidRefusal::NotFinite)
        );
    }
}
