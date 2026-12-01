// Written for solidcorex. Apache-2.0.
//! A rail run's closing piece at a tangent end (research 80, `BL52c`).
//!
//! Where an edge ends at a point where its two faces meet tangentially, the station's
//! system turns singular: the two offset surfaces touch there, their intersection crosses
//! itself, and Krawczyk's test stops proving boxes a little short of the end (2e-7 on the
//! tee calls, 4e-5 on the peg calls; research 80, `BL52b`). No forward certificate can
//! cover that last gap from floating-point data: the end is a root of six equations in five
//! unknowns (the feet, the spine parameter), so its exactness is not provable, and on a
//! perturbed model the crossing is an avoided one whose branch through the gap is not
//! defined to within the model's own error.
//!
//! The closing piece is certified the other way round, by its backward error. It runs
//! straight in each support's parameters from the last certified knot's feet to the end's
//! feet, the spine parameter straight from the knot's to the end's. Every pair of feet on it
//! is a pair of points on the supports; the ball of the round's size about either offset
//! point `v_k = f_k + r_k m_k` is tangent to its own support at `f_k`. The piece is proved to
//! keep `|v_1 - v_2|` at most `gap` everywhere along it, by the station's system in the
//! centred form along the chord over cells of its parameter, each cut in halves while its
//! bound is above the tolerance (the form keeps that both feet move with the one chord
//! parameter; a box's own enclosure would bound only by the cell's width). So the ball about
//! the offset points' middle stands
//! within `gap / 2` of tangent to both supports at every station of the piece: the piece is
//! a round within `gap / 2`, whichever branch the exact system would take through the gap.

use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;

use super::Blend;
use super::rail::{RailError, RailKnot};
use super::station::{self, Miss};

/// How many times a piece of the chord is cut in half before its bound stands: at most
/// `2^CUTS` cells.
const CUTS: u32 = 6;

/// A rail run's closing piece at a tangent end ([`Blend::tangent_close`]): both rails
/// straight in their supports' parameters from a certified knot's feet to the end's, with a
/// certified bound on how far its balls stand from tangent to both supports.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TangentClose {
    t: [f64; 2],
    from: [Point2; 2],
    to: [Point2; 2],
    gap: f64,
}

impl TangentClose {
    /// The piece's spine parameters: the knot's, then the end's.
    #[must_use]
    pub const fn t(&self) -> [f64; 2] {
        self.t
    }

    /// The feet's parameters at the knot, on each support.
    #[must_use]
    pub const fn from(&self) -> [Point2; 2] {
        self.from
    }

    /// The feet's parameters at the end, on each support.
    #[must_use]
    pub const fn to(&self) -> [Point2; 2] {
        self.to
    }

    /// The rails' points at the spine parameter `t` (straight between the ends; past them,
    /// the line's extension).
    #[must_use]
    pub fn at(&self, t: f64) -> [Point2; 2] {
        let [t0, t1] = self.t;
        let s = (t - t0) / (t1 - t0);
        let lerp = |a: Point2, b: Point2| a + (b - a) * s;
        let [a0, a1] = self.from;
        let [b0, b1] = self.to;
        [lerp(a0, b0), lerp(a1, b1)]
    }

    /// A certified upper bound, at every point of the piece, on the distance between the two
    /// offset points `f_k + r_k m_k` of its feet: the ball about their middle stands within
    /// half of it of tangent to each support.
    #[must_use]
    pub const fn gap(&self) -> f64 {
        self.gap
    }
}

impl Blend {
    /// The closing piece from the certified knot `from` to the spine parameter `t_end`,
    /// where the feet's parameters are `end` (the edge's end point on each support), proved
    /// to hold its balls within `tol / 2` of tangent to both supports ([`TangentClose`], the
    /// module docs of research 80 `BL52c`).
    ///
    /// # Errors
    ///
    /// [`RailError::Order`] where `t_end` or `end` is not finite, or `t_end` is the knot's;
    /// [`RailError::KnotLine`] where a cell of the piece cut [`CUTS`] times still leaves a
    /// NURBS support's home piece; [`RailError::Open`] where a cell cut as often still
    /// encloses an offset gap above `tol` (or none at all).
    pub fn tangent_close(
        &self,
        from: &RailKnot,
        t_end: f64,
        end: [Point2; 2],
        tol: f64,
    ) -> Result<TangentClose, RailError> {
        let t0 = from.t();
        let a = from.x();
        let [e0, e1] = end;
        let b = [e0.x, e0.y, e1.x, e1.y];
        let span = [t0.min(t_end), t0.max(t_end)];
        if !(t_end.is_finite() && b.iter().all(|v| v.is_finite()) && t_end != t0) {
            return Err(RailError::Order { t: span });
        }
        let along = |p: f64, q: f64, s: Ivl| Ivl::from(p) + s * (Ivl::from(q) - Ivl::from(p));
        let mut worst = 0.0_f64;
        let mut cells = vec![(0.0_f64, 1.0_f64, 0_u32)];
        while let Some((s0, s1, depth)) = cells.pop() {
            let s = Ivl::new(s0, s1);
            let ts = along(t0, t_end, s);
            let y: [Ivl; 4] = core::array::from_fn(|i| {
                along(
                    a.get(i).copied().unwrap_or(f64::NAN),
                    b.get(i).copied().unwrap_or(f64::NAN),
                    s,
                )
            });
            let sm = 0.5 * (s0 + s1);
            let mid: [Ivl; 4] = core::array::from_fn(|i| {
                along(
                    a.get(i).copied().unwrap_or(f64::NAN),
                    b.get(i).copied().unwrap_or(f64::NAN),
                    Ivl::from(sm),
                )
            });
            let d: [Ivl; 4] = core::array::from_fn(|i| {
                let at = |v: &[f64; 4]| Ivl::from(v.get(i).copied().unwrap_or(f64::NAN));
                at(&b) - at(&a)
            });
            let steps = s - Ivl::from(sm);
            match station::gap_along(self, ts, y.map(Ivl::mid), mid, y, d, steps) {
                Ok(g) if g <= tol => worst = worst.max(g),
                fail if depth < CUTS => {
                    let _ = fail;
                    let m = 0.5 * (s0 + s1);
                    cells.push((m, s1, depth + 1));
                    cells.push((s0, m, depth + 1));
                }
                Err(Miss::KnotLine) => return Err(RailError::KnotLine { t: span }),
                Err(Miss::NoBox) => {
                    return Err(RailError::Open {
                        t: span,
                        gap: f64::INFINITY,
                    });
                }
                Ok(g) => return Err(RailError::Open { t: span, gap: g }),
            }
        }
        Ok(TangentClose {
            t: [t0, t_end],
            from: from.station().uv(),
            to: end,
            gap: worst,
        })
    }
}

#[cfg(test)]
mod tests;
