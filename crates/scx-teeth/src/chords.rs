// Written for solidcorex. Apache-2.0.
//! The point view of a piece and of an outline (TE6): chains of points whose chords are
//! certified within an aim of the exact piece.
//!
//! The pin sampled every piece to points inside the outline (`outline::sampled`: 8 pieces
//! halved to a tolerance, arcs in up to 64 chords, `MAX_CURVE_POINTS` and `MAX_OUTLINE_POINTS`
//! caps). The outline is exact now and this is a view of it, on a [`Budget`] and a [`Stop`], with
//! a bound proved, not sampled.
//!
//! # The certificates
//!
//! - **A line** is its two ends; bound 0.
//! - **An arc** about `c` of radius `r` and sweep `w` in `n` chords, each at most `pi/2` of
//!   turn, has every point within `r (1 - cos(w/2n)) <= r (w/2n)^2 / 2` of its chord. `n` is the
//!   least count that holds that under the aim less the rounding margin (`16 eps` of the
//!   coordinate scale: the angles, the sines and the sums), counted on the budget before any point
//!   is made. The ends are the segment's own points.
//! - **A curve** is halved in its parameter, from its whole domain (and at its breaks), until
//!   every interval's chord bound `h^2/8 sup |C''|` (the second derivative from interval jets
//!   over the interval) plus the worse of its two vertices' distance from the true curve
//!   (each vertex is `f64`, its distance from the interval enclosure of the true point) is
//!   within the aim. A chord between the doubles is within that of the true chord, which is
//!   within `h^2/8 sup |C''|` of the curve. The vertices are points of the curve; two pieces that
//!   meet share their ends' doubles when the evaluations agree.
//!
//! The vertices of a tooth turned to tooth `k` are rotated by [`Outline::turn`]; that adds
//! `16 eps` of the largest radius to the bound.

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::{Jet2, norm};
use scx_num::vector2d::Point2;
use scx_nurbs::fit::CurveFn;
use scx_planar::Segment;

use crate::error::{lengths, listed};
use crate::outline::{Outline, Piece};
use crate::spline::on_run;
use crate::view::ViewError;

/// `16 eps` of `scale`: the rounding of a chain of angle, sine and sum operations on points of
/// that size.
fn rounding(scale: f64) -> f64 {
    16.0 * f64::EPSILON * scale
}

/// A chain of points, in order, and a bound.
#[derive(Clone, Debug, PartialEq)]
pub struct Chain {
    points: Vec<Point2>,
    bound: f64,
}

impl Chain {
    /// The points, from the start of the piece to its end.
    #[must_use]
    pub fn points(&self) -> &[Point2] {
        &self.points
    }

    /// An upper bound, every rounding counted, of the distance from any point of any chord to
    /// the exact piece.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }
}

fn check_aim(aim: f64) -> Result<(), ViewError> {
    if aim.is_finite() && aim > 0.0 {
        Ok(())
    } else {
        Err(ViewError::Aim { value: aim })
    }
}

impl Piece {
    /// The piece as a chain of points whose chords are within `aim` of it (the module docs
    /// give the certificates); the chain's [`bound`](Chain::bound) is at most `aim`.
    ///
    /// # Errors
    /// [`ViewError::Aim`] for an aim not above zero; [`ViewError::AimTooFine`] where the
    /// rounding alone passes it; [`ViewError::NoRoom`] where an interval cannot be halved;
    /// [`ViewError::NotDrawable`] for a segment that is not a line, an arc or a circle;
    /// [`ViewError::Exhausted`] and [`ViewError::Stopped`].
    pub fn sampled(&self, aim: f64, budget: &mut Budget, stop: &Stop) -> Result<Chain, ViewError> {
        check_aim(aim)?;
        match self {
            Self::Segment(s) => segment_chain(s, aim, budget, stop),
            _ => on_run!(self, Err(ViewError::NotDrawable), |run| curve_chain(
                &run, aim, budget, stop
            )),
        }
    }
}

/// A line's, an arc's or a circle's chain.
fn segment_chain(
    s: &Segment,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Chain, ViewError> {
    stop.check()?;
    let (centre, sense, circle) = match *s {
        Segment::Line { start, end } => {
            return Ok(Chain {
                points: vec![start, end],
                bound: 0.0,
            });
        }
        Segment::Arc { centre, sense, .. } => (centre, sense, false),
        Segment::Circle { centre, sense, .. } => (centre, sense, true),
        _ => return Err(ViewError::NotDrawable),
    };
    let (start, end) = (s.start(), s.end());
    let (vs, ve) = (
        [start.x - centre.x, start.y - centre.y],
        [end.x - centre.x, end.y - centre.y],
    );
    let r = fmath::hypot(vs[0], vs[1]);
    let r_end = fmath::hypot(ve[0], ve[1]);
    let (ts, te) = (fmath::atan2(vs[1], vs[0]), fmath::atan2(ve[1], ve[0]));
    let sign = sense.sign();
    let width = if circle {
        core::f64::consts::TAU
    } else if start == end {
        0.0
    } else {
        (sign * (te - ts)).rem_euclid(core::f64::consts::TAU)
    };
    let scale = centre.x.abs() + centre.y.abs() + r;
    let margin = rounding(scale) + (r_end - r).abs();
    if !(margin.is_finite() && width.is_finite() && r.is_finite()) {
        return Err(ViewError::NotFinite);
    }
    if width == 0.0 {
        return Ok(Chain {
            points: vec![start, end],
            bound: margin,
        });
    }
    let left = aim - margin;
    if left <= 0.0 {
        return Err(ViewError::AimTooFine { aim, floor: margin });
    }
    // Each chord at most a quarter turn (so the arc projects inside its chord), and the
    // sagitta bound under what is left of the aim.
    let quarter = (width / core::f64::consts::FRAC_PI_2).ceil();
    let by_aim = (0.5 * width * (r / (2.0 * left)).sqrt()).ceil();
    let mut n = quarter.max(by_aim).max(1.0);
    let sagitta = |n: f64| {
        let h = Ivl::from(width) / Ivl::from(2.0 * n);
        (Ivl::from(r) * h * h / Ivl::from(2.0)).hi
    };
    let mut guard = 0;
    while sagitta(n) > left && guard < 64 {
        n += 1.0;
        guard += 1;
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    // saturates: a huge count is exhausted
    let count = n as u64;
    budget.charge(count)?;
    #[allow(clippy::cast_possible_truncation)] // charged: the budget has said it is affordable
    let steps = count as usize;
    let mut points = Vec::with_capacity(steps + 1);
    points.push(start);
    for i in 1..steps {
        if i % 1024 == 0 {
            stop.check()?;
        }
        #[allow(clippy::cast_precision_loss)]
        let a = ts + sign * width * (i as f64) / n;
        let (sn, cs) = fmath::sin_cos(a);
        points.push(Point2::new(centre.x + r * cs, centre.y + r * sn));
    }
    points.push(end);
    Ok(Chain {
        points,
        bound: sagitta(n).next_up() + margin,
    })
}

/// A vertex of a curve at `t`: the point in `f64` and a bound of its distance from the true
/// point (the farthest corner of the interval enclosure).
fn vertex<C: CurveFn<2>>(
    src: &C,
    t: f64,
    budget: &mut Budget,
) -> Result<([f64; 2], f64), ViewError> {
    budget.charge(2)?;
    let p = src.eval(t);
    let e = src.eval(Ivl::from(t));
    let [(px, ex), (py, ey)] = [(p[0], e[0]), (p[1], e[1])];
    let off = |v: f64, i: Ivl| (v - i.lo).abs().max((v - i.hi).abs());
    let d = fmath::hypot(off(px, ex), off(py, ey)).next_up();
    if !(p[0].is_finite() && p[1].is_finite() && d.is_finite()) {
        return Err(ViewError::NotFinite);
    }
    Ok((p, d))
}

fn curve_chain<C: CurveFn<2>>(
    src: &C,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Chain, ViewError> {
    let d = src.domain();
    let start = d.min();
    let mut cuts = vec![start];
    cuts.extend(
        src.breaks()
            .iter()
            .copied()
            .filter(|&b| b > d.min() && b < d.max()),
    );
    cuts.dedup();
    cuts.push(d.max());
    let (first, e0) = vertex(src, start, budget)?;
    let mut points = vec![Point2::new(first[0], first[1])];
    let mut bound = 0.0_f64;
    let mut at = (first, e0);
    for (&a, &b) in cuts.iter().zip(cuts.iter().skip(1)) {
        let end = vertex(src, b, budget)?;
        // Left to right: the right half goes on the stack first.
        let mut stack = vec![(a, at, b, end)];
        while let Some((a, va, b, vb)) = stack.pop() {
            stop.check()?;
            budget.charge(1)?;
            let floor = va.1.max(vb.1);
            if floor >= aim {
                return Err(ViewError::AimTooFine { aim, floor });
            }
            let jet = src.eval(Jet2::variable(Ivl::new(a, b)));
            let d2 = norm(jet.map(|j| j.d2)).mag();
            let h = Ivl::from(b) - Ivl::from(a);
            let sag = (h * h * Ivl::from(d2) / Ivl::from(8.0)).hi;
            let dev = (Ivl::from(sag) + Ivl::from(floor)).hi;
            if dev <= aim {
                points.push(Point2::new(vb.0[0], vb.0[1]));
                bound = bound.max(dev);
            } else {
                let m = a + (b - a) / 2.0;
                if !(a < m && m < b) {
                    return Err(ViewError::NoRoom);
                }
                let vm = vertex(src, m, budget)?;
                stack.push((m, vm, b, vb));
                stack.push((a, va, m, vm));
            }
        }
        at = end;
    }
    Ok(Chain { points, bound })
}

/// The points of a whole outline, closed (the first point is not repeated), and a bound.
#[derive(Clone, Debug, PartialEq)]
pub struct Sampled {
    points: Vec<Point2>,
    bound: f64,
}

impl Sampled {
    /// The points, counter-clockwise, tooth after tooth.
    #[must_use]
    pub fn points(&self) -> &[Point2] {
        &self.points
    }

    /// An upper bound of the distance from any point of the closed chain of chords to the exact
    /// outline, and of the outline to the chain: the pieces' bounds, the outline's gap and the
    /// rotations' rounding.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }
}

impl Outline {
    /// The outline as one closed chain of points within `aim`: each piece's chain
    /// ([`Piece::sampled`]) joined (where one piece's end and the next piece's start are
    /// different doubles, both are points, and the chord between them is within
    /// [`Outline::gap`] of both), tooth `k` turned by the exact turn ([`Outline::turn`]).
    ///
    /// # Errors
    /// As [`Piece::sampled`]; [`ViewError::AimTooFine`] where the bound of the whole passes the
    /// aim (the rounding of the turns, or the gap, is too large for it); [`ViewError::TooMany`]
    /// where the points of all the teeth pass [`MOST_ITEMS`](crate::MOST_ITEMS).
    pub fn points(&self, aim: f64, budget: &mut Budget, stop: &Stop) -> Result<Sampled, ViewError> {
        check_aim(aim)?;
        let mut chain: Vec<Point2> = Vec::new();
        let mut bound = self.gap();
        for piece in self.tooth() {
            let c = piece.sampled(aim, budget, stop)?;
            bound = bound.max(c.bound());
            let pts = c.points();
            let shared = chain.last().is_some_and(|l| pts.first() == Some(l));
            chain.extend_from_slice(pts.get(usize::from(shared)..).unwrap_or(&[]));
        }
        // The tooth's last end is the next tooth's first start to within the gap, which the
        // bound counts: the closing chord runs to that start.
        chain.pop();
        let radius = chain
            .iter()
            .map(|p| fmath::hypot(p.x, p.y))
            .fold(0.0_f64, f64::max);
        let total = (bound + rounding(radius)).next_up();
        if !total.is_finite() {
            return Err(ViewError::NotFinite);
        }
        if total > aim {
            return Err(ViewError::AimTooFine { aim, floor: total });
        }
        budget.charge(u64::from(self.teeth()) * chain.len() as u64)?;
        stop.check()?;
        const { assert!(listed::<Point2>()) };
        let [all] = lengths(self.teeth(), [chain.len()])?;
        let mut points = Vec::with_capacity(all);
        for k in 0..self.teeth() {
            stop.check()?;
            let [c, s] = self.turn(k);
            points.extend(
                chain
                    .iter()
                    .map(|p| Point2::new(p.x * c - p.y * s, p.x * s + p.y * c)),
            );
        }
        Ok(Sampled {
            points,
            bound: total,
        })
    }
}
