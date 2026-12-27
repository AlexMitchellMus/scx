// Written for solidcorex. Apache-2.0.
//! How a net goes on past its own ends (row `PF9819`).
//!
//! What a net is read as holds over its own domain and no further: a last span 0.002 wide may turn
//! up beyond its end while the whole net stays within 1e-7 of a plane. Where a face is asked for
//! past its ends the kernel goes on along the polynomial of its end span ([`scx_surface::extend`]).
//! That very polynomial is enclosed here, in intervals, over the parameters it is asked for:
//! [`Surface::box_over`] and [`Surface::range_along`] take a box past the domain and read the end
//! span there. No bound is grown from the net's own domain.
use super::{OffsetError, Surface};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::SurfaceError;

/// A ball: its centre and its radius.
pub(super) type Ball = (Point3, f64);

/// How often a side is moved out in [`reach`], twice as far each time.
const MOVES: usize = 40;

/// How often a side is halved in [`leaves`], and a box in [`departs`].
const HALVINGS: usize = 12;

/// The most knot spans enclosed between two polls of the stop.
const BATCH: u64 = 64;

/// What one question about a net may cost, in knot spans enclosed and poles copied: past it the
/// question has no proof. The caller's own budget and stop are errors, not answers.
pub(super) struct Allowance(u64);

impl Allowance {
    pub(super) const fn new() -> Self {
        Self(1 << 18)
    }

    /// `work` units off the allowance and off `budget`, the stop polled; `false` where the
    /// allowance does not hold them, and nothing is charged.
    pub(super) fn takes(
        &mut self,
        work: u64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        let Some(left) = self.0.checked_sub(work) else {
            return Ok(false);
        };
        budget.charge(work).map_err(|_| OffsetError::Exhausted)?;
        self.0 = left;
        Ok(true)
    }

    /// Pays for an enclosure of `surface` over `uv`, a unit a knot span: a box of more spans than
    /// [`BATCH`] is cut at a knot line instead.
    pub(super) fn open(
        &mut self,
        surface: &Surface,
        uv: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Opened, OffsetError> {
        let (spans, cut) = spans(surface, uv);
        let (work, opened) = match cut {
            Some(parts) if spans > BATCH => (1, Opened::Cut(parts)),
            _ => (spans, Opened::Whole(spans)),
        };
        Ok(if self.takes(work, budget, stop)? {
            opened
        } else {
            Opened::Spent
        })
    }
}

/// What [`Allowance::open`] makes of a box.
pub(super) enum Opened {
    /// Paid for, with its knot spans.
    Whole(u64),
    /// To be asked for in these two parts.
    Cut([Extent2d; 2]),
    /// The allowance is spent.
    Spent,
}

/// How many knot spans of `surface` an enclosure over `uv` walks, and `uv` cut at the knot line in
/// the middle of the direction with more of them.
fn spans(surface: &Surface, uv: Extent2d) -> (u64, Option<[Extent2d; 2]>) {
    let Some(net) = surface.exact_net() else {
        return (1, None);
    };
    let (lo, hi) = (uv.min(), uv.max());
    let inner = |axis, lo: f64, hi: f64| {
        let knots = net.knots(axis);
        let from = knots.partition_point(|k| *k <= lo);
        let to = knots.partition_point(|k| *k < hi).max(from);
        knots.get(from..to).unwrap_or(&[])
    };
    let (u, v) = (
        inner(ParamAxis::U, lo.x, hi.x),
        inner(ParamAxis::V, lo.y, hi.y),
    );
    let middle = |knots: &[f64]| knots.get(knots.len() / 2).copied();
    let cut = if u.len() >= v.len() {
        middle(u).map(|x| [Point2::new(x, hi.y), Point2::new(x, lo.y)])
    } else {
        middle(v).map(|y| [Point2::new(hi.x, y), Point2::new(lo.x, y)])
    };
    let parts = cut.and_then(|[a, b]| {
        Some([
            Extent2d::from_corners(lo, a)?,
            Extent2d::from_corners(b, hi)?,
        ])
    });
    ((u.len() as u64 + 1) * (v.len() as u64 + 1), parts)
}

/// The poles of a net, which every copy of it walks.
fn poles(net: &NurbsSurface<3>) -> u64 {
    let along = |axis| (net.knots(axis).len() - net.degree(axis) - 1) as u64;
    along(ParamAxis::U) * along(ParamAxis::V)
}

/// The parameters a wall on the net `surface` is continued over ([`scx_local::wall_range`], which
/// the removal of a round itself takes), where these take it past `ball`: every side of them is
/// proved outside it and outside `others`, and a point of them is in it. What the net does past
/// them is never built. `None` where they do not: how such a wall went on is not told.
///
/// A clear perimeter alone says nothing of what lies past it, so it is asked of this range and of
/// no smaller one: whatever comes back to the ball within the range is inside the perimeter.
pub(super) fn wall(
    surface: &Surface,
    ball: Ball,
    others: &[Ball],
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, OffsetError> {
    let Surface::Nurbs(net) = surface else {
        return Ok(None);
    };
    // the range is read on the net gone on, a copy of it
    if !left.takes(2 * poles(net), budget, stop)? {
        return Ok(None);
    }
    let Some(to) = scx_local::wall_range(surface) else {
        return Ok(None);
    };
    for (sides, closed) in edges(to).into_iter().zip(closed(surface)) {
        for side in sides.into_iter().filter(|_| !closed) {
            let Some(side) = side else {
                return Ok(None);
            };
            if !leaves(surface, side, ball, others, left, budget, stop)? {
                return Ok(None);
            }
        }
    }
    let foot = foot(surface, to, ball.0, left, budget, stop)?;
    let near = foot
        .and_then(|foot| Extent2d::from_corners(foot, foot))
        .and_then(|at| surface.box_over(at));
    Ok(near
        .is_some_and(|b| b.max_distance_to_point(ball.0) <= ball.1)
        .then_some(to))
}

/// Which directions `surface` closes in.
fn closed(surface: &Surface) -> [bool; 2] {
    let domain = surface.domain();
    [domain.u, domain.v].map(|d| matches!(d, ParamDomain::Periodic { .. }))
}

/// Parameters of the net `surface`, gone on past its ends, over which it has passed `ball`: every
/// side of them is proved outside it and outside `others`, and a point of them is in it. A direction
/// the net closes in has no sides. `None` where none are found: the net may turn back before.
///
/// This says where the net is by the ball as it first gets there, not that it is there nowhere else:
/// it may come back past these parameters. Whoever builds on it proves that of what was built
/// ([`super::mitre::Relied`]).
pub(super) fn reach(
    surface: &Surface,
    ball: Ball,
    others: &[Ball],
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, OffsetError> {
    let Surface::Nurbs(net) = surface else {
        return Ok(None);
    };
    let (own, closed) = (net.domain(), closed(surface));
    let (lo, hi) = (own.min(), own.max());
    let wide = [hi.x - lo.x, hi.y - lo.y];
    let mut more = [[0.0_f64; 2]; 2];
    for _ in 0..MOVES {
        let [[a, b], [c, d]] = more;
        let to = Extent2d::from_bounds(
            lo.x - a * wide[0],
            lo.y - c * wide[1],
            hi.x + b * wide[0],
            hi.y + d * wide[1],
        );
        let Some(to) = to else {
            return Ok(None);
        };
        let mut short = [[false; 2]; 2];
        for ((sides, short), closed) in edges(to).into_iter().zip(&mut short).zip(closed) {
            if closed {
                continue;
            }
            for (side, short) in sides.into_iter().zip(short) {
                let Some(side) = side else {
                    return Ok(None);
                };
                *short = !leaves(surface, side, ball, others, left, budget, stop)?;
            }
        }
        if !short.iter().flatten().any(|s| *s) {
            // where the ball is, the sides being about it or all to one side: a proposal
            let Some(foot) = foot(surface, to, ball.0, left, budget, stop)? else {
                return Ok(None);
            };
            let near = Extent2d::from_corners(foot, foot).and_then(|at| surface.box_over(at));
            if near.is_some_and(|b| b.max_distance_to_point(ball.0) <= ball.1) {
                return Ok(Some(to));
            }
            let (lo, hi) = (to.min(), to.max());
            for (short, [at, lo, hi, wide]) in short
                .iter_mut()
                .zip([[foot.x, lo.x, hi.x, wide[0]], [foot.y, lo.y, hi.y, wide[1]]])
            {
                *short = [at - lo <= 1e-9 * wide, hi - at <= 1e-9 * wide];
            }
            for (short, closed) in short.iter_mut().zip(closed) {
                if closed {
                    *short = [false; 2];
                }
            }
        }
        if !short.iter().flatten().any(|s| *s) {
            return Ok(None);
        }
        for (more, short) in more.iter_mut().flatten().zip(short.iter().flatten()) {
            if *short {
                *more = if *more > 0.0 { 2.0 * *more } else { 0.5 };
            }
        }
    }
    Ok(None)
}

/// The sides of `to` across the first parameter, low and high, and those across the second.
fn edges(to: Extent2d) -> [[Option<Extent2d>; 2]; 2] {
    let (lo, hi) = (to.min(), to.max());
    [
        [lo.x, hi.x].map(|x| Extent2d::from_bounds(x, lo.y, x, hi.y)),
        [lo.y, hi.y].map(|y| Extent2d::from_bounds(lo.x, y, hi.x, y)),
    ]
}

/// The nearest point to `p` of `surface` over `to`.
fn foot(
    surface: &Surface,
    to: Extent2d,
    p: Point3,
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, OffsetError> {
    // the copy the search is made on
    let copied = surface.exact_net().map_or(1, poles);
    if !left.takes(copied, budget, stop)? {
        return Ok(None);
    }
    let on = scx_surface::extend(surface, to);
    match on.and_then(|on| on.surface.invert(p, None, None, budget, stop)) {
        Ok(foot) => Ok(Some(foot.foot().at)),
        Err(SurfaceError::Exhausted(_)) => Err(OffsetError::Exhausted),
        Err(SurfaceError::Stopped) => Err(OffsetError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Whether the line `side` of `surface` is proved outside `ball` and `others`.
fn leaves(
    surface: &Surface,
    side: Extent2d,
    ball: Ball,
    others: &[Ball],
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let mut open = vec![(side, 0)];
    while let Some((uv, depth)) = open.pop() {
        match left.open(surface, uv, budget, stop)? {
            Opened::Whole(_) => {}
            Opened::Cut(parts) => {
                open.extend(parts.map(|p| (p, depth)));
                continue;
            }
            Opened::Spent => return Ok(false),
        }
        let Some(held) = surface.box_over(uv) else {
            return Ok(false);
        };
        let mut balls = std::iter::once(&ball).chain(others);
        if balls.all(|(p, r)| held.min_distance_to_point(*p) > *r) {
            continue;
        }
        let mut balls = std::iter::once(&ball).chain(others);
        let inside = |(p, r): &Ball| held.max_distance_to_point(*p) <= *r;
        if depth >= HALVINGS || balls.any(inside) {
            return Ok(false);
        }
        let Some(halves) = halves(uv) else {
            return Ok(false);
        };
        open.extend(halves.map(|h| (h, depth + 1)));
    }
    Ok(true)
}

/// `uv` halved across its longer side.
fn halves(uv: Extent2d) -> Option<[Extent2d; 2]> {
    let (lo, mid, hi) = (uv.min(), uv.mid(), uv.max());
    let cut = if hi.x - lo.x >= hi.y - lo.y {
        [Point2::new(mid.x, hi.y), Point2::new(mid.x, lo.y)]
    } else {
        [Point2::new(hi.x, mid.y), Point2::new(lo.x, mid.y)]
    };
    Some([
        Extent2d::from_corners(lo, cut[0])?,
        Extent2d::from_corners(cut[1], hi)?,
    ])
}

/// How far `surface` over `uv`, past its ends too, may be from the plane through `at` with the unit
/// normal `n`; `None` where that is not proved to be within `most`.
pub(super) fn departs(
    surface: &Surface,
    uv: Extent2d,
    [at, n]: [Vec3; 2],
    most: f64,
    left: &mut Allowance,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, OffsetError> {
    let high = at.dot(n);
    // the height of `at` is rounded, and so is the length of `n`
    let slip = 8.0 * f64::EPSILON * at.length();
    let (mut open, mut off) = (vec![(uv, 0)], 0.0_f64);
    while let Some((uv, depth)) = open.pop() {
        match left.open(surface, uv, budget, stop)? {
            Opened::Whole(_) => {}
            Opened::Cut(parts) => {
                open.extend(parts.map(|p| (p, depth)));
                continue;
            }
            Opened::Spent => return Ok(None),
        }
        let Some(range) = surface.range_along(n, uv) else {
            return Ok(None);
        };
        let far = (range.hi - high).max(high - range.lo) + slip;
        // a wide box says little: it is halved some times unless it is as good as flat
        if far <= 1e-3 * most || (2 * depth >= HALVINGS && far <= most) {
            off = off.max(far);
            continue;
        }
        if depth >= HALVINGS || far.is_nan() {
            return Ok(None);
        }
        let Some(halves) = halves(uv) else {
            return Ok(None);
        };
        open.extend(halves.map(|h| (h, depth + 1)));
    }
    Ok(Some(off))
}

#[cfg(test)]
pub(super) mod returning {
    /// Knots and poles of a section of one quartic span up to x 6.5 and one `h` long after it, all
    /// weights one, 3/1024 under y 0. With a `dip` c the last span goes down by up to c/16 past its end
    /// and is back at x 7.5, there level at y 0: over its own domain the net is a plane to c h^2.
    /// Without one it stays level.
    pub(in super::super) fn section(h: f64, dip: Option<f64>) -> (Vec<f64>, Vec<[f64; 2]>) {
        let (from, to) = (5.5 + h, 6.5 + h);
        let mut knots = vec![from; 5];
        knots.extend([6.5; 3]);
        knots.extend([to; 5]);
        let d = 3.0 / 1024.0;
        let mut y = [-d; 8];
        if let Some(c) = dip {
            let (a, b) = (3.0 * d - c, 2.0 * (c - d));
            y[5] += a * h * h / 6.0;
            y[6] += a * h * h / 2.0 + b * h * h * h / 4.0;
            y[7] += a * h * h + b * h * h * h - c * h * h * h * h;
        }
        let x = knots
            .windows(4)
            .skip(1)
            .map(|k| k.iter().sum::<f64>() / 4.0);
        let points = x.zip(y).map(|(x, y)| [x, y]).collect();
        (knots, points)
    }
}
