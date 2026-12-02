// Written for solidcorex. Apache-2.0.
//! The spacing of round items that share one axis direction: holes along a row, or round a
//! bolt circle (the pin's `geom::hole_spacing`, #23124, #10170). Each item is the centre and
//! the axis of a circle or a cylinder. The centres are projected onto the plane through the
//! first centre square to its axis, and the pattern is read there: on one line (ordered
//! along it), on one circle (ordered round it), or neither (kept in the given order). The
//! gaps are the centre-to-centre distances of neighbours in that order.
//!
//! The circle through three points is their circumcircle (Euclid, Elements IV.5), taken in
//! the plane's own frame with one point at the origin and one on the x axis.
//!
//! Coordinates are finite within ±1e9; a call takes 2..=[`MAX_ITEMS`] items. Distances are
//! compared to the zone for a model of the pattern's size ([`zone_for_size`]: 1e-5 for sizes
//! from 0.5 to 500, growing with the square root of the size), so centres that close are
//! one, and a centre that far from a line or a circle is off it.
//!
//! | pin (`geom::hole_spacing`) | here |
//! |---|---|
//! | `[f64; 3]` centres and axes | [`Point3`] centres, [`Vec3`] axes |
//! | angles in degrees | angles in radians |
//! | `InvalidInput` with a sentence | a [`BodyqRefusal`] naming the items |

use core::f64::consts::TAU;

use scx_num::fmath;
use scx_num::tol::zone_for_size;
use scx_num::vector3d::{Point3, Vec3};

use crate::error::{BodyqError, BodyqRefusal};

/// The most items one call takes.
pub const MAX_ITEMS: usize = 64;
/// The largest coordinate taken.
const LIMIT: f64 = 1.0e9;
/// How far from parallel two unit axes may be: the length of their cross product.
const PARALLEL: f64 = 1.0e-6;

/// What the projected centres lie on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pattern {
    /// One straight line.
    Line,
    /// One circle (a bolt circle), and not one line.
    Circle,
    /// Neither.
    None,
}

/// The circle a [`Pattern::Circle`] lies on.
#[derive(Clone, Debug, PartialEq)]
pub struct PitchCircle {
    /// Its diameter (the pitch-circle diameter).
    pub diameter: f64,
    /// Its centre, in the plane of the projected centres.
    pub centre: Point3,
    /// The angle at the centre between neighbours, in radians, one for each gap.
    pub angles: Vec<f64>,
    /// Where the gaps are even: the angle between neighbours, a whole turn shared among
    /// them.
    pub angle_pitch: Option<f64>,
}

/// The spacing of the items, see [`spacing`].
#[derive(Clone, Debug, PartialEq)]
pub struct Spacing {
    /// What the projected centres lie on.
    pub pattern: Pattern,
    /// The items' indices in order along the line or round the circle; the given order
    /// where the pattern is [`Pattern::None`].
    pub order: Vec<usize>,
    /// The centre-to-centre distance of each neighbouring pair in `order`. A circle has one
    /// more, from the last item back to the first.
    pub gaps: Vec<f64>,
    /// The two projected centres each gap lies between.
    pub gap_points: Vec<[Point3; 2]>,
    /// The distance from the first centre in `order` to the last.
    pub span: f64,
    /// Whether every gap is the same, to within the zone.
    pub even: bool,
    /// The gaps' mean where they are even; otherwise the gap most of the others equal (the
    /// smallest such where several tie), and none where no two gaps are the same.
    pub pitch: Option<f64>,
    /// The gaps (indices into `gaps`) that differ from `pitch`.
    pub odd_gaps: Vec<usize>,
    /// The circle of a [`Pattern::Circle`].
    pub circle: Option<PitchCircle>,
}

const fn refused(r: BodyqRefusal) -> BodyqError {
    BodyqError::Refused(r)
}

/// The two points farthest apart, as indices into `points` (the lower first), and how far.
fn farthest(points: &[Point3]) -> Option<(usize, usize, f64)> {
    let mut best: Option<(usize, usize, f64)> = None;
    for (i, a) in points.iter().enumerate() {
        for (j, b) in points.iter().enumerate().skip(i + 1) {
            let d = a.distance(*b);
            if best.is_none_or(|(_, _, far)| d > far) {
                best = Some((i, j, d));
            }
        }
    }
    best
}

/// The pitch of `gaps` and the gaps that differ from it, see [`Spacing::pitch`].
fn pitch_of(gaps: &[f64], tol: f64) -> (bool, Option<f64>, Vec<usize>) {
    let (lo, hi) = gaps
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), g| {
            (lo.min(*g), hi.max(*g))
        });
    if hi - lo <= tol {
        let mean = gaps.iter().sum::<f64>() / gaps.len().max(1) as f64;
        return (true, Some(mean), Vec::new());
    }
    // The gap with the most others like it; among equals the smallest.
    let mut best: Option<(usize, f64)> = None;
    for g in gaps {
        let like = gaps.iter().filter(|o| (*o - g).abs() <= tol).count();
        let better = match best {
            None => true,
            Some((n, v)) => like > n || (like == n && *g < v),
        };
        if better {
            best = Some((like, *g));
        }
    }
    match best {
        Some((like, pitch)) if like >= 2 => {
            let odd = gaps
                .iter()
                .enumerate()
                .filter(|(_, g)| (*g - pitch).abs() > tol)
                .map(|(i, _)| i)
                .collect();
            (false, Some(pitch), odd)
        }
        _ => (false, None, Vec::new()),
    }
}

/// The gaps of `points` taken in `order`, with the closing gap of a circle when `closed`.
fn gaps_of(points: &[Point3], order: &[usize], closed: bool) -> (Vec<f64>, Vec<[Point3; 2]>) {
    let ordered: Vec<Point3> = order
        .iter()
        .filter_map(|i| points.get(*i).copied())
        .collect();
    let mut pairs: Vec<[Point3; 2]> = ordered
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some([*a, *b]),
            _ => None,
        })
        .collect();
    if let (true, Some(first), Some(last)) = (closed, ordered.first(), ordered.last()) {
        pairs.push([*last, *first]);
    }
    (pairs.iter().map(|[a, b]| a.distance(*b)).collect(), pairs)
}

/// The spacing of round items, each its centre and its axis direction (any length but
/// zero): the pattern their centres make in the plane square to the axis, their order along
/// or round it, each neighbouring pair's centre-to-centre gap, the span, and the pitch where
/// the gaps are even. The axes must be parallel (either way round) and no two centres may
/// project to one point.
///
/// # Errors
///
/// - [`BodyqRefusal::Items`] for fewer than two or more than [`MAX_ITEMS`] items.
/// - [`BodyqRefusal::NotFinite`] for a value that is not finite, and
///   [`BodyqRefusal::OutOfRange`] for one past ±1e9.
/// - [`BodyqRefusal::NoDirection`] for an axis of no length.
/// - [`BodyqRefusal::NotParallel`] for an axis not parallel to the first.
/// - [`BodyqRefusal::SharedCentre`] for two items whose centres project to one point.
pub fn spacing(items: &[(Point3, Vec3)]) -> Result<Spacing, BodyqError> {
    if items.len() < 2 || items.len() > MAX_ITEMS {
        return Err(refused(BodyqRefusal::Items { given: items.len() }));
    }
    let coords = |(c, a): &(Point3, Vec3)| c.to_array().into_iter().chain(a.to_array());
    if items.iter().flat_map(coords).any(|x| !x.is_finite()) {
        return Err(refused(BodyqRefusal::NotFinite));
    }
    if items.iter().flat_map(coords).any(|x| x.abs() > LIMIT) {
        return Err(refused(BodyqRefusal::OutOfRange));
    }
    let mut axes = Vec::with_capacity(items.len());
    for (_, a) in items {
        // Any length but zero has a direction, however short.
        let (_, unit) = a
            .length_and_unit()
            .ok_or(refused(BodyqRefusal::NoDirection))?;
        axes.push(*unit);
    }
    let (Some(&normal), Some(&(origin, _))) = (axes.first(), items.first()) else {
        return Err(refused(BodyqRefusal::Items { given: items.len() }));
    };
    if let Some(item) = axes
        .iter()
        .position(|a| a.cross(normal).length() > PARALLEL)
    {
        return Err(refused(BodyqRefusal::NotParallel { item }));
    }
    let points: Vec<Point3> = items
        .iter()
        .map(|&(c, _)| c - normal * (c - origin).dot(normal))
        .collect();
    let Some((i, j, size)) = farthest(&points) else {
        return Err(refused(BodyqRefusal::Items { given: items.len() }));
    };
    let tol = zone_for_size(size).mm();
    for (first, a) in points.iter().enumerate() {
        if let Some(k) = points
            .iter()
            .skip(first + 1)
            .position(|b| a.distance(*b) <= tol)
        {
            return Err(refused(BodyqRefusal::SharedCentre {
                first,
                second: first + 1 + k,
            }));
        }
    }
    let (Some(a), Some(b)) = (points.get(i).copied(), points.get(j).copied()) else {
        return Err(refused(BodyqRefusal::Items { given: items.len() }));
    };
    // The plane's frame: `u` along the farthest pair, from the one given first; `v` square
    // to it.
    let u = (b - a) / size;
    let v = normal.cross(u);
    let planar: Vec<(f64, f64)> = points
        .iter()
        .map(|p| ((*p - a).dot(u), (*p - a).dot(v)))
        .collect();
    let off_line = planar
        .iter()
        .enumerate()
        .fold((0usize, 0.0f64), |(at, far), (k, (_, y))| {
            if y.abs() > far.abs() {
                (k, *y)
            } else {
                (at, far)
            }
        });

    let mut order: Vec<usize> = (0..points.len()).collect();
    let mut pattern = Pattern::None;
    let mut circle = None;
    if off_line.1.abs() <= tol {
        pattern = Pattern::Line;
        let along = |k: &usize| planar.get(*k).map_or(0.0, |(x, _)| *x);
        order.sort_by(|p, q| along(p).total_cmp(&along(q)));
    } else if let Some((cx, cy)) = planar.get(off_line.0).copied() {
        // The circumcircle of (0, 0), (size, 0) and the point farthest off their line.
        let x0 = 0.5 * size;
        let y0 = (cx * cx + cy * cy - size * cx) / (2.0 * cy);
        let radius = fmath::hypot(x0, y0);
        // The circle of centres within the limit can be larger than the limit.
        let on_circle = radius.is_finite()
            && planar
                .iter()
                .all(|(x, y)| (fmath::hypot(x - x0, y - y0) - radius).abs() <= tol);
        if on_circle {
            pattern = Pattern::Circle;
            // Round the axis from the item given first.
            let angle = |k: &usize| {
                planar
                    .get(*k)
                    .map_or(0.0, |(x, y)| fmath::atan2(y - y0, x - x0))
            };
            let start = angle(&0);
            let turn = |k: &usize| (angle(k) - start).rem_euclid(TAU);
            order.sort_by(|p, q| turn(p).total_cmp(&turn(q)));
            let turns: Vec<f64> = order.iter().map(turn).collect();
            let mut angles: Vec<f64> = turns
                .windows(2)
                .filter_map(|w| match w {
                    [from, to] => Some(to - from),
                    _ => None,
                })
                .collect();
            if let Some(last) = turns.last() {
                angles.push(TAU - last);
            }
            circle = Some(PitchCircle {
                diameter: 2.0 * radius,
                centre: a + u * x0 + v * y0,
                angles,
                angle_pitch: None,
            });
        }
    }

    let (gaps, gap_points) = gaps_of(&points, &order, pattern == Pattern::Circle);
    let span = match (
        order.first().and_then(|k| points.get(*k)),
        order.last().and_then(|k| points.get(*k)),
    ) {
        (Some(first), Some(last)) => first.distance(*last),
        _ => 0.0,
    };
    let (even, pitch, odd_gaps) = pitch_of(&gaps, tol);
    if let (true, Some(c)) = (even, circle.as_mut()) {
        c.angle_pitch = Some(TAU / c.angles.len().max(1) as f64);
    }
    Ok(Spacing {
        pattern,
        order,
        gaps,
        gap_points,
        span,
        even,
        pitch,
        odd_gaps,
        circle,
    })
}
