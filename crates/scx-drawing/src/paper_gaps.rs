// Written for solidcorex. Apache-2.0.
//! Paper strokes (research 86 IN1; the pin's `geom::paper_gaps`, the app's drawing breaks and
//! centre marks): a straight stroke cut around the strokes that cross it and the convex boxes
//! of text on it, a stroke lengthened past its ends, the two strokes of a circle's centre
//! mark, and whether a model line's ends stay apart in a view.
//!
//! Coordinates are paper units (mm), finite within [`LIMIT`]; margins and overshoots are within
//! `0..=`[`MAX_MARGIN`].
//!
//! **Method.** Each obstacle excludes an interval of the stroke's parameter `t` in `[0, 1]`: a
//! crossing line, widened by the margin along the stroke, and a box, the parameter interval
//! inside the box's half-planes pushed out by the margin (Liang and Barsky, ACM TOG 3, 1984;
//! Cyrus and Beck, Computers & Graphics 3, 1978). The kept pieces are the complement of the
//! union of the excluded intervals.
//!
//! **What is certified.** Nothing: the decisions use the pin's tolerances ([`EPS`], an absolute
//! length; [`ANGLE_EPS`], a relative angle for parallel strokes), so a [`Cut`] is
//! [`Basis::Sampled`] owing [`Owed::PaperGaps`]. A caller drawing the pieces needs nothing
//! more; a certified cut would decide each crossing on intervals.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `paper_gaps::cut` | [`cut`] (whole) |
//! | `paper_gaps::extend` | [`extend`] (whole) |
//! | `paper_gaps::centre_cross` | [`centre_cross`] (whole; `Option` is [`PaperError`]) |
//! | `paper_gaps::projected_endpoints_are_distinct` | [`projected_ends_apart`] (whole) |
//! | `paper_gaps::straight_length` | `Point2::distance` (replaced: a forwarder) |
//! | `paper_gaps::{cross, valid, bad}` | private helpers (`cross`, `valid`) and [`PaperError`] |
//! | `Piece { start, end, distance }` of `[f64; 2]` | [`Piece`] of `Point2` |
//! | `SolidError::InvalidInput` | [`PaperError`], typed |

use core::fmt;

use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

/// The largest coordinate magnitude of a paper stroke (mm).
pub const LIMIT: f64 = 100_000.0;
/// The largest margin or overshoot (mm).
pub const MAX_MARGIN: f64 = 5_000.0;
/// The length (mm) below which two paper points are one.
pub const EPS: f64 = 1e-9;
/// The dimensionless tolerance of a cross product against the two lengths it carries.
pub const ANGLE_EPS: f64 = 16.0 * f64::EPSILON;
/// The most obstacles (lines and boxes together) one cut takes.
pub const MAX_OBSTACLES: usize = 100_000;

/// What a paper construction refuses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PaperError {
    /// A coordinate that is not finite or past [`LIMIT`].
    Coordinate,
    /// A margin or overshoot outside `0..=`[`MAX_MARGIN`], or not finite.
    Margin,
    /// More than [`MAX_OBSTACLES`] lines and boxes.
    Excessive,
    /// A stroke, an obstacle line or a box edge of no length (within [`EPS`]), or the ends of
    /// a stroke that coincide.
    Degenerate,
    /// A box that is not a convex quadrilateral turning one way.
    NotConvex,
    /// A circle of no radius (not finite or not above zero), or a mark that does not fit the
    /// paper.
    Circle,
}

impl PaperError {
    /// The cause's kind: always the caller's input.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }
}

impl fmt::Display for PaperError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Coordinate => "a paper coordinate is not finite or is past the limit",
            Self::Margin => "a margin or overshoot is outside its range or not finite",
            Self::Excessive => "more lines and boxes than one cut takes",
            Self::Degenerate => "a stroke, an obstacle line or a box edge has no length",
            Self::NotConvex => "a box is not a convex quadrilateral turning one way",
            Self::Circle => "a circle has no radius, or a mark does not fit the paper",
        })
    }
}

impl core::error::Error for PaperError {}

/// One remaining straight segment and its distance from the uncut stroke's start.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Piece {
    /// Its start, in paper coordinates.
    pub start: Point2,
    /// Its end.
    pub end: Point2,
    /// The distance of its start from the original stroke's start.
    pub distance: f64,
}

/// A stroke cut: the pieces left and how far to trust the cut.
#[derive(Debug, Clone, PartialEq)]
pub struct Cut {
    /// The pieces, in order along the stroke.
    pub pieces: Vec<Piece>,
    /// [`Basis::Sampled`] owing [`Owed::PaperGaps`]: every crossing is decided at [`EPS`] and
    /// [`ANGLE_EPS`].
    pub basis: Basis,
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn valid(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.x.abs() <= LIMIT && p.y.abs() <= LIMIT
}

fn finite(p: Point2) -> bool {
    p.x.is_finite() && p.y.is_finite()
}

fn margin_ok(m: f64) -> bool {
    m.is_finite() && (0.0..=MAX_MARGIN).contains(&m)
}

/// The stroke from `a` to `b` cut around the strokes `lines` that cross it (or run along it)
/// and the convex quadrilaterals `boxes` (corners in order, either way round), each pushed out
/// by `margin`. The pieces are in order along the stroke; a piece no longer than [`EPS`] is
/// dropped.
///
/// # Errors
///
/// [`PaperError`]: a coordinate that is not finite or past [`LIMIT`]; a `margin` outside
/// `0..=`[`MAX_MARGIN`]; more than [`MAX_OBSTACLES`] obstacles; a stroke, line or box edge of
/// no length; a box that is not convex.
pub fn cut(
    a: Point2,
    b: Point2,
    lines: &[[Point2; 2]],
    boxes: &[[Point2; 4]],
    margin: f64,
) -> Result<Cut, PaperError> {
    if !(valid(a) && valid(b)) {
        return Err(PaperError::Coordinate);
    }
    if !margin_ok(margin) {
        return Err(PaperError::Margin);
    }
    if lines.len().saturating_add(boxes.len()) > MAX_OBSTACLES {
        return Err(PaperError::Excessive);
    }
    let d = b - a;
    let length = d.length();
    if length <= EPS {
        return Err(PaperError::Degenerate);
    }
    let mut cuts = Vec::<(f64, f64)>::new();
    for &[p, q] in lines {
        if !(valid(p) && valid(q)) {
            return Err(PaperError::Coordinate);
        }
        let e = q - p;
        if e.length() <= EPS {
            return Err(PaperError::Degenerate);
        }
        let denominator = cross(d, e);
        if denominator.abs() <= ANGLE_EPS * length * e.length() {
            // parallel: it cuts only where it lies along the stroke
            if cross(p - a, d).abs() <= EPS * length {
                let first = (p - a).dot(d) / d.length_squared();
                let second = (q - a).dot(d) / d.length_squared();
                let lo = (first.min(second) - margin / length).max(0.0);
                let hi = (first.max(second) + margin / length).min(1.0);
                if lo < hi {
                    cuts.push((lo, hi));
                }
            }
            continue;
        }
        let t = cross(p - a, e) / denominator;
        let u = cross(p - a, d) / denominator;
        if (0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u) {
            cuts.push((
                (t - margin / length).max(0.0),
                (t + margin / length).min(1.0),
            ));
        }
    }
    for corners in boxes {
        if !corners.iter().copied().all(valid) {
            return Err(PaperError::Coordinate);
        }
        let [p0, p1, p2, p3] = *corners;
        let points = [p0, p1, p2, p3];
        let edges = [p1 - p0, p2 - p1, p3 - p2, p0 - p3];
        if edges.iter().any(|edge| edge.length() <= EPS) {
            return Err(PaperError::Degenerate);
        }
        let [e0, e1, e2, e3] = edges;
        let sign = cross(e0, e1).signum();
        let turns = [(e0, e1), (e1, e2), (e2, e3), (e3, e0)];
        if sign == 0.0
            || turns.into_iter().any(|(first, second)| {
                sign * cross(first, second) <= ANGLE_EPS * first.length() * second.length()
            })
        {
            return Err(PaperError::NotConvex);
        }
        let (mut lo, mut hi): (f64, f64) = (0.0, 1.0);
        for (&p, &edge) in points.iter().zip(edges.iter()) {
            let c = sign * cross(edge, a - p) + margin * edge.length();
            let slope = sign * cross(edge, d);
            if slope.abs() <= ANGLE_EPS * edge.length() * length {
                if c < 0.0 {
                    lo = 1.0;
                    hi = 0.0;
                    break;
                }
            } else if slope > 0.0 {
                lo = lo.max(-c / slope);
            } else {
                hi = hi.min(-c / slope);
            }
        }
        if lo < hi && hi > 0.0 && lo < 1.0 {
            cuts.push((lo.max(0.0), hi.min(1.0)));
        }
    }
    cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut pieces = Vec::new();
    let mut from: f64 = 0.0;
    for (lo, hi) in cuts {
        if lo > from && (lo - from) * length > EPS {
            pieces.push(Piece {
                start: a + d * from,
                end: a + d * lo,
                distance: from * length,
            });
        }
        from = from.max(hi);
    }
    if (1.0 - from) * length > EPS {
        pieces.push(Piece {
            start: a + d * from,
            end: b,
            distance: from * length,
        });
    }
    Ok(Cut {
        pieces,
        basis: Basis::Sampled {
            owed: Owed::PaperGaps,
        },
    })
}

/// The stroke from `a` to `b` lengthened by `overshoot` past each end along its own direction,
/// as a centre line reaches past the points it joins; with no `overshoot`, whether its ends
/// are apart. The ends may lie anywhere finite.
///
/// # Errors
///
/// [`PaperError::Coordinate`] for ends or a result that is not finite;
/// [`PaperError::Margin`] for an `overshoot` outside `0..=`[`MAX_MARGIN`];
/// [`PaperError::Degenerate`] for ends within [`EPS`].
pub fn extend(a: Point2, b: Point2, overshoot: f64) -> Result<[Point2; 2], PaperError> {
    if !(finite(a) && finite(b)) {
        return Err(PaperError::Coordinate);
    }
    if !margin_ok(overshoot) {
        return Err(PaperError::Margin);
    }
    let d = b - a;
    let length = d.length();
    if !length.is_finite() || length <= EPS {
        return Err(PaperError::Degenerate);
    }
    let along = d * (overshoot / length);
    let (start, end) = (a - along, b + along);
    if !(finite(start) && finite(end)) {
        return Err(PaperError::Coordinate);
    }
    Ok([start, end])
}

/// Two orthogonal strokes through a circle's centre along the paper axes, each reaching
/// `overshoot` past its radius (first along x, then along y), each from its low end to its
/// high end.
///
/// # Errors
///
/// [`PaperError::Coordinate`] for a centre not finite or past [`LIMIT`];
/// [`PaperError::Margin`] for an `overshoot` outside `0..=`[`MAX_MARGIN`];
/// [`PaperError::Circle`] for a radius that is not finite and above zero, a stroke of no
/// length, or a mark that reaches past [`LIMIT`].
pub fn centre_cross(
    centre: Point2,
    radius: f64,
    overshoot: f64,
) -> Result<[[Point2; 2]; 2], PaperError> {
    if !valid(centre) {
        return Err(PaperError::Coordinate);
    }
    if !margin_ok(overshoot) {
        return Err(PaperError::Margin);
    }
    if !(radius.is_finite() && radius > 0.0) {
        return Err(PaperError::Circle);
    }
    let half = radius + overshoot;
    if half <= EPS || centre.x.abs() + half > LIMIT || centre.y.abs() + half > LIMIT {
        return Err(PaperError::Circle);
    }
    Ok([Vec2::new(half, 0.0), Vec2::new(0.0, half)].map(|delta| [centre - delta, centre + delta]))
}

/// Whether the ends of a model line project to distinct points in the plane through `origin`
/// with in-plane `axes`: the two ends' coordinates along the axes are apart by more than
/// [`EPS`].
#[must_use]
pub fn projected_ends_apart(origin: Point3, axes: [Vec3; 2], ends: [Point3; 2]) -> bool {
    let [a, b] = ends.map(|p| {
        let [x, y] = axes.map(|axis| p.distance_along(origin, axis));
        Point2::new(x, y)
    });
    extend(a, b, 0.0).is_ok()
}
