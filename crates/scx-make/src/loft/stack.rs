// Written for solidcorex. Apache-2.0.
// After solidcore at commit ad0b97bd24: `solidcore-kernel/src/sweep/skin_through_stack.rs` and its
// use in `primitive/primitive_creation/p3/construct.rs` (`through_stack`).
// Upstream record (verbatim from there): Not upstream: skins through sections stacked on parallel
// planes that neither fold back nor turn inside out between sections of very different size.
// Changes: one wall at a time; the skin is `skin_hermite`'s, its slopes homogeneous; a wall made
// again that is not proved apart owes `Owed::HeightSlices`; the refusal says where.

//! A loft's wall that runs back past a section, or through itself, between sections on parallel
//! planes, and the wall made in its place ([`remade`]).
//!
//! The interpolating skin spaces its sections by how far their points move. Where a wide section
//! lies close over a narrow one most of that is sideways, and the height overshoots: the wall runs
//! up, down and up again. Spaced by the heights the sections' sizes overshoot instead, through zero
//! too.
//!
//! **Seen wrong** ([`wrong`]). The wall is read on a grid, and its contours at heights of the stack
//! are joined up from it. It is wrong where it passes an end plane, folds through an inner
//! section's plane, shrinks to a point and opens on the far side, or where a contour crosses itself
//! or bounds an inside turned out; and only where a finer grid says so too. This chooses between two
//! constructions and proves nothing of either: a wall not seen wrong is made as it always was, and
//! what [`super::crossing`] proves of a wall is asked of both.
//!
//! **Made again.** Cubics from section to section at the planes' heights. At an inner section the
//! wall leans as the mean of the steps on either side, each weighted by how far the wall moves on the
//! *other* side, so by the shorter move the more; an end's piece bends one way. The height then
//! rises all the way, and a level slice is one mix of whole sections. Across a section the wall is
//! smooth to the first derivative, not the second. Where the wall runs far sideways in a small gap
//! the derivative is taken longer, which rounds the rim. If that wall is seen wrong too it meets
//! the sections square to their planes, and if that one is, the loft is refused
//! ([`Crossed::However`]).

use core::iter;

use scx_curve::bounded_radius_tol;
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector};
use scx_nurbs_surface::skin::{Across, Skinned, skin_hermite};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::crossing::walls_cross;
use super::error::{Crossed, LoftDefect, LoftError};
use super::scale::{Scale, scale};
use super::slices::apart;

/// How finely a wall is read.
#[derive(Debug, Clone, Copy)]
struct Grid {
    /// Rows in each knot span across the sections.
    rows: usize,
    /// Columns inside each curved span along them, at least.
    between: usize,
}

/// The grids a wall is read on: the second confirms what the first shows. A contour is joined up
/// straight between two columns and two rows, so what only the coarser one shows is the grid's.
const GRIDS: [Grid; 2] = [
    Grid {
        rows: 24,
        between: 0,
    },
    Grid {
        rows: 96,
        between: 3,
    },
];
/// Columns along the sections, where their spans are fewer.
const COLUMNS: usize = 96;
/// How many heights contours are made at together, so that those of a tall stack are never all held.
const TOGETHER: usize = 64;
/// The most points a wall is read on. One of more is not looked at.
const MOST_POINTS: usize = 1 << 21;
/// What a contour must be wrong by to count, over its own size: more than sampling can invent.
const MARGIN: f64 = 1e-3;
/// What a wall must pass an end plane by to count, over the gap to the next plane.
const PAST: f64 = 1e-2;
/// What a fold must reach either side of an inner plane by to count, over the narrower gap beside
/// it: any such fold cuts the section itself, so only rounding is let off.
const FOLD: f64 = 1e-4;
/// The longest derivative at a section over that of a wall rising evenly: at 3 the height would
/// stand still between two such sections.
const MOST_ROUNDING: f64 = 2.4;
/// How many parts of each span across the sections a rim's radius is read at.
const RIM: usize = 64;
/// A step sideways that is only rounding, over the one on the section's other side.
const STILL: f64 = 1e-9;

/// Three or more parallel planes in order.
#[derive(Debug, Clone, Copy)]
pub(super) struct Stack<'a> {
    /// A point of the first plane.
    pub(super) origin: Point3,
    /// The unit normal.
    pub(super) unit: Vec3,
    /// The last plane's height along `unit`, of either sign.
    pub(super) last: f64,
    /// Each plane's height over the last's, from 0 to 1.
    pub(super) heights: &'a [f64],
}

/// A point in the planes' own coordinates.
type Flat = [f64; 2];
/// The wall across its sections at one place along them: points and their heights over the last's.
type Column = Vec<(Flat, f64)>;
/// A wall's columns, and the parameter across the sections of each row.
type Read = (Vec<Column>, Vec<f64>);
/// A polygon's side with its place, its reach along the longer way and across it.
type Placed = (usize, [f64; 2], [f64; 2], (Flat, Flat));
/// The contours at one height, in order across the sections, each with whether the wall rises
/// through it; `None` where some columns pass that height more often than others.
type Contours = Option<Vec<(Vec<Flat>, bool)>>;

/// Twice the signed area of the triangle `a`, `b`, `c`.
const fn turn(a: Flat, b: Flat, c: Flat) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// The sides of a closed polygon.
fn sides(polygon: &[Flat]) -> impl Iterator<Item = (Flat, Flat)> + Clone + '_ {
    let next = polygon.iter().copied().cycle().skip(1);
    polygon.iter().copied().zip(next)
}

/// Whether two segments go through each other.
fn cross((a, b): (Flat, Flat), (c, d): (Flat, Flat)) -> bool {
    turn(a, b, c) * turn(a, b, d) < 0.0 && turn(c, d, a) * turn(c, d, b) < 0.0
}

fn area(polygon: &[Flat]) -> f64 {
    let Some(&o) = polygon.first() else {
        return 0.0;
    };
    0.5 * sides(polygon).map(|(a, b)| turn(o, a, b)).sum::<f64>()
}

/// The width and height of a polygon's box.
fn extent(polygon: &[Flat]) -> Flat {
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in polygon {
        for ((l, h), x) in lo.iter_mut().zip(&mut hi).zip(p) {
            *l = l.min(*x);
            *h = h.max(*x);
        }
    }
    [hi[0] - lo[0], hi[1] - lo[1]]
}

/// The distance on a contour that counts: [`MARGIN`] of its box's diagonal.
fn least(polygon: &[Flat]) -> f64 {
    let [w, h] = extent(polygon);
    MARGIN * fmath::hypot(w, h)
}

/// Whether `p` is inside the polygon, and its distance from it.
fn place(polygon: &[Flat], p: Flat) -> (bool, f64) {
    let (mut inside, mut nearest) = (false, f64::INFINITY);
    for (a, b) in sides(polygon) {
        if (a[1] > p[1]) != (b[1] > p[1]) && (turn(a, b, p) > 0.0) == (b[1] > a[1]) {
            inside = !inside;
        }
        let d = [b[0] - a[0], b[1] - a[1]];
        let length = d[0] * d[0] + d[1] * d[1];
        let t = if length > 0.0 {
            (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / length).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let off = fmath::hypot(a[0] + t * d[0] - p[0], a[1] + t * d[1] - p[1]);
        nearest = nearest.min(off);
    }
    (inside, nearest)
}

/// Whether the polygon turns one way, once round.
fn convex(polygon: &[Flat]) -> bool {
    let (mut left, mut right) = (false, false);
    for ((a, b), c) in sides(polygon).zip(polygon.iter().copied().cycle().skip(2)) {
        let t = turn(a, b, c);
        left |= t > 0.0;
        right |= t < 0.0;
    }
    let up = || sides(polygon).map(|(a, b)| b[1] > a[1]);
    let changes = up().zip(up().skip(1)).filter(|(p, q)| p != q).count();
    !(left && right) && changes <= 2
}

/// Whether the polygon crosses itself with more than [`MARGIN`] of its box on either side of the
/// crossing.
fn crosses_itself(polygon: &[Flat]) -> bool {
    if convex(polygon) {
        return false;
    }
    let [w, h] = extent(polygon);
    let (small, whole) = (MARGIN * w * h, area(polygon));
    // Each side with its place, in order of where it starts along the longer way: only those that
    // start before one ends can cross it.
    let along = usize::from(w < h);
    let span = |(a, b): (Flat, Flat), k: usize| {
        let of = |p: Flat| p.get(k).copied().unwrap_or(0.0);
        [of(a).min(of(b)), of(a).max(of(b))]
    };
    let mut in_order: Vec<Placed> = sides(polygon)
        .enumerate()
        .map(|(i, s)| (i, span(s, along), span(s, 1 - along), s))
        .collect();
    in_order.sort_by(|p, q| p.1[0].total_cmp(&q.1[0]));
    let mut rest = in_order.iter();
    while let Some(&(i, reach, across, one)) = rest.next() {
        for &(j, _, other_across, other) in rest.clone().take_while(|o| o.1[0] <= reach[1]) {
            let clear = other_across[0] > across[1] || other_across[1] < across[0];
            if clear || !cross(one, other) {
                continue;
            }
            let ((i, first), (j, (c, d))) = if i < j {
                ((i, one), (j, other))
            } else {
                ((j, other), (i, one))
            };
            let (p, q) = (turn(first.0, first.1, c), turn(first.0, first.1, d));
            let t = p / (p - q);
            let mut lobe = vec![[c[0] + t * (d[0] - c[0]), c[1] + t * (d[1] - c[1])]];
            lobe.extend(polygon.iter().skip(i + 1).take(j - i));
            let lobe = area(&lobe);
            if lobe.abs() > small && (whole - lobe).abs() > small {
                return true;
            }
        }
    }
    false
}

/// Whether two contours at one height run through each other by more than `least`.
fn run_through(a: &[Flat], b: &[Flat], least: f64) -> bool {
    if !sides(a).any(|s| sides(b).any(|t| cross(s, t))) {
        return false;
    }
    let both_sides = |a: &[Flat], b: &[Flat]| {
        let (mut within, mut without) = (false, false);
        for &p in a {
            let (inside, far) = place(b, p);
            if far > least {
                within |= inside;
                without |= !inside;
            }
        }
        within && without
    };
    both_sides(a, b) || both_sides(b, a)
}

/// Whether the contours at one height bound no solid: one crosses itself or another, or goes round
/// the inside the wrong way. `outward` is the sign of a section's own area.
fn no_solid(contours: &[(Vec<Flat>, bool)], outward: f64) -> bool {
    if contours.iter().any(|(c, _)| crosses_itself(c)) {
        return true;
    }
    let crossed = contours.iter().enumerate().any(|(i, (a, _))| {
        let mut others = contours.iter().skip(i + 1);
        others.any(|(b, _)| run_through(a, b, least(a).max(least(b))))
    });
    if crossed {
        return true;
    }
    // The solid lies once inside what goes round it once, and nowhere else.
    let sense = |c: &[Flat], rises: bool| -> Option<i32> {
        let [w, h] = extent(c);
        let a = area(c) * outward;
        (a.abs() > MARGIN * w * h).then_some(if (a > 0.0) == rises { 1 } else { -1 })
    };
    contours.iter().enumerate().any(|(i, (c, rises))| {
        let (Some(own), Some(&p)) = (sense(c, *rises), c.first()) else {
            return false;
        };
        let mut round = 0;
        for (j, (other, up)) in contours.iter().enumerate() {
            if i == j {
                continue;
            }
            let (inside, far) = place(other, p);
            if far <= least(other) {
                return false;
            }
            if inside {
                let Some(s) = sense(other, *up) else {
                    return false;
                };
                round += s;
            }
        }
        !(0..=1).contains(&round) || !(0..=1).contains(&(round + own))
    })
}

/// The distinct knots of `knots` with `between` more parameters in every span.
fn places(knots: &KnotVector, between: usize) -> Vec<f64> {
    let at: Vec<f64> = knots.breakpoints().map(|(u, _)| u).collect();
    let mut out: Vec<f64> = at.first().copied().into_iter().collect();
    for (a, b) in at.iter().zip(at.iter().skip(1)) {
        out.extend((1..=between).map(|i| a + (b - a) * i as f64 / (between + 1) as f64));
        out.push(*b);
    }
    out
}

/// The first control point that counts at each of `at` and the basis functions from it on.
fn bases(knots: &KnotVector, at: &[f64]) -> Result<Vec<(usize, Vec<f64>)>, LoftError> {
    let last = at.len().saturating_sub(1);
    at.iter()
        .enumerate()
        .map(|(i, &u)| {
            let side = if i == last {
                Approach::Below
            } else {
                Approach::Above
            };
            let basis = knots
                .basis(u, side)
                .map_err(|_| LoftError::Defect(LoftDefect::Matching))?;
            Ok((basis.first(), basis.values().to_vec()))
        })
        .collect()
}

/// `points` from `first` on, mixed by `basis`.
fn mixed(points: &[[f64; 4]], (first, basis): &(usize, Vec<f64>)) -> [f64; 4] {
    let near = points.get(*first..).unwrap_or_default();
    near.iter().zip(basis).fold([0.0; 4], |mut sum, (p, b)| {
        for (s, x) in sum.iter_mut().zip(p) {
            *s += x * b;
        }
        sum
    })
}

/// The wall read on `grid`, column by column, with the parameter across the sections of each row.
/// Every span along the sections has a column at both ends: a contour without one of a section's
/// corners can cross itself where the wall does not. `None` where that takes more than
/// [`MOST_POINTS`].
fn columns_of(
    skin: &NurbsSurface<3>,
    stack: &Stack<'_>,
    grid: Grid,
    stop: &Stop,
) -> Result<Option<Read>, LoftError> {
    let lost = || LoftError::Defect(LoftDefect::Matching);
    let (along, across) = (
        skin.knot_vector(ParamAxis::U),
        skin.knot_vector(ParamAxis::V),
    );
    let rows_at = places(across, grid.rows.saturating_sub(1));
    let spans = places(along, 0).len().saturating_sub(1).max(1);
    // (straight between two of them where the sections are polygons)
    let between = if skin.degree(ParamAxis::U) == 1 {
        0
    } else {
        (COLUMNS / spans).saturating_sub(1).min(7).max(grid.between)
    };
    let count = spans.saturating_mul(between.saturating_add(1));
    if count.saturating_mul(rows_at.len()) > MOST_POINTS {
        return Ok(None);
    }
    let mut round = bases(along, &places(along, between))?;
    // (the wall is closed: its last column is its first)
    round.pop();

    let axis = if stack.unit.x.abs() < 0.6 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let x: Vec3 = (axis - stack.unit * stack.unit.dot(axis))
        .normalized()
        .ok_or_else(lost)?
        .into();
    let y = stack.unit.cross(x);
    let net = skin.weighted_points().unwrap_or_else(|| skin.points());
    let lines: Vec<Vec<[f64; 4]>> = net
        .rows()
        .enumerate()
        .map(|(i, line)| {
            let weights = skin.weights().and_then(|w| w.rows().nth(i));
            let weight = |j: usize| weights.and_then(|w| w.get(j)).copied().unwrap_or(1.0);
            let of = |(j, &[x, y, z]): (usize, &[f64; 3])| [x, y, z, weight(j)];
            line.iter().enumerate().map(of).collect()
        })
        .collect();
    let mut columns: Vec<Column> = vec![Vec::with_capacity(rows_at.len()); round.len()];
    for basis in bases(across, &rows_at)? {
        stop.check().map_err(LoftError::Stopped)?;
        let row: Vec<[f64; 4]> = lines.iter().map(|line| mixed(line, &basis)).collect();
        for (column, basis) in columns.iter_mut().zip(&round) {
            let [px, py, pz, w] = mixed(&row, basis);
            let d = Point3::new(px / w, py / w, pz / w) - stack.origin;
            column.push(([x.dot(d), y.dot(d)], stack.unit.dot(d) / stack.last));
        }
    }
    Ok(Some((columns, rows_at)))
}

/// The row at which the wall has shrunk to a point and opened on the far side of it: its points lie
/// opposite those of the row before, each about its own middle.
fn pinched(columns: &[Column]) -> Option<usize> {
    let rows = columns.first().map_or(0, Vec::len);
    let centred = |i: usize| -> Vec<Flat> {
        let row = || columns.iter().filter_map(|c| c.get(i)).map(|p| p.0);
        let n = row().count() as f64;
        let [x, y] = row().fold([0.0, 0.0], |s, p| [s[0] + p[0], s[1] + p[1]]);
        row().map(|p| [p[0] - x / n, p[1] - y / n]).collect()
    };
    let mut before = centred(0);
    (1..rows).find(|&i| {
        let row = centred(i);
        let both = row.iter().zip(&before);
        let along: f64 = both.map(|(p, q)| p[0] * q[0] + p[1] * q[1]).sum();
        before = row;
        along < 0.0
    })
}

/// The wall's contours at each of `heights`.
fn contours_at(columns: &[Column], heights: &[f64]) -> Vec<Contours> {
    let mut found: Vec<Contours> = vec![Some(Vec::new()); heights.len()];
    // The heights in order, each with its place in `heights`.
    let mut order: Vec<(f64, usize)> = heights.iter().copied().zip(0..).collect();
    order.sort_by(|a, b| a.0.total_cmp(&b.0));
    for (i, column) in columns.iter().enumerate() {
        let mut counts = vec![0_usize; heights.len()];
        for (&(p, a), &(q, b)) in column.iter().zip(column.iter().skip(1)) {
            // (from the lower end, not itself crossed, to the upper, crossed)
            let first = order.partition_point(|(h, _)| *h < a.min(b));
            let passed = order.iter().skip(first);
            for &(height, at) in passed.take_while(|(h, _)| *h < a.max(b)) {
                let (Some(slot), Some(count)) = (found.get_mut(at), counts.get_mut(at)) else {
                    continue;
                };
                let t = (height - a) / (b - a);
                let point = [p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])];
                if let Some(contours) = slot {
                    if i == 0 {
                        contours.push((vec![point], b > a));
                    } else if let Some((contour, _)) = contours.get_mut(*count) {
                        contour.push(point);
                    } else {
                        *slot = None;
                    }
                }
                *count += 1;
            }
        }
        for (slot, count) in found.iter_mut().zip(counts) {
            if slot.as_ref().is_some_and(|c| c.len() != count) {
                *slot = None;
            }
        }
    }
    found
}

/// Where across the sections the closed wall `skin` through those of `stack` is seen to be no wall
/// of a solid through them ([module](self)). `None` proves nothing.
fn wrong(skin: &NurbsSurface<3>, stack: &Stack<'_>, stop: &Stop) -> Result<Option<f64>, LoftError> {
    let mut seen = None;
    for grid in GRIDS {
        seen = wrong_on(skin, stack, grid, stop)?;
        if seen.is_none() {
            break;
        }
    }
    Ok(seen)
}

/// [`wrong`] on one grid.
fn wrong_on(
    skin: &NurbsSurface<3>,
    stack: &Stack<'_>,
    grid: Grid,
    stop: &Stop,
) -> Result<Option<f64>, LoftError> {
    let Some((columns, rows_at)) = columns_of(skin, stack, grid, stop)? else {
        return Ok(None);
    };
    let finite = columns.iter().flatten().all(|(_, h)| h.is_finite());
    let Some(line) = columns.first().filter(|_| columns.len() >= 3 && finite) else {
        return Ok(None);
    };
    if let Some(i) = pinched(&columns) {
        return Ok(rows_at.get(i).copied());
    }
    let pairs = stack.heights.iter().zip(stack.heights.iter().skip(1));
    let gaps: Vec<f64> = pairs.map(|(a, b)| b - a).collect();
    let (Some(first), Some(last)) = (gaps.first(), gaps.last()) else {
        return Ok(None);
    };
    let (low, high) = (-PAST * first, 1.0 + PAST * last);
    for column in &columns {
        let mut over = column.iter().zip(&rows_at);
        if let Some((_, &v)) = over.find(|((_, h), _)| *h < low || *h > high) {
            return Ok(Some(v));
        }
    }
    let row_near = |height: f64| {
        let after = line.iter().position(|(_, h)| *h >= height);
        after.and_then(|i| rows_at.get(i)).copied()
    };
    let beside = gaps.iter().zip(gaps.iter().skip(1));
    for ((below, above), at) in beside.zip(stack.heights.iter().skip(1)) {
        stop.check().map_err(LoftError::Stopped)?;
        let margin = FOLD * below.min(*above);
        let folds = |h: f64| {
            let contours = contours_at(&columns, &[h]).into_iter().flatten();
            contours.into_iter().any(|c| c.len() > 1)
        };
        if folds(at - margin) && folds(at + margin) {
            return Ok(row_near(*at));
        }
    }
    let end = |i: usize| -> f64 {
        let row: Vec<Flat> = columns
            .iter()
            .filter_map(|c| c.get(i))
            .map(|p| p.0)
            .collect();
        area(&row)
    };
    let ends = [end(0), end(line.len().saturating_sub(1))];
    let outward = ends[0].signum();
    if ends.iter().any(|a| a * outward <= 0.0) {
        return Ok(None);
    }
    let middles: Vec<f64> = line
        .iter()
        .zip(line.iter().skip(1))
        .map(|(a, b)| f64::midpoint(a.1, b.1))
        .collect();
    for some in middles.chunks(TOGETHER) {
        stop.check().map_err(LoftError::Stopped)?;
        for (contours, &height) in contours_at(&columns, some).into_iter().zip(some) {
            if contours.is_some_and(|c| no_solid(&c, outward)) {
                return Ok(row_near(height));
            }
        }
    }
    Ok(None)
}

/// A control point's move, or derivative, across the sections and its weight's.
type Step = (Vec3, f64);

/// How far a whole section moves within its plane: its farthest control point.
fn sideways(unit: Vec3, steps: &[Step]) -> f64 {
    let of = |(d, _): &Step| (*d - unit * unit.dot(*d)).length();
    steps.iter().map(of).fold(0.0, f64::max)
}

/// The harmonic mean of two steps of one sign, 0 where they differ in sign.
fn eased(a: f64, b: f64) -> f64 {
    if a * b > 0.0 {
        2.0 * a * b / (a + b)
    } else {
        0.0
    }
}

/// The wall through `wires` made of cubics at the heights of `stack` ([module](self)), its lean at
/// the sections scaled by `ease`: 1, or 0 for one square to every section's plane.
fn cubics(
    wires: &CompatibleCurves<3>,
    stack: &Stack<'_>,
    ease: f64,
) -> Result<Skinned<3>, LoftError> {
    let width = wires.knot_vector().point_count().max(1);
    let points: Vec<Point3> = wires
        .points()
        .iter()
        .copied()
        .map(Point3::from_array)
        .collect();
    let weights: Vec<f64> = match wires.weights() {
        Some(w) => w.to_vec(),
        None => vec![1.0; points.len()],
    };
    let rows: Vec<Vec<(Point3, f64)>> = points
        .chunks(width)
        .zip(weights.chunks(width))
        .map(|(p, w)| p.iter().copied().zip(w.iter().copied()).collect())
        .collect();
    let gaps = || stack.heights.iter().zip(stack.heights.iter().skip(1));
    // The steps between sections over their gaps.
    let steps: Vec<Vec<Step>> = rows
        .iter()
        .zip(rows.iter().skip(1))
        .zip(gaps())
        .map(|((a, b), (from, to))| {
            let gap = to - from;
            let step = |(&(p, v), &(q, w)): (&(Point3, f64), &(Point3, f64))| {
                ((q - p) * (1.0 / gap), (w - v) / gap)
            };
            a.iter().zip(b).map(step).collect()
        })
        .collect();
    let moves: Vec<f64> = steps.iter().map(|s| sideways(stack.unit, s)).collect();
    // The lean at each inner section.
    let inner: Vec<Vec<Step>> = steps
        .iter()
        .zip(steps.iter().skip(1))
        .zip(moves.iter().zip(moves.iter().skip(1)))
        .map(|((before, after), (g, h))| {
            let share = if g + h > 0.0 { h / (g + h) } else { 0.5 };
            let mean =
                |(&(d, v), &(e, w)): (&Step, &Step)| (d * share + e * (1.0 - share), eased(v, w));
            before.iter().zip(after).map(mean).collect()
        })
        .collect();
    let up = stack.unit * stack.last;
    let leaning = |slope: &[Step], by: f64| -> Vec<Step> {
        let of = |&(d, v): &Step| ((up + (d - up) * ease) * by, v);
        slope.iter().map(of).collect()
    };
    // An end's piece bends one way, from the inner section's lean on.
    let end = |step: Option<&Vec<Step>>, next: Option<&Vec<Step>>| -> Vec<Step> {
        let step = step.map_or(&[][..], Vec::as_slice);
        let next = next.map_or(step, Vec::as_slice);
        let of = |(&(d, v), &(e, w)): (&Step, &Step)| (d * 1.5 - e * 0.5, v * 1.5 - w * 0.5);
        step.iter().zip(next).map(of).collect()
    };
    // Where the wall runs far sideways in a small gap and turns back at the section, it turns on a
    // radius of the derivative squared over that run: a longer one rounds the rim. Up to 3 times
    // a step's own, a cubic between two values stays between them.
    let longer = |slope: &[Step], (g, h): (f64, f64)| {
        let steep = (g.max(h) / stack.last.abs()).sqrt();
        // Two alike sections stand still but for rounding, which is no lean.
        let still = g.min(h) <= STILL * g.max(h);
        let lean = ease * sideways(stack.unit, slope) / g.min(h);
        let most = if lean > 0.0 && !still {
            3.0 / lean
        } else {
            3.0
        };
        steep.min(most).clamp(1.0, MOST_ROUNDING)
    };
    let beside = moves.iter().copied().zip(moves.iter().copied().skip(1));
    let slopes = iter::once(leaning(&end(steps.first(), inner.first()), 1.0))
        .chain(
            inner
                .iter()
                .zip(beside)
                .map(|(s, m)| leaning(s, longer(s, m))),
        )
        .chain(iter::once(leaning(&end(steps.last(), inner.last()), 1.0)));
    let across: Vec<[Across<3>; 2]> = rows
        .iter()
        .zip(slopes)
        .map(|(row, slope)| {
            // (w p)' = w' p + w p'
            let weighted = |(&(p, w), &(d, v)): (&(Point3, f64), &Step)| {
                ((p - Point3::ORIGIN) * v + d * w).to_array()
            };
            let points = row.iter().zip(&slope).map(weighted).collect();
            let weights = wires
                .weights()
                .map(|_| slope.iter().map(|(_, v)| *v).collect());
            let one: Across<3> = (points, weights);
            [one.clone(), one]
        })
        .collect();
    Ok(skin_hermite(wires, stack.heights, &across)?)
}

/// Where across the sections `skin`, a closed wall on the planes of `stack` with its sections at
/// `stations`, is seen wrong ([module](self)). `None` also where it is proved to go through a point
/// only as often as its sections ask, which is built as lobes.
// perf: every free loft through three sections or more is read on the coarse grid, some thousands
// of points; the finer grid only where that shows it wrong. solidcore does the same.
pub(super) fn fault(
    skin: &NurbsSurface<3>,
    stations: &[f64],
    stack: &Stack<'_>,
    zone: f64,
    stop: &Stop,
) -> Result<Option<f64>, LoftError> {
    let Some(at) = wrong(skin, stack, stop)? else {
        return Ok(None);
    };
    let asked = matches!(
        scale(skin, stations, [false; 2], zone),
        Some(Scale::Points { .. })
    );
    Ok((!asked).then_some(at))
}

/// Whether the wall turns at a section on a radius the check of a body refuses an edge for
/// ([`bounded_radius_tol`]), where the walls' edges run: a wide section a hair from its neighbour.
// perf: only of a wall made again.
fn sharp(skin: &NurbsSurface<3>) -> Result<bool, LoftError> {
    let lost = |_| LoftError::Defect(LoftDefect::Matching);
    let rows = places(skin.knot_vector(ParamAxis::V), RIM - 1);
    for u in places(skin.knot_vector(ParamAxis::U), 0) {
        let edge = skin
            .iso(ParamAxis::U, u)
            .map_err(|_| LoftError::Defect(LoftDefect::Matching))?;
        let size = Extent3d::hull(edge.points().iter().copied().map(Point3::from_array))
            .map_or(0.0, |b| b.size().length());
        let tight = bounded_radius_tol(size, edge.domain().length());
        // Either side of every place: the second derivative jumps at a section.
        let after = rows.iter().rev().skip(1).map(|&v| (v, Approach::Above));
        let before = rows.iter().skip(1).map(|&v| (v, Approach::Below));
        for (v, side) in after.chain(before) {
            let [_, d1, d2] = edge.derivs::<3>(v, side).map_err(lost)?;
            let (d1, d2) = (Vec3::from_array(d1), Vec3::from_array(d2));
            let speed = d1.length();
            if speed * speed * speed < tight * d1.cross(d2).length() {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The skin to take in place of `skin`, a wall through `wires` on the planes of `stack` seen wrong at
/// `at` ([`fault`]), and what it owes.
///
/// # Errors
///
/// [`Crossed::However`] where every other wall is seen wrong too, or turns too sharply ([`sharp`]); [`LoftError::Stopped`] by `stop`.
pub(super) fn remade(
    wires: &CompatibleCurves<3>,
    skin: &NurbsSurface<3>,
    mut at: f64,
    stack: &Stack<'_>,
    stop: &Stop,
) -> Result<(Skinned<3>, Option<Owed>), LoftError> {
    for ease in [1.0, 0.0] {
        // One that cannot be made, its weights running out between two sections, is no wall either.
        let Ok(again) = cubics(wires, stack, ease) else {
            continue;
        };
        match wrong(&again.surface, stack, stop)? {
            Some(v) => at = v,
            // The one square to the planes would turn as tightly.
            None if sharp(&again.surface)? => break,
            None => {
                let owed = (!apart(&again.surface, stack.unit * stack.last.signum()))
                    .then_some(Owed::HeightSlices);
                return Ok((again, owed));
            }
        }
    }
    let from = skin.domain().x_min();
    Err(walls_cross(skin, [from, at], Crossed::However, 0.0))
}
