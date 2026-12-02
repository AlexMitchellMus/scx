// Written for solidcorex. Apache-2.0.
//! Contour edits past the end of a shared flange corner (ported from the pin's
//! `develop/corner_tail.rs`, #18650): a flange side set back where another flange laps it, and
//! a previous setback taken back and replaced by a new one.
//!
//! | pin | here |
//! |---|---|
//! | `Region2` with `Loop2` and `Seg2` | [`Outline`] and [`Seg`]; the edit's loop is checked again by [`Outline::new`] |
//! | `set_back_past` answers `None` for four causes | [`SetBackRefusal`] names each |
//! | `CornerTailRefusal::CannotSetBack` | [`CornerTailRefusal::CannotSetBack`] carries the [`SetBackRefusal`] |
//! | tolerances `1e-9`, `1e-12` written in place | [`TAIL_TOL`], [`TAIL_PARALLEL`] |
//!
//! Only straight sides are edited: a curved side or a curved edge beyond the trim is refused by
//! name. No recursion.

use scx_num::vector2d::{Point2, Vec2};

use crate::outline::{Outline, OutlineError};
use crate::seg::{Seg, cross};

/// Two points within this (scaled by the side's rise, at least 1 mm) are the same place.
pub const TAIL_TOL: f64 = 1e-9;

/// Directions whose cross product is at most this are parallel; a setback of this size or less
/// is none.
pub const TAIL_PARALLEL: f64 = 1e-12;

/// Why a side could not be set back.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SetBackRefusal {
    /// No straight side of the loop runs from `from` to `from + m * rise`.
    NoSide,
    /// The side after the one set back (the one past its far end) is not a straight line.
    PastNotLine,
    /// The side past it runs parallel to the side, so the step cannot meet it.
    PastParallel,
    /// The step cannot meet the side past it without reversing it.
    Reverses,
    /// The edited loop is not an outline.
    Outline(OutlineError),
}

/// Why the previous setback of a flange side could not be replaced.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CornerTailRefusal {
    /// The shared side has no length.
    NoLength,
    /// The side runs along the bend instead of away from it.
    AlongBend,
    /// The contour contains multiple candidate trims or too few edges to restore one.
    AmbiguousTrim,
    /// The trim has no surrounding outline.
    MissingContour,
    /// The old trim no longer matches the outline beside it.
    ModifiedTrim,
    /// The edge beyond the old trim is not a line.
    CurvedEdgePastTrim,
    /// The edge beyond the old trim runs parallel to the side.
    ParallelEdgePastTrim,
    /// The restored side would not reach beyond the other flange.
    ShortTrim,
    /// The continuation beyond the shared corner has been changed.
    ModifiedSide,
    /// Multiple outline edges could be the taller side.
    AmbiguousSide,
    /// The new setback cannot be made.
    CannotSetBack(SetBackRefusal),
    /// The restored loop is not an outline.
    Outline(OutlineError),
}

fn line(a: Point2, b: Point2) -> Seg {
    Seg::Line { start: a, end: b }
}

/// Sets a straight side of `outline` back, keeping its holes.
///
/// `from` is the side's base in the panel chart, `m` its unit direction and `rise` its original
/// length. `h` is the distance from `from` where the setback begins, `into` the unit direction
/// into the panel and `by` the setback distance.
///
/// # Errors
/// A [`SetBackRefusal`]: the side or the line past it is not found, or the step cannot meet that
/// line without reversing it.
pub fn set_back_past(
    outline: &Outline,
    from: Point2,
    m: Vec2,
    rise: f64,
    h: f64,
    into: Vec2,
    by: f64,
) -> Result<Outline, SetBackRefusal> {
    let outer = set_back_loop(outline.outer(), from, m, rise, h, into, by)?;
    Outline::new(outer, outline.holes().to_vec()).map_err(SetBackRefusal::Outline)
}

fn set_back_loop(
    segs: &[Seg],
    from: Point2,
    m: Vec2,
    rise: f64,
    h: f64,
    into: Vec2,
    by: f64,
) -> Result<Vec<Seg>, SetBackRefusal> {
    let n = segs.len();
    let top = from + m * rise;
    let tol = rise.max(1.0) * TAIL_TOL;
    let same = |p: Point2, q: Point2| p.distance(q) <= tol;
    let (k, side) = segs
        .iter()
        .enumerate()
        .find(|(_, g)| {
            matches!(**g, Seg::Line { start, end }
                if (same(start, from) && same(end, top)) || (same(start, top) && same(end, from)))
        })
        .ok_or(SetBackRefusal::NoSide)?;
    let up = matches!(*side, Seg::Line { start, .. } if same(start, from));
    let past_at = if up {
        k.checked_add(1).filter(|next| *next < n).unwrap_or(0)
    } else {
        previous(k, n).unwrap_or(0)
    };
    let Some(&Seg::Line { start: pa, end: pb }) = segs.get(past_at) else {
        return Err(SetBackRefusal::PastNotLine);
    };
    let (p, q) = (from + m * h, from + m * h + into * by);
    let w = pb - pa;
    let across_w = cross(m, w);
    if across_w.abs() <= TAIL_PARALLEL {
        return Err(SetBackRefusal::PastParallel);
    }
    let ahead = cross(pa - q, w) / across_w;
    let mut pts = if ahead > 0.0 {
        vec![from, p, q, q + m * ahead]
    } else {
        let across = cross(into, w);
        if across.abs() <= TAIL_PARALLEL {
            return Err(SetBackRefusal::PastParallel);
        }
        vec![from, p, p + into * (cross(pa - p, w) / across)]
    };
    let Some(&end) = pts.last() else {
        return Err(SetBackRefusal::NoSide);
    };
    let kept = if up { pb - end } else { end - pa };
    if kept.dot(w) <= 0.0 {
        return Err(SetBackRefusal::Reverses);
    }
    if !up {
        pts.reverse();
    }
    let step: Vec<Seg> = pts
        .windows(2)
        .filter_map(|pair| match pair {
            [a, b] => Some(line(*a, *b)),
            _ => None,
        })
        .collect();
    let mut out = segs.to_vec();
    if let Some(slot) = out.get_mut(past_at) {
        *slot = if up { line(end, pb) } else { line(pa, end) };
    }
    out.splice(k..=k, step);
    Ok(out)
}

fn previous(index: usize, count: usize) -> Option<usize> {
    index.checked_sub(1).or_else(|| count.checked_sub(1))
}

/// Restores a previous corner setback and applies the new setback to the same side.
///
/// `outline` is the panel outline and `edge` the shared side's endpoints in its chart.
/// `anchor_origin` and the unit `anchor_direction` define the bend edge from its start, and
/// `bend_length` is the bend's length along that edge. `old_cut` and `new_cut` are the previous
/// and the desired setback distances.
///
/// # Errors
/// A [`CornerTailRefusal`]: the contour cannot be edited unambiguously or with straight edges.
pub fn retarget_corner_tail(
    outline: &Outline,
    edge: [Point2; 2],
    anchor_origin: Point2,
    anchor_direction: Vec2,
    bend_length: f64,
    old_cut: f64,
    new_cut: f64,
) -> Result<Outline, CornerTailRefusal> {
    let [start, end] = edge;
    let distance = |point: Point2| cross(anchor_direction, point - anchor_origin).abs();
    let (from, end) = if distance(start) <= distance(end) {
        (start, end)
    } else {
        (end, start)
    };
    let direction = unit(end - from).ok_or(CornerTailRefusal::NoLength)?;
    let along = if (from - anchor_origin).dot(anchor_direction) < bend_length / 2.0 {
        anchor_direction
    } else {
        -anchor_direction
    };
    let into =
        unit(along - direction * along.dot(direction)).ok_or(CornerTailRefusal::AlongBend)?;
    let perp = Vec2::new(-along.y, along.x);
    let rise_axis = if perp.dot(direction) > 0.0 {
        perp
    } else {
        -perp
    };
    let outer = replace_setback(
        outline.outer(),
        from,
        end,
        into,
        rise_axis,
        old_cut,
        new_cut,
    )?;
    Outline::new(outer, outline.holes().to_vec()).map_err(CornerTailRefusal::Outline)
}

fn unit(v: Vec2) -> Option<Vec2> {
    v.normalized().map(Vec2::from)
}

fn replace_setback(
    segs: &[Seg],
    from: Point2,
    end: Point2,
    into: Vec2,
    rise_axis: Vec2,
    old_cut: f64,
    new_cut: f64,
) -> Result<Vec<Seg>, CornerTailRefusal> {
    let height = from.distance(end);
    let direction = unit(end - from).ok_or(CornerTailRefusal::NoLength)?;
    let tolerance = height.max(1.0) * TAIL_TOL;
    let same = |first: Point2, second: Point2| first.distance(second) <= tolerance;
    let old_end = end + into * old_cut;
    let mut restored = segs.to_vec();
    if old_cut.abs() > TAIL_PARALLEL {
        let mut steps = segs
            .iter()
            .enumerate()
            .filter_map(|(index, segment)| match *segment {
                Seg::Line { start, end: stop } if same(start, end) && same(stop, old_end) => {
                    Some((index, true))
                }
                Seg::Line { start, end: stop } if same(start, old_end) && same(stop, end) => {
                    Some((index, false))
                }
                _ => None,
            });
        if let Some((step, forward)) = steps.next() {
            if steps.next().is_some() || segs.len() < 4 {
                return Err(CornerTailRefusal::AmbiguousTrim);
            }
            let count = segs.len();
            let first_index = previous(step, count).ok_or(CornerTailRefusal::MissingContour)?;
            let mut segments: Vec<Seg> = segs
                .iter()
                .cycle()
                .skip(first_index)
                .take(count)
                .cloned()
                .collect();
            let (
                Some(&Seg::Line {
                    start: first_start,
                    end: first_end,
                }),
                Some(&Seg::Line {
                    start: last_start,
                    end: last_end,
                }),
            ) = (segments.first(), segments.get(2))
            else {
                return Err(CornerTailRefusal::ModifiedTrim);
            };
            let (top, connected) = if forward {
                (
                    last_end,
                    same(first_start, from) && same(first_end, end) && same(last_start, old_end),
                )
            } else {
                (
                    first_start,
                    same(first_end, old_end) && same(last_start, end) && same(last_end, from),
                )
            };
            let past = if forward { 3 } else { count - 1 };
            let Some(&Seg::Line {
                start: past_start,
                end: past_end,
            }) = segments.get(past)
            else {
                return Err(CornerTailRefusal::CurvedEdgePastTrim);
            };
            if !connected
                || !same(if forward { past_start } else { past_end }, top)
                || cross(direction, top - old_end).abs() > tolerance
                || (top - old_end).dot(direction) <= tolerance
            {
                return Err(CornerTailRefusal::ModifiedTrim);
            }
            let past_dir = past_end - past_start;
            let across = cross(direction, past_dir);
            if across.abs() <= TAIL_PARALLEL {
                return Err(CornerTailRefusal::ParallelEdgePastTrim);
            }
            let original_top = from + direction * (cross(past_start - from, past_dir) / across);
            if (original_top - from).dot(direction) <= height + tolerance {
                return Err(CornerTailRefusal::ShortTrim);
            }
            if let Some(segment) = segments.get_mut(past) {
                *segment = if forward {
                    line(original_top, past_end)
                } else {
                    line(past_start, original_top)
                };
            }
            let side = if forward {
                line(from, original_top)
            } else {
                line(original_top, from)
            };
            segments.splice(0..3, [side]);
            restored = segments;
        }
    }
    let mut sides = restored.iter().filter_map(|segment| {
        let Seg::Line { start, end: stop } = *segment else {
            return None;
        };
        let top = if same(start, from) {
            stop
        } else if same(stop, from) {
            start
        } else {
            return None;
        };
        let rise = (top - from).dot(direction);
        (rise > height + tolerance && cross(direction, top - from).abs() <= tolerance)
            .then_some(rise)
    });
    let Some(rise) = sides.next() else {
        if restored.iter().any(|segment| {
            let (start, finish) = (segment.start(), segment.end());
            [end, old_end].into_iter().any(|tip| {
                (same(start, tip) && (finish - tip).dot(rise_axis) > tolerance)
                    || (same(finish, tip) && (start - tip).dot(rise_axis) > tolerance)
            })
        }) {
            return Err(CornerTailRefusal::ModifiedSide);
        }
        return Ok(restored);
    };
    if sides.next().is_some() {
        return Err(CornerTailRefusal::AmbiguousSide);
    }
    if new_cut.abs() <= TAIL_PARALLEL {
        return Ok(restored);
    }
    set_back_loop(&restored, from, direction, rise, height, into, new_cut)
        .map_err(CornerTailRefusal::CannotSetBack)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn loop_of(points: &[[f64; 2]]) -> Vec<Seg> {
        points
            .iter()
            .zip(points.iter().cycle().skip(1))
            .map(|(&[ax, ay], &[bx, by])| line(Point2::new(ax, ay), Point2::new(bx, by)))
            .collect()
    }

    /// The pin's test: material beside the shared side that a continuation changed is
    /// refused, unrelated high material is not; either way round the loop.
    #[test]
    fn corner_tail_ignores_unrelated_high_material_but_refuses_a_modified_continuation() {
        let from = Point2::new(0.0, 0.0);
        let end = Point2::new(0.0, 2.0);
        for (points, refused) in [
            (
                [[0.0, 0.0], [0.0, 2.0], [3.0, 2.0], [3.0, 4.0], [6.0, 0.0]],
                false,
            ),
            (
                [[0.0, 0.0], [0.0, 2.0], [0.5, 2.25], [0.5, 4.0], [6.0, 0.0]],
                true,
            ),
        ] {
            for reversed in [false, true] {
                let mut segs = loop_of(&points);
                if reversed {
                    segs = segs.iter().rev().map(Seg::reversed).collect();
                }
                let got = replace_setback(
                    &segs,
                    from,
                    end,
                    Vec2::new(1.0, 0.0),
                    Vec2::new(0.0, 1.0),
                    0.5,
                    1.0,
                );
                assert_eq!(
                    got.err(),
                    refused.then_some(CornerTailRefusal::ModifiedSide),
                    "{points:?} reversed {reversed}"
                );
            }
        }
    }
}
