// Written for solidcorex. Apache-2.0.
//! The slit a tear bend relief cuts in the flat: a cut of no width along the end of a bend's
//! zone, where the panel that runs on past the bend's end parts from the bend (ported from the
//! pin's `develop/slit.rs`).
//!
//! | pin | here |
//! |---|---|
//! | `outline: &Loop2` | `outline: &Outline`, its outer loop |
//! | bare `1e-9` | [`ON_END`], [`MIN_REACH`] |
//!
//! No recursion.

use scx_num::vector2d::Point2;

use crate::joint::Anchor;
use crate::outline::Outline;
use crate::rigid::Rigid2;

/// A corner of a panel's outline this close (mm) to the line square to its anchor at the bend's
/// end lies on that line.
pub const ON_END: f64 = 1e-9;

/// A slit reaches out past its start by more than this (mm), or there is none.
pub const MIN_REACH: f64 = 1e-9;

/// Where the flat is cut at one end of a bend's zone that a tear bend relief parts: along the
/// zone's end, from `from` (where the tangent line of the panel that runs on past the end meets
/// it) toward `to` (where the other panel's tangent line meets it: the panel that ends there).
/// The cut starts `depth` back from `from`, inside the panel that runs on (as deep as a slot
/// relief would reach), and runs out to the farthest corner, along that way, of the ending
/// panel's outline `outline` on the line square to its anchor `ends` at `at` along it, the panel
/// laid in the flat by `place`. The cut has no width: the tear takes no metal.
///
/// `None` when `from` and `to` are one point (the zone's end has no way), no corner of the
/// outline on that line reaches out past `from`, or an input is not a number.
#[must_use]
pub fn tear_slit(
    from: Point2,
    to: Point2,
    depth: f64,
    ends: &Anchor,
    at: f64,
    outline: &Outline,
    place: &Rigid2,
) -> Option<[Point2; 2]> {
    let n = (to - from).normalized()?.as_vec();
    let corner = ends.origin + ends.dir * at;
    let reach = outline
        .outer()
        .iter()
        .map(scx_planar::Segment::start)
        .filter(|v| (*v - corner).dot(ends.dir).abs() <= ON_END)
        .map(|v| place.point(v).to_vec().dot(n))
        .reduce(f64::max)?;
    let along = from.to_vec().dot(n);
    (reach > along + MIN_REACH).then(|| [from - n * depth, from + n * (reach - along)])
}
