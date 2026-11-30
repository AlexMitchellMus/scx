// Written for solidcorex. Apache-2.0.
//! Ordering picked pieces into a member's path: the pin's `orient(&mut [Piece])` as a
//! function from the picks to scx-make's [`Path`].
//!
//! The picks come in the order the user picked them, each drawn whichever way it was drawn.
//! The order is kept (picks are not sorted); a piece is reversed where that makes it run on
//! from the one before:
//!
//! - the first is reversed when its start is nearer the second piece than its end is;
//! - each later one is reversed when its end is nearer the last end than its start is.
//!
//! The path is then [`Path::new`]'s: every gap within the resolution, every piece valid.
//! A member's path is a tangent chain with two ends, so a corner is
//! [`FramesError::NotTangent`] and a path that ends where it starts is
//! [`FramesError::Closed`]. The tangent test is scx-make's G1 rule
//! ([`G1_TANGENTS`](scx_make::G1_TANGENTS)), the one the sweep uses, not a second one.

use scx_make::{Path, Piece, Stop, frames};
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;

use crate::error::FramesError;

/// The piece run the other way: the same points, from its end to its start.
///
/// A line swaps its ends. An arc or helix starts at its end and runs the same angle about
/// the reversed axis; a helix keeps its rise per radian, which along the reversed axis
/// carries it back down.
///
/// # Errors
///
/// [`FramesError::Path`] for a piece that is not valid at `res`.
pub fn reversed(piece: &Piece, res: Resolution) -> Result<Piece, FramesError> {
    let (_, end) = ends(piece, res)?;
    Ok(match *piece {
        Piece::Line { from, to } => Piece::Line { from: to, to: from },
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } => Piece::Arc {
            centre,
            axis: -axis,
            start: end,
            angle,
        },
        Piece::Helix {
            centre,
            axis,
            angle,
            rise,
            ..
        } => Piece::Helix {
            centre,
            axis: -axis,
            start: end,
            angle,
            rise,
        },
    })
}

/// A piece's start and end points, as the path's own stations give them.
fn ends(piece: &Piece, res: Resolution) -> Result<(Point3, Point3), FramesError> {
    let one = Path::new(core::slice::from_ref(piece), res)?;
    match frames(&one, &[Stop::At(0.0), Stop::At(1.0)])?.as_slice() {
        [a, b] => Ok((a.at, b.at)),
        _ => Err(FramesError::Path(scx_make::FrameError::Pieces(0))),
    }
}

/// The member path through `picks` in the order given, each piece run the way that joins it
/// to the one before (module docs).
///
/// # Errors
///
/// [`FramesError::Path`] for no picks or too many, a piece that is not valid, or a gap past
/// the resolution between consecutive picks after orienting; [`FramesError::NotTangent`] at
/// the first corner; [`FramesError::Closed`] for a path that ends where it starts.
pub fn order(picks: &[Piece], res: Resolution) -> Result<Path, FramesError> {
    let mut placed: Vec<(Piece, Point3, Point3)> = Vec::with_capacity(picks.len());
    for p in picks {
        let (a, b) = ends(p, res)?;
        placed.push((*p, a, b));
    }
    if let [first, second, ..] = placed.as_mut_slice() {
        let near = |q: Point3| q.distance(second.1).min(q.distance(second.2));
        if near(first.1) < near(first.2) {
            *first = (reversed(&first.0, res)?, first.2, first.1);
        }
    }
    let mut pieces = Vec::with_capacity(placed.len());
    let mut last: Option<Point3> = None;
    for (piece, a, b) in placed {
        let piece = match last {
            Some(end) if b.distance(end) < a.distance(end) => {
                last = Some(a);
                reversed(&piece, res)?
            }
            _ => {
                last = Some(b);
                piece
            }
        };
        pieces.push(piece);
    }
    let path = Path::new(&pieces, res)?;
    chain(&path, res)?;
    Ok(path)
}

/// `path` is a tangent chain with two ends.
pub(crate) fn chain(path: &Path, res: Resolution) -> Result<(), FramesError> {
    if let Some((index, corner)) = path
        .joints()
        .enumerate()
        .find_map(|(i, (_, _, c))| c.map(|c| (i, c)))
    {
        return Err(FramesError::NotTangent {
            index,
            angle: corner.angle,
        });
    }
    if path.is_closed(res) {
        return Err(FramesError::Closed);
    }
    Ok(())
}
