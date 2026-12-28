// Written for solidcorex. Apache-2.0.
//! The ways round a gap that an open band ([`super::band`]) can be read, from the order of its faces
//! alone: nothing is met or built. The closure tries these, and a gap with only one of them has nothing
//! to compare that one with (row `PF11418`).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_surface::Surface;

use super::{absent, metered, out_reversed};
use crate::error::LocalError;

/// One step of a walk: pays for it and asks the stop.
type Step<'a> = dyn FnMut() -> Result<(), LocalError> + 'a;

/// Where round a gap's runs a band can start ([`orders`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum Orders {
    /// At any of its runs.
    Every,
    /// At these runs alone, ascending, each with whether the last side is the first one again.
    Only(Vec<(usize, bool)>),
}

/// The starts `t` from which `round`, the faces of a gap's runs in order, read as an open band's
/// `[cap, end, side_1 .. side_k, end]`, `k >= 2`: no face comes round twice. Two pairs may: the two ends
/// are one face, or `side_k` is `side_1` again, a `plane` a notch cuts.
///
/// So a face met twice leaves the four starts that put its two places so, and no other is looked at.
/// One step for each run, up to the first repeat that leaves none.
pub(super) fn orders<T: Copy + Ord>(
    round: &[T],
    plane: impl Fn(T) -> bool,
    step: &mut Step<'_>,
) -> Result<Orders, LocalError> {
    let n = round.len();
    let none = Orders::Only(Vec::new());
    if n < 5 {
        return Ok(none);
    }
    let mut last: BTreeMap<T, usize> = BTreeMap::new();
    // each face met twice: its two places, and whether it is a plane
    let mut twice: Vec<([usize; 2], bool)> = Vec::new();
    for (i, &f) in round.iter().enumerate() {
        step()?;
        let Some(before) = last.insert(f, i) else {
            continue;
        };
        // a third place of one face, or a third face: one pair of ends and one of sides is all
        if twice.len() == 2 || twice.iter().any(|(at, _)| at[1] == before) {
            return Ok(none);
        }
        twice.push(([before, i], plane(f)));
    }
    let Some(&([first, _], _)) = twice.first() else {
        return Ok(Orders::Every);
    };
    let mut starts: Vec<(usize, bool)> = [1, 2, n - 2, n - 1]
        .into_iter()
        .filter_map(|on| {
            let t = (first + on) % n;
            let mut back = false;
            for (at, plane) in &twice {
                let mut at = at.map(|i| (i + n - t) % n);
                at.sort_unstable();
                let sides = at == [2, n - 2] && *plane;
                if !sides && at != [1, n - 1] {
                    return None;
                }
                back |= sides;
            }
            Some((t, back))
        })
        .collect();
    starts.sort_unstable();
    Ok(Orders::Only(starts))
}

/// Of the gaps that the faces `of` leave with `faces` deleted, the first, in the order of `of`, that
/// exactly one open band could close: the deleted faces it is left by, ascending. `None` where each could be
/// closed by two or more, or by none, and where a gap cannot be read, which the deletion itself tells.
///
/// Each deleted face is walked once and each gap read once, however many of `of` lie in it. One unit of
/// `budget` and a look at `stop` for each step, those that find nothing too.
///
/// # Errors
///
/// A spent budget and [`LocalError::Stopped`].
pub fn one_band_alone(
    body: &Brep,
    faces: &[FaceId],
    of: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<FaceId>>, LocalError> {
    match alone(body, faces, of, &mut || metered(budget, stop, 1)) {
        Err(e) if !e.spent() => Ok(None),
        read => read,
    }
}

/// [`one_band_alone`], each `step` of its walks asked first.
pub(super) fn alone(
    body: &Brep,
    faces: &[FaceId],
    of: &[FaceId],
    step: &mut Step<'_>,
) -> Result<Option<Vec<FaceId>>, LocalError> {
    if of.is_empty() {
        return Ok(None);
    }
    let mut left = BTreeSet::new();
    for &f in faces {
        step()?;
        left.insert(f);
    }
    // the gap each deleted face belongs to, read from the first of `of` in it on
    let mut read = BTreeSet::new();
    for &f in of {
        step()?;
        if read.contains(&f) || !left.contains(&f) {
            continue;
        }
        let gap = piece(body, f, &left, step)?;
        if let Some(round) = round(body, &gap, step)? {
            let plane = |f: FaceId| {
                body.face(f)
                    .is_some_and(|x| matches!(x.surface(), Surface::Plane(_)))
            };
            if let Orders::Only(starts) = orders(&round, plane, step)?
                && starts.len() == 1
            {
                return Ok(Some(gap.into_iter().collect()));
            }
        }
        read.extend(gap);
    }
    Ok(None)
}

/// The faces of `left` joined to `f` by shared edges, `f` with them.
fn piece(
    body: &Brep,
    f: FaceId,
    left: &BTreeSet<FaceId>,
    step: &mut Step<'_>,
) -> Result<BTreeSet<FaceId>, LocalError> {
    let mut gap = BTreeSet::from([f]);
    let mut next = vec![f];
    while let Some(f) = next.pop() {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        for u in face.uses() {
            for fin in u.edge().fins() {
                step()?;
                if left.contains(&fin.face) && gap.insert(fin.face) {
                    next.push(fin.face);
                }
            }
        }
    }
    Ok(gap)
}

/// The faces round `gap` in order, one for each run of its edges on one of them. `None` where its edges
/// are not one cycle over two faces or more. Only the edges of the gap's own faces are looked at.
fn round(
    body: &Brep,
    gap: &BTreeSet<FaceId>,
    step: &mut Step<'_>,
) -> Result<Option<Vec<FaceId>>, LocalError> {
    // each edge of the gap by the vertex it sets out from, the way its neighbour runs it
    let mut from: BTreeMap<VertexId, (FaceId, VertexId)> = BTreeMap::new();
    for &g in gap {
        let face = body.face(g).ok_or_else(|| absent(g.into()))?;
        for u in face.uses() {
            step()?;
            let edge = u.edge();
            let outside = |face: &FaceId| !gap.contains(face);
            // a pole that only the gap's faces use goes with them
            if matches!(edge.shape(), EdgeShape::Collapsed)
                && !edge.fins().any(|n| outside(&n.face))
            {
                continue;
            }
            if edge.fins().count() != 2 {
                return Ok(None);
            }
            let Some(fin) = edge.fins().find(|n| outside(&n.face)) else {
                continue;
            };
            let sense: Sense = if out_reversed(body, fin.face)? {
                fin.sense.reversed()
            } else {
                fin.sense
            };
            let geom = edge.geometry();
            if from
                .insert(geom.start(sense), (fin.face, geom.end(sense)))
                .is_some()
            {
                return Ok(None);
            }
        }
    }
    let Some(&start) = from.keys().next() else {
        return Ok(None);
    };
    let (mut at, mut seen) = (start, 0);
    let mut runs: Vec<FaceId> = Vec::new();
    loop {
        step()?;
        let Some(&(face, to)) = from.get(&at) else {
            return Ok(None);
        };
        seen += 1;
        if runs.last() != Some(&face) {
            runs.push(face);
        }
        at = to;
        if at == start {
            break;
        }
        // round again without the start: two edges run into one vertex
        if seen == from.len() {
            return Ok(None);
        }
    }
    if seen != from.len() {
        return Ok(None);
    }
    // the first run goes on over the start
    if runs.len() > 1 && runs.first() == runs.last() {
        runs.pop();
    }
    Ok((runs.len() > 1).then_some(runs))
}
