// Written for solidcorex. Apache-2.0.
//! The patch two rounds make where they turn a corner of the face they both roll on (row PF12378):
//! a slot right through a block, its floor and its walls rounded against the block's end. The
//! edge where floor and wall meet stands on that end and stays sharp, so the two rounds run to its
//! last point and a patch turns about it between them, from that point to an arc on the end.
//!
//! The patch is no round: it has one support, the face both rounds roll on, and no edge of its own.
//! It comes off with the two and the blend of their edges makes it again, as a corner's ball. Its
//! offset by itself is no patch of the moved rounds: the point it closes in would open.
//!
//! The pin takes the rounds off and puts them back the same way
//! (`offset::offset_faces::OffsetFacesExecutive::collect` and `reblend`).

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::Size as AskSize;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId, VertexId};
use scx_local::blend::Recognised;
use scx_num::budget::Budget;
use scx_num::units::Length;
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

use super::{Carried, Route, feet, identified, rules};
use crate::error::OffsetError;

/// A turn's patch and the two rounds it lies between.
#[derive(Debug, Clone, Copy)]
pub(super) struct Turn {
    pub(super) face: FaceId,
    pub(super) rounds: [FaceId; 2],
}

impl Turn {
    /// The patch as it goes with its rounds, of `size`: not made again itself.
    pub(super) fn carried(self, size: AskSize) -> Carried {
        Carried {
            face: self.face,
            supports: [self.face, self.face],
            size,
            section: Section::Circle,
            route: Route::Exact(None),
            linked: true,
            picked: false,
            stretches: None,
        }
    }
}

/// Whether a turn's patch, or a round beside one, may lie on `s`.
fn curved(s: &Surface) -> bool {
    match s {
        Surface::Cylinder(_) | Surface::Torus(_) | Surface::Nurbs(_) => true,
        Surface::Procedural(p) => matches!(p.definition(), Definition::Blend(_)),
        _ => false,
    }
}

/// The face `f` as a turn's patch (module docs), read from the faces round it alone: three edges, one on
/// a face both rounds roll on, and one on each round, these two from one point off that face.
/// `None` for any other face.
pub(super) fn read(body: &Brep, f: FaceId) -> Option<Turn> {
    let face = body.face(f)?;
    if !curved(face.surface()) || matches!(face.surface(), Surface::Cylinder(_)) {
        return None;
    }
    let mut sides: Vec<(FaceId, [VertexId; 2])> = Vec::with_capacity(3);
    for u in face.uses() {
        let edge = u.edge();
        if matches!(edge.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let mut others = edge.fins().map(|n| n.face).filter(|&g| g != f);
        let (Some(g), None) = (others.next(), others.next()) else {
            return None;
        };
        if sides.len() == 3 {
            return None;
        }
        sides.push((g, edge.ends()));
    }
    let [a, b, c] = sides[..] else { return None };
    // the faces `g` rolls on, as its rulings tell
    let rolls = |g: FaceId, on: FaceId| {
        body.face(g).is_some_and(|h| {
            curved(h.surface())
                && h.uses().any(|u| {
                    u.edge().fins().any(|n| n.face == on)
                        && (rules(h.surface(), u.edge().shape())
                            || !matches!(h.surface(), Surface::Cylinder(_) | Surface::Torus(_)))
                })
        })
    };
    for [on, p, q] in [[a, b, c], [b, c, a], [c, a, b]] {
        let tip = p.1.iter().find(|v| q.1.contains(v));
        if tip.is_some_and(|v| !on.1.contains(v))
            && p.0 != q.0
            && rolls(p.0, on.0)
            && rolls(q.0, on.0)
        {
            return Some(Turn {
                face: f,
                rounds: [p.0, q.0],
            });
        }
    }
    None
}

/// The turns the rounds of `carried` end on, put in `turns`, and the rounds across them not carried yet,
/// each with its chain. Neither the patch nor a round across is asked itself.
///
/// # Errors
///
/// A stop or a spent budget.
pub(super) fn reached(
    body: &Brep,
    asked: &BTreeMap<FaceId, Length>,
    carried: &[Carried],
    turns: &mut BTreeMap<FaceId, Turn>,
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BTreeSet<FaceId>, OffsetError> {
    let has: BTreeSet<FaceId> = carried.iter().map(|c| c.face).collect();
    let mut more = BTreeSet::new();
    for c in carried {
        if !matches!(c.size, AskSize::Radius(_)) || matches!(c.route, Route::Moved(_)) {
            continue;
        }
        let Some(face) = body.face(c.face) else {
            continue;
        };
        for g in face.uses().flat_map(|u| u.edge().fins().map(|n| n.face)) {
            feet::pay((&mut *balance, cx.stop))?;
            cx.scratch.note_charged(1);
            if g == c.face
                || c.supports.contains(&g)
                || has.contains(&g)
                || asked.contains_key(&g)
                || turns.contains_key(&g)
            {
                continue;
            }
            let Some(turn) = read(body, g) else { continue };
            turns.insert(g, turn);
            for r in turn.rounds {
                if has.contains(&r) || more.contains(&r) {
                    continue;
                }
                more.insert(r);
                let read = cx.metered(&mut *balance, |cx| identified(body, r, cx))?;
                if let Recognised::Found(chain) = read {
                    more.extend(chain.faces().iter().copied().filter(|f| !has.contains(f)));
                }
            }
        }
    }
    Ok(more)
}
