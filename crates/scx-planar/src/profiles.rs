// Written for solidcorex. Apache-2.0.
//! [`find_profiles`]: the closed regions a drawing's lines and arcs bound (research 79 `SK3d`).
//!
//! The pin's `AS/profiles.rs` finds a sketch's profiles by the "first clockwise turn" rule
//! over a planar graph. Here the graph is [`boolean`](crate::boolean)'s arrangement of the
//! drawing against itself, so the cutting, the vertices and the loops are one mechanism:
//!
//! 1. **Join.** [`join`] chains pieces whose ends lie within the resolution, each join
//!    reported with its gap (DX9), so a drawing whose ends miss closes exactly.
//! 2. **Cut.** Every piece is cut at every crossing, touch and end of another piece
//!    ([`Atom`](crate::Atom), the arrangement's cuts), and pieces on one curve between the
//!    same two vertices (a line drawn twice, an arc drawn both ways) are one edge.
//! 3. **Prune.** An edge whose two sides are the same face (a bridge, which a dangling
//!    end is the commonest case of) bounds no area and is dropped.
//! 4. **Faces.** Each remaining edge is walked both ways; at a vertex the walk takes the
//!    first edge met turning clockwise from the way back, so every bounded face is a
//!    counter-clockwise loop and the outside of each connected piece is a clockwise one.
//! 5. **Regions.** A clockwise loop inside a counter-clockwise one of another piece is a
//!    hole of the innermost such loop; one inside none is the outside and is left out. A
//!    circle inside a rectangle therefore gives the rectangle with a hole, and the disc.
//!
//! Nothing but the resolution is a tolerance: crossings are certified and a meet the
//! certificate cannot settle is [`ProfilesError::Undecided`].

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;

use std::collections::{BTreeMap, BTreeSet};

use crate::boolean::{Geo, Kept, Pair, Sub, Touches, Unplaced, cut, pieces, regions, trace};
use crate::{Atom, Join, JoinError, Region, RegionBooleanError, Segment, Which, join};

/// One closed region of a drawing, with the pieces that bound it.
#[derive(Debug, Clone)]
pub struct Profile {
    /// The region: its outer loop and the holes inside it.
    pub region: Region,
    /// The input pieces on the outer loop (any part of a piece counts), least first.
    pub outer_pieces: Vec<usize>,
    /// For each hole of the region, the input pieces on it, least first.
    pub hole_pieces: Vec<Vec<usize>>,
}

/// What [`find_profiles`] found.
#[derive(Debug, Clone)]
pub struct Profiles {
    /// The regions, ordered by the least piece on the outer loop, then by area.
    pub profiles: Vec<Profile>,
    /// Every join made before cutting, with the gap it closed.
    pub joins: Vec<Join>,
}

/// Why [`find_profiles`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ProfilesError {
    /// A piece has a coordinate that is not finite.
    Join(JoinError),
    /// The arrangement has no answer ([`RegionBooleanError`] says why: an undecided meet,
    /// the budget, the stop, an ellipse arc or a cubic).
    Arrangement(RegionBooleanError),
}

impl core::fmt::Display for ProfilesError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Join(e) => write!(f, "{e}"),
            Self::Arrangement(e) => write!(f, "{e}"),
        }
    }
}

impl core::error::Error for ProfilesError {}

impl From<RegionBooleanError> for ProfilesError {
    fn from(e: RegionBooleanError) -> Self {
        Self::Arrangement(e)
    }
}

/// The closed regions bounded by `pieces`, drawn as lines, arcs and circles.
///
/// Pieces may cross, touch, overlap, be drawn twice or in either direction, and have ends
/// that miss by up to the resolution. Open pieces and dangling ends bound nothing and are
/// left out. The answer does not depend on the order or direction of the pieces except in
/// the order of the list. Work is a budget unit per pair of pieces crossed.
///
/// # Errors
///
/// - [`ProfilesError::Join`] for a piece that is not finite.
/// - [`ProfilesError::Arrangement`] where a meet is undecided, the budget or the stop ends
///   the work, a piece is an ellipse arc or a cubic, or a clockwise loop does not make a
///   hole (it touches itself).
pub fn find_profiles(
    pieces_in: &[Segment],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Profiles, ProfilesError> {
    if pieces_in.iter().any(Segment::is_general) {
        return Err(RegionBooleanError::GeneralCurve.into());
    }
    let joined = join(pieces_in, res).map_err(ProfilesError::Join)?;
    let mut all: Vec<Atom> = Vec::new();
    for chain in &joined.chains {
        for (seg, m) in chain.segments.iter().zip(&chain.members) {
            all.extend(Atom::split(*seg, Which::A, m.piece));
        }
    }
    let cuts = cut(&all, res, Touches::Decided, budget, stop)?;
    let groups = pieces(&all, &cuts, res.zone().mm());
    let edges = edges_of(&groups);
    let bridges = bridges(&edges);
    let mut kept: Vec<Kept> = Vec::new();
    for (e, edge) in edges.iter().enumerate() {
        if bridges.get(e).copied().unwrap_or(false) || edge.from.id == edge.to.id {
            continue;
        }
        kept.push(edge.clone());
        kept.push(Kept {
            from: edge.to,
            to: edge.from,
            geo: match edge.geo {
                Geo::Arc { c, r, ccw } => Geo::Arc { c, r, ccw: !ccw },
                line @ Geo::Line => line,
            },
            faces: edge.faces.clone(),
        });
    }
    let loops = trace(&kept, Touches::Decided)?;
    let through = two_exits(&kept);
    let built = regions(&loops, &through, Unplaced::Drop, Touches::Decided, res)?;
    let mut profiles: Vec<Profile> = built
        .into_iter()
        .map(|b| Profile {
            region: b.region,
            outer_pieces: sorted(b.outer_faces.a),
            hole_pieces: b.hole_faces.into_iter().map(|h| sorted(h.a)).collect(),
        })
        .collect();
    profiles.sort_by(|p, q| {
        p.outer_pieces
            .first()
            .cmp(&q.outer_pieces.first())
            .then(p.region.area().total_cmp(&q.region.area()))
    });
    Ok(Profiles {
        profiles,
        joins: joined.joins,
    })
}

fn sorted(mut v: Vec<usize>) -> Vec<usize> {
    v.sort_unstable();
    v.dedup();
    v
}

/// The vertices where exactly two kept pieces leave: an edge passing through, where two
/// pieces of one curve are one segment.
fn two_exits(kept: &[Kept]) -> BTreeSet<usize> {
    let mut degree: BTreeMap<usize, usize> = BTreeMap::new();
    for k in kept {
        *degree.entry(k.from.id).or_default() += 1;
    }
    degree
        .into_iter()
        .filter(|&(_, d)| d == 2)
        .map(|(v, _)| v)
        .collect()
}

/// One edge for each group of coinciding pieces, from the first piece's start to its end,
/// carrying the input pieces of the group.
fn edges_of(groups: &[Vec<Sub>]) -> Vec<Kept> {
    groups
        .iter()
        .filter_map(|g| {
            let rep = g.first()?;
            let mut a: Vec<usize> = g.iter().map(|s| s.face).collect();
            a.sort_unstable();
            a.dedup();
            Some(Kept {
                from: rep.from,
                to: rep.to,
                geo: rep.geo,
                faces: Pair { a, b: Vec::new() },
            })
        })
        .collect()
}

/// Which edges are bridges: removing one disconnects its ends (an edge between two
/// vertices that no cycle passes through). Depth-first low-link search over edges, with
/// no recursion; parallel edges are cycles, not bridges.
fn bridges(edges: &[Kept]) -> Vec<bool> {
    let mut adj: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (e, k) in edges.iter().enumerate() {
        if k.from.id == k.to.id {
            continue;
        }
        adj.entry(k.from.id).or_default().push((k.to.id, e));
        adj.entry(k.to.id).or_default().push((k.from.id, e));
    }
    let mut is_bridge = vec![false; edges.len()];
    let mut order: BTreeMap<usize, usize> = BTreeMap::new();
    let mut low: BTreeMap<usize, usize> = BTreeMap::new();
    for &root in adj.keys() {
        if order.contains_key(&root) {
            continue;
        }
        // Stack of (vertex, edge it was entered by, next neighbour to try).
        let mut stack: Vec<(usize, Option<usize>, usize)> = vec![(root, None, 0)];
        order.insert(root, order.len());
        low.insert(root, order.len() - 1);
        while let Some(&(v, via, next)) = stack.last() {
            let nbrs = adj.get(&v).map_or(&[][..], Vec::as_slice);
            if let Some(&(w, e)) = nbrs.get(next) {
                if let Some(top) = stack.last_mut() {
                    top.2 += 1;
                }
                if Some(e) == via {
                    continue;
                }
                if let Some(&ow) = order.get(&w) {
                    let lv = low.entry(v).or_insert(ow);
                    *lv = (*lv).min(ow);
                } else {
                    let n = order.len();
                    order.insert(w, n);
                    low.insert(w, n);
                    stack.push((w, Some(e), 0));
                }
            } else {
                stack.pop();
                if let (Some(&(parent, _, _)), Some(e)) = (stack.last(), via) {
                    let lv = low.get(&v).copied().unwrap_or(0);
                    let lp = low.entry(parent).or_insert(lv);
                    *lp = (*lp).min(lv);
                    if lv > order.get(&parent).copied().unwrap_or(0)
                        && let Some(b) = is_bridge.get_mut(e)
                    {
                        *b = true;
                    }
                }
            }
        }
    }
    is_bridge
}
