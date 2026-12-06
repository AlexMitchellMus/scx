// Written for solidcorex. Apache-2.0.
//! A sheet's own pass (the 12-06 PF1467 ruling): before the sheets are stitched to each
//! other, each sheet's own vertices within coincidence of each other are one vertex, and its
//! own open edges with the same ends within coincidence of each other are one edge, a seam
//! its faces then use twice.
//!
//! | solidcore at the pin (`heal/stitch/p2.rs`) | here |
//! |---|---|
//! | `do_stitching_body`: every coincident vertex pair glued, whatever face or sheet it lies on | [`identify_own`]: each component of "within coincidence" of one sheet is one vertex, kept by the merged-points rule |
//! | `glue_or_squeeze`: a common edge shorter than twice the pair's distance is squeezed away | such an edge is refused, [`StitchRefusal::VerticesWithinCoincidence`]: no squeeze (a lower bound on its length, through its midpoint, decides it up front) |
//! | `glue_edges_at_vertex`: edges with the same glued ends, a 5-sample distance | the edge stage's join, its candidates two open edges of the sheet, the gap certified |
//!
//! Sheet 0's pass is composed into the result's changes; another sheet's pass keeps the
//! ids it does not merge, so the copy's lineage names its entities, and the vertices and
//! edges it merges are in the report ([`StitchReport::identified`](crate::StitchReport),
//! [`StitchReport::joined`](crate::StitchReport)), not in the lineage, as a sliver is.

use std::collections::BTreeMap;

use scx_brep::op::{Raise, Warning};
use scx_brep::{Brep, Changes, Document, EdgeId, EdgeShape, Entity, Operand, VertexId};
use scx_num::budget::{Budget, Stop};

use crate::error::{StitchDefect, StitchError, StitchRefusal, StitchUnsupported};
use crate::points::{Group, Item, chained_own, identify_own};
use crate::report::{Identified, Joined, Left};
use crate::stitch::{Build, Index, group_of, sheet_items};

/// Work charged per edge read.
const UNIT: u64 = 1;

/// A sheet after its own pass, and what the pass did, in the sheet's ids.
pub(crate) struct Own {
    /// The sewn sheet.
    pub(crate) body: Brep,
    /// Its changes from the sheet.
    pub(crate) changes: Changes,
    identified: Vec<Identified>,
    joined: Vec<Joined>,
    left: Vec<Left>,
    warnings: Vec<Warning>,
    raised: Vec<Raise>,
}

/// Sheet `s` (operand `operand`) after its own pass, or `None` when no two of its vertices
/// lie within coincidence of each other (the sheet is used as it is).
///
/// # Errors
///
/// [`StitchRefusal::VerticesWithinCoincidence`] for two such vertices joined by an edge that
/// may be shorter than twice their distance (the pin squeezes it; not here);
/// [`StitchUnsupported::Chain`] for a component with a vertex beyond coincidence of its kept
/// one; and the edge stage's errors for the joins.
pub(crate) fn own(
    s: &Brep,
    operand: Operand,
    gap: Option<f64>,
    zone: f64,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Own>, StitchError> {
    let at = Operand::from_raw(0);
    let items = sheet_items(s, at, gap, zone);
    let groups = identify_own(&items, budget, stop).map_err(|e| named(e, operand))?;
    if groups.is_empty() {
        return Ok(None);
    }
    short(s, &items, &groups, budget).map_err(|e| named(e, operand))?;
    chained_own(&items, &groups).map_err(|e| named(e, operand))?;
    let start = [0, items.len()];
    let ix = Index {
        items: &items,
        start: &start,
        group_of: group_of(items.len(), &groups),
    };
    let sheets = [s];
    let mut b = Build {
        sheets: &sheets,
        ix: &ix,
        groups: &groups,
        draft: s.edit(),
        at: vec![None; items.len()],
        group_at: vec![None; groups.len()],
        edge_at: vec![BTreeMap::new()],
        edge_name: BTreeMap::new(),
        face_name: BTreeMap::new(),
        gap,
        own: true,
    };
    let run = |b: &mut Build<'_>, budget: &mut Budget| {
        b.vertices()?;
        let (mut warnings, mut raised, identified) = b.accuracy(zone, budget, stop)?;
        let edges = b.edges(zone, doc, budget, stop, &mut warnings, &mut raised)?;
        Ok::<_, StitchError>((warnings, raised, identified, edges))
    };
    let (warnings, raised, identified, edges) =
        run(&mut b, budget).map_err(|e| named(e, operand))?;
    let (body, changes) = b
        .draft
        .finish(&doc)
        .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))?;
    Ok(Some(Own {
        body,
        changes,
        identified,
        joined: edges.joined,
        left: edges.left,
        warnings,
        raised,
    }))
}

/// Refuses a group two of whose members one edge joins when the edge may be shorter than
/// twice their distance: its length is at least the path through its midpoint, and below
/// that the pin squeezes the edge away (`glue_or_squeeze`), which this pass does not.
fn short(
    s: &Brep,
    items: &[Item],
    groups: &[Group],
    budget: &mut Budget,
) -> Result<(), StitchError> {
    let mut group: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (g, gr) in groups.iter().enumerate() {
        for &m in &gr.members {
            if let Some(it) = items.get(m) {
                group.insert(it.vertex, g);
            }
        }
    }
    for e in s.edges() {
        budget.charge(UNIT)?;
        let [a, b] = e.ends();
        if a == b || !group.contains_key(&a) || group.get(&a) != group.get(&b) {
            continue;
        }
        let (Some(pa), Some(pb)) = (s.vertex(a), s.vertex(b)) else {
            return Err(StitchError::Defect(StitchDefect::Draft));
        };
        let dist = pa.point().distance(pb.point());
        let long = match &e.geometry().shape {
            EdgeShape::Curve { curve, interval } => {
                let [p, m, q] =
                    [interval.min(), interval.mid(), interval.max()].map(|t| curve.point(t));
                p.distance(m) + m.distance(q) >= 2.0 * dist
            }
            EdgeShape::Collapsed => false,
        };
        if !long {
            return Err(StitchError::Refused(
                StitchRefusal::VerticesWithinCoincidence {
                    operand: Operand::from_raw(0),
                    vertices: [a.min(b), a.max(b)],
                },
            ));
        }
    }
    Ok(())
}

impl Own {
    /// What the pass did, in the result's ids through the stitch's build `b` (sheet `i`'s
    /// vertices and edges), onto the stitch's report: an edge the stitch has since cut or
    /// merged is no longer named.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn carry(
        &self,
        i: u32,
        b: &Build<'_>,
        identified: &mut Vec<Identified>,
        joined: &mut Vec<Joined>,
        left: &mut Vec<Left>,
        warnings: &mut Vec<Warning>,
        raised: &mut Vec<Raise>,
    ) -> Result<(), StitchError> {
        let k = i as usize;
        let operand = Operand::from_raw(i);
        let edge = |e: EdgeId| b.edge_of(k, e).ok().filter(|&x| b.draft.edge(x).is_some());
        let entity = |x: Entity| match x {
            Entity::Vertex(v) => b.vertex_of(k, v).ok().map(Entity::Vertex),
            Entity::Edge(e) => edge(e).map(Entity::Edge),
            _ => None,
        };
        for id in &self.identified {
            identified.push(Identified {
                vertex: b.vertex_of(k, id.vertex)?,
                members: id.members.iter().map(|&(_, v)| (operand, v)).collect(),
                kept: (operand, id.kept.1),
                spread: id.spread,
            });
        }
        joined.extend(self.joined.iter().filter_map(|j| {
            edge(j.edge).map(|e| Joined {
                edge: e,
                gap: j.gap,
            })
        }));
        let open = |e: EdgeId| b.draft.edge(e).is_some_and(|x| x.fins().count() == 1);
        for l in &self.left {
            match l {
                Left::Ambiguous { edge: e, partners } => {
                    if let Some(e) = edge(*e).filter(|&e| open(e)) {
                        let mut partners: Vec<EdgeId> =
                            partners.iter().filter_map(|&p| edge(p)).collect();
                        partners.sort_unstable();
                        left.push(Left::Ambiguous { edge: e, partners });
                    }
                }
                Left::Undecided {
                    edge: e,
                    with,
                    lower,
                    upper,
                    allowance,
                } => {
                    if let (Some(e), Some(with)) = (edge(*e).filter(|&e| open(e)), entity(*with)) {
                        left.push(Left::Undecided {
                            edge: e,
                            with,
                            lower: *lower,
                            upper: *upper,
                            allowance: *allowance,
                        });
                    }
                }
            }
        }
        warnings.extend(self.warnings.iter().filter_map(|w| {
            entity(w.entity).map(|entity| Warning {
                entity,
                kind: w.kind,
            })
        }));
        raised.extend(self.raised.iter().filter_map(|r| {
            entity(r.entity).map(|entity| Raise {
                entity,
                before: r.before,
                after: r.after,
            })
        }));
        Ok(())
    }
}

/// `e` with the own pass's operand (0) named `operand`.
fn named(e: StitchError, operand: Operand) -> StitchError {
    let o = |x: Operand| {
        if x == Operand::from_raw(0) {
            operand
        } else {
            x
        }
    };
    match e {
        StitchError::Refused(r) => StitchError::Refused(match r {
            StitchRefusal::VerticesWithinCoincidence {
                operand: x,
                vertices,
            } => StitchRefusal::VerticesWithinCoincidence {
                operand: o(x),
                vertices,
            },
            StitchRefusal::RegionsMeet { edges } => StitchRefusal::RegionsMeet {
                edges: edges.map(|(x, e)| (o(x), e)),
            },
            r => r,
        }),
        StitchError::Unsupported(u) => StitchError::Unsupported(match u {
            StitchUnsupported::Chain {
                operand: x,
                vertices,
            } => StitchUnsupported::Chain {
                operand: o(x),
                vertices,
            },
            StitchUnsupported::Edges {
                operand: x,
                edge,
                why,
            } => StitchUnsupported::Edges {
                operand: o(x),
                edge,
                why,
            },
            StitchUnsupported::Undecided { operand: x, edge } => StitchUnsupported::Undecided {
                operand: o(x),
                edge,
            },
            u => u,
        }),
        StitchError::Defect(StitchDefect::Query { operand: x, at }) => {
            StitchError::Defect(StitchDefect::Query { operand: o(x), at })
        }
        e => e,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn named_moves_only_operand_zero() {
        let e = StitchError::Refused(StitchRefusal::VerticesWithinCoincidence {
            operand: Operand::from_raw(0),
            vertices: [VertexId::from_raw(1), VertexId::from_raw(2)],
        });
        assert_eq!(
            named(e, Operand::from_raw(3)),
            StitchError::Refused(StitchRefusal::VerticesWithinCoincidence {
                operand: Operand::from_raw(3),
                vertices: [VertexId::from_raw(1), VertexId::from_raw(2)],
            })
        );
    }
}
