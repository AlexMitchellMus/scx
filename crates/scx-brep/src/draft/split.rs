// Written for solidcorex. Apache-2.0.
//! An edge cut in two at a parameter of its curve: [`Draft::split_edge`].
//!
//! The edge keeps its id, its curve and its start, and now ends at a new vertex on the curve
//! at `t`; a new edge on the same curve runs from that vertex to the old end. Each face's use
//! of the edge becomes two uses in a row, in the loop's direction: the old edge's piece and
//! the new one's, each over its own part of the interval, with the same pcurve (a pcurve runs
//! over the edge's own interval, so a piece of it is the pcurve over the piece). The new
//! edge's fins are the old one's, in their radial order, and it keeps the old edge's
//! recorded accuracy. The point set of the body is the same; only the edge's run is cut.
//!
//! The new vertex and edge are recorded as pieces of the old edge ([`Origin::Edge`]).
//!
//! The inverse of [`Draft::join_edges_at`] where the edge's curve is the one both pieces lie
//! on.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;

use super::Draft;
use crate::changes::Origin;
use crate::error::{Absent, TableFull};
use crate::id::{EdgeId, VertexId};
use crate::record::{EdgeGeom, EdgeShape, EdgeUse, UseGeom, VertexRecord};

/// Why [`Draft::split_edge`] refused. The draft is unchanged.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SplitError {
    /// The draft holds no such edge.
    Absent(Absent),
    /// The edge has no curve (collapsed, or its curve not yet attached).
    NoCurve {
        /// The edge.
        edge: EdgeId,
    },
    /// The parameter is not strictly inside the edge's interval.
    NotInside {
        /// The edge.
        edge: EdgeId,
        /// The parameter asked.
        t: f64,
    },
    /// A table has no id left.
    Full(TableFull),
}

impl SplitError {
    /// The kind: [`ErrorKind::Refused`] for an absent edge, one with no curve or a parameter
    /// not inside it, [`ErrorKind::Exhausted`] for a full table.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Absent(_) | Self::NoCurve { .. } | Self::NotInside { .. } => ErrorKind::Refused,
            Self::Full(e) => e.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Absent(_) => "split_edge_absent",
            Self::NoCurve { .. } => "split_edge_no_curve",
            Self::NotInside { .. } => "split_edge_not_inside",
            Self::Full(e) => e.name(),
        }
    }
}

impl fmt::Display for SplitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Absent(e) => write!(f, "split edge: {e}"),
            Self::NoCurve { edge } => write!(f, "split edge: edge {edge} has no curve"),
            Self::NotInside { edge, t } => {
                write!(f, "split edge: {t} is not inside edge {edge}'s interval")
            }
            Self::Full(e) => write!(f, "split edge: {e}"),
        }
    }
}

impl core::error::Error for SplitError {}

impl Draft {
    /// Cuts `edge` in two at its curve's parameter `t` (module docs): `edge` runs from its
    /// start to a new vertex at `t`, and the returned new edge from there to its old end.
    ///
    /// # Errors
    ///
    /// [`SplitError`], leaving the draft unchanged.
    pub fn split_edge(&mut self, edge: EdgeId, t: f64) -> Result<(VertexId, EdgeId), SplitError> {
        let g = self.t.edges.get(edge).ok_or_else(|| {
            SplitError::Absent(Absent {
                entity: edge.into(),
            })
        })?;
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return Err(SplitError::NoCurve { edge });
        };
        if self.pending.contains(&edge) {
            return Err(SplitError::NoCurve { edge });
        }
        let (Some(first), Some(second)) = (
            Extent1d::new(interval.min(), t),
            Extent1d::new(t, interval.max()),
        ) else {
            return Err(SplitError::NotInside { edge, t });
        };
        if !(t > interval.min() && t < interval.max()) {
            return Err(SplitError::NotInside { edge, t });
        }
        let curve = curve.clone();
        let point = curve.point(t);
        let [start, end] = g.ends;
        let accuracy = g.accuracy.clone();
        let fins = self
            .t
            .adjacency
            .get(edge)
            .map_or_else(Default::default, |a| a.fins.clone());
        let mut faces: Vec<_> = fins.iter().map(|f| f.face).collect();
        faces.sort_unstable();
        faces.dedup();

        let mut vertex = VertexRecord::new(point);
        vertex.accuracy.clone_from(&accuracy);
        let v = self.add_vertex(vertex).map_err(SplitError::Full)?;
        let mut piece = EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: second,
            },
            [v, end],
        );
        piece.accuracy.clone_from(&accuracy);
        let new = self.add_edge(piece).map_err(SplitError::Full)?;
        if let Some(geom) = self.edge_mut(edge) {
            geom.shape = EdgeShape::Curve {
                curve,
                interval: first,
            };
            geom.ends = [start, v];
        }
        for face in faces {
            self.edit_face(face, |f| {
                for l in &mut f.loops {
                    let mut uses = Vec::with_capacity(l.uses.len() + 1);
                    for u in l.uses.drain(..) {
                        if u.edge != edge {
                            uses.push(u);
                            continue;
                        }
                        let part = |id: EdgeId, over: Extent1d| {
                            let geom = match &u.geom {
                                UseGeom::Pcurve { curve, .. } => UseGeom::Pcurve {
                                    curve: curve.clone(),
                                    interval: over,
                                },
                                g @ UseGeom::Point(_) => g.clone(),
                            };
                            let mut out = EdgeUse::new(id, u.sense, geom);
                            out.bound.clone_from(&u.bound);
                            out
                        };
                        let (a, b) = (part(edge, first), part(new, second));
                        match u.sense {
                            Sense::Forward => uses.extend([a, b]),
                            Sense::Reversed => uses.extend([b, a]),
                        }
                    }
                    l.uses = uses;
                }
            });
        }
        // the new edge's fins in the old one's radial order
        if let Some(adj) = self.adjacency_mut(new) {
            adj.fins = fins;
        }
        // both pieces of `edge`; the draft holds them, so neither refuses
        let _ = self.derive(v, Origin::Edge(edge));
        let _ = self.derive(new, Origin::Edge(edge));
        Ok((v, new))
    }
}
