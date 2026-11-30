// Written for solidcorex. Apache-2.0.
//! Beads for a set of picked joints (research 86, task WE2).
//!
//! [`beads`] lays [`bead`] along every picked joint of one body with one crown (a weld has one
//! profile). Each bead is a function of its own joint, the body and the crown alone, so the
//! beads are the same whatever order the joints are listed in or what else is picked, and the
//! failures are reported as a set sorted by edge, not as the first one met.
//!
//! Two beads on joints that share a vertex are a corner this build does not make: the
//! straight prisms would leave the corner empty (or overlap there), so the pair is refused
//! ([`BeadsError::MeetAtVertex`]), including edges that continue each other in a line, which
//! this build does not tell apart (research 86, WE2 as built).

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, VertexId};
use scx_num::units::Length;

use crate::bead::{Bead, Joint, bead};
use crate::error::{BeadError, JointFailure};
use crate::section::Crown;

/// Why no beads were made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BeadsError {
    /// No joint was picked.
    NoJoints,
    /// An edge is picked twice (the smallest such edge): its bead would be made twice.
    TwiceListed {
        /// The edge.
        edge: EdgeId,
    },
    /// Some joints have no bead, each with its cause, sorted by edge. Nothing is built for
    /// the others: the call is all or nothing.
    Joints(Vec<JointFailure>),
    /// Two picked joints share a vertex: the corner between their beads is not built. The
    /// smallest such vertex and its two smallest edges.
    MeetAtVertex {
        /// The vertex.
        vertex: VertexId,
        /// The two edges, in id order.
        edges: [EdgeId; 2],
    },
    /// The caller stopped the work.
    Stopped,
}

impl BeadsError {
    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoJoints => "no_joints",
            Self::TwiceListed { .. } => "twice_listed",
            Self::Joints(_) => "joints",
            Self::MeetAtVertex { .. } => "meet_at_vertex",
            Self::Stopped => "stopped",
        }
    }

    /// The largest crown that builds on every joint that failed only for its crown: the
    /// smallest fit over the failures (above `floor`, the resolution's zone), so one retry
    /// with it clears them all. `None` when no joint failed for its crown, or a joint failed
    /// for another cause too (a retry would not build).
    #[must_use]
    pub fn largest_sagitta(&self, floor: Length) -> Option<Length> {
        let Self::Joints(all) = self else {
            return None;
        };
        let mut least: Option<Length> = None;
        for f in all {
            let BeadError::Refused(r) = &f.error else {
                return None;
            };
            let fit = r.largest_sagitta(floor)?;
            if least.is_none_or(|l| fit.mm() < l.mm()) {
                least = Some(fit);
            }
        }
        least
    }
}

impl core::fmt::Display for BeadsError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::NoJoints => write!(f, "no joint is picked"),
            Self::TwiceListed { edge } => write!(f, "{edge:?} is picked twice"),
            Self::Joints(all) => {
                write!(f, "{} joint(s) have no bead:", all.len())?;
                for j in all {
                    write!(f, " {:?}: {};", j.edge, j.error)?;
                }
                Ok(())
            }
            Self::MeetAtVertex { vertex, edges } => write!(
                f,
                "beads on {:?} and {:?} meet at {vertex:?}; their corner is not built",
                edges[0], edges[1]
            ),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

impl core::error::Error for BeadsError {}

/// The beads along `joints` of `body`, one for each, in the order of `joints`; every bead is
/// built as [`bead`] builds it with `crown`, and none depends on the order or on the other
/// joints.
///
/// # Errors
///
/// - [`BeadsError::NoJoints`], [`BeadsError::TwiceListed`].
/// - [`BeadsError::Joints`] with every joint [`bead`] refused, sorted by edge. Joints are
///   built before corners are looked at, so a joint that cannot have a bead on its own is
///   reported as that.
/// - [`BeadsError::MeetAtVertex`] for beads that would meet in a corner.
/// - [`BeadsError::Stopped`] when `cx.stop` is set (the one cause that depends on timing).
///
/// A refused call returns no beads; `body` is only read.
pub fn beads(
    body: &Brep,
    joints: &[Joint],
    crown: Crown,
    cx: &Cx<'_>,
) -> Result<Vec<Bead>, BeadsError> {
    if joints.is_empty() {
        return Err(BeadsError::NoJoints);
    }
    let mut edges: Vec<EdgeId> = joints.iter().map(|j| j.edge).collect();
    edges.sort_unstable();
    if let Some(edge) = edges
        .iter()
        .zip(edges.iter().skip(1))
        .find_map(|(a, b)| (a == b).then_some(*a))
    {
        return Err(BeadsError::TwiceListed { edge });
    }
    let mut made = Vec::with_capacity(joints.len());
    let mut failed = Vec::new();
    for &joint in joints {
        match bead(body, joint, crown, cx) {
            Ok(b) => made.push(b),
            Err(BeadError::Stopped) => return Err(BeadsError::Stopped),
            Err(error) => failed.push(JointFailure {
                edge: joint.edge,
                error,
            }),
        }
    }
    if !failed.is_empty() {
        failed.sort_by_key(|f| f.edge);
        return Err(BeadsError::Joints(failed));
    }
    if let Some((vertex, edges)) = corner(body, &edges) {
        return Err(BeadsError::MeetAtVertex { vertex, edges });
    }
    Ok(made)
}

/// The smallest vertex shared by two of the sorted `edges`, with its first two edges.
fn corner(body: &Brep, edges: &[EdgeId]) -> Option<(VertexId, [EdgeId; 2])> {
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &e in edges {
        let Some(edge) = body.edge(e) else { continue };
        let [a, b] = edge.ends();
        at.entry(a).or_default().push(e);
        if b != a {
            at.entry(b).or_default().push(e);
        }
    }
    for (v, es) in at {
        if let [a, b, ..] = es.as_slice() {
            return Some((v, [*a, *b]));
        }
    }
    None
}
