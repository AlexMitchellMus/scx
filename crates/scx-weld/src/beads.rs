// Written for solidcorex. Apache-2.0.
//! Beads for a set of picked joints on one or several parts (research 86 task WE2, row
//! `LP3-A`: the pin's `beads_among`).
//!
//! [`beads`] lays a bead along every picked joint with one crown (a weld has one profile).
//! A joint is an edge of one part ([`BeadJoint::Edge`], built as [`bead`] builds it) or two
//! faces, of one part or two, along a curve where they meet ([`BeadJoint::Faces`]: a gusset
//! on a plate against a tube is three joints, gusset and plate, gusset and tube, tube and
//! plate). Each bead is a function of its own joint, its parts and the crown alone, so the
//! beads are the same whatever order the joints are listed in or what else is picked, and
//! the failures are reported as a set, not as the first one met.
//!
//! Beads meet at a corner where their joints' ends lie within the weld's fit (0.01 mm, the
//! pin's `WELD_FIT_TOLERANCE`) of each other, not only at a vertex two edges share. Two
//! joints that run on, end to end and leaving the corner in opposite directions (one straight
//! joint split by a vertex, or a line running smoothly into an arc), share one square end:
//! their beads are built as they are, as the pin joins them. Every other corner (the pin's
//! `corner_beads`: the inside corner cut at the walls, the outside corner's wrap-around) is
//! refused as [`BeadsError::Corner`] naming its point, row `PF530`.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::bead::{Bead, Joint, bead};
use crate::error::{BeadError, JointFailure};
use crate::run::BeadRun;
use crate::section::{Crown, Legs};

/// Where one bead of [`beads`] lies.
#[derive(Debug, Clone, PartialEq)]
pub enum BeadJoint {
    /// An edge of `parts[part]`, as [`bead`] takes it.
    Edge {
        /// The part the edge is of.
        part: usize,
        /// The edge, its legs and the face the first leg runs along.
        joint: Joint,
    },
    /// Face `faces[0]` of `parts[parts[0]]` and face `faces[1]` of `parts[parts[1]]` along
    /// `curve` over `interval`, a piece of the line where the two faces meet (as their
    /// intersection gives it): a bead between two parts.
    Faces {
        /// The parts the two faces are of, in order.
        parts: [usize; 2],
        /// The two faces, the first the one the first leg runs along.
        faces: [FaceId; 2],
        /// The legs, two distances.
        legs: Legs,
        /// Where the two faces meet.
        curve: Curve,
        /// The piece of `curve` the bead runs along.
        interval: Extent1d,
    },
}

impl BeadJoint {
    /// The parts its two faces are on, in order.
    #[must_use]
    pub const fn parts(&self) -> [usize; 2] {
        match self {
            Self::Edge { part, .. } => [*part; 2],
            Self::Faces { parts, .. } => *parts,
        }
    }

    /// Its curve's ends and its unit directions away from them, at its start and at its end;
    /// `None` for an edge not in its part or with no curve, or a curve with no tangent at an
    /// end (the bead refuses those itself).
    fn ends(&self, parts: &[&Brep]) -> Option<[(Point3, Option<Vec3>); 2]> {
        let (curve, interval) = match self {
            Self::Edge { part, joint } => {
                let edge = parts.get(*part)?.edge(joint.edge)?;
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    return None;
                };
                (curve, *interval)
            }
            Self::Faces {
                curve, interval, ..
            } => (curve, *interval),
        };
        let end = |t: f64, away: f64, side: Approach| {
            let j = curve.jet::<1>(t, side);
            let [d] = j.d;
            (j.point, d.normalized().map(|u| u.as_vec() * away))
        };
        Some([
            end(interval.min(), 1.0, Approach::Above),
            end(interval.max(), -1.0, Approach::Below),
        ])
    }

    /// Its bead.
    fn bead(&self, parts: &[&Brep], crown: Crown, cx: &mut Cx<'_>) -> Result<Bead, BeadError> {
        match self {
            Self::Edge { part, joint } => match parts.get(*part) {
                Some(body) => bead(body, *joint, crown, &BeadRun::whole(), cx),
                None => Err(BeadError::Defect(crate::error::BeadDefect::Frame)),
            },
            Self::Faces {
                parts: [a, b],
                faces,
                legs,
                curve,
                interval,
            } => match (parts.get(*a), parts.get(*b)) {
                (Some(pa), Some(pb)) => {
                    crate::foot::bead_between([pa, pb], *faces, *legs, curve, *interval, crown, cx)
                }
                _ => Err(BeadError::Defect(crate::error::BeadDefect::Frame)),
            },
        }
    }
}

/// How near two joints' ends lie to meet at a corner, mm: the weld's fit (the pin's
/// `WELD_FIT_TOLERANCE`).
const MEET: f64 = 0.01;

/// Why no beads were made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BeadsError {
    /// No joint was picked.
    NoJoints,
    /// A joint names a part that is not given (the first such joint).
    NoPart {
        /// The joint's index.
        joint: usize,
        /// The part it names.
        part: usize,
    },
    /// An edge of a part is picked twice (the smallest such part and edge): its bead would
    /// be made twice.
    TwiceListed {
        /// The part.
        part: usize,
        /// The edge.
        edge: EdgeId,
    },
    /// Some joints have no bead, each with its cause, sorted by joint. Nothing is built for
    /// the others: the call is all or nothing.
    Joints(Vec<JointFailure>),
    /// Beads meet at a corner this build does not make (row `PF530`): the ends of
    /// `joints` lie within the weld's fit of `at` (the least of them by x, then y, then z),
    /// and do not just run on. The least such corner by its point.
    Corner {
        /// The corner's point.
        at: Point3,
        /// The joints meeting there, in index order.
        joints: Vec<usize>,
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
            Self::NoPart { .. } => "no_part",
            Self::TwiceListed { .. } => "twice_listed",
            Self::Joints(_) => "joints",
            Self::Corner { .. } => "corner",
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
            Self::NoPart { joint, part } => {
                write!(f, "joint {joint} names part {part}, which is not given")
            }
            Self::TwiceListed { part, .. } => {
                write!(f, "an edge of part {part} is picked twice")
            }
            Self::Joints(all) => {
                write!(f, "{} joint(s) have no bead:", all.len())?;
                for j in all {
                    write!(f, " joint {}: {};", j.joint, j.error)?;
                }
                Ok(())
            }
            Self::Corner { at, joints } => write!(
                f,
                "{} beads meet at ({}, {}, {}); their corner is not built",
                joints.len(),
                at.x,
                at.y,
                at.z
            ),
            Self::Stopped => write!(f, "stopped"),
        }
    }
}

impl core::error::Error for BeadsError {}

/// The beads along `joints` on `parts`, one for each, in the order of `joints`; an edge's
/// bead is built as [`bead`] builds it, a bead between faces by toes along its curve, all
/// with `crown`, and none depends on the order or on the other joints.
///
/// # Errors
///
/// - [`BeadsError::NoJoints`], [`BeadsError::NoPart`], [`BeadsError::TwiceListed`].
/// - [`BeadsError::Corner`] for beads that meet at a corner and do not run on, read from
///   the joints' ends before any bead is built.
/// - [`BeadsError::Joints`] with every joint whose bead is refused, sorted by joint.
/// - [`BeadsError::Stopped`] when `cx.stop` is set (the one cause that depends on timing).
///
/// A refused call returns no beads; every part is only read.
pub fn beads(
    parts: &[&Brep],
    joints: &[BeadJoint],
    crown: Crown,
    cx: &mut Cx<'_>,
) -> Result<Vec<Bead>, BeadsError> {
    if joints.is_empty() {
        return Err(BeadsError::NoJoints);
    }
    for (i, j) in joints.iter().enumerate() {
        if let Some(&part) = j.parts().iter().find(|&&p| p >= parts.len()) {
            return Err(BeadsError::NoPart { joint: i, part });
        }
    }
    let mut edges: Vec<(usize, EdgeId)> = joints
        .iter()
        .filter_map(|j| match j {
            BeadJoint::Edge { part, joint } => Some((*part, joint.edge)),
            BeadJoint::Faces { .. } => None,
        })
        .collect();
    edges.sort_unstable();
    if let Some(&(part, edge)) = edges
        .iter()
        .zip(edges.iter().skip(1))
        .find_map(|(a, b)| (a == b).then_some(a))
    {
        return Err(BeadsError::TwiceListed { part, edge });
    }
    // a corner needs two joints: one joint's ends meet only each other
    if joints.len() > 1
        && let Some((at, joints)) = corner(parts, joints)
    {
        return Err(BeadsError::Corner { at, joints });
    }
    let mut made = Vec::with_capacity(joints.len());
    let mut failed = Vec::new();
    for (i, joint) in joints.iter().enumerate() {
        match joint.bead(parts, crown, cx) {
            Ok(b) => made.push(b),
            Err(BeadError::Stopped) => return Err(BeadsError::Stopped),
            Err(error) => failed.push(JointFailure { joint: i, error }),
        }
    }
    if !failed.is_empty() {
        return Err(BeadsError::Joints(failed));
    }
    Ok(made)
}

/// One end of a joint: the joint's index, its point and its unit direction away from it.
#[derive(Clone, Copy)]
struct End {
    joint: usize,
    at: Point3,
    away: Option<Vec3>,
}

/// The least corner by its point that is not built: the joints' ends gathered where they
/// lie within [`MEET`] of each other (linked through others, so the groups do not depend on
/// the order), and refused where the group's ends are not all within it of each other,
/// where a joint has both its ends there, or where two of its joints do not run on.
fn corner(parts: &[&Brep], joints: &[BeadJoint]) -> Option<(Point3, Vec<usize>)> {
    let mut ends: Vec<End> = Vec::with_capacity(2 * joints.len());
    for (i, j) in joints.iter().enumerate() {
        for (at, away) in j.ends(parts).into_iter().flatten() {
            ends.push(End { joint: i, at, away });
        }
    }
    // each end takes the smallest group number it is linked to
    let mut group: Vec<usize> = (0..ends.len()).collect();
    loop {
        let mut changed = false;
        for (a, ea) in ends.iter().enumerate() {
            for (b, eb) in ends.iter().enumerate().skip(a + 1) {
                let (Some(&ga), Some(&gb)) = (group.get(a), group.get(b)) else {
                    continue;
                };
                if ga != gb && ea.at.distance(eb.at) <= MEET {
                    let low = ga.min(gb);
                    for g in &mut group {
                        if *g == ga || *g == gb {
                            *g = low;
                        }
                    }
                    changed = true;
                }
            }
        }
        if !changed {
            break;
        }
    }
    let mut numbers = group.clone();
    numbers.sort_unstable();
    numbers.dedup();
    let mut least: Option<(Point3, Vec<usize>)> = None;
    for n in numbers {
        let members: Vec<End> = ends
            .iter()
            .zip(&group)
            .filter(|&(_, &g)| g == n)
            .map(|(&e, _)| e)
            .collect();
        let mut meeting: Vec<usize> = members.iter().map(|e| e.joint).collect();
        meeting.sort_unstable();
        meeting.dedup();
        // a free end, or a ring's two ends meeting only each other: no corner
        if meeting.len() < 2 {
            continue;
        }
        let spread = members
            .iter()
            .any(|a| members.iter().any(|b| a.at.distance(b.at) > MEET));
        let built = !spread && meeting.len() == members.len() && runs_on(&members);
        if built {
            continue;
        }
        let Some(at) = members.iter().map(|e| e.at).min_by(|p, q| {
            (p.x, p.y, p.z)
                .partial_cmp(&(q.x, q.y, q.z))
                .unwrap_or(core::cmp::Ordering::Equal)
        }) else {
            continue;
        };
        let lower = least.as_ref().is_none_or(|(l, _)| {
            (at.x, at.y, at.z).partial_cmp(&(l.x, l.y, l.z)) == Some(core::cmp::Ordering::Less)
        });
        if lower {
            least = Some((at, meeting));
        }
    }
    least
}

/// Whether every two of a corner's ends run on: they leave it along one line in opposite
/// directions (the sine between them at or below the angle zero), so their beads share one
/// square end there.
fn runs_on(members: &[End]) -> bool {
    members.iter().enumerate().all(|(i, a)| {
        members.iter().skip(i + 1).all(|b| match (a.away, b.away) {
            (Some(u), Some(v)) => u.cross(v).length() <= EFF_ZERO_RAD && u.dot(v) < 0.0,
            _ => false,
        })
    })
}
