// Written for solidcorex. Apache-2.0.
//! [`partners`]: which of the faces round an edge run on smoothly into each other there (rows
//! `PF7242`, `PF7243`). Of three or more sheets that meet along a line, two that continue each
//! other as one smooth sheet would, the halves of a floor with a rib standing on their joint, are
//! one sheet to the user.

use scx_brep::FaceId;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_surface::Surface;
use scx_surface::sweep_along::SMOOTH_ANGLE;

use crate::error::BodyqError;
use crate::tangent::{Image, Tangency, tangent_between};

/// One use of an edge by a face, as [`partners`] reads it.
#[derive(Debug, Clone, Copy)]
pub struct AtEdge<'a> {
    /// The face, for errors only.
    pub face: FaceId,
    /// Its surface.
    pub surface: &'a Surface,
    /// The edge's image on it, where it has one ([`tangent_between`]).
    pub image: Option<Image<'a>>,
    /// The use's sense: the side of the edge the face is on.
    pub sense: Sense,
}

/// What a face does across an edge ([`partners`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Partner {
    /// It is proved to run on into none of the others.
    None,
    /// It is proved to run on into this use alone, by its place in the list, and that one into
    /// this alone.
    One(usize),
    /// It may run on into more than one, or into one the proof leaves open.
    Unclear,
}

/// What the proof says of two faces at an edge.
#[derive(Clone, Copy, PartialEq, Eq)]
enum RunsOn {
    Proved,
    Refuted,
    Open,
}

/// For each of `uses`, the uses of the edge on `curve` over `interval`, the one it runs on into.
///
/// Two faces run on into each other where they leave the edge to opposite sides and their
/// normals, taken as across a joint of the two alone, are proved within [`SMOOTH_ANGLE`] all along
/// it ([`tangent_between`], the side read from their uses' senses: two sheets tangent to each
/// other on one side of the edge face against each other in that reading). Nothing is sampled. A
/// cross has two pairs.
///
/// # Errors
///
/// [`BodyqError::Cancelled`] when `stop` is set, and [`tangent_between`]'s refusals. A pair whose
/// surfaces it does not support, or past the end of `budget`, is left open, not an error.
pub fn partners(
    curve: &Curve,
    interval: Extent1d,
    uses: &[AtEdge<'_>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Partner>, BodyqError> {
    // Each face's possible partners, and whether each is proved.
    let mut found: Vec<Vec<(usize, bool)>> = vec![Vec::new(); uses.len()];
    // perf: every two of the edge's faces are read, one bracket where they do not run on: three
    // readings for a T, six for a cross
    for (i, a) in uses.iter().enumerate() {
        for (j, b) in uses.iter().enumerate().skip(i + 1) {
            // Across a joint of the two alone, uses in opposite senses face one way. That is how
            // the normals compare; each use's own sense goes with its pcurve, for the side of a
            // knot line its face is on.
            let faces = [
                (a.surface, a.face, false),
                (b.surface, b.face, a.sense == b.sense),
            ];
            let on = [a.image, b.image];
            let runs = match tangent_between(curve, interval, faces, on, SMOOTH_ANGLE, budget, stop)
            {
                Ok(Tangency::Tangent { .. }) => RunsOn::Proved,
                Ok(Tangency::NotTangent { .. }) => RunsOn::Refuted,
                Ok(Tangency::Undecided { .. })
                | Err(BodyqError::Unsupported(_) | BodyqError::Exhausted { .. }) => RunsOn::Open,
                Err(e) => return Err(e),
            };
            if runs != RunsOn::Refuted {
                for (k, other) in [(i, j), (j, i)] {
                    if let Some(of) = found.get_mut(k) {
                        of.push((other, runs == RunsOn::Proved));
                    }
                }
            }
        }
    }
    let alone = |j: usize| found.get(j).is_some_and(|p| p.len() == 1);
    Ok(found
        .iter()
        .map(|of| match of.as_slice() {
            [] => Partner::None,
            &[(j, true)] if alone(j) => Partner::One(j),
            _ => Partner::Unclear,
        })
        .collect())
}
