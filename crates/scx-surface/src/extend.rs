// Written for solidcorex (docs/research/78-step8-idiom-prep.md §2.5, LO1). Apache-2.0.
//! A surface over a wider face domain, exactly: [`extend`].
//!
//! - A plane, cylinder, cone, sphere or torus is unbounded (or closed) already: its face
//!   domain widens and the surface is itself. The ask is checked against the kind's domain:
//!   past a sphere's pole or a cone's apex, or more than a period around, it is refused.
//! - A NURBS surface is continued past each end the ask reaches beyond by its end spans'
//!   own polynomial pieces ([`NurbsSurface::extended`]): the same surface, not a fit. Its
//!   net on the old domain is kept bit for bit where the end knots are clamped, and each
//!   continued end is a [`Joint`].
//! - A procedural surface carries its definition: an extrusion's or revolution's generator
//!   (a line widened, a conic out to the whole quarter arcs that cover the ask, a NURBS
//!   generator continued as above) and an extrusion's `v`. A sweep's turn and a surface
//!   carried through a volume map have no exact continuation yet and are named
//!   ([`SurfaceError::NotExtendable`]).
//!
//! Continuity across a joint is reported, never requested: a continued piece is the end
//! span's polynomial, so the joint's knot of multiplicity equal to the degree is the
//! representation's, not a crease ([`Continuity::SamePiece`]).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `Surface::extended_by_distance` (`surface/extend.rs`), Natural mode on the NURB | [`extend`] to a parameter box: the source's net kept, the end piece continued; no distance solve |
//! | its Tangent, Curvature and Ruled modes (a requested continuity, built by a fit) | not ported: continuity is reported (78 LO1) |
//! | `extended_sides` (`surface/extend.rs`) on an analytic kind's NURB | the analytic kind itself, its face domain widened |

use std::sync::Arc;

use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_nurbs_surface::ParamAxis;

use crate::{Result, Surface, SurfaceError};

/// A surface over a wider domain ([`extend`]): the surface and where continued pieces meet
/// the old ones.
#[derive(Debug, Clone, PartialEq)]
pub struct Extended {
    /// The surface: the same parameters, over a domain that covers the ask.
    pub surface: Surface,
    /// Where a continued piece meets the old surface: one per continued end of a NURBS
    /// surface or NURBS generator, none for an analytic kind.
    pub joints: Vec<Joint>,
}

/// Where a continued piece meets the old surface: the iso line `axis = at`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Joint {
    /// The direction continued.
    pub axis: ParamAxis,
    /// The old end of the domain in that direction.
    pub at: f64,
    /// How the surface continues across it.
    pub continuity: Continuity,
}

/// How a surface continues across a [`Joint`], as built (reported, not requested).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Continuity {
    /// The piece past the joint is the end piece's own polynomial (rational: on the
    /// homogeneous points): smooth to every order, a knot of the representation only.
    SamePiece,
}

/// Whether `e` lies in `d`: inside its ends, and no longer than its period.
pub(crate) fn within(d: ParamDomain, e: Extent1d) -> bool {
    match d {
        ParamDomain::Bounded(b) => b.min() <= e.min() && e.max() <= b.max(),
        ParamDomain::AtLeast { from, .. } => from <= e.min(),
        ParamDomain::AtMost { to, .. } => e.max() <= to,
        ParamDomain::Periodic { period, .. } => e.max() - e.min() <= period,
        ParamDomain::Unbounded => true,
    }
}

/// `surface` over a domain that covers `to`, on the same parameters (module docs): an
/// analytic kind is itself, a NURBS surface continued by its end pieces, a procedural one
/// by its definition. The surface on the old domain is unchanged; where `to` lies inside
/// the domain the surface comes back as it is (the same `Arc`), with no joints.
///
/// # Errors
///
/// `Refused`: [`SurfaceError::EmptyExtent`] for a `to` that is a single value in a
/// direction; [`SurfaceError::OutsideDomain`] past a sphere's pole or a cone's apex, or for
/// more than a period of a periodic direction (more than a turn of a conic generator);
/// [`SurfaceError::Nurbs`] where a continuation is refused (a rational one whose new weight
/// is not positive: its denominator may vanish past the domain) or overflows.
/// `Unsupported`: [`SurfaceError::NotExtendable`] past a sweep's turn or a surface carried
/// through a volume map. [`SurfaceError::Procedural`] where an extended definition's net
/// cannot be built.
pub fn extend(surface: &Surface, to: Extent2d) -> Result<Extended> {
    let sides = [
        (ParamAxis::U, to.x_interval()),
        (ParamAxis::V, to.y_interval()),
    ];
    for (axis, e) in sides {
        if e.min() == e.max() {
            return Err(SurfaceError::EmptyExtent { axis, at: e.min() });
        }
    }
    let same = |surface: Surface| Extended {
        surface,
        joints: Vec::new(),
    };
    let joints = |at: Vec<(ParamAxis, f64)>| {
        at.into_iter()
            .map(|(axis, at)| Joint {
                axis,
                at,
                continuity: Continuity::SamePiece,
            })
            .collect()
    };
    match surface {
        Surface::Nurbs(n) => {
            let d = n.domain();
            let mut at = Vec::new();
            for ((axis, e), have) in sides.into_iter().zip([d.x_interval(), d.y_interval()]) {
                if e.min() < have.min() {
                    at.push((axis, have.min()));
                }
                if e.max() > have.max() {
                    at.push((axis, have.max()));
                }
            }
            if at.is_empty() {
                return Ok(same(surface.clone()));
            }
            let s = n.extended(to).map_err(SurfaceError::Nurbs)?;
            Ok(Extended {
                surface: Surface::Nurbs(Arc::new(s)),
                joints: joints(at),
            })
        }
        Surface::Procedural(p) => match p.extended(to)? {
            None => Ok(same(surface.clone())),
            Some((s, at)) => Ok(Extended {
                surface: Surface::Procedural(Arc::new(s)),
                joints: joints(at),
            }),
        },
        _ => {
            let d = surface.domain();
            for ((axis, e), dom) in sides.into_iter().zip([d.u, d.v]) {
                if !within(dom, e) {
                    return Err(SurfaceError::OutsideDomain {
                        axis,
                        min: e.min(),
                        max: e.max(),
                    });
                }
            }
            Ok(same(surface.clone()))
        }
    }
}
