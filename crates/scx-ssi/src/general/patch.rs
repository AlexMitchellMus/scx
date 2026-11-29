// Written for solidcorex. Apache-2.0.
//! A piece's own formula and certified enclosures of its point and partials to order 2 over
//! any uv box (research 73 §4.4, row SM5): [`scx_surface::patch`], where the blend's station
//! (research 80 row BL1) reads it too, and the interval helpers the systems here share.

use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

pub(crate) use scx_surface::patch::{Jet, Jet1, Near, Patch};

/// `a . b` over intervals.
pub(crate) fn dot(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Ivl {
    a.dot(b)
}

/// The vector of intervals holding `v` exactly.
pub(crate) fn lift(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The middle of each component.
pub(crate) fn mid(v: Vec3<Ivl>) -> Vec3 {
    Vec3::new(v.x.mid(), v.y.mid(), v.z.mid())
}
