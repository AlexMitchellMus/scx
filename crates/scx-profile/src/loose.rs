// Written for solidcorex. Apache-2.0.
//! The loose region and the loose sketch plane: plain fields, any value (docs/07 §11).

use scx_num::vector3d::{Point3, Vec3};

use crate::seg::Loop2;

/// A planar region as given: an outer loop and its holes, the pin's `cad_values::Region2`.
///
/// Nothing is checked: the loops need not close, nest or run any way round. scx-planar's
/// `Region::from_loose` decides whether they bound a region.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Region2 {
    /// The outer loop (counter-clockwise when the region is valid).
    pub outer: Loop2,
    /// The holes (clockwise when the region is valid).
    pub holes: Vec<Loop2>,
}

impl Region2 {
    /// The region of `outer` less `holes`.
    #[must_use]
    pub const fn new(outer: Loop2, holes: Vec<Loop2>) -> Self {
        Self { outer, holes }
    }

    /// The outer loop, then the holes.
    pub fn loops(&self) -> impl Iterator<Item = &Loop2> + Clone {
        core::iter::once(&self.outer).chain(&self.holes)
    }
}

/// A sketch plane as given: an origin and two in-plane axes, the pin's `cad_values::Plane`.
/// The world point of sketch point `(u, v)` is `origin + u x + v y`, and the normal is
/// `x × y`.
///
/// Nothing is checked: the axes may be of any length, not square, or not finite.
/// `scx_algo::geom::datum::plane_from_axes(origin, x, y)` makes the checked frame, refusing
/// axes that give none.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SketchPlane {
    /// The sketch origin.
    pub origin: Point3,
    /// Sketch x, a unit vector when valid.
    pub x: Vec3,
    /// Sketch y, a unit vector square to `x` when valid.
    pub y: Vec3,
}

impl SketchPlane {
    /// Top: sketch x is +X, y is +Y, the normal +Z.
    pub const XY: Self = Self::new(Point3::ORIGIN, Vec3::X, Vec3::Y);
    /// Front: sketch x is +X, y is -Z, the normal +Y.
    pub const XZ: Self = Self::new(Point3::ORIGIN, Vec3::X, Vec3::new(0.0, 0.0, -1.0));
    /// Right: sketch x is +Y, y is +Z, the normal +X.
    pub const YZ: Self = Self::new(Point3::ORIGIN, Vec3::Y, Vec3::Z);

    /// The plane at `origin` with in-plane axes `x` and `y`, as given.
    #[must_use]
    pub const fn new(origin: Point3, x: Vec3, y: Vec3) -> Self {
        Self { origin, x, y }
    }
}
