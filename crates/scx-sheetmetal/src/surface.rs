// Written for solidcorex. Apache-2.0.
//! A sheet's faces: the surface each lies on and its material in that surface's parameters.

use crate::outline::Outline;
use scx_num::units::Length;

/// Which side of its surface a roll's or cone's material lies: toward the axis, or away.
/// Replaces the pin's `material_inward: bool`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Material {
    /// The material lies toward the axis: the surface is the roll's outside.
    Inside,
    /// The material lies away from the axis: the surface is the roll's inside.
    Outside,
}

/// The surface a panel lies on, and so what its parameters are. Each kind's flat has a closed
/// form; a free-form surface's has none, and is no panel's (research 78 §4.1). Checked by
/// [`Sheet::new`](crate::Sheet::new).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Surface {
    /// A planar panel: its parameters are its plane's coordinates.
    #[default]
    Plane,
    /// A panel rolled on a cylinder of `radius`. Its parameters are length along the axis and
    /// angle round it (radians).
    Cylinder {
        /// The cylinder's radius.
        radius: Length,
        /// Which side of the surface the material lies.
        material: Material,
    },
    /// A panel rolled on a cone whose rulings make `half_angle` (radians) with its axis. Its
    /// parameters are distance from the apex along a ruling and angle round the axis (radians).
    Cone {
        /// The angle its rulings make with its axis: above 0, below a quarter turn.
        half_angle: f64,
        /// Which side of the surface the material lies.
        material: Material,
    },
}

/// A face of the sheet. Its region is drawn in its surface's own parameters, so whatever is
/// drawn on the panel keeps its place on the surface. No region is a panel with no material of
/// its own, which still carries the joints on it.
///
/// Its outline may hold every [`Seg`](crate::Seg) kind, as the pin's panels do: lines, arcs,
/// conics and Béziers (research 78 Q10, SH2 as built).
#[derive(Debug, Clone, PartialEq)]
pub struct Panel {
    /// Its name, which orders panels of equal material.
    pub name: String,
    /// The surface it lies on.
    pub surface: Surface,
    /// Its material, in its surface's parameters.
    pub region: Option<Outline>,
}
