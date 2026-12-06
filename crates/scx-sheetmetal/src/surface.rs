// Written for solidcorex. Apache-2.0.
//! A sheet's faces: the surface each lies on and its material in that surface's parameters.

use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::outline::Outline;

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
/// Its outline may hold every [`Segment`](scx_planar::Segment) kind, as the pin's panels do: lines, arcs,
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

impl Material {
    /// Which way a surface's angle turns round its frame's `z` axis: from `x` toward `y` (1)
    /// with the material inside, toward `−y` (−1) with it outside, so that the parameter ways
    /// along and round cross toward the material either way.
    const fn turn_sign(self) -> f64 {
        match self {
            Self::Inside => 1.0,
            Self::Outside => -1.0,
        }
    }
}

impl Surface {
    /// [`Material`]'s turn sign of a roll or a cone. `None` for a plane.
    pub(crate) const fn turn_sign(&self) -> Option<f64> {
        match *self {
            Self::Plane => None,
            Self::Cylinder { material, .. } | Self::Cone { material, .. } => {
                Some(material.turn_sign())
            }
        }
    }

    /// The point at the parameters `q`, `depth` into the material, in the surface's own frame,
    /// and the unit normal toward the material there. A plane is its frame's `z = 0`; a
    /// cylinder's or a cone's axis is its `z` axis (a cone's apex at its origin), the angle
    /// `q.y` round it from `x` (see [`Material`]'s sign), a cylinder's length `q.x` along it and
    /// a cone's distance `q.x` from the apex along a ruling.
    #[must_use]
    pub fn embed(&self, q: Point2, depth: f64) -> (Point3, Vec3) {
        match *self {
            Self::Plane => (Point3::new(q.x, q.y, depth), Vec3::Z),
            Self::Cylinder { radius, material } => {
                let s = material.turn_sign();
                let (sin, cos) = fmath::sin_cos(q.y);
                let out = Vec3::new(cos, s * sin, 0.0);
                let normal = out * -s;
                (
                    (out * radius.mm() + Vec3::Z * q.x + normal * depth).to_point(),
                    normal,
                )
            }
            Self::Cone {
                half_angle,
                material,
            } => {
                let s = material.turn_sign();
                let (sin, cos) = fmath::sin_cos(q.y);
                let (sa, ca) = fmath::sin_cos(half_angle);
                let out = Vec3::new(cos, s * sin, 0.0);
                let normal = (out * ca - Vec3::Z * sa) * -s;
                (
                    ((out * sa + Vec3::Z * ca) * q.x + normal * depth).to_point(),
                    normal,
                )
            }
        }
    }

    /// The unit direction, in the surface's frame, of the parameter direction `dir` at `q`.
    /// `None` where it has no length there (round a cone's apex).
    #[must_use]
    pub fn tangent(&self, q: Point2, dir: Vec2) -> Option<UnitVec3> {
        let along = match *self {
            Self::Plane => Vec3::new(dir.x, dir.y, 0.0),
            Self::Cylinder { radius, material } => {
                let s = material.turn_sign();
                let (sin, cos) = fmath::sin_cos(q.y);
                Vec3::Z * dir.x + Vec3::new(-sin, s * cos, 0.0) * (radius.mm() * dir.y)
            }
            Self::Cone {
                half_angle,
                material,
            } => {
                let s = material.turn_sign();
                let (sin, cos) = fmath::sin_cos(q.y);
                let (sa, ca) = fmath::sin_cos(half_angle);
                let out = Vec3::new(cos, s * sin, 0.0);
                (out * sa + Vec3::Z * ca) * dir.x
                    + Vec3::new(-sin, s * cos, 0.0) * (q.x * sa * dir.y)
            }
        };
        along.normalized()
    }

    /// The first fundamental form at the parameters `q`, `[E, F, G]`: how parameter steps come
    /// out as lengths on the surface, in closed form ([`Surface::embed`]). A plane's parameters
    /// are lengths. A cylinder's run along its axis and round it, square to each other, a radian
    /// round it `radius` long. A cone's run along a ruling and round its axis, square, and a
    /// point `d` from the apex lies `d sin(half angle)` from the axis, so a radian round it there
    /// is that long.
    #[must_use]
    pub fn metric(&self, q: Point2) -> [f64; 3] {
        match *self {
            Self::Plane => [1.0, 0.0, 1.0],
            Self::Cylinder { radius, .. } => [1.0, 0.0, radius.mm() * radius.mm()],
            Self::Cone { half_angle, .. } => {
                let round = q.x * fmath::sin(half_angle);
                [1.0, 0.0, round * round]
            }
        }
    }
}
