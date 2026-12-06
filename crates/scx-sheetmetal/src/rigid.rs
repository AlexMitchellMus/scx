// Written for solidcorex. Apache-2.0.
//! Rigid motions of space: where a folded panel's frame lies. The plane's [`Rigid2`] is
//! scx-num's (research 95 B13); a segment or an outline moves by it through [`Seg::moved`]
//! and [`Outline::moved`](crate::outline::Outline::moved).

use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};

pub use scx_num::motion2::Rigid2;

#[cfg(doc)]
use crate::seg::Seg;

/// How far (unit lengths) a frame's axes may be off unit and off square ([`Rigid3::frame`]).
pub const FRAME_TOL: f64 = 1e-9;

/// A rigid motion of space: a turn about the origin, then a shift; where a folded panel's frame
/// lies. It never reflects. Finite by construction: [`Rigid3::frame`] refuses axes or an origin
/// that are not, and the motions it makes are finite.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rigid3 {
    /// Where the x, y and z axes go: unit and square to each other within [`FRAME_TOL`],
    /// `z = x × y`.
    x: Vec3,
    y: Vec3,
    z: Vec3,
    shift: Vec3,
}

impl Rigid3 {
    /// The motion that moves nothing.
    pub const IDENTITY: Self = Self {
        x: Vec3::X,
        y: Vec3::Y,
        z: Vec3::Z,
        shift: Vec3::ZERO,
    };

    /// The frame at `origin` whose axes are `x`, `y` and `x × y`: the motion that takes the
    /// origin there and the axes to them. `None` unless all are finite and `x` and `y` are unit
    /// vectors square to each other, within [`FRAME_TOL`].
    #[must_use]
    pub fn frame(origin: Point3, x: Vec3, y: Vec3) -> Option<Self> {
        let unit = |v: Vec3| (v.length() - 1.0).abs() <= FRAME_TOL;
        (origin.is_finite() && unit(x) && unit(y) && x.dot(y).abs() <= FRAME_TOL)
            .then(|| Self::kept(origin, x, y))
    }

    /// [`Rigid3::frame`] for axes the caller has made unit and square by their closed forms.
    pub(crate) fn kept(origin: Point3, x: Vec3, y: Vec3) -> Self {
        Self {
            x,
            y,
            z: x.cross(y),
            shift: origin.to_vec(),
        }
    }

    /// Where the origin goes.
    #[must_use]
    pub fn origin(&self) -> Point3 {
        self.shift.to_point()
    }

    /// Where the x axis goes.
    #[must_use]
    pub const fn x(&self) -> Vec3 {
        self.x
    }

    /// Where the y axis goes.
    #[must_use]
    pub const fn y(&self) -> Vec3 {
        self.y
    }

    /// Where the z axis goes.
    #[must_use]
    pub const fn z(&self) -> Vec3 {
        self.z
    }

    /// A vector turned.
    #[must_use]
    pub fn vector(&self, v: Vec3) -> Vec3 {
        self.x * v.x + self.y * v.y + self.z * v.z
    }

    /// A point moved.
    #[must_use]
    pub fn point(&self, p: Point3) -> Point3 {
        (self.vector(p.to_vec()) + self.shift).to_point()
    }

    /// This motion, then `next`.
    #[must_use]
    pub fn then(&self, next: &Self) -> Self {
        Self {
            x: next.vector(self.x),
            y: next.vector(self.y),
            z: next.vector(self.z),
            shift: next.vector(self.shift) + next.shift,
        }
    }

    /// The motion undone: the turn's transpose, exactly.
    #[must_use]
    pub fn inverse(&self) -> Self {
        let (x, y, z) = (self.x, self.y, self.z);
        let back = Self {
            x: Vec3::new(x.x, y.x, z.x),
            y: Vec3::new(x.y, y.y, z.y),
            z: Vec3::new(x.z, y.z, z.z),
            shift: Vec3::ZERO,
        };
        Self {
            shift: -back.vector(self.shift),
            ..back
        }
    }

    /// The angle (radians, 0 to π) of the turn from this motion's to `other`'s. The turn
    /// between them has cosine `(Σ aᵢ·bᵢ − 1) / 2` and sine `|Σ aᵢ × bᵢ| / 2` over their axes;
    /// read by `atan2` of the two, it is exact near 0, where `acos` of the cosine alone is
    /// some 1e-8 off.
    #[must_use]
    pub fn angle_to(&self, other: &Self) -> f64 {
        let cos = (self.x.dot(other.x) + self.y.dot(other.y) + self.z.dot(other.z) - 1.0) / 2.0;
        let sin =
            (self.x.cross(other.x) + self.y.cross(other.y) + self.z.cross(other.z)).length() / 2.0;
        fmath::atan2(sin, cos)
    }
}
