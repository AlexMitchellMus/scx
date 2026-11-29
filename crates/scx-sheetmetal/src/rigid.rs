// Written for solidcorex. Apache-2.0.
//! Rigid motions of the plane, applied exactly to every kind of segment: where a panel's chart
//! lies in the flat.

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

use crate::outline::Outline;
use crate::seg::Seg;

/// A rigid motion of the plane: a turn about the origin, then a shift. It never reflects, so a
/// panel keeps its handedness and an arc its sense of turning. Finite by construction: every
/// way to make one refuses a turn or a shift that is not.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rigid2 {
    cos: f64,
    sin: f64,
    shift: Vec2,
}

impl Rigid2 {
    /// The motion that moves nothing.
    pub const IDENTITY: Self = Self {
        cos: 1.0,
        sin: 0.0,
        shift: Vec2::ZERO,
    };

    /// The turn by `angle` radians about the origin, then the shift `shift`. `None` where either
    /// is not finite.
    #[must_use]
    pub fn new(angle: f64, shift: Vec2) -> Option<Self> {
        if !(angle.is_finite() && shift.x.is_finite() && shift.y.is_finite()) {
            return None;
        }
        let (sin, cos) = fmath::sin_cos(angle);
        Some(Self { cos, sin, shift })
    }

    /// The motion that puts the point `from` on `to` and turns the direction `from_dir` to
    /// `to_dir`. `None` where a direction has no length or anything is not finite.
    #[must_use]
    pub fn onto(from: Point2, from_dir: Vec2, to: Point2, to_dir: Vec2) -> Option<Self> {
        let (f, t) = (from_dir.normalized()?, to_dir.normalized()?);
        let turned = Self {
            cos: f.dot(*t),
            sin: f.x * t.y - f.y * t.x,
            shift: Vec2::ZERO,
        };
        let shift = to - turned.point(from);
        let finite = [turned.cos, turned.sin, shift.x, shift.y]
            .iter()
            .all(|v| v.is_finite());
        finite.then_some(Self { shift, ..turned })
    }

    /// The turn it makes, in radians, from -π to π.
    #[must_use]
    pub fn angle(&self) -> f64 {
        fmath::atan2(self.sin, self.cos)
    }

    /// The shift after the turn: where the origin goes.
    #[must_use]
    pub const fn shift(&self) -> Vec2 {
        self.shift
    }

    /// A vector turned.
    #[must_use]
    pub fn vector(&self, v: Vec2) -> Vec2 {
        Vec2::new(
            self.cos * v.x - self.sin * v.y,
            self.sin * v.x + self.cos * v.y,
        )
    }

    /// A point moved.
    #[must_use]
    pub fn point(&self, p: Point2) -> Point2 {
        (self.vector(p.to_vec()) + self.shift).to_point()
    }

    /// This motion, then `next`.
    #[must_use]
    pub fn then(&self, next: &Self) -> Self {
        Self {
            cos: next.cos * self.cos - next.sin * self.sin,
            sin: next.sin * self.cos + next.cos * self.sin,
            shift: next.vector(self.shift) + next.shift,
        }
    }

    /// This motion, then a shift by `by`.
    #[must_use]
    pub(crate) fn shifted(self, by: Vec2) -> Self {
        Self {
            shift: self.shift + by,
            ..self
        }
    }

    /// The motion undone.
    #[must_use]
    pub fn inverse(&self) -> Self {
        let back = Self {
            cos: self.cos,
            sin: -self.sin,
            shift: Vec2::ZERO,
        };
        Self {
            shift: -back.vector(self.shift),
            ..back
        }
    }

    /// A segment moved: its points move, an arc's centre with them, and an arc keeps its sense.
    /// Exact for every kind, since a rigid motion maps each one to one of its own kind.
    #[must_use]
    pub fn seg(&self, s: &Seg) -> Seg {
        let m = |p: Point2| self.point(p);
        match *s {
            Seg::Line { start, end } => Seg::Line {
                start: m(start),
                end: m(end),
            },
            Seg::Arc {
                centre,
                start,
                end,
                sense,
            } => Seg::Arc {
                centre: m(centre),
                start: m(start),
                end: m(end),
                sense,
            },
            Seg::Conic {
                start,
                apex,
                end,
                weight,
            } => Seg::Conic {
                start: m(start),
                apex: m(apex),
                end: m(end),
                weight,
            },
            Seg::Cubic { points } => Seg::Cubic {
                points: points.map(m),
            },
            Seg::Bezier { ref points } => Seg::Bezier {
                points: points.iter().copied().map(m).collect(),
            },
        }
    }

    /// An outline moved, loop by loop and segment by segment. Each loop stays closed (a shared
    /// end moves to one point) and keeps its turning (no reflection).
    #[must_use]
    pub fn outline(&self, outline: &Outline) -> Outline {
        let moved = |segs: &[Seg]| segs.iter().map(|s| self.seg(s)).collect::<Vec<_>>();
        Outline::from_checked(
            moved(outline.outer()),
            outline.holes().iter().map(|h| moved(h)).collect(),
        )
    }
}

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
