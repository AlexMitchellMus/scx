// Written for solidcorex. Apache-2.0.
//! Rigid motions of the plane, applied exactly to every kind of segment: where a panel's chart
//! lies in the flat.

use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};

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
