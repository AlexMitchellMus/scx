// Written for solidcorex. Apache-2.0.
//! Maps of the plane that keep shapes: [`Rigid2`] (a turn and a shift) and [`Similarity2`]
//! (a scale, a turn, an optional mirror and a shift).
//!
//! Not upstream: SolidCraft's sheet development (`Rigid2`, moved here from `scx-sheetmetal`)
//! and its profile maths (`Similarity2`, `ArcMap`), research 95 B13 and B14. The maps of
//! profile segments under them live with the segments (`scx-sheetmetal`, `scx-planar`); here
//! is only the map of points and vectors and the rule for an arc's angles.

use crate::fmath;
use crate::vector2d::{Point2, Vec2};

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
        if !(angle.is_finite() && shift.is_finite()) {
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
            sin: f.cross(*t),
            shift: Vec2::ZERO,
        };
        let shift = to - turned.point(from);
        (turned.cos.is_finite() && turned.sin.is_finite() && shift.is_finite())
            .then_some(Self { shift, ..turned })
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

    /// This motion, then a shift by `by`: the same as [`Rigid2::then`] a pure shift, to the
    /// bit. Like `then`, it adds without a range check.
    #[must_use]
    pub fn shifted(self, by: Vec2) -> Self {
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
}

/// A similarity of the plane: a point is mirrored in the x axis when asked (`y` negated),
/// scaled by `scale` (above 0) about the origin, turned `angle` radians counter-clockwise,
/// then moved by `shift`. It keeps shapes, so an arc stays an arc: its centre is mapped, its
/// radius scaled, and its angles follow [`Similarity2::direction_angle`] (a mirror reverses
/// the sweep).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Similarity2 {
    scale: f64,
    angle: f64,
    mirrored: bool,
    shift: Vec2,
    /// The angle's cosine and sine times the scale, worked out once rather than per point.
    cos: f64,
    sin: f64,
}

impl Similarity2 {
    /// The similarity of `scale`, `angle`, `mirrored` and `shift`. `None` unless `scale` is
    /// finite and above 0 and `angle` and `shift` are finite.
    #[must_use]
    pub fn new(scale: f64, angle: f64, mirrored: bool, shift: Vec2) -> Option<Self> {
        if !(scale.is_finite() && scale > 0.0 && angle.is_finite() && shift.is_finite()) {
            return None;
        }
        let (sin, cos) = fmath::sin_cos(angle);
        Some(Self {
            scale,
            angle,
            mirrored,
            shift,
            cos: cos * scale,
            sin: sin * scale,
        })
    }

    /// The scale, above 0: what a length (an arc's radius) is multiplied by.
    #[must_use]
    pub const fn scale(&self) -> f64 {
        self.scale
    }

    /// The turn, in radians, as given.
    #[must_use]
    pub const fn angle(&self) -> f64 {
        self.angle
    }

    /// Whether it mirrors (reverses the sense curves turn in).
    #[must_use]
    pub const fn mirrored(&self) -> bool {
        self.mirrored
    }

    /// The shift after the scale and turn: where the origin goes.
    #[must_use]
    pub const fn shift(&self) -> Vec2 {
        self.shift
    }

    /// A vector mapped: mirrored, scaled and turned.
    #[must_use]
    pub fn vector(&self, v: Vec2) -> Vec2 {
        let y = if self.mirrored { -v.y } else { v.y };
        Vec2::new(self.cos * v.x - self.sin * y, self.sin * v.x + self.cos * y)
    }

    /// A point mapped.
    #[must_use]
    pub fn point(&self, p: Point2) -> Point2 {
        (self.vector(p.to_vec()) + self.shift).to_point()
    }

    /// The angle of the image of the direction at angle `a` (radians from X): `angle - a`
    /// under a mirror, `angle + a` otherwise. An arc's start maps by it; its sweep is
    /// reversed under a mirror ([`Similarity2::sweep`]).
    #[must_use]
    pub fn direction_angle(&self, a: f64) -> f64 {
        if self.mirrored {
            self.angle - a
        } else {
            self.angle + a
        }
    }

    /// The image of an arc's signed sweep: reversed under a mirror, kept otherwise.
    #[must_use]
    pub fn sweep(&self, sweep: f64) -> f64 {
        if self.mirrored { -sweep } else { sweep }
    }
}

impl From<Rigid2> for Similarity2 {
    /// The rigid motion as a similarity of scale 1 that does not mirror.
    fn from(m: Rigid2) -> Self {
        Self {
            scale: 1.0,
            angle: m.angle(),
            mirrored: false,
            shift: m.shift,
            cos: m.cos,
            sin: m.sin,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use core::f64::consts::{FRAC_PI_2, PI};

    fn close(a: Point2, b: Point2) -> bool {
        a.distance(b) <= 1e-12 * (1.0 + b.to_vec().length())
    }

    #[test]
    fn rigid_moves_compose_and_undo() {
        let m = Rigid2::new(0.7, Vec2::new(3.0, -2.0)).unwrap();
        let n = Rigid2::new(-1.9, Vec2::new(-1.0, 5.0)).unwrap();
        let p = Point2::new(1.25, -4.5);
        assert!(close(m.then(&n).point(p), n.point(m.point(p))));
        assert!(close(m.inverse().point(m.point(p)), p));
        assert!((m.angle() - 0.7).abs() < 1e-15);
        assert_eq!(Rigid2::IDENTITY.point(p), p);
        assert_eq!(m.vector(Vec2::ZERO), Vec2::ZERO);
        let lengths = (m.point(p) - m.point(Point2::ORIGIN)).length();
        assert!((lengths - p.to_vec().length()).abs() < 1e-14);
        let by = Vec2::new(1.0, 1.0);
        let s = m.shifted(by);
        assert_eq!(s.shift(), m.shift() + by);
        assert_eq!(s, m.then(&Rigid2::new(0.0, by).unwrap()));
    }

    #[test]
    fn rigid_onto_puts_point_and_direction() {
        let (from, to) = (Point2::new(1.0, 2.0), Point2::new(-3.0, 7.0));
        let m = Rigid2::onto(from, Vec2::new(2.0, 0.0), to, Vec2::new(0.0, -3.0)).unwrap();
        assert!(close(m.point(from), to));
        assert!((m.angle() + FRAC_PI_2).abs() < 1e-15);
        assert!(Rigid2::onto(from, Vec2::ZERO, to, Vec2::X).is_none());
        assert!(Rigid2::new(f64::NAN, Vec2::ZERO).is_none());
        assert!(Rigid2::new(0.0, Vec2::new(0.0, f64::NAN)).is_none());
    }

    #[test]
    fn similarity_maps_points_and_arc_angles() {
        let s = Similarity2::new(2.0, FRAC_PI_2, false, Vec2::new(1.0, 1.0)).unwrap();
        assert!(close(s.point(Point2::new(1.0, 0.0)), Point2::new(1.0, 3.0)));
        assert_eq!(s.direction_angle(0.25), FRAC_PI_2 + 0.25);
        assert_eq!(s.sweep(-1.0), -1.0);
        // An arc point at angle a about the centre maps to the image centre plus the scaled
        // radius at the mapped angle, with and without a mirror.
        for mirrored in [false, true] {
            let s = Similarity2::new(1.5, 0.4, mirrored, Vec2::new(-2.0, 0.5)).unwrap();
            let (c, r) = (Point2::new(3.0, -1.0), 2.0);
            for k in 0..8 {
                let a = f64::from(k) * 0.8;
                let (sa, ca) = fmath::sin_cos(a);
                let on = c + Vec2::new(ca, sa) * r;
                let b = s.direction_angle(a);
                let (sb, cb) = fmath::sin_cos(b);
                let image = s.point(c) + Vec2::new(cb, sb) * (r * s.scale());
                assert!(close(s.point(on), image), "{mirrored} {k}");
            }
            assert_eq!(s.sweep(1.0), if mirrored { -1.0 } else { 1.0 });
        }
        assert!(Similarity2::new(0.0, 0.0, false, Vec2::ZERO).is_none());
        assert!(Similarity2::new(-1.0, 0.0, false, Vec2::ZERO).is_none());
        assert!(Similarity2::new(1.0, f64::INFINITY, false, Vec2::ZERO).is_none());
        assert!(Similarity2::new(f64::INFINITY, 0.0, false, Vec2::ZERO).is_none());
    }

    #[test]
    fn similarity_from_rigid_is_the_same_map() {
        let m = Rigid2::new(PI / 3.0, Vec2::new(4.0, -1.0)).unwrap();
        let s = Similarity2::from(m);
        let p = Point2::new(-2.5, 0.75);
        assert_eq!(s.point(p), m.point(p));
        assert_eq!(s.scale(), 1.0);
        assert!(!s.mirrored());
    }
}
