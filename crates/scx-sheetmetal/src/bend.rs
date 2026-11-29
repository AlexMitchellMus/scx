// Written for solidcorex. Apache-2.0.
//! A joint in the flat: its frame ([`JointFrame`]), and for a bend at its sharp, where its
//! panels' material under the zone lands in it ([`BendMap`]).

use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::Vec3;

use crate::hermite::ROUNDING;
use crate::joint::{Bend, BendSide, Datum, Joint};
use crate::rigid::{Rigid2, Rigid3};
use crate::rule::BendRule;

/// A joint's frame in the flat: where its `a` anchor lies, the joint's direction, and the
/// direction from the `a` panel toward the `b` panel (the `a` panel's material lies on the left
/// of the joint, so this is its right).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JointFrame {
    origin: Point2,
    along: UnitVec2,
    toward_b: UnitVec2,
}

impl JointFrame {
    /// The frame of `joint` with its `a` panel placed by `a`. `None` where the anchor's direction
    /// has no length once moved.
    #[must_use]
    pub fn from_a(joint: &Joint, a: &Rigid2) -> Option<Self> {
        let along = a.vector(joint.a.dir).normalized()?;
        Some(Self {
            origin: a.point(joint.a.origin),
            along,
            toward_b: right_of(along),
        })
    }

    /// The frame seen from the `b` panel placed by `b`, whose anchor lies `offset` from the `a`
    /// one toward it.
    #[must_use]
    pub fn from_b(joint: &Joint, b: &Rigid2, offset: f64) -> Option<Self> {
        let along = b.vector(joint.b.dir).normalized()?;
        let toward_b = right_of(along);
        Some(Self {
            origin: b.point(joint.b.origin) - *toward_b * offset,
            along,
            toward_b,
        })
    }

    /// Where the `b` panel goes: its anchor `offset` toward it from the `a` one, along the joint.
    #[must_use]
    pub fn place_b(&self, joint: &Joint, offset: f64) -> Option<Rigid2> {
        Rigid2::onto(
            joint.b.origin,
            joint.b.dir,
            self.origin + *self.toward_b * offset,
            *self.along,
        )
    }

    /// Where the `a` panel goes: its anchor on the frame's origin, along the joint.
    #[must_use]
    pub fn place_a(&self, joint: &Joint) -> Option<Rigid2> {
        Rigid2::onto(joint.a.origin, joint.a.dir, self.origin, *self.along)
    }

    /// The point `along` the joint from the `a` anchor's origin and `across` it toward `b`.
    #[must_use]
    pub fn at(&self, along: f64, across: f64) -> Point2 {
        self.origin + *self.along * along + *self.toward_b * across
    }

    /// A point's place in the frame: `(along, across)`.
    #[must_use]
    pub fn read(&self, q: Point2) -> (f64, f64) {
        let p = q - self.origin;
        (p.dot(*self.along), p.dot(*self.toward_b))
    }

    /// The `a` anchor's origin in the flat.
    #[must_use]
    pub const fn origin(&self) -> Point2 {
        self.origin
    }

    /// The joint's direction.
    #[must_use]
    pub const fn along(&self) -> UnitVec2 {
        self.along
    }

    /// The direction from the `a` panel toward the `b` panel.
    #[must_use]
    pub const fn toward_b(&self) -> UnitVec2 {
        self.toward_b
    }
}

/// Turned a quarter turn clockwise: with a panel's material on the left of an anchor, the other
/// panel's side.
pub(crate) fn right_of(v: UnitVec2) -> UnitVec2 {
    v.perp().perp().perp()
}

/// Which panel of a joint.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    /// The `a` panel: the zone's near edge.
    A,
    /// The `b` panel: the zone's far edge.
    B,
}

/// Where a bend anchored at its sharp carries its panels' material between their tangent lines
/// and the sharp into the flat zone: along the joint it is the identity, and across it a point
/// `q` past a panel's tangent line toward the sharp lands `(R + K T) atan(q / r)` past it, `r`
/// the panel's surface radius (`R + T` toward the material, `R` away) and `R + K T` the
/// neutral radius. At the sharp itself (`q` the setback, `r tan(θ/2)`) that is the neutral
/// arc's half, `θ/2 (R + K T)`: the middle of the zone.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BendMap {
    setback: f64,
    surface_radius: f64,
    neutral: f64,
    width: f64,
}

impl BendMap {
    /// The map of `bend`. `None` for one anchored at its tangent lines (a hem), which has no
    /// band of its panels under it, or whose panels' surfaces meet at their tangent lines (round
    /// the inside of a radius of 0).
    #[must_use]
    pub fn of(bend: &Bend, thickness: Length, rule: BendRule) -> Option<Self> {
        let t = thickness.mm();
        let surface_radius = match bend.side {
            BendSide::TowardMaterial => bend.radius.mm() + t,
            BendSide::AwayFromMaterial => bend.radius.mm(),
        };
        let setback = bend.setback(thickness).mm();
        (bend.datum == Datum::Sharp && setback > 0.0 && surface_radius > 0.0).then(|| Self {
            setback,
            surface_radius,
            neutral: bend.radius.mm() + rule.k() * t,
            width: rule.allowance(bend, thickness).mm(),
        })
    }

    /// Where a point of a panel's surface `past` its tangent line toward the sharp lands in the
    /// flat, past the same tangent line.
    #[must_use]
    pub fn in_zone(&self, past: f64) -> f64 {
        self.neutral * fmath::atan2(past, self.surface_radius)
    }

    /// Bounds on the lengths of the map's first four derivatives anywhere under the bend, as
    /// multilinear maps of the flat: along the joint it is the identity, and across it the
    /// neutral arc, whose `k`-th derivative is `(R + K T) / rᵏ` times atan's, which is at most 1,
    /// `3√3/8`, 2 and, the fourth, `24 x (1 − x²) / (1 + x²)⁴` at `x² = 1 − 2/√5`. Rounded out by
    /// [`ROUNDING`].
    #[must_use]
    pub fn bounds(&self) -> [f64; 4] {
        let (k, r) = (self.neutral / self.surface_radius, self.surface_radius);
        let x2 = 1.0 - 2.0 / 5.0_f64.sqrt();
        let fourth = 24.0 * x2.sqrt() * (1.0 - x2) / fmath::powi(1.0 + x2, 4);
        [
            k.max(1.0),
            k / r * 3.0 * 3.0_f64.sqrt() / 8.0,
            k / (r * r) * 2.0,
            k / (r * r * r) * fourth,
        ]
        .map(|g| g * (1.0 + ROUNDING))
    }

    /// Where the point `q` of the `side` panel laid flat under the bend lands in the zone. Not
    /// held to the band: the map runs on smoothly past its lines, as its bounds do.
    #[must_use]
    pub fn carry(&self, frame: &JointFrame, side: Side, q: Point2) -> Point2 {
        let (tangent, way) = self.side(side);
        let (along, across) = frame.read(q);
        let past = (across - tangent) * way;
        frame.at(along, tangent + way * self.in_zone(past))
    }

    /// [`BendMap::carry`] of the point `q`, and of a curve's rate `d` there: along the joint the
    /// rate stays, across it it is stretched by the neutral arc's `(R + K T) / (r (1 + x²))`,
    /// `x` the way past the tangent line over `r`.
    #[must_use]
    pub fn carry_rate(&self, frame: &JointFrame, side: Side, q: Point2, d: Vec2) -> (Point2, Vec2) {
        let (tangent, way) = self.side(side);
        let x = (frame.read(q).1 - tangent) * way / self.surface_radius;
        let stretch = self.neutral / self.surface_radius / (1.0 + x * x);
        let (along, toward_b) = (*frame.along(), *frame.toward_b());
        (
            self.carry(frame, side, q),
            along * d.dot(along) + toward_b * (d.dot(toward_b) * stretch),
        )
    }

    /// How far each anchor lies from its panel's tangent line, toward the sharp (mm).
    pub(crate) const fn setback(&self) -> f64 {
        self.setback
    }

    /// A panel's tangent line across the joint, and the way from it toward the sharp.
    pub(crate) const fn side(&self, side: Side) -> (f64, f64) {
        match side {
            Side::A => (-self.setback, 1.0),
            Side::B => (self.width - self.setback, -1.0),
        }
    }
}

/// Where a bend's sheet lies round its axis, in the bend's frame at its `a` anchor: `x` along
/// the joint, `y` toward the material on the `a` panel's side of it (the panel's normal), `z`
/// across the joint toward the `b` panel. The pin's `Wrap`, shared by the fold and the torn end;
/// its turn reads [`BendSide`] where the pin's read a bool.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Wrap {
    /// 1 where the bend turns toward the material, so the sheet runs round its outside; −1
    /// where it turns away.
    pub(crate) sign: f64,
    /// The sheet's radius round the axis on the panels' side (mm).
    pub(crate) sheet: f64,
    /// How far each anchor lies from its panel's tangent line, toward the sharp (mm).
    pub(crate) setback: f64,
    /// The neutral fibre's radius, `R + K T` (mm): the zone's width in the flat per radian.
    pub(crate) neutral: f64,
}

impl Wrap {
    /// The wrap of `bend` in a sheet `thickness` thick bent by `rule`.
    pub(crate) fn of(bend: &Bend, thickness: Length, rule: BendRule) -> Self {
        let (r, t) = (bend.radius.mm(), thickness.mm());
        let (sign, sheet) = match bend.side {
            BendSide::TowardMaterial => (1.0, r + t),
            BendSide::AwayFromMaterial => (-1.0, r),
        };
        Self {
            sign,
            sheet,
            setback: bend.setback(thickness).mm(),
            neutral: r + rule.k() * t,
        }
    }

    /// The point `along` the joint, turned `phi` round the bend from the `a` panel's tangent
    /// line, `depth` into the material.
    pub(crate) fn at(&self, along: f64, phi: f64, depth: f64) -> Vec3 {
        let rho = self.sheet - self.sign * depth;
        let (s, c) = fmath::sin_cos(phi);
        Vec3::new(
            along,
            self.sign * (self.sheet - rho * c),
            rho * s - self.setback,
        )
    }

    /// The `b` anchor's frame, turned `angle` round the bend: its origin a setback back along
    /// the `b` panel from where the bend ends, its `x` along the joint and its `y` the `b`
    /// panel's normal.
    pub(crate) fn across(&self, angle: f64) -> Rigid3 {
        let (s, c) = fmath::sin_cos(angle);
        let on = Vec3::new(0.0, self.sign * s, c);
        let up = Vec3::new(0.0, c, -self.sign * s);
        let end = self.at(0.0, angle, 0.0) - on * self.setback;
        Rigid3::kept(end.to_point(), Vec3::X, up)
    }
}
