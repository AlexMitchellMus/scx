// Written for solidcorex. Apache-2.0.
//! The offset of an analytic surface, in closed form (research 80 OF2a; the pin's
//! `create_offset_surface` of the plane, cone, sphere and torus, `surface/plane/p2.rs`,
//! `cone/p2.rs`, `sphere.rs`, `torus.rs`).
//!
//! The offset by `d` is the surface of the points `p + d n(p)`, `n` the unit normal along
//! `S_u x S_v` (the kind's own, so a [`Sense::Reverse`] kind offsets the other way), with
//! `d` signed: positive goes along the normal. It is a surface of the same kind, and every
//! offset comes with the [`UvMap`] of the edits (as `reversed` and `transformed` do): the
//! offset's point at `map.apply(uv)` is the source's point at `uv` moved by `d n(uv)`. The map
//! is the identity for every kind but the cylinder, whose `u` is arc length: the angle is
//! kept, so `u` scales by `r' / r`. A pcurve of the source is a pcurve of the offset under it.
//! Each size is one sum, so the result is exact to that rounding: no fit, no sample, no
//! allocation.
//!
//! | kind | the offset by `d`, `s` the sense's sign |
//! |---|---|
//! | plane | the frame moved `d` along its z |
//! | cylinder | the radius `r + s d` |
//! | sphere | the radius `r + s d` |
//! | cone | the radius at `v = 0` is `r + s d cos(h)` and the frame moves `-d sin(h)` along its z (`h` the half-angle, signed); the slope is the same |
//! | torus | the minor radius `m + s d`, the major radius and the frame the same |
//!
//! The cone's formulas read the nappe the surface's domain holds (`rho = r + k v >= 0`).
//!
//! **Where the offset is not a surface of the kind** ([`OffsetError`]):
//! - a cylinder's or sphere's radius, or a torus's minor radius, reaching zero or less
//!   ([`Collapse::Radius`], [`Collapse::Tube`]): the surface has collapsed onto its axis or
//!   centre or core circle, or passed through it. Each names the radius the offset would
//!   have and the signed distance `at` at which it first reaches zero, so a caller with a
//!   tolerance reads whether it is within it. The pin's `approx_tol_3d` is that caller's
//!   test, not this one's: a radius under a tolerance but above zero is still a surface.
//! - a cone whose radius at `v = 0` would be negative ([`Collapse::Apex`]): the offset's apex
//!   lies on the other side of the circle `v = 0`, which the cone kind (radius at least zero
//!   there) cannot place with the same uv. The cone with its apex exactly on the circle is
//!   built (radius zero). The pin truncates such a cone at its new apex; here a caller that
//!   wants the truncation places the result at the apex itself, since only it knows the
//!   face's extent. For any offset of a cone, the part of the domain with `rho + s d cos(h)
//!   <= 0` has no image (the points pass through the new apex); the result's
//!   [`Cone::pole`] says where the new nappe starts.
//! - a torus whose minor radius would reach its major radius: exactly equal is the horn
//!   torus ([`Torus::horn`]); more is a spindle torus, which is no kind here
//!   ([`OffsetError::Spindle`], Unsupported, as [`SurfaceError::SelfIntersecting`] is).
//!
//! Every other kind (NURBS, procedural) is [`OffsetError::Unsupported`]: its offset is a
//! definition or a certified net (research 77 PK2, 80 OF1), not a closed form.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;

use crate::UvMap;
use crate::pcurve::SurfaceKind;
use crate::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

/// What collapsed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Collapse {
    /// A cylinder's or sphere's radius reached zero or less.
    Radius,
    /// A torus's minor radius reached zero or less: the tube is its core circle or past it.
    Tube,
    /// A cone's radius at `v = 0` would be negative: its apex passes the circle.
    Apex,
}

/// Why a surface has no offset by a distance.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OffsetError {
    /// The distance is not finite.
    NotFinite {
        /// The value.
        value: f64,
    },
    /// The offset would have a size of zero or less (research 80 OF2a: see the module).
    Collapses {
        /// What collapsed.
        part: Collapse,
        /// The size the offset would have: the radius, the minor radius, or a cone's radius
        /// at `v = 0` (zero or below).
        radius: f64,
        /// The signed distance at which that size is zero: an offset of this distance or
        /// beyond (further the same way) collapses, and one short of it does not.
        at: f64,
    },
    /// The torus's minor radius would exceed its major: a spindle torus, no kind here.
    Spindle {
        /// The major radius, unchanged.
        major: f64,
        /// The minor radius the offset would have.
        minor: f64,
    },
    /// A size or the frame's origin overflowed.
    Overflow,
    /// The kind has no closed-form offset: NURBS and procedural surfaces.
    Unsupported {
        /// The kind.
        surface: SurfaceKind,
    },
}

impl OffsetError {
    /// The cause's kind: [`ErrorKind::Refused`] where the offset is no surface of the kind
    /// (a non-finite distance, a collapse, an overflow), [`ErrorKind::Unsupported`] for the
    /// spindle and the kinds with no closed form.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite { .. } | Self::Collapses { .. } | Self::Overflow => ErrorKind::Refused,
            Self::Spindle { .. } | Self::Unsupported { .. } => ErrorKind::Unsupported,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "offset_not_finite",
            Self::Collapses { .. } => "offset_collapses",
            Self::Spindle { .. } => "offset_spindle_torus",
            Self::Overflow => "offset_overflow",
            Self::Unsupported { .. } => "offset_unsupported_kind",
        }
    }
}

impl fmt::Display for OffsetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { value } => write!(f, "offset distance {value} is not finite"),
            Self::Collapses { part, radius, at } => write!(
                f,
                "the offset's {part:?} would be {radius} (zero at a distance of {at})"
            ),
            Self::Spindle { major, minor } => write!(
                f,
                "the offset's minor radius {minor} exceeds the major radius {major}: a spindle \
                 torus"
            ),
            Self::Overflow => f.write_str("an offset size overflowed"),
            Self::Unsupported { surface } => {
                write!(f, "a {surface:?} surface has no closed-form offset")
            }
        }
    }
}

impl std::error::Error for OffsetError {}

/// The finite distance in mm.
fn finite(d: Length) -> Result<f64, OffsetError> {
    let d = d.mm();
    if d.is_finite() {
        Ok(d)
    } else {
        Err(OffsetError::NotFinite { value: d })
    }
}

/// `r + s d` for a radius that must stay above zero, or the collapse of `part`.
fn moved_radius(part: Collapse, r: f64, sign: f64, d: f64) -> Result<f64, OffsetError> {
    let moved = r + sign * d;
    if !moved.is_finite() {
        return Err(OffsetError::Overflow);
    }
    if moved <= 0.0 {
        return Err(OffsetError::Collapses {
            part,
            radius: moved,
            at: -sign * r,
        });
    }
    Ok(moved)
}

/// The frame with its axes kept to the bit and its origin moved along its z by `by`.
fn slid(frame: &Frame, by: f64) -> Result<Frame, OffsetError> {
    let o = frame.origin() + *frame.z() * by;
    Frame::from_axes(o, *frame.x(), *frame.z()).map_err(|_| OffsetError::Overflow)
}

/// The sizes only fail on overflow once they are checked.
fn built<T>(made: Result<T, crate::SurfaceError>) -> Result<T, OffsetError> {
    made.map_err(|_| OffsetError::Overflow)
}

impl Plane {
    /// The plane moved `d` along its normal, the frame's z (the pin's `create_offset_surface`
    /// of a plane), and the identity [`UvMap`].
    ///
    /// # Errors
    ///
    /// [`OffsetError::NotFinite`] for `d`; [`OffsetError::Overflow`] where the origin does.
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        Ok((Self::new(slid(self.frame(), finite(d)?)?), UvMap::IDENTITY))
    }
}

impl Cylinder {
    /// The cylinder of radius `r + s d`, `s` the sense's sign (the normal points out for
    /// [`Sense::Forward`](scx_num::frame::Sense::Forward)), with the [`UvMap`] that scales `u`
    /// (arc length) by `r' / r`, the angle kept.
    ///
    /// # Errors
    ///
    /// [`OffsetError::NotFinite`]; [`OffsetError::Collapses`] of [`Collapse::Radius`] where
    /// the radius reaches zero or less; [`OffsetError::Overflow`].
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        let d = finite(d)?;
        let r = moved_radius(
            Collapse::Radius,
            self.radius().mm(),
            self.sense().sign(),
            d,
        )?;
        let cylinder = built(Self::new(*self.frame(), Length::from_mm(r), self.sense()))?;
        Ok((cylinder, UvMap::scaling(r / self.radius().mm(), 1.0)))
    }
}

impl Sphere {
    /// The sphere of radius `r + s d`, as [`Cylinder::offset`], with the identity [`UvMap`]
    /// (its `u` and `v` are fractions of a turn).
    ///
    /// # Errors
    ///
    /// As [`Cylinder::offset`].
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        let d = finite(d)?;
        let r = moved_radius(
            Collapse::Radius,
            self.radius().mm(),
            self.sense().sign(),
            d,
        )?;
        let sphere = built(Self::new(*self.frame(), Length::from_mm(r), self.sense()))?;
        Ok((sphere, UvMap::IDENTITY))
    }
}

impl Cone {
    /// The cone with the same slope whose point at `(u, v)` is this one's moved `d` along the
    /// normal: radius `r + s d cos(h)` at `v = 0` and the frame moved `-d sin(h)` along its z
    /// (module docs). `v` is the height along z and `u` a turn: the identity [`UvMap`].
    ///
    /// # Errors
    ///
    /// [`OffsetError::NotFinite`]; [`OffsetError::Collapses`] of [`Collapse::Apex`] where the
    /// radius at `v = 0` would be negative (zero is built); [`OffsetError::Overflow`].
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        let d = finite(d)?;
        let h = self.half_angle();
        let (sin, cos) = fmath::sin_cos(h);
        let s = self.sense().sign();
        let r = self.radius().mm() + s * cos * d;
        if !r.is_finite() {
            return Err(OffsetError::Overflow);
        }
        if r < 0.0 {
            return Err(OffsetError::Collapses {
                part: Collapse::Apex,
                radius: r,
                at: -s * self.radius().mm() / cos,
            });
        }
        let frame = slid(self.frame(), -d * sin)?;
        let cone = built(Self::new(frame, Length::from_mm(r), h, self.sense()))?;
        Ok((cone, UvMap::IDENTITY))
    }
}

impl Torus {
    /// The torus of minor radius `m + s d` about the same circle and frame: a ring torus
    /// below the major radius, the horn torus at it exactly; the identity [`UvMap`].
    ///
    /// # Errors
    ///
    /// [`OffsetError::NotFinite`]; [`OffsetError::Collapses`] of [`Collapse::Tube`] where the
    /// minor radius reaches zero or less; [`OffsetError::Spindle`] above the major radius;
    /// [`OffsetError::Overflow`].
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        let d = finite(d)?;
        let major = self.major().mm();
        let minor = moved_radius(Collapse::Tube, self.minor().mm(), self.sense().sign(), d)?;
        if minor > major {
            return Err(OffsetError::Spindle { major, minor });
        }
        let torus = if minor == major {
            built(Self::horn(
                *self.frame(),
                Length::from_mm(major),
                self.sense(),
            ))?
        } else {
            built(Self::new(
                *self.frame(),
                Length::from_mm(major),
                Length::from_mm(minor),
                self.sense(),
            ))?
        };
        Ok((torus, UvMap::IDENTITY))
    }
}

impl Surface {
    /// The surface of the points `p + d n(p)`, `n` the unit normal along `S_u x S_v`, as a
    /// surface of the same kind and the [`UvMap`] from the source's parameters to its own
    /// (module docs): a plane, cylinder, cone, sphere or torus. O(1), with no allocation.
    ///
    /// # Errors
    ///
    /// The kind's ([`Plane::offset`], [`Cylinder::offset`], [`Cone::offset`],
    /// [`Sphere::offset`], [`Torus::offset`]); [`OffsetError::Unsupported`] for a NURBS or
    /// procedural surface.
    pub fn offset(&self, d: Length) -> Result<(Self, UvMap), OffsetError> {
        match self {
            Self::Plane(s) => s.offset(d).map(|(k, m)| (Self::Plane(k), m)),
            Self::Cylinder(s) => s.offset(d).map(|(k, m)| (Self::Cylinder(k), m)),
            Self::Cone(s) => s.offset(d).map(|(k, m)| (Self::Cone(k), m)),
            Self::Sphere(s) => s.offset(d).map(|(k, m)| (Self::Sphere(k), m)),
            Self::Torus(s) => s.offset(d).map(|(k, m)| (Self::Torus(k), m)),
            Self::Nurbs(_) | Self::Procedural(_) => Err(OffsetError::Unsupported {
                surface: SurfaceKind::of(self),
            }),
        }
    }
}
