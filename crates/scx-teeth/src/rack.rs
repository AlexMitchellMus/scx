// Derived from solidcore `solidcore/crates/solidcore/src/teeth/involute.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): Involute splines:
// the teeth of the shaft and the tooth spaces of its hub.
// Changes: `External` is `InvoluteRack` and its worked-out `Cut` is the public `RackCut`, made
// once by `InvoluteRack::cut` (the pin worked it out again in every accessor). The pressure
// angle is in radians, on the whole open quarter turn, and the teeth count from one; the
// caps that were not geometric (module up to 1000, addendum, dedendum, shift and tip round up
// to 5 modules, teeth up to `MAX_TEETH`, lengths up to `MAX_LENGTH`) are gone, the geometric
// refusals that follow deciding instead, and a size beyond the doubles is `Overflow`. The
// slacks `1e-9 m`, `1e-12 r` and `1 + 1e-12` on the comparisons are gone: each comparison is
// exact. The fillet-flank crossing of an undercut tooth and the fillets' separation proof are
// TE2's: here an undercut tooth's flank starts on the base circle and its fillet runs to the
// rack flank's tangent point, both untrimmed. `NoFlankLeft` is decided in closed form,
// `|P(v)|^2 = (r + v)^2 + (v cot a)^2`. The tip half angle is the closed form
// `s/(2r) + inv a - roll_angle(..)` rather than the angle of the flank's tip point.
//! [`InvoluteRack`]: the numbers of a splined shaft as a rack-shaped tool cuts it, and
//! [`RackCut`], the tooth worked out from them in closed form.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::extent1d::Extent1d;
use scx_num::fmath;

use crate::error::{Quantity, TeethError, TeethRefusal, above, out_of_range, refused, within};
use crate::piece::{Fillet, Flank};
use crate::series::{inv, roll_angle};

/// The teeth of a splined shaft, as a rack-shaped cutting tool cuts them.
///
/// The rack is the usual straight-sided one: its flanks lean by the pressure angle, its teeth
/// are as thick as its spaces on its reference line, and the corners of its teeth are rounded
/// with `tip_round` modules. Every number is finite; the ranges below are those where the
/// teeth exist, and [`InvoluteRack::cut`] refuses numbers that describe teeth that cannot be
/// cut, naming the geometric cause.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InvoluteRack {
    /// The module: the pitch diameter over the count of teeth. Above 0.
    pub module: f64,
    /// How many teeth: at least 1.
    pub teeth: u32,
    /// The pressure angle in radians: above 0 and at most [`FRAC_PI_2`] (which is below
    /// `pi/2`, so the base circle is never a point).
    pub pressure_angle: f64,
    /// How far the tooth reaches above the pitch circle with no shift, in modules.
    pub addendum: f64,
    /// How far the root lies below the pitch circle with no shift, in modules.
    pub dedendum: f64,
    /// The profile shift in modules: the rack drawn back from the axis by this much, which
    /// thickens the tooth and moves tip and root outward.
    pub shift: f64,
    /// The radius of the rounds at the corners of the rack's teeth, in modules (at least 0).
    /// It makes the root fillet.
    pub tip_round: f64,
    /// What is taken from the tooth's thickness on the pitch circle, for play (negative
    /// thickens).
    pub thinning: f64,
}

/// What the module, count of teeth and pressure angle fix.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Base {
    pub(crate) m: f64,
    pub(crate) teeth: u32,
    pub(crate) z: f64,
    pub(crate) sin: f64,
    pub(crate) cos: f64,
    /// The pitch radius `m z / 2`.
    pub(crate) r: f64,
    /// The base radius `r cos a`.
    pub(crate) rb: f64,
    /// The pitch along the pitch circle, `pi m`.
    pub(crate) pitch: f64,
    /// `inv a`.
    pub(crate) inv: f64,
}

pub(crate) fn base(module: f64, teeth: u32, pressure_angle: f64) -> Result<Base, TeethError> {
    let m = above(Quantity::Module, module, 0.0, f64::MAX)?;
    if teeth == 0 {
        return Err(out_of_range(Quantity::Teeth, 0.0, 1.0, f64::from(u32::MAX)));
    }
    let a = above(Quantity::PressureAngle, pressure_angle, 0.0, FRAC_PI_2)?;
    let (sin, cos) = fmath::sin_cos(a);
    let z = f64::from(teeth);
    let r = m * z / 2.0;
    let b = Base {
        m,
        teeth,
        z,
        sin,
        cos,
        r,
        rb: r * cos,
        pitch: PI * m,
        inv: inv(a),
    };
    finite(&[b.r, b.rb, b.pitch, b.inv, b.cos / b.sin])?;
    Ok(b)
}

/// `Overflow` unless every value is finite.
pub(crate) fn finite(values: &[f64]) -> Result<(), TeethError> {
    if values.iter().all(|v| v.is_finite()) {
        Ok(())
    } else {
        Err(refused(TeethRefusal::Overflow))
    }
}

/// `[lo, hi]`; `empty` when `lo > hi`, `Overflow` when an end is not finite.
pub(crate) fn extent(lo: f64, hi: f64, empty: TeethRefusal) -> Result<Extent1d, TeethError> {
    finite(&[lo, hi])?;
    Extent1d::new(lo, hi).ok_or_else(|| refused(empty))
}

impl Base {
    /// `roll_angle` at `radius`, at or above the base circle.
    pub(crate) fn turned(&self, radius: f64) -> f64 {
        roll_angle((radius * radius - self.rb * self.rb).sqrt() / self.rb)
    }
}

/// An external tooth worked out: its circles, its thickness, and the pieces of its upper
/// side. The lower side is the mirror in the x axis, the tooth centred on it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RackCut {
    base: Base,
    /// The thickness on the pitch circle.
    s: f64,
    /// The rack's tip round: radius, and centre along and across the line of rolling.
    rho: f64,
    uc: f64,
    vc: f64,
    ra: f64,
    rf: f64,
    /// The fillet's angles of rolling, from the root circle to the rack flank's tangent point.
    fillet_domain: Extent1d,
    /// The flank's heights in the rack, from the rack flank's tangent point (or the base
    /// circle when undercut) to the tip circle.
    flank_domain: Extent1d,
    undercut: bool,
    tip_half_angle: f64,
}

impl InvoluteRack {
    /// The tooth this rack cuts.
    ///
    /// # Errors
    /// [`TeethError::Refused`] naming the number out of range or the geometric cause:
    /// [`TeethRefusal::ToothThickness`], [`TeethRefusal::RootAboveTipRound`],
    /// [`TeethRefusal::RootInsideAxis`], [`TeethRefusal::TipRoundsOverlap`],
    /// [`TeethRefusal::NoFlankLeft`], [`TeethRefusal::PointedBelowTip`] or
    /// [`TeethRefusal::Overflow`].
    pub fn cut(&self) -> Result<RackCut, TeethError> {
        let b = base(self.module, self.teeth, self.pressure_angle)?;
        let addendum = within(Quantity::Addendum, self.addendum, -f64::MAX, f64::MAX)?;
        let dedendum = within(Quantity::Dedendum, self.dedendum, -f64::MAX, f64::MAX)?;
        let shift = within(Quantity::Shift, self.shift, -f64::MAX, f64::MAX)?;
        let tip_round = within(Quantity::TipRound, self.tip_round, 0.0, f64::MAX)?;
        let thinning = within(Quantity::Thinning, self.thinning, -f64::MAX, f64::MAX)?;
        let tan = b.sin / b.cos;
        let rho = tip_round * b.m;

        let s = b.pitch / 2.0 + 2.0 * shift * b.m * tan - thinning;
        // The rack's tip below the line of rolling, and the round's centre across it.
        let depth = (dedendum - shift) * b.m;
        let vc = rho - depth;
        let rf = b.r - depth;
        let ra = b.r + (addendum + shift) * b.m;
        finite(&[s, rho, depth, vc, rf, ra])?;
        if s <= 0.0 || s >= b.pitch {
            return Err(refused(TeethRefusal::ToothThickness));
        }
        if vc >= 0.0 {
            return Err(refused(TeethRefusal::RootAboveTipRound));
        }
        if rf <= 0.0 {
            return Err(refused(TeethRefusal::RootInsideAxis));
        }
        let uc = s / 2.0 + (rho - vc * b.sin) / b.cos;
        finite(&[uc])?;
        if uc > b.pitch / 2.0 {
            return Err(refused(TeethRefusal::TipRoundsOverlap));
        }
        // Where the rack's flank ends and its tip round begins: the lowest point of the
        // flank that cuts, and the angle of rolling where it does.
        let v_tangent = vc - rho * b.sin;
        let phi_tangent = (uc - vc * b.cos / b.sin) / b.r;
        // The rack flank's point at this height cuts the tooth on the base circle; lower ones
        // cut it away.
        let v_base = -b.r * b.sin * b.sin;
        finite(&[v_tangent, phi_tangent, v_base])?;
        let undercut = v_tangent < v_base;
        let v_start = if undercut { v_base } else { v_tangent };
        let start_radius = fmath::hypot(b.r + v_start, v_start * b.cos / b.sin);
        if ra <= start_radius || ra <= b.rb {
            return Err(refused(TeethRefusal::NoFlankLeft));
        }
        let v_tip = v_base + b.sin * (ra * ra - b.rb * b.rb).sqrt();
        let tip_half_angle = s / (2.0 * b.r) + b.inv - b.turned(ra);
        finite(&[tip_half_angle])?;
        if tip_half_angle <= 0.0 {
            return Err(refused(TeethRefusal::PointedBelowTip));
        }
        let flank_domain = extent(v_start, v_tip, TeethRefusal::NoFlankLeft)?;
        // `vc < 0` and `cot a > 0`, so the fillet's range runs upward.
        let fillet_domain = extent(uc / b.r, phi_tangent, TeethRefusal::Overflow)?;
        Ok(RackCut {
            base: b,
            s,
            rho,
            uc,
            vc,
            ra,
            rf,
            fillet_domain,
            flank_domain,
            undercut,
            tip_half_angle,
        })
    }
}

impl RackCut {
    /// The module.
    #[must_use]
    pub const fn module(&self) -> f64 {
        self.base.m
    }

    /// The count of teeth.
    #[must_use]
    pub const fn teeth(&self) -> u32 {
        self.base.teeth
    }

    /// The pitch radius, `m z / 2`.
    #[must_use]
    pub const fn pitch_radius(&self) -> f64 {
        self.base.r
    }

    /// The base radius, `m z cos a / 2`, from which the flanks unwind.
    #[must_use]
    pub const fn base_radius(&self) -> f64 {
        self.base.rb
    }

    /// The pitch along the pitch circle, `pi m`.
    #[must_use]
    pub const fn pitch(&self) -> f64 {
        self.base.pitch
    }

    /// The tip radius, `r + (addendum + shift) m`.
    #[must_use]
    pub const fn tip_radius(&self) -> f64 {
        self.ra
    }

    /// The root radius, `r - (dedendum - shift) m`.
    #[must_use]
    pub const fn root_radius(&self) -> f64 {
        self.rf
    }

    /// The tooth's thickness on the pitch circle, `m (pi/2 + 2 shift tan a) - thinning`.
    #[must_use]
    pub const fn tooth_thickness(&self) -> f64 {
        self.s
    }

    /// Whether the rack cuts away the foot of the involute: the rack flank's tangent point
    /// with the tip round cuts below the base circle.
    #[must_use]
    pub const fn is_undercut(&self) -> bool {
        self.undercut
    }

    /// Half the angle the top of the tooth spans.
    #[must_use]
    pub const fn tip_half_angle(&self) -> f64 {
        self.tip_half_angle
    }

    /// Half the angle the tooth spans at `radius`, from the base circle to the tip circle,
    /// were the flank the involute all the way down: `s/(2r) + inv a - roll_angle(u)`,
    /// `u = sqrt(R^2 - rb^2)/rb`.
    ///
    /// # Errors
    /// [`TeethRefusal::OutOfRange`] ([`Quantity::Radius`]) outside `[rb, ra]`.
    pub fn half_angle_at(&self, radius: f64) -> Result<f64, TeethError> {
        let radius = within(Quantity::Radius, radius, self.base.rb, self.ra)?;
        Ok(self.s / (2.0 * self.base.r) + self.base.inv - self.base.turned(radius))
    }

    /// The upper flank, from where it starts (the rack flank's tangent point, or the base
    /// circle when undercut; TE2 trims an undercut one at the fillet) to the tip circle, by
    /// height in the rack.
    #[must_use]
    pub fn flank(&self) -> Flank {
        let b = &self.base;
        Flank::new(b.r, self.s, b.sin, b.cos, self.flank_domain)
    }

    /// The upper root fillet, from the root circle to the rack flank's tangent point (TE2
    /// trims an undercut one where it crosses the flank), by angle of rolling.
    #[must_use]
    pub fn fillet(&self) -> Fillet {
        Fillet::new(self.base.r, self.uc, self.vc, self.rho, self.fillet_domain)
    }

    /// The flank's height in the rack where it meets the circle of `radius` (at or above the
    /// base circle): `-r sin^2 a + sin a sqrt(R^2 - rb^2)`.
    #[must_use]
    pub fn flank_height(&self, radius: f64) -> f64 {
        let b = &self.base;
        -b.r * b.sin * b.sin + b.sin * (radius * radius - b.rb * b.rb).sqrt()
    }
}
