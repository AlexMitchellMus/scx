// Written for solidcorex. Apache-2.0.
// (docs/research/79-layer4-sketch-teeth-dxf.md §5 TE9, Q4; as built in 79 §32.) No pin source:
// the pin has no gears (79 §3.1). The closed forms are textbook involute gearing.
//! Spur gears, external and internal, from the one rack generator, and the mesh of a pair.
//!
//! - An external spur gear is what [`InvoluteRack::cut`] makes: a [`RackCut`], with its
//!   trochoid root fillets and undercut. [`InvoluteRack::spur`] names the usual gear rack.
//! - An internal spur gear ([`InternalGear`], from [`InvoluteRack::internal`]) is the same
//!   rack's numbers read the other way round: its spaces are the teeth that rack would cut on a
//!   gear of as many teeth, its tips `addendum + shift` modules inside the pitch circle, its
//!   roots `dedendum - shift` outside, the rack's tip rounds rounding its root corners. Its
//!   outline is a [`HubForm`]'s (TE3), so the pieces, the exact turn and the proved closure are
//!   the ones a broached hub has. A positive shift thickens the internal teeth and moves their
//!   tips toward the axis (texts differ on the sign for internal gears; this is the one that
//!   reads the rack's numbers unchanged).
//! - [`mesh`] puts a pinion and a wheel ([`Wheel::External`] or [`Wheel::Internal`]) at a centre
//!   distance and works the pair out in closed form ([`GearMesh`]): the working pressure angle,
//!   the backlash and the contact ratio, after refusing by name every pair whose contact would
//!   leave the involutes or whose teeth would run into each other ([`TeethRefusal`]'s mesh
//!   causes, each saying which [`Member`]). [`tight_centre_distance`] is where the pair runs with
//!   no backlash.
//!
//! Helical gears are sweeps of these outlines (`scx-features`), not a separate form here.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::fmath;

use crate::error::{Member, Quantity, TeethError, TeethRefusal, above, refused, within};
use crate::hub::{HubForm, HubSpaces};
use crate::involute::inv;
use crate::outline::Outline;
use crate::rack::{InvoluteRack, RackCut, base, finite};

impl InvoluteRack {
    /// A spur gear of `teeth` cut by the basic rack of ISO 53 profile A: pressure angle 20°,
    /// addendum 1, dedendum 1.25 and tip round 0.38 modules, no shift and no thinning.
    #[must_use]
    pub fn spur(module: f64, teeth: u32) -> Self {
        Self {
            module,
            teeth,
            pressure_angle: 20.0_f64.to_radians(),
            addendum: 1.0,
            dedendum: 1.25,
            shift: 0.0,
            tip_round: 0.38,
            thinning: 0.0,
        }
    }

    /// The internal gear of these numbers: its spaces are the teeth this rack would cut on an
    /// external gear of as many teeth, so the two mesh with the same pinions.
    ///
    /// - Its teeth are `m (pi/2 + 2 shift tan a) - thinning` thick on the pitch circle, the
    ///   spaces the rest of the pitch.
    /// - Their tips (pointing inward) lie at `r - (addendum + shift) m`, their roots at
    ///   `r + (dedendum - shift) m`.
    /// - The root corners are rounded with `tip_round` modules, each round touching the flank
    ///   and the root circle ([`HubSpaces`]' rounds).
    ///
    /// # Errors
    /// [`TeethError::Refused`] naming the number out of range, [`TeethRefusal::ToothThickness`]
    /// where the teeth are not between zero and the pitch thick, and the refusals of
    /// [`HubSpaces::form`]: [`TeethRefusal::TipsBelowBase`] (too few teeth for the addendum:
    /// the tips would lie inside the base circle, where there is no involute),
    /// [`TeethRefusal::RootsInsideRound`], [`TeethRefusal::SpacesMeetAtTips`] (the internal
    /// teeth are pointed), [`TeethRefusal::RootRoundsOverlap`] and [`TeethRefusal::Overflow`].
    pub fn internal(&self) -> Result<InternalGear, TeethError> {
        let b = base(self.module, self.teeth, self.pressure_angle)?;
        let addendum = within(Quantity::Addendum, self.addendum, -f64::MAX, f64::MAX)?;
        let dedendum = within(Quantity::Dedendum, self.dedendum, -f64::MAX, f64::MAX)?;
        let shift = within(Quantity::Shift, self.shift, -f64::MAX, f64::MAX)?;
        let tip_round = within(Quantity::TipRound, self.tip_round, 0.0, f64::MAX)?;
        let thinning = within(Quantity::Thinning, self.thinning, -f64::MAX, f64::MAX)?;
        let (m, r) = (b.m, b.r);
        let pitch = b.pitch;
        let tooth = pitch / 2.0 + 2.0 * shift * m * (b.sin / b.cos) - thinning;
        let space = pitch - tooth;
        let minor = r - (addendum + shift) * m;
        let major = r + (dedendum - shift) * m;
        let rho = tip_round * m;
        finite(&[tooth, space, minor, major, rho])?;
        if tooth <= 0.0 || tooth >= pitch {
            return Err(refused(TeethRefusal::ToothThickness));
        }
        let form = HubSpaces {
            module: m,
            teeth: self.teeth,
            pressure_angle: b.a,
            space_width: space,
            minor_radius: minor,
            major_radius: major,
            fillet_radius: rho,
        }
        .form()?;
        Ok(InternalGear { form, tooth })
    }
}

/// An internal spur gear worked out ([`InvoluteRack::internal`]): a [`HubForm`] whose spaces
/// are the rack's teeth, and its tooth thickness.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InternalGear {
    form: HubForm,
    tooth: f64,
}

impl InternalGear {
    /// The worked-out spaces: circles, flank, rounds.
    #[must_use]
    pub const fn form(&self) -> &HubForm {
        &self.form
    }

    /// The module.
    #[must_use]
    pub const fn module(&self) -> f64 {
        self.form.base.m
    }

    /// The count of teeth.
    #[must_use]
    pub const fn teeth(&self) -> u32 {
        self.form.base.teeth
    }

    /// The pressure angle, in radians, as the rack gave it.
    #[must_use]
    pub const fn pressure_angle(&self) -> f64 {
        self.form.base.a
    }

    /// The pitch radius, `m z / 2`.
    #[must_use]
    pub const fn pitch_radius(&self) -> f64 {
        self.form.base.r
    }

    /// The base radius, `m z cos a / 2`.
    #[must_use]
    pub const fn base_radius(&self) -> f64 {
        self.form.base.rb
    }

    /// The radius of the tips of the teeth, which point inward: `r - (addendum + shift) m`.
    #[must_use]
    pub const fn tip_radius(&self) -> f64 {
        self.form.minor_radius()
    }

    /// The radius of the roots: `r + (dedendum - shift) m`.
    #[must_use]
    pub const fn root_radius(&self) -> f64 {
        self.form.major_radius()
    }

    /// The teeth's thickness on the pitch circle, `m (pi/2 + 2 shift tan a) - thinning`.
    #[must_use]
    pub const fn tooth_thickness(&self) -> f64 {
        self.tooth
    }

    /// The radius where the flank ends and the root round begins.
    #[must_use]
    pub fn form_radius(&self) -> f64 {
        self.form.form_radius()
    }

    /// The outline (material outside it): [`HubForm::outline`].
    ///
    /// # Errors
    /// As [`HubForm::outline`].
    pub fn outline(&self) -> Result<Outline, TeethError> {
        self.form.outline()
    }
}

/// The wheel a pinion meshes with.
#[derive(Clone, Copy, Debug)]
pub enum Wheel<'a> {
    /// An external gear: the pair turns in opposite senses.
    External(&'a RackCut),
    /// An internal gear about the pinion: the pair turns in the same sense.
    Internal(&'a InternalGear),
}

/// The numbers of a pair the mesh reads from each member.
#[derive(Clone, Copy, Debug)]
struct Numbers {
    z: f64,
    rb: f64,
    /// The tip radius (for an internal gear, the inner one).
    ra: f64,
    rf: f64,
    /// The radius where the flank stops being the involute: for an external gear the join of
    /// fillet and flank (the lowest flank point), for an internal one the start of the root
    /// round (the outermost).
    form: f64,
    /// `s/(2r) + inv a`: half the tooth's angle on the base circle (for an internal gear, half
    /// the space's).
    half_at_base: f64,
}

impl Numbers {
    fn external(g: &RackCut) -> Self {
        Self {
            z: f64::from(g.teeth()),
            rb: g.base_radius(),
            ra: g.tip_radius(),
            rf: g.root_radius(),
            form: g.form_radius(),
            half_at_base: g.tooth_thickness() / (2.0 * g.pitch_radius()) + inv(g.pressure_angle()),
        }
    }

    fn internal(g: &InternalGear) -> Self {
        Self {
            z: f64::from(g.teeth()),
            rb: g.base_radius(),
            ra: g.tip_radius(),
            rf: g.root_radius(),
            form: g.form_radius(),
            half_at_base: g.form.half_at_base(),
        }
    }
}

/// A pinion and its wheel at a centre distance, worked out ([`mesh`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GearMesh {
    internal: bool,
    centre_distance: f64,
    working_pressure_angle: f64,
    working_radii: [f64; 2],
    backlash: f64,
    path: [f64; 2],
    base_pitch: f64,
}

impl GearMesh {
    /// Whether the wheel is internal (the pair turns in one sense).
    #[must_use]
    pub const fn is_internal(&self) -> bool {
        self.internal
    }

    /// The distance between the axes.
    #[must_use]
    pub const fn centre_distance(&self) -> f64 {
        self.centre_distance
    }

    /// The working pressure angle: `acos((rb2 ± rb1)/a)`, `+` for an external wheel, `-` for an
    /// internal one.
    #[must_use]
    pub const fn working_pressure_angle(&self) -> f64 {
        self.working_pressure_angle
    }

    /// The working pitch radii of pinion and wheel, `rb / cos(a_w)`: the circles that roll on
    /// each other.
    #[must_use]
    pub const fn working_pitch_radii(&self) -> [f64; 2] {
        self.working_radii
    }

    /// The circumferential backlash on the working pitch circles: how far the pinion turns
    /// there (as an arc) between touching one flank and the other, the wheel held. At least 0.
    #[must_use]
    pub const fn backlash(&self) -> f64 {
        self.backlash
    }

    /// The normal backlash, along the line of action: [`GearMesh::backlash`] times `cos(a_w)`.
    #[must_use]
    pub fn normal_backlash(&self) -> f64 {
        self.backlash * fmath::cos(self.working_pressure_angle)
    }

    /// Where the path of contact starts and ends on the line of action, as distances along it
    /// from the point where it touches the pinion's base circle (for an internal wheel, the
    /// wheel's base circle): the first is where the wheel's tip circle crosses it, the second
    /// where the pinion's does.
    #[must_use]
    pub const fn path_of_contact(&self) -> [f64; 2] {
        self.path
    }

    /// The base pitch `2 pi rb / z = pi m cos a`, the same for both members.
    #[must_use]
    pub const fn base_pitch(&self) -> f64 {
        self.base_pitch
    }

    /// The contact ratio: the length of the path of contact over the base pitch, how many
    /// pairs of teeth are in contact on average. External,
    /// `(sqrt(ra1^2 - rb1^2) + sqrt(ra2^2 - rb2^2) - a sin a_w) / pb`; internal,
    /// `(sqrt(ra1^2 - rb1^2) - sqrt(ra2^2 - rb2^2) + a sin a_w) / pb`. Below 1 the pair loses
    /// contact between one pair of teeth and the next.
    #[must_use]
    pub fn contact_ratio(&self) -> f64 {
        (self.path[1] - self.path[0]) / self.base_pitch
    }
}

/// Where the line of action stands for a pair: the working pressure angle from `(rb2 ± rb1)/a`.
fn working_angle(cos: f64) -> Option<f64> {
    (cos > 0.0 && cos <= 1.0).then(|| fmath::acos(cos))
}

fn same_rack(p: &RackCut, m: f64, a: f64) -> Result<(), TeethError> {
    // Equal base pitches, `pi m cos a`: the members must share module and pressure angle.
    if p.module() == m && p.pressure_angle() == a {
        Ok(())
    } else {
        Err(refused(TeethRefusal::BasePitchesDiffer))
    }
}

fn members(pinion: &RackCut, wheel: Wheel<'_>) -> Result<(Numbers, Numbers, bool), TeethError> {
    let (w, internal) = match wheel {
        Wheel::External(g) => {
            same_rack(pinion, g.module(), g.pressure_angle())?;
            (Numbers::external(g), false)
        }
        Wheel::Internal(g) => {
            same_rack(pinion, g.module(), g.pressure_angle())?;
            if g.teeth() <= pinion.teeth() {
                return Err(refused(TeethRefusal::InternalNotLarger));
            }
            (Numbers::internal(g), true)
        }
    };
    Ok((Numbers::external(pinion), w, internal))
}

/// The centre distance at which `pinion` and `wheel` run with no backlash: their flanks touch
/// on both sides. With `I = inv(a_w)`, external `(z1 + z2) I = z1 c1 + z2 c2 - pi`, internal
/// `(z2 - z1) I = z2 c2 - z1 c1`, `c` half the tooth's (an internal gear's: the space's) angle
/// on the base circle; then `a = (rb2 ± rb1) / cos(a_w)`. For unshifted, unthinned members of
/// one rack this is `m (z2 ± z1) / 2`. [`mesh`] accepts it (its backlash is 0 to within
/// [`JAM_SLACK`]).
///
/// # Errors
/// [`TeethRefusal::BasePitchesDiffer`], [`TeethRefusal::InternalNotLarger`], and
/// [`TeethRefusal::NoTightCentre`] where the teeth are too thin to touch on both sides at any
/// working pressure angle; [`TeethRefusal::Overflow`].
pub fn tight_centre_distance(pinion: &RackCut, wheel: Wheel<'_>) -> Result<f64, TeethError> {
    let (p, w, internal) = members(pinion, wheel)?;
    let target = if internal {
        (w.z * w.half_at_base - p.z * p.half_at_base) / (w.z - p.z)
    } else {
        (p.z * p.half_at_base + w.z * w.half_at_base - PI) / (p.z + w.z)
    };
    finite(&[target])?;
    let aw = inv_inverse(target).ok_or_else(|| refused(TeethRefusal::NoTightCentre))?;
    let between = if internal { w.rb - p.rb } else { w.rb + p.rb };
    let a = between / fmath::cos(aw);
    finite(&[a])?;
    Ok(a)
}

/// The backlash below 0, over the sum of the working pitch radii, that [`mesh`] takes for 0: a
/// pair whose flanks touch on both sides (at [`tight_centre_distance`], or a standard pair at
/// `m (z2 ± z1) / 2`) works out a rounding either side of it.
pub const JAM_SLACK: f64 = 64.0 * f64::EPSILON;

/// The working pressure angle, its involute function, the working pitch radii and the backlash
/// of a pair at centre distance `a`.
struct Working {
    aw: f64,
    inv_w: f64,
    radii: [f64; 2],
    backlash: f64,
}

/// [`Working`] at `a`: [`TeethRefusal::TeethJam`] where an external pair's base circles
/// overlap, [`TeethRefusal::NoContact`] where an internal pair's do not cross the line of
/// action (`a` below `rb2 - rb1`).
fn working(p: &Numbers, w: &Numbers, internal: bool, a: f64) -> Result<Working, TeethError> {
    let between = if internal { w.rb - p.rb } else { w.rb + p.rb };
    let cos_w = between / a;
    finite(&[cos_w])?;
    let aw = working_angle(cos_w).ok_or_else(|| {
        refused(if internal {
            TeethRefusal::NoContact
        } else {
            TeethRefusal::TeethJam
        })
    })?;
    let inv_w = inv(aw);
    let (r1, r2) = (p.rb / cos_w, w.rb / cos_w);
    // Half the pinion's tooth on its working circle; the wheel's tooth (internal: space).
    let psi1 = p.half_at_base - inv_w;
    let psi2 = w.half_at_base - inv_w;
    let backlash = if internal {
        2.0 * r2 * psi2 - 2.0 * r1 * psi1
    } else {
        TAU * r1 / p.z - 2.0 * r1 * psi1 - 2.0 * r2 * psi2
    };
    finite(&[r1, r2, backlash])?;
    Ok(Working {
        aw,
        inv_w,
        radii: [r1, r2],
        backlash,
    })
}

/// The angle `a` in `(0, pi/2)` with `inv(a) = value`: of the doubles that bracket it, the one
/// whose [`inv`] is nearer. `None` unless `value` is above 0 and below `inv` of the largest
/// double under `pi/2`.
///
/// Found by bisection on the doubles' bit patterns (which order the positive doubles), so it
/// takes at most 64 evaluations of [`inv`] and depends only on `value`.
#[must_use]
pub fn inv_inverse(value: f64) -> Option<f64> {
    if !(value > 0.0 && value < inv(FRAC_PI_2)) {
        return None;
    }
    let (mut lo, mut hi) = (0_u64, FRAC_PI_2.to_bits());
    // inv(lo) <= value < inv(hi) throughout; positive doubles are ordered as their bits.
    while hi - lo > 1 {
        let mid = lo + (hi - lo) / 2;
        if inv(f64::from_bits(mid)) <= value {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let (l, h) = (f64::from_bits(lo), f64::from_bits(hi));
    Some(if value - inv(l) <= inv(h) - value {
        l
    } else {
        h
    })
}

/// `pinion` and `wheel` at `centre_distance`, worked out in closed form: the working pressure
/// angle, the backlash and the path of contact ([`GearMesh`]), after the checks that the
/// contact stays on the involutes and that no tooth runs into the other member.
///
/// The checks, in order, each an exact comparison of closed forms:
/// 1. Equal base pitches; an internal wheel has more teeth than the pinion.
/// 2. The line of action exists (`a > rb2 - rb1` internal) and the teeth do not overlap there:
///    the backlash is at least 0 ([`TeethRefusal::TeethJam`]), to within [`JAM_SLACK`] times
///    the sum of the working pitch radii (a rounding; the backlash is then reported as 0). An
///    external pair jams nearer than [`tight_centre_distance`], an internal one farther (moving
///    the pinion away from the wheel's axis pushes it into the wheel's teeth).
/// 3. The path of contact is not empty ([`TeethRefusal::NoContact`]).
/// 4. Each tip's contact stays on the other member's involute: not past the point where the
///    line of action touches its base circle ([`TeethRefusal::InvoluteInterference`]) and not
///    below the radius where its flank begins ([`TeethRefusal::TipReachesFillet`]; for an
///    internal wheel, not beyond the radius where its flank ends in the root round).
/// 5. Each tip circle clears the other's root circle ([`TeethRefusal::TipReachesRoot`]).
/// 6. Internal: the tips of pinion and wheel do not meet as the pinion's tooth leaves the
///    wheel's space ([`TeethRefusal::TrochoidInterference`]). With `ra1`, `ra2` the tip radii,
///    `aa1`, `aa2` the pressure angles there, the angles at the two axes of the point where the
///    tip circles cross, `t1 = acos((ra2^2 - ra1^2 - a^2)/(2 a ra1)) + inv aa1 - inv a_w` and
///    `t2 = acos((a^2 + ra2^2 - ra1^2)/(2 a ra2))`, the pair is clear where
///    `(z1/z2) t1 + inv a_w - inv aa2 >= t2`.
///
/// # Errors
/// The causes above, each naming the [`Member`] it concerns where there are two;
/// [`TeethRefusal::OutOfRange`] ([`Quantity::CentreDistance`]) for a centre distance that is
/// not finite or not above 0; [`TeethRefusal::Overflow`].
pub fn mesh(
    pinion: &RackCut,
    wheel: Wheel<'_>,
    centre_distance: f64,
) -> Result<GearMesh, TeethError> {
    let a = above(Quantity::CentreDistance, centre_distance, 0.0, f64::MAX)?;
    let (p, w, internal) = members(pinion, wheel)?;
    let Working {
        aw,
        inv_w,
        radii: [r1, r2],
        backlash,
    } = working(&p, &w, internal, a)?;
    // The backlash is a difference of terms the size of the radii: a pair that touches on both
    // sides comes out a rounding either side of 0.
    if backlash < -JAM_SLACK * (r1 + r2) {
        return Err(refused(TeethRefusal::TeethJam));
    }
    let backlash = backlash.max(0.0);
    let sin_w = fmath::sin(aw);
    let line = a * sin_w;
    let roll = |g: &Numbers| (g.ra * g.ra - g.rb * g.rb).sqrt();
    finite(&[line])?;
    let (roll1, roll2) = (roll(&p), roll(&w));
    finite(&[roll1, roll2])?;
    // Along the line of action from the pinion's base circle (external) or the wheel's
    // (internal).
    let path = if internal {
        [roll2, line + roll1]
    } else {
        [line - roll2, roll1]
    };
    if path[1] <= path[0] {
        return Err(refused(TeethRefusal::NoContact));
    }
    // The pinion's flank, met by the wheel's tip at path[0].
    let on_pinion = if internal { path[0] - line } else { path[0] };
    if on_pinion < 0.0 {
        return Err(refused(TeethRefusal::InvoluteInterference {
            of: Member::Pinion,
        }));
    }
    if fmath::hypot(p.rb, on_pinion) < p.form {
        return Err(refused(TeethRefusal::TipReachesFillet {
            of: Member::Pinion,
        }));
    }
    // The wheel's flank, met by the pinion's tip at path[1].
    if internal {
        if fmath::hypot(w.rb, path[1]) > w.form {
            return Err(refused(TeethRefusal::TipReachesFillet {
                of: Member::Wheel,
            }));
        }
    } else {
        let on_wheel = line - path[1];
        if on_wheel < 0.0 {
            return Err(refused(TeethRefusal::InvoluteInterference {
                of: Member::Wheel,
            }));
        }
        if fmath::hypot(w.rb, on_wheel) < w.form {
            return Err(refused(TeethRefusal::TipReachesFillet {
                of: Member::Wheel,
            }));
        }
    }
    // The tip circles against the root circles.
    let (pinion_root_clear, wheel_root_clear) = if internal {
        (w.ra - a >= p.rf, a + p.ra <= w.rf)
    } else {
        (a - w.ra >= p.rf, a - p.ra >= w.rf)
    };
    if !pinion_root_clear {
        return Err(refused(TeethRefusal::TipReachesRoot { of: Member::Pinion }));
    }
    if !wheel_root_clear {
        return Err(refused(TeethRefusal::TipReachesRoot { of: Member::Wheel }));
    }
    if internal && !trochoid_clear(&p, &w, a, inv_w) {
        return Err(refused(TeethRefusal::TrochoidInterference));
    }
    Ok(GearMesh {
        internal,
        centre_distance: a,
        working_pressure_angle: aw,
        working_radii: [r1, r2],
        backlash,
        path,
        base_pitch: TAU * p.rb / p.z,
    })
}

/// The internal pair's tips clear each other where the tip circles cross (step 6 of [`mesh`]).
fn trochoid_clear(p: &Numbers, w: &Numbers, a: f64, inv_w: f64) -> bool {
    let (ra1, ra2) = (p.ra, w.ra);
    // The tip circles cross: the path of contact is not empty, so the pinion's tip reaches
    // past the wheel's tip circle. Clamped against the last rounding only.
    let c1 = ((ra2 * ra2 - ra1 * ra1 - a * a) / (2.0 * a * ra1)).clamp(-1.0, 1.0);
    let c2 = ((a * a + ra2 * ra2 - ra1 * ra1) / (2.0 * a * ra2)).clamp(-1.0, 1.0);
    let inv_at = |g: &Numbers| inv(fmath::acos(g.rb / g.ra));
    let t1 = fmath::acos(c1) + inv_at(p) - inv_w;
    let t2 = fmath::acos(c2);
    (p.z / w.z) * t1 + inv_w - inv_at(w) >= t2
}
