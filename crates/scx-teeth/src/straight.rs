// Derived from solidcore `solidcore/crates/solidcore/src/teeth/straight.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): Teeth with
// straight flanks: straight-sided splines and serrations, shafts and the hubs that fit them.
// Changes: a piece is a `scx_planar::Segment` (a line or an arc, ends as data, computed once
// in `f64`) inside an `Outline` (79 §26), where the pin held `Piece::Line` and `Piece::Arc`
// with a start angle and a sweep: no angle is taken (`atan2`) to place a piece, and the order
// of the corners is decided by cross products against the window's end. The tooth is a window
// from `-pi/z` to `pi/z`, so the root arcs are halves at its ends and the lower half is the
// upper one mirrored bit for bit. The tolerance argument is gone (points are TE6's view), and
// so are the caps (`MAX_TEETH`, `MAX_LENGTH`, the 170 degree and the `1e-12`, `1e-15` slacks
// of the laying out): each refusal is a typed cause ([`TeethRefusal`]) and the finish of a
// corner is decided on the doubles. The serration's flank is turned by `sincosd` of half the
// angle in degrees (a half angle of 45 degrees is the exact `FRAC_1_SQRT_2` pair), not by
// `to_radians` and `sin`. `hub_for`'s corner test keeps `16 eps` of the radius for the
// rounding of the points it compares, where the pin kept `1e-9 (1 + r)`. The turning play
// takes the exact turns `Outline::turn` gives, its angles from `fmath` (`atan2`, `acos`, and
// `sin_cos` for the turn found) where the pin used the platform's, and works on the outlines
// directly: the pin's `Pair` is TE5's. `spline_pair`, `serration_pair` and the `Outline`'s
// point views are not here.
//! Teeth with straight flanks: straight-sided splines and serrations, shafts and the hubs that
//! fit them, every piece an exact [`Segment`] in an [`Outline`].
//!
//! A tooth is laid out from one line, its upper flank, and two circles about the axis, the
//! major and the minor circle. The lower flank is the upper one mirrored in the tooth's middle
//! line (the x axis), bit for bit. Where the flank meets the major circle the corner is left
//! sharp, cut by a chamfer, or rounded by a round that touches both; where it meets the minor
//! circle it is left sharp or rounded the same way.
//!
//! - A **straight-sided spline** ([`StraightSpline`]) has flanks parallel to the tooth's
//!   middle line, half the tooth's width from it: each flank is a line of one constant `y`.
//! - A **serration** ([`Serration`]) has many small teeth whose two flanks meet at a stated
//!   angle. Its flank crosses the mean of the major and minor circles a quarter of a pitch
//!   from the middle of the tooth, so that tooth and space are equally wide there. That is a
//!   plain construction, not a standard's.
//!
//! The hub's opening is laid out the same way: its spaces take the shaft's teeth, with the
//! flank moved away by the side clearance, the bottom of the space beyond the shaft's major
//! circle by the major clearance, and the hub's teeth short of the shaft's minor circle by the
//! minor clearance. [`hub_for`] and [`serration_hub_for`] derive the hub and refuse corners
//! that would come closer to the shaft than the smallest of the three clearances.
//! [`turning_play`] and [`serration_play`] give how far the hub turns on the shaft before the
//! flanks touch.
//!
//! Lengths are millimetres (any unit, the same throughout), the flank angle of a serration
//! degrees, angles of a result radians. No proportion here is taken from a standard.

// A refusal is written `!(x > y)` so that a NaN is refused with the rest.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::{FRAC_1_SQRT_2, TAU};

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::Segment;

use crate::error::{Quantity, TeethError, TeethRefusal, above, out_of_range, refused, within};
use crate::outline::{Outline, Piece, window};

type P = [f64; 2];

// ------------------------------------------------------------------------------------------
// Plane geometry
// ------------------------------------------------------------------------------------------

fn add(a: P, b: P) -> P {
    [a[0] + b[0], a[1] + b[1]]
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1]]
}

fn scaled(a: P, k: f64) -> P {
    [a[0] * k, a[1] * k]
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: P, b: P) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn length(a: P) -> f64 {
    fmath::hypot(a[0], a[1])
}

fn angle_of(a: P) -> f64 {
    fmath::atan2(a[1], a[0])
}

fn mirrored(p: P) -> P {
    [p[0], -p[1]]
}

const fn at(p: P) -> Point2 {
    Point2::new(p[0], p[1])
}

const fn pt(p: Point2) -> P {
    [p.x, p.y]
}

/// The segment mirrored in the x axis: the same shape on the other side, its sense reversed
/// by the reflection.
fn mirror_segment(s: &Segment) -> Segment {
    match *s {
        Segment::Line { start, end } => {
            Segment::line(at(mirrored(pt(start))), at(mirrored(pt(end))))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(
            at(mirrored(pt(centre))),
            at(mirrored(pt(start))),
            at(mirrored(pt(end))),
            sense.reversed(),
        ),
        Segment::Circle {
            centre,
            radius,
            sense,
        } => Segment::circle(at(mirrored(pt(centre))), radius, sense.reversed()),
        // `Segment` is `non_exhaustive`; this module makes lines and arcs only.
        other => other,
    }
}

/// A segment turned about the origin by `[cos, sin]`.
fn turn_segment(s: &Segment, [c, n]: P) -> Segment {
    let turn = |p: Point2| at([p.x * c - p.y * n, p.x * n + p.y * c]);
    match *s {
        Segment::Line { start, end } => Segment::line(turn(start), turn(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(turn(centre), turn(start), turn(end), sense),
        Segment::Circle {
            centre,
            radius,
            sense,
        } => Segment::circle(turn(centre), radius, sense),
        other => other,
    }
}

// ------------------------------------------------------------------------------------------
// One tooth from a flank line and two circles
// ------------------------------------------------------------------------------------------

/// How the corner where a flank meets the major circle of a shaft is finished.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TipCorner {
    /// Left sharp: the flank runs into the major circle.
    Plain,
    /// Cut by a straight chamfer at 45 degrees to the flank, starting `size` down the flank
    /// from the sharp corner. A `size` of 0 is no chamfer.
    Chamfer {
        /// How far down the flank the chamfer starts, from the sharp corner. At least 0.
        size: f64,
    },
    /// Rounded by a round of `radius` that touches the flank and the major circle. A `radius`
    /// of 0 is no round.
    Round {
        /// The radius of the round. At least 0.
        radius: f64,
    },
}

/// The finish of the corner where a flank meets the outer circle of a profile.
#[derive(Clone, Copy, Debug)]
enum Corner {
    Plain,
    Chamfer(f64),
    Round(f64),
}

impl Corner {
    fn of(tip: TipCorner) -> Result<Self, TeethError> {
        Ok(match tip {
            TipCorner::Plain => Self::Plain,
            TipCorner::Chamfer { size } => {
                match within(Quantity::ChamferSize, size, 0.0, f64::MAX)? {
                    0.0 => Self::Plain,
                    size => Self::Chamfer(size),
                }
            }
            TipCorner::Round { radius } => {
                Self::round(within(Quantity::TipRound, radius, 0.0, f64::MAX)?)
            }
        })
    }

    fn round(radius: f64) -> Self {
        if radius > 0.0 {
            Self::Round(radius)
        } else {
            Self::Plain
        }
    }
}

/// Which part a profile is, to name the cause of a refusal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Kind {
    Shaft,
    Hub,
}

impl Kind {
    /// Why the corners at the outer circle meet each other.
    const fn outer_meet(self) -> TeethRefusal {
        match self {
            Self::Shaft => TeethRefusal::PointedBelowTip,
            Self::Hub => TeethRefusal::RootRoundsOverlap,
        }
    }

    /// Why the inner corners reach the next tooth's.
    const fn inner_meet(self) -> TeethRefusal {
        match self {
            Self::Shaft => TeethRefusal::TeethMeetAtRoot,
            Self::Hub => TeethRefusal::SpacesMeetAtTips,
        }
    }
}

/// A tooth (or, in a hub, a space) between two circles about the axis, centred on the x axis.
/// Its upper flank is the line of points `q` with `q . normal = offset`, `normal` a unit vector
/// pointing away from the tooth.
#[derive(Clone, Copy, Debug)]
struct Profile {
    teeth: u32,
    normal: P,
    offset: f64,
    outer: f64,
    inner: f64,
    outer_corner: Corner,
    inner_round: f64,
    kind: Kind,
}

/// The outer corner of a profile, laid out.
#[derive(Clone, Copy, Debug)]
enum OuterLaid {
    Plain,
    Chamfer {
        on_flank: P,
        on_circle: P,
    },
    Round {
        centre: P,
        radius: f64,
        on_circle: P,
        on_flank: P,
    },
}

/// The upper flank of a profile and its corners, laid out.
#[derive(Clone, Copy, Debug)]
struct Laid {
    /// Where the flank meets the outer and the inner circle, sharp.
    outer_apex: P,
    inner_apex: P,
    /// Where the straight flank ends at the outer and at the inner corner.
    flank_outer: P,
    flank_inner: P,
    /// Where the arc on the outer circle begins (its upper end) and where the arc on the
    /// inner circle begins (counter-clockwise from the upper flank).
    tip_end: P,
    root_start: P,
    outer: OuterLaid,
    /// The inner round: its centre and where it meets the inner circle.
    inner_centre: Option<P>,
}

impl Profile {
    /// Along the flank, towards the axis.
    fn inward(&self) -> P {
        [-self.normal[1], self.normal[0]]
    }

    /// Where the line `q . normal = level` (parallel to the flank) first meets the circle of
    /// `radius` about the axis, coming in from outside along the tooth.
    fn crossing(&self, level: f64, radius: f64) -> Option<P> {
        if !(radius > level.abs()) {
            return None;
        }
        let along = -((radius - level) * (radius + level)).sqrt();
        Some(add(
            scaled(self.normal, level),
            scaled(self.inward(), along),
        ))
    }

    /// Every number is within the range whose squares and sums the laying out may take.
    fn sized(&self) -> Result<(), TeethError> {
        let limit = f64::MAX / 16.0;
        let ok = [self.offset, self.outer, self.inner, self.inner_round]
            .into_iter()
            .chain(match self.outer_corner {
                Corner::Plain => None,
                Corner::Chamfer(x) | Corner::Round(x) => Some(x),
            })
            .all(|v| v * v <= limit);
        if ok {
            Ok(())
        } else {
            Err(refused(TeethRefusal::Overflow))
        }
    }

    fn laid(&self) -> Result<Laid, TeethError> {
        self.sized()?;
        let (c, n, w) = (self.offset, self.normal, self.inward());
        let missing = refused(TeethRefusal::FlankMissesCircles);
        let outer_apex = self.crossing(c, self.outer).ok_or(missing)?;
        let inner_apex = self.crossing(c, self.inner).ok_or(missing)?;
        let (flank_outer, tip_end, outer) = match self.outer_corner {
            Corner::Plain => (outer_apex, outer_apex, OuterLaid::Plain),
            Corner::Chamfer(size) => {
                let on_flank = add(outer_apex, scaled(w, size));
                if !(length(on_flank) < self.outer) {
                    return Err(refused(TeethRefusal::ChamferTooLarge));
                }
                // The 45 degree line from the flank, back towards the circle through the
                // tooth: the root of `|on_flank + t way| = outer` that is not negative.
                let way = scaled(sub([0.0, 0.0], add(w, n)), FRAC_1_SQRT_2);
                let (b, k) = (
                    dot(on_flank, way),
                    dot(on_flank, on_flank) - self.outer * self.outer,
                );
                let on_circle = add(on_flank, scaled(way, -b + (b * b - k).sqrt()));
                (
                    on_flank,
                    on_circle,
                    OuterLaid::Chamfer {
                        on_flank,
                        on_circle,
                    },
                )
            }
            Corner::Round(radius) => {
                // `crossing` puts the centre on the tip's side of the flank's foot (`along < 0`),
                // so the round turns the outline the right way round; where the round takes the
                // whole tip, its upper end is below the axis, refused below.
                let centre = self
                    .crossing(c - radius, self.outer - radius)
                    .filter(|_| radius < self.outer)
                    .ok_or(refused(TeethRefusal::OuterRoundTooLarge))?;
                let on_flank = add(centre, scaled(n, radius));
                let on_circle = scaled(centre, self.outer / (self.outer - radius));
                (
                    on_flank,
                    on_circle,
                    OuterLaid::Round {
                        centre,
                        radius,
                        on_circle,
                        on_flank,
                    },
                )
            }
        };
        let (flank_inner, root_start, inner_centre) = if self.inner_round > 0.0 {
            let rho = self.inner_round;
            let centre = self.crossing(c + rho, self.inner + rho).ok_or(missing)?;
            let on_flank = sub(centre, scaled(n, rho));
            let on_circle = scaled(centre, self.inner / (self.inner + rho));
            (on_flank, on_circle, Some(centre))
        } else {
            (inner_apex, inner_apex, None)
        };
        let [cos, sin] = half_pitch(self.teeth);
        let edge = [cos, sin];
        // The upper end of the arc on the outer circle is on or above the axis.
        if !(tip_end[1] >= 0.0) {
            return Err(refused(self.kind.outer_meet()));
        }
        // And both corners lie within the window: before the middle of the next space.
        if !(cross(root_start, edge) >= 0.0 && cross(tip_end, edge) > 0.0) {
            return Err(refused(self.kind.inner_meet()));
        }
        if !(dot(flank_inner, w) - dot(flank_outer, w) >= 0.0) {
            return Err(refused(TeethRefusal::NoFlankLeft));
        }
        Ok(Laid {
            outer_apex,
            inner_apex,
            flank_outer,
            flank_inner,
            tip_end,
            root_start,
            outer,
            inner_centre,
        })
    }

    /// The pieces of one tooth, counter-clockwise from the window's start to its end: the
    /// upper half first, and the lower half is its mirror, reversed.
    fn pieces(&self) -> Result<Vec<Piece>, TeethError> {
        let laid = self.laid()?;
        let origin = Point2::new(0.0, 0.0);
        let z = f64::from(self.teeth);
        let [_, edge_up] = window(self.inner, z);
        let line = |upper: &mut Vec<Segment>, from: P, to: P| {
            if from != to {
                upper.push(Segment::line(at(from), at(to)));
            }
        };
        // The upper half, from the tip's corner to the window's end.
        let mut upper: Vec<Segment> = Vec::with_capacity(5);
        match laid.outer {
            OuterLaid::Plain => {}
            OuterLaid::Chamfer {
                on_flank,
                on_circle,
            } => line(&mut upper, on_circle, on_flank),
            OuterLaid::Round {
                centre,
                on_circle,
                on_flank,
                ..
            } => {
                if on_circle != on_flank {
                    upper.push(Segment::arc(
                        at(centre),
                        at(on_circle),
                        at(on_flank),
                        Sense::Forward,
                    ));
                }
            }
        }
        line(&mut upper, laid.flank_outer, laid.flank_inner);
        if let Some(centre) = laid.inner_centre
            && laid.flank_inner != laid.root_start
        {
            upper.push(Segment::arc(
                at(centre),
                at(laid.flank_inner),
                at(laid.root_start),
                Sense::Reversed,
            ));
        }
        // The arc on the inner circle to the window's end: none where the corner is on it.
        if cross(laid.root_start, pt(edge_up)) > 0.0 {
            upper.push(Segment::arc(
                origin,
                at(laid.root_start),
                edge_up,
                Sense::Forward,
            ));
        }
        let mut tooth = Vec::with_capacity(2 * upper.len() + 1);
        tooth.extend(
            upper
                .iter()
                .rev()
                .map(|s| Piece::Segment(mirror_segment(s).reversed())),
        );
        if laid.tip_end[1] > 0.0 {
            tooth.push(Piece::Segment(Segment::arc(
                origin,
                at(mirrored(laid.tip_end)),
                at(laid.tip_end),
                Sense::Forward,
            )));
        }
        tooth.extend(upper.into_iter().map(Piece::Segment));
        Ok(tooth)
    }

    fn outline(&self) -> Result<Outline, TeethError> {
        Outline::new(self.teeth, self.pieces()?)
    }
}

/// `[cos, sin]` of `pi / teeth`, from degrees.
fn half_pitch(teeth: u32) -> P {
    let (sin, cos) = fmath::sincosd(180.0 / f64::from(teeth));
    [cos, sin]
}

fn checked_teeth(teeth: u32) -> Result<u32, TeethError> {
    above(Quantity::Teeth, f64::from(teeth), 1.0, f64::from(u32::MAX)).map(|_| teeth)
}

/// The major and minor radius from two diameters, the major the larger.
fn radii(major_diameter: f64, minor_diameter: f64) -> Result<(f64, f64), TeethError> {
    let major = above(Quantity::MajorDiameter, major_diameter, 0.0, f64::MAX)? / 2.0;
    let minor = above(Quantity::MinorDiameter, minor_diameter, 0.0, f64::MAX)? / 2.0;
    if !(minor < major) {
        return Err(refused(TeethRefusal::MinorNotBelowMajor));
    }
    Ok((major, minor))
}

// ------------------------------------------------------------------------------------------
// The hub that fits
// ------------------------------------------------------------------------------------------

/// How a hub fits its shaft, for straight-sided splines and serrations alike.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StraightFit {
    /// The gap between each flank of a shaft's tooth and the hub's flank beside it when the
    /// hub is centred, measured at right angles to the flanks. At least 0.
    pub side_clearance: f64,
    /// The gap between the shaft's major circle and the bottom of the hub's spaces. At least 0.
    pub major_clearance: f64,
    /// The gap between the tips of the hub's teeth and the shaft's minor circle. At least 0.
    pub minor_clearance: f64,
    /// The radius of the rounds at the bottom corners of the hub's spaces (0 for sharp
    /// corners).
    pub hub_root_round: f64,
    /// The radius of the rounds at the tips of the hub's teeth (0 for sharp corners).
    pub hub_tip_round: f64,
}

/// The five numbers of a fit, checked, and the smallest of the three clearances.
fn clearances(fit: &StraightFit) -> Result<([f64; 3], f64), TeethError> {
    let side = within(Quantity::SideClearance, fit.side_clearance, 0.0, f64::MAX)?;
    let major = within(Quantity::MajorClearance, fit.major_clearance, 0.0, f64::MAX)?;
    let minor = within(Quantity::MinorClearance, fit.minor_clearance, 0.0, f64::MAX)?;
    within(Quantity::FilletRadius, fit.hub_root_round, 0.0, f64::MAX)?;
    within(Quantity::TipRound, fit.hub_tip_round, 0.0, f64::MAX)?;
    Ok(([side, major, minor], side.min(major).min(minor)))
}

/// The circles about which the outer corner of a part is made: the points, each with its own
/// radius, whose circles together make up the corner (a sharp corner is a circle of no radius
/// at its point).
fn outer_circles(laid: &Laid) -> Vec<(P, f64)> {
    match laid.outer {
        OuterLaid::Plain => vec![(laid.outer_apex, 0.0)],
        OuterLaid::Chamfer {
            on_flank,
            on_circle,
        } => vec![(on_flank, 0.0), (on_circle, 0.0)],
        OuterLaid::Round { centre, radius, .. } => vec![(centre, radius)],
    }
}

/// Whether a hub keeps at least `gap` from its shaft at the two corners of a flank.
///
/// At the outer corner the shaft's corner, grown by the gap, must stay within the hub's space:
/// each circle of the shaft's corner, grown by the gap, must lie inside the space. Where the
/// space's corner is rounded, a circle that sits in the corner, beyond the two lines through
/// the round's centre at right angles to the flank and to the major circle, lies inside the
/// space when it lies inside the round. At the inner corner the same holds for the hub's tooth
/// in the shaft's space. The distances compared are of points that carry their rounding, so a
/// gap met exactly is met to `16 eps` of the hub's radius.
fn corners_keep(
    shaft: (&Profile, &Laid),
    hub: (&Profile, &Laid),
    gap: f64,
) -> Result<(), TeethError> {
    let ((shaft, shaft_laid), (hub, hub_laid)) = (shaft, hub);
    let (n, w) = (shaft.normal, shaft.inward());
    let slack = 16.0 * f64::EPSILON * hub.outer;
    for (q, own) in outer_circles(shaft_laid) {
        let need = own + gap;
        let mut fits =
            dot(q, n) <= hub.offset - need + slack && length(q) <= hub.outer - need + slack;
        if let OuterLaid::Round { centre, radius, .. } = hub_laid.outer
            && radius > need
        {
            let in_corner = dot(sub(q, centre), w) <= 0.0 && cross(centre, q) >= 0.0;
            fits &= !in_corner || length(sub(q, centre)) <= radius - need + slack;
        }
        if !fits {
            return Err(refused(TeethRefusal::HubRootRoundsTooClose));
        }
    }
    let q = hub_laid.inner_centre.unwrap_or(hub_laid.inner_apex);
    let need = hub.inner_round + gap;
    let mut fits =
        dot(q, n) >= shaft.offset + need - slack && length(q) >= shaft.inner + need - slack;
    if let Some(centre) = shaft_laid.inner_centre
        && shaft.inner_round > need
    {
        let in_corner = dot(sub(q, centre), w) >= 0.0 && cross(centre, q) <= 0.0;
        fits &= !in_corner || length(sub(q, centre)) <= shaft.inner_round - need + slack;
    }
    if !fits {
        return Err(refused(TeethRefusal::HubTipsTooClose));
    }
    Ok(())
}

/// The hub's profile for a shaft's profile and a fit, checked against the shaft.
fn hub_profile(shaft: &Profile, fit: &StraightFit) -> Result<Profile, TeethError> {
    let ([side, major, minor], least) = clearances(fit)?;
    let hub = Profile {
        teeth: shaft.teeth,
        normal: shaft.normal,
        offset: shaft.offset + side,
        outer: shaft.outer + major,
        inner: shaft.inner + minor,
        outer_corner: Corner::round(fit.hub_root_round),
        inner_round: fit.hub_tip_round,
        kind: Kind::Hub,
    };
    hub.sized()?;
    if !(hub.inner < shaft.outer) {
        return Err(refused(TeethRefusal::MinorClearanceTooLarge));
    }
    let (shaft_laid, hub_laid) = (shaft.laid()?, hub.laid()?);
    corners_keep((shaft, &shaft_laid), (&hub, &hub_laid), least)?;
    Ok(hub)
}

// ------------------------------------------------------------------------------------------
// Straight-sided splines
// ------------------------------------------------------------------------------------------

/// A shaft with straight-sided teeth: each tooth has two flanks parallel to its middle line,
/// `tooth_width` apart, and stands between the minor and the major circle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StraightSpline {
    /// How many teeth: at least 2.
    pub teeth: u32,
    /// The diameter over the tips of the teeth. Above the minor diameter.
    pub major_diameter: f64,
    /// The diameter at the bottom of the spaces between the teeth. Above 0.
    pub minor_diameter: f64,
    /// The width of a tooth between its two flanks. Above 0.
    pub tooth_width: f64,
    /// The radius of the rounds where the flanks meet the minor circle (0 for sharp corners).
    pub root_round: f64,
    /// How the corners at the tips are finished.
    pub tip: TipCorner,
}

impl StraightSpline {
    fn profile(&self) -> Result<Profile, TeethError> {
        let teeth = checked_teeth(self.teeth)?;
        let (outer, inner) = radii(self.major_diameter, self.minor_diameter)?;
        let width = above(Quantity::ToothWidth, self.tooth_width, 0.0, f64::MAX)?;
        let profile = Profile {
            teeth,
            normal: [0.0, 1.0],
            offset: width / 2.0,
            outer,
            inner,
            outer_corner: Corner::of(self.tip)?,
            inner_round: within(Quantity::FilletRadius, self.root_round, 0.0, f64::MAX)?,
            kind: Kind::Shaft,
        };
        profile.laid()?;
        Ok(profile)
    }

    /// The outline of the shaft, a tooth centred on the x axis: exact lines and arcs.
    ///
    /// # Errors
    /// A [`TeethRefusal`] naming why the teeth cannot exist: a number out of range, a flank
    /// that misses a circle, corners that meet, neighbouring teeth that meet at the root.
    pub fn outline(&self) -> Result<Outline, TeethError> {
        self.profile()?.outline()
    }
}

/// The opening of a hub for a straight-sided spline: spaces with parallel flanks `space_width`
/// apart between the hub's minor circle (the tips of its teeth) and its major circle (the
/// bottom of its spaces).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StraightHub {
    /// How many spaces: at least 2.
    pub teeth: u32,
    /// The diameter at the bottom of the spaces. Above the minor diameter.
    pub major_diameter: f64,
    /// The diameter over the tips of the hub's teeth. Above 0.
    pub minor_diameter: f64,
    /// The width of a space between its two flanks. Above 0.
    pub space_width: f64,
    /// The radius of the rounds at the bottom corners of the spaces (0 for sharp corners).
    pub root_round: f64,
    /// The radius of the rounds at the tips of the hub's teeth (0 for sharp corners).
    pub tip_round: f64,
}

impl StraightHub {
    fn profile(&self) -> Result<Profile, TeethError> {
        let teeth = checked_teeth(self.teeth)?;
        let (outer, inner) = radii(self.major_diameter, self.minor_diameter)?;
        let width = above(Quantity::SpaceWidth, self.space_width, 0.0, f64::MAX)?;
        let profile = Profile {
            teeth,
            normal: [0.0, 1.0],
            offset: width / 2.0,
            outer,
            inner,
            outer_corner: Corner::round(within(
                Quantity::FilletRadius,
                self.root_round,
                0.0,
                f64::MAX,
            )?),
            inner_round: within(Quantity::TipRound, self.tip_round, 0.0, f64::MAX)?,
            kind: Kind::Hub,
        };
        profile.laid()?;
        Ok(profile)
    }

    /// The outline of the hub's opening, a space centred on the x axis: exact lines and arcs.
    ///
    /// # Errors
    /// As [`StraightSpline::outline`].
    pub fn outline(&self) -> Result<Outline, TeethError> {
        self.profile()?.outline()
    }
}

/// The hub that fits a straight-sided spline: spaces wider than the teeth by the side
/// clearance on each side, their bottoms beyond the shaft's major circle by the major
/// clearance, and the hub's teeth short of the shaft's minor circle by the minor clearance.
///
/// # Errors
/// The shaft's refusals, and [`TeethRefusal::MinorClearanceTooLarge`], those of the hub's own
/// corners, and [`TeethRefusal::HubRootRoundsTooClose`] or [`TeethRefusal::HubTipsTooClose`]
/// where its rounds would come closer to the shaft than the smallest of the three clearances.
pub fn hub_for(shaft: &StraightSpline, fit: &StraightFit) -> Result<StraightHub, TeethError> {
    let hub = hub_profile(&shaft.profile()?, fit)?;
    Ok(StraightHub {
        teeth: shaft.teeth,
        major_diameter: 2.0 * hub.outer,
        minor_diameter: 2.0 * hub.inner,
        space_width: 2.0 * hub.offset,
        root_round: fit.hub_root_round,
        tip_round: fit.hub_tip_round,
    })
}

/// How far, in radians, the hub of [`hub_for`] turns on its shaft either way from centred
/// before a flank touches: found exactly from the lines and arcs of the two outlines.
///
/// # Errors
/// As [`hub_for`], and [`TeethRefusal::TurnsFreely`] where it touches nowhere within a pitch.
pub fn turning_play(shaft: &StraightSpline, fit: &StraightFit) -> Result<f64, TeethError> {
    let profile = shaft.profile()?;
    play_of(&profile, &hub_profile(&profile, fit)?)
}

// ------------------------------------------------------------------------------------------
// Serrations
// ------------------------------------------------------------------------------------------

/// A serrated shaft: many small teeth with straight flanks that meet at `flank_angle`.
///
/// The flank crosses the circle midway between the major and the minor circle a quarter of a
/// pitch from the middle of the tooth, so that tooth and space are equally wide there. The
/// tips are flats on the major circle, with sharp, chamfered or rounded corners; the roots are
/// flats on the minor circle with sharp or rounded corners. The two flanks of a tooth are the
/// lines at `flank_angle` to each other: the unit normal of the upper one is
/// `(sin, cos)` of half the angle, from degrees ([`fmath::sincosd`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Serration {
    /// How many teeth: at least 2.
    pub teeth: u32,
    /// The diameter over the tips. Above the minor diameter.
    pub major_diameter: f64,
    /// The diameter at the roots. Above 0.
    pub minor_diameter: f64,
    /// The angle between the two flanks of a tooth, in degrees, above 0 and below 180.
    pub flank_angle: f64,
    /// How the corners at the tips are finished.
    pub tip: TipCorner,
    /// The radius of the rounds where the flanks meet the minor circle (0 for sharp corners).
    pub root_round: f64,
}

impl Serration {
    fn profile(&self) -> Result<Profile, TeethError> {
        let teeth = checked_teeth(self.teeth)?;
        let (outer, inner) = radii(self.major_diameter, self.minor_diameter)?;
        let angle = above(Quantity::FlankAngle, self.flank_angle, 0.0, 180.0)?;
        if angle >= 180.0 {
            // Half a turn is two flanks on one line: no tooth.
            return Err(out_of_range(Quantity::FlankAngle, angle, 0.0, 180.0));
        }
        // The flank turned by half the flank angle from the tooth's middle line, through the
        // point of the mean circle a quarter of a pitch from the middle of the tooth.
        let (sin, cos) = fmath::sincosd(angle / 2.0);
        let normal = [sin, cos];
        let (qs, qc) = fmath::sincosd(90.0 / f64::from(teeth));
        let mean = (outer + inner) / 2.0;
        let offset = dot(normal, [mean * qc, mean * qs]);
        let profile = Profile {
            teeth,
            normal,
            offset,
            outer,
            inner,
            outer_corner: Corner::of(self.tip)?,
            inner_round: within(Quantity::FilletRadius, self.root_round, 0.0, f64::MAX)?,
            kind: Kind::Shaft,
        };
        profile.laid()?;
        Ok(profile)
    }

    /// The outline of the shaft, a tooth centred on the x axis: exact lines and arcs.
    ///
    /// # Errors
    /// As [`StraightSpline::outline`].
    pub fn outline(&self) -> Result<Outline, TeethError> {
        self.profile()?.outline()
    }

    /// Where the two flanks of a tooth, carried on, would meet: the radius of the sharp point
    /// of a tooth.
    ///
    /// # Errors
    /// The shaft's refusals; [`TeethRefusal::Overflow`] where the point is beyond the doubles.
    pub fn sharp_tip_radius(&self) -> Result<f64, TeethError> {
        let p = self.profile()?;
        // On the x axis: q = (x, 0) with x * normal.x = offset.
        let radius = p.offset / p.normal[0];
        if radius.is_finite() {
            Ok(radius)
        } else {
            Err(refused(TeethRefusal::Overflow))
        }
    }
}

/// The hub that fits a serrated shaft: the shaft and the fit it was derived with
/// ([`serration_hub_for`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SerratedHub {
    /// The shaft the hub fits.
    pub shaft: Serration,
    /// How it fits.
    pub fit: StraightFit,
}

impl SerratedHub {
    fn profile(&self) -> Result<Profile, TeethError> {
        hub_profile(&self.shaft.profile()?, &self.fit)
    }

    /// The outline of the hub's opening, a space centred on the x axis: exact lines and arcs.
    ///
    /// # Errors
    /// As [`serration_hub_for`].
    pub fn outline(&self) -> Result<Outline, TeethError> {
        self.profile()?.outline()
    }

    /// The diameter at the bottom of the hub's spaces.
    ///
    /// # Errors
    /// As [`serration_hub_for`].
    pub fn major_diameter(&self) -> Result<f64, TeethError> {
        Ok(2.0 * self.profile()?.outer)
    }

    /// The diameter over the tips of the hub's teeth.
    ///
    /// # Errors
    /// As [`serration_hub_for`].
    pub fn minor_diameter(&self) -> Result<f64, TeethError> {
        Ok(2.0 * self.profile()?.inner)
    }
}

/// The hub that fits a serrated shaft: its flanks moved away from the shaft's by the side
/// clearance, at right angles to them, the bottoms of its spaces beyond the shaft's major
/// circle by the major clearance and its teeth short of the shaft's minor circle by the minor
/// clearance.
///
/// # Errors
/// As [`hub_for`].
pub fn serration_hub_for(shaft: &Serration, fit: &StraightFit) -> Result<SerratedHub, TeethError> {
    hub_profile(&shaft.profile()?, fit)?;
    Ok(SerratedHub {
        shaft: *shaft,
        fit: *fit,
    })
}

/// How far, in radians, the hub of [`serration_hub_for`] turns on its shaft either way from
/// centred before a flank touches.
///
/// # Errors
/// As [`turning_play`].
pub fn serration_play(shaft: &Serration, fit: &StraightFit) -> Result<f64, TeethError> {
    let profile = shaft.profile()?;
    play_of(&profile, &hub_profile(&profile, fit)?)
}

// ------------------------------------------------------------------------------------------
// The turning play
// ------------------------------------------------------------------------------------------

/// How near to a piece's end a point of contact counts as on the piece, as a fraction of the
/// outlines' size: the corners that touch are at the ends of their pieces.
const ON_PIECE: f64 = 1e-9;
/// How far past 1 a cosine may be and still be a graze (a tangent contact).
const GRAZE: f64 = 1e-12;

/// A line or an arc of an outline, for the search for a contact.
#[derive(Clone, Copy, Debug)]
enum Prim {
    Line {
        from: P,
        to: P,
    },
    Arc {
        centre: P,
        radius: f64,
        start: f64,
        sweep: f64,
        from: P,
        to: P,
    },
}

impl Prim {
    fn of(s: &Segment) -> Option<Self> {
        match *s {
            Segment::Line { start, end } => Some(Self::Line {
                from: pt(start),
                to: pt(end),
            }),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (centre, from, to) = (pt(centre), pt(start), pt(end));
                let sign = sense.sign();
                let first = angle_of(sub(from, centre));
                let last = angle_of(sub(to, centre));
                Some(Self::Arc {
                    centre,
                    radius: length(sub(from, centre)),
                    start: first,
                    sweep: sign * ((last - first) * sign).rem_euclid(TAU),
                    from,
                    to,
                })
            }
            _ => None,
        }
    }

    const fn ends(&self) -> [P; 2] {
        match *self {
            Self::Line { from, to } | Self::Arc { from, to, .. } => [from, to],
        }
    }

    /// Whether `q`, a point on the circle or the line of the piece, lies within it, to `within`.
    fn holds(&self, q: P, within: f64) -> bool {
        match *self {
            Self::Line { from, to } => {
                let along = sub(to, from);
                let long = length(along);
                if !(long > 0.0) {
                    return length(sub(q, from)) <= within;
                }
                let t = dot(sub(q, from), along) / long;
                t >= -within && t <= long + within
            }
            Self::Arc {
                centre,
                radius,
                start,
                sweep,
                ..
            } => {
                if !(radius > within) {
                    return length(sub(q, centre)) <= radius + within;
                }
                let slack = within / radius;
                let into = ((angle_of(sub(q, centre)) - start) * sweep.signum()).rem_euclid(TAU);
                into <= sweep.abs() + slack || into >= TAU - slack
            }
        }
    }
}

/// `p` turned about the origin by `angle`.
fn rotated(p: P, angle: f64) -> P {
    let (s, c) = fmath::sin_cos(angle);
    [p[0] * c - p[1] * s, p[0] * s + p[1] * c]
}

/// The turns (radians, from 0 up to a whole turn) by which a point `p` turned about the origin
/// in the sense `sense` (1 counter-clockwise, -1 clockwise) comes to an angle `alpha` that
/// satisfies `cos(alpha - towards) = ratio`.
fn turns_to(p: P, sense: f64, towards: f64, ratio: f64) -> Vec<f64> {
    if !(ratio.abs() <= 1.0 + GRAZE) {
        return Vec::new();
    }
    let half = fmath::acos(ratio.clamp(-1.0, 1.0));
    let from = angle_of(p);
    [half, -half]
        .into_iter()
        .map(|x| {
            let turn = (sense * (towards + x - from)).rem_euclid(TAU);
            if turn > TAU - GRAZE { 0.0 } else { turn }
        })
        .collect()
}

/// Turns at which a point turned about the origin comes onto the line of points `q` with
/// `q . normal = offset`.
fn onto_line(p: P, sense: f64, normal: P, offset: f64) -> Vec<f64> {
    let r = length(p);
    if !(r > 0.0) {
        return Vec::new();
    }
    turns_to(p, sense, angle_of(normal), offset / r)
}

/// Turns at which a point turned about the origin comes onto the circle of `centre` and
/// `radius`. None for a circle about the origin: the turning point keeps its distance from it.
fn onto_circle(p: P, sense: f64, centre: P, radius: f64) -> Vec<f64> {
    let (r, c) = (length(p), length(centre));
    if !(r > 0.0 && c > 1e-12 * (1.0 + r)) {
        return Vec::new();
    }
    turns_to(
        p,
        sense,
        angle_of(centre),
        (r * r + c * c - radius * radius) / (2.0 * r * c),
    )
}

/// The line of a straight piece as its unit normal (to the right of the direction of travel)
/// and offset.
fn line_of(from: P, to: P) -> Option<(P, f64)> {
    let along = sub(to, from);
    let long = length(along);
    if !(long > 0.0) {
        return None;
    }
    let normal = [along[1] / long, -along[0] / long];
    Some((normal, dot(normal, from)))
}

/// The smallest turn, from 0 up to `limit` radians, by which the part `turning` can be turned
/// counter-clockwise about the origin before it touches the part `fixed`; none if it does not
/// touch within `limit`.
///
/// Both parts are lines and arcs. Two outlines that turn into contact first meet where a
/// corner of one reaches the other, or where a round of one comes to touch a line or a round
/// of the other. Each such event is a point on a circle about the origin reaching a line or a
/// circle, which has a closed answer; the events whose point of contact lies on both pieces
/// are the contacts, and the first of them is the answer. Pieces that turn on themselves (arcs
/// about the origin) never come into contact by turning and are passed over.
fn first_touch(fixed: &[Prim], turning: &[Prim], limit: f64) -> Option<f64> {
    let size = fixed
        .iter()
        .chain(turning)
        .flat_map(Prim::ends)
        .map(length)
        .fold(1.0, f64::max);
    let within = ON_PIECE * size;
    let mut best: Option<f64> = None;
    let mut keep = |turn: f64| {
        if turn <= limit && best.is_none_or(|b| turn < b) {
            best = Some(turn);
        }
    };
    let corners = |pieces: &[Prim]| -> Vec<P> { pieces.iter().flat_map(Prim::ends).collect() };
    // A corner of one part reaching a piece of the other, the other standing still: a corner of
    // the turning part turns forwards, a corner of the fixed part backwards as seen from the
    // turning part.
    for (corners, pieces, sense) in [
        (corners(turning), fixed, 1.0),
        (corners(fixed), turning, -1.0),
    ] {
        for &corner in &corners {
            for piece in pieces {
                let turns = match *piece {
                    Prim::Line { from, to } => line_of(from, to)
                        .map_or(Vec::new(), |(n, k)| onto_line(corner, sense, n, k)),
                    Prim::Arc { centre, radius, .. } => onto_circle(corner, sense, centre, radius),
                };
                for turn in turns {
                    if piece.holds(rotated(corner, sense * turn), within) {
                        keep(turn);
                    }
                }
            }
        }
    }
    // A round of the turning part coming to touch a line or a round of the fixed part.
    for round in turning {
        let Prim::Arc {
            centre: ct,
            radius: e,
            ..
        } = *round
        else {
            continue;
        };
        if !(length(ct) > within && e > 0.0) {
            continue;
        }
        for piece in fixed {
            match *piece {
                Prim::Line { from, to } => {
                    let Some((n, k)) = line_of(from, to) else {
                        continue;
                    };
                    for turn in [k + e, k - e]
                        .into_iter()
                        .flat_map(|level| onto_line(ct, 1.0, n, level))
                    {
                        let on = rotated(ct, turn);
                        let q = sub(on, scaled(n, dot(n, on) - k));
                        if piece.holds(q, within) && round.holds(rotated(q, -turn), within) {
                            keep(turn);
                        }
                    }
                }
                Prim::Arc {
                    centre: cf,
                    radius: d,
                    ..
                } => {
                    for (reach, outward) in [(d + e, true), ((d - e).abs(), d > e)] {
                        if !(reach > 0.0) {
                            continue;
                        }
                        for turn in onto_circle(ct, 1.0, cf, reach) {
                            let on = rotated(ct, turn);
                            let apart = length(sub(on, cf));
                            if !(apart > 0.0) {
                                continue;
                            }
                            let toward =
                                scaled(sub(on, cf), if outward { d / apart } else { -d / apart });
                            let q = add(cf, toward);
                            if piece.holds(q, within) && round.holds(rotated(q, -turn), within) {
                                keep(turn);
                            }
                        }
                    }
                }
            }
        }
    }
    // A round of the fixed part coming to touch a line of the turning part.
    for round in fixed {
        let Prim::Arc {
            centre: cf,
            radius: d,
            ..
        } = *round
        else {
            continue;
        };
        if !(length(cf) > within && d > 0.0) {
            continue;
        }
        for line in turning {
            let Prim::Line { from, to } = *line else {
                continue;
            };
            let Some((n, k)) = line_of(from, to) else {
                continue;
            };
            for turn in [k + d, k - d]
                .into_iter()
                .flat_map(|level| onto_line(cf, -1.0, n, level))
            {
                let on = rotated(cf, -turn);
                let q = sub(on, scaled(n, dot(n, on) - k));
                if line.holds(q, within) && round.holds(rotated(q, turn), within) {
                    keep(turn);
                }
            }
        }
    }
    best
}

/// The pieces of the teeth `-2` to `2` of an outline (all of them when it has fewer than five
/// teeth): enough to find every contact of one tooth of another part that turns by less than a
/// pitch. The turns are the outline's exact ones.
fn pieces_near(outline: &Outline) -> Vec<Prim> {
    let z = outline.teeth();
    let ks: Vec<u32> = if z < 5 {
        (0..z).collect()
    } else {
        vec![0, 1, 2, z - 2, z - 1]
    };
    ks.into_iter()
        .flat_map(|k| {
            let turn = outline.turn(k);
            outline.tooth().iter().filter_map(move |piece| match piece {
                Piece::Segment(s) => Prim::of(&turn_segment(s, turn)),
                _ => None,
            })
        })
        .collect()
}

/// The turning play of a hub on its shaft from the two profiles: how far the hub turns
/// counter-clockwise from where it stands before it touches the shaft.
fn play_of(shaft: &Profile, hub: &Profile) -> Result<f64, TeethError> {
    let (shaft, hub) = (shaft.outline()?, hub.outline()?);
    let cycle = TAU / f64::from(shaft.teeth());
    first_touch(&pieces_near(&shaft), &pieces_near(&hub), cycle)
        .ok_or_else(|| refused(TeethRefusal::TurnsFreely))
}
