// Written for solidcorex. Apache-2.0.
//! A section's corners (research 86 §4, task FR5): how its outline turns at each joint, which
//! of its arcs are inside corners' fillets, and how far a line leaves the box round a section.
//! The measures a member's fit is decided on: an open section (an angle, a channel, a beam)
//! against a closed one (a tube, a bar), an inside fillet that squaring would cut into, the
//! far side of the members an end fits against.
//!
//! **The outline** is a [`Region`]'s outer loop, so it is closed, simple and counter-clockwise
//! already (the region reversed it if it was drawn clockwise). The material is then on the left
//! of travel, and a joint turning left is a convex corner of the material, one turning right an
//! inside corner. No winding sum is needed (the pin summed chord areas, which mis-signs an
//! outline made mostly of arcs).
//!
//! **A turn** ([`Turn`]) is the signed angle from the tangent a segment arrives with to the one
//! the next leaves with, `atan2(cross, dot)` in `(-pi, pi]`: positive convex, negative inside,
//! zero smooth. It is scale-free where the pin's `(b - a) x (d - c) * winding` grew with the
//! side lengths. Whether a negative turn *matters* is a geometric rule on the region's own
//! resolution, in place of the pin's `-1e-9`: it is an inside corner when the sideways
//! deviation it makes over the shorter adjacent side, `|angle| * reach`, exceeds the zone.
//! A kink of `1e-12` rad on a 100 mm side is the same place as straight; one of `1e-3` is not.
//!
//! **An inward arc** is an arc or ellipse arc turning against the loop (reversed sense): an
//! inside corner's fillet. The whole turning of the outline closes: the joint turns plus the
//! arcs' signed sweeps add up to a full turn, `2 pi` (the turning number of a simple closed
//! curve), which is the truth the tests check.
//!
//! **The box** ([`SectionBox`], [`Passage`]): the rectangle of a section extended without end
//! along its normal. A line's passage through it is the interval of the line's parameter inside
//! both slabs, closed form `(side - end) . n / (t . n)` per slab. A slab the line runs exactly
//! along never stops it (the pin treated `|t . n| <= 1e-9` so, and a line outside the slab
//! counted as inside); a line nearly along it just has a very far crossing, which is the
//! geometry.
//!
//! | Rust                        | The pin's (`solidcore-ops` `section_corners`, kernel `query::section_corners`) |
//! |-----------------------------|----------------------------------------------------------------|
//! | [`corners`], [`Corners`]    | `measure_corner_turns`, `CornerTurns`                           |
//! | [`Corners::inward_arcs`]    | `inward_arcs`, `inside_corner_arcs`                             |
//! | [`Corners::is_open`]        | `is_open` (its `INWARD` tolerance becomes the region's zone)    |
//! | [`Corners::sharpest`]       | `sharpest_turn` (an angle, not a length-scaled cross product)   |
//! | [`SectionBox`], [`SectionBox::passage`], [`Passage::exit`] | `exit_through_box`        |
//!
//! Not ported: the winding sum (the region is already counter-clockwise), the record types.

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

/// Why corners were not measured or a box not made: one typed cause.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CornersError {
    /// The outline's segment `segment` is a cubic Bezier: its bend has no one sense, and the
    /// planar Boolean and offset refuse it too. Arcs and ellipse arcs are measured.
    General {
        /// The segment's index in the outer loop.
        segment: usize,
    },
    /// A number of the box or the line is not finite.
    NotFinite,
    /// The direction has no length (below what a direction needs).
    ZeroDirection,
    /// Side `side` (0: `a -> b`, 1: `a -> d`) of the box is no longer than the resolution.
    DegenerateBox {
        /// The side.
        side: usize,
    },
    /// The four corners are not a rectangle: the farthest corner is `deviation` from
    /// `b + d - a`, or the sides are `deviation` from square, more than the resolution.
    NotRectangle {
        /// The deviation (mm).
        deviation: f64,
    },
}

impl CornersError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::General { .. } => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::General { .. } => "general",
            Self::NotFinite => "not_finite",
            Self::ZeroDirection => "zero_direction",
            Self::DegenerateBox { .. } => "degenerate_box",
            Self::NotRectangle { .. } => "not_rectangle",
        }
    }
}

impl core::fmt::Display for CornersError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::General { segment } => {
                write!(
                    f,
                    "outline segment {segment} is a cubic, which has no one bend"
                )
            }
            Self::NotFinite => write!(f, "a number is not finite"),
            Self::ZeroDirection => write!(f, "the direction has no length"),
            Self::DegenerateBox { side } => {
                write!(f, "side {side} of the box is no longer than the resolution")
            }
            Self::NotRectangle { deviation } => {
                write!(f, "the corners are {deviation} from a rectangle")
            }
        }
    }
}

impl core::error::Error for CornersError {}

/// How the outline turns at one joint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Turn {
    /// The index of the segment that leaves the joint (the one before it arrives).
    pub joint: usize,
    /// Where the joint is.
    pub at: Point2,
    /// The signed turn from the arriving tangent to the leaving one (radians, `(-pi, pi]`):
    /// positive convex, negative inside, zero smooth.
    pub angle: f64,
    /// The sideways deviation the turn makes over the shorter adjacent side, `|angle|` times
    /// the shorter chord (mm). The turn is a corner, not a smooth joint, when this exceeds the
    /// resolution's zone.
    pub reach: f64,
    /// A negative turn with `reach` above the zone: an inside corner with no fillet.
    pub inside: bool,
}

/// How a section's outline turns: every joint's [`Turn`], and which segments are inward arcs.
#[derive(Debug, Clone, PartialEq)]
pub struct Corners {
    turns: Vec<Turn>,
    inward: Vec<bool>,
    arc_sweeps: f64,
}

/// Measure how `region`'s outer loop turns at its corners. A joint of a whole circle (its one
/// segment closes on itself) is smooth and has no turn.
///
/// # Errors
///
/// [`CornersError::General`] for a cubic segment.
pub fn corners(region: &Region) -> Result<Corners, CornersError> {
    let segs = region.outer().segments();
    let zone = region.resolution().zone().mm();
    if let Some(i) = segs.iter().position(|s| matches!(s, Segment::Cubic { .. })) {
        return Err(CornersError::General { segment: i });
    }
    let inward = segs
        .iter()
        .map(|s| bend_sense(s) == Some(Sense::Reversed))
        .collect();
    let arc_sweeps = segs.iter().map(sweep).sum();
    let n = segs.len();
    let mut turns = Vec::new();
    if n > 1 {
        for (a, (next, b)) in segs.iter().zip(segs.iter().enumerate().cycle().skip(1)) {
            let (t0, t1) = (a.derivative_at(1.0), b.derivative_at(0.0));
            let angle = fmath::atan2(cross(t0, t1), t0.dot(t1));
            let reach = angle.abs() * chord(a).min(chord(b));
            turns.push(Turn {
                joint: next,
                at: b.start(),
                angle,
                reach,
                inside: angle < 0.0 && reach > zone,
            });
        }
    }
    Ok(Corners {
        turns,
        inward,
        arc_sweeps,
    })
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn chord(s: &Segment) -> f64 {
    s.start().distance(s.end())
}

/// The sense an arc, circle or ellipse arc turns in.
fn bend_sense(s: &Segment) -> Option<Sense> {
    match *s {
        Segment::Arc { sense, .. }
        | Segment::Circle { sense, .. }
        | Segment::Ellipse { sense, .. } => Some(sense),
        _ => None,
    }
}

/// An arc's signed turning (counter-clockwise positive): the tangent's turn along it.
fn sweep(s: &Segment) -> f64 {
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (u, v) = (
                Vec2::new(start.x - centre.x, start.y - centre.y),
                Vec2::new(end.x - centre.x, end.y - centre.y),
            );
            let mut a = fmath::atan2(cross(u, v), u.dot(v));
            match sense {
                Sense::Forward if a < 0.0 => a += core::f64::consts::TAU,
                Sense::Reversed if a > 0.0 => a -= core::f64::consts::TAU,
                _ => {}
            }
            a
        }
        Segment::Circle { sense, .. } => match sense {
            Sense::Forward => core::f64::consts::TAU,
            Sense::Reversed => -core::f64::consts::TAU,
        },
        _ => 0.0,
    }
}

impl Corners {
    /// Every joint's turn, in loop order (none for a lone circle).
    #[must_use]
    pub fn turns(&self) -> &[Turn] {
        &self.turns
    }

    /// For each outline segment, whether it is an inside corner's fillet: an arc turning against
    /// the loop (an angle's or a channel's root). Squaring it would cut into the material.
    #[must_use]
    pub fn inward_arcs(&self) -> &[bool] {
        &self.inward
    }

    /// The joints that are inside corners with no fillet, in loop order.
    pub fn inside_joints(&self) -> impl Iterator<Item = &Turn> {
        self.turns.iter().filter(|t| t.inside)
    }

    /// The turn most against the loop, if any joint turns against it at all (the pin's
    /// `sharpest_turn`, as an angle).
    #[must_use]
    pub fn sharpest(&self) -> Option<&Turn> {
        self.turns
            .iter()
            .filter(|t| t.angle < 0.0)
            .min_by(|a, b| a.angle.total_cmp(&b.angle))
    }

    /// Whether the section is open, like an angle, a channel or a beam: some arc is an inside
    /// fillet or some joint an inside corner. A tube's or a bar's never is.
    #[must_use]
    pub fn is_open(&self) -> bool {
        self.inward.iter().any(|a| *a) || self.turns.iter().any(|t| t.inside)
    }

    /// The outline's whole turning, joint turns plus the arcs' sweeps (radians). A simple
    /// closed counter-clockwise curve turns exactly once, `2 pi`; a straight-sided outline
    /// has no arc sweeps, and an ellipse arc's sweep is not summed (a conic's turning is not
    /// its centre angle), so the identity holds for lines and circular arcs.
    #[must_use]
    pub fn total_turning(&self) -> f64 {
        self.turns.iter().map(|t| t.angle).sum::<f64>() + self.arc_sweeps
    }
}

/// The rectangle round a section, extended without end along its normal: a box with two slabs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SectionBox {
    origin: Point3,
    axes: [UnitVec3; 2],
    length: [f64; 2],
}

/// The part of a line inside a [`SectionBox`]: its parameter (distance, for a unit direction)
/// from `end` runs over `[enter, exit]`. A line along both slabs and inside them is inside
/// everywhere: `-inf` and `inf`. A line that misses the box has `enter > exit`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Passage {
    /// Where the line enters the box (`-inf` when it never does).
    pub enter: f64,
    /// Where the line leaves the box (`inf` when it never does).
    pub exit: f64,
}

impl Passage {
    /// Whether the line is inside the box anywhere (a touch counts).
    #[must_use]
    pub fn hits(&self) -> bool {
        self.enter <= self.exit
    }

    /// How far along the direction from `end` the line leaves the box: `None` when it never
    /// does (along both slabs) or misses the box (the pin's `exit_through_box`, which
    /// answers otherwise: `bug:ray-along-box-never-leaves`).
    #[must_use]
    pub fn exit(&self) -> Option<f64> {
        (self.hits() && self.exit.is_finite()).then_some(self.exit)
    }
}

impl SectionBox {
    /// The box through the rectangle `rect` (corners in order `a, b, c, d`, sides `a -> b` and
    /// `a -> d`) at resolution `res`.
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`], [`CornersError::DegenerateBox`] for a side no longer than the
    /// resolution, [`CornersError::NotRectangle`] when `c` is off `b + d - a` or the sides are
    /// off square by more than the resolution.
    pub fn new(rect: [Point3; 4], res: Resolution) -> Result<Self, CornersError> {
        if !rect.iter().all(|p| p.is_finite()) {
            return Err(CornersError::NotFinite);
        }
        let zone = res.zone().mm();
        let [a, b, c, d] = rect;
        let side = |i: usize, v: Vec3| {
            let len = v.length();
            if !(len > zone) {
                return Err(CornersError::DegenerateBox { side: i });
            }
            let n = v
                .normalized()
                .ok_or(CornersError::DegenerateBox { side: i })?;
            Ok((n, len))
        };
        let ((n0, l0), (n1, l1)) = (side(0, b - a)?, side(1, d - a)?);
        let (axes, length) = ([n0, n1], [l0, l1]);
        // The far corner and the squareness are both lengths: how far `c` is from the
        // parallelogram's, and the second side's component along the first.
        let off = (c - (a + (b - a) + (d - a))).length();
        let skew = (d - a).dot(n0.as_vec()).abs();
        let deviation = off.max(skew);
        if !(deviation <= zone) {
            return Err(CornersError::NotRectangle { deviation });
        }
        Ok(Self {
            origin: a,
            axes,
            length,
        })
    }

    /// The part of the line through `end` along `toward` inside the box.
    ///
    /// # Errors
    ///
    /// [`CornersError::NotFinite`] for a non-finite `end` or `toward`,
    /// [`CornersError::ZeroDirection`] for a `toward` with no length.
    pub fn passage(&self, end: Point3, toward: Vec3) -> Result<Passage, CornersError> {
        if !end.is_finite() || !toward.is_finite() {
            return Err(CornersError::NotFinite);
        }
        let t = toward.normalized().ok_or(CornersError::ZeroDirection)?;
        let from = end - self.origin;
        let mut enter = f64::NEG_INFINITY;
        let mut exit = f64::INFINITY;
        for (n, len) in self.axes.iter().zip(self.length) {
            let s = from.dot(n.as_vec());
            let rate = t.as_vec().dot(n.as_vec());
            if rate == 0.0 {
                if !(0.0..=len).contains(&s) {
                    return Ok(Passage {
                        enter: f64::INFINITY,
                        exit: f64::NEG_INFINITY,
                    });
                }
                continue;
            }
            let (p, q) = ((0.0 - s) / rate, (len - s) / rate);
            enter = enter.max(p.min(q));
            exit = exit.min(p.max(q));
        }
        Ok(Passage { enter, exit })
    }
}
