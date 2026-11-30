// Written for solidcorex. Apache-2.0.
//! Round-tube copes (research 86 §4, task FR3): a tube's straight end cut to fit the outside
//! cylinders of mating tubes, the cut in closed form, and the cut unwrapped onto the tube as an
//! exact 1:1 template.
//!
//! **The cut.** A tube of outside radius `r` ends at a point `O` with unit direction `a` into
//! the stock and section axes `x`, `y` (`y = a × x`, the frame of a [`Terminal`]). A mate is a
//! cylinder of radius `R ≥ r` whose axis `m` passes through `O`. A section point `p` (square to
//! `a`, `|p| = ρ`) moved `s` into the stock is at distance `R` from the mate's axis where
//! `|p + s a|² - ((p + s a)·m)² = R²`. With `c = a·m`, `w = p·m` and `σ = |a × m|` (the joint's
//! sine) this is `σ² s² - 2 c w s + ρ² - w² - R² = 0`, whose larger root
//!
//! ```text
//! s(p) = (c w + sqrt(w² + σ² (R² - ρ²))) / σ²
//! ```
//!
//! is where the stock leaves the mate. At `s = 0` the point is inside the mate (`ρ ≤ r ≤ R`), so
//! everything between the end and `s(p)` is inside it: the stock that survives is `s > max s(p)`
//! over the mates. On the outside (`ρ = r`, `p = r (x cos θ + y sin θ)`) this is the template's
//! station at angle `θ` ([`Cope::station`]). The pin's formula (`K/query/tube_cope.rs`) is the
//! same; here `σ` is taken from the cross product, not `sqrt(1 - c²)`, which loses digits as the
//! joint closes.
//!
//! **Bounds.** Over the section the cut reaches at most `(R + |c| r) / σ` into the tube
//! ([`Cope::depth`]), and along the mate it spans `along + min(0, c d) - r σ ..
//! along + max(0, c d) + r σ`, `along` being the end's station on the mate's axis and `d` the
//! depth. `ds/dθ = (c w' + w w' / sqrt(D)) / σ²` with `|w'| ≤ r σ` and `sqrt(D) ≥ |w|`, so the
//! station is Lipschitz with `L = r (1 + |c|) / σ` in `θ`, through cusps and where one mate takes
//! over from another ([`Cope::slope`]).
//!
//! **The template** ([`Template`]) is the cut unwrapped from a seam: `u = r (θ - seam)` against
//! the station, both mm. It is exact ([`Template::station`] evaluates the closed form at any `u`);
//! [`Template::polyline`] draws it for printing with a stated bound: with angular step `h` the
//! interpolation is within `L h / 2` of the station. A segment of the unwrapped polyline wraps to
//! a helical arc that lies on the tube, so nothing radial is lost; the pin's extra sag term
//! (`r h² / 8`, for a chord in space) does not apply to a paper template.
//!
//! **Refusals** are typed causes naming what failed ([`CopeError`]). The pin's `AXIS_SNAP`
//! (1e-7) and its `CLEAR` (1e-5) are the tube's resolution zone here: a mate axis within the
//! zone of the end passes through it (the cut is computed for the axis moved onto the end), and
//! the cut keeps a zone from the mate's ends and the tube's next piece. The pin's `MIN_SINE`
//! (1e-3) is gone: a nearly parallel mate is refused by what it does, a depth past
//! [`MAX_REACH`] ([`CopeError::Parallel`], naming the sine) or past the straight
//! ([`CopeError::PastTerminal`]).

use core::f64::consts::TAU;

use scx_make::Piece;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

use crate::cut::MAX_REACH;
use crate::error::Which;
use crate::member::{Ends, Member};

/// The fewest segments a template's polyline has, however loose the tolerance (the pin's).
pub const MIN_SEGMENTS: usize = 16;

/// A quantity a cope was given out of range.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Quantity {
    /// The tube's outside radius.
    TubeRadius,
    /// The tube's straight length from its end.
    Straight,
    /// A mate's outside radius.
    MateRadius,
    /// A mate's length.
    MateLength,
    /// How far a mate's own cope reaches in from one of its ends.
    MateCoped,
    /// A mate's start (a coordinate not finite).
    MateOrigin,
    /// A template's seam angle.
    Seam,
    /// A template's tolerance.
    Tolerance,
}

impl Quantity {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::TubeRadius => "tube_radius",
            Self::Straight => "straight",
            Self::MateRadius => "mate_radius",
            Self::MateLength => "mate_length",
            Self::MateCoped => "mate_coped",
            Self::MateOrigin => "mate_origin",
            Self::Seam => "seam",
            Self::Tolerance => "tolerance",
        }
    }
}

/// Why a tube's end cannot be coped, or a cope not drawn.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum CopeError {
    /// A quantity out of range: not finite, not above zero, or past [`MAX_REACH`] (a mate's
    /// cope past its own length).
    Range {
        /// Which.
        what: Quantity,
        /// The value given.
        value: f64,
    },
    /// The member's section is not one circle about its path (a hole inside it is allowed).
    NotRound,
    /// The piece at the coped end is not a straight line.
    NotStraight,
    /// No mates.
    NoMates,
    /// Mate `mate`'s axis passes `distance` (mm) from the end, more than the resolution.
    OffAxis {
        /// The mate, by place.
        mate: usize,
        /// The distance from the end to its axis (mm).
        distance: f64,
    },
    /// Mate `mate` is smaller than the tube: its cylinder does not cover the end.
    Smaller {
        /// The mate, by place.
        mate: usize,
        /// The mate's outside radius (mm).
        mate_radius: f64,
        /// The tube's outside radius (mm).
        tube_radius: f64,
    },
    /// Mate `mate` runs so nearly along the tube (`sine` of the joint) that the cut reaches
    /// past [`MAX_REACH`], or runs along it.
    Parallel {
        /// The mate, by place.
        mate: usize,
        /// The joint's sine.
        sine: f64,
    },
    /// Mate `mate`'s cut reaches `depth` into the tube, not short of its straight `length` by
    /// the resolution: it would meet the tube's other end or its next piece.
    PastTerminal {
        /// The mate, by place.
        mate: usize,
        /// How far the cut reaches (mm).
        depth: f64,
        /// The straight length from the end (mm).
        length: f64,
    },
    /// The joint reaches within the resolution of one of mate `mate`'s ends.
    MateEnd {
        /// The mate, by place.
        mate: usize,
    },
    /// The joint reaches into one of mate `mate`'s own copes.
    MateCope {
        /// The mate, by place.
        mate: usize,
    },
    /// Mate `mate`'s cylinder may also meet another piece of the tube.
    MeetsOther {
        /// The mate, by place.
        mate: usize,
    },
    /// A template's polyline needs more work than the budget has.
    Exhausted(Exhausted),
    /// The caller stopped the call.
    Stopped(Stopped),
}

impl CopeError {
    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Range { .. } => "range",
            Self::NotRound => "not_round",
            Self::NotStraight => "not_straight",
            Self::NoMates => "no_mates",
            Self::OffAxis { .. } => "off_axis",
            Self::Smaller { .. } => "smaller",
            Self::Parallel { .. } => "parallel",
            Self::PastTerminal { .. } => "past_terminal",
            Self::MateEnd { .. } => "mate_end",
            Self::MateCope { .. } => "mate_cope",
            Self::MeetsOther { .. } => "meets_other",
            Self::Exhausted(_) => "exhausted",
            Self::Stopped(_) => "stopped",
        }
    }
}

impl core::fmt::Display for CopeError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Range { what, value } => write!(f, "{} {value} is out of range", what.name()),
            Self::NotRound => write!(f, "the section is not one circle about the path"),
            Self::NotStraight => write!(f, "the coped end's piece is not straight"),
            Self::NoMates => write!(f, "no mates"),
            Self::OffAxis { mate, distance } => {
                write!(f, "mate {mate}'s axis passes {distance} mm from the end")
            }
            Self::Smaller {
                mate,
                mate_radius,
                tube_radius,
            } => write!(
                f,
                "mate {mate} (radius {mate_radius}) is smaller than the tube (radius {tube_radius})"
            ),
            Self::Parallel { mate, sine } => {
                write!(f, "mate {mate} runs along the tube (sine {sine})")
            }
            Self::PastTerminal {
                mate,
                depth,
                length,
            } => write!(
                f,
                "mate {mate}'s cut reaches {depth} mm into a straight of {length} mm"
            ),
            Self::MateEnd { mate } => write!(f, "the joint reaches mate {mate}'s end"),
            Self::MateCope { mate } => write!(f, "the joint reaches mate {mate}'s own cope"),
            Self::MeetsOther { mate } => {
                write!(f, "mate {mate} may meet another piece of the tube")
            }
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped(e) => write!(f, "{e}"),
        }
    }
}

impl core::error::Error for CopeError {}

fn positive(what: Quantity, value: f64) -> Result<f64, CopeError> {
    if value.is_finite() && value > 0.0 && value <= MAX_REACH {
        Ok(value)
    } else {
        Err(CopeError::Range { what, value })
    }
}

/// A tube's straight end: its frame (origin the path's end point, `z` into the stock, `x` and
/// `y = z × x` the section's axes) and the straight length from it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Terminal {
    frame: Frame,
    length: f64,
}

impl Terminal {
    /// The end with `frame` (`z` into the stock) and `length` (mm) of straight from it.
    ///
    /// # Errors
    ///
    /// [`CopeError::Range`] for a length not finite, not above zero or past [`MAX_REACH`].
    pub fn new(frame: Frame, length: f64) -> Result<Self, CopeError> {
        Ok(Self {
            frame,
            length: positive(Quantity::Straight, length)?,
        })
    }

    /// The end `which` of `m` (the pin's `terminal_at`): the section's frame there turned to
    /// face into the stock (at the path's end `z` and `y` turn over, `x` stays), and the length
    /// of the straight piece it ends.
    ///
    /// # Errors
    ///
    /// [`CopeError::NotStraight`] when that piece is an arc or a helix.
    pub fn of(m: &Member, which: Which) -> Result<Self, CopeError> {
        let pieces: Vec<&Piece> = m.path().joints().map(|(p, _, _)| p).collect();
        let piece = match which {
            Which::Start => pieces.first(),
            Which::End => pieces.last(),
        };
        let Some(Piece::Line { from, to }) = piece else {
            return Err(CopeError::NotStraight);
        };
        // `end_frames` cannot fail for a member `Member::new` made; a frame that could not be
        // laid would leave no straight end to cope.
        let frames = m.end_frames().map_err(|_| CopeError::NotStraight)?;
        let f = frames.get(which);
        let frame = match which {
            Which::Start => *f,
            Which::End => Frame::new(f.origin(), -f.z().as_vec(), f.x().as_vec())
                .ok_or(CopeError::NotStraight)?,
        };
        Self::new(frame, from.distance(*to))
    }

    /// The frame: origin the end, `z` into the stock.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// The straight length from the end (mm).
    #[must_use]
    pub const fn length(&self) -> f64 {
        self.length
    }
}

/// The outside radius of a round section: one circle about the origin, or `None`.
#[must_use]
pub fn round(section: &Region) -> Option<f64> {
    let zone = section.resolution().zone().mm();
    match section.outer().segments() {
        [Segment::Circle { centre, radius, .. }] if fmath::hypot(centre.x, centre.y) <= zone => {
            Some(*radius)
        }
        _ => None,
    }
}

/// The tube a cope cuts: its end, outside radius, the boxes of its other pieces (which no mate
/// may meet) and its resolution.
#[derive(Debug, Clone, PartialEq)]
pub struct Tube {
    end: Terminal,
    radius: f64,
    others: Vec<Extent3d>,
    res: Resolution,
}

impl Tube {
    /// The tube ending at `end`, of outside `radius` (mm), whose other pieces lie in `others`,
    /// at resolution `res`.
    ///
    /// # Errors
    ///
    /// [`CopeError::Range`] for a radius not finite, not above the resolution or past
    /// [`MAX_REACH`].
    pub fn new(
        end: Terminal,
        radius: f64,
        others: Vec<Extent3d>,
        res: Resolution,
    ) -> Result<Self, CopeError> {
        let radius = positive(Quantity::TubeRadius, radius)?;
        if !(radius > res.zone().mm()) {
            return Err(CopeError::Range {
                what: Quantity::TubeRadius,
                value: radius,
            });
        }
        Ok(Self {
            end,
            radius,
            others,
            res,
        })
    }

    /// End `which` of member `m`: its [`Terminal`], its section's outside radius, and the boxes
    /// of every piece of its path but the coped one, each padded by the radius (an arc's or a
    /// helix's as the ball about its centre through its farthest point, the pin's `arc_box`).
    ///
    /// # Errors
    ///
    /// [`CopeError::NotRound`] for a section that is not one circle about the path;
    /// [`CopeError::NotStraight`] for an end piece that is not a line.
    pub fn of(m: &Member, which: Which) -> Result<Self, CopeError> {
        let radius = round(m.section()).ok_or(CopeError::NotRound)?;
        let end = Terminal::of(m, which)?;
        let pieces: Vec<&Piece> = m.path().joints().map(|(p, _, _)| p).collect();
        let skip = match which {
            Which::Start => 0,
            Which::End => pieces.len().saturating_sub(1),
        };
        let others = pieces
            .iter()
            .enumerate()
            .filter(|(k, _)| *k != skip)
            .filter_map(|(_, p)| piece_box(p, radius))
            .collect();
        Self::new(end, radius, others, m.section().resolution())
    }

    /// The end.
    #[must_use]
    pub const fn end(&self) -> &Terminal {
        &self.end
    }

    /// The outside radius (mm).
    #[must_use]
    pub const fn radius(&self) -> f64 {
        self.radius
    }
}

/// A box holding a swept piece whose section reaches `pad` from its centreline.
fn piece_box(p: &Piece, pad: f64) -> Option<Extent3d> {
    match *p {
        Piece::Line { from, to } => Extent3d::spanning(from, to)?.expanded(pad),
        Piece::Arc { centre, start, .. } => {
            Extent3d::from_point(centre)?.expanded(start.distance(centre) + pad)
        }
        Piece::Helix {
            centre,
            start,
            angle,
            rise,
            ..
        } => Extent3d::from_point(centre)?
            .expanded(start.distance(centre) + (rise * angle).abs() + pad),
    }
}

/// A mating tube's outside cylinder: its start on its axis, the axis, its outside radius and
/// length, and how far its own copes reach in from its start and its end (0 for an end not
/// coped).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mate {
    origin: Point3,
    axis: UnitVec3,
    radius: f64,
    length: f64,
    coped: Ends<f64>,
}

impl Mate {
    /// The mate from `origin` along `axis`, of outside `radius` and `length` (mm), its own copes
    /// reaching `coped` in from its two ends.
    ///
    /// # Errors
    ///
    /// [`CopeError::Range`] for a radius or length not finite, not above zero or past
    /// [`MAX_REACH`], or a cope below zero or past the length.
    pub fn new(
        origin: Point3,
        axis: UnitVec3,
        radius: f64,
        length: f64,
        coped: Ends<f64>,
    ) -> Result<Self, CopeError> {
        let radius = positive(Quantity::MateRadius, radius)?;
        let length = positive(Quantity::MateLength, length)?;
        for value in [coped.start, coped.end] {
            if !(value >= 0.0 && value <= length) {
                return Err(CopeError::Range {
                    what: Quantity::MateCoped,
                    value,
                });
            }
        }
        if !(origin.x.is_finite() && origin.y.is_finite() && origin.z.is_finite()) {
            return Err(CopeError::Range {
                what: Quantity::MateOrigin,
                value: f64::NAN,
            });
        }
        Ok(Self {
            origin,
            axis,
            radius,
            length,
            coped,
        })
    }

    /// The straight round member `m` as a mate, its copes reaching `coped` in.
    ///
    /// # Errors
    ///
    /// [`CopeError::NotRound`]; [`CopeError::NotStraight`] for a path that is not one line;
    /// [`CopeError::Range`] as [`Mate::new`].
    pub fn of(m: &Member, coped: Ends<f64>) -> Result<Self, CopeError> {
        let radius = round(m.section()).ok_or(CopeError::NotRound)?;
        let pieces: Vec<&Piece> = m.path().joints().map(|(p, _, _)| p).collect();
        let [Piece::Line { from, to }] = pieces.as_slice() else {
            return Err(CopeError::NotStraight);
        };
        let axis = (*to - *from).normalized().ok_or(CopeError::NotStraight)?;
        Self::new(*from, axis, radius, from.distance(*to), coped)
    }

    /// The cylinder's start, on its axis.
    #[must_use]
    pub const fn origin(&self) -> Point3 {
        self.origin
    }

    /// The axis.
    #[must_use]
    pub const fn axis(&self) -> UnitVec3 {
        self.axis
    }

    /// The outside radius (mm).
    #[must_use]
    pub const fn radius(&self) -> f64 {
        self.radius
    }

    /// The length (mm).
    #[must_use]
    pub const fn length(&self) -> f64 {
        self.length
    }

    /// How far its own copes reach in from its ends (mm).
    #[must_use]
    pub const fn coped(&self) -> Ends<f64> {
        self.coped
    }
}

/// A mate fitted to a tube's end: its start moved along the line square to its axis so the
/// axis passes through the end (removing no more than the resolution), and its cut.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fit {
    /// The cylinder's start, its axis through the end.
    pub origin: Point3,
    /// The axis.
    pub axis: UnitVec3,
    /// The outside radius (mm).
    pub radius: f64,
    /// The length (mm).
    pub length: f64,
    /// `a·m`, the cosine of the joint.
    pub cosine: f64,
    /// `|a × m|`, the sine of the joint.
    pub sine: f64,
    /// How far the cut can reach into the tube, over its whole section (mm).
    pub depth: f64,
}

impl Fit {
    /// The station into the stock where section point `p` (square to the tube's axis, `rho`
    /// from it, `w = p·m`) leaves the mate.
    fn station(&self, w: f64, rho: f64) -> f64 {
        let s2 = self.sine * self.sine;
        let d = w * w + s2 * (self.radius - rho) * (self.radius + rho);
        (self.cosine * w + d.max(0.0).sqrt()) / s2
    }
}

/// Fit `mate` (by place `index`, for the refusal) to `tube`'s end (the pin's `fit`).
///
/// # Errors
///
/// In this order: [`CopeError::OffAxis`], [`CopeError::Smaller`], [`CopeError::Parallel`],
/// [`CopeError::PastTerminal`], [`CopeError::MateEnd`], [`CopeError::MateCope`],
/// [`CopeError::MeetsOther`].
pub fn fit(tube: &Tube, mate: &Mate, index: usize) -> Result<Fit, CopeError> {
    let zone = tube.res.zone().mm();
    let (f, r) = (&tube.end.frame, tube.radius);
    let a = f.z().as_vec();
    let m = mate.axis.as_vec();
    let q = f.origin() - mate.origin;
    let along = q.dot(m);
    let distance = (q - m * along).length();
    if !(distance <= zone) {
        return Err(CopeError::OffAxis {
            mate: index,
            distance,
        });
    }
    if mate.radius < r {
        return Err(CopeError::Smaller {
            mate: index,
            mate_radius: mate.radius,
            tube_radius: r,
        });
    }
    let cosine = a.dot(m);
    let sine = a.cross(m).length();
    let depth = (cosine.abs() * r + mate.radius) / sine;
    if !(depth <= MAX_REACH) {
        return Err(CopeError::Parallel { mate: index, sine });
    }
    if !(depth < tube.end.length - zone) {
        return Err(CopeError::PastTerminal {
            mate: index,
            depth,
            length: tube.end.length,
        });
    }
    let lo = along + (cosine * depth).min(0.0) - r * sine;
    let hi = along + (cosine * depth).max(0.0) + r * sine;
    if !(lo > zone && hi < mate.length - zone) {
        return Err(CopeError::MateEnd { mate: index });
    }
    if !(lo > mate.coped.start + zone && hi < mate.length - mate.coped.end - zone) {
        return Err(CopeError::MateCope { mate: index });
    }
    let origin = f.origin() - m * along;
    let tool =
        Extent3d::spanning(origin, origin + m * mate.length).and_then(|b| b.expanded(mate.radius));
    if tool.is_some_and(|t| tube.others.iter().any(|o| o.intersect(t).is_some())) {
        return Err(CopeError::MeetsOther { mate: index });
    }
    Ok(Fit {
        origin,
        axis: mate.axis,
        radius: mate.radius,
        length: mate.length,
        cosine,
        sine,
        depth,
    })
}

/// A tube's end coped to its mates: the tube and each mate's [`Fit`].
#[derive(Debug, Clone, PartialEq)]
pub struct Cope {
    tube: Tube,
    fits: Vec<Fit>,
}

/// Cope `tube`'s end to `mates`: each fitted ([`fit`]), the first refusal returned.
///
/// # Errors
///
/// [`CopeError::NoMates`]; a mate's refusal from [`fit`].
pub fn cope(tube: &Tube, mates: &[Mate]) -> Result<Cope, CopeError> {
    if mates.is_empty() {
        return Err(CopeError::NoMates);
    }
    let fits = mates
        .iter()
        .enumerate()
        .map(|(k, m)| fit(tube, m, k))
        .collect::<Result<_, _>>()?;
    Ok(Cope {
        tube: tube.clone(),
        fits,
    })
}

impl Cope {
    /// The tube.
    #[must_use]
    pub const fn tube(&self) -> &Tube {
        &self.tube
    }

    /// Each mate's fit, in the order given.
    #[must_use]
    pub fn fits(&self) -> &[Fit] {
        &self.fits
    }

    /// How far the cut can reach into the tube: the deepest mate's [`Fit::depth`] (mm).
    #[must_use]
    pub fn depth(&self) -> f64 {
        self.fits.iter().map(|f| f.depth).fold(0.0, f64::max)
    }

    /// The bound `L` on `|d station / d θ|` (mm per radian): `r (1 + |c|) / σ`, the largest over
    /// the mates (module docs).
    #[must_use]
    pub fn slope(&self) -> f64 {
        let r = self.tube.radius;
        self.fits
            .iter()
            .map(|f| r * (1.0 + f.cosine.abs()) / f.sine)
            .fold(0.0, f64::max)
    }

    /// The radial direction of the tube's outside at angle `theta` (radians from the end's `x`,
    /// right-handed about its axis).
    #[must_use]
    pub fn radial(&self, theta: f64) -> Vec3 {
        let f = &self.tube.end.frame;
        let (s, c) = (fmath::sin(theta), fmath::cos(theta));
        f.x().as_vec() * c + f.y().as_vec() * s
    }

    /// Where the cut leaves section point `rho` from the axis at angle `theta`: its station
    /// into the stock (mm), the largest over the mates of the closed-form root (module docs).
    #[must_use]
    pub fn station_at(&self, theta: f64, rho: f64) -> f64 {
        let p = self.radial(theta) * rho;
        self.fits
            .iter()
            .map(|f| f.station(p.dot(f.axis.as_vec()), rho))
            .fold(f64::NEG_INFINITY, f64::max)
    }

    /// The cut's station on the tube's outside at angle `theta` (mm into the stock).
    #[must_use]
    pub fn station(&self, theta: f64) -> f64 {
        self.station_at(theta, self.tube.radius)
    }

    /// The cut's point on the tube's outside at angle `theta`.
    #[must_use]
    pub fn point(&self, theta: f64) -> Point3 {
        let f = &self.tube.end.frame;
        f.origin() + self.radial(theta) * self.tube.radius + f.z().as_vec() * self.station(theta)
    }

    /// The cut unwrapped from `seam` (radians from the end's `x`).
    ///
    /// # Errors
    ///
    /// [`CopeError::Range`] for a seam that is not finite.
    pub fn template(&self, seam: f64) -> Result<Template, CopeError> {
        if !seam.is_finite() {
            return Err(CopeError::Range {
                what: Quantity::Seam,
                value: seam,
            });
        }
        Ok(Template {
            cope: self.clone(),
            seam: seam.rem_euclid(TAU),
        })
    }
}

/// A cope unwrapped onto the tube's outside: arc length `u` from the seam (mm, `0 ..
/// circumference`) against the cut's station into the stock (mm). Exact: it is the closed form
/// evaluated at `θ = seam + u / r`.
#[derive(Debug, Clone, PartialEq)]
pub struct Template {
    cope: Cope,
    seam: f64,
}

impl Template {
    /// The seam (radians from the end's `x`, in `[0, 2π)`).
    #[must_use]
    pub const fn seam(&self) -> f64 {
        self.seam
    }

    /// The seam's radial direction.
    #[must_use]
    pub fn seam_direction(&self) -> Vec3 {
        self.cope.radial(self.seam)
    }

    /// The tube's outside circumference (mm): the template's width.
    #[must_use]
    pub fn circumference(&self) -> f64 {
        TAU * self.cope.tube.radius
    }

    /// The tube's outside diameter (mm).
    #[must_use]
    pub fn diameter(&self) -> f64 {
        2.0 * self.cope.tube.radius
    }

    /// The station (mm into the stock) at arc length `u` (mm) from the seam.
    #[must_use]
    pub fn station(&self, u: f64) -> f64 {
        self.cope.station(self.seam + u / self.cope.tube.radius)
    }

    /// The bound on `|d station / d u|`: [`Cope::slope`] over the radius, `(1 + |c|) / σ`.
    #[must_use]
    pub fn slope(&self) -> f64 {
        self.cope.slope() / self.cope.tube.radius
    }

    /// How many segments [`Template::polyline`] draws for `tolerance`: the angular step `h`
    /// keeps `L h / 2 ≤ tolerance` (`L` = [`Cope::slope`]), and at least [`MIN_SEGMENTS`].
    ///
    /// # Errors
    ///
    /// [`CopeError::Range`] for a tolerance not finite or not above zero.
    pub fn segments(&self, tolerance: f64) -> Result<u64, CopeError> {
        if !(tolerance.is_finite() && tolerance > 0.0) {
            return Err(CopeError::Range {
                what: Quantity::Tolerance,
                value: tolerance,
            });
        }
        let step = 2.0 * tolerance / self.cope.slope();
        let n = (TAU / step).ceil();
        // Past u64 the budget refuses it in any case.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let n = if n.is_finite() && n < 1e18 {
            n as u64
        } else {
            u64::MAX
        };
        Ok(n.max(MIN_SEGMENTS as u64))
    }

    /// The template drawn for printing: `[u, station]` pairs (mm) from the seam once round to
    /// the seam again (both seam copies), every point on the cut and every segment within
    /// `tolerance` (mm) of it along the tube ([`Template::segments`]). One unit of `budget` per
    /// segment, charged before drawing; `stop` is asked every 1024 points.
    ///
    /// # Errors
    ///
    /// [`CopeError::Range`] for the tolerance; [`CopeError::Exhausted`] when the segments are
    /// past the budget; [`CopeError::Stopped`].
    pub fn polyline(
        &self,
        tolerance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<[f64; 2]>, CopeError> {
        let n = self.segments(tolerance)?;
        budget.charge(n).map_err(CopeError::Exhausted)?;
        stop.check().map_err(CopeError::Stopped)?;
        let width = self.circumference();
        #[allow(clippy::cast_possible_truncation)] // charged: within any budget a Vec can hold
        let count = n as usize;
        let mut out = Vec::with_capacity(count + 1);
        for i in 0..=count {
            if i % 1024 == 1023 {
                stop.check().map_err(CopeError::Stopped)?;
            }
            // The last point is the seam again, evaluated at the seam itself.
            let k = if i == count { 0 } else { i };
            #[allow(clippy::cast_precision_loss)]
            let frac = k as f64 / count as f64;
            let theta = self.seam + TAU * frac;
            #[allow(clippy::cast_precision_loss)]
            let u = width * (i as f64 / count as f64);
            out.push([u, self.cope.station(theta)]);
        }
        Ok(out)
    }
}

/// Whether the cuts at a straight tube's two ends, reaching `depths` in from them, may cross
/// within its straight `length` (mm): they must stay `clear` (mm) apart (the pin's
/// `ends_cross`, its `CLEAR` the caller's resolution). Anything not finite counts as crossing.
#[must_use]
pub fn ends_cross(depths: Ends<f64>, length: f64, clear: f64) -> bool {
    let finite = [depths.start, depths.end, length, clear]
        .iter()
        .all(|v| v.is_finite());
    !(finite && depths.start + depths.end < length - clear)
}
