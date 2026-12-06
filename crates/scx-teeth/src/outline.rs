// Derived from solidcore `solidcore/crates/solidcore/src/teeth/outline.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc line, verbatim): The outline of a
// toothed part: one tooth as a chain of pieces, repeated around the axis.
// Changes: a piece is exact: a `scx_planar::Segment` (the arcs) or one of the tooth's own
// curves (`Flank`, `Fillet`, `HubFlank`) with the side it is on, where the pin held a curve as
// points (`Piece::Curve`) or a fitted spline (`Piece::Spline`); points and NURBS are views
// (TE6), and with them go the chord counts (`arc_steps`, its 64 `ARC_ROUNDS`), the tolerance,
// the point caps and the chord crossing tree (`Ring`, its `0..80` levels). The tooth runs
// between the middles of two neighbouring spaces (of two neighbouring teeth, for a hub), so
// its two ends are mirrors of each other. The rotation from one tooth to the next is the
// exact `2 pi / z`; `turn` rounds it once, from degrees. The join check (`1e-9 (1 + size)`) is
// the proved gap between the true ends of neighbouring pieces, reported rather than held to
// an allowance. `Role`, `points`, `points_of`, `radii` and `space_section` are TE6's.
//! [`Outline`]: one tooth as a chain of exact [`Piece`]s, counter-clockwise about the axis,
//! repeated around it by exact rotation.

use core::f64::consts::PI;

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_nurbs::fit::CurveFn;
use scx_planar::Segment;

use crate::error::{TeethError, TeethRefusal, refused};
use crate::mesh::Shape;
use crate::piece::{Fillet, Flank, HubFlank};

/// Which side of the middle of its tooth (or space) a curve piece is on, and so which way the
/// outline runs it. The curves are given as the upper one (above the x axis); the lower is
/// its mirror in the x axis.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Side {
    /// The mirror of the curve in the x axis, run as its parameter rises.
    Lower,
    /// The curve as it is, run as its parameter falls.
    Upper,
}

/// One piece of an outline, exact. The pieces of a tooth follow each other counter-clockwise
/// about the axis.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Piece {
    /// A line or an arc: a tip, a root, a hub's root round.
    Segment(Segment),
    /// An external tooth's involute flank.
    Flank(Flank, Side),
    /// An external tooth's root fillet.
    Fillet(Fillet, Side),
    /// A hub space's involute flank.
    HubFlank(HubFlank, Side),
}

impl Piece {
    /// Where the outline enters the piece, in `f64` (the curves' points from their own
    /// evaluator, with [`fmath`]).
    #[must_use]
    pub fn start(&self) -> Point2 {
        let [p, _] = self.ends::<f64>();
        Point2::new(p[0], p[1])
    }

    /// Where the outline leaves the piece.
    #[must_use]
    pub fn end(&self) -> Point2 {
        let [_, p] = self.ends::<f64>();
        Point2::new(p[0], p[1])
    }

    /// The start and the end over `T`: over [`Ivl`], enclosures of the true ends of the curve
    /// the piece's doubles define (a segment's ends are its data).
    fn ends<T: Trig>(&self) -> [[T; 2]; 2] {
        match self {
            Self::Segment(s) => {
                let point = |p: Point2| [T::lift(p.x), T::lift(p.y)];
                [point(s.start()), point(s.end())]
            }
            Self::Flank(c, side) => run(c, *side),
            Self::Fillet(c, side) => run(c, *side),
            Self::HubFlank(c, side) => run(c, *side),
        }
    }
}

/// The start and the end of `curve` as the outline runs it on `side`.
fn run<T: Trig>(curve: &impl CurveFn<2>, side: Side) -> [[T; 2]; 2] {
    let d = curve.domain();
    let (lo, hi) = (curve.eval(T::lift(d.min())), curve.eval(T::lift(d.max())));
    match side {
        Side::Lower => [mirror(lo), mirror(hi)],
        Side::Upper => [hi, lo],
    }
}

fn mirror<T: Trig>([x, y]: [T; 2]) -> [T; 2] {
    [x, -y]
}

/// The outline of a toothed part: one tooth of exact pieces, counter-clockwise about the axis
/// at the origin, and the count of teeth. Tooth `k` is the first turned by exactly
/// `2 pi k / z` about the axis, so the outline is invariant under that turn by definition.
///
/// The tooth runs from the middle of one space to the middle of the next (for a hub, from the
/// middle of one of its teeth to the next), between the angles `-pi/z` and `pi/z`; each end is
/// the other's mirror in the x axis, and the last end turned back by `2 pi / z` is the first.
#[derive(Clone, Debug, PartialEq)]
pub struct Outline {
    teeth: u32,
    tooth: Vec<Piece>,
    /// The tooth's pieces as the gap check reads them, one per piece.
    shapes: Vec<Shape>,
    gap: f64,
}

impl Outline {
    /// An outline of `teeth` copies of `tooth`, with the proved gap at its joins.
    ///
    /// # Errors
    /// [`TeethRefusal::Overflow`] where a piece's end or the gap is not finite;
    /// [`TeethError::Segment`] for a segment piece other than a line, an arc or a circle.
    pub(crate) fn new(teeth: u32, tooth: Vec<Piece>) -> Result<Self, TeethError> {
        let gap = widest_gap(teeth, &tooth);
        let finite = tooth
            .iter()
            .all(|p| p.ends::<f64>().as_flattened().iter().all(|v| v.is_finite()));
        if !finite || !gap.is_finite() {
            return Err(refused(TeethRefusal::Overflow));
        }
        let shapes = tooth.iter().map(Shape::of).collect::<Result<_, _>>()?;
        Ok(Self {
            teeth,
            tooth,
            shapes,
            gap,
        })
    }

    /// The tooth's pieces as shapes, in order.
    pub(crate) fn shapes(&self) -> &[Shape] {
        &self.shapes
    }

    /// How many teeth: how many times the tooth repeats around the axis.
    #[must_use]
    pub const fn teeth(&self) -> u32 {
        self.teeth
    }

    /// The pieces of one tooth, counter-clockwise.
    #[must_use]
    pub fn tooth(&self) -> &[Piece] {
        &self.tooth
    }

    /// An upper bound, every rounding counted, of the distance between the true end of each
    /// piece and the true start of the next, the tooth's last end and the next tooth's first
    /// start (turned by exactly `2 pi / z`) among them: the outline is closed to within it.
    #[must_use]
    pub const fn gap(&self) -> f64 {
        self.gap
    }

    /// `(cos, sin)` of the turn from the first tooth to tooth `k`, `2 pi k / z`: from
    /// [`fmath::sincosd`] of `360 j / z` degrees, `j` the least of `k mod z` and `z - k mod z`,
    /// the sine's sign put back after. So the turn depends only on `k mod z`, the turns to
    /// `k` and `z - k` are mirrors bit for bit, and quarter and half turns are exact.
    #[must_use]
    pub fn turn(&self, k: u32) -> [f64; 2] {
        let z = self.teeth;
        let j = k % z;
        let (j, sign) = if 2 * u64::from(j) > u64::from(z) {
            (z - j, -1.0)
        } else {
            (j, 1.0)
        };
        // `360 j` is below `2^41`, exact; one rounding in the quotient.
        let (sin, cos) = fmath::sincosd(360.0 * f64::from(j) / f64::from(z));
        [cos, sign * sin]
    }
}

/// The ends of a tooth's window on the circle of `radius`, at the angles `-pi/z` and `pi/z`
/// (the angle from [`fmath::sincosd`] of `180/z` degrees): mirrors of each other.
pub(crate) fn window(radius: f64, z: f64) -> [Point2; 2] {
    let (sin, cos) = fmath::sincosd(180.0 / z);
    let (x, y) = (radius * cos, radius * sin);
    [Point2::new(x, -y), Point2::new(x, y)]
}

/// The point at `radius` and polar angle `angle`, and its mirror.
pub(crate) fn polar(radius: f64, angle: f64) -> [Point2; 2] {
    let (sin, cos) = fmath::sin_cos(angle);
    let (x, y) = (radius * cos, radius * sin);
    [Point2::new(x, -y), Point2::new(x, y)]
}

/// The arc about `centre` from `start` to `end`, counter-clockwise.
pub(crate) const fn arc(centre: Point2, start: Point2, end: Point2) -> Piece {
    Piece::Segment(Segment::arc(centre, start, end, Sense::Forward))
}

/// `[x, y]` as a point.
pub(crate) const fn point([x, y]: [f64; 2]) -> Point2 {
    Point2::new(x, y)
}

/// The widest of the gaps between neighbouring pieces' true ends ([`Outline::gap`]): each an
/// upper bound of the distance between two enclosures, the next tooth's first start turned by
/// the enclosure of `2 pi / z`.
fn widest_gap(teeth: u32, tooth: &[Piece]) -> f64 {
    let ends: Vec<[[Ivl; 2]; 2]> = tooth.iter().map(Piece::ends::<Ivl>).collect();
    let (Some(first), Some(last)) = (ends.first(), ends.last()) else {
        return 0.0;
    };
    let pitch = Ivl::new(PI, PI.next_up()) * Ivl::from(2.0) / Ivl::from(f64::from(teeth));
    let (sin, cos) = Trig::sin_cos(pitch);
    let [[x, y], _] = *first;
    let next = [x * cos - y * sin, x * sin + y * cos];
    let mut widest = apart(last[1], next);
    for pair in ends.windows(2) {
        if let [a, b] = pair {
            widest = widest.max(apart(a[1], b[0]));
        }
    }
    widest
}

/// An upper bound of the distance between any point of `a` and any of `b`; infinite where
/// either is not finite.
fn apart(a: [Ivl; 2], b: [Ivl; 2]) -> f64 {
    let [dx, dy] = [a[0] - b[0], a[1] - b[1]];
    let d = fmath::hypot(dx.mag(), dy.mag());
    if d.is_nan() {
        f64::INFINITY
    } else {
        d.next_up()
    }
}

/// The outline of the shaft `rack` cuts ([`InvoluteRack::cut`](crate::InvoluteRack::cut),
/// then [`RackCut::outline`](crate::RackCut::outline)), on `budget` until `stop`.
///
/// # Errors
/// As [`InvoluteRack::cut`](crate::InvoluteRack::cut).
pub fn external(
    rack: &crate::InvoluteRack,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Outline, TeethError> {
    rack.cut(budget, stop)?.outline()
}

/// The outline of the (broached) hub that fits the shaft `rack` cuts, as `fit` says
/// ([`hub_for`](crate::hub_for), then [`HubForm::outline`](crate::HubForm::outline)).
///
/// # Errors
/// As [`InvoluteRack::cut`](crate::InvoluteRack::cut), [`hub_for`](crate::hub_for) and
/// [`HubSpaces::form`](crate::HubSpaces::form).
pub fn hub(
    rack: &crate::InvoluteRack,
    fit: &crate::HubFit,
    budget: &mut scx_num::budget::Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Outline, TeethError> {
    let shaft = rack.cut(budget, stop)?;
    crate::hub_for(&shaft, fit)?.form()?.outline()
}

/// The external tooth's pieces: the half root arc from the window's start, the lower fillet
/// and flank, the tip arc, the upper flank and fillet, the half root arc to the window's end.
/// A full round (`root_arcs` false) leaves the root arcs out.
pub(crate) fn external_tooth(
    fillet: Fillet,
    flank: Flank,
    root: f64,
    z: f64,
    root_arcs: bool,
) -> Vec<Piece> {
    let origin = Point2::new(0.0, 0.0);
    let foot = point(fillet.point(fillet.domain().min()));
    let tip = point(flank.point(flank.domain().max()));
    let low = |p: Point2| Point2::new(p.x, -p.y);
    let [from, to] = window(root, z);
    let mut tooth = Vec::with_capacity(7);
    if root_arcs {
        tooth.push(arc(origin, from, low(foot)));
    }
    tooth.extend([
        Piece::Fillet(fillet, Side::Lower),
        Piece::Flank(flank, Side::Lower),
        arc(origin, low(tip), tip),
        Piece::Flank(flank, Side::Upper),
        Piece::Fillet(fillet, Side::Upper),
    ]);
    if root_arcs {
        tooth.push(arc(origin, foot, to));
    }
    tooth
}

/// The hub space's pieces: the half tip arc from the window's start, the lower flank, the
/// lower root round, the root arc, the upper root round, the upper flank, the half tip arc to
/// the window's end. Sharp corners (`rho` 0) leave the rounds out, and rounds (or flanks) that
/// meet in the middle of the space (`centre_angle` 0) the root arc.
pub(crate) struct HubTooth {
    pub(crate) flank: HubFlank,
    pub(crate) minor: f64,
    pub(crate) major: f64,
    pub(crate) rho: f64,
    pub(crate) centre_radius: f64,
    pub(crate) centre_angle: f64,
    pub(crate) z: f64,
}

impl HubTooth {
    pub(crate) fn pieces(&self) -> Vec<Piece> {
        let origin = Point2::new(0.0, 0.0);
        let d = self.flank.domain();
        let inner = point(self.flank.point(d.min()));
        let outer = point(self.flank.point(d.max()));
        let low = |p: Point2| Point2::new(p.x, -p.y);
        let [from, to] = window(self.minor, self.z);
        let mut tooth = Vec::with_capacity(7);
        tooth.push(arc(origin, from, low(inner)));
        tooth.push(Piece::HubFlank(self.flank, Side::Lower));
        // The root arc runs between the rounds' points on the root circle, on the radius
        // through each round's centre; with sharp corners, between the flanks' own ends.
        if self.rho > 0.0 {
            let [c_low, c_high] = polar(self.centre_radius, self.centre_angle);
            let [m_low, m_high] = polar(self.major, self.centre_angle);
            tooth.push(arc(c_low, low(outer), m_low));
            if self.centre_angle > 0.0 {
                tooth.push(arc(origin, m_low, m_high));
            }
            tooth.push(arc(c_high, m_high, outer));
        } else if self.centre_angle > 0.0 {
            tooth.push(arc(origin, low(outer), outer));
        }
        tooth.push(Piece::HubFlank(self.flank, Side::Upper));
        tooth.push(arc(origin, inner, to));
        tooth
    }
}
