// Written for solidcorex. Apache-2.0.
// After solidcore's `cad-geom` `plane_geom.rs` (#33859).
//! A folded sheet's panels and bends cut by a plane: what of a flat panel keeps its full
//! thickness on each side ([`panel_cut`]), and where the plane crosses a line of the flat
//! square ([`square_cut`]), so that each side is a sheet with its own flat again.
//!
//! | the pin's `cad_geom::plane_geom` | here |
//! |---|---|
//! | `slab_clip_masks(frame, depth, plane, extent) -> ([Region2; 2], f64)` | [`panel_cut`]: a [`PanelCut`], the extents read off the [`Outline`] |
//! | `transverse_cut`, `TransverseCut` | [`square_cut`], [`SquareCut`] |

use scx_num::expansion::Expansion;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::cross::extent_along;
use crate::outline::Outline;
use crate::rigid::Rigid3;

/// How closely (mm) a free curve's reach is measured; lines and arcs are closed forms.
const REACH: f64 = 1e-9;

/// The largest sine of the angle between a line and a plane's normal in a square cut (the pin's
/// own number).
const SQUARE: f64 = 1e-12;

/// How far (mm) a mask stands past the outline it is met with on its other three sides (the
/// pin's own number).
const PAST: f64 = 1.0;

/// A flat panel cut by a plane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PanelCut {
    /// The corners, counter-clockwise, of a rectangle of the panel's plane that holds what of
    /// the outline is on one side of the plane through the whole thickness: the side the
    /// plane's normal points to, then the other.
    pub keep: [[Point2; 4]; 2],
    /// The width (mm) of the strip between them, which the plane crosses inside the sheet: 0
    /// where the plane is square to it.
    pub lost: f64,
}

/// The cut of a panel by the plane through `at` with the normal `normal`: the panel is
/// `outline` in the plane of `frame`, `thickness` thick along the frame's z axis.
///
/// The plane's height over the panel is linear, so where it meets the two skins bounds the
/// strip where neither side has the whole thickness. `None` where the plane is parallel to the
/// panel, leaves one side no full thickness inside the outline's reach, or a curve's reach is
/// not measured.
#[must_use]
pub fn panel_cut(
    frame: &Rigid3,
    outline: &Outline,
    thickness: f64,
    (at, normal): (Point3, UnitVec3),
) -> Option<PanelCut> {
    let level = Vec2::new(normal.dot(frame.x()), normal.dot(frame.y()));
    let u = level.normalized()?;
    let (left, right) = extent_along(outline.outer(), *u, REACH)?;
    let (bottom, top) = extent_along(outline.outer(), *u.perp(), REACH)?;
    let way = frame.vector(Vec3::new(u.x, u.y, 0.0));
    let on_skin = |z: f64| station(frame, Point3::new(0.0, 0.0, z), way, at, normal);
    let (a, b) = (on_skin(0.0), on_skin(thickness));
    let (first, last) = (a.min(b), a.max(b));
    if !(left < first && last < right) {
        return None;
    }
    let point = |x: f64, y: f64| (*u * x + *u.perp() * y).to_point();
    let strip = |lo: f64, hi: f64| {
        let (low, high) = (bottom - PAST, top + PAST);
        [
            point(lo, low),
            point(hi, low),
            point(hi, high),
            point(lo, high),
        ]
    };
    Some(PanelCut {
        keep: [strip(last, right + PAST), strip(left - PAST, first)],
        lost: (thickness * (frame.z().dot(*normal) / way.dot(*normal))).abs(),
    })
}

/// How far along `way` from the point `from` of `frame` the plane through `at` lies, read as one
/// quotient of exact values, so that a plane given by a far point of it is not moved; not finite
/// where `way` runs along the plane.
fn station(frame: &Rigid3, from: Point3, way: Vec3, at: Point3, normal: UnitVec3) -> f64 {
    let dot = |v: [Expansion; 3]| {
        let parts = v.iter().zip(normal.to_array());
        parts.fold(Expansion::default(), |sum, (x, n)| {
            sum.add(&x.mul(&Expansion::of(n)))
        })
    };
    let axis = |v: Vec3| dot(v.to_array().map(Expansion::of));
    let o = frame.origin();
    let origin = [(at.x, o.x), (at.y, o.y), (at.z, o.z)];
    let steps = [
        (frame.x(), from.x),
        (frame.y(), from.y),
        (frame.z(), from.z),
    ];
    let ahead = steps.iter().fold(
        dot(origin.map(|(p, q)| Expansion::difference(p, q))),
        |sum, &(a, k)| sum.sub(&axis(a).mul(&Expansion::of(k))),
    );
    let rate = axis(way);
    if rate.sign() == 0 {
        return f64::NAN;
    }
    ahead.quotient(&rate)
}

/// A straight segment of the flat cut square by a plane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SquareCut {
    /// How far (mm) from the segment's start the plane crosses it.
    pub before: f64,
    /// How far from there to its end.
    pub after: f64,
    /// Whether the plane's normal points to the start's side.
    pub starts_ahead: bool,
}

impl SquareCut {
    /// The stretch `span` of the segment in its two parts, the second measured from the cut.
    /// `None` where the cut is not inside it.
    #[must_use]
    pub fn parted(&self, [from, to]: [f64; 2]) -> Option<[[f64; 2]; 2]> {
        (from < self.before && self.before < to)
            .then_some([[from, self.before], [0.0, to - self.before]])
    }

    /// The cut's point on the segment as another flat has it, from `start` along `way`.
    #[must_use]
    pub fn point_on(&self, start: Point2, way: UnitVec2) -> Point2 {
        start + *way * self.before
    }
}

/// The cut of the segment from `start`, `length` along `way` in the plane of `frame`, by the
/// plane through `at` with the normal `normal`. Every line beside the segment and parallel to it
/// is cut at the same distance. `None` unless the plane is square to the segment and crosses it
/// between its ends.
#[must_use]
pub fn square_cut(
    frame: &Rigid3,
    (start, way): (Point2, UnitVec2),
    length: f64,
    (at, normal): (Point3, UnitVec3),
) -> Option<SquareCut> {
    let axis = frame.vector(Vec3::new(way.x, way.y, 0.0));
    if axis.cross(*normal).length() > SQUARE {
        return None;
    }
    let from = Point3::new(start.x, start.y, 0.0);
    let before = station(frame, from, axis, at, normal);
    (0.0 < before && before < length).then(|| SquareCut {
        before,
        after: length - before,
        starts_ahead: axis.dot(*normal) < 0.0,
    })
}
