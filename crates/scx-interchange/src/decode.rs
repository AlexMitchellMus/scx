// Written for solidcorex. Apache-2.0.
//! Geometry decoded from an interchange file's numbers (the pin's
//! `faceted_exchange::decode_geometry`): sample curves in their own plane, lay out section
//! outlines, and carry them through rigid, scaled and reflected coordinate systems. Inputs are
//! coordinates in millimetres and angles in radians, not file entities. No recursion; a
//! circular sweep samples at most one revolution.
//!
//! Deviations, where the pin falls back to a default that hides a bad input:
//! - a given direction with no length, or a reference along its axis, is refused
//!   ([`DecodeRefusal`]) where the pin swaps in a coordinate axis; an omitted one still takes
//!   the interchange default (global Z, then X);
//! - a circle or arc in fewer than three sides, or at a non-finite angle, is refused where the
//!   pin returns no points; a map's zero axis is refused where the pin keeps it unscaled;
//! - a map that shears a sweep is refused by name; a sweep with no direction is refused where
//!   the pin divides by `1e-12`;
//! - three points make a polyline only when [`circumcentre_2d`] finds them collinear exactly,
//!   where the pin cuts at a cross product of `1e-12` (a very flat arc stays an arc);
//! - a half space keeps its inward normal unit (the pin keeps the file's length, which skews
//!   the test for a plane square to a prism).

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};

use scx_algo::geom::polygon::polygon_area;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::{ArcPoint2, ArcRefusal, circumcentre_2d};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

use crate::error::DecodeRefusal;
use crate::geometry::Placement;

/// One profile or face boundary, without its closing vertex repeated.
pub type Ring = Vec<[f64; 2]>;

/// Images of the three coordinate axes and of the origin under an affine map.
pub type AxisMap = ([Vec3; 3], Point3);

/// Largest triangle set considered for recognition as a single planar-ended prism.
pub const MAX_PRISM_FACES: usize = 4096;

/// The counterclockwise heading (radians) from global X.
#[must_use]
pub fn heading([x, y]: [f64; 2]) -> f64 {
    fmath::atan2(y, x)
}

fn unit(v: Vec3, minimum: f64) -> Option<Vec3> {
    let length = v.length();
    (length.is_finite() && length > minimum).then(|| v / length)
}

/// The unit `normal`, or global Z when the file omits it.
fn axis_or_z(normal: Option<Vec3>, minimum: f64) -> Result<Vec3, DecodeRefusal> {
    normal.map_or(Ok(Vec3::Z), |v| {
        unit(v, minimum).ok_or(DecodeRefusal::NoDirection)
    })
}

/// A unit first axis square to the unit `z`: `reference` projected into its plane, or global X
/// (then Y) when the file omits it.
fn perpendicular(z: Vec3, reference: Option<Vec3>, minimum: f64) -> Result<Vec3, DecodeRefusal> {
    let square = |v: Vec3| unit(v.project_to_plane(z), minimum);
    match reference {
        Some(reference) => square(reference).ok_or_else(|| {
            if unit(reference, minimum).is_some() {
                DecodeRefusal::ReferenceAlongAxis
            } else {
                DecodeRefusal::NoDirection
            }
        }),
        None => square(Vec3::X)
            .or_else(|| square(Vec3::Y))
            .ok_or(DecodeRefusal::NoDirection),
    }
}

/// A right-handed placement with Z along `normal` and X along the projection of `reference`;
/// an omitted direction takes the interchange default (Z, then X or Y).
///
/// # Errors
///
/// [`DecodeRefusal::NoDirection`] for a given direction no longer than `1e-9`;
/// [`DecodeRefusal::ReferenceAlongAxis`] for a reference that fixes no first axis.
pub fn rigid_placement(
    origin: Point3,
    normal: Option<Vec3>,
    reference: Option<Vec3>,
) -> Result<Placement, DecodeRefusal> {
    let z = axis_or_z(normal, 1e-9)?;
    let x = perpendicular(z, reference, 1e-9)?;
    Ok(Placement {
        origin,
        x_axis: x,
        z_axis: z,
    })
}

/// A circular curve's plane, oriented by its zero-angle direction.
#[derive(Clone, Copy, Debug)]
pub struct CurvePlane<const N: usize> {
    origin: [f64; N],
    x: [f64; N],
    y: [f64; N],
}

impl CurvePlane<2> {
    /// The plane about `origin` whose first axis follows `reference`.
    ///
    /// # Errors
    ///
    /// [`DecodeRefusal::NoDirection`] for a reference no longer than `1e-12`.
    pub fn planar(origin: [f64; 2], reference: [f64; 2]) -> Result<Self, DecodeRefusal> {
        let [rx, ry] = reference;
        let length = fmath::hypot(rx, ry);
        if !(length.is_finite() && length > 1e-12) {
            return Err(DecodeRefusal::NoDirection);
        }
        let [x, y] = reference.map(|c| c / length);
        Ok(Self {
            origin,
            x: [x, y],
            y: [-y, x],
        })
    }
}

impl CurvePlane<3> {
    /// Plane of a spatial curve: normal `normal` (global Z when omitted), first axis the
    /// projected reference direction (global X, then Y, when omitted).
    ///
    /// # Errors
    ///
    /// [`DecodeRefusal::NoDirection`] for a given direction no longer than `1e-12`;
    /// [`DecodeRefusal::ReferenceAlongAxis`] for a reference along the normal.
    pub fn spatial(
        origin: Point3,
        normal: Option<Vec3>,
        reference: Option<Vec3>,
    ) -> Result<Self, DecodeRefusal> {
        let z = axis_or_z(normal, 1e-12)?;
        let reference = reference
            .map(|v| unit(v, 1e-12).ok_or(DecodeRefusal::NoDirection))
            .transpose()?;
        let x = perpendicular(z, reference, 1e-12)?;
        Ok(Self {
            origin: origin.to_array(),
            x: x.to_array(),
            y: z.cross(x).to_array(),
        })
    }
}

impl<const N: usize> CurvePlane<N> {
    /// Map a point in the plane into the enclosing coordinate system.
    #[must_use]
    pub fn point(&self, [u, v]: [f64; 2]) -> [f64; N] {
        let mut p = self.origin;
        for ((p, x), y) in p.iter_mut().zip(self.x).zip(self.y) {
            *p = *p + u * x + v * y;
        }
        p
    }

    fn coordinates(&self, point: [f64; N]) -> [f64; 2] {
        let (mut u, mut v) = (0.0, 0.0);
        for (((p, origin), x), y) in point.into_iter().zip(self.origin).zip(self.x).zip(self.y) {
            u += (p - origin) * x;
            v += (p - origin) * y;
        }
        [u, v]
    }

    /// Angle of a point about the origin, measured from the first axis.
    #[must_use]
    pub fn angle(&self, point: [f64; N]) -> f64 {
        heading(self.coordinates(point))
    }

    /// Where a trim lands on a circle of this plane: its parameter (an angle in radians) when
    /// it gives one, else the angle of its point.
    #[must_use]
    pub fn trim_angle(&self, parameter: Option<f64>, point: Option<[f64; N]>) -> Option<f64> {
        parameter.or_else(|| point.map(|p| self.angle(p)))
    }

    /// Sample a circular arc, including its ends, turning about the plane's normal
    /// ([`Sense::Forward`]) or against it. Equal angles describe a full turn. Huge trim
    /// parameters cannot request more than one revolution of chords.
    ///
    /// # Errors
    ///
    /// [`DecodeRefusal::TooFewSides`] for fewer than three sides to a circle;
    /// [`DecodeRefusal::NotFinite`] for a radius or span that is not finite.
    pub fn arc(
        &self,
        radius: f64,
        from: f64,
        to: f64,
        sense: Sense,
        circle_sides: u16,
    ) -> Result<Vec<[f64; N]>, DecodeRefusal> {
        if circle_sides < 3 {
            return Err(DecodeRefusal::TooFewSides);
        }
        let to = match sense {
            Sense::Forward if to <= from => to + TAU,
            Sense::Reversed if to >= from => to - TAU,
            _ => to,
        };
        let span = to - from;
        if !from.is_finite() || !span.is_finite() || !radius.is_finite() {
            return Err(DecodeRefusal::NotFinite);
        }
        let to = from + span.abs().min(TAU).copysign(span);
        let step = TAU / f64::from(circle_sides);
        let steps = (((to - from).abs() / step - 1e-9).ceil() as u16)
            .min(circle_sides)
            .max(2);
        Ok(even_turns(from, to - from, steps, true)
            .map(|(sin, cos)| self.point([radius * cos, radius * sin]))
            .collect())
    }

    /// Sample a closed circle, including the repeated endpoint.
    ///
    /// # Errors
    ///
    /// As [`Self::arc`].
    pub fn circle(&self, radius: f64, sides: u16) -> Result<Vec<[f64; N]>, DecodeRefusal> {
        self.arc(radius, 0.0, TAU, Sense::Forward, sides)
    }
}

/// Samples between exact reseeds of [`even_turns`].
const RESEED: u16 = 16;

/// `(sin, cos)` at `from + span k / steps` for `k` in `0..steps` (and `steps` itself when
/// `closed`). One [`fmath::sin_cos`] gives the step's turn; each later sample is the one
/// before turned through it, in one fixed order of operations, and every [`RESEED`]th sample
/// is reseeded from [`fmath::sin_cos`] of its offset turning the start's, so
/// the rounding stays within a few ulps of the exact angle's. Deterministic, at about one
/// exact evaluation per sixteen samples.
pub(crate) fn even_turns(
    from: f64,
    span: f64,
    steps: u16,
    closed: bool,
) -> impl Iterator<Item = (f64, f64)> {
    // The start, turned by the exact offset `span k / steps`: no rounding of a large `from`
    // plus a small offset into one angle.
    let (sin_f, cos_f) = fmath::sin_cos(from);
    let exact = move |k: u16| {
        let (s, c) = fmath::sin_cos(span * f64::from(k) / f64::from(steps));
        (sin_f * c + cos_f * s, cos_f * c - sin_f * s)
    };
    let (sin_d, cos_d) = fmath::sin_cos(span / f64::from(steps));
    let end = if closed {
        steps
    } else {
        steps.saturating_sub(1)
    };
    let mut last = (0.0, 0.0);
    (0..=end).map(move |k| {
        last = if k == 0 {
            (sin_f, cos_f)
        } else if k % RESEED == 0 {
            exact(k)
        } else {
            let (s, c) = last;
            (s * cos_d + c * sin_d, c * cos_d - s * sin_d)
        };
        last
    })
}

/// Polyline through three points on a circular arc; three points exactly on a line (or two
/// the same) stay a polyline.
///
/// # Errors
///
/// [`DecodeRefusal::NotFinite`] for a point that is not finite;
/// [`DecodeRefusal::TooFewSides`] as [`CurvePlane::arc`].
pub fn arc_through(
    a: [f64; 2],
    b: [f64; 2],
    c: [f64; 2],
    sides: u16,
) -> Result<Ring, DecodeRefusal> {
    let centre = match circumcentre_2d(a, b, c) {
        Ok(ArcPoint2 { point, .. }) => point,
        Err(ArcRefusal::NotFinite) => return Err(DecodeRefusal::NotFinite),
        Err(_) => return Ok(vec![a, b, c]),
    };
    let (ab, bc) = ([b[0] - a[0], b[1] - a[1]], [c[0] - b[0], c[1] - b[1]]);
    let sense = if ab[0] * bc[1] - ab[1] * bc[0] > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let plane = CurvePlane {
        origin: centre,
        x: [1.0, 0.0],
        y: [0.0, 1.0],
    };
    let radius = fmath::hypot(a[0] - centre[0], a[1] - centre[1]);
    let mut points = plane.arc(radius, plane.angle(a), plane.angle(c), sense, sides)?;
    if let Some(first) = points.first_mut() {
        *first = a;
    }
    if let Some(last) = points.last_mut() {
        *last = c;
    }
    Ok(points)
}

/// Three-point arc sampled in its own plane in space; a degenerate triple stays as given.
///
/// # Errors
///
/// As [`arc_through`].
pub fn spatial_arc_through(
    a: Point3,
    b: Point3,
    c: Point3,
    sides: u16,
) -> Result<Vec<Point3>, DecodeRefusal> {
    let (ab, ac) = (b - a, c - a);
    let (Some(x), Some(z)) = (unit(ab, 1e-12), unit(ab.cross(ac), 1e-12)) else {
        return Ok(vec![a, b, c]);
    };
    let plane = CurvePlane {
        origin: a.to_array(),
        x: x.to_array(),
        y: z.cross(x).to_array(),
    };
    let (b2, c2) = (
        plane.coordinates(b.to_array()),
        plane.coordinates(c.to_array()),
    );
    let mut arc: Vec<Point3> = arc_through([0.0; 2], b2, c2, sides)?
        .into_iter()
        .map(|p| Point3::from(plane.point(p)))
        .collect();
    if let Some(last) = arc.last_mut() {
        *last = c;
    }
    Ok(arc)
}

/// A line with a signed distance per unit of parameter.
#[derive(Clone, Copy, Debug)]
pub struct ParametricLine<const N: usize> {
    origin: [f64; N],
    direction: [f64; N],
    magnitude: f64,
}

impl ParametricLine<2> {
    /// A planar line.
    ///
    /// # Errors
    ///
    /// [`DecodeRefusal::NoDirection`] for a direction no longer than `1e-12`.
    pub fn planar(
        origin: [f64; 2],
        [dx, dy]: [f64; 2],
        magnitude: f64,
    ) -> Result<Self, DecodeRefusal> {
        let len = fmath::hypot(dx, dy);
        (len.is_finite() && len > 1e-12)
            .then(|| Self {
                origin,
                direction: [dx / len, dy / len],
                magnitude,
            })
            .ok_or(DecodeRefusal::NoDirection)
    }
}

impl ParametricLine<3> {
    /// A spatial line.
    ///
    /// # Errors
    ///
    /// [`DecodeRefusal::NoDirection`] for a direction no longer than `1e-12`.
    pub fn spatial(origin: Point3, direction: Vec3, magnitude: f64) -> Result<Self, DecodeRefusal> {
        Ok(Self {
            origin: origin.to_array(),
            direction: unit(direction, 1e-12)
                .ok_or(DecodeRefusal::NoDirection)?
                .to_array(),
            magnitude,
        })
    }
}

impl<const N: usize> ParametricLine<N> {
    /// Evaluate the line at its parameter.
    #[must_use]
    pub fn at(&self, parameter: f64) -> [f64; N] {
        let mut point = self.origin;
        for (c, d) in point.iter_mut().zip(self.direction) {
            *c += parameter * self.magnitude * d;
        }
        point
    }
}

fn close<const N: usize>(a: &[f64; N], b: &[f64; N]) -> bool {
    a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-6)
}

/// Join sampled pieces without repeating a shared endpoint (within a micrometre per axis).
pub fn append_piece<const N: usize>(chain: &mut Vec<[f64; N]>, piece: Vec<[f64; N]>) {
    let skip = usize::from(
        chain
            .last()
            .zip(piece.first())
            .is_some_and(|(a, b)| close(a, b)),
    );
    chain.extend(piece.into_iter().skip(skip));
}

/// Remove a closing point repeated within a micrometre; `None` for fewer than three points
/// left, which make no ring.
#[must_use]
pub fn open_ring(mut points: Ring) -> Option<Ring> {
    if points.len() > 1
        && points
            .first()
            .zip(points.last())
            .is_some_and(|(a, b)| close(a, b))
    {
        points.pop();
    }
    (points.len() >= 3).then_some(points)
}

fn rectangle(x0: f64, y0: f64, x1: f64, y1: f64) -> Ring {
    vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
}

/// Centred rectangular outline inset by `wall` on each side (zero for the outer outline).
#[must_use]
pub fn rectangle_ring(width: f64, height: f64, wall: f64) -> Ring {
    let (x, y) = (width / 2.0, height / 2.0);
    rectangle(-x + wall, -y + wall, x - wall, y - wall)
}

/// Centred circular outline, without a repeated endpoint.
///
/// # Errors
///
/// [`DecodeRefusal::TooFewSides`] for fewer than three sides.
pub fn circle_ring(radius: f64, sides: u16) -> Result<Ring, DecodeRefusal> {
    if sides < 3 {
        return Err(DecodeRefusal::TooFewSides);
    }
    Ok(even_turns(0.0, TAU, sides, false)
        .map(|(sin, cos)| [radius * cos, radius * sin])
        .collect())
}

/// Concentric inner ring sharing the outer ring's sample positions.
#[must_use]
pub fn inner_circle_ring(outer: &[[f64; 2]], radius: f64, wall: f64) -> Ring {
    outer
        .iter()
        .map(|p| p.map(|x| x * (radius - wall) / radius))
        .collect()
}

/// Centred I section with square fillets.
#[must_use]
pub fn i_profile(width: f64, depth: f64, web: f64, flange: f64) -> Ring {
    let (w, d, tw) = (width / 2.0, depth / 2.0, web / 2.0);
    vec![
        [-w, -d],
        [w, -d],
        [w, -d + flange],
        [tw, -d + flange],
        [tw, d - flange],
        [w, d - flange],
        [w, d],
        [-w, d],
        [-w, d - flange],
        [-tw, d - flange],
        [-tw, -d + flange],
        [-w, -d + flange],
    ]
}

/// Centred lipped channel, web on the left and opening toward +X.
#[must_use]
pub fn c_profile(depth: f64, width: f64, t: f64, girth: f64) -> Ring {
    let (hd, hw, g) = (depth / 2.0, width / 2.0, girth.max(t));
    vec![
        [-hw, -hd],
        [hw, -hd],
        [hw, -hd + g],
        [hw - t, -hd + g],
        [hw - t, -hd + t],
        [-hw + t, -hd + t],
        [-hw + t, hd - t],
        [hw - t, hd - t],
        [hw - t, hd - g],
        [hw, hd - g],
        [hw, hd],
        [-hw, hd],
    ]
}

/// Centred plain channel opening toward +X.
#[must_use]
pub fn u_profile(depth: f64, width: f64, web: f64, flange: f64) -> Ring {
    let (hd, hw) = (depth / 2.0, width / 2.0);
    vec![
        [-hw, -hd],
        [hw, -hd],
        [hw, -hd + flange],
        [-hw + web, -hd + flange],
        [-hw + web, hd - flange],
        [hw, hd - flange],
        [hw, hd],
        [-hw, hd],
    ]
}

/// A map's images of the coordinate axes, scaled. An omitted axis takes the interchange
/// default (X, Z), and an omitted Y completes a right-handed frame.
///
/// # Errors
///
/// [`DecodeRefusal::NoDirection`] for a given axis no longer than `1e-12`.
pub fn mapped_axes(
    x: Option<Vec3>,
    y: Option<Vec3>,
    z: Option<Vec3>,
    scales: [f64; 3],
) -> Result<[Vec3; 3], DecodeRefusal> {
    let normalized = |v: Vec3| unit(v, 1e-12).ok_or(DecodeRefusal::NoDirection);
    let x = x.map_or(Ok(Vec3::X), normalized)?;
    let z = z.map_or(Ok(Vec3::Z), normalized)?;
    let y = y.map_or_else(|| Ok(z.cross(x)), normalized)?;
    let [sx, sy, sz] = scales;
    Ok([x * sx, y * sy, z * sz])
}

/// A rigid placement inside a (possibly scaled or reflected) map, inside a rigid placement.
#[derive(Clone, Debug)]
pub struct Frame {
    outer: Placement,
    axes: [Vec3; 3],
    translation: Vec3,
    inner: Placement,
}

/// The placement, profile scales and depth of an orthogonally mapped linear sweep.
#[derive(Clone, Debug)]
pub struct SweepImage {
    /// Right-handed placement; a reflection is accounted for by the profile scales.
    pub placement: Placement,
    /// Mapped direction expressed in that placement.
    pub direction: Vec3,
    /// Length along the mapped direction.
    pub depth: f64,
    scales: [f64; 2],
}

impl SweepImage {
    /// Map an outer or inner ring of the sweep into the right-handed section frame.
    #[must_use]
    pub fn ring(&self, ring: Ring) -> Ring {
        let [sx, sy] = self.scales;
        ring.into_iter().map(|[x, y]| [x * sx, y * sy]).collect()
    }
}

impl Frame {
    /// Rigid frame without an affine map.
    #[must_use]
    pub fn rigid(outer: Placement) -> Self {
        Self::mapped(outer, None, Placement::default())
    }

    /// Affine map (images of X, Y, Z and origin) between two rigid placements.
    #[must_use]
    pub fn mapped(outer: Placement, map: Option<AxisMap>, inner: Placement) -> Self {
        let (axes, origin) = map.unwrap_or(([Vec3::X, Vec3::Y, Vec3::Z], Point3::ORIGIN));
        Self {
            outer,
            axes,
            translation: origin.to_vec(),
            inner,
        }
    }

    fn turn(&self, Vec3 { x: u, y: v, z: w }: Vec3) -> Vec3 {
        let [x, y, z] = self.axes;
        x * u + y * v + z * w
    }

    fn shift(&self, point: Point3) -> Point3 {
        (self.turn(point.to_vec()) + self.translation).to_point()
    }

    /// Carry a point through the whole frame.
    #[must_use]
    pub fn point(&self, point: Point3) -> Point3 {
        self.outer
            .transform_point(self.shift(self.inner.transform_point(point)))
    }

    /// Fold the frame into one placement if it neither scales, shears nor reflects.
    #[must_use]
    pub fn as_placement(&self) -> Option<Placement> {
        let [x, y, z] = self.axes;
        let unit = |v: Vec3| (v.length_squared() - 1.0).abs() < 1e-9;
        let square = x.dot(y).abs() < 1e-9 && y.dot(z).abs() < 1e-9 && z.dot(x).abs() < 1e-9;
        let middle = Placement {
            origin: self.translation.to_point(),
            x_axis: x,
            z_axis: z,
        };
        (unit(x) && unit(y) && unit(z) && square && z.cross(x).dot(y) > 0.0)
            .then(|| Placement::compose(&self.outer, &Placement::compose(&middle, &self.inner)))
    }

    /// Map a sweep, keeping axial scales and reflections.
    ///
    /// # Errors
    ///
    /// [`DecodeRefusal::NoDirection`] for an axis the map collapses (shorter than `1e-12`) or a
    /// direction no longer than `1e-12`; [`DecodeRefusal::Sheared`] for axes the map leaves
    /// out of square by more than `1e-6`.
    pub fn sweep(
        &self,
        position: &Placement,
        direction: Vec3,
        depth: f64,
    ) -> Result<SweepImage, DecodeRefusal> {
        let local = Placement::compose(&self.inner, position);
        let [x, y, z] = [local.x_axis, local.y_axis(), local.z_axis].map(|v| self.turn(v));
        let [sx, sy, sz] = [x, y, z].map(Vec3::length);
        if [sx, sy, sz].iter().any(|s| !s.is_finite() || *s < 1e-12) {
            return Err(DecodeRefusal::NoDirection);
        }
        let (x, y, z) = (x / sx, y / sy, z / sz);
        if x.dot(y).abs() > 1e-6 || y.dot(z).abs() > 1e-6 || z.dot(x).abs() > 1e-6 {
            return Err(DecodeRefusal::Sheared);
        }
        let length = direction.length();
        if !(length.is_finite() && length > 1e-12) {
            return Err(DecodeRefusal::NoDirection);
        }
        let sy = if z.cross(x).dot(y) < 0.0 { -sy } else { sy };
        let local = Placement {
            origin: self.shift(local.origin),
            x_axis: x,
            z_axis: z,
        };
        let stretched = Vec3::new(direction.x * sx, direction.y * sy, direction.z * sz);
        Ok(SweepImage {
            placement: Placement::compose(&self.outer, &local),
            direction: stretched,
            depth: depth * (stretched.length() / length),
            scales: [sx, sy],
        })
    }
}

/// A section extruded along its own frame's Z direction.
#[derive(Clone, Debug, PartialEq)]
pub struct RightPrism {
    /// Section coordinates in the placement's XY plane.
    pub section: Ring,
    /// Distance from base to top.
    pub depth: f64,
    /// Location and orientation of the base.
    pub placement: Placement,
}

/// Recover a rectangular prism from eight distinct corners and three perpendicular edges.
/// Coordinates within a micrometre on every axis describe the same corner.
#[must_use]
pub fn box_from_corners(positions: &[Point3]) -> Option<RightPrism> {
    let near = |a: Point3, b: Point3| (a - b).to_array().iter().all(|d| d.abs() < 1e-3);
    let mut corners: Vec<Point3> = Vec::new();
    for &p in positions {
        if !corners.iter().any(|&corner| near(p, corner)) {
            corners.push(p);
            if corners.len() > 8 {
                return None;
            }
        }
    }
    if corners.len() != 8 {
        return None;
    }
    let (&origin, others) = corners.split_first()?;
    let square = |a: Vec3, b: Vec3| a.dot(b).abs() < 1e-6 * a.length() * b.length();
    for (i, &p) in others.iter().enumerate() {
        let a = p - origin;
        for (j, &q) in others.iter().enumerate().skip(i + 1) {
            let b = q - origin;
            for &r in others.iter().skip(j + 1) {
                let c = r - origin;
                if !(square(a, b) && square(b, c) && square(a, c)) {
                    continue;
                }
                let spanned = (0..8u32).all(|mask| {
                    let p = origin
                        + a * f64::from(mask & 1)
                        + b * f64::from(mask >> 1 & 1)
                        + c * f64::from(mask >> 2 & 1);
                    corners.iter().any(|&corner| near(corner, p))
                });
                if spanned {
                    let (a, b) = if a.cross(b).dot(c) > 0.0 {
                        (a, b)
                    } else {
                        (b, a)
                    };
                    return Some(RightPrism {
                        section: rectangle(0.0, 0.0, a.length(), b.length()),
                        depth: c.length(),
                        placement: Placement {
                            origin,
                            x_axis: a / a.length(),
                            z_axis: c / c.length(),
                        },
                    });
                }
            }
        }
    }
    None
}

/// The one boundary loop of a set of triangles, in their turn; `None` unless the unmatched
/// edges close one simple loop.
fn end_boundary(triangles: &[[u32; 3]]) -> Option<Vec<u32>> {
    let mut edges = BTreeSet::new();
    for &[a, b, c] in triangles {
        for (a, b) in [(a, b), (b, c), (c, a)] {
            if !edges.remove(&(b, a)) {
                edges.insert((a, b));
            }
        }
    }
    let start = edges.first()?.0;
    let n = edges.len();
    let onward: BTreeMap<_, _> = edges.into_iter().collect();
    if n < 3 || onward.len() != n {
        return None;
    }
    let mut ring = vec![start];
    let mut at = *onward.get(&start)?;
    while at != start && ring.len() < n {
        ring.push(at);
        at = *onward.get(&at)?;
    }
    (at == start && ring.len() == n).then_some(ring)
}

/// Recover a straight single-outline prism from a closed, welded, outward-oriented mesh.
/// Its cap vertices must share a plane, its side normals must be square to the axis, and
/// its reconstructed volume must agree with the volume enclosed by the triangles. At most
/// 32 axes are tried, in the triangles' order.
#[must_use]
pub fn prism_from_faces(
    positions: &[Point3],
    triangles: &[[u32; 3]],
    volume: f64,
) -> Option<RightPrism> {
    if triangles.is_empty()
        || triangles.len() > MAX_PRISM_FACES
        || !volume.is_finite()
        || volume < 1e-6
    {
        return None;
    }
    let point = |index: u32| positions.get(index as usize).copied();
    let mut normals = Vec::with_capacity(triangles.len());
    for &[a, b, c] in triangles {
        let (a, b, c) = (point(a)?, point(b)?, point(c)?);
        let n = (b - a).cross(c - a);
        let length = n.length();
        if length < 1e-9 || !length.is_finite() {
            return None;
        }
        normals.push(n / length);
    }
    let mut tried: Vec<Vec3> = Vec::new();
    'axis: for &way in &normals {
        if tried.iter().any(|known| known.dot(way).abs() > 1.0 - 1e-9) {
            continue;
        }
        if tried.len() >= 32 {
            break;
        }
        tried.push(way);
        let (mut near, mut far) = (Vec::new(), Vec::new());
        for (&t, n) in triangles.iter().zip(&normals) {
            match n.dot(way) {
                along if along > 1.0 - 1e-6 => far.push(t),
                along if along < -1.0 + 1e-6 => near.push(t),
                along if along.abs() > 1e-6 => continue 'axis,
                _ => {}
            }
        }
        let (Some(&[first_near, ..]), Some(&[first_far, ..])) = (near.first(), far.first()) else {
            continue;
        };
        let level = |index| point(index).map(|p| way.dot(p.to_vec()));
        let (low, high) = (level(first_near)?, level(first_far)?);
        let flat = |end: &[[u32; 3]], at: f64| {
            end.iter()
                .flatten()
                .all(|&c| level(c).is_some_and(|l| (l - at).abs() < 1e-3))
        };
        let depth = high - low;
        if depth < 1e-6 || !flat(&near, low) || !flat(&far, high) {
            continue;
        }
        let Some(ring) = end_boundary(&near) else {
            continue;
        };
        let origin = point(*ring.first()?)?;
        let seed = [Vec3::X, Vec3::Y, Vec3::Z]
            .into_iter()
            .min_by(|a, b| a.dot(way).abs().total_cmp(&b.dot(way).abs()))?;
        let x = unit(seed.project_to_plane(way), 1e-12)?;
        let y = way.cross(x);
        let projected: Vec<Point3> = ring
            .iter()
            .map(|&c| {
                let relative = point(c)? - origin;
                Some(Point3::new(relative.dot(x), relative.dot(y), 0.))
            })
            .collect::<Option<_>>()?;
        let area = polygon_area(&projected, UnitVec3::Z).abs();
        if (area * depth - volume).abs() <= 1e-6 * volume + 1e-3 {
            return Some(RightPrism {
                section: projected.iter().map(|p| [p.x, p.y]).collect(),
                depth,
                placement: Placement {
                    origin,
                    x_axis: x,
                    z_axis: way,
                },
            });
        }
    }
    None
}

/// An oriented half space with a unit inward normal.
#[derive(Clone, Copy, Debug)]
pub struct HalfSpacePlane {
    origin: Point3,
    inward: Vec3,
}

/// What a bounded half space still needs after [`HalfSpacePlane::bounded_prism`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PrismEnd {
    /// The plane is square to the prism, which ends on it.
    Trimmed,
    /// The plane slants across the prism: the opposite slab must still be subtracted.
    NeedsClip,
}

impl HalfSpacePlane {
    /// Half space whose inward normal follows the plane's local Z ([`Sense::Forward`]) or
    /// opposes it.
    ///
    /// # Errors
    ///
    /// [`DecodeRefusal::NoDirection`] for a plane normal no longer than `1e-12`.
    pub fn from_plane(plane: &Placement, side: Sense) -> Result<Self, DecodeRefusal> {
        let normal = unit(plane.z_axis, 1e-12).ok_or(DecodeRefusal::NoDirection)?;
        Ok(Self {
            origin: plane.origin,
            inward: match side {
                Sense::Forward => normal,
                Sense::Reversed => -normal,
            },
        })
    }

    /// A finite slab covering the part of `bounds` inside the half space ([`Sense::Forward`])
    /// or outside it, or `None` when the box lies wholly on the other side. Padding keeps
    /// coincident side faces out of subsequent boolean operations.
    #[must_use]
    pub fn slab(&self, bounds: &Extent3d, side: Sense, padding: f64) -> Option<RightPrism> {
        let z = match side {
            Sense::Forward => self.inward,
            Sense::Reversed => -self.inward,
        };
        let seed = if z.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
        let x = unit(seed.project_to_plane(z), 1e-12)?;
        let span = |axis| {
            let [lo, hi] = bounds.span_along(self.origin, axis);
            (lo - padding, hi + padding)
        };
        let ((x0, x1), (y0, y1), (_, depth)) = (span(x), span(z.cross(x)), span(z));
        (depth > padding + 1e-6).then(|| RightPrism {
            section: rectangle(x0, y0, x1, y1),
            depth,
            placement: Placement {
                origin: self.origin,
                x_axis: x,
                z_axis: z,
            },
        })
    }

    /// Extrude a polygonal boundary over the extent of `bounds`. A plane square to its ends
    /// trims the extrusion directly; a slant still needs the opposite slab subtracted. `None`
    /// when less than a nanometre of it is left.
    #[must_use]
    pub fn bounded_prism(
        &self,
        place: &Placement,
        ring: &[[f64; 2]],
        bounds: &Extent3d,
        padding: f64,
    ) -> Option<(RightPrism, PrismEnd)> {
        let axis = place.z_axis;
        let [lo, hi] = bounds.span_along(place.origin, axis);
        let (mut from, mut to) = (lo - padding, hi + padding);
        let lean = self.inward.dot(axis);
        let square = lean.abs() > 1.0 - 1e-9;
        if square {
            let level = self.origin.distance_along(place.origin, axis);
            if lean > 0.0 {
                from = from.max(level);
            } else {
                to = to.min(level);
            }
        }
        (to - from >= 1e-6).then(|| {
            (
                RightPrism {
                    section: ring.to_vec(),
                    depth: to - from,
                    placement: Placement {
                        origin: place.transform_point(Point3::new(0.0, 0.0, from)),
                        ..place.clone()
                    },
                },
                if square {
                    PrismEnd::Trimmed
                } else {
                    PrismEnd::NeedsClip
                },
            )
        })
    }
}

#[cfg(test)]
#[path = "decode_tests.rs"]
mod tests;
