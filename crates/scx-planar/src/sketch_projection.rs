// Written for solidcorex. Apache-2.0.
//! The plane-to-plane core of projecting a sketch's geometry onto another sketch plane
//! (research 86 IN3; the pin's `curve::conic_projection`, which moved there from the
//! application's document layer and is not upstream).
//!
//! | scx                       | pin                                     |
//! |---------------------------|-----------------------------------------|
//! | [`PlaneRelation`], [`plane_relation`] | `PlaneRelation`, `plane_relation` |
//! | [`project_points`]        | `project_points`                        |
//! | [`projection_scale`]      | `projection_scale`                      |
//! | [`project_ellipse`]       | `project_ellipse`                       |
//! | [`line_or_point`]         | `line_or_point`                         |
//! | [`coalesce_linear`]       | `coalesce_linear`                       |
//! | [`circle_plane`]          | `circle_plane`                          |
//! | [`SketchImage`]           | `Projection` (its point, line and ellipse arms) |
//!
//! The rest of the pin's module (the control-spline classifier `classify_control`,
//! `classify_control_at_plane`, `project_control_between`, `classify_pieces`,
//! `one_arc_chain`, `project_arcs`) and its helpers in `fit_projection` and
//! `spline_projection` are not yet ported (research 86 IN3, Open).
//!
//! **Tolerances.** Unlike the rest of this crate these are the pin's fixed sketch
//! tolerances, kept as the pin's, each named: [`PARALLEL`] (`|a x b|` of the unit
//! normals), [`MIN_LENGTH`] (a line shorter than this is its point; an ellipse whose minor
//! radius is not above it is not an ellipse), [`COLLAPSE`] (a linear image with no
//! length), and the relative roundoff budgets `64 eps` and `128 eps`. They are the
//! application's sketch rules, not a modelling tolerance of the kernel.
//!
//! Differences from the pin, in scx idiom: frames are [`Frame`] (right-handed, so its `z`
//! is the pin's `x x y`; a pin frame that is not right-handed has no [`Frame`]); an image is a [`SketchImage`]; an ellipse past the sketch's limits is
//! [`SketchProjectionError::OutOfRange`].

use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

/// Two unit normals whose cross product is shorter than this are parallel.
pub const PARALLEL: f64 = 1e-9;
/// A sketch's shortest line (and smallest minor radius), millimetres.
pub const MIN_LENGTH: f64 = 1e-7;
/// A linear image spanning no more than this is its first point.
pub const COLLAPSE: f64 = 1e-9;

/// The relation of two sketch planes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PlaneRelation {
    /// Their normals are parallel ([`PARALLEL`]).
    pub parallel: bool,
    /// The source plane is seen edge on: its normals' dot is within `64 eps` of zero.
    pub edge_on: bool,
    /// The projection reverses orientation (the normals point apart).
    pub flip: bool,
}

/// The image of sketch geometry in the target plane.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SketchImage {
    /// A point.
    Point(Point2),
    /// The whole extent of a linear image.
    Line(Point2, Point2),
    /// A full ellipse: its centre, a point at the end of its major axis, its minor radius.
    Ellipse {
        /// Its centre.
        centre: Point2,
        /// The end of its major semi-axis.
        major: Point2,
        /// Its minor radius.
        minor: f64,
    },
}

/// Why a projection is refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SketchProjectionError {
    /// The image reaches past the sketch's coordinate limit (or the limit is not a
    /// positive finite number).
    OutOfRange,
}

fn on_plane(f: &Frame, p: Point2) -> Point3 {
    f.origin() + Vec3::from(f.x()) * p.x + Vec3::from(f.y()) * p.y
}

fn in_plane(f: &Frame, w: Point3) -> Point2 {
    let d = w - f.origin();
    Point2::new(d.dot(f.x().into()), d.dot(f.y().into()))
}

/// The relation of the `source` and `target` sketch planes.
#[must_use]
pub fn plane_relation(source: &Frame, target: &Frame) -> PlaneRelation {
    let (a, b) = (Vec3::from(source.z()), Vec3::from(target.z()));
    let dot = a.dot(b);
    PlaneRelation {
        parallel: a.cross(b).length() < PARALLEL,
        edge_on: dot.abs() <= f64::EPSILON * 64.0,
        flip: dot < 0.0,
    }
}

/// `points` of the `source` plane projected square onto the `target` plane.
#[must_use]
pub fn project_points(source: &Frame, target: &Frame, points: &[Point2]) -> Vec<Point2> {
    points
        .iter()
        .map(|&p| in_plane(target, on_plane(source, p)))
        .collect()
}

/// The arithmetic scale of a projection: the larger of the planes' origins' distances
/// summed and the farthest of `points` from its plane's origin.
#[must_use]
pub fn projection_scale(source: &Frame, target: &Frame, points: &[Point2]) -> f64 {
    let o = |f: &Frame| (f.origin() - Point3::ORIGIN).length();
    points.iter().fold(o(source) + o(target), |s, p| {
        s.max(Vec2::new(p.x, p.y).length())
    })
}

/// The image of the ellipse about `source`'s origin with semi-axes `radii` along its x and
/// y: `Ok(None)` when the image is no ellipse (rank deficient, or its minor radius within
/// roundoff or [`MIN_LENGTH`]), left to the control-curve classifier as the pin's.
///
/// # Errors
///
/// [`SketchProjectionError::OutOfRange`] when the image's bounding box reaches `max_coord`.
pub fn project_ellipse(
    source: &Frame,
    radii: [f64; 2],
    target: &Frame,
    max_coord: f64,
) -> Result<Option<SketchImage>, SketchProjectionError> {
    let x = Vec3::from(source.x()) * radii[0];
    let y = Vec3::from(source.y()) * radii[1];
    let (tx, ty) = (Vec3::from(target.x()), Vec3::from(target.y()));
    let u = Vec2::new(x.dot(tx), x.dot(ty));
    let v = Vec2::new(y.dot(tx), y.dot(ty));
    let scale = u.length().max(v.length());
    if !(scale > 0.0 && scale.is_finite()) {
        return Ok(None);
    }
    let (u, v) = (u * (1.0 / scale), v * (1.0 / scale));
    // The image's Gram matrix [xx xy; xy yy]: its larger eigenvalue's root is the major
    // semi-axis; the determinant's root over it the minor.
    let xx = u.x * u.x + v.x * v.x;
    let yy = u.y * u.y + v.y * v.y;
    let xy = u.x * u.y + v.x * v.y;
    let large = ((xx + yy + fmath::hypot(xx - yy, 2.0 * xy)) * 0.5).sqrt();
    let small = (u.x * v.y - u.y * v.x).abs() / large;
    let major_radius = scale * large;
    let minor = scale * small;
    if !(minor > major_radius * f64::EPSILON * 128.0 && minor > MIN_LENGTH) {
        return Ok(None);
    }
    let angle = fmath::atan2(2.0 * xy, xx - yy) * 0.5;
    let centre = in_plane(target, source.origin());
    let o = |f: &Frame| (f.origin() - Point3::ORIGIN).length();
    let roundoff = (o(source) + o(target) + major_radius) * f64::EPSILON * 128.0;
    if minor <= roundoff {
        return Ok(None);
    }
    let major = centre + Vec2::new(fmath::cos(angle), fmath::sin(angle)) * major_radius;
    if !(max_coord.is_finite()
        && max_coord > 0.0
        && centre.x.abs() + scale * fmath::hypot(u.x, v.x) < max_coord
        && centre.y.abs() + scale * fmath::hypot(u.y, v.y) < max_coord
        && major.x.is_finite()
        && major.y.is_finite())
    {
        return Err(SketchProjectionError::OutOfRange);
    }
    Ok(Some(SketchImage::Ellipse {
        centre,
        major,
        minor,
    }))
}

/// The line from `a` to `b`, or `a` alone when they are within [`MIN_LENGTH`].
#[must_use]
pub fn line_or_point(a: Point2, b: Point2) -> SketchImage {
    if (b - a).length() <= MIN_LENGTH {
        SketchImage::Point(a)
    } else {
        SketchImage::Line(a, b)
    }
}

/// One source's linear images (points and lines, retracing or split) as its one complete
/// extent: the line through them from end to end, or its first point when it spans no more
/// than [`MIN_LENGTH`] (or [`COLLAPSE`] to its farthest point). Unchanged when there are
/// fewer than two, any is not linear, or they are not on one line within `128 eps` of their
/// scale.
#[must_use]
pub fn coalesce_linear(images: Vec<SketchImage>) -> Vec<SketchImage> {
    if images.len() < 2
        || images
            .iter()
            .any(|g| !matches!(g, SketchImage::Point(_) | SketchImage::Line(..)))
    {
        return images;
    }
    let points: Vec<Point2> = images
        .iter()
        .flat_map(|g| match *g {
            SketchImage::Point(p) => vec![p],
            SketchImage::Line(a, b) => vec![a, b],
            SketchImage::Ellipse { .. } => Vec::new(),
        })
        .collect();
    let Some(&a) = points.first() else {
        return images;
    };
    let far = points
        .iter()
        .copied()
        .max_by(|p, q| (*p - a).length().total_cmp(&(*q - a).length()))
        .unwrap_or(a);
    let delta = far - a;
    let len = delta.length();
    if !len.is_finite() || len <= COLLAPSE {
        return vec![SketchImage::Point(a)];
    }
    let axis = Vec2::new(delta.x / len, delta.y / len);
    let tol = points
        .iter()
        .fold(1.0_f64, |s, p| s.max(Vec2::new(p.x, p.y).length()))
        * f64::EPSILON
        * 128.0;
    if points.iter().any(|&p| {
        let d = p - a;
        (axis.x * d.y - axis.y * d.x).abs() > tol
    }) {
        return images;
    }
    let [lo, hi] = points
        .iter()
        .map(|&p| (p - a).dot(axis))
        .fold([0.0_f64; 2], |[lo, hi], x| [lo.min(x), hi.max(x)]);
    if hi - lo <= MIN_LENGTH {
        vec![SketchImage::Point(a)]
    } else {
        vec![SketchImage::Line(a + axis * lo, a + axis * hi)]
    }
}

/// A candidate plane of a circular edge through its `samples` (at least four): the circle
/// through the first, a middle and the last sample (for a closed run, the first and the
/// thirds), with every sample within `1e-7` of its radius (at least 1) of it, as a frame
/// at its centre with x towards the first sample. A proposal only: the caller certifies the
/// circle in the frame before projecting its arcs, as the pin's.
#[must_use]
pub fn circle_plane(samples: &[Point3]) -> Option<Frame> {
    let n = samples.len();
    if n < 4 {
        return None;
    }
    let first = *samples.first()?;
    let last = *samples.last()?;
    let o = |p: Point3| (p - Point3::ORIGIN).length();
    let closed = first.distance(last) <= 1e-9 * o(first).max(1.0);
    let (a, b, c) = if closed {
        (
            first,
            *samples.get(n / 3)?,
            *samples.get(n.checked_mul(2)? / 3)?,
        )
    } else {
        (first, *samples.get(n / 2)?, last)
    };
    let (ab, ac) = (b - a, c - a);
    let nrm = ab.cross(ac);
    let l2 = nrm.length_squared();
    if l2 < 1e-24 {
        return None;
    }
    let centre = a
        + (nrm.cross(ab) * ac.length_squared() + ac.cross(nrm) * ab.length_squared())
            * (1.0 / (2.0 * l2));
    let radius = centre.distance(a);
    let len = nrm.length();
    if !(len > 1e-9 && len.is_finite()) {
        return None;
    }
    let normal = nrm * (1.0 / len);
    let tol = 1e-7 * radius.max(1.0);
    if !samples
        .iter()
        .all(|&p| (p.distance(centre) - radius).abs() < tol && (p - centre).dot(normal).abs() < tol)
    {
        return None;
    }
    let delta = first - centre;
    let dl = delta.length();
    if !(dl > 1e-9 && dl.is_finite()) {
        return None;
    }
    Frame::new(centre, normal, delta)
}
