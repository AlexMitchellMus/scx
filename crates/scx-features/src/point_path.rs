// Written for solidcorex. Apache-2.0.
//! Sweep paths through 3D sketch curves ([`PointPath`]), and the section of a face along a
//! direction ([`face_section_along`]) (research 88 PT41; the pin's `app/point_path.rs`).
//!
//! A [`PointPath`] is pieces end to end, each starting where the one before ended: a polyline
//! (curves that reach the kernel only as points: projected onto a face, intersection and iso
//! curves), or pieces held exactly (a body edge's line or circle, [`edge_path`]). It becomes
//! the sweep's path ([`PointPath::path`], a [`scx_surface::frames::Path`]), whose stations are
//! [`along_path`].
//!
//! | pin | here |
//! |---|---|
//! | `PathPiece::{Polyline, Segs}`, `PointPath::{segs, points}` | [`PathPiece::{Polyline, Exact}`](PathPiece), [`PointPath::path`] (the lines of a polyline between points more than 1e-9 apart, chained from the piece before) |
//! | `PathPiece::Spline`, `catmull_rom`, `SpaceBezier` and its length/along | [`PathCause::Spline`]: scx's path frames are closed forms of lines, arcs and helices (`scx_surface::frames`: a free-form path needs a certified enclosure of its frame) |
//! | `along_path` | [`along_path`]: `scx_surface::frames::frames` at the fraction (a bad fraction is its `FrameError::Fraction`) |
//! | `edge_path`, `curve_path` | [`edge_path`], [`curve_path`] for a line and a circle (the pin's other curves: [`PathCause::Curve`]) |
//! | `face_section_along` | [`face_section_along`] over `scx_boolean::face_section` |
//! | `project_onto_face`, `sketch_record_curve` | not built: see 88 PT41 as built |

use scx_boolean::{BooleanError, NoItems, face_section};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::frames::{FrameError, Path, Piece, Station, Stop, frames};
use scx_surface::{Inversion, Plane, Surface};

use crate::error::Caused;

/// One piece of a [`PointPath`], in the path's direction of travel.
#[derive(Debug, Clone, PartialEq)]
pub enum PathPiece {
    /// Points joined by straight lines.
    Polyline(Vec<Point3>),
    /// Pieces held exactly (lines, arcs, helices), end to end.
    Exact(Vec<Piece>),
    /// A drawn 3D spline through fit points: refused ([`PathCause::Spline`]), as the pin's
    /// Catmull-Rom spans need a free-form path frame scx does not have.
    Spline(Vec<Point3>),
}

/// A sweep path through 3D sketch curves: its pieces end to end.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PointPath {
    /// The pieces, each starting where the one before it ended.
    pub pieces: Vec<PathPiece>,
}

/// Why a path was not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PathCause {
    /// A point that is not finite (the pin's `the sweep path has a bad point`).
    BadPoint,
    /// A spline piece: not built.
    Spline,
    /// An edge or curve of a kind the path has no piece for (an ellipse, a NURBS curve, a
    /// parabola or hyperbola); the name says which.
    Curve(&'static str),
    /// A curve's interval that is not finite, ordered and within 1e9.
    Interval,
    /// The body has no such edge.
    NoEdge(EdgeId),
    /// The path's frames refused it.
    Frames(FrameError),
}

impl Caused for PathCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::BadPoint | Self::Interval | Self::NoEdge(_) => ErrorKind::Refused,
            Self::Spline | Self::Curve(_) => ErrorKind::Unsupported,
            Self::Frames(_) => ErrorKind::Refused,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::BadPoint => "bad_point",
            Self::Spline => "spline",
            Self::Curve(_) => "curve",
            Self::Interval => "interval",
            Self::NoEdge(_) => "no_edge",
            Self::Frames(_) => "frames",
        }
    }
}

impl From<FrameError> for PathCause {
    fn from(e: FrameError) -> Self {
        Self::Frames(e)
    }
}

/// Lines shorter than this between a polyline's points are dropped (the pin's 1e-9).
const MIN_LINE: f64 = 1e-9;

impl PointPath {
    /// A path of one polyline.
    #[must_use]
    pub fn polyline(points: Vec<Point3>) -> Self {
        Self {
            pieces: vec![PathPiece::Polyline(points)],
        }
    }

    /// The path as the sweep's pieces: each polyline as the lines between its points (the
    /// first starting where the piece before ended), each exact piece as it is.
    ///
    /// # Errors
    ///
    /// [`PathCause::BadPoint`] for a point not finite, [`PathCause::Spline`] for a spline.
    pub fn pieces(&self) -> Result<Vec<Piece>, PathCause> {
        let mut out: Vec<Piece> = Vec::new();
        for piece in &self.pieces {
            match piece {
                PathPiece::Exact(ps) => out.extend(ps.iter().copied()),
                PathPiece::Spline(_) => return Err(PathCause::Spline),
                PathPiece::Polyline(pts) => {
                    if !pts.iter().all(|p| p.is_finite()) {
                        return Err(PathCause::BadPoint);
                    }
                    let mut pts = pts.clone();
                    if let (Some(end), Some(first)) = (out.last().and_then(end_of), pts.first_mut())
                    {
                        *first = end;
                    }
                    out.extend(
                        pts.windows(2)
                            .filter(|w| w[0].distance(w[1]) > MIN_LINE)
                            .map(|w| Piece::Line {
                                from: w[0],
                                to: w[1],
                            }),
                    );
                }
            }
        }
        Ok(out)
    }

    /// The sweep's path of the pieces, at resolution `res`.
    ///
    /// # Errors
    ///
    /// [`PathCause`] as [`PointPath::pieces`]; [`PathCause::Frames`] when the pieces do not
    /// make a path (a gap, a piece with no length, none).
    pub fn path(&self, res: Resolution) -> Result<Path, PathCause> {
        Ok(Path::new(&self.pieces()?, res)?)
    }
}

/// Where a piece ends.
fn end_of(p: &Piece) -> Option<Point3> {
    match *p {
        Piece::Line { to, .. } => Some(to),
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        }
        | Piece::Helix {
            centre,
            axis,
            start,
            angle,
            ..
        } => {
            let rise = if let Piece::Helix { rise, .. } = *p {
                rise
            } else {
                0.0
            };
            let n = axis.as_vec();
            let d = start - centre;
            let radial = d - n * n.dot(d);
            let foot = start - radial;
            let (s, c) = angle.sin_cos();
            Some(foot + radial * c + n.cross(radial) * s + n * (rise * angle))
        }
    }
}

/// The point a fraction `t` of the way along `path` by arc length, and the unit direction of
/// travel there: 0 is where the path starts, 1 where it ends.
///
/// # Errors
///
/// [`PathCause::Frames`] with [`FrameError::Fraction`] for a `t` outside 0 to 1.
pub fn along_path(path: &Path, t: f64) -> Result<(Point3, Vec3), PathCause> {
    let [Station { at, tangent, .. }] =
        <[Station; 1]>::try_from(frames(path, &[Stop::At(t)])?).map_err(|_| PathCause::Interval)?;
    Ok((at, tangent.as_vec()))
}

/// The record curve `curve` on `[t0, t1]` as path pieces: a line as one line, a circle as one
/// arc (turning counter-clockwise about its axis `sense * z`).
///
/// # Errors
///
/// [`PathCause::Interval`] for an interval not finite and ordered or beyond 1e9;
/// [`PathCause::Curve`] for a curve of another kind.
pub fn curve_path(curve: &Curve, [t0, t1]: [f64; 2]) -> Result<Vec<Piece>, PathCause> {
    if !(t0.is_finite() && t1.is_finite() && t0 < t1 && t0.abs() < 1e9 && t1.abs() < 1e9) {
        return Err(PathCause::Interval);
    }
    match curve {
        Curve::Line(l) => Ok(vec![Piece::Line {
            from: l.point(t0),
            to: l.point(t1),
        }]),
        Curve::Circle(c) => {
            let axis = if c.sense().sign() > 0.0 {
                c.frame().z()
            } else {
                -c.frame().z()
            };
            Ok(vec![Piece::Arc {
                centre: c.frame().origin(),
                axis,
                start: c.point(t0),
                angle: t1 - t0,
            }])
        }
        Curve::Ellipse(_) => Err(PathCause::Curve("an ellipse")),
        Curve::Nurbs(_) => Err(PathCause::Curve("a B-spline")),
        _ => Err(PathCause::Curve("a conic")),
    }
}

/// Edge `edge` of `body` as the path pieces that are its curve exactly, from its curve's start
/// to its end ([`curve_path`]). A collapsed edge is [`PathCause::Curve`].
///
/// # Errors
///
/// [`PathCause::NoEdge`], and [`curve_path`]'s.
pub fn edge_path(body: &Brep, edge: EdgeId) -> Result<Vec<Piece>, PathCause> {
    let e = body.edge(edge).ok_or(PathCause::NoEdge(edge))?;
    match e.shape() {
        EdgeShape::Curve { curve, interval } => curve_path(curve, [interval.min(), interval.max()]),
        _ => Err(PathCause::Curve("a collapsed edge")),
    }
}

/// Why a face section was refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SectionCause {
    /// The point, the direction or the body's size is not usable (not finite, or the direction
    /// is zero).
    Input,
    /// The body has no such face.
    NoFace(FaceId),
    /// The point is not on the face.
    NotOnFace,
    /// The surface has no normal there.
    NoNormal,
    /// The direction runs along the face's normal there: no plane holds both.
    AlongNormal,
    /// The section's own refusal.
    Section(BooleanError),
}

impl Caused for SectionCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Input | Self::NoFace(_) | Self::NotOnFace | Self::AlongNormal => {
                ErrorKind::Refused
            }
            Self::NoNormal => ErrorKind::Unsupported,
            Self::Section(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Input => "input",
            Self::NoFace(_) => "no_face",
            Self::NotOnFace => "not_on_face",
            Self::NoNormal => "no_normal",
            Self::AlongNormal => "along_normal",
            Self::Section(e) => e.name(),
        }
    }
}

/// The face `face` of `body` through `at` cut along `along`: by the plane through `at` that
/// holds the face's normal there (exact, from its surface) and `along`, as the wire
/// `scx_boolean::face_section` makes of the plane and the face.
///
/// # Errors
///
/// [`SectionCause`]: a point or direction that is not usable, a face the body lacks, a point
/// off the face (more than a thousandth of the body's span plus 1e-6 mm from it, or outside
/// its loops), a surface with no normal there, a direction along it; the section's refusals.
pub fn face_section_along(
    body: &Brep,
    face: FaceId,
    at: Point3,
    along: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, SectionCause> {
    if !(at.is_finite() && along.is_finite() && along.length_squared() > 0.0) {
        return Err(SectionCause::Input);
    }
    let f = body.face(face).ok_or(SectionCause::NoFace(face))?;
    let surface = f.surface();
    let size = body
        .bounding_box()
        .map_or(0.0, |b| (b.max() - b.min()).length())
        .max(1e-9);
    let mut budget = Budget::unlimited();
    let foot = match surface
        .invert(at, None, None, &mut budget, cx.stop)
        .map_err(|_| SectionCause::NotOnFace)?
    {
        Inversion::Inside(foot) | Inversion::Outside(foot) => foot,
    };
    if foot.point.distance(at) > size * 1e-3 + 1e-6
        || f.contains_uv(foot.at) != Some(scx_brep::UvSide::Inside)
    {
        return Err(SectionCause::NotOnFace);
    }
    let n = surface
        .normal(
            Point2::new(foot.at.x, foot.at.y),
            [Approach::Above, Approach::Above],
        )
        .ok_or(SectionCause::NoNormal)?;
    let z = n
        .as_vec()
        .cross(along)
        .normalized()
        .ok_or(SectionCause::AlongNormal)?;
    let frame = Frame::new(at, z.as_vec(), along).ok_or(SectionCause::AlongNormal)?;
    face_section(body, face, &Surface::Plane(Plane::new(frame)), cx).map_err(SectionCause::Section)
}
