// Written for solidcorex. Apache-2.0.
//! How far a vertex is from a curve by the numbers the file has of both.
//!
//! A new vertex is a point of a curve rounded to the numbers there are, and the curve's own numbers
//! are rounded too. Far from the origin the point computed on a curve and the vertex can be the same
//! numbers with the curve between them by more than the file's uncertainty. So no point of the curve
//! is looked at: every number is taken from the vertex first, which loses nothing, and the rest is
//! enclosed.

use std::sync::Arc as Shared;

use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_p21::part42::geom as g;

use super::super::super::geometry;
use super::{Look, UNDECIDED, Work, loss};

/// A curve by the numbers in the file.
#[derive(Clone, Debug)]
pub(super) enum Written {
    /// A point of the line, and its way.
    Line { origin: Point3, way: Vec3<Ivl> },
    /// A conic about `centre`, with the axes a reader makes of its placement.
    Conic {
        centre: Point3,
        axes: [Vec3<Ivl>; 3],
        shape: Conic,
    },
    /// With the points and weights it is written with.
    Spline(Shared<NurbsCurve<3>>),
}

/// The lengths of a conic, along its placement's X and Y.
#[derive(Clone, Copy, Debug)]
pub(super) enum Conic {
    Circle(f64),
    Ellipse(f64, f64),
    Hyperbola(f64, f64),
    /// The focal distance.
    Parabola(f64),
}

fn exact(v: [f64; 3]) -> Vec3<Ivl> {
    Vec3::from(v.map(Ivl::from))
}

/// `p` from `o`.
fn from(p: Point3, o: Point3) -> Vec3<Ivl> {
    let d = Ivl::difference;
    Vec3::new(d(p.x, o.x), d(p.y, o.y), d(p.z, o.z))
}

impl Written {
    pub fn new(curve: &Curve, work: &mut Work<'_>) -> Look<Self> {
        if let Curve::Nurbs(n) = curve {
            // the poles are gone through once each to see what is written of them
            work.pay(n.points().len() as u64)?;
            let written = geometry::curve_written(n).map_err(|_| UNDECIDED)?;
            return Ok(Self::Spline(match written {
                std::borrow::Cow::Borrowed(_) => Shared::clone(n),
                std::borrow::Cow::Owned(n) => Shared::new(n),
            }));
        }
        work.step()?;
        let conic = |position: g::Placement, shape: Conic| {
            let (Some(axis), Some(x)) = (position.axis, position.ref_direction) else {
                return Err(UNDECIDED);
            };
            let z = exact(axis).unit().ok_or(UNDECIDED)?;
            let x = exact(x);
            let x = (x - z * x.dot(z)).unit().ok_or(UNDECIDED)?;
            Look::Ok(Self::Conic {
                centre: position.origin.into(),
                axes: [x, z.cross(x), z],
                shape,
            })
        };
        match geometry::curve(curve).map_err(|_| UNDECIDED)? {
            g::Curve::Line { origin, vector } => Ok(Self::Line {
                origin: origin.into(),
                way: exact(vector.orientation).unit().ok_or(UNDECIDED)?,
            }),
            g::Curve::Circle { position, radius } => conic(position, Conic::Circle(radius)),
            g::Curve::Ellipse {
                position,
                semi_axis_1: a,
                semi_axis_2: b,
            } => conic(position, Conic::Ellipse(a, b)),
            g::Curve::Hyperbola {
                position,
                semi_axis: a,
                semi_imag_axis: b,
            } => conic(position, Conic::Hyperbola(a, b)),
            g::Curve::Parabola {
                position,
                focal_dist: f,
            } => conic(position, Conic::Parabola(f)),
            _ => Err(UNDECIDED),
        }
    }

    /// Encloses how far `p` is, mm: from the nearest point of a line or a circle, from the point of a
    /// spline at `t`, and from a point of any other conic near `p`. So its upper end always bounds
    /// the distance from the curve, and its lower end that from a line or a circle. The whole line
    /// where nothing is proved.
    pub fn from(&self, p: Point3, t: f64, work: &mut Work<'_>) -> Look<Ivl> {
        Ok(match self {
            Self::Line { origin, way } => from(p, *origin).cross(*way).norm(),
            Self::Conic {
                centre,
                axes: [x, y, z],
                shape,
            } => {
                let d = from(p, *centre);
                let (x, y, high) = (d.dot(*x), d.dot(*y), d.dot(*z));
                let nought = Ivl::from(0.0);
                let of = Ivl::from;
                // any point of the conic will do: the one with about the same Y, or at the same angle
                let [dx, dy] = match *shape {
                    Conic::Circle(r) => [Vec3::new(x, y, nought).norm() - of(r), nought],
                    Conic::Ellipse(a, b) => {
                        let at = scx_num::fmath::atan2(y.mid() / b, x.mid() / a);
                        let (sin, cos) = scx_num::trig::Trig::sin_cos(of(at));
                        [x - of(a) * cos, y - of(b) * sin]
                    }
                    Conic::Hyperbola(a, b) => {
                        let sinh = of(y.mid() / b);
                        let cosh = (of(1.0) + sinh.square()).sqrt();
                        [x - of(a) * cosh, y - of(b) * sinh]
                    }
                    Conic::Parabola(f) => {
                        let at = of(y.mid() / (2.0 * f));
                        [x - of(f) * at.square(), y - of(2.0 * f) * at]
                    }
                };
                Vec3::new(dx, dy, high).norm()
            }
            Self::Spline(n) => {
                work.pay(1 + n.degree() as u64)?;
                loss::of_vertex(n, p, t).unwrap_or(Ivl::whole())
            }
        })
    }

    /// A bound of how far `p`, met at `t`, is from the curve, mm. Not finite where none is proved.
    pub fn off(&self, p: Point3, t: f64, work: &mut Work<'_>) -> Look<f64> {
        Ok(self.from(p, t, work)?.hi)
    }
}
