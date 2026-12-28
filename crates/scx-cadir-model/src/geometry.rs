// Written for solidcorex. Apache-2.0.
//! The model's geometry: curves and surfaces as carriers by kind, in the source's own form.
//!
//! Each carrier keeps the form the source gives: a placed carrier stays placed (the reader
//! checks the placement is rigid), a cone stays a cone (a recognition to another kind is the
//! reader's to prove, never silent), and a writer puts a kind this module has none for as `Other`
//! with its name, so the reader refuses it by name.
//!
//! Lengths and points are in the unit of the list the carrier stands in, the model's or that of a
//! [`Source`](crate::definition::Source); angles are in radians. The axes of a [`Frame`] and the
//! axis of a revolution give a direction alone: their length says nothing, but may not be 0. The
//! direction of a [line](CurveCarrier::Line) or of a [`Pcurve::Line`] and the vector of an
//! extrusion are used as they stand, length included: normalising one moves every point at a
//! stated parameter.
//!
//! **Another unit.** Worked out in its own unit a carrier needs no rule: take the point, then
//! multiply it by the factor between the units. To convert the numbers instead, multiply every
//! length and point. A line's parameter is taken as a length and its direction as a ratio, so the
//! direction stays and the parameter is multiplied, and with it an edge's interval on the line and
//! all else that is given over that parameter. An extrusion's vector is a length, its own
//! parameter none. Angles, weights, the parameters of conics and the knots of a NURBS curve or
//! surface stay.
//!
//! A [`Pcurve`] is a curve in a surface carrier's own parameters (STEP's chart of it: a
//! cylinder's angle in radians and height, a sphere's longitude and latitude), over the
//! parameter of the 3-D curve of the edge it images.

use crate::definition::{CurveForm, Defined};
use crate::model::Sense;

/// A right-handed frame: an origin, its z axis and its x axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    /// The origin.
    pub origin: [f64; 3],
    /// The z axis (a circle's normal, a cylinder's axis).
    pub axis: [f64; 3],
    /// The x axis (where a circle's parameter is zero); the reader refuses one along `axis`.
    pub x: [f64; 3],
}

/// A placement: the 3×4 matrix `[R | t]` taking a point `p` of the placed carrier to
/// `R p + t`, row by row. For a placed carrier and a [body](crate::Body::placement) the reader
/// accepts it only where `R` is a rotation (rigid); that of a
/// [definition](crate::Defined::placement) may also mirror and scale.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Placement {
    /// The rows of `[R | t]`.
    pub rows: [[f64; 4]; 3],
}

/// A curve, by id.
#[derive(Clone, Debug, PartialEq)]
pub struct Curve {
    /// The source's id.
    pub id: String,
    /// Its kind and data.
    pub carrier: CurveCarrier,
}

/// A curve's kind and data.
#[derive(Clone, Debug, PartialEq)]
pub enum CurveCarrier {
    /// The line `origin + t direction`: `direction` carries the speed and need not be of length 1.
    /// From (-50, 30, 20) with the direction (0, -60, 0), the interval from 0 to 1 ends at
    /// (-50, -30, 20). The distance travelled is the change of `t` times the direction's length.
    Line {
        /// A point on it.
        origin: [f64; 3],
        /// Its velocity: its direction, and the distance travelled for one of `t`.
        direction: [f64; 3],
    },
    /// The circle about `frame`'s axis: `origin + radius (cos t x + sin t y)`, `y` the axis
    /// crossed with x.
    Circle {
        /// Its centre and plane.
        frame: Frame,
        /// Its radius.
        radius: f64,
    },
    /// The ellipse about `frame`'s axis: `origin + major cos t x + minor sin t y`.
    Ellipse {
        /// Its centre and plane.
        frame: Frame,
        /// The semi-axis along x.
        major: f64,
        /// The semi-axis along y.
        minor: f64,
    },
    /// The parabola with its vertex at `frame`'s origin, opening along x:
    /// `origin + focal (t^2 x + 2 t y)`.
    Parabola {
        /// Its vertex, axis and plane.
        frame: Frame,
        /// The focal distance.
        focal: f64,
    },
    /// The hyperbola centred at `frame`'s origin, the branch along +x:
    /// `origin + major cosh t x + minor sinh t y`.
    Hyperbola {
        /// Its centre and plane.
        frame: Frame,
        /// The semi-axis along x.
        major: f64,
        /// The semi-axis along y.
        minor: f64,
    },
    /// A NURBS curve.
    Nurbs(NurbsCurve),
    /// A NURBS curve whose points are written multiplied by their weights
    /// ([`SurfaceCarrier::NurbsWeighted`]).
    NurbsWeighted(NurbsCurve),
    /// A NURBS curve that is a line, a circle or an ellipse: its parameter is the net's.
    Form(Box<CurveForm>),
    /// Straight segments through `points` in order, segment `i`, from 0, over `i` to `i + 1`.
    Polyline {
        /// The points.
        points: Vec<[f64; 3]>,
    },
    /// A curve of no length (as at a pole, or a cone's apex).
    Degenerate {
        /// Where it is.
        point: [f64; 3],
    },
    /// Another curve, placed.
    Placed {
        /// The curve placed, by id.
        basis: String,
        /// The placement.
        placement: Placement,
    },
    /// A kind this enum has none for, by the source's name: a writer's choice, never what
    /// [`crate::json::read`] makes of a kind it does not know.
    Other {
        /// The source's name for the kind.
        kind: String,
    },
}

/// A NURBS curve: degree, full knot vector, control points and their weights.
#[derive(Clone, Debug, PartialEq)]
pub struct NurbsCurve {
    /// The degree.
    pub degree: u32,
    /// The knot vector, each knot repeated by its multiplicity (`points + degree + 1` of them).
    pub knots: Vec<f64>,
    /// The control points.
    pub points: Vec<[f64; 3]>,
    /// One weight per control point, or `None` for a polynomial curve.
    pub weights: Option<Vec<f64>>,
    /// Whether the source states it periodic.
    pub periodic: bool,
}

/// A surface, by id.
#[derive(Clone, Debug, PartialEq)]
pub struct Surface {
    /// The source's id.
    pub id: String,
    /// Its kind and data.
    pub carrier: SurfaceCarrier,
}

/// A surface's kind and data.
#[derive(Clone, Debug, PartialEq)]
pub enum SurfaceCarrier {
    /// The plane through `frame`'s origin, its normal `frame`'s axis.
    Plane {
        /// Its frame.
        frame: Frame,
    },
    /// The cylinder about `frame`'s axis.
    Cylinder {
        /// Its axis.
        frame: Frame,
        /// Its radius.
        radius: f64,
    },
    /// The cone about `frame`'s axis, of `radius` in the plane through the origin, widening
    /// along the axis at `half_angle`.
    Cone {
        /// Its axis.
        frame: Frame,
        /// Its radius at the origin.
        radius: f64,
        /// The angle between the axis and a line of the cone, in radians.
        half_angle: f64,
    },
    /// The sphere about `frame`'s origin.
    Sphere {
        /// Its centre and poles.
        frame: Frame,
        /// Its radius.
        radius: f64,
    },
    /// The torus about `frame`'s axis.
    Torus {
        /// Its axis.
        frame: Frame,
        /// The radius of the circle of tube centres.
        major: f64,
        /// The tube's radius.
        minor: f64,
    },
    /// A NURBS surface.
    Nurbs(NurbsSurface),
    /// A curve swept along a vector (STEP's `SURFACE_OF_LINEAR_EXTRUSION`).
    Extrusion {
        /// The swept curve, by id.
        profile: String,
        /// The sweep: its direction, and its length for one unit of the surface's v.
        vector: [f64; 3],
    },
    /// A curve revolved about an axis (STEP's `SURFACE_OF_REVOLUTION`).
    Revolution {
        /// The revolved curve, by id.
        profile: String,
        /// A point on the axis.
        origin: [f64; 3],
        /// The axis's direction (the revolution is right-handed about it).
        axis: [f64; 3],
    },
    /// A NURBS surface whose points are written multiplied by their weights, as a kernel that
    /// holds them so has them, `(w x, w y, w z)` beside `w`: dividing here and multiplying there
    /// need not give them back. A weight is needed for each point, finite and above 0.
    NurbsWeighted(NurbsSurface),
    /// A surface with a definition, a round or an offset, and its net.
    Defined(Box<Defined>),
    /// Another surface, placed.
    Placed {
        /// The surface placed, by id.
        basis: String,
        /// The placement.
        placement: Placement,
    },
    /// A kind this enum has none for, by the source's name: a writer's choice, never what
    /// [`crate::json::read`] makes of a kind it does not know.
    Other {
        /// The source's name for the kind.
        kind: String,
    },
}

/// A NURBS surface: degrees, full knot vectors, the control net and its weights.
#[derive(Clone, Debug, PartialEq)]
pub struct NurbsSurface {
    /// The degree in u.
    pub u_degree: u32,
    /// The degree in v.
    pub v_degree: u32,
    /// The u knot vector, each knot repeated by its multiplicity.
    pub u_knots: Vec<f64>,
    /// The v knot vector, each knot repeated by its multiplicity.
    pub v_knots: Vec<f64>,
    /// The control net: one row per u index, each row's points by v index.
    pub points: Vec<Vec<[f64; 3]>>,
    /// One weight per control point, in the net's shape, or `None` for a polynomial surface.
    pub weights: Option<Vec<Vec<f64>>>,
    /// Whether the source states it periodic in u.
    pub u_periodic: bool,
    /// Whether the source states it periodic in v.
    pub v_periodic: bool,
}

/// A coedge's image in its face's surface carrier's parameters (a pcurve): a curve in the
/// carrier's own chart (STEP's: a plane's `(u, v)` along its frame's x and y, a cylinder's or
/// a cone's angle in radians and height, a sphere's longitude and latitude, a torus's two
/// angles, a NURBS surface's knot parameters), run over the parameter of its edge's 3-D curve:
/// at the edge's parameter `t` the surface at the pcurve's point is the curve's point at `t`.
/// It is the same curve whichever way the coedge runs.
#[derive(Clone, Debug, PartialEq)]
pub enum Pcurve {
    /// The line `origin + t direction`.
    Line {
        /// Its point at `t = 0`.
        origin: [f64; 2],
        /// Its velocity.
        direction: [f64; 2],
    },
    /// The circle `centre + radius (cos t x + s sin t y)`, `y` the x axis turned a quarter
    /// counter-clockwise and `s` the sense's sign (counter-clockwise when forward).
    Circle {
        /// Its centre.
        centre: [f64; 2],
        /// Where its parameter is zero, from the centre; the reader refuses a zero one.
        x: [f64; 2],
        /// Its radius.
        radius: f64,
        /// Counter-clockwise or clockwise.
        sense: Sense,
    },
    /// The ellipse `centre + major cos t x + s minor sin t y`, as [`Pcurve::Circle`].
    Ellipse {
        /// Its centre.
        centre: [f64; 2],
        /// Its major axis's direction; the reader refuses a zero one.
        x: [f64; 2],
        /// The semi-axis along `x`.
        major: f64,
        /// The semi-axis across it.
        minor: f64,
        /// Counter-clockwise or clockwise.
        sense: Sense,
    },
    /// A NURBS curve in the chart.
    Nurbs(NurbsPcurve),
    /// A NURBS curve in the chart whose points are written multiplied by their weights
    /// ([`SurfaceCarrier::NurbsWeighted`]): `(w u, w v)` beside `w`.
    NurbsWeighted(NurbsPcurve),
}

/// A NURBS curve in a surface's chart: degree, full knot vector, `(u, v)` control points and
/// their weights.
#[derive(Clone, Debug, PartialEq)]
pub struct NurbsPcurve {
    /// The degree.
    pub degree: u32,
    /// The knot vector, each knot repeated by its multiplicity (`points + degree + 1` of them).
    pub knots: Vec<f64>,
    /// The control points.
    pub points: Vec<[f64; 2]>,
    /// One weight per control point, or `None` for a polynomial curve.
    pub weights: Option<Vec<f64>>,
}
