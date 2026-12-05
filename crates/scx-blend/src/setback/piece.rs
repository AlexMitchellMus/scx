// Written for solidcorex. Apache-2.0.
//! The corner's piece of a face at a setback corner beside curved faces, and whether it holds
//! another edge or loop of the face (the pin's `blend_corner/piece.rs` and `face_plane.rs`
//! `FacePlane::net`, #2343 (d), condition 2).
//!
//! Condition 1 (each spring curve kept clear of its face's other edges) does not see a loop
//! wholly inside the piece the corner takes out of a face: the fill would be built over it.
//! The piece's boundary is a closed chain of sides, each a curve over an interval and its
//! rational Bezier pieces with positive weights, held in 3-D and in the face's rational
//! parameter plane ([`Chart`], where each piece is rational too): the face's two blended
//! edges from the vertex to their setback points, each end section's trace on the face from
//! its setback point to its rail end (a plane section of the face, [`section_trace`]), and
//! the spring curve. The decision, for each other edge of the face ([`CornerPiece::decide`]):
//! - (a) every side but the spring (condition 1 checks it), and every straight piece closing
//!   a gap between one side's end and the next one's start, is proved clear of the edge by
//!   more than the tolerances ([`Curve::proved_apart`]; a closing piece's gap widened by its
//!   length);
//! - (b) given (a), the edge (connected, and meeting no side) lies wholly inside the piece or
//!   wholly outside it, so its winding number in the parameter plane about any one of its
//!   points decides which. The winding number is a sum of turning angles over pieces of the
//!   boundary each proved, on its control points, to lie in an open half-plane through the
//!   point, so that its angle is the one between its ends; a piece not so placed is halved,
//!   at most [`DEPTH`] times and over [`PAIRS`] pieces in all ([`winding`]). The sum is a
//!   whole number of turns to within a quarter turn or it is not taken.
//!
//! [`Holds::Clear`] only where every other edge is proved clear and outside;
//! [`Holds::Blocked`] where one is proved inside; [`Holds::Undecided`] (refused as Blocked
//! is) otherwise. The plane points' rounding is Higham's `gamma` of the operations each has
//! been through ([`CornerPiece::map_rounding`]), and every acceptance comparison is written
//! so that NaN refuses.
//!
//! Deviations from the pin: a side is the curve itself over its interval, its clearance
//! proved on the curve as defined ([`Curve::proved_apart`]) rather than on the restricted
//! Bezier pieces with their rounding; the Bezier pieces are the curve's NURBS form
//! ([`Curve::nurbs_form`]) cut at its knots, used for the winding number alone. No
//! recursion: the halvings are kept on an explicit stack.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Stop, Stopped};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::bezier::split;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::spring_on::{CurvedFace, FacePlane, mul};
use crate::corner::quadric_ball::Quadric;

/// A point in homogeneous space coordinates `(x w, y w, z w, w)`.
pub(crate) type Hom = [f64; 4];

/// A point in homogeneous plane coordinates `(x w, y w, w)`.
pub(crate) type Hom2 = [f64; 3];

/// The most times [`winding`] halves one piece (the pin's `on_face::DEPTH`).
const DEPTH: usize = 40;

/// The most pieces [`winding`] looks at (the pin's `on_face::PAIRS`).
const PAIRS: usize = 4096;

/// Whether a corner's piece of a face holds another edge or loop of the face (the pin's
/// `Decision`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Holds {
    /// Proved to hold none: every other edge of the face keeps clear of its boundary and lies
    /// outside it.
    Clear,
    /// Proved to hold one: an edge keeps clear of its boundary and lies inside it.
    Blocked,
    /// Neither proved within the bounds on the work: refused, as [`Holds::Blocked`] is.
    Undecided,
}

/// A face's rational parameter plane (the pin's `FacePlane`): a plane's own coordinates
/// along two unit directions in it, or a curved face's plane ([`FacePlane`]).
#[derive(Debug, Clone, Copy)]
pub(crate) enum Chart {
    /// A plane: the frame's origin and two unit directions in it.
    Flat {
        /// The origin.
        o: Vec3,
        /// The first direction: from the first spring end to the second, in the plane.
        e1: Vec3,
        /// The normal crossed with `e1`.
        e2: Vec3,
    },
    /// A cylinder, a cone or a sphere.
    Curved(FacePlane),
}

impl Chart {
    /// The plane of the face of surface `q` for a spring from `p` to `q_end` (the pin's
    /// `FacePlane::new`); `None` where a direction of the frame is zero.
    pub(crate) fn new(form: &Quadric, p: Point3, q: Point3) -> Option<Self> {
        let face = match *form {
            Quadric::Plane { o, n } => {
                let n = n.normalized()?.as_vec();
                let d = q - p;
                let e1 = (d - n * d.dot(n)).normalized()?.as_vec();
                return Some(Self::Flat {
                    o,
                    e1,
                    e2: n.cross(e1),
                });
            }
            Quadric::Round { o, z, r, k, .. } => CurvedFace::Round {
                origin: Point3::ORIGIN + o,
                axis: z,
                radius: r,
                slope: k,
            },
            Quadric::Sphere { o, r, .. } => CurvedFace::Sphere {
                centre: Point3::ORIGIN + o,
                radius: r,
            },
        };
        FacePlane::new(face, p, q).ok().map(Self::Curved)
    }

    /// The frame's origin, a quadric's radius at it and its slope (zero on a plane or a
    /// sphere).
    fn sizes(&self) -> (Vec3, f64, f64) {
        match *self {
            Self::Flat { o, .. } => (o, 0.0, 0.0),
            Self::Curved(p) => match p.face {
                CurvedFace::Round { radius, slope, .. } => (p.o, radius, slope),
                CurvedFace::Sphere { radius, .. } => (p.o, radius, 0.0),
            },
        }
    }

    /// Whether the plane's coordinates are of twice the degree of the face's (a cylinder or
    /// a cone).
    const fn doubled(&self) -> bool {
        matches!(
            self,
            Self::Curved(FacePlane {
                face: CurvedFace::Round { .. },
                ..
            })
        )
    }

    /// The homogeneous Bernstein coefficients in this plane of the rational Bezier curve on
    /// the face with homogeneous coefficients `net` (the pin's `FacePlane::net`): `(U1, U2,
    /// W)` on a plane, `(U1, U2, R W + U3)` on a sphere, `(U2 W, U3 D, D W)` on a cylinder or
    /// cone with `D = R W + slope U3 + U1`, U the coefficients' coordinates from the frame's
    /// origin (`x w - o w`) and W their weights. Exact (but for rounding) for a curve on the
    /// face. `None` where a weight of the result is not positive or a coordinate not finite
    /// (a curve through a sphere's pole or a quadric's opposite line, or one whose hull
    /// reaches past it).
    pub(crate) fn net(&self, net: &[Hom]) -> Option<Vec<Hom2>> {
        let (o, e1, e2, e3) = match *self {
            Self::Flat { o, e1, e2 } => (o, e1, e2, e1.cross(e2)),
            Self::Curved(p) => (p.o, p.e1, p.e2, p.e3),
        };
        let (_, radius, slope) = self.sizes();
        let (mut u1, mut u2, mut u3, mut w) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for h in net {
            let x = Vec3::new(h[0], h[1], h[2]) - o * h[3];
            u1.push(x.dot(e1));
            u2.push(x.dot(e2));
            u3.push(x.dot(e3));
            w.push(h[3]);
        }
        let (x, y, ww) = match *self {
            Self::Flat { .. } => (u1, u2, w),
            Self::Curved(FacePlane {
                face: CurvedFace::Sphere { .. },
                ..
            }) => {
                let den = w
                    .iter()
                    .zip(&u3)
                    .map(|(&wi, &zi)| radius * wi + zi)
                    .collect();
                (u1, u2, den)
            }
            Self::Curved(_) => {
                let d: Vec<f64> = w
                    .iter()
                    .zip(&u3)
                    .zip(&u1)
                    .map(|((&wi, &zi), &xi)| radius * wi + slope * zi + xi)
                    .collect();
                (mul(&u2, &w).ok()?, mul(&u3, &d).ok()?, mul(&d, &w).ok()?)
            }
        };
        let mut out = Vec::with_capacity(x.len());
        for ((&xi, &yi), &wi) in x.iter().zip(&y).zip(&ww) {
            if !(wi > 0.0) || !xi.is_finite() || !yi.is_finite() || !wi.is_finite() {
                return None;
            }
            out.push([xi, yi, wi]);
        }
        Some(out)
    }

    /// The point in this plane of the point `x` on the face ([`Chart::net`] of it); `None`
    /// on a sphere's pole or a quadric's opposite line, or where it is not finite.
    pub(crate) fn point(&self, x: Point3) -> Option<[f64; 2]> {
        let h = self.net(&[[x.x, x.y, x.z, 1.0]])?;
        let [px, py, pw] = *h.first()?;
        let out = [px / pw, py / pw];
        out.iter().all(|c| c.is_finite()).then_some(out)
    }
}

/// One side of a [`CornerPiece`]'s boundary: a curve over an interval, run one way.
#[derive(Debug, Clone)]
pub(crate) struct Side {
    /// The curve.
    curve: Curve,
    /// Its interval.
    over: Extent1d,
    /// Its rational Bezier pieces' homogeneous points in 3-D, in the side's order.
    space: Vec<Vec<Hom>>,
    /// The same pieces in the face's parameter plane ([`Chart::net`]), each with the rounding
    /// bound of its Euclidean points ([`CornerPiece::map_rounding`]).
    plane: Vec<(Vec<Hom2>, f64)>,
    /// What its construction may put it off the curve it stands for: added to the gap it
    /// keeps from other edges.
    off: f64,
    /// The spring curve (condition 1 checks it against the face's other edges).
    spring: bool,
}

impl Side {
    /// Its first point and its last, in its order.
    fn ends(&self) -> Option<(Point3, Point3)> {
        let first = self.space.first()?.first()?;
        let last = self.space.last()?.last()?;
        Some((euclid3(first), euclid3(last)))
    }
}

/// Another edge of a piece's face, as [`CornerPiece::decide`] takes it.
#[derive(Debug, Clone)]
pub(crate) struct OtherEdge {
    /// Its curve.
    pub curve: Curve,
    /// Its interval.
    pub over: Extent1d,
    /// The gap it must keep from the piece's boundary: the corner's tolerance and its own.
    pub gap: f64,
    /// Points on it, any of which (the first the plane maps) its winding number is taken at.
    pub points: Vec<Point3>,
}

/// The piece a setback corner takes out of one of its faces (module docs): its boundary as a
/// chain of sides that closes.
#[derive(Debug, Clone)]
pub(crate) struct CornerPiece {
    /// The face's parameter plane.
    chart: Chart,
    /// The boundary's sides in order round it.
    sides: Vec<Side>,
}

impl CornerPiece {
    /// A piece in `chart` with no sides yet.
    pub(crate) const fn new(chart: Chart) -> Self {
        Self {
            chart,
            sides: Vec::new(),
        }
    }

    /// Adds `curve` over `over` as a side, from its end to its start where `backward`;
    /// `false` (nothing added) where its NURBS form is not made or the plane does not map it
    /// ([`CornerPiece::push_pieces`]).
    pub(crate) fn push_curve(
        &mut self,
        curve: &Curve,
        over: Extent1d,
        backward: bool,
        off: f64,
        spring: bool,
    ) -> bool {
        let Ok(form) = curve.nurbs_form(over) else {
            return false;
        };
        let Some(mut space) = bezier_pieces(&form.curve) else {
            return false;
        };
        if backward {
            space.reverse();
            for piece in &mut space {
                piece.reverse();
            }
        }
        self.push_pieces(curve.clone(), over, space, off, spring)
    }

    /// Adds the rational Bezier `net` over `[0, 1]` as a side ([`section_trace`]'s).
    pub(crate) fn push_net(&mut self, net: Vec<Hom>, off: f64) -> bool {
        let Some(curve) = bezier_curve(&net) else {
            return false;
        };
        let Some(unit) = Extent1d::new(0.0, 1.0) else {
            return false;
        };
        self.push_pieces(curve, unit, vec![net], off, false)
    }

    /// Adds the side of `curve` over `over` with the Bezier pieces `space`; `false` where a
    /// point or weight is not finite and positive, or the plane does not map a piece.
    fn push_pieces(
        &mut self,
        curve: Curve,
        over: Extent1d,
        space: Vec<Vec<Hom>>,
        off: f64,
        spring: bool,
    ) -> bool {
        let mut plane = Vec::with_capacity(space.len());
        for piece in &space {
            let fine = piece.len() >= 2
                && piece
                    .iter()
                    .all(|h| h.iter().all(|c| c.is_finite()) && h[3] > 0.0);
            if !fine {
                return false;
            }
            let Some(mapped) = self.chart.net(piece) else {
                return false;
            };
            let rounding = self.map_rounding(piece, &mapped);
            plane.push((mapped, rounding));
        }
        if space.is_empty() {
            return false;
        }
        self.sides.push(Side {
            curve,
            over,
            space,
            plane,
            off,
            spring,
        });
        true
    }

    /// The rounding bound of the Euclidean points of `plane`, the chart's net of `space`
    /// ([`Chart::net`]), after the halvings [`winding`] may make: `3 gamma(ops + 2)` of the
    /// map's terms' size (the 3-D points' coordinates and the frame's origin, the radius, and
    /// the slope's share) times one more than the plane points' size, over the least plane
    /// weight per 3-D weight, `ops` the map's (at most 32 and four per 3-D point) and the
    /// halvings' ([`DEPTH`] times the plane degree). Infinite where a weight is not positive.
    fn map_rounding(&self, space: &[Hom], plane: &[Hom2]) -> f64 {
        let (o, radius, slope) = self.chart.sizes();
        let o = o.x.abs().max(o.y.abs()).max(o.z.abs());
        let (mut size, mut w_max) = (0.0f64, 0.0f64);
        for h in space {
            let most = h[0].abs().max(h[1].abs()).max(h[2].abs());
            size = size.max(most / h[3]);
            w_max = w_max.max(h[3]);
        }
        let size = (size + o + radius.abs()) * (1.0 + slope.abs());
        let (mut reach, mut w_min) = (0.0f64, f64::INFINITY);
        for h in plane {
            reach = reach.max((h[0] / h[2]).abs()).max((h[1] / h[2]).abs());
            w_min = w_min.min(h[2]);
        }
        let per = if self.chart.doubled() {
            w_max * w_max
        } else {
            w_max
        };
        let ops = 32 + 4 * space.len() + DEPTH * plane.len().saturating_sub(1);
        let shrink = 1.0 - gamma(ops);
        let least = w_min / per;
        if !(least > 0.0 && shrink > 0.0 && reach.is_finite()) {
            return f64::INFINITY;
        }
        3.0 * gamma(ops + 2) * size * (1.0 + reach) / (least * shrink)
    }

    /// Whether the piece holds another edge of its face, of `others` (module docs).
    ///
    /// # Errors
    ///
    /// [`Stopped`] when `stop` is set.
    pub(crate) fn decide(&self, others: &[OtherEdge], stop: &Stop) -> Result<Holds, Stopped> {
        if self.sides.is_empty() {
            return Ok(Holds::Undecided);
        }
        let n = self.sides.len();
        for other in others {
            // (a): clear of every side but the spring
            for side in self.sides.iter().filter(|s| !s.spring) {
                let gap = other.gap + side.off;
                if !(gap >= 0.0) || !apart(&side.curve, side.over, other, gap, stop)? {
                    return Ok(Holds::Undecided);
                }
            }
            // (a) also on the straight pieces that close the gaps between one side's end and
            // the next one's start: each is `winding`'s closing piece, so it must keep clear
            // too, by the gap and its length
            for (i, side) in self.sides.iter().enumerate() {
                let Some(next) = self.sides.get((i + 1) % n) else {
                    return Ok(Holds::Undecided);
                };
                let (Some((_, a)), Some((b, _))) = (side.ends(), next.ends()) else {
                    return Ok(Holds::Undecided);
                };
                if a == b {
                    continue;
                }
                // a degree-1 Bezier: the gap may be shorter than a line's least direction
                let ends = [[a.x, a.y, a.z, 1.0], [b.x, b.y, b.z, 1.0]];
                let (Some(closing), Some(unit)) = (bezier_curve(&ends), Extent1d::new(0.0, 1.0))
                else {
                    return Ok(Holds::Undecided);
                };
                let gap = other.gap + side.off.max(next.off) + (b - a).length();
                if !(gap >= 0.0) || !apart(&closing, unit, other, gap, stop)? {
                    return Ok(Holds::Undecided);
                }
            }
            // (b): inside or outside, at one point
            let Some((x, z)) = other
                .points
                .iter()
                .find_map(|&x| self.chart.point(x).map(|z| (x, z)))
            else {
                return Ok(Holds::Undecided);
            };
            let z_off = self.map_rounding(&[[x.x, x.y, x.z, 1.0]], &[[z[0], z[1], 1.0]]);
            match winding(&self.sides, z, z_off, stop)? {
                Some(false) => {}
                Some(true) => return Ok(Holds::Blocked),
                None => return Ok(Holds::Undecided),
            }
        }
        Ok(Holds::Clear)
    }
}

/// Whether `curve` over `over` is proved `gap` apart from `other`.
fn apart(
    curve: &Curve,
    over: Extent1d,
    other: &OtherEdge,
    gap: f64,
    stop: &Stop,
) -> Result<bool, Stopped> {
    match curve.proved_apart(over, &other.curve, other.over, Length::from_mm(gap), stop) {
        Ok(apart) => Ok(apart),
        Err(_) if stop.is_set() => Err(Stopped),
        Err(_) => Ok(false),
    }
}

/// The Euclidean point of a homogeneous one.
fn euclid3(h: &Hom) -> Point3 {
    Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3])
}

/// The rational Bezier pieces of `curve` (clamped), its homogeneous points cut at every
/// interior knot; `None` where a knot is not inserted.
fn bezier_pieces(curve: &NurbsCurve<3>) -> Option<Vec<Vec<Hom>>> {
    let p = curve.degree();
    let mut cut = curve.clone();
    let domain = curve.domain();
    let mut knots: Vec<f64> = curve
        .knots()
        .iter()
        .copied()
        .filter(|&u| u > domain.min() && u < domain.max())
        .collect();
    knots.dedup();
    for u in knots {
        let m = cut.knot_vector().multiplicity(u);
        if m < p {
            cut = cut.insert_knot(u, p - m).ok()?;
        }
    }
    let hom: Vec<Hom> = match cut.weights() {
        Some(w) => cut
            .points()
            .iter()
            .zip(w)
            .map(|(&[x, y, z], &wi)| [x * wi, y * wi, z * wi, wi])
            .collect(),
        None => cut
            .points()
            .iter()
            .map(|&[x, y, z]| [x, y, z, 1.0])
            .collect(),
    };
    if p == 0 || !(hom.len() - 1).is_multiple_of(p) {
        return None;
    }
    Some(
        (0..(hom.len() - 1) / p)
            .filter_map(|j| hom.get(j * p..=j * p + p).map(<[Hom]>::to_vec))
            .collect(),
    )
}

/// The rational Bezier of homogeneous points `net` over `[0, 1]` as a curve.
fn bezier_curve(net: &[Hom]) -> Option<Curve> {
    let degree = net.len().checked_sub(1)?;
    let mut knots = vec![0.0; degree + 1];
    knots.resize(2 * (degree + 1), 1.0);
    let knots = KnotVector::new(degree, knots).ok()?;
    let points = net
        .iter()
        .map(|h| [h[0] / h[3], h[1] / h[3], h[2] / h[3]])
        .collect();
    let weights = net.iter().map(|h| h[3]).collect();
    let curve = NurbsCurve::new(knots, points, Some(weights)).ok()?;
    Some(Curve::Nurbs(Arc::new(curve)))
}

/// The rounding bound of a 3-D homogeneous point set's Euclidean points after `ops` more
/// operations: `3 gamma(ops + 2)` of its largest homogeneous coordinate over its least weight.
/// Infinite where a weight is not positive.
fn rounding(points: &[Hom], ops: usize) -> f64 {
    let (mut most, mut w_min) = (0.0f64, f64::INFINITY);
    for h in points {
        most = most.max(h[0].abs()).max(h[1].abs()).max(h[2].abs());
        w_min = w_min.min(h[3]);
    }
    let shrink = 1.0 - gamma(ops);
    if !(w_min > 0.0 && shrink > 0.0) {
        return f64::INFINITY;
    }
    3.0 * gamma(ops + 2) * most / (w_min * shrink)
}

/// The pin's `EFF_ZERO`.
const EFF_ZERO: f64 = 1e-12;

/// The root in `(0, 1)` of `a l^2 + b l + c`, where there is exactly one.
fn root_in_unit(a: f64, b: f64, c: f64) -> Option<f64> {
    let inside = |l: f64| l > 0.0 && l < 1.0;
    let roots: Vec<f64> = if a.abs() <= EFF_ZERO * (b.abs() + c.abs()) {
        if b == 0.0 { Vec::new() } else { vec![-c / b] }
    } else {
        let disc = b * b - 4.0 * a * c;
        if disc.is_nan() || disc < 0.0 {
            return None;
        }
        let q = -0.5 * (b + b.signum() * sqrt(disc));
        if q == 0.0 {
            vec![0.0]
        } else {
            vec![q / a, c / q]
        }
    };
    let mut found = roots.into_iter().filter(|&l| inside(l));
    let first = found.next()?;
    if found.next().is_some() {
        return None;
    }
    Some(first)
}

/// Where the line `x + l d` crosses the quadric `form`, for `l` in `(0, 1)`: a root of its
/// implicit equation (the sphere's `|u|^2 - R^2`, the cylinder's or cone's `rho^2 - (R +
/// slope h)^2` on the nappe where `R + slope h > 0`). `None` on a plane, or where there is not
/// exactly one such root.
fn shoulder(form: &Quadric, x: Vec3, d: Vec3) -> Option<f64> {
    match *form {
        Quadric::Plane { .. } => None,
        Quadric::Sphere { o, r, .. } => {
            let a = x - o;
            root_in_unit(d.dot(d), 2.0 * a.dot(d), a.dot(a) - r * r)
        }
        Quadric::Round { o, z, r, k, .. } => {
            let a = x - o;
            let (ha, hd) = (a.dot(z), d.dot(z));
            let (ap, dp) = (a - z * ha, d - z * hd);
            let rho = r + k * ha;
            let l = root_in_unit(
                dp.dot(dp) - k * k * hd * hd,
                2.0 * (ap.dot(dp) - k * rho * hd),
                ap.dot(ap) - rho * rho,
            )?;
            (r + k * (ha + l * hd) > 0.0).then_some(l)
        }
    }
}

/// The trace on the face of surface `form` of the plane through `e` square to `normal` (an end
/// section's plane, square to its edge at its setback point `e`) from `e` to `s` (the round's
/// rail end on the face, in that plane): a plane section of the face, as a rational Bezier
/// with positive weights, and what it may be off the trace past rounding (the pin's
/// `section_trace`). The conic through `e` and `s` tangent there to the section (the plane's
/// normal crossed with the face's) meeting at `m`, its weight from the point where the line
/// from the chord's middle to `m` meets the face (the conic's shoulder, `(mid + w m) / (1 +
/// w)`): exact on any quadric. A straight segment where each end lies within a thousandth of
/// `tol` of the other's tangent line (a plane, or a quadric's ruling: the conic then strays
/// from its chord by no more, the second value). `None` where `e` and `s` coincide, a tangent
/// is not defined, the tangents run parallel without the chord along them or the shoulder is
/// not found.
pub(crate) fn section_trace(
    form: &Quadric,
    normal: Vec3,
    e: Point3,
    s: Point3,
    tol: f64,
) -> Option<(Vec<Hom>, f64)> {
    let n = normal.normalized()?.as_vec();
    let chord = s - e;
    if !(chord.length() > 0.0) {
        return None;
    }
    let (ev, sv) = (e - Point3::ORIGIN, s - Point3::ORIGIN);
    let te = n.cross(form.normal(ev)?).normalized()?.as_vec();
    let ts = n.cross(form.normal(sv)?).normalized()?.as_vec();
    let (off_e, off_s) = (chord.cross(te).length(), chord.cross(ts).length());
    let delta = 1.0e-3 * tol;
    let hom = |p: Point3, w: f64| [p.x * w, p.y * w, p.z * w, w];
    if off_e <= delta && off_s <= delta {
        let net = vec![hom(e, 1.0), hom(s, 1.0)];
        let off = rounding(&net, 8) + off_e.max(off_s);
        return Some((net, off));
    }
    let c = te.cross(ts);
    let cc = c.dot(c);
    if !(cc > EFF_ZERO) {
        return None;
    }
    let alpha = chord.cross(ts).dot(c) / cc;
    let m = e + te * alpha;
    let mid = Point3::ORIGIN + (ev + sv) * 0.5;
    let l = shoulder(form, mid - Point3::ORIGIN, m - mid)?;
    let w = l / (1.0 - l);
    if !(w > 0.0 && w.is_finite()) {
        return None;
    }
    let net = vec![hom(e, 1.0), hom(m, w), hom(s, 1.0)];
    // the tangents' crossing and the shoulder's weight, a few dozen operations from e, s and
    // the face (the conic moves with them by their rounding)
    let off = rounding(&net, 64);
    Some((net, off))
}

/// A boundary piece on [`winding`]'s stack: its homogeneous plane points, how many more
/// times it may be halved, and the rounding bound of its Euclidean points.
struct Arc2 {
    points: Vec<Hom2>,
    depth: usize,
    rounding: f64,
}

/// Whether the winding number about the plane point `z` (its rounding `z_off`) of the closed
/// chain of `sides` is not zero (module docs, (b)), the gaps between consecutive sides' ends
/// closed by straight pieces. `None` where it is not proved within [`DEPTH`] halvings of a
/// piece and [`PAIRS`] pieces, or the sum is not within a quarter turn of a whole number of
/// turns.
fn winding(sides: &[Side], z: [f64; 2], z_off: f64, stop: &Stop) -> Result<Option<bool>, Stopped> {
    let euclid = |h: &Hom2| [h[0] / h[2], h[1] / h[2]];
    let mut stack: Vec<Arc2> = Vec::new();
    let mut ends: Vec<([f64; 2], [f64; 2], f64)> = Vec::new();
    for side in sides {
        let (Some((first, r0)), Some((last, r1))) = (side.plane.first(), side.plane.last()) else {
            return Ok(None);
        };
        let (Some(a), Some(b)) = (first.first(), last.last()) else {
            return Ok(None);
        };
        ends.push((euclid(a), euclid(b), r0.max(*r1)));
        for (points, rounding) in &side.plane {
            stack.push(Arc2 {
                points: points.clone(),
                depth: DEPTH,
                rounding: *rounding,
            });
        }
    }
    // the closing pieces between one side's end and the next one's start
    for (i, &(_, end, r)) in ends.iter().enumerate() {
        let Some(&(start, _, rn)) = ends.get((i + 1) % ends.len()) else {
            return Ok(None);
        };
        if end != start {
            stack.push(Arc2 {
                points: vec![[end[0], end[1], 1.0], [start[0], start[1], 1.0]],
                depth: DEPTH,
                rounding: r.max(rn),
            });
        }
    }
    let mut turn = 0.0f64;
    let mut tried = 0;
    while let Some(arc) = stack.pop() {
        stop.check()?;
        tried += 1;
        if tried > PAIRS {
            return Ok(None);
        }
        let mut pts = Vec::with_capacity(arc.points.len());
        for h in &arc.points {
            if !(h[2] > 0.0) {
                return Ok(None);
            }
            pts.push(euclid(h));
        }
        let (Some(&a), Some(&b)) = (pts.first(), pts.last()) else {
            return Ok(None);
        };
        // a direction from z the whole hull lies ahead of, by more than the rounding
        let rel = |p: [f64; 2]| [p[0] - z[0], p[1] - z[1]];
        let (ra, rb) = (rel(a), rel(b));
        let u = [ra[0] + rb[0], ra[1] + rb[1]];
        let u1 = u[0].abs() + u[1].abs();
        let ahead = u1 > 0.0
            && pts.iter().all(|&p| {
                let r = rel(p);
                let size = p[0].abs().max(p[1].abs()) + z[0].abs().max(z[1].abs());
                let margin = (arc.rounding + z_off + gamma(4) * 2.0 * size) * u1;
                u[0] * r[0] + u[1] * r[1] > margin
            });
        if ahead {
            turn += fmath::atan2(ra[0] * rb[1] - ra[1] * rb[0], ra[0] * rb[0] + ra[1] * rb[1]);
            continue;
        }
        if arc.depth == 0 {
            return Ok(None);
        }
        let Ok((left, right)) = split(&arc.points, 0.5) else {
            return Ok(None);
        };
        for half in [right, left] {
            stack.push(Arc2 {
                points: half,
                depth: arc.depth - 1,
                rounding: arc.rounding,
            });
        }
    }
    let turns = turn / core::f64::consts::TAU;
    let whole = turns.round();
    if !((turns - whole).abs() < 0.25) {
        return Ok(None);
    }
    Ok(Some(whole != 0.0))
}

#[cfg(test)]
mod tests;
