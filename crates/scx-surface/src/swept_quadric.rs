// Written for solidcorex. Apache-2.0.
//! A revolution or a linear extrusion of a curve as the surface the kernel holds it as
//! ([`revolved`], [`extruded`]): the plane, cylinder, cone, sphere or torus a line or a circle
//! sweeps, recognised in closed form with its deviation proved; every other generator the
//! procedural [`Revolution`] or the exact NURBS form of the [`Extrusion`]. The one home of
//! this recognition: the STEP reader's `SURFACE_OF_REVOLUTION` and
//! `SURFACE_OF_LINEAR_EXTRUSION`, and a SolidCraft record's placed revolution (the pin
//! SolidCraft's `smlib` import `analytic`), both read their surfaces here.
//!
//! By ISO 10303-42's definitions:
//!
//! - revolution, `S(u, v) = C + r cos u + (r . V) V (1 - cos u) + (V x r) sin u` with
//!   `r = G(v) - C`, `u` the angle right-handed about the unit axis `V`, `v` the swept curve's
//!   parameter, normal along `S_u x S_v = (V x r) x G'`;
//! - extrusion, `S(u, v) = G(u) + v A`, `A` the extrusion vector, normal along `G' x A`.
//!
//! A generator a quadric sweeps is that quadric, its normal turned to the standard's: a line
//! along the axis gives a cylinder, square to it a plane, any other line a hyperboloid that is
//! the cone through the axis's nearest point within its throat radius; a circle centred within
//! the allowance of the axis a sphere, one in a plane through the axis a torus. An extruded
//! line is a plane, a circle or an ellipse whose section square to the vector is a circle
//! within the allowance a cylinder. A rational spline that is exactly a circle
//! ([`spline_circle`]) sweeps what that circle sweeps, its bound added. Each is a recognition,
//! with the deviation proved here: zero, or the bound named at its arm. Every other revolution
//! (of a NURBS curve or polyline, a conic that sweeps no quadric, a skew line) is the
//! procedural [`Revolution`], the one implementation, axis kept, as the pin's placed
//! revolution (`topology::swept::revolution_of`, `revolved`). Every other extrusion is the
//! exact NURBS form of the procedural [`Extrusion`], its net by rule (the same points at the
//! same `(u, v)`), as the pin's exact spline (`extrusion`, `extruded`). Where the surface is
//! unbounded along a direction (an extrusion's vector, a skew line's run) it is made over the
//! piece the face needs, from `reach`, a box certified to hold the face (its edges'
//! enclosures); with no box it is [`SweptError::Unbounded`], as is every surface that is no
//! quadric: a caller that cannot place a procedural face keeps its own form.

use core::f64::consts::TAU;
use core::fmt;
use std::sync::Arc;

use scx_curve::{Boosts, Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::Clamp;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;

use crate::spline_circle::{SplineCircle, spline_circle};
use crate::{
    Cone, Cylinder, Definition, Extrusion, Plane, Procedural, ProceduralError, Revolution, Sphere,
    Surface, SurfaceError, Torus,
};

/// Why a swept surface is not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SweptError {
    /// No quadric, and the surface needs the box the face lies in (`reach`), which the caller
    /// did not give: a caller that cannot place a procedural face keeps its own form.
    Unbounded,
    /// An axis, vector or generator direction of no length, or a point not finite.
    Placement,
    /// The generator's curve refuses a form (a parabola's NURBS form, a hyperbola's pieces).
    Curve(CurveError),
    /// The surface's constructor refuses its numbers, or its inversion did not finish.
    Surface(SurfaceError),
}

impl SweptError {
    /// The error's kind.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Unbounded => ErrorKind::Unsupported,
            Self::Placement => ErrorKind::Refused,
            Self::Curve(e) => e.kind(),
            Self::Surface(e) => e.kind(),
        }
    }

    /// The error's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::Unbounded => "swept_unbounded",
            Self::Placement => "swept_placement",
            Self::Curve(e) => e.name(),
            Self::Surface(e) => e.name(),
        }
    }
}

impl fmt::Display for SweptError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unbounded => {
                f.write_str("the swept surface is no quadric and has no box to be made over")
            }
            Self::Placement => {
                f.write_str("the swept surface's axis, vector or curve has no direction")
            }
            Self::Curve(e) => write!(f, "{e}"),
            Self::Surface(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for SweptError {}

/// The swept curve as an analytic curve that runs the way the surface's `v` (a revolution's)
/// or `u` (an extrusion's) runs, the parameter of the middle of the piece the face uses where
/// the caller knows it, and that piece's parameters (low first).
#[derive(Debug, Clone)]
pub struct SweptCurve {
    /// The curve.
    pub curve: Curve,
    /// The middle of the piece used: the side of the axis and the normal are read there.
    pub mid: Option<f64>,
    /// The piece used (low, high): an open conic is swept over it alone.
    pub ends: Option<(f64, f64)>,
}

/// A swept surface and, where it is a recognised kind, the proved bound of its distance from
/// the swept surface (zero when exact); `None` for the exact swept surface itself.
pub type Swept = (Surface, Option<Length>);

type Made = Result<Swept, SweptError>;

/// What a recognition reads: the allowance (mm), and the budget and stop of its proofs.
struct Rec<'a> {
    acc: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

fn refused(e: ProceduralError) -> SweptError {
    SweptError::Surface(SurfaceError::Procedural(e))
}

/// A frame's reference direction for an axis `z`: world `x`, or `y` where `z` is along `x`.
fn default_ref(z: Vec3) -> Vec3 {
    if z.cross(Vec3::X).normalized().is_some() {
        Vec3::X
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    }
}

/// The surface the generator `g` sweeps turning about the axis through `origin` along `axis`
/// (any length), ISO 10303-42's `SURFACE_OF_REVOLUTION`: the quadric it is where it is one
/// within `allowance` (the bound proved, the standard's normal), else the procedural
/// [`Revolution`]: a NURBS or conic generator's whole turn; a skew line's or an open conic's
/// over the piece the box `reach` (certified to hold the face, its points `corners`) needs.
/// A rational spline that is exactly a circle sweeps what that circle does, where that is a
/// quadric.
///
/// # Errors
///
/// [`SweptError::Unbounded`] for a surface that is no quadric with `reach` `None`;
/// [`SweptError::Placement`] for an axis of no direction or an origin not finite; the
/// [`Revolution`]'s and the quadrics' refusals (a generator on the axis, a conic in a plane
/// square to it) as [`SweptError::Surface`].
pub fn revolved(
    g: &SweptCurve,
    origin: Point3,
    axis: Vec3,
    allowance: Length,
    reach: Option<&Extent3d>,
    corners: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Made {
    let v = axis.normalized().ok_or(SweptError::Placement)?.as_vec();
    if !origin.is_finite() {
        return Err(SweptError::Placement);
    }
    let rec = &mut Rec {
        acc: allowance.mm(),
        budget,
        stop,
    };
    // A rational spline that is exactly a circle sweeps what that circle sweeps, where that is
    // a quadric (the pin's `canonical`, PF1123); otherwise the spline is swept as written.
    if let Some((k, bound)) = circle_generator(g, rec)
        && let Ok(made) = revolve(&k, origin, v, rec, None, &[])
    {
        return Ok(with_bound(made, bound));
    }
    revolve(g, origin, v, rec, reach, corners)
}

/// The surface the generator `g` sweeps along the vector `a` (mm), ISO 10303-42's
/// `SURFACE_OF_LINEAR_EXTRUSION`: a line's plane, a conic's cylinder where its section is a
/// circle within `allowance`, else the exact NURBS form of the [`Extrusion`] over the piece of
/// `v` the box `reach` (certified to hold the face) needs.
///
/// # Errors
///
/// [`SweptError::Unbounded`] for a surface that is no quadric with `reach` `None`;
/// [`SweptError::Placement`] for a vector of no length or not finite; the [`Extrusion`]'s and
/// the quadrics' refusals as [`SweptError::Surface`] (a generator along the vector, a conic
/// whose plane holds it).
pub fn extruded(
    g: &SweptCurve,
    a: Vec3,
    allowance: Length,
    reach: Option<&Extent3d>,
    budget: &mut Budget,
    stop: &Stop,
) -> Made {
    if !a.is_finite() {
        return Err(SweptError::Placement);
    }
    let ah = a.normalized().ok_or(SweptError::Placement)?.as_vec();
    let rec = &mut Rec {
        acc: allowance.mm(),
        budget,
        stop,
    };
    // As in [`revolved`]: a spline that is exactly a circle extrudes as that circle where that
    // is a cylinder (the pin's `canonical`, PF1123).
    if let Some((k, bound)) = circle_generator(g, rec)
        && let Ok(made) = extrude(&k, a, ah, rec, None)
    {
        return Ok(with_bound(made, bound));
    }
    extrude(g, a, ah, rec, reach)
}

/// A direction this close to parallel or square (as the sine or cosine of the angle) is taken
/// as exactly so: rounding of the written numbers, not a shape.
const FLAT: f64 = 16.0 * f64::EPSILON;

/// A sample's normal shorter than this fraction of its factors' product does not point.
const POINTS: f64 = 1e-6;

/// `d`, or 0 where it is within rounding of `scale` (a bound that rounding alone keeps
/// from 0 must not stop an exact surface counting as exact, as an offset of it needs).
fn snapped(d: f64, scale: f64) -> f64 {
    if d <= FLAT * scale { 0.0 } else { d }
}

/// The conic's frame and its two semi-axis vectors (the second signed by its sense).
fn conic(c: &Curve) -> Option<(Frame, Vec3, Vec3)> {
    match c {
        Curve::Circle(k) => {
            let (f, r) = (*k.frame(), k.radius().mm());
            Some((
                f,
                f.x().as_vec() * r,
                f.y().as_vec() * (r * k.sense().sign()),
            ))
        }
        Curve::Ellipse(e) => {
            let f = *e.frame();
            let b = e.semi_y().mm() * e.sense().sign();
            Some((f, f.x().as_vec() * e.semi_x().mm(), f.y().as_vec() * b))
        }
        _ => None,
    }
}

/// An open conic's terms along its frame's `x` and `y`: `f t^2` and `k t` for a parabola
/// (`k = 2 f`, signed by its sense), `a cosh t` and `b sinh t` for a hyperbola (`b` signed).
#[derive(Clone, Copy)]
enum Open {
    Parabola { f: f64, k: f64 },
    Hyperbola { a: f64, b: f64 },
}

/// Most parameter step of one rational quadratic hyperbola piece: its middle weight
/// `cosh(step / 2)` stays near 1 (the pin's `HYPERBOLA_STEP`, `topology::swept`).
const HYPERBOLA_STEP: f64 = 1.0;

/// The parameters the pin probes an untrimmed profile at for its side of the axis
/// (`revolution_of`).
const PROBES: [f64; 8] = [-1.0, 0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0];

/// Most hyperbola pieces (the pin's `MAX_PIECES`): a longer profile is refused.
const MAX_PIECES: u32 = 64;

/// `asinh x`, `ln(|x| + sqrt(x^2 + 1))` signed.
fn asinh(x: f64) -> f64 {
    let m = x.abs();
    let r = fmath::ln(m + fmath::hypot(m, 1.0));
    if x < 0.0 { -r } else { r }
}

/// `acosh y` for `y >= 1`, `ln(y + sqrt(y^2 - 1))`.
fn acosh(y: f64) -> f64 {
    fmath::ln(y + ((y - 1.0) * (y + 1.0)).max(0.0).sqrt())
}

impl Open {
    /// The terms at `t`.
    fn terms(self, t: f64) -> (f64, f64) {
        match self {
            Self::Parabola { f, k } => (f * (t * t), k * t),
            Self::Hyperbola { a, b } => {
                let (sh, ch) = fmath::sinh_cosh(t);
                (a * ch, b * sh)
            }
        }
    }

    /// The parameter where the `y` term is `y`: the term is monotone in `t`, so this is the
    /// parameter of the curve's one point at that `y` (the pin's `planar_param`).
    fn param(self, y: f64) -> Option<f64> {
        let t = match self {
            Self::Parabola { k, .. } => y / k,
            Self::Hyperbola { b, .. } => asinh(y / b),
        };
        t.is_finite().then_some(t)
    }

    /// The parameters within `|t| <= T` of every point of the curve within `r` of its frame's
    /// origin: each term alone is at most `r` there.
    fn within(self, r: f64) -> Option<f64> {
        let t = match self {
            Self::Parabola { f, k } => (r / f).sqrt().min(r / k.abs()),
            Self::Hyperbola { a, b } => {
                if r < a {
                    return None;
                }
                acosh(r / a).min(asinh(r / b.abs()))
            }
        };
        t.is_finite().then_some(t)
    }

    /// The real roots, ascending, of `c + p X(t) + q Y(t)` (`X`, `Y` the terms): for a
    /// parabola a quadratic in `t`, for a hyperbola one in `e^t`.
    fn roots(self, c: f64, p: f64, q: f64) -> Vec<f64> {
        let mut out = match self {
            Self::Parabola { f, k } => quadratic(p * f, q * k, c),
            Self::Hyperbola { a, b } => {
                let (pa, qb) = (p * a, q * b);
                quadratic(0.5 * (pa + qb), c, 0.5 * (pa - qb))
                    .into_iter()
                    .filter(|&z| z > 0.0)
                    .map(fmath::ln)
                    .collect()
            }
        };
        out.retain(|t| t.is_finite());
        out.sort_by(f64::total_cmp);
        out
    }
}

/// The real roots of `a x^2 + b x + c` (a linear one where `a` is 0), each from the form
/// that does not cancel.
fn quadratic(a: f64, b: f64, c: f64) -> Vec<f64> {
    if a == 0.0 {
        return if b == 0.0 { Vec::new() } else { vec![-c / b] };
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return Vec::new();
    }
    let q = -0.5 * (b + disc.sqrt().copysign(b));
    if q == 0.0 {
        return vec![0.0];
    }
    vec![q / a, c / q]
}

/// The frame and terms of a parabola or a hyperbola.
fn open(c: &Curve) -> Option<(Frame, Open)> {
    match c {
        Curve::Parabola(p) => {
            let f = p.focal().mm();
            Some((
                *p.frame(),
                Open::Parabola {
                    f,
                    k: 2.0 * f * p.sense().sign(),
                },
            ))
        }
        Curve::Hyperbola(h) => Some((
            *h.frame(),
            Open::Hyperbola {
                a: h.semi_x().mm(),
                b: h.semi_y().mm() * h.sense().sign(),
            },
        )),
        _ => None,
    }
}

/// An open conic over `range` as one exact NURBS curve (the pin's `bounded` of a parabola
/// or hyperbola profile): a parabola its quadratic Bezier on its own parameter (the pin's
/// `parabola_spline`), a hyperbola rational quadratic pieces of at most [`HYPERBOLA_STEP`]
/// each, knots at their ends' parameters (`hyperbola_spline`), each piece the curve's own
/// form ([`Boosts::spline`]). A hyperbola of more than [`MAX_PIECES`] pieces is refused,
/// as the pin's is.
fn open_nurbs(c: &Curve, range: Extent1d) -> Result<Curve, SweptError> {
    let bad = || {
        refused(ProceduralError::Range {
            min: range.min(),
            max: range.max(),
        })
    };
    match c {
        Curve::Parabola(_) => c
            .nurbs_form(range)
            .map(|f| Curve::Nurbs(f.curve))
            .map_err(SweptError::Curve),
        Curve::Hyperbola(h) => {
            let pieces = Boosts::covering(range, HYPERBOLA_STEP, MAX_PIECES).ok_or_else(bad)?;
            let n = pieces.spline(h).map_err(SweptError::Curve)?;
            Ok(Curve::Nurbs(Arc::new(n)))
        }
        _ => Err(bad()),
    }
}

/// The eight corners of `bx`.
fn corners_of(bx: &Extent3d) -> [Point3; 8] {
    let (lo, hi) = (bx.min(), bx.max());
    core::array::from_fn(|i| {
        Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        )
    })
}

/// The range an open conic generator `g` is swept over: the file's trimmed piece where it
/// trims it (the pin's `trimmed_range`), else the parameters `t0..t1` the face can need.
fn open_range(g: &SweptCurve, t0: f64, t1: f64) -> Result<Extent1d, SweptError> {
    let (lo, hi) = g.ends.unwrap_or_else(|| (t0.min(t1), t0.max(t1)));
    Extent1d::new(lo, hi).ok_or_else(|| refused(ProceduralError::Range { min: lo, max: hi }))
}

/// The parameters of an open conic generator `g` that an extrusion along `a` needs for a
/// face in the box `bx`: each point of the face slides along `a` onto the conic's plane
/// (the pin's `extrusion`, `onto`), and the slide is affine, so the face's points land within
/// the `y` range of the box's corners'; `y` is monotone in the parameter ([`Open::param`]).
fn open_extruded(
    g: &SweptCurve,
    f: &Frame,
    o: Open,
    a: Vec3,
    bx: &Extent3d,
) -> Result<Extent1d, SweptError> {
    if g.ends.is_some() {
        return open_range(g, 0.0, 0.0);
    }
    let n = f.z().as_vec();
    let an = a.dot(n);
    if an.abs() <= FLAT * a.length() {
        return Err(refused(ProceduralError::Flat));
    }
    let y = f.y().as_vec();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in corners_of(bx) {
        let w = p - f.origin();
        let at = (w - a * (w.dot(n) / an)).dot(y);
        (lo, hi) = (lo.min(at), hi.max(at));
    }
    let ends = o.param(lo).zip(o.param(hi));
    let (t0, t1) = ends.ok_or_else(|| refused(ProceduralError::NotFinite))?;
    open_range(g, t0, t1)
}

/// The parameters of an open conic generator `g` that a revolution about the axis through
/// `c` along unit `v` needs for a face in the box `bx` with points `corners`, as the pin's
/// `revolution_of` bounds it: the trimmed piece where the file trims it; else every
/// parameter whose point turns into the box (a turn keeps the distance from `c`, so within
/// the box's farthest corner's; [`Open::within`]), cut where the generator crosses the
/// plane through the axis square to its side `e` (the pin's `crossing`: beyond it the
/// surface folds back over itself). The side is the one the face is on: the radial
/// direction of the generator's point where the face's corner farthest from the axis turns
/// onto it (the pin's `param`, on whichever side of the axis the generator lands nearer,
/// the first probe's side on a tie), or with no corner, of the farthest of the pin's probes.
fn open_revolved(
    g: &SweptCurve,
    f: &Frame,
    o: Open,
    (c, v): (Point3, Vec3),
    bx: &Extent3d,
    corners: &[Point3],
) -> Result<Extent1d, SweptError> {
    if g.ends.is_some() {
        return open_range(g, 0.0, 0.0);
    }
    let radial = |w: Vec3| w - v * w.dot(v);
    let (fo, fx, fy) = (f.origin(), f.x().as_vec(), f.y().as_vec());
    let point = |t: f64| {
        let (x, y) = o.terms(t);
        fo + fx * x + fy * y
    };
    let far = corners_of(bx)
        .iter()
        .map(|&p| (p - c).length())
        .fold(0.0, f64::max);
    let reach = far + (fo - c).length();
    let t_max = o.within(reach).ok_or_else(|| {
        refused(ProceduralError::Range {
            min: 0.0,
            max: reach,
        })
    })?;
    // The pin's probes: the trimmed middle, else a few fixed parameters; the farthest from
    // the axis says the side.
    let (probe, e0) = g
        .mid
        .as_ref()
        .map_or(&PROBES[..], core::slice::from_ref)
        .iter()
        .map(|&t| (t, radial(point(t) - c)))
        .fold((0.0, Vec3::ZERO), |best, (t, r)| {
            if r.length() > best.1.length() {
                (t, r)
            } else {
                best
            }
        });
    let e0 = e0
        .normalized()
        .ok_or_else(|| refused(ProceduralError::OnAxis))?
        .as_vec();
    let landed = corners
        .iter()
        .map(|&q| (q, radial(q - c).length()))
        .fold(None, |best: Option<(Point3, f64)>, (q, r)| match best {
            Some((_, b)) if b >= r => best,
            _ => Some((q, r)),
        })
        .and_then(|(q, r)| {
            let h = (q - c).dot(v);
            [e0, -e0]
                .into_iter()
                .filter_map(|side| {
                    let at = c + v * h + side * r;
                    let t = o.param((at - fo).dot(fy))?;
                    Some((t, (point(t) - at).length()))
                })
                .fold(None, |best: Option<(f64, f64)>, (t, d)| match best {
                    Some((_, b)) if b <= d => best,
                    _ => Some((t, d)),
                })
        });
    let t_ref = landed.map_or(probe, |(t, _)| t).clamp(-t_max, t_max);
    let e = radial(point(t_ref) - c)
        .normalized()
        .map_or(e0, UnitVec3::as_vec);
    let roots = o.roots((fo - c).dot(e), fx.dot(e), fy.dot(e));
    let lo = roots
        .iter()
        .copied()
        .filter(|&t| t < t_ref)
        .fold(-t_max, f64::max);
    let hi = roots
        .iter()
        .copied()
        .filter(|&t| t > t_ref)
        .fold(t_max, f64::min);
    open_range(g, lo, hi)
}

/// The parameter of `g` at its point nearest `p` (for a conic, the angle of `p`'s direction
/// in the conic's own affine frame).
pub fn parameter_of(g: &Curve, p: Point3) -> Option<f64> {
    if let Curve::Line(l) = g {
        let d = l.direction();
        return Some((p - l.origin()).dot(d) / d.dot(d));
    }
    if let Some((f, o)) = open(g) {
        return o.param((p - f.origin()).dot(f.y().as_vec()));
    }
    let (f, a, b) = conic(g)?;
    let w = p - f.origin();
    Some(fmath::atan2(w.dot(b) / b.dot(b), w.dot(a) / a.dot(a)))
}

/// A point of the generator and the standard's normal of the surface there (not unit), from
/// `normal(point, tangent)`: at the middle of the trimmed piece where the file trims the
/// curve, else at the first of a few fixed parameters where the normal points. `None` where
/// none does.
fn sample(g: &SweptCurve, normal: impl Fn(Point3, Vec3) -> (Vec3, f64)) -> Option<(Point3, Vec3)> {
    const FIXED: [f64; 6] = [0.0, 0.5, -0.5, 1.0, -1.0, 2.0];
    g.mid.into_iter().chain(FIXED).find_map(|t| {
        let j = g.curve.jet::<1>(t, Approach::Above);
        let (n, scale) = normal(j.point, j.d[0]);
        (scale > 0.0 && n.length() > POINTS * scale).then_some((j.point, n))
    })
}

/// The kind `make` builds, its sense chosen so its normal at the foot of `at` agrees with the
/// standard's normal `iso` there.
fn oriented(
    make: impl Fn(Sense) -> Result<Surface, SurfaceError>,
    at: Point3,
    iso: Vec3,
    rec: &mut Rec<'_>,
) -> Result<Surface, SweptError> {
    let s = make(Sense::Forward).map_err(SweptError::Surface)?;
    let foot = s
        .invert(at, None, None, rec.budget, rec.stop)
        .map_err(SweptError::Surface)?
        .into_foot();
    match s.normal(foot.at, [Approach::Above; 2]) {
        Some(n) if n.as_vec().dot(iso) < 0.0 => make(Sense::Reversed).map_err(SweptError::Surface),
        _ => Ok(s),
    }
}

/// The span of `bx` along `a`: the least and greatest `p . a` over its points.
fn span(bx: &Extent3d, a: Vec3) -> (f64, f64) {
    let (lo, hi) = (bx.min(), bx.max());
    let mut out = (0.0, 0.0);
    for (l, h, k) in [(lo.x, hi.x, a.x), (lo.y, hi.y, a.y), (lo.z, hi.z, a.z)] {
        out.0 += (l * k).min(h * k);
        out.1 += (l * k).max(h * k);
    }
    out
}

/// The exact NURBS form of the procedural surface `def` over its whole domain (a revolution's
/// turn, the generator's range, an extrusion's `v`), periodic where it closes: the net
/// [`Procedural::to_nurbs`] builds by rule, so the file's surface exactly, with no deviation.
/// The build's gaps and pcurves read a NURBS face; a procedural one would wait there.
fn exact(def: impl Into<Definition>) -> Made {
    let p = Procedural::new(def).map_err(refused)?;
    let over = p.domain().working(Clamp::Sample, Clamp::Sample);
    let n = p
        .to_nurbs(&over)
        .map_err(SweptError::Surface)?
        .with_periods();
    Ok((Surface::Nurbs(Arc::new(n)), None))
}

/// The procedural [`Revolution`] `r`, the one implementation of a revolution that sweeps no
/// quadric: its axis kept for the seams and closed forms that read it (ruled 12-05).
fn procedural(r: Revolution) -> Made {
    let p = Procedural::new(r).map_err(refused)?;
    Ok((Surface::Procedural(Arc::new(p)), None))
}

/// The circle a rational spline generator is ([`spline_circle`], charged to `rec`'s budget),
/// as a generator whose middle is the spline's middle point's angle, and the certified bound
/// of the spline from that circle, mm. `None` for any other generator.
fn circle_generator(g: &SweptCurve, rec: &mut Rec<'_>) -> Option<(SweptCurve, f64)> {
    let Curve::Nurbs(n) = &g.curve else {
        return None;
    };
    let SplineCircle { circle, bound, .. } = spline_circle(n, rec.budget, rec.stop)?;
    let k = Curve::Circle(circle);
    let mid = g.mid.and_then(|t| parameter_of(&k, g.curve.point(t)));
    Some((
        SweptCurve {
            curve: k,
            mid,
            ends: None,
        },
        bound,
    ))
}

/// `made` with `bound` (mm) added to its deviation: a surface swept by the circle a spline is
/// within `bound` of, so the file's surface is within the sum.
fn with_bound((s, d): (Surface, Option<Length>), bound: f64) -> (Surface, Option<Length>) {
    let d = d.map_or(bound, |d| d.mm() + bound);
    (s, Some(Length::from_mm(d)))
}

/// [`revolved`] of the generator `g` about the axis through `c` along unit `v`.
fn revolve(
    g: &SweptCurve,
    c: Point3,
    v: Vec3,
    rec: &mut Rec<'_>,
    reach: Option<&Extent3d>,
    corners: &[Point3],
) -> Made {
    // A NURBS generator (a B-spline, a polyline) sweeps no quadric here (one that is a circle
    // was taken above): its whole turn, exactly, the pin's placed revolution of the whole
    // spline (`topology::swept::revolution_of`, `whole`).
    if let Curve::Nurbs(n) = &g.curve {
        if reach.is_none() {
            return Err(SweptError::Unbounded);
        }
        return procedural(Revolution::new(&g.curve, n.domain(), c, v).map_err(refused)?);
    }
    let radial = |w: Vec3| w - v * w.dot(v);
    let foot = |p: Point3| c + v * (p - c).dot(v);
    let (at, iso) = sample(g, |p, d| {
        let s_u = v.cross(p - c);
        (s_u.cross(d), s_u.length() * d.length())
    })
    .ok_or_else(|| refused(ProceduralError::OnAxis))?;
    let acc = rec.acc;
    let mm = Length::from_mm;
    // A proved bound at rounding level of its scale is no deviation: the surface is exact.
    let recognized = |s: Surface, d: f64, scale: f64| Ok((s, Some(mm(snapped(d, scale)))));
    match &g.curve {
        Curve::Line(l) => {
            let o = l.origin();
            let d = l
                .direction()
                .normalized()
                .ok_or(SweptError::Placement)?
                .as_vec();
            let n = d.cross(v);
            let (tilt, along) = (n.length(), d.dot(v));
            if tilt <= FLAT {
                // A line along the axis: the cylinder of its distance.
                let w = radial(o - c);
                if w.length() <= FLAT * (o - c).length() {
                    return Err(refused(ProceduralError::OnAxis));
                }
                let frame = Frame::new(foot(o), v, w).ok_or(SweptError::Placement)?;
                let s = oriented(
                    |sense| Cylinder::new(frame, mm(w.length()), sense).map(Surface::Cylinder),
                    at,
                    iso,
                    rec,
                )?;
                return recognized(s, 0.0, 1.0);
            }
            if along.abs() <= FLAT {
                // Square to the axis: the plane it turns in.
                let z = if iso.dot(v) < 0.0 { -v } else { v };
                let frame = Frame::new(o, z, d).ok_or(SweptError::Placement)?;
                return recognized(Surface::Plane(Plane::new(frame)), 0.0, 1.0);
            }
            // A skew line sweeps the hyperboloid whose throat is its distance `e` from the
            // axis; it lies within `e` of the cone through the axis's nearest point (the
            // radius at every height differs by at most `e`).
            let w0 = o - c;
            let e = w0.dot(n).abs() / tilt;
            if e <= acc {
                let apex = c + v * ((w0.dot(v) - along * w0.dot(d)) / (tilt * tilt));
                let h = (at - apex).dot(v);
                let z = if h < 0.0 { -v } else { v };
                let frame = Frame::new(apex, z, default_ref(z)).ok_or(SweptError::Placement)?;
                let angle = fmath::atan2(tilt, along.abs());
                // The cone of the other sense runs `v` the other way along the axis, so its
                // half-angle is negated with it: the same nappe, opening along `z` from the
                // apex, with a positive radius (a cone of the other sense and the same angle
                // is the other nappe, its radius negative over the face).
                let s = oriented(
                    |sense| {
                        Cone::new(frame, Length::ZERO, angle * sense.sign(), sense)
                            .map(Surface::Cone)
                    },
                    at,
                    iso,
                    rec,
                )?;
                return recognized(s, e, w0.length());
            }
            let Some(bx) = reach else {
                return Err(SweptError::Unbounded);
            };
            let (z0, z1) = span(bx, v);
            let (base, rate) = (w0.dot(v), l.direction().dot(v));
            let (s0, s1) = (
                (z0 - c.to_vec().dot(v) - base) / rate,
                (z1 - c.to_vec().dot(v) - base) / rate,
            );
            let range = Extent1d::new(s0.min(s1), s0.max(s1))
                .ok_or_else(|| refused(ProceduralError::Range { min: s0, max: s1 }))?;
            procedural(Revolution::new(&g.curve, range, c, v).map_err(refused)?)
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let Some((f, _, _)) = conic(&g.curve) else {
                return Err(SweptError::Unbounded);
            };
            let n = f.z().as_vec();
            if n.cross(v).length() <= FLAT {
                // In a plane square to the axis: the turn folds the conic flat onto that
                // plane (ISO 10303-42 asks for a curve no two points of which share a radius
                // and height).
                return Err(refused(ProceduralError::Flat));
            }
            if let Curve::Circle(k) = &g.curve {
                let r = k.radius().mm();
                let w = radial(f.origin() - c);
                let big = w.length();
                let centre = foot(f.origin());
                if big <= acc {
                    // Turning about a line through the sphere's centre keeps it; a centre
                    // `big` off the axis moves every point at most `big` from that sphere.
                    let frame =
                        Frame::new(centre, v, default_ref(v)).ok_or(SweptError::Placement)?;
                    let s = oriented(
                        |sense| Sphere::new(frame, mm(r), sense).map(Surface::Sphere),
                        at,
                        iso,
                        rec,
                    )?;
                    return recognized(s, big, (f.origin() - c).length().max(r));
                }
                // A circle whose plane holds the axis sweeps the torus; one turned from that
                // plane by `gamma` about its centre is within the chord `2 r sin(gamma / 2)`
                // of the circle that does, so of the torus.
                let m = v.cross(w) * (1.0 / big);
                let side = if n.dot(m) < 0.0 { -1.0 } else { 1.0 };
                let chord = r * (n - m * side).length();
                if chord <= acc && big > r {
                    let frame = Frame::new(centre, v, w).ok_or(SweptError::Placement)?;
                    let s = oriented(
                        |sense| Torus::new(frame, mm(big), mm(r), sense).map(Surface::Torus),
                        at,
                        iso,
                        rec,
                    )?;
                    return recognized(s, chord, r);
                }
            }
            // Any other conic: its whole turn (the box only says the caller can use it).
            if reach.is_none() {
                return Err(SweptError::Unbounded);
            }
            let turn = Extent1d::new(0.0, TAU)
                .ok_or_else(|| refused(ProceduralError::Range { min: 0.0, max: TAU }))?;
            procedural(Revolution::new(&g.curve, turn, c, v).map_err(refused)?)
        }
        // A parabola or hyperbola: its exact NURBS form over the piece the face needs,
        // revolved as a NURBS generator is (the pin's `bounded`, `revolved`).
        Curve::Parabola(_) | Curve::Hyperbola(_) => {
            let (Some(bx), Some((f, o))) = (reach, open(&g.curve)) else {
                return Err(SweptError::Unbounded);
            };
            let range = open_revolved(g, &f, o, (c, v), bx, corners)?;
            let n = open_nurbs(&g.curve, range)?;
            procedural(Revolution::new(&n, range, c, v).map_err(refused)?)
        }
        _ => Err(SweptError::Unbounded),
    }
}

/// [`extruded`] of the generator `g` along `a` (unit `ah`).
fn extrude(g: &SweptCurve, a: Vec3, ah: Vec3, rec: &mut Rec<'_>, reach: Option<&Extent3d>) -> Made {
    let acc = rec.acc;
    let mm = Length::from_mm;
    match &g.curve {
        Curve::Line(l) => {
            let d = l.direction();
            let n = d.cross(ah);
            if n.length() <= FLAT * d.length() {
                return Err(refused(ProceduralError::Flat));
            }
            let z = n.normalized().ok_or(SweptError::Placement)?.as_vec();
            let frame = Frame::new(l.origin(), z, d).ok_or(SweptError::Placement)?;
            Ok((Surface::Plane(Plane::new(frame)), Some(Length::ZERO)))
        }
        Curve::Circle(_) | Curve::Ellipse(_) => {
            let Some((f, sa, sb)) = conic(&g.curve) else {
                return Err(SweptError::Unbounded);
            };
            if f.z().as_vec().dot(ah).abs() <= FLAT {
                return Err(refused(ProceduralError::Flat));
            }
            // The section square to the vector is the ellipse of the projected semi-axes,
            // whose semi-axes are the singular values `s1 >= s2`; its radius at every angle
            // lies in `[s2, s1]`, so within `(s1 - s2) / 2` of the circle of the mean.
            let pa = sa - ah * sa.dot(ah);
            let pb = sb - ah * sb.dot(ah);
            let (p, q, x) = (pa.dot(pa), pb.dot(pb), pa.dot(pb));
            let gap = ((p - q) * (p - q) + 4.0 * x * x).sqrt();
            let s1 = (0.5 * (p + q + gap)).sqrt();
            let s2 = (0.5 * (p + q - gap)).max(0.0).sqrt();
            let dev = gap / (2.0 * (s1 + s2));
            if dev <= acc {
                let (at, iso) = sample(g, |_, t| (t.cross(a), t.length() * a.length()))
                    .ok_or_else(|| refused(ProceduralError::Flat))?;
                let frame = Frame::new(f.origin(), ah, pa).ok_or(SweptError::Placement)?;
                let r = 0.5 * (s1 + s2);
                let s = oriented(
                    |sense| Cylinder::new(frame, mm(r), sense).map(Surface::Cylinder),
                    at,
                    iso,
                    rec,
                )?;
                return Ok((s, Some(mm(snapped(dev, s1)))));
            }
            let Some(bx) = reach else {
                return Err(SweptError::Unbounded);
            };
            // `v |A|^2 = (p - G) . A`, `G . A` within `O . A +- |(a . A, b . A)|`.
            let (lo, hi) = span(bx, a);
            let (o, half) = (
                f.origin().to_vec().dot(a),
                (sa.dot(a) * sa.dot(a) + sb.dot(a) * sb.dot(a)).sqrt(),
            );
            let k = a.dot(a);
            let (v0, v1) = ((lo - o - half) / k, (hi - o + half) / k);
            let v = Extent1d::new(v0, v1)
                .ok_or_else(|| refused(ProceduralError::Range { min: v0, max: v1 }))?;
            let turn = Extent1d::new(0.0, TAU)
                .ok_or_else(|| refused(ProceduralError::Range { min: 0.0, max: TAU }))?;
            exact(Extrusion::new(&g.curve, turn, a, v).map_err(refused)?)
        }
        // A NURBS generator (a B-spline, a polyline; one that is a circle was taken above),
        // whole along `u` as the pin sweeps it (`whole`), over the `v` the box needs:
        // `v |A|^2 = (p - G) . A`, `G` within the enclosure of the generator's points.
        Curve::Nurbs(n) => {
            let Some(bx) = reach else {
                return Err(SweptError::Unbounded);
            };
            extrude_whole(&g.curve, n.domain(), a, bx)
        }
        // A parabola or hyperbola: its exact NURBS form over the piece the face needs,
        // extruded as a NURBS generator is (the pin's `bounded`, `extruded`).
        Curve::Parabola(_) | Curve::Hyperbola(_) => {
            let (Some(bx), Some((f, o))) = (reach, open(&g.curve)) else {
                return Err(SweptError::Unbounded);
            };
            let range = open_extruded(g, &f, o, a, bx)?;
            extrude_whole(&open_nurbs(&g.curve, range)?, range, a, bx)
        }
        _ => Err(SweptError::Unbounded),
    }
}

/// The exact extrusion along `a` of the NURBS generator `curve` over its whole domain `dom`,
/// over the `v` the box `bx` needs: `v |A|^2 = (p - G) . A`, `G` within the enclosure of the
/// generator's points.
fn extrude_whole(curve: &Curve, dom: Extent1d, a: Vec3, bx: &Extent3d) -> Made {
    let e = curve.enclose_over(dom.min(), dom.max());
    let hull = Extent3d::from_corners(
        Point3::new(e.x.lo, e.y.lo, e.z.lo),
        Point3::new(e.x.hi, e.y.hi, e.z.hi),
    )
    .ok_or_else(|| refused(ProceduralError::NotFinite))?;
    let ((lo, hi), (g0, g1)) = (span(bx, a), span(&hull, a));
    let k = a.dot(a);
    let (v0, v1) = ((lo - g1) / k, (hi - g0) / k);
    let v = Extent1d::new(v0, v1)
        .ok_or_else(|| refused(ProceduralError::Range { min: v0, max: v1 }))?;
    exact(Extrusion::new(curve, dom, a, v).map_err(refused)?)
}
