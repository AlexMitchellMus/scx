// Written for solidcorex. Apache-2.0.
//! The closed-form run (OF4f): a ball of one radius rolled along a line between supports it
//! keeps a fixed wedge to (its round a cylinder), or about a circle's axis (its round a
//! torus coaxial with the spine), is a rigid motion of one section. Its centre is the round's
//! axis point (a cylinder's) or its centre circle's point (a torus's) at the spine's
//! parameter, and each rail is the spine's rigid copy through one foot: a line along the
//! spine, or a circle coaxial with it. Nothing is marched.
//!
//! 1. **Class.** The seed blend's [`Blend::exact`] is a cylinder along a line spine, or a
//!    torus coaxial with a circle spine, of the asked constant radius; the section is a
//!    circle. Anything else is the general trace's ([`crate::trace`]).
//! 2. **Feet.** At the edge's middle the centre is inverted on each support (a closed form
//!    on every analytic surface); the foot must be the radius off the centre and inside its
//!    face.
//! 3. **Bound.** The rail is the spine's copy through the foot, so its distance to the
//!    exact foot curve is affine along a line and constant about a circle: the largest
//!    residual at the reach's ends and middle (the distance from the rail's point to the
//!    centre's foot, and how far that foot is off the radius) bounds it everywhere, to
//!    rounding. Twice that plus a rounding term is the run's bound. It is a closed-form
//!    claim at the rounding level, not an interval certificate; a bound past a thousandth of
//!    the tolerance is the general trace's.
//! 4. **Ends.** Each boundary edge of the rail's face (as [`crate::leaves`] takes them) is
//!    cut by the rail in closed form ([`intersect_curve`]): a crossing counts where its
//!    point is on the edge as [`crate::leaves`] judges it, and the first along each way from
//!    the middle ends the rail there, with its [`Leave`] made at once. A tangent contact or
//!    an overlap is the general trace's. With no crossing the rail joins the next edge or
//!    runs out at the march's limit.
//! 5. **Rails.** Each rail's pcurve on its support is [`pcurve_of`]'s closed form.
//!
//! Every work unit is one inversion, one curve-surface cut or one pcurve.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_brep::{Brep, EdgeId, FaceId, UvSide, VertexId};
use scx_curve::{Circle, Curve, Inversion, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, ExactRound, Section, Size as DefSize, Support};
use scx_surface::{Contact, CurveSurfaceHit, Surface, SurfaceError, intersect_curve, pcurve_of};

use crate::leave::{Across, Candidate, candidates};
use crate::{Leave, TraceEnd, TraceError};

/// The share of the tolerance a closed-form run's bound may reach.
const SHARE: f64 = 1e-3;

/// How far off the radius (relative to it) the middle's foot may be.
const ON_RADIUS: f64 = 1e-9;

/// The least sine of the angle a rail crosses the surface across an edge at.
const LEAST_SINE: f64 = 1e-6;

/// The rounding term of the bound, relative to the model's scale.
const ROUNDING: f64 = 1e-12;

/// A closed-form run's proof: its bound and where its rails leave their faces.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Closed {
    pub(crate) bound: f64,
    pub(crate) leaves: Vec<Leave>,
}

/// What the closed-form run is asked over: the trace's own reading of the edge.
pub(crate) struct Ask<'a> {
    pub(crate) body: &'a Brep,
    pub(crate) edge: EdgeId,
    pub(crate) faces: [FaceId; 2],
    pub(crate) lims: [f64; 2],
    pub(crate) tm: f64,
    pub(crate) joins: [Option<VertexId>; 2],
    pub(crate) seeds: [Point2; 2],
    pub(crate) blend: &'a Blend,
    pub(crate) tol: f64,
}

/// A closed-form run, ready for [`crate::Run`].
pub(crate) struct Made {
    pub(crate) rails: [[f64; 2]; 2],
    pub(crate) ends: [[TraceEnd; 2]; 2],
    pub(crate) blend: Blend,
    pub(crate) exact: ExactRound,
    pub(crate) closed: Closed,
}

/// The ball's centre along the spine.
enum Centre {
    Axis { o: Point3, z: Vec3 },
    Ring { o: Point3, z: Vec3, major: f64 },
}

impl Centre {
    fn at(&self, p: Point3) -> Option<Point3> {
        match *self {
            Self::Axis { o, z } => Some(o + z * (p - o).dot(z)),
            Self::Ring { o, z, major } => {
                let w = p - o;
                let radial = (w - z * w.dot(z)).normalized()?.as_vec();
                Some(o + radial * major)
            }
        }
    }
}

/// One rail's crossing of a boundary edge.
struct Crossing {
    t: f64,
    k: usize,
    at: f64,
    on_edge: Point3,
    gap: f64,
    delta: f64,
}

fn surface_err(e: SurfaceError) -> Option<TraceError> {
    match e {
        SurfaceError::Exhausted(x) => Some(TraceError::Exhausted(x)),
        SurfaceError::Stopped => Some(TraceError::Stopped),
        _ => None,
    }
}

/// The closed-form run (the module docs), or `None` where it does not apply and the
/// general trace takes the edge. `side` tells a support's uv against its face.
///
/// # Errors
///
/// The budget's and the stop's; a blend not made from the closed rails.
pub(crate) fn run(
    ask: &Ask<'_>,
    side: impl Fn(usize, Point2) -> Result<UvSide, TraceError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Made>, TraceError> {
    let blend = ask.blend;
    // a constant radius, or a constant chord width whose wedge the class holds fixed (its
    // radius the round's)
    let asked = match (blend.size(), blend.section()) {
        (DefSize::Constant(r), Section::Circle) => Some(r.mm()),
        (DefSize::ChordWidth(_), Section::Circle) => None,
        _ => return Ok(None),
    };
    let spine = blend.spine();
    let Some((centre, r)) = centre_of(spine, blend.exact(), asked) else {
        return Ok(None);
    };
    let res = ask.body.resolution();
    let [lo, hi] = ask.lims;
    let Some(reach) = Extent1d::new(lo, hi) else {
        return Ok(None);
    };
    let supports = blend.supports();

    // the feet at the middle, the rails through them, and the bound over the reach
    let mut rails3 = Vec::with_capacity(2);
    let mut bound = 0.0_f64;
    let mut scale = r;
    for (j, s) in supports.iter().enumerate() {
        let Some(c) = centre.at(spine.point(ask.tm)) else {
            return Ok(None);
        };
        let seed = ask.seeds.get(j).copied();
        let Some(foot) = foot_on(s.surface(), c, seed, budget, stop)? else {
            return Ok(None);
        };
        if !(((foot.1 - c).length() - r).abs() <= ON_RADIUS * (1.0 + r)) {
            return Ok(None);
        }
        if side(j, foot.0)? != UvSide::Inside {
            return Ok(None);
        }
        let Some(rail) = rigid(spine, foot.1, ask.tm) else {
            return Ok(None);
        };
        for t in [lo, ask.tm, hi] {
            let p = rail.point(t);
            let Some(c) = centre.at(spine.point(t)) else {
                return Ok(None);
            };
            let Some(f) = foot_on(s.surface(), c, None, budget, stop)? else {
                return Ok(None);
            };
            let off = ((f.1 - c).length() - r).abs();
            bound = bound.max((p - f.1).length()).max(off);
            scale = scale.max(p.to_vec().length());
        }
        rails3.push(rail);
    }
    let bound = up(2.0 * bound + ROUNDING * (1.0 + scale));
    if !(bound <= SHARE * ask.tol) {
        return Ok(None);
    }

    // each rail's ends: the first crossing of a boundary edge each way, else the limits
    let mut rails = [ask.lims; 2];
    let mut ends = [[TraceEnd::RunsOut { t: ask.tm }; 2]; 2];
    let mut leaves = Vec::new();
    for (j, rail) in rails3.iter().enumerate() {
        let face = ask
            .faces
            .get(j)
            .copied()
            .ok_or(TraceError::NotTwoFaces { edge: ask.edge })?;
        let Ok(cands) = candidates(ask.body, ask.edge, face) else {
            return Ok(None);
        };
        // a NURBS face across: its hit with the rail is not certified to the window's
        // rule here, so the general trace's certified system decides it (row `BL7n`)
        if cands.iter().any(|c| matches!(c.across, Across::Nurbs(_))) {
            return Ok(None);
        }
        let Some(hits) = crossings(ask, face, rail, &reach, &cands, bound, budget, stop)? else {
            return Ok(None);
        };
        for end in 0..2 {
            let dir = if end == 0 { -1.0 } else { 1.0 };
            let first = hits
                .iter()
                .filter(|h| dir * (h.t - ask.tm) > 0.0)
                .min_by(|a, b| (dir * a.t).total_cmp(&(dir * b.t)));
            let lim = ask.lims.get(end).copied().unwrap_or(ask.tm);
            let (t_end, how) = match first {
                Some(h) => {
                    if ask.joins.get(end).copied().flatten().is_some()
                        && (lim - h.t).abs() <= 2.0 * h.delta
                    {
                        // a crossing at the join itself: the general trace decides it
                        return Ok(None);
                    }
                    let Some(c) = cands.get(h.k) else {
                        return Ok(None);
                    };
                    let point = rail.point(h.t);
                    let speed = rail.jet::<1>(h.t, Approach::Above).d[0].length();
                    let lb = up(bound + speed * h.delta);
                    let vertex = c
                        .ends
                        .iter()
                        .find(|(_, p)| up((*p - point).length()) <= lb + c.accuracy)
                        .map(|(v, _)| *v);
                    leaves.push(Leave {
                        rail: j,
                        end,
                        t: [h.t - h.delta, h.t + h.delta],
                        point,
                        bound: lb,
                        edge: c.edge,
                        at: h.at,
                        on_edge: h.on_edge,
                        gap: h.gap,
                        onto: c.onto,
                        vertex,
                    });
                    let bracket = [h.t - dir * h.delta, h.t + dir * h.delta];
                    (bracket[1], TraceEnd::Boundary { bracket })
                }
                None => match ask.joins.get(end).copied().flatten() {
                    Some(vertex) => (lim, TraceEnd::Join { vertex }),
                    None => (lim, TraceEnd::RunsOut { t: lim }),
                },
            };
            if let (Some(run), Some(e)) = (rails.get_mut(j), ends.get_mut(j))
                && let (Some(x), Some(y)) = (run.get_mut(end), e.get_mut(end))
            {
                *x = t_end;
                *y = how;
            }
        }
    }
    // leaves in rail order, then start before end (as `crate::leaves`)
    leaves.sort_by_key(|l: &Leave| (l.rail, l.end));

    // the pcurves, closed form
    let mut made = Vec::with_capacity(2);
    for (j, (s, rail)) in supports.iter().zip(&rails3).enumerate() {
        let [a, b] = rails.get(j).copied().unwrap_or(ask.lims);
        let Some(over) = Extent1d::new(a.min(b), a.max(b)) else {
            return Ok(None);
        };
        budget.charge(1)?;
        let Ok(pc) = pcurve_of(rail, s.surface(), over, res) else {
            return Ok(None);
        };
        made.push(Support::new(s.shared().clone(), s.side(), pc));
    }
    let Ok(pair) = <[Support; 2]>::try_from(made) else {
        return Ok(None);
    };
    let out = Blend::new(pair, spine.clone(), blend.size(), blend.section())
        .map_err(|cause| TraceError::Blend { cause })?;
    let Some(exact) = out.exact() else {
        return Ok(None);
    };
    Ok(Some(Made {
        rails,
        ends,
        blend: out,
        exact,
        closed: Closed { bound, leaves },
    }))
}

/// The centre's path and the ball's radius where the class holds (step 1), the radius the
/// asked one where one is asked.
fn centre_of(
    spine: &Curve,
    exact: Option<ExactRound>,
    asked: Option<f64>,
) -> Option<(Centre, f64)> {
    let near =
        |a: f64| asked.is_none_or(|b| (a - b).abs() <= ON_RADIUS * (1.0 + a.abs().max(b.abs())));
    match (spine, exact?) {
        (Curve::Line(l), ExactRound::Cylinder(c)) => {
            let f = c.frame();
            let z = f.z().as_vec();
            let d = l.direction().normalized()?.as_vec();
            let r = c.radius().mm();
            (z.cross(d).length() <= ON_RADIUS && near(r))
                .then_some((Centre::Axis { o: f.origin(), z }, r))
        }
        (Curve::Circle(s), ExactRound::Torus(t)) => {
            let f = t.frame();
            let z = f.z().as_vec();
            let sf = s.frame();
            let w = sf.origin() - f.origin();
            let coaxial = z.cross(sf.z().as_vec()).length() <= ON_RADIUS
                && (w - z * w.dot(z)).length() <= ON_RADIUS * (1.0 + s.radius().mm());
            let r = t.minor().mm();
            (coaxial && near(r)).then_some((
                Centre::Ring {
                    o: f.origin(),
                    z,
                    major: t.major().mm(),
                },
                r,
            ))
        }
        _ => None,
    }
}

/// The nearest point of `s` to `c`: its parameters and point; `None` where the inversion has
/// no closed answer.
fn foot_on(
    s: &Surface,
    c: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point2, Point3)>, TraceError> {
    budget.charge(1)?;
    match s.invert(c, near, None, budget, stop) {
        Ok(inv) => {
            let f = inv.foot();
            Ok(Some((f.at, f.point)))
        }
        Err(e) => surface_err(e).map_or(Ok(None), Err),
    }
}

/// The spine's rigid copy through `foot` at `t0`: a line along a line spine, a circle
/// coaxial with a circle spine, each by the spine's own parameter.
pub(crate) fn rigid(spine: &Curve, foot: Point3, t0: f64) -> Option<Curve> {
    Some(match spine {
        Curve::Line(l) => {
            let offset = foot - l.origin() - l.direction() * t0;
            Curve::Line(Line::new(l.origin() + offset, l.direction()).ok()?)
        }
        Curve::Circle(c) => {
            let f = c.frame();
            let (o, z) = (f.origin(), f.z().as_vec());
            let h = (foot - o).dot(z);
            let w = foot - o - z * h;
            let rho = w.length();
            let u = w.normalized()?.as_vec();
            let v = z.cross(u);
            let sg = c.sense().sign();
            let x = u * fmath::cos(t0) - v * (sg * fmath::sin(t0));
            let frame = Frame::new(o + z * h, z, x)?;
            Curve::Circle(Circle::new(frame, Length::from_mm(rho), c.sense()).ok()?)
        }
        _ => return None,
    })
}

/// The rail's crossings of its face's boundary edges over `reach` (step 4); `None` where a
/// contact is tangent, an overlap or not decided.
#[allow(clippy::too_many_arguments)]
fn crossings(
    ask: &Ask<'_>,
    face: FaceId,
    rail: &Curve,
    reach: &Extent1d,
    cands: &[Candidate<'_>],
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Crossing>>, TraceError> {
    let res = ask.body.resolution();
    let mut out = Vec::new();
    for (k, c) in cands.iter().enumerate() {
        let Some(across) = ask.body.face(c.onto) else {
            return Ok(None);
        };
        let Some(se) = across.uv_box().and_then(|b| padded(&b)) else {
            return Ok(None);
        };
        budget.charge(1)?;
        let hits = match intersect_curve(rail, reach, across.surface(), &se, res, budget, stop) {
            Ok(h) => h,
            Err(e) => return surface_err(e).map_or(Ok(None), Err),
        };
        for h in hits {
            if at_join(ask, rail, &h) {
                // the chain runs on there: the trace stops at the join before it
                continue;
            }
            if matches!(h, CurveSurfaceHit::Overlap { .. }) && seam_at_end(ask, face, rail, c) {
                // a seam out of the edge's own corner, splitting the face (row `BL14e`)
                continue;
            }
            let CurveSurfaceHit::Point {
                t,
                uv,
                point,
                contact: Contact::Crossing,
            } = h
            else {
                return Ok(None);
            };
            // the crossing's window: the rail is within `bound` of the exact one, which
            // crosses within `bound / (speed sin a)` of `t`
            let vel = rail.jet::<1>(t, Approach::Above).d[0];
            let Some(n) = across.surface().normal(uv, [Approach::Above; 2]) else {
                return Ok(None);
            };
            let speed = vel.length();
            let sine = n.as_vec().dot(vel).abs() / speed;
            if !(sine >= LEAST_SINE) {
                return Ok(None);
            }
            let delta = up(2.0 * bound / (speed * sine) + 4.0 * f64::EPSILON * (1.0 + t.abs()));
            let lb = up(bound + speed * delta);
            budget.charge(1)?;
            let Some(domain) = Extent1d::new(c.interval[0], c.interval[1]) else {
                return Ok(None);
            };
            let inv = match c.curve.invert_within(point, Some(&domain), budget, stop) {
                Ok(i) => i,
                Err(scx_curve::CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
                Err(scx_curve::CurveError::Stopped) => return Err(TraceError::Stopped),
                Err(_) => return Ok(None),
            };
            let foot = *inv.foot();
            let gap = up(foot.distance);
            let near_end = c
                .ends
                .iter()
                .any(|(_, p)| up((*p - point).length()) <= lb + c.accuracy);
            let on = match inv {
                Inversion::Inside(_) => gap <= lb + c.accuracy,
                Inversion::Outside(_) => near_end,
            };
            if on {
                out.push(Crossing {
                    t,
                    k,
                    at: foot.at,
                    on_edge: foot.point,
                    gap,
                    delta,
                });
            }
        }
    }
    Ok(Some(out))
}

/// Whether a hit that is not a plain crossing lies at a limit where the chain runs on: within
/// the tolerance (by the rail's speed) of a joined end. A tangent edge into the next face
/// of a smooth chain is met there tangentially.
fn at_join(ask: &Ask<'_>, rail: &Curve, h: &CurveSurfaceHit) -> bool {
    let ts: [f64; 2] = match h {
        CurveSurfaceHit::Point {
            contact: Contact::Crossing,
            ..
        } => return false,
        CurveSurfaceHit::Point { t, .. } => [*t, *t],
        CurveSurfaceHit::Overlap { t } => [t.min(), t.max()],
    };
    ask.joins.iter().zip(ask.lims).any(|(join, lim)| {
        let speed = rail.jet::<1>(lim, Approach::Above).d[0].length();
        join.is_some() && speed > 0.0 && ts.iter().all(|t| (t - lim).abs() * speed <= ask.tol)
    })
}

/// Whether the candidate is a straight seam out of the asked edge's own end vertex, between
/// the rail's plane and a coplanar one: the rail runs in the plane the seam splits, so it
/// overlaps the face across, and it meets the seam only at the corner the setback cuts back
/// from (row `BL14e`). A seam elsewhere, or one the rail meets off its segment, is not one.
fn seam_at_end(ask: &Ask<'_>, face: FaceId, rail: &Curve, c: &Candidate<'_>) -> bool {
    let (Curve::Line(_), Curve::Line(_)) = (rail, c.curve) else {
        return false;
    };
    let Some(edge) = ask.body.edge(ask.edge) else {
        return false;
    };
    let ends = edge.ends();
    if !c.ends.iter().any(|(v, _)| ends.contains(v)) {
        return false;
    }
    let normal = |f: FaceId| match ask.body.face(f).map(scx_brep::Face::surface) {
        Some(Surface::Plane(p)) => Some(p.normal(Point2::new(0.0, 0.0)).as_vec()),
        _ => None,
    };
    let (Some(n0), Some(n1)) = (normal(face), normal(c.onto)) else {
        return false;
    };
    if n0.cross(n1).length() > 1e-12 {
        return false;
    }
    // the rail's line `o + t v` and the seam's `a + s d` meet where the 2 x 2 normal
    // equations put them
    let (a, b) = (c.ends[0].1, c.ends[1].1);
    let d = b - a;
    let o = rail.point(ask.tm);
    let v = rail.jet::<1>(ask.tm, Approach::Above).d[0];
    let w = o - a;
    let (vv, vd, dd) = (v.dot(v), v.dot(d), d.dot(d));
    let det = vd * vd - vv * dd;
    if !(det.abs() > LEAST_SINE * vv * dd) {
        return false;
    }
    let t = (dd * w.dot(v) - vd * w.dot(d)) / det;
    let s = (vd * w.dot(v) - vv * w.dot(d)) / det;
    let gap = (o + v * t - (a + d * s)).length();
    let len = dd.sqrt();
    let reach = ask.tol / len;
    let tt = ask.tm + t;
    let [l0, l1] = ask.lims;
    gap <= ask.tol && (-reach..=1.0 + reach).contains(&s) && l0.min(l1) <= tt && tt <= l0.max(l1)
}

/// `b` widened by a quarter of each side (and a little where a side has no width).
fn padded(b: &Extent2d) -> Option<Extent2d> {
    let (x, y) = (b.x_interval(), b.y_interval());
    let px = 0.25 * x.length() + 1e-6;
    let py = 0.25 * y.length() + 1e-6;
    Extent2d::from_bounds(x.min() - px, y.min() - py, x.max() + px, y.max() + py)
}

fn up(x: f64) -> f64 {
    scx_num::interval::round_up(x)
}
