// Written for solidcorex. Apache-2.0.
//! An edge that starts at a corner on a plane and leaves it slowly, with the two faces beside it
//! (issue 3647: the edge between a curvature-continuous round and the round over its end): whether the
//! stretch of it within coincidence of the plane is a touch at the corner, or a line in the plane.
//!
//! Three things are proved ([`leaves_with_its_faces`]); one not decided makes the answer no.
//!
//! 1. **Off the plane.** Over the run but for its first eighth, by length, the edge stands off the plane
//!    on one side by at least `reach / 2^24` ([`off_past_an_eighth`]).
//! 2. **At once.** No part of that first eighth is level, however short ([`starts_off_level`]). It is
//!    told on one polynomial piece that covers the eighth: the control heights over the corner are zero up
//!    to some place, to the rounding the control points are read to, and all on one side from there on. So
//!    the height is a power of the parameter times a polynomial with no zero from the corner on. A level
//!    stretch is a polynomial piece of its own, with no control height off zero, wherever its knot stands.
//!    A stored edge may be a fit of thousands of pieces whose first are all rounding: then the line of a
//!    face it is the image of is read, which for a round's face is one piece from foot to foot.
//! 3. **The faces with it.** From the edge out, as far as the run is long, neither face comes nearer to
//!    the plane than the edge by more than the edge is proved off it ([`stays_beside`]): by the slope
//!    across at the edge, and the bending across over the strip. A face that crosses the plane beside the
//!    edge, along a branch of its own from the corner, does come nearer.

use core::ops::ControlFlow;
use std::sync::Arc;

use scx_brep::{Edge, EdgeShape, Use, UseGeom};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Plane, Surface};

use crate::error::BooleanError;

/// The share of the distance a run was read at by which its edge has to be proved off the plane: a
/// choice. A round of the highest order leaves by the sixth power of the way, so where the walk to the
/// eighth ends, between an eighth and a sixteenth, it is off by `2^-18` to `2^-24` of what it is at the
/// run's end; and it is well over the rounding of parts of common size.
const OFF: f64 = 1.0 / 16_777_216.0;

/// Most halvings of a run on the way to its first eighth, for a curve whose parameter runs unevenly.
const HALVINGS: u32 = 24;

/// Most patches of a net read for one strip beside an edge.
const PATCHES: usize = 256;

/// What reading one patch's partials is charged, about four of a curve piece's enclosures.
const PATCH_UNITS: u64 = 4;

/// Whether the run `[from, to]` of the edge `ed` from its vertex at `from`, read within `reach` of
/// `plane`, is a touch at that vertex: the module docs' three proofs.
///
/// perf: the edge's heights over some eight pieces of the run, the uses of two fins, and for each of the
/// two faces one line of a net and the partials over two strips; all charged, nothing before the edge has
/// two fins and a run off the plane.
pub(crate) fn leaves_with_its_faces(
    ed: Edge<'_>,
    [from, to]: [f64; 2],
    plane: &Plane,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let EdgeShape::Curve { curve, .. } = ed.shape() else {
        return Ok(false);
    };
    if ed.fins().len() != 2 {
        return Ok(false);
    }
    let off = OFF * reach;
    let up = plane.frame().z();
    let Some(start) = off_past_an_eighth(curve, [from, to], plane, off, budget, stop)? else {
        return Ok(false);
    };
    // each fin's use: a short walk of its face's loops, then a look in an index
    budget.charge(2)?;
    stop.check()?;
    let uses: Vec<Use<'_>> = ed.uses().collect();
    let run = [from, start.near, to];
    let mut at_once = starts_off_level(curve, run, up, start.above, budget, stop)?;
    if !at_once {
        for u in &uses {
            let Some((line, run)) = line_of(*u, run, budget, stop)? else {
                continue;
            };
            if starts_off_level(&line, run, up, start.above, budget, stop)? {
                at_once = true;
                break;
            }
        }
    }
    if !at_once {
        return Ok(false);
    }
    let length = curve.point(from).distance(curve.point(to));
    let strip = Strip {
        run: [from, to],
        width: length,
        up: up.as_vec() * if start.above { 1.0 } else { -1.0 },
        most: off,
    };
    for u in uses {
        let UseGeom::Pcurve { curve: image, .. } = u.geom() else {
            return Ok(false);
        };
        if !stays_beside(u.face().surface(), image, &strip, budget, stop)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Where a run is proved off its plane from.
pub(crate) struct Off {
    /// The parameter, no farther from the run's start than an eighth of its length.
    pub(crate) near: f64,
    /// Whether it is on the side the plane's normal points to.
    pub(crate) above: bool,
}

/// The run `[from, to]` of `curve` proved to stand at least `off` from `plane`, on one side, from a place
/// within an eighth of the run's length of its start: the length is the chord, and every point of the
/// curve before that place is within the eighth. `None` where that is not proved.
pub(crate) fn off_past_an_eighth(
    curve: &Curve,
    [from, to]: [f64; 2],
    plane: &Plane,
    off: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Off>, BooleanError> {
    let (start, up) = (curve.point(from), plane.frame().z());
    let eighth = 0.125 * start.distance(curve.point(to));
    // with room for the rounding of the stored normal
    let room = 4.0 * f64::EPSILON;
    let up_held = up.as_vec().map(|x| Ivl::new(x - room, x + room));
    let level = (plane.frame().origin().map(Ivl::from) - start.map(Ivl::from)).dot(up_held);
    let mut above = None;
    let mut far = to;
    for _ in 0..HALVINGS {
        let near = 0.5 * (from + far);
        let Some(piece) = Extent1d::spanning(near, far) else {
            return Ok(None);
        };
        let Some(heights) = read(curve.heights_over(piece, start, up, 0.25 * off, budget, stop))?
        else {
            return Ok(None);
        };
        let side = if heights.least.lo >= level.hi + off {
            true
        } else if heights.most.hi <= level.lo - off {
            false
        } else {
            return Ok(None);
        };
        if *above.get_or_insert(side) != side {
            return Ok(None);
        }
        far = near;
        let Some(rest) = Extent1d::spanning(from, near) else {
            return Ok(None);
        };
        // a coarse read, whose tolerance asks for no halving: only how far it reaches is wanted
        let coarse = curve.heights_and_far_over(rest, start, up, 4.0 * eighth, budget, stop);
        if read(coarse)?.is_some_and(|(_, reaches)| reaches <= eighth) {
            return Ok(Some(Off { near, above: side }));
        }
    }
    Ok(None)
}

/// The errors of a paid read of a curve, as this crate's: what is not the budget's or the stop's is no
/// answer.
fn read<T>(r: Result<Option<T>, CurveError>) -> Result<Option<T>, BooleanError> {
    match r {
        Ok(found) => Ok(found),
        Err(CurveError::Exhausted(e)) => Err(BooleanError::of_budget(e)),
        Err(CurveError::Stopped) => Err(BooleanError::Cancelled),
        Err(_) => Ok(None),
    }
}

/// Whether `line`, from its parameter `from`, leaves the plane through its point there square to `up` at
/// once, `above` or below it: no stretch of it from there to `near` is level (module docs, 2). `to` is
/// how far it may be read, `near` on the way.
///
/// Only a NURBS line is read, over the one polynomial piece that starts at `from`, which has to cover
/// `near`.
pub(crate) fn starts_off_level(
    line: &Curve,
    [from, near, to]: [f64; 3],
    up: UnitVec3,
    above: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Curve::Nurbs(n) = line else {
        return Ok(false);
    };
    let knots = n.knots();
    let end = if to > from {
        let next = knots.get(knots.partition_point(|&k| k <= from));
        next.map_or(to, |&k| k.min(to))
    } else {
        let before = knots.partition_point(|&k| k < from).checked_sub(1);
        let last = before.and_then(|i| knots.get(i));
        last.map_or(to, |&k| k.max(to))
    };
    let covers = if to > from {
        from < near && near <= end
    } else {
        end <= near && near < from
    };
    if !covers {
        return Ok(false);
    }
    let start = line.point(from);
    let mut off = false;
    let walked = line.walk_hull(
        from.min(end),
        from.max(end),
        budget,
        stop,
        |points, rounding| {
            off = one_sided(points, rounding, start, up, (above, end < from));
            false
        },
    );
    Ok(read(walked)?.is_some() && off)
}

/// Whether the control heights over `start` along `up` are zero, to the rounding of the points, up to
/// some place and all `above` (or all below) from there on, at least the last: with positive weights the
/// curve is on that side everywhere but at the start.
fn one_sided(
    points: &[Point3],
    rounding: f64,
    start: Point3,
    up: UnitVec3,
    (above, backwards): (bool, bool),
) -> bool {
    let k = up.as_vec().map(Ivl::from) * Ivl::from(if above { 1.0 } else { -1.0 });
    let r = Ivl::new(-rounding, rounding);
    let height = |p: &Point3| {
        let d = p.map(Ivl::from) - start.map(Ivl::from);
        // the point's rounding, and the start's, which is read from the same coordinates
        k.dot(Vec3::new(d.x + r + r, d.y + r + r, d.z + r + r))
    };
    let mut risen = false;
    let mut look = |p: &Point3| {
        let h = height(p);
        if h.lo > 0.0 {
            risen = true;
        } else if risen || h.hi < 0.0 || h.hi.is_nan() {
            return ControlFlow::Break(());
        }
        ControlFlow::Continue(())
    };
    let walked = if backwards {
        points.iter().rev().try_for_each(&mut look)
    } else {
        points.iter().try_for_each(&mut look)
    };
    walked.is_continue() && risen
}

/// The net a face's surface is, or itself.
fn net_of(s: &Surface) -> Surface {
    if let Surface::Procedural(p) = s
        && let Some(net) = p.exact_shared_net()
    {
        return Surface::Nurbs(net.clone());
    }
    s.clone()
}

/// The line of constant parameter of the face `u` is on that the edge is the image of, with its
/// parameters at `run`'s; `None` where the edge runs across the parameters, or the face is no net.
///
/// perf: reads the net's points along the line's degree of rows, charged by their number.
fn line_of(
    u: Use<'_>,
    run: [f64; 3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Curve, [f64; 3])>, BooleanError> {
    let Surface::Nurbs(net) = net_of(u.face().surface()) else {
        return Ok(None);
    };
    // the image is one line of constant parameter: a line of the uv plane along an axis
    let UseGeom::Pcurve {
        curve: Curve2::Line(image),
        ..
    } = u.geom()
    else {
        return Ok(None);
    };
    let way = image.direction();
    let at = run.map(|t| u.uv_at(t));
    let (axis, across, along) = if way.x == 0.0 {
        (ParamAxis::U, at[0].x, at.map(|p| p.y))
    } else if way.y == 0.0 {
        (ParamAxis::V, at[0].y, at.map(|p| p.x))
    } else {
        return Ok(None);
    };
    let other = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let rows = net.knot_vector(axis).degree() + 1;
    let poles = net.knot_vector(other).knots().len();
    budget.charge((rows * poles).div_ceil(64) as u64)?;
    stop.check()?;
    Ok(net
        .iso(axis, across)
        .ok()
        .map(|c| (Curve::Nurbs(Arc::new(c)), along)))
}

/// What [`stays_beside`] is asked of a face.
pub(crate) struct Strip {
    /// The run, in the edge's parameter.
    pub(crate) run: [f64; 2],
    /// How far out from the edge, each way.
    pub(crate) width: f64,
    /// Square to the plane, to the side the edge is on.
    pub(crate) up: Vec3,
    /// How much nearer to the plane than the edge the face may come.
    pub(crate) most: f64,
}

/// Whether `surface` comes nowhere in `strip` nearer to the plane than the edge on it, whose image is
/// `image`, by more than `strip.most`: with `h` the height, `a` the parameter across, `m` the most `|h_a|` is along
/// the edge and `c` the least `h_aa` is over the strip, a way `d` out it falls by no more than
/// `m d - c d^2 / 2`. Both sides of the edge are read, where the surface goes on: which of them the face
/// is on isn't asked.
pub(crate) fn stays_beside(
    surface: &Surface,
    image: &Curve2,
    strip: &Strip,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let surface = net_of(surface);
    let [a, b] = strip.run;
    let held = image.enclose_over(a.min(b), a.max(b));
    // an edge on the surface's own boundary is held a rounding past it
    let domain = surface.domain();
    let within = |t: Ivl, domain: ParamDomain| match domain {
        ParamDomain::Bounded(d) => (t.lo.max(d.min()), t.hi.min(d.max())),
        _ => (t.lo, t.hi),
    };
    let ((u0, u1), (v0, v1)) = (within(held.x, domain.u), within(held.y, domain.v));
    let Some(line) = Extent2d::from_bounds(u0, v0, u1, v1) else {
        return Ok(false);
    };
    let mut partials = |uv: Extent2d| -> Result<_, BooleanError> {
        let Some(patches) = surface.jet_parts(uv, PATCHES) else {
            return Ok(None);
        };
        budget.charge(PATCH_UNITS * patches as u64)?;
        stop.check()?;
        Ok(surface.swept_jet_over(uv))
    };
    let up = strip.up.map(Ivl::from);
    let Some(on_edge) = partials(line)? else {
        return Ok(false);
    };
    // the edge runs along the parameter it covers more of
    let along_u = line.max().x - line.min().x >= line.max().y - line.min().y;
    let across = if along_u { on_edge.sv } else { on_edge.su };
    let slowest = {
        let [x, y, z] = [across.x.mig(), across.y.mig(), across.z.mig()];
        Vec3::new(x, y, z).length() * (1.0 - 8.0 * f64::EPSILON)
    };
    let out = strip.width / slowest;
    if !(slowest > 0.0 && out.is_finite()) {
        return Ok(false);
    }
    let widened = |lo: f64, hi: f64, domain| within(Ivl::new(lo - out, hi + out), domain);
    let (lo, hi) = (line.min(), line.max());
    let (axis, ends) = if along_u {
        (ParamAxis::V, widened(lo.y, hi.y, domain.v))
    } else {
        (ParamAxis::U, widened(lo.x, hi.x, domain.u))
    };
    let wide = if along_u {
        Extent2d::from_bounds(lo.x, ends.0, hi.x, ends.1)
    } else {
        Extent2d::from_bounds(ends.0, lo.y, ends.1, hi.y)
    };
    if !is_smooth_across(&surface, axis, ends) {
        return Ok(false);
    }
    let Some(wide) = wide else {
        return Ok(false);
    };
    let Some(beside) = partials(wide)? else {
        return Ok(false);
    };
    let bends = if along_u { beside.svv } else { beside.suu };
    let slope = Ivl::from(up.dot(across).mag());
    let least = up.dot(bends).lo;
    let d = Ivl::from(ends.1) - Ivl::from(ends.0);
    let falls = if least > 0.0 {
        // the most of `m d - c d^2 / 2` over any `d`
        (slope * slope / (Ivl::from(2.0) * Ivl::from(least))).hi
    } else {
        (slope * d - Ivl::from(0.5 * least) * d * d).hi
    };
    Ok(falls <= strip.most)
}

/// Whether the surface's first partials are continuous from `lo` to `hi` along `axis`, so that the
/// second ones say how the first change: not across a net's knot repeated as often as its degree.
fn is_smooth_across(surface: &Surface, axis: ParamAxis, (lo, hi): (f64, f64)) -> bool {
    let Surface::Nurbs(net) = surface else {
        return true;
    };
    let knots = net.knot_vector(axis);
    let all = knots.knots();
    let inside = all
        .get(all.partition_point(|&k| k <= lo)..all.partition_point(|&k| k < hi))
        .unwrap_or_default();
    let mut at = inside.iter();
    let mut last = None;
    let mut times = 0_usize;
    at.all(|&k| {
        times = if last == Some(k) { times + 1 } else { 1 };
        last = Some(k);
        times < knots.degree()
    })
}
