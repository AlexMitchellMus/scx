// Written for solidcorex. Apache-2.0.
//! The cheap geometry check (research 60 V1, 63 D10): at a fixed set of samples per edge and
//! per use, the geometry fits the structure within the recorded accuracies.
//!
//! - Edges, in id order: each curve's ends lie within its vertices' balls (the pin's Edge
//!   16, 17), and the curve is longer than its own accuracy (Edge 7).
//! - Faces, in id order, each loop and use in order:
//!   - each use's lifted ends lie within its vertices' balls;
//!   - each sample lies in the surface's domain, and lifts onto the edge's curve (onto the
//!     vertex, for a collapsed edge);
//!   - no pcurve jumps across a period between samples (Edgeuse 7);
//!   - at a pole, a pcurve only arrives or leaves: no run along the pole's line (Edgeuse
//!     20, the dog-leg) and no pass through it inside the use (Face 24);
//!   - each loop is closed in uv, so a seam is an edge and a pole's line is a collapsed
//!     edge's pcurve, and turns the way its place in the face says;
//!   - the loops span at most a period in each closed direction.
//!
//! Distances add (truth, and the pin's `tau_e + tau_v`): a curve end is within its edge's
//! reach of the true end and the vertex point within its own reach of the same place, so
//! the two are within the sum. A reach is the recorded accuracy, or the resolution's zone
//! where none is recorded (`None` means within the resolution, 01 §4.1).

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::cert::Recorded;
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::Collapse;
use scx_surface::{Pole, Surface};

use super::{Sel, each};
use crate::finish::GeometryCause;
use crate::id::{EdgeId, FaceId};
use crate::record::{EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, UseGeom};
use crate::tables::Tables;

/// Segments per edge and per use: `SEGMENTS + 1` samples, the ends exact.
const SEGMENTS: usize = 8;

/// Consecutive samples this fraction of a period apart in a closed direction are a jump
/// (the pin's Edgeuse 7 threshold, on its control points).
const JUMP: f64 = 0.9;

/// Probes toward an end at a pole, at `2^-1` to `2^-PROBES` of the interval from it: a
/// dog-leg shorter than an eighth of the use falls between the regular samples.
const PROBES: usize = 10;

/// The slack, relative to the period, on the span of a face's loops in a closed direction:
/// the rounding of a pcurve's ends at a seam, not a distance.
const WRAP_SLACK: f64 = 1e-9;

/// How far an entity may stand from what it stands for.
pub(super) fn reach(recorded: Option<&Arc<Recorded>>, res: Resolution) -> f64 {
    let zone = res.zone().mm();
    recorded.map_or(zone, |r| r.acc.length().mm().max(zone))
}

/// `SEGMENTS + 1` parameters evenly across `over`, its ends exact.
fn params(over: Extent1d) -> [f64; SEGMENTS + 1] {
    let (lo, hi) = (over.min(), over.max());
    let mut ts = [0.0; SEGMENTS + 1];
    for (k, t) in ts.iter_mut().enumerate() {
        *t = match k {
            0 => lo,
            SEGMENTS => hi,
            _ => lo + (hi - lo) * (k as f64 / SEGMENTS as f64),
        };
    }
    ts
}

fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// The surface's speeds `(|S_u|, |S_v|)` at `uv`.
fn speeds(surface: &Surface, uv: Point2) -> (f64, f64) {
    let jet = surface.jet::<1>(uv, [Approach::Above; 2]);
    let len = |d: Option<Vec3>| d.map_or(0.0, Vec3::length);
    (len(jet.get(1, 0)), len(jet.get(0, 1)))
}

/// Whether a loop's joint from `end` to `start` holds within `budget` (3-D) away from any
/// pole: each direction's gap taken to 3-D by that direction's own speed, summed, and the
/// two lifted points themselves, both within `budget`. The larger speed alone, the rule kept
/// within `budget` of a pole, overstates a gap along the slower direction by the ratio of
/// the speeds: a cone's slant gap of 2.3e-7 against a budget of 6e-5 was refused because
/// its turn is 300 times faster (`QK3c`).
pub(crate) fn joint_off_pole(surface: &Surface, end: Point2, start: Point2, budget: f64) -> bool {
    let p = surface.point(end);
    if at_pole(surface, p, budget) {
        return false;
    }
    let (su, sv) = speeds(surface, end);
    (end.x - start.x).abs() * su + (end.y - start.y).abs() * sv <= budget
        && dist(surface.point(start), p) <= budget
}

/// Whether `p` stands within `budget` of one of the surface's [`poles`].
fn at_pole(surface: &Surface, p: Point3, budget: f64) -> bool {
    poles(surface)
        .iter()
        .filter_map(|&i| pole(surface, i))
        .any(|q| dist(q.point, p) <= budget)
}

/// The surface's poles: a sphere's two, a cone's apex, a horn torus's one. A NURBS surface's collapsed
/// boundary rows are not found here (an open question in 63 §6.7).
fn poles(surface: &Surface) -> &'static [usize] {
    match surface {
        Surface::Sphere(_) => &[0, 1],
        Surface::Cone(_) => &[0],
        Surface::Torus(t) if t.pole().is_some() => &[0],
        _ => &[],
    }
}

fn pole(surface: &Surface, i: usize) -> Option<Pole> {
    match surface {
        Surface::Sphere(s) => s.poles().get(i).copied(),
        Surface::Cone(c) => (i == 0).then(|| c.pole()),
        Surface::Torus(t) => t.pole().filter(|_| i == 0),
        _ => None,
    }
}

/// Whether `x` lies outside `dom` by more than `slack` parameter units.
fn outside(dom: &ParamDomain, x: f64) -> f64 {
    match *dom {
        ParamDomain::Bounded(e) => (e.min() - x).max(x - e.max()).max(0.0),
        ParamDomain::AtLeast { from, .. } => (from - x).max(0.0),
        ParamDomain::AtMost { to, .. } => (x - to).max(0.0),
        // A NaN coordinate is outside every domain.
        _ if x.is_nan() => f64::INFINITY,
        _ => 0.0,
    }
}

/// The parameter of `dom` nearest `x`: `x` itself inside it, else the end it is past.
fn nearest_in(dom: &ParamDomain, x: f64) -> f64 {
    match *dom {
        ParamDomain::Bounded(e) => x.clamp(e.min(), e.max()),
        ParamDomain::AtLeast { from, .. } => x.max(from),
        ParamDomain::AtMost { to, .. } => x.min(to),
        _ => x,
    }
}

/// Whether `uv`, past `surface`'s domain, stands within `budget` (3-D) of the surface at the
/// domain's nearest parameter.
///
/// Away from a pole that is the rule of a loop's joint ([`joint_off_pole`]): each
/// direction's overshoot by its own speed at `uv`, summed, and the distance between the two
/// lifted points. The second is the distance itself, so a speed that changes over the
/// overshoot cannot hide one. Where the sum is over the budget the overshoot may still be
/// within it (two that cancel): the enclosed displacement decides ([`displacement`]).
///
/// At a pole, a NURBS side collapsed within `budget` included, a direction may have no speed
/// and any overshoot along it would pass: there the larger overshoot is taken by the larger
/// speed.
fn near_domain(surface: &Surface, uv: Point2, budget: f64) -> bool {
    let dom = surface.domain();
    let over = outside(&dom.u, uv.x).max(outside(&dom.v, uv.y));
    if !over.is_finite() {
        return false;
    }
    let nearest = Point2::new(nearest_in(&dom.u, uv.x), nearest_in(&dom.v, uv.y));
    let (su, sv) = speeds(surface, uv);
    let by_larger = over * su.max(sv) <= budget;
    let by_own = joint_off_pole(surface, uv, nearest, budget);
    if by_larger && by_own {
        return true;
    }
    let collapsed = match surface {
        // a line not decided is taken as a pole
        Surface::Nurbs(n) => n.collapse([nearest.x, nearest.y], budget) != Ok(Collapse::Neither),
        _ => at_pole(surface, surface.point(uv), budget),
    };
    if collapsed {
        return by_larger;
    }
    by_own || displacement(surface, nearest, uv).is_some_and(|d| d <= budget)
}

/// At least the distance between the surface's points at `from` and `to`: the length of
/// `S_u du + S_v dv`, the partials enclosed over the box between them (the mean value form).
/// `None` where they have no enclosure.
fn displacement(surface: &Surface, from: Point2, to: Point2) -> Option<f64> {
    let jet = surface.jet1_over(Extent2d::hull([from, to])?)?;
    let du = Ivl::from(to.x) - Ivl::from(from.x);
    let dv = Ivl::from(to.y) - Ivl::from(from.y);
    let along = |a: Ivl, b: Ivl| a * du + b * dv;
    let d = Vec3::new(
        along(jet.su.x, jet.sv.x),
        along(jet.su.y, jet.sv.y),
        along(jet.su.z, jet.sv.z),
    );
    Some(d.norm().hi)
}

/// Every check on the selected edges, then the selected faces.
pub(super) fn check(
    t: &Tables,
    res: Resolution,
    edges: Sel<'_, EdgeId>,
    faces: Sel<'_, FaceId>,
) -> Result<(), GeometryCause> {
    each(&t.edges, edges, |id, edge| edge_check(t, res, id, edge))?;
    each(&t.faces, faces, |id, face| face_check(t, res, id, face))
}

fn edge_check(
    t: &Tables,
    res: Resolution,
    id: EdgeId,
    edge: &EdgeGeom,
) -> Result<(), GeometryCause> {
    let EdgeShape::Curve { curve, interval } = &edge.shape else {
        return Ok(());
    };
    let re = reach(edge.accuracy.as_ref(), res);
    for (end, t_end) in [(0, interval.min()), (1, interval.max())] {
        let Some(&vertex) = edge.ends.get(end) else {
            continue;
        };
        let Some(v) = t.vertices.get(vertex) else {
            continue;
        };
        let gap = dist(curve.point(t_end), v.point);
        let allowed = re + reach(v.accuracy.as_ref(), res);
        if gap.is_nan() || gap > allowed {
            return Err(GeometryCause::EdgeEndOffVertex {
                edge: id,
                vertex,
                gap: Length::from_mm(gap),
                allowed: Length::from_mm(allowed),
            });
        }
    }
    let ps = params(*interval).map(|s| curve.point(s));
    let length: f64 = ps
        .windows(2)
        .map(|w| match w {
            [a, b] => dist(*a, *b),
            _ => 0.0,
        })
        .sum();
    if length.is_nan() || length <= re {
        return Err(GeometryCause::EdgeTooShort {
            edge: id,
            length: Length::from_mm(length),
            allowed: Length::from_mm(re),
        });
    }
    Ok(())
}

/// A use's uv ends, in its own direction, and the 3-D budget of each: its bound's reach,
/// its edge's and the reach of the vertex that end stands at.
struct Joint {
    start: Point2,
    end: Point2,
    start_budget: f64,
    end_budget: f64,
}

fn face_check(
    t: &Tables,
    res: Resolution,
    id: FaceId,
    face: &FaceRecord,
) -> Result<(), GeometryCause> {
    let surface = &face.surface;
    let dom = surface.domain();
    // The hull of every sample, per closed direction.
    let mut hull: [Option<(f64, f64)>; 2] = [None, None];
    let mut grow = |uv: Point2| {
        for (h, x) in hull.iter_mut().zip([uv.x, uv.y]) {
            *h = Some(h.map_or((x, x), |(lo, hi)| (lo.min(x), hi.max(x))));
        }
    };
    let mut rings: Vec<Vec<Point2>> = Vec::with_capacity(face.loops.len());
    for (lp, l) in face.loops.iter().enumerate() {
        let mut joints: Vec<Joint> = Vec::with_capacity(l.uses.len());
        // The loop's samples in its own direction, each use's last left to the next.
        let mut ring: Vec<Point2> = Vec::with_capacity(l.uses.len() * SEGMENTS);
        let mut has_area = false;
        for u in &l.uses {
            let Some(edge) = t.edges.get(u.edge) else {
                continue;
            };
            let joint = use_check(t, res, id, face, u, edge, &mut ring)?;
            has_area |= matches!(edge.shape, EdgeShape::Curve { .. });
            grow(joint.start);
            joints.push(joint);
        }
        for p in &ring {
            grow(*p);
        }
        closure(surface, id, lp, &joints)?;
        if has_area {
            let area = shoelace(&ring);
            // The first loop may run clockwise only on a surface with a direction without
            // both ends: the face then has no outer loop and is unbounded.
            let open = [dom.u, dom.v].iter().any(|d| {
                matches!(
                    d,
                    ParamDomain::AtLeast { .. }
                        | ParamDomain::AtMost { .. }
                        | ParamDomain::Unbounded
                )
            });
            let ok_for = |outer: bool| if lp == 0 { outer || open } else { !outer };
            let mut ok = if lp == 0 {
                area > 0.0 || (open && area < 0.0)
            } else {
                area < 0.0
            };
            // Where the sampled polygon's sign refuses the loop, its certified sign decides
            // (EC2: a chord's sag can turn a thin loop's polygon): the face's own where it
            // has one loop (a cell, filled on first read), else the loop's alone. A valid
            // body whose polygons agree does no more work.
            if !ok {
                let outer = if face.loops.len() == 1 {
                    face.is_bounded_region()
                } else {
                    l.is_outer(surface)
                };
                ok = outer.is_some_and(ok_for);
            }
            // Asked only where the area's sign refused it, so a valid body does no more work.
            if !ok && !self_reverse(l) {
                return Err(GeometryCause::LoopOrientation { face: id, lp });
            }
        }
        rings.push(ring);
    }
    for (direction, (d, h)) in [dom.u, dom.v].iter().zip(hull).enumerate() {
        if let (Some(period), Some(h)) = (d.period(), h)
            && too_wide(period, h, &rings, direction)
            && !one_place(surface, &rings, direction, period, h, res)
        {
            return Err(GeometryCause::FaceWraps {
                face: id,
                direction,
            });
        }
    }
    Ok(())
}

/// Whether the loops' span past the period in the closed direction `k` is one place: at
/// every sample, the point that far back along `k` lies within the zone of it. A loop
/// whose vertex at a seam stands off the seam by less than the zone (a merged point's gap
/// within the resolution, recorded as exact) spans the period by that much in uv, and
/// within the zone two places are one. A span past by half the period or more is a wrap
/// whatever its points (a whole extra turn lands every point on itself).
fn one_place(
    surface: &Surface,
    rings: &[Vec<Point2>],
    k: usize,
    period: f64,
    (lo, hi): (f64, f64),
    res: Resolution,
) -> bool {
    let over = hi - lo - period;
    let zone = res.zone().mm();
    // Past by half the period or more is another turn, however close its points.
    over.is_finite()
        && over < 0.5 * period
        && rings.iter().flatten().all(|p| {
            let q = if k == 0 {
                Point2::new(p.x - over, p.y)
            } else {
                Point2::new(p.x, p.y - over)
            };
            dist(surface.point(*p), surface.point(q)) <= zone
        })
}

/// Whether loops whose samples span `(lo, hi)` along the closed direction `k` of period
/// `period`, and whose rings are `rings`, cover some row more than once: the face wraps.
fn too_wide(period: f64, (lo, hi): (f64, f64), rings: &[Vec<Point2>], k: usize) -> bool {
    hi - lo > period * (1.0 + WRAP_SLACK) && widest_row(rings, k) > period * (1.0 + WRAP_SLACK)
}

/// The first of a pcurve's samples `uvs` that is [`JUMP`] of a period or more from the one
/// before it, in a closed direction of `domain`.
fn jump(domain: UvDomain, uvs: &[Point2; SEGMENTS + 1]) -> Option<usize> {
    let far = |d: &ParamDomain, delta: f64| d.period().is_some_and(|p| delta.abs() >= JUMP * p);
    uvs.windows(2)
        .position(|w| matches!(w, [a, b] if far(&domain.u, b.x - a.x) || far(&domain.v, b.y - a.y)))
        .map(|k| k + 1)
}

/// Whether the check would find a jump ([`GeometryCause::PeriodJump`]) in the pcurve `curve`
/// over `interval`, from the same samples: one of more turns than they can follow.
pub(crate) fn jumps(domain: UvDomain, curve: &Curve2, interval: Extent1d) -> bool {
    jump(domain, &params(interval).map(|t| curve.point(t))).is_some()
}

/// Per direction of `domain`, whether `loops` (their uses' pcurves; a point use adds its
/// point, as `use_check` does) wrap there as the check finds it ([`GeometryCause::FaceWraps`]), from the same
/// samples: for a writer to change only a face the check would refuse.
pub(crate) fn wraps(domain: UvDomain, loops: &[LoopRecord]) -> [bool; 2] {
    let mut hull: [Option<(f64, f64)>; 2] = [None, None];
    let rings: Vec<Vec<Point2>> = loops
        .iter()
        .map(|l| {
            let mut ring = Vec::with_capacity(l.uses.len() * SEGMENTS);
            for u in &l.uses {
                let uvs = match &u.geom {
                    UseGeom::Point(p) => {
                        ring.push(*p);
                        continue;
                    }
                    UseGeom::Pcurve { curve, interval } => {
                        params(*interval).map(|t| curve.point(t))
                    }
                };
                match u.sense {
                    Sense::Forward => ring.extend(uvs.iter().take(SEGMENTS)),
                    Sense::Reversed => ring.extend(uvs.iter().rev().take(SEGMENTS)),
                }
            }
            ring
        })
        .collect();
    for uv in rings.iter().flatten() {
        for (h, x) in hull.iter_mut().zip([uv.x, uv.y]) {
            *h = Some(h.map_or((x, x), |(lo, hi)| (lo.min(x), hi.max(x))));
        }
    }
    let mut out = [false; 2];
    for (k, (d, h)) in [domain.u, domain.v].iter().zip(hull).enumerate() {
        if let (Some(period), Some(h), Some(o)) = (d.period(), h, out.get_mut(k)) {
            *o = too_wide(period, h, &rings, k);
        }
    }
    out
}

/// The widest the face is along the closed direction `k` (`0` for `u`) at any one value
/// of the other: the length of the row inside its loops, each loop a closed polygon of its
/// samples (`closure` holds them closed in uv). A face whose loops' hull spans more than a
/// period may still cover each row once: a seam sheared along the face (a cylinder's seam
/// twisted to a helix) makes its strip a parallelogram, a period wide in every row. It
/// overlaps itself only where a row is wider than a period.
///
/// The row's length is the signed sum of where the loops' segments cross it (`+` going up
/// the other direction, `-` going down: a counter-clockwise outer loop's right side less its
/// left, each hole taking its own width off), linear in the row between two samples' rows,
/// so its largest is at a sample's row: read at two inner points of each gap and carried
/// to its ends. Rows within a billionth of the height are taken as one, so no read falls
/// across a segment flat to rounding.
fn widest_row(rings: &[Vec<Point2>], k: usize) -> f64 {
    let split = |p: &Point2| if k == 0 { (p.x, p.y) } else { (p.y, p.x) };
    let mut rows: Vec<f64> = rings.iter().flatten().map(|p| split(p).1).collect();
    rows.sort_by(f64::total_cmp);
    // Rows nearer than a billionth of the face's height are one: between them lie only
    // segments flat to rounding (a rim's samples), whose crossings rounding decides.
    let tol = match (rows.first(), rows.last()) {
        (Some(lo), Some(hi)) => (hi - lo) * 1e-9,
        _ => 0.0,
    };
    rows.dedup_by(|b, a| *b - *a <= tol);
    let sum = |c: f64| -> f64 {
        let mut s = 0.0;
        for ring in rings {
            let n = ring.len();
            for i in 0..n {
                let (Some(p), Some(q)) = (ring.get(i), ring.get((i + 1) % n)) else {
                    continue;
                };
                let ((pa, pb), (qa, qb)) = (split(p), split(q));
                if (pb <= c) != (qb <= c) {
                    let x = pa + (c - pb) / (qb - pb) * (qa - pa);
                    s += if qb > pb { x } else { -x };
                }
            }
        }
        s
    };
    let mut widest = 0.0_f64;
    for w in rows.windows(2) {
        let &[lo, hi] = w else { continue };
        let (s1, s2) = (sum(lo + 0.25 * (hi - lo)), sum(lo + 0.75 * (hi - lo)));
        let step = 0.5 * (s2 - s1);
        let ends = [(s1 - step).abs(), (s2 + step).abs()];
        // A row not finite reads as wider than any period.
        if !ends.iter().all(|e| e.is_finite()) {
            return f64::INFINITY;
        }
        widest = ends.into_iter().fold(widest, f64::max);
    }
    widest
}

/// Twice the signed area of the closed polygon `ring`.
fn shoelace(ring: &[Point2]) -> f64 {
    let n = ring.len();
    (0..n)
        .filter_map(|i| Some((ring.get(i)?, ring.get((i + 1) % n)?)))
        .map(|(a, b)| a.x * b.y - b.x * a.y)
        .sum()
}

/// Whether `l` is its own reverse: each use is matched by another use of the loop along the
/// same edge the other way with the same image in uv (a slit, or a tree of slits). Read
/// backwards, such a loop is the same uses, so it has no way to turn; its area is zero in
/// exact arithmetic and its computed sign is rounding. A seam's two uses have different
/// pcurves, so a loop up a seam and back is not one: it encloses a period's strip.
fn self_reverse(l: &LoopRecord) -> bool {
    let mut paired = vec![false; l.uses.len()];
    for (i, u) in l.uses.iter().enumerate() {
        if paired.get(i) == Some(&true) {
            continue;
        }
        let partner = l.uses.iter().enumerate().skip(i + 1).find(|(j, w)| {
            paired.get(*j) == Some(&false)
                && w.edge == u.edge
                && w.sense == u.sense.reversed()
                && w.geom == u.geom
        });
        let Some((j, _)) = partner else {
            return false;
        };
        for k in [i, j] {
            if let Some(p) = paired.get_mut(k) {
                *p = true;
            }
        }
    }
    !l.uses.is_empty()
}

/// Each use ends where the next starts in uv, within the budgets of the two ends that meet
/// (`a`'s end and `b`'s start, both at the vertex they share) taken to uv by the surface's
/// larger speed there: the tighter of the two, so a pole's line is crossed only by a
/// pcurve along it. Away from a pole, [`joint_off_pole`]'s per-direction reading holds too.
fn closure(
    surface: &Surface,
    id: FaceId,
    lp: usize,
    joints: &[Joint],
) -> Result<(), GeometryCause> {
    let n = joints.len();
    for (i, a) in joints.iter().enumerate() {
        let Some(b) = joints.get((i + 1) % n) else {
            continue;
        };
        let gap = (a.end.x - b.start.x).abs().max((a.end.y - b.start.y).abs());
        if gap == 0.0 {
            continue;
        }
        let (su, sv) = speeds(surface, a.end);
        let speed = su.max(sv);
        let allowed = if speed > 0.0 {
            (a.end_budget + b.start_budget) / speed
        } else {
            0.0
        };
        let budget = a.end_budget + b.start_budget;
        if gap.is_nan() || (gap > allowed && !joint_off_pole(surface, a.end, b.start, budget)) {
            return Err(GeometryCause::LoopOpenInUv {
                face: id,
                lp,
                at: i,
                gap,
                allowed,
            });
        }
    }
    Ok(())
}

/// One use's checks; pushes its samples onto `ring` and gives its joint.
fn use_check(
    t: &Tables,
    res: Resolution,
    id: FaceId,
    face: &FaceRecord,
    u: &EdgeUse,
    edge: &EdgeGeom,
    ring: &mut Vec<Point2>,
) -> Result<Joint, GeometryCause> {
    let surface = &face.surface;
    let dom = surface.domain();
    let rb = reach(u.bound.as_ref(), res);
    let re = reach(edge.accuracy.as_ref(), res);
    let (first, last) = (edge.start(u.sense), edge.end(u.sense));
    let vertex = |v| {
        t.vertices
            .get(v)
            .map(|r| (r.point, reach(r.accuracy.as_ref(), res)))
    };
    let cause = |at: f64| (id, u.edge, u.sense, at);
    let off_domain = |uv: Point2, at: f64| -> Result<(), GeometryCause> {
        let off = outside(&dom.u, uv.x).max(outside(&dom.v, uv.y));
        if off > 0.0 && !near_domain(surface, uv, rb) {
            let (face, edge, sense, at) = cause(at);
            return Err(GeometryCause::OutsideDomain {
                face,
                edge,
                sense,
                at,
            });
        }
        Ok(())
    };
    let end_off = |uv: Point2, v, at: f64| -> Result<f64, GeometryCause> {
        let Some((p, rv)) = vertex(v) else {
            return Ok(rb + re);
        };
        let gap = dist(surface.point(uv), p);
        let allowed = rb + re + rv;
        if gap.is_nan() || gap > allowed {
            let (face, edge, sense, _) = cause(at);
            return Err(GeometryCause::UseEndOffVertex {
                face,
                edge,
                sense,
                vertex: v,
                gap: Length::from_mm(gap),
                allowed: Length::from_mm(allowed),
            });
        }
        Ok(allowed)
    };
    let (curve, interval) = match &u.geom {
        UseGeom::Point(p) => {
            off_domain(*p, 0.0)?;
            let start_budget = end_off(*p, first, 0.0)?;
            let end_budget = end_off(*p, last, 0.0)?;
            ring.push(*p);
            return Ok(Joint {
                start: *p,
                end: *p,
                start_budget,
                end_budget,
            });
        }
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    let ts = params(interval);
    let uvs = ts.map(|s| curve.point(s));
    let (t_first, uv_first, t_last, uv_last) = match u.sense {
        Sense::Forward => (ts[0], uvs[0], ts[SEGMENTS], uvs[SEGMENTS]),
        Sense::Reversed => (ts[SEGMENTS], uvs[SEGMENTS], ts[0], uvs[0]),
    };
    let start_budget = end_off(uv_first, first, t_first)?;
    let end_budget = end_off(uv_last, last, t_last)?;
    for (&s, &uv) in ts.iter().zip(&uvs) {
        off_domain(uv, s)?;
        let lift = surface.point(uv);
        let (target, allowed) = match &edge.shape {
            EdgeShape::Curve { curve: c, .. } => (Some(c.point(s)), rb),
            EdgeShape::Collapsed => match vertex(first) {
                Some((p, rv)) => (Some(p), rb + re + rv),
                None => (None, 0.0),
            },
        };
        if let Some(target) = target {
            let gap = dist(lift, target);
            if gap.is_nan() || gap > allowed {
                let (face, edge, sense, at) = cause(s);
                return Err(GeometryCause::PcurveOffEdge {
                    face,
                    edge,
                    sense,
                    at,
                    gap: Length::from_mm(gap),
                    allowed: Length::from_mm(allowed),
                });
            }
        }
    }
    if let Some(k) = jump(dom, &uvs) {
        let (face, edge, sense, at) = cause(ts.get(k).copied().unwrap_or(0.0));
        return Err(GeometryCause::PeriodJump {
            face,
            edge,
            sense,
            at,
        });
    }
    if matches!(edge.shape, EdgeShape::Curve { .. }) {
        for &i in poles(surface) {
            if let Some(p) = pole(surface, i) {
                pole_check(surface, p, rb + re, curve, &ts, &uvs, cause)?;
            }
        }
    }
    match u.sense {
        Sense::Forward => ring.extend(uvs.iter().take(SEGMENTS)),
        Sense::Reversed => ring.extend(uvs.iter().rev().take(SEGMENTS)),
    }
    Ok(Joint {
        start: uv_first,
        end: uv_last,
        start_budget,
        end_budget,
    })
}

/// The pole rules for one pcurve of an edge with a curve. A sample is at the pole when it
/// lifts within `tol` of it. A use may arrive at or leave the pole at an end; then every
/// sample at the pole near that end (the regular samples nearer it than the other end, and
/// probes toward it) has the end's `u`, within `tol` taken to uv by the surface's `v` speed
/// there; one that does not runs along the pole's line (a dog-leg). A use with no end at
/// the pole and a regular sample at it passes the pole inside itself.
fn pole_check(
    surface: &Surface,
    p: Pole,
    tol: f64,
    curve: &Curve2,
    ts: &[f64; SEGMENTS + 1],
    uvs: &[Point2; SEGMENTS + 1],
    cause: impl Fn(f64) -> (FaceId, EdgeId, Sense, f64),
) -> Result<(), GeometryCause> {
    let at_pole = |uv: Point2| dist(surface.point(uv), p.point) <= tol;
    let ends = [(0, ts[0], uvs[0]), (SEGMENTS, ts[SEGMENTS], uvs[SEGMENTS])];
    let on: [bool; 2] = ends.map(|(_, _, uv)| at_pole(uv));
    if on == [false, false] {
        for (&s, &uv) in ts.iter().zip(uvs).take(SEGMENTS).skip(1) {
            if at_pole(uv) {
                let (face, edge, sense, at) = cause(s);
                return Err(GeometryCause::PoleNotVertex {
                    face,
                    edge,
                    sense,
                    at,
                });
            }
        }
        return Ok(());
    }
    let span = ts[SEGMENTS] - ts[0];
    for (side, &(k_end, t_end, uv_end)) in ends.iter().enumerate() {
        if !on.get(side).copied().unwrap_or(false) {
            continue;
        }
        let (_, sv) = speeds(surface, Point2::new(uv_end.x, p.v));
        let tol_u = if sv > 0.0 { tol / sv } else { 0.0 };
        let toward = if side == 0 { 1.0 } else { -1.0 };
        // The regular samples on this end's half, then the probes toward it.
        let half = ts
            .iter()
            .zip(uvs)
            .enumerate()
            .filter(|&(k, _)| k.abs_diff(k_end) * 2 <= SEGMENTS)
            .map(|(_, (&s, &uv))| (s, uv));
        // Halving is exact, so the probes are the same on every platform.
        let probes = (0..PROBES).scan(span, |h, _| {
            *h *= 0.5;
            let s = t_end + toward * *h;
            Some((s, curve.point(s)))
        });
        for (s, uv) in half.chain(probes) {
            let du = (uv.x - uv_end.x).abs();
            if at_pole(uv) && (du.is_nan() || du > tol_u) {
                let (face, edge, sense, at) = cause(s);
                return Err(GeometryCause::DogLeg {
                    face,
                    edge,
                    sense,
                    at,
                });
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_curve::{Curve2, Line2};
    use scx_num::frame::Frame;
    use scx_num::vector2d::Vec2;
    use scx_surface::Sphere;
    use scx_testkit::topology::{dog_leg, passes_pole};

    fn sphere() -> Surface {
        Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap())
    }

    fn uv_line(o: (f64, f64), d: (f64, f64)) -> Curve2 {
        Curve2::Line(Line2::new(Point2::new(o.0, o.1), Vec2::new(d.0, d.1)).unwrap())
    }

    /// The pole rules for `curve` over `[0, 1]` on the unit sphere, both poles.
    fn poles_of(curve: &Curve2) -> Result<(), GeometryCause> {
        let s = sphere();
        let ts = params(Extent1d::new(0.0, 1.0).unwrap());
        let uvs = ts.map(|t| curve.point(t));
        let cause = |at| (FaceId::from_raw(0), EdgeId::from_raw(0), Sense::Forward, at);
        for &i in poles(&s) {
            if let Some(p) = pole(&s, i) {
                pole_check(&s, p, 2e-5, curve, &ts, &uvs, cause)?;
            }
        }
        Ok(())
    }

    /// The oracle's verdicts on 1001 samples of `curve` at the north pole: (dog-leg, pass).
    fn oracle(curve: &Curve2) -> (bool, bool) {
        let uv: Vec<[f64; 2]> = (0..=1000)
            .map(|k| {
                let p = curve.point(f64::from(k) / 1000.0);
                [p.x, p.y]
            })
            .collect();
        (
            dog_leg(&uv, 1.0, 1e-12, 1e-12).is_some(),
            passes_pole(&uv, 1.0, 1e-12).is_some(),
        )
    }

    /// The degree one patch on `c`: its corners at (0, 0), (0, 1), (1, 0) and (1, 1).
    fn patch(c: [[f64; 3]; 4]) -> Surface {
        let line = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = scx_nurbs_surface::Net::new(2, 2, c.to_vec()).unwrap();
        let n = scx_nurbs_surface::NurbsSurface::new(line(), line(), net, None).unwrap();
        Surface::Nurbs(Arc::new(n))
    }

    /// A flat patch 50 long in `u` and 2 in `v`, the budget 1e-5: an overshoot is off the
    /// domain by its own direction's speed.
    #[test]
    fn an_overshoot_is_measured_by_its_own_directions_speed() {
        let s = patch([
            [0.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [50.0, 0.0, 0.0],
            [50.0, 2.0, 0.0],
        ]);
        let near = |u: f64, v: f64| near_domain(&s, Point2::new(u, v), 1e-5);
        // 8e-6 along v, and the same parameters along u: 2e-4
        assert!(near(0.5, 1.0 + 4e-6) && near(0.5, -4e-6));
        assert!(!near(1.0 + 4e-6, 0.5) && !near(-4e-6, 0.5));
        // just over and just under the budget, each way
        assert!(!near(0.5, 1.0 + 5.1e-6) && !near(0.5, -5.1e-6));
        assert!(near(0.5, 1.0 + 4.9e-6) && near(0.5, -4.9e-6));
        assert!(!near(1.0 + 2.04e-7, 0.5) && !near(-2.04e-7, 0.5));
        assert!(near(1.0 + 1.96e-7, 0.5) && near(-1.96e-7, 0.5));
        assert!(!near(0.5, f64::INFINITY));
    }

    /// Both directions past the domain of a square patch, the budget 1e-5: 6e-6 each is
    /// 8.5e-6 off it (the sum, 1.2e-5, is over); 8e-6 each is 1.13e-5 off it, which the
    /// larger overshoot alone would take as 8e-6.
    #[test]
    fn two_overshoots_are_off_by_their_displacement() {
        let s = patch([
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ]);
        let near = |d: f64| near_domain(&s, Point2::new(1.0 + d, 1.0 + d), 1e-5);
        assert!(near(4e-6) && near(6e-6) && !near(8e-6));
        let d = displacement(
            &s,
            Point2::new(1.0, 1.0),
            Point2::new(1.0 + 3e-6, 1.0 + 4e-6),
        );
        assert!((d.unwrap() - 5e-6).abs() < 1e-14);
    }

    /// At a pole the larger speed decides: a patch whose side `v = 0` is one point has no
    /// speed along `u` there, and an overshoot of a half in `u` moves nothing, but is
    /// outside.
    #[test]
    fn at_a_pole_the_larger_speed_decides() {
        let o = [0.0; 3];
        let s = patch([o, [0.0, 1.0, 0.0], o, [1.0, 1.0, 0.0]]);
        let near = |u: f64, v: f64| near_domain(&s, Point2::new(u, v), 1e-5);
        let (su, _) = speeds(&s, Point2::new(1.5, 0.0));
        assert!(su <= 0.0);
        assert!(!near(1.5, 0.0) && !near(1.0 + 1e-4, 0.0));
        assert!(near(1.0 + 1e-6, 0.0));
        // a sphere's: past the north pole by 1e-4 and by 1e-6
        let ball = sphere();
        let top = poles_at(&ball);
        assert!(!near_domain(&ball, Point2::new(0.3, top + 1e-4), 1e-5));
        assert!(near_domain(&ball, Point2::new(0.3, top + 1e-6), 1e-5));
    }

    /// The largest `v` of a sphere's domain: its north pole.
    fn poles_at(s: &Surface) -> f64 {
        match s.domain().v {
            ParamDomain::Bounded(e) => e.max(),
            _ => f64::NAN,
        }
    }

    /// Two uses meeting at the origin of the world plane (speed 1). `a` ends there within
    /// `a_end`; `b` starts `gap` along u within `b_start` and ends far off within `b_end`.
    fn joint(gap: f64, a_end: f64, b_start: f64, b_end: f64) -> Result<(), GeometryCause> {
        let plane = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let at = |x: f64| Point2::new(x, 0.0);
        let joints = [
            Joint {
                start: at(-1.0),
                end: at(0.0),
                start_budget: 0.0,
                end_budget: a_end,
            },
            Joint {
                start: at(gap),
                end: at(-1.0),
                start_budget: b_start,
                end_budget: b_end,
            },
        ];
        closure(&plane, FaceId::from_raw(0), 0, &joints)
    }

    #[test]
    fn a_joint_is_measured_by_the_ends_that_meet() {
        // The joint is between `a`'s end and `b`'s start, which stand at one vertex: its
        // budgets are theirs. `b`'s far end, at another vertex, does not count.
        assert_eq!(joint(1.5e-4, 1e-4, 1e-4, 1e-6), Ok(()));
        assert!(matches!(
            joint(1.5e-4, 1e-4, 1e-6, 1e-4),
            Err(GeometryCause::LoopOpenInUv { at: 0, .. })
        ));
    }

    #[test]
    fn a_pcurve_arriving_at_a_pole_passes() {
        let up = uv_line((0.25, 0.5), (0.0, 0.5));
        assert_eq!(poles_of(&up), Ok(()));
        assert_eq!(oracle(&up), (false, false));
    }

    #[test]
    fn a_pcurve_along_a_poles_line_is_a_dog_leg() {
        // Every sample lifts to the north pole; the use's u moves from 0 to 1/2.
        let leg = uv_line((0.0, 1.0), (0.5, 0.0));
        assert!(matches!(
            poles_of(&leg),
            Err(GeometryCause::DogLeg { at, .. }) if at == 0.125
        ));
        assert_eq!(oracle(&leg), (true, false));
    }

    #[test]
    fn a_pcurve_through_a_pole_inside_the_use_is_refused() {
        // Up through v = 1 at t = 1/2, neither end at the pole.
        let through = uv_line((0.25, 0.5), (0.0, 1.0));
        assert!(matches!(
            poles_of(&through),
            Err(GeometryCause::PoleNotVertex { at, .. }) if at == 0.5
        ));
        assert_eq!(oracle(&through), (false, true));
    }

    #[test]
    fn a_sheared_strip_is_a_period_wide_in_every_row_and_two_turns_are_two() {
        // A cylinder's wall with its seam twisted to a helix: a parallelogram a period wide,
        // sheared 7.5 along it over a height of 3, its hull wider than the period.
        let period = 4.0 * core::f64::consts::PI;
        let p = |u: f64, v: f64| Point2::new(u, v);
        let strip = vec![
            p(0.0, 0.0),
            p(period, 0.0),
            p(period + 7.5, 3.0),
            p(7.5, 3.0),
        ];
        let w = widest_row(&[strip], 0);
        assert!((w - period).abs() < 1e-12 * period, "{w}");
        // Its rims sampled flat to rounding still read one row each.
        let rim = vec![
            p(0.0, 0.0),
            p(0.5 * period, -4e-16),
            p(period, 0.0),
            p(period + 7.5, 3.0),
            p(7.5, 3.0),
        ];
        let w = widest_row(&[rim], 0);
        assert!((w - period).abs() < 1e-9 * period, "{w}");
        // Twice round, unsheared: every row two periods wide.
        let twice = vec![
            p(0.0, 0.0),
            p(2.0 * period, 0.0),
            p(2.0 * period, 3.0),
            p(0.0, 3.0),
        ];
        let w = widest_row(&[twice], 0);
        assert!((w - 2.0 * period).abs() < 1e-12 * period, "{w}");
        // A hole takes its width off its rows; the same read across `v` (direction 1).
        let outer = vec![p(0.0, 0.0), p(3.0, 0.0), p(3.0, period), p(0.0, period)];
        let hole = vec![p(1.0, 1.0), p(1.0, 2.0), p(2.0, 2.0), p(2.0, 1.0)];
        let w = widest_row(&[outer, hole], 1);
        assert!((w - period).abs() < 1e-12 * period, "{w}");
    }

    /// A use of edge `e` along `curve` over `[0, 1]`.
    fn use_of(e: u32, sense: Sense, curve: Curve2) -> EdgeUse {
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        EdgeUse::new(
            EdgeId::from_raw(e),
            sense,
            UseGeom::Pcurve { curve, interval },
        )
    }

    /// A slit (one edge out and back on one pcurve) and a tree of slits are their own
    /// reverse in either order; a seam up and back on its two pcurves, a loop of distinct
    /// edges, an unmatched use, and an empty loop are not (81 §39).
    #[test]
    fn only_a_loop_of_paired_uses_on_one_pcurve_is_its_own_reverse() {
        let (f, r) = (Sense::Forward, Sense::Reversed);
        let slit = |a: Sense| {
            let l = uv_line((0.3, 0.5), (0.4, 0.0));
            LoopRecord::new(vec![use_of(0, a, l.clone()), use_of(0, a.reversed(), l)])
        };
        assert!(self_reverse(&slit(f)));
        assert!(self_reverse(&slit(r)));
        // A T: three edges from (0.5, 0.5), each out and back.
        let arms = [(0.2, 0.0), (0.0, 0.2), (-0.2, 0.0)].map(|d| uv_line((0.5, 0.5), d));
        let tree: Vec<EdgeUse> = (0u32..3)
            .zip(&arms)
            .flat_map(|(e, c)| [use_of(e, f, c.clone()), use_of(e, r, c.clone())])
            .collect();
        assert!(self_reverse(&LoopRecord::new(tree)));
        let seam = LoopRecord::new(vec![
            use_of(0, f, uv_line((1.0, 0.0), (0.0, 1.0))),
            use_of(0, r, uv_line((0.0, 0.0), (0.0, 1.0))),
        ]);
        assert!(!self_reverse(&seam));
        let triangle = LoopRecord::new(vec![
            use_of(0, f, uv_line((0.0, 0.0), (1.0, 0.0))),
            use_of(1, f, uv_line((1.0, 0.0), (-1.0, 1.0))),
            use_of(2, f, uv_line((0.0, 1.0), (0.0, -1.0))),
        ]);
        assert!(!self_reverse(&triangle));
        let l = uv_line((0.3, 0.5), (0.4, 0.0));
        let same_way = LoopRecord::new(vec![use_of(0, f, l.clone()), use_of(0, f, l)]);
        assert!(!self_reverse(&same_way));
        assert!(!self_reverse(&LoopRecord::new(Vec::new())));
    }
}
