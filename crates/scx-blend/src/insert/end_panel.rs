// Written for solidcorex. Apache-2.0.
//! Two sections crossing on the flat end of a previous blend.
//!
//! The old section and the new one bound the step between the
//! two strips. Where they cross twice the step changes sides
//! between the crossings. Its boundary there is a two-edge loop
//! on the same plane facing the other way. Neither strip's
//! surface nor its trim changes, only its section is split.
//!
//! That holds only where the old strip stands in front of the end
//! and the new one behind it, in the material. An old strip behind
//! the end too (a hollow round cut across) is broken through by the
//! new one: no step to split, and the ordinary end test refuses it.
//! The way the old strip starts at the crossings ([`stands_in_front`])
//! turns such an end away before anything is built. It says nothing
//! of where the strip goes from there: one may come back through the
//! plane and meet the other far from the end, and the two share
//! vertices, so no later check of the insert asks the pair.
//!
//! So the two strips are read again on the finished body ([`check`]).
//! Each is known to keep to its side of the plane only to within what
//! its boundary is known to, so the two could still meet in that thin
//! band, anywhere. Where each strip only rises from its sections
//! ([`keeps_side`]), the band holds nothing of it but the part beside
//! its section, and where the sections come that near each other only
//! at their crossings ([`meets_at`]) the strips meet nowhere else.
//! Any other pair is asked of the intersector. That is not asked first:
//! it can stall just past the plane, where the two surfaces run close
//! together, on a body that is right (row `PF9790`: a round of 0.4 and a
//! chamfer of 0.23).

use super::Insert;
use crate::{InsertError, Rib, TraceError};
use scx_brep::{
    Brep, Document, Edge, EdgeId, EdgeShape, Face, FaceId, FaceRecord, LoopRecord, Origin, VertexId,
};
use scx_curve::{Curve, CurveError, HeightReach, Inversion, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Plane, Surface};
use std::sync::Arc;

pub(crate) fn is_strip(surface: &Surface) -> bool {
    matches!(surface, Surface::Procedural(p) if matches!(p.definition(),Definition::Blend(_)))
}

pub(crate) struct Panel {
    face: FaceId,
    old: EdgeId,
    hits: [[f64; 2]; 2],
}

impl Panel {
    /// Only a single cut across a triangular end. Its opposite
    /// edge is untouched and the other two edges are the sides
    /// on which the new section ends.
    pub(crate) fn read(
        body: &Brep,
        face: Face<'_>,
        tip: VertexId,
        old: Edge<'_>,
        rib: &Rib,
        [zone, reach]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, InsertError> {
        let Surface::Plane(plane) = face.surface() else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = old.shape() else {
            return Ok(None);
        };
        if face.loops().len() != 1
            || face.uses().take(4).count() != 3
            || old.ends().contains(&tip)
            || !matches!((curve, rib.curve()), (Curve::Nurbs(_), Curve::Nurbs(_)))
        {
            return Ok(None);
        }
        let n = plane.frame().z().as_vec();
        let sections = [(curve, *interval), (rib.curve(), rib.over())];
        let Some([a, b]) = crossings(sections, n, [zone, reach], budget, stop)? else {
            return Ok(None);
        };
        for [t, _] in [a, b] {
            if !stands_in_front(body, face.id(), old.id(), t, n, budget, stop)? {
                return Ok(None);
            }
        }
        Ok(Some(Self {
            face: face.id(),
            old: old.id(),
            hits: [a, b],
        }))
    }
}

/// The two places where the sections `old` and `new`, on one plane of unit normal `n`, change
/// sides, each by its parameter on either; `None` where they do not cross just twice, clear of
/// every end by `reach`.
///
/// Asked at the resolution `zone`, not at `reach`: two crossings between which the sections stay
/// within the distance asked are one point, and a sliver wider than the resolution left whole
/// is a loop that crosses itself. A meeting is a near approach, not yet a crossing: `old` must
/// stand on opposite sides of `new` before and after each ([`side`]).
fn crossings(
    [(old, on), (new, over)]: [(&Curve, Extent1d); 2],
    n: Vec3,
    [zone, reach]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[[f64; 2]; 2]>, InsertError> {
    stop.check()?;
    // The search has a share of its own. One that runs out leaves the end to the ordinary trim;
    // the caller's own budget running out is an error, from the charge.
    let mut share = Budget::new(crate::end_fits::WORK.min(budget.remaining()));
    let met = old.meetings(on, new, over, zone, &mut share, stop);
    budget.charge(share.used())?;
    let found = match met {
        Ok(x) if x.proved => x,
        Err(CurveError::Stopped) => return Err(InsertError::Stopped),
        _ => return Ok(None),
    };
    let [Meeting::Point { t: a, .. }, Meeting::Point { t: b, .. }] = found.meets[..] else {
        return Ok(None);
    };
    let ends = [
        old.point(on.min()),
        old.point(on.max()),
        new.point(over.min()),
        new.point(over.max()),
    ];
    let apart = [a, b].iter().all(|[u, v]| {
        let (p, q) = (old.point(*u), new.point(*v));
        ends.iter()
            .all(|e| e.distance(p) > reach && e.distance(q) > reach)
    });
    if !apart || old.point(a[0]).distance(old.point(b[0])) <= reach {
        return Ok(None);
    }
    // The side of `new` that `old` is on, as near the meeting at `t` as it is clear of the
    // resolution, going to `to`; past half way it is the other meeting's.
    let mut beside = |t: f64, to: f64| -> Result<Option<bool>, InsertError> {
        for k in (1..=12).rev() {
            let p = old.point(t + (to - t) / f64::from(1 << k));
            let found = side(p, (new, over), n, zone, budget, stop)?;
            if found.is_some() {
                return Ok(found);
            }
        }
        Ok(None)
    };
    let (a0, b0) = (a[0], b[0]);
    let sides = [
        beside(a0, on.min())?,
        beside(a0, b0)?,
        beside(b0, a0)?,
        beside(b0, on.max())?,
    ];
    Ok(
        matches!(sides, [Some(w), Some(x), Some(y), Some(z)] if w != x && x == y && y != z)
            .then_some([a, b]),
    )
}

/// Whether `p`, on the plane of unit normal `n`, is on the left of `curve` there; `None` within
/// `zone` of the curve, beside its ends, and where the two sides of a corner disagree.
fn side(
    p: Point3,
    (curve, over): (&Curve, Extent1d),
    n: Vec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, InsertError> {
    let foot = match curve.invert_within(p, Some(&over), budget, stop) {
        Ok(Inversion::Inside(foot)) => foot,
        Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(InsertError::Stopped),
        _ => return Ok(None),
    };
    if !(over.min() < foot.at && foot.at < over.max()) {
        return Ok(None);
    }
    let off = p - foot.point;
    let [x, y] = [Approach::Below, Approach::Above].map(|s| {
        let d = curve.jet::<1>(foot.at, s).d[0];
        n.cross(d).dot(off) / d.length()
    });
    Ok(if x > zone && y > zone {
        Some(true)
    } else if x < -zone && y < -zone {
        Some(false)
    } else {
        None
    })
}

/// A plane, and the side of it something is asked to keep to: a point on it, its unit normal
/// to that side, the resolution, and the most the boundary may lie below the plane.
struct Beyond {
    from: Point3,
    axis: UnitVec3,
    zone: f64,
    most: f64,
}

/// The most a strip's boundary may be known to, in resolutions, for a plane to part it from
/// another.
const MOST_ZONES: f64 = 16.0;

/// How a net stands over one of its knot spans.
#[derive(Clone, Copy, PartialEq)]
enum Span {
    /// Wholly past the plane, by more than any boundary may lie below it ([`Beyond::most`]).
    Clear,
    /// Its height rises along `u`, by at least this part of the way gone.
    Rises(f64),
    /// The same, falling.
    Falls(f64),
}

/// A strip that only rises from the plane ([`keeps_side`]).
struct Kept {
    /// The ends of the net it rises from, dropped square on the plane: one, or both where it comes
    /// back to the plane.
    sections: Vec<(Curve, Extent1d)>,
    /// How far any of the face's boundary may lie below the plane.
    low: f64,
    /// How far below the plane the ends lie, at most. The plane need not be square to the strip,
    /// so its section runs across the net, whose end goes on past it.
    depth: f64,
    /// The least part of the way gone along the strip that it rises, wherever it does not clear
    /// the plane.
    rise: f64,
}

impl Kept {
    /// How far a point of the face no higher than `low` may lie from a section, both seen square
    /// on the plane. Back along `u` the height falls all the way to the net's end, by no more than
    /// `low + depth`, and the way goes aside by no more than the slope `rise` leaves it; and the
    /// face may pass the net by what its boundary is known to, no more than `low`.
    fn reach(&self, low: f64) -> f64 {
        let aside = scx_num::vector3d::sqrt((1.0 - self.rise * self.rise).max(0.0)) / self.rise;
        scx_num::interval::round_up((low + self.depth) * aside + low)
    }
}

/// Whether the face on `net` within `uv` keeps to the side `p` of the plane, to what its own
/// boundary is known to, and only rises from its sections there. `edges` are its edges, each with
/// how far the face's own boundary on the net may lie from it.
///
/// Let `low` be how far below the plane the boundary on the net may lie, at most. That bound
/// alone leaves a band on both sides of the plane where another strip, known no better, may cross
/// this one far from the section. So over every span that does not clear the plane the height `h`
/// itself must rise or fall all the way along `u` ([`Beyond::span`]): from a point no higher than
/// [`Beyond::most`], going the way `h` falls, it enters only spans that do not clear the plane
/// (`h` is continuous across a knot), none of them steep the other way, and comes to an end of
/// `uv`. That end is known, and so is how far aside the way there can have gone ([`Kept::reach`]).
///
/// `None` says only that this did not show it.
fn keeps_side<'a>(
    net: &NurbsSurface<3>,
    uv: Extent2d,
    edges: impl Iterator<Item = (&'a Curve, Extent1d, f64)>,
    p: &Beyond,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Kept>, InsertError> {
    let d = net.domain();
    if !(d.contains_point(uv.min(), 0.0) && d.contains_point(uv.max(), 0.0)) {
        return Ok(None);
    }
    let mut low = 0.0_f64;
    for (curve, over, off) in edges {
        let Some(h) = p.heights(curve, over, budget, stop)? else {
            return Ok(None);
        };
        low = low.max(scx_num::interval::round_up(off - h.least.lo));
    }
    if low > p.most {
        return Ok(None);
    }
    // the knot spans that meet the box, each by its last control point
    let spans = |axis, lo: f64, hi: f64| -> Vec<usize> {
        let (k, deg) = (net.knots(axis), net.degree(axis));
        let last = k.len().saturating_sub(deg + 1);
        let held = |w: &[f64]| matches!(w, [a, b] if a < b && *a <= hi && *b >= lo);
        (deg..last)
            .filter(|&i| k.get(i..i + 2).is_some_and(held))
            .collect()
    };
    let us = spans(ParamAxis::U, uv.x_min(), uv.x_max());
    let vs = spans(ParamAxis::V, uv.y_min(), uv.y_max());
    let (du, dv) = (net.degree(ParamAxis::U), net.degree(ParamAxis::V));
    budget.charge((us.len() * vs.len()) as u64)?;
    let (mut up, mut down) = (f64::INFINITY, f64::INFINITY);
    for &j in &vs {
        let mut last = None;
        for &i in &us {
            stop.check()?;
            let Some(here) = p.span(net, [i - du..=i, j - dv..=j]) else {
                return Ok(None);
            };
            match here {
                Span::Clear => {}
                // down from both sides to a knot between, not to an end
                Span::Rises(_) if matches!(last, Some(Span::Falls(_))) => return Ok(None),
                Span::Rises(by) => up = up.min(by),
                Span::Falls(by) => down = down.min(by),
            }
            last = Some(here);
        }
    }
    let Some(over) = Extent1d::new(uv.y_min(), uv.y_max()) else {
        return Ok(None);
    };
    let mut sections = Vec::with_capacity(2);
    let mut depth = 0.0_f64;
    for (rise, end) in [(up, uv.x_min()), (down, uv.x_max())] {
        if !rise.is_finite() {
            continue;
        }
        let Ok(section) = net.iso(ParamAxis::U, end) else {
            return Ok(None);
        };
        let along = Curve::Nurbs(Arc::new(section.clone()));
        let Some(h) = p.heights(&along, over, budget, stop)? else {
            return Ok(None);
        };
        depth = depth.max(-h.least.lo);
        let Some(section) = p.dropped(&section) else {
            return Ok(None);
        };
        sections.push((section, over));
    }
    Ok((!sections.is_empty()).then_some(Kept {
        sections,
        low,
        depth,
        rise: up.min(down),
    }))
}

/// Whether two strips, one on each side of a plane, can meet only beside `at`, the vertices
/// they share.
///
/// A point of both is no higher over the plane, on either side, than the other strip may lie
/// below it, so seen square on the plane it is beside a section of each ([`Kept::reach`]), and
/// these are no further apart there than the two reaches together. The sections must be proved to come that near each other
/// only in places that each hold one of those vertices: the crossings of their sections, at both
/// ends of the strips where these cross at both. In a place they meet at most once, at an angle that
/// keeps it within some 40 of that distance ([`Curve::proved_places`]): sections that run beside
/// each other from a crossing on are not proved.
fn meets_at(
    [a, b]: [&Kept; 2],
    at: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let low = a.low.max(b.low);
    let near = a.reach(low) + b.reach(low);
    for (c, on) in &a.sections {
        for (d, over) in &b.sections {
            let Some(places) = c.proved_places(*on, d, *over, near, stop)? else {
                return Ok(false);
            };
            for place in places {
                let mut held = false;
                for &x in at {
                    held |= match c.invert_within(x, Some(&place.at[0]), budget, stop) {
                        Ok(Inversion::Inside(foot)) => foot.distance <= near,
                        Err(CurveError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
                        Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                        _ => false,
                    };
                }
                if !held {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

impl Beyond {
    /// The heights over the plane, to this side, of `curve` over `over`, enclosed.
    fn heights(
        &self,
        curve: &Curve,
        over: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<HeightReach>, InsertError> {
        match curve.heights_over(over, self.from, self.axis, 0.25 * self.zone, budget, stop) {
            Ok(h) => Ok(h),
            Err(CurveError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(CurveError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(None),
        }
    }

    /// `curve` dropped square on the plane: each of its points is that of `curve`.
    fn dropped(&self, curve: &NurbsCurve<3>) -> Option<Curve> {
        let n = self.axis.as_vec();
        let points = curve.points().iter().map(|&[x, y, z]| {
            let q = Point3::new(x, y, z);
            let q = q - n * (q - self.from).dot(n);
            [q.x, q.y, q.z]
        });
        let weights = curve.weights().map(<[f64]>::to_vec);
        let c = NurbsCurve::new(curve.knot_vector().clone(), points.collect(), weights).ok()?;
        Some(Curve::Nurbs(Arc::new(c)))
    }

    /// How `net` stands over the knot span of the control points `is` and `js`; `None` where they
    /// do not show it. Read from the homogeneous points the net is evaluated by, not from the
    /// points these round to.
    ///
    /// The net holds `w P`; let `H = w h`. Then `w^2 h_u = w H_u - H w_u`, which at one `v` is a
    /// sum over the pairs `i < j` of control points along `u` of `w_i H_j - w_j H_i` times
    /// `N_i N_j' - N_i' N_j`, never negative for B-splines. Where `h` rises from each control
    /// point to the next it does over every pair, so the neighbours are enough. Across, `w_i H_j -
    /// w_j H_i` is a sum over the pairs `k, l` of control points along `v`, with positive factors,
    /// of the four products below. `P_u` is the same sum of the same products of `P`, so a bound
    /// on each ratio is one on `h_u / |P_u|`.
    fn span(
        &self,
        net: &NurbsSurface<3>,
        [is, js]: [core::ops::RangeInclusive<usize>; 2],
    ) -> Option<Span> {
        let n = self.axis.as_vec();
        let stored = net.weighted_points().unwrap_or_else(|| net.points());
        // a control point's weight, and `w (P - from)` with its height last
        let read = |i: usize, j: usize| -> Option<(Ivl, [Ivl; 4])> {
            let [x, y, z] = *stored.get(i, j)?;
            let w = net.weights().map_or(Some(1.0), |w| w.get(i, j).copied())?;
            if !(w > 0.0 && w.is_finite()) {
                return None;
            }
            let w = Ivl::from(w);
            let [a, b, c] = [(x, self.from.x), (y, self.from.y), (z, self.from.z)]
                .map(|(a, o)| Ivl::from(a) - w * Ivl::from(o));
            let h = a * Ivl::from(n.x) + b * Ivl::from(n.y) + c * Ivl::from(n.z);
            h.is_finite().then_some((w, [a, b, c, h]))
        };
        let rows: Vec<Vec<_>> = is
            .map(|i| js.clone().map(|j| read(i, j)).collect())
            .collect::<Option<_>>()?;
        let clears = |(w, p): &(Ivl, [Ivl; 4])| (p[3] - *w * Ivl::from(self.most)).lo > 0.0;
        if rows.iter().flatten().all(clears) {
            return Some(Span::Clear);
        }
        let (mut up, mut down) = (f64::INFINITY, f64::INFINITY);
        for (x, y) in rows.iter().zip(rows.iter().skip(1)) {
            for (k, (wk, pk)) in x.iter().enumerate() {
                for ((wl, pl), (vl, ql)) in x.iter().zip(y).skip(k) {
                    let (vk, qk) = y.get(k)?;
                    let mut parts = pk
                        .iter()
                        .zip(ql)
                        .zip(pl.iter().zip(qk))
                        .map(|((pk, ql), (pl, qk))| *wk * *ql - *vl * *pk + *wl * *qk - *vk * *pl);
                    let mut part = || parts.next();
                    let [a, b, c, h] = [part()?, part()?, part()?, part()?];
                    let way =
                        Ivl::from(scx_num::interval::norm3_upper([a.mag(), b.mag(), c.mag()]));
                    // not a number where nothing moves, and then neither
                    up = up.min((Ivl::from(h.lo) / way).lo);
                    down = down.min((Ivl::from(-h.hi) / way).lo);
                    if !(h.lo > 0.0 || h.hi < 0.0) {
                        return None;
                    }
                }
            }
        }
        // a net of one control point along `u` has no step, and is no strip
        let steep = |x: f64| x.is_finite() && x > scx_num::fmath::sin(PARALLEL_ANGLE_RAD);
        if steep(up) {
            Some(Span::Rises(up))
        } else if steep(down) {
            Some(Span::Falls(down))
        } else {
            None
        }
    }
}

/// The edges of a strip's face, each with how far the face's boundary on its surface may lie from
/// it: what the use records of its pcurve, and at the edge's ends, where the next pcurve starts,
/// what the vertices record, neither less than the resolution. `None` for a collapsed edge.
fn boundary(face: Face<'_>, zone: f64) -> Option<Vec<(&Curve, Extent1d, f64)>> {
    let at_least = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
    face.uses()
        .map(|u| {
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let ends = at_least(e.start().accuracy()).max(at_least(e.end().accuracy()));
            Some((curve, *interval, at_least(u.bound()) + ends))
        })
        .collect()
}

/// [`keeps_side`] of a face of a blend's strip.
fn strip_keeps_side(
    face: Face<'_>,
    p: &Beyond,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Kept>, InsertError> {
    let Surface::Procedural(s) = face.surface() else {
        return Ok(None);
    };
    // one closed along `u` goes on past its box, where nothing ends it
    if face.surface().domain().u.period().is_some() {
        return Ok(None);
    }
    let (Some(net), Some(uv), Some(edges)) =
        (s.exact_net(), face.uv_whole(), boundary(face, p.zone))
    else {
        return Ok(None);
    };
    keeps_side(net, uv, edges.into_iter(), p, budget, stop)
}

/// The two strips either side of the turned patch `middle`, read now, and whether its plane
/// parts them: each rises from it to its own side, and they can meet only beside vertices they
/// share.
fn neighbours<'a>(
    out: &'a Brep,
    middle: FaceId,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([Face<'a>; 2], bool)>, InsertError> {
    let Some(patch) = out.face(middle) else {
        return Ok(None);
    };
    let mut sides = patch.uses().map(|u| {
        let e = u.edge();
        let other = e.fins().find(|fin| fin.face != middle)?.face;
        let f = out.face(other)?;
        (e.fins().len() == 2 && is_strip(f.surface())).then_some(f)
    });
    let (Some(Some(a)), Some(Some(b)), None) = (sides.next(), sides.next(), sides.next()) else {
        return Ok(None);
    };
    let (Surface::Plane(plane), Some(u)) = (patch.surface(), patch.uses().next()) else {
        return Ok(None);
    };
    if a.id() == b.id() {
        return Ok(None);
    }
    let from = u.edge().start().point();
    let of = |f: Face<'a>| f.uses().flat_map(|u| u.edge().ends());
    let theirs: Vec<VertexId> = of(b).collect();
    let mut at: Vec<VertexId> = of(a).filter(|v| theirs.contains(v)).collect();
    at.sort_unstable();
    at.dedup();
    let at: Vec<Point3> = at
        .into_iter()
        .filter_map(|v| out.vertex(v).map(scx_brep::Vertex::point))
        .collect();
    let up = plane.frame().z();
    let half = |axis| Beyond {
        from,
        axis,
        zone,
        most: MOST_ZONES * zone,
    };
    for up in [up, -up] {
        let Some(x) = strip_keeps_side(a, &half(up), budget, stop)? else {
            continue;
        };
        if let Some(y) = strip_keeps_side(b, &half(-up), budget, stop)? {
            let apart = meets_at([&x, &y], &at, budget, stop)?;
            return Ok(Some(([a, b], apart)));
        }
    }
    Ok(Some(([a, b], false)))
}

/// Whether the two strips either side of each turned patch (`middles`, each with the end it was
/// split from) meet only beside vertices they share. The neighbours are read here, after the shared
/// nets have been joined: two strips at insertion may be parts of one face now.
///
/// Each pair is parted by the plane ([`neighbours`]) or asked of the intersector, and refused
/// where that finds a crossing or cannot tell.
pub(super) fn check(
    out: &Brep,
    middles: &[(FaceId, FaceId)],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let mut parted: Vec<(FaceId, FaceId)> = Vec::new();
    let mut asked: Vec<((FaceId, FaceId), FaceId)> = Vec::new();
    for &(middle, end) in middles {
        let ([a, b], apart) =
            neighbours(out, middle, zone, budget, stop)?.ok_or(InsertError::Loop { face: end })?;
        let pair = (a.id().min(b.id()), a.id().max(b.id()));
        if apart {
            parted.push(pair);
        } else {
            asked.push((pair, end));
        }
    }
    asked.retain(|(pair, _)| !parted.contains(pair));
    asked.sort_unstable();
    asked.dedup_by_key(|(pair, _)| *pair);
    for (pair, face) in asked {
        let (bad, open) =
            scx_check::faces_cross_pairs(out, &[pair], budget, stop).map_err(crate::room::lift)?;
        if !bad.is_empty() || !open.is_empty() {
            return Err(InsertError::Loop { face });
        }
    }
    Ok(())
}

/// Whether the face across `old` from the plane `end` leaves the edge at `t` to the outer side
/// of `end`, whose natural normal is `n`: it was cut by an earlier blend that ended here, and the
/// new one takes material behind. A first look, before anything is built; [`check`] decides.
fn stands_in_front(
    body: &Brep,
    end: FaceId,
    old: EdgeId,
    t: f64,
    n: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let r = match crate::chain::read(body, old, t, budget, stop) {
        Ok(r) => r,
        Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => return Ok(false),
    };
    let Some(out) = crate::chain::outward(body, end, n) else {
        return Ok(false);
    };
    Ok(r.faces
        .iter()
        .zip(r.into)
        .any(|(&f, into)| f != end && into.dot(out) > scx_num::fmath::sin(PARALLEL_ANGLE_RAD)))
}

impl Insert<'_> {
    /// Splits the step of `panel` in three; the middle piece, and the end it is of.
    pub(super) fn split_panel(
        &mut self,
        panel: &Panel,
        doc: Document,
    ) -> Result<(FaceId, FaceId), InsertError> {
        let Panel {
            face,
            old,
            hits: [a, b],
        } = *panel;
        let bad = || InsertError::Loop { face };
        let f = self.draft.face(face).ok_or_else(bad)?;
        let Surface::Plane(p) = f.surface() else {
            return Err(bad());
        };
        let fr = *p.frame();
        let sides = f.record().sides;
        let [lp] = f.record().loops.as_slice() else {
            return Err(bad());
        };
        let k = lp.uses.iter().position(|u| u.edge == old).ok_or_else(bad)?;
        if lp.uses.len() != 4 {
            return Err(bad());
        }
        let new = lp.uses.get((k + 2) % 4).ok_or_else(bad)?.edge;
        let mut split = |edge: EdgeId, u: f64, v: f64| -> Result<[VertexId; 2], InsertError> {
            let (x, rest) = self.draft.split_edge(edge, u.min(v)).map_err(|_| bad())?;
            let (y, _) = self.draft.split_edge(rest, u.max(v)).map_err(|_| bad())?;
            Ok(if u < v { [x, y] } else { [y, x] })
        };
        let keep = split(old, a[0], b[0])?;
        let drop = split(new, a[1], b[1])?;
        for (i, j) in keep.into_iter().zip(drop) {
            let at = |v| self.draft.vertex(v).map(scx_brep::Vertex::point);
            if at(i).ok_or_else(bad)?.distance(at(j).ok_or_else(bad)?) > self.tol {
                return Err(bad());
            }
            self.merge_vertex(j, i)?;
        }
        // Walk from the start of the old section. The loop now
        // reads A0 A1 A2 side B0 B1 B2 side. A1 and B1 form the
        // turned patch. Each remaining piece closes on a side.
        let f = self.draft.face(face).ok_or_else(bad)?;
        let mut uses = f.record().loops.first().ok_or_else(bad)?.uses.clone();
        // Splitting preserves the order of the uses around the
        // face, even if a curve runs against its use. Rotate the
        // eight pieces to start at the old section.
        let pos = uses.iter().position(|u| u.edge == old).ok_or_else(bad)?;
        let forward = uses
            .get(pos)
            .is_some_and(|u| u.sense == scx_num::frame::Sense::Forward);
        if uses.len() != 8 {
            return Err(bad());
        }
        uses.rotate_left(if forward { pos } else { (pos + 6) % 8 });
        let Ok([a0, a1, a2, side, b0, b1, b2, other]) = <[_; 8]>::try_from(uses) else {
            return Err(bad());
        };
        let part = |edges| vec![LoopRecord::new(edges)];
        let same = f.surface().clone();
        let turned = Frame::new(fr.origin(), -fr.z().as_vec(), fr.x().as_vec()).ok_or_else(bad)?;
        self.draft
            .edit_face(face, |r| r.loops = part(vec![a2, side, b0]))
            .ok_or_else(bad)?;
        let mut add = |s, loops| -> Result<FaceId, InsertError> {
            let child = self.draft.add_face(FaceRecord::new(s, sides, loops))?;
            self.draft.derive(child, Origin::Face(face))?;
            self.draft.write_pcurves(child, &doc).map_err(|_| bad())?;
            Ok(child)
        };
        add(same, part(vec![b2, other, a0]))?;
        let middle = add(Surface::Plane(Plane::new(turned)), part(vec![a1, b1]))?;
        Ok((middle, face))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BlendAsk, Chamfer, Size};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_num::units::Length;
    use scx_num::vector3d::sqrt;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::blend::Section;

    const ZONE: f64 = 1e-5;

    /// The least [`boundary`] gives an edge: the resolution for its pcurve, and for its ends.
    const LEAST_OFF: f64 = 2.0 * ZONE;

    fn bezier_knots(degree: usize, end: f64) -> KnotVector {
        let mut k = vec![0.0; degree + 1];
        k.extend(vec![end; degree + 1]);
        KnotVector::new(degree, k).unwrap()
    }

    /// `rows` of control points along `u` over `0..=end`, weighted across by `w`.
    fn strip(end: f64, rows: &[Vec<[f64; 3]>], w: &[f64]) -> NurbsSurface<3> {
        let w: Vec<_> = rows.iter().map(|_| w.to_vec()).collect();
        weighted(end, rows, &w)
    }

    /// The same with a row of weights for each row of points.
    fn weighted(end: f64, rows: &[Vec<[f64; 3]>], w: &[Vec<f64>]) -> NurbsSurface<3> {
        let (nu, nv) = (rows.len(), w[0].len());
        let weights = w.concat();
        NurbsSurface::new(
            bezier_knots(nu - 1, end),
            bezier_knots(nv - 1, 1.0),
            Net::new(nu, nv, rows.concat()).unwrap(),
            Some(Net::new(nu, nv, weights).unwrap()),
        )
        .unwrap()
    }

    /// The four edges of the patch.
    fn sides(s: &NurbsSurface<3>) -> Vec<(Curve, Extent1d)> {
        let d = s.domain();
        [
            (ParamAxis::U, d.x_min()),
            (ParamAxis::U, d.x_max()),
            (ParamAxis::V, d.y_min()),
            (ParamAxis::V, d.y_max()),
        ]
        .map(|(axis, t)| {
            let c = s.iso(axis, t).unwrap();
            let over = c.domain();
            (Curve::Nurbs(Arc::new(c)), over)
        })
        .into()
    }

    /// The side `up` (1 or -1) of `z = 0` at `from`, as [`neighbours`] asks it.
    fn beyond(from: Point3, up: f64) -> Beyond {
        Beyond {
            from,
            axis: UnitVec3::checked(Vec3::new(0.0, 0.0, up)).unwrap(),
            zone: ZONE,
            most: MOST_ZONES * ZONE,
        }
    }

    /// How the whole patch keeps to the side `up` of `z = 0`, its boundary known to `off`.
    fn kept(s: &NurbsSurface<3>, from: Point3, up: f64, off: f64) -> Option<Kept> {
        let sides = sides(s);
        let edges = sides.iter().map(|(c, over)| (c, *over, off));
        let (p, budget) = (beyond(from, up), &mut Budget::new(1 << 16));
        keeps_side(s, s.domain(), edges, &p, budget, &Stop::new()).unwrap()
    }

    /// The same at the least a boundary is ever taken to be known to ([`boundary`]).
    fn keeps(s: &NurbsSurface<3>, up: f64) -> bool {
        kept(s, Point3::new(0.0, 0.0, 0.0), up, LEAST_OFF).is_some()
    }

    /// The lower arc of radius 5 about `(0, 3)` over `|x| <= 4.5`, in the plane `z = 0`, swept as
    /// `(x, f(x) + s, s (1 - s))` for `s` up to `end`.
    fn returning(end: f64) -> NurbsSurface<3> {
        let c = sqrt(0.19);
        let arc = [
            [-4.5, 3.0 - 5.0 * c],
            [0.0, 3.0 - 5.0 / c],
            [4.5, 3.0 - 5.0 * c],
        ];
        let rows = [(0.0, 0.0), (0.5 * end, 0.5 * end), (end, end * (1.0 - end))]
            .map(|(s, z)| arc.map(|[x, y]| [x, y + s, z]).to_vec());
        strip(end, &rows, &[1.0, c, 1.0])
    }

    /// The chord `y = 0` swept to `z = -2.1`.
    fn chord() -> NurbsSurface<3> {
        let row = |z: f64| vec![[-4.5, 0.0, z], [4.5, 0.0, z]];
        strip(2.1, &[row(0.0), row(-2.1)], &[1.0, 1.0])
    }

    /// Two strips whose sections cross twice on `z = 0` (at `x = 4` and `-4`), the old one
    /// leaving to the outer side all along its edge, and yet they cross again: at `s = 1.5` the
    /// old one is back through the plane. The way a strip starts is no proof of where it goes.
    #[test]
    fn a_strip_that_comes_back_through_the_plane_does_not_keep_its_side() {
        let (old, new) = (returning(2.1), chord());
        let x = sqrt(4.75);
        let v = |s: &NurbsSurface<3>, u: f64| {
            let c = s.iso(ParamAxis::U, u).unwrap();
            let c = Curve::Nurbs(Arc::new(c));
            let p = Point3::new(x, 0.0, -0.75);
            let at = c.invert_within(p, None, &mut Budget::new(1 << 16), &Stop::new());
            at.unwrap().foot().distance
        };
        assert!(v(&old, 1.5) < 1e-12 && v(&new, 0.75) < 1e-12);
        assert!(keeps(&new, -1.0) && !keeps(&new, 1.0));
        assert!(!keeps(&old, 1.0));
        // ended before it turns back, it does
        assert!(keeps(&returning(0.4), 1.0));
        assert!(!keeps(&returning(0.4), -1.0));
    }

    /// The same, where only the middle of the strip dips: every edge of it is on the plane or
    /// past it, and a proof from the edges alone would pass it.
    #[test]
    fn a_strip_that_dips_between_its_edges_does_not_keep_its_side() {
        let row = |y: f64, z: [f64; 3]| vec![[-1.0, y, z[0]], [0.0, y, z[1]], [1.0, y, z[2]]];
        let dips = |z: f64| {
            let rows = [
                row(0.0, [0.0; 3]),
                row(1.0, [1.0, z, 1.0]),
                row(2.0, [2.0, 1.5 * z, 2.0]),
                row(3.0, [3.0; 3]),
            ];
            strip(1.0, &rows, &[1.0; 3])
        };
        assert!(!keeps(&dips(-3.0), 1.0));
        assert!(keeps(&dips(0.5), 1.0));
    }

    /// Weights falling along `u` (review 1325L): the height times the weight rises at every step
    /// and no edge is lower than 0.58 of the resolution, but the height itself falls to twice the
    /// resolution below the plane, as the weight falls faster.
    #[test]
    fn a_strip_whose_weights_fall_is_not_read_from_height_times_weight() {
        let w = [1.0, 0.01, 0.01];
        let numerators = [[0.0, -1.16, 0.0], [0.14, -1.0, 0.14], [0.16, 0.02, 0.16]];
        let rows: Vec<Vec<[f64; 3]>> = (0..3)
            .map(|i| {
                (0..3)
                    .map(|j| {
                        let (x, y) = (25.0 * i as f64, 5.0 * j as f64);
                        [x * ZONE, y * ZONE, numerators[i][j] / w[i] * ZONE]
                    })
                    .collect()
            })
            .collect();
        let s = weighted(1.0, &rows, &w.map(|w| vec![w; 3]));
        let c = Curve::Nurbs(Arc::new(s.iso(ParamAxis::U, 0.75).unwrap()));
        let deep = c.point(0.5).z / ZONE;
        assert!((deep + 2.043_478_26).abs() < 1e-6, "{deep}");
        assert!(!keeps(&s, 1.0));
        // weights that fall over a strip that does rise are no hindrance
        let rows = [0.0, 1.0, 2.0].map(|x| vec![[x, 0.0, x], [x, 1.0, x], [x, 2.0, x]]);
        assert!(keeps(
            &weighted(1.0, &rows, &[1.0, 0.9, 0.8].map(|w| vec![w; 3])),
            1.0
        ));
    }

    /// The height at `x` of the patch's section along `u` at half way across, both in
    /// resolutions; `x` only rises along it.
    fn height_at(s: &NurbsSurface<3>, x: f64) -> f64 {
        let c = Curve::Nurbs(Arc::new(s.iso(ParamAxis::V, 0.5).unwrap()));
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if c.point(mid).x < x * ZONE {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        c.point(lo).z / ZONE
    }

    /// Weights rising along `u` (review 1326G): the two strips keep to their sides to within what
    /// their boundaries are known to, their sections cross twice, and they cross again a long way
    /// from these, once on the plane and once off it. The height over the boundary's lowest, times
    /// the weight, rises at every step as the weight does, while the strip turns back.
    #[test]
    fn strips_that_cross_again_within_what_their_boundaries_are_known_to_are_not_parted() {
        let net = |first: [f64; 4], dip: f64, up: f64| {
            let rows = [
                (first, [0.0; 4]),
                ([7.0; 4], [0.5; 4]),
                ([18.0; 4], [0.02, dip, dip, 0.02]),
                ([28.0; 4], [0.6; 4]),
            ]
            .map(|(x, z)| {
                (0..4)
                    .map(|j| [x[j] * ZONE, 6.0 * j as f64 * ZONE, up * z[j] * ZONE])
                    .collect()
            });
            weighted(1.0, &rows, &[1e-4, 1e-4, 1.0, 1.0].map(|w| vec![w; 4]))
        };
        let bent = [-4.0, 4.0, 4.0, -4.0];
        // the sections cross where -4 + 24 v (1 - v) = 0
        let from = Point3::new(0.0, 9.0 * (1.0 - sqrt(1.0 / 3.0)) * ZONE, 0.0);
        // what the boundary alone says: no lower than the plane may be asked to allow
        let by_boundary = |s: &NurbsSurface<3>, up: f64, off: f64| {
            let p = beyond(from, up);
            sides(s).iter().all(|(c, over)| {
                let h = p.heights(c, *over, &mut Budget::new(1 << 16), &Stop::new());
                off - h.unwrap().unwrap().least.lo <= p.most
            })
        };
        let near = |a: f64, b: f64| assert!((a - b).abs() < 2e-5, "{a} {b}");

        let (a, b) = (net(bent, -1.73, 1.0), net([0.0; 4], -1.73, -1.0));
        near(height_at(&a, 18.0), -1.241_782);
        near(height_at(&b, 18.0), 1.241_534);
        near(height_at(&a, 27.0), 0.410_751);
        near(height_at(&b, 27.0), -0.410_751);
        assert!(by_boundary(&a, 1.0, 2.0 * ZONE) && by_boundary(&b, -1.0, 2.0 * ZONE));
        assert!(kept(&a, from, 1.0, 2.0 * ZONE).is_none());
        assert!(kept(&b, from, -1.0, 2.0 * ZONE).is_none());

        // the crossing off the plane, with a flat strip that does only rise from its section
        let a = net(bent, -4.5, 1.0);
        let row = |x: f64| vec![[x, 0.0, -0.08 * x], [x, 18.0 * ZONE, -0.08 * x]];
        let flat = weighted(
            1.0,
            &[row(0.0), row(28.0 * ZONE)],
            &[vec![1.0; 2], vec![1.0; 2]],
        );
        near(height_at(&a, 18.0), -3.256_702);
        near(height_at(&a, 25.0), -0.590_963);
        near(height_at(&flat, 25.0), -2.0);
        assert!(by_boundary(&a, 1.0, 5.0 * ZONE));
        assert!(kept(&a, from, 1.0, 5.0 * ZONE).is_none());
        let k = kept(&flat, from, -1.0, 2.0 * ZONE).unwrap();
        // it rises 0.08 for each step of sqrt(1 + 0.08^2)
        assert!((k.rise - 0.08 / sqrt(1.0064)).abs() < 1e-9, "{}", k.rise);
        assert!(
            (k.low - 2.0 * ZONE).abs() <= 0.25 * ZONE + 1e-12,
            "{}",
            k.low
        );
    }

    /// Two strips that rise from their sections meet beside them only: at the two crossings, if
    /// nowhere else do the sections come within what the strips may lean over them.
    #[test]
    fn sections_that_come_near_each_other_at_a_third_place_are_not_parted() {
        let old = |third: f64| {
            let c = poly(&[
                [-4.0, 1.0],
                [-2.0, -1.0],
                [0.0, 1.0],
                [2.0, third],
                [4.0, 1.0],
            ]);
            kept_from(c, 1.0)
        };
        let kept_line = kept_from(line(), 0.5);
        let asked = |old: &Kept, at: [f64; 2]| {
            let at = at.map(|x| Point3::new(x, 0.0, 0.0));
            let budget = &mut Budget::new(1 << 16);
            meets_at([old, &kept_line], &at, budget, &Stop::new()).unwrap()
        };
        // both known to 2 resolutions, on nets that end 2 below the plane: straight up a reach of
        // 2, at a half 4 sqrt(3) + 2
        let near = old(1.0).reach(LEAST_OFF) + kept_line.reach(LEAST_OFF);
        assert!((near - (4.0 + 4.0 * sqrt(3.0)) * ZONE).abs() < 1e-12);
        assert!(asked(&old(1.0), [-3.0, -1.0]));
        assert!(asked(&old(1.0), [-1.0, -3.0]));
        assert!(asked(&old(13.0 * ZONE), [-3.0, -1.0]));
        assert!(!asked(&old(9.0 * ZONE), [-3.0, -1.0]));
        // from the second crossing on beside the line, 5 resolutions off: no third place, but
        // one with no end near the crossing
        let c = poly(&[
            [-4.0, 1.0],
            [-2.0, -1.0],
            [-1.0, 5.0 * ZONE],
            [4.0, 5.0 * ZONE],
        ]);
        let second = -1.0 - 5.0 * ZONE / (1.0 + 5.0 * ZONE);
        assert!(!asked(&kept_from(c, 1.0), [-3.0, second]));
        // a crossing that is not one of the two asked for
        assert!(!asked(&old(1.0), [-3.0, 2.0]));
    }

    fn kept_from(c: Curve, rise: f64) -> Kept {
        let Curve::Nurbs(net) = &c else {
            panic!("a net's curve")
        };
        let over = net.domain();
        Kept {
            sections: vec![(c, over)],
            low: LEAST_OFF,
            depth: LEAST_OFF,
            rise,
        }
    }

    /// The groove of `chamfer_on_arc.rs`, half its outer lip rounded by 0.4 and the next arc
    /// chamfered by `w`: the body, and one turned patch.
    fn split_step(w: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
        let mm = Length::from_mm;
        let at = Frame::new(Point3::new(-10.5, -11.875, -9.0), Vec3::Z, Vec3::X).unwrap();
        let plate = scx_make::block(&at, [mm(21.0), mm(23.75), mm(18.0)], cx);
        let (s, c) = (scx_num::fmath::sin(0.02), scx_num::fmath::cos(0.02));
        let (z, x) = (Vec3::new(-s, 0.0, c), Vec3::new(c, 0.0, s));
        let at = Frame::new(Point3::new(1.0, 0.0, 9.0), z, x).unwrap();
        let groove = scx_make::torus(&at, mm(7.0), mm(2.0), cx).unwrap().body;
        let less = scx_boolean::BooleanOp::Subtract;
        let b = scx_boolean::boolean(&plate.unwrap().body, &groove, less, cx)
            .unwrap()
            .body;
        let lip = |b: &Brep, to: Point3| {
            let far = |e: &Edge<'_>| match e.shape() {
                EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).distance(to),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            let e = b.edges().min_by(|a, b| far(a).total_cmp(&far(b))).unwrap();
            vec![e.id()]
        };
        let round = BlendAsk {
            edges: lip(&b, Point3::new(-8.0, 0.0, 9.0)),
            size: Size::Radius(mm(0.4)),
            section: Section::Circle,
        };
        let b = crate::blend(&b, &[round], cx).unwrap().done.body;
        let bevel = BlendAsk {
            edges: lip(&b, Point3::new(7.364, 6.364, 9.0)),
            size: Size::Chamfer(Chamfer::Equal(mm(w))),
            section: Section::Chord,
        };
        let b = crate::blend(&b, &[bevel], cx).unwrap().done.body;
        let turned =
            |f: &Face<'_>| matches!(f.surface(), Surface::Plane(_)) && f.uses().count() == 2;
        let middle = b.faces().find(turned).unwrap().id();
        (b, middle)
    }

    /// A pair the plane is not shown to part is asked of the intersector, and refused where that
    /// cannot tell. The plane parts the strips of these two bodies, their boundaries known to
    /// twice the resolution; asked at a resolution of 20 mm, within which the sections run side by
    /// side, it does not. The intersector then settles the pair
    /// at 0.25, and may stall on it at 0.23 (row `PF9967`).
    #[test]
    fn a_pair_the_plane_does_not_part_is_asked_of_the_intersector() {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for w in [0.25, 0.23] {
            let (b, middle) = split_step(w, cx);
            let budget = &mut Budget::unlimited();
            let mut read = |zone| {
                neighbours(&b, middle, zone, budget, &stop)
                    .unwrap()
                    .unwrap()
            };
            assert!(read(ZONE).1, "{w}");
            let ([x, y], apart) = read(20.0);
            for f in [x, y] {
                let offs = boundary(f, ZONE).unwrap();
                assert!(offs.iter().all(|(_, _, off)| *off == LEAST_OFF), "{w}");
            }
            assert!(!apart, "{w}");
            let pair = (x.id().min(y.id()), x.id().max(y.id()));
            let (bad, open) =
                scx_check::faces_cross_pairs(&b, &[pair], &mut Budget::unlimited(), &stop).unwrap();
            assert!(bad.is_empty(), "{w}: {bad:?}");
            assert!(w != 0.25 || open.is_empty(), "{open:?}");
            let end = b.faces().next().unwrap().id();
            let asked = check(&b, &[(middle, end)], 20.0, &mut Budget::unlimited(), &stop);
            if open.is_empty() {
                assert!(asked.is_ok(), "{w}: {asked:?}");
            } else {
                assert!(
                    matches!(asked, Err(InsertError::Loop { face }) if face == end),
                    "{w}: {asked:?}"
                );
            }
        }
    }

    fn poly(points: &[[f64; 2]]) -> Curve {
        let n = points.len();
        let mut k = vec![0.0];
        k.extend((0..n).map(|i| i as f64));
        k.push((n - 1) as f64);
        let points = points.iter().map(|p| [p[0], p[1], 0.0]).collect();
        let c = NurbsCurve::new(KnotVector::new(1, k).unwrap(), points, None).unwrap();
        Curve::Nurbs(Arc::new(c))
    }

    /// Whether `old` crosses `new` just twice, on `z = 0`.
    fn crossed(
        [old, new]: [&Curve; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        let whole = |c: &Curve| match c {
            Curve::Nurbs(c) => c.domain(),
            _ => panic!("a net's curve"),
        };
        let both = [(old, whole(old)), (new, whole(new))];
        crossings(both, Vec3::Z, [ZONE, 2.0 * ZONE], budget, stop).map(|x| x.is_some())
    }

    fn line() -> Curve {
        poly(&[[-5.0, 0.0], [5.0, 0.0]])
    }

    fn crosses(old: &Curve) -> bool {
        crossed([old, &line()], &mut Budget::new(1 << 16), &Stop::new()).unwrap()
    }

    fn shallow(c: f64) -> Curve {
        let y = |x: f64, z: f64| c * (100.0 * x * z - 1.0);
        let points = vec![
            [-0.4, y(-0.4, -0.4), 0.0],
            [0.0, y(-0.4, 0.4), 0.0],
            [0.4, y(0.4, 0.4), 0.0],
        ];
        let c = NurbsCurve::new(bezier_knots(2, 1.0), points, None).unwrap();
        Curve::Nurbs(Arc::new(c))
    }

    /// Two approaches are two crossings only where the curve changes sides at each.
    #[test]
    fn a_graze_is_no_crossing_and_a_shallow_crossing_is_one() {
        let zigzag =
            |a: f64, b: f64| poly(&[[-4.0, 1.0], [-2.0, a], [0.0, 1.0], [2.0, b], [4.0, 1.0]]);
        // two corners half a resolution above the line, on it, and one of them below it
        assert!(!crosses(&zigzag(0.5 * ZONE, 0.5 * ZONE)));
        assert!(!crosses(&zigzag(0.0, 0.0)));
        assert!(!crosses(&zigzag(-0.5 * ZONE, 0.5 * ZONE)));
        // `y = c (100 x^2 - 1)`, `c` deep between crossings 0.2 apart: at three resolutions they
        // are at 6e-4 of a radian
        assert!(crosses(&shallow(3.0 * ZONE)));
        assert!(crosses(&shallow(1.0)));
        // no deeper than the resolution: one place
        assert!(!crosses(&shallow(0.9 * ZONE)));
    }

    /// A crossing at a knot, the tangent turning there; and one crossing with a graze.
    #[test]
    fn a_crossing_at_a_corner_is_read_on_both_its_sides() {
        let through = |last: f64| {
            poly(&[
                [-4.0, 2.0],
                [-2.0, 0.0],
                [0.0, -1.0],
                [2.0, 0.0],
                [4.0, last],
            ])
        };
        assert!(crosses(&through(3.0)));
        assert!(!crosses(&through(-1.0)));
    }

    /// The caller's stop and the caller's budget running out are errors, not "no crossing"; the
    /// search's own share running out leaves the end to the ordinary trim.
    #[test]
    fn a_stop_and_a_spent_budget_are_not_an_answer() {
        // this way round the search takes some 46,000 units: past its own share, which says
        // nothing of the sections, or past what the caller has left
        let (line, bow) = (line(), shallow(1.0));
        let both = [&line, &bow];
        let alone = crossed(both, &mut Budget::new(1 << 16), &Stop::new());
        assert!(matches!(alone, Ok(false)), "{alone:?}");
        let spent = crossed(both, &mut Budget::new(1000), &Stop::new());
        assert!(matches!(spent, Err(InsertError::Exhausted(_))), "{spent:?}");
        let stop = Stop::new();
        stop.set();
        let stopped = crossed(both, &mut Budget::new(1 << 16), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }
}
