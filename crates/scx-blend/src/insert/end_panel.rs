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
//! So the two strips are read again on the finished body ([`check`]):
//! where the whole of one is on one side of the plane and the whole of
//! the other on the other ([`keeps_side`]) they meet only on the plane,
//! where their sections cross. An intersector is asked only for a pair
//! the plane does not part: it can stall just past the plane, where the
//! two surfaces run close together, on a body that is right (row
//! `PF9790`: a round of 0.4 and a chamfer of 0.23).

use super::Insert;
use crate::{InsertError, Rib, TraceError};
use scx_brep::{
    Brep, Document, Edge, EdgeId, EdgeShape, Face, FaceId, FaceRecord, LoopRecord, Origin, VertexId,
};
use scx_curve::{Curve, CurveError, Inversion, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Plane, Surface};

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
/// to that side, and the resolution.
struct Beyond {
    from: Point3,
    axis: UnitVec3,
    zone: f64,
}

/// How a net stands over one of its knot spans.
#[derive(Clone, Copy, PartialEq)]
enum Span {
    /// Wholly past the plane, by more than the resolution.
    Clear,
    /// Its height rises along `u`, at an angle to the plane.
    Rises,
    /// The same, falling.
    Falls,
}

/// Whether the face on `net` within `uv`, bounded by `edges`, keeps to the side `p` of the
/// plane, to the resolution, touching it only beside its own boundary.
///
/// Over each knot span the height, times the weight, is a combination of the control points'
/// with weights that sum to one, and its slope along `u` of their steps. Each span either
/// clears the plane or is steep: every step there goes the same way, at an angle to the plane.
/// From a point of the face below the plane, going down along `u` in a steep span stays below:
/// it can enter only a span steep the same way, so it leaves the face, through an edge below
/// the plane; and no edge is. (The common end is such an edge, on the plane.)
///
/// `false` says only that this did not show it.
fn keeps_side<'a>(
    net: &NurbsSurface<3>,
    uv: Extent2d,
    edges: impl Iterator<Item = (&'a Curve, Extent1d)>,
    p: &Beyond,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let d = net.domain();
    if !(d.contains_point(uv.min(), 0.0) && d.contains_point(uv.max(), 0.0)) {
        return Ok(false);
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
    let sin = scx_num::fmath::sin(PARALLEL_ANGLE_RAD);
    for &j in &vs {
        let mut row = Vec::with_capacity(us.len());
        for &i in &us {
            stop.check()?;
            let Some(s) = p.span(net, [i - du..=i, j - dv..=j], sin) else {
                return Ok(false);
            };
            row.push(s);
        }
        let falls_out = row
            .windows(2)
            .any(|w| matches!(w, [Span::Falls, Span::Rises]));
        if falls_out {
            return Ok(false);
        }
    }
    for (curve, over) in edges {
        let reach = curve.heights_over(over, p.from, p.axis, 0.25 * p.zone, budget, stop);
        match reach {
            Ok(Some(h)) if h.least.lo >= -p.zone => {}
            Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(InsertError::Stopped),
            _ => return Ok(false),
        }
    }
    Ok(!us.is_empty() && !vs.is_empty())
}

impl Beyond {
    /// How `net` stands over the knot span of the control points `is` and `js`; `None` where
    /// they do not show it.
    fn span(
        &self,
        net: &NurbsSurface<3>,
        [is, js]: [core::ops::RangeInclusive<usize>; 2],
        sin: f64,
    ) -> Option<Span> {
        let n = self.axis.as_vec();
        let (mut clear, mut rises, mut falls) = (true, true, true);
        for j in js {
            let mut last: Option<(Ivl, Vec3)> = None;
            for i in is.clone() {
                let [x, y, z] = *net.points().get(i, j)?;
                let w = net.weights().map_or(Some(1.0), |w| w.get(i, j).copied())?;
                if !(w > 0.0 && w.is_finite()) {
                    return None;
                }
                let h = Ivl::difference(x, self.from.x) * Ivl::from(n.x)
                    + Ivl::difference(y, self.from.y) * Ivl::from(n.y)
                    + Ivl::difference(z, self.from.z) * Ivl::from(n.z);
                if !h.is_finite() {
                    return None;
                }
                clear &= h.lo > self.zone;
                let here = (h * Ivl::from(w), (Point3::new(x, y, z) - self.from) * w);
                if let Some((h0, p0)) = last {
                    let step = here.0 - h0;
                    let least = sin * (here.1 - p0).length();
                    rises &= step.lo > least;
                    falls &= step.hi < -least;
                }
                last = Some(here);
            }
        }
        // a net of one control point along `u` has no step, and is no strip
        if clear {
            Some(Span::Clear)
        } else if rises && !falls {
            Some(Span::Rises)
        } else if falls && !rises {
            Some(Span::Falls)
        } else {
            None
        }
    }
}

/// [`keeps_side`] of a face of a blend's strip.
fn strip_keeps_side(
    face: Face<'_>,
    p: &Beyond,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Surface::Procedural(s) = face.surface() else {
        return Ok(false);
    };
    // one closed along `u` goes on past its box, where nothing ends it
    if face.surface().domain().u.period().is_some() {
        return Ok(false);
    }
    let (Some(net), Some(uv)) = (s.exact_net(), face.uv_whole()) else {
        return Ok(false);
    };
    let edges = face.uses().filter_map(|u| match u.edge().shape() {
        EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
        EdgeShape::Collapsed => None,
    });
    keeps_side(net, uv, edges, p, budget, stop)
}

/// Whether the two strips either side of each turned patch (`middles`, each with the end it was
/// split from) meet only on the patch's plane. The neighbours are read here, after the shared
/// nets have been joined: two strips at insertion may be parts of one face now.
///
/// Each pair is parted by the plane ([`keeps_side`]) or asked of the intersector, and refused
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
        let bad = || InsertError::Loop { face: end };
        let patch = out.face(middle).ok_or_else(bad)?;
        let mut sides = patch.uses().map(|u| {
            let e = u.edge();
            let other = e.fins().find(|fin| fin.face != middle)?.face;
            let f = out.face(other)?;
            (e.fins().len() == 2 && is_strip(f.surface())).then_some(f)
        });
        let (Some(Some(a)), Some(Some(b)), None) = (sides.next(), sides.next(), sides.next())
        else {
            return Err(bad());
        };
        if a.id() == b.id() {
            return Err(bad());
        }
        let pair = (a.id().min(b.id()), a.id().max(b.id()));
        if parted.contains(&pair) {
            continue;
        }
        let Surface::Plane(plane) = patch.surface() else {
            return Err(bad());
        };
        let from = patch.uses().next().ok_or_else(bad)?.edge().start().point();
        let up = plane.frame().z();
        let mut apart = false;
        for (x, y) in [(a, b), (b, a)] {
            let half = |axis| Beyond { from, axis, zone };
            apart = apart
                || strip_keeps_side(x, &half(up), budget, stop)?
                    && strip_keeps_side(y, &half(-up), budget, stop)?;
        }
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
    use scx_num::vector3d::sqrt;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::Net;
    use std::sync::Arc;

    const ZONE: f64 = 1e-5;

    fn bezier_knots(degree: usize, end: f64) -> KnotVector {
        let mut k = vec![0.0; degree + 1];
        k.extend(vec![end; degree + 1]);
        KnotVector::new(degree, k).unwrap()
    }

    /// `rows` of control points along `u` over `0..=end`, weighted across by `w`.
    fn strip(end: f64, rows: &[Vec<[f64; 3]>], w: &[f64]) -> NurbsSurface<3> {
        let (nu, nv) = (rows.len(), w.len());
        let weights = (0..nu).flat_map(|_| w.iter().copied()).collect();
        NurbsSurface::new(
            bezier_knots(nu - 1, end),
            bezier_knots(nv - 1, 1.0),
            Net::new(nu, nv, rows.concat()).unwrap(),
            Some(Net::new(nu, nv, weights).unwrap()),
        )
        .unwrap()
    }

    /// Whether the whole patch keeps to the side `up` (1 or -1) of `z = 0`.
    fn keeps(s: &NurbsSurface<3>, up: f64) -> bool {
        let d = s.domain();
        let sides: Vec<(Curve, Extent1d)> = [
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
        .into();
        let p = Beyond {
            from: Point3::new(0.0, 0.0, 0.0),
            axis: UnitVec3::checked(Vec3::new(0.0, 0.0, up)).unwrap(),
            zone: ZONE,
        };
        let edges = sides.iter().map(|(c, over)| (c, *over));
        keeps_side(s, d, edges, &p, &mut Budget::new(1 << 16), &Stop::new()).unwrap()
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
