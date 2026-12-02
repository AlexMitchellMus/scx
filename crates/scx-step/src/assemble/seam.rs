// Written for solidcorex. Apache-2.0.
//! The two passes that take the exporter shapes the model needs completed (74 §62): an edge
//! through a pole of its face's sphere or cone is split there, and a face on a periodic
//! surface that the file leaves without a seam is given one.
//!
//! The kernel keeps every loop closed in uv (07 §3 rule 5); ISO 10303-42 asks no seam of an
//! `ADVANCED_FACE`, and allows a `VERTEX_LOOP` bound. So the read completes the topology:
//!
//! - **Poles.** Each edge of a face on a sphere or a cone whose closed-form pcurve refuses
//!   with [`PcurveError::CrossesPole`] inside its interval is split there, in every face
//!   that uses it (the pieces keep the file's entity); the writer's collapsed edge then
//!   joins the pieces at the pole.
//! - **Seams.** On a face with no edge used twice, each loop's pcurves are lifted into one
//!   chain about the surface's natural normal and its turns counted per periodic direction.
//!   A sphere bounded by points alone is given a meridian from pole to pole; one loop that
//!   winds once round a sphere's or a cone's axis is joined to the pole on the face's side;
//!   two loops that wind once each, opposite ways in one direction, are joined to each
//!   other along an iso line (split at the crossing where the second has no vertex there).
//!   The seam is an edge of the face's entity that is not the file's. Any other shape waits
//!   ([`Waits::Seamless`]), and a `VERTEX_LOOP` no seam took waits ([`Waits::VertexLoop`]).

use scx_brep::{Draft, EdgeGeom, EdgeId, EdgeShape, VertexId, VertexRecord};
use scx_curve::{Circle, Curve, Curve2, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_surface::{PcurveError, Pole, Surface, pcurve_of};

use super::{Assembler, EdgeIn, Result, reversed};
use crate::import::{BuildError, Waits};

/// The most splits at poles one face makes: a curve meets a sphere's axis at most twice a
/// turn, so a few turns' worth; past it the writer refuses with its cause.
const MAX_SPLITS: usize = 8;
/// Steps per use in a lifted chain.
const STEPS: usize = 16;

fn co(p: Point2, k: usize) -> f64 {
    if k == 0 { p.x } else { p.y }
}

fn with(p: Point2, k: usize, c: f64) -> Point2 {
    if k == 0 {
        Point2 { x: c, y: p.y }
    } else {
        Point2 { x: p.x, y: c }
    }
}

/// The surface's poles (a sphere's two, a cone's apex, a horn torus's one).
fn poles(surface: &Surface) -> Vec<Pole> {
    match surface {
        Surface::Sphere(s) => s.poles().to_vec(),
        Surface::Cone(c) => vec![c.pole()],
        Surface::Torus(t) => t.pole().into_iter().collect(),
        _ => Vec::new(),
    }
}

/// One use of a loop, its pcurve sampled and lifted into the loop's chain.
struct Use {
    edge: EdgeId,
    /// The vertex it leaves.
    start: VertexId,
    pc: Curve2,
    /// The whole periods added to the pcurve to continue the chain.
    shift: Vec2,
    /// The curve's parameters at the samples, in the use's direction.
    ts: Vec<f64>,
    /// The lifted samples.
    pts: Vec<Point2>,
}

impl Use {
    fn first(&self) -> Option<Point2> {
        self.pts.first().copied()
    }

    fn at(&self, t: f64) -> Point2 {
        self.pc.point(t) + self.shift
    }
}

/// A loop as one lifted chain.
struct Lifted {
    uses: Vec<Use>,
    /// Whole turns in `u` and in `v` (zero for a loop through a pole, where `u` jumps).
    turns: [i64; 2],
}

/// A seam to add: from `va` (a vertex of loop `a`, when there is one) to `vb` (a vertex of
/// loop `b`, or a pole).
struct Seam {
    a: Option<usize>,
    va: VertexId,
    b: Option<usize>,
    vb: VertexId,
    curve: Curve,
    interval: Extent1d,
}

/// The seam's curve from `p0` to `p1` on `surface`, along an iso line: a ruling of a cylinder
/// or a cone, otherwise the circle through the ends and the iso line's middle.
fn seam_curve(surface: &Surface, p0: Point2, p1: Point2) -> Option<(Curve, Extent1d)> {
    let (a, z) = (surface.point(p0), surface.point(p1));
    if let Surface::Cylinder(_) | Surface::Cone(_) = surface {
        let line = Line::through(a, z).ok()?;
        return Some((Curve::Line(line), Extent1d::new(0.0, 1.0)?));
    }
    let m = surface.point(Point2 {
        x: 0.5 * (p0.x + p1.x),
        y: 0.5 * (p0.y + p1.y),
    });
    // A sphere's meridian is centred on the sphere's own centre: the circle through three
    // points of a short seam (one near a pole) is not, and ends a hair past the pole.
    let c = if let Surface::Sphere(s) = surface {
        s.frame().origin()
    } else {
        let (u, v) = (m - a, z - a);
        let w = u.cross(v);
        let ww = w.dot(w);
        if ww.is_nan() || ww <= f64::MIN_POSITIVE {
            return None;
        }
        a + (v.cross(w) * u.dot(u) + w.cross(u) * v.dot(v)) / (2.0 * ww)
    };
    let x = a - c;
    let frame = Frame::new(c, x.cross(m - c), x)?;
    let circle = Circle::new(frame, Length::from_mm(x.length()), Sense::Forward).ok()?;
    let angle = |p: Point3| {
        let d = p - c;
        fmath::atan2(d.dot(frame.y().as_vec()), d.dot(frame.x().as_vec()))
            .rem_euclid(core::f64::consts::TAU)
    };
    let (tm, tz) = (angle(m), angle(z));
    (tm > 0.0 && tz > tm)
        .then(|| Extent1d::new(0.0, tz))
        .flatten()
        .map(|iv| (Curve::Circle(circle), iv))
}

impl Assembler<'_> {
    fn edge_in(&self, id: EdgeId) -> Option<&EdgeIn> {
        self.edges.iter().find(|e| e.id == id)
    }

    fn start_of(&self, (e, s): (EdgeId, Sense)) -> Option<VertexId> {
        let [a, z] = self.edge_in(e)?.ends;
        Some(if s == Sense::Forward { a } else { z })
    }

    fn point_of(&self, v: VertexId) -> Option<Point3> {
        self.draft.vertex(v).map(scx_brep::Vertex::point)
    }

    /// Splits each edge of a face on a sphere or a cone where it crosses a pole.
    pub(super) fn split_at_poles(&mut self) -> Result<()> {
        let res = self.doc.resolution();
        for fi in 0..self.faces.len() {
            let Some(f) = self.faces.get(fi) else {
                continue;
            };
            if !matches!(f.surface, Surface::Sphere(_) | Surface::Cone(_)) {
                continue;
            }
            let surface = f.surface.clone();
            let mut work: Vec<EdgeId> = Vec::new();
            for &(e, _) in f.loops.iter().flatten() {
                if !work.contains(&e) {
                    work.push(e);
                }
            }
            let mut splits = 0;
            while let Some(e) = work.pop() {
                let Some(edge) = self.edge_in(e) else {
                    continue;
                };
                let (lo, hi) = (edge.interval.min(), edge.interval.max());
                let eps = 1e-9 * (hi - lo);
                let crossing = |over: Extent1d| match pcurve_of(&edge.curve, &surface, over, res) {
                    Err(PcurveError::CrossesPole { at }) => Some(at),
                    _ => None,
                };
                let Some(mut at) = crossing(edge.interval) else {
                    continue;
                };
                if at <= lo + eps || at >= hi - eps {
                    // An edge that starts or ends on a pole may be refused there, at its
                    // end; the interval a hair inside its ends gives the crossing past it.
                    let inner = Extent1d::new(lo + 1e-6 * (hi - lo), hi - 1e-6 * (hi - lo));
                    match inner.and_then(crossing) {
                        Some(next) if next > lo + eps && next < hi - eps => at = next,
                        _ => continue,
                    }
                }
                if splits >= MAX_SPLITS {
                    continue;
                }
                if let Some((_, pieces)) = self.split(e, at)? {
                    splits += 1;
                    work.extend(pieces);
                }
            }
        }
        Ok(())
    }

    /// Splits edge `id` at its curve's parameter `at` into two pieces of its entity, in every
    /// face that uses it, and gives the new vertex and the pieces in the edge's direction.
    fn split(&mut self, id: EdgeId, at: f64) -> Result<Option<(VertexId, [EdgeId; 2])>> {
        let Some(k) = self.edges.iter().position(|e| e.id == id) else {
            return Ok(None);
        };
        let Some(old) = self.edges.get(k) else {
            return Ok(None);
        };
        let (curve, entity, [a, z], iv, file) = (
            old.curve.clone(),
            old.entity,
            old.ends,
            old.interval,
            old.file,
        );
        let (Some(i0), Some(i1)) = (Extent1d::new(iv.min(), at), Extent1d::new(at, iv.max()))
        else {
            return Ok(None);
        };
        let v = self.draft.add_vertex(VertexRecord::new(curve.point(at)))?;
        let piece = |draft: &mut Draft, interval: Extent1d, ends: [VertexId; 2]| {
            draft.add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: curve.clone(),
                    interval,
                },
                ends,
            ))
        };
        let p0 = piece(&mut self.draft, i0, [a, v])?;
        let p1 = piece(&mut self.draft, i1, [v, z])?;
        self.draft.remove_edge(id);
        let made = |id, interval, ends| EdgeIn {
            entity,
            id,
            curve: curve.clone(),
            interval,
            ends,
            file,
        };
        if let Some(slot) = self.edges.get_mut(k) {
            *slot = made(p0, i0, [a, v]);
        }
        self.edges.push(made(p1, i1, [v, z]));
        for f in &mut self.faces {
            for l in &mut f.loops {
                *l = l
                    .iter()
                    .flat_map(|&(e, s)| match (e == id, s) {
                        (false, _) => vec![(e, s)],
                        (true, Sense::Forward) => vec![(p0, s), (p1, s)],
                        (true, Sense::Reversed) => vec![(p1, s), (p0, s)],
                    })
                    .collect();
            }
        }
        Ok(Some((v, [p0, p1])))
    }

    /// `uses` (about the natural normal) as one lifted chain, or `None` where a use has no
    /// closed-form pcurve (the writer gives that cause).
    fn lift(&self, uses: &[(EdgeId, Sense)], surface: &Surface, poles: &[Pole]) -> Option<Lifted> {
        let res = self.doc.resolution();
        let domain = surface.domain();
        let periods = [domain.u.period(), domain.v.period()];
        let reach = self.allowance();
        let mut out: Vec<Use> = Vec::with_capacity(uses.len());
        let mut pole = false;
        let mut prev: Option<Point2> = None;
        for &(e, s) in uses {
            let edge = self.edge_in(e)?;
            let start = self.start_of((e, s))?;
            if let Some(p) = self.point_of(start)
                && poles.iter().any(|q| (p - q.point).length() <= reach)
            {
                pole = true;
            }
            let pc = pcurve_of(&edge.curve, surface, edge.interval, res).ok()?;
            let (lo, hi) = (edge.interval.min(), edge.interval.max());
            let ts: Vec<f64> = (0..=STEPS)
                .map(|i| {
                    let f = i as f64 / STEPS as f64;
                    if s == Sense::Forward {
                        lo + (hi - lo) * f
                    } else {
                        hi - (hi - lo) * f
                    }
                })
                .collect();
            let first = pc.point(*ts.first()?);
            let mut shift = Vec2::default();
            if let Some(p) = prev {
                let whole = |k: usize, per: Option<f64>| {
                    per.map_or(0.0, |per| ((co(p, k) - co(first, k)) / per).round() * per)
                };
                shift = Vec2 {
                    x: whole(0, periods[0]),
                    y: whole(1, periods[1]),
                };
            }
            let pts: Vec<Point2> = ts.iter().map(|&t| pc.point(t) + shift).collect();
            prev = pts.last().copied();
            out.push(Use {
                edge: e,
                start,
                pc,
                shift,
                ts,
                pts,
            });
        }
        let (Some(a), Some(z)) = (out.first().and_then(Use::first), prev) else {
            return Some(Lifted {
                uses: out,
                turns: [0, 0],
            });
        };
        let turn = |k: usize, per: Option<f64>| {
            per.filter(|_| !pole)
                .map_or(0, |per| ((co(z, k) - co(a, k)) / per).round() as i64)
        };
        let turns = [turn(0, periods[0]), turn(1, periods[1])];
        Some(Lifted { uses: out, turns })
    }

    /// Whether a sample of `lifted` stands on the iso line `k = c`, between `s0` and `span`
    /// past it on the side `side`, away from its ends: a seam there would cross a loop.
    fn blocked(
        lifted: &[Lifted],
        k: usize,
        c: f64,
        s0: f64,
        side: f64,
        span: f64,
        pers: [Option<f64>; 2],
    ) -> bool {
        let (pk, ps) = if k == 0 {
            (pers[0], pers[1])
        } else {
            (pers[1], pers[0])
        };
        let Some(pk) = pk else { return true };
        let band = pk / 64.0;
        let margin = span / 32.0;
        lifted
            .iter()
            .flat_map(|l| &l.uses)
            .flat_map(|u| &u.pts)
            .any(|&p| {
                let d = (co(p, k) - c).rem_euclid(pk);
                if d.min(pk - d) >= band {
                    return false;
                }
                let mut t = (co(p, 1 - k) - s0) * side;
                if let Some(ps) = ps {
                    t = t.rem_euclid(ps);
                }
                t > margin && t < span - margin
            })
    }

    /// The vertex at `pole`: a `VERTEX_LOOP`'s there, taken from `points`, or a new one.
    fn pole_vertex(&mut self, pole: Point3, points: &mut Vec<VertexId>) -> Result<VertexId> {
        let reach = self.allowance();
        let found = points.iter().position(|&v| {
            self.point_of(v)
                .is_some_and(|p| (p - pole).length() <= reach)
        });
        if let Some(i) = found {
            return Ok(points.remove(i));
        }
        Ok(self.draft.add_vertex(VertexRecord::new(pole))?)
    }

    /// Gives each face on a periodic surface the file leaves without a seam its seam, and
    /// takes each `VERTEX_LOOP` at a pole into the loop there.
    pub(super) fn seams(&mut self) -> Result<()> {
        for fi in 0..self.faces.len() {
            self.seam_face(fi)?;
        }
        Ok(())
    }

    fn seam_face(&mut self, fi: usize) -> Result<()> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(());
        };
        let (entity, surface, natural) = (f.entity, f.surface.clone(), f.natural);
        let wait = |waits| Err(BuildError::Pending { entity, waits });
        let mut ends: Vec<VertexId> = Vec::new();
        let mut twice = false;
        let mut seen: Vec<EdgeId> = Vec::new();
        for &(e, _) in f.loops.iter().flatten() {
            twice |= seen.contains(&e);
            seen.push(e);
            if let Some(x) = self.edge_in(e) {
                ends.extend(x.ends);
            }
        }
        // A point already on the face's edges is in its loops.
        let mut points: Vec<VertexId> = f
            .points
            .iter()
            .copied()
            .filter(|v| !ends.contains(v))
            .collect();
        let domain = surface.domain();
        let pers = [domain.u.period(), domain.v.period()];
        if pers == [None, None] || twice {
            return if points.is_empty() {
                Ok(())
            } else {
                wait(Waits::VertexLoop)
            };
        }
        let nat: Vec<Vec<(EdgeId, Sense)>> = if natural {
            f.loops.clone()
        } else {
            f.loops.iter().map(|l| reversed(l)).collect()
        };
        let ps = poles(&surface);
        let mut lifted = Vec::with_capacity(nat.len());
        for l in &nat {
            match self.lift(l, &surface, &ps) {
                Some(x) => lifted.push(x),
                None if points.is_empty() => return Ok(()),
                None => return wait(Waits::VertexLoop),
            }
        }
        let winding: Vec<usize> = (0..lifted.len())
            .filter(|&i| lifted.get(i).is_some_and(|l| l.turns != [0, 0]))
            .collect();
        let seam = match *winding.as_slice() {
            [] if points.is_empty() => return Ok(()),
            [] if nat.is_empty() && matches!(surface, Surface::Sphere(_)) => {
                self.whole_sphere(&surface, &mut points)?
            }
            [] => return wait(Waits::VertexLoop),
            [a] => self.seam_to_pole(&surface, &lifted, a, pers, &mut points)?,
            [a, b] => self.band(&surface, &lifted, a, b, pers)?,
            _ => None,
        };
        let Some(seam) = seam else {
            return wait(Waits::Seamless);
        };
        if !points.is_empty() {
            return wait(Waits::VertexLoop);
        }
        self.add_seam(fi, entity, seam)
    }

    /// A sphere bounded by points alone: a meridian from the south pole to the north.
    fn whole_sphere(
        &mut self,
        surface: &Surface,
        points: &mut Vec<VertexId>,
    ) -> Result<Option<Seam>> {
        let Surface::Sphere(s) = surface else {
            return Ok(None);
        };
        let [south, north] = s.poles();
        let Some((curve, interval)) = seam_curve(
            surface,
            Point2 { x: 0.0, y: south.v },
            Point2 { x: 0.0, y: north.v },
        ) else {
            return Ok(None);
        };
        let va = self.pole_vertex(south.point, points)?;
        let vb = self.pole_vertex(north.point, points)?;
        Ok(Some(Seam {
            a: None,
            va,
            b: None,
            vb,
            curve,
            interval,
        }))
    }

    /// One loop winding once round a sphere's or a cone's axis: a seam from one of its
    /// vertices to the pole on the face's side.
    fn seam_to_pole(
        &mut self,
        surface: &Surface,
        lifted: &[Lifted],
        a: usize,
        pers: [Option<f64>; 2],
        points: &mut Vec<VertexId>,
    ) -> Result<Option<Seam>> {
        if !matches!(surface, Surface::Sphere(_) | Surface::Cone(_)) {
            return Ok(None);
        }
        let Some(la) = lifted.get(a) else {
            return Ok(None);
        };
        let [tu, tv] = la.turns;
        if tv != 0 || tu.abs() != 1 {
            return Ok(None);
        }
        // About the natural normal the face lies left of its loop: `+v` of a loop running `+u`.
        let side = tu.signum() as f64;
        let (sum, n) = la
            .uses
            .iter()
            .flat_map(|u| &u.pts)
            .fold((0.0, 0.0), |(s, n), p| (s + p.y, n + 1.0));
        let mean = sum / n;
        let Some(pole) = poles(surface)
            .into_iter()
            .find(|p| (p.v - mean) * side > 0.0)
        else {
            return Ok(None);
        };
        for u in &la.uses {
            let Some(pa) = u.first() else { continue };
            let span = (pole.v - pa.y) * side;
            if span <= 0.0 || Self::blocked(lifted, 0, pa.x, pa.y, side, span, pers) {
                continue;
            }
            let Some((curve, interval)) = seam_curve(surface, pa, with(pa, 1, pole.v)) else {
                continue;
            };
            let vb = self.pole_vertex(pole.point, points)?;
            return Ok(Some(Seam {
                a: Some(a),
                va: u.start,
                b: None,
                vb,
                curve,
                interval,
            }));
        }
        // No vertex sees the pole (the pin's #22812: arcs passing near the pole fan out round
        // it, so the loop passes the vertices' angles more than once): the seam starts where
        // the loop crosses the middle of the widest gap between its samples' angles, the edge
        // split there.
        let Some(pu) = pers[0] else { return Ok(None) };
        let mut angles: Vec<f64> = la
            .uses
            .iter()
            .flat_map(|u| &u.pts)
            .map(|p| p.x.rem_euclid(pu))
            .collect();
        angles.sort_by(f64::total_cmp);
        let mut gaps: Vec<(f64, f64)> = angles
            .iter()
            .zip(angles.iter().cycle().skip(1))
            .map(|(&lo, &hi)| {
                let w = (hi - lo).rem_euclid(pu);
                (w, lo + 0.5 * w)
            })
            .collect();
        gaps.sort_by(|x, y| y.0.total_cmp(&x.0));
        for &(_, c) in gaps.iter().take(4) {
            for u in &la.uses {
                let Some(t) = crossing(u, 0, c, pu) else {
                    continue;
                };
                let pa = u.at(t);
                let span = (pole.v - pa.y) * side;
                if span <= 0.0 || Self::blocked(lifted, 0, pa.x, pa.y, side, span, pers) {
                    continue;
                }
                let Some((curve, interval)) = seam_curve(surface, pa, with(pa, 1, pole.v)) else {
                    continue;
                };
                let edge = u.edge;
                let Some(e) = self.edge_in(edge) else {
                    continue;
                };
                let (iv, [e0, e1]) = (e.interval, e.ends);
                let eps = 1e-9 * iv.length();
                let va = if (t - iv.min()).abs() <= eps {
                    e0
                } else if (t - iv.max()).abs() <= eps {
                    e1
                } else {
                    let Some((v, _)) = self.split(edge, t)? else {
                        continue;
                    };
                    v
                };
                let vb = self.pole_vertex(pole.point, points)?;
                return Ok(Some(Seam {
                    a: Some(a),
                    va,
                    b: None,
                    vb,
                    curve,
                    interval,
                }));
            }
        }
        Ok(None)
    }

    /// Two loops winding once each, opposite ways in one direction: a seam along an iso line
    /// from a vertex of the first to the second, split at the crossing where it has no
    /// vertex there.
    fn band(
        &mut self,
        surface: &Surface,
        lifted: &[Lifted],
        a: usize,
        b: usize,
        pers: [Option<f64>; 2],
    ) -> Result<Option<Seam>> {
        let (Some(la), Some(lb)) = (lifted.get(a), lifted.get(b)) else {
            return Ok(None);
        };
        let k = match (la.turns, lb.turns) {
            ([ta, 0], [tb, 0]) if ta.abs() == 1 && tb == -ta => 0,
            ([0, ta], [0, tb]) if ta.abs() == 1 && tb == -ta => 1,
            _ => return Ok(None),
        };
        let (pk, ps) = if k == 0 {
            (pers[0], pers[1])
        } else {
            (pers[1], pers[0])
        };
        let Some(pk) = pk else { return Ok(None) };
        let ta = if k == 0 { la.turns[0] } else { la.turns[1] };
        // Left of a loop running `+u` is `+v`; left of one running `+v` is `-u`.
        let side = if k == 0 { ta.signum() } else { -ta.signum() } as f64;
        let zone = self.doc.resolution().zone().mm();
        // The span from `pa` to the crossing `pb` along the face's side, if any.
        let span = |pa: Point2, pb: Point2| {
            let mut d = (co(pb, 1 - k) - co(pa, 1 - k)) * side;
            if let Some(ps) = ps {
                d = d.rem_euclid(ps);
            }
            (d > 0.0).then_some(d)
        };
        // First a vertex of the second loop on the iso line through a vertex of the first.
        for ua in &la.uses {
            let Some(pa) = ua.first() else { continue };
            let c = co(pa, k);
            for ub in &lb.uses {
                let Some(pb) = ub.first() else { continue };
                let on = with(pb, k, c);
                if (surface.point(on) - surface.point(pb)).length() > zone {
                    continue;
                }
                let Some(d) = span(pa, on) else { continue };
                if Self::blocked(lifted, k, c, co(pa, 1 - k), side, d, pers) {
                    continue;
                }
                let end = with(pa, 1 - k, co(pa, 1 - k) + d * side);
                if let Some((curve, interval)) = seam_curve(surface, pa, end) {
                    return Ok(Some(Seam {
                        a: Some(a),
                        va: ua.start,
                        b: Some(b),
                        vb: ub.start,
                        curve,
                        interval,
                    }));
                }
            }
        }
        // Then the second loop's crossing of the iso line, split there.
        for ua in &la.uses {
            let Some(pa) = ua.first() else { continue };
            let c = co(pa, k);
            for ub in &lb.uses {
                let Some(t) = crossing(ub, k, c, pk) else {
                    continue;
                };
                let on = with(ub.at(t), k, c);
                let Some(d) = span(pa, on) else { continue };
                if Self::blocked(lifted, k, c, co(pa, 1 - k), side, d, pers) {
                    continue;
                }
                let end = with(pa, 1 - k, co(pa, 1 - k) + d * side);
                let Some((curve, interval)) = seam_curve(surface, pa, end) else {
                    continue;
                };
                let edge = ub.edge;
                let Some(e) = self.edge_in(edge) else {
                    continue;
                };
                let (iv, [e0, e1]) = (e.interval, e.ends);
                let eps = 1e-9 * iv.length();
                // At an end the vertex there is the crossing; inside, the edge is split.
                let vb = if (t - iv.min()).abs() <= eps {
                    e0
                } else if (t - iv.max()).abs() <= eps {
                    e1
                } else {
                    let Some((v, _)) = self.split(edge, t)? else {
                        continue;
                    };
                    v
                };
                return Ok(Some(Seam {
                    a: Some(a),
                    va: ua.start,
                    b: Some(b),
                    vb,
                    curve,
                    interval,
                }));
            }
        }
        Ok(None)
    }

    /// Adds `seam` to face `fi` as an edge of its entity, and makes its loops one: the first
    /// loop from the seam's start, the seam, the second loop from its end, the seam back.
    fn add_seam(&mut self, fi: usize, entity: u64, seam: Seam) -> Result<()> {
        let ends = [seam.va, seam.vb];
        let id = self.draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: seam.curve.clone(),
                interval: seam.interval,
            },
            ends,
        ))?;
        self.edges.push(EdgeIn {
            entity,
            id,
            curve: seam.curve,
            interval: seam.interval,
            ends,
            file: false,
        });
        let Some(f) = self.faces.get(fi) else {
            return Ok(());
        };
        let natural = f.natural;
        let nat = |l: &Vec<(EdgeId, Sense)>| if natural { l.clone() } else { reversed(l) };
        let from = |l: Option<usize>, v: VertexId| -> Option<Vec<(EdgeId, Sense)>> {
            let Some(l) = l else { return Some(Vec::new()) };
            let uses = nat(f.loops.get(l)?);
            let at = uses.iter().position(|&u| self.start_of(u) == Some(v))?;
            Some(
                uses.iter()
                    .cycle()
                    .skip(at)
                    .take(uses.len())
                    .copied()
                    .collect(),
            )
        };
        let (Some(first), Some(second)) = (from(seam.a, seam.va), from(seam.b, seam.vb)) else {
            return Err(BuildError::Pending {
                entity,
                waits: Waits::Seamless,
            });
        };
        let mut merged = first;
        merged.push((id, Sense::Forward));
        merged.extend(second);
        merged.push((id, Sense::Reversed));
        if !natural {
            merged = reversed(&merged);
        }
        let mut gone: Vec<usize> = seam.a.into_iter().chain(seam.b).collect();
        gone.sort_unstable();
        if let Some(f) = self.faces.get_mut(fi) {
            for &g in gone.iter().rev() {
                if g < f.loops.len() {
                    f.loops.remove(g);
                }
            }
            f.loops.insert(0, merged);
            f.points.clear();
        }
        Ok(())
    }
}

/// The curve parameter in `u`'s range where its lifted coordinate `k` is `c` modulo `pk`, by
/// bisection between the samples that bracket it.
fn crossing(u: &Use, k: usize, c: f64, pk: f64) -> Option<f64> {
    let pairs = u.ts.iter().zip(&u.pts).zip(u.ts.iter().zip(&u.pts).skip(1));
    for ((&t0, &p0), (&t1, &p1)) in pairs {
        let (g0, g1) = (co(p0, k), co(p1, k));
        let (lo, hi) = (g0.min(g1), g0.max(g1));
        let target = c + ((lo - c) / pk).ceil() * pk;
        if target > hi {
            continue;
        }
        let f = |t: f64| co(u.at(t), k) - target;
        let (mut a, mut b) = (t0, t1);
        let mut fa = f(a);
        for _ in 0..60 {
            if fa == 0.0 {
                return Some(a);
            }
            let m = 0.5 * (a + b);
            let fm = f(m);
            if (fm < 0.0) == (fa < 0.0) {
                (a, fa) = (m, fm);
            } else {
                b = m;
            }
        }
        return Some(0.5 * (a + b));
    }
    None
}
