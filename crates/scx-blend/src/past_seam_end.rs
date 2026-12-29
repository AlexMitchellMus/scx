// Written for solidcorex. Apache-2.0.
//! A chamfer held from its edge whose foot passes a smooth seam of its wall beyond the seam's end,
//! outside the part (row `PF11877`). Inside the part the foot rolls onto the face across the seam
//! ([`crate::trace`]'s roll-on pieces). Past an open end the wall runs on as the part's walls would:
//! the foot changes to the next face at the seam's line carried on. A piece holds each foot on one
//! surface, so it keeps to the first wall there, and what of those sections is still in the part
//! stands off by as much of the feet's distance as their share of the chord.
//!
//! Such a blend is refused once it stands off by more than the body's zone ([`checked`]), and built
//! where it does not. Read on the finished faces: a point on a face's boundary is a station and a
//! share of its chord, and a chord is in the part from the kept foot as far as that boundary. So the
//! farthest any point stands off is found on the boundary. The other foot is the one of the same
//! blend with the next face for its support, led over the first wall
//! ([`scx_surface::blend::RolledOff`]): both walls' own surfaces are compared, no angle or volume.
//!
//! The same faces are asked whether a foot runs back against the edge (row `PF11737`): on a wall that
//! bends round the edge it does from the size at which it stands still, and the body then has a cusp
//! along that foot. The march sees it only where a station stands past the bend's tightest place, so a
//! size just past the limit was built. It is too large once past it by more than the zone
//! ([`Sheet::runs_on`]).
//!
//! A foot that passes the seam between its ends and has not rolled on is another fault, row `PF11946`:
//! it is left as it is.
//!
//! Read where the seam is a line. A curved seam has no one way on past its end; there the wall is
//! kept, as before.

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, BlendNet, RolledOff, Side, Support};
use scx_surface::{Definition, Surface, SurfaceError};

use crate::insert::{Blended, MadeBlend};
use crate::{InsertError, TraceError};

/// The parts each stretch of a face's boundary is read in.
const PARTS: u32 = 16;

/// The halvings that place the farthest point between two parts.
const HALVINGS: u32 = 12;

/// The share of the chord from which a boundary runs along the foot.
const ON_FOOT: f64 = 1.0 - 1e-9;

/// The most the two feet stand apart for each unit the first is past the seam's line: each has run on
/// from the seam by the same length, no more than a quarter turn's arc over its height.
const FEET_APART: f64 = 4.0;

/// The most a quarter turn's arc is longer than its chord, with room: how far from the edge and the
/// foot the line between them may cross, for each unit they are apart.
const REACH: f64 = 1.6;

/// The mean rate between two parts under which the least one between them may be below zero.
const SLOW: f64 = 0.2;

/// The residual a foot has settled at, far under any zone.
const SETTLED: f64 = 1e-9;

/// A smooth straight edge of a wall, its line carried on past its ends, and the face across it.
struct Seam {
    edge: EdgeId,
    onto: FaceId,
    /// Along the edge, in the sense of its curve, and into the wall from it.
    line: Line,
    into: Vec3,
    length: f64,
    fin: Sense,
    /// The parameters on the wall of the line's first point.
    seed: Point2,
}

impl Seam {
    /// How far `q` stands from the line on the wall's side, negative past it.
    fn behind(&self, q: Point3) -> f64 {
        (q - self.line.origin()).dot(self.into)
    }

    /// Whether the section square to `along` at `from` crosses the line beyond the edge's ends. Between
    /// them the foot passes the seam inside the part, which is not read here (row `PF11946`).
    fn beyond(&self, from: Point3, along: Vec3) -> bool {
        let at = (from - self.line.origin()).dot(along) / self.line.direction().dot(along);
        // a section along the line has no one crossing
        at.is_finite() && !(0.0..=self.length).contains(&at)
    }

    /// How far `q` stands from the line.
    fn off(&self, q: Point3) -> f64 {
        let d = q - self.line.origin();
        (d - self.line.direction() * d.dot(self.line.direction())).length()
    }
}

/// `made`, the blend of `body`, where no foot past a seam's end puts it off by more than the zone.
/// The work is charged to what `spent`, the blend's own, left of the operation's budget, and is in
/// the report.
///
/// # Errors
///
/// [`InsertError::TooLarge`] where a foot runs back; [`InsertError::PastSeamEnd`] where one past a seam's end
/// puts it off; [`InsertError::PastSeamEndUndecided`] where the foot on
/// the next face is not found and could stand off by more; a spent budget and a stop.
// perf: PF11877: on every face of a chamfer held from its edge: the walls' smooth straight edges, and
// where a wall has one, some 17 points for each stretch of the face's boundary. Two stations are solved
// only at a point whose foot is past the seam by enough to matter
pub(crate) fn checked(
    body: &Brep,
    mut made: Blended,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    let mut budget = cx.budget();
    budget.record(spent);
    let read = each_face(body, &made, &mut budget, cx.stop);
    let work = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(work);
    read?;
    made.done.report.work += work;
    Ok(made)
}

/// A face of the blend, as its points are read.
struct Sheet<'a> {
    face: scx_brep::Face<'a>,
    net: &'a BlendNet,
    flip: [bool; 2],
}

/// A place on a face's boundary: the edge's use and its parameter.
type Place<'a> = (scx_brep::Use<'a>, f64);

fn each_face(
    body: &Brep,
    made: &Blended,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    for m in &made.made {
        let MadeBlend::Rolled(of) = &m.blend else {
            continue;
        };
        if !of.size().from_edge() {
            continue;
        }
        let Some(face) = made.done.body.face(m.face) else {
            continue;
        };
        let Surface::Procedural(p) = face.surface() else {
            continue;
        };
        let Definition::Blend(b) = p.definition() else {
            continue;
        };
        let sheet = Sheet {
            face,
            net: b.base(),
            flip: b.flip(),
        };
        sheet.runs_on(body, m.edge, budget, stop)?;
        for k in 0..2 {
            let Some(wall) = sheet.wall(k, budget)?.filter(|&f| body.face(f).is_some()) else {
                continue;
            };
            for seam in seams(body, wall, budget, stop)? {
                sheet.judged(body, (m.edge, wall, k), &seam, budget, stop)?;
            }
        }
    }
    Ok(())
}

impl<'a> Sheet<'a> {
    /// The station and the share of the chord toward support `k`'s foot at `at`.
    fn read(&self, (u, t): Place<'a>, k: usize) -> (f64, f64) {
        let uv = u.uv_at(t);
        let [fu, fv] = self.flip;
        let v = if fv { -uv.y } else { uv.y };
        let station = self.net.leader().t(if fu { -uv.x } else { uv.x });
        (station, if k == 0 { 1.0 - v } else { v })
    }

    /// The point at station `t` and `share` of the way to support `k`'s foot.
    fn point(&self, u: f64, share: f64, k: usize) -> Point3 {
        let [fu, fv] = self.flip;
        let v = if k == 0 { 1.0 - share } else { share };
        let uv = Point2::new(if fu { -u } else { u }, if fv { -v } else { v });
        self.face.surface().point(uv)
    }

    /// The face of the part along the foot on support `k`: the one across the boundary there.
    fn wall(&self, k: usize, budget: &mut Budget) -> Result<Option<FaceId>, InsertError> {
        for u in self.face.loops().flat_map(scx_brep::Loop::uses) {
            budget.charge(1)?;
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            let on = [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|&t| self.read((u, t), k).1 > ON_FOOT);
            if on && let Some(f) = u.edge().fins().find(|f| f.face != self.face.id()) {
                return Ok(Some(f.face));
            }
        }
        Ok(None)
    }

    /// Whether each foot runs along the face the way the edge does. Where it stands still the size is the
    /// limit's own; below that its rate is less than zero by as much as the size is over the limit, for
    /// each unit of the size.
    ///
    /// # Errors
    ///
    /// [`InsertError::TooLarge`] where a size is over by more than the zone, naming none that fits; a
    /// spent budget and a stop.
    fn runs_on(
        &self,
        body: &Brep,
        edge: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), InsertError> {
        let zone = body.resolution().zone().mm();
        let spine = self.net.blend().spine();
        for u in self.face.loops().flat_map(scx_brep::Loop::uses) {
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            let part = (interval.max() - interval.min()) / f64::from(PARTS);
            let at = |i: u32| (interval.min() + part * f64::from(i)).min(interval.max());
            let Some(k) = (0..2).find(|&k| {
                [0, PARTS / 2, PARTS]
                    .iter()
                    .all(|&i| self.read((u, at(i)), k).1 > ON_FOOT)
            }) else {
                continue;
            };
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(u64::from(PARTS) + 1)?;
            let mut least: Option<(f64, f64)> = None;
            let mut before = None;
            for i in 0..=PARTS {
                let t = at(i);
                let foot = self.face.surface().point(u.uv_at(t));
                let on = spine.point(self.read((u, t), k).0);
                if let Some((foot0, on0)) = before.replace((foot, on)) {
                    let step: Vec3 = on - on0;
                    let rate = (foot - foot0).dot(step) / step.dot(step);
                    if rate < least.map_or(SLOW, |(_, r)| r) {
                        least = Some((t - 0.5 * part, rate));
                    }
                }
            }
            let Some((mut mid, _)) = least else {
                continue;
            };
            let mut over = f64::NEG_INFINITY;
            let mut half = part;
            for _ in 0..HALVINGS {
                for t in [mid, mid - half, mid + half] {
                    let t = t.clamp(interval.min(), interval.max());
                    let there = self.over((u, t), k, budget, stop)?;
                    if let Some(there) = there.filter(|&x| x > over) {
                        (mid, over) = (t, there);
                    }
                }
                half *= 0.5;
            }
            if over > zone {
                return Err(InsertError::too_large(edge, 0.0));
            }
        }
        Ok(())
    }

    /// How far the size is over the one at which the foot on support `k` stands still at `at`: its rate
    /// against the edge's times the size, less than zero short of it. `None` where it is not read.
    fn over(
        &self,
        at: Place<'a>,
        k: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, InsertError> {
        let blend = self.net.blend();
        let (t, _) = self.read(at, k);
        let uv = at.0.uv_at(at.1);
        let u = if self.flip[0] { -uv.x } else { uv.x };
        let feet = [self.point(u, 1.0, 0), self.point(u, 1.0, 1)];
        let Some(seeds) = seeds(blend, feet, budget, stop)? else {
            return Ok(None);
        };
        budget.charge(1)?;
        let Ok(([a, b, c, d], [da, db, dc, dd])) = blend.feet_jet(t, seeds, Approach::Above) else {
            return Ok(None);
        };
        let [s0, s1] = blend.supports();
        let (s, uv, by) = if k == 0 {
            (s0, Point2::new(a, b), [da, db])
        } else {
            (s1, Point2::new(c, d), [dc, dd])
        };
        let j = s.surface().jet::<1>(uv, [Approach::Above; 2]);
        let (Some(p), Some(pu), Some(pv)) = (j.get(0, 0), j.get(1, 0), j.get(0, 1)) else {
            return Ok(None);
        };
        let on = blend.spine().jet::<1>(t, Approach::Above);
        let run = on.d[0];
        let rate = (pu * by[0] + pv * by[1]).dot(run) / run.dot(run);
        let over = -rate * (p - (on.point - Point3::ORIGIN)).length();
        Ok(over.is_finite().then_some(over))
    }

    /// How far past `seam` the foot on support `k` is at `at`, with the station and the share there;
    /// `None` where it is not past it beyond its end, or the section does not start on the wall short of it.
    fn past(&self, at: Place<'a>, seam: &Seam, k: usize) -> Option<(f64, f64, f64)> {
        let (t, share) = self.read(at, k);
        let uv = at.0.uv_at(at.1);
        let u = if self.flip[0] { -uv.x } else { uv.x };
        let foot = self.point(u, 1.0, k);
        let on = self.net.blend().spine().jet::<1>(t, Approach::Above);
        let from = on.point;
        let past = -seam.behind(foot);
        // the seam's line crosses the section between the two, no farther from either than the foot
        // is from the edge: not a line the wall comes round to on its other side
        let near = REACH * foot.distance(from);
        let crosses = seam.behind(from) > 0.0 && seam.off(foot) <= near && seam.off(from) <= near;
        (past > 0.0 && crosses && seam.beyond(from, on.d[0])).then_some((past, t, share))
    }

    /// Whether the feet on support `k`, on `wall`, keep the face within the zone past `seam`.
    ///
    /// # Errors
    ///
    /// As [`checked`].
    fn judged(
        &self,
        body: &Brep,
        (edge, wall, k): (EdgeId, FaceId, usize),
        seam: &Seam,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), InsertError> {
        let zone = body.resolution().zone().mm();
        let mut found: Vec<(Place<'a>, f64)> = Vec::new();
        for u in self.face.loops().flat_map(scx_brep::Loop::uses) {
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            let part = (interval.max() - interval.min()) / f64::from(PARTS);
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(u64::from(PARTS) + 1)?;
            for i in 0..=PARTS {
                let at = (
                    u,
                    (interval.min() + part * f64::from(i)).min(interval.max()),
                );
                let Some((past, _, share)) = self.past(at, seam, k) else {
                    continue;
                };
                // the wall itself is there past the seam's line, its foot on it: the seam does not
                // end the wall
                if share > ON_FOOT {
                    if past > zone {
                        return Ok(());
                    }
                } else if share * FEET_APART * past > zone {
                    found.push((at, part));
                }
            }
        }
        if found.is_empty() {
            return Ok(());
        }
        let undecided = || InsertError::PastSeamEndUndecided {
            edge,
            seam: seam.edge,
        };
        let next = self.led_over(body, wall, k, seam).ok_or_else(undecided)?;
        let mut worst: Option<(Place<'a>, f64, f64)> = None;
        for (at, part) in found {
            let off = self
                .off(at, seam, k, &next, budget, stop)?
                .ok_or_else(undecided)?;
            if worst.is_none_or(|(_, _, w)| off > w) {
                worst = Some((at, part, off));
            }
        }
        let Some(((u, at), mut part, mut off)) = worst else {
            return Ok(());
        };
        // the farthest place is between two of the parts
        let mut at = at;
        let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
            return Ok(());
        };
        for _ in 0..HALVINGS {
            part *= 0.5;
            for t in [at - part, at + part] {
                let t = t.clamp(interval.min(), interval.max());
                let there = self
                    .off((u, t), seam, k, &next, budget, stop)?
                    .ok_or_else(undecided)?;
                if there > off {
                    (at, off) = (t, there);
                }
            }
        }
        if off > zone {
            return Err(InsertError::PastSeamEnd {
                edge,
                seam: seam.edge,
                off,
            });
        }
        Ok(())
    }

    /// How far the face stands off at `at` from the one whose foot on support `k` is on the next face
    /// ([`Self::led_over`]); `None` where a foot is not found.
    fn off(
        &self,
        at: Place<'a>,
        seam: &Seam,
        k: usize,
        next: &Blend,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, InsertError> {
        let Some((_, t, share)) = self.past(at, seam, k) else {
            return Ok(Some(0.0));
        };
        let uv = at.0.uv_at(at.1);
        let u = if self.flip[0] { -uv.x } else { uv.x };
        let feet = [self.point(u, 1.0, 0), self.point(u, 1.0, 1)];
        let own = self.net.blend();
        let mut read = |blend: &Blend| -> Result<Option<Point3>, InsertError> {
            let Some(seeds) = seeds(blend, feet, budget, stop)? else {
                return Ok(None);
            };
            budget.charge(1)?;
            let settled = blend.feet_settled_from(t, seeds).ok();
            Ok(settled.filter(|f| f.residual <= SETTLED).map(|f| {
                let [first, second] = f.feet;
                if k == 0 { first } else { second }
            }))
        };
        let (Some(a), Some(b)) = (read(own)?, read(next)?) else {
            return Ok(None);
        };
        Ok(Some(share * a.distance(b)))
    }

    /// The blend with support `k`, on `wall`, taken on over `seam`: the foot is on the next face, its
    /// distance measured over the wall as far as the seam's line and on.
    fn led_over(&self, body: &Brep, wall: FaceId, k: usize, seam: &Seam) -> Option<Blend> {
        let own = self.net.blend();
        let next = body.face(seam.onto)?;
        let [s0, s1] = own.supports();
        let off = if k == 0 { s0 } else { s1 };
        let solid = |f: FaceId| {
            body.face(f)
                .map(|x| x.shell(FaceSide::Front).region().is_solid())
        };
        let side = match (off.side(), solid(wall)? == solid(seam.onto)?) {
            (s, true) => s,
            (Side::Front, false) => Side::Back,
            (Side::Back, false) => Side::Front,
        };
        let onto = crate::trace::room::led_from(&Arc::new(next.surface().clone()));
        let lead = RolledOff {
            surface: crate::trace::room::led_from(off.shared()),
            seam: Curve::Line(seam.line),
            span: [0.0, seam.length],
            fin: seam.fin,
            seed: seam.seed,
            on: [None; 2],
            vertex: None,
            before: None,
        };
        let led = Support::new(onto, side, off.rail().clone()).led_over(off, lead);
        let pair = if k == 0 {
            [led, s1.clone()]
        } else {
            [s0.clone(), led]
        };
        Blend::new(pair, own.spine().clone(), own.size().clone(), own.section())
            .ok()
            .map(|b| b.narrowing_as(own))
    }
}

/// The parameters of `feet` on `blend`'s supports, to start its station from; `None` where one has none.
fn seeds(
    blend: &Blend,
    feet: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, InsertError> {
    let mut seeds = [Point2::ORIGIN; 2];
    for ((slot, s), p) in seeds.iter_mut().zip(blend.supports()).zip(feet) {
        budget.charge(1)?;
        *slot = match s.surface().invert(p, None, None, budget, stop) {
            Ok(i) => i.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => return Ok(None),
        };
    }
    Ok(Some(seeds))
}

/// The smooth straight edges of `wall`, each with the one face across it.
fn seams(
    body: &Brep,
    wall: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Seam>, InsertError> {
    let mut out: Vec<Seam> = Vec::new();
    let Some(face) = body.face(wall) else {
        return Ok(out);
    };
    let within = body.resolution().zone().mm();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        budget.charge(1)?;
        let x = u.edge();
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            continue;
        };
        let mut fins = x.fins().filter(|f| f.face != wall);
        let (Some(other), None) = (fins.next(), fins.next()) else {
            continue;
        };
        let (Ok(fin), false) = (
            crate::chain::fin_sense(body, x.id(), wall),
            out.iter().any(|s| s.edge == x.id()),
        ) else {
            continue;
        };
        let line = curve.line_within_paid(*interval, within, || {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)
        })?;
        if line.is_none() {
            continue;
        }
        let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
        match crate::chain::smooth_seam(body, x.id(), budget, stop) {
            Ok(true) => {}
            Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(TraceError::Stopped) => return Err(InsertError::Stopped),
            // no smooth seam is read there
            Ok(false) | Err(_) => continue,
        }
        let Some(along) = (b - a).normalized().map(UnitVec3::as_vec) else {
            continue;
        };
        budget.charge(1)?;
        let seed = match face.surface().invert(a, None, None, budget, stop) {
            Ok(i) => i.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Err(_) => continue,
        };
        let Some(n) = face.surface().normal(seed, [Approach::Above; 2]) else {
            continue;
        };
        let into = n.as_vec().cross(match fin {
            Sense::Forward => along,
            Sense::Reversed => -along,
        });
        let Ok(line) = Line::new(a, along) else {
            continue;
        };
        out.push(Seam {
            edge: x.id(),
            onto: other.face,
            line,
            into,
            length: a.distance(b),
            fin,
            seed,
        });
    }
    Ok(out)
}
