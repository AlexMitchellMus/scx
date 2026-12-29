// Written for solidcorex. Apache-2.0.
//! A chamfer held from its edge whose foot passes a smooth seam of its wall beyond the seam's end,
//! outside the part (row `PF11877`). Inside the part the foot rolls onto the face across the seam
//! ([`crate::trace`]'s roll-on pieces). Past an open end the wall runs on as the part's walls would:
//! the foot changes to the next face at the seam's line carried on. A piece holds each foot on one
//! surface, so it keeps to the first wall there, and what of those sections is still in the part
//! stands off by as much of the feet's distance as their share of the chord.
//!
//! Such a blend is refused once it stands off by more than the body's zone ([`checked`]), and built
//! where none does as far as it is read. Read on the finished faces: a point on a face's boundary is a
//! station and a share of its chord, and a chord is in the part from the kept foot as far as that
//! boundary. So the farthest any point stands off is on the boundary. The other section is the one of
//! the same blend with the next face for its support, led over the first wall
//! ([`scx_surface::blend::RolledOff`]): both walls' own surfaces are compared, no angle or volume.
//!
//! The boundary is sampled, at the ends of [`PARTS`] parts of each stretch and by halving beside the
//! farthest of them: a shift is a measured one, no bound of the greatest. A chamfer held along a wall
//! that is no plane owes [`Owed::ChamferAlong`] already; between two planes ([`Blend::held_along`] is
//! false) nothing of the face is sampled but this, so it is owed where a foot passed a seam and was let
//! stand ([`checked`]).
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

use scx_brep::op::{Cx, record_owed, sampled_warnings};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, FaceSide};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, BlendNet, RolledOff, Side, Size, Support};
use scx_surface::{Definition, Surface, SurfaceError};

use crate::insert::{Blended, MadeBlend};
use crate::{InsertError, TraceError};

/// The parts each stretch of a face's boundary is read in.
const PARTS: u32 = 16;

/// The halvings that place the farthest point between two parts.
const HALVINGS: u32 = 12;

/// The share of the chord from which a boundary runs along the foot.
const ON_FOOT: f64 = 1.0 - 1e-9;

/// The mean rate between two parts under which the least one between them may be below zero.
const SLOW: f64 = 0.2;

/// The work a section's length read over a wall is paid for as: its station and its quadrature.
const LENGTH_WORK: u64 = 64;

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

    /// The length a foot at `foot`, held `along` from `from` over the wall, may at most have left when
    /// its section, square to `run`, comes to the line: the whole length less the straight way to the
    /// line's point in the section, which no way over a wall is shorter than. `None` where the line is
    /// not between the two: the way to that point and on to the foot is then longer than `along`, by more
    /// than `slack`, whatever the wall's shape. A wall that turns less than some 147 degrees in the
    /// section and still comes to the foot some other way is told so; past that one may be taken for a
    /// passed seam, and is then solved.
    fn left(&self, from: Point3, foot: Point3, run: Vec3, along: f64, slack: f64) -> Option<f64> {
        let dir = self.line.direction();
        let at = (from - self.line.origin()).dot(run) / dir.dot(run);
        let x = self.line.origin() + dir * at;
        let left = along + slack - from.distance(x);
        (left >= x.distance(foot)).then_some(left)
    }
}

/// A foot past a seam's line.
#[derive(Debug, Clone, Copy)]
struct Past {
    /// Its station and the share of the chord toward it.
    station: f64,
    share: f64,
    /// How far past the line it stands.
    by: f64,
    /// The most the face can stand off there: each of the two feet, on the wall carried on and on the
    /// next face, has the same length left from the line on, so they are no farther apart than twice
    /// that. Without bound where the other foot turns with this one ([`Size::Angled`]).
    most: f64,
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
    let let_stand = read?;
    made.done.report.work += work;
    if let_stand.is_empty() {
        return Ok(made);
    }
    let mark = cx.scratch.owed_mark();
    for f in let_stand {
        cx.scratch.owe(Owed::ChamferAlong, Some(Entity::Face(f)));
    }
    let done = &mut made.done;
    let unplaced = record_owed(&mut done.body, cx.scratch, mark).unwrap_or_default();
    done.report.warnings.extend(unplaced);
    done.report.warnings.extend(sampled_warnings(&done.body));
    done.report.warnings.sort();
    done.report.warnings.dedup();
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

/// Every face of `made` a chamfer held from its edge lies on, read; those let stand with a foot past a
/// seam whose own rails owe nothing.
fn each_face(
    body: &Brep,
    made: &Blended,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, InsertError> {
    let mut let_stand = Vec::new();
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
        let along = sheet.net.blend().held_along();
        // between two planes the edge is a line and both feet run along it at its own rate
        if along {
            sheet.runs_on(body, m.edge, budget, stop)?;
        }
        let mut passed = false;
        for k in 0..2 {
            let wall = sheet.wall(k, budget, stop)?;
            let Some(wall) = wall.filter(|&f| body.face(f).is_some()) else {
                continue;
            };
            for seam in seams(body, wall, budget, stop)? {
                passed |= sheet.judged(body, (m.edge, wall, k), &seam, budget, stop)?;
            }
        }
        if passed && !along {
            let_stand.push(m.face);
        }
    }
    Ok(let_stand)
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
    fn wall(
        &self,
        k: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, InsertError> {
        for u in self.face.loops().flat_map(scx_brep::Loop::uses) {
            pay(1, budget, stop)?;
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            let on = [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|&t| self.read((u, t), k).1 > ON_FOOT);
            if !on {
                continue;
            }
            for f in u.edge().fins() {
                pay(1, budget, stop)?;
                if f.face != self.face.id() {
                    return Ok(Some(f.face));
                }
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
            // a use along neither foot is paid for as well
            pay(1, budget, stop)?;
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
            pay(u64::from(PARTS) + 1, budget, stop)?;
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

    /// The foot on support `k` at `at`, where it is past `seam` beyond the seam's end; `None` where it is
    /// not, or its section does not come to the line on the way.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, where the foot is one an angle leads to and its length is read.
    fn past(
        &self,
        at: Place<'a>,
        (seam, k, zone): (&Seam, usize, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Past>, InsertError> {
        let (station, share) = self.read(at, k);
        let uv = at.0.uv_at(at.1);
        let u = if self.flip[0] { -uv.x } else { uv.x };
        let foot = self.point(u, 1.0, k);
        let own = self.net.blend();
        let on = own.spine().jet::<1>(station, Approach::Above);
        let (from, run) = (on.point, on.d[0]);
        let by = -seam.behind(foot);
        if !(by > 0.0 && seam.behind(from) > 0.0 && seam.beyond(from, run)) {
            return Ok(None);
        }
        // the length the foot is held at over the wall; the foot an angle leads to is held at none, and
        // its own is read
        let along = match own.size() {
            Size::Chords(d) => d.get(k).map(|d| d.mm()),
            Size::Angled { distance, on, .. } if *on == k => Some(distance.mm()),
            _ => {
                pay(LENGTH_WORK, budget, stop)?;
                let feet = [self.point(u, 1.0, 0), self.point(u, 1.0, 1)];
                let room = 1e-6 * (1.0 + station.abs());
                seeds(own, feet, budget, stop)?.and_then(|[a, b]| {
                    let uv = if k == 0 { a } else { b };
                    own.held_to(k, foot, uv, [station; 2], [room; 2])
                })
            }
        };
        let left = match along {
            Some(along) => seam.left(from, foot, run, along, zone),
            None => Some(f64::INFINITY),
        };
        let Some(left) = left else {
            return Ok(None);
        };
        let most = match own.size() {
            Size::Chords(_) => share * 2.0 * left,
            _ => f64::INFINITY,
        };
        Ok(Some(Past {
            station,
            share,
            by,
            most,
        }))
    }

    /// [`Self::past`] where the foot is not on the part: `covered` are the stations it is at.
    fn open(
        &self,
        at: Place<'a>,
        of: (&Seam, usize, f64),
        covered: &[[f64; 2]],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Past>, InsertError> {
        let (station, _) = self.read(at, of.1);
        let after = covered.partition_point(|c| c[0] <= station);
        let last = after.checked_sub(1).and_then(|i| covered.get(i));
        if last.is_some_and(|c| station <= c[1]) {
            return Ok(None);
        }
        self.past(at, of, budget, stop)
    }

    /// The stretches of the face's boundary where what is past `seam` is the wall itself, for the foot on
    /// support `k`: a use, by its place in the boundary, whose opening the wall reaches past the line at.
    /// With them the stations the foot stands on the wall's own edge at, ends in order: there the foot is
    /// on the part, whatever line it has passed.
    ///
    /// An opening is a run of uses along neither foot. It is told by its own corner on this foot and no
    /// other's: a wall cut back in one place and not in another ends at the seam in the first alone.
    fn on_wall(
        &self,
        seam: &Seam,
        k: usize,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<bool>, Vec<[f64; 2]>), InsertError> {
        let mut clear = Vec::new();
        let mut covered: Vec<[f64; 2]> = Vec::new();
        for l in self.face.loops() {
            // per use, whether it runs along a foot, and what its corners on this foot say
            let mut uses: Vec<(bool, Option<bool>)> = Vec::new();
            for u in l.uses() {
                pay(5, budget, stop)?;
                let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                    uses.push((false, None));
                    continue;
                };
                let ends = [interval.min(), interval.max()];
                let along = |j: usize| {
                    [ends[0], interval.mid(), ends[1]]
                        .iter()
                        .all(|&t| self.read((u, t), j).1 > ON_FOOT)
                };
                if along(k) {
                    let [a, b] = ends.map(|t| self.read((u, t), k).0);
                    covered.push([a.min(b), a.max(b)]);
                    uses.push((true, None));
                } else if along(1 - k) {
                    uses.push((true, None));
                } else {
                    let mut says = None;
                    for t in ends {
                        if self.read((u, t), k).1 > ON_FOOT {
                            let p = self.past((u, t), (seam, k, zone), budget, stop)?;
                            says = both(says, Some(p.is_some_and(|p| p.by > zone)));
                        }
                    }
                    uses.push((false, says));
                }
            }
            // each opening's uses say the same: from a foot's use on, once round
            let n = uses.len();
            let first = uses.iter().position(|u| u.0).unwrap_or(0);
            let base = clear.len();
            clear.resize(base + n, false);
            let mut opening: Vec<usize> = Vec::new();
            let mut says = None;
            for i in (0..n).map(|i| (first + i) % n).chain([first]) {
                let (foot, corner) = uses.get(i).copied().unwrap_or((true, None));
                if foot || (i == first && !opening.is_empty()) {
                    for j in opening.drain(..) {
                        if let Some(slot) = clear.get_mut(base + j) {
                            *slot = says == Some(true);
                        }
                    }
                    says = None;
                } else {
                    opening.push(i);
                    says = both(says, corner);
                }
            }
        }
        covered.sort_by(|a, b| a[0].total_cmp(&b[0]));
        // joined where they touch, so a station is in the last that starts below it or in none
        let mut joined: Vec<[f64; 2]> = Vec::new();
        for [a, b] in covered {
            match joined.last_mut() {
                Some(last) if a <= last[1] => last[1] = last[1].max(b),
                _ => joined.push([a, b]),
            }
        }
        Ok((clear, joined))
    }

    /// Whether a foot on support `k`, on `wall`, is past `seam` where the wall is not, and the face stands
    /// off by no more than the zone for it wherever that is read.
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
    ) -> Result<bool, InsertError> {
        let zone = body.resolution().zone().mm();
        let (clear, covered) = self.on_wall(seam, k, zone, budget, stop)?;
        let of = (seam, k, zone);
        let mut found: Vec<(Place<'a>, f64)> = Vec::new();
        let mut passed = false;
        let uses = self.face.loops().flat_map(scx_brep::Loop::uses);
        for (u, clear) in uses.zip(clear) {
            pay(1, budget, stop)?;
            let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                continue;
            };
            if clear {
                continue;
            }
            let part = (interval.max() - interval.min()) / f64::from(PARTS);
            pay(u64::from(PARTS) + 1, budget, stop)?;
            for i in 0..=PARTS {
                let at = (
                    u,
                    (interval.min() + part * f64::from(i)).min(interval.max()),
                );
                let p = self.open(at, of, &covered, budget, stop)?;
                let Some(p) = p.filter(|p| p.share <= ON_FOOT) else {
                    continue;
                };
                passed = true;
                if p.most > zone {
                    found.push((at, part));
                }
            }
        }
        if found.is_empty() {
            return Ok(passed);
        }
        let undecided = || InsertError::PastSeamEndUndecided {
            edge,
            seam: seam.edge,
        };
        let next = self
            .led_over(body, wall, k, seam, budget, stop)?
            .ok_or_else(undecided)?;
        let mut off_at = |at| match self.open(at, of, &covered, budget, stop)? {
            Some(p) => self.off(at, p, &next, budget, stop)?.ok_or_else(undecided),
            None => Ok(0.0),
        };
        let mut worst: Option<(Place<'a>, f64, f64)> = None;
        for (at, part) in found {
            let off = off_at(at)?;
            if worst.is_none_or(|(_, _, w)| off > w) {
                worst = Some((at, part, off));
            }
        }
        let Some(((u, at), mut part, mut off)) = worst else {
            return Ok(passed);
        };
        // the farthest place is between two of the parts
        let mut at = at;
        let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
            return Ok(passed);
        };
        for _ in 0..HALVINGS {
            part *= 0.5;
            for t in [at - part, at + part] {
                let t = t.clamp(interval.min(), interval.max());
                let there = off_at((u, t))?;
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
        Ok(passed)
    }

    /// How far the face stands off at `at`, whose foot is `p`, from the one whose foot is on the next
    /// face ([`Self::led_over`]): the two chords' points at one share, both feet of each solved. `None`
    /// where a foot is not found.
    fn off(
        &self,
        at: Place<'a>,
        p: Past,
        next: &Blend,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, InsertError> {
        let uv = at.0.uv_at(at.1);
        let [fu, fv] = self.flip;
        let u = if fu { -uv.x } else { uv.x };
        let v = if fv { -uv.y } else { uv.y };
        let feet = [self.point(u, 1.0, 0), self.point(u, 1.0, 1)];
        let mut read = |blend: &Blend| -> Result<Option<Point3>, InsertError> {
            let Some(seeds) = seeds(blend, feet, budget, stop)? else {
                return Ok(None);
            };
            pay(1, budget, stop)?;
            let settled = blend.feet_settled_from(p.station, seeds).ok();
            Ok(settled.filter(|f| f.residual <= SETTLED).map(|f| {
                let [first, second] = f.feet;
                first + (second - first) * v
            }))
        };
        let (Some(a), Some(b)) = (read(self.net.blend())?, read(next)?) else {
            return Ok(None);
        };
        Ok(Some(a.distance(b)))
    }

    /// The blend with support `k`, on `wall`, taken on over `seam`: the foot is on the next face, its
    /// distance measured over the wall as far as the seam's line and on. `None` where there is none.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop, before a net is carried on.
    fn led_over(
        &self,
        body: &Brep,
        wall: FaceId,
        k: usize,
        seam: &Seam,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Blend>, InsertError> {
        let [s0, s1] = self.net.blend().supports();
        let off = if k == 0 { s0 } else { s1 };
        let onto = body.face(seam.onto).map(scx_brep::Face::surface);
        // each net is copied whole to be carried on
        for s in onto.into_iter().chain([off.surface()]) {
            if let Surface::Nurbs(n) = s {
                pay(n.points().points().len() as u64, budget, stop)?;
            }
        }
        Ok(self.led(body, wall, k, seam))
    }

    /// [`Self::led_over`], paid for.
    fn led(&self, body: &Brep, wall: FaceId, k: usize, seam: &Seam) -> Option<Blend> {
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

/// `work` units taken from `budget`, before they are done, and the stop asked.
fn pay(work: u64, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(work).map_err(InsertError::Exhausted)
}

/// What two of an opening's corners say of the wall there: that it goes on past the line only where
/// every one that says anything does.
const fn both(a: Option<bool>, b: Option<bool>) -> Option<bool> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a && b),
        (Some(x), None) | (None, Some(x)) => Some(x),
        (None, None) => None,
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
    // an edge with one fin on the wall is in its loops once, so none is met twice
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        pay(1, budget, stop)?;
        let x = u.edge();
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            continue;
        };
        // two fins, one on the wall: any other edge is no seam between two faces
        let (2, Some(first), Some(second)) = (x.fins().len(), x.fins().next(), x.fins().nth(1))
        else {
            continue;
        };
        let (own, other) = if first.face == wall {
            (first, second)
        } else {
            (second, first)
        };
        if own.face != wall || other.face == wall {
            continue;
        }
        let fin = own.sense;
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

#[cfg(test)]
mod tests;
