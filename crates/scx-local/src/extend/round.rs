// Written for solidcorex. Apache-2.0.
//! The room a sheet of several faces leaves round the axis of the surface they lie on (row
//! PF11396): a ruling or a meridian turned about that axis meets the sheet's own other side
//! after less than a turn, and past it the sheet would lie on itself.
//!
//! The arcs beside the turned edge say so for a sheet of one face, for one arc then grows past
//! its own whole turn ([`ExtendRefusal::Wraps`]). Where the sheet is cut into faces round the
//! axis each arc grows by its own face's share only, so the sheet's boundary is read instead, as
//! the pin's `trim_extend::turn::room_to_a_turn` does (solidcore#38414): the faces joined to the edge's across
//! shared edges that lie on its surface, and of their edges the first met on the way out that
//! shares a length of the ruling or meridian with the turned edge. An edge turned towards it takes
//! its own turn off the way. A rest no wider than one section tolerance where the two are nearest
//! the axis is none, as for one arc ([`whole_turn`](crate::turns)).
//!
//! What two edges share is measured along the ruling or meridian itself: along the axis a band by
//! a sphere's pole, or on a flat cone, has next to no height. A length no longer than one section
//! tolerance is no contact, but a side cut into short edges is still one side: short lengths that
//! run on from each other count together, whichever edges they are of.
//!
//! The pin asks it of cylinders, and tells nothing where an edge that is no ruling stands in the
//! way (it builds). Here cones, spheres and tori are read too, and any other edge in the way is
//! enclosed piece by piece: a point of it the turned edge sweeps over is a refusal, every piece
//! past the sweep or off its length is room; what neither settles is
//! [`ExtendUnsupported::RunBackUndecided`] under [`Proofs::Prove`], and owed otherwise.

use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Owing;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Finished, UseGeom};
use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, same_surface};

use super::{ExtendRefusal, ExtendUnsupported, Grow, Moved, SQUARE, Turn};
use crate::error::LocalError;
use crate::replace::absent;

/// The most pieces one edge is cut into: a limit on the work, past which it is not settled.
const MAX_PIECES: usize = 4096;

/// What a ruling or a meridian of the surface is.
#[derive(Clone, Copy, Debug)]
enum Along {
    /// A cylinder's ruling, this far from the axis.
    Straight(f64),
    /// A cone's: its radius at the base, and the sine and cosine of its half angle, the sine below
    /// nought where it narrows along the axis.
    Slant { rho: f64, sin: f64, cos: f64 },
    /// A sphere's meridian, of its radius.
    Meridian(f64),
    /// A torus's, round the tube: its spine and tube radii.
    Tube { spine: f64, tube: f64 },
}

/// The turned edge's surface, read about its axis from where the edge stood.
#[derive(Clone, Copy, Debug)]
struct Round {
    base: Point3,
    axis: Vec3,
    /// The unit directions from the axis to the edge as it stood, and square to it the way it
    /// is turned.
    from: Vec3,
    out: Vec3,
    along: Along,
    /// Where the turned edge lies: lengths along the ruling or meridian it is.
    low: f64,
    high: f64,
}

/// What stands in the way of a turned edge.
enum Way {
    /// A ruling or a meridian this far round, in `[0, 2 pi)`.
    Ruling(f64),
    /// Nothing beside the edge.
    Clear,
    /// Any other curve.
    Other,
}

impl Round {
    fn of(s: &Surface, t: &Turn, curve: &Curve, over: Extent1d) -> Option<Self> {
        let from = t.from.normalized()?.as_vec();
        let round = t.axis.cross(from);
        let mut at = Self {
            base: t.base,
            axis: t.axis,
            from,
            out: if t.by < 0.0 { round * -1.0 } else { round },
            along: match s {
                Surface::Cylinder(k) => Along::Straight(k.radius().mm()),
                Surface::Cone(k) => {
                    // by the frame's axis, whichever way the cone's sense runs
                    let slope = k.slope_along_z();
                    let cos = 1.0 / (1.0 + slope * slope).sqrt();
                    Along::Slant {
                        rho: k.radius().mm(),
                        sin: slope * cos,
                        cos,
                    }
                }
                Surface::Sphere(k) => Along::Meridian(k.radius().mm()),
                Surface::Torus(k) => Along::Tube {
                    spine: k.major().mm(),
                    tube: k.minor().mm(),
                },
                _ => return None,
            },
            low: 0.0,
            high: 0.0,
        };
        [at.low, at.high] = at.lies(curve, over);
        Some(at)
    }

    fn radial(&self, p: Point3) -> Vec3 {
        let rel = p - self.base;
        rel - self.axis * rel.dot(self.axis)
    }

    /// Where `p` lies along its ruling or meridian, a length.
    fn place(&self, p: Point3) -> f64 {
        let (h, rho) = ((p - self.base).dot(self.axis), self.radial(p).length());
        match self.along {
            Along::Straight(_) => h,
            Along::Slant { sin, cos, .. } => h * cos + rho * sin,
            Along::Meridian(r) => r * fmath::atan2(h, rho),
            Along::Tube { spine, tube } => tube * fmath::atan2(h, rho - spine),
        }
    }

    /// At most how far the places of points within `ball` of `c` are from `c`'s; `None` where
    /// they may be anywhere.
    fn spread(&self, c: Point3, ball: f64) -> Option<f64> {
        let (h, rho) = ((c - self.base).dot(self.axis), self.radial(c).length());
        // the angle a ball takes up seen from the centre of the meridian's circle
        let (r, off) = match self.along {
            Along::Straight(_) | Along::Slant { .. } => return Some(ball),
            Along::Meridian(r) => (r, (h * h + rho * rho).sqrt()),
            Along::Tube { spine, tube } => {
                let x = rho - spine;
                (tube, (h * h + x * x).sqrt())
            }
        };
        (ball < off).then(|| r * fmath::asin(ball / off) * (1.0 + 1e-12))
    }

    /// The least and the greatest radius of the surface over the places `[lo, hi]`.
    fn radii(&self, lo: f64, hi: f64) -> [f64; 2] {
        let of = |s: f64| match self.along {
            Along::Straight(r) => r,
            Along::Slant { rho, sin, cos } => rho * cos * cos + s * sin,
            Along::Meridian(r) => r * fmath::cos(s / r),
            Along::Tube { spine, tube } => spine + tube * fmath::cos(s / tube),
        };
        let (a, b) = (of(lo), of(hi));
        let [mut least, mut most] = [a.min(b), a.max(b)];
        // the circles' own extremes inside: the equator, the tube's outside and inside
        let holds = |at: f64, turn: f64| {
            let k = ((lo - at) / turn).ceil();
            at + k * turn <= hi
        };
        match self.along {
            Along::Straight(_) | Along::Slant { .. } => {}
            Along::Meridian(r) => {
                if lo <= 0.0 && hi >= 0.0 {
                    most = r;
                }
            }
            Along::Tube { spine, tube } => {
                if holds(0.0, TAU * tube) {
                    most = spine + tube;
                }
                if holds(PI * tube, TAU * tube) {
                    least = spine - tube;
                }
            }
        }
        [least, most]
    }

    /// How far round `p` lies on the way out, in `[0, 2 pi)`.
    fn way(&self, p: Point3) -> f64 {
        let r = self.radial(p);
        let turned = fmath::atan2(r.dot(self.out), r.dot(self.from));
        if turned < 0.0 { turned + TAU } else { turned }
    }

    /// Where a ruling or a meridian lies.
    fn lies(&self, curve: &Curve, over: Extent1d) -> [f64; 2] {
        if let (Along::Tube { tube, .. }, Curve::Circle(_)) = (self.along, curve) {
            // its parameter's step is the tube's angle
            let (mid, half) = (
                self.place(curve.point(over.mid())),
                0.5 * tube * over.length(),
            );
            return [mid - half, mid + half];
        }
        let [a, b] = [over.min(), over.max()].map(|t| self.place(curve.point(t)));
        [a.min(b), a.max(b)]
    }

    /// The length of a whole turn of the tube, after which a place comes again; `None` elsewhere.
    fn whole(&self) -> Option<f64> {
        match self.along {
            Along::Tube { tube, .. } => Some(TAU * tube),
            _ => None,
        }
    }

    /// The whole turns of the tube that bring one place beside another; none elsewhere.
    fn turns(&self) -> impl Iterator<Item = f64> + use<> {
        let whole = self.whole();
        core::iter::once(0.0).chain(whole.into_iter().flat_map(|w| [-w, w]))
    }

    /// The lengths `[lo, hi]` and `[low, high]` have in common.
    fn common(
        &self,
        [lo, hi]: [f64; 2],
        [low, high]: [f64; 2],
    ) -> impl Iterator<Item = [f64; 2]> + use<> {
        self.turns()
            .map(move |by| [(lo + by).max(low), (hi + by).min(high)])
            .filter(|[a, b]| b > a)
    }

    /// How far round a ruling that shares `[a, b]` with the edge is where the two are nearest the
    /// axis, given it is `way` round, `0` for one where the edge stands; and that radius.
    fn narrowest(&self, way: f64, [a, b]: [f64; 2], tol: f64) -> (f64, f64) {
        let [least, most] = self.radii(a, b);
        // what ends on the axis meets every other there
        let rho = if least > tol { least } else { most };
        (if (TAU - way) * rho <= tol { 0.0 } else { way }, rho)
    }

    /// Whether every place within `by` of `at` is off the turned edge, or within `near` of its
    /// ends.
    fn off(&self, at: f64, by: f64, near: f64) -> bool {
        self.turns()
            .all(|t| at + t + by <= self.low + near || at + t - by >= self.high - near)
    }

    /// `curve` over `over`, an edge on the same surface, in the way of the turned edge.
    fn meets(&self, curve: &Curve, over: Extent1d, tol: f64) -> Way {
        let straight = match curve {
            Curve::Line(_) => true,
            Curve::Circle(c) => {
                let z = c.frame().z().as_vec();
                if z.cross(self.axis).length() <= SQUARE {
                    // A parallel: the edges at its ends are in the way before it is.
                    return Way::Clear;
                }
                z.dot(self.axis).abs() <= SQUARE
                    && (c.frame().origin() - self.base).dot(z).abs() <= tol
            }
            _ => false,
        };
        let at = [over.min(), over.mid(), over.max()].map(|t| curve.point(t));
        let radii = at.map(|p| self.radial(p).length());
        let far = at
            .into_iter()
            .zip(radii)
            .fold((at[1], radii[1]), |m, x| if x.1 > m.1 { x } else { m });
        // One across the axis stands on two sides of it.
        let side = self.radial(far.0);
        if !straight || at.iter().any(|p| self.radial(*p).dot(side) < -tol * far.1) {
            return Way::Other;
        }
        Way::Ruling(self.way(far.0))
    }

    /// Whether the edge turned by `by` sweeps over a point of `curve`; `None` where it is not
    /// settled.
    fn sweeps(
        &self,
        curve: &Curve,
        over: Extent1d,
        by: f64,
        tol: f64,
        mut charge: impl FnMut() -> Result<(), LocalError>,
    ) -> Result<Option<bool>, LocalError> {
        // so far from the edge's ends is beside it, less on an edge as short as that
        let near = tol.min(0.25 * (self.high - self.low));
        let mut parts = vec![(over.min(), over.max())];
        for _ in 0..MAX_PIECES {
            let Some((a, b)) = parts.pop() else {
                return Ok(Some(false));
            };
            charge()?;
            let box_ = curve.enclose_over(a, b);
            let c = Point3::new(box_.x.mid(), box_.y.mid(), box_.z.mid());
            // a ball about the box, a little over it for the rounding
            let ball = Vec3::from([box_.x, box_.y, box_.z].map(|i| i.hi - i.lo)).length()
                * (0.5 + 1e-12)
                + 1e-12 * (1.0 + (c - self.base).length());
            let rho = self.radial(c).length();
            if let Some(by) = self.spread(c, ball)
                && self.off(self.place(c), by, near)
            {
                continue;
            }
            if rho > ball {
                let (way, wide) = (self.way(c), fmath::asin(ball / rho));
                if way - wide > by + tol / (rho - ball) && way + wide < TAU {
                    continue;
                }
            }
            let m = 0.5 * (a + b);
            let p = curve.point(m);
            if self.radial(p).length() > tol
                && self.way(p) <= by
                && !self.off(self.place(p), 0.0, near)
            {
                return Ok(Some(true));
            }
            if ball <= near || !(a < m && m < b) {
                return Ok(None);
            }
            parts.push((m, b));
            parts.push((a, m));
        }
        Ok(parts.is_empty().then_some(false))
    }
}

/// One step of a walk: the stop asked, `work` paid.
fn step(work: u64, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(work).map_err(CurveError::Exhausted)?)
}

/// What enclosing a part of `curve` costs: a net's points, each its degree and one times.
fn enclosing(curve: &Curve) -> u64 {
    match curve {
        Curve::Nurbs(n) => u64::try_from(n.points().len() * (n.degree() + 1)).unwrap_or(u64::MAX),
        _ => 1,
    }
}

/// What reading `face`'s box costs, paid before it is asked: its outline, for the records on it,
/// and every point of the nets behind it.
fn pay_box(face: Face<'_, Finished>, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    let units = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
    step(
        match face.surface() {
            Surface::Nurbs(n) => units(n.points().points().len()),
            _ => 1,
        },
        budget,
        stop,
    )?;
    for l in &face.record().loops {
        step(units(l.uses.len()).saturating_add(1), budget, stop)?;
        for u in &l.uses {
            if let UseGeom::Pcurve {
                curve: Curve2::Nurbs(n),
                ..
            } = &u.geom
            {
                step(units(n.points().len()), budget, stop)?;
            }
        }
    }
    Ok(())
}

/// Short lengths two edges share, along one ruling: too short to count each alone.
struct Contacts {
    /// Reads every length of one sheet the same, whichever face an edge is of.
    home: Round,
    /// Each with the turned edge it is on.
    spans: Vec<([f64; 2], EdgeId)>,
}

/// The longest run of `spans` that go on from each other, none more than `gap` from the last: the
/// length covered, and an edge of it. With `whole`, a turn, places that far apart are one.
fn longest(spans: &[([f64; 2], EdgeId)], whole: Option<f64>, gap: f64) -> Option<(f64, EdgeId)> {
    let mut all: Vec<([f64; 2], EdgeId)> = spans.to_vec();
    if let Some(whole) = whole {
        for ([a, b], _) in &mut all {
            let by = (*a / whole).floor() * whole;
            (*a, *b) = (*a - by, *b - by);
        }
        let again: Vec<_> = all
            .iter()
            .map(|&([a, b], e)| ([a + whole, b + whole], e))
            .collect();
        all.extend(again);
    }
    all.sort_by(|x, y| x.0[0].total_cmp(&y.0[0]).then(x.1.cmp(&y.1)));
    let mut best: Option<(f64, EdgeId)> = None;
    let mut run: Option<(f64, f64, EdgeId)> = None;
    for ([a, b], e) in all {
        let (covered, end, e) = match run {
            Some((covered, end, first)) if a <= end + gap => {
                (covered + (b - a.max(end)).max(0.0), end.max(b), first)
            }
            _ => (b - a, b, e),
        };
        run = Some((covered, end, e));
        if best.is_none_or(|x| covered > x.0) {
            best = Some((covered, e));
        }
    }
    best
}

/// The faces on one surface joined across the edges they share.
struct Joined {
    faces: BTreeSet<FaceId>,
    /// Their edges, ascending.
    edges: Vec<EdgeId>,
}

/// The faces of `body` on the surface of `f` joined to it across the edges they share.
fn joined(body: &Brep, f: FaceId, budget: &mut Budget, stop: &Stop) -> Result<Joined, LocalError> {
    let first = body.face(f).ok_or_else(|| absent(f.into()))?;
    // the first face's box, once for the sheet, where a surface isn't the very same
    let mut around: Option<Option<Extent3d>> = None;
    // every face asked, with whether it is on the surface
    let mut asked: BTreeMap<FaceId, bool> = BTreeMap::from([(f, true)]);
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    let mut queue = vec![f];
    while let Some(g) = queue.pop() {
        let g = body.face(g).ok_or_else(|| absent(g.into()))?;
        for u in g.uses() {
            step(1, budget, stop)?;
            let e = u.record().edge;
            if !edges.insert(e) {
                continue;
            }
            let e = body.edge(e).ok_or_else(|| absent(e.into()))?;
            for h in e.fins().map(|x| x.face) {
                step(1, budget, stop)?;
                if asked.contains_key(&h) {
                    continue;
                }
                let other = body.face(h).ok_or_else(|| absent(h.into()))?;
                let same = if first.surface() == other.surface() {
                    true
                } else {
                    let around = if let Some(bx) = around {
                        bx
                    } else {
                        pay_box(first, budget, stop)?;
                        *around.insert(first.bounding_box())
                    };
                    pay_box(other, budget, stop)?;
                    matches!(
                        (around, other.bounding_box()),
                        (Some(a), Some(b)) if same_surface(
                            first.surface(),
                            other.surface(),
                            &a.union(b),
                            body.resolution(),
                        )
                    )
                };
                asked.insert(h, same);
                if same {
                    queue.push(h);
                }
            }
        }
    }
    Ok(Joined {
        faces: asked
            .into_iter()
            .filter_map(|(f, on)| on.then_some(f))
            .collect(),
        edges: edges.into_iter().collect(),
    })
}

impl Grow<'_, '_> {
    /// Refuses a turned edge of `moved` that would sweep over its own sheet (see the
    /// [module](self)). A sheet of one face on the surface is left to the arcs beside the edge
    /// and to its loops' own check.
    pub(super) fn room_round(
        &mut self,
        moved: &BTreeMap<EdgeId, Moved>,
        proofs: Proofs,
    ) -> Result<(), LocalError> {
        let (body, tol) = (self.work.body, self.work.tol);
        // Read once for all the edges turned on it: the same face, or one of its own on the
        // very same surface, for "the same" within a tolerance is not passed on.
        let mut read: Vec<(FaceId, Joined)> = Vec::new();
        // By the first of `read` that has the turned edge's face.
        let mut contacts: BTreeMap<usize, Contacts> = BTreeMap::new();
        for (&e, m) in moved {
            let (budget, stop) = (&mut *self.work.budget, self.work.stop);
            step(1, budget, stop)?;
            let Some(turn) = m.turn else { continue };
            let surface = |f: FaceId| body.face(f).map(Face::surface);
            let mut known = None;
            for (k, (f, sheet)) in read.iter().enumerate() {
                step(1, budget, stop)?;
                if sheet.faces.contains(&m.face) && surface(*f) == surface(m.face) {
                    known = Some(k);
                    break;
                }
            }
            let known = if let Some(k) = known {
                k
            } else {
                read.push((m.face, joined(body, m.face, budget, stop)?));
                read.len() - 1
            };
            let Some((_, sheet)) = read.get(known) else {
                continue;
            };
            if sheet.faces.len() < 2 {
                continue;
            }
            let own = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = own.shape() else {
                continue;
            };
            let s = self.work.surface_of(m.face)?;
            let round = Round::of(s, &turn, curve, *interval).ok_or(ExtendUnsupported::Curve(e))?;
            let home = read.iter().position(|(_, s)| s.faces.contains(&m.face));
            let home = home.unwrap_or(known);
            contacts.entry(home).or_insert_with(|| Contacts {
                home: round,
                spans: Vec::new(),
            });
            let mine = (curve, *interval);
            for &n in &sheet.edges {
                step(1, &mut *self.work.budget, self.work.stop)?;
                if n == e {
                    continue;
                }
                let edge = body.edge(n).ok_or_else(|| absent(n.into()))?;
                let EdgeShape::Curve { curve, interval } = edge.shape() else {
                    continue;
                };
                let beside = own.ends().iter().any(|v| edge.ends().contains(v));
                match round.meets(curve, *interval, tol) {
                    Way::Clear => {}
                    Way::Ruling(way) => {
                        // One turned the other way comes to meet this one.
                        let theirs = match moved.get(&n).map(|m| m.turn) {
                            None => 0.0,
                            Some(Some(t)) if t.axis.cross(turn.axis).length() <= SQUARE => {
                                if t.by * turn.by * t.axis.dot(turn.axis) < 0.0 {
                                    t.by.abs()
                                } else {
                                    0.0
                                }
                            }
                            // on a ball read about another axis: how near it comes isn't known
                            Some(_) => {
                                self.unsettled(m.face, proofs)?;
                                0.0
                            }
                        };
                        let lies = round.lies(curve, *interval);
                        let mut short = false;
                        for span in round.common(lies, [round.low, round.high]) {
                            let (way, rho) = round.narrowest(way, span, tol);
                            if (way - theirs - turn.by.abs()) * rho > tol {
                                continue;
                            }
                            if span[1] - span[0] > tol {
                                return Err(ExtendRefusal::Wraps(e).into());
                            }
                            // the next edge of the same side only touches this one
                            short |= !(way <= 0.0 && beside);
                        }
                        if short && let Some(c) = contacts.get_mut(&home) {
                            let a = c.home.lies(mine.0, mine.1);
                            let b = c.home.lies(curve, *interval);
                            c.spans.extend(c.home.common(b, a).map(|s| (s, e)));
                        }
                    }
                    // the turned edge's own neighbour runs on to it
                    Way::Other if beside => {}
                    Way::Other => {
                        let (budget, stop) = (&mut *self.work.budget, self.work.stop);
                        let work = enclosing(curve);
                        let swept = round.sweeps(curve, *interval, turn.by.abs(), tol, || {
                            step(work, budget, stop)
                        })?;
                        match swept {
                            Some(true) => return Err(ExtendRefusal::Wraps(e).into()),
                            Some(false) => {}
                            None => self.unsettled(m.face, proofs)?,
                        }
                    }
                }
            }
        }
        let gap = body.resolution().zone().mm();
        for c in contacts.values() {
            let n = u64::try_from(c.spans.len()).unwrap_or(u64::MAX);
            step(n, &mut *self.work.budget, self.work.stop)?;
            if let Some((covered, e)) = longest(&c.spans, c.home.whole(), gap)
                && covered > tol
            {
                return Err(ExtendRefusal::Wraps(e).into());
            }
        }
        Ok(())
    }

    /// What stands in the way of an edge of `face` is not settled: refused where it is to be
    /// proved, owed otherwise.
    fn unsettled(&mut self, face: FaceId, proofs: Proofs) -> Result<(), LocalError> {
        if proofs == Proofs::Prove {
            return Err(ExtendUnsupported::RunBackUndecided(face).into());
        }
        self.owed.push(Owing {
            owed: Owed::RunsBack,
            at: Some(face.into()),
            basis: Basis::Sampled {
                owed: Owed::RunsBack,
            },
        });
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_curve::Line;
    use scx_num::frame::{Frame, Sense};
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_surface::Cone;

    fn round(along: Along) -> Round {
        Round {
            base: Point3::ORIGIN,
            axis: Vec3::new(0.0, 0.0, 1.0),
            from: Vec3::new(1.0, 0.0, 0.0),
            out: Vec3::new(0.0, 1.0, 0.0),
            along,
            low: 0.0,
            high: 0.0,
        }
    }

    /// The least and the greatest radius over a length of a ring's tube of 10 and 2 and of a ball
    /// of 10: at the ends, or at the inside, the outside or the equator where one is between.
    #[test]
    fn the_radii_are_over_all_that_is_shared() {
        let ring = round(Along::Tube {
            spine: 10.0,
            tube: 2.0,
        });
        let near = |got: [f64; 2], want: [f64; 2]| {
            let off = (got[0] - want[0]).abs().max((got[1] - want[1]).abs());
            assert!(off < 1e-12, "{got:?} {want:?}");
        };
        let at = |a: f64| 2.0 * a * PI;
        near(ring.radii(at(0.0), at(4.0 / 3.0)), [8.0, 12.0]);
        near(
            ring.radii(at(0.5), at(0.75)),
            [10.0 + 2.0 * fmath::cos(0.75 * PI), 10.0],
        );
        near(
            ring.radii(at(-1.25), at(-0.75)),
            [8.0, 10.0 + 2.0 * fmath::cos(0.75 * PI)],
        );
        near(ring.radii(at(1.5), at(2.5)), [10.0, 12.0]);
        let ball = round(Along::Meridian(10.0));
        near(ball.radii(-5.0, 2.0), [10.0 * fmath::cos(0.5), 10.0]);
    }

    /// Over the tube's cut both parts shared count, the inside in the far one too.
    #[test]
    fn a_length_over_the_tubes_cut_is_shared_twice() {
        let mut ring = round(Along::Tube {
            spine: 10.0,
            tube: 2.0,
        });
        let at = |a: f64| 2.0 * a * PI;
        [ring.low, ring.high] = [at(0.1), at(1.9)];
        // from 1.8 on over the cut to 2.2: 1.8 to 1.9 and 0.1 to 0.2
        let mine = [ring.low, ring.high];
        let mut got: Vec<[f64; 2]> = ring.common([at(1.8), at(2.2)], mine).collect();
        got.sort_by(|a, b| a[0].total_cmp(&b[0]));
        assert_eq!(got.len(), 2);
        for (got, want) in got.iter().zip([[0.1, 0.2], [1.8, 1.9]]) {
            let off = (got[0] - at(want[0]))
                .abs()
                .max((got[1] - at(want[1])).abs());
            assert!(off < 1e-12, "{got:?}");
        }
        let (_, rho) = ring.narrowest(3.0, got[0], 1e-5);
        assert!((rho - (10.0 + 2.0 * fmath::cos(0.2 * PI))).abs() < 1e-12);
        assert_eq!(ring.common([at(1.95), at(2.05)], mine).count(), 0);
    }
    /// Four lengths of 1.5e-5 that go on from each other are the one of 6e-5; with a gap wider
    /// than the resolution they are not, and one counted twice is counted once. Over the tube's
    /// cut a run goes on.
    #[test]
    fn short_lengths_that_run_on_are_one() {
        let e = EdgeId::from_raw;
        let four: Vec<_> = (0..4_u32)
            .map(|i| {
                let a = f64::from(i) * 1.5e-5;
                ([a, a + 1.5e-5], e(i))
            })
            .collect();
        let covers = |spans: &[([f64; 2], EdgeId)], whole, want: f64| {
            let (got, _) = longest(spans, whole, 1e-5).unwrap();
            assert!((got - want).abs() < 1e-12, "{got} {want}");
        };
        covers(&four, None, 6e-5);
        covers(&[([0.0, 6e-5], e(0))], None, 6e-5);
        covers(&[four.clone(), four.clone()].concat(), None, 6e-5);
        covers(&[four[0], ([2.6e-5, 4e-5], e(1))], None, 1.5e-5);
        covers(&[([12.0 - 1.5e-5, 12.0], e(0)), four[0]], Some(12.0), 3e-5);
        assert!(longest(&[], None, 1e-5).is_none());
    }

    /// A cone's sense and slope: the place along its ruling is the length there, and its radius
    /// is given back, whichever way it runs along the axis.
    #[test]
    fn a_cones_places_are_lengths_whatever_its_sense() {
        for sense in [Sense::Forward, Sense::Reversed] {
            for half in [0.25 * PI, -0.25 * PI, 0.1, -0.1] {
                let k = Cone::new(Frame::WORLD, Length::from_mm(10.0), half, sense).unwrap();
                let s = Surface::Cone(k);
                let turn = Turn {
                    rot: Affine::IDENTITY,
                    base: Point3::ORIGIN,
                    side: Vec3::X,
                    axis: Vec3::Z,
                    from: Vec3::X,
                    by: 1.0,
                };
                let at = |v: f64| s.point(Point2::new(0.0, v));
                let line = Curve::Line(Line::through(at(0.0), at(2.0)).unwrap());
                let over = Extent1d::new(0.0, 1.0).unwrap();
                let round = Round::of(&s, &turn, &line, over).unwrap();
                let long = at(0.0).distance(at(2.0));
                assert!(
                    (round.high - round.low - long).abs() < 1e-12,
                    "{half} {round:?}"
                );
                let [a, b] = round.radii(round.low, round.high);
                let end = Vec3::new(at(2.0).x, at(2.0).y, 0.0).length();
                assert!((a - end.min(10.0)).abs() < 1e-12 && (b - end.max(10.0)).abs() < 1e-12);
            }
        }
    }
}
