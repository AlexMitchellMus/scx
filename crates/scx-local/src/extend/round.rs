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
//! tolerance is no contact, but a side cut into short edges is still one side: lengths along one
//! ruling that run on from each other, gone the same way by as much, are joined first, whichever
//! edges they are of, and the length and its narrowest rest are asked of the whole. Different
//! rulings stay apart.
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

    /// The radius where `[a, b]` is nearest the axis.
    fn narrowest(&self, [a, b]: [f64; 2], tol: f64) -> f64 {
        let [least, most] = self.radii(a, b);
        // what ends on the axis meets every other there
        if least > tol { least } else { most }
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

/// Pays for a read of the box of `face`, before it is asked: a unit a use, for the records on its
/// outline are read each time, and one a point of a net behind it. A guard on reading outlines
/// over and over; no price for a boundary never read before, nor for a procedural definition.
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

/// What a turned edge has in common with a ruling or a meridian of its sheet.
#[derive(Clone, Copy, Debug)]
struct Contact {
    /// The turned edge.
    edge: EdgeId,
    /// The length they share.
    span: [f64; 2],
    /// Where the two stand, angles about the axis from one place for the whole sheet.
    at: [f64; 2],
    /// How far round the second is from the first, in `[0, 2 pi)`, the way the first is turned.
    way: f64,
    /// How far the two go to meet each other.
    gone: f64,
}

/// All contacts of the edges turned over one sheet.
struct Contacts {
    /// The first of the sheets read that has their faces.
    sheet: usize,
    /// Reads every length and angle of the sheet the same, whichever face an edge is of.
    home: Round,
    all: Vec<Contact>,
}

/// Which of `angles`, each with the radius it is seen at, are the same: a number for each, equal
/// for those that run on from each other by no more than `gap` there. `round`: angles about the
/// axis, in `[0, 2 pi)`, the last beside the first.
fn alike(angles: impl Iterator<Item = (f64, f64)>, gap: f64, round: bool) -> Vec<usize> {
    let mut sorted: Vec<(f64, f64, usize)> =
        angles.enumerate().map(|(k, (a, r))| (a, r, k)).collect();
    sorted.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut out = vec![0; sorted.len()];
    let (mut label, mut last) = (0, None);
    for &(a, r, k) in &sorted {
        if last.is_some_and(|(b, q): (f64, f64)| (a - b) * r.max(q) > gap) {
            label += 1;
        }
        last = Some((a, r));
        if let Some(x) = out.get_mut(k) {
            *x = label;
        }
    }
    if let (true, Some(&(a, r, _)), Some((b, q))) = (round, sorted.first(), last)
        && (a + TAU - b) * r.max(q) <= gap
    {
        for x in &mut out {
            if *x == label {
                *x = 0;
            }
        }
    }
    out
}

impl Contacts {
    /// A turned edge that is left no more than `tol` of room by a ruling it shares more than `tol`
    /// with. Contacts along the same two rulings, gone as much, are one where each runs on from
    /// the last with a gap of at most `gap`; rulings nearer each other than that are the same.
    fn blocked(
        &self,
        tol: f64,
        gap: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<EdgeId>, LocalError> {
        let n = u64::try_from(self.all.len()).unwrap_or(u64::MAX);
        step(n.saturating_mul(4), budget, stop)?;
        let labels = |of: fn(&Contact) -> f64, round: bool| {
            let seen = |c: &Contact| (of(c), self.home.radii(c.span[0], c.span[1])[1]);
            alike(self.all.iter().map(seen), gap, round)
        };
        let [one, two] = [labels(|c| c.at[0], true), labels(|c| c.at[1], true)];
        let [way, gone] = [labels(|c| c.way, true), labels(|c| c.gone, false)];
        let mut sides: BTreeMap<[usize; 4], Vec<Contact>> = BTreeMap::new();
        for ((((c, a), b), w), g) in self.all.iter().zip(one).zip(two).zip(way).zip(gone) {
            sides.entry([a, b, w, g]).or_default().push(*c);
        }
        let mut blocked: Option<EdgeId> = None;
        let mut block = |r: &Run| {
            if r.blocks(&self.home, tol) {
                blocked = Some(blocked.map_or(r.edge, |e| e.min(r.edge)));
            }
        };
        for mut side in sides.into_values() {
            step(u64::try_from(side.len()).unwrap_or(u64::MAX), budget, stop)?;
            // over the place where a whole turn comes round again too
            if let Some(whole) = self.home.whole() {
                for c in &mut side {
                    let by = (c.span[0] / whole).floor() * whole;
                    c.span = c.span.map(|x| x - by);
                }
                side.extend_from_within(..);
                let half = side.len() / 2;
                for c in side.iter_mut().skip(half) {
                    c.span = c.span.map(|x| x + whole);
                }
            }
            side.sort_by(|x, y| x.span[0].total_cmp(&y.span[0]).then(x.edge.cmp(&y.edge)));
            let mut run: Option<Run> = None;
            for c in &side {
                match &mut run {
                    Some(r) if c.span[0] <= r.span[1] + gap => r.add(c),
                    _ => {
                        if let Some(r) = run.replace(Run::of(c)) {
                            block(&r);
                        }
                    }
                }
            }
            if let Some(r) = run {
                block(&r);
            }
        }
        Ok(blocked)
    }
}

/// Contacts along the same two rulings that run on from each other.
struct Run {
    edge: EdgeId,
    span: [f64; 2],
    /// The length shared, without the gaps.
    covered: f64,
    /// The least and the greatest way round, and the furthest gone.
    way: [f64; 2],
    gone: f64,
}

impl Run {
    fn of(c: &Contact) -> Self {
        Self {
            edge: c.edge,
            span: c.span,
            covered: c.span[1] - c.span[0],
            way: [c.way; 2],
            gone: c.gone,
        }
    }

    fn add(&mut self, c: &Contact) {
        self.covered += (c.span[1] - c.span[0].max(self.span[1])).max(0.0);
        self.span[1] = self.span[1].max(c.span[1]);
        self.way = [self.way[0].min(c.way), self.way[1].max(c.way)];
        self.gone = self.gone.max(c.gone);
    }

    /// Whether it is a contact and leaves no room where it is nearest the axis.
    fn blocks(&self, home: &Round, tol: f64) -> bool {
        let rho = home.narrowest(self.span, tol);
        // one a hair short of a whole turn stands where the edge does
        let way = if (TAU - self.way[1]) * rho <= tol {
            0.0
        } else {
            self.way[0]
        };
        self.covered > tol && (way - self.gone) * rho <= tol
    }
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
        let mut contacts: Vec<Contacts> = Vec::new();
        // The faces something not settled stands in the way of, said if nothing refuses.
        let mut open: Vec<FaceId> = Vec::new();
        for (&e, m) in moved {
            let (budget, stop) = (&mut *self.work.budget, self.work.stop);
            step(1, budget, stop)?;
            let Some(turn) = m.turn else { continue };
            let surface = |f: FaceId| body.face(f).map(Face::surface);
            let (mut known, mut home) = (None, None);
            for (k, (f, sheet)) in read.iter().enumerate() {
                step(1, budget, stop)?;
                if sheet.faces.contains(&m.face) {
                    home.get_or_insert(k);
                    if surface(*f) == surface(m.face) {
                        known = Some(k);
                        break;
                    }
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
            let home = home.unwrap_or(known);
            let mut held = None;
            for (k, c) in contacts.iter().enumerate() {
                step(1, &mut *self.work.budget, self.work.stop)?;
                // on a ball two faces may be read about different axes
                if c.sheet == home && c.home.axis.cross(round.axis).length() <= SQUARE {
                    held = Some(k);
                    break;
                }
            }
            let held = held.unwrap_or(contacts.len());
            if held == contacts.len() {
                contacts.push(Contacts {
                    sheet: home,
                    home: round,
                    all: Vec::new(),
                });
            }
            let Some(contacts) = contacts.get_mut(held) else {
                continue;
            };
            let home = contacts.home;
            let mine = home.lies(curve, *interval);
            let stood = home.way(curve.point(interval.mid()));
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
                                open.push(m.face);
                                0.0
                            }
                        };
                        let gone = theirs + turn.by.abs();
                        let at = [stood, home.way(curve.point(interval.mid()))];
                        for span in home.common(home.lies(curve, *interval), mine) {
                            // the next edge of the same side only touches this one
                            let rho = home.narrowest(span, tol);
                            if beside && span[1] - span[0] <= tol && way.min(TAU - way) * rho <= tol
                            {
                                continue;
                            }
                            contacts.all.push(Contact {
                                edge: e,
                                span,
                                at,
                                way,
                                gone,
                            });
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
                            None => open.push(m.face),
                        }
                    }
                }
            }
        }
        let gap = body.resolution().zone().mm();
        for c in &contacts {
            if let Some(e) = c.blocked(tol, gap, &mut *self.work.budget, self.work.stop)? {
                return Err(ExtendRefusal::Wraps(e).into());
            }
        }
        for f in open {
            self.unsettled(f, proofs)?;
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
        let rho = ring.narrowest(got[0], 1e-5);
        assert!((rho - (10.0 + 2.0 * fmath::cos(0.2 * PI))).abs() < 1e-12);
        assert_eq!(ring.common([at(1.95), at(2.05)], mine).count(), 0);
    }
    /// Angles a rounding apart are one, over the place where a turn ends as well; those further
    /// apart than the gap at their radius are not.
    #[test]
    fn angles_are_alike_over_the_end_of_a_turn() {
        let of = |angles: &[f64], r: f64, round: bool| {
            alike(angles.iter().map(|&a| (a, r)), 1e-5, round)
        };
        let angles = [TAU - 1e-9, 1.0, 1e-9, 1.0 + 1e-9, 1.0 + 1e-4];
        assert_eq!(of(&angles, 1.0, true), [0, 1, 0, 1, 2]);
        assert_eq!(of(&angles, 1.0, false), [3, 1, 0, 1, 2]);
        assert_eq!(of(&angles, 0.01, true), [0, 1, 0, 1, 1]);
        assert!(of(&[], 1.0, true).is_empty());
    }

    /// A cone narrow at one end, a ruling of it 6e-5 long opposite the turned edge, whole and as
    /// four: the rest is asked where the whole of it is nearest the axis, so both leave none with
    /// 0.0199 rad to go and both leave room with 0.021. Pieces of rulings apart, gone by different
    /// angles or with a gap between them are no one length.
    #[test]
    fn a_ruling_cut_in_pieces_is_asked_as_one() {
        let e = EdgeId::from_raw;
        let half = core::f64::consts::FRAC_1_SQRT_2;
        // place 0 at the radius 0.001
        let home = round(Along::Slant {
            rho: 0.002,
            sin: half,
            cos: half,
        });
        let low = 0.0;
        assert!((home.radii(low, low)[0] - 0.001).abs() < 1e-15);
        let piece = |i: u32, a: f64, b: f64, left: f64| Contact {
            edge: e(i),
            span: [low + a, low + b],
            at: [0.0, PI],
            way: PI,
            gone: PI - left,
        };
        let asked = |home: Round, all: &[Contact]| {
            let c = Contacts {
                sheet: 0,
                home,
                all: all.to_vec(),
            };
            let blocked = c.blocked(2e-5, 1e-5, &mut Budget::unlimited(), &Stop::new());
            blocked.unwrap().is_some()
        };
        let step = 1.5e-5;
        let four = |left: f64| -> Vec<Contact> {
            (0..4_u32)
                .map(|i| piece(i, f64::from(i) * step, f64::from(i + 1) * step, left))
                .collect()
        };
        for (left, blocks) in [(0.0199, true), (0.021, false)] {
            assert_eq!(asked(home, &[piece(0, 0.0, 6e-5, left)]), blocks);
            let mut all = four(left);
            assert_eq!(asked(home, &all), blocks);
            all.reverse();
            assert_eq!(asked(home, &all), blocks);
            // counted twice they are no longer
            assert_eq!(asked(home, &[four(left), four(left)].concat()), blocks);
        }
        let one = four(0.0199)[0];
        assert!(!asked(home, &[one, one]));
        // the second piece on another ruling, turned further, or past a gap
        let next = four(0.0199)[1];
        assert!(asked(home, &[one, next]));
        let past = Contact {
            span: [2.6e-5, 4.1e-5],
            ..next
        };
        assert!(!asked(home, &[one, past]));
        for other in [
            Contact {
                at: [0.0, PI + 0.1],
                way: PI + 0.1,
                gone: next.gone + 0.1,
                ..next
            },
            Contact {
                at: [0.1, PI],
                ..next
            },
            Contact {
                gone: next.gone + 0.1,
                ..next
            },
        ] {
            assert!(!asked(home, &[one, other]), "{other:?}");
        }
        // over the tube's cut a run goes on, in one round and the next
        let ring = round(Along::Tube {
            spine: 10.0,
            tube: 2.0,
        });
        let whole = 2.0 * TAU;
        let over = [
            piece(0, whole - step, whole, 1e-7),
            piece(1, 0.0, step, 1e-7),
        ];
        assert!(asked(ring, &over));
        assert!(!asked(ring, &over[..1]));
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
