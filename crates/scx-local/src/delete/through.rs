// Written for solidcorex. Apache-2.0.
//! Whether the closure of one pair of a gap of four stands short of the other pair's ridge
//! (rows PF10880, PF10921).
//!
//! Runs `t` and `t + 2` meet where the spokes on each side of run `t + 1` meet each other, and
//! again on each side of run `t + 3`. Where both spokes run on beyond such a place in the closure
//! of the other pair, that face's boundary crosses itself there: the closure is no repair.
//!
//! [`stands`] shows that they do not, on the closure's own trims, each enclosed over its whole
//! span: no surface is asked. A spoke lies along its surface only to the tolerance, and one that
//! meets it at a grazing angle passes through the surface far from where it passes through the
//! other spoke. What is not shown clear is not cleared.
//!
//! [`crosses`] asks the other way, of a closure nothing else speaks against: it is refused where a
//! crossing is found inside both trims. It looks for one over the whole trim, and finding none says
//! nothing.

use scx_curve::{Curve, CurveError};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Contact, CurveSurfaceHit, Surface, SurfaceError, intersect_curve};

use super::{Candidate, EdgeId, Run, VertexId, nth};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent};

/// One end of a trim: its vertex, where that stands and how far off it an edge may end; the
/// trim's parameter there, and its point.
struct End {
    vertex: VertexId,
    at: Point3,
    reach: f64,
    t: f64,
    tip: Point3,
}

/// A spoke as the closure trims it.
struct Trim<'a> {
    curve: &'a Curve,
    span: Extent1d,
    ends: [End; 2],
}

/// Pays `units` of work, and hears a stop, before the work is done.
fn pay(work: &mut Work<'_, '_>, units: usize) -> Result<(), LocalError> {
    #[cfg(test)]
    tests::step(work.stop);
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    work.budget
        .charge(units as u64)
        .map_err(|e| SurfaceError::Exhausted(e).into())
}

/// The units one walk over `c`'s own data costs.
fn size(c: &Curve) -> usize {
    match c {
        Curve::Nurbs(n) => 1 + n.points().len() / 16,
        _ => 1,
    }
}

impl End {
    /// Whether the place `p` stands here, to the reach.
    fn holds(&self, p: Point3) -> bool {
        p.distance(self.at) <= self.reach || p.distance(self.tip) <= self.reach
    }
}

impl<'a> Trim<'a> {
    /// The trim of the spoke `edge` in the closure `cand`.
    fn of(work: &Work<'_, '_>, cand: &'a Candidate, edge: EdgeId) -> Result<Self, LocalError> {
        let (curve, span) = cand.spokes.get(&edge).ok_or(LocalDefect::Boundary)?;
        let old = work.body.edge(edge).ok_or_else(|| absent(edge.into()))?;
        let mut ends = Vec::with_capacity(2);
        for v in old.geometry().ends {
            let end = if let Some(s) = cand.survivor.get(&v) {
                let at = *cand.places.get(s).ok_or(LocalDefect::Boundary)?;
                (*s, at, work.tol)
            } else {
                let x = work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
                // A vertex recorded off its edges stands for any point so near.
                let acc = x.accuracy().map_or(0.0, |r| r.acc.length().mm());
                (v, x.point(), work.tol.max(acc))
            };
            ends.push(end);
        }
        let [a, b] = ends[..] else {
            return Err(LocalDefect::Boundary.into());
        };
        Ok(Self::new(curve, *span, [a, b]))
    }

    /// The trim of `curve` over `span` between two vertices, each with its point and its reach.
    fn new(curve: &'a Curve, span: Extent1d, ends: [(VertexId, Point3, f64); 2]) -> Self {
        let (lo, hi) = (curve.point(span.min()), curve.point(span.max()));
        let [a, b] = ends;
        // which end of the span is whose: the way round that leaves less between them
        let along = lo.distance(a.1) + hi.distance(b.1) <= lo.distance(b.1) + hi.distance(a.1);
        let end = |(vertex, at, reach), low: bool| End {
            vertex,
            at,
            reach,
            t: if low { span.min() } else { span.max() },
            tip: if low { lo } else { hi },
        };
        Self {
            curve,
            span,
            ends: [end(a, along), end(b, !along)],
        }
    }

    /// The part of the trim that holds `share` of its span at `end`, and the rest of it.
    fn part(&self, end: &End, share: f64) -> Option<(Extent1d, Option<Extent1d>)> {
        let (lo, hi) = (self.span.min(), self.span.max());
        if share >= 1.0 {
            return Some((self.span, None));
        }
        let by = share * (hi - lo);
        let at = if end.t <= lo { lo + by } else { hi - by };
        let (low, high) = (Extent1d::new(lo, at)?, Extent1d::new(at, hi)?);
        if !(lo < at && at < hi) {
            return None;
        }
        Some(if end.t <= lo {
            (low, Some(high))
        } else {
            (high, Some(low))
        })
    }

    /// The direction the trim sets off in from `end`.
    fn away(&self, end: &End) -> Vec3 {
        let first = end.t <= self.span.min();
        let side = if first {
            Approach::Above
        } else {
            Approach::Below
        };
        let d = self.curve.jet::<1>(end.t, side).d[0];
        if first { d } else { -d }
    }

    /// The least cosine between `w` and the trim's direction from `end` on over `part`.
    fn along(&self, end: &End, part: Extent1d, w: Vec3) -> f64 {
        let d = self.curve.enclose_jet_over(part.min(), part.max()).d[0];
        let square = |v: Vec3<Ivl>| v.x.square() + v.y.square() + v.z.square();
        let w = Vec3::new(Ivl::from(w.x), Ivl::from(w.y), Ivl::from(w.z));
        let dot = d.dot(w);
        let dot = if end.t <= self.span.min() { dot } else { -dot };
        let long = (square(d) * square(w)).sqrt();
        if dot.lo > 0.0 && long.hi.is_finite() {
            (Ivl::from(dot.lo) / Ivl::from(long.hi)).lo
        } else {
            0.0
        }
    }
}

/// Whether the trims `a` and `b`, over a part of each at the vertex they share (`x`, `y`), are shown
/// to meet nowhere outside its reach. How far apart they are there is not told: two that part at a
/// small angle stay close for a while.
///
/// Along one direction `w` the one trim only goes forward from the vertex and the other only back,
/// each by at least its least cosine of the length it runs. Their ends stand `off` apart, so where
/// they meet neither has run farther than `off` over that cosine. That run and the end's own distance
/// from the vertex have to fit the reach together.
fn part_ways(
    (a, x, over): (&Trim<'_>, &End, Extent1d),
    (b, y, across): (&Trim<'_>, &End, Extent1d),
) -> bool {
    let (Some(u), Some(v)) = (a.away(x).normalized(), b.away(y).normalized()) else {
        return false;
    };
    let w = u.as_vec() - v.as_vec();
    let (forward, back) = (a.along(x, over, w), b.along(y, across, -w));
    if !(forward > 0.0 && back > 0.0) {
        return false;
    }
    // each end's own place, its rounding and what cancels in it enclosed
    let (p, q) = (
        a.curve.point_over(Ivl::from(x.t)),
        b.curve.point_over(Ivl::from(y.t)),
    );
    let far = |p: Point3<Ivl>, q: Point3<Ivl>| {
        let d = p - q;
        Ivl::from(norm3_upper([d.x.mag(), d.y.mag(), d.z.mag()]))
    };
    let off = far(p, q);
    [(x, p, forward), (y, q, back)]
        .iter()
        .all(|(end, tip, least)| {
            let v = end.at;
            let vertex = Point3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
            (far(*tip, vertex) + off / Ivl::from(*least)).hi <= end.reach
        })
}

/// Whether the trims `a` and `b` are shown not to cross: farther apart than the tolerance over all of
/// both, or, where they share a vertex, over all but a part of each at it, over which they meet
/// nowhere outside its reach ([`part_ways`]). `false` says nothing.
fn clear(work: &mut Work<'_, '_>, a: &Trim<'_>, b: &Trim<'_>) -> Result<bool, LocalError> {
    let apart = |work: &mut Work<'_, '_>, over: Extent1d, across: Extent1d| {
        pay(work, 1)?;
        let gap = Length::from_mm(work.tol);
        let (budget, stop) = (&mut *work.budget, work.stop);
        Ok::<_, LocalError>(
            a.curve
                .proved_apart_within(over, b.curve, across, gap, budget, stop)?,
        )
    };
    let shared: Vec<(&End, &End)> = a
        .ends
        .iter()
        .flat_map(|x| b.ends.iter().map(move |y| (x, y)))
        .filter(|(x, y)| x.vertex == y.vertex)
        .collect();
    let (x, y) = match shared[..] {
        [] => return apart(work, a.span, b.span),
        [pair] => pair,
        _ => return Ok(false),
    };
    // The largest halved part of both at the vertex over which they part ways; what is left of each
    // is apart from the other. Parts as short as the vertex's reach tell nothing.
    let mut share = 1.0;
    loop {
        pay(work, size(a.curve) + size(b.curve))?;
        let (Some((over, more)), Some((across, rest))) = (a.part(x, share), b.part(y, share))
        else {
            return Ok(false);
        };
        if part_ways((a, x, over), (b, y, across)) {
            return Ok(match more {
                Some(more) => apart(work, more, b.span)?,
                None => true,
            } && match rest {
                Some(rest) => apart(work, over, rest)?,
                None => true,
            });
        }
        let short = |c: &Curve, e: &End, part: Extent1d| {
            c.point(part.min()).distance(c.point(part.max())) <= e.reach
        };
        if short(a.curve, x, over) && short(b.curve, y, across) {
            return Ok(false);
        }
        share *= 0.5;
    }
}

/// The two places the pair of runs `t` and `t + 2` meets at, each as the runs `(i, far, also)`:
/// on spoke `i`, where it meets run `far`, along which spoke `also` runs.
fn places(t: usize) -> [(usize, usize, usize); 2] {
    [(t, t + 2, t + 1), (t + 2, t, t + 3)].map(|(i, far, also)| (i % 4, far % 4, also % 4))
}

/// Whether the closure `cand` of one pair of runs is shown to run through no place where the other
/// pair, runs `t` and `t + 2`, meets. `false` says nothing.
// perf: two pairs of trims enclosed; asked only where the other pair's ridge crossed a spoke.
pub(super) fn stands(
    work: &mut Work<'_, '_>,
    spokes: &[(EdgeId, Curve)],
    t: usize,
    cand: &Candidate,
) -> Result<bool, LocalError> {
    for (i, _, also) in places(t) {
        let a = Trim::of(work, cand, nth(spokes, i)?.0)?;
        let b = Trim::of(work, cand, nth(spokes, also)?.0)?;
        if !clear(work, &a, &b)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The corners of the box that holds the box `corners` and `c` over `span`; `None` where the curve
/// has no finite box.
fn grown(corners: &[Point3; 8], c: &Curve, span: Extent1d) -> Option<[Point3; 8]> {
    let [low, .., high] = *corners;
    let p = c.enclose_over(span.min(), span.max());
    let lo = Point3::new(low.x.min(p.x.lo), low.y.min(p.y.lo), low.z.min(p.z.lo));
    let hi = Point3::new(high.x.max(p.x.hi), high.y.max(p.y.hi), high.z.max(p.z.hi));
    if ![p.x, p.y, p.z]
        .iter()
        .all(|p| p.lo.is_finite() && p.hi.is_finite())
    {
        return None;
    }
    let mut out = [lo; 8];
    for (i, c) in out.iter_mut().enumerate() {
        *c = Point3::new(
            if i & 1 == 0 { lo.x } else { hi.x },
            if i & 2 == 0 { lo.y } else { hi.y },
            if i & 4 == 0 { lo.z } else { hi.z },
        );
    }
    Some(out)
}

/// Whether a crossing of the trims `a` and `b` is found inside both, away from their ends: where `a`
/// passes through `s`, the surface `b` runs along, within the tolerance of `b`. `false` says
/// nothing.
fn meet_inside(
    work: &mut Work<'_, '_>,
    a: &Trim<'_>,
    s: &Surface,
    b: &Trim<'_>,
    corners: &[Point3; 8],
) -> Result<bool, LocalError> {
    pay(work, size(a.curve))?;
    let Some(corners) = grown(corners, a.curve, a.span) else {
        return Ok(false);
    };
    let se = work.extent(s, &corners)?;
    pay(work, 1)?;
    work.calls += 1;
    let hits = match intersect_curve(a.curve, &a.span, s, &se, work.res, work.budget, work.stop) {
        Ok(hits) => hits,
        // not supported, or left undecided
        Err(e) if e.kind() == ErrorKind::Unsupported => return Ok(false),
        Err(e) => return Err(e.into()),
    };
    for hit in hits {
        pay(work, size(b.curve))?;
        let CurveSurfaceHit::Point {
            point: p,
            contact: Contact::Crossing,
            ..
        } = hit
        else {
            continue;
        };
        if a.ends.iter().chain(&b.ends).any(|x| x.holds(p)) {
            continue;
        }
        let foot = work
            .feet
            .invert(b.curve, p, Some(&b.span), work.budget, work.stop)
            .and_then(|i| {
                b.curve
                    .foot_within_metered(&b.span, p, i, work.budget, work.stop)
            });
        match foot {
            Ok(foot) if foot.distance <= work.tol => return Ok(true),
            Err(e @ (CurveError::Stopped | CurveError::Exhausted(_))) => return Err(e.into()),
            Ok(_) | Err(_) => {}
        }
    }
    Ok(false)
}

/// A gap of four: its runs, their spokes, and the corners of the work box.
type Gap<'a> = (&'a [Run], &'a [(EdgeId, Curve)], &'a [Point3; 8]);

/// Whether the closure `cand` of one pair of runs is found to run through a place where the other
/// pair, runs `t` and `t + 2`, meets. `false` says nothing.
// perf: two spokes met with a surface over their trims, and a foot a place, once for each closure
// of an ordinary gap of four that stands alone.
pub(super) fn crosses(
    work: &mut Work<'_, '_>,
    (runs, spokes, corners): Gap<'_>,
    t: usize,
    cand: &Candidate,
) -> Result<bool, LocalError> {
    for (i, far, also) in places(t) {
        let s = work.surface_of(nth(runs, far)?.face)?.clone();
        let a = Trim::of(work, cand, nth(spokes, i)?.0)?;
        let b = Trim::of(work, cand, nth(spokes, also)?.0)?;
        if meet_inside(work, &a, &s, &b, corners)? {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::{Mutex, PoisonError};

    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};
    use scx_curve::Line;
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Plane;

    use super::super::{Distances, planning};
    use super::*;

    /// The search that is stopped, by its stop's address, and the steps it still makes.
    static HALT: Mutex<Option<(usize, usize)>> = Mutex::new(None);
    /// Held by the test that names searches to stop: one at a time.
    static ONE: Mutex<()> = Mutex::new(());

    fn key(stop: &Stop) -> usize {
        std::ptr::from_ref(stop) as usize
    }

    /// The hook before each paid step: sets the stop at the step a test names.
    pub(super) fn step(stop: &Stop) {
        let mut halt = HALT.lock().unwrap_or_else(PoisonError::into_inner);
        *halt = match *halt {
            Some((k, 0)) if k == key(stop) => {
                stop.set();
                None
            }
            Some((k, n)) if k == key(stop) => Some((k, n - 1)),
            other => other,
        };
    }

    const BOX: f64 = 28.867_513_459_481_287; // half the side of a cube 100 across its corners

    fn corners() -> [Point3; 8] {
        core::array::from_fn(|i| {
            let at = |bit: usize| if i & bit == 0 { -BOX } else { BOX };
            Point3::new(at(1), at(2), at(4))
        })
    }

    fn at(x: f64, y: f64) -> Point3 {
        Point3::new(x, y, 0.0)
    }

    fn wall(origin: Point3, normal: Vec3) -> Surface {
        Plane::new(Frame::new(origin, normal, Vec3::new(0.0, 0.0, 1.0)).unwrap()).into()
    }

    /// The plane `x + y = 10.5`.
    fn slope() -> Surface {
        wall(at(10.5, 0.0), Vec3::new(1.0, 1.0, 0.0))
    }

    fn line(a: Point3, b: Point3) -> (Curve, Extent1d) {
        let l = Line::new(a, b - a).unwrap();
        (l.into(), Extent1d::new(0.0, 1.0).unwrap())
    }

    /// The quarter circle of radius 10 from `(0, 10)` to `(10, 0)`, nearly all of its parameters
    /// spent on its last part: `u = 1024 t / (1 + 1023 t)`.
    fn quarter() -> Curve {
        Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![[0.0, 10.0, 0.0], [10.0, 10.0, 0.0], [10.0, 0.0, 0.0]],
                Some(vec![1.0, 1024.0, 2_097_152.0]),
            )
            .unwrap(),
        ))
    }

    struct Bench {
        body: Brep,
        ids: Vec<VertexId>,
    }

    impl Bench {
        fn new() -> Self {
            let doc = Document::default();
            let up = Frame::new(
                at(0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let one = Length::from_mm(1.0);
            let body = scx_make::block(&up, [one; 3], &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body;
            let ids = body.vertices().map(scx_brep::Vertex::id).collect();
            Self { body, ids }
        }

        fn run<T>(
            &self,
            budget: &mut Budget,
            stop: &Stop,
            ask: impl FnOnce(&mut Work<'_, '_>) -> T,
        ) -> T {
            let res = self.body.resolution();
            let tol = res.xsect().mm();
            ask(&mut planning(
                &self.body,
                (res, tol),
                budget,
                stop,
                Distances::Automatic,
            ))
        }

        /// `curve` over `span` between the vertices numbered `ends`, each at the trim's own end.
        fn trim<'a>(&self, (curve, span): &'a (Curve, Extent1d), ends: [usize; 2]) -> Trim<'a> {
            let [a, b] = ends.map(|i| self.ids.get(i).copied().unwrap());
            let (lo, hi) = (curve.point(span.min()), curve.point(span.max()));
            Trim::new(curve, *span, [(a, lo, 1e-5), (b, hi, 1e-5)])
        }

        fn clear(&self, a: &Trim<'_>, b: &Trim<'_>) -> bool {
            self.run(&mut Budget::unlimited(), &Stop::new(), |w| {
                let there = clear(w, a, b).unwrap();
                assert_eq!(there, clear(w, b, a).unwrap());
                there
            })
        }
    }

    /// `c` over `[lo, hi]`, and the same run backwards.
    fn both_ways(c: &Curve, [lo, hi]: [f64; 2]) -> [(Curve, Extent1d); 2] {
        let back = c.reversed();
        let on =
            |t: f64| back.invert_within(c.point(t), None, &mut Budget::unlimited(), &Stop::new());
        let [u, v] = [lo, hi].map(|t| on(t).unwrap().foot().at);
        [
            (c.clone(), Extent1d::new(lo, hi).unwrap()),
            (back, Extent1d::new(u.min(v), u.max(v)).unwrap()),
        ]
    }

    /// `ask` answers `want` when let run, runs out on every grant short of what that took, and is
    /// stopped at each of its first `steps` steps.
    fn every_step(
        bench: &Bench,
        steps: usize,
        want: bool,
        ask: impl Fn(&mut Work<'_, '_>) -> Result<bool, LocalError>,
    ) {
        let mut whole = Budget::unlimited();
        assert_eq!(bench.run(&mut whole, &Stop::new(), &ask).unwrap(), want);
        for grant in 0..whole.used() {
            let e = bench
                .run(&mut Budget::new(grant), &Stop::new(), &ask)
                .unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
        }
        let _one = ONE.lock().unwrap_or_else(PoisonError::into_inner);
        for n in 0..steps {
            let stop = Stop::new();
            *HALT.lock().unwrap() = Some((key(&stop), n));
            let e = bench
                .run(&mut Budget::unlimited(), &stop, &ask)
                .unwrap_err();
            assert_eq!(e, LocalError::Stopped, "{n}");
            assert!(stop.is_set(), "{n}");
        }
    }

    /// Two trims that cross at a small angle, one of them 5e-6 off the plane it is taken to lie in.
    /// The other meets that plane 20 zones from the crossing, or, cut short, nowhere.
    #[test]
    fn trims_that_cross_at_a_small_angle_are_not_cleared() {
        let bench = Bench::new();
        let b = line(at(-1.0, -0.009_995), at(-0.000_2, 0.000_003));
        for end in [1.0, -0.000_1] {
            let a = line(at(-1.0, 0.0), at(end, 0.0));
            assert!(!bench.clear(&bench.trim(&a, [0, 1]), &bench.trim(&b, [2, 3])));
        }
        // the same two, the first ending 1e-4 mm under the second and more
        let a = line(at(-1.0, 0.0), at(-0.011, 0.0));
        assert!(bench.clear(&bench.trim(&a, [0, 1]), &bench.trim(&b, [2, 3])));
    }

    /// A second place far along a curve of uneven speed, which a reach judged from the speed at its
    /// old end does not get to.
    #[test]
    fn a_second_place_far_along_a_curve_of_uneven_speed_is_seen() {
        let bench = Bench::new();
        let c = quarter();
        let second = c.point(0.018_191_876_375);
        assert!((second.x + second.y - 10.5).abs() < 1e-7);
        // the reach about the old end finds the other place alone
        let seen = bench.run(&mut Budget::unlimited(), &Stop::new(), |w| {
            w.hits(&c, &slope(), c.point(1.0 / 8192.0), &corners())
                .unwrap()
        });
        assert_eq!(seen.len(), 1);
        assert!(seen.iter().all(|p| p.distance(second) > 1.0));

        let long = line(at(9.0, 1.5), at(10.2, 0.3));
        let short = line(at(9.0, 1.5), at(9.9, 0.6));
        for spoke in both_ways(&c, [0.000_06, 0.05]) {
            let a = bench.trim(&spoke, [0, 1]);
            assert!(!bench.clear(&a, &bench.trim(&long, [2, 3])));
            assert!(bench.clear(&a, &bench.trim(&short, [2, 3])));
        }
    }

    #[test]
    fn trims_that_run_together_or_end_on_each_other_are_not_cleared() {
        let bench = Bench::new();
        let a = line(at(0.0, 0.5), at(10.0, 0.5));
        for b in [
            line(at(4.0, 0.5), at(6.0, 0.5)),
            line(at(4.0, 0.500_005), at(6.0, 0.500_005)),
            line(at(5.0, 0.5), at(5.0, 3.0)),
            line(at(10.0, 0.5), at(9.0, 1.5)),
        ] {
            assert!(!bench.clear(&bench.trim(&a, [0, 1]), &bench.trim(&b, [2, 3])));
        }
    }

    /// At a shared vertex the two may meet, and nowhere else. A small angle is enough where they
    /// start at one point, and not where they start 2e-6 apart: they can cross far from it.
    #[test]
    fn a_shared_vertex_is_set_aside_and_no_more() {
        let bench = Bench::new();
        let a = line(at(0.0, 0.5), at(10.0, 0.5));
        for (to, off, want) in [
            (at(9.0, 1.5), 0.0, true),
            (at(9.0, 1.5), 2e-6, true),
            (at(0.0, 0.51), 0.0, true),
            (at(0.0, 0.51), 2e-6, false),
            (at(0.0, 0.5), 0.0, false),
        ] {
            let b = line(at(10.0, 0.5 - off), to);
            for ends in [[1, 2], [3, 2]] {
                let got = bench.clear(&bench.trim(&a, [0, 1]), &bench.trim(&b, ends));
                assert_eq!(got, want && ends == [1, 2], "{to:?} {off} {ends:?}");
            }
        }
    }

    /// Each end is within the reach of the shared vertex and so is the run from it to where the two
    /// cross, but not both together.
    #[test]
    fn a_crossing_past_the_reach_of_ends_off_the_vertex_is_not_cleared() {
        let bench = Bench::new();
        for (x, y, want) in [(9e-6, 4e-7, false), (1e-6, 4e-8, true)] {
            let [a, b] = [1.0, -1.0].map(|s| {
                let l = Line::new(at(x, -s * y), Vec3::new(1.0, s * 0.1, 0.0)).unwrap();
                (Curve::from(l), Extent1d::new(0.0, 1.0).unwrap())
            });
            let (mut a, mut b) = (bench.trim(&a, [0, 1]), bench.trim(&b, [0, 2]));
            for trim in [&mut a, &mut b] {
                let [start, _] = &mut trim.ends;
                start.at = at(0.0, 0.0);
            }
            assert_eq!(bench.clear(&a, &b), want, "{x}");
        }
    }

    /// Lines whose ends are taken far along them, where the products cancel: both ends read as the
    /// origin, and the lines cross 1.5e-5 from it.
    #[test]
    fn ends_that_round_to_one_point_are_read_with_their_rounding() {
        let bench = Bench::new();
        let from = |t: f64, s: f64| {
            let l = Line::new(at(-t, -s * t), Vec3::new(1.0, s, 0.0)).unwrap();
            (Curve::from(l), Extent1d::new(t, t + 1.0).unwrap())
        };
        for (t, want) in [(274_877_906_948.0, false), (0.0, true)] {
            let (a, b) = (from(t, 0.1), from(t, -0.1));
            assert_eq!(a.0.point(t), at(0.0, 0.0));
            assert_eq!(b.0.point(t), at(0.0, 0.0));
            let got = bench.clear(&bench.trim(&a, [0, 1]), &bench.trim(&b, [0, 2]));
            assert_eq!(got, want, "{t}");
        }
    }

    /// `(t^2 - 1, t^3 - t)` over `[-2, 1]` ends at the origin and comes by it at `t = -1`: only the
    /// end is the shared vertex.
    #[test]
    fn a_curve_that_comes_by_the_shared_vertex_before_it_ends_there_is_not_cleared() {
        let bench = Bench::new();
        let (a, b) = (-2.0_f64, 1.0_f64);
        let pole = |p: f64, q: f64, r: f64| {
            [
                (p * q + q * r + r * p) / 3.0 - 1.0,
                p * q * r - (p + q + r) / 3.0,
                0.0,
            ]
        };
        let loops = NurbsCurve::new(
            KnotVector::new(3, vec![a, a, a, a, b, b, b, b]).unwrap(),
            vec![pole(a, a, a), pole(a, a, b), pole(a, b, b), pole(b, b, b)],
            None,
        )
        .unwrap();
        let loops = (
            Curve::Nurbs(std::sync::Arc::new(loops)),
            Extent1d::new(a, b).unwrap(),
        );
        let other = line(at(0.0, 0.0), at(5.0, 0.0));
        let other = bench.trim(&other, [1, 2]);
        assert!(!bench.clear(&bench.trim(&loops, [0, 1]), &other));
        let late = (loops.0, Extent1d::new(-0.5, b).unwrap());
        assert!(bench.clear(&bench.trim(&late, [0, 1]), &other));
    }

    /// Every pair of parts is paid for on the one budget, and a stop is heard at each walk.
    #[test]
    fn a_short_grant_or_a_stop_at_any_step_is_the_answer() {
        let bench = Bench::new();
        let c = (quarter(), Extent1d::new(0.000_01, 0.05).unwrap());
        let tip = c.0.point(0.05);
        let beside = line(at(9.0, 1.5), at(9.9, 0.6));
        let joined = line(tip, at(5.0, 5.0));
        for (b, ends, steps) in [(&beside, [2, 3], 1), (&joined, [1, 2], 2)] {
            let (a, b) = (bench.trim(&c, [0, 1]), bench.trim(b, ends));
            every_step(&bench, steps, true, |w| clear(w, &a, &b));
        }
    }

    /// Far along a curve of uneven speed too. Not where one trim stops short, ends on the other,
    /// shares its end or runs along the far surface.
    #[test]
    fn a_crossing_is_found_only_inside_both_trims() {
        let bench = Bench::new();
        let s = slope();
        let found = |a: &(Curve, Extent1d), b: &(Curve, Extent1d), ends| {
            let (a, b) = (bench.trim(a, [0, 1]), bench.trim(b, ends));
            bench.run(&mut Budget::unlimited(), &Stop::new(), |w| {
                meet_inside(w, &a, &s, &b, &corners()).unwrap()
            })
        };
        let long = line(at(9.0, 1.5), at(10.2, 0.3));
        let short = line(at(9.0, 1.5), at(9.9, 0.6));
        for a in both_ways(&quarter(), [0.000_06, 0.05]) {
            assert!(found(&a, &long, [2, 3]));
            assert!(!found(&a, &short, [2, 3]));
        }
        let b = line(at(10.0, 0.5), at(9.0, 1.5));
        assert!(!found(&line(at(0.0, 0.5), at(10.0, 0.5)), &b, [1, 2]));
        assert!(!found(&line(at(0.0, 0.5), at(12.0, 0.5)), &b, [2, 3]));
        assert!(!found(&line(at(8.0, 2.5), at(10.0, 0.5)), &long, [2, 3]));
    }

    /// A miss is paid for as well.
    #[test]
    fn a_search_for_a_crossing_runs_out_or_stops_at_any_step() {
        let bench = Bench::new();
        let s = slope();
        let c = (quarter(), Extent1d::new(0.000_01, 0.05).unwrap());
        let missing = line(at(0.0, 0.0), at(1.0, 0.0));
        let b = line(at(9.0, 1.5), at(9.9, 0.6));
        for (a, steps) in [(&c, 4), (&missing, 2)] {
            let (a, b) = (bench.trim(a, [0, 1]), bench.trim(&b, [2, 3]));
            every_step(&bench, steps, false, |w| {
                meet_inside(w, &a, &s, &b, &corners())
            });
        }
    }
}
