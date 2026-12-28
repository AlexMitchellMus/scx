// Written for solidcorex. Apache-2.0.
//! The place of a corner where four or more faces meet (row PF10574).
//!
//! A vertex is placed where one of its edges' curves crosses one more of its faces. Where three
//! faces meet that names every face there. Where more do, a crossing can lie off the others: two
//! equal round bars joined square at their ends meet at a corner of four faces, and grown, one
//! bar's end circle crosses the other bar twice, as near the old corner each time, and only one of
//! the two is on the other bar's end (#906).
//!
//! So the crossing the ordinary rules choose stands while it is on every face. One that is not is
//! displaced ([`Choice`]): it is refused in the end unless another takes its place, which has to be
//! on every face and on every edge of the corner. The faces alone do not say it: where two of them
//! are tangent, a point can lie on both within the tolerance and yet be well off the edge between
//! them, and there a corner of four faces has come apart, into two of three. Crossings take its
//! place before touches do, those of the same curve and face first.
//!
//! Once a crossing is displaced, whether another place is found does not hang on which call its hit
//! came in: a touch the ordinary rules choose hides no crossing met beside it, and the hits met
//! beside a touch before the displacement are asked then. Until one is displaced the ordinary order
//! holds, as at any corner: the first crossing on every face places it, and where none is chosen a
//! touch does.
//!
//! What is asked of an edge is its supporting curve, as the corner may move past the edge's old
//! end: any certified piece of a section, for the corner's own piece is picked by nearness only
//! ([`on_edges`]). A loose piece is no evidence, and is refused where it is picked
//! ([`super::kept`]).
//!
//! Each face, piece and other hit asked is a unit of work, found or not and also where its foot was
//! kept, and the stop is asked with it: the ordinary feet on a plane or a conic count nothing.

use std::collections::{BTreeMap, VecDeque};

use scx_brep::EdgeId;
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::{Crossing, HitContact, NewCurve, within_run};
use crate::error::LocalError;
use crate::feet::Feet;

/// An edge of the corner, between two of its faces. A seam is none: it bounds nothing, and the
/// corner may leave it.
pub(super) enum CornerEdge {
    /// One curve; for an unchanged edge with a record, its run and the accuracy held along it.
    Curve(Curve, Option<(Extent1d, f64)>),
    /// The section of the two faces' new surfaces.
    Section(EdgeId),
}

/// The questions [`Choice`] asks of a corner.
pub(super) trait Corner {
    /// A curve and the face it is asked against, with how its hits are told apart.
    type Hand: Copy;
    /// Whether `p` is on every face; with the hand and the parameter it is a hit at, if it is one.
    fn on_faces(&mut self, p: Point3, at: Option<(Self::Hand, f64)>) -> Result<bool, LocalError>;
    /// Whether `p` is on every edge.
    fn on_edges(&mut self, p: Point3) -> Result<bool, LocalError>;
    /// The one of `hits` the ordinary rules choose.
    fn choose(
        &mut self,
        hand: Self::Hand,
        hits: Vec<Crossing>,
    ) -> Result<Option<Crossing>, LocalError>;
    /// Pays for one hit looked at.
    fn pay(&mut self) -> Result<(), LocalError>;
}

/// What the corner's curves have given so far.
pub(super) struct Choice<H> {
    /// The first crossing that did not stand, with its hand and parameter.
    displaced: Option<(Point3, H, f64)>,
    /// The touches met, in order.
    touches: Vec<Point3>,
    /// The hits met beside a touch while no crossing was displaced, not yet asked.
    waiting: VecDeque<(H, Vec<Crossing>)>,
}

/// A place for the corner: the point, and the hand and the parameter of a crossing.
pub(super) type Place<H> = (Point3, Option<(H, f64)>);

impl<H: Copy> Choice<H> {
    pub(super) const fn new() -> Self {
        Self {
            displaced: None,
            touches: Vec::new(),
            waiting: VecDeque::new(),
        }
    }

    /// Takes the hits of one curve on one face, `first` the one the ordinary rules choose. Gives the
    /// crossing that places the corner, if one does.
    pub(super) fn offer(
        &mut self,
        hand: H,
        first: Crossing,
        hits: Vec<Crossing>,
        corner: &mut impl Corner<Hand = H>,
    ) -> Result<Option<Place<H>>, LocalError> {
        let (t, p, contact) = first;
        if contact == HitContact::Crossing {
            if corner.on_faces(p, Some((hand, t)))?
                && (self.displaced.is_none() || corner.on_edges(p)?)
            {
                return Ok(Some((p, Some((hand, t)))));
            }
            self.displaced.get_or_insert((p, hand, t));
        } else {
            self.touches.push(p);
            if self.displaced.is_none() {
                if hits.len() > 1 {
                    self.waiting.push_back((hand, hits));
                }
                return Ok(None);
            }
        }
        if let Some(at) = self.instead(hand, Some(first), &hits, corner)? {
            return Ok(Some(at));
        }
        self.waited(corner)
    }

    /// Asks the hits met before the first crossing was displaced, each list once.
    fn waited(
        &mut self,
        corner: &mut impl Corner<Hand = H>,
    ) -> Result<Option<Place<H>>, LocalError> {
        while self.displaced.is_some()
            && let Some((hand, hits)) = self.waiting.pop_front()
        {
            if let Some(at) = self.instead(hand, None, &hits, corner)? {
                return Ok(Some(at));
            }
        }
        Ok(None)
    }

    /// Of `hits` but `first`, already asked, the crossing that takes the displaced one's place. A
    /// touch that could is kept.
    fn instead(
        &mut self,
        hand: H,
        first: Option<Crossing>,
        hits: &[Crossing],
        corner: &mut impl Corner<Hand = H>,
    ) -> Result<Option<Place<H>>, LocalError> {
        for crossing in [true, false] {
            let mut fit = Vec::new();
            for &hit in hits {
                corner.pay()?;
                if Some(hit) != first
                    && (hit.2 == HitContact::Crossing) == crossing
                    && corner.on_faces(hit.1, Some((hand, hit.0)))?
                    && corner.on_edges(hit.1)?
                {
                    fit.push(hit);
                }
            }
            if fit.is_empty() {
                continue;
            }
            match corner.choose(hand, fit)? {
                Some((t, p, _)) if crossing => return Ok(Some((p, Some((hand, t))))),
                Some((_, p, _)) => self.touches.push(p),
                None => {}
            }
        }
        Ok(None)
    }

    /// The place once every curve was asked and none of their crossings stood: a touch on every
    /// face and edge; else the displaced crossing, to be refused as it is; else the first touch.
    pub(super) fn left(
        mut self,
        corner: &mut impl Corner<Hand = H>,
    ) -> Result<Option<Place<H>>, LocalError> {
        // An error the caller goes on past may have come before all of these were asked.
        if let Some(at) = self.waited(corner)? {
            return Ok(Some(at));
        }
        for &p in &self.touches {
            corner.pay()?;
            if corner.on_faces(p, None)? && corner.on_edges(p)? {
                return Ok(Some((p, None)));
            }
        }
        Ok(match self.displaced {
            Some((p, hand, t)) => Some((p, Some((hand, t)))),
            None => self.touches.first().map(|&p| (p, None)),
        })
    }
}

/// How many hits are copied between two looks at the stop.
const BLOCK: usize = 64;

/// The hits again, for what may take the chosen one's place: a unit each, paid a block at a time.
pub(super) fn copied(
    hits: &[Crossing],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Crossing>, LocalError> {
    let mut all = Vec::new();
    for block in hits.chunks(BLOCK) {
        stop.check().map_err(|_| LocalError::Stopped)?;
        budget
            .charge(block.len() as u64)
            .map_err(CurveError::Exhausted)?;
        all.extend_from_slice(block);
    }
    Ok(all)
}

/// Pays for one step, and asks whether to stop.
pub(super) fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
    stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(budget.charge(1).map_err(CurveError::Exhausted)?)
}

/// Whether `p` lies on each of `faces`, a surface and how far from it `p` may stand.
pub(super) fn on_faces<'s>(
    faces: impl Iterator<Item = Result<(&'s Surface, f64), LocalError>>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    for face in faces {
        let (s, allowed) = face?;
        pay(budget, stop)?;
        if s.invert(p, None, None, budget, stop)?.foot().distance > allowed {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `p` lies within `tol` of the supporting curve of each of `edges`: of a section, of one of
/// its certified pieces. An unchanged edge's recorded accuracy counts where `p`'s foot is on its run,
/// and nowhere past it.
pub(super) fn on_edges(
    (edges, sections): (&[CornerEdge], &BTreeMap<EdgeId, NewCurve>),
    (p, tol): (Point3, f64),
    feet: &mut Feet,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let mut off = |c: &Curve| -> Result<(f64, f64), LocalError> {
        pay(budget, stop)?;
        let at = feet.invert(c, p, None, budget, stop)?.foot().at;
        Ok((at, c.point(at).distance(p)))
    };
    'edges: for edge in edges {
        match edge {
            CornerEdge::Curve(c, held) => {
                let (at, d) = off(c)?;
                let held = held.filter(|(run, _)| within_run(c, run, at));
                if d <= held.map_or(tol, |(_, acc)| acc.max(tol)) {
                    continue;
                }
            }
            CornerEdge::Section(e) => {
                let pieces = sections.get(e).and_then(NewCurve::picks);
                for piece in pieces.map_or(&[][..], super::kept::Picks::certified) {
                    if off(&piece.curve)?.1 <= tol {
                        continue 'edges;
                    }
                }
            }
        }
        return Ok(false);
    }
    Ok(true)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_ssi::analytic::{Contact, IntersectionCurve};
    use scx_surface::Plane;

    use super::super::kept::Kept;
    use super::*;

    const TOL: f64 = 1e-5;

    /// A corner whose hits are places on the x axis, named by it.
    struct Named {
        on_faces: Vec<f64>,
        on_edges: Vec<f64>,
    }

    impl Corner for Named {
        type Hand = char;
        fn on_faces(&mut self, p: Point3, _: Option<(char, f64)>) -> Result<bool, LocalError> {
            Ok(self.on_faces.contains(&p.x))
        }
        fn on_edges(&mut self, p: Point3) -> Result<bool, LocalError> {
            Ok(self.on_edges.contains(&p.x))
        }
        fn choose(&mut self, _: char, hits: Vec<Crossing>) -> Result<Option<Crossing>, LocalError> {
            Ok(nearest(&hits))
        }
        fn pay(&mut self) -> Result<(), LocalError> {
            Ok(())
        }
    }

    /// The hit nearest 0.
    fn nearest(hits: &[Crossing]) -> Option<Crossing> {
        hits.iter().copied().min_by(|a, b| a.0.total_cmp(&b.0))
    }

    fn hit(x: f64, contact: HitContact) -> Crossing {
        (x, Point3::new(x, 0.0, 0.0), contact)
    }

    use scx_surface::Contact::{Crossing as Cross, Tangent};

    /// The place `calls` lead to, by its x, and the call of a crossing.
    fn place(calls: &[Vec<Crossing>], corner: &mut Named) -> (f64, Option<char>) {
        let mut choice = Choice::new();
        for (hits, hand) in calls.iter().zip('a'..) {
            let first = nearest(hits).unwrap();
            if let Some((p, at)) = choice.offer(hand, first, hits.clone(), corner).unwrap() {
                return (p.x, at.map(|(hand, _)| hand));
            }
        }
        let (p, at) = choice.left(corner).unwrap().unwrap();
        (p.x, at.map(|(hand, _)| hand))
    }

    /// One curve crosses its face off the fourth face and touches it farther on, on every face and
    /// edge. The next curve crosses on every face, past the end of a tangent edge: with the first
    /// crossing displaced that does not stand, and the touch is the place.
    #[test]
    fn a_displaced_crossing_is_not_forgotten_for_a_touch() {
        let mut corner = Named {
            on_faces: vec![2.0, 3.0],
            on_edges: vec![2.0],
        };
        let calls = [
            vec![hit(1.0, Cross), hit(2.0, Tangent)],
            vec![hit(3.0, Cross)],
        ];
        assert_eq!(place(&calls, &mut corner), (2.0, None));
    }

    /// The same without the touch: what is left is the first displaced crossing, with its hand.
    #[test]
    fn a_displaced_crossing_is_what_is_left() {
        let mut corner = Named {
            on_faces: vec![3.0],
            on_edges: vec![],
        };
        let calls = [1.0, 3.0, 0.5].map(|x| vec![hit(x, Cross)]);
        assert_eq!(place(&calls, &mut corner), (1.0, Some('a')));
    }

    /// Of the hits that may take a displaced crossing's place, one that crosses goes before a
    /// nearer touch, met in the same call or in a later or an earlier one; one off an edge does not.
    #[test]
    fn a_nearer_touch_hides_no_crossing() {
        let (off, touch, cross) = (hit(1.0, Cross), hit(2.0, Tangent), hit(3.0, Cross));
        for (edges, want) in [(vec![2.0, 3.0], 3.0), (vec![2.0], 2.0)] {
            let mut corner = Named {
                on_faces: vec![2.0, 3.0],
                on_edges: edges,
            };
            for calls in [
                vec![vec![off, touch, cross]],
                vec![vec![off], vec![touch, cross]],
                vec![vec![touch, cross], vec![off]],
            ] {
                assert_eq!(place(&calls, &mut corner).0, want, "{calls:?}");
            }
        }
    }

    /// The first crossing stands by the faces alone, as at any corner.
    #[test]
    fn the_first_crossing_needs_no_edge() {
        let mut corner = Named {
            on_faces: vec![1.0],
            on_edges: vec![],
        };
        let calls = [vec![hit(1.0, Cross), hit(2.0, Cross)]];
        assert_eq!(place(&calls, &mut corner), (1.0, Some('a')));
    }

    /// Every way to deal `hits` out to calls, in every order of the calls.
    fn dealt(hits: &[Crossing]) -> Vec<Vec<Vec<Crossing>>> {
        let Some((&last, before)) = hits.split_last() else {
            return vec![vec![]];
        };
        let mut all = Vec::new();
        for calls in dealt(before) {
            for k in 0..calls.len() {
                let mut with = calls.clone();
                with[k].push(last);
                all.push(with.clone());
                with[k].rotate_right(1);
                all.push(with);
            }
            for k in 0..=calls.len() {
                let mut with = calls.clone();
                with.insert(k, vec![last]);
                all.push(with);
            }
        }
        all
    }

    /// Four hits of every kind, dealt out to calls in every way and order. The first crossing the
    /// ordinary rules choose places the corner if it is on every face. If it is not, then however the
    /// others came: one that crosses on every face and edge does, if there is one; else such a touch;
    /// else it is itself what is left.
    #[test]
    fn a_displaced_crossing_s_place_does_not_hang_on_how_the_hits_came() {
        // how it meets, on every face, on every edge
        let kinds = [
            (Cross, false, false),
            (Cross, true, false),
            (Cross, true, true),
            (Tangent, false, false),
            (Tangent, true, true),
        ];
        let mut displaced = 0;
        for code in 0..5_usize.pow(4) {
            let kind = |x: f64| kinds[code / 5_usize.pow(x as u32 - 1) % 5];
            let xs = [1.0, 2.0, 3.0, 4.0];
            let having = |f: &dyn Fn((HitContact, bool, bool)) -> bool| -> Vec<f64> {
                xs.into_iter().filter(|&x| f(kind(x))).collect()
            };
            let mut corner = Named {
                on_faces: having(&|k| k.1),
                on_edges: having(&|k| k.2),
            };
            let crossings = having(&|k| k == (Cross, true, true));
            let touches = having(&|k| k == (Tangent, true, true));
            for calls in dealt(&xs.map(|x| hit(x, kind(x).0))) {
                let mut firsts = calls.iter().filter_map(|c| nearest(c));
                let Some(lead) = firsts.find(|h| h.2 == Cross) else {
                    continue;
                };
                let got = place(&calls, &mut corner).0;
                if corner.on_faces.contains(&lead.0) {
                    assert_eq!(got, lead.0, "{calls:?}");
                    continue;
                }
                displaced += 1;
                let want = match (crossings.as_slice(), touches.as_slice()) {
                    ([], []) => &[lead.0][..],
                    ([], touches) => touches,
                    (crossings, _) => crossings,
                };
                assert!(want.contains(&got), "{got} of {want:?}: {calls:?}");
            }
        }
        assert!(displaced > 10_000, "{displaced}");
    }

    /// A long list whose first crossing stands: its copy is paid for, ends with a short grant within
    /// a block of it, and with the stop.
    #[test]
    fn a_long_list_is_copied_within_the_grant() {
        let hits: Vec<Crossing> = (1..=10_000).map(|i| hit(f64::from(i), Cross)).collect();
        let mut budget = Budget::new(10_000);
        let all = copied(&hits, &mut budget, &Stop::new()).unwrap();
        assert_eq!((all.len(), budget.used()), (10_000, 10_000));
        let mut corner = Named {
            on_faces: vec![1.0],
            on_edges: vec![],
        };
        assert_eq!(place(&[all], &mut corner), (1.0, Some('a')));

        let mut budget = Budget::new(1_000);
        let short = copied(&hits, &mut budget, &Stop::new()).unwrap_err();
        assert!(short.spent(), "{short:?}");
        assert!(budget.used() <= 1_000 + BLOCK as u64);

        let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX));
        stop.set();
        let stopped = copied(&hits, &mut budget, &stop).unwrap_err();
        assert!(matches!(stopped, LocalError::Stopped), "{stopped:?}");
        assert_eq!(budget.used(), 0);
    }

    /// The straight net from (0, y, 0) to (1, y, 0).
    fn net(y: f64) -> Curve {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsCurve::new(knots, vec![[0.0, y, 0.0], [1.0, y, 0.0]], None).unwrap();
        Curve::Nurbs(Arc::new(n))
    }

    fn piece(y: f64) -> IntersectionCurve {
        let span = Extent1d::new(0.0, 1.0).unwrap();
        IntersectionCurve::new(net(y), span, Contact::Transversal)
    }

    fn near(
        edges: &[CornerEdge],
        sections: &BTreeMap<EdgeId, NewCurve>,
        p: Point3,
        budget: &mut Budget,
    ) -> Result<bool, LocalError> {
        let mut feet = Feet::default();
        on_edges((edges, sections), (p, TOL), &mut feet, budget, &Stop::new())
    }

    /// A place on a loose piece alone is on no edge; on any certified piece it is.
    #[test]
    fn a_loose_piece_is_no_evidence() {
        let e = EdgeId::from_raw(2);
        let loose = vec![(piece(2.0), Point3::new(0.0, 2.0, 0.0))];
        let kept = Kept::new(vec![piece(0.0), piece(1.0)], loose, false);
        let sections = BTreeMap::from([(e, NewCurve::Kept(kept))]);
        for (y, want) in [(0.0, true), (1.0, true), (2.0, false)] {
            let (at, mut budget) = (Point3::new(0.5, y, 0.0), Budget::new(u64::MAX));
            let got = near(&[CornerEdge::Section(e)], &sections, at, &mut budget);
            assert_eq!(got.unwrap(), want, "{y}");
        }
    }

    /// An unchanged edge's recorded accuracy counts on its run, and not a hair past its end.
    #[test]
    fn a_recorded_accuracy_ends_with_the_run() {
        let line = scx_curve::Line::through(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)).unwrap();
        let run = Extent1d::new(0.0, 1.0).unwrap();
        let edge = [CornerEdge::Curve(Curve::Line(line), Some((run, 1e-3)))];
        for (x, y, want) in [
            (0.5, 5e-4, true),
            (1.0, 5e-4, true),
            (1.0 + 1e-9, 5e-4, false),
            (-1e-9, 5e-4, false),
            (1.5, 5e-6, true),
            (0.5, 2e-3, false),
        ] {
            let (at, mut budget) = (Point3::new(x, y, 0.0), Budget::new(u64::MAX));
            let got = near(&edge, &BTreeMap::new(), at, &mut budget);
            assert_eq!(got.unwrap(), want, "{x} {y}");
        }
    }

    /// Every piece asked is paid for, met or missed, on a line that counts nothing itself and on a
    /// net whose foot was kept.
    #[test]
    fn a_kept_foot_is_paid_for() {
        let edges = [CornerEdge::Curve(net(0.0), None)];
        let (mut feet, mut budget) = (Feet::default(), Budget::new(u64::MAX));
        let at = (Point3::new(0.5, 1.0, 0.0), TOL);
        let none = BTreeMap::new();
        let mut ask = |budget: &mut Budget| {
            on_edges((&edges, &none), at, &mut feet, budget, &Stop::new()).unwrap()
        };
        assert!(!ask(&mut budget));
        let first = budget.used();
        assert!(!ask(&mut budget));
        assert_eq!(budget.used(), first + 1);
    }

    /// A fan of 1,000 planes through one line, the last of them off it: each is paid for, a short
    /// grant ends the walk, and a stop set on the way ends it at the next face.
    #[test]
    fn a_large_fan_with_a_late_miss_is_paid_for_and_stopped() {
        const N: u32 = 1000;
        let fan: Vec<Surface> = (0..N)
            .map(|i| {
                let turn = core::f64::consts::PI * f64::from(i) / f64::from(N);
                let (sin, cos) = (scx_num::fmath::sin(turn), scx_num::fmath::cos(turn));
                let off = if i + 1 == N { 1.0 } else { 0.0 };
                let n = Vec3::new(cos, sin, 0.0);
                Surface::Plane(Plane::new(
                    Frame::new(Point3::ORIGIN + n * off, n, Vec3::Z).unwrap(),
                ))
            })
            .collect();
        let at = Point3::new(0.0, 0.0, 3.0);
        let faces = || fan.iter().map(|s| Ok((s, TOL)));

        let mut budget = Budget::new(u64::MAX);
        assert!(!on_faces(faces(), at, &mut budget, &Stop::new()).unwrap());
        assert!(budget.used() >= u64::from(N));

        let mut budget = Budget::new(u64::from(N) / 2);
        let short = on_faces(faces(), at, &mut budget, &Stop::new()).unwrap_err();
        assert!(short.spent(), "{short:?}");

        let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX));
        let mut asked = 0;
        let set = faces().inspect(|_| {
            asked += 1;
            if asked == 300 {
                stop.set();
            }
        });
        let stopped = on_faces(set, at, &mut budget, &stop).unwrap_err();
        assert!(matches!(stopped, LocalError::Stopped), "{stopped:?}");
        assert_eq!(asked, 300);
    }
}
