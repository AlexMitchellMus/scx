// Written for solidcorex. Apache-2.0.
//! Crossings of two edges that can only be a corner both operands have (PF7886; the pin's
//! #36782, `ProtoTopologyManager::crossing_at_shared_corner`).
//!
//! **The case.** A vertex `v` of one operand is within coincidence of a vertex `w` of the
//! other. Straight edges `e` from `v` and `g` from `w` leave it at a shallow angle `θ`, and `w`
//! stands a gap off `e`: the two cross at that gap over `sin θ` from the corner, past the
//! coincidence for a small `θ` (2.2e-5 for a gap of 3.5e-6 at 9 degrees).
//!
//! **The proof.** Another edge `h` leaves `w`, and it and `e` run along each other: straight,
//! together at the corner, and the far end of the shorter one on the other, so within
//! coincidence all the way. They are one edge of the result. `g` and `h` are two lines through
//! `w`, which meet once, so `g` meets that one edge at the corner and nowhere else. A second
//! place would split `e` and `g` beside the corner and not `h`. The piece of `g` up to the
//! crossing runs from within coincidence of `e` onto it, so all of it lies on that edge: with the
//! crossing left out nothing is cut and nothing is gone.
//!
//! Without such an `h` the crossing stays: two edges that leave a corner at a shallow angle and
//! cross beyond it are one up to the crossing and two past it.
//!
//! # A curve that hasn't left the edge yet (issue 1088)
//!
//! **The case.** The corner `w` stands anywhere on `e`, and `g` is a curve that leaves it nearly along
//! `e`: the line of a round on a box's top, which touches the box's edge at its two ends and goes
//! 1.2e-5 away from it between them. Fitted, it starts 2e-7 on the wrong side and crosses `e` 0.02 from
//! `w`. Another edge `h` of the same body runs along `e` from `w`, past that place. The crossing cut `e`
//! and `g` and not `h`, so the piece of `e` that `h` lies on was missing. An arc against a line states
//! the same place as one touch.
//!
//! **The proof.** `g` is proved to run along `e` from `w` to that place, within the coincidence of the
//! two edges ([`runs_along`]). `h` is proved to run along `e` from `w` to its other end, or as far as `e`
//! goes, and on that very stretch it comes to the place, the way `g` does: so the whole piece of `e`
//! from `w` to the place has both beside it. What is left out is the contact of `e` and `g` there, a cut
//! of `e` that `h` doesn't have. `g` is not proved to run along `e` to its end: if it does after all, both
//! lie on `e` and the cut parts nothing either. The two bounds are each to `e`; nothing is said of how
//! far `g` and `h` are from each other.
//!
//! **A seam of `e` before the place** is a vertex that both `g` and `h` pass within coincidence. Read on
//! both, it made one edge of the two up to there, with four faces. By the same proof it is on `h` alone.
//!
//! Where `h` runs the other way, comes back to the place later, or ends before it, the crossing cuts no
//! piece that `h` lies on: it stays. So it does wherever `g` is farther from `e` than the coincidence
//! somewhere before it.
//!
//! Where `e` ends at the place, or before it and another edge of its body goes on, the place stays: a
//! corner of that body is a place of its own.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Edge, EdgeId, EdgeShape, Vertex, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::Point3;

use crate::contact::{Contact, Member, On};
use crate::error::BooleanError;
use crate::faceface::{EdgeArcs, RunProof, curve_failed, foot_within, runs_along};
use crate::geom::{Operands, Side, recorded};
use crate::points::as_vertex;

/// The member of `side`.
const fn of(c: &Contact, side: Side) -> Member {
    let [a, b] = c.members;
    match side {
        Side::A => a,
        Side::B => b,
    }
}

/// `contacts` without the crossings that are a corner both operands have (see the module).
pub(crate) fn without_corner_crossings(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
) -> Vec<Contact> {
    // perf: a vertex pair is looked for only where two edges cross.
    let gone: Vec<bool> = contacts
        .iter()
        .map(|c| {
            Side::BOTH
                .into_iter()
                .any(|s| is_corner(ops, &contacts, c, s))
        })
        .collect();
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    contacts
}

/// Whether the crossing `c` of `side`'s edge `e` and the other side's `g` is a corner of both,
/// by an edge `h` of the other side that runs along `e` from it.
fn is_corner(ops: Operands<'_>, contacts: &[Contact], c: &Contact, side: Side) -> bool {
    let other = side.other();
    let (On::Edge { edge: e, .. }, On::Edge { edge: g, .. }) = (of(c, side).on, of(c, other).on)
    else {
        return false;
    };
    let (mine, theirs) = (ops.of(side), ops.of(other));
    let (Some(ee), Some(ge)) = (mine.edge(e), theirs.edge(g)) else {
        return false;
    };
    let tol = rounding_of_copies(ops.size()).mm();
    if c.tangent || !straight(ee, tol) || !straight(ge, tol) {
        return false;
    }
    let vertices = |k: &Contact| match (of(k, side).on, of(k, other).on) {
        (On::Vertex(v), On::Vertex(w)) => Some((v, w)),
        _ => None,
    };
    contacts.iter().filter_map(vertices).any(|(v, w)| {
        let Some(far_e) = far_end(ee, v).filter(|_| far_end(ge, w).is_some()) else {
            return false;
        };
        let Some(corner) = theirs.vertex(w) else {
            return false;
        };
        corner
            .edges()
            .filter(|h| h.id() != g && straight(*h, tol))
            .any(|h| {
                let Some(far_h) = far_end(h, w) else {
                    return false;
                };
                // how far along the two run together: to the end of one, on the other
                let together = contacts.iter().find_map(|k| {
                    let ends_on = match (of(k, side).on, of(k, other).on) {
                        (On::Vertex(p), On::Vertex(q)) => p == far_e && q == far_h,
                        (On::Edge { edge, .. }, On::Vertex(q)) => edge == e && q == far_h,
                        (On::Vertex(p), On::Edge { edge, .. }) => p == far_e && edge == h.id(),
                        _ => false,
                    };
                    ends_on.then(|| of(k, other).point.distance(corner.point()))
                });
                together.is_some_and(|l| of(c, other).point.distance(corner.point()) <= l)
            })
    })
}

/// The entries of short walks, counted on across them: each 64 past the first 64 are a unit of the
/// budget and a look at the stop, before they are read, as for a curve read segment by segment. A foot
/// on a line or an arc is an entry; one on a spline is charged by its search.
#[derive(Default)]
struct Walk(u32);

impl Walk {
    fn step(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
        if self.0 == 64 {
            stop.check()?;
            budget.charge(1)?;
            self.0 = 0;
        }
        self.0 += 1;
        Ok(())
    }
}

/// The edges at a vertex, and those of them that are closed and have their seam there.
#[derive(Clone)]
struct Star {
    edges: Arc<[EdgeId]>,
    closed: Arc<[EdgeId]>,
}

/// What a corner stands on: an edge of the other side, or one of its vertices.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Under {
    Edge(EdgeId),
    Vertex(VertexId),
}

/// The question of [`without_meetings_before_leaving`], with what its places share: each star, the
/// corners' list and each rim's circle are read once, and paid.
struct Meetings<'a> {
    ops: Operands<'a>,
    contacts: &'a [Contact],
    walk: Walk,
    stars: BTreeMap<(Side, VertexId), Star>,
    // perf: listed at the first question, which few Booleans ask.
    corners: Option<BTreeSet<(Side, VertexId, Under)>>,
    arcs: EdgeArcs,
}

/// `contacts` without the places where an edge meets one it hasn't left yet since a corner on it
/// (issue 1088, see the module).
///
/// # Errors
///
/// The budget's, the stop's, and those of a foot on an edge that is not found.
pub(crate) fn without_meetings_before_leaving(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    let mut gone = Vec::with_capacity(contacts.len());
    let mut meetings = Meetings {
        ops,
        contacts: &contacts,
        walk: Walk::default(),
        stars: BTreeMap::new(),
        corners: None,
        arcs: EdgeArcs::default(),
    };
    for c in &contacts {
        gone.push(
            meetings.before_leaving(c, Side::A, budget, stop)?
                || meetings.before_leaving(c, Side::B, budget, stop)?,
        );
    }
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    Ok(contacts)
}

impl Meetings<'_> {
    /// Whether `c` is where an edge `g` of the other side meets `side`'s edge `e` before it leaves it:
    /// `g` has run along `e` since its end on `e` and goes away from it later, and another edge of the
    /// other side runs from that end along `e`, past this place, as long as there is an edge to run
    /// along.
    fn before_leaving(
        &mut self,
        c: &Contact,
        side: Side,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let (ops, other) = (self.ops, side.other());
        let On::Edge { edge: g, t: at_g } = of(c, other).on else {
            return Ok(false);
        };
        let Some(g) = ops.of(other).edge(g) else {
            return Ok(false);
        };
        // Beside an end of `g` the place is that end.
        if as_vertex(ops, other, c).is_some() {
            return Ok(false);
        }
        let met = self.through(side, c, budget, stop)?;
        if met.is_empty() {
            return Ok(false);
        }
        for (w, from) in ends(g) {
            let star = self.star((other, w), budget, stop)?;
            for &h in star.edges.iter().filter(|h| **h != g.id()) {
                let Some(h) = ops.of(other).edge(h) else {
                    continue;
                };
                for &e in met.iter() {
                    // perf: asked first, since of two edges that leave a corner hardly ever both
                    // pass one place: a foot for each edge at the corner, and no run is proved for
                    // any other.
                    self.walk.step(budget, stop)?;
                    if self.passes((side, e), c, h, budget, stop)?
                        && self.on_edge((other, w), (side, e), budget, stop)?
                        && self.leaves_beside(
                            (side, e),
                            c,
                            (g, [from, at_g]),
                            (h, w),
                            budget,
                            stop,
                        )?
                    {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    /// The edges at the vertex `v` of `side`, read on the first ask.
    fn star(
        &mut self,
        (side, v): (Side, VertexId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Star, BooleanError> {
        if let Some(known) = self.stars.get(&(side, v)) {
            return Ok(known.clone());
        }
        let (mut edges, mut closed) = (Vec::new(), Vec::new());
        for e in self
            .ops
            .of(side)
            .vertex(v)
            .into_iter()
            .flat_map(Vertex::edges)
        {
            self.walk.step(budget, stop)?;
            edges.push(e.id());
            let [a, b] = e.ends();
            if a == b {
                closed.push(e.id());
            }
        }
        let star = Star {
            edges: edges.into(),
            closed: closed.into(),
        };
        self.stars.insert((side, v), star.clone());
        Ok(star)
    }

    /// The edges of `side` that go on through `c`: the member's own, or at a vertex the closed ones,
    /// which have their seam there.
    fn through(
        &mut self,
        side: Side,
        c: &Contact,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Arc<[EdgeId]>, BooleanError> {
        if let Some(v) = as_vertex(self.ops, side, c) {
            return Ok(self.star((side, v), budget, stop)?.closed);
        }
        Ok(match of(c, side).on {
            On::Edge { edge, .. } => Arc::from([edge]),
            On::Vertex(_) | On::Face { .. } => Arc::from([]),
        })
    }

    /// Whether `h`, an edge of the other side, comes to the place `c` on `side`'s edge `e` anywhere,
    /// within the coincidence of the two edges or the contact's own.
    fn passes(
        &self,
        (side, e): (Side, EdgeId),
        c: &Contact,
        h: Edge<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let EdgeShape::Curve { interval, .. } = h.shape() else {
            return Ok(false);
        };
        let (at, reach) = (of(c, side).point, self.reach((side, e), h).max(c.reach));
        Ok(beside(side.other(), h, interval, at, reach, budget, stop)?.is_some())
    }

    /// The coincidence of `side`'s edge `e` and the other side's `x`.
    fn reach(&self, (side, e): (Side, EdgeId), x: Edge<'_>) -> f64 {
        let e = self.ops.of(side).edge(e);
        self.ops.coincidence(
            e.and_then(|e| recorded(e.accuracy())),
            recorded(x.accuracy()),
        )
    }

    /// Whether a contact has the corner `w` of one side on the other side's edge `e`, or at its end.
    fn on_edge(
        &mut self,
        (at, w): (Side, VertexId),
        (side, e): (Side, EdgeId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        if self.corners.is_none() {
            let mut corners = BTreeSet::new();
            for c in self.contacts {
                self.walk.step(budget, stop)?;
                for at in Side::BOTH {
                    let On::Vertex(w) = of(c, at).on else {
                        continue;
                    };
                    let under = match (as_vertex(self.ops, at.other(), c), of(c, at.other()).on) {
                        (Some(v), _) => Under::Vertex(v),
                        (None, On::Edge { edge, .. }) => Under::Edge(edge),
                        (None, On::Vertex(_) | On::Face { .. }) => continue,
                    };
                    corners.insert((at, w, under));
                }
            }
            self.corners = Some(corners);
        }
        let ends = self
            .ops
            .of(side)
            .edge(e)
            .map(|e| e.ends().map(Under::Vertex));
        Ok(self.corners.as_ref().is_some_and(|corners| {
            ends.into_iter()
                .flatten()
                .chain([Under::Edge(e)])
                .any(|under| corners.contains(&(at, w, under)))
        }))
    }

    /// Whether the other side's `g` is proved to run along `side`'s edge `e` over the two parameters
    /// and not to stay on it, and `h`, from the same corner `w`, is proved to stay and to come to the
    /// place `c` on that stretch, the way `g` does.
    fn leaves_beside(
        &self,
        (side, e): (Side, EdgeId),
        c: &Contact,
        (g, [from, to]): (Edge<'_>, [f64; 2]),
        (h, w): (Edge<'_>, VertexId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        if !self.runs((side, e), g, [from, to], budget, stop)? {
            return Ok(false);
        }
        // Between the corner and the place, on `e`: round a closed edge there are two ways.
        let (Some(rim), EdgeShape::Curve { curve, .. }) = (self.ops.of(side).edge(e), g.shape())
        else {
            return Ok(false);
        };
        let EdgeShape::Curve {
            curve: along,
            interval,
        } = rim.shape()
        else {
            return Ok(false);
        };
        let middle = foot_within(
            along,
            interval,
            curve.point(0.5 * (from + to)),
            budget,
            stop,
        )
        .map_err(|err| curve_failed(err, e, side))?;
        let between = along.point(middle);
        let reach = self.reach((side, e), h);
        let mut on = false;
        for (_, start) in ends(h).filter(|(v, _)| *v == w) {
            let Some(end) = self.stays((side, e), h, start, budget, stop)? else {
                continue;
            };
            let at = (of(c, side).point, reach.max(c.reach));
            on = on
                || comes_to(
                    side.other(),
                    h,
                    [start, end],
                    at,
                    (between, reach),
                    budget,
                    stop,
                )?;
        }
        Ok(on && self.stays((side, e), g, from, budget, stop)?.is_none())
    }

    /// Where `x`, an edge of the other side, is proved to run along `side`'s edge `e` to from its end at
    /// `from`: its own other end, or where it is beside an end of `e` before that.
    fn stays(
        &self,
        (side, e): (Side, EdgeId),
        x: Edge<'_>,
        from: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BooleanError> {
        let (Some(along), EdgeShape::Curve { curve, interval }) =
            (self.ops.of(side).edge(e), x.shape())
        else {
            return Ok(None);
        };
        let reach = self.reach((side, e), x);
        let mut to = if from == interval.min() {
            interval.max()
        } else {
            interval.min()
        };
        let [a, b] = along.ends();
        // A closed edge has no end, only a seam to run through.
        for v in [a, b].into_iter().filter(|_| a != b) {
            let Some(end) = self.ops.of(side).vertex(v) else {
                continue;
            };
            let Some(at) = beside(side.other(), x, interval, end.point(), reach, budget, stop)?
            else {
                continue;
            };
            if curve.point(at).distance(curve.point(from)) > reach
                && (at - from).abs() < (to - from).abs()
            {
                to = at;
            }
        }
        Ok(self
            .runs((side, e), x, [from, to], budget, stop)?
            .then_some(to))
    }

    /// Whether `x`, an edge of the other side, is proved to run along `side`'s edge `e` between two of
    /// its parameters, within the coincidence of the two edges ([`runs_along`]; through a seam of `e`
    /// too).
    fn runs(
        &self,
        (side, e): (Side, EdgeId),
        x: Edge<'_>,
        [from, to]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let (EdgeShape::Curve { curve, .. }, Some(t)) =
            (x.shape(), Extent1d::new(from.min(to), from.max(to)))
        else {
            return Ok(false);
        };
        // An arc along a spline asks for the circle the spline is: proved once, and paid here.
        if let (Curve::Circle(_), Some(EdgeShape::Curve { curve, interval })) =
            (curve, self.ops.of(side).edge(e).map(Edge::shape))
        {
            let reach = self.reach((side, e), x);
            self.arcs
                .prove((side, e), curve, *interval, reach, budget, stop)?;
        }
        // Proved under `Proofs::Sample` too: a place is left out for good, and owes nothing.
        let proof = runs_along(
            self.ops,
            &self.arcs,
            side,
            e,
            curve,
            t,
            [None, None],
            None,
            recorded(x.accuracy()),
            Proofs::Prove,
            budget,
            stop,
        )?;
        Ok(proof == RunProof::Proved)
    }
}

/// The two ends of `x`, each with its parameter: none for an edge that is a point.
fn ends(x: Edge<'_>) -> impl Iterator<Item = (VertexId, f64)> {
    let at = match x.shape() {
        EdgeShape::Curve { interval, .. } => Some([interval.min(), interval.max()]),
        EdgeShape::Collapsed => None,
    };
    at.into_iter()
        .flat_map(move |at| x.ends().into_iter().zip(at))
}

/// Whether `h` over the stretch proved comes within its distance of `place`, and before that of
/// `between`.
fn comes_to(
    of: Side,
    h: Edge<'_>,
    [start, end]: [f64; 2],
    (place, near): (Point3, f64),
    (between, reach): (Point3, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let over = |s: f64| Extent1d::new(start.min(s), start.max(s));
    let Some(proved) = over(end) else {
        return Ok(false);
    };
    let Some(there) = beside(of, h, &proved, place, near, budget, stop)? else {
        return Ok(false);
    };
    let Some(before) = over(there) else {
        return Ok(false);
    };
    Ok(beside(of, h, &before, between, reach, budget, stop)?.is_some())
}

/// The parameter in `over` at which `x`, an edge of `side`, is nearest to `at`, where it is within
/// `reach` of it there.
fn beside(
    side: Side,
    x: Edge<'_>,
    over: &Extent1d,
    at: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let EdgeShape::Curve { curve, .. } = x.shape() else {
        return Ok(None);
    };
    let foot = foot_within(curve, over, at, budget, stop)
        .map_err(|err| curve_failed(err, x.id(), side))?;
    Ok((curve.point(foot).distance(at) <= reach).then_some(foot))
}

/// Whether `e` is straight to `tol` over its whole length.
fn straight(e: Edge<'_>, tol: f64) -> bool {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.line_within(*interval, tol).is_some(),
        EdgeShape::Collapsed => false,
    }
}

/// The end of `e` that is not `v`, where the other one is.
fn far_end(e: Edge<'_>, v: VertexId) -> Option<VertexId> {
    let [a, b] = e.ends();
    match (a == v, b == v) {
        (true, false) => Some(b),
        (false, true) => Some(a),
        _ => None,
    }
}
