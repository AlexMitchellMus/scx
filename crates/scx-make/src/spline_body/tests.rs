// Written for solidcorex. Apache-2.0.
//! Where the linings of cavities go, on solids laid out from points: what the search costs, when
//! it stops, and what it refuses. Their volumes and regions are in `tests/sew.rs`.
#![allow(
    clippy::cast_precision_loss,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
use scx_curve::Line;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_surface::Plane;

use super::*;

const CUBE: [&[usize]; 6] = [
    &[0, 2, 3, 1],
    &[4, 5, 7, 6],
    &[0, 1, 5, 4],
    &[2, 6, 7, 3],
    &[0, 4, 6, 2],
    &[1, 3, 7, 5],
];

/// Solids and linings, each of flat faces on its own points.
struct Flats(SplineBody);

impl Flats {
    fn new() -> Self {
        Self(SplineBody {
            points: Vec::new(),
            edges: Vec::new(),
            collapsed: Vec::new(),
            faces: Vec::new(),
            kind: BodyKind::Solid,
        })
    }

    fn points(&mut self, at: &[[f64; 3]]) -> Vec<usize> {
        let first = self.0.points.len();
        let points = at.iter().map(|p| Point3::new(p[0], p[1], p[2]));
        self.0.points.extend(points);
        (first..self.0.points.len()).collect()
    }

    /// A closed piece on the points `at`, each face of `faces` counter-clockwise seen from
    /// outside the piece: a solid, or the lining of a cavity of that shape.
    fn piece(&mut self, at: &[usize], faces: &[&[usize]], front: Sense) {
        let first = self.0.edges.len();
        for f in faces {
            let ring: Vec<usize> = f.iter().map(|&k| at[k]).collect();
            let uses = (0..ring.len()).map(|k| {
                let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
                let found = self.0.edges[first..]
                    .iter()
                    .position(|e| e.ends == [a, b] || e.ends == [b, a]);
                let e = first
                    + found.unwrap_or_else(|| {
                        let (p, q) = (self.0.points[a], self.0.points[b]);
                        self.0.edges.push(SplineEdge {
                            curve: Curve::Line(Line::new(p, q - p).unwrap()),
                            interval: Extent1d::new(0.0, 1.0).unwrap(),
                            ends: [a, b],
                            accuracy: None,
                        });
                        self.0.edges.len() - 1 - first
                    });
                let forward = self.0.edges[e].ends == [a, b];
                (
                    e,
                    if forward {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                )
            });
            let ring_uses = uses.collect();
            let [p, q, r] = [ring[0], ring[1], ring[2]].map(|v| self.0.points[v]);
            let normal = (q - p).cross(r - q);
            self.0.faces.push(SplineFace {
                surface: Surface::Plane(Plane::new(Frame::new(p, normal, q - p).unwrap())),
                front,
                loops: vec![ring_uses],
                pcurves: Vec::new(),
            });
        }
    }

    fn cube(&mut self, lo: [f64; 3], side: f64, front: Sense) {
        let at: Vec<[f64; 3]> = (0..8)
            .map(|i| [0, 1, 2].map(|k| lo[k] + if (i >> k) & 1 == 1 { side } else { 0.0 }))
            .collect();
        let at = self.points(&at);
        self.piece(&at, &CUBE, front);
    }

    fn solid(&mut self, lo: f64, side: f64) {
        self.cube([lo; 3], side, Sense::Forward);
    }

    fn cavity(&mut self, lo: f64, side: f64) {
        self.cube([lo; 3], side, Sense::Reversed);
    }
}

/// A box with one cavity, and `more` boxes beside it.
fn beside(more: usize) -> SplineBody {
    let mut b = Flats::new();
    b.solid(0.0, 10.0);
    b.cavity(4.0, 1.0);
    for k in 1..=more {
        b.solid(20.0 * k as f64, 10.0);
    }
    b.0
}

/// The result of placing `body`'s cavities on `budget`, laid out before under none, with `stop`.
fn nest(body: &SplineBody, budget: &mut Budget, stop: &Stop) -> Result<Draft, MakeError> {
    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let clear = Stop::new();
    let (mut draft, laid) = {
        let cx = Cx::new(&doc, &settings, &mut scratch, &clear, &NoTrace);
        lay_out(body, &mut Budget::unlimited(), &cx).unwrap()
    };
    let cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    nest_cavities(&mut draft, body, &laid, budget, &cx).map(|()| draft)
}

/// One unit for each piece, face, edge and point, for every solid's copy.
fn copies(body: &SplineBody, solids: usize) -> u64 {
    let pieces = body.faces.len() / 6;
    (solids * (pieces + body.faces.len() + body.edges.len() + body.points.len())) as u64
}

fn cause(e: MakeError) -> CavityCause {
    match e {
        MakeError::SplineBody(SplineBodyFault::Cavity { cause, .. }) => cause,
        other => panic!("{other:?}"),
    }
}

/// Every solid is copied whole, so twice the solids is about four times the work, and all of it
/// is on the budget.
#[test]
fn each_copy_is_paid_for_as_the_solids_grow_in_number() {
    let mut last = 0;
    for more in [1, 2, 4, 8, 16] {
        let body = beside(more);
        let mut budget = Budget::unlimited();
        nest(&body, &mut budget, &Stop::new()).unwrap();
        let least = copies(&body, more + 1);
        assert!(budget.used() > least, "{more}: {} units", budget.used());
        assert!(budget.used() > last, "{more}");
        last = budget.used();
        // One unit short of it is not enough, and is told as work that ran out.
        let mut short = Budget::new(last - 1);
        let e = nest(&body, &mut short, &Stop::new()).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{more}");
        nest(&body, &mut Budget::new(last), &Stop::new()).unwrap();
    }
}

/// A budget that ends before the first copy: nothing but that copy is asked for, and the refusal
/// is an exhausted budget, through [`spline_body`] too.
#[test]
fn a_budget_that_ends_before_the_first_copy_is_an_exhausted_one() {
    let body = beside(3);
    let first = copies(&body, 1);
    let mut budget = Budget::new(first - 1);
    let e = nest(&body, &mut budget, &Stop::new()).unwrap_err();
    assert_eq!(budget.used(), first);
    assert_eq!(e.kind(), ErrorKind::Exhausted);
    assert!(matches!(
        cause(e),
        CavityCause::Query(scx_bodyq::BodyqError::Exhausted { limit }) if limit == first - 1
    ));
    let mut cx = PlainCx::with_budget(first - 1);
    let e = spline_body(&body, &cx.cx(&Document::default())).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
}

/// A stop set once the faces are laid out ends the search before a copy is made or paid for, and
/// one set later ends the next copy the same way.
#[test]
fn a_stop_set_late_ends_the_search() {
    let body = beside(3);
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let e = nest(&body, &mut budget, &stop).unwrap_err();
    assert!(matches!(e, MakeError::Stopped(_)), "{e:?}");
    assert_eq!((e.kind(), budget.used()), (ErrorKind::Cancelled, 0));

    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let late = Stop::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, &late, &NoTrace);
    let (draft, laid) = lay_out(&body, &mut budget, &cx).unwrap();
    let runs = vec![Runs::default(); laid.sides.len()];
    late.set();
    let before = budget.used();
    let e = piece_alone(&draft, &laid, &runs, 0, 0, &mut budget, &cx).unwrap_err();
    assert!(matches!(e, MakeError::Stopped(_)), "{e:?}");
    assert_eq!(budget.used(), before);
}

/// Three solids, each in a cavity of the one before: a cavity goes in the solid next to it. Two
/// solids that overlap round one cavity have no inner one.
#[test]
fn the_innermost_solid_is_told_by_the_solids_corners() {
    let doc = Document::default();
    let sizes = [40.0, 36.0, 30.0, 24.0, 16.0, 8.0];
    let mut chain = Flats::new();
    for (k, side) in sizes.into_iter().enumerate().rev() {
        // All about the middle (20, 20, 20); every second one is a lining.
        let front = if k % 2 == 0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        chain.cube([20.0 - side / 2.0; 3], side, front);
    }
    let body = spline_body(&chain.0, &PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let solids: Vec<usize> = body
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .collect();
    assert_eq!(solids, [2, 2, 2], "each solid with one cavity");
    assert_eq!(body.regions().len(), 7);

    for turned in [false, true] {
        let mut two = Flats::new();
        let (a, b) = if turned { (3.0, 0.0) } else { (0.0, 3.0) };
        two.solid(a, 10.0);
        two.solid(b, 10.0);
        two.cavity(6.0, 1.0);
        let e = spline_body(&two.0, &PlainCx::new().cx(&doc)).unwrap_err();
        assert_eq!(cause(e), CavityCause::Undecided);
    }
}
