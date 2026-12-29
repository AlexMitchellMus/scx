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

/// Solids beside the one with the cavity are not copied each: one copy of them all has their
/// boxes, and one more is of the solid that a corner lies in. All of it is on the budget.
#[test]
fn only_a_solid_whose_box_holds_a_corner_is_copied() {
    let mut last = 0;
    for more in [1, 2, 4, 8, 16] {
        let body = beside(more);
        let mut budget = Budget::unlimited();
        nest(&body, &mut budget, &Stop::new()).unwrap();
        let used = budget.used();
        assert!(
            copies(&body, 2) < used && used < copies(&body, 2) + 1000,
            "{more}: {used} units"
        );
        assert!(budget.used() > last, "{more}");
        last = budget.used();
        // One unit short of it is not enough, and is told as work that ran out.
        let mut short = Budget::new(last - 1);
        let e = nest(&body, &mut short, &Stop::new()).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{more}");
        nest(&body, &mut Budget::new(last), &Stop::new()).unwrap();
    }
}

/// The threads that read a face's box, once for each.
static BOXES: std::sync::Mutex<Vec<std::thread::ThreadId>> = std::sync::Mutex::new(vec![]);

/// Notes one face whose box is read.
pub(super) fn box_read() {
    BOXES.lock().unwrap().push(std::thread::current().id());
}

/// How many boxes of faces `nest` reads on `budget`, and how it ends.
fn boxes_read(body: &SplineBody, budget: &mut Budget) -> (usize, Result<(), MakeError>) {
    let me = std::thread::current().id();
    let read = || BOXES.lock().unwrap().iter().filter(|t| **t == me).count();
    let before = read();
    let end = nest(body, budget, &Stop::new()).map(|_| ());
    (read() - before, end)
}

/// [`beside`] one box, with an edge of that box in `spans` equal pieces of its line.
fn dense(spans: usize) -> SplineBody {
    let mut body = beside(1);
    let e = &mut body.edges[24];
    let [p, q] = e.ends.map(|k| body.points[k]);
    let at = |i: usize| i as f64 / spans as f64;
    let mut knots = vec![0.0];
    knots.extend((0..=spans).map(at));
    knots.push(1.0);
    let points = (0..=spans)
        .map(|i| p + (q - p) * at(i))
        .map(|x| [x.x, x.y, x.z]);
    let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
    let line = scx_nurbs::NurbsCurve::new(knots, points.collect(), None).unwrap();
    e.curve = Curve::Nurbs(Arc::new(line));
    body
}

/// The box of a face is paid for by the numbers it reads, before it is read: a budget that ends
/// there reads none past its end. A face of more than [`READ_AT_MOST`] is not read, and its solid is
/// asked by itself.
#[test]
fn a_dense_box_is_paid_for_before_it_is_read() {
    // the lining's corners and the copy of both solids: nothing is left for a box
    let copy = |body: &SplineBody| 8 + copies(body, 1);
    for spans in [8, 128, 4096] {
        let body = dense(spans);
        let mut budget = Budget::new(copy(&body));
        let (read, end) = boxes_read(&body, &mut budget);
        assert_eq!(end.unwrap_err().kind(), ErrorKind::Exhausted, "{spans}");
        assert_eq!(read, 0, "{spans}");
    }
    // the dense edge is on two of the second solid's faces
    let plain = beside(1);
    let mut all = Budget::unlimited();
    let (read, end) = boxes_read(&plain, &mut all);
    end.unwrap();
    assert_eq!(read, 12);
    let few = dense(128);
    let mut budget = Budget::unlimited();
    let (read, end) = boxes_read(&few, &mut budget);
    end.unwrap();
    assert_eq!(read, 12);
    // twice the knots and points of the edge at the least
    assert!(
        budget.used() >= all.used() + 2 * (131 + 129),
        "{}",
        budget.used()
    );
    // enough for the first solid's six faces of four plain edges, and 200 more: the edge has 260
    let mut short = Budget::new(copy(&few) + 6 * 4 + 200);
    let (read, end) = boxes_read(&few, &mut short);
    assert_eq!(end.unwrap_err().kind(), ErrorKind::Exhausted);
    assert!((1..=6).contains(&read), "{read}");

    let many = dense(4096);
    let mut budget = Budget::unlimited();
    let (read, end) = boxes_read(&many, &mut budget);
    end.unwrap();
    assert!((6..12).contains(&read), "{read}");
    // the solid without a box is copied, and the cavity still goes in the other
    assert!(budget.used() > copies(&many, 3));
}

/// Two solids that cross round one cavity leave it undecided; a second cavity in no solid is named
/// before it, though it is listed after it.
#[test]
fn an_earlier_stage_names_its_cavity_first() {
    for turned in [false, true] {
        let mut b = Flats::new();
        let (p, q) = if turned { (3.0, 0.0) } else { (0.0, 3.0) };
        b.solid(p, 10.0);
        b.solid(q, 10.0);
        b.cavity(6.0, 1.0);
        let fault =
            |b: &Flats| match nest(&b.0, &mut Budget::unlimited(), &Stop::new()).unwrap_err() {
                MakeError::SplineBody(SplineBodyFault::Cavity { face, cause }) => (face, cause),
                other => panic!("{other:?}"),
            };
        assert_eq!(fault(&b), (12, CavityCause::Undecided));
        b.cavity(20.0, 1.0);
        assert_eq!(fault(&b), (18, CavityCause::Outside));
    }
}

/// A budget that ends before the first copy: nothing but that copy is asked for, and the refusal
/// is an exhausted budget, through [`spline_body`] too.
#[test]
fn a_budget_that_ends_before_the_first_copy_is_an_exhausted_one() {
    let body = beside(3);
    // the lining's eight corners are read before it
    let first = 8 + copies(&body, 1);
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
    let e = piece_alone(&draft, &laid, &runs, |p| p == 0, 0, &mut budget, &cx).unwrap_err();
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

/// `n` solids, each in the cavity of the one before, and a cavity in the last: outermost first or
/// last.
fn chain(n: usize, outside_first: bool) -> SplineBody {
    let mut b = Flats::new();
    for k in 0..2 * n {
        let k = if outside_first { k } else { 2 * n - 1 - k };
        let lo = k as f64;
        let side = (4 * n - 2 * k) as f64;
        if k % 2 == 0 {
            b.solid(lo, side);
        } else {
            b.cavity(lo, side);
        }
    }
    b.0
}

/// Nested solids each get their own cavity in either order, and the last unit of the work is
/// needed: one less is an exhausted budget.
#[test]
fn nested_solids_are_paid_for_in_either_order() {
    for outside_first in [true, false] {
        let mut last = 0;
        for n in [1, 2, 4, 8] {
            let input = chain(n, outside_first);
            let mut budget = Budget::unlimited();
            nest(&input, &mut budget, &Stop::new()).unwrap();
            assert!(budget.used() > last, "{n}");
            last = budget.used();
            let e = nest(&input, &mut Budget::new(last - 1), &Stop::new()).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{n}");
            nest(&input, &mut Budget::new(last), &Stop::new()).unwrap();

            let made = spline_body(&input, &PlainCx::new().cx(&Document::default())).unwrap();
            let solids = made.body.regions().filter(|r| r.is_solid());
            let shells: Vec<usize> = solids.map(|r| r.shells().count()).collect();
            assert_eq!(shells, vec![2; n], "{outside_first}");
        }
    }
}

/// The linings of `n` nested solids, the `k`th in the first `k + 1` of them, as the search finds
/// them, and which solid is in which.
fn found(n: usize, outside_first: bool) -> (Vec<Lining>, BTreeSet<(usize, usize)>) {
    let id = |k: usize| if outside_first { k } else { n - 1 - k };
    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let clear = Stop::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, &clear, &NoTrace);
    let (_, laid) = lay_out(&beside(0), &mut Budget::unlimited(), &cx).unwrap();
    let linings = (0..n).map(|k| {
        let mut around: Vec<usize> = (0..=k).map(id).collect();
        around.sort_unstable();
        Lining {
            face: k,
            side: laid.sides[1],
            corners: Vec::new(),
            around,
            near: Vec::new(),
            fault: None,
        }
    });
    let within = (0..n).flat_map(|o| (0..o).map(move |a| (id(o), id(a))));
    (linings.collect(), within.collect())
}

/// Among nested solids every pair is visited once to ask and once to choose, and each visit is on
/// the budget: work by the square of their number, not its cube. A stop ends each of the walks.
#[test]
fn pairs_of_nested_solids_are_visited_once() {
    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let (clear, set) = (Stop::new(), Stop::new());
    set.set();
    for outside_first in [true, false] {
        for n in [10, 20, 40, 80] {
            let (mut linings, within) = found(n, outside_first);
            let visits = (n * (n + 1) / 2) as u64;
            let cx = Cx::new(&doc, &settings, &mut scratch, &clear, &NoTrace);
            let mut budget = Budget::new(2 * visits);
            nearest(&mut linings, n, &mut budget, &cx).unwrap();
            assert_eq!(budget.used(), 2 * visits);

            let mut budget = Budget::new(visits);
            let asked = questions(&linings, &mut budget, &cx).unwrap();
            assert_eq!(budget.used(), visits);
            let pairs: usize = asked.values().map(BTreeMap::len).sum();
            assert_eq!(pairs, n * (n - 1));
            let e = questions(&linings, &mut Budget::new(visits - 1), &cx).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted);

            let mut budget = Budget::new(visits);
            for (k, l) in linings.iter().enumerate() {
                let own = if outside_first { k } else { n - 1 - k };
                assert_eq!(innermost(l, &within, &mut budget, &cx).unwrap(), Some(own));
            }
            assert_eq!(budget.used(), visits);
            let last = &linings[n - 1];
            let e = innermost(last, &within, &mut Budget::new(n as u64 - 1), &cx).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted);

            let cx = Cx::new(&doc, &settings, &mut scratch, &set, &NoTrace);
            let mut none = Budget::new(0);
            for e in [
                questions(&linings, &mut none, &cx).unwrap_err(),
                innermost(last, &within, &mut none, &cx).unwrap_err(),
                nearest(&mut linings, n, &mut none, &cx).unwrap_err(),
            ] {
                assert!(matches!(e, MakeError::Stopped(_)), "{e:?}");
            }
            assert_eq!(none.used(), 0);
        }
    }
}

/// A piece's corners are paid for before they are read, a lining's before anything else.
#[test]
fn corners_are_paid_for_before_they_are_read() {
    let input = beside(1);
    let mut budget = Budget::new(7);
    let e = nest(&input, &mut budget, &Stop::new()).unwrap_err();
    assert_eq!((e.kind(), budget.used()), (ErrorKind::Exhausted, 8));

    let (doc, settings, mut scratch) = (Document::default(), Settings::new(), Scratch::new());
    let clear = Stop::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, &clear, &NoTrace);
    let own = Runs {
        points: (0..8).collect(),
        ..Runs::default()
    };
    let e = corners(&input, &own, 0, &mut Budget::new(7), &cx).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted);
    let got = corners(&input, &own, 0, &mut Budget::new(8), &cx).unwrap();
    assert_eq!(got, input.points[..8]);
}

/// A solid that fills a part of another one, both around a cavity: the inner one gets it, though
/// each of them holds one lining. Whether the body is valid is for the full check.
#[test]
fn of_solids_that_fill_each_other_the_inner_one_is_nearest() {
    for turned in [false, true] {
        let mut two = Flats::new();
        let (a, b) = ((0.0, 10.0), (2.0, 6.0));
        let (a, b) = if turned { (b, a) } else { (a, b) };
        two.solid(a.0, a.1);
        two.solid(b.0, b.1);
        two.cavity(4.0, 1.0);
        nest(&two.0, &mut Budget::unlimited(), &Stop::new()).unwrap();
    }
}

/// Of several cavities at fault the first listed is named, with the same cause, whichever solid
/// comes first: one out of a solid and one on another's side; and one that is on the side of one
/// solid and partly in the next.
#[test]
fn the_cavity_named_does_not_depend_on_the_order_of_the_solids() {
    type Put = fn(&mut Flats);
    let solids: [Put; 3] = [
        |b| b.solid(0.0, 10.0),
        |b| b.solid(20.0, 10.0),
        |b| b.cube([10.5, 0.0, 0.0], 5.0, Sense::Forward),
    ];
    let out: Put = |b| b.cavity(-0.5, 2.0);
    let on: Put = |b| b.cube([20.0, 24.0, 24.0], 1.0, Sense::Reversed);
    let both: Put = |b| b.cube([9.0, 1.0, 1.0], 1.5, Sense::Reversed);
    let cases: [(&[Put], CavityCause); 4] = [
        (&[out, on], CavityCause::Outside),
        (&[on, out], CavityCause::Touching),
        (&[both], CavityCause::Touching),
        (&[both, out, on], CavityCause::Touching),
    ];
    for (cavities, want) in cases {
        for order in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            for solids_first in [true, false] {
                let mut b = Flats::new();
                let mut first = 0;
                for cavity_turn in [!solids_first, solids_first] {
                    if cavity_turn {
                        first = b.0.faces.len();
                        for put in cavities {
                            put(&mut b);
                        }
                    } else {
                        for k in order {
                            solids[k](&mut b);
                        }
                    }
                }
                match nest(&b.0, &mut Budget::unlimited(), &Stop::new()).unwrap_err() {
                    MakeError::SplineBody(SplineBodyFault::Cavity { face, cause }) => {
                        assert_eq!((face, cause), (first, want), "{order:?}");
                    }
                    other => panic!("{other:?}"),
                }
            }
        }
    }
}
