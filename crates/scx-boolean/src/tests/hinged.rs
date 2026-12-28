// Written for solidcorex. Apache-2.0.
//! PF9846 (#640): strips between two walls that lean a hair. Which pairs of kept pieces are one
//! place where a witness is missing, what record covers a strip's lump, and the work of the
//! walks, charged before it is done.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, NoTrace, Removal, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId, RegionId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

use super::run;
use crate::build::{Place, Told, kept_apart};
use crate::cells::{Labels, Rule};
use crate::classify::{Class, Classes, Reading, Strips, classify, strips};
use crate::faceface::{FaceFace, face_face};
use crate::geom::{Operands, Side};
use crate::imprint::{Dangling, Imprint, imprint};
use crate::plane_strip::{clear_between, plane_strip_class};
use crate::{BooleanError, BooleanOp, NoItems, boolean};

/// The section `points` (x, then z), extruded over `y`.
fn prism(points: &[[f64; 2]], y: [f64; 2]) -> Brep {
    let doc = Document::default();
    let q = |&[x, z]: &[f64; 2]| Point2::new(x, z);
    let next = points.iter().cycle().skip(1);
    let sides = (points.iter().zip(next))
        .map(|(a, b)| Segment::line(q(a), q(b)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span::new(Length::from_mm(-y[1]), Length::from_mm(-y[0]));
    extrude(&region, &f, span, &doc).unwrap().body
}

fn cube() -> Brep {
    prism(
        &[[-10.0, 0.0], [10.0, 0.0], [10.0, 20.0], [-10.0, 20.0]],
        [-10.0, 10.0],
    )
}

/// The block 20.000001 wide on the cube's top, turned 1e-6 into it about the edge x = -10.
fn wide() -> Brep {
    let (s, c) = fmath::sin_cos(1e-6);
    let q = |u: f64, v: f64| [-10.0 + u * c + v * s, 20.0 - u * s + v * c];
    let w = 20.000_001;
    prism(
        &[q(0.0, 0.0), q(w, 0.0), q(w, 20.0), q(0.0, 20.0)],
        [-10.0, 10.0],
    )
}

fn met(ops: Operands<'_>) -> (FaceFace, Imprint) {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut i = run(ops.a, ops.b).unwrap();
    let f = face_face(ops, &mut i, &mut budget, &stop).unwrap();
    let m = imprint(
        ops,
        &i,
        &f,
        Document::default(),
        Proofs::Prove,
        Dangling::Dropped,
        &mut budget,
        &stop,
    )
    .unwrap();
    (f, m)
}

/// The wide block less the cube keeps both walls of the strip beside x = 10, 1e-6 apart: the
/// block's piece out of the cube, the cube's in the block. They bound a film, and are one place.
#[test]
fn two_kept_pieces_of_a_strip_are_one_place() {
    let (a, b) = (wide(), cube());
    let ops = Operands { a: &a, b: &b };
    let (f, m) = met(ops);
    let read = Reading::certified(Proofs::Prove);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let c = classify(ops, &f, &m, read, &mut budget, &stop).unwrap();
    let one_place = |op: BooleanOp| -> Vec<[FaceId; 2]> {
        let settled = kept_apart(ops, &c, &Rule::of(op), Labels::PLAIN).unwrap();
        settled.map_or_else(Vec::new, |s| {
            let new = s.strips.iter().filter(|p| !c.strips.contains(p));
            new.copied().collect()
        })
    };
    let new = one_place(BooleanOp::Subtract);
    let [[pa, pb]] = new.as_slice() else {
        panic!("{new:?} of {:?}", c.apart);
    };
    assert!(matches!(
        (c.class[pa], c.class[pb]),
        (Class::Out(_), Class::In(_))
    ));
    // One of the two alone bounds the union, and the common part.
    for op in [BooleanOp::Union, BooleanOp::Intersect] {
        assert_eq!(one_place(op), Vec::<[FaceId; 2]>::new(), "{op:?}");
    }
}

/// A wall of the body passes between a point and its foot where the two are on its two sides and
/// it is there, and only then: the class of a strip is not told past it.
#[test]
fn a_wall_between_a_point_and_its_foot_is_seen() {
    let doc = Document::default();
    let at = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let drum = scx_testkit::bodies::made::cylinder(&at, mm(4.0), mm(30.0), &doc).unwrap();
    let body = done(&cube(), &drum.body, BooleanOp::Subtract).body;
    let top = body
        .faces()
        .find(|f| f.bounding_box().unwrap().min().z > 19.0)
        .unwrap()
        .id();
    let ops = Operands { a: &body, b: &body };
    let clear = |a: [f64; 3], b: [f64; 3]| {
        let ends = [a, b].map(|[x, y, z]| Point3::new(x, y, z));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        clear_between(ops, Side::A, top, ends, &mut budget, &stop).unwrap()
    };
    // Over the top, and beside either wall on one side of it, however near.
    assert!(clear([7.0, 0.0, 20.0], [7.0, 0.0, 20.0 + 9e-6]));
    assert!(clear([10.0 - 1e-9, 0.0, 18.0], [10.0 - 9e-6, 0.0, 18.0]));
    assert!(clear([4.0 + 2e-5, 0.0, 18.0], [4.0 + 2.9e-5, 0.0, 18.0]));
    // Across the flat wall, and across the drum's.
    assert!(!clear([10.0 - 4e-6, 0.0, 18.0], [10.0 + 4e-6, 0.0, 18.0]));
    assert!(!clear([4.0 - 4e-6, 0.0, 18.0], [4.0 + 4e-6, 0.0, 18.0]));
    // Across the flat wall's plane above the wall.
    assert!(clear([10.0 - 4e-6, 0.0, 21.0], [10.0 + 4e-6, 0.0, 21.0]));
}

/// The cube and a block sunk 2 mm into its top, their end walls 4e-6 to either side of each other,
/// `n` slots 0.5 mm wide cut through both at the cube's top edge: a strip of 4 + 4n corners, whose rim
/// lies on the block's wall in `n + 1` pieces.
fn slotted(n: u32) -> [Brep; 2] {
    let e = 4e-6;
    let sunk = prism(
        &[
            [-5.0, 18.0],
            [10.0 - e, 18.0],
            [10.0 + 21.0 * e, 40.0],
            [-5.0, 40.0],
        ],
        [-10.0, 10.0],
    );
    [cube(), sunk].map(|mut body| {
        for i in 0..n {
            let y = -9.0 + 18.0 * f64::from(i) / f64::from(n);
            body = slot(&body, [y, y + 0.5]);
        }
        body
    })
}

/// `body` less a slot over `y`, through the cube's end wall x = 10 from z = 19.3 up.
fn slot(body: &Brep, y: [f64; 2]) -> Brep {
    let tool = prism(&[[5.0, 19.3], [25.0, 19.3], [25.0, 45.0], [5.0, 45.0]], y);
    done(body, &tool, BooleanOp::Subtract).body
}

fn done(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap()
}

/// [`strips`] on a grant of `limit`, with the work it did.
fn walk(
    ops: Operands<'_>,
    (ff, m): (&FaceFace, &Imprint),
    limit: u64,
    stop: &Stop,
) -> (Result<Strips, BooleanError>, u64) {
    let mut owner = BTreeMap::new();
    for (&(side, of), pieces) in &m.pieces {
        owner.extend(pieces.iter().map(|&p| (p, (side, of))));
    }
    let coincident: BTreeSet<_> = (ff.coincident.iter())
        .map(|c| (c.faces[0], c.faces[1]))
        .collect();
    let mut budget = Budget::new(limit);
    let known = (&owner, &BTreeMap::new(), &coincident);
    let mut beside = BTreeMap::new();
    let found = strips(ops, ff, m, known, &mut beside, &mut budget, stop);
    (found, budget.used())
}

/// A strip whose rim lies in many pieces is read once, and each piece is noted as bounding it. The
/// work grows as the rim, and stops at the first unit past the grant and at a stop.
#[test]
fn a_rim_in_many_pieces_is_read_once_and_within_its_grant() {
    let mut works = Vec::new();
    for n in [4, 8, 16] {
        let [a, b] = slotted(n);
        let ops = Operands { a: &a, b: &b };
        let (ff, m) = met(ops);
        let (found, work) = walk(ops, (&ff, &m), u64::MAX, &Stop::new());
        let found = found.unwrap();
        assert_eq!(found.crossed.len(), 1, "{n}: {found:?}");
        assert!(found.bounding.len() > n as usize, "{n}: {found:?}");
        works.push(work);
        if n > 4 {
            continue;
        }
        for limit in 0..work {
            let (short, did) = walk(ops, (&ff, &m), limit, &Stop::new());
            assert!(
                matches!(short, Err(BooleanError::Exhausted { .. })),
                "{limit} of {work}"
            );
            assert_eq!(did, limit + 1);
        }
        let stop = Stop::new();
        stop.set();
        let (stopped, did) = walk(ops, (&ff, &m), u64::MAX, &stop);
        assert!(matches!(stopped, Err(BooleanError::Cancelled)));
        assert_eq!(did, 0);
        // Set by another thread while the walk goes on: one of the walks is cut off by it.
        let stop = Stop::new();
        std::thread::scope(|s| {
            s.spawn(|| stop.set());
            loop {
                match walk(ops, (&ff, &m), u64::MAX, &stop).0 {
                    Ok(_) => {}
                    Err(BooleanError::Cancelled) => break,
                    Err(e) => panic!("{e:?}"),
                }
            }
        });
    }
    // Twice the slots, at most twice the work: reading the outline again at each piece takes four
    // times as much.
    assert!(
        works.windows(2).all(|w| w[1] as f64 <= 2.2 * w[0] as f64),
        "{works:?}"
    );
}

/// Which wall of its block a piece is of: x = -10 or x = 10.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Wall {
    Left,
    Right,
}

/// A cube and a block whose end walls cross beside a notch at x = 10, in a strip 20 mm x 2 mm, by
/// 4e-6 mm each way: joined and cut in both orders, the result names the dropped piece of that wall,
/// and records it opened (closed in the common part) with the strip's own bound, 40 mm2 times the
/// resolution. With the walls at x = -10 crossing too, by 3e-6 in a strip 1 mm high, each wall has its
/// own names and its own record.
#[test]
fn each_wall_s_strip_is_named_with_its_own_record() {
    let right = |z: f64| 10.0 + 4e-6 * (z - 19.0);
    let left = |z: f64| -10.0 - 6e-6 * (z - 19.5);
    let one = prism(
        &[
            [-5.0, 18.0],
            [right(18.0), 18.0],
            [right(40.0), 40.0],
            [-5.0, 40.0],
        ],
        [-10.0, 10.0],
    );
    let two = prism(
        &[
            [left(19.0), 19.0],
            [0.0, 19.0],
            [0.0, 18.0],
            [right(18.0), 18.0],
            [right(40.0), 40.0],
            [left(40.0), 40.0],
        ],
        [-10.0, 10.0],
    );
    let a = slot(&cube(), [-3.0, 3.0]);
    for (b, walls) in [
        (one, vec![(Wall::Right, 40.0)]),
        (two, vec![(Wall::Right, 40.0), (Wall::Left, 20.0)]),
    ] {
        let b = slot(&b, [-3.0, 3.0]);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let ops = Operands { a: x, b: y };
            let (_, m) = met(ops);
            let wall = |piece: FaceId| {
                let (&(side, of), _) = (m.pieces.iter())
                    .find(|(_, pieces)| pieces.contains(&piece))
                    .unwrap();
                let reach = ops.of(side).face(of).unwrap().bounding_box().unwrap();
                let wall = match (reach.min().x > 9.0, reach.max().x < -9.0) {
                    (true, false) => Wall::Right,
                    (false, true) => Wall::Left,
                    _ => panic!("{side:?} {of:?} is no end wall"),
                };
                (wall, side)
            };
            for (op, how) in [
                (BooleanOp::Union, Removal::Opened),
                (BooleanOp::Subtract, Removal::Opened),
                (BooleanOp::Intersect, Removal::Closed),
            ] {
                let got = done(x, y, op);
                let mut named: Vec<(Wall, Side)> = Vec::new();
                for w in &got.report.warnings {
                    assert_eq!(w.kind, WarningKind::FeatureRemoved { how }, "{op:?}");
                    let Entity::Face(f) = w.entity else {
                        panic!("{w:?}");
                    };
                    named.push(wall(f));
                }
                named.sort_unstable();
                // The first operand's wall stands in the union and the common part; a cut has
                // neither there.
                let mut want: Vec<(Wall, Side)> = Vec::new();
                for &(at, _) in &walls {
                    if op == BooleanOp::Subtract {
                        want.push((at, Side::A));
                    }
                    want.push((at, Side::B));
                }
                want.sort_unstable();
                assert_eq!(named, want, "{op:?}");
                let mut records = got.body.removed().to_vec();
                records.sort_by(|r, s| s.area.total_cmp(&r.area));
                assert_eq!(records.len(), walls.len(), "{op:?} {records:?}");
                for (r, &(_, area)) in records.iter().zip(&walls) {
                    assert_eq!((r.how, r.owed), (how, None), "{op:?}");
                    assert!((r.area - area).abs() < 1e-9, "{op:?} {r:?}");
                    let zone = x.resolution().zone().mm();
                    assert!(
                        r.bound >= area * zone * (1.0 - 1e-12)
                            && r.bound <= area * zone * (1.0 + 1e-5),
                        "{op:?} {r:?}"
                    );
                }
            }
        }
    }
}

/// A record covers a strip's lump where it names the dropped piece on the same pair of faces: not at
/// one place of the pair, on another of its pieces, or on another pair.
#[test]
fn only_a_record_of_the_dropped_piece_covers_its_lump() {
    let [f, g, h, goes, other] = [1, 2, 3, 20, 21].map(FaceId::from_raw);
    let said = |pair, place| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let told = Told::read(&[(pair, place)], &[], &mut budget, &stop).unwrap();
        told.covers([f, g], goes, &mut budget, &stop).unwrap()
    };
    assert!(said([f, g], Place::Pieces(vec![other, goes])));
    assert!(!said([f, g], Place::Pieces(vec![other])));
    assert!(!said([f, g], Place::Ball(Point3::ORIGIN, 1e3)));
    assert!(!said([f, h], Place::Pieces(vec![goes])));
}

/// Many strips beside many records: every entry and every question is one unit, a miss too, so the
/// work grows as their number. The warnings come in the order asked, one for a piece and a way it goes.
#[test]
fn many_dropped_pieces_are_asked_and_named_in_one_pass() {
    let pair = [FaceId::from_raw(1), FaceId::from_raw(2)];
    let n = 500_u64;
    let piece = |i: u64| FaceId::from_raw(10 + u32::try_from(i).unwrap());
    let gone = |i: u64, how| Warning {
        entity: Entity::Face(piece(i)),
        kind: WarningKind::FeatureRemoved { how },
    };
    // Two records of pieces 0 to n - 1, and one at a place. Piece 0 is said to be opened already.
    let (low, high): (Vec<_>, Vec<_>) = (0..n).map(piece).partition(|&p| p < piece(n / 2));
    let recorded = [
        (pair, Place::Pieces(low)),
        (pair, Place::Ball(Point3::ORIGIN, 1.0)),
        (pair, Place::Pieces(high)),
    ];
    let run = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let mut warnings = vec![gone(0, Removal::Opened)];
        let mut covered = Vec::new();
        let end = (|| {
            let mut told = Told::read(&recorded, &warnings, &mut budget, stop)?;
            // Every piece is covered, and the one asked last is not.
            for i in 0..=n {
                covered.push(told.covers(pair, piece(i), &mut budget, stop)?);
            }
            for i in (0..n).rev().chain([7]) {
                told.say(&mut warnings, piece(i), Removal::Opened, &mut budget, stop)?;
            }
            told.say(&mut warnings, piece(7), Removal::Closed, &mut budget, stop)
        })();
        (end, budget.used(), covered, warnings)
    };
    let (end, work, covered, warnings) = run(u64::MAX, &Stop::new());
    end.unwrap();
    assert_eq!(work, (3 + n + 1) + (n + 1) + (n + 2));
    assert!(covered[..500].iter().all(|c| *c) && !covered[500]);
    let mut want = vec![gone(0, Removal::Opened)];
    want.extend((1..n).rev().map(|i| gone(i, Removal::Opened)));
    want.push(gone(7, Removal::Closed));
    assert_eq!(warnings, want);
    for limit in 0..work {
        let (end, did, _, said) = run(limit, &Stop::new());
        assert!(
            matches!(end, Err(BooleanError::Exhausted { .. })),
            "{limit}"
        );
        assert_eq!(did, limit + 1);
        assert_eq!(said, want[..said.len()], "{limit}");
    }
    let stop = Stop::new();
    stop.set();
    let (end, did, ..) = run(u64::MAX, &stop);
    assert!(matches!(end, Err(BooleanError::Cancelled)));
    assert_eq!(did, 0);
}

/// A strip of more than 160 corners is classified within its grant: its outline is charged corner by
/// corner before its inner point is found, and the stop is asked.
#[test]
fn a_strip_with_a_long_outline_is_classified_within_its_grant() {
    // The other block's wall meets the cube's at its top edge, 9e-6 inside it 2 mm down.
    let leaning = [
        [-5.0, 18.0],
        [10.0 - 9e-6, 18.0],
        [10.0 + 9e-5, 40.0],
        [-5.0, 40.0],
    ];
    let [a, b] = [cube(), prism(&leaning, [-10.0, 10.0])].map(|body| {
        (0..40).fold(body, |body, i| {
            let y = -9.0 + 0.45 * f64::from(i);
            slot(&body, [y, y + 0.2])
        })
    });
    let ops = Operands { a: &a, b: &b };
    let (f, m) = met(ops);
    let read = Reading::certified(Proofs::Prove);
    let c = classify(ops, &f, &m, read, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let pair = (c.apart.iter())
        .max_by_key(|p| m.draft.face(p.pieces[0]).unwrap().uses().count())
        .unwrap();
    let [pa, pb] = pair.pieces;
    let corners = m.draft.face(pa).unwrap().uses().count() as u64;
    assert!(corners > 160, "{corners}");
    let faces = [c.owner[&pa].1, c.owner[&pb].1];
    let farther = matches!(c.class[&pa], Class::Out(_));
    let ask = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let got = plane_strip_class(ops, &m, (Side::A, pa), faces, farther, &mut budget, stop);
        (got, budget.used())
    };
    let (got, work) = ask(u64::MAX, &Stop::new());
    assert_eq!(got.unwrap(), c.class[&pa]);
    assert!(work > corners, "{work}");
    for limit in 0..work {
        let (short, did) = ask(limit, &Stop::new());
        assert!(matches!(short, Err(BooleanError::Exhausted { .. })));
        assert_eq!(did, limit + 1);
    }
    let stop = Stop::new();
    stop.set();
    let (stopped, did) = ask(u64::MAX, &stop);
    assert!(matches!(stopped, Err(BooleanError::Cancelled)));
    assert_eq!(did, 0);
}
