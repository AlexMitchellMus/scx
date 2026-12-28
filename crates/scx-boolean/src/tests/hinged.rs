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
use crate::plane_strip::{BLOCK, witness};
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

/// The wide block less the cube keeps both walls of the strip beside x = 10, 1e-6 apart, and one
/// of the two has no witness. They are one place as they bound a film: the block's piece out of
/// the cube, the cube's in the block, the block's plane the farther out. With no witness, with
/// equal classes or with the planes the other way round they stay two, and with both witnesses
/// they are one whatever else, as before.
#[test]
fn two_kept_pieces_one_with_no_witness_are_one_place_only_as_a_film() {
    let (a, b) = (wide(), cube());
    let ops = Operands { a: &a, b: &b };
    let (f, m) = met(ops);
    let read = Reading::certified(Proofs::Prove);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let c = classify(ops, &f, &m, read, &mut budget, &stop).unwrap();
    let rule = Rule::of(BooleanOp::Subtract);
    let one_place = |c: &Classes| -> Vec<[FaceId; 2]> {
        let settled = kept_apart(ops, c, &rule, Labels::PLAIN).unwrap();
        settled.map_or_else(Vec::new, |s| {
            let new = s.strips.iter().filter(|p| !c.strips.contains(p));
            new.copied().collect()
        })
    };
    let new = one_place(&c);
    assert_eq!(new.len(), 1, "{:?}", c.apart);
    let at = c.apart.iter().position(|p| p.pieces == new[0]).unwrap();
    let pair = c.apart[at].clone();
    assert_eq!(
        pair.witnessed.iter().filter(|w| !**w).count(),
        1,
        "{pair:?}"
    );
    let [pa, pb] = pair.pieces;
    assert!(pair.a_out, "{pair:?}");
    assert!(matches!(
        (c.class[&pa], c.class[&pb]),
        (Class::Out(_), Class::In(_))
    ));

    let with = |change: &dyn Fn(&mut Classes)| {
        let mut c = c.clone();
        change(&mut c);
        one_place(&c)
    };
    let none: Vec<[FaceId; 2]> = Vec::new();
    assert_eq!(with(&|c| c.apart[at].witnessed = [false; 2]), none);
    assert_eq!(with(&|c| c.apart[at].a_out = false), none);
    assert_eq!(with(&|c| c.apart[at].witnessed = [true; 2]), new);
    // Two of a class: a Boolean keeps both in the union where both are out, in the common part
    // where both are in.
    let solid = |body: &Brep| body.regions().find(|r| r.is_solid()).unwrap().id();
    for (op, on_a, on_b) in [
        (
            BooleanOp::Union,
            Class::Out(RegionId::OUTSIDE),
            Class::Out(RegionId::OUTSIDE),
        ),
        (
            BooleanOp::Intersect,
            Class::In(solid(&b)),
            Class::In(solid(&a)),
        ),
    ] {
        let mut c = c.clone();
        c.class.insert(pa, on_a);
        c.class.insert(pb, on_b);
        let rule = Rule::of(op);
        let strips = |c: &Classes| {
            kept_apart(ops, c, &rule, Labels::PLAIN)
                .unwrap()
                .map_or(0, |s| s.strips.len() - c.strips.len())
        };
        assert_eq!(strips(&c), 0, "{op:?}");
        // The selection does keep both: with two witnesses they were one place, and are.
        c.apart[at].witnessed = [true; 2];
        assert_eq!(strips(&c), 1, "{op:?}");
    }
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

/// A wall asked for its witness against a body of many leaning walls, none of them near: no
/// witness, and each wall is charged before it is read, the stop asked too.
#[test]
fn a_witness_no_plane_gives_is_charged_for_every_plane() {
    let a = cube();
    for teeth in [10_u32, 40] {
        let mut points = vec![[90.0, 0.0]];
        for i in 0..teeth {
            let z = f64::from(i);
            points.extend([[100.0, z], [100.3, z + 0.5]]);
        }
        points.extend([[100.0, f64::from(teeth)], [90.0, f64::from(teeth)]]);
        let b = prism(&points, [-10.0, 10.0]);
        let ops = Operands { a: &a, b: &b };
        let (_, m) = met(ops);
        let wall = a
            .faces()
            .find(|f| f.bounding_box().unwrap().min().x > 9.0)
            .unwrap()
            .id();
        let piece = m.pieces[&(Side::A, wall)][0];
        let ask = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let got = witness(ops, &m, (Side::A, wall), piece, &mut budget, stop);
            (got, budget.used())
        };
        let (got, work) = ask(u64::MAX, &Stop::new());
        assert_eq!(got.unwrap(), None);
        // The four edges, every face of `b`, and one corner against each leaning wall.
        assert_eq!(work, u64::from(4 + (2 * teeth + 5) + 2 * teeth));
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

/// A strip of more than 160 corners whose witness is found on the last of many leaning walls: the
/// cube's end wall and one that meets it at the cube's top edge, 9e-6 inside it 2 mm down, with 40
/// slots through that edge. The other block's teeth lean the same way and are read first. The passes
/// over the outline are paid in blocks, so no grant is passed by more than one, but for the last
/// question, which is paid whole.
#[test]
fn a_witness_on_a_long_outline_is_paid_in_blocks() {
    let mut points = vec![[-5.0, 58.0], [-5.0, 18.0]];
    points.extend([[10.0 - 9e-6, 18.0], [10.0 + 9e-5, 40.0]]);
    for i in 0..12 {
        let z = 40.0 + f64::from(i);
        points.extend([[12.0, z + 0.2], [12.3, z + 0.7]]);
    }
    points.push([12.0, 58.0]);
    // The wall last, so that the teeth come before it.
    points.rotate_left(3);
    let slots = |body: Brep| {
        (0..40).fold(body, |body, i| {
            let y = -9.0 + 0.45 * f64::from(i);
            let tool = prism(
                &[[5.0, 19.3], [25.0, 19.3], [25.0, 21.0], [5.0, 21.0]],
                [y, y + 0.2],
            );
            done(&body, &tool, BooleanOp::Subtract).body
        })
    };
    let (a, b) = (slots(cube()), slots(prism(&points, [-10.0, 10.0])));
    let ops = Operands { a: &a, b: &b };
    let (f, m) = met(ops);
    let read = Reading::certified(Proofs::Prove);
    let c = classify(ops, &f, &m, read, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let [pair] = c.apart.as_slice() else {
        panic!("{:?} {:?}", c.apart, c.crossed);
    };
    let piece = pair.pieces[0];
    let corners = m.draft.face(piece).unwrap().uses().count();
    assert!(corners > 160, "{corners}");
    let (side, wall) = c.owner[&piece];
    // The other wall comes after leaning ones.
    let across = c.owner[&pair.pieces[1]].1;
    let before = (b.faces().take_while(|g| g.id() != across))
        .filter(|g| g.bounding_box().unwrap().min().x > 11.0)
        .count();
    assert!(before >= 12, "{before}");
    let ask = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let got = witness(ops, &m, (side, wall), piece, &mut budget, stop);
        (got, budget.used())
    };
    let (got, work) = ask(u64::MAX, &Stop::new());
    // Beside the wall, between the cube's top edge and the strip's foot.
    let at = got.unwrap().unwrap();
    assert!(
        (at.x - 10.0).abs() < 3e-3 && at.z > 18.0 && at.z < 20.0,
        "{at:?}"
    );
    let whole = corners as u64;
    let mut past = Vec::new();
    for limit in 0..work {
        let (short, did) = ask(limit, &Stop::new());
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{limit} of {work}"
        );
        past.push(did - limit);
    }
    let long = past.iter().filter(|p| **p > BLOCK as u64).count();
    assert!(past.iter().all(|p| *p <= whole), "{past:?}");
    assert!(long < corners, "{long}");
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        ask(u64::MAX, &stop),
        (Err(BooleanError::Cancelled), 0)
    ));
}
