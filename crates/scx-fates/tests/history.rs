// Written for solidcorex. Apache-2.0.
//! `History` over a chain of real edits of one block: a slot cut through its top (a split),
//! the slot filled again (the top's pieces merged), a heal that finds nothing, and a slot
//! across the merged top (the survivor of the merge split). Every expectation is a law of
//! the walks (each entity accounted for once, forward then back gives the start, a fold
//! agrees with the walk), read from the edits' own `Changes`; no number is taken from the
//! pin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::needless_range_loop // bodies and steps are numbered alike
)]

use std::collections::BTreeSet;
use std::fmt::Debug;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, EdgeId, Entity, FaceId, Operand, Tracked, VertexId};
use scx_fates::{Conflict, Fate, FateError, History, Source, Step};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn blk(o: [f64; 3], s: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&f, s.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> (Brep, Changes) {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let d = boolean(a, b, o, &mut cx).unwrap();
    (d.body, d.changes)
}

/// The bodies `0..=4` and the four edits between them.
fn chain() -> (Vec<Brep>, Vec<Changes>) {
    let a = blk([0.0; 3], [10.0; 3]);
    let (b1, c1) = op(
        &a,
        &blk([3.0, -1.0, 8.0], [2.0, 12.0, 3.0]),
        BooleanOp::Subtract,
    );
    let (b2, c2) = op(
        &b1,
        &blk([3.0, 0.0, 8.0], [2.0, 10.0, 2.0]),
        BooleanOp::Union,
    );
    let mut d = b2.edit();
    d.merge_faces(&BTreeSet::new(), &Document::default())
        .unwrap();
    let (b3, c3) = d.finish(&Document::default()).unwrap();
    let (b4, c4) = op(
        &b3,
        &blk([-1.0, 4.0, 8.0], [12.0, 2.0, 3.0]),
        BooleanOp::Subtract,
    );
    (vec![a, b1, b2, b3, b4], vec![c1, c2, c3, c4])
}

fn history(bodies: &[Brep], changes: &[Changes]) -> History {
    let mut h = History::new(&bodies[0]);
    for (i, c) in changes.iter().enumerate() {
        h.push(Step::new(c.clone())).unwrap();
        h.check_head(&bodies[i + 1]).unwrap();
    }
    h
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

fn edges(b: &Brep) -> Vec<EdgeId> {
    b.edges().map(scx_brep::Edge::id).collect()
}

fn vertices(b: &Brep) -> Vec<VertexId> {
    b.vertices().map(scx_brep::Vertex::id).collect()
}

/// Each step accounts for every entity of kind `I` once: its fate agrees with where
/// `follow` takes it, everything followed to is in the next body, and every entity of the
/// next body is followed to or made by the step.
fn partition<I: Tracked + Debug>(h: &History, bodies: &[Brep], ids: impl Fn(&Brep) -> Vec<I>) {
    for i in 0..h.len() {
        let before = ids(&bodies[i]);
        let after: BTreeSet<I> = ids(&bodies[i + 1]).into_iter().collect();
        let fates = h.fates::<I>(i).unwrap();
        assert_eq!(fates.iter().map(|(x, _)| *x).collect::<Vec<_>>(), before);
        let mut reached = BTreeSet::new();
        for (x, fate) in fates {
            assert_eq!(h.fate(x, i).unwrap(), fate);
            let to = h.follow(x, i, i + 1).unwrap();
            assert!(
                to.iter().all(|y| after.contains(y)),
                "{x:?} at {i} -> {to:?}"
            );
            match &fate {
                Fate::Kept | Fate::Modified(_) => assert_eq!(to, vec![x]),
                Fate::Split(p) => {
                    let mut p = p.clone();
                    p.sort_unstable();
                    assert_eq!(to, p);
                }
                Fate::Merged { into } => assert_eq!(to, vec![*into]),
                Fate::Deleted => assert!(to.is_empty()),
            }
            reached.extend(to);
        }
        for y in &after {
            assert!(
                reached.contains(y) || !h.holds(*y, i).unwrap(),
                "{y:?} after {i} neither followed to nor new"
            );
            assert!(h.holds(*y, i + 1).unwrap());
        }
    }
}

/// Following forward and back gives the start again: every entity `x` is followed to
/// names `x` among its origins.
fn inverse<I: Tracked + Debug>(h: &History, bodies: &[Brep], ids: impl Fn(&Brep) -> Vec<I>) {
    for i in 0..=h.len() {
        for j in i..=h.len() {
            for x in ids(&bodies[i]) {
                let me = Source::of(x.into()).unwrap();
                for y in h.follow(x, i, j).unwrap() {
                    let back = h.origins(y, j, i).unwrap();
                    assert!(back.contains(&me), "{x:?}@{i} -> {y:?}@{j} back {back:?}");
                }
            }
        }
    }
}

#[test]
fn every_entity_is_accounted_for_once_a_step() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    partition(&h, &bodies, faces);
    partition(&h, &bodies, edges);
    partition(&h, &bodies, vertices);
}

#[test]
fn forward_then_back_gives_the_start() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    inverse(&h, &bodies, faces);
    inverse(&h, &bodies, edges);
    inverse(&h, &bodies, vertices);
}

/// The chain's case: a face cut off the top by the first slot, merged back into the top by
/// the fill, and the top then split by the second slot. The walk takes the cut-off face to
/// every piece of the top.
#[test]
fn a_merged_face_follows_its_survivor_into_a_later_split() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    let top = changes[0].faces.split[0].from;
    let cut = *changes[0].faces.split[0]
        .pieces
        .iter()
        .find(|&&p| p != top)
        .unwrap();
    assert_eq!(h.fate(cut, 1).unwrap(), Fate::Merged { into: top });
    let Fate::Split(pieces) = h.fate(top, 3).unwrap() else {
        panic!("the second slot splits the top");
    };
    let mut pieces = pieces;
    pieces.sort_unstable();
    assert_eq!(h.follow(cut, 1, 4).unwrap(), pieces);
    assert_eq!(h.follow(top, 0, 4).unwrap(), pieces);
    for &p in &pieces {
        assert!(h.origins(p, 4, 1).unwrap().contains(&Source::Face(cut)));
    }
}

/// A fold of steps by `Changes::then` agrees with the walk through them, except across a
/// merge and a later split of its survivor: `then` reads one edit as splitting before it
/// merges, so in the fold the second slot's new face comes from the top alone and not from
/// the face merged into it, while the walk follows the merged face into it. There the fold
/// reaches a subset of the walk.
#[test]
fn a_fold_agrees_with_the_walk_but_across_a_merge_then_split() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    let top = changes[0].faces.split[0].from;
    let cut = *changes[0].faces.split[0]
        .pieces
        .iter()
        .find(|&&p| p != top)
        .unwrap();
    let operand =
        |i: usize, k: Operand| Operand::from_raw(k.raw() + u32::try_from(i).unwrap() * 10);
    let mut differ = Vec::new();
    for from in 0..h.len() {
        for to in from + 1..=h.len() {
            // Steps 1 (the merge) and 3 (the split of its survivor) both folded.
            let across = from <= 1 && to == 4;
            let results: Vec<&Brep> = bodies[from + 1..=to].iter().collect();
            let fold = h.fold(from, &results, operand).unwrap();
            assert_eq!(fold.len(), 1);
            fold.check_head(&bodies[to]).unwrap();
            let mut agree = |f: Vec<Entity>, w: Vec<Entity>, what: Entity| {
                if f != w {
                    assert!(across, "{what} {from}..{to}: fold {f:?} walk {w:?}");
                    assert!(f.iter().all(|x| w.contains(x)));
                    differ.push((from, what));
                }
            };
            let ents = |v: Vec<FaceId>| v.into_iter().map(Entity::from).collect::<Vec<_>>();
            for x in faces(&bodies[from]) {
                agree(
                    ents(fold.follow(x, 0, 1).unwrap()),
                    ents(h.follow(x, from, to).unwrap()),
                    x.into(),
                );
            }
            for x in edges(&bodies[from]) {
                let f = fold.follow(x, 0, 1).unwrap();
                let w = h.follow(x, from, to).unwrap();
                agree(
                    f.into_iter().map(Entity::from).collect(),
                    w.into_iter().map(Entity::from).collect(),
                    x.into(),
                );
            }
            for x in vertices(&bodies[from]) {
                let f = fold.follow(x, 0, 1).unwrap();
                let w = h.follow(x, from, to).unwrap();
                agree(
                    f.into_iter().map(Entity::from).collect(),
                    w.into_iter().map(Entity::from).collect(),
                    x.into(),
                );
            }
            let body = |s: Vec<Source>| -> Vec<Entity> {
                s.into_iter().filter_map(Source::entity).collect()
            };
            for y in faces(&bodies[to]) {
                agree(
                    body(fold.origins(y, 1, 0).unwrap()),
                    body(h.origins(y, to, from).unwrap()),
                    y.into(),
                );
            }
        }
    }
    // The difference is the merged face, followed from body 1 (where it was cut off).
    assert!(differ.contains(&(1, cut.into())), "{differ:?}");
}

#[test]
fn a_one_step_fold_is_the_step() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    for i in 0..h.len() {
        let fold = h.fold(i, &[&bodies[i + 1]], |_, k| k).unwrap();
        assert_eq!(fold.steps()[0].changes(), &changes[i], "step {i}");
    }
}

#[test]
fn the_pieces_of_a_split_are_a_shared_split() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    let s = &changes[0].faces.split[0];
    let mut pieces = s.pieces.clone();
    pieces.sort_unstable();
    for &p in &pieces {
        assert_eq!(h.shared_split(p, 1, 0).unwrap(), Some(pieces.clone()));
    }
    for f in faces(&bodies[1]) {
        if !pieces.contains(&f) && h.holds(f, 0).unwrap() {
            assert_eq!(h.shared_split(f, 1, 0).unwrap(), None, "{f:?}");
        }
    }
    // A step that keeps a piece does not make it less a piece: the heal keeps everything.
    let s4 = &changes[3].faces.split[0];
    for &p in &s4.pieces {
        assert!(
            h.shared_split(p, 4, 2)
                .unwrap()
                .is_some_and(|v| v.contains(&p))
        );
    }
}

#[test]
fn stale_unknown_and_out_of_range_names_are_refused() {
    let (bodies, changes) = chain();
    let h = history(&bodies, &changes);
    let top = changes[0].faces.split[0].from;
    let cut = *changes[0].faces.split[0]
        .pieces
        .iter()
        .find(|&&p| p != top)
        .unwrap();
    let gone = FateError::UnknownEntity {
        entity: cut.into(),
        at: 2,
    };
    assert_eq!(h.follow(cut, 2, 4), Err(gone));
    assert_eq!(h.fate(cut, 2), Err(gone));
    assert_eq!(
        h.follow(cut, 0, 1),
        Err(FateError::UnknownEntity {
            entity: cut.into(),
            at: 0
        })
    );
    assert!(!h.holds(FaceId::from_raw(9999), 4).unwrap());
    assert_eq!(
        h.fate(top, 4),
        Err(FateError::StepOutOfRange { step: 4, len: 4 })
    );
    assert_eq!(
        h.follow(top, 0, 5),
        Err(FateError::StepOutOfRange { step: 5, len: 4 })
    );
    assert_eq!(
        h.follow(top, 3, 1),
        Err(FateError::Reversed { from: 3, to: 1 })
    );
    assert_eq!(
        h.origins(top, 1, 3),
        Err(FateError::Reversed { from: 3, to: 1 })
    );
    assert!(matches!(
        h.fold(3, &[&bodies[4], &bodies[4]], |_, k| k),
        Err(FateError::StepOutOfRange { .. })
    ));
    let e = h.follow(cut, 2, 4).unwrap_err();
    assert_eq!((e.kind(), e.name()), (ErrorKind::Refused, "unknown_entity"));
    assert!(!e.to_string().is_empty());
}

#[test]
fn a_step_that_does_not_fit_is_refused_and_changes_nothing() {
    let (bodies, changes) = chain();
    let mut h = History::new(&bodies[0]);
    h.push(Step::new(changes[0].clone())).unwrap();
    let before = h.clone();
    // The first slot again: the face it cut off is made under an id already held.
    let again = h.push(Step::new(changes[0].clone())).unwrap_err();
    let FateError::Conflict { step: 1, cause, .. } = again else {
        panic!("{again:?}");
    };
    assert_eq!(cause, Conflict::Reused);
    assert_eq!(h, before);
    // The fill's merge onto the start body: it names faces the start does not hold.
    let mut fresh = History::new(&bodies[0]);
    let e = fresh.push(Step::new(changes[1].clone())).unwrap_err();
    assert!(matches!(
        e,
        FateError::Conflict {
            step: 0,
            cause: Conflict::NotAlive,
            ..
        }
    ));
    assert_eq!(fresh, History::new(&bodies[0]));
    assert_eq!(e.name(), "conflict");
    // A body that is not the head.
    assert!(matches!(
        h.check_head(&bodies[0]),
        Err(FateError::Head { .. })
    ));
    h.check_head(&bodies[1]).unwrap();
}

#[test]
fn the_same_edits_give_the_same_history() {
    let (b1, c1) = chain();
    let (b2, c2) = chain();
    assert_eq!(history(&b1, &c1), history(&b2, &c2));
    let e: Entity = FaceId::from_raw(0).into();
    assert_eq!(Source::of(e).and_then(Source::entity), Some(e));
}
