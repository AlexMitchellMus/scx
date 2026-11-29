// Written for solidcorex. Apache-2.0.
//! [`Changes::then`] on hand-made edits of faces: what each rule of the module says, each case
//! also held to `carry`: the composed changes carry a table as the two edits in turn do.

use std::collections::{BTreeMap, BTreeSet};

use crate::changes::{
    Carry, Changes, ComposeError, Merge, Operand, Origin, Origins, Split, Touch, carry,
};
use crate::id::{Entity, FaceId};

fn f(n: u32) -> FaceId {
    FaceId::from_raw(n)
}

fn made(c: &mut Changes, id: u32, from: &[u32]) {
    let list = from.iter().map(|&n| Origin::Face(f(n))).collect();
    c.faces.created.push((f(id), Origins::normal(list)));
}

fn merge(c: &mut Changes, survivor: u32, absorbed: &[u32]) {
    c.faces.merged.push(Merge {
        survivor: f(survivor),
        absorbed: absorbed.iter().map(|&n| f(n)).collect(),
        taken: Vec::new(),
    });
}

struct Union;

impl Carry<BTreeSet<u32>> for Union {
    fn split(&self, from: &BTreeSet<u32>) -> Option<BTreeSet<u32>> {
        Some(from.clone())
    }
    fn merge(&self, values: &[&BTreeSet<u32>]) -> Option<BTreeSet<u32>> {
        Some(values.iter().flat_map(|v| v.iter().copied()).collect())
    }
    fn coincident(
        &self,
        onto: Option<&BTreeSet<u32>>,
        from: &BTreeSet<u32>,
    ) -> Option<BTreeSet<u32>> {
        Some(onto.into_iter().flatten().chain(from).copied().collect())
    }
    fn offset(&self, from: &BTreeSet<u32>) -> Option<BTreeSet<u32>> {
        Some(from.clone())
    }
}

/// `a.then(b)` carried over faces `0..n` against the two carried in turn.
fn composes(a: &Changes, b: &Changes, n: u32) -> Changes {
    let c = a.then(b).unwrap();
    let own: BTreeMap<FaceId, BTreeSet<u32>> =
        (0..n).map(|i| (f(i), BTreeSet::from([i]))).collect();
    let turn = carry(&b.faces, &carry(&a.faces, &own, &[], &Union), &[], &Union);
    assert_eq!(carry(&c.faces, &own, &[], &Union), turn);
    c
}

#[test]
fn merges_chain_into_one() {
    let (mut a, mut b) = (Changes::default(), Changes::default());
    merge(&mut a, 1, &[2]);
    merge(&mut b, 0, &[1]);
    let c = composes(&a, &b, 4);
    assert_eq!(c.faces.merged.len(), 1);
    assert_eq!(c.faces.merged[0].survivor, f(0));
    assert_eq!(c.faces.merged[0].absorbed, vec![f(1), f(2)]);
    // The survivor the second edit removed takes its absorbed with it.
    let (mut a, mut b) = (Changes::default(), Changes::default());
    merge(&mut a, 1, &[2]);
    b.faces.removed.push(f(1));
    let c = composes(&a, &b, 4);
    assert_eq!(c.faces.removed, vec![f(1), f(2)]);
    assert!(c.faces.merged.is_empty());
}

#[test]
fn what_one_edit_made_and_the_next_removed_has_no_id() {
    let (mut a, mut b) = (Changes::default(), Changes::default());
    made(&mut a, 10, &[1]);
    b.faces.removed.push(f(10));
    made(&mut b, 11, &[10]);
    let c = composes(&a, &b, 4);
    assert!(c.faces.removed.is_empty());
    // The piece the second made is a piece of the first's face.
    assert_eq!(c.faces.created.len(), 1);
    assert_eq!(
        c.faces.origins(f(11)).unwrap().as_slice(),
        &[Origin::Face(f(1))]
    );
}

#[test]
fn what_one_edit_made_and_the_next_touched_is_still_new() {
    let (mut a, mut b) = (Changes::default(), Changes::default());
    made(&mut a, 10, &[1]);
    b.faces.replaced.push((f(10), Touch::Geometry));
    b.faces.replaced.push((f(2), Touch::Boundary));
    a.faces.replaced.push((f(2), Touch::Geometry));
    let c = composes(&a, &b, 4);
    assert_eq!(c.faces.created.len(), 1);
    assert_eq!(c.faces.replaced, vec![(f(2), Touch::Geometry)]);
}

#[test]
fn a_piece_the_second_edit_removed_leaves_the_split() {
    let (mut a, mut b) = (Changes::default(), Changes::default());
    made(&mut a, 10, &[1]);
    made(&mut a, 11, &[1]);
    a.faces.split.push(Split {
        from: f(1),
        pieces: vec![f(1), f(10), f(11)],
    });
    b.faces.removed.push(f(10));
    let c = composes(&a, &b, 4);
    assert_eq!(c.faces.split[0].pieces, vec![f(1), f(11)]);
    // One piece is no split.
    b.faces.removed.push(f(11));
    let c = composes(&a, &b, 4);
    assert!(c.faces.split.is_empty());
}

#[test]
fn a_new_face_the_second_merged_into_is_new_with_both_lineages() {
    let (mut a, mut b) = (Changes::default(), Changes::default());
    made(&mut a, 10, &[1]);
    merge(&mut b, 10, &[2]);
    let c = composes(&a, &b, 4);
    assert_eq!(c.faces.removed, vec![f(2)]);
    assert_eq!(
        c.faces.origins(f(10)).unwrap().as_slice(),
        &[Origin::Face(f(1)), Origin::Face(f(2))]
    );
}

#[test]
fn what_one_edit_cannot_say_is_refused() {
    let (mut a, mut b) = (Changes::default(), Changes::default());
    made(&mut a, 10, &[1]);
    b.faces.split.push(Split {
        from: f(10),
        pieces: vec![f(10), f(12)],
    });
    assert_eq!(
        a.then(&b),
        Err(ComposeError::Split {
            entity: Entity::Face(f(10))
        })
    );
    let (mut a, mut b) = (Changes::default(), Changes::default());
    merge(&mut a, 1, &[2]);
    b.faces.split.push(Split {
        from: f(1),
        pieces: vec![f(1), f(12)],
    });
    assert!(matches!(a.then(&b), Err(ComposeError::Split { .. })));

    let (mut a, mut b) = (Changes::default(), Changes::default());
    for c in [&mut a, &mut b] {
        c.faces.coincident.push(crate::changes::Coincidence {
            operand: Operand::from_raw(1),
            entity: f(3),
            onto: f(0),
        });
    }
    assert_eq!(a.then(&b), Err(ComposeError::Operands));
    // The second edit's coincidence on what the first made.
    let (mut a, mut b) = (Changes::default(), Changes::default());
    made(&mut a, 10, &[1]);
    b.faces.coincident.push(crate::changes::Coincidence {
        operand: Operand::from_raw(1),
        entity: f(3),
        onto: f(10),
    });
    assert_eq!(
        a.then(&b),
        Err(ComposeError::Coincident {
            entity: Entity::Face(f(10))
        })
    );
}

#[test]
fn coincidences_follow_the_second_edits_merges() {
    let (mut a, mut b) = (Changes::default(), Changes::default());
    a.faces.coincident.push(crate::changes::Coincidence {
        operand: Operand::from_raw(1),
        entity: f(5),
        onto: f(2),
    });
    merge(&mut b, 0, &[2]);
    let c = composes(&a, &b, 6);
    assert_eq!(c.faces.coincident[0].onto, f(0));
    assert_eq!(c.faces.merged[0].absorbed, vec![f(2)]);
}

#[test]
fn nothing_then_anything_is_anything() {
    let mut b = Changes::default();
    made(&mut b, 10, &[1]);
    merge(&mut b, 0, &[2]);
    let none = Changes::default();
    assert_eq!(none.then(&b).unwrap(), b);
    assert_eq!(b.then(&none).unwrap(), b);
}
