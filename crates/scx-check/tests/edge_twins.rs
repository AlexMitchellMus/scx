// Written for solidcorex. Apache-2.0.
//! Row `PF1801`: two edges with the same two vertices lying within coincidence of each other
//! ([`Finding::EdgesWithinCoincidence`]) and a closed surface with an odd Euler count
//! ([`Finding::OddEuler`], in `check` only). The truths are the
//! bodies' own records: a body of two blocks touching along an edge, the touch held by one
//! four-fin edge or by two copies of it, and the generated primitives.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Breach, Contacts, ContractError, Finding, Findings, Scope, contract};
use scx_num::budget::Stop;
use scx_testkit::bodies::{Kind, generate};

fn kind(k: Kind, seed: u64, size: usize) -> Brep {
    generate(k, seed, size)
        .unwrap()
        .draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn check(b: &Brep) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap()
}

fn proved(b: &Brep, contacts: Contacts) -> Result<(), ContractError> {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    contract(b, &mut cx, contacts).map(|_| ())
}

fn twins(f: &Findings) -> Vec<(EdgeId, EdgeId)> {
    f.list
        .iter()
        .filter_map(|x| match x {
            Finding::EdgesWithinCoincidence { a, b, .. } => Some((*a, *b)),
            _ => None,
        })
        .collect()
}

fn odd(f: &Findings) -> usize {
    f.list
        .iter()
        .filter(|x| matches!(x, Finding::OddEuler { .. }))
        .count()
}

/// `b` with its first four-fin edge split in two: the two fins round one block's solid
/// sector keep the edge, the other two take a copy of it. Each block then has its own copy,
/// both with the same two vertices and the same curve, and the new one's id.
fn split_touch(b: &Brep) -> (Brep, EdgeId, EdgeId) {
    let e = b.edges().find(|e| e.fins().len() == 4).unwrap().id();
    for first in [0, 1] {
        let mut d = b.edit();
        let fins = d.adjacency_mut(e).unwrap().fins.clone();
        let keep: Vec<_> = (0..2).map(|k| fins[(first + k) % 4]).collect();
        let take: Vec<_> = (2..4).map(|k| fins[(first + k) % 4]).collect();
        let geom = d.edge_mut(e).unwrap().clone();
        let copy = d.add_edge(geom).unwrap();
        d.adjacency_mut(e).unwrap().fins = keep;
        d.adjacency_mut(copy).unwrap().fins = take.clone();
        for fin in &take {
            let face = d.face_mut(fin.face).unwrap();
            for u in face.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                if u.edge == e && u.sense == fin.sense {
                    u.edge = copy;
                }
            }
        }
        if let Ok((split, _)) = d.finish(&Document::default()) {
            return (split, e, copy);
        }
    }
    panic!("no pairing of the four fins finishes");
}

/// Two blocks touching along an edge: held by one four-fin edge the body is clean of both
/// findings; held by two copies of the edge, one per block, the copies are found, the lower
/// id first, and the Euler count stays even (each block's surface is its own, the shared
/// vertices counted once per block by their links).
#[test]
fn two_copies_of_a_touching_edge_are_found() {
    for seed in 0..4 {
        let b = kind(Kind::Touching, seed, 1);
        let f = check(&b);
        assert!(twins(&f).is_empty(), "seed {seed}: {:?}", f.list);
        assert_eq!(odd(&f), 0, "seed {seed}");
        let (split, e, copy) = split_touch(&b);
        let f = check(&split);
        assert_eq!(twins(&f), vec![(e.min(copy), e.max(copy))], "seed {seed}");
        assert_eq!(odd(&f), 0, "seed {seed}: {:?}", f.list);
        // The contract reads records only for this: the split body has no radial edge, its
        // blocks meet at two vertices, which `Contacts::Radial` admits (BO7).
        assert_eq!(proved(&split, Contacts::Radial), Ok(()), "seed {seed}");
    }
}

/// Every generated primitive and solid, with seams, poles, apexes, holes and cavities, has
/// even Euler counts and no two edges within coincidence.
#[test]
fn primitives_have_even_euler_counts_and_no_twin_edges() {
    for k in [
        Kind::Block,
        Kind::Prism,
        Kind::Cylinder,
        Kind::Cone,
        Kind::Sphere,
        Kind::Torus,
        Kind::Holed,
        Kind::Cavity,
        Kind::Checker,
        Kind::QuadSheet,
        Kind::TriSheet,
    ] {
        for seed in 0..3 {
            for size in 1..=3 {
                let b = kind(k, seed, size);
                let f = check(&b);
                assert!(twins(&f).is_empty(), "{k:?} {seed} {size}: {:?}", f.list);
                assert_eq!(odd(&f), 0, "{k:?} {seed} {size}: {:?}", f.list);
            }
        }
    }
}

/// `PF1770`'s union as main built it before the fix (the lowered pair at 0.004, the small
/// block first, 12 faces, 30 edges and 19 vertices), as its record. Its two copies of the
/// edge from the merged corner (0.0098 off the small block's line, the copies' reach 0.0098)
/// are found: within the two reaches of each other, where under the wider reach alone the
/// end gap is the allowance and stays undecided. The corner they share is pinched (its link
/// in two pieces), which `check` names. Resolved at its four-fin edge and counted by links,
/// the surface's Euler count is even, and the contract under `Contacts::Radial` (which admits
/// a pinch, BO7) still proves it: the records alone are a surface touching itself, the twin
/// edges are what is wrong, and only the geometry tells them.
#[test]
fn the_pf1770_union_s_two_copies_of_an_edge_are_found() {
    let doc = Document::default();
    let b = scx_record::decode(
        include_bytes!("data/pf1770_small_first_0_004.scxr"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    assert_eq!(
        [b.faces().len(), b.edges().len(), b.vertices().len()],
        [12, 30, 19]
    );
    let f = check(&b);
    let found = twins(&f);
    assert_eq!(found.len(), 1, "{:?}", f.list);
    let (a, c) = found[0];
    let (ea, ec) = (b.edge(a).unwrap(), b.edge(c).unwrap());
    let ends = |e: scx_brep::Edge<'_>| {
        let [p, q] = e.ends();
        [p.min(q), p.max(q)]
    };
    assert_eq!(ends(ea), ends(ec));
    assert!(
        f.list
            .iter()
            .any(|x| matches!(x, Finding::VertexNotManifold { pieces: 2, .. }))
    );
    assert_eq!(odd(&f), 0);
    assert_eq!(proved(&b, Contacts::Radial), Ok(()));
    // It also has an edge of four fins (the blocks' coincident corner line), so the default
    // contract refuses it there; under `Radial` that edge is two copies of the surface, and
    // the surface, so resolved, is even.
    assert!(matches!(
        proved(&b, Contacts::Refused),
        Err(ContractError::Broken(Breach::NonManifoldEdge {
            fins: 4,
            ..
        }))
    ));
}
