// Written for solidcorex. Apache-2.0.
//! The scoped contract (research 74 CF7): `contract_since` on edits of a proved body refuses
//! what the whole contract refuses when the edit touched the broken records, names the same
//! breach (every face of a primitive, or only a cavity's lining, set inside out), and
//! scopes only from a base the contract proved; `Brep::changed_since` lists the
//! records an edit wrote, and the proof a contract keeps is per body value.
//!
//! A defect in a record the edit left alone is not looked for by design: the unit test
//! `an_untouched_broken_record_is_not_read` in the crate shows it.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use std::collections::BTreeMap;

use scx_brep::{Brep, ContractProof, Document, Draft, FaceId, ShellRecord};
use scx_check::{Breach, Contacts, ContractError, contract, contract_since};
use scx_num::budget::Stop;
use scx_testkit::bodies::{Kind, generate};

fn run<T>(b: &Brep, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn full(b: &Brep) -> Result<(), ContractError> {
    run(b, |cx| contract(b, cx, Contacts::Refused)).map(|_| ())
}

fn scoped(b: &Brep, base: &Brep) -> Result<(), ContractError> {
    run(b, |cx| contract_since(b, base, cx, Contacts::Refused)).map(|_| ())
}

fn finish_in(d: Draft, doc: &Document) -> Option<Brep> {
    d.finish_unoriented(doc).ok().map(|x| x.0)
}

fn kind(k: Kind) -> Brep {
    finish_in(generate(k, 0, 1).unwrap().draft, &Document::default()).unwrap()
}

fn swapped(b: &Brep, faces: &[FaceId], doc: &Document) -> Option<Brep> {
    let mut d = b.edit();
    for &id in faces {
        d.face_mut(id).unwrap().sides.swap(0, 1);
    }
    finish_in(d, doc)
}

fn all_faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(|f| f.id()).collect()
}

/// An edit that sets faces inside out touches them, and the scoped contract refuses it as
/// the whole contract does, naming the same breach: every face of each primitive, and a
/// cavity's lining alone.
#[test]
fn a_broken_touched_record_is_caught() {
    let doc = Document::default();
    for k in [Kind::Block, Kind::Cylinder, Kind::Sphere, Kind::Cavity] {
        let base = kind(k);
        full(&base).unwrap();
        let b = swapped(&base, &all_faces(&base), &doc).unwrap();
        let (f, s) = (full(&b), scoped(&b, &base));
        assert!(f.is_err(), "{k:?}");
        assert_eq!(format!("{f:?}"), format!("{s:?}"), "{k:?}");
    }
    // Only the cavity's lining set inside out: the outer faces are untouched.
    let base = kind(Kind::Cavity);
    full(&base).unwrap();
    let void = base
        .regions()
        .find(|r| !r.is_solid() && !r.is_outside())
        .unwrap();
    let lining: Vec<FaceId> = void
        .shells()
        .flat_map(|s| s.faces().map(|(f, _)| f.id()).collect::<Vec<_>>())
        .collect();
    let b = swapped(&base, &lining, &doc).unwrap();
    let since = b.changed_since(&base).unwrap();
    assert!(
        since.faces.iter().all(|f| lining.contains(f)),
        "only the lining"
    );
    let shell = void.shells().next().unwrap().id();
    let s = scoped(&b, &base);
    assert_eq!(format!("{:?}", full(&b)), format!("{s:?}"));
    assert!(
        matches!(s, Err(ContractError::Broken(Breach::NotOutward { shell: x })) if x == shell),
        "{s:?}"
    );
}

/// Unchanged, the scoped contract passes what the contract passed; from a base never
/// proved it is the whole contract.
#[test]
fn an_unchanged_edit_passes_and_an_unproved_base_is_checked_whole() {
    let doc = Document::default();
    for k in [Kind::Block, Kind::Torus, Kind::Cavity] {
        let base = kind(k);
        let same = finish_in(base.edit(), &doc).unwrap();
        // Never proved: the whole contract runs, and refuses what it refuses.
        let inside_out = swapped(&same, &all_faces(&same), &doc).unwrap();
        assert!(scoped(&inside_out, &same).is_err(), "{k:?}");
        full(&base).unwrap();
        scoped(&same, &base).unwrap();
    }
}

/// `changed_since` lists exactly the faces an edit wrote, and nothing for an edit that
/// wrote nothing; the contract's proof is kept once per body value, shared by its clones, and a
/// finished edit starts without one.
#[test]
fn changes_and_the_proof_slot() {
    let doc = Document::default();
    let base = kind(Kind::Block);
    let same = finish_in(base.edit(), &doc).unwrap();
    assert!(same.changed_since(&base).unwrap().is_empty());
    let face = all_faces(&base)[2];
    let one = swapped(&base, &[face], &doc);
    if let Some(one) = one {
        let since = one.changed_since(&base).unwrap();
        assert_eq!(since.faces, vec![face]);
        assert!(since.edges.is_empty() && since.vertices.is_empty());
    }

    assert_eq!(base.contract_proof(), None);
    full(&base).unwrap();
    let kept = base.contract_proof().cloned().unwrap();
    assert_eq!(kept.contacts, Contacts::Refused);
    assert_eq!(kept.shells.len(), base.shells().count());
    assert!(kept.shells.values().all(|v| v.lo > 0.0 || v.hi < 0.0));
    let again = ContractProof::new(Contacts::Radial, BTreeMap::new());
    #[allow(clippy::disallowed_methods)] // The first proof stays: shown by keeping a second.
    let refused = base.keep_contract_proof(again.clone());
    assert_eq!(refused, Err(again));
    assert_eq!(
        base.clone().contract_proof(),
        Some(&kept),
        "clones share it"
    );
    assert_eq!(
        same.contract_proof(),
        None,
        "a finished edit starts without one"
    );
}

/// A shell and a region added and dropped again leave freed slots behind (as a Boolean does
/// with the second body's shells and regions), and `changed_since` still finds the shells and
/// regions the same, so the scoped contract reads no shell table (74 CF7b).
#[test]
fn freed_shell_and_region_slots_keep_the_tables_the_same() {
    let doc = Document::default();
    let base = kind(Kind::Cavity);
    full(&base).unwrap();
    let mut d = base.edit();
    let region = d.add_region(false).unwrap();
    let shell = d.add_shell(ShellRecord::new(region)).unwrap();
    d.remove_shell(shell).unwrap();
    d.remove_region(region).unwrap();
    let after = finish_in(d, &doc).unwrap();
    let since = after.changed_since(&base).unwrap();
    assert!(since.shells_same && since.regions_same, "{since:?}");
    scoped(&after, &base).unwrap();
}

/// A shell whose change from its prior certificate decides its sign owes nothing: the
/// whole-volume fallback (`Owed::ScxRetry`, PF1225) runs only where the change is refused or
/// leaves the sign open.
#[test]
fn a_decided_change_owes_no_retry() {
    let doc = Document::default();
    for k in [Kind::Block, Kind::Torus, Kind::Cavity] {
        let base = kind(k);
        full(&base).unwrap();
        let same = finish_in(base.edit(), &doc).unwrap();
        let owed = run(&same, |cx| {
            let mark = cx.scratch.owed_mark();
            contract_since(&same, &base, cx, Contacts::Refused).unwrap();
            cx.scratch.take_owed(mark)
        });
        assert!(owed.is_empty(), "{k:?}: {owed:?}");
    }
}
