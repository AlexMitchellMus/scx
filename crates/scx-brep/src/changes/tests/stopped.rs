// Written for solidcorex. Apache-2.0.
//! A finish ended by its stop at every place it looks at one, and how often that is.

use scx_num::budget::{Budget, Stop};

use super::{edit_of, strip};
use crate::paying::Purse;
use crate::*;

/// How often a finish of `d` looks at its stop: ended at each of them in turn it gives the draft back,
/// and that finishes as it would have.
fn looks(d: &Draft, label: &str) -> usize {
    let doc = Document::default();
    let (body, changes) = d.clone().finish(&doc).unwrap();
    for n in 0.. {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let purse = &mut Purse::new(&mut budget, &stop).stopped_after(n);
        match d.clone().finish_paid(&doc, purse) {
            Ok((b, c)) => {
                assert!(b.same_content(&body) && c == changes, "{label}");
                assert_eq!(purse.looks_left(), Some(0), "{label}");
                return n;
            }
            Err(e) => {
                let cause = &e.cause;
                assert!(
                    matches!(cause, FinishCause::Stopped(_)),
                    "{label} {n}: {cause:?}"
                );
                let (b, c) = e.draft.finish(&doc).unwrap();
                assert!(b.same_content(&body) && c == changes, "{label} {n}");
            }
        }
    }
    unreachable!("some number of looks is enough")
}

#[test]
fn a_stop_is_heard_wherever_it_is_set() {
    let new = |n| looks(&strip(n).draft, "new");
    let (few, many) = (new(4), new(16));
    // Each face more has three edges and two vertices more, and each record is one look at the least.
    assert!(many - few >= 12 * 6, "{few} {many}");

    let written = |n: usize| {
        let (mut s, _) = edit_of(n);
        for &f in &s.faces {
            let _ = s.draft.face_mut(f).unwrap();
        }
        // An edge taken out and made again: the shells are then read whole.
        s.draft.remove_face(s.faces[0]).unwrap();
        for e in [s.rungs[0], s.bottom[0], s.top[0]] {
            s.draft.remove_edge(e).unwrap();
        }
        for v in s.verts[0] {
            s.draft.remove_vertex(v).unwrap();
        }
        looks(&s.draft, "written")
    };
    let (few, many) = (written(4), written(16));
    assert!(many - few >= 12 * 4, "{few} {many}");
}

#[test]
fn a_stop_is_heard_among_deleted_slots() {
    let of = |skipped: u32| {
        let mut d = strip(2).draft;
        for kind in [EntityKind::Face, EntityKind::Edge, EntityKind::Vertex] {
            d.skip(kind, skipped).unwrap();
        }
        looks(&d, "skipped")
    };
    let (none, some) = (of(0), of(8 * 1024));
    // Faces, edges, fins and vertices, each gone through at least once.
    assert!(some - none >= 4 * 8, "{none} {some}");
}
