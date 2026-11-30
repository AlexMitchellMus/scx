// Written for solidcorex. Apache-2.0.
//! `check` never writes (research 74 §3.4, CF6). Each body is built twice, the same way: one
//! twin is checked under every scope and the other is not, and afterwards the two are the
//! same body to the bit (`Brep::same_content`, which compares every record by its bits), have
//! the same content hash (and, under the scopes that read no face boundaries, the same debug form). A clone would
//! share its records with the original and prove nothing, so the twin is rebuilt.
//!
//! The bodies are the testkit's: every valid generator at two seeds and two sizes, the loose
//! variants, two bodies that touch at a corner (a pinch), a block with an edge moved off its
//! face (a body with a finding), and every part of every step-4 recipe the constructors build.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeShape, FaceId};
use scx_check::{Findings, Scope, check};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_testkit::bodies::made::part;
use scx_testkit::bodies::{Kind, corner_touch, generate, loose};
use scx_testkit::recipe;

const SCOPES: [Scope; 3] = [Scope::Import, Scope::Stitched, Scope::Full];

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn run(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(b, &mut cx, scope).unwrap()
}

/// Checks one twin under every scope, twice each, and compares it with the untouched other.
fn never_writes(what: &str, build: impl Fn() -> Brep) {
    let (touched, untouched) = (build(), build());
    assert!(touched.same_content(&untouched), "{what}: twins differ");
    // The debug form lists every record and the lazy caches (`OnceLock` cells) too. `Full` fills
    // the boundary cache of a face it reads, so only the cheaper scopes leave the debug form
    // itself as it was; every scope leaves the content as it was (`same_content`, hash).
    let before = format!("{touched:?}");
    for scope in SCOPES {
        let first = run(&touched, scope);
        let second = run(&touched, scope);
        assert_eq!(first, second, "{what} {scope:?}: findings changed");
        assert!(
            touched.same_content(&untouched),
            "{what} {scope:?}: same_content"
        );
        if scope != Scope::Full {
            assert_eq!(
                format!("{touched:?}"),
                before,
                "{what} {scope:?}: debug form"
            );
        }
    }
    assert_eq!(
        touched.content_hash(),
        untouched.content_hash(),
        "{what}: hash"
    );
}

#[test]
fn check_leaves_every_valid_generator_as_it_was() {
    for k in Kind::ALL {
        for seed in 0..2 {
            for size in [1, 3] {
                never_writes(&format!("{} {seed} {size}", k.name()), || {
                    finish(generate(k, seed, size).unwrap().draft)
                });
            }
        }
    }
}

#[test]
fn check_leaves_loose_bodies_as_they_were() {
    for k in Kind::ALL {
        for offset in [1e-9, 1e-6] {
            never_writes(&format!("loose {} {offset}", k.name()), || {
                finish(loose(k, 1, 2, offset).unwrap())
            });
        }
    }
}

#[test]
fn check_leaves_a_pinched_body_as_it_was() {
    for one in [false, true] {
        never_writes(&format!("corner_touch {one}"), || {
            finish(corner_touch(2, one).unwrap())
        });
    }
}

/// A block with its first edge moved `delta` along its first face's normal, its ends and
/// uses given room so the body finishes: `check` has a gap to find.
fn off_face(delta: f64) -> Brep {
    let b = finish(generate(Kind::Block, 1, 1).unwrap().draft);
    let e = b.edges().next().unwrap();
    let u = e.uses().next().unwrap();
    let scx_brep::UseGeom::Pcurve { curve, interval } = u.geom() else {
        panic!("a block's use is a pcurve");
    };
    let uv = curve.point(0.5 * (interval.min() + interval.max()));
    let n = u
        .face()
        .surface()
        .normal(uv, [scx_nurbs::Approach::Above; 2])
        .unwrap()
        .as_vec();
    let id = e.id();
    let mut d = generate(Kind::Block, 1, 1).unwrap().draft;
    let rec = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(delta * 1.01 + 1e-12)).unwrap(),
        basis: Basis::Measured,
    }));
    let g = d.edge_mut(id).unwrap();
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        ..
    } = &mut g.shape
    else {
        panic!("a block's edge is a line");
    };
    *l = Line::new(l.origin() + n * delta, l.direction()).unwrap();
    let ends = g.ends;
    for v in ends {
        d.vertex_mut(v).unwrap().accuracy = rec.clone();
    }
    let faces: Vec<FaceId> = d.faces().map(|f| f.id()).collect();
    for f in faces {
        for lp in &mut d.face_mut(f).unwrap().loops {
            for u in &mut lp.uses {
                if u.edge == id {
                    u.bound = rec.clone();
                }
            }
        }
    }
    finish(d)
}

#[test]
fn check_leaves_a_body_with_a_finding_as_it_was() {
    for delta in [1e-3, 1e-6, 1e-9] {
        never_writes(&format!("off face {delta}"), || off_face(delta));
    }
    // The finding is there: this is not a clean body checked clean.
    let f = run(&off_face(1e-3), Scope::Full);
    assert!(!f.list.is_empty(), "{:?}", f.list);
}

#[test]
fn check_leaves_every_recipe_part_as_it_was() {
    let doc = Document::default();
    let mut built = 0;
    for r in recipe::all(doc.resolution().zone().mm()) {
        for (i, p) in r.parts().enumerate() {
            if part(p, &doc).is_err() {
                continue;
            }
            built += 1;
            never_writes(&format!("{} part {i}", r.name), || part(p, &doc).unwrap());
        }
    }
    assert!(built > 20, "{built}");
}
