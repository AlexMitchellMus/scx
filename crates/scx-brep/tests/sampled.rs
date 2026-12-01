// Written for solidcorex. Apache-2.0.
//! The Sampled tier's plumbing in the body layer (04 §1, 12-01; research 80 `UK1`): a
//! Sampled record is warned of by entity with its owed proof, is part of a face's content
//! (so a memo keyed by content replays it and never mixes it with a bound), and is carried
//! through a transform as Sampled, never turned into a bound. The producer here is test-only:
//! no code in the tree builds a Sampled record yet.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::{WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::{Kind, generate};

fn doc() -> Document {
    Document::default()
}

fn built() -> Brep {
    generate(Kind::Cylinder, 3, 3)
        .unwrap()
        .draft
        .finish(&doc())
        .unwrap()
        .0
}

fn rec(basis: Basis) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(2.0e-6)).unwrap(),
        basis,
    })
}

/// The test-only producer: the first face's use bounds recorded with `basis`, as a ported
/// method building that face would record them, and the first edge's accuracy too.
fn produced(b: &Brep, basis: Basis) -> (Brep, EdgeId) {
    let f = b.faces().next().unwrap().id();
    let e = b.edges().next().unwrap().id();
    let mut d = b.edit();
    for u in d
        .face_mut(f)
        .unwrap()
        .loops
        .iter_mut()
        .flat_map(|l| &mut l.uses)
    {
        u.bound = Some(rec(basis));
    }
    d.edge_mut(e).unwrap().accuracy = Some(rec(basis));
    (d.finish(&doc()).unwrap().0, e)
}

const RIB: Basis = Basis::Sampled {
    owed: Owed::RibTrace,
};

#[test]
fn a_sampled_result_warns_by_entity_naming_its_owed_proof() {
    let b = built();
    assert!(sampled_warnings(&b).is_empty());
    let (s, e) = produced(&b, RIB);
    let w = sampled_warnings(&s);
    assert!(!w.is_empty());
    assert!(w.iter().all(|w| w.kind
        == WarningKind::Sampled {
            owed: Owed::RibTrace
        }));
    assert!(w.iter().any(|w| w.entity == Entity::Edge(e)));
    assert!(w.windows(2).all(|p| p[0] < p[1]), "entity order, once each");
    // A Measured record is not warned of.
    assert!(sampled_warnings(&produced(&b, Basis::Measured).0).is_empty());
}

#[test]
fn a_sampled_record_is_part_of_the_content_a_cache_keys_on() {
    let b = built();
    let hash = |basis| {
        let (s, _) = produced(&b, basis);
        s.faces().next().unwrap().content_hash()
    };
    let rib = hash(RIB);
    assert_eq!(rib, hash(RIB), "the same Sampled record, the same key");
    assert_ne!(rib, hash(Basis::Measured));
    assert_ne!(
        rib,
        hash(Basis::Sampled {
            owed: Owed::RailsCross
        })
    );
}

#[test]
fn a_transform_carries_sampled_never_a_bound() {
    let (s, e) = produced(&built(), RIB);
    for a in [
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.2, 0.3, 1.0), 0.7).unwrap(),
        Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 2.0).unwrap(),
    ] {
        let mut d = s.edit();
        d.transform(&a, &doc()).unwrap();
        let t = d.finish(&doc()).unwrap().0;
        let r = t.edge(e).unwrap().accuracy().unwrap();
        assert_eq!(r.basis, RIB);
        assert!(
            sampled_warnings(&t)
                .iter()
                .any(|w| w.entity == Entity::Edge(e))
        );
    }
}
