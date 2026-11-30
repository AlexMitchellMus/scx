// Written for solidcorex. Apache-2.0.
//! Content identity (research 84 RB5): equal content gives an equal hash and
//! `same_content`; a one-ulp change in a surface, a pcurve or a tolerance gives
//! `same_content` false (orientation, which a finished body cannot flip alone, is in the
//! module's unit tests); the same history built twice gives the same hashes.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::{Brep, Document, Draft, UseGeom};
use scx_curve::{Curve2, Line2};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::{Kind, generate};

fn doc() -> Document {
    Document::default()
}

fn built(kind: Kind, size: usize) -> Brep {
    generate(kind, 7, size)
        .unwrap()
        .draft
        .finish(&doc())
        .unwrap()
        .0
}

/// The same history, run from nothing each time: a holed slab, then moved.
fn history() -> Brep {
    let mut d = built(Kind::Holed, 2).edit();
    let a = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.2, 0.3, 1.0), 0.7).unwrap();
    d.transform(&a, &doc()).unwrap();
    d.finish(&doc()).unwrap().0
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

/// `b` with its first face written by `edit` and finished: a one-ulp change passes the
/// checks. The face's id is kept.
fn with_face(b: &Brep, edit: impl FnOnce(&mut scx_brep::FaceRecord)) -> Brep {
    let f = b.faces().next().unwrap().id();
    let mut d: Draft = b.edit();
    edit(d.face_mut(f).unwrap());
    d.finish(&doc()).unwrap().0
}

/// Asserts the first faces and the bodies differ in content and hash.
fn differs(a: &Brep, b: &Brep) {
    let (f, g) = (a.faces().next().unwrap(), b.faces().next().unwrap());
    assert!(!f.same_content(g));
    assert_ne!(f.content_hash(), g.content_hash());
    assert!(!a.same_content(b));
    assert_ne!(a.content_hash(), b.content_hash());
}

fn bound(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    })
}

#[test]
fn equal_content_gives_an_equal_hash_and_same_content() {
    for kind in Kind::ALL {
        let (a, b) = (built(kind, 2), built(kind, 2));
        assert_eq!(a.content_hash(), b.content_hash(), "{}", kind.name());
        assert!(a.same_content(&b), "{}", kind.name());
        assert!(a.same_content(&a.clone()));
        for (f, g) in a.faces().zip(b.faces()) {
            assert_eq!(f.content_hash(), g.content_hash());
            assert!(f.same_content(g));
        }
        for (e, h) in a.edges().zip(b.edges()) {
            assert_eq!(e.content_hash(), h.content_hash());
            assert!(e.same_content(h));
        }
    }
}

#[test]
fn rebuilding_the_same_history_gives_the_same_hashes() {
    let (a, b) = (history(), history());
    let hashes = |b: &Brep| {
        b.faces()
            .map(scx_brep::Face::content_hash)
            .collect::<Vec<_>>()
    };
    assert_eq!(hashes(&a), hashes(&b));
    assert_eq!(a.content_hash(), b.content_hash());
    assert!(a.same_content(&b));
    let other = built(Kind::Holed, 2);
    assert!(!a.same_content(&other));
    assert_ne!(a.content_hash(), other.content_hash());
}

#[test]
fn a_one_ulp_surface_change_is_another_face() {
    let b = built(Kind::Block, 1);
    let c = with_face(&b, |r| {
        let Surface::Plane(p) = &r.surface else {
            panic!("a block face is a plane");
        };
        let f = p.frame();
        let o = f.origin();
        let moved = Frame::from_axes(Point3::new(next_up(o.x), o.y, o.z), *f.x(), *f.z());
        r.surface = Surface::Plane(Plane::new(moved.unwrap()));
    });
    differs(&b, &c);
}

#[test]
fn a_one_ulp_pcurve_change_is_another_face() {
    let b = built(Kind::Block, 1);
    let c = with_face(&b, |r| {
        let u = &mut r.loops[0].uses[0];
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            panic!("a block's use has a pcurve");
        };
        let Curve2::Line(l) = curve else {
            panic!("a block's pcurve is a line");
        };
        let o = l.origin();
        let line = Line2::new(Point2::new(o.x, next_up(o.y)), l.direction()).unwrap();
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: *interval,
        };
    });
    differs(&b, &c);
}

#[test]
fn a_one_ulp_tolerance_change_is_another_face_and_edge() {
    let b = built(Kind::Block, 1);
    let one = with_face(&b, |r| r.loops[0].uses[0].bound = Some(bound(1e-6)));
    let two = with_face(&b, |r| {
        r.loops[0].uses[0].bound = Some(bound(next_up(1e-6)));
    });
    differs(&b, &one);
    differs(&one, &two);

    let e = b.edges().next().unwrap().id();
    let edge = |mm| {
        let mut d = b.edit();
        d.edge_mut(e).unwrap().accuracy = Some(bound(mm));
        d.finish(&doc()).unwrap().0
    };
    let (x, y) = (edge(1e-6), edge(next_up(1e-6)));
    let (ex, ey) = (x.edge(e).unwrap(), y.edge(e).unwrap());
    assert!(!ex.same_content(ey) && !b.edge(e).unwrap().same_content(ex));
    assert_ne!(ex.content_hash(), ey.content_hash());
    assert!(!x.same_content(&y));
    assert!(ex.same_content(edge(1e-6).edge(e).unwrap()));
}

#[test]
fn ids_count_in_a_body_not_in_a_face() {
    let b = built(Kind::Block, 1);
    let v = b.vertices().next().unwrap().id();
    let mut d = b.edit();
    let p = d.vertex_mut(v).unwrap();
    p.point = Point3::new(next_up(p.point.x), p.point.y, p.point.z);
    let moved = d.finish(&doc()).unwrap().0;
    assert!(!b.same_content(&moved));
    assert_ne!(b.content_hash(), moved.content_hash());
    for (x, y) in b.faces().zip(moved.faces()) {
        assert!(x.same_content(y));
        assert_eq!(x.content_hash(), y.content_hash());
    }
}

#[test]
fn the_hash_is_the_same_on_every_target() {
    // Anchors the word layout and the fold (integer arithmetic on bits only). A change here
    // is a change of layout, made on purpose and noted.
    let b = built(Kind::Block, 1);
    assert_eq!(format!("{:016x}", b.content_hash()), "8b75f8c10804b553");
}
