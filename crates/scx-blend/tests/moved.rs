// Written for solidcorex. Apache-2.0.
//! A blend body moved many times: its faces' nets are mapped once by the product placement,
//! its edges step by step.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, UseGeom};
use scx_num::budget::Stop;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_record::Limits;
use scx_surface::{Definition, Surface};

/// A body with blend faces, as its record.
const BODY: &str = include_str!("../../scx-record/tests/data/blend_body_2.txt");

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), Limits::default()).unwrap()
}

fn blend_faces(b: &Brep) -> Vec<Surface> {
    let mut s: Vec<Surface> = b.faces().map(|f| f.surface().clone()).collect();
    s.retain(
        |s| matches!(s, Surface::Procedural(p) if matches!(p.definition(), Definition::Blend(_))),
    );
    s
}

/// The most a pcurve's lift on a blend face is from its edge, over samples of each use.
fn widest_gap(b: &Brep) -> f64 {
    let mut far: f64 = 0.0;
    for f in b.faces() {
        let s = f.surface();
        if !matches!(s, Surface::Procedural(_)) {
            continue;
        }
        for u in f.uses() {
            let (UseGeom::Pcurve { curve, interval }, EdgeShape::Curve { curve: edge, .. }) =
                (u.geom(), u.edge().shape())
            else {
                continue;
            };
            for i in 0..=64 {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                far = far.max(s.point(curve.point(t)).distance(edge.point(t)));
            }
        }
    }
    far
}

/// A blend body turned a hundred times keeps a net one map from the blend's while its edges
/// are mapped step by step: it still passes the body check, its edges lie as near its faces
/// as rounding leaves them, and it reads back as itself.
#[test]
fn a_blend_body_turned_a_hundred_times_is_still_valid() {
    let doc = Document::default();
    let mut body = read(BODY);
    let found = |b: &Brep| {
        let d = Document::with_resolution(b.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        let f = scx_check::check(b, &mut cx, scx_check::Scope::Import).unwrap();
        (format!("{:?}", f.list), format!("{:?}", f.undecided))
    };
    let before = found(&body);
    let gap = widest_gap(&body);
    let turn = Affine::rotation(
        Point3::new(3.0, -2.0, 1.5),
        Vec3::new(1.0, 2.0, -0.7),
        0.0371,
    )
    .unwrap();
    for _ in 0..100 {
        let mut d = body.edit();
        d.transform(&turn, &doc).unwrap();
        body = d.finish(&doc).unwrap().0;
    }
    assert_eq!(found(&body), before);
    let moved = widest_gap(&body);
    assert!(moved <= gap + 1e-12, "{moved:e} after {gap:e}");
    let text = scx_record::write_text(&body).unwrap();
    assert_eq!(blend_faces(&read(&text)), blend_faces(&body));
}
