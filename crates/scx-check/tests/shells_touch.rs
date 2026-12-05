// Written for solidcorex. Apache-2.0.
//! Shells that touch (PF1120): a void that meets its solid's skin at a point or along a curve,
//! with no vertex or edge of the two shells shared there, is [`Finding::ShellsTouch`] under
//! [`Scope::Full`]. The recipe is the testkit cavity (the box `[0, 3]^3`, the void `[1, 2]^3`)
//! with its void turned and moved until a corner or an edge of it lies on the box's top face,
//! inside it.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::{Finding, Findings, Scope};
use scx_curve::ParamShift;
use scx_num::budget::Stop;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::UvMap;
use scx_testkit::bodies::{Kind, generate};

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

/// The cavity with its void moved by `map`, and the void's faces.
fn moved_void(
    map: impl Fn(&BTreeSet<VertexId>, &[(VertexId, Point3)]) -> Affine,
) -> (Brep, BTreeSet<FaceId>) {
    let mut d = generate(Kind::Cavity, 0, 1).unwrap().draft;
    let points: Vec<(VertexId, Point3)> = d.vertices().map(|v| (v.id(), v.point())).collect();
    let inside = |p: Point3| [p.x, p.y, p.z].iter().all(|&c| c > 0.25 && c < 2.75);
    let inner_v: BTreeSet<VertexId> = points
        .iter()
        .filter(|(_, p)| inside(*p))
        .map(|(v, _)| *v)
        .collect();
    assert_eq!(inner_v.len(), 8);
    let inner_e: BTreeSet<EdgeId> = d
        .edges()
        .filter(|e| e.ends().iter().all(|v| inner_v.contains(v)))
        .map(|e| e.id())
        .collect();
    let inner_f: BTreeSet<FaceId> = d
        .faces()
        .filter(|f| {
            f.record()
                .loops
                .iter()
                .all(|lp| lp.uses.iter().all(|u| inner_e.contains(&u.edge)))
        })
        .map(|f| f.id())
        .collect();
    assert_eq!(inner_f.len(), 6);
    let map = map(&inner_v, &points);
    for (v, p) in &points {
        if inner_v.contains(v) {
            d.vertex_mut(*v).unwrap().point = map.apply(*p);
        }
    }
    for e in &inner_e {
        let g = d.edge_mut(*e).unwrap();
        let EdgeShape::Curve { curve, .. } = &mut g.shape else {
            panic!("a cavity's edge is a curve");
        };
        let (moved, shift) = curve.transformed(&map).unwrap();
        assert_eq!(shift, ParamShift::NONE);
        *curve = moved;
    }
    for f in &inner_f {
        let rec = d.face_mut(*f).unwrap();
        let (moved, uv) = rec.surface.transformed(&map).unwrap();
        assert_eq!(uv, UvMap::IDENTITY);
        rec.surface = moved;
    }
    let b = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (b, inner_f)
}

/// `turn` about the void's centre, then up until its highest point is at `top`.
fn raised(turn: Affine, top: f64) -> (Brep, BTreeSet<FaceId>) {
    moved_void(|inner, points| {
        let high = inner
            .iter()
            .map(|v| turn.apply(points.iter().find(|(w, _)| w == v).unwrap().1).z)
            .fold(f64::NEG_INFINITY, f64::max);
        Affine::translation(Vec3::new(0.0, 0.0, top - high)) * turn
    })
}

fn centre() -> Point3 {
    Point3::new(1.5, 1.5, 1.5)
}

/// A corner up: the void's diagonal (1, 1, 1) turned onto z.
fn corner_up() -> Affine {
    let axis = Vec3::new(1.0, -1.0, 0.0);
    let angle = scx_num::fmath::acos(1.0 / 3.0f64.sqrt());
    Affine::rotation(centre(), axis, angle).unwrap()
}

/// An edge up: turned 45 degrees about x.
fn edge_up() -> Affine {
    Affine::rotation(
        centre(),
        Vec3::new(1.0, 0.0, 0.0),
        core::f64::consts::FRAC_PI_4,
    )
    .unwrap()
}

/// The touches found under [`Scope::Full`]: each pair (lower id first) with its witness.
fn touches(f: &Findings) -> Vec<(FaceId, FaceId, Point3)> {
    f.list
        .iter()
        .filter_map(|x| match x {
            Finding::ShellsTouch { a, b, witness, .. } => Some((*a, *b, *witness)),
            _ => None,
        })
        .collect()
}

/// The box's top face (z = 3).
fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| f.bounding_box().unwrap().min().z > 2.99)
        .unwrap()
        .id()
}

#[test]
fn a_void_corner_on_the_skin_touches_it_at_a_point() {
    // The corner at (1.5, 1.5, 3), inside the top face, on it and 1e-7 below (within the
    // allowance): the top meets the corner's three faces there and nowhere else.
    for at in [3.0, 3.0 - 1e-7] {
        let (b, void) = raised(corner_up(), at);
        let f = found(&b, Scope::Full);
        let t = top(&b);
        let got = touches(&f);
        assert_eq!(got.len(), 3, "{:?} {:?}", f.list, f.undecided);
        assert_eq!(f.list.len(), 3, "{:?}", f.list);
        assert!(f.undecided.is_empty(), "{:?}", f.undecided);
        for (a, c, w) in got {
            assert!(a == t || c == t, "{a:?} {c:?}");
            assert!(void.contains(&if a == t { c } else { a }));
            assert!((w - Point3::new(1.5, 1.5, 3.0)).length() < 1e-6, "{w:?}");
        }
        for scope in [Scope::Import, Scope::Stitched] {
            assert!(found(&b, scope).is_clean(), "{scope:?}");
        }
    }
}

#[test]
fn a_void_edge_on_the_skin_touches_it_along_a_line() {
    // The edge y = 1.5, z = 3 for x in [1, 2]: the top meets the void's two faces along it
    // and its two end faces at its ends.
    let (b, void) = raised(edge_up(), 3.0);
    let f = found(&b, Scope::Full);
    let t = top(&b);
    let got = touches(&f);
    assert_eq!(got.len(), 4, "{:?} {:?}", f.list, f.undecided);
    assert!(f.undecided.is_empty(), "{:?}", f.undecided);
    for (a, c, w) in got {
        assert!(a == t || c == t, "{a:?} {c:?}");
        assert!(void.contains(&if a == t { c } else { a }));
        assert!(
            (w.y - 1.5).abs() < 1e-6 && (w.z - 3.0).abs() < 1e-6,
            "{w:?}"
        );
        assert!((1.0 - 1e-6..=2.0 + 1e-6).contains(&w.x), "{w:?}");
    }
}

#[test]
fn a_void_past_the_allowance_from_the_skin_is_clean_and_one_through_it_crosses() {
    // 3e-5 below (three allowances) and 0.1 below: clean. 1e-4 through: the crossings,
    // not touches.
    for turn in [corner_up(), edge_up()] {
        for at in [3.0 - 3e-5, 2.9] {
            let f = found(&raised(turn, at).0, Scope::Full);
            assert!(f.is_clean(), "{at}: {:?} {:?}", f.list, f.undecided);
        }
        let f = found(&raised(turn, 3.0 + 1e-4).0, Scope::Full);
        assert!(!f.list.is_empty());
        assert!(
            f.list
                .iter()
                .all(|x| matches!(x, Finding::FacesCross { .. })),
            "{:?}",
            f.list
        );
    }
}

#[test]
fn the_unmoved_cavity_is_clean() {
    let (b, _) = moved_void(|_, _| Affine::IDENTITY);
    assert!(found(&b, Scope::Full).is_clean());
}
