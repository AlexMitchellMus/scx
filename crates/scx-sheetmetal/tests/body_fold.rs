// Written for solidcorex. Apache-2.0.
//! PF1903: flat regions folded into sheets ([`fold_region`]) and sewn ([`fold_sew`]), against
//! closed forms. The pin's `solidcore-ops/tests/develop.rs` strip is the fixture: a plane 30
//! long, a quarter bend of radius 5 and a plane 20 long, 20 wide, laid flat at depth 0.5.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::frame::{Frame, Sense};
use scx_num::motion2::Rigid2;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_sheetmetal::{
    AxisSide, FaceChart, FlatEdge, FoldError, FoldRefusal, Laid, flatten, flatten_faces,
    fold_point, fold_region, fold_sew, tangent_cylinder,
};
use scx_surface::{Cylinder, Plane, Surface};

/// The bend's neutral arc: `(R + depth) theta`.
const W: f64 = 5.5 * FRAC_PI_2;

fn region(corners: &[[f64; 2]]) -> Region {
    let n = corners.len();
    let segs = (0..n)
        .map(|i| Segment::Line {
            start: Point2::new(corners[i][0], corners[i][1]),
            end: Point2::new(corners[(i + 1) % n][0], corners[(i + 1) % n][1]),
        })
        .collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

fn rect(x0: f64, x1: f64) -> Region {
    region(&[[x0, 0.0], [x1, 0.0], [x1, 20.0], [x0, 20.0]])
}

fn frame(o: [f64; 3], x: [f64; 3], y: [f64; 3]) -> Frame {
    let (x, y) = (Vec3::new(x[0], x[1], x[2]), Vec3::new(y[0], y[1], y[2]));
    Frame::new(Point3::new(o[0], o[1], o[2]), x.cross(y), x).unwrap()
}

/// The pin's strip: the bend is `S = (5 sin a, 20 - v, 5 - 5 cos a)`, every natural normal on
/// one side.
fn strip() -> Vec<(Laid, Region)> {
    let piece = |surface, x0: f64| Laid {
        surface,
        depth: 0.5,
        placement: Rigid2::new(0.0, Vec2::new(x0, 0.0)).unwrap(),
        mirrored: false,
    };
    let plane = |o, x, y| Surface::Plane(Plane::new(frame(o, x, y)));
    let bend = Surface::Cylinder(
        Cylinder::new(
            frame([0.0, 20.0, 5.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    vec![
        (
            piece(
                plane([-30.0, 20.0, 0.0], [1.0, 0.0, 0.0], [0.0, -1.0, 0.0]),
                0.0,
            ),
            rect(0.0, 30.0),
        ),
        (piece(bend, 30.0), rect(30.0, 30.0 + W)),
        (
            piece(
                plane([5.0, 20.0, 5.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
                30.0 + W,
            ),
            rect(30.0 + W, 50.0 + W),
        ),
    ]
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn fold1(laid: &Laid, r: &Region, at: f64) -> Result<Brep, FoldError> {
    let doc = Document::default();
    fold_region(laid, r, at, 1e-6, &mut PlainCx::new().cx(&doc))
}

/// The signed area of a loop of lines (the shoelace over its ends).
fn area(edges: &[FlatEdge]) -> f64 {
    edges
        .iter()
        .map(|e| {
            let ([a, b], _) = e.ends().unwrap();
            0.5 * (a.x * b.y - b.x * a.y)
        })
        .sum()
}

/// Each piece folds to a one-face sheet of four edges and four corners; the bend laid flat
/// again at the depth it was laid at is its neutral rectangle `W x 20`; folded a depth 1 off
/// the surface, the bend is the coaxial cylinder of radius 6.
#[test]
fn a_flat_rectangle_folds_to_a_face_and_flattens_back() {
    for (laid, r) in strip() {
        let body = fold1(&laid, &r, 0.0).unwrap();
        assert_eq!(counts(&body), [1, 4, 4]);
    }
    let s = strip();
    let (laid, r) = &s[1];
    let body = fold1(laid, r, 0.0).unwrap();
    let face = body.faces().next().unwrap();
    assert!(matches!(face.surface(), Surface::Cylinder(c) if c.radius().mm() == 5.0));
    let flat = flatten(&body, face.id(), 0.5, 1e-6).unwrap();
    let got = area(&flat.flat.loops[0]).abs();
    let want = W * 20.0;
    assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
    let deep = fold1(laid, r, 1.0).unwrap();
    let face = deep.faces().next().unwrap();
    assert!(
        matches!(face.surface(), Surface::Cylinder(c) if (c.radius().mm() - 6.0).abs() <= 1e-12)
    );
}

/// The strip's three faces sew into one sheet: 12 edges less the 2 shared, 8 vertices, 8 open
/// edges; on the surface and a depth off it.
#[test]
fn folded_faces_sew_into_one_sheet() {
    let doc = Document::default();
    for at in [0.0, 1.0] {
        let sewn = fold_sew(&strip(), at, 1e-6, &mut PlainCx::new().cx(&doc)).unwrap();
        assert_eq!(counts(&sewn.done.body), [3, 10, 8], "at {at}");
        assert_eq!(sewn.open.len(), 8, "at {at}");
    }
    assert!(matches!(
        fold_sew(&[], 0.0, 1e-6, &mut PlainCx::new().cx(&doc)),
        Err(FoldError::NoPieces)
    ));
}

/// A slanted line across the bend folds to a helix: refused, naming the piece.
#[test]
fn a_slanted_edge_across_a_cylinder_is_refused() {
    let mut s = strip();
    s[1].1 = region(&[[30.0, 0.0], [30.0 + W, 0.0], [30.0, 20.0]]);
    let doc = Document::default();
    let err = fold_sew(&s, 0.0, 1e-6, &mut PlainCx::new().cx(&doc)).unwrap_err();
    let FoldError::Piece { piece: 1, why } = err else {
        panic!("{err:?}");
    };
    assert!(
        matches!(*why, FoldError::Fold(FoldRefusal::NoExactImage)),
        "{why:?}"
    );
}

/// The sewn strip unfolds to one rectangle 20 wide, its length the two planes and the bend's
/// arc at the neutral radius on the sheet's side (`5 + depth` along the bend's natural
/// normal): the faces lie edge to edge, neither overlapping nor parting.
#[test]
fn a_sewn_strip_unfolds_to_one_rectangle() {
    let doc = Document::default();
    let sewn = fold_sew(&strip(), 0.0, 1e-6, &mut PlainCx::new().cx(&doc)).unwrap();
    let body = &sewn.done.body;
    let ids: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let flats = flatten_faces(body, &ids, 0.5, 1e-6).unwrap();
    let bend = flats
        .iter()
        .find(|f| matches!(f.laid.surface, Surface::Cylinder(_)))
        .unwrap();
    let rho = 5.0 + bend.laid.depth;
    let length = 50.0 + rho * FRAC_PI_2;
    let total: f64 = flats.iter().map(|f| area(&f.flat.loops[0]).abs()).sum();
    assert!(
        (total - 20.0 * length).abs() <= 1e-9 * 20.0 * length,
        "{total} vs {}",
        20.0 * length
    );
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for e in flats.iter().flat_map(|f| f.flat.loops.iter().flatten()) {
        let ([a, b], _) = e.ends().unwrap();
        for p in [a, b] {
            lo = [lo[0].min(p.x), lo[1].min(p.y)];
            hi = [hi[0].max(p.x), hi[1].max(p.y)];
        }
    }
    let mut size = [hi[0] - lo[0], hi[1] - lo[1]];
    size.sort_by(f64::total_cmp);
    assert!(
        (size[0] - 20.0).abs() <= 1e-9 && (size[1] - length).abs() <= 1e-9,
        "{size:?} vs 20 x {length}"
    );
}

/// A bend up (its axis on the sheet's positive side, `(1, y, 2)`) off a plate in `z = 0`, laid
/// at depth 0.5: mirrored, at depth -0.5 along its outward normal; its end folds a quarter turn
/// up at the neutral radius 1.5, `(2.5, y, 2)`; folded at `-0.5` it is a one-face sheet, and
/// sewn to the plate at 0 the two share one edge: 2 faces, 7 edges, 6 vertices.
#[test]
fn a_bend_up_folds_and_sews_to_its_plate() {
    let plate = Laid {
        surface: Surface::Plane(Plane::new(Frame::WORLD)),
        depth: 0.5,
        placement: Rigid2::IDENTITY,
        mirrored: false,
    };
    let chart = FaceChart::of(&plate.surface, plate.depth).unwrap();
    let bend = tangent_cylinder(
        &chart,
        &Rigid2::IDENTITY,
        false,
        [Point2::new(1.0, 0.0), Point2::new(1.0, 2.0)],
        0.0,
        2.0,
        AxisSide::Plus,
    )
    .unwrap();
    assert!(bend.mirrored);
    assert_eq!(bend.depth, -0.5);
    let w = 1.0 + 1.5 * PI / 2.0;
    let bend_chart = FaceChart::of(&bend.surface, bend.depth).unwrap();
    let end = fold_point(
        &bend_chart,
        &bend.placement,
        true,
        Point2::new(w, 3.0),
        -0.5,
    )
    .unwrap();
    assert!(
        (end - Point3::new(2.5, 3.0, 2.0)).length() <= 1e-12,
        "{end:?}"
    );
    let poly = |x0: f64, x1: f64| region(&[[x0, 0.0], [x1, 0.0], [x1, 2.0], [x0, 2.0]]);
    let body = fold1(&bend, &poly(1.0, w), -0.5).unwrap();
    assert_eq!(counts(&body), [1, 4, 4]);
    let doc = Document::default();
    let sewn = fold_sew(
        &[(plate, poly(-1.0, 1.0)), (bend, poly(1.0, w))],
        0.0,
        1e-6,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert_eq!(counts(&sewn.done.body), [2, 7, 6]);
    assert_eq!(sewn.open.len(), 6);
}
