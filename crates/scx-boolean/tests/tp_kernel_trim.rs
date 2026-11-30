// Written for solidcorex. Apache-2.0.
//! The pin's kernel `surface_trim` cases (TP-kernel-b, 81 §42) that the cutters built so far
//! answer, judged against closed forms. The pin trims a sheet by a tool and keeps the side a
//! point picks; here the cut is made by `imprint_curves` (sketch curves already on the face)
//! or `split_faces` (a plane, or a sheet of several faces), and what is judged is the pieces:
//! their areas, which hang together, where they meet. Picking a side is the caller's own
//! step over those pieces.
//!
//! - two crossing lines make four squares, and a slit that ends inside bounds nothing;
//! - two parallel lines make three strips, each region's point inside its own strip;
//! - a bent two-face cutter divides a square 35 to 65, and a roof of two faces divides the
//!   four walls of a tube 215 to 185;
//! - a plane through a U-shaped sheet makes two pieces that stand apart and one that hangs
//!   together across the base;
//! - two crossing sheets divide each other into four equal pieces, and meet along one line;
//! - a sheet that stops short of another cuts nothing of it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{
    BooleanError, BooleanRefusal, Cut, CutRefusal, Imprinted, Tool, imprint_curves, split_faces,
};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn plane(o: [f64; 3], n: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

type Res = Result<Done<scx_boolean::NoItems>, BooleanError>;

fn cut(body: &Brep, faces: &[FaceId], tools: &[Tool<'_>]) -> Res {
    run(|cx| split_faces(body, faces, tools, cx))
}

fn area(b: &Brep, f: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(f).unwrap(),
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-6 * want.abs().max(1.0),
        "got {got}, want {want}"
    );
}

fn same(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "pieces {got:?}, want {want:?}");
    for (g, w) in got.iter().zip(want) {
        close(*g, *w);
    }
}

/// The pieces of `f` in the result: its split's pieces, or itself.
fn pieces(done: &Done<scx_boolean::NoItems>, f: FaceId) -> Vec<FaceId> {
    done.changes
        .faces
        .split_of(f)
        .map_or_else(|| vec![f], |s| s.pieces.clone())
}

/// The areas of `f`'s pieces, ascending.
fn piece_areas(done: &Done<scx_boolean::NoItems>, f: FaceId) -> Vec<f64> {
    let mut a: Vec<f64> = pieces(done, f)
        .into_iter()
        .map(|p| area(&done.body, p))
        .collect();
    a.sort_by(f64::total_cmp);
    a
}

/// The edges of face `f`.
fn edges_of(b: &Brep, f: FaceId) -> BTreeSet<EdgeId> {
    b.face(f)
        .unwrap()
        .loops()
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .collect()
}

/// The vertices of face `f`, as points rounded to a thousandth.
fn corners_of(b: &Brep, f: FaceId) -> BTreeSet<[i64; 3]> {
    b.face(f)
        .unwrap()
        .loops()
        .flat_map(|l| {
            l.uses()
                .map(|u| {
                    let p = u.start().point();
                    [p.x, p.y, p.z].map(|c| (c * 1000.0).round() as i64)
                })
                .collect::<Vec<_>>()
        })
        .collect()
}

/// A sheet of planar polygons, each listed anticlockwise about its normal; corners at the
/// same point are one vertex and sides between the same corners one edge.
fn sheet(polys: &[(&[[f64; 3]], [f64; 3])], doc: Document) -> (Brep, Vec<FaceId>) {
    let mut draft = Draft::new();
    let mut vertices: BTreeMap<[u64; 3], VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<([u64; 3], [u64; 3]), EdgeId> = BTreeMap::new();
    let key = |p: [f64; 3]| p.map(f64::to_bits);
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let mut faces = Vec::new();
    for &(corners, n) in polys {
        let mut uses = Vec::new();
        for i in 0..corners.len() {
            let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
            for c in [p, q] {
                if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(key(c)) {
                    let v = draft
                        .add_vertex(VertexRecord::new(Point3::new(c[0], c[1], c[2])))
                        .unwrap();
                    slot.insert(v);
                }
            }
            if let Some(&e) = edges.get(&(key(q), key(p))) {
                uses.push((e, Sense::Reversed));
                continue;
            }
            let (a, b) = (Point3::new(p[0], p[1], p[2]), Point3::new(q[0], q[1], q[2]));
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(a, b - a).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let e = draft
                .add_edge(EdgeGeom::new(shape, [vertices[&key(p)], vertices[&key(q)]]))
                .unwrap();
            edges.insert((key(p), key(q)), e);
            uses.push((e, Sense::Forward));
        }
        let surface = plane(corners[0], n);
        let loops = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        let f = draft
            .add_face(FaceRecord::new(surface, [outside, outside], loops))
            .unwrap();
        faces.push(f);
    }
    let (body, _) = draft.finish(&doc).unwrap();
    (body, faces)
}

fn line(a: [f64; 3], b: [f64; 3]) -> Curve {
    Curve::Line(
        Line::through(Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2])).unwrap(),
    )
}

fn square(side: f64, doc: Document) -> (Brep, FaceId) {
    let c = [
        [0.0, 0.0, 0.0],
        [side, 0.0, 0.0],
        [side, side, 0.0],
        [0.0, side, 0.0],
    ];
    let (b, f) = sheet(&[(&c, [0.0, 0.0, 1.0])], doc);
    (b, f[0])
}

fn imprint(b: &Brep, f: FaceId, cuts: &[Cut]) -> Result<Imprinted, BooleanError> {
    run(|cx| imprint_curves(b, f, cuts, cx))
}

fn region_areas(r: &Imprinted) -> Vec<f64> {
    let mut v: Vec<f64> = r
        .regions
        .iter()
        .map(|g| area(&r.done.body, g.face))
        .collect();
    v.sort_by(f64::total_cmp);
    v
}

/// Two lines crossing a 20 x 20 sheet at x = 10 and y = 10 cut it into four squares of 100,
/// each region's point inside its own square. A segment that ends inside one square and meets
/// nothing bounds nothing, so the cut is refused (the pin: "doesn't divide the surface").
#[test]
fn two_crossing_lines_cut_a_sheet_into_four_equal_squares() {
    let (body, f) = square(20.0, Document::default());
    let cuts = [
        Cut::whole(line([10.0, 0.0, 0.0], [10.0, 1.0, 0.0])),
        Cut::whole(line([0.0, 10.0, 0.0], [1.0, 10.0, 0.0])),
    ];
    let r = imprint(&body, f, &cuts).unwrap();
    same(&region_areas(&r), &[100.0; 4]);
    let quadrants: BTreeSet<(bool, bool)> = r
        .regions
        .iter()
        .map(|g| {
            assert!((g.inside.x - 10.0).abs() > 1.0 && (g.inside.y - 10.0).abs() > 1.0);
            (g.inside.x > 10.0, g.inside.y > 10.0)
        })
        .collect();
    assert_eq!(quadrants.len(), 4, "one region in each quadrant");
    // Each region's point is inside the region it names.
    for g in &r.regions {
        let q = (g.inside.x > 10.0, g.inside.y > 10.0);
        let corners = corners_of(&r.done.body, g.face);
        let (cx, cy) = (if q.0 { 20_000 } else { 0 }, if q.1 { 20_000 } else { 0 });
        assert!(corners.contains(&[cx, cy, 0]), "{q:?} {corners:?}");
        assert!(corners.contains(&[10_000, 10_000, 0]));
    }
    // The sheet is still one sheet, its area unchanged.
    let total: f64 = region_areas(&r).iter().sum();
    close(total, 400.0);

    let mut with_slit = cuts.to_vec();
    with_slit.push(Cut::over(
        line([2.0, 3.0, 0.0], [3.0, 3.0, 0.0]),
        Extent1d::new(0.0, 2.0).unwrap(),
    ));
    assert_eq!(
        imprint(&body, f, &with_slit).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Dangles(2)))
    );
}

/// Lines x = 3 and x = 7 across a 10 x 10 sheet make strips of 30, 40 and 30. The region
/// that holds (5, 5) is the middle one; the two that hold (1, 5) and (9, 5) are the outer
/// strips, 60 between them.
#[test]
fn two_parallel_lines_cut_a_sheet_into_three_strips() {
    let (body, f) = square(10.0, Document::default());
    let cuts = [
        Cut::whole(line([3.0, 0.0, 0.0], [3.0, 1.0, 0.0])),
        Cut::whole(line([7.0, 0.0, 0.0], [7.0, 1.0, 0.0])),
    ];
    let r = imprint(&body, f, &cuts).unwrap();
    same(&region_areas(&r), &[30.0, 30.0, 40.0]);
    let nearest = |x: f64, y: f64| {
        r.regions
            .iter()
            .min_by(|a, b| {
                let d = |p: Point3| (p.x - x) * (p.x - x) + (p.y - y) * (p.y - y);
                d(a.inside).total_cmp(&d(b.inside))
            })
            .unwrap()
            .face
    };
    close(area(&r.done.body, nearest(5.0, 5.0)), 40.0);
    let (a, b) = (nearest(1.0, 5.0), nearest(9.0, 5.0));
    assert_ne!(a, b);
    close(area(&r.done.body, a) + area(&r.done.body, b), 60.0);
}

/// A 10 x 10 sheet cut by a bent cutter, a face along y = 3 for x -5 to 5 and a face that runs
/// on from (5, 3) to (15, 7). Below the cutter the area is 5 * 3 for the first half and the
/// trapezoid under the slope for the second, 5 * (3 + 5) / 2: 35. The rest is 65.
#[test]
fn a_bent_cutter_of_two_faces_divides_a_square_35_to_65() {
    let doc = Document::default();
    let (body, f) = square(10.0, doc);
    let a = [
        [-5.0, 3.0, -5.0],
        [5.0, 3.0, -5.0],
        [5.0, 3.0, 5.0],
        [-5.0, 3.0, 5.0],
    ];
    let b = [
        [5.0, 3.0, -5.0],
        [15.0, 7.0, -5.0],
        [15.0, 7.0, 5.0],
        [5.0, 3.0, 5.0],
    ];
    let (cutter, cf) = sheet(&[(&a, [0.0, -1.0, 0.0]), (&b, [4.0, -10.0, 0.0])], doc);
    let tool = Tool::Sheet {
        sheet: &cutter,
        facing: cf[0],
    };
    let done = cut(&body, &[f], &[tool]).unwrap();
    same(&piece_areas(&done, f), &[35.0, 65.0]);

    // The other way round: a 30 x 30 sheet across at z = 0 cuts the cutter in halves. The
    // flat face (10 wide, 10 tall) is halved, 50 and 50; the sloped one (sqrt(116) wide) in
    // halves of 5 sqrt(116); the cutter's faces keep joining along the edge x = 5, y = 3.
    let c = [
        [-10.0, -10.0, 0.0],
        [20.0, -10.0, 0.0],
        [20.0, 20.0, 0.0],
        [-10.0, 20.0, 0.0],
    ];
    let (across, xf) = sheet(&[(&c, [0.0, 0.0, 1.0])], doc);
    let tool = Tool::Sheet {
        sheet: &across,
        facing: xf[0],
    };
    let done = cut(&cutter, &cf, &[tool]).unwrap();
    same(&piece_areas(&done, cf[0]), &[50.0, 50.0]);
    let half = 5.0 * 116.0_f64.sqrt();
    same(&piece_areas(&done, cf[1]), &[half, half]);
}

/// A wall turned over (its surface's normal reversed) and cut by the plane x = 5 gives two
/// halves of 50 that face the way the turned wall did, not the way the wall did.
#[test]
fn a_turned_wall_keeps_its_way_round_when_cut() {
    let doc = Document::default();
    let wall = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [0.0, 0.0, 10.0],
    ];
    let turned = [wall[3], wall[2], wall[1], wall[0]];
    let cutter = plane([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    for (corners, n) in [(wall, [0.0, -1.0, 0.0]), (turned, [0.0, 1.0, 0.0])] {
        let (body, f) = sheet(&[(&corners, n)], doc);
        let done = cut(&body, &f, &[Tool::Surface(&cutter)]).unwrap();
        same(&piece_areas(&done, f[0]), &[50.0, 50.0]);
        for p in pieces(&done, f[0]) {
            let Surface::Plane(pl) = done.body.face(p).unwrap().surface() else {
                panic!("a plane");
            };
            let z = pl.frame().z();
            assert!(
                (z.y - n[1]).abs() < 1e-12 && z.x.abs() < 1e-12,
                "{z:?} against {n:?}"
            );
        }
    }
}

/// The four walls of a 10 x 10 x 10 tube (no ends) and a roof of two faces across them: flat
/// at height 5 up to x = 5, then rising 0.2 per unit of x. The y walls are cut 52.5 and 47.5
/// (5 * 5 + 5 * (5 + 6) / 2 below), the wall x = 0 in 50 and 50, the wall x = 10 in 60 and 40
/// (height 6); below the roof that is 215 in all, above it 185.
#[test]
fn a_roof_of_two_faces_divides_the_walls_of_a_tube_215_to_185() {
    let doc = Document::default();
    let walls = [
        (
            [
                [0.0, 0.0, 0.0],
                [10.0, 0.0, 0.0],
                [10.0, 0.0, 10.0],
                [0.0, 0.0, 10.0],
            ],
            [0.0, -1.0, 0.0],
        ),
        (
            [
                [10.0, 0.0, 0.0],
                [10.0, 10.0, 0.0],
                [10.0, 10.0, 10.0],
                [10.0, 0.0, 10.0],
            ],
            [1.0, 0.0, 0.0],
        ),
        (
            [
                [10.0, 10.0, 0.0],
                [0.0, 10.0, 0.0],
                [0.0, 10.0, 10.0],
                [10.0, 10.0, 10.0],
            ],
            [0.0, 1.0, 0.0],
        ),
        (
            [
                [0.0, 10.0, 0.0],
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 10.0],
                [0.0, 10.0, 10.0],
            ],
            [-1.0, 0.0, 0.0],
        ),
    ];
    let polys: Vec<(&[[f64; 3]], [f64; 3])> = walls.iter().map(|(c, n)| (&c[..], *n)).collect();
    let (tube, wf) = sheet(&polys, doc);
    let a = [
        [-5.0, -1.0, 5.0],
        [5.0, -1.0, 5.0],
        [5.0, 11.0, 5.0],
        [-5.0, 11.0, 5.0],
    ];
    let b = [
        [5.0, -1.0, 5.0],
        [15.0, -1.0, 7.0],
        [15.0, 11.0, 7.0],
        [5.0, 11.0, 5.0],
    ];
    let (roof, rf) = sheet(&[(&a, [0.0, 0.0, 1.0]), (&b, [-24.0, 0.0, 120.0])], doc);
    let tool = Tool::Sheet {
        sheet: &roof,
        facing: rf[0],
    };
    let done = cut(&tube, &wf, &[tool]).unwrap();
    same(&piece_areas(&done, wf[0]), &[47.5, 52.5]);
    same(&piece_areas(&done, wf[1]), &[40.0, 60.0]);
    same(&piece_areas(&done, wf[2]), &[47.5, 52.5]);
    same(&piece_areas(&done, wf[3]), &[50.0, 50.0]);
    let below: f64 = [52.5, 60.0, 52.5, 50.0].iter().sum();
    close(below, 215.0);
    let all: f64 = wf.iter().flat_map(|&w| piece_areas(&done, w)).sum();
    close(all, 400.0);
}

/// A U of three faces (legs x = 0 and x = 10, the base along y = 0, each 10 deep in z) cut by
/// the plane y = 5. It meets the two legs only: each is cut in halves of 50, the base is not
/// touched. Below the plane the two lower halves hang together through the base (they share
/// an edge with it) for 200; the two upper halves stand apart, 50 each, sharing no edge.
#[test]
fn a_plane_through_a_u_sheet_leaves_two_pieces_apart_and_one_hung_together() {
    let doc = Document::default();
    let left = [
        [0.0, 10.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.0, 0.0, 10.0],
        [0.0, 10.0, 10.0],
    ];
    let base = [
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 0.0, 10.0],
        [0.0, 0.0, 10.0],
    ];
    let right = [
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [10.0, 10.0, 10.0],
        [10.0, 0.0, 10.0],
    ];
    let (u, f) = sheet(
        &[
            (&left, [-1.0, 0.0, 0.0]),
            (&base, [0.0, -1.0, 0.0]),
            (&right, [1.0, 0.0, 0.0]),
        ],
        doc,
    );
    let cutter = plane([0.0, 5.0, 0.0], [0.0, 1.0, 0.0]);
    let done = cut(&u, &f, &[Tool::Surface(&cutter)]).unwrap();
    same(&piece_areas(&done, f[0]), &[50.0, 50.0]);
    same(&piece_areas(&done, f[2]), &[50.0, 50.0]);
    same(&piece_areas(&done, f[1]), &[100.0]);
    // Which piece is below: its corners are all at y <= 5.
    let below = |p: FaceId| corners_of(&done.body, p).iter().all(|c| c[1] <= 5_000);
    let low: Vec<FaceId> = f
        .iter()
        .flat_map(|&g| pieces(&done, g))
        .filter(|&p| below(p))
        .collect();
    let high: Vec<FaceId> = f
        .iter()
        .flat_map(|&g| pieces(&done, g))
        .filter(|&p| !below(p))
        .collect();
    assert_eq!((low.len(), high.len()), (3, 2));
    close(low.iter().map(|&p| area(&done.body, p)).sum::<f64>(), 200.0);
    close(
        high.iter().map(|&p| area(&done.body, p)).sum::<f64>(),
        100.0,
    );
    // Hung together: connected through shared edges, the cut's own edges left out.
    let cut_edges: BTreeSet<EdgeId> = high
        .iter()
        .flat_map(|&p| edges_of(&done.body, p))
        .filter(|e| low.iter().any(|&q| edges_of(&done.body, q).contains(e)))
        .collect();
    assert_eq!(cut_edges.len(), 2, "one cut edge in each leg");
    let joined = |set: &[FaceId]| {
        let mut seen = BTreeSet::from([set[0]]);
        let mut grew = true;
        while grew {
            grew = false;
            for &p in set {
                if seen.contains(&p) {
                    continue;
                }
                let ep = edges_of(&done.body, p);
                if seen.iter().any(|&q| {
                    edges_of(&done.body, q)
                        .intersection(&ep)
                        .any(|e| !cut_edges.contains(e))
                }) {
                    seen.insert(p);
                    grew = true;
                }
            }
        }
        seen.len() == set.len()
    };
    assert!(joined(&low));
    assert!(!joined(&high));
}

/// Two 20 x 10 sheets crossing at right angles (z = 0 and x = 0, both y 0 to 10) cut each
/// other in halves of 100, four pieces in all. The halves that make the L (x > 0 and z > 0)
/// meet along the line x = z = 0, y 0 to 10: both have its two ends among their corners.
#[test]
fn two_crossing_sheets_cut_each_other_into_halves_that_meet_in_a_line() {
    let doc = Document::default();
    let flat = [
        [-10.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [-10.0, 10.0, 0.0],
    ];
    let upright = [
        [0.0, 0.0, -10.0],
        [0.0, 10.0, -10.0],
        [0.0, 10.0, 10.0],
        [0.0, 0.0, 10.0],
    ];
    let (a, af) = sheet(&[(&flat, [0.0, 0.0, 1.0])], doc);
    let (b, bf) = sheet(&[(&upright, [1.0, 0.0, 0.0])], doc);
    let by_b = cut(
        &a,
        &af,
        &[Tool::Sheet {
            sheet: &b,
            facing: bf[0],
        }],
    )
    .unwrap();
    let by_a = cut(
        &b,
        &bf,
        &[Tool::Sheet {
            sheet: &a,
            facing: af[0],
        }],
    )
    .unwrap();
    same(&piece_areas(&by_b, af[0]), &[100.0, 100.0]);
    same(&piece_areas(&by_a, bf[0]), &[100.0, 100.0]);
    let line = [[0, 0, 0], [0, 10_000, 0]];
    let half = |done: &Done<scx_boolean::NoItems>, f: FaceId, keep: &dyn Fn(&[i64; 3]) -> bool| {
        pieces(done, f)
            .into_iter()
            .find(|&p| corners_of(&done.body, p).iter().all(keep))
            .unwrap()
    };
    let right = half(&by_b, af[0], &|c| c[0] >= 0);
    let top = half(&by_a, bf[0], &|c| c[2] >= 0);
    for p in line {
        assert!(corners_of(&by_b.body, right).contains(&p));
        assert!(corners_of(&by_a.body, top).contains(&p));
    }
    close(area(&by_b.body, right) + area(&by_a.body, top), 200.0);
}

/// A sheet on x = 0 that starts at z = 3 stops 3 short of the sheet on z = 0: it meets
/// nothing of it, so the cut leaves that sheet as it was (the pin refuses until the short
/// sheet is extended, which is `extend`'s step, not the cut's).
#[test]
fn a_sheet_that_stops_short_of_another_cuts_nothing_of_it() {
    let doc = Document::default();
    let flat = [
        [-10.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [-10.0, 10.0, 0.0],
    ];
    let short = [
        [0.0, 0.0, 3.0],
        [0.0, 10.0, 3.0],
        [0.0, 10.0, 10.0],
        [0.0, 0.0, 10.0],
    ];
    let (a, af) = sheet(&[(&flat, [0.0, 0.0, 1.0])], doc);
    let (b, bf) = sheet(&[(&short, [1.0, 0.0, 0.0])], doc);
    let done = cut(
        &a,
        &af,
        &[Tool::Sheet {
            sheet: &b,
            facing: bf[0],
        }],
    )
    .unwrap();
    assert!(done.changes.faces.split_of(af[0]).is_none());
    assert_eq!(done.body.faces().len(), 1);
    close(area(&done.body, af[0]), 200.0);
}
