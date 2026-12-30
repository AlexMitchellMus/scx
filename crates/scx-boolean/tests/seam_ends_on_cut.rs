// Written for solidcorex. Apache-2.0.
//! A post's seam ending on the smooth curve a cross cut leaves (row PF5460, a user's
//! `cylinder_intersect`): a cylinder of radius 10 and height 20 on +z, its seam made at an
//! angle, cut by a cylinder of radius 10 along +y through `(10, *, h)`. The two walls meet in
//! one smooth curve from the top cap down through `(10, 0, h - 10)` (the cutter's lowest
//! point) and back up to the top cap. Wherever the post's seam was made, the curve is one
//! edge (t2's ruling A, 12-18), the body Full clean under both proof settings, its volume the
//! integral below whatever the seam.
//!
//! **A scoop** (`h` 25, the cutter's axis above the post): the curve's angle about the post's
//! axis grows monotonically from the lowest point to the top, where it ends at
//! `+-acos(1 - sqrt(75) / 10)` (82.3 degrees). The seam goes on a ruling in the middle of the
//! curve's free angles (180 degrees from +x), not through the curve's end: that end is the
//! End of any round along the curve, which a seam there would crowd.
//!
//! **The user's cut** (`h` 15, the cutter's axis inside the post): the curve's angle peaks at
//! 90 degrees at `z = 15` and comes back to 82.3 degrees at the top, so the ruling through
//! either end meets the curve again at `z = 10`: no vertex takes the seam. It goes on a
//! ruling in the middle of the widest free gap of the curve's angles (90 to 270 degrees from
//! a seam made at +x): at 180 degrees, from `(-10, 0, 0)` to `(-10, 0, 20)`, the top rim's
//! arc split there. A seam made at 85 degrees crosses the curve twice (at `z` 10.916921 and
//! 19.083079): the Boolean leaves the curve in three pieces, joined into one with the seam
//! moved. At 90 degrees (`h` 20) the seam touches the curve's extremum.
//!
//! The volumes, `2000 pi` less the cut: for `x` in `[0, 10]`, the post's width
//! `2 sqrt(100 - x^2)` times the length of `[h - s, h + s]` within `[0, 20]`,
//! `s = sqrt(20 x - x^2)`, integrated (t2 12-18): 4379.621811887 (`h` 15), 5121.686078618
//! (`h` 20) and 5863.750345348 mm3 (`h` 25).
//!
//! A real corner at the seam (a V notch whose two faces meet there) keeps its vertex. So does a
//! seam on a smooth curve the input body came with, which is no section of the cut (#2478).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, Origin};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

const PROOFS: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// Runs `f` with a context under `proofs`.
fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The post, its seam toward `seam` (a unit vector in the xy plane).
fn post(seam: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    made::cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], seam),
        mm(10.0),
        mm(20.0),
        cx.doc,
    )
    .unwrap()
    .body
}

/// The scoop's cutter axis height.
const SCOOP: f64 = 25.0;

/// The user's cutter axis height.
const USER: f64 = 15.0;

/// The cutter along +y through `(10, *, h)`.
fn cutter(h: f64, cx: &mut Cx<'_>) -> Brep {
    made::cylinder(
        &frame([10.0, -15.0, h], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(10.0),
        mm(30.0),
        cx.doc,
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    boolean(a, b, op, cx).unwrap().body
}

/// The post cut across at `h`, its seam toward `seam`.
fn cut_post(seam: [f64; 3], h: f64, proofs: Proofs) -> Brep {
    with(proofs, |cx| {
        let p = post(seam, cx);
        let c = cutter(h, cx);
        op(&p, &c, BooleanOp::Subtract, cx)
    })
}

/// The cylinder faces about `axis` (unit).
fn walls(body: &Brep, axis: Vec3) -> Vec<FaceId> {
    body.faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => c.frame().z().as_vec().cross(axis).length() < 1e-12,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The edges between the post's wall and the cutter's.
fn cut_edges(body: &Brep) -> Vec<EdgeId> {
    let post = walls(body, Vec3::new(0.0, 0.0, 1.0));
    let cutter = walls(body, Vec3::new(0.0, 1.0, 0.0));
    body.edges()
        .filter(|e| {
            let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            on.iter().any(|f| post.contains(f)) && on.iter().any(|f| cutter.contains(f))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The edges ending at a vertex within `1e-9` of `p`.
fn edges_at(body: &Brep, p: Point3) -> usize {
    body.edges()
        .filter(|e| {
            e.ends()
                .iter()
                .any(|&v| (body.vertex(v).unwrap().point() - p).length() < 1e-9)
        })
        .count()
}

fn full(body: &Brep, proofs: Proofs) {
    let report = with(proofs, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    assert_eq!(report.class, Class::Solid, "{proofs:?}: {report:?}");
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{proofs:?}: {report:?}"
    );
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The seams tried: on the curve's lowest point (+x), opposite it, a quarter turn off (past
/// the curve's ends), and 30 degrees off (on the curve away from its lowest point).
///
/// A round along the scoop's curve is not tested here: scx refuses it at the curve's top
/// ends (`Crowded` on the end face) at radii 0.5, 1 and 2 wherever the seam is, before and
/// after the turn (handed back with row PF5460).
const SEAMS: [[f64; 3]; 4] = [
    [1.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.866_025_403_784_438_6, 0.5, 0.0],
];

/// The scoop's curve is one edge wherever the post's seam was made, under both proof
/// settings; the body is the same solid (four faces, Full clean, one volume).
#[test]
fn the_scoops_curve_is_one_edge_wherever_the_seam_is() {
    for proofs in PROOFS {
        let mut volumes = Vec::new();
        for seam in SEAMS {
            let body = cut_post(seam, SCOOP, proofs);
            assert_eq!(cut_edges(&body).len(), 1, "seam {seam:?} {proofs:?}");
            assert_eq!(
                edges_at(&body, Point3::new(10.0, 0.0, 15.0)),
                0,
                "seam {seam:?}"
            );
            assert_eq!(body.faces().count(), 4, "seam {seam:?} {proofs:?}");
            full(&body, proofs);
            volumes.push(volume(&body));
        }
        for v in &volumes {
            assert!(
                (v - volumes[0]).abs() <= 1e-9 * volumes[0],
                "{proofs:?}: {volumes:?}"
            );
        }
    }
}

/// A union with the scoop's cutter, in either order, leaves the curve one edge too (the
/// post's wall outside the cutter still wraps, its seam on the curve's lowest point).
#[test]
fn a_union_either_way_keeps_the_curve_one_edge() {
    for proofs in PROOFS {
        let [ab, ba] = with(proofs, |cx| {
            let p = post([1.0, 0.0, 0.0], cx);
            let c = cutter(SCOOP, cx);
            [
                op(&p, &c, BooleanOp::Union, cx),
                op(&c, &p, BooleanOp::Union, cx),
            ]
        });
        for (name, body) in [("post + cutter", &ab), ("cutter + post", &ba)] {
            let edges = cut_edges(body);
            assert_eq!(
                edges_at(body, Point3::new(10.0, 0.0, 15.0)),
                0,
                "{name} {proofs:?}: a vertex at the curve's lowest point, {} cut edges",
                edges.len()
            );
            full(body, proofs);
        }
        let (va, vb) = (volume(&ab), volume(&ba));
        assert!((va - vb).abs() <= 1e-9 * va, "{va} {vb}");
    }
}

/// A V notch whose apex line crosses the post's seam at `(10, 0, 5)`: the wall's two curves
/// there lie on the notch's two faces, a real corner of the body, and the seam's vertex stays
/// (the seam, the two curves and the apex line).
#[test]
fn a_real_corner_at_the_seam_keeps_its_vertex() {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    for proofs in PROOFS {
        let body = with(proofs, |cx| {
            let p = post([1.0, 0.0, 0.0], cx);
            // apex line y = 0, z = 5 for x in [5, 15]; the notch |y| <= z - 5
            let v = made::block(
                &frame([15.0, 0.0, 5.0], [0.0, s, s], [-1.0, 0.0, 0.0]),
                [mm(10.0), mm(30.0), mm(30.0)],
                cx.doc,
            )
            .unwrap()
            .body;
            op(&p, &v, BooleanOp::Subtract, cx)
        });
        assert_eq!(
            edges_at(&body, Point3::new(10.0, 0.0, 5.0)),
            4,
            "{proofs:?}"
        );
        full(&body, proofs);
    }
}

/// The seams made for the user's cut: those of [`SEAMS`], and at 85 degrees either way, and
/// at 90 degrees the other way.
fn user_seams() -> Vec<[f64; 3]> {
    let (s, c) = (
        scx_num::fmath::sin(85f64.to_radians()),
        scx_num::fmath::cos(85f64.to_radians()),
    );
    let mut seams = SEAMS.to_vec();
    seams.extend([[c, s, 0.0], [c, -s, 0.0], [0.0, -1.0, 0.0]]);
    seams
}

/// The vertices of `body` within `1e-9` of `p`.
fn has_vertex(body: &Brep, p: Point3) -> bool {
    body.vertices().any(|v| (v.point() - p).length() < 1e-9)
}

/// The user's cut: the curve is one edge wherever the seam was made (no vertex at the
/// curve's lowest point or where a seam made at 85 degrees crossed it), the body four faces,
/// Full clean and of the integral's volume under both proof settings. Made at +x, the seam
/// is the ruling at 180 degrees.
#[test]
fn the_users_cut_is_one_edge_wherever_the_seam_is() {
    let (s, c) = (
        scx_num::fmath::sin(85f64.to_radians()),
        scx_num::fmath::cos(85f64.to_radians()),
    );
    for proofs in PROOFS {
        for seam in user_seams() {
            let body = cut_post(seam, USER, proofs);
            assert_eq!(cut_edges(&body).len(), 1, "seam {seam:?} {proofs:?}");
            assert_eq!(body.faces().count(), 4, "seam {seam:?} {proofs:?}");
            for p in [
                Point3::new(10.0, 0.0, 5.0),
                Point3::new(
                    10.0 * c,
                    10.0 * s,
                    15.0 - (200.0 * c - 100.0 * c * c).sqrt(),
                ),
                Point3::new(
                    10.0 * c,
                    10.0 * s,
                    15.0 + (200.0 * c - 100.0 * c * c).sqrt(),
                ),
            ] {
                assert!(
                    !has_vertex(&body, p),
                    "seam {seam:?} {proofs:?}: a vertex at {p:?}"
                );
            }
            full(&body, proofs);
            let v = volume(&body);
            assert!(
                (v - 4_379.621_811_887).abs() <= 1e-9 * v,
                "seam {seam:?} {proofs:?}: {v}"
            );
        }
        let body = cut_post([1.0, 0.0, 0.0], USER, proofs);
        for p in [Point3::new(-10.0, 0.0, 0.0), Point3::new(-10.0, 0.0, 20.0)] {
            assert!(has_vertex(&body, p), "{proofs:?}: the seam's end {p:?}");
        }
        assert_eq!(body.vertices().count(), 4, "{proofs:?}");
        assert_eq!(body.edges().count(), 6, "{proofs:?}");
    }
}

/// The cut at the post's extremum (`h` 20) and the scoop (`h` 25) keep the integral's
/// volumes wherever the seam was made, the curve one edge.
#[test]
fn the_extremum_and_scoop_cuts_keep_their_volumes() {
    for proofs in PROOFS {
        for (h, want) in [(20.0, 5_121.686_078_618), (SCOOP, 5_863.750_345_348)] {
            for seam in SEAMS {
                let body = cut_post(seam, h, proofs);
                assert_eq!(cut_edges(&body).len(), 1, "h {h} seam {seam:?} {proofs:?}");
                full(&body, proofs);
                let v = volume(&body);
                assert!((v - want).abs() <= 1e-9 * v, "h {h} seam {seam:?}: {v}");
            }
        }
    }
}

/// The post's top rim, split where the user's cut moved the seam to, names the operand's rim
/// as its pieces' origin; a union with the cutter, in either order, leaves no vertex at the
/// curve's lowest point either.
#[test]
fn the_users_cut_records_the_rim_it_split() {
    for proofs in PROOFS {
        let done = with(proofs, |cx| {
            let p = post([1.0, 0.0, 0.0], cx);
            let c = cutter(USER, cx);
            boolean(&p, &c, BooleanOp::Subtract, cx).unwrap()
        });
        let high = |b: &Brep, e: &scx_brep::Edge<'_>| {
            e.ends()
                .iter()
                .all(|&v| b.vertex(v).unwrap().point().z > 19.0)
        };
        let made = with(proofs, |cx| post([1.0, 0.0, 0.0], cx));
        let rim = made
            .edges()
            .find(|e| e.ends()[0] == e.ends()[1] && high(&made, e))
            .map(scx_brep::Edge::id)
            .unwrap();
        let arcs: Vec<EdgeId> = done
            .body
            .edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                ) && high(&done.body, e)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(arcs.len(), 2, "{proofs:?}: the top rim's two arcs");
        for a in arcs {
            let from_rim = a == rim
                || done
                    .changes
                    .edges
                    .created
                    .iter()
                    .any(|(e, o)| *e == a && o.as_slice().contains(&Origin::Edge(rim)));
            assert!(from_rim, "{proofs:?}: arc {a:?} not of the rim {rim:?}");
        }
        let [ab, ba] = with(proofs, |cx| {
            let p = post([1.0, 0.0, 0.0], cx);
            let c = cutter(USER, cx);
            [
                op(&p, &c, BooleanOp::Union, cx),
                op(&c, &p, BooleanOp::Union, cx),
            ]
        });
        for (name, body) in [("post + cutter", &ab), ("cutter + post", &ba)] {
            assert!(
                !has_vertex(body, Point3::new(10.0, 0.0, 5.0)),
                "{name} {proofs:?}"
            );
            full(body, proofs);
        }
        let (va, vb) = (volume(&ab), volume(&ba));
        assert!((va - vb).abs() <= 1e-9 * va, "{va} {vb}");
    }
}

/// A cylinder of radius `r` along +y through `(x, *, z)`, longer than any post here is wide.
fn across(x: f64, z: f64, r: f64, cx: &mut Cx<'_>) -> Brep {
    made::cylinder(
        &frame([x, -20.0, z], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(r),
        mm(40.0),
        cx.doc,
    )
    .unwrap()
    .body
}

/// The block from the corner `lo`, of the sizes `size`.
fn slab(lo: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    made::block(&at, size.map(mm), cx.doc).unwrap().body
}

/// The lowest point of the curve [`worn`]'s second cut leaves, on the post's seam.
const WORN: Point3 = Point3::new(10.0, 0.0, 11.0);

/// The post cut across twice, from -x and then from +x, each cut past the middle: the two curves
/// meet in corners and nothing is left of the top cap. The second curve is smooth and its lowest
/// point is on the seam, but it ends on no cap, so the seam stays there: a body that comes with a
/// seam's vertex between two pieces of one smooth curve.
fn worn(cx: &mut Cx<'_>) -> Brep {
    let p = post([1.0, 0.0, 0.0], cx);
    let [left, right] = [-10.0, 10.0].map(|x| across(x, 25.0, 14.0, cx));
    let once = op(&p, &left, BooleanOp::Subtract, cx);
    op(&once, &right, BooleanOp::Subtract, cx)
}

/// A vertex the seam has on a smooth curve of the input body stays, whatever is cut elsewhere: the
/// curve is no section of this cut. So does it where the cut gives the curve the plane cap it
/// lacked, which is all that kept the seam there before.
#[test]
fn a_seam_vertex_of_the_input_stays() {
    for proofs in PROOFS {
        with(proofs, |cx| {
            let body = worn(cx);
            assert_eq!(edges_at(&body, WORN), 3, "{proofs:?}: the input");
            let notch = slab([-11.0, -1.0, 2.0], [2.0, 2.0, 2.0], cx);
            let top = slab([-20.0, -20.0, 14.0], [40.0, 40.0, 16.0], cx);
            for (name, tool) in [("notch", &notch), ("top", &top)] {
                let done = op(&body, tool, BooleanOp::Subtract, cx);
                assert_eq!(edges_at(&done, WORN), 3, "{name} {proofs:?}");
                full(&done, proofs);
            }
        });
    }
}

/// Faces of both bodies that coincide: the tool's wall is the worn post's own second cut, so no new
/// curve is made on it and the seam's vertex stays, also where the tool gives the curve a plane cap.
/// A tool whose wall coincides with the post's makes no curve on that wall either.
#[test]
fn a_seam_on_a_curve_where_the_bodies_coincide_stays() {
    for proofs in PROOFS {
        with(proofs, |cx| {
            let body = worn(cx);
            let again = across(10.0, 25.0, 14.0, cx);
            let top = slab([-20.0, -20.0, 14.0], [60.0, 40.0, 31.0], cx);
            let capped = op(&again, &top, BooleanOp::Union, cx);
            for (name, tool) in [("again", &again), ("capped", &capped)] {
                let done = op(&body, tool, BooleanOp::Subtract, cx);
                assert_eq!(edges_at(&done, WORN), 3, "{name} {proofs:?}");
                full(&done, proofs);
            }
        });
    }
}

/// A stepped shaft, radius 10 to `z` 20 and radius 4 to `z` 40, its two seams at +x, each on the
/// lowest point of its own cut's curve. The step's plane is beside both walls: the first turn
/// splits its rim. Both walls are turned by the one cut that made both curves, as they are cut one
/// after the other, and each curve is one edge.
#[test]
fn a_wall_is_turned_after_its_neighbour() {
    let lows = [
        Point3::new(10.0, 0.0, 20.0 - 75f64.sqrt()),
        Point3::new(4.0, 0.0, 37.0),
    ];
    for proofs in PROOFS {
        with(proofs, |cx| {
            let wide = post([1.0, 0.0, 0.0], cx);
            let thin = made::cylinder(
                &frame([0.0, 0.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                mm(4.0),
                mm(20.0),
                cx.doc,
            )
            .unwrap()
            .body;
            let shaft = op(&wide, &thin, BooleanOp::Union, cx);
            let cuts = [across(15.0, 20.0, 10.0, cx), across(8.0, 40.0, 5.0, cx)];
            let both = op(&cuts[0], &cuts[1], BooleanOp::Union, cx);
            let at_once = op(&shaft, &both, BooleanOp::Subtract, cx);
            let first = op(&shaft, &cuts[0], BooleanOp::Subtract, cx);
            let in_turn = op(&first, &cuts[1], BooleanOp::Subtract, cx);
            for (name, body) in [("at once", &at_once), ("in turn", &in_turn)] {
                for low in lows {
                    assert_eq!(edges_at(body, low), 0, "{name} {proofs:?}: {low:?}");
                }
                assert_eq!(cut_edges(body).len(), 2, "{name} {proofs:?}");
                full(body, proofs);
            }
            let (a, b) = (volume(&at_once), volume(&in_turn));
            assert!((a - b).abs() <= 1e-9 * a, "{proofs:?}: {a} {b}");
        });
    }
}
