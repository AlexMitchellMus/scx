// Written for solidcorex. Apache-2.0.
//! `extend_sheet` (research 78 LO8): every truth re-derived in closed form. A plane's edge
//! moved out by `d` adds `L·d` to its area where its neighbours stand square to it; the
//! trapezoid's top meets its leaning sides at `x = 2 + 5/3` and `x = 4.5` (the pin's
//! `trim_extend.rs:847-848`); the other boxes and areas are the elementary geometry each test
//! names.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::expect_used,
    clippy::indexing_slicing
)]

mod common;

use core::f64::consts::PI;

use common::{class, doc, mm, plain, rel, total_area, with_cx};
use scx_brep::op::Done;
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, LocalCause, LocalError, LocalRefusal,
    extend_sheet,
};
use scx_make::{Bound, Span, extrude, face, sheet};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
}

fn arc(c: [f64; 2], a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::arc(
        Point2::new(c[0], c[1]),
        Point2::new(a[0], a[1]),
        Point2::new(b[0], b[1]),
        Sense::Forward,
    )
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

/// The one-face plane sheet of `outer` and `holes` in z = 0.
fn plate(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Brep {
    let r = Region::new(outer, holes, doc().resolution()).unwrap();
    sheet(&[r], &plain(), &doc()).unwrap().body
}

fn run(
    b: &Brep,
    edges: &[EdgeId],
    d: f64,
    how: Continuation,
) -> Result<Done<Extended>, LocalError> {
    with_cx(|cx| extend_sheet(b, edges, mm(d), how, cx))
}

fn natural(b: &Brep, e: EdgeId, d: f64) -> Brep {
    run(b, &[e], d, Continuation::Natural)
        .unwrap_or_else(|err| panic!("{err}"))
        .body
}

/// The edge whose curve passes through `p` within its interval.
fn edge_through(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                return false;
            };
            let Ok(inv) = curve.invert(p, None) else {
                return false;
            };
            let f = inv.foot();
            if f.distance > 1e-7 {
                return false;
            }
            let mut t = f.at;
            if let Some(per) = curve.domain().period() {
                while t < interval.min() - 1e-9 {
                    t += per;
                }
                while t > interval.max() + 1e-9 {
                    t -= per;
                }
            }
            t >= interval.min() - 1e-9 && t <= interval.max() + 1e-9
        })
        .unwrap_or_else(|| panic!("no edge through {p:?}"))
        .id()
}

/// The box of the vertices, `[x0, y0, z0, x1, y1, z1]`.
fn vbox(b: &Brep) -> [f64; 6] {
    let mut out = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for v in b.vertices() {
        let p = v.point();
        for (i, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            out[i] = out[i].min(c);
            out[i + 3] = out[i + 3].max(c);
        }
    }
    out
}

fn near_box(got: [f64; 6], want: [f64; 6]) -> bool {
    got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-9)
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().count(), b.edges().count(), b.vertices().count())
}

fn refusal(e: LocalError) -> ExtendRefusal {
    match e {
        LocalError::Refused(LocalRefusal::Extend(r)) => r,
        other => panic!("not an extend refusal: {other:?}"),
    }
}

/// Each side of the 9 x 8 rectangle moves 5 out with its neighbours lengthened: the area is
/// `72 + L·5`, the edges and vertices the same four.
#[test]
fn a_rectangle_grows_on_the_side_of_its_edge() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    for (p, l, want) in [
        ([4.5, 0.0], 9.0, [0.0, -5.0, 9.0, 8.0]),
        ([9.0, 4.0], 8.0, [0.0, 0.0, 14.0, 8.0]),
        ([4.5, 8.0], 9.0, [0.0, 0.0, 9.0, 13.0]),
        ([0.0, 4.0], 8.0, [-5.0, 0.0, 9.0, 8.0]),
    ] {
        let e = edge_through(&b, [p[0], p[1], 0.0]);
        let out = natural(&b, e, 5.0);
        let want = [want[0], want[1], 0.0, want[2], want[3], 0.0];
        assert!(near_box(vbox(&out), want), "{p:?}: {:?}", vbox(&out));
        assert!(rel(total_area(&out), 72.0 + l * 5.0) < 1e-12, "{p:?}");
        assert_eq!(counts(&out), (1, 4, 4));
        assert_eq!(class(&out), Class::Sheet);
        let f = out.faces().next().unwrap();
        assert!(matches!(f.surface(), Surface::Plane(_)));
    }
    // The input is read only.
    assert!(rel(total_area(&b), 72.0) < 1e-12);
}

/// Two adjacent sides picked together meet at the moved corner: `(9 + 5)(8 + 5)`.
#[test]
fn two_picked_sides_meet_at_their_corner() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    let (r, t) = (
        edge_through(&b, [9.0, 4.0, 0.0]),
        edge_through(&b, [4.5, 8.0, 0.0]),
    );
    let out = run(&b, &[r, t], 5.0, Continuation::Natural).unwrap().body;
    assert!(near_box(vbox(&out), [0.0, 0.0, 0.0, 14.0, 13.0, 0.0]));
    assert!(rel(total_area(&out), 14.0 * 13.0) < 1e-12);
}

/// The trapezoid (0, 0)-(10, 0)-(7, 6)-(2, 6). Its sides are `x = y/3` and `x = 10 - y/2`:
/// the top moved to y = 11 meets them at `x = 11/3 = 2 + 5/3` and `x = 4.5` (the pin's
/// `trim_extend.rs:847-848`); the bottom moved to y = -5 at `x = -5/3` and `x = 12.5`. The
/// left side's outward normal is `(-3, 1)/√10`: moved 5 it is `x = y/3 - 5√10/3`; the right
/// side's is `(2, 1)/√5`: `x = 10 - y/2 + 5√5/2`.
#[test]
fn a_trapezoid_s_sides_are_carried_along() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let out = natural(&b, top, 5.0);
    let mut xs: Vec<f64> = out
        .vertices()
        .map(scx_brep::Vertex::point)
        .filter(|p| (p.y - 11.0).abs() < 1e-9)
        .map(|p| p.x)
        .collect();
    xs.sort_by(f64::total_cmp);
    assert_eq!(xs.len(), 2, "{xs:?}");
    assert!((xs[0] - (2.0 + 5.0 / 3.0)).abs() < 1e-9, "{xs:?}");
    assert!((xs[1] - 4.5).abs() < 1e-9, "{xs:?}");
    // The new trapezoid: bottom 10, top 4.5 - 11/3, height 11.
    let want = (10.0 + (4.5 - 11.0 / 3.0)) / 2.0 * 11.0;
    assert!(rel(total_area(&out), want) < 1e-12);
    let s10 = 10f64.sqrt();
    let s5 = 5f64.sqrt();
    for (p, want) in [
        ([5.0, 0.0], [-5.0 / 3.0, -5.0, 12.5, 6.0]),
        ([1.0, 3.0], [-5.0 * s10 / 3.0, 0.0, 10.0, 6.0]),
        ([8.5, 3.0], [0.0, 0.0, 10.0 + 5.0 * s5 / 2.0, 6.0]),
    ] {
        let e = edge_through(&b, [p[0], p[1], 0.0]);
        let out = natural(&b, e, 5.0);
        let want = [want[0], want[1], 0.0, want[2], want[3], 0.0];
        assert!(near_box(vbox(&out), want), "{p:?}: {:?}", vbox(&out));
        assert_eq!(counts(&out), (1, 4, 4));
    }
}

/// Moved 7, the trapezoid's top would pass y = 12, where its sides cross: refused.
#[test]
fn sides_that_cross_before_the_distance_are_refused() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let e = run(&b, &[top], 7.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::Flips(_)));
}

/// The arched sheet: (0, 0)-(10, 0), up x = 10 to (10, 5), the quarter circle about (5, 0) of
/// radius `5√2` over to (0, 5), down x = 0. Its arc moved 5 out is the circle of radius
/// `R = 5√2 + 5`; the sides meet it at `y = √(R² - 25) = √(50 + 50√2)`; the area under it
/// is `5√(R² - 25) + R² asin(5/R)`. Its bottom moved down 5 adds `10·5`.
#[test]
fn an_arc_is_offset_and_its_neighbours_meet_it() {
    let r0 = 5.0 * 2f64.sqrt();
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 5.0]),
            arc([5.0, 0.0], [10.0, 5.0], [0.0, 5.0]),
            line([0.0, 5.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let top = edge_through(&b, [5.0, r0, 0.0]);
    let out = natural(&b, top, 5.0);
    let big = r0 + 5.0;
    let h = (50.0 + 50.0 * 2f64.sqrt()).sqrt();
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 10.0, h, 0.0]),
        "{:?}",
        vbox(&out)
    );
    edge_through(&out, [5.0, big, 0.0]);
    let want = 5.0 * (big * big - 25.0).sqrt() + big * big * fmath::asin(5.0 / big);
    assert!(
        rel(total_area(&out), want) < 1e-12,
        "{} vs {want}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    let under = 5.0 * (r0 * r0 - 25.0).sqrt() + r0 * r0 * fmath::asin(5.0 / r0);
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(near_box(vbox(&out), [0.0, -5.0, 0.0, 10.0, 5.0, 0.0]));
    assert!(rel(total_area(&out), under + 50.0) < 1e-12);
}

/// The half circle of radius 5 about (5, 5) on the 10 x 5 box: moved 5 it is the circle of
/// radius 10, met by the sides at `y = 5 + √(100 - 25) = 5 + 5√3`. Its side x = 0 is
/// refused: the arc leaves (0, 5) along x = 0, so its end tangent never meets the moved side.
#[test]
fn a_half_arch_grows_and_its_side_is_refused() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            line([10.0, 0.0], [10.0, 5.0]),
            arc([5.0, 5.0], [10.0, 5.0], [0.0, 5.0]),
            line([0.0, 5.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let top = edge_through(&b, [5.0, 10.0, 0.0]);
    let out = natural(&b, top, 5.0);
    let h = 5.0 + 5.0 * 3f64.sqrt();
    assert!(
        near_box(vbox(&out), [0.0, 0.0, 0.0, 10.0, h, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    let side = edge_through(&b, [0.0, 2.5, 0.0]);
    let e = run(&b, &[side], 5.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::NeverMeets(_)));
}

/// The quarter disc of radius 10: its bottom moved down 5 keeps the arc and adds a straight
/// edge along the arc's tangent at (10, 0) down to (10, -5). The area is `25π + 10·5`.
#[test]
fn a_curved_neighbour_gets_an_edge_along_its_tangent() {
    let b = plate(
        vec![
            line([0.0, 0.0], [10.0, 0.0]),
            arc([0.0, 0.0], [10.0, 0.0], [0.0, 10.0]),
            line([0.0, 10.0], [0.0, 0.0]),
        ],
        vec![],
    );
    let bottom = edge_through(&b, [5.0, 0.0, 0.0]);
    let out = natural(&b, bottom, 5.0);
    assert!(
        near_box(vbox(&out), [0.0, -5.0, 0.0, 10.0, 10.0, 0.0]),
        "{:?}",
        vbox(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    edge_through(&out, [10.0, -2.5, 0.0]);
    assert!(rel(total_area(&out), 25.0 * PI + 50.0) < 1e-12);
    assert_eq!(class(&out), Class::Sheet);
}

/// A disc's circle moved out is the larger disc; a hole's circle moved out of the face
/// shrinks toward its centre, and past it is refused.
#[test]
fn circles_grow_and_holes_shrink() {
    let disc = plate(
        vec![Segment::circle(Point2::new(0.0, 0.0), 5.0, Sense::Forward)],
        vec![],
    );
    let e = edge_through(&disc, [5.0, 0.0, 0.0]);
    let out = natural(&disc, e, 3.0);
    assert!(rel(total_area(&out), 64.0 * PI) < 1e-12);
    let holed = plate(
        polygon(&[[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]]),
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            2.0,
            Sense::Reversed,
        )]],
    );
    let hole = edge_through(&holed, [2.0, 0.0, 0.0]);
    let out = natural(&holed, hole, 1.0);
    assert!(rel(total_area(&out), 400.0 - PI) < 1e-12);
    let e = run(&holed, &[hole], 3.0, Continuation::Natural).unwrap_err();
    assert!(matches!(refusal(e), ExtendRefusal::PastCentre(_)));
}

/// On a plane every continuation is the plane itself.
#[test]
fn every_continuation_of_a_plane_is_the_same() {
    let b = plate(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [7.0, 6.0], [2.0, 6.0]]),
        vec![],
    );
    let top = edge_through(&b, [4.5, 6.0, 0.0]);
    let base = natural(&b, top, 5.0);
    for how in [Continuation::Tangent, Continuation::Curvature] {
        let out = run(&b, &[top], 5.0, how).unwrap().body;
        assert_eq!(vbox(&out), vbox(&base));
        assert_eq!(total_area(&out), total_area(&base));
    }
}

/// The quarter cylinder of radius 10 and height 20, its top arc moved up 5: height 25, area
/// `(π/2)·10·25 = 125π`.
#[test]
fn a_quarter_cylinder_grows_along_its_axis() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let u = PI / 2.0 * r;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let m = face(&cyl, &Bound::Region(region), &doc()).unwrap();
    let h = 0.5f64.sqrt() * r;
    let top = edge_through(&m.body, [h, h, 20.0]);
    let out = natural(&m.body, top, 5.0);
    assert!(
        rel(total_area(&out), 125.0 * PI) < 1e-12,
        "{}",
        total_area(&out)
    );
    assert_eq!(counts(&out), (1, 4, 4));
    assert!((vbox(&out)[5] - 25.0).abs() < 1e-9);
}

/// The arch on legs: the profile (5, -5) up to (5, 0), the half circle of radius 5 about the
/// origin to (-5, 0), down to (-5, -5), extruded 10 with the caps and the closing wall taken
/// away. Three faces, 3 + 3 boundary edges along the profile, 2 outer sides, 2 seams.
fn legs_arch() -> Brep {
    let outer = vec![
        line([5.0, -5.0], [5.0, 0.0]),
        arc([0.0, 0.0], [5.0, 0.0], [-5.0, 0.0]),
        line([-5.0, 0.0], [-5.0, -5.0]),
        line([-5.0, -5.0], [5.0, -5.0]),
    ];
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let m = extrude(&region, &plain(), Span::new(mm(0.0), mm(10.0)), &doc()).unwrap();
    let gone = [m.faces.start, m.faces.end, m.faces.walls[0][3]];
    with_cx(|cx| scx_local::remove_faces(&m.body, &gone, cx))
        .unwrap()
        .done
        .body
}

/// Extended 5 at its top from the arc's edge or a leg's, the whole top rises to z = 15:
/// the area is `1.5 (2·50 + 50π)`, the counts kept. A leg's outer side moved 5 adds `10·5`.
#[test]
fn the_whole_top_of_an_arch_rises_from_any_pick() {
    let b = legs_arch();
    assert_eq!(counts(&b), (3, 10, 8));
    let a0 = 100.0 + 50.0 * PI;
    assert!(rel(total_area(&b), a0) < 1e-12);
    let w = 0.5f64.sqrt() * 5.0;
    for through in [[w, w, 10.0], [5.0, -2.5, 10.0], [-5.0, -2.5, 10.0]] {
        let e = edge_through(&b, through);
        let out = natural(&b, e, 5.0);
        assert_eq!(counts(&out), (3, 10, 8), "{through:?}");
        for v in out.vertices() {
            let z = v.point().z;
            assert!(
                z.abs() < 1e-9 || (z - 15.0).abs() < 1e-9,
                "{through:?}: z {z}"
            );
        }
        assert!(rel(total_area(&out), 1.5 * a0) < 1e-12, "{through:?}");
        assert_eq!(class(&out), Class::Sheet);
    }
    let side = edge_through(&b, [5.0, -5.0, 5.0]);
    let out = natural(&b, side, 5.0);
    assert!(rel(total_area(&out), a0 + 50.0) < 1e-12);
    assert!(
        near_box(vbox(&out), [-5.0, -10.0, 0.0, 5.0, 0.0, 10.0]),
        "{:?}",
        vbox(&out)
    );
}

#[test]
fn bad_distances_and_edges_are_refused() {
    let b = plate(
        polygon(&[[0.0, 0.0], [9.0, 0.0], [9.0, 8.0], [0.0, 8.0]]),
        vec![],
    );
    let e = edge_through(&b, [4.5, 0.0, 0.0]);
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let err = run(&b, &[e], d, Continuation::Natural).unwrap_err();
        assert_eq!(refusal(err), ExtendRefusal::NotPositive, "{d}");
    }
    let err = run(&b, &[e], 1e-9, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::BelowResolution);
    let err = run(&b, &[], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NoEdges);
    let err = run(&b, &[e, e], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::Repeated(e));
    let arch = legs_arch();
    let seam = edge_through(&arch, [5.0, 0.0, 5.0]);
    let err = run(&arch, &[seam], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NotBoundary(seam));
    let far = arch.edges().map(scx_brep::Edge::id).max().unwrap();
    let err = run(&b, &[far], 5.0, Continuation::Natural).unwrap_err();
    assert_eq!(refusal(err), ExtendRefusal::NoEdge(far));
}

/// A cylinder's ruling is not built yet.
#[test]
fn a_ruling_is_unsupported() {
    let r = 10.0;
    let cyl = Surface::Cylinder(Cylinder::new(plain(), mm(r), Sense::Forward).unwrap());
    let u = PI / 2.0 * r;
    let rect = polygon(&[[0.0, 0.0], [u, 0.0], [u, 20.0], [0.0, 20.0]]);
    let region = Region::new(rect, vec![], doc().resolution()).unwrap();
    let m = face(&cyl, &Bound::Region(region), &doc()).unwrap();
    let ruling = edge_through(&m.body, [r, 0.0, 10.0]);
    let err = run(&m.body, &[ruling], 5.0, Continuation::Natural).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Unsupported(LocalCause::Extend(ExtendUnsupported::Curve(_)))
        ),
        "{err:?}"
    );
}

/// The J: a square with a cut-out whose lower arm turns up to a tip `(2, 5)-(0, 5)`. The tip
/// moved up 2 adds `2·2` to the area `100 - 42`; moved up 4 its sides run into the upper arm
/// (`y = 8`): the loop crosses itself and is refused.
#[test]
fn a_tip_grown_into_its_own_face_is_refused() {
    let b = plate(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
            [0.0, 8.0],
            [8.0, 8.0],
            [8.0, 2.0],
            [2.0, 2.0],
            [2.0, 5.0],
            [0.0, 5.0],
        ]),
        vec![],
    );
    assert!(rel(total_area(&b), 58.0) < 1e-12);
    let tip = edge_through(&b, [1.0, 5.0, 0.0]);
    let out = natural(&b, tip, 2.0);
    assert!(rel(total_area(&out), 62.0) < 1e-12);
    let e = run(&b, &[tip], 4.0, Continuation::Natural).unwrap_err();
    let r = refusal(e.clone());
    assert!(matches!(r, ExtendRefusal::Crosses(_)), "{e:?}");
}
