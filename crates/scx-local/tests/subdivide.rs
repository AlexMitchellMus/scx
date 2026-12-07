// Written for solidcorex. Apache-2.0.
//! `subdivide_face` (the pin's `SubdivideFaceAtDiscontinuities` and `subdivide_face_at_knots`)
//! judged on degree-1 sheets over the unit square, as the pin's
//! `subdivide_face_v_knots.rs` fixtures are: a degree-1 sheet's knots are at its control
//! points, so the cuts are the grid lines through them (closed form).
//!
//! - one `u` knot and two `v` knots (`x = 0.3`; `y = 0.2, 0.7`): six faces, the vertices on
//!   the grid (the pin's fixed V pass; upstream makes four);
//! - no `u` knot and one `v` knot (`y = 0.3`): two faces (upstream one);
//! - one `u` knot and no `v` knot: two faces;
//! - by joins: a flat sheet's knots join at G1 and are not cut at C0; a sheet bent along
//!   `x = 0.3` is cut there at C0 and not along its flat `v` knot;
//! - given knots: those outside the domain dropped, repeats one cut;
//! - a plane face has no knots and is its one region;
//! - closed iso lines: a cylinder wall cut at a height is two faces of half its area each,
//!   the circle's vertex on the seam; a torus is cut along both its closed directions (2,
//!   4 and 9 faces), a meridian at a quarter turn cutting off a quarter of the area;
//! - a sphere, whose face reaches both poles, cut along meridians and latitudes into lunes
//!   and zones of the closed-form areas (row PF1173).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use crate::common;

use common::{class, doc, mm, one_area, plain, rel, total_area, with_cx};
use scx_brep::Brep;
use scx_brep::FaceId;
use scx_brep::op::PlainCx;
use scx_check::Class;
use scx_local::{KnotLines, SubdivideError, SubdivideRefusal, Subdivided, subdivide_face};
use scx_make::nurbs_sheet;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::closure::{Join, Order};
use scx_nurbs_surface::{Net, NurbsSurface};

/// A degree-1 sheet on the grid `xs` by `ys`, at height `z(x)`.
fn sheet(xs: &[f64], ys: &[f64], z: impl Fn(f64) -> f64) -> (Brep, FaceId) {
    let knots = |t: &[f64]| {
        let mut k = vec![t[0]];
        k.extend_from_slice(t);
        k.push(t[t.len() - 1]);
        KnotVector::new(1, k).unwrap()
    };
    let mut points = Vec::new();
    for &x in xs {
        for &y in ys {
            points.push([x, y, z(x)]);
        }
    }
    let s = NurbsSurface::new(
        knots(xs),
        knots(ys),
        Net::new(xs.len(), ys.len(), points).unwrap(),
        None,
    )
    .unwrap();
    let made = nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc())).unwrap();
    (made.body, made.faces)
}

fn run(b: &Brep, f: FaceId, lines: &KnotLines<'_>) -> Result<Subdivided, SubdivideError> {
    with_cx(|cx| subdivide_face(b, f, lines, cx))
}

/// The distinct x and y of the vertices, in units of 1e-12.
fn grid(b: &Brep) -> (BTreeSet<i64>, BTreeSet<i64>) {
    let at = |v: f64| (v * 1e12).round() as i64;
    let ps: Vec<_> = b.vertices().map(scx_brep::Vertex::point).collect();
    (
        ps.iter().map(|p| at(p.x)).collect(),
        ps.iter().map(|p| at(p.y)).collect(),
    )
}

fn set(vs: &[f64]) -> BTreeSet<i64> {
    vs.iter().map(|&v| (v * 1e12).round() as i64).collect()
}

const FLAT: fn(f64) -> f64 = |_| 0.0;

#[test]
fn one_u_knot_and_two_v_knots_make_six_faces() {
    let (b, f) = sheet(&[0.0, 0.3, 1.0], &[0.0, 0.2, 0.7, 1.0], FLAT);
    let r = run(&b, f, &KnotLines::Every).unwrap();
    assert_eq!(r.faces.len(), 6);
    assert_eq!(r.done.body.faces().len(), 6);
    assert_eq!(r.cut, [vec![0.3], vec![0.2, 0.7]]);
    assert!(r.basis.is_none());
    assert_eq!(
        grid(&r.done.body),
        (set(&[0.0, 0.3, 1.0]), set(&[0.0, 0.2, 0.7, 1.0]))
    );
    assert!(rel(total_area(&r.done.body), 1.0) < 1e-12);
}

#[test]
fn one_v_knot_alone_makes_two_faces() {
    let (b, f) = sheet(&[0.0, 1.0], &[0.0, 0.3, 1.0], FLAT);
    let r = run(&b, f, &KnotLines::Every).unwrap();
    assert_eq!(r.faces.len(), 2);
    assert_eq!(
        grid(&r.done.body),
        (set(&[0.0, 1.0]), set(&[0.0, 0.3, 1.0]))
    );
}

#[test]
fn one_u_knot_alone_makes_two_faces() {
    let (b, f) = sheet(&[0.0, 0.3, 1.0], &[0.0, 1.0], FLAT);
    let r = run(&b, f, &KnotLines::Every).unwrap();
    assert_eq!(r.faces.len(), 2);
    assert_eq!(
        grid(&r.done.body),
        (set(&[0.0, 0.3, 1.0]), set(&[0.0, 1.0]))
    );
}

const C0: Join = Join {
    geometric: Order::Zero,
    parametric: Order::Zero,
};

#[test]
fn by_joins_a_flat_sheet_is_not_cut_at_c0() {
    let (b, f) = sheet(&[0.0, 0.3, 1.0], &[0.0, 0.2, 1.0], FLAT);
    let r = run(&b, f, &KnotLines::UpTo(C0)).unwrap();
    assert_eq!(r.faces, vec![f]);
    assert_eq!(r.done.body.faces().len(), 1);
    assert!(r.basis.is_some());
}

#[test]
fn by_joins_a_bent_sheet_is_cut_at_its_crease() {
    let (b, f) = sheet(&[0.0, 0.3, 1.0], &[0.0, 0.2, 1.0], |x| {
        if x > 0.5 { 0.4 } else { 0.0 }
    });
    let r = run(&b, f, &KnotLines::UpTo(C0)).unwrap();
    assert_eq!(r.cut, [vec![0.3], vec![]]);
    assert_eq!(r.faces.len(), 2);
    // At the top of the ladder every knot is cut.
    let all = run(&b, f, &KnotLines::UpTo(Join::TOP)).unwrap();
    assert_eq!(all.cut, [vec![0.3], vec![0.2]]);
    assert_eq!(all.faces.len(), 4);
}

#[test]
fn given_knots_inside_the_domain_are_cut_once() {
    let (b, f) = sheet(&[0.0, 1.0], &[0.0, 1.0], FLAT);
    let r = run(
        &b,
        f,
        &KnotLines::At {
            u: &[0.5, -1.0, 0.5, 1.0],
            v: &[0.25],
        },
    )
    .unwrap();
    assert_eq!(r.cut, [vec![0.5], vec![0.25]]);
    assert_eq!(r.faces.len(), 4);
    assert_eq!(
        grid(&r.done.body),
        (set(&[0.0, 0.5, 1.0]), set(&[0.0, 0.25, 1.0]))
    );
}

#[test]
fn a_plane_face_is_its_one_region() {
    let b = scx_make::block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let f = b.faces().next().unwrap().id();
    let r = run(&b, f, &KnotLines::Every).unwrap();
    assert_eq!(r.faces, vec![f]);
    assert!(r.done.changes.faces.created.is_empty());
}

#[test]
fn refusals() {
    let (b, f) = sheet(&[0.0, 1.0], &[0.0, 1.0], FLAT);
    let refused = |r: Result<Subdivided, SubdivideError>| match r {
        Err(SubdivideError::Refused(why)) => why,
        other => panic!("{other:?}"),
    };
    assert_eq!(
        refused(run(
            &b,
            f,
            &KnotLines::At {
                u: &[f64::NAN],
                v: &[]
            }
        )),
        SubdivideRefusal::NotFinite
    );
    // A face of a block that the one-face sheet does not have.
    let block = scx_make::block(&plain(), [mm(1.0); 3], &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let g = block
        .faces()
        .map(scx_brep::Face::id)
        .find(|&g| b.face(g).is_none())
        .unwrap();
    assert_eq!(
        refused(run(&b, g, &KnotLines::Every)),
        SubdivideRefusal::NoFace
    );
}

#[test]
fn given_knots_on_a_cylinder() {
    // The wall's uv is angle and height; its exact NURBS image keeps that uv. A cut at one
    // angle is a line up the wall. A cut at a height is a whole circle across the seam: it
    // meets the seam at its start, so it is one closed edge, cutting the wall in two, or two
    // edges where it crosses a line up the wall.
    let made =
        scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, wall) = (made.body, made.faces.wall);
    let whole = total_area(&b);
    let r = run(&b, wall, &KnotLines::At { u: &[1.0], v: &[] }).unwrap();
    assert_eq!(r.cut, [vec![1.0], vec![]]);
    assert_eq!(r.faces.len(), 2);
    assert!(rel(total_area(&r.done.body), whole) < 1e-9);

    let r = run(&b, wall, &KnotLines::At { u: &[], v: &[5.0] }).unwrap();
    assert_eq!(r.cut, [vec![], vec![5.0]]);
    assert_eq!(r.faces.len(), 2);
    // Each half of the wall is 2 pi r h / 2 = 50 pi.
    for &f in &r.faces {
        assert!(rel(one_area(&r.done.body, f), 50.0 * core::f64::consts::PI) < 1e-9);
    }
    assert_eq!(class(&r.done.body), Class::Solid);
    // The circle's one vertex is on the seam, at height 5.
    assert!(r.done.body.vertices().any(|v| {
        let p = v.point();
        (p.x - 5.0).abs() < 1e-9 && p.y.abs() < 1e-9 && (p.z - 5.0).abs() < 1e-9
    }));

    let r = run(
        &b,
        wall,
        &KnotLines::At {
            u: &[1.0],
            v: &[5.0],
        },
    )
    .unwrap();
    assert_eq!(r.faces.len(), 4);
    assert!(rel(total_area(&r.done.body), whole) < 1e-9);
    assert_eq!(class(&r.done.body), Class::Solid);
}

#[test]
fn given_knots_on_a_torus_cut_both_closed_directions() {
    // Every iso line of a torus closes on itself. Its uv is turns of the tube round the axis
    // and of the tube's own circle, both over [0, 1]. One line of each cuts the face into
    // two; one of each together into four; two of each into nine.
    let made =
        scx_make::torus(&plain(), mm(10.0), mm(3.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, f) = (made.body, made.faces.face);
    let whole = total_area(&b);
    for (u, v, n) in [
        (&[0.25][..], &[][..], 2),
        (&[][..], &[0.25][..], 2),
        (&[0.25][..], &[0.25][..], 4),
        (&[0.25, 0.75][..], &[0.5, 0.125][..], 9),
    ] {
        let r = run(&b, f, &KnotLines::At { u, v }).unwrap();
        assert_eq!(r.faces.len(), n, "{u:?} {v:?}");
        assert!(rel(total_area(&r.done.body), whole) < 1e-9, "{u:?} {v:?}");
        assert_eq!(class(&r.done.body), Class::Solid, "{u:?} {v:?}");
    }
    // A meridian (u = 1/4) cuts off a quarter of the area: the area element is r (R + r cos)
    // and does not depend on u.
    let r = run(&b, f, &KnotLines::At { u: &[0.25], v: &[] }).unwrap();
    let mut areas: Vec<f64> = r.faces.iter().map(|&g| one_area(&r.done.body, g)).collect();
    areas.sort_by(f64::total_cmp);
    assert!(rel(areas[0], whole / 4.0) < 1e-9, "{areas:?}");
}

#[test]
fn given_knots_on_a_sphere_cut_through_its_poles() {
    // A sphere's face reaches both poles, where no distance in uv bounds one on the surface:
    // its meridians (open, pole to pole, parallel to the seam in uv) and its latitudes
    // (closed, parallel to the pole lines) were each refused Undecided (row PF1173). Its uv
    // is turns round the axis and half turns from pole to pole, both over [0, 1].
    let made = scx_make::sphere(&plain(), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (b, f) = (made.body, made.faces.face);
    let whole = total_area(&b);
    // Lunes of a quarter and three quarters; the equator's halves; both; then two meridians
    // half a turn apart with the seam make lunes of 1/4, 1/2 and 1/4, halved by the equator.
    for (u, v, parts) in [
        (&[0.25][..], &[][..], &[0.25, 0.75][..]),
        (&[][..], &[0.5][..], &[0.5, 0.5][..]),
        (&[0.25][..], &[0.5][..], &[0.125, 0.125, 0.375, 0.375][..]),
        (
            &[0.25, 0.75][..],
            &[0.5][..],
            &[0.125, 0.125, 0.125, 0.125, 0.25, 0.25][..],
        ),
    ] {
        let r = run(&b, f, &KnotLines::At { u, v }).unwrap();
        assert_eq!(r.faces.len(), parts.len(), "{u:?} {v:?}");
        assert!(rel(total_area(&r.done.body), whole) < 1e-9, "{u:?} {v:?}");
        assert_eq!(class(&r.done.body), Class::Solid, "{u:?} {v:?}");
        let mut areas: Vec<f64> = r.faces.iter().map(|&g| one_area(&r.done.body, g)).collect();
        areas.sort_by(f64::total_cmp);
        for (a, w) in areas.iter().zip(parts) {
            assert!(rel(*a, whole * w) < 1e-9, "{u:?} {v:?}: {areas:?}");
        }
    }
    // A latitude off the equator is one closed cut too.
    let r = run(&b, f, &KnotLines::At { u: &[], v: &[0.25] }).unwrap();
    assert_eq!(r.faces.len(), 2);
    assert_eq!(class(&r.done.body), Class::Solid);
}
