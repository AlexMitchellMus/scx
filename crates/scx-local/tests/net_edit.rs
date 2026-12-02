// Written for solidcorex. Apache-2.0.
//! Control-point editing of a NURBS face (research 88 PT22): each result held to the check,
//! its moved points, edges and vertices to the closed forms of the nets, and each refusal by
//! name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeGeom, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    LocalCause, LocalError, NetUnsupported, face_net, move_face_cvs, move_face_net, tied_points,
};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::net_edit::{Falloff, FalloffShape, Picks, SeamMismatch};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert!(found.is_clean(), "{:?}", found.list);
    assert_eq!(found.class, Class::Sheet);
}

/// A Bezier patch of degrees `p` along u and `q` along v on the net `pts` (rows by u).
fn patch(p: usize, q: usize, rows: usize, pts: Vec<[f64; 3]>) -> NurbsSurface<3> {
    let k = |d: usize, n: usize| {
        let mut v = vec![0.0; d + 1];
        let inner = n - d - 1;
        for i in 1..=inner {
            v.push(i as f64 / (inner + 1) as f64);
        }
        v.extend(vec![1.0; d + 1]);
        KnotVector::new(d, v).unwrap()
    };
    let cols = pts.len() / rows;
    NurbsSurface::new(
        k(p, rows),
        k(q, cols),
        Net::new(rows, cols, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// The biquadratic patch over `[x0, x0 + 10] x [0, 10]` on `z = 0`, its middle point raised
/// by `c`.
fn bump(x0: f64, c: f64) -> NurbsSurface<3> {
    let mut pts = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            let z = if i == 1 && j == 1 { c } else { 0.0 };
            pts.push([x0 + 5.0 * f64::from(i), 5.0 * f64::from(j), z]);
        }
    }
    patch(2, 2, 3, pts)
}

fn sheet(s: NurbsSurface<3>) -> Brep {
    scx_make::nurbs_sheet(s, None, &Document::default())
        .unwrap()
        .body
}

/// The planar square `[x0, x0 + 10] x [0, 10]` on `z = 0`, a plane face with the bilinear
/// patch's edges.
fn plane_sheet(x0: f64) -> Brep {
    let s = patch(
        1,
        1,
        2,
        vec![
            [x0, 0.0, 0.0],
            [x0, 10.0, 0.0],
            [x0 + 10.0, 0.0, 0.0],
            [x0 + 10.0, 10.0, 0.0],
        ],
    );
    let b = sheet(s);
    let face = b.faces().next().unwrap().id();
    let mut draft = b.edit();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    draft.face_mut(face).unwrap().surface = Surface::Plane(Plane::new(frame));
    let doc = Document::default();
    draft.write_pcurves(face, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The sheets as one sheet: each later sheet's face joins the first's shell, and an edge of
/// it whose ends meet an earlier edge's is that edge. The sheets here are made so that such
/// edges are one curve with one parameter (both the same side row of equal knots), so the
/// later face's pcurves hold on the kept curve exactly, as they do on its own.
fn joined(sheets: &[&Brep]) -> Brep {
    let (first, rest) = sheets.split_first().unwrap();
    let mut draft = first.edit();
    let shell = first.shells().next().unwrap().id();
    for b in rest {
        let mut vertices = BTreeMap::new();
        for v in b.vertices() {
            let p = v.point();
            let at = draft
                .vertices()
                .find(|w| w.point().distance(p) <= 1e-12)
                .map(scx_brep::Vertex::id);
            let id = match at {
                Some(w) => w,
                None => draft.add_vertex(v.record().clone()).unwrap(),
            };
            vertices.insert(v.id(), id);
        }
        let mut edges = BTreeMap::new();
        for e in b.edges() {
            let ends = e.ends().map(|v| vertices[&v]);
            let kept = draft
                .edges()
                .find(|k| k.ends() == ends)
                .map(scx_brep::Edge::id);
            assert!(
                draft.edges().all(|k| k.ends() != [ends[1], ends[0]]),
                "a shared edge running the other way"
            );
            let id = kept.unwrap_or_else(|| {
                let mut g = EdgeGeom::new(e.shape().clone(), ends);
                g.accuracy = e.accuracy().copied().map(Arc::new);
                draft.add_edge(g).unwrap()
            });
            edges.insert(e.id(), id);
        }
        for f in b.faces() {
            let mut rec = f.record().clone();
            rec.sides = [shell, shell];
            for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                u.edge = edges[&u.edge];
            }
            draft.add_face(rec).unwrap();
        }
    }
    draft.finish(&Document::default()).unwrap().0
}

fn nurbs_of(b: &Brep, face: FaceId) -> NurbsSurface<3> {
    let Surface::Nurbs(s) = b.face(face).unwrap().surface() else {
        panic!("not a NURBS face");
    };
    (**s).clone()
}

/// The faces of `b` on NURBS surfaces, in id order.
fn nurbs_faces(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// The one edge of `b` two faces use.
fn shared_edge(b: &Brep) -> scx_brep::EdgeId {
    let mut shared = b
        .edges()
        .filter(|e| e.uses().len() == 2)
        .map(scx_brep::Edge::id);
    let e = shared.next().unwrap();
    assert!(shared.next().is_none());
    e
}

fn curve_at(b: &Brep, e: scx_brep::EdgeId, s: f64) -> Point3 {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!("a collapsed edge");
    };
    curve.point(interval.min() + s * (interval.max() - interval.min()))
}

fn near(a: Point3, b: [f64; 3], tol: f64) -> bool {
    a.to_array()
        .iter()
        .zip(b)
        .all(|(x, y)| (x - y).abs() <= tol)
}

#[test]
fn an_inner_point_moves_the_surface_and_nothing_else() {
    // The middle point of a biquadratic Bezier patch moved by d: the surface at (1/2, 1/2)
    // moves by B1(1/2)^2 d = d / 4, and no row of a side holds the point, so every edge,
    // vertex and pcurve stays.
    let b = sheet(bump(0.0, 2.0));
    let face = b.faces().next().unwrap().id();
    let d = [1.0, -2.0, 4.0];
    let done =
        with_cx(|cx| move_face_net(&b, face, &Picks::Points(vec![(1, 1)]), d, None, cx).unwrap());
    let after = nurbs_of(&done.body, face);
    assert_eq!(
        after.points().get(1, 1),
        Some(&[1.0 + 5.0, -2.0 + 5.0, 6.0])
    );
    let mid = Surface::Nurbs(Arc::new(after)).point(Point2::new(0.5, 0.5));
    // before: (5, 5, 2 / 4) by the same weight
    assert!(near(mid, [5.25, 4.5, 1.5], 1e-12), "{mid:?}");
    for (x, y) in b.edges().zip(done.body.edges()) {
        assert_eq!(x.shape(), y.shape());
    }
    for (x, y) in b.vertices().zip(done.body.vertices()) {
        assert_eq!(x.point(), y.point());
    }
    clean(&done.body);
}

#[test]
fn a_corner_moves_its_vertex_and_both_its_edges() {
    // The corner (0, 0) moved: its vertex goes to the point, and the two sides it is on
    // are the moved surface's boundary curves, which a Bezier patch has as its rows.
    let b = sheet(bump(0.0, 2.0));
    let face = b.faces().next().unwrap().id();
    let to = [-1.0, -1.0, 3.0];
    let done = with_cx(|cx| move_face_cvs(&b, face, &[((0, 0), to)], cx).unwrap());
    let body = &done.body;
    assert!(body.vertices().any(|v| v.point() == Point3::from_array(to)));
    let s = Surface::Nurbs(Arc::new(nurbs_of(body, face)));
    let mut moved = 0;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        // each edge is the surface's boundary, end for end with its vertices
        let [a, z] = e.ends();
        assert!(near(
            curve.point(interval.min()),
            body.vertex(a).unwrap().point().to_array(),
            1e-12
        ));
        assert!(near(
            curve.point(interval.max()),
            body.vertex(z).unwrap().point().to_array(),
            1e-12
        ));
        let uv = |t: f64| {
            let f = body.face(face).unwrap();
            let u = f.uses().find(|u| u.edge().id() == e.id()).unwrap();
            let scx_brep::UseGeom::Pcurve { curve, .. } = u.geom() else {
                panic!()
            };
            curve.point(t)
        };
        for k in 0..=4 {
            let t = interval.min() + f64::from(k) / 4.0 * (interval.max() - interval.min());
            assert!(near(curve.point(t), s.point(uv(t)).to_array(), 1e-12));
        }
        if e.ends()
            .iter()
            .any(|&v| body.vertex(v).unwrap().point() == Point3::from_array(to))
        {
            moved += 1;
        }
    }
    assert_eq!(moved, 2);
    clean(body);
}

/// Two biquadratic patches side by side, sharing the row at `x = 10`, joined.
fn two_patches(second: NurbsSurface<3>) -> (Brep, FaceId, FaceId) {
    let a = sheet(bump(0.0, 2.0));
    let b = sheet(second);
    let body = joined(&[&a, &b]);
    let faces = nurbs_faces(&body);
    let (fa, fb) = (faces[0], faces[1]);
    // the first face is the one on x <= 10
    let x = |f| nurbs_of(&body, f).points().get(0, 0).unwrap()[0];
    if x(fa) < x(fb) {
        (body, fa, fb)
    } else {
        (body, fb, fa)
    }
}

#[test]
fn a_seam_stays_shut_when_its_point_moves() {
    // A point of the shared row moved on one face moves its twin on the other: the edge is
    // one curve of both, through the moved point's share.
    let (body, fa, fb) = two_patches(bump(10.0, -1.0));
    let ties = tied_points(&body).unwrap();
    assert_eq!(ties.len(), 1);
    let pairs = ties[0].ties.as_ref().unwrap();
    assert_eq!(pairs.len(), 3);
    let d = [0.0, 0.0, 3.0];
    let done =
        with_cx(|cx| move_face_net(&body, fa, &Picks::Points(vec![(2, 1)]), d, None, cx).unwrap());
    let (sa, sb) = (nurbs_of(&done.body, fa), nurbs_of(&done.body, fb));
    assert_eq!(sa.points().get(2, 1), Some(&[10.0, 5.0, 3.0]));
    assert_eq!(sb.points().get(0, 1), Some(&[10.0, 5.0, 3.0]));
    // the inner rows of the neighbour do not take the move
    assert_eq!(sb.points().get(1, 1), Some(&[15.0, 5.0, -1.0]));
    // the edge's middle: B1(1/2) of the raise
    let e = shared_edge(&done.body);
    assert!(near(curve_at(&done.body, e, 0.5), [10.0, 5.0, 1.5], 1e-12));
    clean(&done.body);
}

#[test]
fn a_soft_move_up_to_a_seam_keeps_it_shut() {
    // A falloff from the middle reaches the shared row; its twins follow.
    let (body, fa, fb) = two_patches(bump(10.0, 0.0));
    let falloff = Some(Falloff {
        radius: 1,
        shape: FalloffShape::Linear,
    });
    let done = with_cx(|cx| {
        move_face_net(
            &body,
            fa,
            &Picks::Points(vec![(1, 1)]),
            [0.0, 0.0, 2.0],
            falloff,
            cx,
        )
        .unwrap()
    });
    let (sa, sb) = (nurbs_of(&done.body, fa), nurbs_of(&done.body, fb));
    for j in 0..3 {
        assert_eq!(sa.points().get(2, j), sb.points().get(0, j));
    }
    clean(&done.body);
}

#[test]
fn a_seam_that_is_not_one_curve_refuses_a_move_on_it() {
    // The second face is linear along the shared row (three points, one inner knot): the
    // same straight edge, but not the first face's quadratic row, so no twins.
    let mut pts = Vec::new();
    for i in 0..3_u8 {
        for j in 0..3_u8 {
            pts.push([10.0 + 5.0 * f64::from(i), 5.0 * f64::from(j), 0.0]);
        }
    }
    let (body, fa, _) = two_patches(patch(2, 1, 3, pts));
    let ties = tied_points(&body).unwrap();
    assert!(matches!(ties[0].ties, Err(SeamMismatch::Degree { .. })));
    let on = with_cx(|cx| move_face_cvs(&body, fa, &[((2, 1), [10.0, 5.0, 1.0])], cx));
    assert!(matches!(
        on,
        Err(LocalError::Unsupported(LocalCause::Net(
            NetUnsupported::SeamMismatch { .. }
        )))
    ));
    // off the seam, the move is the face's own
    let off = with_cx(|cx| move_face_cvs(&body, fa, &[((1, 1), [5.0, 5.0, 1.0])], cx).unwrap());
    clean(&off.body);
}

#[test]
fn a_planar_neighbour_takes_the_moved_edge_in_its_plane() {
    // The shared row's middle moved in the plane: the plane face takes the new edge, its
    // pcurves made again; the edge bows to x = 9 at its middle.
    let a = sheet(bump(0.0, 2.0));
    let body = joined(&[&a, &plane_sheet(10.0)]);
    let fa = nurbs_faces(&body)[0];
    let done = with_cx(|cx| {
        move_face_net(
            &body,
            fa,
            &Picks::Points(vec![(2, 1)]),
            [-2.0, 0.0, 0.0],
            None,
            cx,
        )
        .unwrap()
    });
    let e = shared_edge(&done.body);
    assert!(near(curve_at(&done.body, e, 0.5), [9.0, 5.0, 0.0], 1e-12));
    clean(&done.body);
    // out of the plane it is refused
    let up = with_cx(|cx| {
        move_face_net(
            &body,
            fa,
            &Picks::Points(vec![(2, 1)]),
            [0.0, 0.0, 1.0],
            None,
            cx,
        )
    });
    assert!(matches!(
        up,
        Err(LocalError::Unsupported(LocalCause::Net(
            NetUnsupported::LeavesPlane { .. }
        )))
    ));
}

#[test]
fn a_corner_a_curve_of_the_plane_ends_is_left_behind() {
    // The shared row's end moved: the plane's own edge from that corner is not a line, so
    // it cannot follow and the move is refused by name.
    let a = sheet(bump(0.0, 2.0));
    let body = joined(&[&a, &plane_sheet(10.0)]);
    let fa = nurbs_faces(&body)[0];
    let r = with_cx(|cx| move_face_cvs(&body, fa, &[((2, 0), [11.0, -1.0, 0.0])], cx));
    assert!(matches!(
        r,
        Err(LocalError::Unsupported(LocalCause::Net(
            NetUnsupported::EdgeLeftBehind { .. }
        )))
    ));
}

#[test]
fn a_face_with_no_net_says_why() {
    let p = plane_sheet(0.0);
    let face = p.faces().next().unwrap().id();
    assert!(matches!(
        face_net(&p, face),
        Err(LocalError::Unsupported(LocalCause::Net(
            NetUnsupported::NotNurbs(_)
        )))
    ));
    let b = sheet(bump(0.0, 1.0));
    let f = b.faces().next().unwrap().id();
    let net = face_net(&b, f).unwrap();
    assert_eq!(net.dims(), (3, 3));
    assert_eq!(net.sides.len(), 4);
    assert!(net.ties.is_empty());
    // a point past the net is refused
    let past = with_cx(|cx| move_face_cvs(&b, f, &[((3, 0), [0.0; 3])], cx));
    assert!(matches!(past, Err(LocalError::Refused(_))));
}

#[test]
fn moved_twice_by_halves_is_moved_once() {
    // Two moves of d / 2 give the move of d, point for point (exact in binary halves).
    let b = sheet(bump(0.0, 2.0));
    let f = b.faces().next().unwrap().id();
    let picks = Picks::Rows(vec![0]);
    let once = with_cx(|cx| move_face_net(&b, f, &picks, [0.0, 0.0, 2.0], None, cx).unwrap());
    let half = with_cx(|cx| move_face_net(&b, f, &picks, [0.0, 0.0, 1.0], None, cx).unwrap());
    let twice =
        with_cx(|cx| move_face_net(&half.body, f, &picks, [0.0, 0.0, 1.0], None, cx).unwrap());
    assert_eq!(
        nurbs_of(&once.body, f).points(),
        nurbs_of(&twice.body, f).points()
    );
    clean(&twice.body);
}
