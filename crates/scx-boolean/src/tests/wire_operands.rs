// Written for solidcorex. Apache-2.0.
//! PT60: the wire edges and lone vertices of a Boolean's operands are kept or dropped by
//! where they lie against the other operand (the pin's `collect_wires_and_shell_vertices`).
//! Every case is worked by hand on the unit block `a` and the block `b` from 0.5 to 1.5, with
//! wires along x at y = z = 0.75, whose lengths in the result are the closed forms.
#![allow(clippy::float_cmp)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeGeom, EdgeShape, RegionId, ShellRecord, VertexRecord};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_testkit::bodies::made::wire;

use super::{cuboid, pt, unit};
use crate::{BooleanOp, boolean};

fn line(x0: f64, x1: f64) -> (Curve, Extent1d) {
    let l = Line::new(
        pt([x0, 0.75, 0.75]),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    (Curve::Line(l), Extent1d::new(0.0, x1 - x0).unwrap())
}

/// `body` with one more wire edge from `x0` to `x1`, in its solid region or the outside.
fn with_wire(body: &Brep, x0: f64, x1: f64, solid: bool, doc: Document) -> Brep {
    let (curve, interval) = line(x0, x1);
    let mut d = body.edit();
    let s = d
        .add_vertex(VertexRecord::new(curve.point(interval.min())))
        .unwrap();
    let e = d
        .add_vertex(VertexRecord::new(curve.point(interval.max())))
        .unwrap();
    let edge = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval,
            },
            [s, e],
        ))
        .unwrap();
    let region = if solid {
        body.regions().find(|r| r.is_solid()).unwrap().id()
    } else {
        RegionId::OUTSIDE
    };
    let mut sh = ShellRecord::new(region);
    sh.wires.push(edge);
    d.add_shell(sh).unwrap();
    d.finish(&doc)
        .map_err(|u| format!("{:?}", u.cause))
        .unwrap()
        .0
}

/// `body` with one lone vertex at `p`, in the outside region or its solid one.
fn with_lone(body: &Brep, p: [f64; 3], solid: bool, doc: Document) -> Brep {
    let mut d = body.edit();
    let v = d.add_vertex(VertexRecord::new(pt(p))).unwrap();
    let region = if solid {
        body.regions().find(|r| r.is_solid()).unwrap().id()
    } else {
        RegionId::OUTSIDE
    };
    let mut sh = ShellRecord::new(region);
    sh.lone_vertices.push(v);
    d.add_shell(sh).unwrap();
    d.finish(&doc)
        .map_err(|u| format!("{:?}", u.cause))
        .unwrap()
        .0
}

fn lone_body(p: [f64; 3], doc: Document) -> Brep {
    let mut d = scx_brep::Draft::new();
    let v = d.add_vertex(VertexRecord::new(pt(p))).unwrap();
    let mut sh = ShellRecord::new(RegionId::OUTSIDE);
    sh.lone_vertices.push(v);
    d.add_shell(sh).unwrap();
    d.finish(&doc)
        .map_err(|u| format!("{:?}", u.cause))
        .unwrap()
        .0
}

fn wire_body(x0: f64, x1: f64, doc: Document) -> Brep {
    let (curve, interval) = line(x0, x1);
    wire(&curve, interval, &doc).unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{op:?}: {e}"))
        .body
}

/// The wire edges of `body`, as (length, whether in a solid region), by length.
fn wires(body: &Brep) -> Vec<(f64, bool)> {
    let mut out: Vec<(f64, bool)> = Vec::new();
    for s in body.shells() {
        for &e in &s.record().wires {
            let ed = body.edge(e).unwrap();
            let EdgeShape::Curve { interval, .. } = ed.shape() else {
                panic!("not a curve")
            };
            out.push((interval.length(), s.region().is_solid()));
        }
    }
    out.sort_by(|p, q| p.0.total_cmp(&q.0));
    out
}

fn lone(body: &Brep) -> Vec<bool> {
    body.shells()
        .flat_map(|s| {
            let solid = s.region().is_solid();
            s.record().lone_vertices.iter().map(move |_| solid)
        })
        .collect()
}

fn close(got: &[(f64, bool)], want: &[(f64, bool)]) {
    assert_eq!(got.len(), want.len(), "{got:?} against {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(
            (g.0 - w.0).abs() < 1e-9 && g.1 == w.1,
            "{got:?} against {want:?}"
        );
    }
}

#[test]
fn a_wire_of_b_apart_from_a_is_kept_by_a_union_only() {
    let doc = Document::default();
    let (a, w) = (unit(doc), wire_body(2.0, 3.0, doc));
    close(&wires(&run(&a, &w, BooleanOp::Union, doc)), &[(1.0, false)]);
    assert!(wires(&run(&a, &w, BooleanOp::Subtract, doc)).is_empty());
    assert!(wires(&run(&a, &w, BooleanOp::Intersect, doc)).is_empty());
}

#[test]
fn a_wire_of_b_inside_a_is_kept_by_a_subtraction_and_an_intersection() {
    let doc = Document::default();
    let (a, w) = (unit(doc), wire_body(0.2, 0.8, doc));
    assert!(wires(&run(&a, &w, BooleanOp::Union, doc)).is_empty());
    // a - w is a, with w in its material; a ∩ w has no solid, w is in the outside.
    let sub = run(&a, &w, BooleanOp::Subtract, doc);
    assert_eq!(sub.faces().count(), 6);
    close(&wires(&sub), &[(0.6, true)]);
    let int = run(&a, &w, BooleanOp::Intersect, doc);
    assert_eq!(int.faces().count(), 0);
    close(&wires(&int), &[(0.6, false)]);
}

#[test]
fn a_wire_of_b_through_a_is_cut_at_the_faces() {
    let doc = Document::default();
    let (a, w) = (unit(doc), wire_body(-1.0, 2.0, doc));
    // [-1, 0] and [1, 2] outside, [0, 1] inside.
    close(
        &wires(&run(&a, &w, BooleanOp::Union, doc)),
        &[(1.0, false), (1.0, false)],
    );
    close(
        &wires(&run(&a, &w, BooleanOp::Subtract, doc)),
        &[(1.0, true)],
    );
}

#[test]
fn a_wire_of_a_is_cut_where_b_crosses_it() {
    let doc = Document::default();
    let a = with_wire(&unit(doc), 0.2, 0.8, true, doc);
    let b = cuboid([0.5; 3], [1.5; 3], doc);
    // The wire crosses b's face x = 0.5: [0.2, 0.5] outside b, [0.5, 0.8] inside b.
    for (op, faces) in [
        (BooleanOp::Union, 18),
        (BooleanOp::Subtract, 9),
        (BooleanOp::Intersect, 6),
    ] {
        let r = run(&a, &b, op, doc);
        assert!(
            r.faces().count() >= 6 && r.faces().count() <= faces,
            "{op:?}"
        );
        let w = wires(&r);
        close(&w, &[(0.3, true)]);
    }
}

#[test]
fn the_solid_part_is_what_the_operands_without_wires_give() {
    let doc = Document::default();
    let plain = unit(doc);
    let a = with_wire(&plain, 0.2, 0.8, true, doc);
    let b = cuboid([0.5; 3], [1.5; 3], doc);
    for op in [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect] {
        let (with, without) = (run(&a, &b, op, doc), run(&plain, &b, op, doc));
        assert_eq!(with.faces().count(), without.faces().count(), "{op:?}");
        assert_eq!(with.edges().count() - 1, without.edges().count(), "{op:?}");
    }
}

#[test]
fn lone_vertices_follow_the_same_rule() {
    let doc = Document::default();
    let a = unit(doc);
    let inside = lone_body([0.5; 3], doc);
    assert!(inside.faces().next().is_none());
    // b's lone vertex at the middle of a: dropped by a union, kept by a subtraction.
    assert!(lone(&run(&a, &inside, BooleanOp::Union, doc)).is_empty());
    assert_eq!(
        lone(&run(&a, &inside, BooleanOp::Subtract, doc)),
        vec![true]
    );
    // a's own lone vertex in b's void: kept by a union and a subtraction, dropped by an
    // intersection.
    let a2 = with_lone(&a, [0.25; 3], true, doc);
    let b = cuboid([0.5; 3], [1.5; 3], doc);
    assert_eq!(lone(&run(&a2, &b, BooleanOp::Union, doc)), vec![true]);
    assert_eq!(lone(&run(&a2, &b, BooleanOp::Subtract, doc)), vec![true]);
    assert!(lone(&run(&a2, &b, BooleanOp::Intersect, doc)).is_empty());
}

/// The unit block with a wire from its corner at the origin out along -x to (-1, 0, 0), in
/// the shell that holds the faces: the wire shares the face shell's vertex.
fn hanging_wire(doc: Document) -> Brep {
    let a = unit(doc);
    let mut d = a.edit();
    let s = a.vertices().find(|v| v.point() == pt([0.0; 3])).unwrap();
    let curve =
        Curve::Line(Line::new(s.point(), scx_num::vector3d::Vec3::new(-1.0, 0.0, 0.0)).unwrap());
    let interval = Extent1d::new(0.0, 1.0).unwrap();
    let e = d.add_vertex(VertexRecord::new(curve.point(1.0))).unwrap();
    let edge = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve { curve, interval },
            [s.id(), e],
        ))
        .unwrap();
    let shell = a
        .shells()
        .find(|s| s.faces().next().is_some() && !s.region().is_solid())
        .unwrap()
        .id();
    d.shell_mut(shell).unwrap().wires.push(edge);
    d.finish(&doc)
        .map_err(|u| format!("{:?}", u.cause))
        .unwrap()
        .0
}

/// The wire edges of `body` that share a vertex with a face, as (length, whether in a
/// solid region), each checked to lie in a shell that also holds faces.
fn attached(body: &Brep) -> Vec<(f64, bool)> {
    let mut out = Vec::new();
    for s in body.shells() {
        for &e in &s.record().wires {
            let ed = body.edge(e).unwrap();
            let at_face = [ed.start(), ed.end()]
                .iter()
                .any(|v| v.edges().any(|x| !x.is_wire()));
            if !at_face {
                continue;
            }
            assert!(
                s.faces().next().is_some(),
                "{e}: attached wire in a wire shell"
            );
            let EdgeShape::Curve { interval, .. } = ed.shape() else {
                panic!("not a curve")
            };
            out.push((interval.length(), s.region().is_solid()));
        }
    }
    out
}

/// PF1294 (the pin's `intersect_topology` meets wire edges in any shell): a wire hanging off
/// a vertex of a face shell is cut and placed as any wire; where the result keeps the vertex,
/// the kept stretch stays on it, in the result's face shell of the stretch's region.
#[test]
fn a_wire_hanging_off_a_kept_face_vertex_stays_on_it() {
    let doc = Document::default();
    let a = hanging_wire(doc);
    let b = cuboid([0.5; 3], [1.5; 3], doc);
    // The corner is far from b: a union and a subtraction keep it and the whole wire, in
    // the outside; an intersection drops both (the wire lies in b's void).
    for op in [BooleanOp::Union, BooleanOp::Subtract] {
        let r = run(&a, &b, op, doc);
        close(&attached(&r), &[(1.0, false)]);
        close(&wires(&r), &[(1.0, false)]);
    }
    assert!(wires(&run(&a, &b, BooleanOp::Intersect, doc)).is_empty());
}

/// A block over the corner takes the vertex away: the wire's stretch inside it goes, and the
/// stretch beyond is kept as a wire of its own shell.
#[test]
fn a_wire_whose_face_vertex_is_cut_away_is_kept_free() {
    let doc = Document::default();
    let a = hanging_wire(doc);
    let b = cuboid([-0.5; 3], [0.5; 3], doc);
    let r = run(&a, &b, BooleanOp::Subtract, doc);
    assert!(attached(&r).is_empty());
    close(&wires(&r), &[(0.5, false)]);
}

fn vertical_wire(at: [f64; 2], doc: Document) -> Brep {
    let l = Line::new(
        pt([at[0], at[1], 0.0]),
        scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    wire(&Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap(), &doc).unwrap()
}

fn with_cx<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

#[test]
fn combine_keeps_the_wires_as_boolean_does() {
    let doc = Document::default();
    let (a, w) = (unit(doc), wire_body(-1.0, 2.0, doc));
    let got = with_cx(doc, |cx| {
        crate::combine(&a, &w, &crate::Rule::of(BooleanOp::Union), cx).unwrap()
    });
    close(&wires(&got.body), &[(1.0, false), (1.0, false)]);
    let got = with_cx(doc, |cx| {
        crate::combine(&a, &w, &crate::Rule::of(BooleanOp::Subtract), cx).unwrap()
    });
    close(&wires(&got.body), &[(1.0, true)]);
}

#[test]
fn merge_keeps_the_wires_of_every_operand_its_selection_keeps() {
    let doc = Document::default();
    let a = unit(doc);
    let b = cuboid([3.0, 0.0, 0.0], [4.0, 1.0, 1.0], doc);
    // A wire from x = 0.5 to x = 3.5 along the middle: inside a, the gap, inside b.
    let w = wire_body(0.5, 3.5, doc);
    let merged = with_cx(doc, |cx| crate::merge(&[&a, &b, &w], cx).unwrap());
    let union = with_cx(doc, |cx| {
        merged
            .select(&crate::Rule::of(BooleanOp::Union), cx)
            .unwrap()
    });
    // Only the gap (x from 1 to 3) is outside both blocks.
    close(&wires(&union.body), &[(2.0, false)]);
}

#[test]
fn boolean_all_folds_operand_wires_through() {
    let doc = Document::default();
    let a = unit(doc);
    let b = cuboid([3.0, 0.0, 0.0], [4.0, 1.0, 1.0], doc);
    let w = wire_body(0.5, 3.5, doc);
    let got = with_cx(doc, |cx| {
        crate::boolean_all(&a, &[&b, &w], BooleanOp::Union, cx).unwrap()
    });
    close(&wires(&got.body), &[(2.0, false)]);
}

#[test]
fn a_wire_along_an_edge_the_selection_removes_is_kept_as_a_wire() {
    let doc = Document::default();
    // Two blocks sharing the face x = 1; their union removes the edge x = 1, y = 0.
    let a = unit(doc);
    let b = cuboid([1.0, 0.0, 0.0], [2.0, 1.0, 1.0], doc);
    let w = vertical_wire([1.0, 0.0], doc);
    let merged = with_cx(doc, |cx| crate::merge(&[&a, &b, &w], cx).unwrap());
    let union = with_cx(doc, |cx| {
        merged
            .select(&crate::Rule::of(BooleanOp::Union), cx)
            .unwrap()
    });
    let kept = wires(&union.body);
    assert_eq!(kept.len(), 1, "{kept:?}");
    assert!((kept[0].0 - 1.0).abs() < 1e-9);
    // A subtraction does not keep the tool's wire along an edge.
    let sub = with_cx(doc, |cx| {
        merged
            .select(&crate::Rule::of(BooleanOp::Subtract), cx)
            .unwrap()
    });
    assert!(wires(&sub.body).is_empty());
}
