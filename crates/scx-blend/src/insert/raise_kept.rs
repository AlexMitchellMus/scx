// Written for solidcorex. Apache-2.0.
//! An accuracy a join of fans raised is on the blend's report whichever way the blend ends (row `PF11811`): with
//! no closed face's seam to cut, and with one, which finishes the body again.

use super::{
    BlendAsk, BlendOptions, Blended, Changes, Done, Report, Warning, WarningKind, blend_asked,
    seams_across,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{NotHonoured, PlainCx, Raise};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, VertexId, compound};
use scx_num::cert::Recorded;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn cube(lo: [f64; 3]) -> Brep {
    let [x, y, z] = lo;
    let at = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [mm(1.0); 3];
    made::block(&at, size, &Document::default()).unwrap().body
}

/// Where the corner of the first cube is, and that of the one beside it.
const FIRST: Point3 = Point3::new(101.0, 1.0, 1.0);
const BESIDE: Point3 = Point3::new(101.0, 1.01, 1.0);

/// `body` with three unit cubes clear of it, their corners close together. The one at [`FIRST`] is exact. One
/// 0.008 from it reaches the ends of its own edges, 0.016 from the first, by an accuracy of 0.01. The third, at
/// [`BESIDE`], is exact, 0.01 from the first and out of reach of it as it is; its id is the lower.
fn with_corners(body: &[&Brep]) -> (Brep, [VertexId; 2]) {
    let doc = Document::default();
    let (first, wide) = (cube([100.0, 0.0, 0.0]), cube([101.016, 1.0, 1.0]));
    let beside = cube([100.0, 1.01, 0.0]);
    let all = [body, &[&beside, &first, &wide]].concat();
    let (all, _) = compound(&all, &doc).unwrap();
    let at = |p: Point3| {
        let mut near = all.vertices().filter(|v| v.point().distance(p) < 1e-9);
        near.next().unwrap().id()
    };
    let ids = [at(FIRST), at(BESIDE)];
    assert!(ids[1] < ids[0]);
    let mut draft = all.edit();
    let moved = draft
        .vertex_mut(at(Point3::new(101.016, 1.0, 1.0)))
        .unwrap();
    moved.point = Point3::new(101.008, 1.0, 1.0);
    moved.accuracy = Recorded::measured(mm(0.01)).map(std::sync::Arc::new);
    let all = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (all, ids)
}

/// Whether `r` says that `v` went from exact to `after`, what it has on `body`.
fn raised_to(body: &Brep, r: &Raise, v: VertexId, after: f64) -> bool {
    let has = body.vertex(v).unwrap().accuracy().unwrap().acc;
    r.entity == Entity::Vertex(v)
        && r.before == Accuracy::ZERO
        && r.after == has
        && (has.length().mm() - after).abs() < 1e-9
}

/// The vertex raised by the first join is taken in by the vertex of the second: the one that is left has the
/// raise, once, to what both joins need. What the blend had said before is said still, and all the work is counted.
#[test]
fn a_raise_goes_on_to_the_vertex_a_later_join_keeps() {
    let doc = Document::default();
    let (body, [_, beside]) = with_corners(&[]);
    let edge = body.edges().next().unwrap().id();
    let before = Warning {
        entity: Entity::Edge(edge),
        kind: WarningKind::PickNotHonoured {
            why: NotHonoured::TakenByRound { by: None },
        },
    };
    let blend = |body: Brep| {
        let report = Report::new(vec![before], Vec::new(), Vec::new(), 7);
        let done = Done::new(body, Changes::default(), report);
        Blended::new(done, Vec::new(), Vec::new())
    };
    let join = |points: &[Point3]| {
        let (cx, body) = (&mut PlainCx::new(), body.clone());
        crate::blended_fans::join(Changes::default(), points, blend(body), &mut cx.cx(&doc))
            .unwrap()
            .done
    };
    let done = join(&[FIRST, BESIDE]);
    let [r] = &done.report.raised[..] else {
        panic!("{:?}", done.report.raised);
    };
    let after = fmath::hypot(0.016, 0.01);
    assert!(raised_to(&done.body, r, beside, after), "{r:?}");
    let mut said = vec![
        before,
        Warning {
            entity: Entity::Vertex(beside),
            kind: WarningKind::AccuracyRaised,
        },
    ];
    said.sort();
    assert_eq!(done.report.warnings, said);
    // five units an edge taken on: three, and then the six the first has by then
    assert_eq!(done.report.work, 7 + 15 + 30);
}

/// A plate with a pin on its side and a hole beside the pin's seam: the edge of the hole on the pin, whose round
/// runs across the seam (the part of `round_across_the_seam` in `tests/seam_band.rs`).
fn beside_a_seam() -> (Brep, Point3) {
    let doc = Document::default();
    let plate = made::block(&Frame::WORLD, [mm(40.0), mm(40.0), mm(10.0)], &doc).unwrap();
    let (s, c) = fmath::sin_cos(112.0_f64.to_radians());
    let out = Frame::new(Point3::new(20.0, 0.0, 5.0), -Vec3::Y, Vec3::new(c, 0.0, s)).unwrap();
    let pin = made::cylinder(&out, mm(3.0), mm(20.0), &doc).unwrap();
    let up = Frame::new(Point3::new(20.0, -10.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let hole = made::cylinder(&up, mm(1.0), mm(20.0), &doc).unwrap();
    let op = |a: &Brep, b: &Brep, op| {
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    };
    let joined = op(&plate.body, &pin.body, BooleanOp::Union);
    let body = op(&joined, &hole.body, BooleanOp::Subtract);
    (body, Point3::new(20.0, -9.0, 8.0))
}

/// The edge whose curve comes nearest `p`.
fn nearest(body: &Brep, p: Point3) -> EdgeId {
    let off = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|k| interval.min() + interval.length() * f64::from(k) / 64.0)
            .map(|t| curve.point(t).distance(p))
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    let least = body.edges().min_by(|a, b| off(a).total_cmp(&off(b)));
    least.unwrap().id()
}

/// A blend elsewhere on the body has its band run across a seam, which is cut after the join: the raise, its
/// warning and the work are there after the cut as before it.
#[test]
fn a_raise_outlives_the_cut_of_a_seam_elsewhere() {
    let doc = Document::default();
    let (part, at) = beside_a_seam();
    let (body, [first, _]) = with_corners(&[&part]);
    let ask = BlendAsk {
        edges: vec![nearest(&body, at)],
        size: crate::Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let opts = BlendOptions::default();
    let blended = blend_asked(
        &body,
        core::slice::from_ref(&ask),
        &opts,
        crate::plan::Earlier::default(),
        cx,
    )
    .unwrap();
    let work = blended.done.report.work;
    let joined = crate::blended_fans::join(Changes::default(), &[FIRST], blended, cx).unwrap();
    let edges = joined.done.body.edges().len();
    assert_eq!(joined.done.report.work, work + 15);
    let out = seams_across(joined, cx).unwrap().done;
    assert!(out.body.edges().len() > edges, "no seam was cut");
    let [r] = &out.report.raised[..] else {
        panic!("{:?}", out.report.raised);
    };
    assert!(raised_to(&out.body, r, first, 0.016), "{r:?}");
    let told = Warning {
        entity: Entity::Vertex(first),
        kind: WarningKind::AccuracyRaised,
    };
    assert!(out.report.warnings.contains(&told));
    assert_eq!(out.report.work, work + 15);
}
