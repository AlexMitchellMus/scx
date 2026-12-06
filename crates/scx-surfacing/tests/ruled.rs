// Written for solidcorex. Apache-2.0.
//! Ruled strips off a body's edge chain (`scx_surfacing::ruled`, row `KC-23`), judged against
//! closed forms: the pin's (SolidCraft kernel `surface_ruled`) tests carried over, a straight
//! edge in every mode, a circle in every mode, a closed chain round a block's top mitred and
//! rounded, an inside corner cut back, a free strip's far curve and its handles, and the
//! refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_bodyq::face_normal_at;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surfacing::ruled::{
    Corners, Piece, RuledStrip, Rulings, StripError, StripRefusal, far_handles, ruled_strip,
};
use scx_testkit::bodies::made::{Span, block, cylinder, extrude};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge of `b` whose middle is nearest `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let m = curve.point(0.5 * (interval.min() + interval.max()));
            Some((m.distance(q), e.id()))
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The edges of `b` with a point within 1e-6 of each of `qs`, once each.
fn edges_through(b: &Brep, qs: &[Point3]) -> Vec<EdgeId> {
    let mut out = Vec::new();
    for &q in qs {
        let e = edge_at(b, q);
        if !out.contains(&e) {
            out.push(e);
        }
    }
    out
}

/// The face of `b` whose surface passes through `q` (the first in id order).
fn face_through(b: &Brep, q: Point3) -> FaceId {
    b.faces()
        .map(scx_brep::Face::id)
        .find(|&f| {
            face_normal_at(b, f, q, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
                .is_some()
        })
        .unwrap()
}

fn strip(rulings: Rulings, distance: f64, face: FaceId) -> RuledStrip {
    RuledStrip {
        face: Some(face),
        ..RuledStrip::new(distance, rulings)
    }
}

fn cube() -> Brep {
    block(&Frame::WORLD, [mm(10.0); 3], &doc()).unwrap().body
}

/// The box of a body's vertices.
fn vertex_box(b: &Brep) -> (Point3, Point3) {
    let mut lo = p(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = p(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for vx in b.vertices() {
        let q = vx.point();
        lo = p(lo.x.min(q.x), lo.y.min(q.y), lo.z.min(q.z));
        hi = p(hi.x.max(q.x), hi.y.max(q.y), hi.z.max(q.z));
    }
    (lo, hi)
}

/// Edges with two faces.
fn shared(b: &Brep) -> usize {
    b.edges().filter(|e| e.fins().len() == 2).count()
}

/// A straight edge (a block's top front edge, 10 long) with a strip 4 wide in every mode: a
/// 10 x 4 plane each time, leaving the edge the way the mode says (the pin's
/// `a_straight_edge_in_every_mode`).
#[test]
fn a_straight_edge_in_every_mode() {
    let b = cube();
    let edge = [edge_at(&b, p(5.0, 0.0, 10.0))];
    let (top, front) = (
        face_through(&b, p(5.0, 5.0, 10.0)),
        face_through(&b, p(5.0, 0.0, 5.0)),
    );
    let (s30, c30) = (30f64.to_radians().sin(), 30f64.to_radians().cos());
    let (s10, c10) = (10f64.to_radians().sin(), 10f64.to_radians().cos());
    let cases: [(RuledStrip, Point3, Point3); 7] = [
        (
            strip(Rulings::Normal, 4.0, top),
            p(0.0, 0.0, 10.0),
            p(10.0, 0.0, 14.0),
        ),
        (
            strip(Rulings::Tangent, 4.0, top),
            p(0.0, -4.0, 10.0),
            p(10.0, 0.0, 10.0),
        ),
        (
            strip(
                Rulings::Angle {
                    angle: 30f64.to_radians(),
                    reference: None,
                },
                4.0,
                top,
            ),
            p(0.0, -4.0 * s30, 10.0),
            p(10.0, 0.0, 10.0 + 4.0 * c30),
        ),
        (
            strip(
                Rulings::Angle {
                    angle: 10f64.to_radians(),
                    reference: Some(Vec3::Z),
                },
                4.0,
                front,
            ),
            p(0.0, -4.0 * s10, 10.0),
            p(10.0, 0.0, 10.0 + 4.0 * c10),
        ),
        (
            strip(Rulings::Direction(v(0.0, -3.0, 3.0)), 4.0, top),
            p(0.0, -4.0 * FRAC_1_SQRT_2, 10.0),
            p(10.0, 0.0, 10.0 + 4.0 * FRAC_1_SQRT_2),
        ),
        (
            strip(Rulings::Normal, 4.0, front),
            p(0.0, -4.0, 10.0),
            p(10.0, 0.0, 10.0),
        ),
        (
            RuledStrip {
                flip: true,
                ..strip(Rulings::Normal, 4.0, top)
            },
            p(0.0, 0.0, 6.0),
            p(10.0, 0.0, 10.0),
        ),
    ];
    for (r, lo, hi) in cases {
        let s = with_cx(|cx| ruled_strip(&b, &edge, &r, cx)).unwrap();
        let body = &s.done.body;
        assert_eq!(body.faces().len(), 1, "{r:?}");
        assert!(rel(area_of(body), 40.0) < 1e-9, "{r:?}: {}", area_of(body));
        let (l, h) = vertex_box(body);
        assert!(
            l.distance(lo) < 1e-9 && h.distance(hi) < 1e-9,
            "{r:?}: {l:?} {h:?}"
        );
        assert!(
            matches!(
                body.faces().next().unwrap().surface(),
                scx_surface::Surface::Plane(_)
            ),
            "{r:?}"
        );
        assert_eq!(s.free, vec![false]);
        assert_eq!(s.pieces, vec![Piece::Strip(edge[0])]);
    }
}

/// A circle (a cylinder's top rim, radius 10) with a strip 4 wide in every mode, from the top
/// face: a cylinder 2 pi 10 4 up its normal, a ring pi (14^2 - 10^2) across it, a cone
/// pi 4 (2 10 + 4 sin 30) at 30 degrees, the cylinder again along +Z; from the side face its
/// normal makes the ring and its tangent the cylinder (the pin's `a_circle_in_every_mode`).
/// A strip on a closed edge is two halves here, sharing their sides.
#[test]
fn a_circle_in_every_mode() {
    let made = cylinder(&Frame::WORLD, mm(10.0), mm(20.0), &doc()).unwrap();
    let c = made.body;
    let (top, side) = (made.faces.top, made.faces.wall);
    // the top face's rim
    let rim: Vec<EdgeId> = c.face(top).unwrap().uses().map(|u| u.edge().id()).collect();
    let cylinder_area = 2.0 * PI * 10.0 * 4.0;
    let ring = PI * (14.0 * 14.0 - 100.0);
    let cases = [
        (strip(Rulings::Normal, 4.0, top), cylinder_area),
        (strip(Rulings::Tangent, 4.0, top), ring),
        (
            strip(
                Rulings::Angle {
                    angle: 30f64.to_radians(),
                    reference: None,
                },
                4.0,
                top,
            ),
            PI * 4.0 * 22.0,
        ),
        (
            strip(Rulings::Direction(v(0.0, 0.0, 2.0)), 4.0, top),
            cylinder_area,
        ),
        (strip(Rulings::Normal, 4.0, side), ring),
        (strip(Rulings::Tangent, 4.0, side), cylinder_area),
    ];
    for (r, want) in cases {
        let s = with_cx(|cx| ruled_strip(&c, &rim, &r, cx)).unwrap();
        let body = &s.done.body;
        assert!(
            rel(area_of(body), want) < 1e-6,
            "{r:?}: {} vs {want}",
            area_of(body)
        );
        assert!(s.free.iter().all(|f| !f), "{r:?}");
        // the strip closes round: every side edge is shared
        let faces = body.faces().len();
        assert_eq!(shared(body), faces, "{r:?}");
    }
}

/// A closed chain round a block's top (10 x 10), 2 wide: corners join with no gap or overlap.
/// Up the normal the strips share their corner edges (area 4 10 2). Across the top, mitred
/// they make a 14 x 14 frame less the top; rounded, 4 10 2 plus a quarter disc at each
/// corner. At 45 degrees mitred, four trapezoids 2 (10 + sqrt 2); rounded, quarter cones
/// pi sqrt 2 2 (the pin's `a_closed_chain_round_a_box_top`).
#[test]
fn a_closed_chain_round_a_box_top() {
    let b = cube();
    let rim = edges_through(
        &b,
        &[
            p(5.0, 0.0, 10.0),
            p(10.0, 5.0, 10.0),
            p(5.0, 10.0, 10.0),
            p(0.0, 5.0, 10.0),
        ],
    );
    let top = face_through(&b, p(5.0, 5.0, 10.0));
    let round = |m: Rulings| RuledStrip {
        corners: Corners::Round,
        ..strip(m, 2.0, top)
    };
    let angle = Rulings::Angle {
        angle: PI / 4.0,
        reference: None,
    };
    let h = 2.0 * FRAC_1_SQRT_2;
    let cases = [
        (strip(Rulings::Normal, 2.0, top), 80.0, 4, 4),
        (strip(Rulings::Tangent, 2.0, top), 14.0 * 14.0 - 100.0, 4, 4),
        (round(Rulings::Tangent), 80.0 + PI * 4.0, 8, 8),
        (strip(angle, 2.0, top), 80.0 + 4.0 * 2.0 * h, 4, 4),
        (round(angle), 80.0 + PI * h * 2.0, 8, 8),
    ];
    for (r, want, faces, joins) in cases {
        let s = with_cx(|cx| ruled_strip(&b, &rim, &r, cx)).unwrap();
        let body = &s.done.body;
        assert!(
            rel(area_of(body), want) < 1e-6,
            "{r:?}: {} vs {want}",
            area_of(body)
        );
        assert_eq!((body.faces().len(), shared(body)), (faces, joins), "{r:?}");
        assert_eq!(s.pieces.len(), faces);
    }
}

/// An inside corner (an L-shaped prism's top: 20 x 10 and 10 x 10) is cut back, mitred or
/// rounded: across the top 2 wide, the mitred frame is 24 x 24 less a 10 x 10 notch less the
/// L (476 - 300); rounded, the five outside corners are quarter discs and the inside one stays
/// mitred (80 2 - 2^2 + 5 pi 2^2 / 4) (the pin's `an_inside_corner_is_cut_back`).
#[test]
fn an_inside_corner_is_cut_back() {
    let d = doc();
    let pts = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
        (10.0, 10.0),
        (10.0, 20.0),
        (0.0, 20.0),
    ];
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::Line {
                start: Point2::new(a.0, a.1),
                end: Point2::new(b.0, b.1),
            }
        })
        .collect();
    let region = Region::new(segs, Vec::new(), d.resolution()).unwrap();
    let made = extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &d).unwrap();
    let ell = made.body;
    let rim = edges_through(
        &ell,
        &[
            (10.0, 0.0),
            (20.0, 5.0),
            (15.0, 10.0),
            (10.0, 15.0),
            (5.0, 20.0),
            (0.0, 10.0),
        ]
        .map(|(x, y)| p(x, y, 10.0)),
    );
    let top = made.faces.end;
    let mitre =
        with_cx(|cx| ruled_strip(&ell, &rim, &strip(Rulings::Tangent, 2.0, top), cx)).unwrap();
    assert!(
        rel(area_of(&mitre.done.body), 176.0) < 1e-9,
        "{}",
        area_of(&mitre.done.body)
    );
    let r = RuledStrip {
        corners: Corners::Round,
        ..strip(Rulings::Tangent, 2.0, top)
    };
    let round = with_cx(|cx| ruled_strip(&ell, &rim, &r, cx)).unwrap();
    let want = 156.0 + 5.0 * PI;
    assert!(
        rel(area_of(&round.done.body), want) < 1e-6,
        "{} vs {want}",
        area_of(&round.done.body)
    );
}

/// A saddle (the bilinear patch of a twisted quadrilateral): its normal turns along a straight
/// edge, so the strip up it is ruled to a far curve of its own, from corner to corner, which
/// its handles move (the pin's `a_strip_off_a_curved_face_is_ruled_to_its_far_curve`, on a
/// saddle in place of the pin's patched cup). The fit is Sampled (`Owed::RuledFarCurve`); its
/// distance from the rulings' ends is measured here.
#[test]
fn a_strip_off_a_curved_face_is_ruled_to_its_far_curve() {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 5.0],
        ],
    )
    .unwrap();
    let surface = NurbsSurface::new(k(), k(), net, None).unwrap();
    let saddle = with_cx(|cx| scx_make::nurbs_sheet(surface, None, cx)).unwrap();
    let (b, face) = (saddle.body, saddle.faces);
    // the edge v = 0 (y = 0, z = 0): the normal there turns from +z towards -y as x grows
    let edge = [edge_at(&b, p(5.0, 0.0, 0.0))];
    let r = strip(Rulings::Normal, 3.0, face);
    let s = with_cx(|cx| ruled_strip(&b, &edge, &r, cx)).unwrap();
    assert_eq!(s.done.body.faces().len(), 1);
    assert_eq!(s.free, vec![true]);
    let owed = s
        .done
        .report
        .warnings
        .iter()
        .any(|w| format!("{w:?}").contains("RuledFarCurve"));
    assert!(
        owed,
        "the fit is recorded owed: {:?}",
        s.done.report.warnings
    );
    let handles = with_cx(|cx| far_handles(&b, &edge, &r, cx)).unwrap();
    let [Some(h)] = handles.as_slice() else {
        panic!("one free strip: {handles:?}")
    };
    assert_eq!(h.len(), 2, "the cubic's two interior control points");
    // the far curve's ends are the rulings' ends: the normal at each end times 3
    let ends = [
        p(0.0, 0.0, 3.0),
        p(10.0, 0.0, 0.0) + v(0.0, -5.0, 10.0) * (3.0 / 125f64.sqrt()),
    ];
    let far_ends: Vec<Point3> = s
        .done
        .body
        .vertices()
        .map(scx_brep::Vertex::point)
        .filter(|q| q.z > 1e-9 || q.y < -1e-9)
        .collect();
    for e in ends {
        assert!(
            far_ends.iter().any(|q| q.distance(e) < 1e-9),
            "{e:?} in {far_ends:?}"
        );
    }
    // the fit's distance from the rulings' ends (10u, -3u/r, 6/r), r = sqrt(u^2 + 4), over the
    // edge: the far edge is the one edge whose ends are both off the base
    let far = s
        .done
        .body
        .edges()
        .find_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            (a.z > 1e-9 && b.z > 1e-9).then(|| (curve.clone(), interval))
        })
        .unwrap();
    let on_far: Vec<Point3> = (0..=4000)
        .map(|i| {
            far.0
                .point(far.1.min() + (far.1.max() - far.1.min()) * f64::from(i) / 4000.0)
        })
        .collect();
    let deviation = (0..=100)
        .map(|i| {
            let u = f64::from(i) / 100.0;
            let r = (u * u + 4.0).sqrt();
            let want = p(10.0 * u, -3.0 * u / r, 6.0 / r);
            on_far
                .iter()
                .map(|q| q.distance(want))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max);
    println!("far curve deviation from the rulings' ends: {deviation:e}");
    // measured 8.5e-2 on a 3 wide strip (the pin's fit, two free control points, faired)
    assert!(deviation < 0.1, "{deviation}");
    // the given handles are taken as they are: lifting them 1 mm in z moves the far edge
    let lifted: Vec<Point3> = h.iter().map(|q| *q + v(0.0, 0.0, 1.0)).collect();
    let moved = RuledStrip {
        handles: vec![Some(lifted.clone())],
        ..r.clone()
    };
    let again = with_cx(|cx| far_handles(&b, &edge, &moved, cx)).unwrap();
    assert_eq!(again, vec![Some(lifted)]);
    let built = with_cx(|cx| ruled_strip(&b, &edge, &moved, cx)).unwrap();
    assert!(area_of(&built.done.body) > 0.0);
    // wrong handle counts and handles for an exact strip are refused
    let short = RuledStrip {
        handles: vec![Some(vec![p(0.0, 0.0, 0.0)])],
        ..r
    };
    assert_eq!(
        with_cx(|cx| ruled_strip(&b, &edge, &short, cx)).unwrap_err(),
        StripError::Refused(StripRefusal::Handles { strip: 0, want: 2 })
    );
    let c = cube();
    let e = [edge_at(&c, p(5.0, 0.0, 10.0))];
    let exact = RuledStrip {
        handles: vec![Some(vec![p(0.0, 0.0, 0.0)])],
        ..strip(Rulings::Normal, 2.0, face_through(&c, p(5.0, 5.0, 10.0)))
    };
    assert_eq!(
        with_cx(|cx| ruled_strip(&c, &e, &exact, cx)).unwrap_err(),
        StripError::Refused(StripRefusal::HandlesForExact { strip: 0 })
    );
}

/// Settings the pin refuses are refused here, typed (the pin's
/// `hostile_settings_are_refused`).
#[test]
fn hostile_settings_are_refused() {
    let b = cube();
    let edge = [edge_at(&b, p(5.0, 0.0, 10.0))];
    let top = face_through(&b, p(5.0, 5.0, 10.0));
    let refusal =
        |r: RuledStrip, edges: &[EdgeId]| with_cx(|cx| ruled_strip(&b, edges, &r, cx)).unwrap_err();
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e7] {
        assert!(matches!(
            refusal(strip(Rulings::Normal, d, top), &edge),
            StripError::Refused(StripRefusal::Distance(_))
        ));
    }
    for a in [f64::NAN, 7.0, -7.0] {
        let r = strip(
            Rulings::Angle {
                angle: a,
                reference: None,
            },
            2.0,
            top,
        );
        assert!(matches!(
            refusal(r, &edge),
            StripError::Refused(StripRefusal::Angle(_))
        ));
    }
    assert_eq!(
        refusal(strip(Rulings::Direction(Vec3::ZERO), 2.0, top), &edge),
        StripError::Refused(StripRefusal::NoDirection)
    );
    // a fixed direction along the edge
    assert_eq!(
        refusal(strip(Rulings::Direction(Vec3::X), 2.0, top), &edge),
        StripError::Refused(StripRefusal::RulingAlongEdge(edge[0]))
    );
    assert_eq!(
        refusal(strip(Rulings::Normal, 2.0, top), &[]),
        StripError::Refused(StripRefusal::Edges(0))
    );
    // three edges at a corner branch
    let corner = edges_through(
        &b,
        &[p(5.0, 0.0, 10.0), p(0.0, 5.0, 10.0), p(0.0, 0.0, 5.0)],
    );
    assert!(matches!(
        refusal(strip(Rulings::Normal, 2.0, top), &corner),
        StripError::Refused(StripRefusal::Branches(_))
    ));
    // two edges that do not meet
    let apart = edges_through(&b, &[p(5.0, 0.0, 10.0), p(5.0, 10.0, 0.0)]);
    assert_eq!(
        refusal(strip(Rulings::Normal, 2.0, top), &apart),
        StripError::Refused(StripRefusal::NotOneChain)
    );
}
