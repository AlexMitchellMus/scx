// Written for solidcorex. Apache-2.0.
//! A planar face bounded by a free-form (NURBS) edge read by scx-boolean's planar layer: the
//! pin's `prism::read::read_pieces` for a planar face's edge, here
//! `scx_planar::edge_segment` called from the face reading (area-surf4 slice 2).
//!
//! Truths: an extruded cubic profile's caps are its region on their planes (the region's own
//! exact area, a cubic segment kept as the cubic it is), with outward normals; a planar
//! Boolean of the section sheet with a square sheet keeps the closed-form areas, its cubic
//! stretch carried as the operand's NURBS curve; the section across the wall is the profile again. No answer is read from the pin.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{BooleanOp, planar, planar_faces_on, plane_section_regions, section};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn frame_at(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A 10 mm square whose top side is a cubic bulging up to y = 12.25, symmetric about x = 5.
fn bulged() -> Region {
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
        Segment::cubic(p(10.0, 10.0), p(7.0, 13.0), p(3.0, 13.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    Region::new(outer, vec![], Document::default().resolution()).unwrap()
}

fn prism(r: &Region, z: [f64; 2]) -> Brep {
    extrude(
        r,
        &frame_at(0.0),
        Span::new(Length::from_mm(z[0]), Length::from_mm(z[1])),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

#[track_caller]
fn near(got: f64, want: f64, tol: f64) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{got} against {want}"
    );
}

/// The cubic's bulge over its chord: the Bezier from (10, 10) to (0, 10) through (7, 13),
/// (3, 13) has `y - 10 = 9 t (1 - t)` and `x' = -(9 + 6 t - 6 t^2)`, so the area between it
/// and the chord is `integral_0^1 9 t (1 - t) (9 + 6 t - 6 t^2) dt = 153/10`.
const BULGE: f64 = 15.3;

#[test]
fn a_cubic_capped_prism_s_caps_are_its_region() {
    let r = bulged();
    near(r.area(), 100.0 + BULGE, 1e-12);
    let b = prism(&r, [0.0, 5.0]);
    for (z, up) in [(5.0, 1.0), (0.0, -1.0)] {
        let on = planar_faces_on(&b, &Plane::new(frame_at(z))).unwrap();
        assert_eq!(on.len(), 1, "cap at z = {z}");
        near(on[0].outward.unwrap().z, up, 1e-15);
        near(on[0].region.area(), 100.0 + BULGE, 1e-12);
        // the free-form edge stays the cubic it is: no chords, no line
        let cubics = on[0]
            .region
            .outer()
            .segments()
            .iter()
            .filter(|s| matches!(s, Segment::Cubic { .. }))
            .count();
        assert_eq!(cubics, 1, "cap at z = {z}");
    }
}

#[test]
fn a_cubic_capped_prism_s_section_is_its_region() {
    let doc = Document::default();
    let b = prism(&bulged(), [0.0, 5.0]);
    let got = plane_section_regions(&b, &Plane::new(frame_at(2.5)), &mut PlainCx::new().cx(&doc))
        .unwrap();
    assert_eq!(got.len(), 1);
    near(got[0].area(), 100.0 + BULGE, 1e-12);
}

/// The planar Boolean of a section sheet with the cubic side and a coplanar square sheet
/// over [5, 15]^2: the cubic is cut by its chords and put back exact, its result edges the
/// operand's own NURBS curve over a stretch of it. The square covers the bulged square's
/// corner [5, 10]^2 and the half of the bulge over x in [5, 10] (it is symmetric about
/// x = 5 and below y = 15), so the overlap is 25 + 153/20.
#[test]
fn a_planar_boolean_carries_the_cubic_edge() {
    let doc = Document::default();
    let at = Surface::Plane(Plane::new(frame_at(2.5)));
    let cut = |b: &Brep| section(b, &at, &mut PlainCx::new().cx(&doc)).unwrap().body;
    let bulged = cut(&prism(&bulged(), [0.0, 5.0]));
    let square = Region::new(
        vec![
            Segment::line(p(5.0, 5.0), p(15.0, 5.0)),
            Segment::line(p(15.0, 5.0), p(15.0, 15.0)),
            Segment::line(p(15.0, 15.0), p(5.0, 15.0)),
            Segment::line(p(5.0, 15.0), p(5.0, 5.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let square = cut(&prism(&square, [0.0, 5.0]));
    let overlap = 25.0 + BULGE / 2.0;
    for (op, want) in [
        (BooleanOp::Union, 100.0 + BULGE + 100.0 - overlap),
        (BooleanOp::Intersect, overlap),
        (BooleanOp::Subtract, 100.0 + BULGE - overlap),
    ] {
        let done = planar(&bulged, &square, op, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
        let on = planar_faces_on(&done.body, &Plane::new(frame_at(2.5))).unwrap();
        let area: f64 = on.iter().map(|f| f.region.area()).sum();
        near(area, want, 1e-9);
        // the cubic's stretch is an edge on the operand's NURBS curve, owing the chords
        let free: Vec<_> = done
            .body
            .edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(_),
                        ..
                    }
                )
            })
            .collect();
        assert_eq!(free.len(), 1, "{op:?}");
        assert_eq!(
            free[0].accuracy().map(|r| r.basis),
            Some(scx_planar::CHORDED),
            "{op:?}"
        );
    }
}

/// The bulged prism's top cap cut by `cuts` (`imprint_curves`, PF1181): a plane face with a
/// cubic boundary goes to the uv route, as the pin's `split_face_by_curves` classifies every
/// face in its uv. The cap's regions' areas, ascending.
fn top_cut(cuts: &[scx_boolean::Cut]) -> Vec<f64> {
    let doc = Document::default();
    let b = prism(&bulged(), [0.0, 5.0]);
    let top = planar_faces_on(&b, &Plane::new(frame_at(5.0))).unwrap()[0].face;
    let got = scx_boolean::imprint_curves(&b, top, cuts, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{e:?}"));
    let on = planar_faces_on(&got.done.body, &Plane::new(frame_at(5.0))).unwrap();
    assert_eq!(on.len(), got.regions.len());
    let mut areas: Vec<f64> = on.iter().map(|f| f.region.area()).collect();
    areas.sort_by(f64::total_cmp);
    areas
}

fn whole_line(a: [f64; 2], b: [f64; 2]) -> scx_boolean::Cut {
    scx_boolean::Cut::whole(Curve::Line(
        scx_curve::Line::through(Point3::new(a[0], a[1], 5.0), Point3::new(b[0], b[1], 5.0))
            .unwrap(),
    ))
}

/// A whole line through the cubic's middle halves the cap (it is symmetric about x = 5).
#[test]
fn a_line_across_a_cubic_boundary_halves_the_cap() {
    let got = top_cut(&[whole_line([5.0, 0.0], [5.0, 1.0])]);
    let half = (100.0 + BULGE) / 2.0;
    assert_eq!(got.len(), 2, "{got:?}");
    for a in got {
        near(a, half, 1e-9);
    }
}

/// A whole line y = 11 crosses the cubic twice, where `9 t (1 - t) = 1`, and cuts off the
/// bulge above it: `integral (9 t (1 - t) - 1) (9 + 6 t - 6 t^2) dt` between those roots, by
/// its antiderivative `-9 t + 37.5 t^2 - 7 t^3 - 27 t^4 + 10.8 t^5`.
#[test]
fn a_line_crossing_the_cubic_twice_cuts_off_its_cap() {
    let anti = |t: f64| t * (-9.0 + t * (37.5 + t * (-7.0 + t * (-27.0 + t * 10.8))));
    let root = 45.0_f64.sqrt() / 18.0;
    let sliver = anti(0.5 + root) - anti(0.5 - root);
    let got = top_cut(&[whole_line([0.0, 11.0], [1.0, 11.0])]);
    assert_eq!(got.len(), 2, "{got:?}");
    near(got[0], sliver, 1e-9);
    near(got[1], 100.0 + BULGE - sliver, 1e-9);
}

/// A bounded segment from the bottom edge up across the cubic, and a whole line crossing
/// it, cut the cap in four; the areas sum to the cap's.
#[test]
fn crossing_cuts_over_a_cubic_boundary_cut_the_cap_in_four() {
    let up = scx_boolean::Cut::over(
        Curve::Line(
            scx_curve::Line::through(Point3::new(5.0, 0.0, 5.0), Point3::new(5.0, 20.0, 5.0))
                .unwrap(),
        ),
        scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
    );
    let got = top_cut(&[up, whole_line([0.0, 5.0], [1.0, 5.0])]);
    assert_eq!(got.len(), 4, "{got:?}");
    near(got.iter().sum(), 100.0 + BULGE, 1e-9);
    near(got[0], 25.0, 1e-9);
    near(got[3], 25.0 + BULGE / 2.0, 1e-9);
}

/// The pin's `read_pieces` with `each_span` (sheet regions): the bulged prism with its top
/// cap's cubic edge held as two spans (a knot inserted at its middle, the same curve) is
/// read span by span, so the top face slid up 3 is the prism on the same region beside it.
/// Volume: the region's closed-form area times 5 + 3.
#[test]
fn a_cap_whose_free_form_edge_has_two_spans_slides_to_its_prism() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{EdgeGeom, FaceId};
    use scx_make::{Motion, Selection, sweep_selected};
    use scx_num::budget::{Budget, Stop};
    use std::sync::Arc;
    let doc = Document::default();
    let b = prism(&bulged(), [0.0, 5.0]);
    let top = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(c),
                ..
            } => c.points().iter().all(|q| (q[2] - 5.0).abs() < 1e-12),
            _ => false,
        })
        .unwrap();
    let EdgeShape::Curve {
        curve: Curve::Nurbs(c),
        interval,
    } = top.shape()
    else {
        panic!()
    };
    let mid = 0.5 * (interval.min() + interval.max());
    let split = c.insert_knot(mid, c.degree()).unwrap();
    assert_eq!(split.knot_vector().breakpoints().count(), 3, "two spans");
    let mut draft = b.clone().into_draft();
    let ends = top.ends();
    *draft.edge_mut(top.id()).unwrap() = EdgeGeom::new(
        EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(split)),
            interval: *interval,
        },
        ends,
    );
    let (b, _) = draft.finish(&doc).unwrap();
    let cap: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(pl) if (pl.frame().origin().z - 5.0).abs() < 1e-12)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(cap.len(), 1);
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let sel = Selection {
        faces: &cap,
        ..Selection::default()
    };
    let done = sweep_selected(
        &b,
        &sel,
        &Motion::Translate(Vec3::new(0.0, 0.0, 3.0)),
        &mut cx,
    )
    .unwrap();
    // the span count chooses the read span by span up front (PF1207): no retry, nothing owed
    let retried = scx_brep::op::WarningKind::Sampled {
        owed: scx_num::cert::Owed::PinRetry,
    };
    assert!(
        !done.report.warnings.iter().any(|w| w.kind == retried),
        "{:?}",
        done.report.warnings
    );
    let out = done.body;
    let v = scx_mass::volume(
        &out,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    near(v, (100.0 + BULGE) * 8.0, 1e-8);
}

/// The pin's `read_pieces` reads a rational quadratic span that is no circle by `free_form`, as
/// its conic (area-sweep-surf2 slice 1): the quarter of the ellipse `x^2 / 9 + y^2 = 1` closed by
/// the axes, extruded 5, with its top cap's elliptic edge held as the rational quadratic it is
/// (control points (3, 0), (3, 1), (0, 1), middle weight `1 / sqrt 2`, the same curve), is read
/// as that ellipse arc, so the top face slid up 3 is the prism on the same region. Volume: the
/// quarter ellipse's area `3 pi / 4` times 5 + 3.
#[test]
fn a_cap_whose_edge_is_a_rational_ellipse_arc_slides_to_its_prism() {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{EdgeGeom, FaceId};
    use scx_make::{Motion, Selection, sweep_selected};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Sense;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use std::f64::consts::{FRAC_1_SQRT_2, PI};
    use std::sync::Arc;
    let doc = Document::default();
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(3.0, 0.0)),
        Segment::ellipse(
            p(0.0, 0.0),
            scx_num::vector2d::Vec2::new(3.0, 0.0),
            1.0 / 3.0,
            [p(3.0, 0.0), p(0.0, 1.0)],
            Sense::Forward,
        ),
        Segment::line(p(0.0, 1.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outer, vec![], doc.resolution()).unwrap();
    let b = prism(&region, [0.0, 5.0]);
    let top = b
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                !matches!(curve, Curve::Line(_))
                    && (curve.point(interval.min()).z - 5.0).abs() < 1e-12
                    && (curve.point(interval.max()).z - 5.0).abs() < 1e-12
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let EdgeShape::Curve { curve, interval } = top.shape() else {
        panic!()
    };
    let start = curve.point(interval.min());
    let mut pts = vec![[3.0, 0.0, 5.0], [3.0, 1.0, 5.0], [0.0, 1.0, 5.0]];
    if start.distance(Point3::new(3.0, 0.0, 5.0)) > 1e-9 {
        pts.reverse();
    }
    let rational = NurbsCurve::new(
        KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
        pts,
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap();
    let domain = rational.domain();
    let mut draft = b.clone().into_draft();
    let ends = top.ends();
    *draft.edge_mut(top.id()).unwrap() = EdgeGeom::new(
        EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(rational)),
            interval: domain,
        },
        ends,
    );
    let (b, _) = draft.finish(&doc).unwrap();
    let cap: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            matches!(f.surface(), Surface::Plane(pl) if (pl.frame().origin().z - 5.0).abs() < 1e-12)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(cap.len(), 1);
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let sel = Selection {
        faces: &cap,
        ..Selection::default()
    };
    let out = sweep_selected(
        &b,
        &sel,
        &Motion::Translate(Vec3::new(0.0, 0.0, 3.0)),
        &mut cx,
    )
    .unwrap()
    .body;
    let v = scx_mass::volume(
        &out,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    near(v, 3.0 * PI / 4.0 * 8.0, 1e-8);
}

/// PF1479: a cap whose free-form edge is the same cubic as two spans (a knot inserted at its
/// middle, the curve unchanged) is read span by span (the pin's
/// `planar_pieces(.., each_span = true)`; the span count chooses that read up front, PF1207):
/// two cubic segments, the region's area exact. It used to be refused as a `PlanarEdge`.
#[test]
fn a_cap_bounded_by_a_two_span_edge_is_read_span_by_span() {
    let doc = Document::default();
    let b = prism(&bulged(), [0.0, 5.0]);
    let (edge, two, interval) = b
        .edges()
        .find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Nurbs(n),
                interval,
            } if n.points().iter().all(|q| q[2] == 5.0) => {
                let mid = 0.5 * (n.domain().min() + n.domain().max());
                Some((e.id(), n.insert_knot(mid, 1).unwrap(), *interval))
            }
            _ => None,
        })
        .unwrap();
    let mut draft = b.edit();
    draft
        .attach_curve(edge, Curve::Nurbs(std::sync::Arc::new(two)), interval)
        .unwrap();
    let (b, _) = draft.finish(&doc).unwrap();
    let on = planar_faces_on(&b, &Plane::new(frame_at(5.0))).unwrap();
    assert_eq!(on.len(), 1);
    near(on[0].region.area(), 100.0 + BULGE, 1e-12);
    let cubics = on[0]
        .region
        .outer()
        .segments()
        .iter()
        .filter(|s| matches!(s, Segment::Cubic { .. }))
        .count();
    assert_eq!(cubics, 2);
    // the other cap still reads its one-span edge whole, as one cubic
    let bottom = planar_faces_on(&b, &Plane::new(frame_at(0.0))).unwrap();
    let cubics = bottom[0]
        .region
        .outer()
        .segments()
        .iter()
        .filter(|s| matches!(s, Segment::Cubic { .. }))
        .count();
    assert_eq!(cubics, 1);
}
