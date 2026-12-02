// Written for solidcorex. Apache-2.0.
//! `sweep_helix`, `loft_to_point`, `PointPath` and `face_section_along` (`PT41`) judged against
//! closed forms: Pappus for a screw sweep, a pyramid's and a cone's volume, a polyline's length
//! and a plane section's length.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_features::{
    Caused, Helix, HelixCause, PathCause, PathPiece, PointPath, SectionCause, along_path,
    curve_path, edge_path, face_section_along, loft_to_point, sweep_helix,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::frames::Piece;
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::default()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    m.volume
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn xy() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The plane through the Z axis whose x is world X and y is world Z.
fn meridian() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn disc(r: f64, c: (f64, f64)) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(c.0, c.1), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn helix(pitch: f64, turns: f64, law: &[(f64, f64)]) -> Helix<'_> {
    Helix {
        pitch,
        turns,
        law,
        continuous_flanks: false,
    }
}

fn z() -> Vec3 {
    Vec3::new(0.0, 0.0, 1.0)
}

#[test]
fn a_coil_is_the_section_times_the_helix_length() {
    // Pappus: an axial section of area A at radius R swept 3 turns holds A * 2 pi R * 3.
    let r = disc(2.0, (20.0, 0.0));
    let b = sweep_helix(
        &r,
        &meridian(),
        Point3::ORIGIN,
        z(),
        &helix(8.0, 3.0, &[]),
        &doc(),
    )
    .unwrap();
    near(volume(&b.body), PI * 4.0 * TAU * 20.0 * 3.0, 1e-3, "coil");
    assert_eq!(b.body.faces().len(), 3, "one smooth wall and two caps");
    // The axis may be anywhere on the plane: the same coil about the line x = 5 with the profile 15 out.
    let r15 = disc(2.0, (20.0, 0.0));
    let shifted = sweep_helix(
        &r15,
        &meridian(),
        Point3::new(5.0, 0.0, 0.0),
        z(),
        &helix(8.0, 3.0, &[]),
        &doc(),
    )
    .unwrap();
    near(
        volume(&shifted.body),
        PI * 4.0 * TAU * 15.0 * 3.0,
        1e-3,
        "shifted axis",
    );
}

#[test]
fn a_radial_law_integrates_into_the_volume() {
    // The offset grows 0 to 3 over 3 turns: R(t) = 20 + t, so the volume is A * 2 pi * (60 + 4.5).
    let r = disc(2.0, (20.0, 0.0));
    let b = sweep_helix(
        &r,
        &meridian(),
        Point3::ORIGIN,
        z(),
        &helix(8.0, 3.0, &[(0.0, 0.0), (3.0, 3.0)]),
        &doc(),
    )
    .unwrap();
    near(
        volume(&b.body),
        PI * 4.0 * TAU * (60.0 + 4.5),
        2e-3,
        "fading coil",
    );
}

#[test]
fn helical_sweeps_are_refused_by_cause() {
    let r = disc(2.0, (20.0, 0.0));
    let go = |axis: Vec3, h: Helix<'_>| {
        sweep_helix(&r, &meridian(), Point3::ORIGIN, axis, &h, &doc()).map(|m| m.body)
    };
    assert_eq!(
        go(Vec3::new(0.0, 0.0, 0.0), helix(8.0, 3.0, &[])).unwrap_err(),
        HelixCause::Axis
    );
    assert_eq!(
        go(z(), helix(8.0, 201.0, &[])).unwrap_err(),
        HelixCause::Motion
    );
    assert_eq!(
        go(z(), helix(f64::NAN, 3.0, &[])).unwrap_err(),
        HelixCause::Motion
    );
    assert_eq!(
        go(z(), helix(8.0, 3.0, &[(1.0, 0.0), (1.0, 1.0)])).unwrap_err(),
        HelixCause::Law
    );
    assert_eq!(
        go(z(), helix(8.0, 3.0, &[(0.0, 0.0), (4.0, 1.0)])).unwrap_err(),
        HelixCause::Law
    );
    // The axis out of the profile's plane.
    assert_eq!(
        go(Vec3::new(0.0, 1.0, 0.0), helix(8.0, 3.0, &[])).unwrap_err(),
        HelixCause::AxisOutOfPlane
    );
    // Coils that would meet: the section is 4 mm tall along the axis, the pitch 3.
    let e = go(z(), helix(3.0, 3.0, &[])).unwrap_err();
    assert!(matches!(e, HelixCause::Make(_)), "{e:?}");
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
}

fn square(h: f64) -> Vec<Segment> {
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect()
}

fn lofted(segs: &[Segment], apex: (f64, f64, f64)) -> Result<Brep, HelixCause> {
    lofted_with(segs, apex).map(|m| m.body)
}

fn lofted_with(
    segs: &[Segment],
    apex: (f64, f64, f64),
) -> Result<scx_make::Made<scx_features::ApexLoft>, HelixCause> {
    run(|cx| {
        loft_to_point(
            segs,
            &xy(),
            Point3::new(apex.0, apex.1, apex.2),
            cx,
            &mut Budget::unlimited(),
        )
    })
}

#[test]
fn a_pyramid_and_a_cone_have_their_volumes_from_either_side() {
    for apex in [30.0, -30.0] {
        let p = lofted(&square(20.0), (0.0, 0.0, apex)).unwrap();
        near(volume(&p).abs(), 1600.0 * 30.0 / 3.0, 1e-9, "pyramid");
        assert_eq!(p.faces().len(), 5);
        let c = lofted(
            &[Segment::circle(Point2::new(0.0, 0.0), 20.0, Sense::Forward)],
            (0.0, 0.0, apex),
        )
        .unwrap();
        near(volume(&c).abs(), PI * 400.0 * 10.0, 1e-6, "cone");
    }
    // The volume is positive: the base faces away from the apex.
    assert!(volume(&lofted(&square(20.0), (0.0, 0.0, -30.0)).unwrap()) > 0.0);
}

#[test]
fn a_rounded_square_lofts_to_a_point() {
    // Half side 10, corners of radius 5: four triangles and four oblique cones over the base;
    // the volume is the area times a third of the height, from either side.
    let (a, c) = (10.0, 5.0);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(-c, -a), p(c, -a)),
        Segment::arc(p(c, -c), p(c, -a), p(a, -c), Sense::Forward),
        Segment::line(p(a, -c), p(a, c)),
        Segment::arc(p(c, c), p(a, c), p(c, a), Sense::Forward),
        Segment::line(p(c, a), p(-c, a)),
        Segment::arc(p(-c, c), p(-c, a), p(-a, c), Sense::Forward),
        Segment::line(p(-a, c), p(-a, -c)),
        Segment::arc(p(-c, -c), p(-a, -c), p(-c, -a), Sense::Forward),
    ];
    let area = 400.0 - (4.0 - PI) * c * c;
    for apex in [30.0, -30.0] {
        let b = lofted(&segs, (0.0, 0.0, apex)).unwrap();
        near(volume(&b).abs(), area * 30.0 / 3.0, 1e-9, "rounded pyramid");
        assert_eq!(b.faces().len(), 9, "base, four triangles, four cones");
    }
}

#[test]
fn a_loop_that_is_not_convex_goes_to_the_loft() {
    // An L has a reflex corner: not a hull. The loft to a point takes one smooth piece only, and
    // says so.
    let c = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 10.0),
        (10.0, 10.0),
        (10.0, 20.0),
        (0.0, 20.0),
    ];
    let l: Vec<Segment> = (0..c.len())
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % c.len()].0, c[(i + 1) % c.len()].1),
            )
        })
        .collect();
    let e = lofted(&l, (5.0, 5.0, 12.0)).unwrap_err();
    assert!(
        matches!(
            &e,
            HelixCause::Make(scx_make::MakeError::Loft(
                scx_make::loft::LoftError::Refused(scx_make::loft::LoftRefusal::ApexUndecided)
            ))
        ),
        "{e:?}"
    );
}

#[test]
fn a_loft_to_a_point_is_refused_by_cause() {
    assert_eq!(
        lofted(&square(20.0), (0.0, 0.0, 0.0)).unwrap_err(),
        HelixCause::Apex
    );
    assert_eq!(
        lofted(&square(20.0), (0.0, 0.0, f64::NAN)).unwrap_err(),
        HelixCause::Apex
    );
    assert_eq!(lofted(&[], (0.0, 0.0, 3.0)).unwrap_err(), HelixCause::Apex);
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

#[test]
fn a_polyline_path_is_its_lines_and_stations_are_by_arc_length() {
    // Two legs of 10, a repeated point between them (dropped), and a leg to a point that lies where
    // the path already is.
    let path = PointPath::polyline(vec![
        p3(0.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
        p3(10.0, 0.0, 0.0),
        p3(10.0, 10.0, 0.0),
    ]);
    let pieces = path.pieces().unwrap();
    assert_eq!(pieces.len(), 2);
    let p = path.path(doc().resolution()).unwrap();
    near(p.length(), 20.0, 1e-12, "length");
    let (at, t) = along_path(&p, 0.25).unwrap();
    assert!((at.x - 5.0).abs() < 1e-12 && at.y.abs() < 1e-12 && (t.x - 1.0).abs() < 1e-12);
    let (at, t) = along_path(&p, 0.75).unwrap();
    assert!((at.x - 10.0).abs() < 1e-12 && (at.y - 5.0).abs() < 1e-12 && (t.y - 1.0).abs() < 1e-12);
    assert!(matches!(
        along_path(&p, 1.5).unwrap_err(),
        PathCause::Frames(_)
    ));
    // A second piece starts where the first ended, whatever its first point says.
    let two = PointPath {
        pieces: vec![
            PathPiece::Polyline(vec![p3(0.0, 0.0, 0.0), p3(10.0, 0.0, 0.0)]),
            PathPiece::Polyline(vec![p3(10.5, 0.0, 0.0), p3(10.0, 10.0, 0.0)]),
        ],
    };
    assert_eq!(two.path(doc().resolution()).unwrap().length(), 20.0);
}

#[test]
fn bad_paths_are_named() {
    assert_eq!(
        PointPath::polyline(vec![p3(0.0, 0.0, 0.0), p3(f64::NAN, 0.0, 0.0)])
            .pieces()
            .unwrap_err(),
        PathCause::BadPoint
    );
    let spline = PointPath {
        pieces: vec![PathPiece::Spline(vec![
            p3(0.0, 0.0, 0.0),
            p3(1.0, 1.0, 0.0),
            p3(2.0, 0.0, 0.0),
        ])],
    };
    assert_eq!(spline.pieces().unwrap_err(), PathCause::Spline);
    assert!(matches!(
        PointPath::default().path(doc().resolution()).unwrap_err(),
        PathCause::Frames(_)
    ));
}

#[test]
fn a_body_s_edges_are_paths_of_their_curves() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    let mut circles = 0;
    let mut lines = 0;
    for e in m.body.edges() {
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            continue;
        };
        let pieces = edge_path(&m.body, e.id()).unwrap();
        let p = scx_surface::frames::Path::new(&pieces, doc().resolution()).unwrap();
        match curve {
            scx_curve::Curve::Circle(_) => {
                circles += 1;
                near(p.length(), TAU * 3.0, 1e-12, "circle edge");
                assert!(matches!(pieces[0], Piece::Arc { .. }));
            }
            scx_curve::Curve::Line(_) => {
                lines += 1;
                near(p.length(), 7.0, 1e-12, "seam edge");
            }
            _ => panic!("a can has lines and circles"),
        }
    }
    assert_eq!((circles, lines), (2, 1));
    let ell = scx_curve::Curve::Line(
        scx_curve::Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    );
    assert_eq!(
        curve_path(&ell, [1.0, 0.0]).unwrap_err(),
        PathCause::Interval
    );
    assert_eq!(
        curve_path(&ell, [0.0, f64::NAN]).unwrap_err(),
        PathCause::Interval
    );
    assert!(matches!(
        edge_path(&m.body, scx_brep::EdgeId::from_raw(999)).unwrap_err(),
        PathCause::NoEdge(_)
    ));
}

fn top_of(b: &Brep, z: f64) -> scx_brep::FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                p.frame().z().as_vec().dot(Vec3::new(0.0, 0.0, 1.0)).abs() > 0.999
                    && (p.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

fn wire_length(b: &Brep) -> f64 {
    b.edges()
        .map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: scx_curve::Curve::Line(l),
                interval,
            } => l.point(interval.max()).distance(l.point(interval.min())),
            other => panic!("a straight section: {other:?}"),
        })
        .sum()
}

#[test]
fn a_face_is_cut_by_the_plane_through_a_point_and_a_direction() {
    let b = block(&xy(), [10.0, 8.0, 6.0].map(Length::from_mm), &doc())
        .unwrap()
        .body;
    let top = top_of(&b, 6.0);
    // The plane holds the top's normal (Z) and X: y = 3 across the top, 10 long.
    let s = run(|cx| face_section_along(&b, top, p3(5.0, 3.0, 6.0), Vec3::new(1.0, 0.0, 0.0), cx))
        .unwrap();
    near(wire_length(&s.body), 10.0, 1e-9, "section along X");
    // Along Y it is 8 long.
    let s = run(|cx| face_section_along(&b, top, p3(5.0, 3.0, 6.0), Vec3::new(0.0, 1.0, 0.0), cx))
        .unwrap();
    near(wire_length(&s.body), 8.0, 1e-9, "section along Y");
    // Along the normal no plane holds both; a point off the face is refused.
    let c = |at: Point3, d: Vec3| run(|cx| face_section_along(&b, top, at, d, cx)).unwrap_err();
    assert_eq!(
        c(p3(5.0, 3.0, 6.0), Vec3::new(0.0, 0.0, 1.0)),
        SectionCause::AlongNormal
    );
    assert_eq!(
        c(p3(5.0, 3.0, 2.0), Vec3::new(1.0, 0.0, 0.0)),
        SectionCause::NotOnFace
    );
    assert_eq!(
        c(p3(50.0, 3.0, 6.0), Vec3::new(1.0, 0.0, 0.0)),
        SectionCause::NotOnFace
    );
    assert_eq!(
        c(p3(5.0, 3.0, 6.0), Vec3::new(0.0, 0.0, 0.0)),
        SectionCause::Input
    );
}

#[test]
fn a_flat_wall_that_cuts_a_cone_at_the_apex_is_built_and_owes_its_crossing() {
    // A half disc: the diameter's triangle and the arc's cone meet at the apex where the crossing
    // check cannot decide them. The volume is still the area times a third of the height.
    let half = vec![
        Segment::arc(
            Point2::new(0.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(-10.0, 0.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(-10.0, 0.0), Point2::new(10.0, 0.0)),
    ];
    let m = lofted_with(&half, (2.0, 3.0, 12.0)).unwrap();
    near(
        volume(&m.body).abs(),
        PI * 100.0 / 2.0 * 12.0 / 3.0,
        1e-9,
        "half cone",
    );
    assert_eq!(
        m.faces.basis.and_then(|b| b.owed()),
        Some(scx_num::cert::Owed::ApexCrossing)
    );
    // A pyramid's walls are decided: nothing owed.
    assert_eq!(
        lofted_with(&square(20.0), (0.0, 0.0, 30.0))
            .unwrap()
            .faces
            .basis,
        None
    );
}
