// Written for solidcorex. Apache-2.0.
//! [`iso_fill`], the pin's general fill (`fill_iso::iso_fill`) on four sides through points
//! (row PF1799):
//!
//! - a skew quadrilateral of lines at G0 through a point off its bilinear patch: one face,
//!   its sides on the lines (certified), through the point within the tolerance (the
//!   surface's own nearest point);
//! - a quarter-cylinder window of two arcs (rational sides) and two lines at G0 through a
//!   point inside the cylinder;
//! - a square in `z = 0`, G1 to faces whose normal is `z` leaving inwards, through a point 1
//!   above its middle: held flat along the rim (every station within the angle tolerance);
//! - hostile specs refused by name: a tolerance not positive, more than
//!   [`MAX_FILL_POINTS`] points, one not finite;
//! - a circle in four quarter arcs (no corner): the ring of four patches and one inside, at
//!   G0 through a point above its centre, and G1 to a cylinder's wall (the cap leaves the
//!   rim upright) through the same point, every station within the angle tolerance;
//! - a regular pentagon at G0 through a point above its centre: five patches about the
//!   centre, each side in two halves;
//! - a triangle refused by name: three corners take the pin's pole, not ported.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_make::{
    IsoLayout, IsoSpec, MAX_FILL_POINTS, MatchedAcross, MatchedStation, MatchedStationsFn,
    PatchError, PatchRefusal, PatchSide, PatchUnsupported, iso_fill,
};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

const TOL: f64 = 1e-5;
const ANGLE: f64 = 0.05 * core::f64::consts::PI / 180.0;

fn line(a: Point3, b: Point3) -> PatchSide {
    PatchSide::new(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

fn arc(origin: Point3, r: f64, a0: f64, a1: f64) -> PatchSide {
    let frame = Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    PatchSide::new(
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap()),
        Extent1d::new(a0, a1).unwrap(),
    )
}

/// G0 stations: the sides' points, nothing across.
fn plain(
    sides: &[PatchSide],
) -> impl FnMut(usize, &[f64]) -> Result<Vec<MatchedStation>, PatchError> + '_ {
    move |k, ts| {
        let s = &sides[k];
        Ok(ts
            .iter()
            .map(|&t| MatchedStation {
                point: s
                    .curve
                    .point(s.interval.min() + (s.interval.max() - s.interval.min()) * t),
                across: None,
                corner: false,
                clash: false,
            })
            .collect())
    }
}

/// The distance from `p` to the face's surface: its certified foot.
fn off(b: &Brep, face: FaceId, p: Point3) -> f64 {
    b.face(face)
        .unwrap()
        .surface()
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .distance
}

fn fill(
    sides: &[PatchSide],
    stations: &mut MatchedStationsFn<'_>,
    points: &[Point3],
) -> Result<scx_make::Made<scx_make::IsoFaces>, PatchError> {
    let spec = IsoSpec {
        tol: TOL,
        angle_tol: ANGLE,
        corner_turn: 1f64.to_radians(),
        points,
    };
    iso_fill(
        sides,
        stations,
        &spec,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

#[track_caller]
fn sides_on(m: &scx_make::Made<scx_make::IsoFaces>) {
    for b in &m.faces.sides {
        match b {
            SpanBound::Bounded(l) => assert!(l.mm() <= 1e-9, "{l:?}"),
            SpanBound::Unbounded => panic!("unbounded side"),
        }
    }
}

#[test]
fn a_skew_quad_passes_through_a_point() {
    let c = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 1.0, 2.0),
        Point3::new(11.0, 9.0, -1.0),
        Point3::new(1.0, 10.0, 3.0),
    ];
    let sides = [
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(c[2], c[3]),
        line(c[3], c[0]),
    ];
    let point = Point3::new(5.5, 5.0, 4.0);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    eprintln!(
        "skew quad: {:?} spans {:?}",
        m.faces.achieved, m.faces.spans
    );
    sides_on(&m);
    assert!(m.faces.achieved.point_deviation <= TOL);
    let d = off(&m.body, m.faces.faces[0], point);
    assert!(d <= TOL, "{d}");
}

#[test]
fn a_quarter_cylinder_window_passes_through_a_point_inside() {
    let (r, h) = (10.0, 5.0);
    let sides = [
        arc(Point3::ORIGIN, r, 0.0, FRAC_PI_2),
        line(Point3::new(0.0, r, 0.0), Point3::new(0.0, r, h)),
        arc(Point3::new(0.0, 0.0, h), r, 0.0, FRAC_PI_2),
        line(Point3::new(r, 0.0, h), Point3::new(r, 0.0, 0.0)),
    ];
    let point = Point3::new(6.0, 6.0, 2.5);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    eprintln!("window: {:?} spans {:?}", m.faces.achieved, m.faces.spans);
    sides_on(&m);
    let d = off(&m.body, m.faces.faces[0], point);
    assert!(d <= TOL, "{d}");
    assert!(matches!(
        m.body.face(m.faces.faces[0]).unwrap().surface(),
        Surface::Nurbs(_)
    ));
}

#[test]
fn a_square_held_flat_along_its_rim_through_a_point() {
    let c = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    ];
    let sides = [
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(c[2], c[3]),
        line(c[3], c[0]),
    ];
    let mut st = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
        let (a, b) = (c[k], c[(k + 1) % 4]);
        let along = (b - a).normalized().unwrap().as_vec();
        let up = Vec3::new(0.0, 0.0, 1.0);
        Ok(ts
            .iter()
            .map(|&t| MatchedStation {
                point: a.lerp(b, t),
                across: Some(MatchedAcross {
                    leave: up.cross(along),
                    normal: up,
                    bend: None,
                }),
                corner: false,
                clash: false,
            })
            .collect())
    };
    let point = Point3::new(5.0, 5.0, 1.0);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    let a = m.faces.achieved;
    eprintln!("flat rim: {a:?} spans {:?}", m.faces.spans);
    sides_on(&m);
    assert!(
        a.normal_excess <= ANGLE && a.normal_deviation <= ANGLE,
        "{a:?}"
    );
    let d = off(&m.body, m.faces.faces[0], point);
    assert!(d <= TOL, "{d}");
}

#[test]
fn hostile_specs_are_refused() {
    let c = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(10.0, 10.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    ];
    let sides = [
        line(c[0], c[1]),
        line(c[1], c[2]),
        line(c[2], c[3]),
        line(c[3], c[0]),
    ];
    let doc = Document::default();
    let mut st = plain(&sides);
    let zero = IsoSpec {
        tol: 0.0,
        angle_tol: ANGLE,
        corner_turn: 1f64.to_radians(),
        points: &[],
    };
    let e = iso_fill(&sides, &mut st, &zero, &mut PlainCx::new().cx(&doc)).unwrap_err();
    assert_eq!(e, PatchError::Refused(PatchRefusal::MatchSpec));
    let many = vec![Point3::new(5.0, 5.0, 1.0); MAX_FILL_POINTS + 1];
    let e = fill(&sides, &mut st, &many).unwrap_err();
    assert_eq!(
        e,
        PatchError::Refused(PatchRefusal::MatchPoints {
            given: MAX_FILL_POINTS + 1
        })
    );
    let e = fill(&sides, &mut st, &[Point3::new(f64::NAN, 5.0, 1.0)]).unwrap_err();
    assert_eq!(
        e,
        PatchError::Refused(PatchRefusal::MatchPoints { given: 1 })
    );
}

/// The distance from `p` to the nearest of the sheet's faces.
fn off_any(m: &scx_make::Made<scx_make::IsoFaces>, p: Point3) -> f64 {
    m.faces
        .faces
        .iter()
        .map(|f| off(&m.body, *f, p))
        .fold(f64::INFINITY, f64::min)
}

/// A circle of radius 10 about the origin in `z = 0`, in four quarter arcs.
fn quarters() -> Vec<PatchSide> {
    (0..4)
        .map(|k| {
            let a = f64::from(k) * FRAC_PI_2;
            arc(Point3::ORIGIN, 10.0, a, a + FRAC_PI_2)
        })
        .collect()
}

#[test]
fn a_circle_in_four_arcs_takes_the_ring() {
    let sides = quarters();
    let point = Point3::new(1.0, 2.0, 3.0);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    eprintln!("ring G0: {:?} spans {:?}", m.faces.achieved, m.faces.spans);
    assert_eq!(m.faces.layout, IsoLayout::Ring);
    assert_eq!(m.faces.faces.len(), 5);
    assert_eq!(
        m.faces.borders.iter().map(Vec::len).collect::<Vec<_>>(),
        [1; 4]
    );
    sides_on(&m);
    let d = off_any(&m, point);
    assert!(d <= TOL, "{d}");
}

#[test]
fn a_cylinder_cap_in_four_arcs_leaves_the_wall_upright() {
    let sides = quarters();
    let mut st = |k: usize, ts: &[f64]| -> Result<Vec<MatchedStation>, PatchError> {
        let s = &sides[k];
        Ok(ts
            .iter()
            .map(|&t| {
                let a = s.interval.min() + (s.interval.max() - s.interval.min()) * t;
                MatchedStation {
                    point: s.curve.point(a),
                    across: Some(MatchedAcross {
                        leave: Vec3::new(0.0, 0.0, 1.0),
                        normal: Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.0),
                        bend: None,
                    }),
                    corner: false,
                    clash: false,
                }
            })
            .collect())
    };
    let point = Point3::new(0.0, 0.0, 5.0);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    let a = m.faces.achieved;
    eprintln!("ring G1: {a:?} spans {:?}", m.faces.spans);
    assert_eq!(m.faces.layout, IsoLayout::Ring);
    sides_on(&m);
    assert!(a.normal_excess <= ANGLE, "{a:?}");
    let d = off_any(&m, point);
    assert!(d <= TOL, "{d}");
}

#[test]
fn a_pentagon_takes_patches_about_its_centre() {
    let c: Vec<Point3> = (0..5)
        .map(|k| {
            let a = f64::from(k) * core::f64::consts::TAU / 5.0;
            Point3::new(
                10.0 * scx_num::fmath::cos(a),
                10.0 * scx_num::fmath::sin(a),
                0.0,
            )
        })
        .collect();
    let sides: Vec<PatchSide> = (0..5).map(|k| line(c[k], c[(k + 1) % 5])).collect();
    let point = Point3::new(0.5, -0.5, 2.0);
    let mut st = plain(&sides);
    let m = fill(&sides, &mut st, &[point]).unwrap();
    eprintln!(
        "centre G0: {:?} spans {:?}",
        m.faces.achieved, m.faces.spans
    );
    assert_eq!(m.faces.layout, IsoLayout::Centre);
    assert_eq!(m.faces.faces.len(), 5);
    assert_eq!(
        m.faces.borders.iter().map(Vec::len).collect::<Vec<_>>(),
        [2; 5]
    );
    sides_on(&m);
    let d = off_any(&m, point);
    assert!(d <= TOL, "{d}");
}

#[test]
fn a_triangle_has_no_layout_here() {
    let c = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(0.0, 10.0, 0.0),
    ];
    let sides: Vec<PatchSide> = (0..3).map(|k| line(c[k], c[(k + 1) % 3])).collect();
    let mut st = plain(&sides);
    let e = fill(&sides, &mut st, &[Point3::new(3.0, 3.0, 1.0)]).unwrap_err();
    assert_eq!(
        e,
        PatchError::Unsupported(PatchUnsupported::IsoLayout {
            sides: 3,
            corners: 3
        })
    );
}
