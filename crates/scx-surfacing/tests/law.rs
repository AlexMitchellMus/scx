// Written for solidcorex. Apache-2.0.
//! Truth tests for [`scx_surfacing::law::law_extend`] (KC-23): the law extension of a sheet's
//! boundary edges, ported from the pin's SolidCraft kernel `surface_extend.rs` tests
//! (`a_law_extension_at_zero_is_the_natural_one`, `a_law_extension_on_a_plane_at_30_degrees`,
//! `a_law_extension_off_a_cylinder`, `law_extensions_refused` by a distance). Every expected
//! value is a closed form (a rectangle's area, a cylinder's or a cone frustum's lateral area).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::{FRAC_PI_4, PI};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::Surface;
use scx_surfacing::law::{LawError, LawRefusal, law_extend};
use scx_surfacing::ruled::{StripError, StripRefusal};
use scx_testkit::bodies::made::block;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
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

/// The edge whose curve's middle is nearest `q`.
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

fn polygon(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::Line {
                start: Point2::new(a.0, a.1),
                end: Point2::new(b.0, b.1),
            }
        })
        .collect()
}

/// The pin's `square()`: the sheet 0..10 x 0..10 in z = 0, its normal +z.
fn square() -> Brep {
    let d = Document::default();
    let r = Region::new(
        polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]),
        Vec::new(),
        d.resolution(),
    )
    .unwrap();
    with_cx(|cx| scx_make::sheet(&[r], &Frame::WORLD, cx))
        .unwrap()
        .body
}

/// The pin's `cylinder_strip(pi/2)`: the quarter cylinder of radius 10 about z, from the x
/// axis to the y axis, heights 0..20 (area 100 pi).
fn quarter_cylinder() -> Brep {
    let d = Document::default();
    let arc = Segment::Arc {
        centre: Point2::new(0.0, 0.0),
        start: Point2::new(10.0, 0.0),
        end: Point2::new(0.0, 10.0),
        sense: Sense::Forward,
    };
    let profile = Polycurve::new(vec![arc], d.resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude_sheet(
            &profile,
            &Frame::WORLD,
            scx_make::Span::new(mm(0.0), mm(20.0)),
            cx,
        )
    })
    .unwrap()
    .body
}

fn law(b: &Brep, edges: &[EdgeId], deg: f64, d: f64) -> Result<Brep, LawError> {
    with_cx(|cx| law_extend(b, edges, deg.to_radians(), d, cx)).map(|done| done.body)
}

/// Law at 0 degrees off the square's edge x = 10, 5 long: the natural extension's 15 x 10
/// (area 150, box 0..15 x 0..10 in z = 0), as the square and a 10 x 5 strip sewn along the
/// edge (two faces, 4 + 4 - 1 edges). At 30 degrees the strip leaves tilted 30 degrees toward
/// the square's normal (+z), its far edge at x = 10 + 5 cos 30, z = 5 sin 30 = 2.5, its area
/// still 10 x 5; at -30 degrees it tilts down to z = -2.5 (the pin's
/// `a_law_extension_at_zero_is_the_natural_one` and `a_law_extension_on_a_plane_at_30_degrees`).
#[test]
fn a_law_extension_off_a_plane() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    let flat = law(&s, &e, 0.0, 5.0).unwrap();
    assert!(rel(area_of(&flat), 150.0) < 1e-9, "{}", area_of(&flat));
    assert_eq!((flat.faces().len(), flat.edges().len()), (2, 7));
    let (lo, hi) = vertex_box(&flat);
    assert!((lo - p(0.0, 0.0, 0.0)).length() < 1e-9 && (hi - p(15.0, 10.0, 0.0)).length() < 1e-9);
    assert_eq!(flat.edges().filter(|e| e.fins().len() == 2).count(), 1);
    for (deg, z) in [(30.0, 2.5), (-30.0, -2.5)] {
        let out = law(&s, &e, deg, 5.0).unwrap();
        assert!(rel(area_of(&out), 150.0) < 1e-9, "{deg}: {}", area_of(&out));
        let (lo, hi) = vertex_box(&out);
        let x = 10.0 + 5.0 * fmath::cos(30f64.to_radians());
        assert!(
            (hi.x - x).abs() < 1e-9 && (hi.y - 10.0).abs() < 1e-9,
            "{deg}: {hi:?}"
        );
        let far = if z > 0.0 { hi.z } else { lo.z };
        assert!((far - z).abs() < 1e-9, "{deg}: {lo:?} {hi:?}");
        assert_eq!(out.faces().len(), 2);
    }
}

/// The quarter cylinder (radius 10, heights 0..20, 100 pi), its top arc extended 5: at 0
/// degrees the cylinder continued, 10 pi/2 25 = 125 pi, up to z = 25 (the strip an exact NURBS cylinder piece);
/// at 30 degrees (toward the outward normal) a quarter of the cone frustum from radius 10 to
/// 12.5 with slant 5, pi/4 (10 + 12.5) 5 more, up to z = 20 + 5 cos 30. The straight side
/// x = 10 extended 5 at 0 degrees: a 20 x 5 plane, 100 pi + 100, down to y = -5 (the pin's
/// `a_law_extension_off_a_cylinder`; scx measures the exact areas, the pin meshes to 1e-3).
#[test]
fn a_law_extension_off_a_cylinder() {
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    let up = law(&c, &top, 0.0, 5.0).unwrap();
    assert!(rel(area_of(&up), 125.0 * PI) < 1e-9, "{}", area_of(&up));
    assert!((vertex_box(&up).1.z - 25.0).abs() < 1e-9);
    assert_eq!(up.faces().len(), 2);
    let cone = law(&c, &top, 30.0, 5.0).unwrap();
    let want = 100.0 * PI + FRAC_PI_4 * 22.5 * 5.0;
    assert!(
        rel(area_of(&cone), want) < 1e-9,
        "{} vs {want}",
        area_of(&cone)
    );
    let (_, hi) = vertex_box(&cone);
    assert!(
        (hi.z - (20.0 + 5.0 * fmath::cos(30f64.to_radians()))).abs() < 1e-9,
        "{hi:?}"
    );
    assert!(
        (hi.x - 12.5).abs() < 1e-9 && (hi.y - 12.5).abs() < 1e-9,
        "{hi:?}"
    );
    assert!(
        cone.faces()
            .any(|f| matches!(f.record().surface, Surface::Cone(_))),
        "the strip a cone"
    );
    let side = [edge_at(&c, p(10.0, 0.0, 10.0))];
    let flat = law(&c, &side, 0.0, 5.0).unwrap();
    assert!(
        rel(area_of(&flat), 100.0 * PI + 100.0) < 1e-9,
        "{}",
        area_of(&flat)
    );
    assert!((vertex_box(&flat).0.y + 5.0).abs() < 1e-9);
}

/// The pin's `law_extensions_refused` by a distance: angles at or past a right angle, or not
/// finite, are refused (89 degrees is taken); the cylinder's top leaning in 60 degrees folds
/// 15 long but not 5; a solid's edge lies between two faces; a hole's edge is not extended.
#[test]
fn law_extensions_refused() {
    let s = square();
    let e = [edge_at(&s, p(10.0, 5.0, 0.0))];
    for deg in [90.0, -90.0, 120.0, f64::NAN, f64::INFINITY] {
        assert!(
            matches!(
                law(&s, &e, deg, 5.0),
                Err(LawError::Refused(LawRefusal::Angle(_)))
            ),
            "{deg}"
        );
    }
    for d in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e9] {
        assert!(
            matches!(
                law(&s, &e, 0.0, d),
                Err(LawError::Refused(LawRefusal::Distance(_)))
            ),
            "{d}"
        );
    }
    assert!(law(&s, &e, 89.0, 5.0).is_ok());
    assert_eq!(
        law(&s, &[], 0.0, 5.0).unwrap_err(),
        LawError::Refused(LawRefusal::NoEdges)
    );
    let c = quarter_cylinder();
    let top = [edge_at(
        &c,
        p(
            10.0 * fmath::cos(FRAC_PI_4),
            10.0 * fmath::sin(FRAC_PI_4),
            20.0,
        ),
    )];
    assert_eq!(
        law(&c, &top, -60.0, 15.0).unwrap_err(),
        LawError::Strip(StripError::Refused(StripRefusal::Folds { strip: 0 }))
    );
    assert!(law(&c, &top, -60.0, 5.0).is_ok());
    let solid = block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body;
    let edge = edge_at(&solid, p(10.0, 5.0, 10.0));
    assert_eq!(
        law(&solid, &[edge], 0.0, 1.0).unwrap_err(),
        LawError::Refused(LawRefusal::NotBoundary(edge))
    );
    let d = Document::default();
    let holed = Region::new(
        polygon(&[(0.0, 0.0), (20.0, 0.0), (20.0, 20.0), (0.0, 20.0)]),
        vec![polygon(&[
            (7.0, 7.0),
            (7.0, 13.0),
            (13.0, 13.0),
            (13.0, 7.0),
        ])],
        d.resolution(),
    )
    .unwrap();
    let holed = with_cx(|cx| scx_make::sheet(&[holed], &Frame::WORLD, cx))
        .unwrap()
        .body;
    let hole = edge_at(&holed, p(13.0, 10.0, 0.0));
    assert_eq!(
        law(&holed, &[hole], 0.0, 1.0).unwrap_err(),
        LawError::Refused(LawRefusal::HoleEdge(hole))
    );
}
