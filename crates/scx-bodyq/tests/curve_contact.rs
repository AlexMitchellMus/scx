// Written for solidcorex. Apache-2.0. The first three tests port solidcore's
// `query/api_queries.rs` tests of `closest_to_members` with a curve probe; their
// expectations are the closed forms the pin's comments state.
//! `curve_contact`: the least distance from a curve to chosen faces and edges, against
//! closed forms (circles, a block's faces, a cylinder's wall).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{BodyqError, BodyqRefusal, ContactError, CurveGap, curve_contact};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, FaceId};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Aim;
use scx_testkit::bodies::made::{block, cylinder};

const AIM: Aim = Aim::Width(1e-10);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn at(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// A cylinder of `radius` standing on the plane z = `z` about the z axis, and its bottom rim:
/// the whole circle of `radius` about (0, 0, `z`).
fn rim(radius: f64, z: f64) -> (Brep, EdgeId) {
    let m = cylinder(
        &at(pt(0.0, 0.0, z)),
        mm(radius),
        mm(10.0),
        &Document::default(),
    )
    .unwrap();
    let e = m
        .body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => (c.frame().origin().z - z).abs() < 1e-12,
            _ => false,
        })
        .unwrap()
        .id();
    (m.body, e)
}

/// The arc of `radius` about `center` over the angles `from..to` (degrees from +x,
/// counterclockwise), in an xy plane.
fn arc(center: Point3, radius: f64, [from, to]: [f64; 2]) -> (Curve, Extent1d) {
    let c = Circle::new(at(center), mm(radius), Sense::Forward).unwrap();
    let over = Extent1d::new(from.to_radians(), to.to_radians()).unwrap();
    (Curve::Circle(c), over)
}

/// The segment from `p` to `q`, over its length.
fn segment(p: Point3, q: Point3) -> (Curve, Extent1d) {
    let d = q - p;
    let len = d.length();
    let line = Line::new(p, d * (1.0 / len)).unwrap();
    (Curve::Line(line), Extent1d::new(0.0, len).unwrap())
}

fn measure(
    (curve, over): &(Curve, Extent1d),
    body: &Brep,
    faces: &[FaceId],
    edges: &[EdgeId],
) -> CurveGap {
    curve_contact(
        curve,
        *over,
        body,
        faces,
        edges,
        AIM,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The arc against the whole circle, as the pin's `arc_to_circle` measures it.
fn arc_to_circle(
    center: Point3,
    radius: f64,
    angles: [f64; 2],
    whole_radius: f64,
    z: f64,
) -> CurveGap {
    let (body, e) = rim(whole_radius, z);
    measure(&arc(center, radius, angles), &body, &[], &[e])
}

/// The gap is `d` to within the aim, and the witness's points are `d` apart.
fn gap_is(c: &CurveGap, d: f64) {
    assert!(
        c.gap.lower() <= d + 1e-12 && d - 1e-10 <= c.gap.upper(),
        "{c:?}"
    );
    assert!((c.gap.upper() - d).abs() <= 1e-9, "{c:?}");
    let w = c.witness.unwrap();
    assert!(
        (w.on_curve.distance(w.on_body.point) - d).abs() <= 1e-9,
        "{c:?}"
    );
}

/// A half circle of radius 35 about the centre of a circle of radius 20 is 15 from it,
/// at points on both.
#[test]
fn concentric_circles_are_their_radii_apart() {
    let c = arc_to_circle(pt(0.0, 0.0, 5.0), 35.0, [0.0, 180.0], 20.0, 5.0);
    gap_is(&c, 15.0);
    let w = c.witness.unwrap();
    let radius = |p: Point3| fmath::hypot(p.x, p.y);
    assert!((radius(w.on_curve) - 35.0).abs() <= 1e-9, "{c:?}");
    assert!((radius(w.on_body.point) - 20.0).abs() <= 1e-9, "{c:?}");
    assert!(w.on_curve.y >= -1e-9, "{c:?}");
    assert!(matches!(
        w.on_body.entity,
        Entity::Edge(_) | Entity::Vertex(_)
    ));
}

/// The radius 35 arc moved 2 up, over its lower left quarter, against the radius 20 circle:
/// a point P of the circle is 35 - |P - C| from the arc's circle, largest |P - C| at
/// P = (0, -20), whose nearest arc point is the arc's end (0, -33): 13 apart.
#[test]
fn shifted_circles_are_nearest_at_their_lowest_points() {
    let c = arc_to_circle(pt(0.0, 2.0, 0.0), 35.0, [180.0, 270.0], 20.0, 0.0);
    gap_is(&c, 13.0);
    let w = c.witness.unwrap();
    assert!(
        w.on_body.point.distance(pt(0.0, -20.0, 0.0)) <= 1e-6,
        "{c:?}"
    );
    assert!(w.on_curve.distance(pt(0.0, -33.0, 0.0)) <= 1e-6, "{c:?}");
    assert!((w.at - 270f64.to_radians()).abs() <= 1e-6, "{c:?}");
}

/// A radius 10 arc about (40, 0) over 0°..170° against the radius 10 circle about the
/// origin: the circles come nearest at 180° on the arc's circle, past its end, and a point
/// at angle t of the arc is sqrt(1700 + 800 cos t) - 10 from the circle, least at the end
/// E (t = 170°), with the circle's point 10 E / |E|.
#[test]
fn an_arc_past_its_end_is_nearest_at_the_end() {
    let end = 170f64.to_radians();
    let c = arc_to_circle(pt(40.0, 0.0, 0.0), 10.0, [0.0, 170.0], 10.0, 0.0);
    let e = pt(40.0 + 10.0 * fmath::cos(end), 10.0 * fmath::sin(end), 0.0);
    let reach = (1700.0 + 800.0 * fmath::cos(end)).sqrt();
    gap_is(&c, reach - 10.0);
    let w = c.witness.unwrap();
    assert!(w.on_curve.distance(e) <= 1e-9, "{c:?}");
    assert_eq!(w.at, end, "{c:?}");
    let near = pt(e.x * 10.0 / reach, e.y * 10.0 / reach, 0.0);
    assert!(w.on_body.point.distance(near) <= 1e-6, "{c:?}");
}

/// A segment over a block's top face (z = 4 over 10 by 6) is its height above it; one
/// reaching past the face is nearest at the face's edge; one through the block touches.
#[test]
fn a_segment_over_a_face_is_its_height_or_reaches_the_edge() {
    let m = block(
        &Frame::WORLD,
        [mm(10.0), mm(6.0), mm(4.0)],
        &Document::default(),
    )
    .unwrap();
    let top = [m.faces.top];
    let c = measure(
        &segment(pt(2.0, 2.0, 9.0), pt(8.0, 4.0, 9.0)),
        &m.body,
        &top,
        &[],
    );
    gap_is(&c, 5.0);
    assert_eq!(c.witness.unwrap().on_body.entity, Entity::Face(m.faces.top));
    // falling from (14, 3, 8) to (12, 3, 6): its lower end is nearest the edge x = 10 at
    // (10, 3, 4), sqrt(2^2 + 2^2) away
    let c = measure(
        &segment(pt(14.0, 3.0, 8.0), pt(12.0, 3.0, 6.0)),
        &m.body,
        &top,
        &[],
    );
    gap_is(&c, 8f64.sqrt());
    let w = c.witness.unwrap();
    assert!(
        w.on_body.point.distance(pt(10.0, 3.0, 4.0)) <= 1e-6,
        "{c:?}"
    );
    assert!(w.on_curve.distance(pt(12.0, 3.0, 6.0)) <= 1e-9, "{c:?}");
    // straight down through the top
    let c = measure(
        &segment(pt(5.0, 3.0, 9.0), pt(5.0, 3.0, 1.0)),
        &m.body,
        &top,
        &[],
    );
    assert!(c.gap.upper() <= 1e-9, "{c:?}");
}

/// A segment beside a cylinder's wall, level with it, is the gap to the wall; above the
/// wall it is nearest the top rim.
#[test]
fn a_segment_beside_a_wall_is_its_gap_to_the_wall_or_the_rim() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &Document::default()).unwrap();
    let wall = [m.faces.wall];
    // along x at y = 20, z = 5: nearest at (0, 20, 5), 17 from the wall
    let c = measure(
        &segment(pt(-5.0, 20.0, 5.0), pt(5.0, 20.0, 5.0)),
        &m.body,
        &wall,
        &[],
    );
    gap_is(&c, 17.0);
    // the same at z = 10: nearest the rim point (0, 3, 7), sqrt(17^2 + 3^2)
    let c = measure(
        &segment(pt(-5.0, 20.0, 10.0), pt(5.0, 20.0, 10.0)),
        &m.body,
        &wall,
        &[],
    );
    gap_is(&c, 298f64.sqrt());
    let w = c.witness.unwrap();
    assert!(w.on_body.point.distance(pt(0.0, 3.0, 7.0)) <= 1e-6, "{c:?}");
}

/// No members, a member the body lacks, and a range off the curve are refused.
#[test]
fn bad_requests_are_refused() {
    let (body, e) = rim(20.0, 0.0);
    let (curve, over) = segment(pt(0.0, 0.0, 1.0), pt(1.0, 0.0, 1.0));
    let run = |over: Extent1d, faces: &[FaceId], edges: &[EdgeId]| {
        curve_contact(
            &curve,
            over,
            &body,
            faces,
            edges,
            AIM,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(
        run(over, &[], &[]),
        Err(ContactError::Query(BodyqError::Refused(
            BodyqRefusal::EmptyBody
        )))
    ));
    let missing = EdgeId::from_raw(9999);
    assert!(matches!(
        run(over, &[], &[missing]),
        Err(ContactError::Query(BodyqError::Refused(
            BodyqRefusal::NoEntity { .. }
        )))
    ));
    let point = Extent1d::new(0.5, 0.5).unwrap();
    assert!(matches!(
        run(point, &[], &[e]),
        Err(ContactError::Query(BodyqError::Refused(
            BodyqRefusal::OutOfRange
        )))
    ));
}
