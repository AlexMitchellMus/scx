// Written for solidcorex. Apache-2.0.
//! Sheets between sheets against closed forms: flat strips, quarter cylinders and a torus
//! quarter whose areas, contacts and tangents are known exactly.

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::Cx;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::{Fullness, Section, Size, SmoothOrder};
use scx_surface::{Cylinder, Definition, NetProof, Plane, Surface};

use super::*;
use crate::{Bound, EndOrder, block, face, sheet};

fn doc() -> Document {
    Document::default()
}

fn res() -> f64 {
    doc().resolution().zone().mm()
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn bx(u: [f64; 2], w: [f64; 2]) -> Bound {
    Bound::Box(Extent2d::from_intervals(
        Extent1d::new(u[0], u[1]).unwrap(),
        Extent1d::new(w[0], w[1]).unwrap(),
    ))
}

/// The plane sheet over `u x w` of the plane at `origin` with normal `z` and `x` axis `x`.
fn flat(origin: Point3, z: Vec3, x: Vec3, u: [f64; 2], w: [f64; 2]) -> Brep {
    let plane = Plane::new(Frame::new(origin, z, x).unwrap());
    face(
        &Surface::Plane(plane),
        &bx(u, w),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The edge of `body` whose middle is `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                curve
                    .point(0.5 * (interval.min() + interval.max()))
                    .distance(at)
                    < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

fn area_of(body: &Brep) -> f64 {
    area(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// `z = 0` over `x, y in [0, 20] x [0, 10]` and `x = 0` over `y, z in [0, 10] x [0, 20]`,
/// sharing the edge along `y` at the origin: interiors `+x` and `+z`, a right angle.
fn corner() -> (Brep, Brep) {
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 20.0],
        [0.0, 10.0],
    );
    // x along +z, so y = x-normal cross +z = -y: w in [-10, 0] is y in [0, 10].
    let b = flat(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        [0.0, 20.0],
        [-10.0, 0.0],
    );
    (a, b)
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

// ---- the round between two sheets ----

#[test]
fn a_right_corner_rounds_to_a_quarter_cylinder() {
    let (a, b) = corner();
    let f = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(5.0)),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(f.round, Round::Cylinder);
    close(f.setback.mm(), 5.0, 1e-12);
    // The quarter of a radius-5 cylinder 10 long.
    close(area_of(&f.made.body), 0.5 * PI * 5.0 * 10.0, 1e-8);
    let face = f.made.body.face(f.made.faces).unwrap();
    let Surface::Cylinder(c) = face.surface() else {
        panic!("not a cylinder");
    };
    close(c.radius().mm(), 5.0, 0.0);
    // Every vertex is a contact: on x = 5, z = 0 or on z = 5, x = 0.
    for vx in f.made.body.vertices() {
        let q = vx.point();
        let on_a = (q.x - 5.0).abs() < 1e-12 && q.z.abs() < 1e-12;
        let on_b = (q.z - 5.0).abs() < 1e-12 && q.x.abs() < 1e-12;
        assert!(on_a || on_b, "{q:?}");
    }
    // The contacts are the edge moved 5 along each interior, on the edge's parameter.
    for (c, want) in f.contacts.iter().zip([p(5.0, 5.0, 0.0), p(0.0, 5.0, 5.0)]) {
        let mid = c.curve.point(0.5 * (c.interval.min() + c.interval.max()));
        assert!(mid.distance(want) < 1e-12, "{mid:?}");
    }
    // Tangent to both sheets at the contacts: the normal there is the sheet's.
    for (uv, n) in [
        (c.from_step(Point2::new(0.0, 5.0)), v(0.0, 0.0, 1.0)),
        (c.from_step(Point2::new(FRAC_PI_2, 5.0)), v(1.0, 0.0, 0.0)),
    ] {
        let m = Vec3::from(
            Surface::Cylinder(*c)
                .normal(uv, [Approach::Above; 2])
                .unwrap(),
        );
        close(m.cross(n).length(), 0.0, 1e-12);
    }
}

#[test]
fn a_chord_gives_the_radius_through_the_angle() {
    let (a, b) = corner();
    let f = Fillet::between(
        &a,
        &b,
        Size::ChordWidth(Length::from_mm(5.0 * SQRT_2)),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    close(f.radius.mm(), 5.0, 1e-12);
    assert_eq!(f.round, Round::Cylinder);
}

#[test]
fn an_open_corner_spans_pi_less_its_angle() {
    // `z = 0` and the plane at 120 degrees to it: interiors `+x` and `(cos 120, 0, sin 120)`.
    let (s, c) = (3f64.sqrt() / 2.0, -0.5);
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 20.0],
        [0.0, 10.0],
    );
    let n = v(s, 0.0, -c); // normal of the second plane, its x along the interior
    let b = flat(p(0.0, 0.0, 0.0), n, v(c, 0.0, s), [0.0, 20.0], [-10.0, 0.0]);
    let r = 4.0;
    let f = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(r)),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let theta = 2.0 * PI / 3.0;
    close(f.setback.mm(), r / scx_num::fmath::tan(theta / 2.0), 1e-12);
    // Every corner of the round lies on a contact line.
    for q in f.made.body.vertices() {
        let on = f.contacts.iter().any(|c| {
            let (a, b) = (c.curve.point(0.0), c.curve.point(1.0));
            let (w, d) = (q.point() - a, b - a);
            w.cross(d).length() / d.length() < 1e-9
        });
        assert!(on, "{:?}", q.point());
    }
    close(area_of(&f.made.body), (PI - theta) * r * 10.0, 1e-8);
}

#[test]
fn fillet_sheets_cuts_both_sheets_back_to_the_contacts() {
    let (a, b) = corner();
    let done = with_cx(|cx| {
        fillet_sheets(
            &a,
            &b,
            Size::Constant(Length::from_mm(5.0)),
            Section::Circle,
            cx,
        )
    })
    .unwrap();
    for s in &done.sheets {
        assert_eq!(s.faces().count(), 1);
        close(area_of(s), 15.0 * 10.0, 1e-8);
    }
    // No vertex of a cut sheet is on the old edge; the contact's ends are vertices.
    for (s, ends) in done.sheets.iter().zip([
        [p(5.0, 0.0, 0.0), p(5.0, 10.0, 0.0)],
        [p(0.0, 0.0, 5.0), p(0.0, 10.0, 5.0)],
    ]) {
        assert!(
            s.vertices()
                .all(|q| q.point().x.abs() > 1e-9 || q.point().z.abs() > 1e-9)
        );
        for e in ends {
            assert!(s.vertices().any(|q| q.point().distance(e) < 1e-12), "{e:?}");
        }
    }
}

/// The annulus `10 <= r <= 20` at `z = 0` and the tube `r = 10`, `0 <= z <= 10`, sharing
/// the circle `r = 10, z = 0`: interiors outward and up.
fn ring_and_tube() -> (Brep, Brep) {
    let d = doc();
    let o = Point2::new(0.0, 0.0);
    let ring = Region::new(
        vec![Segment::circle(o, 20.0, Sense::Forward)],
        vec![vec![Segment::circle(o, 10.0, Sense::Reversed)]],
        d.resolution(),
    )
    .unwrap();
    let a = sheet(&[ring], &Frame::WORLD, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let cyl = Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
    let (lo, hi) = (
        cyl.from_step(Point2::new(0.0, 0.0)),
        cyl.from_step(Point2::new(TAU, 10.0)),
    );
    let b = face(
        &Surface::Cylinder(cyl),
        &bx([lo.x, hi.x], [lo.y, hi.y]),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    (a, b)
}

#[test]
fn a_ring_on_a_tube_rounds_to_a_torus_quarter() {
    let d = doc();
    let (a, b) = ring_and_tube();
    let f = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(5.0)),
        Section::Circle,
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    assert_eq!(f.round, Round::Torus);
    let (big, r) = (15.0, 5.0);
    // 2 pi r times the integral of (R + r cos v) over the quarter from v = pi to 3 pi / 2.
    let want = TAU * r * (big * FRAC_PI_2 - r);
    close(area_of(&f.made.body), want, 1e-7);
    // The contacts: the circles r = 15 at z = 0 and r = 10 at z = 5.
    let radius = |c: &Contact| match &c.curve {
        scx_curve::Curve::Circle(k) => (k.radius().mm(), k.frame().origin().z),
        _ => panic!("not a circle"),
    };
    let [ca, cb] = &f.contacts;
    let (ra, za) = radius(ca);
    let (rb, zb) = radius(cb);
    close(ra, 15.0, 1e-12);
    close(za, 0.0, 1e-12);
    close(rb, 10.0, 1e-12);
    close(zb, 5.0, 1e-12);
    // The tube's side is curved: cutting it back waits for the curve imprint.
    let e = with_cx(|cx| {
        fillet_sheets(
            &a,
            &b,
            Size::Constant(Length::from_mm(5.0)),
            Section::Circle,
            cx,
        )
    })
    .unwrap_err();
    assert_eq!(
        e,
        SheetBlendError::Unsupported(SheetBlendUnsupported::CurvedImprint)
    );
}

#[test]
fn crossing_planes_round_the_quadrant_chosen() {
    // `z = 0` over `[-10, 10]^2` and `x = 0` over `y, z in [-10, 10]^2`, crossing on the y
    // axis. Keep `x > 0` of the first (front of the second, normal +x) and `z > 0` of the
    // second (front of the first, normal +z).
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [-10.0, 10.0],
        [-10.0, 10.0],
    );
    let b = flat(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        [-10.0, 10.0],
        [-10.0, 10.0],
    );
    let r = Length::from_mm(3.0);
    let done = with_cx(|cx| {
        fillet_crossing(
            &a,
            &b,
            [SheetSide::Front, SheetSide::Front],
            Size::Constant(r),
            Section::Circle,
            cx,
        )
    })
    .unwrap();
    for part in &done.parts {
        close(area_of(part), 200.0, 1e-8);
    }
    for s in &done.fillet.sheets {
        close(area_of(s), 7.0 * 20.0, 1e-8);
    }
    close(
        area_of(&done.fillet.fillet.made.body),
        FRAC_PI_2 * 3.0 * 20.0,
        1e-8,
    );
    // The round sits in the quadrant kept.
    for q in done.fillet.fillet.made.body.vertices() {
        assert!(q.point().x >= -1e-12 && q.point().z >= -1e-12);
    }
    // The other side of the second: the round turns to x < 0.
    let back = with_cx(|cx| {
        fillet_crossing(
            &a,
            &b,
            [SheetSide::Back, SheetSide::Front],
            Size::Constant(r),
            Section::Circle,
            cx,
        )
    })
    .unwrap();
    for q in back.fillet.fillet.made.body.vertices() {
        assert!(q.point().x <= 1e-12 && q.point().z >= -1e-12);
    }
}

#[test]
fn the_fillet_refusals_name_the_input() {
    let (a, b) = corner();
    let d = doc();
    let fillet = |a: &Brep, b: &Brep, s: (Size, Section)| {
        Fillet::between(a, b, s.0, s.1, &mut PlainCx::new().cx(&d)).unwrap_err()
    };
    let r5 = (Size::Constant(Length::from_mm(5.0)), Section::Circle);
    // Flat continuation: `z = 0` on both sides of the y axis.
    let left = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [-20.0, 0.0],
        [0.0, 10.0],
    );
    assert!(matches!(
        fillet(&a, &left, r5),
        SheetBlendError::Refused(SheetBlendRefusal::Angle { .. })
    ));
    // Apart.
    let far = flat(
        p(0.0, 0.0, 50.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        [0.0, 20.0],
        [-10.0, 0.0],
    );
    assert_eq!(
        fillet(&a, &far, r5),
        SheetBlendError::Refused(SheetBlendRefusal::NoSharedEdge)
    );
    // Sizes.
    let zero = (Size::Constant(Length::from_mm(0.0)), Section::Circle);
    assert!(matches!(
        fillet(&a, &b, zero),
        SheetBlendError::Refused(SheetBlendRefusal::Size { .. })
    ));
    // A chord or conic section is not a round here.
    let chord = (Size::Constant(Length::from_mm(5.0)), Section::Chord);
    assert_eq!(
        fillet(&a, &b, chord),
        SheetBlendError::Unsupported(SheetBlendUnsupported::Section)
    );
    // A solid.
    let solid = block(
        &Frame::WORLD,
        [1.0, 1.0, 1.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body;
    assert_eq!(
        fillet(&solid, &b, r5),
        SheetBlendError::Refused(SheetBlendRefusal::NotSheet { operand: 0 })
    );
    // A setback past the sheet.
    let short = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 3.0],
        [0.0, 10.0],
    );
    let e = with_cx(|cx| fillet_sheets(&short, &b, r5.0, r5.1, cx)).unwrap_err();
    assert!(
        matches!(
            e,
            SheetBlendError::Refused(SheetBlendRefusal::Setback { .. })
                | SheetBlendError::Boolean(_)
        ),
        "{e:?}"
    );
    // Planes that never cross.
    let up = flat(
        p(0.0, 0.0, 5.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 20.0],
        [0.0, 10.0],
    );
    let e =
        with_cx(|cx| fillet_crossing(&a, &up, [SheetSide::Front; 2], r5.0, r5.1, cx)).unwrap_err();
    assert_eq!(e, SheetBlendError::Refused(SheetBlendRefusal::NoCrossing));
    assert_eq!(e.name(), "sheet_blend_no_crossing");
}

// ---- the blend between two sheet edges ----

/// `z = 0` over `[0, 10]^2` and `z = 5` over `x in [15, 25], y in [0, 10]`: the edges
/// `x = 10` and `x = 15` face each other across a 5 by 5 step.
fn step(turned: bool) -> (Brep, EdgeId, Brep, EdgeId) {
    let a = flat(
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(1.0, 0.0, 0.0),
        [0.0, 10.0],
        [0.0, 10.0],
    );
    let b = if turned {
        // x = 40 - u, y = 10 - w: the same sheet, its edges the other way.
        flat(
            p(40.0, 10.0, 5.0),
            v(0.0, 0.0, 1.0),
            v(-1.0, 0.0, 0.0),
            [15.0, 25.0],
            [0.0, 10.0],
        )
    } else {
        flat(
            p(0.0, 0.0, 5.0),
            v(0.0, 0.0, 1.0),
            v(1.0, 0.0, 0.0),
            [15.0, 25.0],
            [0.0, 10.0],
        )
    };
    let ea = edge_at(&a, p(10.0, 5.0, 0.0));
    let eb = edge_at(&b, p(15.0, 5.0, 5.0));
    (a, ea, b, eb)
}

fn blend(order: EndOrder, turned: bool) -> EdgeBlend {
    let (a, ea, b, eb) = step(turned);
    let side = |body, edge| BlendSide { body, edge, order };
    blend_edges(
        side(&a, ea),
        side(&b, eb),
        5,
        [0.0, 0.0],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

#[test]
fn a_position_blend_of_a_step_is_the_flat_strip() {
    let e = blend(EndOrder::G0, false);
    // The strip between the lines, in the plane x - z = 10, 10 long and 5 root 2 wide.
    close(area_of(&e.made.body), 10.0 * 5.0 * SQRT_2, 1e-7);
    for q in e.made.body.vertices() {
        close(q.point().x - q.point().z, 10.0, 1e-9);
    }
    for s in &e.seams {
        assert!(
            matches!(s.gap, SeamGap::Proved(l) if l.mm() <= res()),
            "{s:?}"
        );
        // The strip meets each sheet at 45 degrees.
        close(s.angle_at_stations, PI / 4.0, 1e-9);
    }
    assert_eq!(e.made.body.faces().count(), 1);
    assert_eq!(e.made.body.edges().count(), 4);
}

#[test]
fn a_tangent_blend_leaves_each_sheet_flat() {
    for turned in [false, true] {
        let e = blend(EndOrder::G1, turned);
        for s in &e.seams {
            close(s.angle_at_stations, 0.0, 1e-9);
            assert!(
                matches!(s.gap, SeamGap::Proved(l) if l.mm() <= res()),
                "{s:?}"
            );
        }
        // Not twisted: the corners at v = 0 are the near ends, one step apart.
        let surface = e.definition.rebuild().unwrap();
        let at = |u, w| Point3::from_array(surface.point([u, w], [Approach::Above; 2]).unwrap());
        close(at(0.0, 0.0).distance(at(1.0, 0.0)), 5.0 * SQRT_2, 1e-9);
        close(at(0.0, 1.0).distance(at(1.0, 1.0)), 5.0 * SQRT_2, 1e-9);
    }
}

#[test]
fn a_curvature_blend_holds_the_flat_sheets_too() {
    let e = blend(EndOrder::G2, false);
    for s in &e.seams {
        close(s.angle_at_stations, 0.0, 1e-9);
    }
}

#[test]
fn blend_edges_refuses_a_solid_edge_with_no_face_and_few_stations() {
    let (a, ea, b, eb) = step(false);
    let side = |body, edge| BlendSide {
        body,
        edge,
        order: EndOrder::G0,
    };
    let run = |n| {
        blend_edges(
            side(&a, ea),
            side(&b, eb),
            n,
            [0.0, 0.0],
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_err()
    };
    assert!(matches!(
        run(1),
        SheetBlendError::Refused(SheetBlendRefusal::Stations { count: 1 })
    ));
}

// ---- the definition and the frames ----

fn two_lines() -> Vec<Vec<crate::SectionFrame>> {
    let a = point_frames(&[p(0.0, 0.0, 0.0), p(0.0, 10.0, 0.0)], v(1.0, 0.0, 0.0), 4).unwrap();
    let b = point_frames(&[p(5.0, 0.0, 3.0), p(5.0, 10.0, 3.0)], v(-1.0, 0.0, 0.0), 4).unwrap();
    vec![a, b]
}

#[test]
fn a_definition_rebuilds_and_recertifies_its_surface() {
    let (def, blended) =
        SectionBlendDefinition::new(two_lines(), [EndOrder::G1; 2], [0.0, 0.0]).unwrap();
    let own = def.rebuild().unwrap();
    assert_eq!(own, blended.surface);
    assert!(def.recertify(&blended.surface).unwrap());
    // Turned in its parameters it is still the definition's.
    assert!(
        def.recertify(&own.swapped().reversed(scx_nurbs_surface::ParamAxis::U))
            .unwrap()
    );
    // Moved, the definition with the motion is the moved surface's, and the old one is not.
    let m = Affine::translation(v(1.0, 2.0, 3.0));
    let moved = own.transformed(&m).unwrap();
    let def2 = def.transformed(m);
    assert_eq!(def2.motions().len(), 1);
    assert!(def2.recertify(&moved).unwrap());
    assert!(!def.recertify(&moved).unwrap());
    assert!(!def2.recertify(&own).unwrap());
}

#[test]
fn point_frames_are_even_along_the_polyline() {
    // An L of legs 3 and 1: four stations at arc lengths 0, 4/3, 8/3 and 4.
    let pts = [p(0.0, 0.0, 0.0), p(3.0, 0.0, 0.0), p(3.0, 1.0, 0.0)];
    let f = point_frames(&pts, v(0.0, 0.0, 1.0), 4).unwrap();
    let want = [
        p(0.0, 0.0, 0.0),
        p(4.0 / 3.0, 0.0, 0.0),
        p(8.0 / 3.0, 0.0, 0.0),
        p(3.0, 1.0, 0.0),
    ];
    for (s, w) in f.iter().zip(want) {
        assert!(s.p.distance(w) < 1e-12, "{:?} against {w:?}", s.p);
    }
    assert!(matches!(
        point_frames(&pts, v(0.0, 0.0, 1.0), 1),
        Err(SheetBlendError::Refused(SheetBlendRefusal::Stations {
            count: 1
        }))
    ));
    assert!(matches!(
        point_frames(&pts, v(f64::NAN, 0.0, 1.0), 4),
        Err(SheetBlendError::Refused(SheetBlendRefusal::NotFinite))
    ));
}

#[test]
fn open_sections_turn_end_to_nearer_end() {
    let d = doc();
    let s0 = [p(0.0, 0.0, 0.0), p(0.0, 10.0, 0.0)];
    let same = [p(5.0, 0.0, 0.0), p(5.0, 10.0, 0.0)];
    let back = [p(5.0, 10.0, 0.0), p(5.0, 0.0, 0.0)];
    assert_eq!(
        open_section_turns(&[s0, same, back], &d).unwrap(),
        [false, false, true]
    );
    // A turned section is compared after its turn: back, then same again, turns again.
    assert_eq!(
        open_section_turns(&[s0, back, same], &d).unwrap(),
        [false, true, false]
    );
    let shut = [p(1.0, 1.0, 1.0), p(1.0, 1.0, 1.0)];
    assert_eq!(
        open_section_turns(&[s0, shut], &d).unwrap_err(),
        SheetBlendError::Unsupported(SheetBlendUnsupported::ClosedSection { section: 1 })
    );
}

#[test]
fn section_frames_outward_leave_square_to_the_edge() {
    let (a, ea, _, _) = step(false);
    let f = section_frames_outward(&a, &[ea], v(1.0, 0.0, 0.0), 3).unwrap();
    assert_eq!(f.len(), 3);
    for s in &f {
        let leave = s.leave;
        close(
            leave
                .normalized()
                .map_or(0.0, |l| Vec3::from(l).dot(v(1.0, 0.0, 0.0))),
            1.0,
            1e-12,
        );
        close(s.p.x, 10.0, 1e-12);
    }
    // In the plane, the frames ask for `leave` as given.
    let g = section_frames(&a, &[ea], v(1.0, 0.0, 0.0), 3, 0.5).unwrap();
    assert_eq!(g.len(), 3);
}

fn g2() -> Section {
    Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    }
}

/// How fast the round leaves a sheet of the right corner (`z = 0` at `v = 0`,
/// `x = 0` at `v = 1`): the distances `h` and `h / 2` along `v` from its foot, as a ratio.
fn leave_ratio(s: &Surface, u: f64, from_start: bool, h: f64) -> f64 {
    let at = |d: f64| {
        let v = if from_start { d } else { 1.0 - d };
        let q = s.point(Point2::new(u, v));
        if from_start { q.z.abs() } else { q.x.abs() }
    };
    at(h) / at(0.5 * h)
}

#[test]
fn a_curvature_round_is_a_rolling_blend_of_contact_order_3() {
    let (a, b) = corner();
    let d = doc();
    let r = Length::from_mm(5.0);
    let f = Fillet::between(&a, &b, Size::Constant(r), g2(), &mut PlainCx::new().cx(&d)).unwrap();
    assert_eq!(f.round, Round::Rolling);
    assert_eq!(f.order, 3);
    close(f.radius.mm(), 5.0, 0.0);
    close(f.setback.mm(), 5.0, 1e-12);
    // The feet's series certify the span: the net is within a bound of the blend's surface.
    let NetProof::Certified { bound } = f.proof else {
        panic!("{:?}", f.proof);
    };
    assert!(bound > 0.0 && bound <= 1e-5, "{bound}");
    let face = f.made.body.face(f.made.faces).unwrap();
    let Surface::Procedural(p) = face.surface() else {
        panic!("not a procedural surface");
    };
    assert!(matches!(p.definition(), Definition::Blend(_)));
    let u = {
        let dom = p.net().domain();
        0.5 * (dom.x_interval().min() + dom.x_interval().max())
    };
    // The feet are the circle's contacts (5, y, 0) and (0, y, 5).
    let (q0, q1) = (
        face.surface().point(Point2::new(u, 0.0)),
        face.surface().point(Point2::new(u, 1.0)),
    );
    close(q0.x, 5.0, 1e-9);
    close(q0.z, 0.0, 1e-9);
    close(q1.x, 0.0, 1e-9);
    close(q1.z, 5.0, 1e-9);
    // Contact of order 3: the distance from each sheet falls at least as the cube of the
    // step (a circle's falls as the square, so halving the step divides it by 4). Between
    // two planes the cubic term vanishes too and it falls as the fourth power, as in the
    // pin's `two_planes_meet_the_section_at_order_n_plus_2`: halving divides it by 16.
    for from_start in [true, false] {
        let ratio = leave_ratio(face.surface(), u, from_start, 0.02);
        assert!((ratio - 16.0).abs() < 0.8, "{from_start}: {ratio}");
    }
    // The round stays in the corner's square.
    for i in 0..=10 {
        let q = face.surface().point(Point2::new(u, f64::from(i) / 10.0));
        assert!(
            q.x > -1e-9 && q.x < 5.0 + 1e-9 && q.z > -1e-9 && q.z < 5.0 + 1e-9,
            "{q:?}"
        );
    }
    // Along its edge, it is the same at every station.
    let (lo, hi) = (
        face.surface().point(Point2::new(u, 0.5)),
        face.surface().point(Point2::new(u + 3.0, 0.5)),
    );
    close(lo.x, hi.x, 1e-9);
    close(lo.z, hi.z, 1e-9);
    // The sheets cut back to the contacts as for a circular round.
    let done = with_cx(|cx| fillet_sheets(&a, &b, Size::Constant(r), g2(), cx)).unwrap();
    for s in &done.sheets {
        close(area_of(s), 15.0 * 10.0, 1e-8);
    }
    assert_eq!(done.fillet.round, Round::Rolling);
}

#[test]
fn a_chord_width_on_a_ring_is_the_same_torus() {
    // The ring and tube of `a_ring_on_a_tube_rounds_to_a_torus_quarter`, sized by the width
    // 5 sqrt 2 between the contacts (a right angle: radius 5) instead of by the radius.
    let (a, b) = ring_and_tube();
    let f = Fillet::between(
        &a,
        &b,
        Size::ChordWidth(Length::from_mm(5.0 * SQRT_2)),
        Section::Circle,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(f.round, Round::Torus);
    close(f.radius.mm(), 5.0, 1e-12);
}

#[test]
fn a_rolling_round_along_a_whole_circle_waits_for_the_seam() {
    let (a, b) = ring_and_tube();
    let e = Fillet::between(
        &a,
        &b,
        Size::Constant(Length::from_mm(5.0)),
        g2(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        SheetBlendError::Make(crate::MakeError::Unsupported(crate::Unsupported::NurbsFace))
    );
}

/// A chain along three faces of a block (the top-front edge, the front-right upright, the
/// bottom-right edge: no face bounds all three) takes each edge's own support face, where one
/// face bounding every edge was needed before.
#[test]
fn a_chain_along_several_faces_takes_a_support_face_for_each_edge() {
    let b = block(
        &Frame::WORLD,
        [10.0, 8.0, 6.0].map(Length::from_mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let chain = [
        edge_at(&b, p(5.0, 0.0, 6.0)),
        edge_at(&b, p(10.0, 0.0, 3.0)),
        edge_at(&b, p(10.0, 4.0, 0.0)),
    ];
    let leave = v(1.0, 1.0, 0.0);
    let frames = section_frames(&b, &chain, leave, 12, 0.5).unwrap();
    assert_eq!(frames.len(), 12);
    // The chain's ends and its corners.
    close(frames[0].p.x, 0.0, 1e-9);
    close(frames[0].p.z, 6.0, 1e-9);
    close(frames[11].p.y, 8.0, 1e-9);
    close(frames[11].p.z, 0.0, 1e-9);
    // On the top-front edge the top face holds all of `leave`; on every edge the frame's
    // direction lies in the face it was read from (a unit vector perpendicular to that face's
    // normal), and none runs along its edge.
    let first = Vec3::from(frames[0].leave.normalized().unwrap());
    close(
        first.dot(v(1.0, 1.0, 0.0).normalized().map(Vec3::from).unwrap()),
        1.0,
        1e-9,
    );
    for f in &frames {
        assert!(f.leave.length() > 0.5, "{:?}", f.leave);
    }
    // Every station of the same edge shares its support face: the leave direction is constant
    // along a straight edge of a plane face.
    let upright: Vec<_> = frames
        .iter()
        .filter(|f| (f.p.x - 10.0).abs() < 1e-9 && f.p.y.abs() < 1e-9 && f.p.z > 0.0 && f.p.z < 6.0)
        .collect();
    for w in upright.windows(2) {
        close(
            w[0].leave.dot(w[1].leave) / (w[0].leave.length() * w[1].leave.length()),
            1.0,
            1e-9,
        );
    }
    // A direction no face of an edge holds enough of is refused by name.
    let flat = section_frames(&b, &chain, v(1.0, 1.0, 1.0), 12, 0.9);
    assert!(matches!(
        flat,
        Err(SheetBlendError::Refused(SheetBlendRefusal::NoSupport))
    ));
}
