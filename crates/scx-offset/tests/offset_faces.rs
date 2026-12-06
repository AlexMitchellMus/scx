// Written for solidcorex. Apache-2.0.
//! Face offsets against closed forms (research 80, OF2's truth row): per-face distances give
//! the closed-form surfaces, each offset point is the source's moved along its normal, a
//! collapse is named at the distance where the size reaches zero, and the defined routes
//! (NURBS, a G2 round, a spindle torus face) and the blend identity are within their bounds.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::PlainCx;
use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line2};
use scx_make::{Bound, Fillet, Round, face};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_offset::{
    FaceOffset, OffsetFacesError, OffsetSurfaceError, Part, Route, SurfaceOffset, offset_surface,
    offset_surfaces,
};
use scx_surface::blend::{Blend, Fullness, Section, Side, Size, SmoothOrder, Support};
use scx_surface::{
    BlendSurface, Cone, Cylinder, Definition, OffsetProof, Plane, Procedural, Surface, Torus, UvMap,
};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];
/// Loose, so the debug build's fits stay short: the points checked are the definition's, exact
/// whatever the aim.
const AIM: f64 = 1e-2;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::default()
}

fn frame(origin: Point3, z: Vec3) -> Frame {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Frame::new(origin, z, hint).unwrap()
}

fn world() -> Frame {
    frame(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0))
}

fn ext(u: [f64; 2], v: [f64; 2]) -> Extent2d {
    Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap()
}

fn faces(
    body: &Brep,
    asks: &[(FaceId, f64)],
    budget: &mut Budget,
) -> Result<Vec<FaceOffset>, OffsetFacesError> {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    offset_surfaces(body, &asks, AIM, budget, &Stop::new())
}

fn one(body: &Brep, f: FaceId, d: f64) -> Result<FaceOffset, OffsetFacesError> {
    faces(body, &[(f, d)], &mut Budget::new(50_000_000)).map(|mut v| v.remove(0))
}

fn refusal(body: &Brep, f: FaceId, d: f64) -> OffsetSurfaceError {
    match one(body, f, d) {
        Err(OffsetFacesError::Face { face, cause }) => {
            assert_eq!(face, f);
            cause
        }
        other => panic!("{other:?}"),
    }
}

/// A grid of `n x n` points strictly inside `b`.
fn grid(b: Extent2d, n: usize) -> Vec<Point2> {
    let mut out = Vec::new();
    for i in 0..n {
        for j in 0..n {
            let s = (i as f64 + 0.5) / n as f64;
            let t = (j as f64 + 0.5) / n as f64;
            out.push(Point2::new(
                b.x_min() + s * (b.x_max() - b.x_min()),
                b.y_min() + t * (b.y_max() - b.y_min()),
            ));
        }
    }
    out
}

/// The offset's point at `map(uv)` is the source's at `uv` moved `d` along its normal, within
/// `tol`, at every `uv`.
fn moved_along_normal(source: &Surface, off: &SurfaceOffset, d: f64, uvs: &[Point2], tol: f64) {
    for &uv in uvs {
        let n = Vec3::from(source.normal(uv, ABOVE).unwrap());
        let want = source.point(uv) + n * d;
        let got = off.surface.point(off.map.apply(uv));
        let gap = got.distance(want);
        assert!(gap <= tol, "at {uv:?}: {got:?} against {want:?} ({gap})");
    }
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

// ------------------------------------------------------------- closed forms

#[test]
fn a_blocks_faces_move_outward_each_by_its_own_distance() {
    let made = scx_make::block(
        &world(),
        [mm(10.0), mm(20.0), mm(30.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let body = &made.body;
    let centre = Point3::new(5.0, 10.0, 15.0);
    let ids = [
        made.faces.bottom,
        made.faces.top,
        made.faces.sides[0],
        made.faces.sides[1],
        made.faces.sides[2],
        made.faces.sides[3],
    ];
    let asks: Vec<_> = ids
        .iter()
        .zip([1.0, 2.0, -0.5, 3.0, -4.0, 0.25])
        .map(|(&f, d)| (f, d))
        .collect();
    // Closed forms read no budget: a budget of nothing is enough.
    let mut budget = Budget::new(0);
    let got = faces(body, &asks, &mut budget).unwrap();
    assert_eq!(budget.used(), 0);
    for (off, &(id, d)) in got.iter().zip(&asks) {
        assert_eq!(off.face, id);
        assert_eq!(off.offset.route, Route::Closed);
        assert!(matches!(off.offset.surface, Surface::Plane(_)));
        let source = body.face(id).unwrap().surface();
        // Outward is away from the centre, a truth the regions do not decide.
        for uv in grid(ext([0.0, 1.0], [0.0, 1.0]), 3) {
            let p = source.point(uv);
            let n = Vec3::from(source.normal(uv, ABOVE).unwrap());
            let out = if (p - centre).dot(n) > 0.0 { n } else { -n };
            let q = off.offset.surface.point(off.offset.map.apply(uv));
            assert!(q.distance(p + out * d) < 1e-12, "{q:?} {p:?} {d}");
        }
    }
}

#[test]
fn a_cylinders_wall_grows_by_the_distance_and_collapses_at_its_radius() {
    let made =
        scx_make::cylinder(&world(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (body, wall) = (&made.body, made.faces.wall);
    let off = one(body, wall, 2.0).unwrap();
    let Surface::Cylinder(c) = &off.offset.surface else {
        panic!("{:?}", off.offset.surface)
    };
    assert_eq!(c.radius().mm(), 7.0);
    let source = body.face(wall).unwrap().surface();
    let uvs = grid(body.face(wall).unwrap().uv_box().unwrap(), 4);
    moved_along_normal(source, &off.offset, off.along.mm(), &uvs, 1e-12);
    // Inward to just short of the axis builds; to the axis collapses, named at -r.
    let thin = one(body, wall, -4.99).unwrap();
    let Surface::Cylinder(c) = &thin.offset.surface else {
        panic!()
    };
    close(c.radius().mm(), 0.01, 1e-12);
    assert_eq!(
        refusal(body, wall, -5.0),
        OffsetSurfaceError::Collapses {
            part: Part::Radius,
            radius: 0.0,
            at: -5.0
        }
    );
}

#[test]
fn a_sphere_grows_and_collapses_at_its_centre() {
    let made = scx_make::sphere(&world(), mm(4.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (body, f) = (&made.body, made.faces.face);
    let off = one(body, f, 1.0).unwrap();
    let Surface::Sphere(s) = &off.offset.surface else {
        panic!()
    };
    assert_eq!(s.radius().mm(), 5.0);
    let source = body.face(f).unwrap().surface();
    moved_along_normal(
        source,
        &off.offset,
        1.0,
        &grid(ext([0.0, 1.0], [0.1, 0.9]), 4),
        1e-12,
    );
    let OffsetSurfaceError::Collapses { part, radius, at } = refusal(body, f, -6.0) else {
        panic!()
    };
    assert_eq!((part, radius, at), (Part::Radius, -2.0, -4.0));
}

#[test]
fn a_frustums_wall_refuses_only_past_its_narrow_rims_apex() {
    // Radii 2 at the base and 6 at the top over a height of 8: tan h = 1/2.
    let made = scx_make::cone(
        &world(),
        [mm(2.0), mm(6.0)],
        mm(8.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let (body, wall) = (&made.body, made.faces.wall);
    let cos = 8.0 / 80f64.sqrt();
    // The narrow rim's radius reaches zero at a depth of 2 / cos h.
    let limit = -2.0 / cos;
    let near = one(body, wall, 0.99 * limit).unwrap();
    assert_eq!(near.offset.route, Route::Closed);
    let source = body.face(wall).unwrap().surface();
    let uvs = grid(body.face(wall).unwrap().uv_box().unwrap(), 4);
    moved_along_normal(source, &near.offset, near.along.mm(), &uvs, 1e-12);
    let OffsetSurfaceError::Collapses { part, radius, at } = refusal(body, wall, 1.01 * limit)
    else {
        panic!()
    };
    assert_eq!(part, Part::Apex);
    assert!(radius < 0.0);
    close(at, limit, 1e-9);
    // Outward is never a collapse.
    let out = one(body, wall, 3.0).unwrap();
    moved_along_normal(source, &out.offset, 3.0, &uvs, 1e-12);
}

#[test]
fn a_cone_to_its_apex_moves_its_apex_inward() {
    // Until research 74 §93 (CO12) this asserted a refusal (`Collapses` at the apex): a face
    // that reaches its apex has no radius to lose, and its inward offset is the cone whose
    // apex moved d / sin h along the axis (sin h = 3/5 here), the face running to it.
    let made = scx_make::cone(
        &world(),
        [mm(0.0), mm(6.0)],
        mm(8.0),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let (body, wall) = (&made.body, made.faces.wall);
    let off = one(body, wall, -0.01).unwrap();
    let Surface::Cone(c) = &off.offset.surface else {
        panic!("{off:?}")
    };
    let apex = c.frame().origin().z - c.radius().mm() / c.slope();
    assert!((apex - 0.01 / 0.6).abs() < 1e-12, "{apex}");
    assert!(one(body, wall, 0.5).is_ok());
}

#[test]
fn a_cone_face_clear_of_its_apex_is_placed_again_at_its_wide_end() {
    // The apex at the frame's origin (radius 0 at v = 0), the face over v in [4, 8]: an
    // inward offset gives the kind a negative radius at v = 0, but the face's radii stay
    // positive, so the cone is placed again at v = 8 and its v shifted.
    let cone = Cone::new(world(), mm(0.0), scx_num::fmath::atan(0.5), Sense::Forward).unwrap();
    let s = Surface::Cone(cone);
    let b = ext([0.0, 0.5], [4.0, 8.0]);
    let made = face(&s, &Bound::Box(b), &mut PlainCx::new().cx(&doc())).unwrap();
    let off = one(&made.body, made.faces, -1.0).unwrap();
    assert_eq!(off.offset.route, Route::Closed);
    // `v = 8` is the new frame's `v = 0`.
    let at = off.offset.map.apply(Point2::new(0.25, 8.0));
    assert!(at.distance(Point2::new(0.25, 0.0)) < 1e-12, "{at:?}");
    moved_along_normal(&s, &off.offset, -1.0, &grid(b, 4), 1e-12);
    // Its least radius, 2 at v = 4, reaches zero at a depth of 2 / cos h: the face's extent
    // decides, so a step just short of it still builds.
    let limit = -2.0 / (2.0 / 5f64.sqrt());
    let near = one(&made.body, made.faces, 0.999 * limit).unwrap();
    moved_along_normal(&s, &near.offset, 0.999 * limit, &grid(b, 4), 1e-9);
    let OffsetSurfaceError::Collapses { part, at, .. } =
        refusal(&made.body, made.faces, 1.01 * limit)
    else {
        panic!()
    };
    assert_eq!(part, Part::Apex);
    close(at, limit, 1e-12);
}

#[test]
fn a_torus_tube_collapses_and_a_spindle_folds_over_the_whole_torus() {
    let made =
        scx_make::torus(&world(), mm(10.0), mm(3.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let (body, f) = (&made.body, made.faces.face);
    let off = one(body, f, 1.0).unwrap();
    let Surface::Torus(t) = &off.offset.surface else {
        panic!()
    };
    assert_eq!(t.minor().mm(), 4.0);
    assert_eq!(
        refusal(body, f, -3.0),
        OffsetSurfaceError::Collapses {
            part: Part::Tube,
            radius: 0.0,
            at: -3.0
        }
    );
    // Out by 8 the minor radius passes the major: no kind, and over the whole torus the
    // inner equator (its radius of curvature there 7 along the outward normal) folds.
    let OffsetSurfaceError::Collapses { part, radius, at } = refusal(body, f, 8.0) else {
        panic!()
    };
    assert!(matches!(part, Part::Fold { .. }), "{part:?}");
    assert!(radius <= 0.0 && at > 0.0 && at <= 8.0, "{radius} {at}");
}

#[test]
fn a_spindle_offset_of_a_torus_face_clear_of_the_axis_is_defined() {
    let torus = Torus::new(world(), mm(10.0), mm(3.0), Sense::Forward).unwrap();
    let s = Surface::Torus(torus);
    // The outer band: v = 0 is the outer equator.
    let b = ext([0.0, 0.25], [-0.15, 0.15]);
    close(s.point(Point2::new(0.0, 0.0)).x, 13.0, 1e-12);
    let made = face(&s, &Bound::Box(b), &mut PlainCx::new().cx(&doc())).unwrap();
    let off = one(&made.body, made.faces, 8.0).unwrap();
    assert_eq!(off.offset.route, Route::Defined);
    moved_along_normal(&s, &off.offset, 8.0, &grid(b, 4), 1e-9);
}

// ---------------------------------------------------------- defined routes

/// The exact NURBS image of a radius-5 cylinder over a quarter turn.
fn nurbs_cylinder() -> Surface {
    let c = Cylinder::new(world(), mm(5.0), Sense::Forward).unwrap();
    let n = c.to_nurbs(&ext([0.0, 2.5 * PI], [0.0, 10.0])).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The same cylinder with `u` and `v` exchanged (`u` along the axis, its normal pointing in)
/// and its turn raised to degree 3, the same surface exactly: the net is no revolution
/// (`offset_revolved` reads a degree-2 turn along `u` or `v`).
fn nurbs_cylinder_across() -> Surface {
    let Surface::Nurbs(n) = nurbs_cylinder() else {
        unreachable!()
    };
    let raised = n
        .swapped()
        .elevate(scx_nurbs_surface::ParamAxis::V, 1)
        .unwrap();
    Surface::Nurbs(Arc::new(raised))
}

/// A NURBS net read as a revolution offsets to the revolution of its offset meridian over its
/// whole domain, on the source's `uv`: every point on the cylinder of radius 6, the source's
/// point moved along its normal, past any face's box.
#[test]
fn a_nurbs_revolution_face_offsets_to_its_revolved_net_over_its_whole_domain() {
    let s = nurbs_cylinder();
    let Surface::Nurbs(n) = &s else { panic!() };
    let dom = n.domain();
    let made = face(&s, &Bound::Box(dom), &mut PlainCx::new().cx(&doc())).unwrap();
    let off = one(&made.body, made.faces, 1.0).unwrap();
    assert_eq!(off.offset.route, Route::Revolved);
    assert_eq!(off.offset.map, UvMap::IDENTITY);
    assert!(matches!(off.offset.surface, Surface::Nurbs(_)));
    for uv in grid(dom, 5) {
        let q = off.offset.surface.point(uv);
        close((q.x * q.x + q.y * q.y).sqrt(), 6.0, AIM);
    }
    moved_along_normal(&s, &off.offset, 1.0, &grid(dom, 6), AIM);
}

#[test]
fn a_nurbs_face_offsets_to_its_definition_and_extends_past_its_box() {
    // The net that is no revolution, whose normal points in: -1 moves it out.
    let s = nurbs_cylinder_across();
    let Surface::Nurbs(n) = &s else { panic!() };
    let dom = n.domain();
    // The face over the middle of the knot domain.
    let b = ext(
        [
            dom.x_min() + 0.25 * (dom.x_max() - dom.x_min()),
            dom.x_min() + 0.75 * (dom.x_max() - dom.x_min()),
        ],
        [
            dom.y_min() + 0.25 * (dom.y_max() - dom.y_min()),
            dom.y_min() + 0.75 * (dom.y_max() - dom.y_min()),
        ],
    );
    let made = face(&s, &Bound::Box(dom), &mut PlainCx::new().cx(&doc())).unwrap();
    let off = one(&made.body, made.faces, -1.0).unwrap();
    assert_eq!(off.offset.route, Route::Defined);
    assert_eq!(off.offset.map, UvMap::IDENTITY);
    let Surface::Procedural(p) = &off.offset.surface else {
        panic!()
    };
    assert!(matches!(p.definition(), Definition::Offset(_)));
    // Every offset point lies on the cylinder of radius 5 + 1 (the source's normal points
    // in), outside the source's point.
    for uv in grid(dom, 5) {
        let q = off.offset.surface.point(uv);
        let r = (q.x * q.x + q.y * q.y).sqrt();
        close(r, 6.0, 1e-9);
    }
    moved_along_normal(&s, &off.offset, -1.0, &grid(dom, 5), 1e-9);
    // The same offset over a smaller box (the extension flags' fixed path): evaluated past
    // that box it is still the base moved along its normal, as the pin's
    // `offset_extension_from_base` asks.
    let small = offset_surface(
        &s,
        mm(-1.0),
        Some(b),
        AIM,
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
    .unwrap();
    moved_along_normal(&s, &small, -1.0, &grid(dom, 6), 1e-9);
}

fn g2() -> Section {
    Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    }
}

/// A sheet `z = 0` over `[0, 20] x [0, 10]` and `x = 0` over `[0, 10] x [0, 20]` in `(y, z)`,
/// sharing the edge along `y`.
fn corner() -> (Brep, Brep) {
    let flat = |z: Vec3, x: Vec3, u: [f64; 2], w: [f64; 2]| {
        let plane = Plane::new(Frame::new(Point3::ORIGIN, z, x).unwrap());
        face(
            &Surface::Plane(plane),
            &Bound::Box(ext(u, w)),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body
    };
    (
        flat(
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            [0.0, 20.0],
            [0.0, 10.0],
        ),
        flat(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            [0.0, 20.0],
            [-10.0, 0.0],
        ),
    )
}

#[test]
fn a_g2_round_has_no_identity_and_offsets_to_its_definition() {
    let (a, b) = corner();
    let f = Fillet::between(
        &a,
        &b,
        Size::Constant(mm(5.0)),
        g2(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(f.round, Round::Rolling);
    let body = &f.made.body;
    let id = f.made.faces;
    let source = body.face(id).unwrap().surface();
    // The definition over a part of the face, its points the source's moved along its normal.
    let part = ext([0.0, 0.02], [0.45, 0.55]);
    let off = offset_surface(
        source,
        mm(0.5),
        Some(part),
        AIM,
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(off.route, Route::Defined);
    moved_along_normal(source, &off, 0.5, &grid(part, 3), 1e-9);
    // The whole face, its net reaching both rails, is certified within the aim: every net
    // point is within the net's bound of the source's moved along its normal.
    let made = one(body, id, 0.5).unwrap();
    assert_eq!(made.offset.route, Route::Defined);
    let whole = body.face(id).unwrap().uv_extent().unwrap();
    moved_along_normal(source, &made.offset, 0.5, &grid(whole, 5), 1e-9);
    net_within_aim(source, &made.offset, 0.5, &grid(whole, 9));
}

/// The offset's net is certified within the aim, and at every `uv` its point is within its
/// bound of the source's at `uv` moved `d` along its normal.
fn net_within_aim(source: &Surface, off: &SurfaceOffset, d: f64, uvs: &[Point2]) {
    let Surface::Procedural(p) = &off.surface else {
        panic!()
    };
    let Definition::Offset(o) = p.definition() else {
        panic!()
    };
    assert_eq!(o.proof(), OffsetProof::Certified);
    assert!(o.bound() <= AIM, "{}", o.bound());
    for &uv in uvs {
        let n = Vec3::from(source.normal(uv, ABOVE).unwrap());
        let want = source.point(uv) + n * d;
        let at = off.map.apply(uv);
        let q = o.net().point([at.x, at.y], ABOVE).unwrap();
        let gap = Point3::new(q[0], q[1], q[2]).distance(want);
        assert!(gap <= o.bound(), "at {uv:?}: {gap} past {}", o.bound());
    }
}

// ------------------------------------------------------- the blend identity

/// A boss of radius 10 on the plane `z = 0`, rounded by 2 (both balls in front): a circular
/// round of constant radius on analytic supports, its net over a part of the turn.
fn boss_net() -> scx_surface::blend::BlendNet {
    let (big, r) = (10.0, 2.0);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let floor_rail =
        Curve2::Circle(Circle2::new(Frame2::WORLD, mm(big + r), Sense::Forward).unwrap());
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(0.0, 0.0, r), z),
            mm(big + r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let cylinder = Surface::Cylinder(Cylinder::new(world(), mm(big), Sense::Forward).unwrap());
    let blend = Blend::new(
        [
            Support::new(
                Arc::new(Surface::Plane(Plane::new(world()))),
                Side::Front,
                floor_rail,
            ),
            Support::new(
                Arc::new(cylinder),
                Side::Front,
                Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(big, 0.0)).unwrap()),
            ),
        ],
        spine,
        Size::Constant(mm(r)),
        Section::Circle,
    )
    .unwrap();
    blend
        .to_nurbs(
            Extent1d::new(0.2, 1.2).unwrap(),
            1e-9,
            scx_surface::blend::NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
}

fn round_face(place: &Affine, flip: [bool; 2]) -> Surface {
    let s = BlendSurface::placed(boss_net(), place, flip).unwrap();
    Surface::Procedural(Arc::new(Procedural::new(Definition::Blend(s)).unwrap()))
}

fn surface_offset(s: &Surface, d: f64) -> Result<SurfaceOffset, OffsetSurfaceError> {
    offset_surface(
        s,
        mm(d),
        None,
        AIM,
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
}

/// The face's uv box: the net's domain.
fn round_box(s: &Surface) -> Extent2d {
    let Surface::Procedural(p) = s else { panic!() };
    let d = p.net().domain();
    Extent2d::from_intervals(d.x_interval(), d.y_interval())
}

#[test]
fn a_circular_round_offsets_as_the_round_of_the_offset_supports() {
    let turned =
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 1.0, 0.0), 0.7).unwrap();
    for (place, flip) in [
        (Affine::IDENTITY, [false, false]),
        (Affine::IDENTITY, [false, true]),
        (turned, [true, false]),
    ] {
        let s = round_face(&place, flip);
        let uvs = grid(round_box(&s), 4);
        // The round's radius is 2: toward its spine one way collapses at 2, and the other
        // way grows to 4. Which way is which is the face's normal's to decide.
        let (plus, minus) = (surface_offset(&s, 2.0), surface_offset(&s, -2.0));
        let (ok, refused, toward) = match (plus, minus) {
            (Ok(o), Err(e)) => (o, e, -2.0),
            (Err(e), Ok(o)) => (o, e, 2.0),
            other => panic!("{other:?}"),
        };
        assert_eq!(
            refused,
            OffsetSurfaceError::Collapses {
                part: Part::Round,
                radius: 0.0,
                at: toward
            }
        );
        assert_eq!(ok.route, Route::Identity);
        assert_eq!(ok.map, UvMap::IDENTITY);
        let Surface::Procedural(p) = &ok.surface else {
            panic!()
        };
        let Definition::Blend(b) = p.definition() else {
            panic!()
        };
        let Size::Constant(r) = b.base().blend().size() else {
            panic!()
        };
        close(r.mm(), 4.0, 1e-12);
        moved_along_normal(&s, &ok, -toward, &uvs, 1e-6);
        // A small step keeps the identity, both ways.
        for d in [0.5, -0.5] {
            let small = surface_offset(&s, d).unwrap();
            assert_eq!(small.route, Route::Identity);
            moved_along_normal(&s, &small, d, &uvs, 1e-6);
        }
    }
}

#[test]
fn a_round_scaled_by_its_placement_takes_its_definition() {
    // Scaled by 2 about the origin, the boss round is a round of radius 4 about a spine of
    // radius 24 at height 4. Its offset by 0.5 takes its definition (no identity for a scaled
    // placement), and every point lies 4 + 0.5 or 4 - 0.5 from that spine, by the face's
    // normal's side.
    let rigid = round_face(&Affine::IDENTITY, [false, false]);
    assert_eq!(
        surface_offset_over(&rigid, 0.5, round_box(&rigid)).route,
        Route::Identity
    );
    let scaled = round_face(
        &Affine::uniform_scaling(Point3::ORIGIN, 2.0).unwrap(),
        [false, false],
    );
    let whole = round_box(&scaled);
    let off = surface_offset_over(&scaled, 0.5, whole);
    assert_eq!(off.route, Route::Defined);
    let from_spine = |q: Point3| {
        let (a, b) = ((q.x * q.x + q.y * q.y).sqrt() - 24.0, q.z - 4.0);
        (a * a + b * b).sqrt()
    };
    let uvs = grid(whole, 6);
    for &uv in &uvs {
        close(from_spine(scaled.point(uv)), 4.0, 1e-6);
    }
    let side = from_spine(off.surface.point(off.map.apply(uvs[0]))) - 4.0;
    assert!((side.abs() - 0.5).abs() < 1e-6, "{side}");
    for &uv in &uvs {
        close(
            from_spine(off.surface.point(off.map.apply(uv))),
            4.0 + side,
            1e-6,
        );
    }
    moved_along_normal(&scaled, &off, 0.5, &uvs, 1e-9);
    net_within_aim(&scaled, &off, 0.5, &grid(whole, 9));
}

fn surface_offset_over(s: &Surface, d: f64, over: Extent2d) -> SurfaceOffset {
    offset_surface(
        s,
        mm(d),
        Some(over),
        AIM,
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
    .unwrap()
}

// ---------------------------------------------------------------- refusals

#[test]
fn zero_moves_nothing_and_charges_nothing() {
    let s = nurbs_cylinder();
    let mut budget = Budget::new(0);
    let off = offset_surface(&s, mm(0.0), None, AIM, &mut budget, &Stop::new()).unwrap();
    assert_eq!(off.route, Route::Unmoved);
    assert_eq!(off.surface, s);
    assert_eq!(budget.used(), 0);
}

#[test]
fn a_nurbs_surface_without_a_box_is_refused() {
    assert_eq!(
        surface_offset(&nurbs_cylinder(), 1.0),
        Err(OffsetSurfaceError::NoBox)
    );
}

#[test]
fn faces_not_in_the_body_asked_twice_or_not_finite_are_refused() {
    let block = scx_make::block(&world(), [mm(1.0); 3], &mut PlainCx::new().cx(&doc())).unwrap();
    let ball = scx_make::sphere(&world(), mm(1.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let stranger = block.faces.sides[3];
    assert!(ball.body.face(stranger).is_none());
    let mut budget = Budget::unlimited();
    assert_eq!(
        faces(&ball.body, &[(stranger, 1.0)], &mut budget),
        Err(OffsetFacesError::NoFace { face: stranger })
    );
    let top = block.faces.top;
    assert_eq!(
        faces(&block.body, &[(top, 1.0), (top, 2.0)], &mut budget),
        Err(OffsetFacesError::Repeated { face: top })
    );
    let e = faces(&block.body, &[(top, f64::NAN)], &mut budget).unwrap_err();
    assert!(matches!(
        e,
        OffsetFacesError::Face {
            cause: OffsetSurfaceError::NotFinite { .. },
            ..
        }
    ));
    assert_eq!(e.name(), "offset_faces_face");
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        offset_surfaces(&block.body, &[(top, mm(1.0))], AIM, &mut budget, &stop),
        Err(OffsetFacesError::Stopped)
    );
}

/// A round continued past its section's feet (PF1203) offsets as its definition, decided up
/// front: the blend identity rebuilds the moved blend's net on the section only, so it
/// declines the face, and every point of the offset, past the feet too, lies 2 + 0.5 or
/// 2 - 0.5 from the spine (the ball's circle continued is still on the torus).
#[test]
fn a_round_past_its_feet_offsets_as_its_definition() {
    let across = Extent1d::new(-0.25, 1.25).unwrap();
    let face =
        BlendSurface::placed_across(boss_net(), &Affine::IDENTITY, [false, false], Some(across))
            .unwrap();
    assert_eq!(face.across(), Some(across));
    let s = Surface::Procedural(Arc::new(Procedural::new(Definition::Blend(face)).unwrap()));
    let whole = round_box(&s);
    assert!(whole.y_min() < 0.0 && whole.y_max() > 1.0, "{whole:?}");
    let off = surface_offset_over(&s, 0.5, whole);
    assert_eq!(off.route, Route::Defined);
    let from_spine = |q: Point3| {
        let (a, b) = ((q.x * q.x + q.y * q.y).sqrt() - 12.0, q.z - 2.0);
        (a * a + b * b).sqrt()
    };
    let uvs = grid(whole, 6);
    for &uv in &uvs {
        close(from_spine(s.point(uv)), 2.0, 1e-6);
    }
    let side = from_spine(off.surface.point(off.map.apply(uvs[0]))) - 2.0;
    assert!((side.abs() - 0.5).abs() < 1e-6, "{side}");
    for &uv in &uvs {
        close(
            from_spine(off.surface.point(off.map.apply(uv))),
            2.0 + side,
            1e-6,
        );
    }
}
