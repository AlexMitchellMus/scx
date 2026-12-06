// Written for solidcorex. Apache-2.0.
//! Four or more equal rounds meeting at a convex vertex (row `BL29b`). Rounding every edge of
//! a convex polyhedron by `r` is, as a set, the union of every ball of radius `r` inside it:
//! the polyhedron shrunk by `r`, grown by `r`. At a vertex where the planes `r` inside its
//! faces meet in one point, that point is the centre of one ball touching every face there,
//! and the corner is a patch of its sphere, which every round runs into on its section
//! through the centre. Where four such planes meet on one edge instead, the shrunk
//! polyhedron has an edge there that the body has not: the corner splits into two sphere
//! patches and a round along that edge (row `BL29c`). Anything more split takes the setback fill.
//!
//! Truths:
//! - the octahedron `|x| + |y| + |z| <= a` rounded by `r` (brep-bench's
//!   `fillet/octahedron-all-edges`, `a = 10`, `r = 2`): it has an inscribed sphere, so the
//!   four planes inside each corner meet at one point, and Steiner's formula over the
//!   octahedron shrunk to `s = a - r √3` gives the volume
//!   `4 s³/3 + 4 √3 s² r + 6 √2 s arccos(1/3) r² + 4 π r³/3` and the area
//!   `4 √3 s² + 12 √2 s arccos(1/3) r + 4 π r²`; 26 faces (8 planes, 12 cylinders, 6
//!   spheres, each sphere about `(a - r √3)` on its axis);
//! - the pyramid on the rectangle `(±10, ±6, 0)` with its apex at `(0, 0, 12)` rounded by
//!   `3/2` (brep-bench's `fillet/rectangular-pyramid-all-edges`): the planes inside its long
//!   sides meet lower than those inside its short ends, so the shrunk pyramid is a hip roof
//!   whose ridge is where the apex was, and the corner is a sphere about each end of the
//!   ridge and the round about it (row `BL29c`); Steiner's formula over the hip roof gives
//!   its volume and area; the same on `(±5, ±8, 0)` to `(0, 0, 9)` by 1, its ridge along y;
//! - a ridge no longer than the resolution's approximation is one ball, the hip roof's
//!   truth less its sliver of ridge round; a ridge longer than that yet too short to build,
//!   and a pentagonal apex whose inner planes meet on more than one edge, go to the setback
//!   vertex blend (row `BL29c`, ruled 12-06), a fill and not the rolling ball.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerEvent, CornerRoute, InsertError, SetbackWhy, Size,
    blend_with, classify, plan,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn solid(corners: &[Point3], rings: &[&[usize]]) -> Brep {
    scx_make::polyhedron(corners, rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The octahedron `|x| + |y| + |z| <= a`.
fn octahedron(a: f64) -> Brep {
    let corners = [
        p(a, 0.0, 0.0),
        p(-a, 0.0, 0.0),
        p(0.0, a, 0.0),
        p(0.0, -a, 0.0),
        p(0.0, 0.0, a),
        p(0.0, 0.0, -a),
    ];
    let rings: [&[usize]; 8] = [
        &[0, 2, 4],
        &[2, 1, 4],
        &[1, 3, 4],
        &[3, 0, 4],
        &[2, 0, 5],
        &[1, 2, 5],
        &[3, 1, 5],
        &[0, 3, 5],
    ];
    solid(&corners, &rings)
}

fn every_edge(body: &Brep, r: f64) -> [BlendAsk; 1] {
    let edges: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }]
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, &BlendOptions::default(), &mut cx)
}

/// The route of the corner at `at`.
fn route(body: &Brep, asks: &[BlendAsk], at: Point3) -> CornerRoute {
    let doc = Document::default();
    let plan = plan(
        body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let corner = plan
        .corners()
        .iter()
        .find(|c| {
            body.vertex(c.vertex())
                .is_some_and(|x| (x.point() - at).length() < 1e-9)
        })
        .unwrap();
    classify(body, &plan, asks, corner, &BlendOptions::default())
}

fn accuracy() -> RelAccuracy {
    RelAccuracy::new(1e-12).unwrap()
}

/// How far, as a part of the truth, a one-ball corner over a ridge under the approximation
/// stands from the hip roof's volume: the dropped ridge round's sliver (measured 1.1e-8;
/// the pin's own build stands 1.1e-7 off).
const SLIVER: f64 = 1e-7;

/// How far, as a part of the truth, the setback fill at a ridge too short to build stands
/// from the hip roof's volume: a different shape, not the rolling ball (measured 4.5e-4).
const FILL_OFF: f64 = 1e-3;

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

#[test]
fn four_rounds_at_each_octahedron_corner_meet_on_one_sphere() {
    let (a, r) = (10.0, 2.0);
    let body = octahedron(a);
    let asks = every_edge(&body, r);
    for at in [p(a, 0.0, 0.0), p(0.0, 0.0, -a)] {
        assert_eq!(
            route(&body, &asks, at),
            CornerRoute::Built(CornerEvent::Ball)
        );
    }
    let built = run(&body, &asks).unwrap().done.body;
    let again = run(&body, &asks).unwrap().done.body;
    assert_eq!(
        scx_record::encode(&built).unwrap(),
        scx_record::encode(&again).unwrap()
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&built, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&built, &mut cx, Contacts::Refused).unwrap();
    // 8 planes, 12 cylinders, 6 spheres, each about the shrunk octahedron's corner
    let s = a - r * 3.0_f64.sqrt();
    let (mut planes, mut cylinders, mut spheres) = (0, 0, 0);
    for f in built.faces() {
        match f.surface() {
            Surface::Plane(_) => planes += 1,
            Surface::Cylinder(c) => {
                close(c.radius().mm(), r);
                cylinders += 1;
            }
            Surface::Sphere(b) => {
                close(b.radius().mm(), r);
                let o = b.frame().origin();
                let on_axis = [o.x, o.y, o.z].iter().filter(|c| c.abs() <= 1e-9).count();
                assert_eq!(on_axis, 2, "{o:?}");
                close(o.x.abs() + o.y.abs() + o.z.abs(), s);
                spheres += 1;
            }
            other => panic!("a face on {other:?}"),
        }
    }
    assert_eq!((planes, cylinders, spheres), (8, 12, 6));
    // Steiner over the shrunk octahedron: its area 4 √3 s², its edges' half turns
    // 6 √2 s arccos(1/3)
    let half_turns = 6.0 * 2.0_f64.sqrt() * s * fmath::acos(1.0 / 3.0);
    let (s_area, s_vol) = (4.0 * 3.0_f64.sqrt() * s * s, 4.0 * s * s * s / 3.0);
    let want_v = s_vol + s_area * r + half_turns * r * r + 4.0 * PI * r * r * r / 3.0;
    let want_a = s_area + 2.0 * half_turns * r + 4.0 * PI * r * r;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let v = volume(
        &built,
        accuracy(),
        &mut scratch,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    let ar = area(
        &built,
        accuracy(),
        &mut scratch,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;
    close(v, want_v);
    close(ar, want_a);
}

/// The body rounded, checked: a solid under the contract, bit for bit the same twice.
fn built(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let built = run(body, asks).unwrap().done.body;
    let again = run(body, asks).unwrap().done.body;
    assert_eq!(
        scx_record::encode(&built).unwrap(),
        scx_record::encode(&again).unwrap()
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&built, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&built, &mut cx, Contacts::Refused).unwrap();
    built
}

/// The volume and area of `body`.
fn measures(body: &Brep) -> (f64, f64) {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut budget = Budget::unlimited();
    let v = volume(body, accuracy(), &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    let a = area(body, accuracy(), &mut scratch, &mut budget, &stop)
        .unwrap()
        .value;
    (v, a)
}

/// The pyramid on the rectangle `(±a, ±b, 0)`, its apex at `(0, 0, h)`.
fn rect_pyramid(a: f64, b: f64, h: f64) -> Brep {
    let corners = [
        p(a, b, 0.0),
        p(-a, b, 0.0),
        p(-a, -b, 0.0),
        p(a, -b, 0.0),
        p(0.0, 0.0, h),
    ];
    let rings: [&[usize]; 5] = [
        &[3, 2, 1, 0],
        &[0, 1, 4],
        &[1, 2, 4],
        &[2, 3, 4],
        &[3, 0, 4],
    ];
    solid(&corners, &rings)
}

/// The shrunk pyramid's hip roof ([`rect_pyramid`] with `a > b`, rounded by `r`): its half
/// sides `a'`, `b'`, the ridge's half length `x'`, its height `H` over its base at `z = r`
/// and the ridge's height `z`.
struct HipRoof {
    a: f64,
    b: f64,
    x: f64,
    height: f64,
    z: f64,
}

fn hip_roof(a: f64, b: f64, h: f64, r: f64) -> HipRoof {
    let (la, lb) = ((h * h + a * a).sqrt(), (h * h + b * b).sqrt());
    // the long sides' inner planes h |y| + b z = h b - r lb meet at y = 0, lower than the
    // short ends' h |x| + a z = h a - r la
    let z = h - r * lb / b;
    HipRoof {
        a: (h * a - r * la - a * r) / h,
        b: (h * b - r * lb - b * r) / h,
        x: (h * a - r * la - a * z) / h,
        height: z - r,
        z,
    }
}

/// Steiner's volume and area of the pyramid rounded by `r` (brep-bench's
/// `fillet/rectangular-pyramid-all-edges` formulas, any `a > b`): `V' + S' r + M' r² +
/// 4πr³/3` and `S' + 2 M' r + 4πr²` over the hip roof, `M'` each edge's length times half
/// the angle between its faces' normals.
fn rect_pyramid_truth(a: f64, b: f64, h: f64, r: f64) -> (f64, f64) {
    let k = hip_roof(a, b, h, r);
    let (la, lb) = ((h * h + a * a).sqrt(), (h * h + b * b).sqrt());
    let big_h = k.height;
    let vol = 2.0 / 3.0 * big_h * k.b * (2.0 * k.a + k.x);
    let run = k.a - k.x;
    let surf = 4.0 * k.a * k.b
        + 2.0 * k.b * (run * run + big_h * big_h).sqrt()
        + 2.0 * (k.a + k.x) * (k.b * k.b + big_h * big_h).sqrt();
    let hip = (run * run + k.b * k.b + big_h * big_h).sqrt();
    let half_turns = 0.5
        * (2.0 * (2.0 * k.a) * fmath::acos(-b / lb)
            + 2.0 * (2.0 * k.b) * fmath::acos(-a / la)
            + 4.0 * hip * fmath::acos(a * b / (la * lb))
            + 2.0 * k.x * fmath::acos((b * b - h * h) / (b * b + h * h)));
    (
        vol + surf * r + half_turns * r * r + 4.0 * PI * r * r * r / 3.0,
        surf + 2.0 * half_turns * r + 4.0 * PI * r * r,
    )
}

/// Rounds every edge of the pyramid on `(±a, ±b, 0)` with apex `(0, 0, h)` by `r` and checks
/// it against the truth: the apex routed to the ball, the body a solid, 5 planes, 9
/// cylinders (the ridge round about the line `z = z_r` over the longer side's axis among
/// them) and 6 spheres of radius `r`, two about the ridge's ends; the volume and area
/// Steiner's to 1e-9.
fn rect_pyramid_rounds_to_truth(a: f64, b: f64, h: f64, r: f64) {
    let body = rect_pyramid(a, b, h);
    let asks = every_edge(&body, r);
    assert_eq!(
        route(&body, &asks, p(0.0, 0.0, h)),
        CornerRoute::Built(CornerEvent::Ball)
    );
    // the truth's formulas take the long side along x
    let (long, short, swap) = if a > b { (a, b, false) } else { (b, a, true) };
    let k = hip_roof(long, short, h, r);
    let built = built(&body, &asks);
    let (mut planes, mut cylinders, mut spheres, mut ends) = (0, 0, 0, 0);
    for f in built.faces() {
        match f.surface() {
            Surface::Plane(_) => planes += 1,
            Surface::Cylinder(c) => {
                close(c.radius().mm(), r);
                cylinders += 1;
            }
            Surface::Sphere(s) => {
                close(s.radius().mm(), r);
                let o = s.frame().origin();
                if (o.z - k.z).abs() <= 1e-9 {
                    let (along, across) = if swap { (o.y, o.x) } else { (o.x, o.y) };
                    close(along.abs(), k.x);
                    assert!(across.abs() <= 1e-9, "{o:?}");
                    ends += 1;
                }
                spheres += 1;
            }
            other => panic!("a face on {other:?}"),
        }
    }
    assert_eq!((planes, cylinders, spheres, ends), (5, 9, 6, 2));
    let (want_v, want_a) = rect_pyramid_truth(long, short, h, r);
    let (v, ar) = measures(&built);
    close(v, want_v);
    close(ar, want_a);
}

#[test]
fn a_rectangular_pyramid_apex_splits_into_two_spheres_and_a_ridge_round() {
    // brep-bench's fillet/rectangular-pyramid-all-edges: the ridge along x
    rect_pyramid_rounds_to_truth(10.0, 6.0, 12.0, 1.5);
    // the formulas are the case's: its hip roof in closed form
    let (v, a) = rect_pyramid_truth(10.0, 6.0, 12.0, 1.5);
    let (s5, s61) = (5.0_f64.sqrt(), 61.0_f64.sqrt());
    let k = hip_roof(10.0, 6.0, 12.0, 1.5);
    close(k.a, (35.0 - s61) / 4.0);
    close(k.b, (21.0 - 3.0 * s5) / 4.0);
    close(k.x, (5.0 * s5 - s61) / 4.0);
    close(k.height, (21.0 - 3.0 * s5) / 2.0);
    // the case's stated values (brep-bench's manifest)
    close(v, 848.690_972_160_223_9);
    close(a, 527.660_726_666_457_4);
}

#[test]
fn a_pyramid_whose_ridge_runs_along_y_splits_the_same_way() {
    // the rectangle turned a quarter: the ridge along y, the other pair of supports
    rect_pyramid_rounds_to_truth(5.0, 8.0, 9.0, 1.0);
}

#[test]
fn a_pyramid_apex_whose_ridge_is_under_the_approximation_takes_one_ball() {
    // a rectangle a hair off square: the planes inside meet on a ridge about 4.5e-6 long,
    // far from one point (a part in 1e-6 of the radius) but no longer than the resolution's
    // approximation (5e-6): one ball at the ridge's middle stands within half of it from
    // every inner plane, so the corner is one sphere (the hip roof's ridge round, a sliver
    // under the approximation, is the volume's whole difference from the truth)
    let (a, b, h, r) = (6.0 + 1e-5, 6.0, 12.0, 1.5);
    let body = rect_pyramid(a, b, h);
    let asks = every_edge(&body, r);
    assert_eq!(
        route(&body, &asks, p(0.0, 0.0, h)),
        CornerRoute::Built(CornerEvent::Ball)
    );
    let built = built(&body, &asks);
    let spheres = built
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .count();
    assert_eq!((built.faces().count(), spheres), (18, 5));
    let (want, _) = rect_pyramid_truth(a, b, h, r);
    let (v, _) = measures(&built);
    assert!((v - want).abs() <= SLIVER * want, "{v} against {want}");
}

#[test]
fn a_pyramid_apex_whose_ridge_is_too_short_to_build_takes_the_setback_fill() {
    // ten times further off square: the ridge, about 4.5e-5, is longer than the
    // approximation yet under the shortest ridge built (100 times it, 5e-4), so its round
    // would be a sliver; the setback vertex blend fills the corner instead (row BL29c, ruled
    // 12-06). A fill, not the rolling ball: its volume stands off the hip roof's truth
    let (a, b, h, r) = (6.0 + 1e-4, 6.0, 12.0, 1.5);
    let body = rect_pyramid(a, b, h);
    let asks = every_edge(&body, r);
    assert_eq!(
        route(&body, &asks, p(0.0, 0.0, h)),
        CornerRoute::ViaSetback {
            event: CornerEvent::Setback,
            why: SetbackWhy::Crowded,
            fallback: None,
        }
    );
    let built = built(&body, &asks);
    let (want, _) = rect_pyramid_truth(a, b, h, r);
    let (v, _) = measures(&built);
    assert_eq!(built.faces().count(), 25);
    assert!((v - want).abs() <= FILL_OFF * want, "{v} against {want}");
}

#[test]
fn a_pentagonal_pyramid_apex_whose_planes_meet_on_more_than_one_edge_takes_the_setback_fill() {
    // five supports with no inscribed sphere: the shrunk apex is a tree of edges
    let corners = [
        p(10.0, 0.0, 0.0),
        p(3.0, 9.0, 0.0),
        p(-8.0, 6.0, 0.0),
        p(-8.0, -6.0, 0.0),
        p(3.0, -9.0, 0.0),
        p(0.0, 0.0, 12.0),
    ];
    let rings: [&[usize]; 6] = [
        &[4, 3, 2, 1, 0],
        &[0, 1, 5],
        &[1, 2, 5],
        &[2, 3, 5],
        &[3, 4, 5],
        &[4, 0, 5],
    ];
    let body = solid(&corners, &rings);
    let asks = every_edge(&body, 1.0);
    assert_eq!(
        route(&body, &asks, p(0.0, 0.0, 12.0)),
        CornerRoute::ViaSetback {
            event: CornerEvent::Setback,
            why: SetbackWhy::Crowded,
            fallback: None,
        }
    );
    // the setback vertex blend fills it (row BL29c, ruled 12-06), G1 to the rounds under
    // the fill's certificate; the volume against the pin's own fill is in
    // pf1297_pin_built_corners
    assert_eq!(built(&body, &asks).faces().count(), 31);
}
