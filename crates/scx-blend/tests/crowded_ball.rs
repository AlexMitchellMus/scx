// Written for solidcorex. Apache-2.0.
//! Four or more equal rounds meeting at a convex vertex (row `BL29b`). Rounding every edge of
//! a convex polyhedron by `r` is, as a set, the union of every ball of radius `r` inside it:
//! the polyhedron shrunk by `r`, grown by `r`. At a vertex where the planes `r` inside its
//! faces meet in one point, that point is the centre of one ball touching every face there,
//! and the corner is a patch of its sphere, which every round runs into on its section
//! through the centre. Where those planes do not meet in one point the shrunk polyhedron
//! has an edge there that the body has not: the corner splits into two sphere patches and a
//! round along that edge, which no builder here makes, so it is refused by name.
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
//!   sides meet lower than those inside its short ends, so its apex splits, and is refused.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, CornerEvent, CornerRoute, InsertError, Size, blend_with,
    classify, plan,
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
    scx_make::polyhedron(corners, rings, &Document::default())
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

/// The pyramid on the rectangle `(±10, ±6, 0)`, its apex at `(0, 0, 12)`.
fn pyramid() -> Brep {
    let corners = [
        p(10.0, 6.0, 0.0),
        p(-10.0, 6.0, 0.0),
        p(-10.0, -6.0, 0.0),
        p(10.0, -6.0, 0.0),
        p(0.0, 0.0, 12.0),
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

#[test]
fn a_pyramid_apex_whose_rounds_meet_on_no_one_ball_is_refused_by_name() {
    let body = pyramid();
    let asks = every_edge(&body, 1.5);
    assert_eq!(
        route(&body, &asks, p(0.0, 0.0, 12.0)),
        CornerRoute::Unsupported {
            event: CornerEvent::Ball,
            row: "BL29c",
        }
    );
    // a base corner of three rounds is still the ball's
    assert_eq!(
        route(&body, &asks, p(10.0, 6.0, 0.0)),
        CornerRoute::Built(CornerEvent::Ball)
    );
    let err = run(&body, &asks).unwrap_err();
    assert!(matches!(err, InsertError::SplitApex { .. }), "{err:?}");
    assert_eq!(err.name(), "blend_split_apex");
    assert_eq!(err.row(), Some("BL29c"));
}
