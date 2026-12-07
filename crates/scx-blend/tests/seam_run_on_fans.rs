// Written for solidcorex. Apache-2.0.
//! A round run on across a seam's vertex (pin #2864) to a vertex where the body touches
//! itself (row `PF1564`, the pin's `parameters_split_blended_vertex_fans`): the pin adds the
//! run-on edges to the edge list before it splits the ends by their fans, so a run-on's far
//! end is split as an asked edge's end is.
//!
//! The part: three bars of radius 5 and height 10 on `z`, the base about the origin
//! (`z` 0..10), two on top (`z` 10..20) about `(0, 10)` and `(-10, 0)`, and one more under
//! the first top bar, about `(0, 20)` (`z` 0..10). Each touches the next along one point of
//! their rims at `z = 10`: `P = (0, 5, 10)`, `(-5, 0, 10)` and `(0, 15, 10)`, each a vertex
//! of two fans. A bar's seam ruling stands on its x axis side, so the base's top rim is cut
//! at its seam's vertex `(5, 0, 10)` and the top bar's bottom rim at `(5, 10, 10)`.
//!
//! The base's rim half through `(0, -5, 10)` runs on across the seam's vertex to `P`, and
//! the top bar's rim quarter through 45 degrees runs on across its seam's vertex to `P` too:
//! both rounds reach `P` from their two fans, one each. Split there, each ends on its own
//! fan. Unsplit, one corner was planned of both fans' rounds, and refused.
//!
//! The truth: a round of radius `r` on a convex right-angled rim of radius `R` takes, per
//! radian, the area `r^2 (1 - pi/4)` between the corner and the arc, at its centroid's
//! radius `R - r (10 - 3 pi) / (3 (4 - pi))` (Pappus). The rounds sweep 270 and 180 degrees,
//! ended on the planes through the axis at the fans' points.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The bar of radius 5 and height 10 on `z` about `(x, y)` from `z`.
fn bar(x: f64, y: f64, z: f64) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::cylinder(&frame, mm(5.0), mm(10.0), &doc)
        .unwrap()
        .body
}

fn unite(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose curve passes through `at`.
fn edge_through(body: &Brep, at: Point3) -> EdgeId {
    let through = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
            let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
            curve.point(t).distance(at) < 1e-9
        }),
        EdgeShape::Collapsed => false,
    };
    body.edges()
        .find(|e| through(e))
        .map(scx_brep::Edge::id)
        .expect("an edge through the point")
}

/// The volume a round of radius `r` takes from a convex right-angled rim of radius 5 over
/// `angle` radians (module docs).
fn rounded_off(r: f64, angle: f64) -> f64 {
    let area = r * r * (1.0 - PI / 4.0);
    let centroid = 5.0 - r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    area * centroid * angle
}

/// Two rounds run on across their rims' seams' vertices to one point of two fans, one from
/// each fan: each ends on its own fan's faces, at the closed form.
#[test]
fn two_seam_run_ons_ending_at_one_point_of_two_fans_end_on_their_own_fans() {
    let body = unite(
        &unite(
            &unite(&bar(0.0, 0.0, 0.0), &bar(0.0, 10.0, 10.0)),
            &bar(-10.0, 0.0, 10.0),
        ),
        &bar(0.0, 20.0, 0.0),
    );
    let whole = 4.0 * PI * 25.0 * 10.0;
    assert!((vol(&body) - whole).abs() <= 1e-9 * whole, "{}", vol(&body));
    let base = edge_through(&body, Point3::new(0.0, -5.0, 10.0));
    let h = 5.0 * FRAC_1_SQRT_2;
    let top = edge_through(&body, Point3::new(h, 10.0 + h, 10.0));
    for r in [0.5, 1.0] {
        let asks: Vec<BlendAsk> = [base, top]
            .map(|e| BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            })
            .into();
        let out = with_cx(|cx| blend(&body, &asks, cx)).unwrap();
        let want = whole - rounded_off(r, 1.5 * PI) - rounded_off(r, PI);
        let got = vol(&out.done.body);
        assert!((got - want).abs() <= 1e-9 * want, "r {r}: {got} vs {want}");
        let class = with_cx(|cx| {
            scx_check::check(&out.done.body, cx, Scope::Import)
                .unwrap()
                .class
        });
        assert_eq!(class, Class::Solid, "r {r}");
    }
}
