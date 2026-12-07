// Written for solidcorex. Apache-2.0.
//! A chamfer on a slanted side's edge ending where an upright stands on the part, the upright's
//! side a cylinder (the pin's `finish_nx1_end`, `squarest_end_face`, row `PF1291`; the fillets
//! case `report-chamfer-slanted-side-into-upright-corner` with its upright's plane side made
//! curved).
//!
//! The part (the case's `b9`): the prism `-14 <= x <= 14` over the trapezoid from
//! `-12.9 <= y <= 12.9` at `z = 9` to `-7.9 <= y <= 17.9` at `z = 29`, its two top edges along y
//! chamfered 4. The upright: the block `-10 <= x <= 30`, `-7.9 <= y <= 17.9`, `29 <= z <= 65`
//! cut by the cylinder of radius `R` about the line `x = 10 - R, z = 29` along y. That cylinder
//! touches the plane `x = 10` along the chamfer's top edge and curves in above it, so the
//! upright stands on the part's whole top face as the case's block does. The edge chamfered 1
//! runs from `(14, 16.9, 25)` to `(10, 17.9, 29)` between the back side and the right chamfer;
//! at its top end four edges meet, and the edge crosses the cylinder squarer than the
//! upright's back `y = 17.9`. The pin closes the chamfer on the cylinder there.
//!
//! scx takes off the pin's volume (to the 1e-9 the pin's figure is printed to) at each `R`.
//! The pin's body has one face and one edge more: it writes the chamfer's end cap as a face of
//! its own on the cylinder's continuation (a cone of half-angle 0 on the cylinder's frame and
//! radius), across an edge from the cylinder's face. scx's cap is part of the cylinder's one
//! face, as both kernels merge the cap into a plane end face
//! (`docs/12-solidcore-bugs.md`, `curved-end-cap-own-face`).

#![allow(clippy::unwrap_used, clippy::expect_used)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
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

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The case's `b9`: the slanted prism with its top edges chamfered 4.
fn part() -> Brep {
    let corners = vec![
        p(-10.0, -7.9, 29.0),
        p(10.0, -7.9, 29.0),
        p(10.0, 17.9, 29.0),
        p(-10.0, 17.9, 29.0),
        p(14.0, -8.9, 25.0),
        p(14.0, 16.9, 25.0),
        p(-14.0, 16.9, 25.0),
        p(-14.0, -8.9, 25.0),
        p(14.0, -12.9, 9.0),
        p(14.0, 12.9, 9.0),
        p(-14.0, 12.9, 9.0),
        p(-14.0, -12.9, 9.0),
    ];
    let rings = [
        vec![0, 1, 2, 3],
        vec![10, 9, 8, 11],
        vec![1, 4, 5, 2],
        vec![3, 6, 7, 0],
        vec![4, 8, 9, 5],
        vec![6, 10, 11, 7],
        vec![0, 7, 11, 8, 4, 1],
        vec![2, 5, 9, 10, 6, 3],
    ];
    with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx).unwrap().body)
}

/// The part with the upright whose side is the cylinder of radius `r`.
fn body(r: f64) -> Brep {
    let (x0, x1, y0, y1, z0, z1) = (-10.0, 30.0, -7.9, 17.9, 29.0, 65.0);
    let corners = vec![
        p(x0, y0, z0),
        p(x1, y0, z0),
        p(x1, y1, z0),
        p(x0, y1, z0),
        p(x0, y0, z1),
        p(x1, y0, z1),
        p(x1, y1, z1),
        p(x0, y1, z1),
    ];
    let rings = [
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    with_cx(|cx| {
        let block = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        let axis = Frame::new(
            p(10.0 - r, -10.0, 29.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let [rr, h] = [r, 30.0].map(Length::from_mm);
        let cyl = scx_make::cylinder(&axis, rr, h, cx).unwrap().body;
        let upright = boolean(&block, &cyl, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        boolean(&part(), &upright, BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// The edge whose middle is `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let found = body.edges().find(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve, interval }
            if (curve.point(interval.mid()) - at).length() < 1e-9)
    });
    found.unwrap().id()
}

fn chamfered(b: &Brep, d: f64) -> Brep {
    let asks = [BlendAsk {
        edges: vec![edge_at(b, p(12.0, 17.4, 27.0))],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    with_cx(|cx| blend(b, &asks, cx)).unwrap().done.body
}

/// The pin's volumes taken off by a 1 mm chamfer and its face, edge and vertex counts, at `R`
/// 40, 50 and 100 (at 40 the cylinder leaves the block's top, so the upright has one face
/// fewer). Pin 303f928276, probe.
const PIN_TAKEN: [(f64, f64, [usize; 3]); 3] = [
    (40.0, 2.832_529_801, [13, 28, 17]),
    (50.0, 2.831_978_171, [14, 31, 19]),
    (100.0, 2.830_861_594, [14, 31, 19]),
];

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

#[test]
fn a_chamfer_into_a_curved_upright_closes_on_its_cylinder_as_the_pin() {
    for (r, pin, pin_counts) in PIN_TAKEN {
        let b = body(r);
        let out = chamfered(&b, 1.0);
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "r {r}: {report:?}");
        let taken = vol(&b) - vol(&out);
        // the pin's figure is printed to 1e-9
        assert!(
            (taken - pin).abs() < 1e-8,
            "r {r}: {taken} vs the pin's {pin}"
        );
        // the pin's own cap face on the cylinder, and the edge between them, are one face here
        let [f, e, v] = pin_counts;
        assert_eq!(counts(&out), [f - 1, e - 1, v], "r {r}");
        let on_cylinder = out
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .count();
        assert_eq!(on_cylinder, 1, "r {r}");
    }
}
