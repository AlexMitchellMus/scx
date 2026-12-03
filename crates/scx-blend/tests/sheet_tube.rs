// Written for solidcorex. Apache-2.0.
//! #24959: a corner of an open square tube chamfers and rounds where the tube shares its
//! sheet body with a separate circular tube, whose closed rims the blend does not touch.
//! The pin skipped the boundary tests for an open sheet's untouched lamina edges; scx's
//! blend reads only the asked edges' faces, so the closed rims never enter. The truths are
//! the pin's: the bevel's area `d sqrt 2 * 10`, the sheet's area less `2 d * 10` plus the
//! bevel, a round r 5 adding a quarter cylinder, and an oversize chamfer refused.
//!
//! Open: scx's blend does not yet chamfer an open sheet's corner at all (the square tube
//! alone fails as the two-shell sheet does: the overflow finds no crossing on the lamina
//! edge's face), so the three tests wait on that, research 88 LP1-NG1b.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, SQRT_2};
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, area, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The walls of the square tube 80 x 80 x 10 at the origin, and with `circle` the walls of
/// a tube r 15 about (35, 35) gathered beside them: one sheet body, two shells.
fn tube_sheet(circle: bool) -> Brep {
    let doc = Document::default();
    let square = block(
        &Frame::WORLD,
        [mm(80.0), mm(80.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    with_cx(|cx| {
        let walls =
            scx_local::remove_faces(&square.body, &[square.faces.bottom, square.faces.top], cx)
                .unwrap()
                .done
                .body;
        if !circle {
            return walls;
        }
        let frame = Frame::new(
            Point3::new(35.0, 35.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let round = cylinder(&frame, mm(15.0), mm(10.0), &mut PlainCx::new().cx(&doc)).unwrap();
        let tube = scx_local::remove_faces(&round.body, &[round.faces.bottom, round.faces.top], cx)
            .unwrap()
            .done
            .body;
        scx_stitch::gather(&[&walls, &tube], cx).unwrap().body
    })
}

/// The tube's corner edge at the origin, along z.
fn corner(b: &Brep) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(0.5 * (interval.min() + interval.max()));
            p.x.abs() < 1e-9 && p.y.abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn blended(b: &Brep, size: Size, section: Section) -> Result<Brep, scx_blend::InsertError> {
    let asks = [BlendAsk {
        edges: vec![corner(b)],
        size,
        section,
    }];
    with_cx(|cx| blend_with(b, &asks, &BlendOptions::default(), cx).map(|o| o.done.body))
}

/// One face more than `before`, the bevel (a plane facing between +x and +y) `d sqrt 2`
/// by 10, and the area `given - 2 d 10 + d sqrt 2 10`.
fn assert_chamfered(b: &Brep, before: usize, given: f64, d: f64, how: &str) {
    assert_eq!(b.faces().len(), before + 1, "{how} {d}");
    let bevel = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                n.x.abs() > 0.5 && n.y.abs() > 0.5
            }
            _ => false,
        })
        .unwrap_or_else(|| panic!("{how} {d}: no bevel"));
    let bevel = face_area(
        bevel,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!(
        rel(bevel, d * SQRT_2 * 10.0) < 1e-6,
        "{how} {d}: bevel {bevel}"
    );
    let want = given - 2.0 * d * 10.0 + d * SQRT_2 * 10.0;
    assert!(rel(area_of(b), want) < 1e-6, "{how} {d}");
}

#[test]
#[ignore = "Open: an open sheet's corner does not chamfer (Overflow NoCrossing), research 88 LP1-NG1b"]
fn a_corner_of_a_two_shell_sheet_chamfers_beside_a_closed_rim() {
    let input = tube_sheet(true);
    assert_eq!(input.shells().len(), 2);
    let before = input.faces().len();
    let given = area_of(&input);
    for d in [2.0, 5.0, 9.0, 20.0] {
        let equal = Size::Chamfer(Chamfer::Equal(mm(d)));
        let b =
            blended(&input, equal, Section::Chord).unwrap_or_else(|e| panic!("equal {d}: {e:?}"));
        assert_chamfered(&b, before, given, d, "equal");
        let along = input
            .edge(corner(&input))
            .unwrap()
            .fins()
            .next()
            .unwrap()
            .face;
        let two = Size::Chamfer(Chamfer::Distances {
            first: mm(d),
            second: mm(d),
            along,
        });
        let b = blended(&input, two, Section::Chord)
            .unwrap_or_else(|e| panic!("two distances {d}: {e:?}"));
        assert_chamfered(&b, before, given, d, "two distances");
    }
    let b = blended(&input, Size::Radius(mm(5.0)), Section::Circle).unwrap();
    assert_eq!(b.faces().len(), before + 1);
    let want = given - 2.0 * 5.0 * 10.0 + FRAC_PI_2 * 5.0 * 10.0;
    assert!(rel(area_of(&b), want) < 1e-6, "round 5");
}

#[test]
#[ignore = "Open: an open sheet's corner does not chamfer, so the oversize one fails before its size check (Overflow), research 88 LP1-NG1b"]
fn an_oversize_chamfer_on_the_two_shell_sheet_refuses() {
    let input = tube_sheet(true);
    let size = Size::Chamfer(Chamfer::Equal(mm(85.0)));
    let got = blended(&input, size, Section::Chord);
    assert!(
        matches!(got, Err(scx_blend::InsertError::TooLarge { .. })),
        "{:?}",
        got.err()
    );
}

#[test]
#[ignore = "Open: an open sheet's corner does not chamfer (Overflow NoCrossing), research 88 LP1-NG1b"]
fn the_square_tube_alone_still_chamfers() {
    let input = tube_sheet(false);
    let before = input.faces().len();
    let given = area_of(&input);
    for d in [2.0, 5.0, 9.0, 20.0] {
        let equal = Size::Chamfer(Chamfer::Equal(mm(d)));
        let b =
            blended(&input, equal, Section::Chord).unwrap_or_else(|e| panic!("square {d}: {e:?}"));
        assert_chamfered(&b, before, given, d, "square");
    }
}
