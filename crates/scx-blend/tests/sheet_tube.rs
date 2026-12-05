// Written for solidcorex. Apache-2.0.
//! #24959: a corner of an open square tube chamfers and rounds where the tube shares its
//! sheet body with a separate circular tube, whose closed rims the blend does not touch.
//! The pin skipped the boundary tests for an open sheet's untouched lamina edges; scx's
//! blend reads only the asked edges' faces, so the closed rims never enter. The truths are
//! the pin's: the bevel's area `d sqrt 2 * 10`, the sheet's area less `2 d * 10` plus the
//! bevel, a round r 5 adding a quarter cylinder, and an oversize chamfer refused.
//!
//! The corner's ends are open (`EndKind::Open`, the pin's open corner): the round stops at
//! its section through each end vertex, whose ends lie on the free edges there (row `PF542`).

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
use scx_make::{Span, block, cylinder};
use scx_mass::{RelAccuracy, area, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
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

/// The walls of the prism on (0, 0), (80, 0), (80, 20), (0, 10) in `xz`, run 80 along `-y`:
/// its top slants from z 10 over x = 0 to z 20 over x = 80, and its top and bottom are taken
/// off. At the corner edge's top end the wall `y = 0`'s free edge rises off the section
/// through that end (`z = 10`), while the wall `x = 0`'s free edge lies in it.
fn slanted_tube() -> Brep {
    let at = |x: f64, z: f64| Point2::new(x, z);
    let corners = [at(0.0, 0.0), at(80.0, 0.0), at(80.0, 20.0), at(0.0, 10.0)];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span {
        start: mm(0.0),
        end: mm(80.0),
    };
    let prism = with_cx(|cx| scx_make::extrude(&region, &frame, span, cx))
        .unwrap()
        .body;
    // the faces whose normal leans more to z than across: the bottom and the slanted top
    let caps: Vec<_> = prism
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.5),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(caps.len(), 2);
    with_cx(|cx| {
        scx_local::remove_faces(&prism, &caps, cx)
            .unwrap()
            .done
            .body
    })
}

/// Rows BCE15, BCE3-1: an open corner whose free edges leave the section through its end
/// (the pin's `calc_fillet_end`) ends on the plane both free edges lie in, the slanted top
/// that was taken off: the round's end is that plane's cut of it, which leaves each rail's end
/// along its free edge, as the round of the closed prism cut by its top. The round adds
/// `10 pi + (pi - 2) / 4` (the quarter cylinder r 2 about `(2, -2)` under `z = 10 + x / 8`)
/// for the `2 * 10` and `2 * 10.125` it takes off the walls; the chamfer adds the trapezoid
/// `2 sqrt 2` wide, 10 and 10.25 high. The pin's end is its UV-interpolated curve, not on the
/// plane: its round adds 0.029 more, its chamfer 0.118 less, an arc on the flat bevel
/// (`docs/12-solidcore-bugs.md`, `open-end-off-its-cap-plane`). The sheet checks as a sheet.
#[test]
fn an_open_corner_whose_free_edge_leaves_its_section_ends_on_their_plane() {
    use core::f64::consts::PI;
    let input = slanted_tube();
    let given = area_of(&input);
    assert!(rel(given, 4800.0) < 1e-9, "{given}");
    // the strips 2 wide under the walls' free edges: 10 high, and under `z = 10 + x / 8`
    let taken = 2.0 * 10.0 + 2.0 * 10.125;
    for (size, section, face) in [
        (
            Size::Radius(mm(2.0)),
            Section::Circle,
            10.0 * PI + (PI - 2.0) / 4.0,
        ),
        (
            Size::Chamfer(Chamfer::Equal(mm(2.0))),
            Section::Chord,
            2.0 * SQRT_2 * 10.125,
        ),
    ] {
        let b =
            blended(&input, size.clone(), section).unwrap_or_else(|e| panic!("{size:?}: {e:?}"));
        assert_eq!(b.faces().len(), input.faces().len() + 1, "{size:?}");
        let got = area_of(&b);
        let want = given - taken + face;
        assert!(rel(got, want) < 1e-8, "{size:?}: {got} want {want}");
        let report = with_cx(|cx| scx_check::check(&b, cx, scx_check::Scope::Full).unwrap());
        assert_eq!(report.class, scx_check::Class::Sheet, "{size:?}");
        assert!(
            report.is_clean(),
            "{size:?}: {:?} {:?}",
            report.list,
            report.undecided
        );
    }
}

/// The walls of the prism on (0, 0), (80, 0), (80, 10) and the arc r 50 about (40, -20) back
/// to (0, 10) in `xz`, run 80 along `-y`, its bottom and its cylinder top taken off. At the
/// corner edge's top end the wall `x = 0`'s free edge is the line along `y` at `z = 10`, the
/// wall `y = 0`'s the arc: on no one plane.
fn arc_top_tube() -> Brep {
    let at = |x: f64, z: f64| Point2::new(x, z);
    let segs = vec![
        Segment::line(at(0.0, 0.0), at(80.0, 0.0)),
        Segment::line(at(80.0, 0.0), at(80.0, 10.0)),
        Segment::arc(
            at(40.0, -20.0),
            at(80.0, 10.0),
            at(0.0, 10.0),
            scx_planar::Sense::Forward,
        ),
        Segment::line(at(0.0, 10.0), at(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let span = Span {
        start: mm(0.0),
        end: mm(80.0),
    };
    let prism = with_cx(|cx| scx_make::extrude(&region, &frame, span, cx))
        .unwrap()
        .body;
    // the bottom plane and the cylinder top
    let caps: Vec<_> = prism
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => p.frame().z().as_vec().z.abs() > 0.5,
            _ => true,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(caps.len(), 2);
    with_cx(|cx| {
        scx_local::remove_faces(&prism, &caps, cx)
            .unwrap()
            .done
            .body
    })
}

/// Row BCE4-2 (open): an open corner whose free edges lie on no one plane, the line along `y`
/// on the wall `x = 0` and the arc on the wall `y = 0` ([`arc_top_tube`]). The pin's
/// `calc_fillet_end_with_lookup` ends the round on its uv conic or Hermite between the rails'
/// ends, the free edges' tangents dropped into uv, lifted: it builds the round (area
/// 5428.6091070493285, round face 34.683727021693464) and the chamfer (5424.642248415284,
/// bevel 30.716868387649072) from 5436.476090008061. scx does not build that end yet and
/// refuses both `OpenOffSection`, typed, at the corner's top end; this test pins the input
/// and the refusal until the pin's end is ported (then it asserts the pin's areas).
#[test]
fn an_open_corner_whose_free_edges_lie_on_no_one_plane_refuses_off_its_section() {
    let input = arc_top_tube();
    let given = area_of(&input);
    assert!(rel(given, 5436.476090008061) < 1e-9, "{given}");
    for (size, section) in [
        (Size::Radius(mm(2.0)), Section::Circle),
        (Size::Chamfer(Chamfer::Equal(mm(2.0))), Section::Chord),
    ] {
        let got = blended(&input, size.clone(), section);
        assert!(
            matches!(
                got,
                Err(scx_blend::InsertError::Geom {
                    cause: scx_blend::GeomError::OpenOffSection { .. },
                    ..
                })
            ),
            "{size:?}: {:?}",
            got.err()
        );
    }
}
