// Written for solidcorex. Apache-2.0.
//! PF88: the pin's refusals named for their cause on thickens and shells (#24822, #25036,
//! #24794): a sheet thickened toward a bend or a ball's centre by its radius or more, a shell
//! of a rounded notched spline prism, a half disc thickened. #24676's draft past a notch is
//! `pin_fix_pf885` and `draft_notch`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, Turn, extrude_sheet, revolve_open};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{
    BlendWhy, Join, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported, Part,
    Thicken, thicken,
};
use scx_planar::{Polycurve, Segment};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scratch,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The world's xz plane as a profile's plane: local x along x, local y along z.
fn xz() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap()
}

fn chain(segments: Vec<Segment>) -> Polycurve {
    Polycurve::new(segments, Document::default().resolution()).unwrap()
}

/// The pin's `bent_sheet` (#24822): in the xz plane, down the line from (2, 12) to (2, 2),
/// round the quarter circle of radius 2 about (0, 2) to (0, 0), along the line to (-10, 0),
/// swept 8 (here along -y): a wall, a bend and a floor meeting tangentially, the bend's two
/// arcs open edges of the sheet.
fn bent_sheet() -> Brep {
    let c = chain(vec![
        Segment::line(p(2.0, 12.0), p(2.0, 2.0)),
        Segment::arc(p(0.0, 2.0), p(2.0, 2.0), p(0.0, 0.0), Sense::Reversed),
        Segment::line(p(0.0, 0.0), p(-10.0, 0.0)),
    ]);
    extrude_sheet(
        &c,
        &xz(),
        Span::new(mm(0.0), mm(8.0)),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A point on the bend's axis side of [`bent_sheet`].
const BENT_INSIDE: Point3 = Point3::new(1.0, -4.0, 1.0);

/// The pin's `half_sphere_sheet`: the upper half of the sphere of radius 5 about the
/// origin, one face whose only free edge is the equator.
fn half_sphere_sheet() -> Brep {
    let c = chain(vec![Segment::arc(
        p(0.0, 0.0),
        p(5.0, 0.0),
        p(0.0, 5.0),
        Sense::Forward,
    )]);
    revolve_open(
        &c,
        &[],
        &xz(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn thick(sheet: &Brep, point: Point3, t: f64) -> Result<Brep, OffsetError> {
    let how = Thicken::Toward {
        point,
        thickness: mm(t),
    };
    with_cx(|cx| thicken(sheet, how, Join::Extend, cx)).map(|d| d.body)
}

/// The refusal of a thicken that collapses face `bend` at signed distance `at`.
fn collapses(got: Result<Brep, OffsetError>, bend: FaceId, at: f64) {
    match got {
        Err(OffsetError::Faces(OffsetFacesError::Face {
            face,
            cause:
                OffsetSurfaceError::Collapses {
                    part: Part::Radius,
                    at: a,
                    ..
                },
        })) => {
            assert_eq!(face, bend);
            assert!((a - at).abs() < 1e-9, "{a}");
        }
        other => panic!("{:?}", other.map(|b| vol(&b))),
    }
}

fn solid(b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
}

/// #24822 (#13704), the pin's `a_bent_sheet_thickened_past_its_bend_is_refused_naming_the_radius`:
/// thickened toward its bend's axis by the bend's radius 2 or more, the bend's offset is the
/// axis or the cylinder turned inside out, and its open arcs have no offset to rule a side to.
/// Refused naming the bend and the distance its radius closes at, 2. Thinner, or away from the
/// axis at any thickness, it is the two strips and the quarter ring between them: 8 (20 t +
/// pi (4 - (2 - t)^2) / 4) inside and 8 (20 t + pi ((2 + t)^2 - 4) / 4) outside.
#[test]
fn a_bent_sheet_thickened_past_its_bend_is_refused_naming_its_radius() {
    let sheet = bent_sheet();
    let bend = sheet
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    for t in [2.0, 2.5, 3.0] {
        collapses(thick(&sheet, BENT_INSIDE, t), bend, 2.0);
    }
    let out = Point3::new(3.0, -4.0, -1.0);
    for (point, t, v) in [
        (BENT_INSIDE, 1.0, 8.0 * (20.0 + 0.75 * PI)),
        (BENT_INSIDE, 1.9, 8.0 * (38.0 + 0.25 * PI * (4.0 - 0.01))),
        (out, 1.0, 8.0 * (20.0 + 1.25 * PI)),
        (out, 3.0, 8.0 * (60.0 + 0.25 * PI * 21.0)),
    ] {
        let b = thick(&sheet, point, t).unwrap();
        solid(&b);
        assert!(rel(vol(&b), v) < 1e-9, "by {t}: {} against {v}", vol(&b));
    }
}

/// #24822, the pin's `a_hemisphere_thickened_to_its_centre_is_refused_naming_the_radius`: the
/// half sphere of radius 5 thickened toward its centre. By 1 it is the half shell between the
/// radii 4 and 5, 2 pi (125 - 64) / 3. Past the radius it is refused naming the sphere and the
/// distance its radius closes at, 5. By the radius itself the pin refuses too, its offset
/// being the centre; scx builds the half ball, its inner face collapsed to the centre: the
/// region the sheet's normals sweep, 2 pi 125 / 3 (a difference on purpose, truth over the
/// pin).
#[test]
fn a_hemisphere_thickened_past_its_centre_is_refused_naming_its_radius() {
    let sheet = half_sphere_sheet();
    let centre = Point3::new(0.0, 0.0, 1.0);
    let b = thick(&sheet, centre, 1.0).unwrap();
    solid(&b);
    let v = 2.0 * PI * (125.0 - 64.0) / 3.0;
    assert!(rel(vol(&b), v) < 1e-9, "{} against {v}", vol(&b));
    let ball = sheet.faces().next().unwrap().id();
    collapses(thick(&sheet, centre, 6.0), ball, -5.0);
    let b = thick(&sheet, centre, 5.0).unwrap();
    solid(&b);
    let v = 2.0 * PI * 125.0 / 3.0;
    assert!(rel(vol(&b), v) < 1e-9, "{} against {v}", vol(&b));
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// The pin's `closed_spline_through`: the closed periodic uniform cubic through `q`, as its
/// Bezier pieces (each piece's controls the B-spline's 1-4-1 and 2-1 averages).
fn closed_spline_through(q: &[[f64; 2]]) -> Vec<Segment> {
    let n = q.len();
    let mut c = q.to_vec();
    for _ in 0..200 {
        c = (0..n)
            .map(|i| {
                let (a, b) = (c[(i + n - 1) % n], c[(i + 1) % n]);
                let solve = |k: usize| (6.0 * q[i][k] - a[k] - b[k]) / 4.0;
                [solve(0), solve(1)]
            })
            .collect();
    }
    let get = |i: usize| c[i % n];
    (0..n)
        .map(|i| {
            let (a, b, cc, d) = (get(i + n - 1), get(i), get(i + 1), get(i + 2));
            let mix = |w: [f64; 4]| {
                p(
                    (w[0] * a[0] + w[1] * b[0] + w[2] * cc[0] + w[3] * d[0]) / 6.0,
                    (w[0] * a[1] + w[1] * b[1] + w[2] * cc[1] + w[3] * d[1]) / 6.0,
                )
            };
            Segment::cubic(
                mix([1.0, 4.0, 1.0, 0.0]),
                mix([0.0, 4.0, 2.0, 0.0]),
                mix([0.0, 2.0, 4.0, 0.0]),
                mix([0.0, 1.0, 4.0, 1.0]),
            )
        })
        .collect()
}

/// #25036 (solidcraft#18802, stress corpus S7550): a 25 extrusion of the closed spline
/// through eight points, a 3.8 x 3.8 notch 12.5 deep on its top rim at (0, 18), the top
/// face's outer loop rounded 2.2.
fn rounded_notched_prism() -> Brep {
    use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let segs = closed_spline_through(&[
        [30.0, 0.0],
        [22.7, 15.1],
        [0.0, 18.0],
        [-22.7, 15.1],
        [-30.0, 0.0],
        [-19.7, -13.1],
        [0.0, -22.0],
        [19.7, -13.1],
    ]);
    let n = segs.len();
    let region = scx_planar::Region::new(segs, vec![], d.resolution()).unwrap();
    let joins = vec![vec![true; n]];
    let prism = with_cx(|cx| {
        scx_make::extrude_joined(
            &region,
            &joins,
            &at([0.0; 3]),
            Span::new(mm(0.0), mm(25.0)),
            cx,
        )
    })
    .unwrap()
    .body;
    let notch =
        with_cx(|cx| scx_make::block(&at([-1.9, 16.1, 12.5]), [3.8, 3.8, 12.5].map(mm), cx))
            .unwrap()
            .body;
    let b = with_cx(|cx| boolean(&prism, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    // the top face's outer loop: every edge at z = 25
    let rim: Vec<_> = b
        .edges()
        .filter(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()).z - 25.0).abs() < 1e-6
            }
            scx_brep::EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges: rim,
        size: Size::Radius(mm(2.2)),
        section: scx_surface::blend::Section::Circle,
    };
    with_cx(|cx| blend_with(&b, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// #25036 (solidcraft#18802), the pin's
/// `a_closed_shell_of_a_rounded_notched_spline_prism_names_its_refusal`: a closed shell 1.9
/// inward builds a solid or is refused by name, never a defect. The pin refuses it
/// (`NotExtended { WeightVanishes }`, a round's surface not extended far enough); scx refuses
/// it too, at the rounds' chain round the notch, which the shell does not carry.
#[test]
fn a_closed_shell_of_a_rounded_notched_spline_prism_names_its_refusal() {
    let b = rounded_notched_prism();
    // the pin's prism, notched and rounded: 46495.6466178
    assert!(rel(vol(&b), 46_495.646_617_8) < 1e-9, "{}", vol(&b));
    match with_cx(|cx| scx_offset::shell(&b, &[], mm(-1.9), Join::Extend, cx)) {
        Ok(done) => {
            solid(&done.body);
            assert!(vol(&done.body) < vol(&b));
        }
        Err(e) => assert!(
            matches!(
                e,
                OffsetError::Unsupported(OffsetUnsupported::Blend {
                    why: BlendWhy::Chain,
                    ..
                })
            ),
            "{e:?}"
        ),
    }
}

/// #24794: a half disc of radius 5 thickened 1 keeps its half circle an arc (the pin had made
/// it the chord): its volume is the half disc's area, 12.5 pi.
#[test]
fn a_half_disc_thickened_keeps_its_arc() {
    let d = Document::default();
    let half = scx_planar::Region::new(
        vec![
            Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
            Segment::line(p(-5.0, 0.0), p(5.0, 0.0)),
        ],
        vec![],
        d.resolution(),
    )
    .unwrap();
    let sheet = scx_make::sheet(&[half], &at([0.0; 3]), &mut PlainCx::new().cx(&d))
        .unwrap()
        .body;
    let b = thick(&sheet, Point3::new(0.0, 1.0, 1.0), 1.0).unwrap();
    solid(&b);
    assert!(rel(vol(&b), 12.5 * PI) < 1e-12, "{}", vol(&b));
    assert!(b.edges().any(|e| matches!(
        e.shape(),
        scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(_),
            ..
        }
    )));
}
