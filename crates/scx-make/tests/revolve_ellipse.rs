// Written for solidcorex. Apache-2.0.
//! `revolve` of an ellipse arc (task CO15): a spheroid when the ellipse is about an axis of
//! its own, a general surface of revolution otherwise, judged against closed forms (the
//! spheroid's volume and area, Pappus's volume for an off-axis ellipse and a quadrature of
//! `2 pi rho ds` for its area), the closed-solid structure with the BR8 oracle, and the
//! refusals of an ellipse that crosses or touches the axis.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::many_single_char_names
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::{MakeError, Refusal, Turn, Unsupported, revolve, revolve_sheet};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn p(a: [f64; 2]) -> Point2 {
    Point2::from(a)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(p(a), p(b))
}

/// The ellipse arc about `c` with the semi-axis `major` along `phi = 0` and `ratio`, from
/// `s` to `e`.
fn ellipse(
    c: [f64; 2],
    major: [f64; 2],
    ratio: f64,
    s: [f64; 2],
    e: [f64; 2],
    ccw: bool,
) -> Segment {
    let sense = if ccw { Sense::Forward } else { Sense::Reversed };
    Segment::ellipse(
        p(c),
        Vec2::new(major[0], major[1]),
        ratio,
        [p(s), p(e)],
        sense,
    )
}

fn region(loop_: Vec<Segment>) -> Region {
    Region::new(loop_, vec![], Document::default().resolution()).unwrap()
}

fn turns() -> [Turn; 3] {
    [
        Turn::Full,
        Turn::Partial {
            from: 0.0,
            to: FRAC_PI_2,
        },
        Turn::Partial {
            from: 0.5,
            to: 0.5 + TAU - 0.25,
        },
    ]
}

fn fraction(t: Turn) -> f64 {
    match t {
        Turn::Full => 1.0,
        Turn::Partial { from, to } => (to - from) / TAU,
    }
}

fn measure(b: &Brep, o: Point3) -> scx_mass::Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(o);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_mass(b: &Brep, frame: &Frame, want: [f64; 2], what: &str) {
    let m = measure(b, frame.origin());
    for (got, err, want, name) in [
        (m.volume, m.error.volume, want[0], "volume"),
        (m.area, m.error.area, want[1], "area"),
    ] {
        let allowed = 1e-8 * want.abs();
        assert!(
            (got - want).abs() <= allowed && err <= allowed,
            "{what}: {name} {got:e} (error {err:e}) vs {want:e}"
        );
    }
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

/// The area of the spheroid with equatorial semi-axis `a` and polar semi-axis `c`.
fn spheroid_area(a: f64, c: f64) -> f64 {
    if (a - c).abs() < 1e-12 {
        4.0 * PI * a * a
    } else if a > c {
        let e = (1.0 - c * c / (a * a)).sqrt();
        2.0 * PI * a * a * (1.0 + (1.0 - e * e) / e * (0.5 * fmath::ln((1.0 + e) / (1.0 - e))))
    } else {
        let e = (1.0 - a * a / (c * c)).sqrt();
        2.0 * PI * a * a * (1.0 + c / (a * e) * fmath::asin(e))
    }
}

/// The half ellipse profile of a spheroid on the axis (centre height `h`), the arc from the
/// south pole round the `+x` side to the north pole and the axis line back; `side` is `1`
/// for the `+x` side and `-1` for the mirrored one.
fn half(a: f64, c: f64, h: f64, side: f64, whole: bool) -> Vec<Segment> {
    let (south, north) = ([0.0, h - c], [0.0, h + c]);
    let (major, ratio) = if a >= c {
        ([a, 0.0], c / a)
    } else {
        ([0.0, c], a / c)
    };
    let mut out = if whole {
        let east = [side * a, h];
        vec![
            ellipse([0.0, h], major, ratio, south, east, side > 0.0),
            ellipse([0.0, h], major, ratio, east, north, side > 0.0),
        ]
    } else {
        vec![ellipse([0.0, h], major, ratio, south, north, side > 0.0)]
    };
    if side < 0.0 {
        // The mirror is counter-clockwise from the north pole to the south.
        out = if whole {
            let west = [-a, h];
            vec![
                ellipse([0.0, h], major, ratio, north, west, true),
                ellipse([0.0, h], major, ratio, west, south, true),
            ]
        } else {
            vec![ellipse([0.0, h], major, ratio, north, south, true)]
        };
        out.push(line(south, north));
    } else {
        out.push(line(north, south));
    }
    out
}

#[test]
fn an_ellipse_about_its_own_axis_sweeps_a_spheroid() {
    for (a, c) in [(6.0, 3.0), (3.0, 6.0), (2.0, 5.0)] {
        for side in [1.0, -1.0] {
            for whole in [false, true] {
                for frame in [plain(), tilted()] {
                    for t in turns() {
                        let reg = region(half(a, c, 1.5, side, whole));
                        let what = format!("spheroid {a} {c} side {side} whole {whole} {t:?}");
                        let made = revolve(
                            &reg,
                            &frame,
                            t,
                            &mut PlainCx::new().cx(&Document::default()),
                        )
                        .unwrap_or_else(|e| panic!("{what} {frame:?}: {e:?}"));
                        let f = fraction(t);
                        let caps = if f < 1.0 { PI * a * c } else { 0.0 };
                        let want = [
                            4.0 / 3.0 * PI * a * a * c * f,
                            spheroid_area(a, c) * f + caps,
                        ];
                        assert_mass(&made.body, &frame, want, &what);
                        assert_valid(&made.body);
                        assert_eq!(
                            made.body.faces().len(),
                            usize::from(t != Turn::Full)
                                + if whole { 2 } else { 1 }
                                + usize::from(t != Turn::Full),
                            "{what}"
                        );
                        for f in made.body.faces() {
                            assert!(
                                matches!(f.surface(), Surface::Procedural(_) | Surface::Plane(_)),
                                "{what}"
                            );
                        }
                    }
                }
            }
        }
    }
}

/// The two arcs of the ellipse about `c` with the semi-axis `major` (ratio `ratio`), split
/// at its ends `c +- major`, counter-clockwise.
fn full_ellipse(c: [f64; 2], major: [f64; 2], ratio: f64) -> Vec<Segment> {
    let (e0, e1) = (
        [c[0] + major[0], c[1] + major[1]],
        [c[0] - major[0], c[1] - major[1]],
    );
    vec![
        ellipse(c, major, ratio, e0, e1, true),
        ellipse(c, major, ratio, e1, e0, true),
    ]
}

/// `2 pi rho ds` along the ellipse `c + major cos + minor sin`, by composite Simpson.
fn quadrature_area(c: [f64; 2], major: [f64; 2], ratio: f64) -> f64 {
    let minor = [-major[1] * ratio, major[0] * ratio];
    let n = 200_000;
    let f = |t: f64| {
        let (s, k) = fmath::sin_cos(t);
        let rho = c[0] + major[0] * k + minor[0] * s;
        let d = [-major[0] * s + minor[0] * k, -major[1] * s + minor[1] * k];
        TAU * rho * fmath::hypot(d[0], d[1])
    };
    let h = TAU / f64::from(n);
    let mut sum = f(0.0) + f(TAU);
    for i in 1..n {
        sum += f(h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

#[test]
fn an_ellipse_off_the_axis_sweeps_a_surface_of_revolution() {
    // Axis-aligned, and tilted semi-axes, either side of the axis.
    for (c, major, ratio) in [
        ([7.0, 1.0], [3.0, 0.0], 0.5),
        ([7.0, 1.0], [0.0, 3.0], 0.5),
        ([8.0, -2.0], [2.0, 1.5], 0.6),
        ([-7.0, 1.0], [2.5, -1.0], 0.4),
    ] {
        let a = fmath::hypot(major[0], major[1]);
        let b = a * ratio;
        let reg = region(full_ellipse(c, major, ratio));
        for frame in [plain(), tilted()] {
            for t in turns() {
                let made = revolve(
                    &reg,
                    &frame,
                    t,
                    &mut PlainCx::new().cx(&Document::default()),
                )
                .unwrap();
                let f = fraction(t);
                let caps = if f < 1.0 { 2.0 * PI * a * b } else { 0.0 };
                let want = [
                    TAU * c[0].abs() * PI * a * b * f,
                    quadrature_area(c, major, ratio).abs() * f + caps,
                ];
                let what = format!("ellipse {c:?} {major:?} {ratio} {t:?}");
                assert_mass(&made.body, &frame, want, &what);
                assert_valid(&made.body);
                for face in made.body.faces() {
                    assert!(
                        matches!(face.surface(), Surface::Procedural(_) | Surface::Plane(_)),
                        "{what}"
                    );
                }
            }
        }
    }
}

#[test]
fn a_sheet_of_an_ellipse_arc_has_the_wall_alone() {
    let reg = region(half(6.0, 3.0, 0.0, 1.0, false));
    let made = revolve_sheet(
        &reg,
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(made.body.faces().len(), 1);
    let m = measure(&made.body, Point3::ORIGIN);
    let want = spheroid_area(6.0, 3.0);
    assert!((m.area - want).abs() <= 1e-8 * want, "{} vs {want}", m.area);
    assert!(m.volume.abs() <= 1e-8 * want);
}

#[test]
fn an_ellipse_across_the_axis_is_refused_and_one_touching_it_is_unsupported() {
    // Across: the centre is 1 from the axis, the semi-axis 3.
    let across = region(full_ellipse([1.0, 0.0], [3.0, 0.0], 0.5));
    let r = revolve(
        &across,
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(
        matches!(r, Err(MakeError::Refused(Refusal::CrossesAxis { .. }))),
        "{r:?}"
    );
    // Touching at an end of an arc (the ellipse's tangent there is the axis's direction),
    // and inside an arc (split at the top and bottom instead).
    let touch_end = region(full_ellipse([3.0, 0.0], [3.0, 0.0], 0.5));
    let (top, bottom) = ([3.0, 1.5], [3.0, -1.5]);
    let inside = region(vec![
        ellipse([3.0, 0.0], [3.0, 0.0], 0.5, top, bottom, true),
        ellipse([3.0, 0.0], [3.0, 0.0], 0.5, bottom, top, true),
    ]);
    for reg in [touch_end, inside] {
        let r = revolve(
            &reg,
            &plain(),
            Turn::Full,
            &mut PlainCx::new().cx(&Document::default()),
        );
        assert!(
            matches!(
                r,
                Err(MakeError::Unsupported(Unsupported::EllipseTouch { .. }))
            ),
            "{r:?}"
        );
    }
}

#[test]
fn making_an_ellipse_is_deterministic() {
    let reg = region(full_ellipse([7.0, 1.0], [3.0, 0.0], 0.5));
    let a = revolve(
        &reg,
        &tilted(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let b = revolve(
        &reg,
        &tilted(),
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(format!("{:?}", a.faces), format!("{:?}", b.faces));
    assert_eq!(a.body.faces().len(), b.body.faces().len());
}
