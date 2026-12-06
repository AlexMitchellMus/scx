// Written for solidcorex. Apache-2.0.
//! `revolve` on and near the axis (TP-make-b), judged against closed forms: a half annulus
//! about its diameter is a hollow ball (a void inside the solid, volume and area from the
//! two spheres), and a half circle whose ends lie within the resolution of the axis is the
//! sphere with those ends as its poles.
//!
//! Ports the behaviour of the pin's `issue_478_full_turn_nested_shell_is_a_cavity` and of
//! `wr471_*` / `issue_1123_*` (an arc whose ends are off the axis by less than the
//! tolerance sweeps a whole sphere). The pin's numbers are not used; the truth is the ball.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::{MakeError, Refusal, Turn, Wall, revolve};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A frame far from the origin, its axes along no coordinate direction.
fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn region(segments: Vec<Segment>) -> Region {
    Region::new(segments, vec![], doc().resolution()).unwrap()
}

fn measure(b: &Brep, o: Point3) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(o);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn assert_within(got: f64, error: f64, want: f64, tol: f64, what: &str) {
    let allowed = tol * want.abs();
    assert!(
        (got - want).abs() <= allowed && error <= allowed.max(1e-9),
        "{what}: {got:e} (estimated error {error:e}) vs {want:e}, allowed {allowed:e}"
    );
}

fn kind(b: &Brep, w: &Wall) -> &'static str {
    match *w {
        Wall::OnAxis => "axis",
        Wall::Buried => "buried",
        Wall::Face(f) | Wall::Split { before: f, .. } => match b.face(f).unwrap().surface() {
            Surface::Plane(_) => "plane",
            Surface::Cylinder(_) => "cylinder",
            Surface::Cone(_) => "cone",
            Surface::Sphere(_) => "sphere",
            Surface::Torus(_) => "torus",
            _ => "other",
        },
    }
}

/// The half annulus of radii `r < big` in `x >= 0`, its diameter on the axis (the frame's
/// y axis): the outer arc up, the axis down to the inner arc, the inner arc back, the axis
/// out.
fn half_annulus(big: f64, r: f64) -> Region {
    region(vec![
        Segment::arc(p(0.0, 0.0), p(0.0, -big), p(0.0, big), Sense::Forward),
        Segment::line(p(0.0, big), p(0.0, r)),
        Segment::arc(p(0.0, 0.0), p(0.0, r), p(0.0, -r), Sense::Reversed),
        Segment::line(p(0.0, -r), p(0.0, -big)),
    ])
}

/// A half annulus about its diameter turned a whole turn is a hollow ball: the solid between
/// two spheres and, inside it, a void, so three regions and four shells (two for the
/// solid's outside, two for the void's; a plain solid has two regions and two shells). Volume `4/3 pi (R^3 - r^3)`, area `4 pi (R^2 + r^2)`.
///
/// BUG (found by this port): `revolve` answers `Defect(Finish(Structure(ShellNotConnected)))`
/// for this profile. The two spheres are disjoint shells and the draft's finish takes them
/// for one. A profile with a hole, whose full turn also has a void, finishes
/// (`revolve.rs::a_profile_with_holes_sweeps_their_walls_inward`); here the void comes
/// from the profile's own shape, a half annulus whose inner arc ends on the axis.
#[test]
#[ignore = "bug: a full turn of a half annulus about its diameter fails to finish (ShellNotConnected)"]
fn a_half_annulus_turned_about_its_diameter_is_a_hollow_ball() {
    let (big, r) = (5.0, 3.0);
    for frame in [plain(), tilted()] {
        let m = revolve(
            &half_annulus(big, r),
            &frame,
            Turn::Full,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_eq!(m.body.regions().len(), 3);
        assert_eq!(m.body.shells().len(), 4);
        assert_valid(&m.body);
        assert_eq!(
            m.faces.walls[0]
                .iter()
                .map(|w| kind(&m.body, w))
                .collect::<Vec<_>>(),
            ["sphere", "axis", "sphere", "axis"]
        );
        assert!(m.faces.start.is_none() && m.faces.end.is_none());
        let got = measure(&m.body, frame.origin());
        let volume = 4.0 / 3.0 * PI * (big.powi(3) - r.powi(3));
        let area = 4.0 * PI * (big * big + r * r);
        assert_within(got.volume, got.error.volume, volume, 1e-9, "ball volume");
        assert_within(got.area, got.error.area, area, 1e-9, "ball area");
    }
}

/// A part turn of the same half annulus is a hollow hemisphere (two shells, as any solid: the
/// two spheres join through the caps): half the ball's volume and area, and the two caps, each the half
/// annulus.
#[test]
fn a_part_turn_of_a_half_annulus_is_a_hollow_hemisphere() {
    let (big, r) = (5.0_f64, 3.0_f64);
    let volume = 4.0 / 3.0 * PI * (big.powi(3) - r.powi(3));
    let area = 4.0 * PI * (big * big + r * r);
    for frame in [plain(), tilted()] {
        let half = Turn::Partial {
            from: 0.3,
            to: 0.3 + PI,
        };
        let m = revolve(
            &half_annulus(big, r),
            &frame,
            half,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_eq!(m.body.shells().len(), 2);
        assert_valid(&m.body);
        let got = measure(&m.body, frame.origin());
        assert_within(got.volume, got.error.volume, volume / 2.0, 1e-9, "half");
        let caps = PI * (big * big - r * r);
        assert_within(got.area, got.error.area, area / 2.0 + caps, 1e-9, "half");
    }
}

/// A half circle of radius `r` about `(e, 0)`, its ends `(e, +-r)`, and the line between.
fn half_disc(e: f64, r: f64) -> Region {
    region(vec![
        Segment::arc(p(e, 0.0), p(e, -r), p(e, r), Sense::Forward),
        Segment::line(p(e, r), p(e, -r)),
    ])
}

/// An arc whose ends are off the axis by less than the resolution (as a sketch solver leaves
/// them) sweeps the whole sphere, its ends the poles: one face on a sphere, two vertices on
/// the axis to the resolution, and the ball's volume and area.
#[test]
fn an_arc_ending_within_the_resolution_of_the_axis_is_a_sphere() {
    let zone = doc().resolution().zone().mm();
    let r = 5.0;
    for off in [0.0, 0.3 * zone, -0.3 * zone, 0.9 * zone] {
        let m = revolve(
            &half_disc(off, r),
            &plain(),
            Turn::Full,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_valid(&m.body);
        assert_eq!(m.body.faces().len(), 1, "off {off}");
        assert!(
            m.faces.walls[0]
                .iter()
                .any(|w| kind(&m.body, w) == "sphere"),
            "off {off}"
        );
        for v in m.body.vertices() {
            let q = v.point().to_array();
            let from_axis = fmath::hypot(q[0], q[2]);
            assert!(
                from_axis <= zone,
                "off {off}: a pole is {from_axis} off the axis"
            );
        }
        let got = measure(&m.body, Point3::ORIGIN);
        // The sphere is the one on the arc, its centre off the axis by `off`: the ball's
        // volume and area to the relative size of that.
        let tol = 1e-5;
        assert_within(
            got.volume,
            got.error.volume,
            4.0 / 3.0 * PI * r.powi(3),
            tol,
            "volume",
        );
        assert_within(got.area, got.error.area, 4.0 * PI * r * r, tol, "area");
    }
}

/// Past the resolution the same arc crosses the axis or leaves a gap: it is a ring torus's
/// arc or a refusal, never a sphere with poles it does not have.
#[test]
fn an_arc_ending_beyond_the_resolution_of_the_axis_is_not_a_sphere() {
    let zone = doc().resolution().zone().mm();
    let r = 5.0;
    // Centre inside the axis's far side by more than the zone: the profile crosses the axis.
    let e = -3.0 * zone;
    let got = revolve(
        &half_disc(e, r),
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    );
    assert!(
        matches!(got, Err(MakeError::Refused(Refusal::CrossesAxis { .. }))),
        "{got:?}"
    );
}

/// An arc of the circle about `(R, 0)` of radius `R + 1e-10` (the pin's WR-552 profile): it
/// runs from the circle's top to where it meets the axis, and a line along the axis and one
/// across close the profile. The circle reaches a hair past the axis, which is the horn
/// torus within the resolution: a full turn is a valid body with one torus face whose
/// major radius is its minor (to the resolution).
///
/// BUG (found by this port): `revolve` answers `Defect(Pcurve(Winds { lp: 0 }))`. This is
/// the pin's own WR-552 symptom (the face's loop at the collapsed arc end comes out turned
/// over) which the pin fixed; the exact-touch case (`revolve.rs::wr590_*`) builds.
#[test]
#[ignore = "bug: an arc ending on the axis whose circle passes a hair beyond it fails with a pcurve Winds defect"]
fn an_arc_reaching_a_hair_past_the_axis_sweeps_a_horn_torus() {
    let big = 10.0_f64;
    let r = big + 1e-10;
    let s = (r * r - big * big).sqrt();
    let profile = region(vec![
        Segment::arc(p(big, 0.0), p(big, r), p(0.0, s), Sense::Forward),
        Segment::line(p(0.0, s), p(0.0, r)),
        Segment::line(p(0.0, r), p(big, r)),
    ]);
    let m = revolve(
        &profile,
        &plain(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_valid(&m.body);
    let tori: Vec<_> = m
        .body
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Torus(t) => Some(*t),
            _ => None,
        })
        .collect();
    assert_eq!(tori.len(), 1);
    let (major, minor) = (tori[0].major().mm(), tori[0].minor().mm());
    assert!(
        (major - minor).abs() <= doc().resolution().zone().mm(),
        "a horn torus: {major} {minor}"
    );
}

/// A circle off the axis drawn in two half arcs sweeps one torus, the halves joined as the
/// pin's Revolve joins them (#18538): major radius the distance of the circle's centre from
/// the axis (not the distance of the first sweep circle's bottom point, `sqrt(R^2 + r^2)`),
/// minor radius the circle's.
#[test]
fn a_circle_off_the_axis_in_two_halves_sweeps_one_torus_of_its_radius_pair() {
    let (big, r) = (5.0_f64, 1.0_f64);
    let profile = region(vec![
        Segment::arc(
            p(big, 0.0),
            p(big + r, 0.0),
            p(big - r, 0.0),
            Sense::Forward,
        ),
        Segment::arc(
            p(big, 0.0),
            p(big - r, 0.0),
            p(big + r, 0.0),
            Sense::Forward,
        ),
    ]);
    for frame in [plain(), tilted()] {
        let m = revolve(&profile, &frame, Turn::Full, &mut PlainCx::new().cx(&doc())).unwrap();
        assert_valid(&m.body);
        let tori: Vec<_> = m
            .body
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Torus(t) => Some((t.major().mm(), t.minor().mm())),
                _ => None,
            })
            .collect();
        assert_eq!(tori.len(), 1);
        for (major, minor) in tori {
            assert!((major - big).abs() <= 1e-9 * big, "major {major}");
            assert!((minor - r).abs() <= 1e-9 * r, "minor {minor}");
        }
        let got = measure(&m.body, frame.origin());
        assert_within(
            got.volume,
            got.error.volume,
            2.0 * PI * PI * big * r * r,
            1e-9,
            "torus volume",
        );
    }
}

/// Profiles whose two ends are on the axis, or that touch it along a segment, turned about it
/// have the volumes of their solids of revolution: a capsule (cylinder and a sphere), a
/// cylinder with a hemisphere, a half ball, and a drill point (a cylinder and a cone). Whole
/// and part turns, plain and tilted frames.
#[test]
fn shapes_ending_on_the_axis_have_their_closed_form_volume() {
    let r = 2.0_f64;
    let h = 14.0_f64;
    let capsule = region(vec![
        Segment::arc(p(0.0, 0.0), p(0.0, -r), p(r, 0.0), Sense::Forward),
        Segment::line(p(r, 0.0), p(r, h)),
        Segment::arc(p(0.0, h), p(r, h), p(0.0, h + r), Sense::Forward),
        Segment::line(p(0.0, h + r), p(0.0, -r)),
    ]);
    let bullet = region(vec![
        Segment::line(p(0.0, 0.0), p(r, 0.0)),
        Segment::line(p(r, 0.0), p(r, h)),
        Segment::arc(p(0.0, h), p(r, h), p(0.0, h + r), Sense::Forward),
        Segment::line(p(0.0, h + r), p(0.0, 0.0)),
    ]);
    let half_ball = region(vec![
        Segment::line(p(0.0, 0.0), p(r, 0.0)),
        Segment::arc(p(0.0, 0.0), p(r, 0.0), p(0.0, r), Sense::Forward),
        Segment::line(p(0.0, r), p(0.0, 0.0)),
    ]);
    let drill = region(vec![
        Segment::line(p(0.0, 0.0), p(r, 3.0)),
        Segment::line(p(r, 3.0), p(r, 20.0)),
        Segment::line(p(r, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ]);
    let ball = 4.0 / 3.0 * PI * r.powi(3);
    let cylinder = PI * r * r;
    let cases = [
        ("capsule", capsule, cylinder * h + ball),
        ("bullet", bullet, cylinder * h + ball / 2.0),
        ("half ball", half_ball, ball / 2.0),
        ("drill point", drill, cylinder * 17.0 + cylinder * 3.0 / 3.0),
    ];
    for (name, profile, whole) in cases {
        for frame in [plain(), tilted()] {
            for (turn, fraction) in [
                (Turn::Full, 1.0),
                (
                    Turn::Partial {
                        from: 0.4,
                        to: 0.4 + PI / 2.0,
                    },
                    0.25,
                ),
            ] {
                let m = revolve(&profile, &frame, turn, &mut PlainCx::new().cx(&doc())).unwrap();
                assert_valid(&m.body);
                let got = measure(&m.body, frame.origin());
                assert_within(
                    got.volume,
                    got.error.volume,
                    whole * fraction,
                    1e-9,
                    &format!("{name} {turn:?}"),
                );
            }
        }
    }
}
