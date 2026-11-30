// Written for solidcorex. Apache-2.0.
//! FR3 (research 86 §4): round-tube copes, judged against closed forms.
//!
//! The pin's seven `query::tube_cope` tests (the inventory's FR3 rows) are ported as:
//!
//! - `a_path_end_turns_its_section_round_into_the_stock`: [`a_path_end_turns_its_section_round_into_the_stock`]
//!   (a member's end; a plane that is not orthonormal is now unrepresentable, a bad length is
//!   still refused);
//! - `a_square_mate_reaches_its_radius_in_and_spans_the_tube_along_itself`: [`a_square_mate_reaches_its_radius_in_and_spans_the_tube_along_itself`];
//! - `refusals_carry_what_failed`: [`refusals_carry_what_failed`];
//! - `equal_square_tubes_unwrap_to_r_times_abs_cos`: [`equal_square_tubes_unwrap_to_r_times_abs_cos`]
//!   (the segment count is the whole tolerance on the interpolation, module docs of `cope`);
//! - `a_tight_tolerance_or_a_cancel_refuses_the_template`: [`a_tight_tolerance_or_a_cancel_refuses_the_template`]
//!   (the segment cap is the budget; `OutsideDepth`, a record that does not describe its cut,
//!   has no counterpart: a [`Cope`] is built from its fits);
//! - `a_mate_axis_a_hair_off_unit_length_is_rescaled_before_the_cut`: [`a_nearly_parallel_mate_cuts_at_its_exact_depth`]
//!   (axes are unit by type; the case's near-parallel depth is kept);
//! - `end_cuts_cross_when_they_meet_within_the_clearance`: [`end_cuts_cross_when_they_meet_within_the_clearance`].
//!
//! Bodies are judged by volume: the stock removed is `∫∫ s(p) dA` over the section, `s` the
//! closed-form root, integrated here by quadrature (Simpson across the wall, the periodic
//! trapezoid round it).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_frames::cope::Quantity;
use scx_frames::{
    CopeError, End, Ends, FramesError, Mate, Member, Terminal, Tube, Turn, Which, cope, ends_cross,
    fit, member,
};
use scx_make::{Path, Piece};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const NONE: Ends<f64> = Ends {
    start: 0.0,
    end: 0.0,
};

fn res() -> Resolution {
    Document::default().resolution()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

/// A round section of outside radius `r`, hollow to `r - wall` when `wall > 0`.
fn round(r: f64, wall: f64) -> Region {
    let o = Point2::new(0.0, 0.0);
    let holes = if wall > 0.0 {
        vec![vec![Segment::circle(o, r - wall, Sense::Reversed)]]
    } else {
        Vec::new()
    };
    Region::new(vec![Segment::circle(o, r, Sense::Forward)], holes, res()).unwrap()
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

fn laid(pieces: &[Piece], section: Region, ends: Ends<End>) -> Result<Member, FramesError> {
    Member::new(Path::new(pieces, res()).unwrap(), section, Turn::NONE, ends)
}

fn square() -> Ends<End> {
    Ends {
        start: End::Square,
        end: End::Square,
    }
}

/// The pin's tube: the start of a straight 200 mm tube of radius 20 along +X from the origin,
/// its section's x = +Y.
fn start_tube() -> Tube {
    let m = laid(
        &[line(p3(0.0, 0.0, 0.0), p3(200.0, 0.0, 0.0))],
        round(20.0, 0.0),
        square(),
    )
    .unwrap();
    Tube::of(&m, Which::Start).unwrap()
}

/// The pin's mate: along +Y through the origin, 300 long from y = -150.
fn mate(radius: f64) -> Mate {
    Mate::new(p3(0.0, -150.0, 0.0), UnitVec3::Y, radius, 300.0, NONE).unwrap()
}

/// A mate of `radius` through the origin along `axis`, 300 long, centred there.
fn mate_along(axis: UnitVec3, radius: f64) -> Mate {
    Mate::new(
        Point3::ORIGIN - axis.as_vec() * 150.0,
        axis,
        radius,
        300.0,
        NONE,
    )
    .unwrap()
}

#[test]
fn a_path_end_turns_its_section_round_into_the_stock() {
    let m = laid(
        &[line(p3(-5.0, 0.0, 0.0), p3(5.0, 0.0, 0.0))],
        round(1.0, 0.0),
        square(),
    )
    .unwrap();
    let t = Terminal::of(&m, Which::End).unwrap();
    let f = t.frame();
    assert_eq!(f.origin(), p3(5.0, 0.0, 0.0));
    assert!((f.z().as_vec() - (-Vec3::X)).length() < 1e-15);
    assert!((f.x().as_vec() - Vec3::Y).length() < 1e-15);
    assert!((f.y().as_vec() - (-Vec3::Z)).length() < 1e-15);
    assert_eq!(t.length(), 10.0);
    let s = Terminal::of(&m, Which::Start).unwrap();
    assert!((s.frame().z().as_vec() - Vec3::X).length() < 1e-15);
    assert!((s.frame().y().as_vec() - Vec3::Z).length() < 1e-15);
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            Terminal::new(*f, bad),
            Err(CopeError::Range {
                what: Quantity::Straight,
                ..
            })
        ));
    }
}

#[test]
fn a_square_mate_reaches_its_radius_in_and_spans_the_tube_along_itself() {
    // c = 0, sine = 1: depth = R; along = 150, so the joint spans 150 -/+ r on the mate.
    let f = fit(&start_tube(), &mate(30.0), 0).unwrap();
    assert_eq!(f.origin, p3(0.0, -150.0, 0.0));
    assert_eq!((f.depth, f.cosine, f.sine), (30.0, 0.0, 1.0));
    let coped = |start: f64| {
        Mate::new(
            p3(0.0, -150.0, 0.0),
            UnitVec3::Y,
            30.0,
            300.0,
            Ends { start, end: 0.0 },
        )
        .unwrap()
    };
    assert_eq!(
        fit(&start_tube(), &coped(130.0), 3),
        Err(CopeError::MateCope { mate: 3 })
    );
    assert!(fit(&start_tube(), &coped(129.0), 0).is_ok());
}

#[test]
fn refusals_carry_what_failed() {
    let tube = start_tube();
    let off = Mate::new(p3(20.0, -150.0, 0.0), UnitVec3::Y, 30.0, 300.0, NONE).unwrap();
    assert_eq!(
        fit(&tube, &off, 0),
        Err(CopeError::OffAxis {
            mate: 0,
            distance: 20.0
        })
    );
    assert_eq!(
        fit(&tube, &mate(15.0), 1),
        Err(CopeError::Smaller {
            mate: 1,
            mate_radius: 15.0,
            tube_radius: 20.0
        })
    );
    let along = Mate::new(p3(-150.0, 0.0, 0.0), UnitVec3::X, 30.0, 300.0, NONE).unwrap();
    assert_eq!(
        fit(&tube, &along, 2),
        Err(CopeError::Parallel { mate: 2, sine: 0.0 })
    );
    // Another piece of the tube in the mate's way.
    let others = vec![
        Extent3d::spanning(p3(0.0, 100.0, 0.0), p3(10.0, 100.0, 0.0))
            .unwrap()
            .expanded(20.0)
            .unwrap(),
    ];
    let boxed = Tube::new(*tube.end(), 20.0, others, res()).unwrap();
    assert_eq!(
        fit(&boxed, &mate(30.0), 0),
        Err(CopeError::MeetsOther { mate: 0 })
    );
    // The same from a member: a bend after a 60 mm straight, inside the mate's reach.
    let bent = laid(
        &[
            line(p3(0.0, 0.0, 0.0), p3(60.0, 0.0, 0.0)),
            Piece::Arc {
                centre: p3(60.0, 50.0, 0.0),
                axis: UnitVec3::Z,
                start: p3(60.0, 0.0, 0.0),
                angle: FRAC_PI_2,
            },
        ],
        round(20.0, 0.0),
        Ends {
            start: End::Cope(vec![mate(30.0)]),
            end: End::Square,
        },
    );
    assert_eq!(
        bent,
        Err(FramesError::Cope {
            end: Which::Start,
            cause: CopeError::MeetsOther { mate: 0 }
        })
    );
    // A mate ending inside the joint, a cut past the straight, no mates, a square section.
    let short = Mate::new(p3(0.0, -10.0, 0.0), UnitVec3::Y, 30.0, 300.0, NONE).unwrap();
    assert_eq!(fit(&tube, &short, 0), Err(CopeError::MateEnd { mate: 0 }));
    let stub = laid(
        &[line(p3(0.0, 0.0, 0.0), p3(25.0, 0.0, 0.0))],
        round(20.0, 0.0),
        square(),
    )
    .unwrap();
    assert_eq!(
        fit(&Tube::of(&stub, Which::Start).unwrap(), &mate(30.0), 0),
        Err(CopeError::PastTerminal {
            mate: 0,
            depth: 30.0,
            length: 25.0
        })
    );
    assert_eq!(cope(&tube, &[]), Err(CopeError::NoMates));
    let bar = Region::new(
        vec![
            Segment::line(Point2::new(-1.0, -1.0), Point2::new(1.0, -1.0)),
            Segment::line(Point2::new(1.0, -1.0), Point2::new(1.0, 1.0)),
            Segment::line(Point2::new(1.0, 1.0), Point2::new(-1.0, 1.0)),
            Segment::line(Point2::new(-1.0, 1.0), Point2::new(-1.0, -1.0)),
        ],
        Vec::new(),
        res(),
    )
    .unwrap();
    assert_eq!(
        laid(
            &[line(p3(0.0, 0.0, 0.0), p3(200.0, 0.0, 0.0))],
            bar,
            Ends {
                start: End::Cope(vec![mate(30.0)]),
                end: End::Square
            }
        ),
        Err(FramesError::Cope {
            end: Which::Start,
            cause: CopeError::NotRound
        })
    );
    for (r, l, c) in [(f64::NAN, 1.0, 0.0), (1.0, 0.0, 0.0), (1.0, 2.0, 3.0)] {
        assert!(
            Mate::new(
                Point3::ORIGIN,
                UnitVec3::Y,
                r,
                l,
                Ends { start: c, end: 0.0 }
            )
            .is_err()
        );
    }
}

#[test]
fn equal_square_tubes_unwrap_to_r_times_abs_cos() {
    // R = r, c = 0: the station is |w| = r |cos θ|, and L = r. With tolerance 0.05 the step is
    // 2 * 0.05 / 20 and n = ceil(2π / 0.005) = 1257.
    let c = cope(&start_tube(), &[mate(20.0)]).unwrap();
    let t = c.template(0.0).unwrap();
    assert_eq!(t.segments(0.05), Ok(1257));
    let pts = t
        .polyline(0.05, &mut Budget::new(65_536), &Stop::new())
        .unwrap();
    assert_eq!(pts.len(), 1258);
    for (i, p) in pts.iter().enumerate() {
        let theta = TAU * (i % 1257) as f64 / 1257.0;
        assert!(
            (p[1] - 20.0 * fmath::cos(theta).abs()).abs() < 1e-12,
            "{i}: {p:?}"
        );
        assert!((p[0] - 40.0 * PI * i as f64 / 1257.0).abs() < 1e-9);
    }
    assert!((t.circumference() - 40.0 * PI).abs() < 1e-12);
    assert_eq!(t.diameter(), 40.0);
    assert!((t.seam_direction() - Vec3::Y).length() < 1e-15);
    // Every segment is within the tolerance of the cut: the worst of four points inside each.
    let mut worst = 0.0_f64;
    for w in pts.windows(2) {
        for k in 1..4 {
            let f = f64::from(k) / 4.0;
            let u = w[0][0] + f * (w[1][0] - w[0][0]);
            let drawn = w[0][1] + f * (w[1][1] - w[0][1]);
            worst = worst.max((drawn - t.station(u)).abs());
        }
    }
    assert!(worst <= 0.05, "{worst}");
}

#[test]
fn a_tight_tolerance_or_a_cancel_refuses_the_template() {
    let c = cope(&start_tube(), &[mate(20.0)]).unwrap();
    let t = c.template(0.0).unwrap();
    assert!(matches!(
        t.polyline(1e-6, &mut Budget::new(65_536), &Stop::new()),
        Err(CopeError::Exhausted(_))
    ));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        t.polyline(0.05, &mut Budget::new(65_536), &stop),
        Err(CopeError::Stopped(_))
    ));
    for bad in [0.0, -1.0, f64::NAN] {
        assert!(matches!(
            t.segments(bad),
            Err(CopeError::Range {
                what: Quantity::Tolerance,
                ..
            })
        ));
    }
    assert!(c.template(f64::NAN).is_err());
}

#[test]
fn a_nearly_parallel_mate_cuts_at_its_exact_depth() {
    // Equal radii 0.005, the mate at sine ~0.0014: depth (R + c r) / σ = r (1 + c) / σ.
    let axis = unit(0.999_999_01, 0.0014, 0.0);
    let m = Mate::new(Point3::ORIGIN - axis.as_vec(), axis, 0.005, 20.0, NONE).unwrap();
    let (c, s) = (axis.as_vec().x, axis.as_vec().y);
    let exact = 0.005 * (1.0 + c) / s;
    assert!((exact - 7.142_853_57).abs() < 1e-7, "{exact}");
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let tube = |l: f64| Tube::new(Terminal::new(frame, l).unwrap(), 0.005, Vec::new(), res());
    assert!(matches!(
        fit(&tube(7.12).unwrap(), &m, 0),
        Err(CopeError::PastTerminal { .. })
    ));
    let f = fit(&tube(7.2).unwrap(), &m, 0).unwrap();
    assert!((f.depth - exact).abs() < 1e-12 * exact, "{}", f.depth);
    // The seam at radial +Y (the end's x): the station there is the depth itself.
    let cope = cope(&tube(7.2).unwrap(), &[m]).unwrap();
    let t = cope.template(0.0).unwrap();
    assert!((t.station(0.0) - exact).abs() < 1e-12 * exact);
    assert!((t.diameter() - 0.01).abs() < 1e-15);
}

#[test]
fn end_cuts_cross_when_they_meet_within_the_clearance() {
    let clear = res().zone().mm();
    let e = |start: f64, end: f64| Ends { start, end };
    assert!(!ends_cross(e(30.0, 40.0), 100.0, clear));
    assert!(ends_cross(e(50.0, 50.0), 100.0, clear));
    assert!(ends_cross(e(50.0, 50.0 - clear / 2.0), 100.0, clear));
    assert!(ends_cross(e(60.0, 50.0), 100.0, clear));
    assert!(ends_cross(e(f64::NAN, 0.0), 100.0, clear));
    assert!(ends_cross(e(0.0, 0.0), f64::INFINITY, clear));
}

/// Perpendicular equal tubes: the cut lies in the two planes at 45° (`x = |y|` here), on both
/// cylinders.
#[test]
fn equal_square_tubes_cut_in_the_two_planes_at_45_degrees() {
    let c = cope(&start_tube(), &[mate(20.0)]).unwrap();
    for i in 0..720 {
        let theta = TAU * f64::from(i) / 720.0;
        let p = c.point(theta);
        assert!((p.x - p.y.abs()).abs() < 1e-12, "{theta}: {p:?}");
        assert!((fmath::hypot(p.y, p.z) - 20.0).abs() < 1e-12);
        assert!((fmath::hypot(p.x, p.z) - 20.0).abs() < 1e-12);
    }
}

/// The distance of `p` from the line through `o` along `m`.
fn off_line(p: Point3, o: Point3, m: UnitVec3) -> f64 {
    let d = p - o;
    (d - m.as_vec() * d.dot(m.as_vec())).length()
}

/// Two slanted mates of different sizes: every cut point lies on the cylinder of the mate
/// that cuts deepest there and inside or on no other; the station is Lipschitz within
/// `Cope::slope`.
#[test]
fn every_cut_point_lies_on_the_deepest_mate_and_the_slope_is_bounded() {
    let mates = [
        mate_along(unit(0.4, 1.0, 0.0), 26.0),
        mate_along(unit(-0.3, 0.2, 1.0), 31.0),
    ];
    let c = cope(&start_tube(), &mates).unwrap();
    let fits = c.fits();
    let n = 20_000;
    let mut last = c.station(0.0);
    let mut steepest = 0.0_f64;
    for i in 1..=n {
        let theta = TAU * f64::from(i) / f64::from(n);
        let p = c.point(theta);
        assert!((fmath::hypot(p.y, p.z) - 20.0).abs() < 1e-11);
        let gaps: Vec<f64> = fits
            .iter()
            .map(|f| off_line(p, f.origin, f.axis) - f.radius)
            .collect();
        // On one cylinder, outside (or on) the other.
        assert!(gaps.iter().any(|g| g.abs() < 1e-9), "{theta}: {gaps:?}");
        assert!(gaps.iter().all(|g| *g > -1e-9), "{theta}: {gaps:?}");
        let s = c.station(theta);
        steepest = steepest.max((s - last).abs() / (TAU / f64::from(n)));
        last = s;
        assert!(s <= c.depth() + 1e-12);
    }
    assert!(steepest <= c.slope(), "{steepest} vs {}", c.slope());
    // The bound is not loose by more than a few times on this case.
    assert!(steepest > 0.2 * c.slope(), "{steepest} vs {}", c.slope());
}

// ---- bodies ----

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The stock a cope removes from a section of radii `ri..r` (frame axis `a`, section axes `x`,
/// `y`) by mates `(axis, radius)` through the end: `∫∫ max s(p) ρ dρ dθ`, with
/// `s = (c w + sqrt(w² + (1 - c²)(R² - ρ²))) / (1 - c²)`.
fn removed(frame: &Frame, ri: f64, r: f64, mates: &[(UnitVec3, f64)]) -> f64 {
    let (a, x, y) = (frame.z().as_vec(), frame.x().as_vec(), frame.y().as_vec());
    let (nr, nt) = (200, 2048);
    let h = (r - ri) / f64::from(nr);
    let mut total = 0.0;
    for i in 0..=nr {
        let rho = ri + h * f64::from(i);
        let simpson = if i == 0 || i == nr {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        let mut ring = 0.0;
        for j in 0..nt {
            let th = TAU * f64::from(j) / f64::from(nt);
            let p = (x * fmath::cos(th) + y * fmath::sin(th)) * rho;
            let s = mates
                .iter()
                .map(|(m, big)| {
                    let m = m.as_vec();
                    let c = a.dot(m);
                    let k = 1.0 - c * c;
                    let w = p.dot(m);
                    (c * w + (w * w + k * (big * big - rho * rho)).max(0.0).sqrt()) / k
                })
                .fold(f64::NEG_INFINITY, f64::max);
            ring += s;
        }
        total += simpson * ring * TAU / f64::from(nt) * rho;
    }
    total * h / 3.0
}

fn coped_tube(wall: f64, ends: Ends<End>) -> Member {
    laid(
        &[line(p3(0.0, 0.0, 0.0), p3(200.0, 0.0, 0.0))],
        round(20.0, wall),
        ends,
    )
    .unwrap()
}

/// Makes `m`, runs the contract, and checks each coped end's faces lie on its mates.
fn made(m: &Member) -> Brep {
    with_cx(|cx| {
        let framed = member(m, cx).unwrap();
        scx_check::contract(&framed.done.body, cx, Contacts::Refused).unwrap();
        for which in [Which::Start, Which::End] {
            if let Some(c) = m.cope(which) {
                let faces = framed.ends.get(which);
                assert!(!faces.is_empty(), "{which:?}");
                for &f in faces {
                    let face = framed.done.body.face(f).unwrap();
                    let Surface::Cylinder(cyl) = face.surface() else {
                        panic!("{which:?}: {:?}", face.surface())
                    };
                    let r = cyl.radius().mm();
                    assert!(c.fits().iter().any(|f| (f.radius - r).abs() < 1e-9));
                }
            }
        }
        framed.done.body
    })
}

fn assert_rel(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want,
        "{what}: {got} vs {want} ({:e})",
        (got - want) / want
    );
}

#[test]
fn a_coped_tube_loses_the_stock_inside_its_mate() {
    let cases: [(f64, f64, UnitVec3, f64); 4] = [
        // wall, mate radius, mate axis, quadrature tolerance
        (2.0, 30.0, UnitVec3::Y, 1e-9),
        (0.0, 30.0, unit(fmath::sin(0.5), fmath::cos(0.5), 0.0), 1e-9),
        (2.0, 25.0, unit(fmath::sin(0.3), fmath::cos(0.3), 0.0), 1e-9),
        // Equal tubes: the integrand has square-root corners where the cut meets the end.
        (2.0, 20.0, UnitVec3::Y, 1e-6),
    ];
    for (wall, big, axis, tol) in cases {
        let ends = Ends {
            start: End::Cope(vec![mate_along(axis, big)]),
            end: End::Square,
        };
        let m = coped_tube(wall, ends);
        let ri = if wall > 0.0 { 20.0 - wall } else { 0.0 };
        let full = PI * (400.0 - ri * ri) * 200.0;
        let frame = *m.cope(Which::Start).unwrap().tube().end().frame();
        let want = full - removed(&frame, ri, 20.0, &[(axis, big)]);
        assert_rel(volume(&made(&m)), want, tol, &format!("{wall} {big}"));
    }
}

#[test]
fn both_ends_coped_or_a_cope_and_a_mitre_are_one_boolean() {
    // Both ends: the end's mate along Y through (200, 0, 0); the same removal, mirrored.
    let at_end = Mate::new(p3(200.0, -150.0, 0.0), UnitVec3::Y, 30.0, 300.0, NONE).unwrap();
    let both = coped_tube(
        2.0,
        Ends {
            start: End::Cope(vec![mate(30.0)]),
            end: End::Cope(vec![at_end]),
        },
    );
    let frame = *both.cope(Which::Start).unwrap().tube().end().frame();
    let one = removed(&frame, 18.0, 20.0, &[(UnitVec3::Y, 30.0)]);
    let full = PI * (400.0 - 324.0) * 200.0;
    assert_rel(volume(&made(&both)), full - 2.0 * one, 1e-9, "both");
    // A cope at the start and a square plane moved in by 10 at the end.
    let planed = coped_tube(
        2.0,
        Ends {
            start: End::Cope(vec![mate(30.0)]),
            end: End::Plane(scx_frames::Cut {
                at: p3(190.0, 0.0, 0.0),
                normal: UnitVec3::X,
            }),
        },
    );
    let want = PI * (400.0 - 324.0) * 190.0 - one;
    assert_rel(volume(&made(&planed)), want, 1e-9, "planed");
}

#[test]
fn copes_that_leave_nothing_or_reach_a_bend_are_refused() {
    // 50 long: each cut reaches 30 in, so the two cross.
    let at_end = Mate::new(p3(50.0, -150.0, 0.0), UnitVec3::Y, 30.0, 300.0, NONE).unwrap();
    let short = laid(
        &[line(p3(0.0, 0.0, 0.0), p3(50.0, 0.0, 0.0))],
        round(20.0, 2.0),
        Ends {
            start: End::Cope(vec![mate(30.0)]),
            end: End::Cope(vec![at_end]),
        },
    )
    .unwrap();
    assert_eq!(
        with_cx(|cx| member(&short, cx).map(|_| ())),
        Err(FramesError::EndsCross)
    );
    // An arc at the coped end.
    let arc_end = laid(
        &[Piece::Arc {
            centre: p3(0.0, 100.0, 0.0),
            axis: UnitVec3::Z,
            start: Point3::ORIGIN,
            angle: FRAC_PI_2,
        }],
        round(20.0, 2.0),
        Ends {
            start: End::Cope(vec![mate(30.0)]),
            end: End::Square,
        },
    );
    assert_eq!(
        arc_end,
        Err(FramesError::Cope {
            end: Which::Start,
            cause: CopeError::NotStraight
        })
    );
}
