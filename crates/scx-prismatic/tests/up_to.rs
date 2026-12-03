// Written for solidcorex. Apache-2.0.
//! `extrude_to_next` (`FE6a`) judged against closed-form volumes: a profile's area times the
//! height to the stop, a curved stop's integral, and the refusals by cause. Every expected
//! number is a formula of the sizes given. The inputs are unchanged and the result is the
//! same twice.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use scx_boolean::{BooleanOp, NoItems, boolean_all};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Span, extrude};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_prismatic::{Caused, FeatureError, Featured, UpTo, UpToCause, extrude_to_next};
use scx_testkit::bodies::made::{block, cylinder};

type Out = Result<Featured<NoItems>, FeatureError<UpToCause>>;

fn doc() -> Document {
    Document::default()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    block(
        &frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i])),
        &doc(),
    )
    .unwrap()
    .body
}

fn polygon(c: &[(f64, f64)]) -> Vec<Segment> {
    (0..c.len())
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % c.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect()
}

fn rect(w: f64, h: f64) -> Region {
    let (a, b) = (0.5 * w, 0.5 * h);
    Region::new(
        polygon(&[(-a, -b), (a, -b), (a, b), (-a, b)]),
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

/// The profile's plane: z = 10, centred on (5, 5), running up.
fn plane() -> Frame {
    frame([5.0, 5.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(m.error.volume <= 1e-9 * m.volume.abs());
    m.volume
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn go_with(profile: &Region, reach: f64, stops: &[&Brep]) -> Out {
    let up = UpTo {
        profile,
        plane: plane(),
        reach,
    };
    let before: Vec<Brep> = stops.iter().map(|b| (*b).clone()).collect();
    let a = run(|cx| extrude_to_next(&up, stops, cx));
    let b = run(|cx| extrude_to_next(&up, stops, cx));
    for (s, o) in stops.iter().zip(&before) {
        assert!(s.same_content(o), "stop unchanged");
    }
    match (&a, &b) {
        (Ok(a), Ok(b)) => {
            assert!(a.body.body().same_content(b.body.body()), "same twice");
            assert_eq!(a.changes, b.changes);
        }
        (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
        _ => panic!("one run failed and the other did not"),
    }
    a
}

fn go(reach: f64, stops: &[&Brep]) -> Out {
    go_with(&rect(4.0, 4.0), reach, stops)
}

fn refused(out: Out) -> UpToCause {
    match out.expect_err("refused") {
        FeatureError::Op { cause, .. } => cause,
        e => panic!("not an op failure: {e}"),
    }
}

fn vol(out: Out) -> f64 {
    volume(out.unwrap().body.body())
}

#[test]
fn the_extrusion_stops_at_a_slab_above_it() {
    let slab = cuboid([-5.0, -5.0, 30.0], [15.0, 15.0, 40.0]);
    near(vol(go(100.0, &[&slab])), 4.0 * 4.0 * 20.0, "slab");
    // The far side of the slab is never reached, whatever the reach.
    near(vol(go(1000.0, &[&slab])), 4.0 * 4.0 * 20.0, "long reach");
}

#[test]
fn the_nearest_of_several_stops_wins_in_either_order() {
    let far = cuboid([-5.0, -5.0, 30.0], [15.0, 15.0, 40.0]);
    let near_lid = cuboid([-5.0, -5.0, 18.0], [15.0, 15.0, 19.0]);
    for stops in [[&far, &near_lid], [&near_lid, &far]] {
        near(vol(go(100.0, &stops)), 4.0 * 4.0 * 8.0, "lid");
    }
}

#[test]
fn a_stop_behind_the_profile_does_not_count() {
    let far = cuboid([-5.0, -5.0, 30.0], [15.0, 15.0, 40.0]);
    let below = cuboid([-5.0, -5.0, -9.0], [15.0, 15.0, 0.0]);
    near(vol(go(100.0, &[&below, &far])), 4.0 * 4.0 * 20.0, "below");
}

#[test]
fn the_base_the_profile_sits_on_may_be_among_the_stops() {
    let base = cuboid([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let far = cuboid([-5.0, -5.0, 30.0], [15.0, 15.0, 40.0]);
    near(vol(go(100.0, &[&base, &far])), 4.0 * 4.0 * 20.0, "base");
}

#[test]
fn a_curved_stop_gives_a_curved_end() {
    // A drum of radius 8 about the line x = 5, z = 30, parallel to y: under it the height to
    // the drum at offset u from the profile's centre is 20 - sqrt(64 - u^2), so the volume
    // is 4 times the integral over u in [-2, 2].
    let drum = cylinder(
        &frame([5.0, -5.0, 30.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        Length::from_mm(8.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap()
    .body;
    let a: f64 = 2.0;
    // The integral of sqrt(64 - u^2) over [-a, a] is a sqrt(64 - a^2) + 64 asin(a / 8).
    let under = a * (64.0 - a * a).sqrt() + 64.0 * fmath::asin(a / 8.0);
    near(
        vol(go(100.0, &[&drum])),
        4.0 * (20.0 * 2.0 * a - under),
        "drum",
    );
}

#[test]
fn a_sloped_stop_gives_a_sloped_end() {
    // A slab whose underside slopes by 2 over its 10 width.
    let roof = {
        let region = Region::new(
            polygon(&[
                (0.0, 22.0 - 1.0),
                (10.0, 22.0 + 1.0),
                (10.0, 40.0),
                (0.0, 40.0),
            ]),
            Vec::new(),
            doc().resolution(),
        )
        .unwrap();
        // Local x is world x, local y world z, and the span runs along world -y.
        let f = frame([0.0, 10.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        extrude(
            &region,
            &f,
            Span::new(Length::from_mm(0.0), Length::from_mm(20.0)),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap()
        .body
    };
    // Underside z = 21 + x / 5: at x = 5 it is 22, so the column over x in [3, 7] has mean
    // height 22 - 10 = 12 above z = 10.
    near(vol(go(100.0, &[&roof])), 4.0 * 4.0 * 12.0, "roof");
}

#[test]
fn a_profile_with_an_island_extrudes_a_tube() {
    let ring = |a: f64| polygon(&[(-a, -a), (a, -a), (a, a), (-a, a)]);
    let region = Region::new(ring(4.0), vec![ring(2.0)], doc().resolution()).unwrap();
    let slab = cuboid([-9.0, -9.0, 30.0], [19.0, 19.0, 40.0]);
    near(
        vol(go_with(&region, 100.0, &[&slab])),
        (64.0 - 16.0) * 20.0,
        "tube",
    );
}

#[test]
fn the_result_joins_what_it_stops_at() {
    let base = cuboid([0.0, 0.0, 0.0], [10.0, 10.0, 10.0]);
    let lid = cuboid([-5.0, -5.0, 30.0], [15.0, 15.0, 40.0]);
    let boss = go(100.0, &[&lid]).unwrap();
    let joined =
        run(|cx| boolean_all(&base, &[boss.body.body(), &lid], BooleanOp::Union, cx).unwrap());
    near(
        volume(&joined.body),
        1000.0 + 20.0 * 20.0 * 10.0 + 4.0 * 4.0 * 20.0,
        "joined",
    );
}

#[test]
fn a_stop_that_covers_only_part_is_refused_by_cause() {
    let flat = || cuboid([-5.0, -5.0, 30.0], [15.0, 15.0, 40.0]);
    // Half the profile has a stop and half has none within reach.
    let half = cuboid([5.0, -5.0, 30.0], [15.0, 15.0, 40.0]);
    assert_eq!(refused(go(100.0, &[&half])), UpToCause::PartlyClear);
    // A stop beside the profile never meets it.
    let beside = cuboid([20.0, 20.0, 30.0], [30.0, 30.0, 40.0]);
    assert_eq!(refused(go(100.0, &[&beside])), UpToCause::NothingWithin);
    // A stop beyond the reach is not seen.
    assert_eq!(refused(go(15.0, &[&flat()])), UpToCause::NothingWithin);
    // Half the profile stops at the first body and half runs on to the second: the wall
    // beside the first body would run on past it, which is a partial shadow.
    let back = cuboid([-5.0, -5.0, 60.0], [15.0, 15.0, 70.0]);
    let e = refused(go(100.0, &[&half, &back]));
    assert!(matches!(e, UpToCause::PartialShadow(_)), "{e:?}");
    assert_eq!(e.kind(), ErrorKind::Unsupported);
}
