// Written for solidcorex. Apache-2.0.
//! `CO26` (research 74): general motions in `sweep_solid`. A path of pieces is the union of
//! what each piece sweeps; a composed motion whose factors commute is the one steady motion
//! they make; any other composed motion is refused by what its swept solid needs.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{
    Motion, Route, Steady, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, block,
    sphere, sweep_solid, sweep_solid_pieces, torus,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn boxed(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> Brep {
    let at = Frame::new(p(x[0], y[0], z[0]), Vec3::Z, Vec3::X).unwrap();
    block(
        &at,
        [mm(x[1] - x[0]), mm(y[1] - y[0]), mm(z[1] - z[0])],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn sweep(body: &Brep, motion: Motion) -> Result<Swept, SweepSolidError> {
    with_cx(|cx| sweep_solid(body, &motion, cx))
}

fn pieces(body: &Brep, path: &[Motion]) -> Result<Swept, SweepSolidError> {
    with_cx(|cx| sweep_solid_pieces(body, path, cx))
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs(),
        "volume {got}, closed form {want}"
    );
}

fn turn_z(origin: Point3, angle: f64) -> Steady {
    Steady::Turn {
        origin,
        axis: Vec3::Z,
        angle,
    }
}

#[test]
fn a_box_slid_along_then_across_fills_the_l_of_its_two_slides() {
    // The box 10 x 6 x 4 slid 8 along x fills 18 x 6 x 4 = 432; from there, slid 5 along y,
    // it fills 10 x 11 x 4 = 440; the two share 10 x 6 x 4 = 240. The union is 632.
    let body = boxed([0.0, 10.0], [0.0, 6.0], [0.0, 4.0]);
    let s = pieces(
        &body,
        &[
            Motion::Translate(v(8.0, 0.0, 0.0)),
            Motion::Translate(v(0.0, 5.0, 0.0)),
        ],
    )
    .unwrap();
    assert_eq!(s.route, Route::Pieces);
    close(volume(&s.body), 632.0);
}

#[test]
fn a_path_of_one_piece_is_that_piece() {
    let body = boxed([0.0, 10.0], [0.0, 6.0], [0.0, 4.0]);
    let s = pieces(&body, &[Motion::Translate(v(8.0, 5.0, 3.0))]).unwrap();
    // V + sum over leading faces of A (v . n): 240 + 24 * 8 + 40 * 5 + 60 * 3.
    close(volume(&s.body), 812.0);
}

#[test]
fn a_box_lifted_then_turned_starts_its_turn_where_the_lift_left_it() {
    // The unit cube at x 2..3 lifted 2 along z fills the bar z 0..3 (volume 3); from z 2..3 it
    // is turned a quarter about z, which sweeps what the same turn sweeps from z 0..1, lifted.
    // The two share only the cube at z 2..3.
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let turn = Motion::Turn {
        origin: p(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: core::f64::consts::FRAC_PI_2,
    };
    let path = pieces(&body, &[Motion::Translate(v(0.0, 0.0, 2.0)), turn]).unwrap();
    assert_eq!(path.route, Route::Pieces);
    let turned = sweep(&body, turn).unwrap();
    close(volume(&path.body), 3.0 + volume(&turned.body) - 1.0);
}

#[test]
fn an_empty_path_is_refused() {
    let body = boxed([0.0, 1.0], [0.0, 1.0], [0.0, 1.0]);
    assert_eq!(
        pieces(&body, &[]).unwrap_err(),
        SweepSolidError::Refused(SweepSolidRefusal::NoPieces)
    );
}

#[test]
fn a_screw_then_a_slide_is_the_union_of_their_pieces() {
    // `square-thread-with-a-run-out`: the bbench bar screwed 990 degrees up the rod at pitch 6,
    // then slid 3 out along -x. The screw piece alone is the pin's swept volume
    // (6149.292459510867); the bar ends at x in -8..8, y in -12..-4, z in 15.5..17.5, so the
    // slide piece is the box x in -11..8 (304). Their common part is 293.32541 (scx's
    // intersection; a quadrature of the screw's reach over that box gives 293.326 +- 0.004).
    // The pin's own union of the two pieces refuses (LoopLeftOpen); its path takes no screw.
    let bar = boxed([4.0, 12.0], [-8.0, 8.0], [-1.0, 1.0]);
    let screw = Motion::Screw {
        origin: p(0.0, 0.0, 0.0),
        axis: Vec3::Z,
        angle: 990f64.to_radians(),
        pitch: 6.0,
    };
    let s = pieces(&bar, &[screw, Motion::Translate(v(-3.0, 0.0, 0.0))]).unwrap();
    assert_eq!(s.route, Route::Pieces);
    let truth = 6_149.292_459_510_867 + 304.0 - 293.325_41;
    let vol = volume(&s.body);
    assert!((vol - truth).abs() <= 1e-6 * truth, "{vol} against {truth}");
}

#[test]
fn two_slides_together_are_the_slide_by_their_sum() {
    let body = boxed([0.0, 10.0], [0.0, 6.0], [0.0, 4.0]);
    let s = sweep(
        &body,
        Motion::Composed {
            first: Steady::Slide(v(8.0, 0.0, 0.0)),
            then: Steady::Slide(v(0.0, 5.0, 3.0)),
        },
    )
    .unwrap();
    assert_eq!(s.route, Route::Planar);
    close(volume(&s.body), 812.0);
}

#[test]
fn two_turns_about_one_line_are_the_turn_by_their_sum() {
    let body = boxed([2.0, 3.0], [0.0, 1.0], [0.0, 1.0]);
    let whole = sweep(
        &body,
        Motion::Turn {
            origin: p(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            angle: 0.75,
        },
    )
    .unwrap();
    // The second axis is the same line, given by another point and the opposite direction.
    let composed = sweep(
        &body,
        Motion::Composed {
            first: turn_z(p(0.0, 0.0, 0.0), 1.0),
            then: Steady::Turn {
                origin: p(0.0, 0.0, 7.0),
                axis: -Vec3::Z,
                angle: 0.25,
            },
        },
    )
    .unwrap();
    assert_eq!(composed.route, whole.route);
    close(volume(&composed.body), volume(&whole.body));
}

#[test]
fn a_turn_with_a_slide_along_its_axis_is_the_screw() {
    // The bbench square bar: a whole turn with a rise of 6 along the axis, whichever factor
    // comes first, is the screw of pitch 6 by a whole turn.
    let bar = boxed([4.0, 12.0], [-8.0, 8.0], [-1.0, 1.0]);
    let turn = turn_z(p(0.0, 0.0, 0.0), TAU);
    let rise = Steady::Slide(v(0.0, 0.0, 6.0));
    let screw = sweep(
        &bar,
        Motion::Screw {
            origin: p(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            angle: TAU,
            pitch: 6.0,
        },
    )
    .unwrap();
    for (first, then) in [(turn, rise), (rise, turn)] {
        let s = sweep(&bar, Motion::Composed { first, then }).unwrap();
        assert_eq!(s.route, screw.route);
        close(volume(&s.body), volume(&screw.body));
    }
}

#[test]
fn a_ball_turned_while_slid_is_refused_as_a_pipe() {
    // `ball-turned-while-slid`: the ball r 1 at (5, 0, 0) turned half a turn about z while slid
    // 25 along x. Its centre runs a curtate trochoid; the tube about it is the swept solid.
    let at = Frame::new(p(5.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&at, mm(1.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let face = ball.faces().next().unwrap().id();
    let e = sweep(
        &ball,
        Motion::Composed {
            first: turn_z(p(0.0, 0.0, 0.0), PI),
            then: Steady::Slide(v(25.0, 0.0, 0.0)),
        },
    )
    .unwrap_err();
    assert_eq!(
        e,
        SweepSolidError::Unsupported(SweepSolidUnsupported::Pipe { face })
    );
    assert_eq!(e.name(), "sweep_solid_pipe");
}

#[test]
fn a_square_on_a_planet_carrier_is_refused_as_a_planar_motion() {
    // `square-on-a-planet-carrier`: the bar turned by -3t about its own centre (5, 0), then
    // carried by t about z, t over a whole turn.
    let bar = boxed([4.0, 6.0], [-1.0, 1.0], [0.0, 2.0]);
    let e = sweep(
        &bar,
        Motion::Composed {
            first: turn_z(p(5.0, 0.0, 0.0), -3.0 * TAU),
            then: turn_z(p(0.0, 0.0, 0.0), TAU),
        },
    )
    .unwrap_err();
    assert_eq!(
        e,
        SweepSolidError::Unsupported(SweepSolidUnsupported::Planar)
    );
    assert_eq!(e.name(), "sweep_solid_planar_motion");
}

#[test]
fn a_torus_tumbled_about_skew_axes_is_refused_as_a_spatial_motion() {
    // `tumbling-torus-half-turn`'s two axes: A along z through (2, 0, 0), B through
    // (0, h cos 30, h sin 30) along (cos 20, sin 20 cos 30, sin 20 sin 30).
    let at = Frame::new(p(3.0, 0.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    let ring = torus(&at, mm(1.0), mm(0.16), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let (l, a, h) = (30f64.to_radians(), 20f64.to_radians(), FRAC_1_SQRT_2);
    let e = sweep(
        &ring,
        Motion::Composed {
            first: turn_z(p(2.0, 0.0, 0.0), 0.375 * PI),
            then: Steady::Turn {
                origin: p(0.0, h * cos(l), h * sin(l)),
                axis: v(cos(a), sin(a) * cos(l), sin(a) * sin(l)),
                angle: -PI,
            },
        },
    )
    .unwrap_err();
    assert_eq!(e.name(), "sweep_solid_spatial_motion");
}

#[test]
fn a_composed_factor_not_finite_or_without_an_axis_is_refused() {
    let body = boxed([0.0, 1.0], [0.0, 1.0], [0.0, 1.0]);
    for bad in [
        Steady::Slide(v(f64::NAN, 0.0, 0.0)),
        Steady::Turn {
            origin: p(0.0, 0.0, 0.0),
            axis: v(0.0, 0.0, 0.0),
            angle: 1.0,
        },
        Steady::Screw {
            origin: p(0.0, 0.0, 0.0),
            axis: Vec3::Z,
            angle: 0.0,
            pitch: 1.0,
        },
    ] {
        let e = sweep(
            &body,
            Motion::Composed {
                first: bad,
                then: Steady::Slide(v(1.0, 0.0, 0.0)),
            },
        )
        .unwrap_err();
        assert_eq!(e, SweepSolidError::Refused(SweepSolidRefusal::Composed));
    }
}

/// The bull-nose mill of brep-bench `swept/bull-nose-along-line-arc-line`: radius 2, corner
/// radius 0.5, flat end at z = -1.5, top at z = 5, turned about the z axis.
fn bull_nose() -> Brep {
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    let q = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(q(0.0, -1.5), q(1.5, -1.5)),
        Segment::arc(q(1.5, -1.0), q(1.5, -1.5), q(2.0, -1.0), Sense::Forward),
        Segment::line(q(2.0, -1.0), q(2.0, 5.0)),
        Segment::line(q(2.0, 5.0), q(0.0, 5.0)),
        Segment::line(q(0.0, 5.0), q(0.0, -1.5)),
    ];
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    let f = Frame::new(p(0.0, 0.0, 0.0), v(0.0, -1.0, 0.0), Vec3::X).unwrap();
    scx_make::revolve(
        &region,
        &f,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// brep-bench `swept/bull-nose-along-line-arc-line` (PF1571): the bull-nose slid 20 along x,
/// round a quarter turn of radius 10 and 20 along y, the path's pieces joining tangent. Its
/// swept solid is the union of the pieces' sweeps, whose walls meet along the corner's
/// meridians where the pieces join (a cylinder on a tangent of a torus's centre circle, two
/// tori whose centre circles touch: scx-ssi `bend`). The tool is convex and the path bends
/// wider than the tool, so each level's section is the path's offset band by the tool's
/// radius there: `V = 2 L A + V_tool` (`L` the path's length, `A` the profile's area), and
/// the block less it is the case's truth, 24653.516723445 (the same formula below z = 0).
#[test]
fn a_bull_nose_along_a_line_an_arc_and_a_line_fills_its_offset_band() {
    let mill = bull_nose();
    let path = [
        Motion::Translate(v(20.0, 0.0, 0.0)),
        Motion::Turn {
            origin: p(20.0, 10.0, 0.0),
            axis: Vec3::Z,
            angle: PI / 2.0,
        },
        Motion::Translate(v(0.0, 20.0, 0.0)),
    ];
    let s = pieces(&mill, &path).unwrap();
    assert_eq!(s.route, Route::Pieces);
    let length = 40.0 + 5.0 * PI;
    let quarter = PI * 0.25 / 4.0;
    // the tool: the cylinder r 2 over z -1..5, the disc r 1.5 over -1.5..-1, and the corner's
    // quarter disc turned at its centroid 1.5 + 4 (0.5) / (3 pi)
    let corner = TAU * (1.5 + 2.0 / (3.0 * PI)) * quarter;
    let tool = PI * 4.0 * 6.0 + PI * 2.25 * 0.5 + corner;
    close(
        volume(&s.body),
        2.0 * length * (12.0 + 0.75 + quarter) + tool,
    );
    checked(&s.body);
    // the case: the block -10..40 x -10..40 x -10..0 less the swept solid
    let block = boxed([-10.0, 40.0], [-10.0, 40.0], [-10.0, 0.0]);
    let cut =
        with_cx(|cx| scx_boolean::boolean(&block, &s.body, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    let below = PI * 4.0 + PI * 2.25 * 0.5 + corner;
    close(
        volume(&cut),
        25000.0 - (2.0 * length * (2.0 + 0.75 + quarter) + below),
    );
    close(volume(&cut), 24653.516723445);
    checked(&cut);
}

/// `scx_check` at import scope: a clean solid.
fn checked(b: &Brep) {
    let d = doc();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

/// A cylinder of radius `r` and height `h` standing on `(x, y, z)` along z.
fn mill(at: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(p(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    scx_make::cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// `stock` less `tool`.
fn cut(stock: &Brep, tool: &Brep) -> Brep {
    with_cx(|cx| scx_boolean::boolean(stock, tool, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The pin's `an_end_mill_taken_round_a_rounded_corner` (`swept_volume_along`, its
/// `PathPiece::Arc` slid round an arc without turning): a flat end mill slid round a rounded
/// corner path (two sides and two quarter arcs) in a plate. The pin's arc of a body of
/// revolution about a line along the arc's axis is its turn about the arc's centre
/// (`slides_round_as_turned`): the two differ by a turn about the body's own line, which
/// leaves it where it is. So here the arcs are [`Motion::Turn`] pieces. The groove is 6 wide
/// and 3 deep along the centre line (40 straight, 2 (pi/2) 10 round) with half a disc at each
/// end, closed form `60 60 15 - 3 (6 (40 + 10 pi) + 9 pi)`.
#[test]
fn an_end_mill_taken_round_a_rounded_corner() {
    let plate = boxed([0.0, 60.0], [0.0, 60.0], [-15.0, 0.0]);
    let tool = mill([20.0, 10.0, -3.0], 3.0, 20.0);
    let arc = |c: [f64; 2]| Motion::Turn {
        origin: p(c[0], c[1], 0.0),
        axis: Vec3::Z,
        angle: PI / 2.0,
    };
    let path = [
        Motion::Translate(v(20.0, 0.0, 0.0)),
        arc([40.0, 20.0]),
        Motion::Translate(v(0.0, 20.0, 0.0)),
        arc([40.0, 40.0]),
    ];
    let s = pieces(&tool, &path).unwrap();
    assert_eq!(s.route, Route::Pieces);
    let groove = cut(&plate, &s.body);
    let want = 60.0 * 60.0 * 15.0 - 3.0 * (6.0 * (40.0 + 10.0 * PI) + 9.0 * PI);
    close(volume(&groove), want);
    checked(&groove);
}

/// The pin's `a_flat_end_mill_profile` (brep-bench `cnc/flat-end-mill-profile`): a flat end
/// mill of radius 3 round a cross's outline, its corners rounded to 6 (left turns about +z,
/// right about -z), at three depths, plunged first and lifted last. The pin's volume,
/// 147468.74388142145, is `120 90 15 - 2 r d L` summed over the three depths' laps and the
/// plunge (`L` the centre line's length).
#[test]
fn a_flat_end_mill_profile() {
    let plate = boxed([0.0, 120.0], [0.0, 90.0], [-15.0, 0.0]);
    let tool = mill([60.0, 10.0, 5.0], 3.0, 20.0);
    let cross: [[f64; 2]; 12] = [
        [45.0, 10.0],
        [75.0, 10.0],
        [75.0, 30.0],
        [100.0, 30.0],
        [100.0, 60.0],
        [75.0, 60.0],
        [75.0, 80.0],
        [45.0, 80.0],
        [45.0, 60.0],
        [20.0, 60.0],
        [20.0, 30.0],
        [45.0, 30.0],
    ];
    let step = |a: f64, b: f64| (b - a).signum() * f64::from(u8::from(a != b));
    let mut lap = Vec::new();
    let mut at = [60.0, 10.0];
    let n = cross.len();
    for k in 1..=n {
        let (a, w, b) = (cross[k - 1], cross[k % n], cross[(k + 1) % n]);
        let d_in = [step(a[0], w[0]), step(a[1], w[1])];
        let d_out = [step(w[0], b[0]), step(w[1], b[1])];
        let t1 = [w[0] - 6.0 * d_in[0], w[1] - 6.0 * d_in[1]];
        lap.push(Motion::Translate(v(t1[0] - at[0], t1[1] - at[1], 0.0)));
        let left = d_in[0] * d_out[1] - d_in[1] * d_out[0] > 0.0;
        let nrm = if left {
            [-d_in[1], d_in[0]]
        } else {
            [d_in[1], -d_in[0]]
        };
        lap.push(Motion::Turn {
            origin: p(t1[0] + 6.0 * nrm[0], t1[1] + 6.0 * nrm[1], 0.0),
            axis: v(0.0, 0.0, if left { 1.0 } else { -1.0 }),
            angle: PI / 2.0,
        });
        at = [w[0] + 6.0 * d_out[0], w[1] + 6.0 * d_out[1]];
    }
    lap.push(Motion::Translate(v(60.0 - at[0], 10.0 - at[1], 0.0)));
    let mut path = vec![Motion::Translate(v(0.0, 0.0, -8.0))];
    for drop in [-3.0, -3.0, 0.0] {
        path.extend(lap.iter().copied());
        if drop != 0.0 {
            path.push(Motion::Translate(v(0.0, 0.0, drop)));
        }
    }
    path.push(Motion::Translate(v(0.0, 0.0, 14.0)));
    let s = pieces(&tool, &path).unwrap();
    let profiled = cut(&plate, &s.body);
    close(volume(&profiled), 147_468.743_881_421_45);
    checked(&profiled);
}
