// Written for solidcorex. Apache-2.0.
//! Chamfers by a radius (row `PF11637`): [`Size::Radius`] with [`Section::Chord`], whose edges are
//! those of the round of that radius.
//!
//! The truths have no kernel in them. Between planes of wedge `a` the chamfer stands
//! `d = r / tan(a/2)` back from the edge on both, so it takes (or adds) `d^2 sin(a) / 2` of
//! section. On a post cut by a slanted plane the wedge runs from `90 - t` to `90 + t` degrees round
//! the rim: the ball's centre runs on the ellipse in which the wall moved in by `r` and the plane
//! moved down by `r` meet, and the material taken is the integral of its height over its shadow.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, ChamferCorner, EdgeLaw, InsertError, PlanError, Size,
    blend_step, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The length of (`a`, `b`).
fn hypot(a: f64, b: f64) -> f64 {
    (a * a + b * b).sqrt()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` with a context under `proofs`.
fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let exact = RelAccuracy::new(1e-11).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, exact, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The outline `c` pulled from `z = 0` to `h`.
fn prism(c: &[[f64; 2]], h: f64) -> Brep {
    let doc = Document::default();
    let at = |i: usize| Point2::new(c[i % c.len()][0], c[i % c.len()][1]);
    let segs = (0..c.len())
        .map(|i| Segment::line(at(i), at(i + 1)))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// The box of `size` from `o` along `x`, `z cross x` and `z`.
fn boxed(o: Point3, z: Vec3, x: Vec3, size: [f64; 3]) -> Brep {
    let frame = Frame::new(o, z, x).unwrap();
    scx_make::block(
        &frame,
        size.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    within(Proofs::Prove, |cx| {
        boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
    })
}

/// The curve edges all of whose points sampled hold `keep`.
fn edges(b: &Brep, keep: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8)
                .all(|i| {
                    let s = f64::from(i) / 8.0;
                    keep(curve.point(interval.min() * (1.0 - s) + interval.max() * s))
                })
                .then_some(e.id()),
            EdgeShape::Collapsed => None,
        })
        .collect()
}

fn ask(edges: &[EdgeId], size: Size, section: Section) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    }
}

fn by_radius(edges: &[EdgeId], r: f64) -> BlendAsk {
    ask(edges, Size::Radius(mm(r)), Section::Chord)
}

fn blended(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Blended, InsertError> {
    within(proofs, |cx| {
        blend_with(b, asks, &BlendOptions::default(), cx)
    })
}

/// `got` is right: no finding of the Full check, and `want` mm^3 within `tol`.
fn holds(got: Result<Blended, InsertError>, want: f64, tol: f64, name: &str) -> Brep {
    let body = got.unwrap_or_else(|e| panic!("{name}: {e:?}")).done.body;
    let full = within(Proofs::Prove, |cx| {
        scx_check::check(&body, cx, Scope::Full).unwrap()
    });
    assert!(full.is_clean(), "{name}: {full:?}");
    let v = vol(&body);
    assert!((v - want).abs() <= tol, "{name}: {v} vs {want}");
    body
}

/// Whether `x, y` is the origin.
fn on_axis(p: Point3) -> bool {
    hypot(p.x, p.y) < 1e-7
}

/// Wedges of 20 to 160 degrees between planes, the edge standing out and in: `r / tan(a/2)` back
/// on both faces, and the body the chamfer of that equal distance gives.
#[test]
fn between_planes_it_stands_where_the_ball_touches() {
    for deg in [20.0_f64, 40.0, 60.0, 90.0, 120.0, 140.0, 160.0] {
        let a = deg.to_radians();
        let (c, s) = (20.0 * fmath::cos(a), 20.0 * fmath::sin(a));
        let out = prism(&[[0.0, 0.0], [20.0, 0.0], [20.0 + c, s], [c, s]], 30.0);
        let (x, y) = (20.0 * fmath::sin(0.5 * a), 20.0 * fmath::cos(0.5 * a));
        let notch = [
            [-25.0, -20.0],
            [25.0, -20.0],
            [25.0, y],
            [x, y],
            [0.0, 0.0],
            [-x, y],
            [-25.0, y],
        ];
        for (body, sign) in [(out, -1.0), (prism(&notch, 30.0), 1.0)] {
            let e = edges(&body, on_axis);
            assert_eq!(e.len(), 1);
            for d in [3.0, 8.0] {
                let r = d * fmath::tan(0.5 * a);
                let want = vol(&body) + sign * 15.0 * d * d * fmath::sin(a);
                for proofs in BOTH {
                    let name = format!("{deg} deg, {sign}, d {d}, {proofs:?}");
                    let got = holds(
                        blended(&body, &[by_radius(&e, r)], proofs),
                        want,
                        1e-7,
                        &name,
                    );
                    // both its long edges stand d from the edge blended
                    let rails = edges(&got, |p| (hypot(p.x, p.y) - d).abs() < 1e-7);
                    assert_eq!(rails.len(), 2, "{name}");
                    let equal = Size::Chamfer(Chamfer::Equal(mm(d)));
                    let equal = ask(&e, equal, Section::Chord);
                    holds(blended(&body, &[equal], proofs), want, 1e-7, &name);
                }
            }
        }
    }
}

/// A rhombic bar and its NURBS twin, two opposite edges chamfered: what is left between them, down
/// to a wall of a thousandth of a millimetre. At the whole side the chamfers are one plane and nothing
/// is between them; a hair short of it there is less than the resolution: both are refused. It was
/// a body of two faces back to back. So are the chamfers of the equal distance.
#[test]
fn two_chamfers_that_leave_nothing_between_them_are_refused() {
    for deg in [60.0_f64, 90.0, 130.0] {
        let a = deg.to_radians();
        let (c, s) = (20.0 * fmath::cos(a), 20.0 * fmath::sin(a));
        let plain = prism(&[[0.0, 0.0], [20.0, 0.0], [20.0 + c, s], [c, s]], 30.0);
        let twin = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
        let far = |p: Point3| hypot(p.x - 20.0 - c, p.y - s) < 1e-7;
        // the wall left is twice what each lacks of the side, times the cosine of half the angle
        let short = |wall: f64| 20.0 - 0.5 * wall / fmath::cos(0.5 * a);
        for (form, body) in [("plain", &plain), ("net", &twin)] {
            let both = edges(body, |p| on_axis(p) || far(p));
            assert_eq!(both.len(), 2);
            for (d, builds) in [
                (15.0, true),
                (short(1e-3), true),
                (short(5e-6), false),
                (20.0, false),
            ] {
                let equal = ask(&both, Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord);
                for by in [by_radius(&both, d * fmath::tan(0.5 * a)), equal] {
                    for proofs in BOTH {
                        let name = format!("{form}, {deg} deg, d {d}, {proofs:?}, {:?}", by.size);
                        let got = blended(body, core::slice::from_ref(&by), proofs);
                        if builds {
                            let left = 30.0 * (400.0 - d * d) * fmath::sin(a);
                            holds(got, left, 1e-7, &name);
                        } else {
                            let refused = matches!(got, Err(InsertError::TooLarge { .. }));
                            assert!(refused, "{name}: {:?}", got.map(|g| vol(&g.done.body)));
                        }
                    }
                }
            }
        }
    }
}

/// The volume of the post of radius 10 under `z = 30 - t y`, its rim chamfered by the radius `r`:
/// over the chamfer's shadow, between the plane's foot and the wall, the height it takes (module
/// docs). The trapezoid rule over a whole turn, Simpson's across, where the height times the
/// shadow's rate is a cubic: 720 steps reach the rounding.
fn post_under_a_plane(t: f64, r: f64) -> f64 {
    let (k, steps) = (hypot(t, 1.0), 720);
    let taken: f64 = (0..steps)
        .map(|i| {
            let (s, c) = fmath::sin_cos(2.0 * PI * f64::from(i) / f64::from(steps));
            let q = 10.0 - r;
            // the feet on the plane and on the wall: x, y, z, and their x, y rates
            let z = 30.0 - t * q * s - r * k;
            let foot = [q * c, q * s + r * t / k, z + r / k];
            let wall = [10.0 * c, 10.0 * s, z];
            let rates = [[-q * s, q * c], [-10.0 * s, 10.0 * c]];
            let across = [wall[0] - foot[0], wall[1] - foot[1]];
            let height = |u: f64| {
                let p = [0, 1, 2].map(|j| foot[j] + u * (wall[j] - foot[j]));
                let v = [0, 1].map(|j| rates[0][j] + u * (rates[1][j] - rates[0][j]));
                (30.0 - t * p[1] - p[2]) * (across[0] * v[1] - across[1] * v[0])
            };
            (height(0.0) + 4.0 * height(0.5) + height(1.0)) / 6.0
        })
        .sum::<f64>()
        * 2.0
        * PI
        / f64::from(steps);
    3000.0 * PI - taken
}

/// The post, its seam turned `seam` from `x`.
fn post(t: f64, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam);
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let doc = Document::default();
    let rod = scx_make::cylinder(&frame, mm(10.0), mm(60.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let k = hypot(t, 1.0);
    let (up, along) = (
        Vec3::new(0.0, t / k, 1.0 / k),
        Vec3::new(0.0, 1.0 / k, -t / k),
    );
    let above = Point3::new(60.0, 0.0, 30.0) + along * -60.0;
    cut(&rod, &boxed(above, up, along, [120.0, 120.0, 80.0]))
}

/// A rim whose wedge varies, wherever the wall's seam meets it: its edges are the round's (each
/// point of the one on the wall is the foot of a ball that touches the plane too, and the other way
/// round), its volume the integral's. The equal chamfer of the same size is another body.
#[test]
fn round_a_slanted_cut_its_edges_are_the_rounds() {
    for t in [0.0_f64, 0.363_970_234_266_202_4, 1.0] {
        let k = hypot(t, 1.0);
        for seam in [0.0, 1.0, 2.5] {
            let body = post(t, seam);
            let rim = edges(&body, |p| (p.z + t * p.y - 30.0).abs() < 1e-6);
            for (r, proofs) in [
                (1.0, BOTH[0]),
                (1.0, BOTH[1]),
                (3.0, BOTH[0]),
                (3.0, BOTH[1]),
            ] {
                let name = format!("t {t}, seam {seam}, r {r}, {proofs:?}");
                let want = post_under_a_plane(t, r);
                // the chamfer's face is a net, held to half the resolution (5e-6) of the chords
                // over its area, at most 2 pi 10 round by 2 r wide
                let tol = 5e-6 * 20.0 * PI * 2.0 * r;
                let got = holds(
                    blended(&body, &[by_radius(&rim, r)], proofs),
                    want,
                    tol,
                    &name,
                );
                let off_plane = |p: Point3| (30.0 - t * p.y - p.z) / k;
                let near = |x: f64, y: f64| (x - y).abs() < 1e-5;
                // a ball's foot on the wall: its centre r further in stands r off the plane
                let walls = edges(&got, |p| {
                    let q = Point3::new(p.x * (1.0 - r / 10.0), p.y * (1.0 - r / 10.0), p.z);
                    near(hypot(p.x, p.y), 10.0) && near(off_plane(q), r)
                });
                // and on the plane: its centre r below stands r inside the wall
                let tops = edges(&got, |p| {
                    near(off_plane(p), 0.0) && near(hypot(p.x, p.y - r * t / k), 10.0 - r)
                });
                assert!(!walls.is_empty() && !tops.is_empty(), "{name}");
                let round = ask(&rim, Size::Radius(mm(r)), Section::Circle);
                let round = blended(&body, &[round], proofs).unwrap().done.body;
                assert!(
                    vol(&round) > want + 1.0,
                    "{name}: a chord cuts inside the arc"
                );
                let equal = ask(&rim, Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord);
                let equal = vol(&blended(&body, &[equal], proofs).unwrap().done.body);
                if t == 0.0 {
                    assert!((equal - want).abs() < tol, "{name}: {equal} vs {want}");
                } else {
                    assert!((equal - want).abs() > 0.1, "{name}: {equal} vs {want}");
                }
            }
        }
    }
}

/// The post cut so nearly square that the rim's angle hardly changes: read as one angle or kept as a
/// ball, it is the integral's volume. Where the feet stand is asked of a shallower rim, below.
#[test]
fn either_side_of_one_angle_it_is_the_same_chamfer() {
    let r = 3.0;
    for t in [1e-10, 1e-9, 3.3e-9, 1e-8, 1e-7, 1e-6, 1e-5] {
        let body = post(t, 1.0);
        let rim = edges(&body, |p| (p.z + t * p.y - 30.0).abs() < 1e-6);
        for proofs in BOTH {
            let got = blended(&body, &[by_radius(&rim, r)], proofs);
            let tol = 5e-6 * 20.0 * PI * 2.0 * r;
            let name = format!("t {t:e}, {proofs:?}");
            holds(got, post_under_a_plane(t, r), tol, &name);
        }
    }
}

/// The part under `z + t y = 200 tan(a)` of the cone about `z` that rises at `a` from the radius 100 to
/// 500, its seam on the side `seam` of `y`.
fn shallow(a: f64, t: f64, seam: f64) -> Brep {
    let doc = Document::default();
    let slope = fmath::tan(a);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(0.0, seam, 0.0)).unwrap();
    let cone = scx_make::cone(
        &frame,
        [mm(100.0), mm(500.0)],
        mm(400.0 * slope),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let k = hypot(t, 1.0);
    let (up, along) = (
        Vec3::new(0.0, t / k, 1.0 / k),
        Vec3::new(0.0, 1.0 / k, -t / k),
    );
    let above = Point3::new(1000.0, 0.0, 200.0 * slope) + along * -1000.0;
    cut(&cone, &boxed(above, up, along, [2000.0, 2000.0, 100.0]))
}

/// On a shallow cone's rim cut off a hair out of square the angle runs from `a - t` to `a + t`, and a foot
/// moves with it by thousands of times `r t`. On either side of any limit the feet in the two
/// sections of symmetry stand `r cot((a +- t) / 2)` back along the plane, wherever the seam is.
#[test]
fn round_a_shallow_rim_each_foot_is_the_balls_own() {
    for (deg, tilts) in [
        (2.0_f64, [0.0, 1e-12, 4.95e-9, 5.05e-9, 1e-8]),
        (1.0, [0.0, 1e-12, 1e-9, 4.95e-9, 5.05e-9]),
        (3.1, [0.0, 1e-9, 4.95e-9, 9.9e-9, 1.01e-8]),
    ] {
        let a = deg.to_radians();
        let slope = fmath::tan(a);
        for t in tilts {
            for seam in [1.0, -1.0] {
                let body = shallow(a, t, seam);
                // the cut's own edge is held to half the resolution
                let on = |p: Point3| (p.z + t * p.y - 200.0 * slope).abs() < 5e-6;
                let rim = edges(&body, |p| on(p) && hypot(p.x, p.y) > 200.0);
                let name = format!("{deg} deg, tilt {t:e}, seam {seam}");
                assert!(!rim.is_empty(), "{name}");
                let got = blended(&body, &[by_radius(&rim, 1.0)], Proofs::Prove);
                let got = got.unwrap_or_else(|e| panic!("{name}: {e:?}")).done.body;
                let tops = edges(&got, on);
                for side in [1.0, -1.0] {
                    // the sharp edge, and the foot, in the section x = 0
                    let y = 300.0 * slope / (slope + side * t);
                    let half = 0.5 * (a + side * fmath::atan2(t, 1.0));
                    let foot = y - fmath::cos(half) / fmath::sin(half) / hypot(t, 1.0);
                    let foot = Point3::new(0.0, side * foot, 200.0 * slope - t * side * foot);
                    let off = tops.iter().map(|&e| off_edge(&got, e, foot));
                    let off = off.fold(f64::INFINITY, f64::min);
                    assert!(off < 5e-7, "{name}, side {side}: {off:e} off");
                }
            }
        }
    }
}

/// How far `p` is from the edge `e`.
fn off_edge(b: &Brep, e: EdgeId, p: Point3) -> f64 {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        return f64::INFINITY;
    };
    let mut budget = Budget::unlimited();
    let found = curve.invert_within(p, Some(interval), &mut budget, &Stop::new());
    match found.unwrap() {
        scx_curve::Inversion::Inside(f) | scx_curve::Inversion::Outside(f) => {
            (f.point - p).length()
        }
    }
}

/// A refusal of one ask names its size in the measure of that ask: beside a chamfer by a radius, which
/// is built by its distance, an equal distance asked on another edge is refused as it is alone,
/// whichever is asked first.
#[test]
fn a_refusal_names_the_size_of_its_own_ask() {
    for deg in [60.0_f64, 90.0, 120.0] {
        let a = deg.to_radians();
        let (c, s) = (20.0 * fmath::cos(a), 20.0 * fmath::sin(a));
        let body = prism(&[[0.0, 0.0], [20.0, 0.0], [20.0 + c, s], [c, s]], 30.0);
        let near = edges(&body, on_axis);
        let far = edges(&body, |p| hypot(p.x - 20.0 - c, p.y - s) < 1e-7);
        assert_eq!((near.len(), far.len()), (1, 1));
        for wide in [40.0, 100.0] {
            let equal =
                |e: &[EdgeId], d: f64| ask(e, Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord);
            let named = |asks: &[BlendAsk]| match blended(&body, asks, Proofs::Prove) {
                Err(InsertError::TooLarge { edge, fits, .. }) => (edge, fits),
                other => panic!("{deg} {wide}: {:?}", other.map(|g| vol(&g.done.body))),
            };
            let ball = by_radius(&near, fmath::tan(0.5 * a));
            let want = named(&[equal(&near, 1.0), equal(&far, wide)]);
            assert_eq!(want.0, far[0]);
            assert!((want.1 - 20.0).abs() < 1e-6, "{want:?}");
            for asks in [
                [ball.clone(), equal(&far, wide)],
                [equal(&far, wide), ball.clone()],
            ] {
                let got = named(&asks);
                assert_eq!(got.0, want.0, "{deg} {wide}");
                assert!((got.1 - want.1).abs() < 1e-6, "{deg} {wide}: {got:?}");
            }
            // its own size by a radius is a radius
            let wide = by_radius(&far, wide * fmath::tan(0.5 * a));
            let got = named(&[equal(&near, 1.0), wide]);
            let radius = 20.0 * fmath::tan(0.5 * a);
            assert_eq!(got.0, far[0]);
            assert!(
                (got.1 - radius).abs() < 1e-6,
                "{deg}: {got:?}, not {radius}"
            );
        }
    }
}

/// An edge asked twice at two sizes is refused, whichever is asked first and in whatever measure, and an
/// ask of no edge by its own index. Each radius would be read as a distance of its own, and the last
/// taken for both: 980 or 995 mm3 by the order. Twice at one size is one pick.
#[test]
fn a_request_that_contradicts_itself_is_refused_as_it_was_given() {
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]], 10.0);
    let e = edges(&body, on_axis);
    let far = edges(&body, |p| hypot(p.x - 10.0, p.y - 10.0) < 1e-7);
    let equal = |d: f64| ask(&e, Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord);
    let round = ask(&e, Size::Radius(mm(1.0)), Section::Circle);
    let both = [e.clone(), far.clone()].concat();
    let ball = |r: f64| by_radius(&e, r);
    let twice = |got: &InsertError| matches!(got, InsertError::Plan(PlanError::Twice { edge }) if *edge == e[0]);
    let run = |asks: &[BlendAsk], proofs: Proofs, step: bool| {
        within(proofs, |cx| {
            let opts = BlendOptions::default();
            if step {
                blend_step(&body, asks, &opts, cx)
            } else {
                blend_with(&body, asks, &opts, cx)
            }
        })
    };
    for proofs in BOTH {
        for step in [false, true] {
            for asks in [
                [ball(1.0), ball(2.0)],
                [ball(2.0), ball(1.0)],
                // the distance of the ball of 1 is 1 here, and still another measure
                [ball(1.0), equal(1.0)],
                [equal(1.0), ball(1.0)],
                [equal(2.0), ball(1.0)],
                [ball(1.0), round.clone()],
                [by_radius(&both, 1.0), ball(2.0)],
            ] {
                let got = run(&asks, proofs, step).map(|g| vol(&g.done.body));
                let refused = got.as_ref().is_err_and(&twice);
                assert!(refused, "{proofs:?}, {step}, {asks:?}: {got:?}");
            }
            // the refusals below say which ask
            let empty = |r: f64| by_radius(&[], r);
            for (asks, none) in [
                (vec![ball(1.0), empty(2.0)], 1),
                (vec![empty(2.0), ball(1.0)], 0),
                (vec![ball(1.0), equal(1.0), empty(1.0)], usize::MAX),
            ] {
                let got = run(&asks, proofs, step).map(|g| vol(&g.done.body));
                let refused = match &got {
                    Err(InsertError::Plan(PlanError::NoEdges { ask })) => *ask == none,
                    Err(e) => none == usize::MAX && twice(e),
                    Ok(_) => false,
                };
                assert!(refused, "{proofs:?}, {step}, {asks:?}: {got:?}");
            }
            for (asks, want) in [
                (vec![ball(1.0), ball(1.0)], 995.0),
                (vec![by_radius(&[e[0], e[0]], 1.0)], 995.0),
                (vec![by_radius(&both, 1.0), ball(1.0)], 990.0),
                (vec![ball(1.0), by_radius(&both, 1.0)], 990.0),
                (vec![ball(1.0), by_radius(&far, 2.0)], 975.0),
            ] {
                let name = format!("{proofs:?}, {step}, {asks:?}");
                holds(run(&asks, proofs, step), want, 1e-9, &name);
            }
        }
    }
}

/// The top of a block runs on past a joint 1 from its edge into a patch that falls away, folded by 45
/// degrees all along it or for all but a tenth of its length, where the two are tangent. A ball of 2 stands
/// 2 back on a flat top. Where the fold is proved all along that is the chamfer, and nothing is owed;
/// where it is not, Prove does not take it for one, and Sample, which reads the joint at three places, owes
/// [`Owed::FeetOnRim`] for what it builds.
#[test]
fn a_joint_no_enclosure_tells_sharp_keeps_the_ball_or_owes_it() {
    let knots = [0.0, 0.0, 0.0, 0.2, 0.25, 0.35, 0.4, 1.0, 1.0, 1.0];
    let doc = Document::default();
    // over the strip the plane at 45 degrees takes 1.5; past the joint, up to where it meets the patch
    let y = 72.0_f64.sqrt() - 8.0;
    let taken = 10.0 * (1.5 + y - y * y - y * y * y / 24.0);
    for (fall, sharp) in [
        ([1.0; 7], true),
        ([1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0], false),
    ] {
        let (draft, [e, _]) = scx_testkit::bodies::joined_block(1.0, &knots, &fall, &doc).unwrap();
        let body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        for proofs in BOTH {
            let name = format!("{fall:?}, {proofs:?}");
            let got = blended(&body, &[by_radius(&[e], 2.0)], proofs);
            let owes = got.as_ref().is_ok_and(|g| {
                scx_brep::op::decided(&g.done.body)
                    .iter()
                    .any(|&(_, owed)| owed == Owed::FeetOnRim)
            });
            println!(
                "{name}: {:?} owes {owes}",
                got.as_ref().map(|g| vol(&g.done.body))
            );
            assert_eq!(
                owes,
                !sharp && proofs == Proofs::Sample && got.is_ok(),
                "{name}"
            );
            if sharp {
                holds(got, vol(&body) - taken, 1e-5, &name);
            }
        }
    }
}

/// The reading of a chamfer by a radius and the blend are one operation's work: every grant short of it
/// ends it, and the result says all of it.
#[test]
fn the_reading_is_paid_from_the_blends_own_grant() {
    let body = post(0.0, 1.0);
    let body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let rim = edges(&body, |p| (p.z - 30.0).abs() < 1e-6);
    let with = |grant: u64, stopped: bool| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(grant);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [by_radius(&rim, 2.0)];
        let made = blend_with(&body, &asks, &BlendOptions::default(), &mut cx);
        (made.map(|m| m.done.report.work), scratch.charged())
    };
    let (whole, charged) = with(1 << 40, false);
    let whole = whole.unwrap();
    let size = Size::Chamfer(Chamfer::Equal(mm(2.0)));
    let equal = blended(&body, &[ask(&rim, size, Section::Chord)], Proofs::Prove);
    let equal = equal.unwrap().done.report.work;
    assert!(whole > equal, "{whole} with the reading, {equal} without");
    assert!(charged >= whole - equal);
    for part in 0..16 {
        let (short, _) = with((whole - equal) * part / 16, false);
        assert!(
            matches!(short, Err(InsertError::Exhausted(_))),
            "{part}: {short:?}"
        );
    }
    assert!(matches!(with(1 << 40, true).0, Err(InsertError::Stopped)));
}

/// Three edges of unequal wedges at one corner, `a` between the walls: each stands back by its own
/// wedge. Mitred, the corner is what the three planes leave, taken off here by three boxes; as a
/// facet, a fourth plane through the points where the chamfers' edges cross on the faces.
#[test]
fn unequal_wedges_meet_at_a_corner_at_the_balls_feet() {
    for deg in [60.0_f64, 120.0] {
        let a = deg.to_radians();
        let (s, c) = fmath::sin_cos(a);
        let outline = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0 + 20.0 * c, 20.0 * s],
            [20.0 * c, 20.0 * s],
        ];
        let body = prism(&outline, 20.0);
        let at_corner = |e: &scx_brep::Edge<'_>| {
            (e.ends().iter()).any(|&v| {
                let p = body.vertex(v).unwrap().point();
                on_axis(p) && p.z.abs() < 1e-7
            })
        };
        let three: Vec<EdgeId> = body
            .edges()
            .filter(at_corner)
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(three.len(), 3);
        let r = 2.0;
        let d = r / fmath::tan(0.5 * a);
        // the walls' directions, and where the chamfers' edges cross on the three faces
        let (x, w) = (Vec3::X, Vec3::new(c, s, 0.0));
        let o = Point3::new(0.0, 0.0, 0.0);
        let on_floor = o + (x + w) * (r / s);
        let crossings = [o + x * d + Vec3::Z * r, o + w * d + Vec3::Z * r, on_floor];
        // what stands on the corner's side of the plane through `p` along `u` and `v`
        let beyond = |p: Point3, u: Vec3, v: Vec3| {
            let n = u.cross(v).normalized().unwrap().as_vec();
            let n = if n.dot(o - p) < 0.0 { -n } else { n };
            let u = u.normalized().unwrap().as_vec();
            let side = n.cross(u);
            boxed(p - (u + side) * 100.0, n, u, [200.0; 3])
        };
        let mitred = [
            beyond(crossings[0], Vec3::Z, crossings[1] - crossings[0]),
            beyond(crossings[0], x, on_floor - crossings[0]),
            beyond(crossings[1], w, on_floor - crossings[1]),
        ]
        .iter()
        .fold(body.clone(), |b, tool| cut(&b, tool));
        let facet = beyond(
            crossings[0],
            crossings[1] - crossings[0],
            on_floor - crossings[0],
        );
        let faceted = cut(&mitred, &facet);
        for (corner, want) in [
            (ChamferCorner::Mitre, vol(&mitred)),
            (ChamferCorner::Facet, vol(&faceted)),
        ] {
            for proofs in BOTH {
                let opts = BlendOptions {
                    chamfer_corner: corner,
                    ..BlendOptions::default()
                };
                let got = within(proofs, |cx| {
                    blend_with(&body, &[by_radius(&three, r)], &opts, cx)
                });
                let name = format!("{deg} deg, {corner:?}, {proofs:?}");
                holds(got, want, 1e-7, &name);
            }
        }
    }
}

/// A radius that varies along the edge ([`Size::Law`]) with a chord section is the chord across the
/// feet of the ball at each station. On a wedge of 60 degrees, a radius from 1 to 3 along 30 mm:
/// the ball's centre runs on a line in the bisector's plane, `2 r` from the edge.
#[test]
fn a_radius_law_with_a_chord_is_the_chord_across_its_balls_feet() {
    let a = 60.0_f64.to_radians();
    let (s, c) = fmath::sin_cos(a);
    let outline = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0 + 20.0 * c, 20.0 * s],
        [20.0 * c, 20.0 * s],
    ];
    let body = prism(&outline, 30.0);
    let e = edges(&body, on_axis);
    let from = (body.edge(e[0]).unwrap().ends().into_iter())
        .find(|&v| body.vertex(v).unwrap().point().z.abs() < 1e-7)
        .unwrap();
    let law = EdgeLaw::new(
        Measure::Radius,
        LawRound::RollingBall,
        &[mm(1.0), mm(3.0)],
        from,
    )
    .unwrap();
    for proofs in BOTH {
        let round = ask(&e, Size::law(law.clone()), Section::Circle);
        let chord = ask(&e, Size::law(law.clone()), Section::Chord);
        let round = blended(&body, &[round], proofs).unwrap().done.body;
        let chord = blended(&body, &[chord], proofs);
        let chord = chord
            .unwrap_or_else(|x| panic!("{proofs:?}: {x:?}"))
            .done
            .body;
        // the two leave the same of the faces they meet on: the same edges
        let walls = |b: &Brep| {
            edges(b, |p| {
                let back = hypot(p.x, p.y);
                back > 1.0 && back < 6.0 && (p.y.abs() < 1e-7 || (p.y * c - p.x * s).abs() < 1e-7)
            })
        };
        let length = |b: &Brep| -> f64 {
            walls(b)
                .into_iter()
                .filter_map(|e| {
                    let [p, q] = b
                        .edge(e)?
                        .ends()
                        .map(|v| b.vertex(v).map(scx_brep::Vertex::point));
                    Some((p? - q?).length())
                })
                .sum()
        };
        assert_eq!((walls(&round).len(), walls(&chord).len()), (2, 2));
        assert!((length(&round) - length(&chord)).abs() < 1e-6);
        assert!(vol(&chord) < vol(&round));
    }
}
