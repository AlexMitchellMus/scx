// Written for solidcorex. Apache-2.0.
//! The room round the turn of a sheet cut into faces (row PF11396): the sheet that goes round by
//! `a` leaves `2 pi - a`, whatever its faces. One side moved out may take all of it, two sides
//! half each. Past it the extension lies on the sheet and is refused, `Wraps`, as the same sheet
//! of one face is. Areas are the turn's share of the whole.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, EdgeId};
use scx_check::Class;
use scx_local::{
    Continuation, ExtendRefusal, Extended, LocalError, LocalRefusal, Measure, extend_sheet,
    remove_faces,
};
use scx_make::{Bound, face};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cone, Cylinder, Sphere, Surface, Torus};

use crate::common::{class, doc, edge_through, mm, rel, total_area, with_cx};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The part of `s` over the angles `u` and the heights (or tube angles, or latitudes) `v`.
fn part(s: &Surface, u: [f64; 2], v: [f64; 2]) -> Brep {
    let at = |a: f64, b: f64| match s {
        Surface::Cylinder(k) => Point2::new(a * k.radius().mm(), b),
        Surface::Cone(k) => k.from_step(Point2::new(a, b)),
        Surface::Sphere(k) => k.from_step(Point2::new(a, b)),
        Surface::Torus(k) => k.from_step(Point2::new(a, b)),
        _ => panic!("not a kind of these tests"),
    };
    let (lo, hi) = (at(u[0], v[0]), at(u[1], v[1]));
    let bx = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
    face(s, &Bound::Box(bx), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn sewn(parts: &[Brep]) -> Brep {
    let refs: Vec<&Brep> = parts.iter().collect();
    stitch(&refs, Want::Sheets, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .done
        .body
}

fn grown(
    b: &Brep,
    edges: &[EdgeId],
    d: f64,
    measure: Measure,
    proofs: Proofs,
) -> Result<Done<Extended>, LocalError> {
    let (doc, settings) = (doc(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    extend_sheet(b, edges, mm(d), Continuation::Natural, measure, &mut cx)
}

/// `b` grown past `edges` by `d` is refused as wrapping, under both proofs.
#[track_caller]
fn wraps(b: &Brep, edges: &[EdgeId], d: f64, measure: Measure) {
    for proofs in BOTH {
        let got = grown(b, edges, d, measure, proofs);
        assert!(
            matches!(
                got,
                Err(LocalError::Refused(LocalRefusal::Extend(
                    ExtendRefusal::Wraps(_)
                )))
            ),
            "{d}: {:?}",
            got.map(|x| total_area(&x.body))
        );
    }
}

/// `b` grown past `edges` by `d` is a clean sheet of area `want` and as many faces.
#[track_caller]
fn grows(b: &Brep, edges: &[EdgeId], d: f64, measure: Measure, want: f64) {
    for proofs in BOTH {
        let out = grown(b, edges, d, measure, proofs).unwrap().body;
        let got = total_area(&out);
        assert!(rel(got, want) < 1e-11, "{d}: {got}, not {want}");
        assert_eq!(class(&out), Class::Sheet);
        assert_eq!(out.faces().len(), b.faces().len());
    }
}

const R: f64 = 7.0;
const H: f64 = 12.0;

fn tube(leaning: bool) -> Surface {
    let frame = if leaning {
        Frame::new(
            Point3::new(30.0, -20.0, 5.0),
            Vec3::new(0.3, -0.5, 0.8),
            Vec3::new(0.7, 0.6, 0.1),
        )
        .unwrap()
    } else {
        Frame::WORLD
    };
    Surface::Cylinder(Cylinder::new(frame, mm(R), Sense::Forward).unwrap())
}

/// The point of `s` at angle `a` and height `h`.
fn on(s: &Surface, a: f64, h: f64) -> [f64; 3] {
    let Surface::Cylinder(k) = s else {
        panic!("a tube")
    };
    let f = k.frame();
    let p = f.origin()
        + f.x().as_vec() * (R * fmath::cos(a))
        + f.y().as_vec() * (R * fmath::sin(a))
        + f.z().as_vec() * h;
    [p.x, p.y, p.z]
}

/// A tube round by `n` quarters, whole and cut into its quarters: one side by a hair under and
/// over the room, both by half of it, exactly the room, and by far more.
#[test]
fn a_tube_of_quarters_grows_to_a_turn_and_no_further() {
    for s in [tube(false), tube(true)] {
        for n in 1..4_u32 {
            let end = f64::from(n) * 0.5 * PI;
            let quarters: Vec<Brep> = (0..n)
                .map(|i| {
                    let a = f64::from(i) * 0.5 * PI;
                    part(&s, [a, a + 0.5 * PI], [0.0, H])
                })
                .collect();
            let room = (2.0 * PI - end) * R;
            for b in [part(&s, [0.0, end], [0.0, H]), sewn(&quarters)] {
                let one = [edge_through(&b, on(&s, 0.0, 5.0))];
                let two = [one[0], edge_through(&b, on(&s, end, 5.0))];
                for m in [Measure::AllAlong, Measure::AtMiddle] {
                    for (edges, k) in [(&one[..], 1.0), (&two[..], 2.0)] {
                        for d in [0.3 * room / k, (room - 1e-3) / k] {
                            grows(&b, edges, d, m, (end * R + k * d) * H);
                        }
                        for d in [room / k, (room + 1e-3) / k, 1.3 * room / k] {
                            wraps(&b, edges, d, m);
                        }
                    }
                }
            }
        }
    }
}

/// Four faces, two round and two high; and three, the far side of one row only: that row leaves
/// the room, the other is open further round.
#[test]
fn a_tube_cut_in_height_too_grows_to_a_turn_and_no_further() {
    let s = tube(false);
    let quarter = |i: f64, v: [f64; 2]| part(&s, [i * 0.5 * PI, (i + 1.0) * 0.5 * PI], v);
    let (low, high) = ([0.0, 5.0], [5.0, H]);
    let four = sewn(&[
        quarter(0.0, low),
        quarter(1.0, low),
        quarter(0.0, high),
        quarter(1.0, high),
    ]);
    let three = sewn(&[quarter(0.0, low), quarter(1.0, low), quarter(0.0, high)]);
    for (b, area) in [(&four, PI * R * H), (&three, 0.5 * PI * R * (H + 5.0))] {
        let side = [2.0, 9.0].map(|h| edge_through(b, on(&s, 0.0, h)));
        grows(b, &side, 21.0, Measure::AllAlong, area + 21.0 * H);
        wraps(b, &side, 23.0, Measure::AllAlong);
    }
}

/// Two quarters with a flat flange sewn along the far side: the tube still ends there.
#[test]
fn a_tube_with_a_flange_grows_to_the_flange_and_no_further() {
    let s = tube(false);
    let flange = {
        let f = Frame::new(
            Point3::new(-R, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(-1.0, 0.0, 0.0),
        )
        .unwrap();
        let c = [[0.0, 0.0], [3.0, 0.0], [3.0, H], [0.0, H]].map(Point2::from);
        let ring = (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect();
        let r = Region::new(ring, vec![], doc().resolution()).unwrap();
        scx_make::sheet(&[r], &f, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let b = sewn(&[
        part(&s, [0.0, 0.5 * PI], [0.0, H]),
        part(&s, [0.5 * PI, PI], [0.0, H]),
        flange,
    ]);
    let e = [edge_through(&b, on(&s, 0.0, 5.0))];
    grows(&b, &e, 21.0, Measure::AllAlong, (PI * R + 21.0 + 3.0) * H);
    wraps(&b, &e, 23.0, Measure::AllAlong);
}

/// A far side that leans: an arc of an ellipse, on a plane tilted about x, from angle `pi` at the
/// bottom to `pi - 0.6` at the top. The near side meets it first at the bottom, `pi R` away.
#[test]
fn a_tube_with_a_leaning_far_side_grows_to_its_nearest_point() {
    let s = tube(false);
    let lean = fmath::sin(0.6);
    let far = with_cx(|cx| {
        let rod = scx_make::cylinder(&Frame::WORLD, mm(R), mm(H), cx)
            .unwrap()
            .body;
        // x below 0, y above the plane through the x axis that reaches R sin 0.6 at the top
        let up = Vec3::new(0.0, R * lean, H);
        let f = Frame::new(Point3::ORIGIN, up, Vec3::new(-1.0, 0.0, 0.0)).unwrap();
        // f's y is up x (-x): on the side of -y
        let f = Frame::new(
            f.origin() - f.y().as_vec() * 40.0 - f.z().as_vec() * 40.0,
            up,
            f.x().as_vec(),
        );
        let f = f.unwrap();
        let wedge = [
            f,
            Frame::new(f.origin() + f.y().as_vec() * 40.0, up, f.x().as_vec()).unwrap(),
        ]
        .map(|f| {
            scx_make::block(&f, [40.0, 40.0, 90.0].map(mm), cx)
                .unwrap()
                .body
        });
        let quarter = wedge
            .iter()
            .map(|w| boolean(&rod, w, BooleanOp::Intersect, cx).unwrap().body)
            .find(|q| q.bounding_box().unwrap().max().y > 0.9 * R)
            .unwrap();
        let others: Vec<_> = quarter
            .faces()
            .filter(|f| !matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect();
        remove_faces(&quarter, &others, cx).unwrap().done.body
    });
    let b = sewn(&[part(&s, [0.0, 0.5 * PI], [0.0, H]), far]);
    assert_eq!(b.faces().len(), 2);
    let e = [edge_through(&b, on(&s, 0.0, 5.0))];
    let area = (PI - 0.6 + (1.0 - fmath::cos(0.6)) / lean) * R * H;
    for d in [10.0, 21.9] {
        grows(&b, &e, d, Measure::AllAlong, area + d * H);
    }
    // past pi R = 21.99 at the bottom, short of the top's 26.19
    for d in [22.1, 25.0, 30.0] {
        wraps(&b, &e, d, Measure::AllAlong);
    }
}

/// Half a cone, a ball's band and a ring's tube, of two faces round the axis each, at the middle:
/// the length across there is the room's angle times the radius there.
#[test]
fn a_cone_a_ball_and_a_ring_of_two_faces_grow_to_a_turn_and_no_further() {
    let f = Frame::WORLD;
    let cone = Surface::Cone(Cone::new(f, mm(R), 0.2, Sense::Forward).unwrap());
    let ball = Surface::Sphere(Sphere::new(f, mm(R), Sense::Forward).unwrap());
    let ring = Surface::Torus(Torus::new(f, mm(R), mm(2.0), Sense::Forward).unwrap());
    let (t, half) = (fmath::tan(0.2), 0.4);
    // each: its heights' range, the middle's radius and height, the area per radian
    let mid = R + 0.5 * H * t;
    let cases = [
        (&cone, [0.0, H], [mid, 0.5 * H], mid * H / fmath::cos(0.2)),
        (
            &ball,
            [-half, half],
            [R, 0.0],
            2.0 * R * R * fmath::sin(half),
        ),
        (
            &ring,
            [-half, half],
            [R + 2.0, 0.0],
            2.0 * (2.0 * half * R + 4.0 * fmath::sin(half)),
        ),
    ];
    for (s, v, [rho, h], per) in cases {
        let b = sewn(&[part(s, [0.0, 0.5 * PI], v), part(s, [0.5 * PI, PI], v)]);
        let one = [edge_through(&b, [rho, 0.0, h])];
        let two = [one[0], edge_through(&b, [-rho, 0.0, h])];
        for (edges, k) in [(&one[..], 1.0), (&two[..], 2.0)] {
            for turn in [1.0, PI - 1e-3] {
                let d = turn * rho / k;
                grows(&b, edges, d, Measure::AtMiddle, per * (PI + turn));
            }
            for turn in [PI, PI + 1e-3, 4.0] {
                wraps(&b, edges, turn * rho / k, Measure::AtMiddle);
            }
        }
    }
}

/// `s` over the angles `u` and `v`, its angles split into `n` faces a quarter turn or less wide.
fn cut_round(s: &Surface, u: [f64; 2], v: [f64; 2], n: u32) -> Brep {
    let step = (u[1] - u[0]) / f64::from(n);
    let parts: Vec<Brep> = (0..n)
        .map(|i| {
            let a = u[0] + f64::from(i) * step;
            part(s, [a, a + step], v)
        })
        .collect();
    if n == 1 {
        parts[0].clone()
    } else {
        sewn(&parts)
    }
}

/// A band by a ball's pole and one near the rim of a nearly flat cone: along the axis they have
/// next to no height, along the meridian 0.02. The far side in one edge and in two.
#[test]
fn a_band_by_a_pole_grows_to_a_turn_and_no_further() {
    let f = Frame::WORLD;
    let ball = Surface::Sphere(Sphere::new(f, mm(100.0), Sense::Forward).unwrap());
    let flat = 0.5 * PI - 1e-4;
    let cone = Surface::Cone(Cone::new(f, mm(0.03), flat, Sense::Forward).unwrap());
    let (lo, hi) = (0.5 * PI - 4e-4, 0.5 * PI - 2e-4);
    let mid = 0.5 * (lo + hi);
    let cases = [
        // its middle's radius and height, and the area per radian
        (
            &ball,
            [lo, hi],
            [100.0 * fmath::cos(mid), 100.0 * fmath::sin(mid)],
            1e4 * (fmath::sin(hi) - fmath::sin(lo)),
        ),
        (
            &cone,
            [0.0, 0.02],
            [0.03 + 0.01 * fmath::sin(flat), 0.01 * fmath::cos(flat)],
            0.02 * (0.03 + 0.01 * fmath::sin(flat)),
        ),
    ];
    for (k, (s, v, [rho, h], per)) in cases.into_iter().enumerate() {
        let v = if k == 1 {
            [v[0], v[1] * fmath::cos(flat)]
        } else {
            v
        };
        let half = 0.5 * (v[0] + v[1]);
        let whole = cut_round(s, [0.0, PI], v, 2);
        let split = sewn(&[
            part(s, [0.0, 0.5 * PI], v),
            part(s, [0.5 * PI, PI], [v[0], half]),
            part(s, [0.5 * PI, PI], [half, v[1]]),
        ]);
        for b in [&whole, &split] {
            let e = [edge_through(b, [rho, 0.0, h])];
            for turn in [1.0, 3.0] {
                for proofs in BOTH {
                    let out = grown(b, &e, turn * rho, Measure::AtMiddle, proofs).unwrap();
                    let got = total_area(&out.body);
                    assert!(rel(got, per * (PI + turn)) < 1e-6, "{k} {turn}: {got}");
                }
            }
            for turn in [PI, 3.25, 5.0] {
                wraps(b, &e, turn * rho, Measure::AtMiddle);
            }
        }
    }
}

/// Two meridians of a ring over the tube's outside, top and inside: nearest each other on the
/// inside, at radius 8, not at an end or the middle, whose radii are 12, 9 and 9.
#[test]
fn a_ring_is_asked_where_its_inside_is_narrowest() {
    let ring = Surface::Torus(Torus::new(Frame::WORLD, mm(10.0), mm(2.0), Sense::Forward).unwrap());
    let v = [0.0, 4.0 / 3.0 * PI];
    let b = cut_round(&ring, [0.0, PI], v, 2);
    let mid = 2.0 / 3.0 * PI;
    let rho = 10.0 + 2.0 * fmath::cos(mid);
    let e = [edge_through(&b, [rho, 0.0, 2.0 * fmath::sin(mid)])];
    // the default section tolerance is 2e-5: left at the inside is 8 / 8.5 of it, then 8 / 7
    wraps(&b, &e, (PI - 2e-5 / 8.5) * rho, Measure::AtMiddle);
    for proofs in BOTH {
        grown(&b, &e, (PI - 2e-5 / 7.0) * rho, Measure::AtMiddle, proofs).unwrap();
    }
}

/// What is left of the turn, up to one section tolerance (2e-5 by default), is no room, for one
/// face as for two.
#[test]
fn one_section_tolerance_is_no_room_for_one_face_or_two() {
    let s = tube(false);
    for n in [1, 2] {
        let b = cut_round(&s, [0.0, PI], [0.0, H], n);
        let e = [edge_through(&b, on(&s, 0.0, 5.0))];
        for left in [1e-6, 1.5e-5] {
            wraps(&b, &e, PI * R - left, Measure::AllAlong);
        }
        for left in [2.5e-5, 1e-3] {
            let d = PI * R - left;
            grows(&b, &e, d, Measure::AllAlong, (PI * R + d) * H);
        }
    }
}

/// The read of the faces round a turned edge is paid for and can be stopped: the least grant that
/// lets a tube of narrow faces grow rises with the faces, and every shorter one is out of budget.
/// The far side, the last edge met, is met.
#[test]
fn the_faces_round_a_turned_edge_are_paid_for() {
    let s = tube(false);
    let doc = doc();
    let run = |b: &Brep, d: f64, limit: u64, stopped: bool| {
        let e = [edge_through(b, on(&s, 0.0, 5.0))];
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        extend_sheet(
            b,
            &e,
            mm(d),
            Continuation::Natural,
            Measure::AllAlong,
            &mut cx,
        )
        .map(|_| ())
    };
    let [few, many] = [8, 64].map(|n| cut_round(&s, [0.0, PI], [0.0, H], n));
    let least = |b: &Brep| {
        let (mut short, mut enough) = (0, 1 << 24);
        run(b, 1.0, enough, false).unwrap();
        while enough - short > 1 {
            let mid = short + (enough - short) / 2;
            match run(b, 1.0, mid, false) {
                Ok(()) => enough = mid,
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{mid}: {e:?}");
                    short = mid;
                }
            }
        }
        enough
    };
    // a face more is four uses, their fins and three edges
    let [few, all] = [&few, &many].map(least);
    assert!(all >= few + 56 * 8, "{few} {all}");
    assert!(matches!(
        run(&many, PI * R + 0.1, u64::MAX, false),
        Err(LocalError::Refused(LocalRefusal::Extend(
            ExtendRefusal::Wraps(_)
        )))
    ));
    assert!(matches!(
        run(&many, 1.0, u64::MAX, true),
        Err(LocalError::Stopped)
    ));
}
