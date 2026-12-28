// Written for solidcorex. Apache-2.0.
//! A hole's rim blended so wide that the blend runs over a smooth edge onto the round beside it and
//! back (issue #2218), on a face with more to it than the hole: other openings, the smooth edge a
//! whole circle, a seam that ends on it or the circle's one vertex under the blend.
//!
//! The rod is a cylinder of radius 10 along Z from -30 to 0, its top rim rounded 4, so its side
//! ends in a smooth circle at z = -4. A hole of radius 1.5 from the axis out along Y at z = -5.8
//! has its rim 0.3 below that circle. What a blend of the rim takes off is local to it. It was read
//! on the rod with its far half cut away (no circle, seam or second opening left in the side), where
//! the blend is an ordinary one, and is what solidcore takes off the whole rod.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edges of `b` that `on` holds along.
fn along(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=16).all(|i| {
                let s = f64::from(i) / 16.0;
                on(curve.point(interval.min() + (interval.max() - interval.min()) * s))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

const fn is(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

fn round(r: f64) -> (Size, Section) {
    (Size::Radius(mm(r)), Section::Circle)
}

fn chamfer(d: f64) -> (Size, Section) {
    (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
}

fn blended(
    b: &Brep,
    edges: Vec<EdgeId>,
    (size, section): (Size, Section),
) -> Result<Brep, InsertError> {
    assert!(!edges.is_empty(), "no edge picked");
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|made| made.done.body)
}

/// A cylinder of radius `r` from `o` along `axis`, its seam towards `seam`.
fn cylinder(o: [f64; 3], axis: Vec3, seam: Vec3, r: f64, h: f64) -> Brep {
    let at = Frame::new(Point3::new(o[0], o[1], o[2]), axis, seam).unwrap();
    with_cx(|cx| scx_make::cylinder(&at, mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The rod, the seam of its side `turn` degrees round from X.
fn rod(turn: f64) -> Brep {
    let (y, x) = fmath::sin_cos(turn.to_radians());
    let bar = cylinder([0.0, 0.0, -30.0], Vec3::Z, Vec3::new(x, y, 0.0), 10.0, 30.0);
    let top = along(&bar, |p| is(p.z, 0.0) && is(fmath::hypot(p.x, p.y), 10.0));
    blended(&bar, top, round(4.0)).unwrap()
}

/// `b` less the hole just under the smooth circle, from the axis out along Y.
fn side_hole(b: &Brep) -> Brep {
    cut(b, &cylinder([0.0, 0.0, -5.8], Vec3::Y, Vec3::X, 1.5, 20.0))
}

/// The rim of [`side_hole`].
fn rim(b: &Brep) -> Vec<EdgeId> {
    along(b, |p| {
        p.y > 5.0
            && (fmath::hypot(p.x, p.z + 5.8) - 1.5).abs() < 1e-6
            && (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-6
    })
}

/// `b` is a solid, clean under the full check.
fn assert_clean(b: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(found.class, Class::Solid, "{what}");
    assert!(found.is_clean(), "{what}: {found:?}");
}

/// The blend of `edges` builds on `b`, clean, and takes `takes` off it.
fn takes(b: &Brep, edges: Vec<EdgeId>, how: (Size, Section), takes: f64, what: &str) -> Brep {
    let made = blended(b, edges, how).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    assert_clean(&made, what);
    let got = volume_of(b) - volume_of(&made);
    assert!((got - takes).abs() < 1e-5, "{what}: {got} for {takes}");
    made
}

/// What a round of 0.5, one of 1 and a chamfer of 0.5 take off the rim of [`side_hole`].
const ROUND_HALF: f64 = 0.691_514;
const ROUND_ONE: f64 = 3.268_317;
const CHAMFER_HALF: f64 = 1.309_236;

/// A second opening in the rod's side, wherever it is, stays in the side the blend notches.
#[test]
fn a_second_opening_in_the_wall_stays_in_it() {
    let holed = side_hole(&rod(0.0));
    let minus_y = Vec3::new(0.0, -1.0, 0.0);
    for (what, second) in [
        (
            "small, far below, on the other side",
            cylinder([0.0, 0.0, -20.0], minus_y, Vec3::X, 0.5, 40.0),
        ),
        (
            "below the first, on the same side",
            cylinder([0.0, 0.0, -12.0], Vec3::Y, Vec3::X, 1.0, 40.0),
        ),
        (
            "through the seam of the side",
            cylinder([0.0, 0.0, -12.0], Vec3::X, Vec3::Y, 1.0, 40.0),
        ),
    ] {
        let body = cut(&holed, &second);
        let made = takes(&body, rim(&body), round(0.5), ROUND_HALF, what);
        assert_eq!(made.faces().len(), body.faces().len() + 3, "{what}");
    }
}

/// The hole drilled right through the rod: the side has the far opening too.
#[test]
fn the_rim_of_a_hole_drilled_right_through() {
    let through = cylinder([0.0, -20.0, -5.8], Vec3::Y, Vec3::X, 1.5, 40.0);
    let body = cut(&rod(0.0), &through);
    for (what, how, off) in [
        ("round 0.5", round(0.5), ROUND_HALF),
        ("round 1", round(1.0), ROUND_ONE),
        ("chamfer 0.5", chamfer(0.5), CHAMFER_HALF),
    ] {
        takes(&body, rim(&body), how, off, what);
    }
}

/// The issue's model: a cone's hollow with a flat ceiling, the ceiling's rim rounded 4, a hole up
/// the axis, and one through the axis on a slant, whose rim on the cone comes near the round. The
/// cone has two openings. What is left was read on the model cut in half, and in solidcore.
#[test]
fn the_rim_of_a_slanted_hole_through_a_rounded_cone() {
    let hollow = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let hollow = with_cx(|cx| scx_make::cone(&hollow, [10.0, 2.5].map(mm), mm(15.0), cx))
        .unwrap()
        .body;
    let bar = cylinder([0.0, 0.0, 2.0], Vec3::Z, Vec3::X, 10.0, 20.0);
    let body = cut(&bar, &hollow);
    let ceiling = along(&body, |p| is(p.z, 15.0) && is(fmath::hypot(p.x, p.y), 2.5));
    let body = blended(&body, ceiling, round(4.0)).unwrap();
    let body = cut(&body, &cylinder([0.0; 3], Vec3::Z, Vec3::X, 1.5, 20.0));
    let (sin, cos) = fmath::sin_cos(75_f64.to_radians());
    let slant = Vec3::new(0.0, -sin, cos);
    let from = [0.0, 40.0 * sin, 10.0 - 40.0 * cos];
    let body = cut(&body, &cylinder(from, slant, Vec3::X, 1.5, 80.0));
    let rim = along(&body, |p| {
        p.y < 0.0 && (fmath::hypot(p.x, p.y) - 0.5 * (20.0 - p.z)).abs() < 1e-6 && p.z < 13.0 && {
            let d = p - Point3::new(0.0, 0.0, 10.0);
            ((d - slant * d.dot(slant)).length() - 1.5).abs() < 1e-6
        }
    });
    for (r, want) in [
        (0.33, 4_694.680_675),
        (0.5, 4_694.458_016),
        (1.0, 4_693.281_195),
    ] {
        let what = format!("round {r}");
        let made =
            blended(&body, rim.clone(), round(r)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_clean(&made, &what);
        let got = volume_of(&made);
        assert!((got - want).abs() < 1e-5, "{what}: {got} for {want}");
    }
}

/// A second opening partly under the blend: the blend's own edge runs into it. The body is the one
/// the opening is cut in after the blend.
#[test]
fn an_opening_the_blend_runs_into() {
    let holed = side_hole(&rod(0.0));
    let second = cylinder([0.0, 0.0, -7.9], Vec3::Y, Vec3::X, 0.4, 40.0);
    let after = cut(&blended(&holed, rim(&holed), round(0.5)).unwrap(), &second);
    let body = cut(&holed, &second);
    let off = volume_of(&body) - volume_of(&after);
    assert!((0.001..0.01).contains(&(ROUND_HALF - off)), "{off}");
    takes(
        &body,
        rim(&body),
        round(0.5),
        off,
        "opening under the blend",
    );
}

/// The seam of the rod's side meets the smooth circle where the blend goes over it, at the
/// circle's one vertex, and clears the hole's rim: it ends where it leaves the blend.
#[test]
fn the_seam_of_the_wall_ends_under_the_blend() {
    for turn in [80.0, 100.0] {
        let body = side_hole(&rod(turn));
        for (what, how, off) in [
            ("round 0.5", round(0.5), ROUND_HALF),
            ("round 1", round(1.0), ROUND_ONE),
            ("chamfer 0.5", chamfer(0.5), CHAMFER_HALF),
        ] {
            let what = format!("seam at {turn}, {what}");
            takes(&body, rim(&body), how, off, &what);
        }
    }
}

/// A hole along Z through the rod's flat top, its rim 0.3 from the smooth circle the top ends in.
/// The circle's one vertex lies where the blend goes over it, or anywhere else.
#[test]
fn the_vertex_of_the_circle_under_the_blend() {
    for turn in [0.0, 1.0, -3.0, 4.0, 20.0, 180.0] {
        let drill = cylinder([4.2, 0.0, -40.0], Vec3::Z, Vec3::X, 1.5, 60.0);
        let body = cut(&rod(turn), &drill);
        let top = along(&body, |p| {
            is(p.z, 0.0) && is(fmath::hypot(p.x - 4.2, p.y), 1.5)
        });
        // solidcore's, the same with the vertex on any side
        for (r, off) in [(0.5, 0.545_869), (1.0, 2.461_808)] {
            let what = format!("vertex at {turn}, round {r}");
            takes(&body, top.clone(), round(r), off, &what);
        }
    }
}

/// `b` with its edge `e` in `n` pieces of one length in the edge's parameter.
fn in_pieces(b: &Brep, e: EdgeId, n: u32) -> Brep {
    let Some(EdgeShape::Curve { interval, .. }) = b.edge(e).map(scx_brep::Edge::shape) else {
        panic!("no curve");
    };
    let step = (interval.max() - interval.min()) / f64::from(n);
    let mut draft = b.edit();
    // from the far end: what is left keeps its name
    for k in (1..n).rev() {
        draft
            .split_edge(e, interval.min() + step * f64::from(k))
            .unwrap();
    }
    draft.finish(&Document::default()).unwrap().0
}

/// A wall of many uses, its far rim in 300 pieces or its seam in 64: the blend is the same. Out of
/// a budget it says so, however short, and a stop ends it.
#[test]
fn a_wall_of_many_edges() {
    let far = |p: Point3| is(p.z, -30.0) && is(fmath::hypot(p.x, p.y), 10.0);
    let up = |p: Point3| {
        let (y, x) = fmath::sin_cos(80_f64.to_radians());
        is(p.x, 10.0 * x) && is(p.y, 10.0 * y)
    };
    let one = |b: &Brep, on: &dyn Fn(Point3) -> bool| {
        let got = along(b, on);
        assert_eq!(got.len(), 1);
        got[0]
    };
    // at 105 degrees the seam's end on the circle is clear of the blend, at 80 under it
    let clear = side_hole(&rod(105.0));
    let under = side_hole(&rod(80.0));
    for (what, body) in [
        (
            "far rim, seam clear",
            in_pieces(&clear, one(&clear, &far), 300),
        ),
        (
            "far rim, seam under",
            in_pieces(&under, one(&under, &far), 300),
        ),
        ("seam", in_pieces(&under, one(&under, &up), 64)),
    ] {
        takes(&body, rim(&body), round(1.0), ROUND_ONE, what);
        let (size, section) = round(1.0);
        let asks = [BlendAsk {
            edges: rim(&body),
            size,
            section,
        }];
        let on = |limit: u64, stop: &Stop| {
            let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            blend(&body, &asks, &mut cx).map(|made| {
                let owed = scx_brep::op::deferred(&made.done.body);
                (made.done.report.work, owed, format!("{:?}", made.done.body))
            })
        };
        let (work, owed, whole) = on(u64::MAX, &Stop::new()).unwrap();
        // out of it wherever it runs short; or near the whole of it, where only the finished body's
        // check has less, the same body that says it owes for the faces not told apart
        let owes =
            "Some(Recorded { acc: Accuracy(Length(0.0)), basis: Deferred { owed: CrossPairs } })";
        assert!(owed.is_empty(), "{what}: {owed:?}");
        let short = [1, 10, 100, 500, 900, 990].map(|part| work * part / 1000);
        for limit in short.into_iter().chain([work / 1000 * 990]) {
            match on(limit, &Stop::new()) {
                Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{what} {limit}: {e:?}"),
                Ok((used, owed, made)) => {
                    assert!(
                        limit > work / 10 * 9 && used <= limit,
                        "{what} {limit}: {used}"
                    );
                    assert!(
                        !owed.is_empty() && owed.iter().all(|o| o.1 == Owed::CrossPairs),
                        "{what} {limit}: {owed:?}"
                    );
                    assert!(made.replace(owes, "None") == whole, "{what} {limit}");
                }
            }
        }
        let stop = Stop::new();
        stop.set();
        let err = on(u64::MAX, &stop).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::Cancelled, "{what}: {err:?}");
    }
}
