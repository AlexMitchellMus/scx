// Written for solidcorex. Apache-2.0.
//! A round past a cylinder wall it rolls on (row `PT17`, the pin's cliff overflow: a cylinder,
//! cone, sphere or torus continues as itself, `continued_surface`, tangency-labs/smlib@db4a655).
//!
//! The bar is 15 x 2 x 10: its section, square to z, is the box `[0, 15] x [0, 2]` cut on the
//! left by the circle of radius 10 about `(10, 2)`, so its left wall is a cylinder whose axis
//! runs along the top edge at `(0, 2)`. That edge rounded at `r` puts the ball `r` below the
//! top and `10 - r` from the axis: its centre `(10 - sqrt((10 - r)^2 - r^2), 2 - r)`. Past
//! `r = 10/9` its foot on the wall lies below the bottom: the round runs on the wall continued
//! and is cut at its crease with the bottom. The section loses the region between the top,
//! the round, the bottom and the wall, its area by Green's theorem over its lines and arcs;
//! the pin builds the same volumes (to 1e-12).
//!
//! The bored bar is the same box with the circle about `(-10, 2)` taken away: the plane at
//! the edge runs outside the wall's circle, so the ball lies `10 + r` from the axis, its foot
//! below the bottom past `r = 2.5`.
//!
//! A chamfer on the wall is measured along it, the chord round its circle (pin #25592), and a
//! chord-width round the ball whose feet lie that far apart (the pin builds the same volumes).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn run(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    run_as(body, e, Size::Radius(mm(r)), Section::Circle)
}

fn run_as(body: &Brep, e: EdgeId, size: Size, section: Section) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size,
        section,
    }];
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// The wall's lower corner: where the circle of radius 10 about `(o, 2)` meets `y = 0`.
fn low(o: f64) -> f64 {
    o - o.signum() * 96.0_f64.sqrt()
}

/// The bar, its section mirrored in `x = 7.5` when `mirror` (the wall then the edge's other
/// face), run 10 along z.
fn bar(mirror: bool) -> Brep {
    let doc = Document::default();
    let m = |x: f64, y: f64| Point2::new(if mirror { 15.0 - x } else { x }, y);
    let a = low(10.0);
    let (top, wall) = (
        [m(15.0, 2.0), m(0.0, 2.0)],
        Segment::arc(
            m(10.0, 2.0),
            m(0.0, 2.0),
            m(a, 0.0),
            if mirror {
                Sense::Reversed
            } else {
                Sense::Forward
            },
        ),
    );
    let mut segs = vec![
        Segment::line(m(a, 0.0), m(15.0, 0.0)),
        Segment::line(m(15.0, 0.0), m(15.0, 2.0)),
        Segment::line(top[0], top[1]),
        wall,
    ];
    if mirror {
        segs = segs.iter().rev().map(Segment::reversed).collect();
    }
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

/// The bored bar: the box with the circle about `(-10, 2)` taken away, run 10 along z.
fn bored() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let a = low(-10.0);
    let segs = vec![
        Segment::line(p(a, 0.0), p(15.0, 0.0)),
        Segment::line(p(15.0, 0.0), p(15.0, 2.0)),
        Segment::line(p(15.0, 2.0), p(0.0, 2.0)),
        Segment::arc(p(-10.0, 2.0), p(0.0, 2.0), p(a, 0.0), Sense::Reversed),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

/// `∮ x dy` along the arc about `(cx, ·)` of radius `rad` from angle `t0` to `t1`.
fn arc(cx: f64, rad: f64, t0: f64, t1: f64) -> f64 {
    let (s, d) = (fmath::sin, |t: f64| fmath::sin(2.0 * t));
    cx * rad * (s(t1) - s(t0)) + 0.5 * rad * rad * ((t1 - t0) + 0.5 * (d(t1) - d(t0)))
}

/// The volume of the bar whose wall is the circle about `(o, 2)` (`o` 10 or -10) once its
/// top edge at the wall is rounded `r` (module docs), for a round whose foot on the wall
/// lies below the bottom.
fn rounded(o: f64, r: f64) -> f64 {
    // the wall from the edge (angle `t0` about its axis) to the bottom (`tw`)
    let t0 = if o > 0.0 { PI } else { 0.0 };
    let tw = t0 + o.signum() * fmath::asin(0.2);
    // the section: the box less the part left of the wall, `∮ x dy` counter-clockwise
    let whole = 30.0 + arc(o, 10.0, t0, tw);
    // the ball's centre, `10 -+ r` from the axis, and where it crosses the bottom
    let d = 10.0 - o.signum() * r;
    let (cy, cx) = (2.0 - r, o - o.signum() * (d * d - r * r).sqrt());
    let tx = PI - fmath::asin(-cy / r);
    // the part taken: the top, the round to the bottom, the bottom, the wall
    let taken = (arc(cx, r, PI / 2.0, tx) + arc(o, 10.0, tw, t0)).abs();
    10.0 * (whole - taken)
}

/// The round of the edge at `x` along z on `body`, checked against [`rounded`].
fn rounds_on(body: &Brep, x: f64, o: f64, r: f64, what: &str) {
    let e = edge_at(body, Point3::new(x, 2.0, 5.0));
    let got = run(body, e, r).unwrap_or_else(|e| panic!("{what} {r}: {e:?}"));
    let out = &got.done.body;
    sound(out);
    let (v, want) = (vol(out), rounded(o, r));
    assert!((v - want).abs() <= 1e-9 * want, "{what} {r}: {v} != {want}");
    // the wall is used up: the top, the bottom, the right side, the two ends and the round,
    // on its exact cylinder
    assert_eq!(out.faces().len(), 6, "{what} {r}");
    let m = &got.made[0];
    assert!(matches!(
        out.face(m.face()).unwrap().surface(),
        Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-12
    ));
}

#[test]
fn a_round_past_its_cylinder_wall_runs_on_the_wall_continued() {
    for mirror in [false, true] {
        let body = bar(mirror);
        let x = if mirror { 15.0 } else { 0.0 };
        for r in [1.9, 3.0] {
            rounds_on(&body, x, 10.0, r, if mirror { "mirrored" } else { "bar" });
        }
    }
}

#[test]
fn a_round_past_a_bore_s_wall_runs_on_the_bore_continued() {
    let body = bored();
    for r in [3.0, 4.0] {
        rounds_on(&body, 0.0, -10.0, r, "bored");
    }
}

/// The ball's centre, its foot on the top and its foot on the wall's circle, for the ball of
/// radius `r` on the bar whose wall is the circle about `(o, 2)` (module docs).
fn ball(o: f64, r: f64) -> (Point2, Point2, Point2) {
    let d = 10.0 - o.signum() * r;
    let c = Point2::new(o - o.signum() * (d * d - r * r).sqrt(), 2.0 - r);
    let (vx, vy) = (c.x - o, c.y - 2.0);
    let l = (vx * vx + vy * vy).sqrt();
    let f = Point2::new(o + 10.0 * vx / l, 2.0 + 10.0 * vy / l);
    (c, Point2::new(c.x, 2.0), f)
}

/// `∮ x dy` along the line from `p` to `q`.
fn line(p: Point2, q: Point2) -> f64 {
    0.5 * (p.x + q.x) * (q.y - p.y)
}

/// The angle of `p` about `c`, taken within a half turn of `near`.
fn angle(c: Point2, p: Point2, near: f64) -> f64 {
    let mut t = fmath::atan2(p.y - c.y, p.x - c.x);
    while t - near > PI {
        t -= 2.0 * PI;
    }
    while near - t > PI {
        t += 2.0 * PI;
    }
    t
}

/// The volume of the bar whose wall is the circle about `(o, 2)` once its top edge at the
/// wall is rounded by the ball of radius `r`: its arc between its feet, or, for a foot on the
/// wall below the bottom, the round of [`rounded`].
fn taken_off(o: f64, r: f64) -> f64 {
    let t0 = if o > 0.0 { PI } else { 0.0 };
    let tw = t0 + o.signum() * fmath::asin(0.2);
    let whole = 30.0 + arc(o, 10.0, t0, tw);
    let (c, p, f) = ball(o, r);
    if f.y < 0.0 {
        return rounded(o, r);
    }
    let edge = Point2::new(0.0, 2.0);
    let axis = Point2::new(o, 2.0);
    let taken = line(edge, p)
        + arc(c.x, r, PI / 2.0, angle(c, f, PI / 2.0))
        + arc(o, 10.0, angle(axis, f, t0), t0);
    10.0 * (whole - taken.abs())
}

/// The volume of the bar whose wall is the circle about `(o, 2)` once its top edge at the
/// wall is chamfered `d`, measured on each face: `d` along the top to `(d, 2)`, and the chord
/// `d` round the wall's circle, a turn of `2 asin(d / 20)` about its axis. The chamfer is the
/// line between the two feet; a foot on the wall below the bottom puts it on the wall
/// continued, and the line runs to the bottom and the bottom on to the wall.
fn chamfered_off(o: f64, d: f64) -> f64 {
    let t0 = if o > 0.0 { PI } else { 0.0 };
    let tw = t0 + o.signum() * fmath::asin(0.2);
    let whole = 30.0 + arc(o, 10.0, t0, tw);
    let t = t0 + o.signum() * 2.0 * fmath::asin(d / 20.0);
    let f = Point2::new(o + 10.0 * fmath::cos(t), 2.0 + 10.0 * fmath::sin(t));
    let (edge, p) = (Point2::new(0.0, 2.0), Point2::new(d, 2.0));
    let taken = if f.y >= 0.0 {
        line(edge, p) + line(p, f) + arc(o, 10.0, t, t0)
    } else {
        let x = Point2::new(p.x + (f.x - p.x) * (-p.y) / (f.y - p.y), 0.0);
        line(edge, p) + line(p, x) + line(x, Point2::new(low(o), 0.0)) + arc(o, 10.0, tw, t0)
    };
    10.0 * (whole - taken.abs())
}

/// The radius of the ball whose feet on the top and the wall's circle lie `w` apart:
/// bisected on the feet's distance, which grows with the radius.
fn width_ball(o: f64, w: f64) -> f64 {
    let apart = |r: f64| {
        let (_, p, f) = ball(o, r);
        (p - f).length()
    };
    let (mut lo, mut hi) = (0.0, w);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if apart(mid) < w {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    hi
}

/// The top edge at the wall of `body` taken off with `size` and `section`, against `want`
/// (closed form) and `pin` (solidcore's volume at the current pin).
fn takes_off(body: &Brep, o: f64, size: &Size, section: Section, want: f64, pin: f64) {
    let e = edge_at(body, Point3::new(0.0, 2.0, 5.0));
    let got = run_as(body, e, size.clone(), section).unwrap_or_else(|e| panic!("{size:?}: {e:?}"));
    let out = &got.done.body;
    sound(out);
    let v = vol(out);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{o} {size:?}: {v} != {want}"
    );
    assert!(
        (v - pin).abs() <= 1e-9 * pin,
        "{o} {size:?}: {v} != pin {pin}"
    );
}

/// An equal chamfer on the bar and the bored bar is measured on each face, `d` along the top
/// and the chord `d` round the wall's circle ([`chamfered_off`]): on the wall, and past the
/// bottom (the wall continued, cut at the bottom). The pin builds the same volumes (to 1e-12;
/// pin `ba1011fe0d`, #25592, with all its fixes on).
#[test]
fn a_chamfer_on_a_cylinder_wall_ends_on_the_wall() {
    let cases = [
        (10.0, 1.5, 287.15850930690937),
        (10.0, 1.9, 280.11704691700237),
        (10.0, 3.0, 257.19453907242183),
        (10.0, 4.0, 236.32993161855447),
        (-10.0, 3.0, 263.26319992151247),
        (-10.0, 4.0, 244.49489742783277),
    ];
    let (bar, bore) = (bar(false), bored());
    for (o, d, pin) in cases {
        let body = if o > 0.0 { &bar } else { &bore };
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        takes_off(body, o, &size, Section::Chord, chamfered_off(o, d), pin);
    }
}

/// A chord-width round on the bar and the bored bar is the round whose feet on the top and
/// on the wall's circle lie the width apart, not across the edge's wedge: on the wall, and
/// past the bottom. The pin builds the same volumes (to 1e-12).
#[test]
fn a_chord_width_on_a_cylinder_wall_puts_its_feet_that_far_apart() {
    let cases = [
        (10.0, 1.5, 296.0872799299663),
        (10.0, 1.9, 294.4562083196264),
        (10.0, 3.0, 287.62065905099627),
        (10.0, 4.0, 278.89008391312905),
        (-10.0, 3.0, 292.64060472493736),
        (-10.0, 4.0, 286.4048115372942),
    ];
    let (bar, bore) = (bar(false), bored());
    for (o, w, pin) in cases {
        let body = if o > 0.0 { &bar } else { &bore };
        let want = taken_off(o, width_ball(o, w));
        takes_off(
            body,
            o,
            &Size::ChordWidth(mm(w)),
            Section::Circle,
            want,
            pin,
        );
    }
}

/// The bar whose top is a wall too: its section is the box `[0, 15] x [0, 4]` cut on the left
/// by the circle of radius 10 about `(10, 4)` and on top by the circle of radius 100 about
/// `(0, -96)`, both through the edge at `(0, 4)` with their axes along it; run 10 along z.
fn two_walled() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let a = 10.0 - 84.0_f64.sqrt();
    let yt = 9775.0_f64.sqrt() - 96.0;
    let segs = vec![
        Segment::line(p(a, 0.0), p(15.0, 0.0)),
        Segment::line(p(15.0, 0.0), p(15.0, yt)),
        Segment::arc(p(0.0, -96.0), p(15.0, yt), p(0.0, 4.0), Sense::Forward),
        Segment::arc(p(10.0, 4.0), p(0.0, 4.0), p(a, 0.0), Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

/// The two-walled bar's volume once its edge at `(0, 4)` is rounded `r`, for a round whose
/// foot on the left wall lies below the bottom. The ball's centre is `10 - r` from the left
/// wall's axis and `100 - r` from the top's, inside the edge's wedge; the section loses the
/// region between the left wall, the bottom, the round and the top, by Green's theorem.
fn two_walled_rounded(r: f64) -> f64 {
    let ((ax, ay), (bx, by)) = ((10.0, 4.0), (0.0, -96.0));
    let ang = |c: (f64, f64), q: (f64, f64)| fmath::atan2(q.1 - c.1, q.0 - c.0);
    let yt = 9775.0_f64.sqrt() - 96.0;
    let wall = arc(ax, 10.0, PI, PI + fmath::asin(0.4));
    let whole = arc(bx, 100.0, ang((bx, by), (15.0, yt)), PI / 2.0) + wall + 15.0 * yt;
    // the two offset circles' meet nearest the edge
    let (da, db) = (10.0 - r, 100.0 - r);
    let (ex, ey) = (bx - ax, by - ay);
    let l = fmath::hypot(ex, ey);
    let s = (da * da - db * db + l * l) / (2.0 * l);
    let h = (da * da - s * s).sqrt();
    let (mx, my) = (ax + ex * s / l, ay + ey * s / l);
    let c = [
        (mx - ey / l * h, my + ex / l * h),
        (mx + ey / l * h, my - ex / l * h),
    ]
    .into_iter()
    .filter(|c| c.0 - (c.1 - 4.0) > 0.0)
    .min_by(|p, q| fmath::hypot(p.0, p.1 - 4.0).total_cmp(&fmath::hypot(q.0, q.1 - 4.0)))
    .unwrap();
    let top = (bx + (c.0 - bx) * 100.0 / db, by + (c.1 - by) * 100.0 / db);
    let cross = (c.0 - (r * r - c.1 * c.1).sqrt(), 0.0);
    let taken = wall
        + arc(c.0, r, ang(c, cross) + 2.0 * PI, ang(c, top))
        + arc(bx, 100.0, ang((bx, by), top), PI / 2.0);
    10.0 * (whole - taken)
}

/// Both of the edge's faces are cylinders along it: the ball stands on the two circles
/// continued, its foot on the left wall below the bottom, and the round is cut at its crease
/// with the bottom.
#[test]
fn a_round_between_two_cylinder_walls_runs_on_both_continued() {
    let body = two_walled();
    for r in [3.0, 3.5] {
        let e = edge_at(&body, Point3::new(0.0, 4.0, 5.0));
        let got = run(&body, e, r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        let out = &got.done.body;
        sound(out);
        let (v, want) = (vol(out), two_walled_rounded(r));
        assert!((v - want).abs() <= 1e-9 * want, "{r}: {v} != {want}");
    }
}
