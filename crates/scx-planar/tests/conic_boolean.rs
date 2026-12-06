// Written for solidcorex. Apache-2.0.
//! The exact region Boolean of ellipse and hyperbola arcs (PF1378): each is an exact conic
//! atom, so [`boolean`] takes them, every crossing the certified isolation finds is a cut
//! (chords no longer hide one between two samples), and the answer is exact (`basis` none).
//! Judged by closed-form areas.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]
// The closed forms the answers are judged by use std's libm: they are truths, not results.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Region, RegionOp, RegionPiece, Segment, boolean};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Region {
    let pts = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    Region::new(segs, vec![], res()).unwrap()
}

/// The ellipse about `c` with semi-axis `major` and the other `ratio |major|`, as two halves.
fn ellipse_at(c: Point2, major: Vec2, ratio: f64) -> Region {
    let (e0, e1) = (
        p(c.x + major.x, c.y + major.y),
        p(c.x - major.x, c.y - major.y),
    );
    let half =
        |from: Point2, to: Point2| Segment::ellipse(c, major, ratio, [from, to], Sense::Forward);
    Region::new(vec![half(e0, e1), half(e1, e0)], vec![], res()).unwrap()
}

fn ellipse(a: f64, b: f64) -> Region {
    ellipse_at(p(0.0, 0.0), Vec2::new(a, 0.0), b / a)
}

fn circle(c: Point2, r: f64) -> Region {
    Region::new(vec![Segment::circle(c, r, Sense::Forward)], vec![], res()).unwrap()
}

fn run(a: &Region, b: &Region, op: RegionOp) -> Vec<RegionPiece> {
    boolean(
        &[a],
        &[b],
        op,
        res(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn area(pieces: &[RegionPiece]) -> f64 {
    pieces.iter().map(|q| q.region.area()).sum()
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

/// Every answer is exact.
fn exact(pieces: &[RegionPiece]) {
    assert!(pieces.iter().all(|q| q.basis.is_none()));
}

#[test]
fn the_exact_boolean_takes_an_ellipse_and_a_line_cut_has_the_closed_form_area() {
    // x in [-1, 1] inside x^2/4 + 4y^2 <= 1: 2 (asin(1/2) + (1/2) sqrt(3) / 2)
    let truth = 2.0 * (core::f64::consts::FRAC_PI_6 + 0.25 * 3.0_f64.sqrt());
    let i = run(
        &ellipse(2.0, 0.5),
        &rect(-1.0, -1.0, 1.0, 1.0),
        RegionOp::Intersect,
    );
    exact(&i);
    assert_eq!(i.len(), 1);
    assert!(close(area(&i), truth), "{}", area(&i));
    let s = run(
        &ellipse(2.0, 0.5),
        &rect(-1.0, -1.0, 1.0, 1.0),
        RegionOp::Subtract,
    );
    exact(&s);
    assert_eq!(s.len(), 2);
    assert!(close(area(&s), PI - truth), "{}", area(&s));
}

#[test]
fn a_tilted_ellipse_is_halved_by_any_line_through_its_centre() {
    let (c, a, ratio) = (p(1.0, 2.0), 3.0, 0.4);
    let t = 0.5_f64;
    let e = ellipse_at(c, Vec2::new(a * t.cos(), a * t.sin()), ratio);
    let whole = PI * a * a * ratio;
    assert!(close(e.area(), whole));
    let upper = run(&e, &rect(-5.0, 2.0, 6.0, 9.0), RegionOp::Intersect);
    exact(&upper);
    assert_eq!(upper.len(), 1);
    assert!(close(area(&upper), 0.5 * whole), "{}", area(&upper));
}

#[test]
fn an_ellipse_less_a_circle_inside_it_and_a_union_with_a_far_box() {
    let d = run(
        &ellipse(3.0, 2.0),
        &circle(p(0.5, 0.0), 1.0),
        RegionOp::Subtract,
    );
    exact(&d);
    assert_eq!(d.len(), 1);
    assert_eq!(d[0].region.holes().len(), 1);
    assert!(close(area(&d), 6.0 * PI - PI), "{}", area(&d));
    // nothing cuts the ellipse: its whole loop is traced back as two exact halves
    let u = run(
        &ellipse(3.0, 2.0),
        &rect(10.0, 0.0, 11.0, 1.0),
        RegionOp::Union,
    );
    exact(&u);
    assert_eq!(u.len(), 2);
    assert!(close(area(&u), 6.0 * PI + 1.0), "{}", area(&u));
    let round = u
        .iter()
        .find(|q| q.region.outer().segments().len() == 2)
        .unwrap();
    assert!(
        round
            .region
            .outer()
            .segments()
            .iter()
            .all(|s| matches!(s, Segment::Ellipse { .. }))
    );
}

#[test]
fn two_crossed_ellipses_share_the_closed_form_area() {
    // x^2/a^2 + y^2/b^2 <= 1 and x^2/b^2 + y^2/a^2 <= 1 share 4 a b atan(b / a)
    let (a, b) = (2.0, 1.0);
    let flat = ellipse(a, b);
    let tall = ellipse_at(p(0.0, 0.0), Vec2::new(0.0, a), b / a);
    let i = run(&flat, &tall, RegionOp::Intersect);
    exact(&i);
    assert_eq!(i.len(), 1);
    let truth = 4.0 * a * b * (b / a).atan();
    assert!(close(area(&i), truth), "{} {truth}", area(&i));
    let u = run(&flat, &tall, RegionOp::Union);
    exact(&u);
    assert!(close(area(&u), 2.0 * PI * a * b - truth), "{}", area(&u));
}

#[test]
fn two_ellipses_crossing_near_tangentially() {
    // the second's bottom is 1e-3 into the first's top: two crossings close together
    let lower = ellipse(2.0, 1.0);
    let upper = ellipse_at(p(0.0, 1.999), Vec2::new(2.0, 0.0), 0.5);
    let i = run(&lower, &upper, RegionOp::Intersect);
    let u = run(&lower, &upper, RegionOp::Union);
    exact(&i);
    exact(&u);
    assert_eq!(i.len(), 1);
    assert_eq!(u.len(), 1);
    let (ai, au) = (area(&i), area(&u));
    assert!(ai > 0.0 && ai < 1e-3, "{ai}");
    assert!(close(ai + au, 4.0 * PI), "{ai} {au}");
    // the lens: two equal caps of depth 5e-4 of curvature radius a^2 / b = 4 near the top,
    // each about (4 / 3) sqrt(2 R) h^(3/2)
    let cap = 4.0 / 3.0 * (8.0_f64).sqrt() * 5e-4_f64.powf(1.5);
    assert!((ai - 2.0 * cap).abs() <= 0.01 * ai, "{ai} {}", 2.0 * cap);
}

#[test]
fn a_circle_crossing_an_ellipse_between_two_chord_samples_is_seen() {
    // A small circle dips 1e-4 into the ellipse x^2/4 + y^2 <= 1 at theta = pi/2 + pi/96,
    // half way between two of the 96 samples the chords drew it by: the chord there runs
    // about 5e-4 inside the curve, so chords missed it.
    let (a, b) = (2.0, 1.0);
    let th = FRAC_PI_2 + PI / 96.0;
    let at = p(a * th.cos(), b * th.sin());
    let (nx, ny) = (b * th.cos(), a * th.sin());
    let n = nx.hypot(ny);
    let (r, depth) = (0.01, 1e-4);
    let c = p(at.x + nx / n * (r - depth), at.y + ny / n * (r - depth));
    let i = run(&ellipse(a, b), &circle(c, r), RegionOp::Intersect);
    exact(&i);
    assert_eq!(i.len(), 1);
    let ai = area(&i);
    // a lens of depth 1e-4 against curvature radii 0.01 and about 4: the circle's own cap of
    // that depth less about a tenth of a percent (relative curvature 1/0.01 + 1/4)
    let h = depth;
    let circle_cap = r * r * (1.0 - h / r).acos() - (r - h) * (2.0 * r * h - h * h).sqrt();
    assert!(
        ai < circle_cap && ai > 0.99 * circle_cap,
        "{ai} {circle_cap}"
    );
    let d = run(&circle(c, r), &ellipse(a, b), RegionOp::Subtract);
    assert!(close(area(&d) + ai, PI * r * r), "{}", area(&d));
}

/// The arc of the hyperbola `y^2 - x^2 = 1` for `x = sinh s`, `s` in `[-h, h]`, as its
/// rational quadratic: apex `(0, 1 / cosh h)`, weight `cosh h`.
fn hyperbola_cap(h: f64) -> Region {
    let (sh, ch) = (h.sinh(), h.cosh());
    let arc = Segment::hyperbola(p(sh, ch), p(0.0, 1.0 / ch), p(-sh, ch), ch).unwrap();
    // the arc runs right to left under the chord; back along the chord
    let chord = Segment::line(p(-sh, ch), p(sh, ch));
    Region::new(vec![arc, chord], vec![], res()).unwrap()
}

#[test]
fn a_hyperbola_arc_is_an_exact_atom() {
    let h = 1.2_f64;
    let cap = hyperbola_cap(h);
    // between the chord y = cosh h and the branch: sinh h cosh h - h
    let whole = h.sinh() * h.cosh() - h;
    assert!(close(cap.area(), whole), "{}", cap.area());
    let right = run(&cap, &rect(0.0, 0.0, 5.0, 5.0), RegionOp::Intersect);
    exact(&right);
    assert_eq!(right.len(), 1);
    assert!(close(area(&right), 0.5 * whole), "{}", area(&right));
    assert!(
        right[0]
            .region
            .outer()
            .segments()
            .iter()
            .any(|s| matches!(s, Segment::Hyperbola { .. }))
    );
    // a box below y = 1.5 cuts the branch twice, at x = +- sqrt(1.25)
    let low = run(&cap, &rect(-5.0, 0.0, 5.0, 1.5), RegionOp::Intersect);
    exact(&low);
    assert_eq!(low.len(), 1);
    let x = 1.25_f64.sqrt();
    let truth = 2.0 * 1.5 * x - (x * (1.0 + x * x).sqrt() + x.asinh());
    assert!(close(area(&low), truth), "{} {truth}", area(&low));
}
