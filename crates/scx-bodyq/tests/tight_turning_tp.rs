// Written for solidcorex. Apache-2.0.
//! The tight box of an edge on a NURBS curve whose coordinate peaks where the curve nearly or
//! wholly stops (81 §22, TP-curve-b). The pin's `curve/curve/turning.rs` finds such peaks by
//! subdividing the derivative's numerator; scx's edge search (`tight.rs`) steps towards them by
//! interval Newton on the slope within one span and halves elsewhere, so each case here is judged against the peak in closed form: the box reaches it (never cuts
//! it) and exceeds it by at most the zone the edge is grown by.
//!
//! The curves crawl along x at 1e-7, run under weights from 1e-3 to 1e155, fold back on a
//! line, or sit on a span two ulps wide: the cases where a derivative test that refuses a
//! small `|C'|` or a rounded weight misses the top.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::tight_body_box;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeGeom, EdgeShape, RegionId, ShellRecord, VertexRecord};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_nurbs::{KnotVector, NurbsCurve};

fn nurbs(degree: usize, knots: &[f64], pts: &[[f64; 3]], w: Option<Vec<f64>>) -> Curve {
    Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(degree, knots.to_vec()).unwrap(),
            pts.to_vec(),
            w,
        )
        .unwrap(),
    ))
}

/// A wire body of one edge on `curve` over `[lo, hi]`.
fn wire(curve: &Curve, lo: f64, hi: f64) -> Brep {
    let mut d = Draft::new();
    let a = d.add_vertex(VertexRecord::new(curve.point(lo))).unwrap();
    let b = d.add_vertex(VertexRecord::new(curve.point(hi))).unwrap();
    let e = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: Extent1d::new(lo, hi).unwrap(),
            },
            [a, b],
        ))
        .unwrap();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    shell.wires.push(e);
    d.add_shell(shell).unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn body_box(body: &Brep) -> Extent3d {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    tight_body_box(body, &mut cx).unwrap()
}

/// The box of the edge, and the zone it is grown by.
fn boxed(curve: &Curve, lo: f64, hi: f64) -> (Extent3d, f64) {
    let body = wire(curve, lo, hi);
    (body_box(&body), body.resolution().zone().mm())
}

/// The box's top in z holds `peak` and exceeds it by at most three zones.
fn assert_top(what: &str, curve: &Curve, lo: f64, hi: f64, peak: f64) {
    let (bx, zone) = boxed(curve, lo, hi);
    let top = bx.max().z;
    assert!(
        top >= peak - 1e-12 * peak.abs(),
        "{what}: top {top} cuts the peak {peak}"
    );
    assert!(
        top <= peak + 3.0 * zone,
        "{what}: top {top} is past the peak {peak} by {:e}, over {:e}",
        top - peak,
        3.0 * zone
    );
}

/// `2^52`.
const T52: f64 = 4_503_599_627_370_496.0;

const CLAMPED: [f64; 6] = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];

/// A quadratic crawling along x at 1e-7 while z rises to 1/2 and falls: the peak is at
/// `t = 1/2`, where `|C'|^2 = 1e-14` (a derivative test that refuses a small `|C'|` misses it).
#[test]
fn a_peak_where_the_curve_nearly_stops_is_in_the_box() {
    let pts = [[0.0, 0.0, 0.0], [0.5e-7, 0.0, 1.0], [1e-7, 0.0, 0.0]];
    let c = nurbs(2, &CLAMPED, &pts, None);
    assert_top("polynomial", &c, 0.0, 1.0, 0.5);
    // Weights 1, 2, 1: z = 4t(1-t) / (1 + 2t(1-t)), 2/3 at t = 1/2.
    let r = nurbs(2, &CLAMPED, &pts, Some(vec![1.0, 2.0, 1.0]));
    assert_top("rational", &r, 0.0, 1.0, 2.0 / 3.0);
}

/// Equal weights of 1 and 1e155 are the same curve (the weight cancels), a quadratic with its
/// peak `z = 5e-5` at `t = 1/2`; a bound on the change that squares the smallest weight
/// overflows at the second.
#[test]
fn equal_huge_weights_keep_the_peak() {
    let pts = [[0.0, 0.0, 0.0], [5e-5, 0.0, 1e-4], [1e-4, 0.0, 0.0]];
    for w in [1.0, 1e155] {
        let c = nurbs(2, &CLAMPED, &pts, Some(vec![w; 3]));
        assert_top(&format!("weights {w}"), &c, 0.0, 1.0, 5e-5);
    }
}

/// Two rational Bezier pieces, the first with weights `wa, wb, wa` over z `5, 5 + dz, 5`: z is
/// flat to within rounding under heavy weight ratios, and its greatest value is
/// `(5 wa + (5 + dz) wb) / (wa + wb)` at `t = 1/2`. The second piece falls to 1.
#[test]
fn a_flat_piece_under_heavy_weights_reaches_its_value() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    for (wa, wb) in [(1.0, 100.0), (1.0, 1000.0), (1e-3, 1.0), (1e-3, 100.0)] {
        for dz in [0.0, 1e-13, 1e-10] {
            let pts = [
                [0.0, 0.0, 5.0],
                [0.5, 0.1, 5.0 + dz],
                [1.0, 0.0, 5.0],
                [1.5, 0.1, 3.0],
                [2.0, 0.0, 1.0],
            ];
            let w = vec![wa, wb, wa, wa, wa];
            let c = nurbs(2, &knots, &pts, Some(w));
            let peak = (5.0 * wa + (5.0 + dz) * wb) / (wa + wb);
            assert_top(&format!("weights {wa} {wb}, dz {dz}"), &c, 0.0, 2.0, peak);
        }
    }
}

/// Simple interior knots under end weights 100 against `wl` in between: z has a bump of `dz`
/// over `[1, 2.3]` whose three points all weigh `wl`, so z is there the quadratic of the stored
/// values; its peak (the vertex of its Bezier values `c0, c1, c2`,
/// `(c0 c2 - c1^2) / (c0 - 2 c1 + c2)`) is the greatest z. x and y crawl at 1e-7.
#[test]
fn heavy_end_weights_do_not_hide_a_bumps_peak() {
    for (wl, dz) in [(1.0, 1e-10), (1e-3, 1e-10), (1.0, 1e-7), (1e-3, 1e-7)] {
        let pts = [
            [0.0, 0.0, 5.0],
            [0.5e-7, 0.1e-7, 5.0],
            [1.0e-7, 0.0, 5.0 + dz],
            [1.5e-7, 0.1e-7, 5.0 + 0.37 * dz],
            [2.0e-7, 0.0, 5.0],
            [2.5e-7, 0.1e-7, 1.0],
        ];
        let w = vec![100.0, wl, wl, wl, wl, 100.0];
        let knots = [0.0, 0.0, 0.0, 1.0, 2.3, 3.1, 4.0, 4.0, 4.0];
        let c = nurbs(2, &knots, &pts, Some(w));
        // The piece over [1, 2.3]: the middle three points are a single quadratic Bezier piece
        // only between the knots, so find its peak on the curve itself, by the vertex of the
        // piece's Bezier values (z's three stored values here, equal weights, interior knots
        // blended by de Boor at the span ends).
        let z = |t: f64| c.point(t).z;
        // Golden section on [1, 2.3], the curve being unimodal in z there.
        let (mut a, mut b) = (1.0_f64, 2.3_f64);
        let g = 0.5 * (3.0 - 5.0_f64.sqrt());
        for _ in 0..200 {
            let (x1, x2) = (a + g * (b - a), b - g * (b - a));
            if z(x1) < z(x2) {
                a = x1;
            } else {
                b = x2;
            }
        }
        let peak = z(0.5 * (a + b));
        assert!(peak > 5.0, "wl {wl} dz {dz}: peak {peak}");
        let (bx, zone) = boxed(&c, 0.0, 4.0);
        let top = bx.max().z;
        assert!(
            top >= peak - 1e-15,
            "wl {wl} dz {dz}: top {top} cuts the peak {peak}"
        );
        assert!(
            top <= peak + 3.0 * zone,
            "wl {wl} dz {dz}: top {top} past the peak {peak}"
        );
    }
}

/// An unclamped quadratic (uniform knots 0..5, domain `[2, 3]`) crawling along x: with
/// `s = t - 2`, `z = 1/2 + s - s^2` peaks at 3/4 at `t = 5/2`.
#[test]
fn an_unclamped_curve_reaches_its_peak() {
    let pts = [[0.0, 0.0, 0.0], [0.5e-7, 0.0, 1.0], [1e-7, 0.0, 0.0]];
    let c = nurbs(2, &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0], &pts, None);
    assert_top("unclamped", &c, 2.0, 3.0, 0.75);
}

/// A span two ulps wide at `t = 2^52` has a double inside it where z peaks (1/2): the box over
/// the span holds that peak, as over the same curve on `[0, 2]`.
#[test]
fn a_span_two_ulps_wide_keeps_its_interior_peak() {
    let pts = [[0.0, 0.0, 0.0], [0.5, 0.0, 1.0], [1.0, 0.0, 0.0]];
    for (t0, t1) in [(0.0, 2.0), (T52, T52 + 2.0)] {
        let c = nurbs(2, &[t0, t0, t0, t1, t1, t1], &pts, None);
        assert_top(&format!("span {t0}"), &c, t0, t1, 0.5);
    }
}

/// A curve on the z axis that runs up, turns and runs back down: z goes
/// `0.336, 0.448, 0.412, -0.129, -0.388` over a quadratic with knots at `0.324` and `0.897`.
/// The tangent is along z wherever it moves, so a test that looks for a tangent square to z
/// finds nothing; the peak, 0.4367128727741329 (exact rational arithmetic on these controls,
/// by the pin's own record), is the box's top and the least z is the end's.
#[test]
fn a_curve_that_turns_back_on_its_line_reaches_its_peak() {
    let z = [
        0.336_409_316_230_782_1,
        0.448_428_932_357_200_6,
        0.412_240_069_159_368_5,
        -0.128_554_999_916_893,
        -0.388_250_346_477_554_63,
    ];
    let knots = [
        0.0,
        0.0,
        0.0,
        0.324_471_410_413_183_8,
        0.897_412_383_425_158_5,
        1.0,
        1.0,
        1.0,
    ];
    let pts: Vec<[f64; 3]> = z.iter().map(|&z| [0.0, 0.0, z]).collect();
    let c = nurbs(2, &knots, &pts, None);
    let (bx, zone) = boxed(&c, 0.0, 1.0);
    let peak = 0.436_712_872_774_132_9;
    assert!(
        bx.max().z >= peak - 1e-15,
        "top {} cuts the peak",
        bx.max().z
    );
    assert!(
        bx.max().z <= peak + 3.0 * zone,
        "top {} past the peak",
        bx.max().z
    );
    assert!(bx.min().z <= z[4] + 1e-15 && bx.min().z >= z[4] - 3.0 * zone);
}

/// A clamped quadratic continues past its end knots as its end polynomial piece, and the box of
/// an edge over such an interval reaches that piece's extremes (closed forms): the quadratic
/// `(0,0,0), (1,0,1), (2,0,1.2)` on `[0, 1]` has `z = 2t - 0.8t^2`, greatest, 1.25, at
/// `t = 1.25` over `[0, 2]`; the same points reversed peak at `t = -0.25` over `[-1, 1]`.
#[test]
fn a_box_past_the_knots_of_one_span_reaches_the_continued_pieces_extremes() {
    let up = [[0.0, 0.0, 0.0], [1.0, 0.0, 1.0], [2.0, 0.0, 1.2]];
    let c = nurbs(2, &CLAMPED, &up, None);
    assert_top("past the last knot", &c, 0.0, 2.0, 1.25);
    let down = [[2.0, 0.0, 1.2], [1.0, 0.0, 1.0], [0.0, 0.0, 0.0]];
    let c = nurbs(2, &CLAMPED, &down, None);
    assert_top("before the first knot", &c, -1.0, 1.0, 1.25);
}

/// The two-span curve (knots `0, 0, 0, 1, 2, 2, 2`, `x = t`, `z = 1 - t - t^2` on `[0, 1]` and
/// `z = -1 - 3s + s^2`, `s = t - 1`, on `[1, 2]`; Bezier values of z `1, 1/2, -1` then
/// `-1, -5/2, -3`, so the controls are z `1, 1/2, -5/2, -3` at x `0, 1/2, 3/2, 2`): over
/// `[-1, 3]` each end piece continues, z greatest, 1.25, at `t = -0.5` and least, -3.25, at
/// `t = 2.5`. The curve itself evaluates there (`z(-0.5) = 1.25`), but the box found 1.00001
/// and -3.00001: the single-span cases above reach their continued peaks.
#[test]
#[ignore = "bug: the tight box of an edge past the domain of a multi-span NURBS curve cuts the end pieces' continuations"]
fn a_box_past_the_knots_of_two_spans_reaches_each_continued_extreme() {
    let two = [
        [0.0, 0.0, 1.0],
        [0.5, 0.0, 0.5],
        [1.5, 0.0, -2.5],
        [2.0, 0.0, -3.0],
    ];
    let c = nurbs(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0], &two, None);
    assert_eq!((c.point(-0.5).z, c.point(2.5).z), (1.25, -3.25));
    assert_top("first piece continued", &c, -1.0, 3.0, 1.25);
    let (bx, zone) = boxed(&c, -1.0, 3.0);
    assert!(
        bx.min().z <= -3.25 + 1e-12 && bx.min().z >= -3.25 - 3.0 * zone,
        "{}",
        bx.min().z
    );
}

/// A coil's edge as the helix sweep makes it (PF1689): a rational quadratic of many arcs,
/// here 24 arcs of 45 degrees on a circle of radius 20 about z, rising 1 in z per arc
/// (three turns). Each side in x and y is reached at an arc's middle or end, so it is the
/// radius; the search reads each arc's control hull once and solves for the turning point
/// in the arcs whose hull passes it, so the whole body is boxed in under 256 cells
/// (halving each turning point down to the tolerance took over 4096).
#[test]
fn a_coils_rational_edge_is_boxed_by_its_turning_points_in_a_few_cells() {
    let (r, arcs) = (20.0, 24usize);
    let step = std::f64::consts::FRAC_PI_4;
    let (mut pts, mut w, mut knots) = (Vec::new(), Vec::new(), vec![0.0; 3]);
    for i in 0..arcs {
        let a0 = step * i as f64;
        let am = a0 + 0.5 * step;
        let z0 = i as f64;
        if i == 0 {
            pts.push([r * fmath::cos(a0), r * fmath::sin(a0), z0]);
            w.push(1.0);
        }
        // The middle point of a 45 degree arc: at radius r / cos(22.5), weight cos(22.5).
        let c = fmath::cos(0.5 * step);
        pts.push([r / c * fmath::cos(am), r / c * fmath::sin(am), z0 + 0.5]);
        w.push(c);
        let a1 = a0 + step;
        pts.push([r * fmath::cos(a1), r * fmath::sin(a1), z0 + 1.0]);
        w.push(1.0);
        if i + 1 < arcs {
            knots.extend([(i + 1) as f64; 2]);
        }
    }
    knots.extend([arcs as f64; 3]);
    let c = nurbs(2, &knots, &pts, Some(w));
    let body = wire(&c, 0.0, arcs as f64);
    let zone = body.resolution().zone().mm();
    let doc = Document::default();
    let settings = Settings::new().with_budget(1 << 8);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let bx = tight_body_box(&body, &mut cx).unwrap();
    let (lo, hi) = (bx.min(), bx.max());
    for (side, truth) in [
        (hi.x, r),
        (-lo.x, r),
        (hi.y, r),
        (-lo.y, r),
        (hi.z, arcs as f64),
        (-lo.z, 0.0),
    ] {
        assert!(
            side >= truth - 1e-12 * truth && side <= truth + 3.0 * zone,
            "side {side} against {truth} ({bx:?})"
        );
    }
}
