// Written for solidcorex. Apache-2.0.
//! Traced freeform silhouettes against closed forms (research 74 HL4): NURBS images of a
//! sphere, a cylinder and a torus against their analytic silhouettes, a bilinear patch
//! against its line, and freeform bumps against `n · d = 0` and a dense sign scan. Never
//! against the pin's output.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::similar_names,
    clippy::many_single_char_names
)]

use std::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_hlr::{
    HlrError, Refusal, SilhouetteCurve, TracedSilhouette, View, silhouettes, trace_silhouettes,
};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Sphere, Surface};
use scx_testkit::bodies::made::torus;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn acc(x: f64) -> Accuracy {
    Accuracy::new(mm(x)).unwrap()
}

fn unit(d: Vec3) -> UnitVec3 {
    d.normalized().unwrap()
}

fn tilted(o: Point3) -> Frame {
    Frame::new(o, v(0.3, -0.5, 0.8), v(1.0, 0.2, 0.1)).unwrap()
}

fn unit_square() -> Extent2d {
    Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
}

/// Directions in general position.
fn directions() -> Vec<Vec3> {
    vec![
        v(1.0, 1.0, 1.0),
        v(1.0, -2.0, 0.5),
        v(-0.3, 0.7, -2.0),
        v(-1.0, 0.4, 0.1),
        v(0.2, 1.0, -0.15),
    ]
}

fn trace(s: &Surface, over: &Extent2d, d: Vec3, a: f64) -> Vec<TracedSilhouette> {
    trace_silhouettes(
        s,
        over,
        unit(d),
        acc(a),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap()
}

fn nurbs_of(s: &Surface, over: &Extent2d) -> Surface {
    Surface::Nurbs(Arc::new(s.to_nurbs(over).unwrap()))
}

/// The distance from `q` to the polyline of `t`.
fn to_polyline(t: &TracedSilhouette, q: Point3) -> f64 {
    let pts = t.curve().points();
    let mut best = f64::INFINITY;
    for w in pts.windows(2) {
        let (a, b) = (p(w[0][0], w[0][1], w[0][2]), p(w[1][0], w[1][1], w[1][2]));
        let ab = b - a;
        let l2 = ab.length_squared();
        let lam = if l2 > 0.0 {
            ((q - a).dot(ab) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        best = best.min(q.distance(a + ab * lam));
    }
    best
}

/// Points of every curve: its vertices and its chords' midpoints.
fn samples(t: &TracedSilhouette) -> Vec<Point3> {
    let r = t.range();
    let n = 4 * t.curve().points().len();
    (0..=n)
        .map(|i| t.point(r.min() + r.length() * i as f64 / n as f64))
        .collect()
}

fn total_length(ts: &[TracedSilhouette]) -> f64 {
    ts.iter().map(TracedSilhouette::length).sum()
}

// ---- spheres -------------------------------------------------------------------------------

/// A NURBS sphere's traced silhouette is its great circle normal to the sight: every point
/// within the deviation of the circle, every point of the circle within it of a curve, the
/// lengths adding to the circumference. The poles are collapsed edges, divided out.
#[test]
fn a_nurbs_sphere_traces_its_great_circle() {
    let c = p(1.0, -2.0, 3.0);
    let r = 2.5;
    let sphere = Surface::Sphere(Sphere::new(tilted(c), mm(r), Sense::Forward).unwrap());
    let s = nurbs_of(&sphere, &unit_square());
    for a in [1e-3, 1e-6] {
        for d in directions() {
            let dn = *unit(d);
            let got = trace(&s, &unit_square(), d, a);
            assert!(!got.is_empty(), "{d:?}");
            let off_circle = |q: Point3| {
                let rel = q - c;
                let h = rel.dot(dn);
                let rho = (rel - dn * h).length();
                fmath::hypot(rho - r, h)
            };
            for t in &got {
                assert!(
                    t.deviation().mm() <= a * (1.0 + 1e-9),
                    "{:?}",
                    t.deviation()
                );
                for q in samples(t) {
                    let e = off_circle(q);
                    assert!(e <= t.deviation().mm() + 1e-12, "{e} > {:?}", t.deviation());
                }
            }
            // Every point of the circle near a curve.
            let (x, y) = {
                let any = if dn.x.abs() < 0.9 {
                    v(1.0, 0.0, 0.0)
                } else {
                    v(0.0, 1.0, 0.0)
                };
                let x = *(any - dn * any.dot(dn)).normalized().unwrap();
                (x, dn.cross(x))
            };
            let worst = got.iter().map(|t| t.deviation().mm()).fold(0.0, f64::max);
            for i in 0..256 {
                let th = TAU * f64::from(i) / 256.0;
                let (st, ct) = fmath::sin_cos(th);
                let q = c + (x * ct + y * st) * r;
                let near = got
                    .iter()
                    .map(|t| to_polyline(t, q))
                    .fold(f64::INFINITY, f64::min);
                assert!(near <= worst + 1e-12, "{d:?} {th}: {near}");
            }
            let l = total_length(&got);
            assert!((l - TAU * r).abs() <= 2.0 * a + 1e-9, "{d:?}: {l}");
        }
    }
}

// ---- cylinders -----------------------------------------------------------------------------

/// A NURBS cylinder's silhouette is its two generators across the sight: open curves from
/// rim to rim at the radius, the normal there normal to the sight.
#[test]
fn a_nurbs_cylinder_traces_two_generators() {
    let f = tilted(p(0.5, 0.25, -1.0));
    let r = 1.5;
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
    // `u` is the arc length, over the whole turn.
    let over = Extent2d::from_bounds(0.0, 0.0, TAU * r, 4.0).unwrap();
    let s = nurbs_of(&cyl, &over);
    for d in directions() {
        let dn = *unit(d);
        // The axis along the sight's direction has no generator; these are all across.
        let got = trace(&s, &over, d, 1e-6);
        let mut generators = 0;
        for t in &got {
            assert!(!t.closed());
            let dev = t.deviation().mm();
            for q in samples(t) {
                let rel = q - f.origin();
                let h = rel.dot(*f.z());
                let radial = rel - *f.z() * h;
                assert!((radial.length() - r).abs() <= dev + 1e-12);
                // The normal is radial: normal to the sight within the deviation's angle.
                assert!(radial.dot(dn).abs() <= dev + 1e-12, "{}", radial.dot(dn));
            }
            generators += 1;
        }
        // A generator may cross the u seam's rim only at its ends.
        assert!(generators >= 2, "{d:?}: {generators}");
        let l = total_length(&got);
        assert!((l - 8.0).abs() <= 1e-6, "{d:?}: {l}");
    }
}

// ---- tori ----------------------------------------------------------------------------------

/// A NURBS torus's traced silhouette against the analytic torus's contour
/// (`TorusContour`), both ways.
#[test]
fn a_nurbs_torus_traces_its_contour() {
    let doc = Document::default();
    let f = tilted(p(-2.0, 0.5, 3.0));
    let body = torus(&f, mm(3.0), mm(1.25), &doc).unwrap().body;
    let face = body.faces().next().unwrap();
    let analytic = face.surface().clone();
    assert!(matches!(analytic, Surface::Torus(_)));
    let uv = unit_square();
    let s = nurbs_of(&analytic, &uv);
    for d in directions() {
        let w = View::new(
            d,
            if d.z.abs() < 0.9 {
                v(0.0, 0.0, 1.0)
            } else {
                v(1.0, 0.0, 0.0)
            },
        )
        .unwrap();
        let doc = Document::default();
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let stop = Stop::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let truth = silhouettes(&body, &w, &mut cx).unwrap();
        let contours: Vec<_> = truth
            .curves
            .iter()
            .filter_map(|c| match &c.curve {
                SilhouetteCurve::Torus(t) => Some(t.clone()),
                _ => None,
            })
            .collect();
        if contours.len() != 2 {
            continue;
        }
        let got = trace(&s, &uv, d, 1e-5);
        assert!(!got.is_empty());
        // The distance from `q` to the contours: dense samples refined by golden section.
        let n = 2048_u32;
        let h = TAU / f64::from(n);
        let dense: Vec<Vec<Point3>> = contours
            .iter()
            .map(|c| (0..n).map(|k| c.point(h * f64::from(k))).collect())
            .collect();
        let to_contour = |q: Point3| {
            let mut best = f64::INFINITY;
            for (c, pts) in contours.iter().zip(&dense) {
                let k = (0..pts.len())
                    .min_by(|&a, &b| q.distance(pts[a]).total_cmp(&q.distance(pts[b])))
                    .unwrap();
                let dist = |th: f64| q.distance(c.point(th));
                let (mut lo, mut hi) = (h * k as f64 - h, h * k as f64 + h);
                for _ in 0..60 {
                    let m1 = lo + (hi - lo) * 0.382;
                    let m2 = lo + (hi - lo) * 0.618;
                    if dist(m1) < dist(m2) {
                        hi = m2;
                    } else {
                        lo = m1;
                    }
                }
                best = best.min(dist(0.5 * (lo + hi)));
            }
            best
        };
        for t in &got {
            let dev = t.deviation().mm();
            assert!(dev <= 1e-5 * (1.0 + 1e-9));
            for q in samples(t).into_iter().step_by(7) {
                let e = to_contour(q);
                assert!(e <= dev + 1e-11, "{d:?}: {e} > {dev}");
            }
        }
        let worst = got.iter().map(|t| t.deviation().mm()).fold(0.0, f64::max);
        for c in &contours {
            for i in 0..128 {
                let q = c.point(TAU * f64::from(i) / 128.0);
                let near = got
                    .iter()
                    .map(|t| to_polyline(t, q))
                    .fold(f64::INFINITY, f64::min);
                assert!(near <= worst + 1e-11, "{d:?}: {near}");
            }
        }
    }
}

// ---- patches and planes (ported from the pin's surface_silhouette tests) -------------------

fn bilinear(c: [[f64; 3]; 4]) -> Surface {
    // Points row-major, `u` index first: (0,0), (0,1), (1,0), (1,1).
    Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(2, 2, vec![c[0], c[3], c[1], c[2]]).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

fn flat() -> Surface {
    bilinear([
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.0],
    ])
}

/// The pin's twisted patch, `z = 0.5 - x y / 50` over `[-5, 5]²`.
fn twisted_patch() -> Surface {
    bilinear([
        [-5.0, -5.0, 0.0],
        [5.0, -5.0, 1.0],
        [5.0, 5.0, 0.0],
        [-5.0, 5.0, 1.0],
    ])
}

/// A plane seen edge-on across its net's rulings is all silhouette: refused by name (the
/// pin: every point lies on the curve).
#[test]
fn a_plane_seen_edge_on_is_refused() {
    let r = trace_silhouettes(
        &flat(),
        &unit_square(),
        unit(v(1.0, 1.0, 0.0)),
        acc(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap_err();
    assert_eq!(r.why, Refusal::EdgeOn);
    assert!(r.at.z.abs() < 1e-12);
}

/// PF1928: a plane seen along one of its net's rulings is an extrusion along the sight: its
/// image is a segment, the image of its edges, so it has no silhouette (as an analytic
/// plane), along either parameter.
#[test]
fn a_plane_seen_along_its_rulings_has_none() {
    for d in [v(1.0, 0.0, 0.0), v(0.0, -1.0, 0.0)] {
        let mut budget = Budget::unlimited();
        let got = trace_silhouettes(
            &flat(),
            &unit_square(),
            unit(d),
            acc(1e-6),
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        assert!(got.is_empty());
        // Decided on the net, before any square.
        assert_eq!(budget.used(), 0);
    }
}

/// A plane seen from above or obliquely has no silhouette (the pin: no point on the curve,
/// and a normal cone around the plane's normal culls the patch).
#[test]
fn a_plane_seen_from_above_or_obliquely_has_none() {
    for d in [v(0.0, 0.0, 1.0), v(0.3, 0.2, 1.0), v(0.0, 1.0, 1.0)] {
        let mut budget = Budget::unlimited();
        let got = trace_silhouettes(
            &flat(),
            &unit_square(),
            unit(d),
            acc(1e-6),
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
        .unwrap();
        assert!(got.is_empty());
        // One square, dropped by its sign.
        assert_eq!(budget.used(), 1);
    }
}

/// PF1912: a face's box ending a rounding past a knot (a thread's flank whose box starts
/// 2e-14 before its knot) leaves a sliver cell whose field is below its rounding everywhere,
/// once read as seen edge-on. The sliver is ruled and lies within the trace's floor of its
/// rim, so it is left out: the twisted patch's line is traced from the knot, as over the
/// box from the knot itself, either end.
#[test]
fn a_sliver_cell_at_the_box_s_end_is_no_region_seen_edge_on() {
    // the twisted patch with a knot at u = 1/2 (x = 0): rows at x = -5, 0, 5
    let z = |x: f64, y: f64| 0.5 - x * y / 50.0;
    let row = |x: f64| [[x, -5.0, z(x, -5.0)], [x, 5.0, z(x, 5.0)]];
    let pts: Vec<[f64; 3]> = [row(-5.0), row(0.0), row(5.0)].concat();
    let s = Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(3, 2, pts).unwrap(),
            None,
        )
        .unwrap(),
    ));
    // the box a rounding past the knot, the box from the knot, and the line's x range
    let ends = [
        ([0.5 - 2e-14, 1.0], [0.5, 1.0], [0.0, 5.0]),
        ([0.0, 0.5 + 2e-14], [0.0, 0.5], [-5.0, 0.0]),
    ];
    for ([lo, hi], [e0, e1], want_x) in ends {
        let sliver = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
        let exact = Extent2d::from_bounds(e0, 0.0, e1, 1.0).unwrap();
        for k in [0.0, 0.3, -0.7] {
            let got = trace(&s, &sliver, v(1.0, k, 0.0), 1e-9);
            let base = trace(&s, &exact, v(1.0, k, 0.0), 1e-9);
            assert_eq!(got.len(), 1, "{k}");
            assert_eq!(base.len(), 1, "{k}");
            let t = &got[0];
            for q in samples(t) {
                assert!((q.y + k * q.x).abs() <= 1e-9, "{k}: {q:?}");
            }
            let (a, b) = (t.point(t.range().min()), t.point(t.range().max()));
            let (x0, x1) = (a.x.min(b.x), a.x.max(b.x));
            assert!(
                (x0 - want_x[0]).abs() <= 1e-9 && (x1 - want_x[1]).abs() <= 1e-9,
                "{k}: {x0} {x1}"
            );
            assert_eq!(t.curve().points(), base[0].curve().points(), "{k}");
        }
    }
}

/// The same sliver on a surface of degree 2 along it, rational (a lofted tube's quarter
/// whose box ends a rounding past its knot, the census's sweeps 1140): the weights across
/// the sliver differ by a rounding, so it lies within the floor of its rim and is left out.
/// The sphere's great circle is traced from the knot, as over the box from the knot itself.
#[test]
fn a_rational_sliver_cell_at_the_box_s_end_is_no_region_seen_edge_on() {
    let sphere =
        Surface::Sphere(Sphere::new(tilted(p(1.0, -2.0, 3.0)), mm(2.5), Sense::Forward).unwrap());
    let Surface::Nurbs(n) = nurbs_of(&sphere, &unit_square()) else {
        panic!("a NURBS sphere")
    };
    let s = Surface::Nurbs(n.clone());
    let dom = n.domain();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let (lo, hi) = match axis {
            ParamAxis::U => (n.domain().x_min(), n.domain().x_max()),
            ParamAxis::V => (n.domain().y_min(), n.domain().y_max()),
        };
        let knots: Vec<f64> = n
            .knot_vector(axis)
            .breakpoints()
            .map(|(k, _)| k)
            .filter(|&k| k > lo && k < hi)
            .collect();
        assert!(!knots.is_empty(), "{axis:?}");
        for &k in &knots {
            for (a, b, e0, e1) in [(lo, k + 2e-14, lo, k), (k - 2e-14, hi, k, hi)] {
                let boxed = |a: f64, b: f64| match axis {
                    ParamAxis::U => Extent2d::from_bounds(a, dom.y_min(), b, dom.y_max()).unwrap(),
                    ParamAxis::V => Extent2d::from_bounds(dom.x_min(), a, dom.x_max(), b).unwrap(),
                };
                for d in [v(0.0, 0.0, -1.0), v(0.0, 1.0, 0.0), v(-1.0, 1.0, -1.0)] {
                    let got = trace(&s, &boxed(a, b), d, 1e-6);
                    let base = trace(&s, &boxed(e0, e1), d, 1e-6);
                    assert_eq!(got.len(), base.len(), "{axis:?} {k} {d:?}");
                    for (g, b) in got.iter().zip(&base) {
                        assert_eq!(g.curve().points(), b.curve().points(), "{axis:?} {k} {d:?}");
                    }
                }
            }
        }
    }
}

/// The twisted patch seen from the side: the silhouette is the line `y = -k x` on the
/// saddle (`n · d ∝ y + k x`), from rim to rim; seen from nearly above, none.
#[test]
fn the_twisted_patch_shows_its_line() {
    let s = twisted_patch();
    for k in [0.0, 0.3, -1.7] {
        let got = trace(&s, &unit_square(), v(1.0, k, 0.0), 1e-9);
        assert_eq!(got.len(), 1, "{k}");
        let t = &got[0];
        assert!(!t.closed());
        for q in samples(t) {
            assert!((q.y + k * q.x).abs() <= 1e-9, "{k}: {q:?}");
            assert!((q.z - (0.5 - q.x * q.y / 50.0)).abs() <= 1e-9);
        }
        // From rim to rim through the middle.
        let (a, b) = (t.point(t.range().min()), t.point(t.range().max()));
        let span = (a - b).length();
        let want = if k.abs() <= 1.0 {
            10.0 * fmath::hypot(k, 1.0)
        } else {
            10.0 * fmath::hypot(1.0 / k, 1.0)
        };
        assert!((span - want).abs() <= 1e-9, "{k}: {span} {want}");
    }
    assert!(trace(&s, &unit_square(), v(0.1, 0.05, -1.0), 1e-6).is_empty());
}

// ---- freeform bumps ------------------------------------------------------------------------

/// A bicubic B-spline sheet over `[0, size]²` with knots `knots` in both directions and the
/// control point `(bump, bump)` raised by `h`.
fn sheet(knots: &[f64], size: f64, bump: usize, h: f64) -> Surface {
    let kv = KnotVector::new(3, knots.to_vec()).unwrap();
    let n = knots.len() - 4;
    let greville = |i: usize| (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
    let mut pts = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            let z = if i == bump && j == bump { h } else { 0.0 };
            pts.push([size * greville(i), size * greville(j), z]);
        }
    }
    Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(kv.clone(), kv, Net::new(n, n, pts).unwrap(), None).unwrap(),
    ))
}

fn normal_dot(s: &Surface, uv: Point2, d: Vec3) -> f64 {
    s.normal(uv, ABOVE).unwrap().dot(d)
}

/// A bump's silhouette: every vertex has `n · d` zero to rounding, and every sign change
/// of `n · d` along a dense grid's edges lies near a traced curve.
#[test]
fn a_bump_silhouette_meets_a_dense_sign_scan() {
    let knots = [0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    let s = sheet(&knots, 10.0, 3, 6.0);
    let d = *unit(v(1.0, 0.4, -0.6));
    let got = trace(&s, &unit_square(), d, 1e-6);
    assert!(!got.is_empty());
    for t in &got {
        let uv = t.uv();
        for (k, w) in uv.points().iter().enumerate() {
            let q = Point2::new(w[0], w[1]);
            assert!(
                normal_dot(&s, q, d).abs() <= 1e-7,
                "{k}: {}",
                normal_dot(&s, q, d)
            );
            let on = s.point(q);
            let c = t.curve().points()[k];
            assert!(on.distance(p(c[0], c[1], c[2])) <= 1e-12);
        }
    }
    let n = 200;
    let at = |i: usize, j: usize| Point2::new(i as f64 / n as f64, j as f64 / n as f64);
    let mut changes = 0;
    for i in 0..=n {
        for j in 0..=n {
            for (a, b) in [(at(i, j), at(i + 1, j)), (at(i, j), at(i, j + 1))] {
                if b.x > 1.0 || b.y > 1.0 {
                    continue;
                }
                let (fa, fb) = (normal_dot(&s, a, d), normal_dot(&s, b, d));
                if (fa > 0.0) == (fb > 0.0) {
                    continue;
                }
                changes += 1;
                let (pa, pb) = (s.point(a), s.point(b));
                let mid = pa + (pb - pa) * 0.5;
                let near = got
                    .iter()
                    .map(|t| to_polyline(t, mid))
                    .fold(f64::INFINITY, f64::min);
                assert!(near <= pa.distance(pb) + 1e-6, "{a:?}: {near}");
            }
        }
    }
    assert!(changes > 0);
}

/// A loop smaller than a 128-step grid's cell, between its samples, is found and closed;
/// the grid sees no sign change of `n · d` at all.
#[test]
fn a_loop_between_grid_samples_is_found() {
    let knots = [
        0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.501, 0.502, 0.503, 0.504, 0.505, 0.75, 1.0, 1.0, 1.0, 1.0,
    ];
    // The control point 6 moves only `[0.501, 0.505]²`, between the samples at 64/128 and
    // 65/128.
    let s = sheet(&knots, 10.0, 6, 0.02);
    let d = *unit(v(1.0, 0.0, -0.3));
    let mut signs = std::collections::BTreeSet::new();
    for i in 0..=128 {
        for j in 0..=128 {
            let uv = Point2::new(f64::from(i) / 128.0, f64::from(j) / 128.0);
            signs.insert(normal_dot(&s, uv, d) > 0.0);
        }
    }
    assert_eq!(signs.len(), 1, "the grid sees a sign change");
    let got = trace(&s, &unit_square(), d, 1e-6);
    assert!(!got.is_empty());
    for t in &got {
        assert!(t.closed(), "{t:?}");
        for w in t.uv().points() {
            assert!((0.501..=0.505).contains(&w[0]) && (0.501..=0.505).contains(&w[1]));
            assert!(normal_dot(&s, Point2::new(w[0], w[1]), d).abs() <= 1e-7);
        }
    }
}

// ---- refusals, determinism, budget ---------------------------------------------------------

/// A silhouette along the traced rim is refused by name: the cylinder's generator at the
/// edge of the traced parameters.
#[test]
fn a_silhouette_along_the_rim_is_refused() {
    let f = Frame::new(Point3::ORIGIN, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap();
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(1.0), Sense::Forward).unwrap());
    // A quarter turn (`u` is the arc length).
    let over = Extent2d::from_bounds(0.0, 0.0, 0.5 * std::f64::consts::PI, 1.0).unwrap();
    let s = nurbs_of(&cyl, &over);
    // `u = 0` is the generator on x; sight along y makes it a silhouette.
    let r = trace_silhouettes(
        &s,
        &over,
        unit(v(0.0, 1.0, 0.0)),
        acc(1e-6),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .unwrap_err();
    assert_eq!(r.why, Refusal::AlongEdge);
    // A point of the square holding the rim (here the whole cell).
    assert!((fmath::hypot(r.at.x, r.at.y) - 1.0).abs() < 1e-9 && r.at.x >= 0.0 && r.at.y >= 0.0);
}

/// A ruled sheet from the straight rim `(x0 + 2t - 1, lift t, 0)` to the parabola
/// `(x0 + 2t - 1, (t - 0.3)² + lift t, 1)`, `s` across (degree 1) and `t` along (degree 2).
fn ruled_from_a_straight_rim(x0: f64, lift: f64) -> Surface {
    // `(t - 0.3)²` in Bernstein form: 0.09, 0.09 - 0.3, 0.49; `lift t`: 0, lift / 2, lift.
    let lifted = [0.0, 0.5 * lift, lift];
    let ys = [0.09, -0.21 + 0.5 * lift, 0.49 + lift];
    let mut pts = Vec::new();
    for (s, row) in [(0.0, lifted), (1.0, ys)] {
        for (j, y) in row.into_iter().enumerate() {
            pts.push([x0 - 1.0 + j as f64, y, s]);
        }
    }
    Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            Net::new(2, 3, pts).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

/// PF2116 (shell 16806's loft side seen along its straight rim): seen along `x`, the ruled
/// sheet's straight rim `s = 0` is end on, so `n · x = -2 s (t - 0.3)` vanishes all along
/// it, and the silhouette leaving it is the ruling `t = 0.3`, `(x0 - 0.4, 0, s)`. The rim's
/// zero (its image a point) is divided out as a pole's: the ruling is traced whole, rim to
/// rim, far from the origin too, where the field's rounding over the quotient was a strip
/// past the accuracy over a zone around the junction far wider than a node square.
#[test]
fn a_silhouette_leaving_a_rim_seen_end_on_is_traced() {
    for x0 in [0.0, 100.0, -3000.0] {
        let s = ruled_from_a_straight_rim(x0, 0.0);
        let got = trace(&s, &unit_square(), v(1.0, 0.0, 0.0), 1e-6);
        assert_eq!(got.len(), 1, "{x0}");
        let t = &got[0];
        assert!(!t.closed());
        for q in samples(t) {
            let off = fmath::hypot(q.x - (x0 - 0.4), q.y);
            assert!(
                off <= 1e-6 && (-1e-6..=1.0 + 1e-6).contains(&q.z),
                "{x0}: {q:?}"
            );
        }
        let (a, b) = (t.point(t.range().min()), t.point(t.range().max()));
        assert!(
            (a.z.min(b.z)).abs() <= 1e-6 && (a.z.max(b.z) - 1.0).abs() <= 1e-6,
            "{x0}"
        );
        assert!((t.length() - 1.0).abs() <= 1e-6, "{x0}: {}", t.length());
    }
}

/// The rim turned off the sight by far more than the control data's rounding is no end-on
/// edge: lifted by `lift t`, `n · x = -(lift + 2 s (t - 0.3))` is not zero on the rim, and
/// the silhouette is the hyperbola `s = lift / (2 (0.3 - t))` running beside the rim.
#[test]
fn a_rim_off_the_sight_is_not_divided_out() {
    let s = ruled_from_a_straight_rim(100.0, 1e-4);
    let got = trace(&s, &unit_square(), v(1.0, 0.0, 0.0), 1e-6);
    assert_eq!(got.len(), 1);
    let c = &got[0];
    for q in samples(c) {
        let t = 0.5 * (q.x - 99.0);
        assert!((1e-4 + 2.0 * q.z * (t - 0.3)).abs() <= 2e-6, "{q:?}");
    }
    // From the rim's end `t = 0` (just off the rim, at `s = lift / 0.6`) to the far rim.
    let (a, b) = (c.point(c.range().min()), c.point(c.range().max()));
    let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
    assert!(
        (lo.x - 99.0).abs() <= 1e-6 && (lo.z - 1e-4 / 0.6).abs() <= 1e-6,
        "{lo:?}"
    );
    assert!(
        (hi.z - 1.0).abs() <= 1e-6 && (hi.x - (99.0 + 0.6 - 1e-4)).abs() <= 1e-6,
        "{hi:?}"
    );
}

#[test]
fn twice_gives_the_same_bits() {
    let s = sheet(
        &[0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0],
        10.0,
        3,
        6.0,
    );
    let d = v(1.0, 0.4, -0.6);
    let a = format!("{:?}", trace(&s, &unit_square(), d, 1e-6));
    let b = format!("{:?}", trace(&s, &unit_square(), d, 1e-6));
    assert_eq!(a, b);
}

/// The trace cuts each column of cells from a strip `[u0, u1]` by the whole `v` domain, not
/// from the surface: a cell cut from the strip is the cell cut from the surface, bit for bit,
/// at the ends and inside the domain alike.
#[test]
fn a_cell_from_its_strip_is_the_cell_from_the_surface() {
    let k = [
        0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.501, 0.75, 1.0, 1.0, 1.0, 1.0,
    ];
    let s = sheet(&k, 10.0, 4, 2.0);
    let cuts = [0.0, 0.1, 0.25, 0.5, 0.501, 0.6, 1.0];
    for u in cuts.windows(2) {
        let over = Extent2d::from_bounds(u[0], 0.0, u[1], 1.0).unwrap();
        let strip = Surface::Nurbs(Arc::new(s.to_nurbs(&over).unwrap()));
        for v in cuts.windows(2) {
            let cell = Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap();
            let a = s.to_nurbs(&cell).unwrap();
            let b = strip.to_nurbs(&cell).unwrap();
            assert_eq!(format!("{a:?}"), format!("{b:?}"), "{cell:?}");
            assert_eq!(a.domain(), cell);
        }
    }
}

#[test]
fn stop_and_budget_end_the_work_by_name() {
    let s = sheet(
        &[0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0],
        10.0,
        3,
        6.0,
    );
    let d = unit(v(1.0, 0.4, -0.6));
    let stop = Stop::new();
    stop.set();
    let e = trace_silhouettes(
        &s,
        &unit_square(),
        d,
        acc(1e-6),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_err();
    assert_eq!((e.kind(), e.name()), (ErrorKind::Cancelled, "stopped"));
    for limit in [0, 1, 5] {
        let e = trace_silhouettes(
            &s,
            &unit_square(),
            d,
            acc(1e-6),
            &mut Budget::new(limit),
            &Stop::new(),
        )
        .unwrap_err();
        assert!(matches!(e, HlrError::Exhausted(_)), "{e:?}");
    }
}

#[test]
fn refusals_are_named() {
    assert_ne!(Refusal::EdgeOn, Refusal::AlongEdge);
    assert_eq!(format!("{:?}", Refusal::Unresolved), "Unresolved");
    assert_eq!(format!("{:?}", Refusal::NoForm), "NoForm");
}

// ---- a silhouette along a knot line --------------------------------------------------------

/// A half cylinder of radius 2 about the frame's z, its middle generator a knot line, in
/// `rows` spans of 0.3 along the axis.
fn half_cylinder(f: &Frame, rows: usize) -> (Surface, Extent2d) {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let arc = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, w),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, w),
        (-1.0, 0.0, 1.0),
    ];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (x, y, w) in arc {
        for k in 0..=rows {
            let q = f.to_affine().apply(p(2.0 * x, 2.0 * y, 0.3 * k as f64));
            points.push([q.x, q.y, q.z]);
            weights.push(w);
        }
    }
    let mut kv = vec![0.0];
    kv.extend((0..=rows).map(|k| k as f64));
    kv.push(rows as f64);
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(1, kv).unwrap(),
        Net::new(5, rows + 1, points).unwrap(),
        Some(Net::new(5, rows + 1, weights).unwrap()),
    )
    .unwrap();
    let over = Extent2d::from_bounds(0.0, 0.0, 2.0, rows as f64).unwrap();
    (Surface::Nurbs(Arc::new(n)), over)
}

/// Seen along the frame's x, the half cylinder's silhouette is its middle generator, on the
/// knot line the cells of both sides share, where `n . d` is zero to rounding (PF817).
#[test]
fn a_silhouette_along_a_knot_line_is_one_curve() {
    for f in [
        Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        tilted(p(0.0, 0.0, 0.0)),
        tilted(p(1.0, -2.0, 3.0)),
        Frame::new(p(0.1, 0.7, -0.3), v(1.0, 2.0, 3.0), v(1.0, -0.4, 0.9)).unwrap(),
    ] {
        for rows in [2, 5, 9, 16] {
            let (s, over) = half_cylinder(&f, rows);
            let got = trace(&s, &over, *f.x(), 1e-5);
            assert_eq!(got.len(), 1, "{rows}: {got:?}");
            let long = 0.3 * rows as f64;
            assert!((total_length(&got) - long).abs() <= 1e-12, "{rows}");
            let map = f.to_affine();
            for z in [0.0, 0.5 * long, long] {
                let q = map.apply(p(0.0, 2.0, z));
                assert!(to_polyline(&got[0], q) <= 1e-12, "{rows}");
            }
        }
    }
}

/// PF1928: the half cylinder seen along its axis (a rational arc extruded along the sight,
/// as a thread's flank seen from the top) is edge-on everywhere and has no silhouette
/// beyond its edges, with its frame's rounding in the net; a sight a thousandth off the axis
/// still traces the middle generator.
#[test]
fn a_rational_extrusion_seen_along_its_rulings_has_none() {
    for f in [
        Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        tilted(p(0.0, 0.0, 0.0)),
        tilted(p(1.0, -2.0, 3.0)),
        Frame::new(p(0.1, 0.7, -0.3), v(1.0, 2.0, 3.0), v(1.0, -0.4, 0.9)).unwrap(),
    ] {
        for rows in [1, 2, 5] {
            let (s, over) = half_cylinder(&f, rows);
            for d in [*f.z(), -*f.z()] {
                let mut budget = Budget::unlimited();
                let got =
                    trace_silhouettes(&s, &over, unit(d), acc(1e-5), &mut budget, &Stop::new())
                        .unwrap()
                        .unwrap();
                assert!(got.is_empty(), "{rows}: {got:?}");
                assert_eq!(budget.used(), 0);
            }
            let off = *f.z() + *f.x() * 1e-3;
            let got = trace(&s, &over, off, 1e-5);
            assert_eq!(got.len(), 1, "{rows}: {got:?}");
            let q = f.to_affine().apply(p(0.0, 2.0, 0.0));
            assert!(to_polyline(&got[0], q) <= 1e-9, "{rows}");
        }
    }
}

/// Two spans of a thread flank (drawing 009 b27, face 105, PF1935): degree (2, 1), rational
/// arcs along `u` joined at the double knot `u = K[1]` with a turn of about 1e-4 in the net,
/// so the face is only C0 there. Rows of `(point at v = 0, point at v = 1, weight)`.
const FLANK_KNOTS: [f64; 3] = [4.649557127312894, 4.775220833456485, 4.900884539600077];
const FLANK_ROWS: [([f64; 3], [f64; 3], f64); 5] = [
    (
        [4.737480618957411, -0.2980570167623233, 11.62205127018922],
        [5.622629342784617, -0.3537458541919041, 11.109999999999998],
        1.0,
    ),
    (
        [4.751789515147109, -4.765020263159825e-15, 11.63705127018922],
        [5.640441883650939, -4.5095584467172115e-15, 11.125],
        0.9980267284282716,
    ),
    (
        [4.728629131719139, 0.297500128388018, 11.65205127018922],
        [5.613777855546345, 0.35318896581759923, 11.14],
        1.0,
    ),
    (
        [4.705503784737937, 0.5944433684017449, 11.66705127018922],
        [5.587148863888516, 0.7058210432609072, 11.155],
        0.9980267284282716,
    ),
    (
        [4.6453439315689025, 0.8861467477608703, 11.682051270189222],
        [5.516533331259136, 1.052335013816451, 11.17],
        1.0,
    ),
];

/// The flank's rows `rows` with the knots `knots` along `u` (each interior one double).
fn flank(rows: &[([f64; 3], [f64; 3], f64)], knots: &[f64]) -> (Surface, Extent2d) {
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for (a, b, w) in rows {
        points.extend([*a, *b]);
        weights.extend([*w, *w]);
    }
    let (first, last) = (knots[0], knots[knots.len() - 1]);
    let mut ku = vec![first; 3];
    for k in &knots[1..knots.len() - 1] {
        ku.extend([*k, *k]);
    }
    ku.extend([last; 3]);
    let n = NurbsSurface::new(
        KnotVector::new(2, ku).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(rows.len(), 2, points).unwrap(),
        Some(Net::new(rows.len(), 2, weights).unwrap()),
    )
    .unwrap();
    let over = Extent2d::from_bounds(first, 0.0, last, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(n)), over)
}

/// The `v` in `[0, 1]` where `n · d` of the span `s` changes sign along its rim `u = u0`,
/// by bisection of the surface's own normal (one root there).
fn rim_root(s: &Surface, u0: f64, d: Vec3) -> f64 {
    let f = |v: f64| normal_dot(s, Point2::new(u0, v), d);
    let (mut a, mut b) = (0.0, 1.0);
    assert_ne!(f(a).signum(), f(b).signum());
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        if f(m).signum() == f(a).signum() {
            a = m;
        } else {
            b = m;
        }
    }
    0.5 * (a + b)
}

/// PF1935: seen from the front (along +y), the flank's silhouette meets its crease at
/// `u = K[1]` from each side at places 0.01 apart in `v` (about 0.01 mm), and between them
/// the two sides' normals lie either side of the plane normal to the sight: that stretch of
/// the crease is a fold, part of the silhouette. Every accuracy traces one curve through
/// both meeting points (each found on its own span, a surface of one span, as truth); before,
/// an accuracy finer than the gap refused the face Unresolved.
#[test]
fn a_silhouette_meeting_a_crease_runs_along_its_fold() {
    let d = v(0.0, 1.0, 0.0);
    let (s, over) = flank(&FLANK_ROWS, &FLANK_KNOTS);
    let (left, _) = flank(&FLANK_ROWS[..3], &FLANK_KNOTS[..2]);
    let (right, _) = flank(&FLANK_ROWS[2..], &FLANK_KNOTS[1..]);
    let k = FLANK_KNOTS[1];
    let (va, vb) = (rim_root(&left, k, d), rim_root(&right, k, d));
    assert!((vb - va - 0.01).abs() < 1e-6, "{va} {vb}");
    let (qa, qb) = (s.point(Point2::new(k, va)), s.point(Point2::new(k, vb)));
    for a in [1e-2, 1e-3, 1e-4, 1e-5] {
        let got = trace(&s, &over, d, a);
        assert_eq!(got.len(), 1, "{a}: {got:?}");
        let dev = got[0].deviation().mm();
        assert!(dev <= a, "{a}: {dev}");
        for q in [qa, qb] {
            assert!(
                to_polyline(&got[0], q) <= a,
                "{a}: {}",
                to_polyline(&got[0], q)
            );
        }
    }
}
