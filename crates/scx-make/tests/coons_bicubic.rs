// Written for solidcorex. Apache-2.0.
//! The bicubic Coons patch, the derivative across a side and the fit of its end derivatives
//! (the pin's `create_coons_boundary_crvs`, `create_cross_boundary_deriv_crv`,
//! `approx_cross_boundary_derivs`) judged against truth:
//!
//! - the patch of a tensor-product Bezier surface's sides and derivatives across is the
//!   surface itself wherever the surface is cubic in either parameter (the Boolean sum
//!   reproduces it), on a domain away from `[0, 1]^2`; of degree 5 both ways it still takes
//!   every side and every derivative across; four lines with the bilinear surface's
//!   derivatives give the bilinear patch (the pin's unit-square test);
//! - corner disagreements are refused with the curve, end and gap under the check, and built
//!   without it; rational curves and mismatched domains are refused;
//! - the derivative across is `p C' + q T` in closed form, its ends the given vectors, in the
//!   plane of a planar side with its normal; a polyline side's jumping derivative is
//!   unsupported;
//! - the fitted derivative across has the twists as its end derivatives exactly, keeps its
//!   knots where the moves are within the angle, and inserts one near an end where not.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_make::{
    CoonsCurve, CoonsData, Corners, PatchError, PatchRefusal, PatchUnsupported, coons_bicubic,
    cross_derivative, fit_cross_ends,
};
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

const A: [Approach; 2] = [Approach::Above, Approach::Above];

fn bezier(a: f64, b: f64, pts: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let p = pts.len() - 1;
    let mut k = vec![a; p + 1];
    k.resize(2 * p + 2, b);
    NurbsCurve::new(KnotVector::new(p, k).unwrap(), pts, None).unwrap()
}

fn sub(a: [f64; 3], b: [f64; 3], s: f64) -> [f64; 3] {
    [s * (a[0] - b[0]), s * (a[1] - b[1]), s * (a[2] - b[2])]
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    sub(a, b, 1.0).iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// A tensor-product Bezier surface on `[u0, u1] x [v0, v1]` (net `p[i][j]`, `i` along `u`)
/// with its sides and the derivatives across them.
struct Bez {
    s: NurbsSurface<3>,
    u: [f64; 2],
    v: [f64; 2],
    curves: [NurbsCurve<3>; 8],
}

impl Bez {
    fn new(u: [f64; 2], v: [f64; 2], p: &[Vec<[f64; 3]>]) -> Self {
        let (n, m) = (p.len() - 1, p[0].len() - 1);
        let ku = {
            let mut k = vec![u[0]; n + 1];
            k.resize(2 * n + 2, u[1]);
            KnotVector::new(n, k).unwrap()
        };
        let kv = {
            let mut k = vec![v[0]; m + 1];
            k.resize(2 * m + 2, v[1]);
            KnotVector::new(m, k).unwrap()
        };
        let flat = p.iter().flatten().copied().collect();
        let s = NurbsSurface::new(ku, kv, Net::new(n + 1, m + 1, flat).unwrap(), None).unwrap();
        let (fu, fv) = (n as f64 / (u[1] - u[0]), m as f64 / (v[1] - v[0]));
        let row = |j: usize| (0..=n).map(|i| p[i][j]).collect::<Vec<_>>();
        let col = |i: usize| p[i].clone();
        let bottom = bezier(u[0], u[1], row(0));
        let top = bezier(u[0], u[1], row(m));
        let left = bezier(v[0], v[1], col(0));
        let right = bezier(v[0], v[1], col(n));
        let ab = bezier(
            u[0],
            u[1],
            (0..=n).map(|i| sub(p[i][1], p[i][0], fv)).collect(),
        );
        let at = bezier(
            u[0],
            u[1],
            (0..=n).map(|i| sub(p[i][m], p[i][m - 1], fv)).collect(),
        );
        let al = bezier(
            v[0],
            v[1],
            (0..=m).map(|j| sub(p[1][j], p[0][j], fu)).collect(),
        );
        let ar = bezier(
            v[0],
            v[1],
            (0..=m).map(|j| sub(p[n][j], p[n - 1][j], fu)).collect(),
        );
        Self {
            s,
            u,
            v,
            curves: [bottom, top, left, right, ab, at, al, ar],
        }
    }

    fn data(&self) -> CoonsData<'_> {
        let [b, t, l, r, ab, at, al, ar] = &self.curves;
        CoonsData {
            bottom: b,
            top: t,
            left: l,
            right: r,
            across_bottom: ab,
            across_top: at,
            across_left: al,
            across_right: ar,
        }
    }

    fn grid(&self, k: usize) -> impl Iterator<Item = [f64; 2]> + '_ {
        (0..=k).flat_map(move |i| {
            (0..=k).map(move |j| {
                let (a, b) = (i as f64 / k as f64, j as f64 / k as f64);
                [
                    self.u[0] + a * (self.u[1] - self.u[0]),
                    self.v[0] + b * (self.v[1] - self.v[0]),
                ]
            })
        })
    }
}

/// A deterministic net, wavy in z, of `(n + 1) x (m + 1)` points.
fn net(n: usize, m: usize) -> Vec<Vec<[f64; 3]>> {
    (0..=n)
        .map(|i| {
            (0..=m)
                .map(|j| {
                    let (x, y) = (i as f64, j as f64);
                    let z = ((i * 7 + j * 3) % 5) as f64 * 0.3 - 0.4 + 0.1 * x * y;
                    [x + 0.1 * y, y - 0.05 * x * x, z]
                })
                .collect()
        })
        .collect()
}

#[test]
fn a_surface_cubic_in_one_parameter_is_its_own_patch() {
    for (n, m) in [(3, 3), (5, 3), (3, 6), (2, 1)] {
        let b = Bez::new([-1.0, 2.5], [10.0, 10.75], &net(n, m));
        let s = coons_bicubic(&b.data(), Corners::Checked).unwrap();
        let d = s.domain();
        assert_eq!((d.x_min(), d.x_max()), (-1.0, 2.5));
        assert_eq!((d.y_min(), d.y_max()), (10.0, 10.75));
        for uv in b.grid(12) {
            let (p, q) = (s.point(uv, A).unwrap(), b.s.point(uv, A).unwrap());
            assert!(dist(p, q) < 1e-12, "{n}x{m} at {uv:?}: {p:?} vs {q:?}");
        }
    }
}

#[test]
fn a_quintic_surface_s_patch_takes_its_sides_and_derivatives_across() {
    let b = Bez::new([0.0, 3.0], [-2.0, 0.0], &net(5, 5));
    let s = coons_bicubic(&b.data(), Corners::Checked).unwrap();
    let mut differs = 0.0_f64;
    for uv in b.grid(10) {
        let (js, jt) = (s.jet::<1>(uv, A).unwrap(), b.s.jet::<1>(uv, A).unwrap());
        let on_u = uv[0] == b.u[0] || uv[0] == b.u[1];
        let on_v = uv[1] == b.v[0] || uv[1] == b.v[1];
        if on_u || on_v {
            assert!(dist(js.point(), jt.point()) < 1e-12, "{uv:?}");
        } else {
            differs = differs.max(dist(js.point(), jt.point()));
        }
        // The derivative across the side the point is on.
        if on_u {
            let (a, c) = (js.get(1, 0).unwrap(), jt.get(1, 0).unwrap());
            assert!(dist(a, c) < 1e-11, "u at {uv:?}");
        }
        if on_v {
            let (a, c) = (js.get(0, 1).unwrap(), jt.get(0, 1).unwrap());
            assert!(dist(a, c) < 1e-11, "v at {uv:?}");
        }
    }
    // Inside, the quintic is not reproduced: the patch is its own surface.
    assert!(differs > 1e-3, "{differs}");
}

#[test]
fn four_lines_with_the_bilinear_derivatives_give_the_bilinear_patch() {
    let (a, b, c, d) = (
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 1.0],
    );
    let bez = Bez::new([0.0, 1.0], [0.0, 1.0], &[vec![a, c], vec![b, d]]);
    let s = coons_bicubic(&bez.data(), Corners::Checked).unwrap();
    for uv in bez.grid(8) {
        let [u, v] = uv;
        let want = [u, v, u * v];
        assert!(dist(s.point(uv, A).unwrap(), want) < 1e-14, "{uv:?}");
    }
}

#[test]
fn corner_disagreements_are_refused_when_checked_and_built_when_free() {
    let b = Bez::new([0.0, 1.0], [0.0, 2.0], &net(3, 4));
    let [bottom, top, left, right, ab, at, al, ar] = b.curves.clone();
    // The derivative across the left moved by 1e-3 at its start only.
    let mut pts = al.points().to_vec();
    pts[0][1] += 1e-3;
    let al2 = NurbsCurve::new(al.knot_vector().clone(), pts, None).unwrap();
    let data = CoonsData {
        bottom: &bottom,
        top: &top,
        left: &left,
        right: &right,
        across_bottom: &ab,
        across_top: &at,
        across_left: &al2,
        across_right: &ar,
    };
    match coons_bicubic(&data, Corners::Checked) {
        Err(PatchError::Refused(PatchRefusal::CornerDerivative { curve, end, gap })) => {
            assert_eq!((curve, end), (CoonsCurve::AcrossLeft, 0));
            assert!((gap - 1e-3).abs() < 1e-12, "{gap}");
        }
        other => panic!("{other:?}"),
    }
    let s = coons_bicubic(&data, Corners::Free).unwrap();
    for uv in b.grid(8).filter(|uv| uv[1] == 0.0 || uv[1] == 2.0) {
        assert!(dist(s.point(uv, A).unwrap(), b.s.point(uv, A).unwrap()) < 1e-12);
    }
    // A twist moved: the derivative across the bottom bent at its start, its end kept.
    let mut pts = ab.points().to_vec();
    pts[1][2] += 1e-3;
    let ab2 = NurbsCurve::new(ab.knot_vector().clone(), pts, None).unwrap();
    let data = CoonsData {
        across_bottom: &ab2,
        across_left: &al,
        ..data
    };
    match coons_bicubic(&data, Corners::Checked) {
        Err(PatchError::Refused(PatchRefusal::Twist { corner, gap })) => {
            assert_eq!(corner, 0);
            assert!((gap - 3e-3).abs() < 1e-12, "{gap}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn rational_curves_and_other_domains_are_refused() {
    let b = Bez::new([0.0, 1.0], [0.0, 1.0], &net(3, 3));
    let [bottom, top, left, right, ab, at, al, ar] = b.curves.clone();
    let shifted = bezier(0.0, 1.5, top.points().to_vec());
    let data = CoonsData {
        bottom: &bottom,
        top: &shifted,
        left: &left,
        right: &right,
        across_bottom: &ab,
        across_top: &at,
        across_left: &al,
        across_right: &ar,
    };
    assert_eq!(
        coons_bicubic(&data, Corners::Free),
        Err(PatchError::Refused(PatchRefusal::Domain(CoonsCurve::Top)))
    );
    let weighted = NurbsCurve::new(
        ar.knot_vector().clone(),
        ar.points().to_vec(),
        Some(vec![1.0, 2.0, 2.0, 1.0]),
    )
    .unwrap();
    let data = CoonsData {
        top: &top,
        across_right: &weighted,
        ..data
    };
    let e = coons_bicubic(&data, Corners::Free).unwrap_err();
    assert_eq!(
        e,
        PatchError::Unsupported(PatchUnsupported::Rational(CoonsCurve::AcrossRight))
    );
    assert_eq!(e.name(), "patch_coons_rational");
}

/// A planar cubic side on `[1, 3]` with an inner knot.
fn side() -> NurbsCurve<3> {
    let k = KnotVector::new(3, vec![1.0, 1.0, 1.0, 1.0, 2.2, 3.0, 3.0, 3.0, 3.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [2.5, 0.5, 0.0],
        [3.0, -1.0, 0.0],
        [4.0, 0.0, 0.0],
    ];
    NurbsCurve::new(k, pts, None).unwrap()
}

fn v3(a: [f64; 3]) -> Vec3 {
    Vec3::from_array(a)
}

#[test]
fn the_derivative_across_is_p_c_prime_plus_q_t() {
    let c = side();
    let z = Vec3::new(0.0, 0.0, 1.0);
    let (bs, be) = (Vec3::new(0.3, 2.0, 0.0), Vec3::new(-1.0, 0.5, 0.0));
    let b = cross_derivative(&c, [z, z], [bs, be]).unwrap();
    assert_eq!(b.degree(), 3);
    assert_eq!(b.domain(), c.domain());
    // The closed form at the ends' coordinates.
    let d = |t: f64| v3(c.derivs::<2>(t, Approach::Above).unwrap()[1]);
    let (ds, de) = (d(1.0), v3(c.derivs::<2>(3.0, Approach::Below).unwrap()[1]));
    let (ts, te) = (
        z.cross(ds) * (1.0 / ds.length()),
        z.cross(de) * (1.0 / de.length()),
    );
    let (p0, q0) = (bs.dot(ds) / ds.length_squared(), bs.dot(ts));
    let (p1, q1) = (be.dot(de) / de.length_squared(), be.dot(te));
    for i in 0..=40 {
        let t = 1.0 + 2.0 * f64::from(i) / 40.0;
        let l = (t - 1.0) / 2.0;
        let want = d(t) * (p0 + (p1 - p0) * l) + (ts + (te - ts) * l) * (q0 + (q1 - q0) * l);
        let got = v3(b.point(t, Approach::Above).unwrap());
        assert!((got - want).length() < 1e-12, "{t}: {got:?} {want:?}");
        assert_eq!(got.z, 0.0);
    }
    assert_eq!(v3(b.points()[0]), bs);
    assert_eq!(v3(*b.points().last().unwrap()), be);
}

#[test]
fn a_line_s_derivative_across_is_quadratic_and_a_polyline_s_unsupported() {
    let line = bezier(0.0, 1.0, vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let b = cross_derivative(
        &line,
        [z, Vec3::new(1.0, 0.0, 1.0)],
        [Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, -1.0)],
    )
    .unwrap();
    assert_eq!(b.degree(), 2);
    // T turns from +y to -y... through the end normal's cross with x: (1,0,1) x x = (0,1,0).
    let mid = v3(b.point(0.5, Approach::Above).unwrap());
    assert!(mid.is_finite());
    let k = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let poly = NurbsCurve::new(k, vec![[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]], None).unwrap();
    assert_eq!(
        cross_derivative(&poly, [z, z], [Vec3::new(0.0, 1.0, 0.0); 2]),
        Err(PatchError::Unsupported(PatchUnsupported::Kinked))
    );
    let along = Vec3::new(1.0, 0.0, 0.0);
    assert_eq!(
        cross_derivative(&line, [along, z], [Vec3::new(0.0, 1.0, 0.0); 2]),
        Err(PatchError::Refused(PatchRefusal::NoTangent { end: 0 }))
    );
}

#[test]
fn the_fitted_ends_take_the_twists() {
    let c = side();
    let across = cross_derivative(
        &c,
        [Vec3::new(0.0, 0.0, 1.0); 2],
        [Vec3::new(0.3, 2.0, 0.0), Vec3::new(-1.0, 0.5, 0.0)],
    )
    .unwrap();
    let end_derivs = |b: &NurbsCurve<3>| {
        (
            v3(b.derivs::<2>(1.0, Approach::Above).unwrap()[1]),
            v3(b.derivs::<2>(3.0, Approach::Below).unwrap()[1]),
        )
    };
    let (d0, d1) = end_derivs(&across);
    // Small changes: within 10 degrees, the knots kept.
    let tw = [
        d0 + Vec3::new(0.01, -0.02, 0.0),
        d1 + Vec3::new(0.0, 0.01, 0.0),
    ];
    let f = fit_cross_ends(&across, tw, 10f64.to_radians()).unwrap();
    assert_eq!(f.knots(), across.knots());
    let (e0, e1) = end_derivs(&f);
    assert!((e0 - tw[0]).length() < 1e-12 && (e1 - tw[1]).length() < 1e-12);
    // A large change at the start: a knot inserted there, the end derivatives exact.
    let tw = [d0 * -3.0 + Vec3::new(5.0, 0.0, 1.0), d1];
    let f = fit_cross_ends(&across, tw, 1f64.to_radians()).unwrap();
    assert_eq!(f.knots().len(), across.knots().len() + 1);
    let added = f
        .knots()
        .iter()
        .find(|k| !across.knots().contains(k))
        .copied()
        .unwrap();
    assert!(added > 1.0 && added < 2.2, "{added}");
    let (e0, e1) = end_derivs(&f);
    assert!((e0 - tw[0]).length() < 1e-11 && (e1 - tw[1]).length() < 1e-11);
    // The values at the ends are kept.
    assert_eq!(f.points()[0], across.points()[0]);
    assert_eq!(f.points().last(), across.points().last());
}

#[test]
fn a_single_span_is_split_first_and_short_curves_raised() {
    let across = bezier(0.0, 1.0, vec![[0.0, 80.0, 0.0], [0.0, 80.0, 0.0]]);
    // Steps of about 0.42 from each end: the knots would cross, so the span is split first.
    let tw = [Vec3::new(5.0, 0.0, 0.0), Vec3::new(-5.0, 0.0, 0.0)];
    let f = fit_cross_ends(&across, tw, 0.5f64.to_radians()).unwrap();
    assert!(f.points().len() >= 4);
    let e0 = v3(f.derivs::<2>(0.0, Approach::Above).unwrap()[1]);
    let e1 = v3(f.derivs::<2>(1.0, Approach::Below).unwrap()[1]);
    assert!((e0 - tw[0]).length() < 1e-12 && (e1 - tw[1]).length() < 1e-12);
    assert!(f.knots().contains(&0.5), "{:?}", f.knots());
    assert_eq!(
        fit_cross_ends(&across, tw, 0.0),
        Err(PatchError::Refused(PatchRefusal::AcrossAngle))
    );
}

/// The pin's coverage fixture `cov_coons_boundary_*` (curves in its order: left, across left,
/// right, across right, bottom, across bottom, top, across top; cubic Beziers on `[0, 1]`).
const PIN_COONS: [[[f64; 3]; 4]; 8] = [
    [
        [
            -0.15722122374486516,
            0.026537535177571125,
            -0.2600896669038415,
        ],
        [0.06235202315771671, 1.0754321824648323, -0.8689422815203738],
        [-0.2920992050670755, 2.202481449257876, -0.4812919713439847],
        [
            -0.15940142337198218,
            3.2973869013062775,
            -0.05947298495510411,
        ],
    ],
    [
        [4.077294283528495, -0.12217682987391043, 1.6146778439764962],
        [2.184053493769193, 0.016452637518842517, 4.815098687420901],
        [3.9180237938911686, -0.17319100661094478, 2.4723447662495097],
        [2.6934608589245417, -0.42734626060256087, 0.7250164524532179],
    ],
    [
        [3.227319996202825, -0.24152741416147366, -0.7280622795986622],
        [2.8301921647398824, 1.2792880833389217, -0.12767626674514143],
        [3.075988974520082, 1.8806157190553032, 0.014485967658119048],
        [2.9315197553069416, 2.910546293262108, 0.17014821481072695],
    ],
    [
        [4.039678201480194, 0.11959660487002899, -4.37735026066966],
        [2.539628134621807, 0.4439811866983199, -2.6559056017683145],
        [2.8425338530600825, -1.1161304444850646, 0.6736774789698936],
        [
            2.2529234781474146,
            -0.16867902110504485,
            -2.1030756857949457,
        ],
    ],
    [
        [
            -0.15722122374486516,
            0.026537535177571125,
            -0.2600896669038415,
        ],
        [
            1.2018768707646332,
            -0.014188074780399018,
            0.2781362810883239,
        ],
        [1.8807605957094273, -0.28139294911815, 0.7310544739578912],
        [3.227319996202825, -0.24152741416147366, -0.7280622795986622],
    ],
    [
        [0.6587197407077456, 3.1466839418617836, -1.8265578438495969],
        [-1.2345210490515566, 3.2853134092545364, 1.3738629995948088],
        [0.3086665724695583, 4.238061910672895, 0.07971337965921643],
        [-1.1913834943888282, 4.562446492501186, 1.8011580385605623],
    ],
    [
        [
            -0.15940142337198218,
            3.2973869013062775,
            -0.05947298495510411,
        ],
        [0.7384188629361984, 3.1549381477720906, 0.18219916586263518],
        [2.180545262591137, 2.9667726336304563, 0.8711734434090421],
        [2.9315197553069416, 2.910546293262108, 0.17014821481072695],
    ],
    [
        [0.39809334508527994, 3.284716356145205, 1.2654569591666418],
        [-0.8264695898813473, 3.0305611021535888, -0.4818713546296498],
        [0.15620271727324653, 2.1423402992403946, 3.243739906222663],
        [-0.43340765763942146, 3.089791722620414, 0.4669867414578237],
    ],
];

fn pin_coons(moved: Option<(usize, usize, [f64; 3])>) -> Vec<NurbsCurve<3>> {
    (0..8)
        .map(|i| {
            let mut pts = PIN_COONS[i].to_vec();
            if let Some((c, j, d)) = moved
                && c == i
            {
                for k in 0..3 {
                    pts[j][k] += d[k];
                }
            }
            bezier(0.0, 1.0, pts)
        })
        .collect()
}

fn pin_data(c: &[NurbsCurve<3>]) -> CoonsData<'_> {
    CoonsData {
        left: &c[0],
        across_left: &c[1],
        right: &c[2],
        across_right: &c[3],
        bottom: &c[4],
        across_bottom: &c[5],
        top: &c[6],
        across_top: &c[7],
    }
}

#[test]
fn the_pin_s_coverage_cases_build_and_refuse_as_the_pin() {
    // cov_coons_boundary_consistent: built, taking every side and derivative across.
    let c = pin_coons(None);
    let s = coons_bicubic(&pin_data(&c), Corners::Checked).unwrap();
    for i in 0..=8 {
        let t = f64::from(i) / 8.0;
        let at = |k: usize, x: f64| c[k].point(x, Approach::Above).unwrap();
        for (uv, k) in [([0.0, t], 0), ([1.0, t], 2), ([t, 0.0], 4), ([t, 1.0], 6)] {
            assert!(
                dist(s.point(uv, A).unwrap(), at(k, t)) < 1e-12,
                "side {k} at {t}"
            );
        }
        for (uv, k, dir) in [
            ([0.0, t], 1, 0),
            ([1.0, t], 3, 0),
            ([t, 0.0], 5, 1),
            ([t, 1.0], 7, 1),
        ] {
            let j = s.jet::<1>(uv, A).unwrap();
            let got = if dir == 0 {
                j.get(1, 0).unwrap()
            } else {
                j.get(0, 1).unwrap()
            };
            assert!(dist(got, at(k, t)) < 1e-11, "across {k} at {t}");
        }
    }
    // cov_coons_boundary_derivative_end_mismatch_{1,3,5,7}: the far end of each derivative
    // across moved by 0.5 in x.
    for (k, curve) in [
        (1, CoonsCurve::AcrossLeft),
        (3, CoonsCurve::AcrossRight),
        (5, CoonsCurve::AcrossBottom),
        (7, CoonsCurve::AcrossTop),
    ] {
        let c = pin_coons(Some((k, 3, [0.5, 0.0, 0.0])));
        match coons_bicubic(&pin_data(&c), Corners::Checked) {
            Err(PatchError::Refused(PatchRefusal::CornerDerivative {
                curve: got,
                end,
                gap,
            })) => {
                assert_eq!((got, end), (curve, 1));
                assert!((gap - 0.5).abs() < 1e-9, "{gap}");
            }
            other => panic!("{k}: {other:?}"),
        }
        coons_bicubic(&pin_data(&c), Corners::Free).unwrap();
    }
    // cov_coons_boundary_twist_mismatch_{1,3,5,7}: the second point of each derivative
    // across moved by 0.25 in y, bending it at its start.
    for (k, corner) in [(1, 0), (3, 1), (5, 0), (7, 2)] {
        let c = pin_coons(Some((k, 1, [0.0, 0.25, 0.0])));
        match coons_bicubic(&pin_data(&c), Corners::Checked) {
            Err(PatchError::Refused(PatchRefusal::Twist { corner: got, gap })) => {
                assert_eq!(got, corner, "{k}");
                assert!((gap - 0.75).abs() < 1e-9, "{k}: {gap}");
            }
            other => panic!("{k}: {other:?}"),
        }
    }
}

#[test]
fn rational_and_zero_derivatives_across_are_refused() {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 1.0, 0.0],
        [1.0, 1.0, 0.0],
        [2.0, 1.0, 0.0],
        [3.0, 1.0, 0.0],
    ];
    let rational = NurbsCurve::new(k.clone(), pts.clone(), Some(vec![1.0, 2.0, 1.0, 1.0])).unwrap();
    let tw = [Vec3::new(3.0, 0.5, 0.0), Vec3::new(3.0, 0.0, 0.0)];
    assert_eq!(
        fit_cross_ends(&rational, tw, 0.1),
        Err(PatchError::Unsupported(PatchUnsupported::RationalAcross))
    );
    let z = Vec3::new(0.0, 0.0, 1.0);
    assert_eq!(
        cross_derivative(&rational, [z, z], [tw[0], tw[1]]),
        Err(PatchError::Unsupported(PatchUnsupported::RationalAcross))
    );
    // A derivative across through the origin at its start: no direction to turn from.
    let mut through = pts;
    through[1] = [0.0, 0.0, 0.0];
    let c = NurbsCurve::new(k, through, None).unwrap();
    assert_eq!(
        fit_cross_ends(&c, tw, 0.1),
        Err(PatchError::Refused(PatchRefusal::ZeroAcross { end: 0 }))
    );
}

/// An across curve on `[0, 1]` with a short first span `[0, 0.01]`, start point `p0` and
/// end point `pend` (the derivative across at the ends).
fn short_first_span(p0: [f64; 3], pend: [f64; 3]) -> NurbsCurve<3> {
    let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.01, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        p0,
        [0.1, 10.0, 0.0],
        [1.0, 10.0, 0.0],
        [2.0, 10.0, 0.0],
        pend,
    ];
    NurbsCurve::new(k, pts, None).unwrap()
}

#[test]
fn a_new_end_knot_keeps_inside_a_short_end_span_and_a_zero_end_point_refuses() {
    // The pin's distance `sin(angle) p |P| / (|d - D| + sin(angle) |D|)` is below the end
    // span whenever the moved point turns more than `angle` (the moved point is
    // `P_1 + (ds - d) dt / p`), so a short first span takes the new knot inside it.
    let c = short_first_span([0.0, 10.0, 0.0], [3.0, 10.0, 0.0]);
    let d1 = v3(c.derivs::<2>(1.0, Approach::Below).unwrap()[1]);
    let tw = [Vec3::new(-30000.0, 0.0, 0.0), d1];
    let f = fit_cross_ends(&c, tw, 0.5).unwrap();
    assert_eq!(f.knots().len(), c.knots().len() + 1);
    let added = f
        .knots()
        .iter()
        .find(|k| !c.knots().contains(k))
        .copied()
        .unwrap();
    assert!(added > 0.0 && added < 0.01, "{added}");
    let e0 = v3(f.derivs::<2>(0.0, Approach::Above).unwrap()[1]);
    assert!((e0 - tw[0]).length() < 1e-9 * tw[0].length(), "{e0:?}");

    // A zero end point (no length to scale the step by) gives a zero knot step: refused
    // at the end it is on.
    let zero_start = short_first_span([0.0, 0.0, 0.0], [3.0, 10.0, 0.0]);
    let d1 = v3(zero_start.derivs::<2>(1.0, Approach::Below).unwrap()[1]);
    assert_eq!(
        fit_cross_ends(&zero_start, [Vec3::new(-30000.0, 0.0, 0.0), d1], 0.5),
        Err(PatchError::Refused(PatchRefusal::EndKnot { end: 0 }))
    );
    let zero_end = short_first_span([0.0, 10.0, 0.0], [0.0, 0.0, 0.0]);
    let d0 = v3(zero_end.derivs::<2>(0.0, Approach::Above).unwrap()[1]);
    assert_eq!(
        fit_cross_ends(&zero_end, [d0, Vec3::new(30000.0, 0.0, 0.0)], 0.5),
        Err(PatchError::Refused(PatchRefusal::EndKnot { end: 1 }))
    );
}

#[test]
fn a_twisted_side_with_skew_normals_gets_the_closed_form_across() {
    // A cubic through space on [0, 2], with the surface normals at its ends not
    // perpendicular to the side's tangent: the transverse direction there is the unit
    // `n x C'`, which is in the tangent plane (perpendicular to `n`) and to `C'` whatever
    // the skew, and `B = p C' + q T` with `p`, `q` and `T` linear in the parameter.
    let c = bezier(
        0.0,
        2.0,
        vec![
            [0.0, 0.0, 0.0],
            [1.0, 2.0, 0.5],
            [2.5, 1.0, 2.0],
            [3.0, -1.0, 3.0],
        ],
    );
    let (ns, ne) = (Vec3::new(0.4, 0.3, 1.0), Vec3::new(-0.5, 0.2, 0.9));
    let d = |t: f64, side: Approach| v3(c.derivs::<2>(t, side).unwrap()[1]);
    let (ds, de) = (d(0.0, Approach::Above), d(2.0, Approach::Below));
    // The skew is real: neither normal is perpendicular to its tangent.
    assert!(ns.dot(ds).abs() > 0.1 * ns.length() * ds.length());
    assert!(ne.dot(de).abs() > 0.1 * ne.length() * de.length());
    let (ts, te) = (
        ns.cross(ds) * (1.0 / ns.cross(ds).length()),
        ne.cross(de) * (1.0 / ne.cross(de).length()),
    );
    // The ends of the transverse direction: in the tangent plane, across the side.
    assert!(ts.dot(ns).abs() < 1e-15 && ts.dot(ds).abs() < 1e-12 * ds.length());
    assert!(te.dot(ne).abs() < 1e-15 && te.dot(de).abs() < 1e-12 * de.length());
    // The end vectors: the start's has a part out of its (C', T) plane, the end's has none.
    let bs = ds * 0.6 + ts * 1.3 + ds.cross(ts) * 0.5;
    let be = de * 0.3 - te * 0.8;
    let b = cross_derivative(&c, [ns, ne], [bs, be]).unwrap();
    assert_eq!(b.domain(), c.domain());
    let (p0, q0) = (bs.dot(ds) / ds.length_squared(), bs.dot(ts));
    let (p1, q1) = (be.dot(de) / de.length_squared(), be.dot(te));
    // `p`, `q` and `T` are linear in the parameter. The start's control point is `bs`
    // itself, so its part out of the (C', T) plane stays on the first basis function,
    // `(1 - l)^3` on this single span.
    let out = bs - ds * p0 - ts * q0;
    assert!(out.length() > 0.1);
    for i in 0..=40 {
        let t = 2.0 * f64::from(i) / 40.0;
        let l = t / 2.0;
        let want = d(t, Approach::Above) * (p0 + (p1 - p0) * l)
            + (ts + (te - ts) * l) * (q0 + (q1 - q0) * l);
        let got = v3(b.point(t, Approach::Above).unwrap());
        let want = want + out * ((1.0 - l) * (1.0 - l) * (1.0 - l));
        assert!((got - want).length() < 1e-12, "{t}: {got:?} {want:?}");
    }
    assert_eq!(v3(b.points()[0]), bs);
    assert_eq!(v3(*b.points().last().unwrap()), be);
    // A normal along the side's tangent has no transverse direction.
    assert_eq!(
        cross_derivative(&c, [ds, ne], [bs, be]),
        Err(PatchError::Refused(PatchRefusal::NoTangent { end: 0 }))
    );
}
