// Written for solidcorex. Apache-2.0.
//! The pin's hood corner (`issue_1502_thicken_rim_halves`): two NURBS patches, a conic-to-arc
//! ruled strip and a rational patch, stitched along a crease that is tangent at its ends and
//! sharp between. The pin thickens it by 2 either way into a ten-face solid (rows `PF1951`,
//! `PF1954`) whose volume is Steiner's volume of the two patches' normal segments plus the
//! crease's kites, to 1e-6 (the pin's truth, ported with its closed-form patch derivatives).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{atan2, cos, tan};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, Thicken, thicken};
use scx_stitch::{Want, stitch};

type P3 = [f64; 3];
const P20: P3 = [31.680702858445635, 30.0, 23.592012766927596];
const P23: P3 = [94.0, 60.0, 70.0];

fn patch(rows: [[P3; 3]; 2], w: [[f64; 3]; 2], vm: f64) -> Brep {
    let pts: Vec<P3> = rows.iter().flatten().copied().collect();
    let s = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, vm, vm, vm]).unwrap(),
        Net::new(2, 3, pts).unwrap(),
        Some(Net::new(2, 3, w.iter().flatten().copied().collect()).unwrap()),
    )
    .unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn hood() -> Brep {
    let a = patch(
        [
            [
                P20,
                [19.834329387008736, 30.0, 39.5],
                [2.4186774283160227E-15, 30.0, 39.5],
            ],
            [P23, [47.0, 60.0, 70.0], [0.0, 60.0, 70.0]],
        ],
        [[1.0, 0.8936627288855027, 1.0], [1.0, 1.0, 1.0]],
        0.5,
    );
    let b = patch(
        [
            [
                [33.260610741372545, 30.0, 21.306848033223808],
                [32.510862160493126, 30.0, 22.47722741846382],
                P20,
            ],
            [
                [100.0, 59.151471862576145, 64.06030303803301],
                [100.0, 60.0, 70.0],
                P23,
            ],
        ],
        [
            [1.0, 1.0, 1.0],
            [1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0],
        ],
        1.0,
    );
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    stitch(&[&a, &b], Want::Sheets, &mut cx).unwrap().done.body
}

fn thickened(how: Thicken) -> Brep {
    let s = hood();
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    thicken(&s, how, Join::Extend, &mut cx).unwrap().body
}

#[test]
fn the_hood_corner_is_two_faces_on_seven_edges() {
    let s = hood();
    assert_eq!((s.faces().len(), s.edges().len()), (2, 7));
}

/// A hood patch as the pin's test writes it: rows (u = 0, 1) of three control points (v
/// quadratic over `[0, v_max]`), their weights.
struct Patch {
    rows: [[P3; 3]; 2],
    weights: [[f64; 3]; 2],
    v_max: f64,
}

fn hood_a() -> Patch {
    Patch {
        rows: [
            [
                P20,
                [19.834329387008736, 30.0, 39.5],
                [2.4186774283160227E-15, 30.0, 39.5],
            ],
            [P23, [47.0, 60.0, 70.0], [0.0, 60.0, 70.0]],
        ],
        weights: [[1.0, 0.8936627288855027, 1.0], [1.0, 1.0, 1.0]],
        v_max: 0.5,
    }
}

fn hood_b() -> Patch {
    Patch {
        rows: [
            [
                [33.260610741372545, 30.0, 21.306848033223808],
                [32.510862160493126, 30.0, 22.47722741846382],
                P20,
            ],
            [
                [100.0, 59.151471862576145, 64.06030303803301],
                [100.0, 60.0, 70.0],
                P23,
            ],
        ],
        weights: [
            [1.0, 1.0, 1.0],
            [1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0],
        ],
        v_max: 1.0,
    }
}

fn v3(p: P3) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

impl Patch {
    /// The point and its first and second derivatives (S, Su, Sv, Suu, Suv, Svv), by the
    /// quotient rule on the homogeneous patch.
    fn derivs(&self, u: f64, v: f64) -> [Vec3; 6] {
        let t = v / self.v_max;
        let s = 1.0 / self.v_max;
        let bu = [[1.0 - u, u], [-1.0, 1.0], [0.0, 0.0]];
        let bv = [
            [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t],
            [-2.0 * (1.0 - t) * s, (2.0 - 4.0 * t) * s, 2.0 * t * s],
            [2.0 * s * s, -4.0 * s * s, 2.0 * s * s],
        ];
        let h = |a: usize, b: usize| -> (Vec3, f64) {
            let mut p = Vec3::new(0.0, 0.0, 0.0);
            let mut w = 0.0;
            for ((bui, row), wrow) in bu[a].iter().zip(&self.rows).zip(&self.weights) {
                for ((bvj, pt), wt) in bv[b].iter().zip(row).zip(wrow) {
                    let c = bui * bvj * wt;
                    p += v3(*pt) * c;
                    w += c;
                }
            }
            (p, w)
        };
        let (p, w) = h(0, 0);
        let (pu, wu) = h(1, 0);
        let (pv, wv) = h(0, 1);
        let (puu, wuu) = h(2, 0);
        let (puv, wuv) = h(1, 1);
        let (pvv, wvv) = h(0, 2);
        let s0 = p * (1.0 / w);
        let su = (pu - s0 * wu) * (1.0 / w);
        let sv = (pv - s0 * wv) * (1.0 / w);
        let suu = (puu - su * (2.0 * wu) - s0 * wuu) * (1.0 / w);
        let svv = (pvv - sv * (2.0 * wv) - s0 * wvv) * (1.0 / w);
        let suv = (puv - su * wv - sv * wu - s0 * wuv) * (1.0 / w);
        [s0, su, sv, suu, suv, svv]
    }

    /// The unit normal (`S_u x S_v`) and its derivatives, and the tangents.
    fn normal(&self, u: f64, v: f64) -> (Vec3, Vec3, Vec3, Vec3, Vec3) {
        let [_, su, sv, suu, suv, svv] = self.derivs(u, v);
        let big_n = su.cross(sv);
        let l = big_n.length();
        let n = big_n * (1.0 / l);
        let nu_raw = suu.cross(sv) + su.cross(suv);
        let nv_raw = suv.cross(sv) + su.cross(svv);
        let nu = (nu_raw - n * n.dot(nu_raw)) * (1.0 / l);
        let nv = (nv_raw - n * n.dot(nv_raw)) * (1.0 / l);
        (n, nu, nv, su, sv)
    }

    /// Steiner's volume of the union of the normal segments of length `|d|` (side `d`).
    fn steiner(&self, d: f64, order: usize) -> f64 {
        let (xs, ws) = gauss_legendre(order);
        let mut total = 0.0;
        for (xu, wu) in xs.iter().zip(&ws) {
            let u = (xu + 1.0) / 2.0;
            for (xv, wv) in xs.iter().zip(&ws) {
                let v = (xv + 1.0) / 2.0 * self.v_max;
                let (n, nu, nv, su, sv) = self.normal(u, v);
                let a0 = su.cross(sv).dot(n);
                let a1 = (su.cross(nv) + nu.cross(sv)).dot(n);
                let a2 = nu.cross(nv).dot(n);
                let vol = a0 * d + a1 * d * d / 2.0 + a2 * d * d * d / 3.0;
                total += vol.abs() * wu * wv * 0.25 * self.v_max;
            }
        }
        total
    }
}

/// Gauss-Legendre nodes and weights on [-1, 1].
#[allow(clippy::cast_precision_loss)]
fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut xs = Vec::new();
    let mut ws = Vec::new();
    let nf = n as f64;
    for i in 1..=n {
        let mut x = cos(PI * (i as f64 - 0.25) / (nf + 0.5));
        let mut dp = 1.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let kf = k as f64;
                let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
                p0 = p1;
                p1 = p2;
            }
            dp = nf * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() < 1e-16 {
                break;
            }
        }
        xs.push(x);
        ws.push(2.0 / ((1.0 - x * x) * dp * dp));
    }
    (xs, ws)
}

/// `∫ d² tan(θ/2) ds` along the shared straight edge (A's v = 0, B's v = `v_max`, both
/// running with u from P20 to P23).
fn crease_kites(a: &Patch, b: &Patch, d: f64, order: usize) -> f64 {
    let (xs, ws) = gauss_legendre(order);
    let len = (v3(P23) - v3(P20)).length();
    let mut total = 0.0;
    for (x, w) in xs.iter().zip(&ws) {
        let u = (x + 1.0) / 2.0;
        let (na, ..) = a.normal(u, 0.0);
        let (nb, ..) = b.normal(u, b.v_max);
        let theta = atan2(na.cross(nb).length(), na.dot(nb));
        total += d * d * tan(theta / 2.0) * w * 0.5 * len;
    }
    total
}

/// Pin: `hood_corner_thickened_out_is_a_checked_solid_of_its_volume` and its `in` twin: a
/// solid of ten faces (the two faces, their offsets and the six side walls), whose volume
/// lies in the enclosure and matches the point estimate to 1e-6 relative (Out 6e-9, In
/// 8e-8). Built since the strip's swept proof narrows the frame over each cell
/// (`PF1954`) and the crease meet starts from the crease's feet (`PF1951`).
#[test]
fn the_hood_corner_thickens_to_ten_faces_either_way() {
    for d in [2.0, -2.0] {
        let how = if d > 0.0 {
            Thicken::Out(Length::from_mm(d))
        } else {
            Thicken::In(Length::from_mm(-d))
        };
        let b = thickened(how);
        assert_eq!(b.faces().len(), 10, "{how:?}");
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let class = scx_check::check(&b, &mut cx, Scope::Import).unwrap().class;
        assert_eq!(class, Class::Solid, "{how:?}");
        let (a, bb) = (hood_a(), hood_b());
        let s = a.steiner(d, 40) + bb.steiner(d, 40);
        let c = crease_kites(&a, &bb, d, 40);
        let (lo, hi, estimate) = if d > 0.0 {
            (s - 2.0 * c, s, s - c)
        } else {
            (s, s + 2.0 * c, s + c)
        };
        // integrated to the pin's 1e-10, far inside the 1e-6 the estimate is checked to; it
        // refused StepControl on an offset face whose trim runs along the net's last knot, a
        // crease, read from the span past it (PF2015)
        let got = volume(
            &b,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let v = got.value;
        assert_eq!(got.owed, None, "{how:?}");
        // Each face is held to its integrand's scale (face 0's is 60 times its volume), so the
        // body's stated error is a little above 1e-10 of its volume (1.5e-10 either way).
        assert!(got.error <= 1e-9 * v, "{how:?}: error {} of {v}", got.error);
        assert!(
            lo <= v && v <= hi,
            "{how:?}: volume {v} outside [{lo}, {hi}]"
        );
        assert!(
            (v - estimate).abs() <= 1e-6 * estimate,
            "{how:?}: volume {v}, estimate {estimate} (rel {:.2e})",
            (v - estimate).abs() / estimate
        );
    }
}
