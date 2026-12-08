// Written for solidcorex. Apache-2.0.
//! Two patches on opposite sides of the plane of a rim each has in it (the pin's boundary
//! plane test, proved; row PF693).

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::super::plane::{NotOneCurve, boundary_plane, one_curve};
use super::super::{CurveBound, End, Ends, Rim};
use super::{run, zone};

/// A rigid motion: a turn (the unit quaternion (1, 2, 3, 4) / sqrt 30, whose matrix is
/// rational), then a move, or none.
type Motion = Option<([[f64; 3]; 3], [f64; 3])>;

fn turned() -> ([[f64; 3]; 3], [f64; 3]) {
    let r = [[-20.0, 4.0, 22.0], [20.0, -10.0, 20.0], [10.0, 28.0, 4.0]]
        .map(|row| row.map(|x: f64| x / 30.0));
    (r, [10.0, -20.0, 5.0])
}

fn moved(p: [f64; 3], m: Motion) -> [f64; 3] {
    match m {
        None => p,
        Some((r, d)) => [0, 1, 2].map(|k| r[k][0] * p[0] + r[k][1] * p[1] + r[k][2] * p[2] + d[k]),
    }
}

/// A biquadratic band over `[0, 1]^2`: along `u` an arch (`x` from -1 to 1 shifted by
/// `dx`, `y` up to 0.3 in the middle), across `v` its rows at heights `z`; its rim at
/// `v = 0` lies in the plane `z = z[0]`.
fn band(z: [f64; 3], dx: f64, m: Motion) -> (Surface, Extent2d) {
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..3_u32 {
        for zj in z {
            let x = f64::from(i) - 1.0 + dx;
            let y = if i == 1 { 0.6 } else { 0.0 };
            pts.push(moved([x, y, zj], m));
        }
    }
    let n = NurbsSurface::new(kv(), kv(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    let d = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}

fn plane(pair: &[(Surface, Extent2d); 2]) -> Option<super::super::Traced> {
    let [(a, ae), (b, be)] = pair;
    boundary_plane(
        [a, b],
        [ae, be],
        zone().mm(),
        false,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Two bands on either side of `z = 0` sharing their rim there (a loft's bands joined at a
/// section) meet along that rim alone: one curve, the rim, on both patches' rims, the surfaces
/// touching along it. Both orders, in place and turned.
#[test]
fn bands_on_either_side_of_a_shared_rim_meet_along_it() {
    for m in [None, Some(turned())] {
        let up = band([0.0, 0.5, 1.0], 0.0, m);
        let down = band([0.0, -0.5, -1.0], 0.0, m);
        for pair in [[up.clone(), down.clone()], [down, up.clone()]] {
            let t = plane(&pair).expect("the plane test answers");
            assert_eq!(t.branches.len(), 1);
            assert!(t.touches.is_empty() && t.nodes.is_empty() && t.coincident.is_empty());
            let b = &t.branches[0];
            assert_eq!(
                b.ends,
                Ends::Open {
                    start: End::Rim(Rim::Both),
                    end: End::Rim(Rim::Both)
                }
            );
            assert!(matches!(b.certificate.curve, CurveBound::ToSurfaces(_)));
            assert!(b.certificate.curve.to_surfaces().mm() <= 0.25 * zone().mm());
            // The curve is the rim: on the plane `z = 0`, and each pcurve maps onto it.
            let (lo, hi) = (b.curve.knots()[0], *b.curve.knots().last().unwrap());
            for k in 0..=16 {
                let s = lo + (hi - lo) * f64::from(k) / 16.0;
                let p = b.curve.point(s, Approach::Above).unwrap();
                let local = match m {
                    None => p,
                    Some((r, d)) => {
                        let q = [p[0] - d[0], p[1] - d[1], p[2] - d[2]];
                        [0, 1, 2].map(|j| r[0][j] * q[0] + r[1][j] * q[1] + r[2][j] * q[2])
                    }
                };
                assert!(local[2].abs() < 1e-12, "{local:?} is off the rim's plane");
                for (side, pc) in pair.iter().zip(&b.pcurves) {
                    let uv = pc.point(s);
                    assert!(uv.y == 0.0, "the pcurve leaves the rim at {uv:?}");
                    let q = side.0.point(uv);
                    let gap = dist([q.x, q.y, q.z], p);
                    assert!(gap < 1e-12, "pcurve {gap}");
                }
            }
            // The whole intersection: the general method answers the same curve (the bounds
            // on the two surfaces are those of the patch it takes the rim of, in its order).
            let whole = run(&pair, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(whole.branches.len(), 1);
            assert_eq!(
                (&whole.branches[0].curve, &whole.branches[0].pcurves),
                (&b.curve, &b.pcurves)
            );
            assert!(whole.touches.is_empty() && whole.nodes.is_empty());
        }
    }
}

/// Two bands whose rims in one plane meet end to end touch at that point alone.
#[test]
fn bands_whose_rims_meet_end_to_end_touch() {
    for m in [None, Some(turned())] {
        let up = band([0.0, 0.5, 1.0], 0.0, m);
        let down = band([0.0, -0.5, -1.0], 2.0, m);
        for (k, pair) in [[up.clone(), down.clone()], [down, up.clone()]]
            .into_iter()
            .enumerate()
        {
            let t = plane(&pair).expect("the plane test answers");
            assert!(t.branches.is_empty() && t.nodes.is_empty());
            assert_eq!(t.touches.len(), 1);
            let touch = &t.touches[0];
            let want = moved([1.0, 0.0, 0.0], m);
            let gap = dist([touch.point.x, touch.point.y, touch.point.z], want);
            assert!(gap < 1e-12, "{gap}");
            // The upper band's end at u = 1, the lower's start at u = 0.
            let us = if k == 0 { [1.0, 0.0] } else { [0.0, 1.0] };
            assert_eq!([touch.uv[0].x, touch.uv[1].x], us);
            assert_eq!([touch.uv[0].y, touch.uv[1].y], [0.0, 0.0]);
        }
    }
}

/// Bands whose rims lie in one plane but apart meet nowhere: the plane test proves it.
#[test]
fn bands_with_rims_apart_in_the_plane_do_not_meet() {
    let up = band([0.0, 0.5, 1.0], 0.0, None);
    let down = band([0.0, -0.5, -1.0], 2.5, None);
    for pair in [[up.clone(), down.clone()], [down, up.clone()]] {
        let t = plane(&pair).expect("the plane test answers");
        assert!(t.is_empty());
    }
}

/// What the test does not take: a band that reaches back over the plane, one whose rim
/// stands off it, and one on the same side.
#[test]
fn bands_not_on_opposite_sides_of_the_plane_are_left_to_the_survey() {
    let up = band([0.0, 0.5, 1.0], 0.0, None);
    for other in [
        // its middle row over the plane
        band([0.0, 0.2, -1.0], 0.0, None),
        // its rim a little below the plane: the strip is wider than the bar
        band([-1.0e-3, -0.5, -1.0], 0.0, None),
        // on the same side
        band([0.0, 0.25, 0.5], 0.0, None),
        // its rim row in the plane, its next row in it too
        band([0.0, 0.0, -1.0], 0.0, None),
    ] {
        for pair in [[up.clone(), other.clone()], [other.clone(), up.clone()]] {
            assert!(plane(&pair).is_none());
        }
    }
}

/// The strip's bound decides, a rim that stands off the plane by a rounding is still taken:
/// both orders.
#[test]
fn a_rim_a_rounding_off_the_plane_is_still_the_rim() {
    let up = band([0.0, 0.5, 1.0], 0.0, None);
    let down = band([-1.0e-15, -0.5, -1.0], 0.0, None);
    for pair in [[up.clone(), down.clone()], [down, up.clone()]] {
        let t = plane(&pair).expect("the plane test answers");
        assert_eq!(t.branches.len(), 1);
    }
}

/// A band whose rows across `v` rise in `z` by 3 a unit of `v` from `z0`, over a clip in `v`:
/// the net reaches past the clip on both sides of the plane `z = 0`, which crosses it at
/// `v = -z0 / 3`.
fn long_band(z0: f64, v: (f64, f64), m: Motion) -> (Surface, Extent2d) {
    let (s, _) = band([z0, z0 + 1.5, z0 + 3.0], 0.0, m);
    (s, Extent2d::from_bounds(0.0, v.0, 1.0, v.1).unwrap())
}

/// Faces whose clips stop inside their nets, at the plane both cross (the `booleans/1140`
/// pairs whose clips stop at the halving cut): each net is cut to its clip first, and the
/// clips' sides there meet along the shared rim, as two bands' rims do. Both orders, in place
/// and turned.
#[test]
fn faces_clipped_inside_their_nets_at_a_shared_plane_meet_along_it() {
    for m in [None, Some(turned())] {
        // z = -1 + 3 v, in the plane at v = 1/3; above it over [1/3, 1].
        let up = long_band(-1.0, (1.0 / 3.0, 1.0), m);
        // z = -2 + 3 v, in the plane at v = 2/3; below it over [0, 2/3].
        let down = long_band(-2.0, (0.0, 2.0 / 3.0), m);
        for (k, pair) in [[up.clone(), down.clone()], [down, up.clone()]]
            .into_iter()
            .enumerate()
        {
            let t = plane(&pair).expect("the plane test answers");
            assert_eq!(t.branches.len(), 1);
            assert!(t.touches.is_empty() && t.nodes.is_empty() && t.coincident.is_empty());
            let b = &t.branches[0];
            assert!(b.certificate.curve.to_surfaces().mm() <= 0.25 * zone().mm());
            let at = if k == 0 {
                [1.0 / 3.0, 2.0 / 3.0]
            } else {
                [2.0 / 3.0, 1.0 / 3.0]
            };
            let (lo, hi) = (b.curve.knots()[0], *b.curve.knots().last().unwrap());
            for j in 0..=16 {
                let s = lo + (hi - lo) * f64::from(j) / 16.0;
                let p = b.curve.point(s, Approach::Above).unwrap();
                for ((side, pc), v) in pair.iter().zip(&b.pcurves).zip(at) {
                    let uv = pc.point(s);
                    // The pcurve's line is evaluated, so a third is held to rounding.
                    assert!(
                        (uv.y - v).abs() <= 4.0 * f64::EPSILON,
                        "the pcurve leaves the clip's side at {uv:?}"
                    );
                    let q = side.0.point(uv);
                    let gap = dist([q.x, q.y, q.z], p);
                    assert!(gap < 1e-12, "pcurve {gap}");
                }
            }
            // The same faces over their whole nets cross the plane: no answer.
            let whole = pair
                .clone()
                .map(|(s, _)| (s, Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()));
            assert!(plane(&whole).is_none());
        }
    }
}

/// A clip cut inside the net that leaves the far rows across the plane is still left to the
/// survey: the cut does not make a crossing patch a standing one.
#[test]
fn a_clip_that_still_crosses_the_plane_is_left_to_the_survey() {
    let up = long_band(-1.0, (1.0 / 3.0, 1.0), None);
    // z = -2 + 3 v over [0, 0.8]: past the plane at 2/3.
    let across = long_band(-2.0, (0.0, 0.8), None);
    for pair in [[up.clone(), across.clone()], [across, up.clone()]] {
        assert!(plane(&pair).is_none());
    }
}

/// A rational band: along `u` a quarter of the unit circle (weights `1, w, 1`, `w` the
/// circle's `sqrt(2) / 2` as some side rounds it), across `v` its rows at heights `z`.
fn arc_band(z: [f64; 3], w: f64) -> (Surface, Extent2d) {
    let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let arch = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let mut pts = Vec::new();
    let mut ws = Vec::new();
    for (i, xy) in arch.iter().enumerate() {
        for zj in z {
            pts.push([xy[0], xy[1], zj]);
            ws.push(if i == 1 { w } else { 1.0 });
        }
    }
    let n = NurbsSurface::new(
        kv(),
        kv(),
        Net::new(3, 3, pts).unwrap(),
        Some(Net::new(3, 3, ws).unwrap()),
    )
    .unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

/// Bands whose rims are one circle with its middle weight rounded a unit apart on each side
/// (`booleans/1140`'s halving-cut pairs) meet along the rim: the weights' share of the gap
/// is bounded and within the bar, both orders. Weights far apart are another rim.
#[test]
fn rims_whose_weights_are_a_rounding_apart_are_one_rim() {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let up = arc_band([0.0, 0.5, 1.0], w);
    let down = arc_band([0.0, -0.5, -1.0], w.next_up());
    for pair in [[up.clone(), down.clone()], [down, up.clone()]] {
        let t = plane(&pair).expect("the plane test answers");
        assert_eq!(t.branches.len(), 1);
        let b = &t.branches[0];
        assert!(b.certificate.curve.to_surfaces().mm() <= 0.25 * zone().mm());
        let (lo, hi) = (b.curve.knots()[0], *b.curve.knots().last().unwrap());
        for j in 0..=16 {
            let s = lo + (hi - lo) * f64::from(j) / 16.0;
            let p = b.curve.point(s, Approach::Above).unwrap();
            // On the unit circle in the plane z = 0.
            assert!(
                ((p[0] * p[0] + p[1] * p[1]).sqrt() - 1.0).abs() < 1e-14 && p[2] == 0.0,
                "{p:?}"
            );
            for (side, pc) in pair.iter().zip(&b.pcurves) {
                let q = side.0.point(pc.point(s));
                assert!(dist([q.x, q.y, q.z], p) < 1e-14);
            }
        }
    }
    // A rim whose middle weight is half the circle's is another conic: no branch here.
    let other = arc_band([0.0, -0.5, -1.0], 0.5 * w);
    for pair in [[up.clone(), other.clone()], [other, up.clone()]] {
        assert!(plane(&pair).is_none_or(|t| t.branches.is_empty()));
    }
}

/// A biquadratic-across band like [`band`] whose rim at `v = 0` runs along `u` on the knots
/// `ku` with the plane points `arch`, over the `u` domain of `ku`.
fn band_on(z: [f64; 3], ku: &[f64], degree: usize, arch: &[[f64; 2]]) -> (Surface, Extent2d) {
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let ku = KnotVector::new(degree, ku.to_vec()).unwrap();
    let (lo, hi) = (ku.knots()[0], *ku.knots().last().unwrap());
    let mut pts = Vec::new();
    for xy in arch {
        for zj in z {
            pts.push([xy[0], xy[1], zj]);
        }
    }
    let n = NurbsSurface::new(ku, kv, Net::new(arch.len(), 3, pts).unwrap(), None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap(),
    )
}

/// The lower bands whose rim is [`band`]'s arch `y = 0.3 (1 - x^2)`, `z = 0`, on other knots:
/// with the knot `1/2` inserted, raised to degree 3, over `[0, 2]` and over `[5, 6]`, and with
/// the knot inserted over `[0, 4]`.
fn other_knots() -> Vec<(&'static str, (Surface, Extent2d))> {
    let z = [0.0, -0.5, -1.0];
    let arch = [[-1.0, 0.0], [0.0, 0.6], [1.0, 0.0]];
    let refined = [[-1.0, 0.0], [-0.5, 0.3], [0.5, 0.3], [1.0, 0.0]];
    let third = 1.0 / 3.0;
    let raised = [[-1.0, 0.0], [-third, 0.4], [third, 0.4], [1.0, 0.0]];
    vec![
        (
            "refined",
            band_on(z, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], 2, &refined),
        ),
        (
            "raised",
            band_on(z, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3, &raised),
        ),
        (
            "scaled",
            band_on(z, &[0.0, 0.0, 0.0, 2.0, 2.0, 2.0], 2, &arch),
        ),
        (
            "shifted",
            band_on(z, &[5.0, 5.0, 5.0, 6.0, 6.0, 6.0], 2, &arch),
        ),
        (
            "refined and scaled",
            band_on(z, &[0.0, 0.0, 0.0, 2.0, 4.0, 4.0, 4.0], 2, &refined),
        ),
    ]
}

/// Bands sharing their rim in `z = 0` whose rims are one curve on different knots (refined,
/// raised a degree, the domain scaled or shifted) meet along it, as on one knot vector: one
/// branch, each pcurve the rim's iso line, mapped onto the arch's closed form. Both orders.
#[test]
fn rims_of_one_curve_on_different_knots_are_one_rim() {
    let up = band([0.0, 0.5, 1.0], 0.0, None);
    for (name, down) in other_knots() {
        for pair in [[up.clone(), down.clone()], [down.clone(), up.clone()]] {
            let t = plane(&pair).unwrap_or_else(|| panic!("{name}: the plane test answers"));
            assert_eq!(t.branches.len(), 1, "{name}");
            assert!(t.touches.is_empty() && t.nodes.is_empty(), "{name}");
            let b = &t.branches[0];
            assert!(b.certificate.curve.to_surfaces().mm() <= 0.25 * zone().mm());
            let (lo, hi) = (b.curve.knots()[0], *b.curve.knots().last().unwrap());
            for j in 0..=16 {
                let s = lo + (hi - lo) * f64::from(j) / 16.0;
                let p = b.curve.point(s, Approach::Above).unwrap();
                // On the arch y = 0.3 (1 - x^2) in the plane z = 0.
                assert!(
                    (p[1] - 0.3 * (1.0 - p[0] * p[0])).abs() < 1e-14 && p[2] == 0.0,
                    "{name}: {p:?}"
                );
                for (side, pc) in pair.iter().zip(&b.pcurves) {
                    let uv = pc.point(s);
                    assert!(uv.y == 0.0, "{name}: the pcurve leaves the rim at {uv:?}");
                    let q = side.0.point(uv);
                    let gap = dist([q.x, q.y, q.z], p);
                    assert!(gap < 1e-14, "{name}: pcurve {gap}");
                }
            }
        }
    }
}

/// The rims of two bands as curves (their `v = 0` sides).
fn rims_of(a: &(Surface, Extent2d), b: &(Surface, Extent2d)) -> [NurbsCurve<3>; 2] {
    [a, b].map(|(s, _)| {
        let Surface::Nurbs(n) = s else { panic!() };
        n.iso(ParamAxis::V, 0.0).unwrap()
    })
}

/// Rims on different knots that are not one curve are refused with the reason: a domain
/// whose knots do not map exactly (`0.3` over `[0, 3]` onto `0.1` over `[0, 1]`), and an arch
/// that is another parabola (its top at `0.35`, raised a degree).
#[test]
fn rims_on_different_knots_that_are_not_one_curve_are_refused() {
    let z = [0.0, -0.5, -1.0];
    let arch = [[-1.0, 0.0], [-0.8, 0.12], [0.8, 0.12], [1.0, 0.0]];
    let tenth = band_on(z, &[0.0, 0.0, 0.0, 0.1, 1.0, 1.0, 1.0], 2, &arch);
    let thirds = band_on(z, &[0.0, 0.0, 0.0, 0.3, 3.0, 3.0, 3.0], 2, &arch);
    let [a, b] = rims_of(&tenth, &thirds);
    assert_eq!(
        one_curve(&a, &b, zone().mm()).unwrap_err(),
        NotOneCurve::Map
    );
    let up = band([0.0, 0.5, 1.0], 0.0, None);
    let third = 1.0 / 3.0;
    let higher = [
        [-1.0, 0.0],
        [-third, 0.35 * 4.0 / 3.0],
        [third, 0.35 * 4.0 / 3.0],
        [1.0, 0.0],
    ];
    let other = band_on(z, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3, &higher);
    let [a, b] = rims_of(&up, &other);
    assert_eq!(
        one_curve(&a, &b, zone().mm()).unwrap_err(),
        NotOneCurve::Apart
    );
    for pair in [[up.clone(), other.clone()], [other, up]] {
        assert!(plane(&pair).is_none_or(|t| t.branches.is_empty()));
    }
    // The same curve on the mapped knots is one curve, with its bound.
    for (name, down) in other_knots() {
        let [a, b] = rims_of(&band([0.0, 0.5, 1.0], 0.0, None), &down);
        let one = one_curve(&a, &b, zone().mm()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(one.gap <= 1e-14, "{name}: {}", one.gap);
    }
}

/// Bands sharing their rim in `z = 0` whose rims run opposite ways (the lower band's `u`
/// from `x = 1` to `x = -1`: the pin's swapped second interval) meet along it as when they
/// run one way: one branch along the first rim, the second's pcurve its iso line run back,
/// each mapped onto the arch's closed form. On one knot vector and on others (refined, raised
/// a degree, shifted), both orders.
#[test]
fn rims_that_run_opposite_ways_are_one_rim() {
    let z = [0.0, -0.5, -1.0];
    let back = |a: &[[f64; 2]]| a.iter().rev().copied().collect::<Vec<_>>();
    let arch = [[-1.0, 0.0], [0.0, 0.6], [1.0, 0.0]];
    let refined = [[-1.0, 0.0], [-0.5, 0.3], [0.5, 0.3], [1.0, 0.0]];
    let third = 1.0 / 3.0;
    let raised = [[-1.0, 0.0], [-third, 0.4], [third, 0.4], [1.0, 0.0]];
    let lower = [
        (
            "one knot vector",
            band_on(z, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2, &back(&arch)),
        ),
        (
            "refined",
            band_on(z, &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], 2, &back(&refined)),
        ),
        (
            "raised",
            band_on(
                z,
                &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                3,
                &back(&raised),
            ),
        ),
        (
            "shifted",
            band_on(z, &[5.0, 5.0, 5.0, 6.0, 6.0, 6.0], 2, &back(&arch)),
        ),
    ];
    let up = band([0.0, 0.5, 1.0], 0.0, None);
    for (name, down) in lower {
        for (k, pair) in [[up.clone(), down.clone()], [down.clone(), up.clone()]]
            .into_iter()
            .enumerate()
        {
            let t = plane(&pair).unwrap_or_else(|| panic!("{name} {k}: the plane test answers"));
            assert_eq!(t.branches.len(), 1, "{name} {k}");
            assert!(t.touches.is_empty() && t.nodes.is_empty(), "{name} {k}");
            let b = &t.branches[0];
            assert!(b.certificate.curve.to_surfaces().mm() <= 0.25 * zone().mm());
            let (lo, hi) = (b.curve.knots()[0], *b.curve.knots().last().unwrap());
            let mut us = Vec::new();
            for j in 0..=16 {
                let s = lo + (hi - lo) * f64::from(j) / 16.0;
                let p = b.curve.point(s, Approach::Above).unwrap();
                assert!(
                    (p[1] - 0.3 * (1.0 - p[0] * p[0])).abs() < 1e-14 && p[2] == 0.0,
                    "{name} {k}: {p:?}"
                );
                let mut u = [0.0; 2];
                for ((side, pc), u) in pair.iter().zip(&b.pcurves).zip(&mut u) {
                    let uv = pc.point(s);
                    assert!(
                        uv.y == 0.0,
                        "{name} {k}: the pcurve leaves the rim at {uv:?}"
                    );
                    let q = side.0.point(uv);
                    let gap = dist([q.x, q.y, q.z], p);
                    assert!(gap < 1e-14, "{name} {k}: pcurve {gap}");
                    *u = uv.x;
                }
                us.push(u);
            }
            // The two pcurves run opposite ways along their rims.
            let (first, last) = (us[0], us[16]);
            assert!(
                (last[0] - first[0]) * (last[1] - first[1]) < 0.0,
                "{name} {k}: {first:?} {last:?}"
            );
        }
    }
}

/// A band whose rim at `v = 0` is the Bezier curve on `rim` (its degree the points' count less
/// one) in the plane `z = 0`, its rows across `v` that rim moved to the heights `z`.
fn rim_band(rim: &[[f64; 2]], z: [f64; 3]) -> (Surface, Extent2d) {
    let p = rim.len() - 1;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![1.0; p + 1]);
    let ku = KnotVector::new(p, knots).unwrap();
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for xy in rim {
        for zj in z {
            pts.push([xy[0], xy[1], zj]);
        }
    }
    let n = NurbsSurface::new(ku, kv, Net::new(rim.len(), 3, pts).unwrap(), None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

/// Bands on either side of `z = 0` whose rims there touch: an arch and a cup of cubics, one
/// on the other at `(0, 0.45, 0)`, tangent there. The curve search finds the touch but does
/// not prove it alone in its place, so, as the pin takes `global_curve_intersect`'s answer,
/// the touch is the answer and the result owes `BoundaryPlaneMeetings` (row PF693's sampled
/// part). Both orders.
#[test]
fn rims_that_touch_unproved_give_the_touch_owing() {
    let up = rim_band(
        &[[-1.0, 0.0], [-1.0 / 3.0, 0.6], [1.0 / 3.0, 0.6], [1.0, 0.0]],
        [0.0, 0.5, 1.0],
    );
    let down = rim_band(
        &[[-1.0, 0.9], [-1.0 / 3.0, 0.3], [1.0 / 3.0, 0.3], [1.0, 0.9]],
        [0.0, -0.5, -1.0],
    );
    for pair in [[up.clone(), down.clone()], [down, up.clone()]] {
        let t = plane(&pair).expect("the plane test answers");
        assert!(t.branches.is_empty() && t.nodes.is_empty());
        assert_eq!(t.touches.len(), 1, "{:?}", t.touches);
        let p = t.touches[0].point;
        assert!(dist([p.x, p.y, p.z], [0.0, 0.45, 0.0]) < 1e-6, "{p:?}");
        assert_eq!(t.owed, Some(scx_num::cert::Owed::BoundaryPlaneMeetings));
    }
}
