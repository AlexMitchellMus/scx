// Written for solidcorex. Apache-2.0.
//! The pin's `srf_deviation` tests, on the patch form (knots that differ both ways) as well as
//! on paired lines, and rational surfaces.

use super::*;

type S = NurbsSurface<3>;

fn clamped_uniform(n: usize, p: usize) -> Vec<f64> {
    let inner = n - p;
    let mut k = vec![0.0; p + 1];
    k.extend((1..inner).map(|j| j as f64 / inner as f64));
    k.extend(vec![1.0; p + 1]);
    k
}

/// A bicubic on a 5 x 4 net over [0, 1]², a gentle hill (the pin's).
fn hill_points() -> Vec<[f64; 3]> {
    let mut pts = Vec::new();
    for i in 0..5_u32 {
        for j in 0..4_u32 {
            let (x, y) = (f64::from(i) * 2.0, f64::from(j) * 3.0);
            let z = f64::from((i * j) % 3) - 0.5 * f64::from(j);
            pts.push([x, y, z]);
        }
    }
    pts
}

fn surface(points: Vec<[f64; 3]>, weights: Option<Vec<f64>>, u_end: f64) -> S {
    let u: Vec<f64> = clamped_uniform(5, 3).iter().map(|t| t * u_end).collect();
    let u = KnotVector::new(3, u).unwrap();
    let v = KnotVector::new(3, clamped_uniform(4, 3)).unwrap();
    let w = weights.map(|w| Net::new(5, 4, w).unwrap());
    NurbsSurface::new(u, v, Net::new(5, 4, points).unwrap(), w).unwrap()
}

fn hill() -> S {
    surface(hill_points(), None, 1.0)
}

/// `s` with knots inserted along u and its degree raised along v: knots that differ both ways
/// from `s`'s, so the patch form is taken.
fn refined(s: &S) -> S {
    s.insert_knot(ParamAxis::U, 0.3, 1)
        .unwrap()
        .insert_knot(ParamAxis::U, 0.7, 2)
        .unwrap()
        .elevate(ParamAxis::V, 2)
        .unwrap()
}

/// The largest sampled distance over a 41 x 41 grid.
fn sampled(a: &S, b: &S) -> f64 {
    let mut most = 0.0_f64;
    for i in 0..=40 {
        for j in 0..=40 {
            let uv = [f64::from(i) / 40.0, f64::from(j) / 40.0];
            let p = a.point(uv, [Approach::Below; 2]).unwrap();
            let q = b.point(uv, [Approach::Below; 2]).unwrap();
            let d = p
                .iter()
                .zip(q)
                .map(|(x, y)| (x - y) * (x - y))
                .sum::<f64>()
                .sqrt();
            most = most.max(d);
        }
    }
    most
}

#[test]
fn a_surface_is_no_distance_from_itself_or_its_refinements() {
    let s = hill();
    assert!(s.distance(&s).unwrap() < 1e-12);
    let more = s.insert_knot(ParamAxis::U, 0.3, 1).unwrap();
    let higher = s.elevate(ParamAxis::V, 2).unwrap();
    let both = refined(&s);
    for other in [&more, &higher, &both] {
        let d = s.distance(other).unwrap();
        assert!(d < 1e-12, "{d}");
        let d = other.distance(&s).unwrap();
        assert!(d < 1e-12, "{d}");
    }
}

#[test]
fn a_moved_control_point_is_bounded_by_its_move_and_holds_every_sampled_gap() {
    let s = hill();
    let mut pts = hill_points();
    pts[2 * 4 + 1][2] += 1.0;
    let m = surface(pts, None, 1.0);
    // paired lines, then the patch form against a refinement of the moved surface
    for other in [m.clone(), refined(&m)] {
        let d = s.distance(&other).unwrap();
        assert!(d <= 1.0 + 1e-12, "{d}");
        let seen = sampled(&s, &other);
        assert!(seen <= d, "{seen} past {d}");
        assert!(seen > 0.1, "{seen}");
    }
}

#[test]
fn the_bound_follows_the_surfaces_size_not_their_place() {
    let far_points: Vec<[f64; 3]> = hill_points()
        .into_iter()
        .map(|[x, y, z]| [x + 1e9, y, z])
        .collect();
    let far = surface(far_points, None, 1.0);
    let d = far.distance(&far).unwrap();
    assert!(d < 1e-9, "{d}");
    // a refinement rounds at the place's magnitude, and the bound is of that rounding's size,
    // not the place's (a sampled gap there is the evaluation's own rounding, not a truth)
    let r = refined(&far);
    let d = far.distance(&r).unwrap();
    assert!(d < 1e-5, "{d}");
}

#[test]
fn rational_surfaces_are_bounded_through_their_homogeneous_forms() {
    let s = hill();
    let unit = surface(hill_points(), Some(vec![1.0; 20]), 1.0);
    // within the rounding of the cross form's products (it counts more steps than the
    // homogeneous form did)
    let d = s.distance(&refined(&unit)).unwrap();
    assert!(d < 1e-11, "{d}");
    let mut w = vec![1.0; 20];
    w[2 * 4 + 1] = 2.0;
    let heavy = surface(hill_points(), Some(w), 1.0);
    let other = refined(&heavy);
    let d = s.distance(&other).unwrap();
    let seen = sampled(&s, &other);
    assert!(seen > 0.1 && seen <= d, "{seen} against {d}");
    let d = other.distance(&s).unwrap();
    assert!(seen <= d, "{seen} against {d}");
}

#[test]
fn surfaces_on_different_domains_are_refused_by_direction() {
    let s = hill();
    let wide = surface(hill_points(), None, 2.0);
    let e = s.distance(&wide).unwrap_err();
    assert!(
        matches!(
            e,
            NurbsSurfaceError::Deviation {
                axis: ParamAxis::U,
                cause: DeviationError::Domains { .. }
            }
        ),
        "{e:?}"
    );
}

/// A quarter cylinder of radius 5 and height 10 (rational quadratic across, a line along).
fn quarter() -> S {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(
            3,
            2,
            vec![
                [5.0, 0.0, 0.0],
                [5.0, 0.0, 10.0],
                [5.0, 5.0, 0.0],
                [5.0, 5.0, 10.0],
                [0.0, 5.0, 0.0],
                [0.0, 5.0, 10.0],
            ],
        )
        .unwrap(),
        Some(Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap()),
    )
    .unwrap()
}

/// The quarter cylinder fitted by a polynomial cubic on `spans` uniform spans across (the
/// line along kept), by least squares through 4 samples a control point plus one.
fn cubic_refit(spans: usize) -> S {
    let q = quarter();
    let n = spans + 3;
    let m = 4 * n + 1;
    let ku = KnotVector::new(3, clamped_uniform(n, 3)).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let u: Vec<f64> = (0..m).map(|i| i as f64 / (m - 1) as f64).collect();
    let v = vec![0.0, 0.5, 1.0];
    let mut grid = Vec::new();
    for &s in &u {
        for &t in &v {
            let a = if s == 0.0 {
                Approach::Above
            } else {
                Approach::Below
            };
            let b = if t == 0.0 {
                Approach::Above
            } else {
                Approach::Below
            };
            grid.push(q.point([s, t], [a, b]).unwrap());
        }
    }
    let grid = Net::new(m, 3, grid).unwrap();
    crate::fit::least_squares_on(&grid, &ku, &kv, &u, &v).unwrap()
}

/// A polynomial refit of a rational surface is bounded near its true gap through the cross
/// form, where the homogeneous bound (the weights' difference over the least weight) is
/// many times the gap; the bound holds every sampled gap, either way round.
#[test]
fn a_polynomial_refit_of_a_rational_surface_is_bounded_near_its_gap() {
    let q = quarter();
    for spans in [1, 4] {
        let fit = cubic_refit(spans);
        let seen = sampled(&q, &fit);
        let d = fit.distance(&q).unwrap();
        let back = q.distance(&fit).unwrap();
        assert!(seen <= d && seen <= back, "{seen} past {d} or {back}");
        assert!(
            d <= 10.0 * seen && back <= 10.0 * seen,
            "{spans}: {d} {back} against {seen}"
        );
        // the homogeneous bound for the same pair, as distance_along gives it
        let loose = fit.distance_along(&q, ParamAxis::U).unwrap();
        assert!(loose > 10.0 * d, "{spans}: {loose} against {d}");
    }
}

/// One rational surface with its weights scaled is the same surface: the cross form is zero
/// there up to rounding, where the homogeneous bound sees the weights' difference.
#[test]
fn a_rational_surface_with_its_weights_scaled_is_no_distance_from_itself() {
    let q = quarter();
    let w = q.weights().unwrap().map(|x| 3.0 * x);
    let scaled = NurbsSurface::new(
        q.knot_vector(ParamAxis::U).clone(),
        q.knot_vector(ParamAxis::V).clone(),
        q.points().clone(),
        Some(w),
    )
    .unwrap();
    let d = q.distance(&scaled).unwrap();
    assert!(d < 1e-10, "{d}");
    let loose = q.distance_along(&scaled, ParamAxis::U).unwrap();
    assert!(loose > 1.0, "{loose}");
    let r = refined(&scaled);
    let d = q.distance(&r).unwrap();
    assert!(d < 1e-10, "{d}");
}
