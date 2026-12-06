// Written for solidcorex. Apache-2.0.
//! The pin's planar 3-D profile tests (`profiles3d_tests.rs`, #741) replayed against
//! `scx_planar::wire3d::find_planar_3d_profiles` (research 88 PT40; rows added by PF1358), rows of the sketch replay
//! (`t_sketch_replay`).
//!
//! Each scene is the pin test's drawing: the sketch's in-plane lines (sketch plane XY) and
//! its wire polylines. Where the pin draws a wire through its record's sampler (a 3-D spline,
//! arc or fit wire: `add_drawn_wire_in`, `add_drawn_arc_in`), the scene passes a polyline of
//! the same curve instead: the sampling is the record's, the test is of the loop finding.
//! The assertions are the pin test's own, at its tolerances.

#![allow(clippy::disallowed_methods)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::wire3d::{
    Plane3, PlaneLine, Profile3D as Profile3, Wire3, find_planar_3d_profiles,
};

use core::f64::consts::PI;

type Run = fn() -> Result<String, String>;

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn find(lines: &[(Point2, Point2)], wires: &[Vec<Point3>]) -> Result<Vec<Profile3>, String> {
    let lines: Vec<PlaneLine> = lines
        .iter()
        .enumerate()
        .map(|(i, &(a, b))| PlaneLine {
            id: format!("l{i}"),
            a,
            b,
        })
        .collect();
    let wires: Vec<Wire3> = wires
        .iter()
        .enumerate()
        .map(|(i, w)| Wire3 {
            id: format!("w{i}"),
            points: w.clone(),
        })
        .collect();
    let xy = Plane3::new(
        p3(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .ok_or("no sketch plane")?;
    find_planar_3d_profiles(
        &lines,
        &wires,
        xy,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("refused: {e}"))
}

fn areas(ps: &[Profile3]) -> Vec<f64> {
    ps.iter().map(|p| p.area).collect()
}

fn dist_to_plane(f: &Plane3, w: Point3) -> f64 {
    f.normal().dot(w - f.origin).abs()
}

fn count(ps: &[Profile3], want: usize) -> Result<(), String> {
    if ps.len() == want {
        Ok(())
    } else {
        Err(format!(
            "{} profiles {:.6?}, wanted {want}",
            ps.len(),
            areas(ps)
        ))
    }
}

fn near(what: &str, got: f64, want: f64, tol: f64) -> Result<(), String> {
    if (got - want).abs() < tol {
        Ok(())
    } else {
        Err(format!("{what} {got}, wanted {want} within {tol:e}"))
    }
}

/// The 20 x 20 square on XY as in-plane lines.
fn square_lines() -> Vec<(Point2, Point2)> {
    let c = [(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)];
    (0..4)
        .map(|k| {
            let (a, b) = (c[k], c[(k + 1) % 4]);
            (p2(a.0, a.1), p2(b.0, b.1))
        })
        .collect()
}

const APEX: (f64, f64, f64) = (0.0, 0.0, 15.0);
/// Base 20, the apex 15 above the centre: slant height sqrt(325).
const TRI_AREA: f64 = 180.277_563_773_199_46;

fn pyramid_wires() -> Vec<Vec<Point3>> {
    let apex = p3(APEX.0, APEX.1, APEX.2);
    [(-10.0, -10.0), (10.0, -10.0), (10.0, 10.0), (-10.0, 10.0)]
        .iter()
        .map(|&(x, y)| vec![p3(x, y, 0.0), apex])
        .collect()
}

fn pyramid_sides() -> Result<String, String> {
    let ps = find(&square_lines(), &pyramid_wires())?;
    count(&ps, 4)?;
    let apex = p3(APEX.0, APEX.1, APEX.2);
    for p in &ps {
        near("area", p.area, TRI_AREA, 1e-6)?;
        if p.outer_curves.len() != 3 || !p.hole_curves.is_empty() {
            return Err(format!(
                "outer {:?}, holes {:?}",
                p.outer_curves, p.hole_curves
            ));
        }
        if dist_to_plane(&p.plane, apex) >= 1e-6 || !(p.centroid.z > 0.0 && p.centroid.z < 15.0) {
            return Err(format!("plane off the apex or centroid {:?}", p.centroid));
        }
    }
    Ok("4 triangles in their planes, the square not listed".into())
}

fn issue_repro() -> Result<String, String> {
    let apex = p3(APEX.0, APEX.1, APEX.2);
    let wires = vec![
        vec![p3(-10.0, -10.0, 0.0), apex],
        vec![p3(10.0, -10.0, 0.0), apex],
    ];
    let ps = find(&square_lines(), &wires)?;
    count(&ps, 1)?;
    near("area", ps[0].area, TRI_AREA, 1e-6)?;
    Ok("1 triangle".into())
}

fn ring_wires(c: &[Point3]) -> Vec<Vec<Point3>> {
    (0..c.len())
        .map(|k| vec![c[k], c[(k + 1) % c.len()]])
        .collect()
}

fn skew_quadrilateral() -> Result<String, String> {
    for (lift, want) in [(1.0, 0), (0.0, 1)] {
        let c = [
            p3(0.0, 0.0, 0.0),
            p3(10.0, 0.0, 0.0),
            p3(10.0, 10.0, 0.0),
            p3(0.0, 10.0, lift),
        ];
        let ps = find(&[], &ring_wires(&c))?;
        count(&ps, want).map_err(|e| format!("lift {lift}: {e}"))?;
        if want == 1 {
            near("area", ps[0].area, 100.0, 1e-6)?;
        }
    }
    Ok("skew 0, flat 1 of 100".into())
}

fn bent_leg() -> Result<String, String> {
    let mut wires = pyramid_wires();
    wires[2] = vec![
        p3(10.0, 10.0, 0.0),
        p3(10.0, 8.0, 7.0),
        p3(APEX.0, APEX.1, APEX.2),
    ];
    let ps = find(&square_lines(), &wires)?;
    count(&ps, 2)?;
    Ok("2 far sides".into())
}

fn tilted_hole() -> Result<String, String> {
    let ring = |h: f64| ring_wires(&[p3(-h, -h, -h), p3(h, -h, h), p3(h, h, h), p3(-h, h, -h)]);
    let mut wires = ring(10.0);
    wires.extend(ring(4.0));
    let ps = find(&[], &wires)?;
    count(&ps, 2)?;
    let s2 = 2.0f64.sqrt();
    near("outer area", ps[0].area, 336.0 * s2, 1e-6)?;
    near("inner area", ps[1].area, 64.0 * s2, 1e-6)?;
    if ps[0].hole_curves.len() != 1 || !ps[1].hole_curves.is_empty() {
        return Err(format!(
            "holes {} and {}",
            ps[0].hole_curves.len(),
            ps[1].hole_curves.len()
        ));
    }
    Ok("outer with one hole, and the inner".into())
}

fn flat_wire_loop() -> Result<String, String> {
    let c = [(-5.0, -5.0), (5.0, -5.0), (5.0, 5.0), (-5.0, 5.0)].map(|(x, y)| p3(x, y, 0.0));
    let ps = find(&[], &ring_wires(&c))?;
    count(&ps, 1)?;
    near("area", ps[0].area, 100.0, 1e-6)?;
    Ok("1 of 100".into())
}

/// The natural cubic spline through `fit` (chord-length free: uniform parameter), sampled
/// `per` segments a span: the curve the pin's record draws, as a polyline.
fn spline_polyline(fit: &[(f64, f64)], per: usize) -> Vec<(f64, f64)> {
    let n = fit.len();
    // Natural cubic second derivatives per coordinate (tridiagonal, uniform spacing).
    let second = |v: &[f64]| {
        let mut m = vec![0.0; n];
        let (mut c, mut d) = (vec![0.0; n], vec![0.0; n]);
        for i in 1..n - 1 {
            let r = 6.0 * (v[i + 1] - 2.0 * v[i] + v[i - 1]);
            let den = 4.0 - c[i - 1];
            c[i] = 1.0 / den;
            d[i] = (r - d[i - 1]) / den;
        }
        for i in (1..n - 1).rev() {
            m[i] = d[i] - c[i] * m[i + 1];
        }
        m
    };
    let (xs, zs): (Vec<f64>, Vec<f64>) = fit.iter().copied().unzip();
    let (mx, mz) = (second(&xs), second(&zs));
    let at = |v: &[f64], m: &[f64], i: usize, t: f64| {
        let s = 1.0 - t;
        s * v[i] + t * v[i + 1] + ((s * s * s - s) * m[i] + (t * t * t - t) * m[i + 1]) / 6.0
    };
    let mut out = Vec::new();
    for i in 0..n - 1 {
        for k in 0..per {
            let t = k as f64 / per as f64;
            out.push((at(&xs, &mx, i, t), at(&zs, &mz, i, t)));
        }
    }
    out.push(fit[n - 1]);
    out
}

fn spline_loop() -> Result<String, String> {
    let v = |(x, z): (f64, f64)| p3(x, 0.0, z);
    let fit = [
        (-40.0, -4.0),
        (-20.0, -1.0),
        (0.0, 0.0),
        (20.0, -1.0),
        (40.0, -4.0),
    ];
    let spline: Vec<Point3> = spline_polyline(&fit, 25).into_iter().map(v).collect();
    let wires = vec![
        spline,
        vec![v((40.0, -4.0)), v((40.0, -30.0))],
        vec![v((40.0, -30.0)), v((-40.0, -30.0))],
        vec![v((-40.0, -30.0)), v((-40.0, -4.0))],
    ];
    let ps = find(&[], &wires)?;
    count(&ps, 1)?;
    let a = ps[0].area;
    if !(a > 2080.0 + 150.0 && a < 2080.0 + 320.0) {
        return Err(format!("area {a}"));
    }
    if ps[0].outer_curves.len() != 4 || dist_to_plane(&ps[0].plane, v((0.0, 0.0))) >= 1e-6 {
        return Err(format!("outer {:?}", ps[0].outer_curves));
    }
    Ok(format!("1, area {a:.3}"))
}

/// A polyline of the circle arc about `c` (in x, z) of radius `r` from angle `a0` to `a1`.
fn arc_polyline(c: (f64, f64), r: f64, a0: f64, a1: f64, n: usize) -> Vec<(f64, f64)> {
    (0..=n)
        .map(|k| {
            let t = a0 + (a1 - a0) * k as f64 / n as f64;
            (c.0 + r * t.cos(), c.1 + r * t.sin())
        })
        .collect()
}

fn half_disc() -> Result<String, String> {
    let v = |(x, z): (f64, f64)| p3(x, 5.0, z);
    let arc: Vec<Point3> = arc_polyline((0.0, 0.0), 10.0, PI, 0.0, 64)
        .into_iter()
        .map(v)
        .collect();
    let wires = vec![arc, vec![v((10.0, 0.0)), v((-10.0, 0.0))]];
    let ps = find(&[], &wires)?;
    count(&ps, 1)?;
    let half = PI * 50.0;
    near("area", ps[0].area, half, 0.01 * half)?;
    if dist_to_plane(&ps[0].plane, v((0.0, 10.0))) >= 1e-6 {
        return Err("plane off the arc".into());
    }
    Ok("1 half disc".into())
}

fn quarter_points() -> Result<String, String> {
    let v = |x: f64, z: f64| p3(x, 0.0, z);
    let pts = vec![
        v(0.0, 0.0),
        v(5.0, -3.0),
        v(10.0, 0.0),
        v(15.0, -3.0),
        v(20.0, 0.0),
        v(25.0, -3.0),
        v(30.0, 0.0),
        v(15.0, 20.0),
        v(0.0, 0.0),
    ];
    let ps = find(&[], &[pts])?;
    count(&ps, 1)?;
    near("area", ps[0].area, 345.0, 1e-6)?;
    if dist_to_plane(&ps[0].plane, v(15.0, 20.0)) >= 1e-6 {
        return Err("plane off the apex".into());
    }
    Ok("1 of 345".into())
}

fn zigzag() -> Result<String, String> {
    let lean = [5.0, -5.0, 8.0, -8.0];
    let mut pts = Vec::new();
    let mut lines = Vec::new();
    for k in 0..=4 {
        let x = 10.0 * k as f64;
        pts.push(p3(x, 0.0, 0.0));
        if let Some(&y) = lean.get(k) {
            pts.push(p3(x + 5.0, y, 10.0));
            lines.push((p2(x, 0.0), p2(x + 10.0, 0.0)));
        }
    }
    let ps = find(&lines, &[pts])?;
    count(&ps, 4)?;
    let mut want: Vec<f64> = lean
        .iter()
        .map(|y: &f64| 5.0 * (y * y + 100.0).sqrt())
        .collect();
    let mut got = areas(&ps);
    want.sort_by(f64::total_cmp);
    got.sort_by(f64::total_cmp);
    for (g, w) in got.iter().zip(&want) {
        near("area", *g, *w, 1e-6)?;
    }
    Ok("4 teeth".into())
}

fn many_curves() -> Result<String, String> {
    let r = 50.0;
    for n in [20usize, 40] {
        let at = |t: f64| p3(r * t.cos(), 0.0, r * t.sin());
        let wires: Vec<Vec<Point3>> = (0..n)
            .map(|i| {
                let t0 = 2.0 * PI * i as f64 / n as f64;
                let t1 = 2.0 * PI * (i + 1) as f64 / n as f64;
                vec![at(t0), at(0.5 * (t0 + t1)), at(t1)]
            })
            .collect();
        let ps = find(&[], &wires)?;
        count(&ps, 1).map_err(|e| format!("{n} curves: {e}"))?;
        near("area", ps[0].area, PI * r * r, 0.01 * PI * r * r)?;
    }
    Ok("20 and 40 curves: 1 each".into())
}

fn tilted_lobes() -> Result<String, String> {
    for n in [16usize, 20] {
        let x_dir = Vec3::new(0.0, 1.0, 0.0);
        let y_raw = Vec3::new(0.287, 0.0, 0.958);
        let y_dir = y_raw / y_raw.length();
        let wires: Vec<Vec<Point3>> = (0..n)
            .map(|i| {
                let t0 = 2.0 * PI * i as f64 / n as f64;
                let t1 = 2.0 * PI * (i + 1) as f64 / n as f64;
                (0..5)
                    .map(|s| {
                        let t = t0 + (t1 - t0) * s as f64 / 4.0;
                        let r = 60.0 * (1.0 + 0.3 * (3.0 * t).cos());
                        p3(0.0, 0.0, 0.0) + x_dir * (r * t.cos()) + y_dir * (r * t.sin())
                    })
                    .collect()
            })
            .collect();
        let ps = find(&[], &wires)?;
        count(&ps, 1).map_err(|e| format!("{n} curves: {e}"))?;
        let want = 1800.0 * PI * (2.0 + 0.3 * 0.3);
        near("area", ps[0].area, want, 0.01 * want)?;
    }
    Ok("16 and 20 curves: 1 each".into())
}

fn two_thousand_segments() -> Result<String, String> {
    let (curves, fit, per_span) = (11usize, 9usize, 24usize);
    let steps = curves * (fit - 1) * per_span;
    let at = |k: usize| {
        let t = 2.0 * PI * (k % steps) as f64 / steps as f64;
        p3(50.0 * t.cos(), 0.0, 50.0 * t.sin())
    };
    let per_curve = (fit - 1) * per_span;
    let wires: Vec<Vec<Point3>> = (0..curves)
        .map(|c| (0..=per_curve).map(|s| at(c * per_curve + s)).collect())
        .collect();
    let ps = find(&[], &wires)?;
    count(&ps, 1)?;
    near("area", ps[0].area, PI * 2500.0, 0.01 * PI * 2500.0)?;
    Ok(format!("1 over {steps} segments"))
}

fn triangle() -> Vec<Point3> {
    vec![
        p3(0.0, 0.0, 0.0),
        p3(1.0, 0.0, 0.0),
        p3(0.0, 1.0, 0.0),
        p3(0.0, 0.0, 0.0),
    ]
}

fn short_wires_elsewhere() -> Result<String, String> {
    let mut wires = vec![triangle()];
    for i in 0..100 {
        let x = 10.0 + 3.0 * i as f64;
        wires.push(vec![p3(x, 0.0, 100.0), p3(x + 1.0, 0.0, 100.0)]);
    }
    let ps = find(&[], &wires)?;
    count(&ps, 1)?;
    near("area", ps[0].area, 0.5, 1e-9)?;
    Ok("1 of 0.5".into())
}

fn wires_joined() -> Result<String, String> {
    let mut wires = vec![triangle()];
    for i in 0..100 {
        wires.push(vec![
            p3(0.0, 0.0, 0.0),
            p3(10.0 + 3.0 * i as f64, 0.0, 100.0),
        ]);
    }
    let ps = find(&[], &wires)?;
    count(&ps, 1)?;
    near("area", ps[0].area, 0.5, 1e-9)?;
    Ok("1 of 0.5".into())
}

fn after_long_open_wire() -> Result<String, String> {
    let helix: Vec<Point3> = (0..40)
        .map(|i| {
            let t = f64::from(i) * 0.3;
            p3(10.0 * t.cos(), 10.0 * t.sin(), 2.0 * t)
        })
        .collect();
    let a = p3(50.0, 0.0, 30.0);
    let wires = vec![helix, vec![a, p3(60.0, 0.0, 30.0), p3(55.0, 8.0, 30.0), a]];
    let ps = find(&[], &wires)?;
    if ps
        .iter()
        .any(|p| p.outer_curves == ["w1"] && (p.area - 40.0).abs() < 1e-6)
    {
        Ok("the triangle of 40 found".into())
    } else {
        Err(format!("no triangle of 40: {:?}", areas(&ps)))
    }
}

fn nothing_without_wires() -> Result<String, String> {
    let ps = find(&[(p2(0.0, 0.0), p2(10.0, 0.0))], &[])?;
    count(&ps, 0)?;
    Ok("none".into())
}

const CASES: &[(&str, Run)] = &[
    (
        "pyramid_sides_are_four_planar_profiles_in_their_own_planes",
        pyramid_sides,
    ),
    ("the_issue_repro_lists_the_triangle", issue_repro),
    (
        "a_skew_quadrilateral_is_not_a_profile_but_a_planar_one_is",
        skew_quadrilateral,
    ),
    ("a_bent_leg_breaks_the_two_sides_that_use_it", bent_leg),
    ("a_tilted_loop_with_a_hole_nests", tilted_hole),
    (
        "flat_wire_loops_on_the_sketch_plane_are_listed_once",
        flat_wire_loop,
    ),
    ("a_loop_closed_by_a_drawn_spline_is_a_profile", spline_loop),
    ("a_half_disc_closed_by_a_drawn_arc_is_a_profile", half_disc),
    (
        "a_closed_wire_whose_quarter_points_line_up_is_a_profile",
        quarter_points,
    ),
    ("every_tooth_of_a_zigzag_wire_is_a_profile", zigzag),
    ("many_curves_in_a_planar_3d_loop_finds_profile", many_curves),
    (
        "tilted_non_circular_loop_with_many_curves_is_a_profile",
        tilted_lobes,
    ),
    (
        "planar_loop_of_over_two_thousand_segments_is_a_profile",
        two_thousand_segments,
    ),
    (
        "closed_triangle_survives_many_short_wires_elsewhere",
        short_wires_elsewhere,
    ),
    (
        "closed_triangle_survives_many_wires_joined_to_it",
        wires_joined,
    ),
    (
        "a_loop_after_a_long_open_wire_still_spans_its_plane",
        after_long_open_wire,
    ),
    ("nothing_without_3d_wires", nothing_without_wires),
];

/// The rows: every case is a truth test (closed-form areas, counts and planes).
pub fn rows() -> Vec<(String, &'static str, String)> {
    CASES
        .iter()
        .map(|(name, run)| {
            let key = format!("profiles3d_tests.rs::{name}");
            match run() {
                Ok(d) => (key, "match-truth", d),
                Err(e) => (key, "differs", e),
            }
        })
        .collect()
}
