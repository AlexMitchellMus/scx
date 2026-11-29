// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_rails.rs` (its `warp`
// submodule: `warp_station`, `tangent_anchors`, `solve`, `refine_column`) at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The station
// maps are SolidCraft's (`crates/kernel/src/ loft_rails.rs` at 52afe21: `railed`,
// `station_map`, `rail`, `centroid`), moved into the kernel so no application builds them;
// the certificate and the placement of the stations are new (tangency-labs/solidcore#3140,
// its hull case).
// Changes: a station is one curve on `u` in `[0, n]` (the loft's matched form), not a list
// of curves, so the joints between curves are its knots of full multiplicity and the end
// where it closes; the refinement elevates a section of lines (degree 1) by two and inserts
// the even knots in every segment `[j, j + 1]`, the same for every section so they stay
// compatible. Errors are typed.

//! The warp of a station guided by three or more rails (research 75 §4.1; task MK10b): the
//! pin's `warp_station`, `solve` and `refine`.
//!
//! With three or more guided points, one affine move across the station's plane fits the
//! rails best (exact for three), and what is left is taken up by a smooth field of inverse
//! multiquadrics about the guided points. The field is solved through the curve, not its
//! control points: a curve's point is linear in its control points for fixed weights, so the
//! field moves every point of the station the same way wherever it is. A section has few
//! control points (a line segment has two), so [`refine`] first gives every segment
//! [`WARP_SPANS`] spans or one per rail, whichever is more, the curve's points and parameters
//! unchanged.

use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};

use super::error::{LoftDefect, LoftError, LoftRefusal};

/// The spans each segment of a loft of three or more rails is given before its stations are
/// warped (the pin's `WARP_SPANS`).
pub(super) const WARP_SPANS: usize = 8;

/// The point of `c` at `u`, the last span taken at the domain's end.
pub(super) fn point_at(c: &NurbsCurve<3>, u: f64) -> Result<Point3, LoftError> {
    let side = if u >= c.domain().max() {
        Approach::Below
    } else {
        Approach::Above
    };
    Ok(Point3::from_array(c.point(u, side)?))
}

/// The control points of `c`.
pub(super) fn points_of(c: &NurbsCurve<3>) -> Vec<Point3> {
    c.points().iter().map(|p| Point3::from_array(*p)).collect()
}

/// `c` with the control points `points`, its knots and weights kept.
pub(super) fn with_points(
    c: &NurbsCurve<3>,
    points: &[Point3],
) -> Result<NurbsCurve<3>, LoftError> {
    Ok(NurbsCurve::new(
        c.knot_vector().clone(),
        points.iter().map(|p| p.to_array()).collect(),
        c.weights().map(<[f64]>::to_vec),
    )?)
}

/// `station` (a curve on `u`) moved so that its points at `us` land on the rails' points
/// `targets`, three or more; `normal` is the station's plane's unit normal, `size` the
/// loft's size, `span` the span it is in (the [module](self)'s warp).
///
/// # Errors
///
/// [`LoftRefusal::RailsInLine`] when the guided points lie along one line, and
/// [`LoftRefusal::RailsTooClose`] when the field's solve is singular; the curve's defects.
pub(super) fn warp_station(
    station: &NurbsCurve<3>,
    us: &[f64],
    targets: &[Point3],
    normal: Vec3,
    size: f64,
    span: usize,
) -> Result<NurbsCurve<3>, LoftError> {
    let guided: Vec<Point3> = us
        .iter()
        .map(|&u| point_at(station, u))
        .collect::<Result<_, _>>()?;
    let n = guided.len() as f64;
    let mean = |ps: &[Point3]| {
        let s = ps.iter().fold(Vec3::ZERO, |s, p| s + p.to_vec());
        (s * (1.0 / n)).to_point()
    };
    let (a_mid, q_mid) = (mean(&guided), mean(targets));
    // Two directions across the station's plane.
    let seed = if normal.x.abs() < 0.9 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let e1 = (seed - normal * seed.dot(normal))
        .normalized()
        .ok_or(LoftError::Refused(LoftRefusal::RailsInLine { span }))?
        .as_vec();
    let e2 = normal.cross(e1);
    // Least squares for the images U, V of e1, e2: q - q_mid ~ s U + t V.
    let (mut ss, mut st, mut tt) = (0.0, 0.0, 0.0);
    let (mut bs, mut bt) = (Vec3::ZERO, Vec3::ZERO);
    for (p, q) in guided.iter().zip(targets) {
        let d = *p - a_mid;
        let (s, t) = (d.dot(e1), d.dot(e2));
        ss += s * s;
        st += s * t;
        tt += t * t;
        bs += (*q - q_mid) * s;
        bt += (*q - q_mid) * t;
    }
    let det = ss * tt - st * st;
    if det.is_nan() || det <= 1e-10 * ((ss + tt) * (ss + tt)).max(1e-300) {
        return Err(LoftError::Refused(LoftRefusal::RailsInLine { span }));
    }
    let u = (bs * tt - bt * st) * (1.0 / det);
    let v = (bt * ss - bs * st) * (1.0 / det);
    let affine = |x: Point3| {
        let d = x - a_mid;
        q_mid + u * d.dot(e1) + v * d.dot(e2) + normal * d.dot(normal)
    };
    let mut moved: Vec<Point3> = points_of(station).into_iter().map(affine).collect();
    // What the affine move leaves: each guided point's way still to its rail.
    let shaped = with_points(station, &moved)?;
    let at: Vec<Point3> = us
        .iter()
        .map(|&u| point_at(&shaped, u))
        .collect::<Result<_, _>>()?;
    let rest: Vec<Vec3> = targets.iter().zip(&at).map(|(q, p)| *q - *p).collect();
    let tiny = 1e-9 * size.max(1e-9);
    if rest.iter().all(|r| r.length() <= tiny) {
        return Ok(shaped);
    }
    // The field's width: the mean distance from each guided point to its nearest other.
    let width = at
        .iter()
        .enumerate()
        .map(|(i, p)| {
            at.iter()
                .enumerate()
                .filter(|(j, _)| *j != i)
                .map(|(_, q)| p.distance(*q))
                .fold(f64::INFINITY, f64::min)
        })
        .sum::<f64>()
        / n;
    let c2 = width.max(tiny) * width.max(tiny);
    // A point beside a smooth joint takes the field's first-order part about the joint, a
    // linear map, so the joint's three points stay in line and the station stays tangent
    // there: the field itself would bend them and crease the loft.
    let anchors = tangent_anchors(station, &moved, tiny);
    let phi = |x: Point3, centre: Point3, anchor: Option<Point3>| match anchor {
        None => 1.0 / (x.distance(centre) * x.distance(centre) + c2).sqrt(),
        Some(a) => {
            let r2 = a.distance(centre) * a.distance(centre) + c2;
            (1.0 - (a - centre).dot(x - a) / r2) / r2.sqrt()
        }
    };
    // Column k: how far each guided point moves for a unit weight on centre k (the field at
    // the control points, through the curve).
    let mut m: Vec<Vec<f64>> = vec![Vec::with_capacity(at.len()); at.len()];
    for centre in &at {
        let field: Vec<Point3> = moved
            .iter()
            .zip(&anchors)
            .map(|(p, a)| Point3::new(phi(*p, *centre, *a), 0.0, 0.0))
            .collect();
        let field = with_points(station, &field)?;
        for (row, &u) in m.iter_mut().zip(us) {
            row.push(point_at(&field, u)?.x);
        }
    }
    let w = solve(m, rest).ok_or(LoftError::Refused(LoftRefusal::RailsTooClose { span }))?;
    for (p, a) in moved.iter_mut().zip(&anchors) {
        let d = at
            .iter()
            .zip(&w)
            .fold(Vec3::ZERO, |d, (centre, wk)| d + *wk * phi(*p, *centre, *a));
        *p += d;
    }
    with_points(station, &moved)
}

/// For each control point of the station (`points`, on `station`'s knots), the smooth joint
/// it stands beside, if any: a point where the curve is tangent but its parametrization is
/// not smooth, a knot of multiplicity equal to the degree inside it or the end where it
/// closes. A point beside two joints, or itself a joint or the curve's end, has none.
fn tangent_anchors(station: &NurbsCurve<3>, points: &[Point3], tiny: f64) -> Vec<Option<Point3>> {
    let len = points.len();
    let mut anchors: Vec<Option<Point3>> = vec![None; len];
    let mut fixed: Vec<bool> = (0..len).map(|i| i == 0 || i + 1 == len).collect();
    // the indices of a joint's point and of the points either side of it
    let mut joints: Vec<[usize; 3]> = Vec::new();
    let knots = station.knots();
    let p = station.degree();
    let mut j = p + 1;
    while j < knots.len().saturating_sub(p + 1) {
        let Some(&u) = knots.get(j) else { break };
        let m = knots.iter().skip(j).take_while(|k| **k == u).count();
        if m == p && j >= 2 && j < len {
            joints.push([j - 2, j - 1, j]);
        }
        j += m.max(1);
    }
    if len >= 3
        && let (Some(end), Some(start)) = (points.last(), points.first())
        && end.distance(*start) <= tiny
    {
        joints.push([len - 2, len - 1, 1]);
    }
    let at = |i: usize| points.get(i).copied();
    let mut used: Vec<u8> = vec![0; len];
    let mut smooth: Vec<[usize; 3]> = Vec::new();
    for joint in joints {
        let (Some(l), Some(m), Some(r)) = (at(joint[0]), at(joint[1]), at(joint[2])) else {
            continue;
        };
        let (u, v) = (m - l, r - m);
        let (lu, lv) = (u.length(), v.length());
        if lu <= tiny || lv <= tiny || u.dot(v) <= 0.0 || u.cross(v).length() > 1e-6 * lu * lv {
            continue;
        }
        if let Some(f) = fixed.get_mut(joint[1]) {
            *f = true;
        }
        for side in [joint[0], joint[2]] {
            if let Some(k) = used.get_mut(side) {
                *k += 1;
            }
        }
        smooth.push(joint);
    }
    for joint in smooth {
        let Some(m) = at(joint[1]) else { continue };
        for i in [joint[0], joint[2]] {
            let alone = used.get(i) == Some(&1);
            let free = fixed.get(i) == Some(&false);
            if alone
                && free
                && let Some(slot) = anchors.get_mut(i)
            {
                *slot = Some(m);
            }
        }
    }
    anchors
}

/// The entry `(r, c)` of a row-major system's matrix, its absolute value (0 past its end).
fn abs_at(rows: &[(Vec<f64>, Vec3)], r: usize, c: usize) -> f64 {
    rows.get(r)
        .and_then(|(row, _)| row.get(c))
        .map_or(0.0, |v| v.abs())
}

/// `m x = b` (a square system, each `b` a vector) by elimination with partial pivoting;
/// `None` when `m` is singular or not square.
fn solve(m: Vec<Vec<f64>>, b: Vec<Vec3>) -> Option<Vec<Vec3>> {
    let n = b.len();
    if m.len() != n || m.iter().any(|row| row.len() != n) {
        return None;
    }
    let mut rows: Vec<(Vec<f64>, Vec3)> = m.into_iter().zip(b).collect();
    let scale = rows
        .iter()
        .flat_map(|(row, _)| row.iter())
        .fold(0.0f64, |a, v| a.max(v.abs()));
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| abs_at(&rows, i, c).total_cmp(&abs_at(&rows, j, c)))?;
        rows.swap(c, p);
        let (head, tail) = rows.split_at_mut(c + 1);
        let (prow, pb) = head.last()?;
        let pivot = prow.get(c).copied()?;
        if pivot.is_nan() || pivot.abs() <= 1e-12 * scale {
            return None;
        }
        for (row, bv) in tail.iter_mut() {
            let f = row.get(c).copied()? / pivot;
            if f != 0.0 {
                for (x, y) in row.iter_mut().skip(c).zip(prow.iter().skip(c)) {
                    *x -= f * y;
                }
                *bv -= *pb * f;
            }
        }
    }
    // back substitution, the solution built last unknown first
    let mut sol: Vec<Vec3> = Vec::with_capacity(n);
    for r in (0..n).rev() {
        let (row, bv) = rows.get(r)?;
        let mut acc = *bv;
        for (k, xj) in sol.iter().enumerate() {
            acc -= *xj * row.get(n - 1 - k).copied()?;
        }
        let diag = row.get(r).copied()?;
        sol.push(acc * (1.0 / diag));
    }
    sol.reverse();
    Some(sol)
}

/// The sections `curves` (segment `j` on `[j, j + 1]`) with more control points for a warp
/// to move, refined alike so they stay compatible: sections of degree 1 are elevated to
/// cubics, and every segment is given `spans` even spans by knots not already there. The
/// points and parameters are unchanged.
pub(super) fn refine(
    curves: &CompatibleCurves<3>,
    spans: usize,
) -> Result<CompatibleCurves<3>, LoftError> {
    let mut out = Vec::with_capacity(curves.count());
    for k in 0..curves.count() {
        let Some(c) = curves.curve(k) else { continue };
        out.push(if c.degree() == 1 { c.elevate(2)? } else { c });
    }
    let Some(lead) = out.first() else {
        return Err(LoftError::Defect(LoftDefect::Matching));
    };
    let pieces = lead.domain().max().round() as usize;
    let mut new_knots: Vec<f64> = Vec::new();
    for j in 0..pieces {
        for i in 1..spans {
            let u = j as f64 + i as f64 / spans as f64;
            if !lead
                .knots()
                .iter()
                .any(|k| (k - u).abs() <= 1e-12 * (1.0 + u.abs()))
            {
                new_knots.push(u);
            }
        }
    }
    for c in &mut out {
        for &u in &new_knots {
            *c = c.insert_knot(u, 1)?;
        }
    }
    Ok(CompatibleCurves::from_curves(&out)?)
}
