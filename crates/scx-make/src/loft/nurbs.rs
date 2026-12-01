// Written for solidcorex. Apache-2.0.
//! The matched sections as curves of one form: piece `j` of every section on `u` in
//! `[j, j + 1]`, so that the skin's wall `j` is its restriction there.
//!
//! Sections of lines only are of degree 1, a control point at each vertex. Otherwise every
//! section is a rational quadratic with a double knot at each vertex: a line is the quadratic
//! of its ends and middle (unit weights), an arc is cut into equal arcs of at most a quarter
//! turn, each the conic of its ends and the meeting point of their tangents, of weight the
//! cosine of half its turn (The NURBS Book §7.5). Each piece starts where the one before
//! ends, the last ending at the first's start, bit for bit.

use core::f64::consts::FRAC_PI_2;

use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};

use super::error::LoftError;
use super::section::{Piece, Placed};

/// The sections as compatible curves: of degree 1 when every piece is a line, else the
/// rational quadratics. Given an `apex`, the last section is then collapsed onto it (task
/// `CO32b`, the pin's `loft_to_point_through`): the last curve with every control point on the
/// apex, its knots and weights kept, so a skin's row there is the point and each wall's
/// rulings run straight to it where the skin is of degree 1 across.
pub(super) fn curves(
    placed: &[Placed],
    apex: Option<Point3>,
) -> Result<CompatibleCurves<3>, LoftError> {
    let lines = placed
        .iter()
        .all(|p| p.pieces.iter().all(|q| matches!(q, Piece::Line { .. })));
    let mut out = Vec::with_capacity(placed.len() + usize::from(apex.is_some()));
    for p in placed {
        out.push(if lines { linear(p)? } else { conic(p)? });
    }
    if let (Some(a), Some(last)) = (apex, out.last()) {
        let points = vec![xyz(a); last.points().len()];
        let tip = NurbsCurve::new(
            last.knot_vector().clone(),
            points,
            last.weights().map(<[f64]>::to_vec),
        )?;
        out.push(tip);
    }
    Ok(CompatibleCurves::from_curves(&out)?)
}

fn xyz(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}

/// The section of lines as a degree 1 curve.
fn linear(p: &Placed) -> Result<NurbsCurve<3>, LoftError> {
    let n = p.pieces.len();
    let mut knots = Vec::with_capacity(n + 3);
    knots.push(0.0);
    knots.extend((0..=n).map(|j| j as f64));
    knots.push(n as f64);
    let mut points: Vec<[f64; 3]> = p.pieces.iter().map(|q| xyz(p.world(q.start()))).collect();
    if let Some(&first) = points.first() {
        points.push(first);
    }
    Ok(NurbsCurve::new(KnotVector::new(1, knots)?, points, None)?)
}

/// The section as a rational quadratic.
fn conic(p: &Placed) -> Result<NurbsCurve<3>, LoftError> {
    let mut knots = vec![0.0; 3];
    let mut points: Vec<[f64; 3]> = Vec::new();
    let mut weights: Vec<f64> = Vec::new();
    for (j, piece) in p.pieces.iter().enumerate() {
        let j = j as f64;
        match *piece {
            Piece::Line { a, b } => {
                points.push(xyz(p.world(a)));
                points.push(xyz(p.world(a + (b - a) * 0.5)));
                weights.extend([1.0, 1.0]);
                knots.extend([j + 1.0, j + 1.0]);
            }
            Piece::Arc {
                c,
                r,
                from,
                sweep,
                a,
                ..
            } => {
                // Equal arcs of at most a quarter turn, the count from the turn's size.
                let m = (sweep.abs() / FRAC_PI_2 - 1e-9).ceil().max(1.0);
                let step = sweep / m;
                let half = step / 2.0;
                let w = fmath::cos(half);
                let count = m as usize;
                for k in 0..count {
                    let t0 = from + step * k as f64;
                    let start = if k == 0 { a } else { at(c, r, t0) };
                    let (s, co) = fmath::sin_cos(t0 + half);
                    let apex = Point2::new(c.x + r / w * co, c.y + r / w * s);
                    points.push(xyz(p.world(start)));
                    points.push(xyz(p.world(apex)));
                    weights.extend([1.0, w]);
                    let u = j + (k + 1) as f64 / m;
                    let u = if k + 1 == count { j + 1.0 } else { u };
                    knots.extend([u, u]);
                }
            }
        }
    }
    // The double knot at the end is the clamp's: one more.
    knots.push(p.pieces.len() as f64);
    let first = points.first().copied();
    if let Some(first) = first {
        points.push(first);
        weights.push(1.0);
    }
    Ok(NurbsCurve::new(
        KnotVector::new(2, knots)?,
        points,
        Some(weights),
    )?)
}

fn at(c: Point2, r: f64, t: f64) -> Point2 {
    let (s, co) = fmath::sin_cos(t);
    Point2::new(c.x + r * co, c.y + r * s)
}
