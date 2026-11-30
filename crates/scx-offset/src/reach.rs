// Written for solidcorex. Apache-2.0.
//! How far an offset of a convex body of planes reaches (research 80 `OF3a`, the reach).
//!
//! A convex solid bounded by planes is the intersection of its faces' half-spaces
//! `n_i . x <= h_i`, with `n_i` the outward unit normal. Offsetting face `i` by `d_i` away
//! from the material moves its plane to `h_i + d_i`, and the offset with extended joins is
//! the intersection of the moved half-spaces, whatever the topology becomes. That holds a
//! solid exactly when the largest ball inside it has a positive radius:
//!
//! ```text
//! t* = max t  subject to  n_i . x + t <= h_i + d_i  for every face i
//! ```
//!
//! a linear programme in `(x, t)`. Its optimum is at a vertex where four constraints are
//! tight; each 4-subset is solved (Gaussian elimination with partial pivoting) and kept when
//! it satisfies every constraint. Exact and deterministic; the cost is `C(m, 4)` subsets times
//! `m` constraint reads for `m` faces, each read one budget unit. There is no cap: the
//! budget decides.
//!
//! Sources: the half-space form is the standard reading of a convex polyhedron (Ziegler,
//! *Lectures on Polytopes*, §1); the largest inscribed ball as an LP is the Chebyshev centre
//! (Boyd and Vandenberghe, *Convex Optimization*, §8.5.1). The pin's offset has no such
//! test: it refuses by fixed caps on how far a face may travel.

use scx_brep::{Brep, FaceId, FaceSide};
use scx_num::budget::{Budget, Exhausted};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

/// What the reach found for a convex body of planes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Reach {
    /// The offset holds a solid whose largest inscribed ball has this radius (mm).
    Solid {
        /// The radius.
        inner: f64,
    },
    /// The offset leaves no solid: the moved half-spaces miss each other by `short` (mm, at
    /// least zero; zero is a solid of no thickness).
    Empty {
        /// How far short.
        short: f64,
    },
}

/// The reach of `asks` on `body` when it is one convex solid bounded by planes, else `None`
/// (the reach is not built for it).
///
/// # Errors
///
/// [`Exhausted`] when the budget runs out.
pub(crate) fn convex_reach(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut Budget,
) -> Result<Option<Reach>, Exhausted> {
    let tol = body.resolution().xsect().mm();
    let mut planes: Vec<(Vec3, f64)> = Vec::with_capacity(body.faces().len());
    for face in body.faces() {
        let Surface::Plane(pl) = face.surface() else {
            return Ok(None);
        };
        let solid = |side| face.shell(side).region().is_solid();
        let z = pl.frame().z().as_vec();
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => z,
            (true, false) => -z,
            _ => return Ok(None),
        };
        let d = asks
            .iter()
            .find(|(f, _)| *f == face.id())
            .map_or(0.0, |(_, d)| d.mm());
        let h = n.dot(pl.frame().origin().to_vec());
        planes.push((n, h + d));
        budget.charge(1)?;
    }
    // Convex: every vertex is behind every face's own plane.
    let unmoved: Vec<(Vec3, f64)> = body
        .faces()
        .zip(&planes)
        .map(|(face, &(n, _))| {
            let Surface::Plane(pl) = face.surface() else {
                unreachable!("every face was read as a plane above")
            };
            (n, n.dot(pl.frame().origin().to_vec()))
        })
        .collect();
    for v in body.vertices() {
        for &(n, h) in &unmoved {
            budget.charge(1)?;
            if n.dot(v.point().to_vec()) > h + tol {
                return Ok(None);
            }
        }
    }
    Ok(inscribed(&planes, budget)?.map(|t| {
        if t > tol {
            Reach::Solid { inner: t }
        } else {
            Reach::Empty {
                short: (-t).max(0.0),
            }
        }
    }))
}

/// `max t` subject to `n . x + t <= h` for each `(n, h)`, or `None` when no 4-subset gives
/// a feasible vertex (the normals do not close a body).
fn inscribed(planes: &[(Vec3, f64)], budget: &mut Budget) -> Result<Option<f64>, Exhausted> {
    let m = planes.len() as u64;
    let slack = 1e-9 * (1.0 + planes.iter().map(|p| p.1.abs()).fold(0.0, f64::max));
    let mut best: Option<f64> = None;
    for (i, &a) in planes.iter().enumerate() {
        for (j, &b) in planes.iter().enumerate().skip(i + 1) {
            for (k, &c) in planes.iter().enumerate().skip(j + 1) {
                for &d in planes.iter().skip(k + 1) {
                    budget.charge(m)?;
                    let Some((p, t)) = solve4([a, b, c, d]) else {
                        continue;
                    };
                    if planes.iter().all(|&(n, h)| n.dot(p) + t <= h + slack)
                        && best.is_none_or(|b| t > b)
                    {
                        best = Some(t);
                    }
                }
            }
        }
    }
    Ok(best)
}

/// The solution `(x, t)` of `n_k . x + t = h_k` for four rows by Cramer's rule, or `None`
/// when they are singular (the rows' normals are unit, so the determinant is on the scale
/// of one).
fn solve4(rows: [(Vec3, f64); 4]) -> Option<(Vec3, f64)> {
    let cx = rows.map(|r| r.0.x);
    let cy = rows.map(|r| r.0.y);
    let cz = rows.map(|r| r.0.z);
    let c1 = [1.0; 4];
    let ch = rows.map(|r| r.1);
    let det = det4(cx, cy, cz, c1);
    if det.abs() < 1e-12 {
        return None;
    }
    let p = Vec3::new(
        det4(ch, cy, cz, c1) / det,
        det4(cx, ch, cz, c1) / det,
        det4(cx, cy, ch, c1) / det,
    );
    Some((p, det4(cx, cy, cz, ch) / det))
}

/// The determinant of the 4 x 4 matrix with these columns, by its first column's cofactors.
fn det4(a: [f64; 4], b: [f64; 4], c: [f64; 4], d: [f64; 4]) -> f64 {
    // Each column without row 0, 1, 2, 3 in turn.
    let drop = |x: [f64; 4]| {
        [
            [x[1], x[2], x[3]],
            [x[0], x[2], x[3]],
            [x[0], x[1], x[3]],
            [x[0], x[1], x[2]],
        ]
    };
    let det3 = |b: [f64; 3], c: [f64; 3], d: [f64; 3]| {
        b[0] * (c[1] * d[2] - c[2] * d[1]) - b[1] * (c[0] * d[2] - c[2] * d[0])
            + b[2] * (c[0] * d[1] - c[1] * d[0])
    };
    let ([b0, b1, b2, b3], [c0, c1, c2, c3], [d0, d1, d2, d3]) = (drop(b), drop(c), drop(d));
    a[0] * det3(b0, c0, d0) - a[1] * det3(b1, c1, d1) + a[2] * det3(b2, c2, d2)
        - a[3] * det3(b3, c3, d3)
}
