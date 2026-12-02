// Written for solidcorex. Apache-2.0.
//! The plane a set of curve pieces lies in, within a tolerance, certified (research 86 IN3;
//! the pin's `curve::plane_of`, which the application's `curve_plane` calls at the model's
//! zone tolerance for an extrusion along a profile's normal or a section's plane).
//!
//! Each piece lies in the convex hull of points read from it: a line piece of its two end
//! points, a NURBS curve of its control points (every weight positive, the piece inside the
//! curve's domain), a circle or an ellipse of the four corners of the parallelogram
//! `origin ± r_x x ± r_y y` round it (any arc of it lies inside that too). A slab is convex,
//! so every point of every piece is within the tolerance of a plane when every one of those
//! points is. The plane is the one through the first point, square to the two chords from
//! there that span the most (the farthest point, then the one farthest off that chord), so
//! its normal is as well conditioned as the points allow.
//!
//! Rounding (the pin's bound, unchanged): a corner of a conic carries
//! `γ_3 (|o| + r_x |x| + r_y |y|)` per coordinate, and a line piece's end `o + t d` carries
//! `γ_2 (|o| + |t| |d|)`; a point off by `e` per coordinate is at most `2 e` farther from the
//! plane. The distance `|(q - c) . n|` is computed with the normal made unit: the difference
//! rounds by `γ_1` and the dot by `γ_3` of `|q - c|` per component (`2 (γ_1 + γ_3) |q - c|` in
//! all), and the unit normal's length is 1 within `γ_8`.
//!
//! Differences from the pin: the pin reads a record's line from its stored ends and a
//! rational spline's Euclidean points by dividing its homogeneous ones (each `γ_1`); here a
//! line piece's ends are computed (so they carry their rounding) and a NURBS curve's points
//! are stored Euclidean (none). A parabola or a hyperbola, which the pin's record has no
//! kind for, is refused.

use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::Curve;

/// A plane the pieces lie in: a point of it, its unit normal, and the certified bound of
/// the largest distance of any point of the pieces from it (at most the tolerance asked).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlaneOf {
    /// A point of the plane: the first piece's first hull point.
    pub origin: Point3,
    /// The plane's unit normal.
    pub normal: Vec3,
    /// No point of the pieces is farther from the plane than this.
    pub deviation: Length,
}

/// Why [`plane_of`] gives no answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum PlaneOfError {
    /// No pieces.
    NoPieces,
    /// The tolerance is not finite and positive.
    Tolerance,
    /// A piece's interval or a point is not finite.
    NotFinite,
    /// A NURBS curve with a weight not positive: no control hull holds it.
    WeightNotPositive,
    /// A NURBS piece reaching past its curve's domain, where the control hull does not hold
    /// the continued end piece.
    OutsideDomain,
    /// A parabola or a hyperbola: the pin has no hull for them.
    Unsupported,
    /// Pieces so large their chords or normal overflow: no bound.
    BoundOverflows,
}

/// The plane every point of `pieces` (each a curve over an interval) lies within `tol` of,
/// certified (module docs), or `None` when no such plane is proved: the pieces are not
/// planar within `tol`, or they span no plane (all within `tol` of one point or one line).
///
/// # Errors
///
/// [`PlaneOfError`]: no pieces, a tolerance not finite and positive, numbers not finite, a
/// NURBS weight not positive or a NURBS piece past its domain, a parabola or a hyperbola,
/// or pieces so large the bound overflows.
pub fn plane_of(
    pieces: &[(&Curve, Extent1d)],
    tol: Length,
) -> Result<Option<PlaneOf>, PlaneOfError> {
    let tol = tol.mm();
    if pieces.is_empty() {
        return Err(PlaneOfError::NoPieces);
    }
    if !(tol.is_finite() && tol > 0.0) {
        return Err(PlaneOfError::Tolerance);
    }
    let mut points: Vec<(Point3, f64)> = Vec::new();
    for (c, i) in pieces {
        hull(c, *i, &mut points)?;
    }
    if !points
        .iter()
        .all(|(p, e)| p.x.is_finite() && p.y.is_finite() && p.z.is_finite() && e.is_finite())
    {
        return Err(PlaneOfError::NotFinite);
    }
    let Some(&(c0, e0)) = points.first() else {
        return Ok(None);
    };
    let far = |a: &&(Point3, f64), b: &&(Point3, f64)| {
        (a.0 - c0).length().total_cmp(&(b.0 - c0).length())
    };
    let Some(&(along, _)) = points.iter().max_by(far) else {
        return Ok(None);
    };
    let chord = along - c0;
    let reach = chord.length();
    if reach <= tol {
        return Ok(None);
    }
    let off = |a: &&(Point3, f64), b: &&(Point3, f64)| {
        chord
            .cross(a.0 - c0)
            .length()
            .total_cmp(&chord.cross(b.0 - c0).length())
    };
    let Some(&(across, _)) = points.iter().max_by(off) else {
        return Ok(None);
    };
    let cross = chord.cross(across - c0);
    let size = cross.length();
    // Every point within tol of the line along the chord: no plane is singled out.
    if size / reach <= tol {
        return Ok(None);
    }
    if !(size.is_finite() && size > 0.0) {
        // A cross product overflowing leaves no normal to bound with: refused, never read
        // as a plane. (One that underflows to zero spans no plane.)
        return if size.is_finite() {
            Ok(None)
        } else {
            Err(PlaneOfError::BoundOverflows)
        };
    }
    let normal = cross * (1.0 / size);
    if !(reach.is_finite() && normal.x.is_finite() && normal.y.is_finite() && normal.z.is_finite())
    {
        return Err(PlaneOfError::BoundOverflows);
    }
    let mut deviation = 0.0_f64;
    for &(q, e) in &points {
        let w = q - c0;
        let d = w.dot(normal).abs();
        let bound = (d * (1.0 + gamma(8))
            + 2.0 * (gamma(1) + gamma(3)) * w.length() * (1.0 + gamma(5))
            + 2.0 * (e + e0))
            * (1.0 + gamma(2));
        if !bound.is_finite() {
            return Err(PlaneOfError::BoundOverflows);
        }
        deviation = deviation.max(bound);
    }
    Ok((deviation <= tol).then_some(PlaneOf {
        origin: c0,
        normal,
        deviation: Length::from_mm(deviation),
    }))
}

fn size(a: Vec3) -> f64 {
    a.x.abs().max(a.y.abs()).max(a.z.abs())
}

/// Pushes the points whose convex hull holds `c` over `i`, each with the error of its
/// coordinates.
fn hull(c: &Curve, i: Extent1d, out: &mut Vec<(Point3, f64)>) -> Result<(), PlaneOfError> {
    if !(i.min().is_finite() && i.max().is_finite()) {
        return Err(PlaneOfError::NotFinite);
    }
    match c {
        Curve::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            for t in [i.min(), i.max()] {
                let e = gamma(2) * (size(o.to_vec()) + t.abs() * size(d));
                out.push((l.point(t), e));
            }
        }
        Curve::Circle(k) => {
            let r = k.radius().mm();
            corners(k.frame(), r, r, out);
        }
        Curve::Ellipse(k) => corners(k.frame(), k.semi_x().mm(), k.semi_y().mm(), out),
        Curve::Nurbs(n) => {
            let d = n.domain();
            if i.min() < d.min() || i.max() > d.max() {
                return Err(PlaneOfError::OutsideDomain);
            }
            if n.weights()
                .is_some_and(|w| !w.iter().all(|w| w.is_finite() && *w > 0.0))
            {
                return Err(PlaneOfError::WeightNotPositive);
            }
            out.extend(
                n.points()
                    .iter()
                    .map(|p| (Point3::new(p[0], p[1], p[2]), 0.0)),
            );
        }
        Curve::Parabola(_) | Curve::Hyperbola(_) => return Err(PlaneOfError::Unsupported),
    }
    Ok(())
}

/// The four corners of the parallelogram `origin ± rx x ± ry y` round a conic of the frame,
/// each with the rounding of computing it.
fn corners(frame: &scx_num::frame::Frame, rx: f64, ry: f64, out: &mut Vec<(Point3, f64)>) {
    let o = frame.origin();
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let (rx, ry) = (rx.abs(), ry.abs());
    let e = gamma(3) * (size(o.to_vec()) + rx * size(x) + ry * size(y));
    for (sx, sy) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
        out.push((o + x * (sx * rx) + y * (sy * ry), e));
    }
}
