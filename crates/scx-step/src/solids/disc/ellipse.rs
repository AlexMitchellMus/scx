// Written for solidcorex. Apache-2.0.
//! A disc around one closed elliptical directrix. The fixed binormal gives its moving
//! frame without twist. The wall is the free-path station sweep's, checked below.

use std::f64::consts::TAU;

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_curve::{Circle, Curve, Ellipse};
use scx_make::loft::{StationEnds, sweep_stations};
use scx_make::{MakeError, PatchSide};
use scx_num::binomial::binomial;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::bezier::{Hb, Patch, patches};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::import::{BuildError, DirectrixFault};

pub(super) fn tube(
    e: &Ellipse,
    start: f64,
    radius: f64,
    tolerance: f64,
    cx: &mut Cx<'_>,
    work: &mut Budget,
    node: u64,
    directrix: u64,
) -> Result<(Brep, f64), BuildError> {
    let unproved = || BuildError::Directrix {
        entity: directrix,
        cause: DirectrixFault::Wall,
    };
    let circle = Circle::new(Frame::WORLD, Length::from_mm(radius), Sense::Forward)
        .map_err(|why| super::super::solid_error(node, MakeError::from(why)))?;
    let profile = [PatchSide::new(
        Curve::Circle(circle),
        Extent1d::new(0.0, TAU).ok_or_else(unproved)?,
    )];
    let up = e.frame().z().as_vec() * e.sense().sign();
    // Bound the size of the interpolation problem even with unlimited work.
    // Station spacing is only a trial: acceptance always depends on the wall.
    for count in [128_u32, 256, 512] {
        super::charge(count as usize, cx.stop, work)?;
        let mut stations = Vec::with_capacity(count as usize + 1);
        for i in 0..count {
            let t = start + TAU * f64::from(i) / f64::from(count);
            let jet = e.jet::<1>(t, Approach::Above);
            let [d] = jet.d;
            let tangent = d.normalized().ok_or_else(unproved)?.as_vec();
            stations.push(Affine::from_axes(up, tangent.cross(up), tangent, jet.point));
        }
        stations.push(*stations.first().ok_or_else(unproved)?);
        let made = cx
            .metered(work, |cx| {
                sweep_stations(&profile, &stations, StationEnds::Joined, cx)
            })
            .map_err(|cause| super::super::solid_error(node, cause))?;
        let body = made.body;
        let face = body.faces().next().ok_or_else(unproved)?;
        let Surface::Nurbs(n) = face.surface() else {
            return Err(unproved());
        };
        if body.faces().len() != 1 {
            return Err(unproved());
        }
        super::charge(n.points().nrows() * n.points().ncols(), cx.stop, work)?;
        if let Some(by) = bound(n, e, radius)
            && by <= tolerance
        {
            return Ok((body, by));
        }
    }
    Err(unproved())
}

/// In the ellipse frame, a centre (scaled to the unit circle) and the vector
/// from the centre to the outward equator. Both vary cubically along a span.
#[derive(Clone, Copy, Default)]
struct Row {
    x: Ivl,
    y: Ivl,
    dx: Ivl,
    dy: Ivl,
}

/// Enclose a bilinear form of two cubics by its degree-six Bernstein coefficients.
/// Multiplying the ranges of the cubics instead would lose the cancellation.
fn range(rows: &[Row; 4], product: impl Fn(Row, Row) -> Ivl) -> Option<Ivl> {
    let mut coefficients = [Ivl::from(0.0); 7];
    for (i, &p) in rows.iter().enumerate() {
        for (j, &q) in rows.iter().enumerate() {
            let factor = Ivl::from(binomial(3, i) * binomial(3, j)) / Ivl::from(binomial(6, i + j));
            let slot = coefficients.get_mut(i + j)?;
            *slot = *slot + factor * product(p, q);
        }
    }
    coefficients.into_iter().reduce(Ivl::hull)
}

/// Translate before dividing by the *ideal* quarter-circle weight, leaving
/// the denominator perturbation separate. Include knot insertion error.
fn local((h, err): Hb, frame: &Frame, weight: Ivl) -> (Vec3<Ivl>, Ivl) {
    let [x, y, z, w] = h.map(Ivl::from);
    let [dx, dy, dz, dw] = err.map(|d| Ivl::new(-d, d));
    let w = w + dw;
    let p = (Vec3::new(x + dx, y + dy, z + dz) - frame.origin().to_vec().map(Ivl::from) * w)
        .map(|a| a / weight);
    let [x, y, z] =
        [frame.x(), frame.y(), frame.z()].map(|axis| p.dot(axis.as_vec().map(Ivl::from)));
    (Vec3::new(x, y, z), w / weight - Ivl::from(1.0))
}

/// All four quarters of a span share one centre and one radial vector. Compare
/// the actual homogeneous net to the four exact circular quadrants built from
/// these two cubics. Positive ideal weights make the largest control residual
/// a bound for the whole numerator after division by the ideal denominator.
fn span(grid: [&Patch; 4], e: &Ellipse, radius: f64, seam: Option<Hb>) -> Option<(Ivl, [Row; 4])> {
    let (a, b) = (Ivl::from(e.semi_x().mm()), Ivl::from(e.semi_y().mm()));
    let major = a.hull(b).hi;
    let r = Ivl::from(radius);
    let mut rows = [Row::default(); 4];
    let mut error = 0.0_f64;
    let mut change = 0.0_f64;
    let weight = Ivl::from(grid[0].net.first()?.0[3]);
    if weight.lo <= 0. {
        return None;
    }
    let mid = weight * Ivl::from(0.5).sqrt();
    // (equator, pole) coefficients at the eight circle controls and the seam.
    let pole = e.sense().sign();
    let quarters = [
        [(0., pole), (1., pole), (1., 0.)],
        [(1., 0.), (1., -pole), (0., -pole)],
        [(0., -pole), (-1., -pole), (-1., 0.)],
        [(-1., 0.), (-1., pole), (0., pole)],
    ];
    for (j, row) in rows.iter_mut().enumerate() {
        // Close the reference centre exactly. Any roundoff at the joined
        // ends of the actual wall is then included in the net residual.
        let centre = seam.filter(|_| j == 3).unwrap_or(*grid[0].net.get(j)?);
        let (c, _) = local(centre, e.frame(), weight);
        let (outer, _) = local(*grid[0].net.get(8 + j)?, e.frame(), weight);
        let d = outer - c;
        *row = Row {
            x: c.x / a,
            y: c.y / b,
            dx: d.x,
            dy: d.y,
        };
        for (patch, controls) in grid.into_iter().zip(quarters) {
            for (i, (side, height)) in controls.into_iter().enumerate() {
                let w = if i == 1 { mid } else { weight };
                let (p, dw) = local(*patch.net.get(4 * i + j)?, e.frame(), w);
                let delta = p - Vec3::new(
                    c.x + d.x * Ivl::from(side),
                    c.y + d.y * Ivl::from(side),
                    r * Ivl::from(height),
                );
                error = error.max(delta.norm().hi);
                change = change.max(dw.mag());
            }
        }
    }
    let one = Ivl::from(1.);
    let scale = range(&rows, |p, q| p.x * q.x + p.y * q.y)?.sqrt();
    let reach = range(&rows, |p, q| p.dx * q.dx + p.dy * q.dy)?.sqrt();
    // Radial projection onto the ellipse gives normal g=(b*x,a*y).
    // For an acute angle the unit chord is at most sqrt(2) times the sine.
    let dot = range(&rows, |p, q| p.dx * b * q.x + p.dy * a * q.y)?;
    let cross = range(&rows, |p, q| p.dx * a * q.y - p.dy * b * q.x)?;
    if scale.lo <= 0. || dot.lo <= 0. || change >= 1. {
        return None;
    }
    let centre = Ivl::from(major) * (scale - one);
    let radial = Ivl::from(2.).sqrt() * cross / (Ivl::from(a.hull(b).lo) * scale);
    let size = Ivl::from(major) + r;
    let shift = Ivl::from(error)
        + Ivl::from(centre.mag())
        + Ivl::from((reach - r).mag())
        + Ivl::from(radial.mag());
    // A weight error dw changes a quotient of size at most major + r.
    let dw = Ivl::from(change);
    let by = (shift + size * dw) / (one - dw);
    Some((by, rows))
}

/// The coordinates used above are Aᵀ times a world displacement, for frame A.
/// If ||AᵀA-I|| ≤ d < 1, each singular value of A is within d of one. In the
/// orthogonal factor of A the error is at most (by + d*size)/(1-d). Restoring
/// A moves the centre by d*major at most and changes a unit tangent by at most
/// 2d (including normalisation). Rotating a disc with it costs at most 2d*r.
fn world_bound(e: &Ellipse, radius: f64, by: f64) -> Option<f64> {
    let frame = e.frame();
    let axes = [frame.x(), frame.y(), frame.z()].map(|axis| axis.as_vec().map(Ivl::from));
    let one = Ivl::from(1.);
    let mut norm = Ivl::from(0.);
    for (i, u) in axes.iter().enumerate() {
        for (j, v) in axes.iter().enumerate() {
            let ideal = if i == j { one } else { Ivl::from(0.) };
            norm = norm + (u.dot(*v) - ideal).square();
        }
    }
    let d = norm.sqrt();
    if d.hi >= 1. {
        return None;
    }
    let major = Ivl::from(e.semi_x().mm().max(e.semi_y().mm()));
    let r = Ivl::from(radius);
    let size = major + r;
    let distance = (Ivl::from(by) + d * size) / (one - d) + d * (size + r);
    distance.is_finite().then_some(distance.hi)
}

fn bound(n: &NurbsSurface<3>, e: &Ellipse, radius: f64) -> Option<f64> {
    let spans = |axis| {
        n.knots(axis)
            .windows(2)
            .filter(|k| matches!(k, [a, b] if a < b))
            .count()
    };
    let count = spans(ParamAxis::V);
    let all = patches(n);
    if spans(ParamAxis::U) != 4
        || count == 0
        || all.len() != 4 * count
        || all.iter().any(|p| p.degrees != (2, 3))
    {
        return None;
    }
    let seam_pole = *all.first()?.net.first()?;
    let mut worst = 0.0_f64;
    let mut first = None;
    for i in 0..count {
        let grid = [
            all.get(i)?,
            all.get(count + i)?,
            all.get(2 * count + i)?,
            all.get(3 * count + i)?,
        ];
        let seam = (i + 1 == count).then_some(seam_pole);
        let (by, rows) = span(grid, e, radius, seam)?;
        // A whole turn: successive quarters lie in four successive open
        // half-planes, each centred on the diagonal of its quadrant. Positive
        // scaling of each span leaves the radial projection continuous. The
        // quarter boundaries lie in successive overlaps, so every direction
        // occurs and the distance bound goes both ways.
        let start = first.get_or_insert(rows[0]);
        let turn = Ivl::from(e.sense().sign());
        let (u, v) = (start.x - turn * start.y, start.y + turn * start.x);
        let (x, y) = match 4 * i / count {
            0 => (u, v),
            1 => (-turn * v, turn * u),
            2 => (-u, -v),
            _ => (turn * v, -turn * u),
        };
        if !by.is_finite() || rows.iter().any(|p| (x * p.x + y * p.y).lo <= 0.) {
            return None;
        }
        worst = worst.max(by.hi);
    }
    world_bound(e, radius, worst)
}
