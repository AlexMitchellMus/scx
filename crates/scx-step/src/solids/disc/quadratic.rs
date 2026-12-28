// Written for solidcorex. Apache-2.0.
//! Sweep a disc along one open parabola. The stations place the circles.
//! Acceptance depends on the entire fitted wall, including the spans at the caps.

use std::f64::consts::TAU;

use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_curve::{Circle, Curve};
use scx_make::loft::{StationEnds, StationFaces, sweep_stations};
use scx_make::{MakeError, PatchSide};
use scx_num::binomial::binomial;
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::bezier::{Hb, Patch, patches};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::curves::directrix::Quadratic;
use crate::import::{BuildError, DirectrixFault, Note};

pub(super) fn tube(
    path: &Quadratic,
    radius: f64,
    [ends, near]: [f64; 2],
    cx: &mut Cx<'_>,
    work: &mut Budget,
    node: u64,
    entity: u64,
) -> Result<(Brep, Vec<Note>), BuildError> {
    let fault = |cause| BuildError::Directrix { entity, cause };
    let wall = || fault(DirectrixFault::Wall);
    let zone = cx.doc.resolution().zone().mm();
    // The tangent of a regular quadratic turns monotonically by less than π.
    // Two normal discs cannot meet before the first pinch: project their
    // centre chord on the angle bisector of the tangents. Its projection is
    // at least 2 * min_bend * sin(turn/2), the two radii cover at most
    // 2 * radius * sin(turn/2).
    if radius >= path.bend.hi - zone {
        return Err(fault(DirectrixFault::Tight(path.bend.mid())));
    }
    if radius >= path.bend.lo - zone {
        return Err(wall());
    }
    let tolerance = zone.min(0.25 * radius.min(path.bend.lo - radius));
    let circle = Circle::new(Frame::WORLD, Length::from_mm(radius), Sense::Forward)
        .map_err(|why| super::super::solid_error(node, MakeError::from(why)))?;
    let profile = [PatchSide::new(
        Curve::Circle(circle),
        Extent1d::new(0., TAU).ok_or_else(wall)?,
    )];
    let up = path.up.map(Ivl::mid);
    let (origin, v, q) = (
        path.origin.map(Ivl::mid).to_point(),
        path.v.map(Ivl::mid),
        path.q.map(Ivl::mid),
    );
    for count in [128_u32, 256, 512] {
        super::charge(count as usize + 1, cx.stop, work)?;
        let mut stations = Vec::with_capacity(count as usize + 1);
        for i in 0..=count {
            let t = f64::from(i) / f64::from(count);
            let centre = origin + (v + q * t) * t;
            let tangent = (v + q * (2. * t)).normalized().ok_or_else(wall)?.as_vec();
            stations.push(Affine::from_axes(up, tangent.cross(up), tangent, centre));
        }
        let made = cx
            .metered(work, |cx| {
                sweep_stations(&profile, &stations, StationEnds::Capped, cx)
            })
            .map_err(|cause| super::super::solid_error(node, cause))?;
        let body = made.body;
        let StationFaces::Capped(faces) = made.faces else {
            return Err(wall());
        };
        let [side] = faces.walls.as_slice() else {
            return Err(wall());
        };
        if faces.caps.iter().any(Option::is_none) || body.faces().len() != 3 {
            return Err(wall());
        }
        let face = body.face(side.face).ok_or_else(wall)?;
        let Surface::Nurbs(n) = face.surface() else {
            return Err(wall());
        };
        super::charge(n.points().nrows() * n.points().ncols(), cx.stop, work)?;
        if let Some(distance) = bound(n, path, radius)
            && distance <= tolerance
        {
            let by = (ends + distance).next_up();
            if by <= near {
                return Ok((body, vec![Note::DirectrixMoved { solid: node, by }]));
            }
        }
    }
    Err(wall())
}

/// One control of three cubics along the wall: the centre relative to the
/// path origin, a radius in the plane of the path, and a path parameter.
#[derive(Clone, Copy, Default)]
struct Row {
    c: Vec3<Ivl>,
    d: Vec3<Ivl>,
    t: Ivl,
}

/// The centre residual, squared radius, and orientation relative to the
/// desired outward normal g = C'(t) × up. All have degree at most six.
#[derive(Clone, Copy, Default)]
struct Check {
    centre: Vec3<Ivl>,
    squared: Ivl,
    cross: Vec3<Ivl>,
    dot: Ivl,
}

fn deviation(rows: &[Row; 4], path: &Quadratic, r: Ivl) -> Option<Ivl> {
    // Multiply the Bernstein polynomials before taking hulls, so motion
    // along the path cancels even where the loft does not run uniformly.
    let mut net = [Check::default(); 7];
    for (i, p) in rows.iter().enumerate() {
        for (j, q) in rows.iter().enumerate() {
            let w = Ivl::from(binomial(3, i) * binomial(3, j)) / Ivl::from(binomial(6, i + j));
            let g = (path.v + path.q * (Ivl::from(2.) * q.t)).cross(path.up);
            let a = net.get_mut(i + j)?;
            a.centre = a.centre + (p.c - (path.v + path.q * q.t) * p.t) * w;
            a.squared = a.squared + p.d.dot(q.d) * w;
            a.cross = a.cross + p.d.cross(g) * w;
            a.dot = a.dot + p.d.dot(g) * w;
        }
    }
    let mut centre = 0.0_f64;
    let mut angle = 0.0_f64;
    let mut length = 0.0_f64;
    for a in net {
        if a.dot.lo <= 0. || a.squared.lo <= 0. {
            return None;
        }
        centre = centre.max(a.centre.norm().hi);
        length = length.max((a.squared.sqrt() - r).mag());
        angle = angle.max(a.cross.norm().hi);
    }
    // With positive dot product the unit chord is at most √2 times the
    // sine. Multiplying by |d| leaves √2 |d × g| / |g|, with |g| ≥ speed.
    Some(
        Ivl::from(centre)
            + Ivl::from(length)
            + Ivl::from(2.).sqrt() * Ivl::from(angle) / path.speed,
    )
}

/// Compare homogeneous controls after translation and division by the
/// ideal weight. Keep the denominator change separate, including roundoff
/// in Bézier extraction in both quantities.
fn local((h, err): Hb, origin: Vec3<Ivl>, weight: Ivl) -> (Vec3<Ivl>, Ivl) {
    let [x, y, z, w] = h.map(Ivl::from);
    let [dx, dy, dz, dw] = err.map(|d| Ivl::new(-d, d));
    let w = w + dw;
    let p = (Vec3::new(x + dx, y + dy, z + dz) - origin * w).map(|a| a / weight);
    (p, w / weight - Ivl::from(1.))
}

/// Compare all four quarters with an exact circular profile carried by
/// the same centre and radius cubics. Positive ideal weights make the
/// largest control residual a bound everywhere on the rational patch.
fn span(grid: [&Patch; 4], path: &Quadratic, r: Ivl, start: &mut Ivl, last: bool) -> Option<f64> {
    let weight = Ivl::from(grid[0].net.first()?.0[3]);
    if weight.lo <= 0. {
        return None;
    }
    let mid = weight * Ivl::from(0.5).sqrt();
    let pole = path.up * r;
    let quarters = [
        [(0., 1.), (1., 1.), (1., 0.)],
        [(1., 0.), (1., -1.), (0., -1.)],
        [(0., -1.), (-1., -1.), (-1., 0.)],
        [(-1., 0.), (-1., 1.), (0., 1.)],
    ];
    let mut rows = [Row::default(); 4];
    let mut residual = 0.0_f64;
    let mut change = 0.0_f64;
    for (j, row) in rows.iter_mut().enumerate() {
        let (top, _) = local(*grid[0].net.get(j)?, path.origin, weight);
        let (rim, _) = local(*grid[0].net.get(8 + j)?, path.origin, weight);
        let c = top - pole;
        let d = rim - c;
        // Project perpendicular to q, where C(t) is linear. Any choice
        // inside [0,1] works if it passes the residual check. Share each
        // endpoint and fix the two caps, so this continuous map is onto.
        let t = if j == 0 {
            *start
        } else if last && j == 3 {
            Ivl::from(1.)
        } else {
            let along = path.q.cross(path.up);
            Ivl::from((c.dot(along) / path.v.dot(along)).mid().clamp(0., 1.))
        };
        *row = Row { c, d, t };
        for (patch, controls) in grid.into_iter().zip(quarters) {
            for (i, (side, height)) in controls.into_iter().enumerate() {
                let w = if i == 1 { mid } else { weight };
                let (p, dw) = local(*patch.net.get(4 * i + j)?, path.origin, w);
                let delta = p - c - d * Ivl::from(side) - pole * Ivl::from(height);
                residual = residual.max(delta.norm().hi);
                change = change.max(dw.mag());
            }
        }
    }
    *start = rows[3].t;
    if change >= 1. {
        return None;
    }
    let shift = Ivl::from(residual) + deviation(&rows, path, r)?;
    let size = path.v.norm() + path.q.norm() + r;
    let dw = Ivl::from(change);
    let by = (shift + size * dw) / (Ivl::from(1.) - dw);
    by.is_finite().then_some(by.hi)
}

fn bound(n: &NurbsSurface<3>, path: &Quadratic, radius: f64) -> Option<f64> {
    let all = patches(n);
    let count = n
        .knots(ParamAxis::V)
        .windows(2)
        .filter(|k| matches!(k, [a, b] if a < b))
        .count();
    if count == 0 || all.len() != 4 * count || all.iter().any(|p| p.degrees != (2, 3)) {
        return None;
    }
    let mut start = Ivl::from(0.);
    let mut worst = 0.0_f64;
    for i in 0..count {
        let grid = [
            all.get(i)?,
            all.get(count + i)?,
            all.get(2 * count + i)?,
            all.get(3 * count + i)?,
        ];
        worst = worst.max(span(
            grid,
            path,
            Ivl::from(radius),
            &mut start,
            i + 1 == count,
        )?);
    }
    Some(worst)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The two end circles stay exactly where they are. Lifting only the
    /// two interior controls moves the middle of the span by 3/4 of that lift.
    #[test]
    fn a_bulge_between_sections_counts() {
        let path = Quadratic {
            origin: Vec3::default(),
            v: Vec3::new(0.01, 0., 0.).map(Ivl::from),
            q: Vec3::new(0., 0.000005, 0.).map(Ivl::from),
            up: Vec3::Z.map(Ivl::from),
            speed: Ivl::from(0.01),
            bend: Ivl::from(10.),
        };
        let end = Vec3::new(0.001, -1., 0.).normalized().unwrap().as_vec();
        let mut rows = [0., 1., 2., 3.].map(|i| {
            let t = i / 3.;
            Row {
                c: Vec3::new(0.01 * t, 0.000005 * i * (i - 1.) / 6., 0.).map(Ivl::from),
                d: (end * t - Vec3::Y * (1. - t)).map(Ivl::from),
                t: Ivl::from(t),
            }
        });
        let r = Ivl::from(1.);
        assert!(deviation(&rows, &path, r).unwrap().hi < 1e-5);
        rows[1].c.z = Ivl::from(4e-5);
        rows[2].c.z = Ivl::from(4e-5);
        assert!(deviation(&rows, &path, r).unwrap().hi >= 3e-5);
    }
}
