// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/nurbs/b_spline_surface_n_lib/p2.rs`
// (pin 08ddd4cd09, PF1119), upstream `SmBSplineSurfaceNLib.cpp`.
// Changes: only WR-547's `make_coons_patch_tangent_to_sides` and its pieces are taken (a partial
// move). `tangent_to_sides` keeps its refinements (8, 16, 32, 64 spans), its 0.5 degree
// resolution and `coons_takes`'s no-worse rule, on the exact rational patch refined by exact
// Bezier splits (`algebra::srf_common`), not `refine_to_spans`'s knot insertion. `project_rows`
// is `project_coons_side_rows` with no face sides. `angles` reads each side's largest angle at
// common stations (`coons_common_stations`, `coons_side_angle`) where the pin encloses them
// (`station_enclosure`, `SideAngle`), so the patch stays Sampled; `support_normal`, `side_uv`,
// `approach` and `largest` are written here.
//! The pin's WR-547 (`make_coons_patch_tangent_to_sides`, `PF1119`): a corner patch tangent
//! to the surfaces along its sides to within the seam check's angle. A bicubically blended
//! Coons patch ([`super::concave_nxn`]'s `pin_fill`) meets its cross-boundary fields only
//! where their twists agree at the corners; where two rounds of different curvature meet it
//! takes the mean twist and leaves both rounds at an angle. A copy of the patch is refined
//! to 8, 16, 32 and 64 spans each way and the control points next to each side moved into
//! the side's tangent planes ([`project_rows`]), until every side reads within the target.
//!
//! As the pin: a copy is taken only where it is no worse, side by side, than the bare patch
//! and every copy taken before it, to the resolution ([`RESOLUTION`]): its largest angle on
//! each side at most the held copy's plus the resolution, so a tie goes to the finer copy
//! and a chain of ties cannot drift. Not the pin: the pin bounds each station's rounding
//! and compares enclosures; here the angles are read at common stations (the finest copy's
//! knots and the middles between them), so the patch stays Sampled
//! ([`Owed::MixedCorner`](scx_num::cert::Owed::MixedCorner), as the bare patch); and the
//! patch is the exact rational one, its homogeneous Bezier pieces refined exactly
//! ([`algebra::srf_refine`]), the points moved with their weights kept. Next to a side the
//! patch's cross derivative is `w1 (P1 - S) - w0 (P0 - S)` over the weights' sum, whose
//! second term lies along the side to the span's length: refined, a moved row is tangent to
//! within that.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::algebra::{self, MixedStep, Srf};

/// The pin's refinements (`COONS_REFINEMENTS`): spans each way.
const REFINEMENTS: [usize; 4] = [8, 16, 32, 64];

/// The seam check's tangent angle (`ANG_TOL_DEG`, 0.5 degrees), in radians: the target, and
/// the resolution a copy is compared to (`COONS_RESOLUTION`).
const RESOLUTION: f64 = 0.5 * (core::f64::consts::PI / 180.0);

/// Stations per span of the finest copy: its knots and the middles between them.
const STATIONS: usize = 2 * 64;

/// A side's support and the side's uv on it over `[0, 1]`, in `pin_fill`'s order: `v = 0`,
/// `v = 1`, `u = 0`, `u = 1`; `None` for a point side.
pub(crate) type On = [Option<(Arc<Surface>, Curve2)>; 4];

/// The patch `srf` (`pin_fill`'s, on `[0, 1]` each way) made tangent to its sides' supports
/// `on` (module docs), as a NURBS surface: the last copy taken, else the bare patch.
pub(crate) fn tangent_to_sides(srf: &Srf, on: &On) -> Result<NurbsSurface<3>, MixedStep> {
    let bare = algebra::srf_to_bspline(srf)?;
    let first = angles(&bare, on);
    let mut held = vec![first];
    let mut best = bare;
    for spans in REFINEMENTS {
        if held.last().is_some_and(|h| largest(h) <= RESOLUTION) {
            break;
        }
        let brk: Vec<f64> = (0..=spans).map(|k| k as f64 / spans as f64).collect();
        let fine = algebra::srf_refine(srf, &brk, &brk)?;
        let Some(copy) = project_rows(&algebra::srf_to_bspline(&fine)?, on) else {
            continue;
        };
        let read = angles(&copy, on);
        let no_worse = held.iter().all(|h| {
            h.iter().zip(&read).all(|(was, now)| match (was, now) {
                (Some(a), Some(b)) => *b <= a + RESOLUTION,
                (None, None) => true,
                _ => false,
            })
        });
        if no_worse {
            held.push(read);
            best = copy;
        }
    }
    Ok(best)
}

/// The largest of the sides' angles.
fn largest(sides: &[Option<f64>; 4]) -> f64 {
    sides.iter().flatten().fold(0.0, |a, &b| a.max(b))
}

/// The point of side `side` at `s`, in the patch's parameters.
fn side_uv(side: usize, s: f64) -> Point2 {
    match side {
        0 => Point2::new(s, 0.0),
        1 => Point2::new(s, 1.0),
        2 => Point2::new(0.0, s),
        _ => Point2::new(1.0, s),
    }
}

/// The side from which a parameter on the patch's closed domain is read: inward at its ends.
fn approach(x: f64) -> Approach {
    if x >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The unit normal of side `side`'s support at `s` along the side.
fn support_normal(on: &On, side: usize, s: f64) -> Option<Vec3> {
    let (surface, uv) = on.get(side)?.as_ref()?;
    let n = surface.normal(uv.point(s), [Approach::Above; 2])?;
    Some(n.as_vec())
}

/// Each side's largest angle between the patch's normal and its support's, at the common
/// stations where both have one (`None` for a point side, or a side with no such station).
fn angles(patch: &NurbsSurface<3>, on: &On) -> [Option<f64>; 4] {
    let s = Surface::Nurbs(Arc::new(patch.clone()));
    core::array::from_fn(|side| {
        let mut worst = None;
        for k in 0..=STATIONS {
            let t = k as f64 / STATIONS as f64;
            let uv = side_uv(side, t);
            let (Some(n), Some(m)) = (
                s.normal(uv, [approach(uv.x), approach(uv.y)]),
                support_normal(on, side, t),
            ) else {
                continue;
            };
            let n = n.as_vec();
            let a = scx_num::fmath::atan2(n.cross(m).length(), n.dot(m).abs());
            worst = Some(worst.map_or(a, |w: f64| w.max(a)));
        }
        worst
    })
}

/// The pin's `sm_ProjectCoonsSideRows` (with no face sides): each control point next to a
/// side moved, by the least distance, into the tangent plane of that side's support at the
/// point's Greville station along the side; a point next to two sides onto the mean of
/// their planes. Every plane is read from the unmoved net. `None` for a net with fewer than
/// 5 points either way (a point next to two opposite sides).
fn project_rows(patch: &NurbsSurface<3>, on: &On) -> Option<NurbsSurface<3>> {
    let net = patch.points();
    let (nu, nv) = (net.nrows(), net.ncols());
    if nu < 5 || nv < 5 {
        return None;
    }
    let ku = patch.knots(ParamAxis::U);
    let kv = patch.knots(ParamAxis::V);
    let (pu, pv) = (ku.len() - nu - 1, kv.len() - nv - 1);
    let greville = |knots: &[f64], degree: usize, i: usize| -> Option<f64> {
        let sum: f64 = knots.get(i + 1..=i + degree)?.iter().sum();
        Some(sum / degree as f64)
    };
    let at = |i: usize, j: usize| net.get(i, j).map(|p| Point3::new(p[0], p[1], p[2]));
    let mut points = net.clone();
    for i in 1..nu - 1 {
        for j in 1..nv - 1 {
            // the sides this point is next to: (side, the side's point it stands off)
            let mut sides: Vec<(usize, usize, usize)> = Vec::with_capacity(2);
            if i == 1 {
                sides.push((2, 0, j));
            }
            if i == nu - 2 {
                sides.push((3, nu - 1, j));
            }
            if j == 1 {
                sides.push((0, i, 0));
            }
            if j == nv - 2 && sides.len() < 2 {
                sides.push((1, i, nv - 1));
            }
            if sides.is_empty() {
                continue;
            }
            let mut p = at(i, j)?;
            let mut planes: Vec<(Vec3, f64)> = Vec::with_capacity(2);
            for (side, ai, aj) in sides {
                let s = if side < 2 {
                    greville(ku, pu, i)?
                } else {
                    greville(kv, pv, j)?
                };
                let Some(n) = support_normal(on, side, s) else {
                    continue;
                };
                planes.push((n, n.dot(p - at(ai, aj)?)));
            }
            match planes[..] {
                [] => continue,
                [(n, d)] => p -= n * d,
                [(n0, d0), (n1, d1), ..] => {
                    // both planes are near the corner's tangent plane, their line far off:
                    // onto their mean plane, which leaves each a second-order miss
                    let mean = if n0.dot(n1) < 0.0 { n0 - n1 } else { n0 + n1 };
                    let Some(mean) = mean.normalized() else {
                        continue;
                    };
                    let mean = *mean;
                    let (a0, a1) = (p - n0 * d0, p - n1 * d1);
                    let d = 0.5 * (mean.dot(p - a0) + mean.dot(p - a1));
                    p -= mean * d;
                }
            }
            *points.row_mut(i)?.get_mut(j)? = [p.x, p.y, p.z];
        }
    }
    patch.with_points(points).ok()
}
