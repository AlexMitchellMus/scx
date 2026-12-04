// Written for solidcorex. Apache-2.0.
//! [`skin_strips`]: a skin through sections that leaves the first and reaches the last tangent
//! to a neighbouring surface (a strip), C1 or G1 with it: the pin's boundary-continuity skin.
//!
//! **The strips.** Each [`Strip`] is a surface with one side ([`Strip::side`]) on an end
//! section. Its derivative across that side, in homogeneous space and along its own parameter
//! there, is the skin's derivative across that section: `p / (U[p+1] - U[1]) (P_1 - P_0)` at
//! a min side, `p / (U[n+p] - U[n]) (P_n - P_(n-1))` at a max side, row by row. The pin first
//! turns, or continues past its side (`srf_extend_4d`), a strip built along
//! one side for use along another (`adjust_deriv_srf`); the continuation has the same
//! homogeneous derivatives at the joint, so reading the derivative at the side given is the
//! same data without the copy, and it needs no Bezier strip.
//!
//! **G1.** A [`Continuity::G1`] strip gives only the direction. As in the pin, the derivative
//! curve is compared at its two ends with the chord lengths `la`, `lb` of the polygons through
//! the sections' first and last control points: within [`DPER`] of both it is kept; with
//! `la` and `lb` within [`LPER`] of each other it is scaled by the mean of `la / |D_0|` and
//! `lb / |D_n|`; otherwise it is multiplied by the linear function from `la / |D_0|` to
//! `lb / |D_n|` over its domain, which raises its degree by one, so the sections (and the other
//! end's derivative) are raised too. The pin skips raising the sections when the derivative
//! curve is constant in homogeneous space (its control points within its model tolerance of
//! their centroid), so its product's control points are then read against sections one degree
//! lower; here they are raised every time (one path; the result is G1 either way).
//!
//! **The skin.** Everything is made compatible in homogeneous space (the sections and the
//! derivative curves together, [`CompatibleCurves::from_curves`]); the parameters across are
//! the given ones or the chord lengths of the homogeneous control points
//! ([`grid_parameters`]); the skin is [`interpolate_rows`] (or [`interpolate_rows_on`] on given
//! knots) with the derivatives held ([`Edge::Held`], or [`Edge::Homogeneous`] when anything is
//! rational); knots across are removed within [`StripSkin::removal`] where given
//! ([`NurbsSurface::remove_knots`]).
//!
//! | solidcore at the pin (`nurbs::srf_adv`) | here |
//! |---|---|
//! | `create_skin_srf_boundary_continuity(cur, opt)`, `dir` U or V | [`skin_strips`]: the sections are the `u` rows ([`NurbsSurface::swapped`] turns it) |
//! | `opt.der`, `opt.bnd`, `opt.cnt` | [`StripSkin::strips`] |
//! | `adjust_deriv_srf` | the derivative read at [`Strip::side`] |
//! | `prune_rat` (weights equal within `WEIGHT_TOL`) | weights exactly equal are taken as polynomial |
//! | `ts`, `kns`, `deg`, `es` | [`StripSkin::params`], [`StripSkin::knots`], [`StripSkin::degree`], [`StripSkin::removal`] |
//! | `opt.rail` | not taken yet |

use scx_num::certified::gamma;
use scx_nurbs::fit::{self, End, FitError, Param};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};

use super::{Result, SkinError, Skinned, through};
use crate::fit::{Edge, SurfaceFitError, grid_parameters, interpolate_rows, interpolate_rows_on};
use crate::{Boundary, Net, NurbsSurface, ParamAxis};

/// The pin's `DPER` (upstream `dper`): the relative agreement of an end magnitude of a G1
/// derivative curve with the chord length there, from which it is kept as given.
pub const DPER: f64 = 0.92;

/// The pin's `LPER` (upstream `lper`): the relative agreement of the two chord lengths from
/// which a G1 derivative curve is scaled by a constant rather than a linear function.
pub const LPER: f64 = 0.88;

/// A homogeneous point `(w x, w y, w z, w)`.
type H = [f64; 4];

/// How a skin meets a [`Strip`] (the pin's `BoundaryContinuity`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Continuity {
    /// The strip's derivative across its side is the skin's (`NL_C1`).
    C1,
    /// Only its direction is (`NL_G1`): the magnitudes are set from the sections' ends.
    #[default]
    G1,
}

/// A neighbouring surface whose side `side` lies on an end section of the skin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Strip<'a> {
    /// The surface.
    pub surface: &'a NurbsSurface<3>,
    /// Its side on the section; its derivative across that side, along its own parameter, is
    /// the skin's there.
    pub side: Boundary,
    /// C1 or G1.
    pub continuity: Continuity,
}

/// What [`skin_strips`] makes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StripSkin<'a> {
    /// The degree across the sections.
    pub degree: usize,
    /// One parameter per section, increasing; `None` for the chord lengths of the sections'
    /// homogeneous control points.
    pub params: Option<&'a [f64]>,
    /// The knots across; `None` for the averaging knots of the parameters with the ends'
    /// derivatives ([`scx_nurbs::fit::averaging`], the pin's `skin_knots`).
    pub knots: Option<&'a KnotVector>,
    /// The strips at the first and at the last section.
    pub strips: [Option<Strip<'a>>; 2],
    /// Knots across removed while the surface stays within this distance (the pin's `es`);
    /// `None` removes none.
    pub removal: Option<f64>,
}

/// The skin through `sections` (the `u` rows, at the parameters across `v`) that meets the
/// strips at the first and last section as asked (module docs), with the certified bound of
/// how far it misses the sections (plus the removal's bound).
///
/// The work is one compatibility pass over the sections and the derivative curves, at most two
/// interpolations of one derivative curve, one banded solve per control column, the bound of
/// [`super::skin`], and the knot removal where asked.
///
/// # Errors
///
/// [`SkinError::Compatible`] when the sections and derivative curves cannot be made one knot
/// vector; [`SkinError::FlatStrip`] for a G1 strip whose derivative is zero at an end of the
/// section; [`SkinError::Fit`] with the fit's cause (too few sections for the degree and the
/// derivatives, parameters or knots that do not match); [`SkinError::Removal`] for a removal
/// tolerance that is negative or not finite; [`SkinError::Through`] and
/// [`SkinError::WeightsLost`] when the bound cannot be formed.
pub fn skin_strips(sections: &[NurbsCurve<3>], how: &StripSkin<'_>) -> Result<Skinned<3>> {
    let count = sections.len();
    let rational = sections.iter().any(|c| weighted(c.weights()))
        || how
            .strips
            .iter()
            .flatten()
            .any(|s| weighted(s.surface.weights().map(Net::points)));

    // The sections and the derivative curves, homogeneous and compatible.
    let mut curves = sections
        .iter()
        .map(homogeneous)
        .collect::<core::result::Result<Vec<_>, _>>()
        .map_err(SkinError::Compatible)?;
    for s in how.strips.iter().flatten() {
        curves.push(cross_derivative(s.surface, s.side).map_err(SkinError::Compatible)?);
    }
    let mut all = CompatibleCurves::from_curves(&curves).map_err(SkinError::Compatible)?;

    // The derivatives at the ends: the strips' as given, scaled where G1 asks.
    let ends_of = |all: &CompatibleCurves<4>, row: usize| -> Option<(H, H)> {
        let n = all.knot_vector().point_count();
        all.points()
            .chunks_exact(n)
            .map(|line| (line.first().copied(), line.last().copied()))
            .nth(row)
            .and_then(|(a, b)| a.zip(b))
    };
    let chord = |pick: fn((H, H)) -> H| {
        let e: Vec<[f64; 3]> = (0..count)
            .filter_map(|i| ends_of(&all, i))
            .map(|ends| euclid(pick(ends)))
            .collect();
        e.windows(2)
            .filter_map(|w| match w {
                [a, b] => Some(distance(a, b)),
                _ => None,
            })
            .sum::<f64>()
    };
    let (la, lb) = (chord(|e| e.0), chord(|e| e.1));
    let mut row = count;
    let mut scale: [Option<Scale>; 2] = [None, None];
    for ((end, strip), slot) in how.strips.iter().enumerate().zip(scale.iter_mut()) {
        let Some(strip) = strip else { continue };
        let at = row;
        row += 1;
        if strip.continuity == Continuity::C1 {
            continue;
        }
        let (d0, dn) = ends_of(&all, at).ok_or(super::defect("the first section"))?;
        let (m0, mn) = (norm(&d0), norm(&dn));
        if m0 == 0.0 || mn == 0.0 {
            let section = if end == 0 { 0 } else { count.saturating_sub(1) };
            return Err(SkinError::FlatStrip { section });
        }
        let agree = |m: f64, l: f64| (if m < l { m / l } else { l / m }) >= DPER;
        if agree(m0, la) && agree(mn, lb) {
            continue;
        }
        let same = (if la < lb { la / lb } else { lb / la }) >= LPER;
        *slot = Some(if same {
            Scale::By(0.5 * (la / m0 + lb / mn))
        } else {
            Scale::Line(la / m0, lb / mn)
        });
    }
    let before = all.clone();
    if scale.iter().flatten().any(|s| matches!(s, Scale::Line(..))) {
        all = all.elevate(1).map_err(SkinError::Compatible)?;
    }
    let n = all.knot_vector().point_count();
    let mut held: [Option<Vec<H>>; 2] = [None, None];
    let mut at = count;
    for ((slot, sc), strip) in held.iter_mut().zip(scale).zip(&how.strips) {
        if strip.is_none() {
            continue;
        }
        let line = |c: &CompatibleCurves<4>| -> Result<Vec<H>> {
            let n = c.knot_vector().point_count();
            c.points()
                .chunks_exact(n)
                .nth(at)
                .map(<[H]>::to_vec)
                .ok_or(super::defect("the first section"))
        };
        *slot = Some(match sc {
            None => line(&all)?,
            Some(Scale::By(alpha)) => line(&all)?.iter().map(|d| d.map(|x| x * alpha)).collect(),
            Some(Scale::Line(f0, f1)) => {
                let d = NurbsCurve::new(before.knot_vector().clone(), line(&before)?, None)
                    .map_err(SkinError::Compatible)?;
                times_line(&d, f0, f1, all.knot_vector())?
            }
        });
        at += 1;
    }

    // The rows, back in three dimensions.
    let (knots, _, _) = all.clone().into_parts();
    let rows_h: Vec<H> = all.points().get(..count * n).unwrap_or_default().to_vec();
    let xyz: Vec<[f64; 3]> = rows_h.iter().map(|h| [h[0], h[1], h[2]]).collect();
    let rows = if rational {
        let w: Vec<f64> = rows_h.iter().map(|h| h[3]).collect();
        CompatibleCurves::from_homogeneous(knots, count, xyz, w)
    } else {
        CompatibleCurves::new(knots, count, xyz, None)
    }
    .map_err(SkinError::Compatible)?;

    // The parameters across, the edges, the skin.
    let v = if let Some(t) = how.params {
        t.to_vec()
    } else {
        let net =
            Net::new(count, n, rows_h).map_err(|e| SkinError::Fit(SurfaceFitError::Surface(e)))?;
        grid_parameters(&net, Param::ChordLength)
            .map_err(SkinError::Fit)?
            .0
    };
    let edge = |d: &Option<Vec<H>>| -> Edge<3> {
        match d {
            None => Edge::Point,
            Some(d) if rational => Edge::Homogeneous {
                points: d
                    .iter()
                    .map(|h| End::Tangent {
                        d1: [h[0], h[1], h[2]],
                    })
                    .collect(),
                weights: d.iter().map(|h| End::Tangent { d1: [h[3]] }).collect(),
            },
            Some(d) => Edge::Held(
                d.iter()
                    .map(|h| End::Tangent {
                        d1: [h[0], h[1], h[2]],
                    })
                    .collect(),
            ),
        }
    };
    let [first, last] = &held;
    let (start, end) = (edge(first), edge(last));
    let surface = match how.knots {
        Some(kv) => interpolate_rows_on(&rows, kv, &v, &start, &end),
        None => interpolate_rows(&rows, &v, how.degree, &start, &end),
    }
    .map_err(SkinError::Fit)?;
    let bound = through(&surface, &rows, &v)?;
    let Some(tolerance) = how.removal else {
        return Ok(Skinned {
            surface,
            through: bound,
        });
    };
    let removed = surface
        .remove_knots(&[ParamAxis::V], [&[], &[]], tolerance)
        .map_err(SkinError::Removal)?;
    Ok(Skinned {
        surface: removed.surface,
        through: (bound + removed.bound) * (1.0 + gamma(1)),
    })
}

/// How a G1 derivative curve is rescaled.
#[derive(Debug, Clone, Copy)]
enum Scale {
    /// By a constant.
    By(f64),
    /// By the linear function from the first value to the second over its domain.
    Line(f64, f64),
}

/// Whether weights are given and not all equal (the pin's `prune_rat`, for equal weights
/// exactly).
fn weighted(w: Option<&[f64]>) -> bool {
    w.is_some_and(|w| w.iter().any(|&x| Some(&x) != w.first()))
}

/// `c` as a polynomial curve of homogeneous points, unit weights when its own are all equal.
fn homogeneous(c: &NurbsCurve<3>) -> scx_nurbs::Result<NurbsCurve<4>> {
    let points: Vec<H> = match (c.weighted_points(), c.weights()) {
        (Some(wp), Some(w)) if weighted(Some(w)) => wp
            .iter()
            .zip(w)
            .map(|(p, &w)| [p[0], p[1], p[2], w])
            .collect(),
        _ => c.points().iter().map(|p| [p[0], p[1], p[2], 1.0]).collect(),
    };
    NurbsCurve::new(c.knot_vector().clone(), points, None)
}

/// The homogeneous derivative of `s` across `side` along its parameter there (module docs),
/// a polynomial curve on the knots along the side.
fn cross_derivative(s: &NurbsSurface<3>, side: Boundary) -> scx_nurbs::Result<NurbsCurve<4>> {
    let across = side.along().opposite();
    let kv = s.knot_vector(across);
    let (p, k) = (kv.degree(), kv.knots());
    let last = kv.point_count().saturating_sub(1);
    let knot = |i: usize| k.get(i).copied().unwrap_or(f64::NAN);
    let (i0, i1, den) = match side {
        Boundary::UMin | Boundary::VMin => (0, 1, knot(p + 1) - knot(1)),
        Boundary::UMax | Boundary::VMax => {
            (last.saturating_sub(1), last, knot(last + p) - knot(last))
        }
    };
    let fac = p as f64 / den;
    let unit = s.weights().is_none_or(|w| !weighted(Some(w.points())));
    let at = |i: usize, j: usize| -> H {
        let (i, j) = if across == ParamAxis::U {
            (i, j)
        } else {
            (j, i)
        };
        match (unit, s.weighted_points(), s.weights()) {
            (false, Some(wp), Some(w)) => {
                let (p, w) = (wp.get(i, j), w.get(i, j));
                p.zip(w)
                    .map_or([f64::NAN; 4], |(p, &w)| [p[0], p[1], p[2], w])
            }
            _ => s
                .points()
                .get(i, j)
                .map_or([f64::NAN; 4], |p| [p[0], p[1], p[2], 1.0]),
        }
    };
    let along = s.knot_vector(side.along());
    let points: Vec<H> = (0..along.point_count())
        .map(|j| {
            let (a, b) = (at(i1, j), at(i0, j));
            let mut d = [0.0; 4];
            for ((d, x), y) in d.iter_mut().zip(a).zip(b) {
                *d = (x - y) * fac;
            }
            d
        })
        .collect();
    NurbsCurve::new(along.clone(), points, None)
}

/// `f d` on `knots` (the knots of `d` raised by one degree), `f` the linear function from `f0`
/// to `f1` over the domain of `d` (the pin's `CurveFunction::multiply_crv_4d` with the function
/// on `[0, 1]` mapped onto that domain): the product lies in that spline space, so it is the
/// interpolant of its values at the Greville abscissae.
fn times_line(d: &NurbsCurve<4>, f0: f64, f1: f64, knots: &KnotVector) -> Result<Vec<H>> {
    let (a, b) = d.knot_vector().ends();
    let q = knots.degree();
    let k = knots.knots();
    let n = knots.point_count();
    let t: Vec<f64> = (0..n)
        .map(|i| match i {
            0 => a,
            _ if i + 1 == n => b,
            _ => k
                .get(i + 1..=i + q)
                .map_or(f64::NAN, |w| w.iter().sum::<f64>() / q as f64),
        })
        .collect();
    let fit_err = |cause| {
        SkinError::Fit(SurfaceFitError::Fit {
            axis: ParamAxis::U,
            cause,
        })
    };
    let data = t
        .iter()
        .map(|&u| {
            let f = f0 + (f1 - f0) * ((u - a) / (b - a));
            d.point(u, Approach::Above)
                .map(|p| p.map(|x| x * f))
                .map_err(|e| fit_err(FitError::Nurbs(e)))
        })
        .collect::<Result<Vec<H>>>()?;
    fit::interpolate_on(knots, &data, &t, &End::Point, &End::Point)
        .map(|s| s.points().to_vec())
        .map_err(fit_err)
}

fn euclid(h: H) -> [f64; 3] {
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt()
}

fn norm<const N: usize>(a: &[f64; N]) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}
