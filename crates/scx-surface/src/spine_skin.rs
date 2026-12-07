// Written for solidcorex. Apache-2.0.
//! The skin along a spine (R10K5; the pin's `create_skin_spine`, `N_CreateSkinSpine`):
//! profiles placed on a spine curve's frames and skinned, with the skin's derivative across
//! the profiles taken from the spine at its ends or at every profile.
//!
//! - **Placing** ([`SpineSkin::align`]): profile `k`, drawn in the frame's coordinates, is
//!   moved to the frame at `spine(at[k])`: `x` the spine's unit tangent, `z` the carried
//!   normal of [`curve_frames`] (stations subdivided between profiles), `y = z x x`. The frame
//!   is Sampled, so a placed skin owes [`Owed::SpineFrame`].
//! - **Skinning**: the sections are the `u` rows at chord-length parameters of the profiles'
//!   control net (homogeneous for rational profiles, as the pin).
//!   - [`SpineDerivs::None`]: [`skin`] through the profiles.
//!   - [`SpineDerivs::Ends`]: [`skin`] with the spine's end tangents held at the first and
//!     last profile, each control column's tangent scaled by its first (last) control
//!     distance over the spine's (on a closed set of profiles, by the sum of both over the
//!     sum of both).
//!   - [`SpineDerivs::All`]: [`skin_tangents`] with the spine's tangent held at every
//!     profile, scaled by the column's control distances to the neighbouring profiles over
//!     the spine's (wrapped round on a closed set).
//!
//!   Both also scale by the station map's slope `dt/dv` over the same neighbours (spine
//!   parameter steps over skin parameter steps), so the held derivative is per skin
//!   parameter and the surface does not depend on how the spine is parametrised. The pin
//!   holds it per spine parameter (`bug:spine-skin-derivative-per-spine-parameter`, PF1733).
//!
//!   Rational profiles hold the homogeneous derivative `(w' P + w D, w')`, `w'` the slope of
//!   the column's weights interpolated at the parameters (degree `min(k, q)`), as the pin.
//!
//! | solidcore at the pin (`nurbs::srf_adv::p1`) | here |
//! |---|---|
//! | `create_skin_spine(&mut [Curve], spine, params, opts)` | [`skin_along_spine`]: borrowed [`CompatibleCurves`] (the pin's `make_compatible` flag is the caller's [`CompatibleCurves::from_curves`]), nothing changed in place |
//! | `SpineAlignment { z0, subdiv }` and `create_b_vectors` | [`Align`] and [`curve_frames`] (double reflection; closed curves per #18117) |
//! | `NL_ENDDER` with `knot_vector_end_derivs`, `interp_knots_and_derivs` | [`SpineDerivs::Ends`]: [`skin`] with [`Edge::Held`] / [`Edge::Homogeneous`] |
//! | `NL_ALLDER` with `knots_derivs`, `interp_first_derivs_and_knots` | [`SpineDerivs::All`]: [`skin_tangents`] |
//! | closure by `curves_are_coincident(.., MODEL_TOL)` | the certified distance of the first and last profile within the resolution's zone |
//! | `Direction` (`U`/`V`; `UV` an error) | none: the profiles are the `u` rows ([`scx_nurbs_surface::NurbsSurface::swapped`] turns it) |
//! | `k * (subdiv + 1)` sizing the alignment parameters (overflow fuzz) | [`MAX_SUBDIVISIONS`] |
//! | weights outside `[WEIGHT_MIN, WEIGHT_MAX]` | a weight not positive is refused by the fit |

use core::fmt;

use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::units::Resolution;
use scx_num::vector3d::Vec3;
use scx_nurbs::deviation::{self, DeviationError};
use scx_nurbs::fit::{self, End, FitError, Param};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve, NurbsError};
use scx_nurbs_surface::Net;
use scx_nurbs_surface::fit::{Edge, SurfaceFitError, grid_parameters};
use scx_nurbs_surface::skin::{Skin, SkinError, Skinned, skin, skin_tangents};

use crate::frames::{CurveFrameError, curve_frames};

/// The most stations [`Align::subdivisions`] puts between two profiles.
pub const MAX_SUBDIVISIONS: usize = 1 << 12;

/// How the profiles are placed on the spine.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Align {
    /// The frame's `z` at the first profile, taken square to the spine's tangent there.
    pub normal: Vec3,
    /// Stations of the carried frame between neighbouring profiles (at least one is used).
    pub subdivisions: usize,
}

/// Which derivatives across the profiles the spine gives.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SpineDerivs {
    /// None: the skin through the profiles (degree at most the profiles less one).
    None,
    /// At the first and last profile (degree 2 to the profiles plus one).
    Ends,
    /// At every profile (degree 2 or 3).
    All,
}

/// A skin along a spine.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpineSkin {
    /// The degree across the profiles.
    pub degree: usize,
    /// The derivatives held.
    pub derivs: SpineDerivs,
    /// Where the profiles are placed; `None` takes them where they are.
    pub align: Option<Align>,
}

/// A skin along a spine and what it owes.
#[derive(Debug, Clone, PartialEq)]
pub struct SpineSkinned {
    /// The surface and its certified bound through the (placed) profiles.
    pub skinned: Skinned<3>,
    /// [`Owed::SpineFrame`] when the profiles were placed on the carried frame.
    pub owed: Option<Owed>,
}

/// Why a skin along a spine cannot be made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SpineSkinError {
    /// The degree is outside what the derivatives allow (module docs).
    Degree {
        /// The degree asked for.
        degree: usize,
        /// The derivatives asked for.
        derivs: SpineDerivs,
    },
    /// Not one spine parameter per profile.
    Parameters {
        /// The parameters given.
        count: usize,
        /// The profiles.
        profiles: usize,
    },
    /// More subdivisions than [`MAX_SUBDIVISIONS`].
    Subdivisions {
        /// The subdivisions asked for.
        given: usize,
    },
    /// Two neighbouring profiles sit at one point of the spine, so no derivative scale
    /// exists.
    Spacing,
    /// The frame along the spine cannot be made. A context frame over its error.
    Frames(CurveFrameError),
    /// The spine cannot be evaluated or the placed profiles are not curves. A context frame.
    Curve(NurbsError),
    /// The distance of the first and last profile cannot be bounded. A context frame.
    Closure(DeviationError),
    /// The parameters or a weight function cannot be fitted. A context frame.
    Fit(SurfaceFitError),
    /// The skin fails. A context frame over its error.
    Skin(SkinError),
}

impl SpineSkinError {
    /// What the caller can do about it (research 62 §1.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Frames(e) => e.kind(),
            Self::Curve(e) => e.kind(),
            Self::Closure(e) => e.kind(),
            Self::Fit(e) => e.kind(),
            Self::Skin(e) => e.kind(),
            Self::Degree { .. }
            | Self::Parameters { .. }
            | Self::Subdivisions { .. }
            | Self::Spacing => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Degree { .. } => "spine_skin_degree",
            Self::Parameters { .. } => "spine_skin_parameters",
            Self::Subdivisions { .. } => "spine_skin_subdivisions",
            Self::Spacing => "spine_skin_spacing",
            Self::Frames(_) => "spine_skin_frames",
            Self::Curve(_) => "spine_skin_curve",
            Self::Closure(_) => "spine_skin_closure",
            Self::Fit(_) => "spine_skin_fit",
            Self::Skin(_) => "spine_skin_skin",
        }
    }
}

impl fmt::Display for SpineSkinError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Degree { degree, derivs } => {
                let held = match derivs {
                    SpineDerivs::None => "no derivatives",
                    SpineDerivs::Ends => "derivatives at the two ends",
                    SpineDerivs::All => "a derivative at every profile",
                };
                write!(f, "a skin with {held} cannot have degree {degree}")
            }
            Self::Parameters { count, profiles } => {
                write!(f, "{count} spine parameters for {profiles} profiles")
            }
            Self::Subdivisions { given } => {
                write!(f, "{given} subdivisions, at most {MAX_SUBDIVISIONS}")
            }
            Self::Spacing => f.write_str("two neighbouring profiles sit at one spine point"),
            Self::Frames(_) => f.write_str("the frame along the spine cannot be made"),
            Self::Curve(_) => f.write_str("the spine or the placed profiles cannot be formed"),
            Self::Closure(_) => f.write_str("the closure of the profiles cannot be bounded"),
            Self::Fit(_) => f.write_str("the parameters or a weight function cannot be fitted"),
            Self::Skin(_) => f.write_str("the skin fails"),
        }
    }
}

impl core::error::Error for SpineSkinError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Frames(e) => Some(e),
            Self::Curve(e) => Some(e),
            Self::Closure(e) => Some(e),
            Self::Fit(e) => Some(e),
            Self::Skin(e) => Some(e),
            _ => None,
        }
    }
}

type Result<T> = core::result::Result<T, SpineSkinError>;

fn fit_err(cause: FitError) -> SpineSkinError {
    SpineSkinError::Fit(SurfaceFitError::Fit {
        axis: scx_nurbs_surface::ParamAxis::V,
        cause,
    })
}

fn vec(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

fn arr(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

/// The skin of `profiles` along `spine`, profile `k` at the spine's parameter `at[k]`
/// (module docs). The profiles are the surface's `u` rows; the spine's parameters order them
/// and are not the surface's `v` (that is chord length on the profiles' control net).
///
/// # Errors
///
/// [`SpineSkinError::Parameters`], [`SpineSkinError::Degree`],
/// [`SpineSkinError::Subdivisions`], [`SpineSkinError::Spacing`]; the frame's, the spine's,
/// the closure's, the fit's and the skin's errors as context frames.
pub fn skin_along_spine(
    profiles: &CompatibleCurves<3>,
    spine: &NurbsCurve<3>,
    at: &[f64],
    how: &SpineSkin,
    res: Resolution,
) -> Result<SpineSkinned> {
    let count = profiles.count();
    if at.len() != count || count == 0 {
        return Err(SpineSkinError::Parameters {
            count: at.len(),
            profiles: count,
        });
    }
    let k = count - 1;
    let degree = how.degree;
    let fits = match how.derivs {
        SpineDerivs::None => degree <= k,
        SpineDerivs::Ends => (2..=k + 2).contains(&degree) && k >= 1,
        SpineDerivs::All => (2..=3).contains(&degree) && k >= 1,
    };
    if !fits {
        return Err(SpineSkinError::Degree {
            degree,
            derivs: how.derivs,
        });
    }
    let placed;
    let (sections, owed) = match how.align {
        Some(align) => {
            placed = place(profiles, spine, at, align, res)?;
            (&placed, Some(Owed::SpineFrame))
        }
        None => (profiles, None),
    };
    let params = chord_parameters(sections)?;
    let skinned = match how.derivs {
        SpineDerivs::None => {
            let open = Skin::Open {
                start: Edge::Point,
                end: Edge::Point,
            };
            skin(sections, &params, degree, &open).map_err(SpineSkinError::Skin)?
        }
        SpineDerivs::Ends => ends(sections, spine, at, &params, degree, res)?,
        SpineDerivs::All => all(sections, spine, at, &params, degree, res)?,
    };
    Ok(SpineSkinned { skinned, owed })
}

/// The profiles moved onto the carried frame at their spine parameters.
fn place(
    profiles: &CompatibleCurves<3>,
    spine: &NurbsCurve<3>,
    at: &[f64],
    align: Align,
    res: Resolution,
) -> Result<CompatibleCurves<3>> {
    let sub = align.subdivisions.max(1);
    if sub > MAX_SUBDIVISIONS {
        return Err(SpineSkinError::Subdivisions {
            given: align.subdivisions,
        });
    }
    let mut stations = Vec::with_capacity(at.len() * (sub + 1));
    for w in at.windows(2) {
        if let [a, b] = *w {
            let step = (b - a) / (sub as f64 + 1.0);
            stations.extend((0..=sub).map(|j| a + j as f64 * step));
        }
    }
    stations.extend(at.last());
    let frames =
        curve_frames(spine, align.normal, &stations, res).map_err(SpineSkinError::Frames)?;
    let n = profiles.knot_vector().point_count();
    let mut points = Vec::with_capacity(profiles.points().len());
    for (row, s) in profiles
        .points()
        .chunks_exact(n)
        .zip(frames.stations.iter().step_by(sub + 1))
    {
        let (x, z) = (s.tangent.as_vec(), s.normal.as_vec());
        let y = s.binormal();
        let o = vec([s.at.x, s.at.y, s.at.z]);
        points.extend(row.iter().map(|&[a, b, c]| arr(o + x * a + y * b + z * c)));
    }
    CompatibleCurves::new(
        profiles.knot_vector().clone(),
        profiles.count(),
        points,
        profiles.weights().map(<[f64]>::to_vec),
    )
    .map_err(SpineSkinError::Curve)
}

/// Chord-length parameters across the profiles' control net, homogeneous for rational
/// profiles (the pin's `param_values` on the stored net).
fn chord_parameters(s: &CompatibleCurves<3>) -> Result<Vec<f64>> {
    let (rows, cols) = (s.count(), s.knot_vector().point_count());
    let params = if let Some((wp, w)) = s.weighted_points().zip(s.weights()) {
        let homogeneous = wp
            .iter()
            .zip(w)
            .map(|(&[a, b, c], &w)| [a, b, c, w])
            .collect();
        let net = Net::new(rows, cols, homogeneous)
            .map_err(|e| SpineSkinError::Fit(SurfaceFitError::Surface(e)))?;
        grid_parameters(&net, Param::ChordLength)
    } else {
        let net = Net::new(rows, cols, s.points().to_vec())
            .map_err(|e| SpineSkinError::Fit(SurfaceFitError::Surface(e)))?;
        grid_parameters(&net, Param::ChordLength)
    };
    Ok(params.map_err(SpineSkinError::Fit)?.0)
}

/// Whether the first and last profile coincide within the resolution's zone.
fn closed(s: &CompatibleCurves<3>, res: Resolution) -> Result<bool> {
    let (Some(first), Some(last)) = (s.curve(0), s.curve(s.count().saturating_sub(1))) else {
        return Ok(false);
    };
    if first == last {
        return Ok(true);
    }
    let gap = deviation::distance(&first, &last).map_err(SpineSkinError::Closure)?;
    Ok(gap <= res.zone().mm())
}

/// The spine's point and first derivative at each parameter.
fn spine_jets(spine: &NurbsCurve<3>, at: &[f64]) -> Result<Vec<(Vec3, Vec3)>> {
    at.iter()
        .map(|&t| {
            let [p, d] = spine
                .derivs::<2>(t, Approach::Above)
                .map_err(SpineSkinError::Curve)?;
            Ok((vec(p), vec(d)))
        })
        .collect()
}

/// The slope at each parameter of each control column's weights interpolated at the
/// parameters on degree `min(k, q)`; `None` for polynomial profiles.
fn weight_slopes(s: &CompatibleCurves<3>, params: &[f64], q: usize) -> Result<Option<Vec<f64>>> {
    let Some(w) = s.weights() else {
        return Ok(None);
    };
    let n = s.knot_vector().point_count();
    let degree = q.min(s.count().saturating_sub(1));
    let mut out = vec![0.0; w.len()];
    for c in 0..n {
        let column: Vec<[f64; 1]> = w
            .chunks_exact(n)
            .filter_map(|r| r.get(c).map(|&x| [x]))
            .collect();
        let f = fit::interpolate(&column, params, degree, &End::Point, &End::Point)
            .map_err(fit_err)?
            .into_curve()
            .map_err(SpineSkinError::Curve)?;
        for (i, &t) in params.iter().enumerate() {
            let [_, [d]] = f
                .derivs::<2>(t, Approach::Above)
                .map_err(SpineSkinError::Curve)?;
            if let Some(o) = out.get_mut(i * n + c) {
                *o = d;
            }
        }
    }
    Ok(Some(out))
}

/// The distance of control point `c` of profiles `i` and `j`.
fn control_distance(s: &CompatibleCurves<3>, n: usize, c: usize, i: usize, j: usize) -> f64 {
    let p = |r: usize| s.points().get(r * n + c).copied().map_or(Vec3::ZERO, vec);
    (p(i) - p(j)).length()
}

/// A scale: `num / den`, refused when the spine distance is zero.
fn ratio(num: f64, den: f64) -> Result<f64> {
    let r = num / den;
    if den > 0.0 && r.is_finite() {
        Ok(r)
    } else {
        Err(SpineSkinError::Spacing)
    }
}

/// The steps of `v` (one value per profile, `k + 1` of them): entry `i` is `v[i] - v[i - 1]`,
/// padded with zero at `0` and `k + 1`.
///
/// Of the spine's parameters and the skin's, they give the station map's slope `dt/dv`, the
/// chain rule that turns the spine's derivative per spine parameter into one per skin
/// parameter (PF1733; the pin holds it per spine parameter, `bug:spine-skin-derivative-per-spine-parameter`).
fn steps(v: &[f64], k: usize) -> Vec<f64> {
    let mut out = vec![0.0; k + 2];
    for (i, w) in v.windows(2).enumerate() {
        if let ([a, b], Some(d)) = (w, out.get_mut(i + 1)) {
            *d = b - a;
        }
    }
    out
}

/// The homogeneous derivative of control point `(p, w)` moving at `d` with weight slope
/// `wd`: `(wd p + w d, wd)` (the pin's `rat_deriv`); `d` itself for polynomial profiles.
fn held(s: &CompatibleCurves<3>, slopes: Option<&[f64]>, at: usize, d: Vec3) -> ([f64; 3], f64) {
    match (slopes, s.weights()) {
        (Some(slopes), Some(w)) => {
            let wd = slopes.get(at).copied().unwrap_or(0.0);
            let w = w.get(at).copied().unwrap_or(1.0);
            let p = s.points().get(at).copied().map_or(Vec3::ZERO, vec);
            (arr(p * wd + d * w), wd)
        }
        _ => (arr(d), 0.0),
    }
}

/// [`SpineDerivs::Ends`].
fn ends(
    s: &CompatibleCurves<3>,
    spine: &NurbsCurve<3>,
    at: &[f64],
    params: &[f64],
    degree: usize,
    res: Resolution,
) -> Result<Skinned<3>> {
    let k = s.count() - 1;
    let n = s.knot_vector().point_count();
    let jets = spine_jets(spine, at)?;
    let jet = |i: usize| jets.get(i).copied().unwrap_or((Vec3::ZERO, Vec3::ZERO));
    let ((p0, d0), (p1, _), (pm, _), (pk, dk)) = (jet(0), jet(1), jet(k - 1), jet(k));
    let (dist1, distk) = ((p1 - p0).length(), (pk - pm).length());
    let (dt, dv) = (steps(at, k), steps(params, k));
    let step = |v: &[f64], i: usize| v.get(i).copied().unwrap_or(0.0);
    let (dt1, dtk, dv1, dvk) = (step(&dt, 1), step(&dt, k), step(&dv, 1), step(&dv, k));
    let closed = closed(s, res)?;
    let slopes = weight_slopes(s, params, degree)?;
    let mut start = (Vec::with_capacity(n), Vec::with_capacity(n));
    let mut end = (Vec::with_capacity(n), Vec::with_capacity(n));
    for c in 0..n {
        let (pd1, pdk) = (
            control_distance(s, n, c, 1, 0),
            control_distance(s, n, c, k, k - 1),
        );
        let (f0, fk) = if closed {
            let f = ratio(pd1 + pdk, dist1 + distk)? * ratio(dt1 + dtk, dv1 + dvk)?;
            (f, f)
        } else {
            (
                ratio(pd1, dist1)? * ratio(dt1, dv1)?,
                ratio(pdk, distk)? * ratio(dtk, dvk)?,
            )
        };
        for ((points, weights), row, d) in [(&mut start, 0, d0 * f0), (&mut end, k, dk * fk)] {
            let (p, w) = held(s, slopes.as_deref(), row * n + c, d);
            points.push(End::Tangent { d1: p });
            weights.push(End::Tangent { d1: [w] });
        }
    }
    let edge = |(points, weights): (Vec<End<3>>, Vec<End<1>>)| {
        if slopes.is_some() {
            Edge::Homogeneous { points, weights }
        } else {
            Edge::Held(points)
        }
    };
    let open = Skin::Open {
        start: edge(start),
        end: edge(end),
    };
    skin(s, params, degree, &open).map_err(SpineSkinError::Skin)
}

/// [`SpineDerivs::All`].
fn all(
    s: &CompatibleCurves<3>,
    spine: &NurbsCurve<3>,
    at: &[f64],
    params: &[f64],
    degree: usize,
    res: Resolution,
) -> Result<Skinned<3>> {
    let k = s.count() - 1;
    let n = s.knot_vector().point_count();
    let jets = spine_jets(spine, at)?;
    // dists[i] the spine distance of profiles i - 1 and i, padded (wrapped when closed).
    let closed = closed(s, res)?;
    let mut dists = vec![0.0; k + 2];
    for (i, w) in jets.windows(2).enumerate() {
        if let ([(a, _), (b, _)], Some(d)) = (w, dists.get_mut(i + 1)) {
            *d = (*b - *a).length();
        }
    }
    let wrap = |v: &mut [f64]| {
        if closed {
            let (first, last) = (v.get(1).copied(), v.get(k).copied());
            if let (Some(f), Some(l)) = (first, last) {
                if let Some(x) = v.first_mut() {
                    *x = l;
                }
                if let Some(x) = v.last_mut() {
                    *x = f;
                }
            }
        }
    };
    wrap(&mut dists);
    // The station map's steps, padded and wrapped as `dists`: spine and skin parameter.
    let (mut dt, mut dv) = (steps(at, k), steps(params, k));
    wrap(&mut dt);
    wrap(&mut dv);
    let slopes = weight_slopes(s, params, degree)?;
    let mut tangents = vec![[0.0; 3]; s.points().len()];
    let mut weight_tangents = slopes.as_ref().map(|_| vec![0.0; s.points().len()]);
    let mut pd = vec![0.0; k + 2];
    for c in 0..n {
        for i in 1..=k {
            if let Some(x) = pd.get_mut(i) {
                *x = control_distance(s, n, c, i, i - 1);
            }
        }
        wrap(&mut pd);
        for (i, &(_, d)) in jets.iter().enumerate() {
            let pair =
                |v: &[f64]| v.get(i).copied().unwrap_or(0.0) + v.get(i + 1).copied().unwrap_or(0.0);
            let factor = ratio(pair(&pd), pair(&dists))? * ratio(pair(&dt), pair(&dv))?;
            let (p, w) = held(s, slopes.as_deref(), i * n + c, d * factor);
            if let Some(t) = tangents.get_mut(i * n + c) {
                *t = p;
            }
            if let Some(t) = weight_tangents.as_mut().and_then(|v| v.get_mut(i * n + c)) {
                *t = w;
            }
        }
    }
    skin_tangents(s, params, degree, &tangents, weight_tangents.as_deref())
        .map_err(SpineSkinError::Skin)
}

#[cfg(test)]
mod tests;
