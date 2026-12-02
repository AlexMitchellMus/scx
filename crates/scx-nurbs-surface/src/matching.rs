// Written for solidcorex. Apache-2.0.
//! A surface's boundary matched to a boundary of another surface (row PT21): the control rows
//! next to the boundary moved so the two meet in position (G0), tangent plane (G1) or normal
//! curvature across the seam (G2) ([`match_boundary`]). Or matched to its own mirror image in
//! a plane ([`match_plane`]): the boundary put on the plane and the next row square to it, so a
//! half surface and its mirror meet as one smooth surface.
//!
//! A port of the pin's `nurbs::srf_match` (solidcore, not upstream), its method kept. The
//! surface and the target are polynomial, clamped surfaces; the boundary is one side of the
//! surface's parameter rectangle ([`Boundary`]), the target one side of the target's.
//! Everything is worked on the surface turned so its boundary is `u = u_min`
//! ([`NurbsSurface::turned`], exact here: the pin reflects the knots, which rounds) and turned
//! back after.
//!
//! **Stations.** The boundary's columns of control points, one station each, at the Greville
//! abscissa `g_j` of the column along the boundary (the domain's ends exactly at the first
//! and last). The target's boundary is mapped onto the surface's linearly, the way round that
//! pairs each end of the boundary with the nearer end of the target's; station `j` meets the
//! target at the mapped parameter.
//!
//! **Refinement where the knots cannot carry the target.** Before the solve the surface is
//! raised in degree across the boundary to `order + 1`; along the boundary to the target's
//! degree there (by at most 3), with the target's inner knots there inserted where the surface
//! has none (mapped as the stations are, at most [`MAX_INSERTED`]); and across the boundary
//! the first span is halved (at most [`MAX_HALVINGS`] times) until the net has at least
//! `rows + 2` rows, so the rows that move leave the far side where it was. The shape does not
//! change in refinement.
//!
//! **The row solve.** With `P_0`, `P_1`, `P_2` the rows from the boundary and `u_i` the knots
//! across (clamped), the boundary's derivatives across it are (The NURBS Book, eq. 3.8)
//!
//! ```text
//! S(0)   = P_0
//! S'(0)  = c1 (P_1 - P_0),                       c1 = p / (u_(p+1) - u_1)
//! S''(0) = c2 (P_2 - P_1) - c3 (P_1 - P_0),      c2 = p (p - 1) / ((u_(p+1) - u_2) (u_(p+2) - u_2))
//! ```
//!
//! each row a B-spline curve on the surface's knots along the boundary. Each order is an
//! interpolation of the stations on those knots ([`scx_nurbs::fit::interpolate_on`], at the
//! Greville abscissae):
//! - G0: the row `P_0` through the target's boundary points;
//! - G1: the row `P_1 - P_0` through `S'(0) / c1`, `S'(0)` the surface's own derivative across
//!   with its part along the target's normal taken off;
//! - G2: `P_2` moved by the vector interpolant of `n (k_T |S'|^2 - S'' . n) / c2`, `k_T` the
//!   target's normal curvature in the direction `S'` (Salvi and Várady, *Hierarchical
//!   Surface Fairing with Constraints*, §4.2).
//!
//! Each row the order does not fix, up to `rows`, moves by `blend` times the move of the row
//! before it; each row the order fixes first carries the move of the row before it.
//!
//! **What holds.** At the stations the seam holds the order asked, to rounding. Between them
//! it holds where the target is the same all along the boundary and is otherwise the
//! interpolant's: the result is [`Basis::Sampled`] owing [`Owed::MatchSeam`]. The seam is
//! measured at the stations before and after ([`SeamBounds`]), never assumed.
//! [`match_plane`] sets the rows column by column, so its seam holds all along the boundary.
//!
//! | solidcore at the pin (`nurbs::srf_match`) | here |
//! |---|---|
//! | `match_boundary(&Surface, Boundary, &Surface, Boundary, MatchOrder, MatchRows)` | [`match_boundary`] |
//! | `match_plane(&Surface, Boundary, origin, normal, MatchOrder, MatchRows)` | [`match_plane`] |
//! | `MatchOrder`, `MatchRows`, `SeamBounds`, `Matched` | the same names; [`Matched::basis`] added |
//! | `SolidError::invalid_input` with a reason string | [`MatchError`], a typed cause each |

use core::fmt;

use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::fmath::atan2;
use scx_num::jet::SurfaceJet;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::Vec3;
use scx_nurbs::fit::{End, FitError, interpolate_on};
use scx_nurbs::{Approach, KnotVector};

use crate::{Boundary, NurbsSurface, NurbsSurfaceError, ParamAxis};

/// The most knots of the target inserted along the boundary.
pub const MAX_INSERTED: usize = 64;
/// The most halvings of the first span across the boundary.
pub const MAX_HALVINGS: usize = 8;
/// The most degree elevation along the boundary to reach the target's degree.
pub const MAX_ALONG_ELEVATION: usize = 3;

/// The continuity a matched boundary meets the target with.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum MatchOrder {
    /// In position.
    G0,
    /// In position and tangent plane.
    G1,
    /// In position, tangent plane and normal curvature across the seam.
    G2,
}

impl MatchOrder {
    /// The order: 0, 1 or 2.
    #[must_use]
    pub const fn order(self) -> usize {
        match self {
            Self::G0 => 0,
            Self::G1 => 1,
            Self::G2 => 2,
        }
    }
}

/// How far the change of a match reaches into the surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MatchRows {
    /// The rows from the boundary that may move, 1 to 3, at least the rows the order fixes.
    pub rows: usize,
    /// Each row beyond those the order fixes moves by this share of the move of the row
    /// before it, 0 to 1.
    pub blend: f64,
}

/// A seam measured at the stations: the largest of each measure over them.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SeamBounds {
    /// The gap between the boundary and the target's boundary.
    pub gap: f64,
    /// The angle between the two surfaces' normals, radians (0 to pi / 2: normals are lines).
    pub angle: f64,
    /// The jump of the normal curvature across the seam, in the surface's direction across.
    pub curvature: f64,
}

/// A matched surface.
#[derive(Clone, Debug, PartialEq)]
pub struct Matched {
    /// The surface, its boundary matched (refined as the match needed).
    pub surface: NurbsSurface<3>,
    /// The seam before the match (on the refined surface: the same shape).
    pub before: SeamBounds,
    /// The seam after.
    pub after: SeamBounds,
    /// The largest move of a control point of rows 0, 1 and 2 from the boundary (0 for a row
    /// that did not move).
    pub moved: [f64; 3],
    /// What the seam rests on: [`Basis::Sampled`] owing [`Owed::MatchSeam`] for
    /// [`match_boundary`] (exact at the stations only), [`Basis::Measured`] for
    /// [`match_plane`] (exact by construction all along; measured at the stations).
    pub basis: Basis,
}

/// Why a boundary cannot be matched.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum MatchError {
    /// The rows that move are 1 to 3 and at least `needed`.
    Rows {
        /// The rows asked.
        rows: usize,
        /// The fewest the order needs.
        needed: usize,
    },
    /// A blend factor outside 0..=1 (or not finite).
    Blend {
        /// The factor given.
        blend: f64,
    },
    /// The surface or the target is rational.
    Rational,
    /// The surface or the target has unclamped knots.
    Unclamped,
    /// The mirror plane's normal has no length.
    NoNormal,
    /// The target's boundary has no length (a point, or an empty parameter range).
    TargetEdgeDegenerate,
    /// The target has no tangent plane at a station (or no direction across there).
    TargetNoTangentPlane {
        /// The station's parameter along the surface's boundary.
        at: f64,
    },
    /// The surface has no tangent plane at a station of its boundary.
    SurfaceNoTangentPlane {
        /// The station's parameter along the boundary.
        at: f64,
    },
    /// [`match_plane`]: the boundary does not leave the mirror plane to one side (a column
    /// whose next control point is on the plane, or columns leaving to both sides).
    NotOneSide,
    /// The first span across the boundary could not be halved to rows enough.
    TooFewRows {
        /// The rows the net reached.
        rows: usize,
        /// The rows needed.
        needed: usize,
    },
    /// A refinement or evaluation of the surface failed. A context frame over the error.
    Surface(NurbsSurfaceError),
    /// An interpolation of the stations failed. A context frame over the error.
    Fit(FitError),
    /// A step failed through the module's own fault. A bug.
    Defect {
        /// The step.
        why: &'static str,
    },
}

impl MatchError {
    /// What the caller can do about it.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Surface(e) => e.kind(),
            Self::Fit(e) => e.kind(),
            Self::TooFewRows { .. } => ErrorKind::Exhausted,
            Self::Defect { .. } => ErrorKind::Defect,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Rows { .. } => "match_rows",
            Self::Blend { .. } => "match_blend",
            Self::Rational => "match_rational",
            Self::Unclamped => "match_unclamped",
            Self::NoNormal => "match_plane_no_normal",
            Self::TargetEdgeDegenerate => "match_target_edge_degenerate",
            Self::TargetNoTangentPlane { .. } => "match_target_no_tangent_plane",
            Self::SurfaceNoTangentPlane { .. } => "match_surface_no_tangent_plane",
            Self::NotOneSide => "match_plane_not_one_side",
            Self::TooFewRows { .. } => "match_too_few_rows",
            Self::Surface(_) => "match_surface",
            Self::Fit(_) => "match_fit",
            Self::Defect { .. } => "match_defect",
        }
    }
}

impl fmt::Display for MatchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Rows { rows, needed } => write!(
                f,
                "{rows} rows to move: they are 1 to 3, and at least {needed} for the order"
            ),
            Self::Blend { blend } => write!(f, "a blend factor of {blend}: it is 0 to 1"),
            Self::Rational => f.write_str("a rational surface or target"),
            Self::Unclamped => f.write_str("an unclamped surface or target"),
            Self::NoNormal => f.write_str("the mirror plane's normal has no length"),
            Self::TargetEdgeDegenerate => f.write_str("the target's boundary has no length"),
            Self::TargetNoTangentPlane { at } => {
                write!(f, "the target has no tangent plane at the station {at}")
            }
            Self::SurfaceNoTangentPlane { at } => {
                write!(f, "the surface has no tangent plane at the station {at}")
            }
            Self::NotOneSide => {
                f.write_str("the boundary does not leave the mirror plane to one side")
            }
            Self::TooFewRows { rows, needed } => write!(
                f,
                "the surface reached {rows} rows across the boundary, {needed} needed"
            ),
            Self::Surface(_) => f.write_str("a refinement or evaluation of the surface failed"),
            Self::Fit(_) => f.write_str("an interpolation of the stations failed"),
            Self::Defect { why } => write!(f, "internal defect: {why}"),
        }
    }
}

impl std::error::Error for MatchError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            Self::Fit(e) => Some(e),
            _ => None,
        }
    }
}

impl From<NurbsSurfaceError> for MatchError {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Surface(e)
    }
}

impl From<FitError> for MatchError {
    fn from(e: FitError) -> Self {
        Self::Fit(e)
    }
}

type Result<T> = core::result::Result<T, MatchError>;

type Rows = Vec<Vec<Vec3>>;

/// `surface` with the control rows next to its boundary `side` moved so it meets boundary
/// `target_side` of `target` at `order`, at most `how.rows` rows moving, the change spread by
/// `how.blend`; refined first where its knots cannot carry the target. See the module notes.
///
/// # Errors
///
/// [`MatchError`]: the rows and blend asked, a rational or unclamped surface or target, a
/// target degenerate at a station, a boundary of no length, and the refinement's, the
/// evaluations' and the interpolation's own refusals.
pub fn match_boundary(
    surface: &NurbsSurface<3>,
    side: Boundary,
    target: &NurbsSurface<3>,
    target_side: Boundary,
    order: MatchOrder,
    how: MatchRows,
) -> Result<Matched> {
    let k = order.order();
    check_how(how, k + 1)?;
    if surface.is_rational() || target.is_rational() {
        return Err(MatchError::Rational);
    }
    if !clamped(surface) || !clamped(target) {
        return Err(MatchError::Unclamped);
    }
    let turned = surface.turned(side);
    let edge = TargetEdge::of(target, target_side)?;
    let reversed = edge.reversed_against(&turned)?;
    let mut s = refine(turned, &edge, reversed, k, how.rows)?;
    let stations = stations(&s, &edge, reversed)?;
    let before = measure(&s, &stations)?;

    let p = s.degree(ParamAxis::U);
    let u = s.knots(ParamAxis::U).to_vec();
    let v_knots = s.knot_vector(ParamAxis::V).clone();
    let u0 = first(&u)?;
    let params: Vec<f64> = stations.iter().map(|st| st.g).collect();
    let old: Rows = (0..how.rows).map(|i| row(&s, i)).collect::<Result<_>>()?;
    let mut new = old.clone();

    // G0: the boundary row through the target's points
    let points: Vec<Vec3> = stations.iter().map(|st| st.point).collect();
    let row0 = interp(&points, &params, &v_knots)?;
    set_row(&mut new, &old, 0, row0)?;

    // G1: the row behind it so the boundary leaves into the target's tangent plane
    if k >= 1 {
        let c1 = p as f64 / span(&u, p + 1, 1)?;
        let across = stations
            .iter()
            .map(|st| -> Result<Vec3> {
                let d = jet(&s, [u0, st.g])?;
                let su = part(&d, 1, 0)?;
                Ok((su - st.normal * su.dot(st.normal)) * (1.0 / c1))
            })
            .collect::<Result<Vec<Vec3>>>()?;
        let lean = interp(&across, &params, &v_knots)?;
        let row1 = zip_with(row_of(&new, 0)?, &lean, |a, b| a + b)?;
        set_row(&mut new, &old, 1, row1)?;
    } else {
        spread(&mut new, &old, 1, how)?;
    }

    // G2: the third row's displacement is normal at each station; the vector `beta_i n_i`
    // is interpolated (scalars times `n_j` after the solve would put `n_i . n_j` into the
    // curvature condition).
    if k >= 2 {
        carry_into(&mut new, &old, 2)?;
        let trial = with_rows(&s, &new)?;
        let c2 = (p * (p - 1)) as f64 / (span(&u, p + 1, 2)? * span(&u, p + 2, 2)?);
        let lift = stations
            .iter()
            .map(|st| -> Result<Vec3> {
                let d = jet(&trial, [u0, st.g])?;
                let (su, suu) = (part(&d, 1, 0)?, part(&d, 2, 0)?);
                let want = st.normal_curvature(su)? * su.length_squared();
                Ok(st.normal * ((want - suu.dot(st.normal)) / c2))
            })
            .collect::<Result<Vec<Vec3>>>()?;
        let lift = interp(&lift, &params, &v_knots)?;
        let row2 = zip_with(row_of(&new, 2)?, &lift, |a, b| a + b)?;
        set_row(&mut new, &old, 2, row2)?;
    } else {
        spread(&mut new, &old, 2, how)?;
    }

    s = with_rows(&s, &new)?;
    let after = measure(&s, &stations)?;
    Ok(Matched {
        surface: s.unturned(side),
        before,
        after,
        moved: moved(&old, &new),
        basis: Basis::Sampled {
            owed: Owed::MatchSeam,
        },
    })
}

/// `surface` with the control rows next to its boundary `side` moved so it meets its own
/// mirror image in the plane through `origin` with normal `normal` at `order`, at most
/// `how.rows` rows moving, the change spread by `how.blend`. The module's turning and
/// refinement across the boundary apply; the rows are set column by column, so the seam holds
/// all along the boundary:
/// - G0: the boundary row put on the plane (each control point moved along the normal);
/// - G1: the next row put square to the plane behind it (each control point at its column's
///   boundary point plus its old offset along the normal);
/// - G2: as G1: a surface whose derivative across the boundary is square to the mirror plane
///   is curvature continuous with its mirror there.
///
/// The seam with the mirror is measured at the stations, before and after: the gap is the
/// boundary's distance from the plane, the angle the one between the surface's normal and its
/// mirror's, the curvature the jump of the normal curvature across.
///
/// # Errors
///
/// [`MatchError`]: a normal of no length, a boundary that does not leave the plane to one
/// side, the rows and blend asked (at least 1 row for G0, 2 otherwise), a rational or
/// unclamped surface; the refinement's and the evaluations' refusals.
pub fn match_plane(
    surface: &NurbsSurface<3>,
    side: Boundary,
    origin: [f64; 3],
    normal: [f64; 3],
    order: MatchOrder,
    how: MatchRows,
) -> Result<Matched> {
    let k = order.order().min(1);
    check_how(how, k + 1)?;
    if surface.is_rational() {
        return Err(MatchError::Rational);
    }
    if !clamped(surface) {
        return Err(MatchError::Unclamped);
    }
    let n: Vec3 = Vec3::from_array(normal)
        .normalized()
        .ok_or(MatchError::NoNormal)?
        .into();
    let origin = Vec3::from_array(origin);
    let mut s = halve_across(raise_across(surface.turned(side), k)?, how.rows)?;
    let plane = Mirror { origin, normal: n };
    let before = plane.measure(&s)?;

    let old: Rows = (0..how.rows).map(|i| row(&s, i)).collect::<Result<_>>()?;
    let mut new = old.clone();
    // G0: each boundary control point onto the plane, along the normal
    let row0: Vec<Vec3> = row_of(&old, 0)?
        .iter()
        .map(|p| *p - n * n.dot(*p - origin))
        .collect();
    set_row(&mut new, &old, 0, row0)?;
    if k >= 1 {
        // G1: each next control point square to the plane behind its boundary point, at its
        // old offset along the normal; the offsets leave the plane to one side
        let offsets = zip_with(row_of(&old, 1)?, row_of(&old, 0)?, |a, b| a - b)?;
        let along: Vec<f64> = offsets.iter().map(|d| n.dot(*d)).collect();
        let reach = offsets.iter().map(|d| d.length()).fold(0.0, f64::max);
        let leaves = |d: f64| d.abs() > EFF_ZERO * (1.0 + reach);
        let one_side = along.iter().all(|&d| leaves(d) && d > 0.0)
            || along.iter().all(|&d| leaves(d) && d < 0.0);
        if !one_side {
            return Err(MatchError::NotOneSide);
        }
        let row1: Vec<Vec3> = row_of(&new, 0)?
            .iter()
            .zip(&along)
            .map(|(p, d)| *p + n * *d)
            .collect();
        set_row(&mut new, &old, 1, row1)?;
        spread(&mut new, &old, 2, how)?;
    } else {
        spread(&mut new, &old, 1, how)?;
    }

    s = with_rows(&s, &new)?;
    let after = plane.measure(&s)?;
    Ok(Matched {
        surface: s.unturned(side),
        before,
        after,
        moved: moved(&old, &new),
        basis: Basis::Measured,
    })
}

/// The rows and blend asked are 1 to 3 rows, at least `needed`, and a blend in 0..=1.
fn check_how(how: MatchRows, needed: usize) -> Result<()> {
    if !(1..=3).contains(&how.rows) || how.rows < needed {
        return Err(MatchError::Rows {
            rows: how.rows,
            needed,
        });
    }
    if !(how.blend.is_finite() && (0.0..=1.0).contains(&how.blend)) {
        return Err(MatchError::Blend { blend: how.blend });
    }
    Ok(())
}

/// The largest move of a control point of each of the first three rows.
fn moved(old: &Rows, new: &Rows) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (m, (a, b)) in out.iter_mut().zip(old.iter().zip(new)) {
        *m = a
            .iter()
            .zip(b)
            .map(|(x, y)| (*y - *x).length())
            .fold(0.0, f64::max);
    }
    out
}

/// A mirror plane: a point on it and its unit normal.
struct Mirror {
    origin: Vec3,
    normal: Vec3,
}

impl Mirror {
    /// `v` reflected in the plane (a direction: the plane's point does not enter).
    fn reflect(&self, v: Vec3) -> Vec3 {
        v - self.normal * (2.0 * self.normal.dot(v))
    }

    /// The seam between `s`'s boundary (turned) and its mirror image, at the boundary's
    /// Greville abscissae.
    fn measure(&self, s: &NurbsSurface<3>) -> Result<SeamBounds> {
        let u0 = s.domain().x_interval().min();
        let mut out = SeamBounds::default();
        for g in greville(s.knot_vector(ParamAxis::V)) {
            let d = jet(s, [u0, g])?;
            let (p, su, sv, suu) = (
                part(&d, 0, 0)?,
                part(&d, 1, 0)?,
                part(&d, 0, 1)?,
                part(&d, 2, 0)?,
            );
            out.gap = out.gap.max(self.normal.dot(p - self.origin).abs());
            let n: Vec3 = su
                .cross(sv)
                .normalized()
                .ok_or(MatchError::SurfaceNoTangentPlane { at: g })?
                .into();
            // the mirror's normal there, turned to face as the surface's does (normals are lines)
            let mut m = self.reflect(n);
            if m.dot(n) < 0.0 {
                m = -m;
            }
            out.angle = out.angle.max(atan2(n.cross(m).length(), n.dot(m)));
            // across the seam the mirror's second derivative is the reflected one
            let len2 = su.length_squared();
            if len2 > EFF_ZERO {
                let jump = (suu.dot(n) - self.reflect(suu).dot(m)) / len2;
                out.curvature = out.curvature.max(jump.abs());
            }
        }
        Ok(out)
    }
}

/// Whether both knot vectors are clamped.
fn clamped(s: &NurbsSurface<3>) -> bool {
    s.knot_vector(ParamAxis::U).is_clamped() && s.knot_vector(ParamAxis::V).is_clamped()
}

// ---- the target's boundary --------------------------------------------------------------------

/// A boundary of the target: the surface, which side, its parameter range along the boundary
/// and the fixed parameter across it.
struct TargetEdge<'a> {
    surface: &'a NurbsSurface<3>,
    side: Boundary,
    along: [f64; 2],
    fixed: f64,
}

/// What the target is at a station.
#[derive(Clone, Copy, Debug)]
struct Station {
    /// The station's parameter along the surface's boundary.
    g: f64,
    /// The target's boundary point.
    point: Vec3,
    /// The target's unit normal.
    normal: Vec3,
    /// The target's first and second partials: `T_u`, `T_v`, `T_uu`, `T_uv`, `T_vv`.
    partials: [Vec3; 5],
}

impl Station {
    /// The target's normal curvature in the tangent direction `w` (its second fundamental form
    /// over its first); `w` is taken in the tangent plane.
    fn normal_curvature(&self, w: Vec3) -> Result<f64> {
        let [ts, tt, tss, tst, ttt] = self.partials;
        let refuse = MatchError::TargetNoTangentPlane { at: self.g };
        let (e, f, g) = (ts.dot(ts), ts.dot(tt), tt.dot(tt));
        let det = e * g - f * f;
        if det.is_nan() || det <= EFF_ZERO {
            return Err(refuse);
        }
        let (wa, wb) = (w.dot(ts), w.dot(tt));
        let a = (g * wa - f * wb) / det;
        let b = (e * wb - f * wa) / det;
        let first = e * a * a + 2.0 * f * a * b + g * b * b;
        if first.is_nan() || first <= EFF_ZERO {
            return Err(refuse);
        }
        let n = self.normal;
        let second = tss.dot(n) * a * a + 2.0 * tst.dot(n) * a * b + ttt.dot(n) * b * b;
        Ok(second / first)
    }
}

impl<'a> TargetEdge<'a> {
    fn of(surface: &'a NurbsSurface<3>, side: Boundary) -> Result<Self> {
        let d = surface.domain();
        let (ux, vy) = (d.x_interval(), d.y_interval());
        let (along, fixed) = match side {
            Boundary::UMin => ([vy.min(), vy.max()], ux.min()),
            Boundary::UMax => ([vy.min(), vy.max()], ux.max()),
            Boundary::VMin => ([ux.min(), ux.max()], vy.min()),
            Boundary::VMax => ([ux.min(), ux.max()], vy.max()),
        };
        if along[1].is_nan() || along[1] <= along[0] {
            return Err(MatchError::TargetEdgeDegenerate);
        }
        Ok(Self {
            surface,
            side,
            along,
            fixed,
        })
    }

    /// The target's `[u, v]` at parameter `t` along the boundary.
    fn uv(&self, t: f64) -> [f64; 2] {
        match self.side {
            Boundary::UMin | Boundary::UMax => [self.fixed, t],
            Boundary::VMin | Boundary::VMax => [t, self.fixed],
        }
    }

    /// The target's degree and knots along the boundary.
    fn along_knots(&self) -> &KnotVector {
        self.surface.knot_vector(self.side.along())
    }

    /// The target at parameter `t` along the boundary, for the station `g`.
    fn at(&self, t: f64, g: f64) -> Result<Station> {
        let d = jet(self.surface, self.uv(t))?;
        let (tu, tv) = (part(&d, 1, 0)?, part(&d, 0, 1)?);
        let normal: Vec3 = tu
            .cross(tv)
            .normalized()
            .ok_or(MatchError::TargetNoTangentPlane { at: g })?
            .into();
        Ok(Station {
            g,
            point: part(&d, 0, 0)?,
            normal,
            partials: [tu, tv, part(&d, 2, 0)?, part(&d, 1, 1)?, part(&d, 0, 2)?],
        })
    }

    /// Whether the boundary of `s` (turned: `u = u_min`) runs against the target's: its start
    /// and end nearer the target's end and start than its start and end.
    fn reversed_against(&self, s: &NurbsSurface<3>) -> Result<bool> {
        let d = s.domain();
        let (u0, vy) = (d.x_interval().min(), d.y_interval());
        let (s0, s1) = (point(s, [u0, vy.min()])?, point(s, [u0, vy.max()])?);
        let t0 = point(self.surface, self.uv(self.along[0]))?;
        let t1 = point(self.surface, self.uv(self.along[1]))?;
        Ok((s0 - t1).length() + (s1 - t0).length() < (s0 - t0).length() + (s1 - t1).length())
    }

    /// The target's parameter for the surface's parameter `g` in `[lo, hi]` along its
    /// boundary.
    fn mapped(&self, g: f64, lo: f64, hi: f64, reversed: bool) -> f64 {
        let f = (g - lo) / (hi - lo);
        let f = if reversed { 1.0 - f } else { f };
        self.along[0] + f * (self.along[1] - self.along[0])
    }

    /// The surface's parameter in `[lo, hi]` for the target's `t` (the inverse of
    /// [`Self::mapped`]).
    fn unmapped(&self, t: f64, lo: f64, hi: f64, reversed: bool) -> f64 {
        let f = (t - self.along[0]) / (self.along[1] - self.along[0]);
        let f = if reversed { 1.0 - f } else { f };
        lo + f * (hi - lo)
    }
}

/// The partials of `s` to total order 2 at `uv`, on the pieces after each parameter (at the
/// domain's ends both sides take the end piece).
fn jet(s: &NurbsSurface<3>, uv: [f64; 2]) -> Result<SurfaceJet<[f64; 3], 2>> {
    Ok(s.jet::<2>(uv, [Approach::Above; 2])?)
}

/// `S^(i,j)` of a jet.
fn part(d: &SurfaceJet<[f64; 3], 2>, i: usize, j: usize) -> Result<Vec3> {
    d.get(i, j).map(Vec3::from_array).ok_or(MatchError::Defect {
        why: "a partial the jet holds is missing",
    })
}

/// The point of `s` at `uv`.
fn point(s: &NurbsSurface<3>, uv: [f64; 2]) -> Result<Vec3> {
    Ok(Vec3::from_array(s.point(uv, [Approach::Above; 2])?))
}

// ---- refinement and stations ------------------------------------------------------------------

/// `s` (turned) raised and refined so it can carry the target at order `k` with `rows` rows.
fn refine(
    s: NurbsSurface<3>,
    edge: &TargetEdge<'_>,
    reversed: bool,
    k: usize,
    rows: usize,
) -> Result<NurbsSurface<3>> {
    // across: degree at least k + 1
    let mut s = raise_across(s, k)?;
    let q = s.degree(ParamAxis::V);
    // along: the target's degree, and its inner knots where the surface has none
    let tk = edge.along_knots();
    let tq = tk.degree();
    if tq > q && tq - q <= MAX_ALONG_ELEVATION {
        s = s.elevate(ParamAxis::V, tq - q)?;
    }
    let (lo, hi) = s.knot_vector(ParamAxis::V).ends();
    let tol = EFF_ZERO * (1.0 + (hi - lo).abs());
    let mut add: Vec<f64> = Vec::new();
    for &t in tk.knots() {
        if !(t > edge.along[0] && t < edge.along[1]) {
            continue;
        }
        let g = edge.unmapped(t, lo, hi, reversed);
        let present = s
            .knots(ParamAxis::V)
            .iter()
            .chain(&add)
            .any(|x| (x - g).abs() <= tol);
        if !present && g > lo + tol && g < hi - tol && add.len() < MAX_INSERTED {
            add.push(g);
        }
    }
    add.sort_by(f64::total_cmp);
    for g in add {
        s = s.insert_knot(ParamAxis::V, g, 1)?;
    }
    halve_across(s, rows)
}

/// `s` (turned) raised across its boundary to degree at least `k + 1`.
fn raise_across(s: NurbsSurface<3>, k: usize) -> Result<NurbsSurface<3>> {
    let p = s.degree(ParamAxis::U);
    if p < k + 1 {
        Ok(s.elevate(ParamAxis::U, k + 1 - p)?)
    } else {
        Ok(s)
    }
}

/// `s` (turned) with the first span across its boundary halved until the net has at least
/// `rows + 2` rows, so the rows that move leave the far side's two where they were.
fn halve_across(mut s: NurbsSurface<3>, rows: usize) -> Result<NurbsSurface<3>> {
    let needed = rows + 2;
    for _ in 0..MAX_HALVINGS {
        if s.points().nrows() >= needed {
            break;
        }
        let p = s.degree(ParamAxis::U);
        let u = s.knots(ParamAxis::U);
        let (Some(&a), Some(&b)) = (u.get(p), u.get(p + 1)) else {
            return Err(MatchError::Defect {
                why: "a knot vector shorter than its degree",
            });
        };
        s = s.insert_knot(ParamAxis::U, a.midpoint(b), 1)?;
    }
    let got = s.points().nrows();
    if got < needed {
        return Err(MatchError::TooFewRows { rows: got, needed });
    }
    Ok(s)
}

/// The Greville abscissae of a clamped knot vector, its domain's ends exactly at the first
/// and last (the mean of `p` equal end knots can round off them).
fn greville(kv: &KnotVector) -> Vec<f64> {
    let q = kv.degree();
    let knots = kv.knots();
    let n = kv.point_count();
    let (lo, hi) = kv.ends();
    (0..n)
        .map(|j| {
            if j == 0 {
                lo
            } else if j + 1 == n {
                hi
            } else {
                knots.iter().skip(j + 1).take(q).sum::<f64>() / q as f64
            }
        })
        .collect()
}

/// One station per column of the boundary of `s` (turned), at its Greville abscissa.
fn stations(s: &NurbsSurface<3>, edge: &TargetEdge<'_>, reversed: bool) -> Result<Vec<Station>> {
    let (lo, hi) = s.knot_vector(ParamAxis::V).ends();
    let out = greville(s.knot_vector(ParamAxis::V))
        .into_iter()
        .map(|g| edge.at(edge.mapped(g, lo, hi, reversed), g))
        .collect::<Result<Vec<_>>>()?;
    let first = out.first().map(|st| st.point).ok_or(MatchError::Defect {
        why: "a boundary without stations",
    })?;
    let reach = out
        .iter()
        .map(|st| (st.point - first).length())
        .fold(0.0, f64::max);
    if reach.is_nan() || reach <= EFF_ZERO {
        return Err(MatchError::TargetEdgeDegenerate);
    }
    Ok(out)
}

/// The seam between `s`'s boundary (turned) and the target at the stations.
fn measure(s: &NurbsSurface<3>, stations: &[Station]) -> Result<SeamBounds> {
    let u0 = s.domain().x_interval().min();
    let mut out = SeamBounds::default();
    for st in stations {
        let d = jet(s, [u0, st.g])?;
        let (p, su, sv, suu) = (
            part(&d, 0, 0)?,
            part(&d, 1, 0)?,
            part(&d, 0, 1)?,
            part(&d, 2, 0)?,
        );
        out.gap = out.gap.max((p - st.point).length());
        let mut n: Vec3 = su
            .cross(sv)
            .normalized()
            .ok_or(MatchError::SurfaceNoTangentPlane { at: st.g })?
            .into();
        if n.dot(st.normal) < 0.0 {
            n = -n;
        }
        // atan2 of the cross and the dot: exact near 0, where acos of a dot loses half the digits
        let angle = atan2(n.cross(st.normal).length(), n.dot(st.normal));
        out.angle = out.angle.max(angle);
        let len2 = su.length_squared();
        if len2 > EFF_ZERO {
            let ks = suu.dot(n) / len2;
            let kt = st.normal_curvature(su)?;
            out.curvature = out.curvature.max((ks - kt).abs());
        }
    }
    Ok(out)
}

// ---- rows ------------------------------------------------------------------------------------

/// Row `i` of `s`'s net as points.
fn row(s: &NurbsSurface<3>, i: usize) -> Result<Vec<Vec3>> {
    Ok(s.points()
        .row(i)
        .ok_or(MatchError::Defect {
            why: "a row past the net",
        })?
        .iter()
        .map(|p| Vec3::from_array(*p))
        .collect())
}

fn row_of(rows: &[Vec<Vec3>], i: usize) -> Result<&Vec<Vec3>> {
    rows.get(i).ok_or(MatchError::Defect {
        why: "a row past the net",
    })
}

/// `f(a[j], b[j])` over two rows of one length.
fn zip_with(a: &[Vec3], b: &[Vec3], f: impl Fn(Vec3, Vec3) -> Vec3) -> Result<Vec<Vec3>> {
    if a.len() != b.len() {
        return Err(MatchError::Defect {
            why: "rows of different lengths",
        });
    }
    Ok(a.iter().zip(b).map(|(x, y)| f(*x, *y)).collect())
}

/// Row `i` of `new` set to `to`.
fn set_row(new: &mut [Vec<Vec3>], old: &[Vec<Vec3>], i: usize, to: Vec<Vec3>) -> Result<()> {
    if row_of(old, i)?.len() != to.len() {
        return Err(MatchError::Defect {
            why: "a solved row of another length",
        });
    }
    let slot = new.get_mut(i).ok_or(MatchError::Defect {
        why: "a row past the net",
    })?;
    *slot = to;
    Ok(())
}

/// Row `i` of `new` (when it moves) moved as row `i - 1` moved, before its own solve.
fn carry_into(new: &mut [Vec<Vec3>], old: &[Vec<Vec3>], i: usize) -> Result<()> {
    let Some(prev) = i.checked_sub(1) else {
        return Ok(());
    };
    if i >= new.len() {
        return Ok(());
    }
    let shift = zip_with(row_of(new, prev)?, row_of(old, prev)?, |a, b| a - b)?;
    let carried = zip_with(row_of(old, i)?, &shift, |a, b| a + b)?;
    set_row(new, old, i, carried)
}

/// Row `from` and the rows after it that move, each moved by `how.blend` times the move of the
/// row before it.
fn spread(new: &mut [Vec<Vec3>], old: &[Vec<Vec3>], from: usize, how: MatchRows) -> Result<()> {
    for i in from.max(1)..new.len() {
        let shift = zip_with(row_of(new, i - 1)?, row_of(old, i - 1)?, |a, b| {
            (a - b) * how.blend
        })?;
        let moved = zip_with(row_of(old, i)?, &shift, |a, b| a + b)?;
        set_row(new, old, i, moved)?;
    }
    Ok(())
}

/// `s` with its first rows replaced by `rows` ([`NurbsSurface::with_points`]).
fn with_rows(s: &NurbsSurface<3>, rows: &[Vec<Vec3>]) -> Result<NurbsSurface<3>> {
    let mut net = s.points().clone();
    for (i, r) in rows.iter().enumerate() {
        let slot = net.row_mut(i).ok_or(MatchError::Defect {
            why: "a row past the net",
        })?;
        for (dst, p) in slot.iter_mut().zip(r) {
            *dst = p.to_array();
        }
    }
    Ok(s.with_points(net)?)
}

/// The control points of the curve on `knots` through `values` at `params`.
fn interp(values: &[Vec3], params: &[f64], knots: &KnotVector) -> Result<Vec<Vec3>> {
    let data: Vec<[f64; 3]> = values.iter().map(|v| v.to_array()).collect();
    let c = interpolate_on(knots, &data, params, &End::Point, &End::Point)?;
    Ok(c.points().iter().map(|p| Vec3::from_array(*p)).collect())
}

/// The first knot of `u`.
fn first(u: &[f64]) -> Result<f64> {
    u.first().copied().ok_or(MatchError::Defect {
        why: "an empty knot vector",
    })
}

/// `u[i] - u[j]`, refused when not positive.
fn span(u: &[f64], i: usize, j: usize) -> Result<f64> {
    let (Some(a), Some(b)) = (u.get(i), u.get(j)) else {
        return Err(MatchError::Defect {
            why: "a knot past the vector",
        });
    };
    let d = a - b;
    if d > 0.0 {
        Ok(d)
    } else {
        Err(MatchError::Defect {
            why: "an empty first span across the boundary",
        })
    }
}

#[cfg(test)]
mod tests;
