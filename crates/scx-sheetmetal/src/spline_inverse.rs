// Written for solidcorex. Apache-2.0.
//! The certified inverse of a development (ported from the pin's `develop/inverse.rs`): the
//! surface point a flat point folds back to.
//!
//! The development `f` of the neutral surface is a local isometry. A flat point `p` within
//! `rho` of `f(X)` lifts through `f` as the straight flat segment from `f(X)` to `p` does: a path
//! of the surface from `X` of the same length, while its parameter length stays within the box
//! in which the least stretch `s` of the neutral surface is enclosed (do Carmo §5-6, path
//! lifting). The box has half width `2 rho / s0`, so the lift stays in it and a preimage exists
//! within `rho` on the surface and `rho / s` in parameters (Rump 2010).
//!
//! The preimage is proved to exist within `bound` of the flat point and reached within `reach`
//! of the guess in parameters. It is not proved to be the only preimage in its box: the
//! development is a path integral, so its Jacobian is not enclosed over a box, and a caller that
//! needs uniqueness adds that check inside one cell.
//!
//! | pin (`develop/inverse.rs`) | here |
//! |---|---|
//! | `preimage(k, &Flat, depth, &Stand, Point2, near, target) -> Result<Preimage>` | [`preimage`]`(&SplineFlat, depth, &Stand, Point2, near, target) -> Result<Preimage, InverseRefusal>` |
//! | `refuse(Unproved, t)` (shared with the walk) | [`InverseRefusal::Unproved`] here, the walk's own [`WalkRefusal::Unproved`] there |
//! | `inside` (`NotSpline` without knots) | `inside` over the knot vectors' ends: a `NurbsSurface` always has them |
//! | `radius`, `mid3`, `unit3`, `step`, `verify` | the same |
//! | `k.check_cancelled` per step | none: at most [`INVERSE_STEPS`] steps, and this layer has no context to cancel |
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §3-3 (the
//! Weingarten equations), §5-6 (covering maps, path lifting); S. M. Rump, "Verification
//! methods: rigorous results using floating-point arithmetic", *Acta Numerica* 19 (2010); R. E.
//! Moore, *Interval Analysis* (1966), for the enclosures.
//!
//! No recursion. The Newton steps are at most [`INVERSE_STEPS`].

use core::fmt;

use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{NurbsSurfaceError, ParamAxis};

use crate::spline_flat::SplineFlat;
use crate::spline_patch::{Unproved, patch, tangents};
use crate::spline_walk::{Carry, Join, Stand, WalkRefusal, carry, radius};

/// The share of the target the carried stand may widen by. The other half is left for the
/// residual the step proves within the target, so no proved bound exceeds `target`.
const STAND_SHARE: f64 = 0.5;

/// The Newton steps taken at most (a root's enclosure runs a fixed count, 8).
pub const INVERSE_STEPS: usize = 8;

/// A flat point's preimage: the neutral surface's point at `uv` is within `bound` of a point
/// whose development is the flat point, and that point is within `reach` of `uv` in the
/// parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Preimage {
    /// The parameter point the preimage is found at.
    pub uv: [f64; 2],
    /// The proved distance on the neutral surface from the preimage's development to the flat
    /// point.
    pub bound: f64,
    /// The proved distance in parameters between `uv` and the preimage's parameters.
    pub reach: f64,
}

/// Why a flat point has no certified preimage.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum InverseRefusal {
    /// A depth, point or guess is not finite, or the target not positive.
    NotFinite,
    /// No step brings the flat point within the target, or a guess or step leaves the knots
    /// (`bound` the last residual, infinite before the first).
    NoCertifiedInverse {
        /// The last residual's bound.
        bound: f64,
        /// The target.
        target: f64,
    },
    /// The lift reaches past its verification box.
    NoCertifiedReach {
        /// The reach proved in parameters.
        reach: f64,
        /// The box's half width.
        delta: f64,
    },
    /// A box or a step has no proved bounds at the parameter point `uv`.
    Unproved {
        /// Why.
        why: Unproved,
        /// The parameter point.
        uv: [f64; 2],
    },
    /// The anchor's carry to a guess is refused.
    Carry(WalkRefusal),
    /// The surface's enclosure over a box is refused (its weights not proved positive there).
    Enclosure(NurbsSurfaceError),
}

impl fmt::Display for InverseRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("an input of the inverse is not finite"),
            Self::NoCertifiedInverse { bound, target } => write!(
                f,
                "the flat point is within {bound} of the development, not the target {target}"
            ),
            Self::NoCertifiedReach { reach, delta } => write!(
                f,
                "the lift reaches {reach} in parameters, past its box's half width {delta}"
            ),
            Self::Unproved { why, uv: [u, v] } => {
                write!(f, "{why} at ({u}, {v})")
            }
            Self::Carry(e) => write!(f, "the anchor is not carried to the guess: {e}"),
            Self::Enclosure(e) => write!(f, "the surface is not enclosed over a box: {e}"),
        }
    }
}

impl core::error::Error for InverseRefusal {}

impl From<NurbsSurfaceError> for InverseRefusal {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Enclosure(e)
    }
}

const fn refuse(why: Unproved, uv: [f64; 2]) -> InverseRefusal {
    InverseRefusal::Unproved { why, uv }
}

/// Whether the parameter box `bx` (`[u range, v range]`) lies within the knot range of the
/// flat. A box past it is not a box of the face: nothing is clipped or clamped to fit it.
fn inside(flat: &SplineFlat<'_>, bx: [[f64; 2]; 2]) -> bool {
    let s = flat.surface();
    let (u0, u1) = s.knot_vector(ParamAxis::U).ends();
    let (v0, v1) = s.knot_vector(ParamAxis::V).ends();
    u0 <= bx[0][0] && bx[0][1] <= u1 && v0 <= bx[1][0] && bx[1][1] <= v1
}

fn mid3([x, y, z]: [Ivl; 3]) -> Vec3 {
    Vec3 {
        x: x.mid(),
        y: y.mid(),
        z: z.mid(),
    }
}

/// The unit vector of `v`; a zero vector is a vanishing rate, refused as singular.
fn unit3(v: Vec3, x: [f64; 2]) -> Result<Vec3, InverseRefusal> {
    let l = v.length();
    if l.is_nan() || l <= 0.0 {
        return Err(refuse(Unproved::Singular, x));
    }
    Ok(Vec3 {
        x: v.x / l,
        y: v.y / l,
        z: v.z / l,
    })
}

/// One Newton step in doubles: the flat residual of `p` from the carried stand, pulled back to
/// the parameters by the neutral partials (the least squares step of the metric's normal
/// equations).
fn step(
    flat: &SplineFlat<'_>,
    depth: f64,
    x: [f64; 2],
    p: Point2,
    s: &Stand,
) -> Result<[f64; 2], InverseRefusal> {
    let tg = tangents(flat, depth, x)?.map_err(|w| refuse(w, x))?;
    let m = [s.pose.point[0].mid(), s.pose.point[1].mid()];
    let dir = [s.pose.direction[0].mid(), s.pose.direction[1].mid()];
    let tau = unit3(mid3(s.frame.tangent), x)?;
    let nn = mid3(s.frame.normal);
    let r = [p.x - m[0], p.y - m[1]];
    let a = r[0] * dir[0] + r[1] * dir[1];
    let b = -r[0] * dir[1] + r[1] * dir[0];
    let w = nn.cross(tau);
    let g = Vec3 {
        x: a * tau.x + b * w.x,
        y: a * tau.y + b * w.y,
        z: a * tau.z + b * w.z,
    };
    let (du, dv) = (tg.du, tg.dv);
    let (duu, duv, dvv) = (du.dot(du), du.dot(dv), dv.dot(dv));
    let det = duu * dvv - duv * duv;
    if det.is_nan() || det <= 0.0 {
        return Err(refuse(Unproved::Singular, x));
    }
    let (bu, bv) = (du.dot(g), dv.dot(g));
    let xu = (dvv * bu - duv * bv) / det;
    let xv = (duu * bv - duv * bu) / det;
    Ok([x[0] + xu, x[1] + xv])
}

/// The preimage at `x`, proved from the development's residual `bound`: the box of half width
/// `2 bound / s0` about `x` holds the lift, so a preimage lies within `reach` of `x`. A point on
/// the domain's boundary is refused: its box leaves the knots.
fn verify(
    flat: &SplineFlat<'_>,
    depth: f64,
    x: [f64; 2],
    bound: f64,
    target: f64,
) -> Result<Preimage, InverseRefusal> {
    let s0 = patch(flat, depth, [Ivl::from(x[0]), Ivl::from(x[1])])?
        .map_err(|w| refuse(w, x))?
        .shrink;
    let delta = (Ivl::from(2.0) * Ivl::from(bound) / Ivl::from(s0)).hi;
    let width = Ivl::new(-delta, delta);
    let far = [Ivl::from(x[0]) + width, Ivl::from(x[1]) + width];
    if !inside(flat, [[far[0].lo, far[0].hi], [far[1].lo, far[1].hi]]) {
        return Err(InverseRefusal::NoCertifiedInverse { bound, target });
    }
    let sb = patch(flat, depth, far)?.map_err(|w| refuse(w, x))?.shrink;
    let reach = (Ivl::from(bound) / Ivl::from(sb)).hi;
    if reach.is_nan() || delta.is_nan() || reach > delta {
        return Err(InverseRefusal::NoCertifiedReach { reach, delta });
    }
    Ok(Preimage {
        uv: x,
        bound,
        reach,
    })
}

/// The preimage of `p` under the development pinned at `anchor` (a [`WalkedFace`]'s), sought
/// from `near`, with `bound <= target`. It proves that a preimage exists within `bound` of `p`
/// and within `reach` of `near` in parameters, on the sheet of `near`; it does not prove that
/// it is the only preimage in that box.
///
/// [`WalkedFace`]: crate::WalkedFace
///
/// # Errors
/// [`InverseRefusal::NotFinite`] for a non-finite input or a target not positive;
/// [`InverseRefusal::NoCertifiedInverse`] when no step brings the flat point within `target`;
/// [`InverseRefusal::NoCertifiedReach`] when the lift reaches past its box;
/// [`InverseRefusal::Unproved`] for a patch or step that is not proved;
/// [`InverseRefusal::Carry`] for the anchor's carry refused. Points on the domain's boundary
/// are refused: a `near`, a step or a verification box outside the knots is refused, nothing is
/// clipped or clamped to the knots.
pub fn preimage(
    flat: &SplineFlat<'_>,
    depth: f64,
    anchor: &Stand,
    p: Point2,
    near: [f64; 2],
    target: f64,
) -> Result<Preimage, InverseRefusal> {
    if !(depth.is_finite()
        && target > 0.0
        && p.x.is_finite()
        && p.y.is_finite()
        && near.iter().all(|v| v.is_finite()))
    {
        return Err(InverseRefusal::NotFinite);
    }
    if !inside(flat, [[near[0], near[0]], [near[1], near[1]]]) {
        return Err(InverseRefusal::NoCertifiedInverse {
            bound: f64::INFINITY,
            target,
        });
    }
    let mut x = near;
    let r0 = radius(&anchor.pose);
    let budget = STAND_SHARE * target - r0;
    if budget.is_nan() || budget <= 0.0 {
        return Err(InverseRefusal::NoCertifiedInverse { bound: r0, target });
    }
    let mut bound = f64::INFINITY;
    for _ in 0..INVERSE_STEPS {
        let s = carry(
            flat,
            depth,
            anchor,
            [x[0], x[1], 1.0],
            budget,
            Join::Connect { level: None },
        )
        .and_then(Carry::joined)
        .map_err(InverseRefusal::Carry)?
        .stand;
        let dx = Ivl::from((Ivl::from(p.x) - s.pose.point[0]).mag());
        let dy = Ivl::from((Ivl::from(p.y) - s.pose.point[1]).mag());
        bound = (dx * dx + dy * dy).sqrt().hi;
        if bound <= target {
            return verify(flat, depth, x, bound, target);
        }
        x = step(flat, depth, x, p, &s)?;
        if !inside(flat, [[x[0], x[0]], [x[1], x[1]]]) {
            return Err(InverseRefusal::NoCertifiedInverse { bound, target });
        }
    }
    Err(InverseRefusal::NoCertifiedInverse { bound, target })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spline_edge::Pose;
    use crate::spline_flat::certify_flat;
    use crate::spline_walk::walk_face;
    use crate::test_surfaces::{AL, double_cone_cover, right_cone};
    use core::f64::consts::{FRAC_1_SQRT_2, PI};
    use scx_num::certified::gamma;
    use scx_num::fmath::{atan2, cos, hypot, sin, tan};
    use scx_nurbs::{KnotVector, NurbsCurve};

    const TARGET: f64 = 1e-6;

    fn unit() -> [[f64; 2]; 2] {
        [[0.0, 1.0], [0.0, 1.0]]
    }

    fn line(a: [f64; 2], b: [f64; 2]) -> NurbsCurve<2> {
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(kv, vec![a, b], None).unwrap()
    }

    /// The angle of `right_cone()`'s parameter u.
    fn theta(u: f64) -> f64 {
        atan2(
            2.0 * u * (1.0 - u) * FRAC_1_SQRT_2 + u * u,
            (1.0 - u) * (1.0 - u) + 2.0 * u * (1.0 - u) * FRAC_1_SQRT_2,
        )
    }

    /// The anchor of the walk of the rectangle (0.1, 0.9) x (0.2, 0.8) at `depth`: the
    /// parameter point (0.1, 0.2), heading +x along the parallel.
    fn anchor_at(flat: &SplineFlat<'_>, depth: f64) -> Stand {
        let lp = vec![
            line([0.1, 0.2], [0.9, 0.2]),
            line([0.9, 0.2], [0.9, 0.8]),
            line([0.9, 0.8], [0.1, 0.8]),
            line([0.1, 0.8], [0.1, 0.2]),
        ];
        walk_face(flat, depth, &[lp], &Pose::at(Point2::ORIGIN, 0.0), TARGET)
            .unwrap()
            .anchor
    }

    /// The sector's point of the parameter point (u, v) of `right_cone()` at `depth`: the
    /// distance from the apex `(1 + 2 v tan AL) / sin AL + depth / tan AL` at the angle
    /// `-theta(u) sin AL` (the pin's test reads the cone's chart, which lays it so).
    fn sector(depth: f64, u: f64, v: f64) -> [f64; 2] {
        let rho = (1.0 + 2.0 * v * tan(AL)) / sin(AL) + depth / tan(AL);
        let phi = -theta(u) * sin(AL);
        [rho * cos(phi), rho * sin(phi)]
    }

    /// The closed-form flat point of the parameter point (u, v) at `depth`, in the anchor's flat
    /// frame: the sector's point, moved to the anchor and turned to its heading.
    fn flat_of(depth: f64, u: f64, v: f64) -> Point2 {
        let a = sector(depth, 0.1, 0.2);
        let q = sector(depth, u, v);
        let h_a = -theta(0.1) * sin(AL) - PI / 2.0;
        let (dx, dy) = (q[0] - a[0], q[1] - a[1]);
        let (s, co) = (sin(-h_a), cos(-h_a));
        Point2::new(co * dx - s * dy, s * dx + co * dy)
    }

    /// A flat point folds back to its parameters, within the proved bound and reach.
    #[test]
    fn a_flat_point_folds_back_to_its_parameters() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        for depth in [0.0, 0.25] {
            let anchor = anchor_at(&flat, depth);
            let p = flat_of(depth, 0.6, 0.7);
            let pre = preimage(&flat, depth, &anchor, p, [0.2, 0.3], TARGET).unwrap();
            assert!(pre.bound <= TARGET);
            assert!(pre.reach > 0.0);
            let d = hypot(pre.uv[0] - 0.6, pre.uv[1] - 0.7);
            assert!(d <= pre.reach + gamma(64) * 8.0, "{d} {}", pre.reach);
        }
    }

    /// The anchor folds back to itself, from a guess a rounding away from it.
    #[test]
    fn the_anchor_folds_back_to_itself() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let anchor = anchor_at(&flat, 0.0);
        for near in [[0.1, 0.2], [f64::from_bits(0.1_f64.to_bits() + 2), 0.2]] {
            let pre = preimage(&flat, 0.0, &anchor, Point2::ORIGIN, near, TARGET).unwrap();
            let d = hypot(pre.uv[0] - 0.1, pre.uv[1] - 0.2);
            assert!(d <= pre.reach + gamma(64));
            assert!(pre.bound <= TARGET);
        }
    }

    /// A point off the development has no certified inverse within the target.
    #[test]
    fn a_point_off_the_development_has_no_certified_inverse() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let anchor = anchor_at(&flat, 0.0);
        let far = Point2::new(100.0, 0.0);
        let err = preimage(&flat, 0.0, &anchor, far, [0.5, 0.5], TARGET).unwrap_err();
        let InverseRefusal::NoCertifiedInverse { bound, target } = err else {
            panic!("expected NoCertifiedInverse, got {err:?}");
        };
        assert!(bound > target);
        assert_eq!(target, TARGET);
    }

    /// Non-finite numbers and a target not positive are refused.
    #[test]
    fn bad_numbers_are_refused() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let anchor = anchor_at(&flat, 0.0);
        let o = Point2::ORIGIN;
        let nan = Point2::new(f64::NAN, 0.0);
        for (p, near, target) in [
            (nan, [0.5, 0.5], TARGET),
            (o, [f64::NAN, 0.5], TARGET),
            (o, [0.5, 0.5], 0.0),
        ] {
            assert_eq!(
                preimage(&flat, 0.0, &anchor, p, near, target),
                Err(InverseRefusal::NotFinite)
            );
        }
    }

    /// A flat point 5e-7 past the image of the edge u = 1 is refused: its verification box
    /// leaves the knots, so no preimage is proved on the face.
    #[test]
    fn a_flat_point_just_past_the_image_is_refused() {
        let s = right_cone();
        let flat = certify_flat(&s, unit()).unwrap();
        let anchor = anchor_at(&flat, 0.0);
        let on = flat_of(0.0, 1.0, 0.5);
        let further = flat_of(0.0, 1.0 + 1e-3, 0.5);
        let (dx, dy) = (further.x - on.x, further.y - on.y);
        let k = 5e-7 / hypot(dx, dy);
        let past = Point2::new(on.x + dx * k, on.y + dy * k);
        let err = preimage(&flat, 0.0, &anchor, past, [1.0, 0.5], TARGET).unwrap_err();
        assert!(
            matches!(err, InverseRefusal::NoCertifiedInverse { .. }),
            "{err:?}"
        );
    }

    /// A reach past the verification box's half width is refused with the reach and the half
    /// width in their own fields: the double cone's far box reaches 0.31 against a half width of
    /// 0.14.
    #[test]
    fn a_reach_past_its_box_is_refused_with_reach_and_half_width() {
        let s = double_cone_cover();
        let flat = certify_flat(&s, [[-1.0, 1.0], [-1.0, 1.0]]).unwrap();
        let err = verify(&flat, 0.0, [0.5, 0.5], 0.1, TARGET).unwrap_err();
        let InverseRefusal::NoCertifiedReach { reach, delta } = err else {
            panic!("expected NoCertifiedReach, got {err:?}");
        };
        assert!(reach > delta);
    }

    /// A refusal of a box or a step names the parameter point it was taken at.
    #[test]
    fn a_refusal_names_its_parameter_point() {
        assert_eq!(
            refuse(Unproved::Singular, [0.25, 0.75]),
            InverseRefusal::Unproved {
                why: Unproved::Singular,
                uv: [0.25, 0.75]
            }
        );
    }
}
