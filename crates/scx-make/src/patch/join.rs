// Written for solidcorex. Apache-2.0.
//! The tangency across an n-sided patch's inner side, proved by interval enclosures.

use core::cmp::Ordering;

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use super::{PatchError, Tangency};

/// The angle (radians) within which two faces' normals across an inner side are tangent:
/// the parallel angle, half a degree ([`scx_num::consts::PARALLEL_ANGLE_RAD`]).
pub const G1_ANGLE: f64 = scx_num::consts::PARALLEL_ANGLE_RAD;

/// How many times a piece of the side is halved before its enclosure is given up.
const MAX_DEPTH: u32 = 10;

/// The tangency across the side `this(0, t) = before(1 - t, 1)`, `t` in `[0, 1]`: the side
/// cut at both patches' knots, each piece's normals enclosed over it on both patches and
/// the angle between any two of them bounded; a piece whose bound is past [`G1_ANGLE`] is
/// halved, at most [`MAX_DEPTH`] times. Each piece is one unit of `budget` and polls
/// `stop`; the normals' angle at its middle is measured first, and one past [`G1_ANGLE`]
/// ends the search as [`Tangency::Unproven`].
pub(super) fn tangency(
    this: &NurbsSurface<3>,
    before: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Tangency, PatchError> {
    let mut cuts: Vec<f64> = vec![0.0, 1.0];
    cuts.extend(this.knots(ParamAxis::V).iter().copied());
    cuts.extend(before.knots(ParamAxis::U).iter().map(|&k| 1.0 - k));
    cuts.retain(|&t| (0.0..=1.0).contains(&t));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut pieces: Vec<(f64, f64, u32)> = cuts
        .windows(2)
        .rev()
        .filter_map(|w| match *w {
            [a, b] if a < b => Some((a, b, 0)),
            _ => None,
        })
        .collect();
    let (mut proved, mut sampled, mut open) = (0.0_f64, 0.0_f64, false);
    while let Some((a, b, depth)) = pieces.pop() {
        budget.charge(1).map_err(PatchError::Exhausted)?;
        if stop.is_set() {
            return Err(PatchError::Stopped);
        }
        let m = 0.5 * (a + b);
        let at = measured(this, before, m)?;
        sampled = sampled.max(at);
        if at > G1_ANGLE {
            return Ok(Tangency::Unproven { sampled });
        }
        match enclosed(this, before, a, b)? {
            Some(angle) if angle <= G1_ANGLE => proved = proved.max(angle),
            _ if depth < MAX_DEPTH && a < m && m < b => {
                pieces.push((m, b, depth + 1));
                pieces.push((a, m, depth + 1));
            }
            _ => open = true,
        }
    }
    Ok(if open {
        Tangency::Unproven { sampled }
    } else {
        Tangency::Within { angle: proved }
    })
}

/// The side of the parameter an evaluation at `t` reads: from inside the domain.
fn side(t: f64) -> Approach {
    if t >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The normal `S_u x S_v` at `uv`.
fn normal(s: &NurbsSurface<3>, uv: [f64; 2]) -> Result<Vec3, PatchError> {
    let j = s
        .jet::<1>(uv, [side(uv[0]), side(uv[1])])
        .map_err(PatchError::Surface)?;
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Err(super::defect("a first partial"));
    };
    Ok(Vec3::from_array(su).cross(Vec3::from_array(sv)))
}

/// The angle between the two normals at `t`.
fn measured(this: &NurbsSurface<3>, before: &NurbsSurface<3>, t: f64) -> Result<f64, PatchError> {
    let (p, q) = (normal(this, [0.0, t])?, normal(before, [1.0 - t, 1.0])?);
    Ok(scx_num::fmath::atan2(p.cross(q).length(), p.dot(q)))
}

/// The normal `S_u x S_v` enclosed over the box.
fn normal_over(s: &NurbsSurface<3>, uv: [Ivl; 2]) -> Result<Vec3<Ivl>, PatchError> {
    let j = s
        .partials_over::<1>(uv, 0, About::Middle)
        .map_err(PatchError::Surface)?;
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Err(super::defect("a first partial's enclosure"));
    };
    Ok(Vec3::from_array(su).cross(Vec3::from_array(sv)))
}

/// A bound of the angle between any normal of `this` over `u = 0, v in [a, b]` and any of
/// `before` over `u in [1 - b, 1 - a], v = 1`; `None` where the enclosures do not prove the
/// angle below a right angle.
fn enclosed(
    this: &NurbsSurface<3>,
    before: &NurbsSurface<3>,
    a: f64,
    b: f64,
) -> Result<Option<f64>, PatchError> {
    let one = Ivl::new(1.0, 1.0);
    let back = one - Ivl::new(a, b);
    let back = Ivl::new(back.lo.max(0.0), back.hi.min(1.0));
    let p = normal_over(this, [Ivl::new(0.0, 0.0), Ivl::new(a, b)])?;
    let q = normal_over(before, [back, one])?;
    if p.dot(q).lo.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return Ok(None);
    }
    // sin of the angle is |p x q| / (|p| |q|); the sine is well conditioned near 0 where
    // the cosine is not.
    let (cross, np, nq) = (p.cross(q).norm(), p.norm(), q.norm());
    let den = np * nq;
    if !(den.lo > 0.0 && cross.is_finite()) {
        return Ok(None);
    }
    let sine = (Ivl::new(cross.hi, cross.hi) / den).hi;
    if sine.partial_cmp(&1.0) != Some(Ordering::Less) {
        return Ok(None);
    }
    // asin to within a few ulps; widened past that.
    let angle = scx_num::fmath::asin(sine);
    Ok(Some(angle * (1.0 + 1e-12) + f64::MIN_POSITIVE))
}
