// Written for solidcorex. Apache-2.0.
//! The two ends of a screw wall's profile at the radius of a cylinder on the axis, for the forms
//! that read the profile's crossings inside its window ([`super::screw::quadratic_crossings`],
//! [`super::sampled`]).
//!
//! An end within [`Asked::clear`] of the radius is on it as far as the tolerance tells. Which way
//! the profile runs there says what it is:
//!
//! - **It heads for the radius and ends:** the wall reaches the cylinder at its edge, a helix
//!   there, though the distance never changes its sign. One that cannot be held within the
//!   tolerance [`super::screw::helices`] sends the general way. Farther off than
//!   [`Asked::told`] there is none, also nearer than [`Asked::clear`]: the profile is the
//!   definition's own and exact, and only its net may come nearer. (Such an end with nothing else
//!   near the radius goes the general way in the callers: caution, not another answer.) Where the
//!   roundings show a crossing close by too that runs the same way, the two are one.
//! - **It comes from the radius, or runs level:** followed inward it crosses close by, and that
//!   crossing is the helix. Without one it turns back within the tolerance: a touch, for the
//!   general way.
//! - **Both ends are one point** (a closed profile): it runs on through its seam, so there is one
//!   crossing by the seam, wherever that lies. Where it turns back at the seam it only touches.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};

use super::screw::{Asked, MIN_SINE, Root};
use super::screw_touch::Profile;

/// An end within [`Asked::clear`] of the radius: how far past the radius it stands, and the sine
/// of the profile's angle with the circle there, positive where its distance from the axis grows.
struct End {
    v: f64,
    from: Approach,
    at: Point3,
    off: f64,
    sine: f64,
}

impl End {
    /// Whether the profile heads for the radius as it leaves the window here, `outward` the sign
    /// of the parameter's way out.
    fn heads_out(&self, outward: f64) -> bool {
        self.off * self.sine * outward < 0.0
    }

    fn is(&self, r: &Root) -> bool {
        (r.v - self.v).abs() <= 1e-12 * (1.0 + self.v.abs())
    }

    fn root(&self) -> Crossing {
        let root = Root {
            v: self.v,
            at: self.at,
            side: self.from,
            touch: false,
            stray: 0.0,
        };
        (root, self.sine)
    }
}

/// A crossing of the radius, and a number with the sign of the distance's slope there.
pub(super) type Crossing = (Root, f64);

impl Profile<'_> {
    /// Whether the profile, which stands within [`Asked::clear`] of the radius at its point `p`
    /// with the sine `sine`, comes to it at `r` without leaving. A curve that slows down or
    /// speeds up evenly does so within twice the way it would take straight on at the steeper of
    /// the two ends. Where both are as good as level ([`MIN_SINE`]) that is not told.
    pub(super) fn leads(&self, (p, sine): (Point3, f64), r: &Root) -> bool {
        let there = [Approach::Above, Approach::Below].map(|from| self.sine(r.v, from));
        let steepest = there
            .iter()
            .flatten()
            .fold(sine.abs(), |m, s| m.max(s.abs()));
        steepest > MIN_SINE && r.at.distance(p) * steepest <= 2.0 * self.at.clear
    }
}

/// `roots`, the crossings of the radius by the profile `n` inside the window in order, and the
/// helices at the window's ends (module docs); and that slope at each end within
/// [`Asked::clear`] of the radius. `None` (the general way) for an end that touches the radius,
/// or meets it at a grazing angle ([`MIN_SINE`]).
pub(super) fn with_ends(
    n: &NurbsCurve<3>,
    at: &Asked,
    mut roots: Vec<Crossing>,
) -> Option<(Vec<Crossing>, [Option<f64>; 2])> {
    let profile = Profile { n, at };
    let read = |v: f64, from: Approach| -> Option<(Point3, Option<End>)> {
        let (p, off) = (profile.point(v, from)?, profile.off(v, from)?);
        if off.abs() > at.clear {
            return Some((p, None));
        }
        let end = End {
            v,
            from,
            at: p,
            off,
            sine: profile.sine(v, from)?,
        };
        Some((p, Some(end)))
    };
    let [lo, hi] = at.window;
    let (p_lo, first) = read(lo, Approach::Above)?;
    let (p_hi, last) = read(hi, Approach::Below)?;
    let slope = |end: &Option<End>| end.as_ref().map(|e| e.sine).filter(|s| s.abs() > MIN_SINE);
    let slopes = [slope(&first), slope(&last)];
    let leads = |end: &End, r: &Root| profile.leads((end.at, end.sine), r);
    if (first.is_some() || last.is_some()) && p_lo.distance(p_hi) <= at.clear {
        let ([Some(from), Some(to)], Some(first), Some(last)) = (slopes, first, last) else {
            return None;
        };
        let here = roots
            .iter()
            .filter(|(r, _)| leads(&first, r) || leads(&last, r))
            .count();
        let twice = roots.first().is_some_and(|(r, _)| first.is(r))
            && roots.last().is_some_and(|(r, _)| last.is(r));
        if !(from * to > 0.0) || !(here == 1 || here == 2 && twice) {
            return None;
        }
        if here == 2 {
            roots.pop();
        }
        return Some((roots, slopes));
    }
    // Whether the end is a helix of its own; `None` where it cannot be told.
    let own = |end: &End, slope: Option<f64>, outward: f64, next: Option<&Crossing>| {
        if next.is_some_and(|(r, _)| end.is(r)) {
            return slope.map(|_| false);
        }
        if slope.is_some() && end.heads_out(outward) {
            // Two crossings in a row run opposite ways. One close by that runs the same way is this
            // one: the roundings put it short of the end, and the end short of the radius.
            if next.is_some_and(|(r, way)| way * end.sine > 0.0 && leads(end, r)) {
                return Some(false);
            }
            return Some(end.off.abs() <= at.told);
        }
        next.is_some_and(|(r, _)| leads(end, r)).then_some(false)
    };
    if let Some(end) = first
        && own(&end, slopes[0], -1.0, roots.first())?
    {
        roots.insert(0, end.root());
    }
    if let Some(end) = last
        && own(&end, slopes[1], 1.0, roots.last())?
    {
        roots.push(end.root());
    }
    Some((roots, slopes))
}
