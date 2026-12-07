// Written for solidcorex. Apache-2.0.
//! Two parallel cylinders crossing at a small angle: the band within the tolerance about each
//! crossing is one coincident place (PF670, the coordinator's 12-06 ruling "walls within a
//! few zones", amended).
//!
//! Near a crossing at angle `theta` the walls part by `s sin theta` at a distance `s` from
//! it, so they stay within the tolerance `z` of each other over a band about `2 z / sin
//! theta` wide. Within it they are one surface by the kernel's resolution, and the crossing
//! line is a tie. Where the walls cross under stage 4's small-angle bar
//! ([`SMALL_ANGLE_SINE`]: the band at least `16 z` wide, its edges resolvable apart), the
//! answer is the band as a coincident piece and the two lines bounding it as curves
//! ([`Intersection::Mixed`], as an extrusion partly in a plane gives its crease directrix,
//! PF1075); no crossing is traced inside it. Above the bar the crossing stands, and so it
//! does wherever the exact route is proved to resolve: where the thinner crescent between
//! the crossings parts the walls by more than twice the tolerance, so a point off both walls
//! decides its material (the coordinator's 12-06 ruling on boolean28's slice 1).
//!
//! In `a`'s cross-section (centre `0`, radius `r_a`; `b`'s centre `c`, radius `r_b`) the
//! points of `a`'s wall whose gap to `b`'s is `+- z` are where `a`'s circle meets the
//! circles of radius `r_b +- z` about `c` (closed form, the radical line). Each band end is
//! then placed midway between that point `p` and its foot on `b`, `m = c + u (r_b +- z / 2)`
//! with `u` the unit from `c` to `p`: `m` is `z / 2` from `b`'s wall along its normal and at
//! most `z / 2` from `a`'s (it is `z / 2` from `p`, on `a`), and both distances are measured
//! and carried as the curve's `near` with their rounding. The coincident piece is the band
//! between the two ends' angles on each wall, by the heights both extents share, split at
//! each wall's own seam.

use std::f64::consts::{PI, TAU};

use scx_curve::Curve;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_surface::Surface;

use super::Contact::Transversal;
use super::clip::{Clip, FULL_TURN, Raw, Shape};
use super::coaxial::{Revolution, on_axis};
use super::overlap::{Map1, Span1, rectangles, spans};
use super::{IntersectionCurve, Overlap};

/// The largest sine of the angle two walls cross at for which the band about the crossing
/// is read as one place: `2 / OBLIQUE`, stage 4's small-angle bar (scx-boolean's
/// `faceface::OBLIQUE`, 16, about 7 degrees), the coordinator's amended PF670 ruling. The
/// band is then at least `16 z` wide.
pub(crate) const SMALL_ANGLE_SINE: f64 = 2.0 / 16.0;

/// What [`bands`] makes of the crossings: the band pieces and the curves bounding them,
/// and the crossings left plain (indices into the crossings given).
pub(super) struct Banded {
    pub(super) overlaps: Vec<Overlap>,
    pub(super) curves: Vec<IntersectionCurve>,
    pub(super) plain: Vec<usize>,
}

/// The cross-section's 2D cross product.
fn cross(a: Point2, b: Point2) -> f64 {
    a.x * b.y - a.y * b.x
}

/// `x` moved by whole turns into `(-pi, pi]`.
fn wrap(x: f64) -> f64 {
    let t = x.rem_euclid(TAU);
    if t > PI { t - TAU } else { t }
}

/// The point of the circle `(0, r)` on the circle `(c, big)` on `q`'s side of the line
/// through `0` and `c`; `None` when the circles do not cross.
fn meet(r: f64, c: Point2, big: f64, q: Point2) -> Option<Point2> {
    let d = c.to_vec().length();
    if d == 0.0 {
        return None;
    }
    let u = c.to_vec() / d;
    // r^2 - big^2 as a product: exact enough where the two are close.
    let x = 0.5 * (d + (r - big) * (r + big) / d);
    let h2 = (r - x) * (r + x);
    if h2.is_nan() || h2 < 0.0 {
        return None;
    }
    let w = Point2::new(-u.y, u.x).to_vec() * h2.sqrt();
    let base = Point2::ORIGIN + u * x;
    let side = cross(c, q).signum();
    let p = if cross(c, base + w).signum() == side {
        base + w
    } else {
        base - w
    };
    Some(p)
}

/// The pieces of the angle interval `[lo, hi]` (unwrapped) inside the extent's angles
/// `around`: one piece, two where it straddles a whole turn's seam, `None` where part of it
/// falls outside a partial extent (the band then stays the plain crossing).
fn in_turn(lo: f64, hi: f64, around: [f64; 2]) -> Option<Vec<[f64; 2]>> {
    let [a0, a1] = around;
    let k = ((lo - a0) / TAU).floor();
    let (l, h) = (lo - k * TAU, hi - k * TAU);
    if a1 - a0 >= FULL_TURN {
        let end = a0 + TAU;
        return Some(if h <= end {
            vec![[l, h]]
        } else {
            vec![[l, end], [a0, h - TAU]]
        });
    }
    (h <= a1).then(|| vec![[l, h]])
}

/// The rounding of the cross-section's closed forms (the band ends' and the parting's).
fn rounding_of(r1: f64, r2: f64, c: Point2) -> f64 {
    gamma(8) * (r1 + r2 + c.to_vec().length())
}

/// Whether the exact crossing route resolves the pair (the coordinator's 12-06 ruling on
/// boolean28's slice 1): it decides the material of the crescents between the crossings at
/// a point off both walls by more than the tolerance, so only where the thinner crescent
/// parts the walls by more than `2 tol` somewhere. Its widest parting is `|c| - |r_a - r_b|`
/// (the centres' offset less the radii's difference), less the tilt's reach `delta` along
/// the axes and the rounding. Where that is proved, every crossing stays plain and exact (as
/// on main, the #24064 screws and SolidCraft #1984); otherwise every point of the thinner
/// crescent is within the tolerance of a wall, and the band answers.
fn resolved(r1: f64, r2: f64, c: Point2, tol: f64, delta: f64) -> bool {
    let parting = c.to_vec().length() - (r1 - r2).abs() - delta - rounding_of(r1, r2, c);
    parting > 2.0 * tol
}

/// The two ends of the band about crossing `q` (module docs), each midway between `a`'s
/// point at gap `+- z` and its foot on `b`, with its distance off the walls; `None` where the
/// crossing stays plain: above the small-angle bar, or walls facing apart there (two
/// cylinders side by side, overlapping by a hair: the touching closed forms downstream take
/// them; PF670 scope: the band is for walls lying along each other, one inside the other).
fn ends(
    r1: f64,
    r2: f64,
    c: Point2,
    q: Point2,
    tol: f64,
    rounding: f64,
) -> Option<[(Point2, f64); 2]> {
    let na = q.to_vec() / r1;
    let nb = (q - c) / r2;
    let sine = (na.x * nb.y - na.y * nb.x).abs();
    let facing = na.x * nb.x + na.y * nb.y > 0.0;
    if sine > SMALL_ANGLE_SINE || !facing {
        return None;
    }
    let mut out = Vec::with_capacity(2);
    for s in [1.0, -1.0] {
        let p = meet(r1, c, r2 + s * tol, q)?;
        let u = (p - c).normalized()?;
        let m = c + *u * (r2 + 0.5 * s * tol);
        let near = (m.to_vec().length() - r1)
            .abs()
            .max(((m - c).length() - r2).abs())
            + rounding;
        out.push((m, near));
    }
    let [e0, e1] = out[..] else { return None };
    Some([e0, e1])
}

/// The band between ends `m0` and `m1` about the crossing `q`, in the angles `ang` gives,
/// unwrapped about the crossing's angle: `(lo, hi)`.
fn span(ang: &dyn Fn(Point2) -> f64, q: Point2, m0: Point2, m1: Point2) -> (f64, f64) {
    let aq = ang(q);
    let (x0, x1) = (aq + wrap(ang(m0) - aq), aq + wrap(ang(m1) - aq));
    (x0.min(x1), x0.max(x1))
}

/// Whether `p`, a point of `a`'s cross-section (in `a`'s axes) on both walls, lies in a band
/// [`bands`] makes of the same crossings: the pair is not [`resolved`], and `p`'s angle on
/// `a` is within the band about a crossing under the bar. An edge of either wall crossing the
/// other wall there meets it at no determined place: the walls are one surface over the band
/// (PF670 edge-level R2, the coordinator's 12-06 ruling for boolean48's slice 2).
pub(super) fn holds(
    (r1, r2): (f64, f64),
    c: Point2,
    crossings: &[Point2],
    tol: f64,
    delta: f64,
    p: Point2,
) -> bool {
    if resolved(r1, r2, c, tol, delta) {
        return false;
    }
    let rounding = rounding_of(r1, r2, c);
    let angle_a = |x: Point2| fmath::atan2(x.y, x.x);
    crossings.iter().any(|&q| {
        let Some([(m0, _), (m1, _)]) = ends(r1, r2, c, q, tol, rounding) else {
            return false;
        };
        let (lo, hi) = span(&angle_a, q, m0, m1);
        let aq = angle_a(q);
        let x = aq + wrap(angle_a(p) - aq);
        lo <= x && x <= hi
    })
}

/// The bands of two cylinders whose axes are parallel within the tolerance (`delta` the
/// tilt's reach), `crossings` the meeting points of their cross-sections (in `a`'s axes,
/// `c` `b`'s centre there): module docs. `None` where the heights both extents share are
/// undecided (every crossing then stays plain, as before).
pub(super) fn bands(
    (a, ra, r1): (&Surface, &Revolution, f64),
    (b, rb, r2): (&Surface, &Revolution, f64),
    c: Point2,
    crossings: &[Point2],
    clip: &Clip<'_>,
    tol: f64,
    delta: f64,
) -> Option<Banded> {
    let mut out = Banded {
        overlaps: Vec::new(),
        curves: Vec::new(),
        plain: Vec::new(),
    };
    let dir = rb.axes.z.dot(ra.axes.z).signum();
    let (h, _) = on_axis(&ra.axes, rb.axes.o);
    let height = Map1 {
        s: dir,
        shift: h,
        turns: false,
    };
    let mut vs: Option<Vec<Span1>> = None;
    let za = ra.axes.z;
    let angle_a = |p: Point2| fmath::atan2(p.y, p.x);
    let angle_b = |p: Point2| {
        let l = rb.axes.local(ra.axes.point([p.x, p.y, 0.0]));
        fmath::atan2(l[1], l[0])
    };
    // The exact route resolves the pair, or the band answers ([`resolved`]).
    let rounding = rounding_of(r1, r2, c);
    if resolved(r1, r2, c, tol, delta) {
        out.plain.extend(0..crossings.len());
        return Some(out);
    }
    for (i, &q) in crossings.iter().enumerate() {
        let Some([(m0, n0), (m1, n1)]) = ends(r1, r2, c, q, tol, rounding) else {
            out.plain.push(i);
            continue;
        };
        let span_of = |ang: &dyn Fn(Point2) -> f64| span(ang, q, m0, m1);
        let (lo, hi) = span_of(&angle_a);
        let Some(on_a) = in_turn(lo, hi, ra.around) else {
            out.plain.push(i);
            continue;
        };
        let (blo, bhi) = span_of(&angle_b);
        let Some(on_b) = in_turn(blo, bhi, rb.around) else {
            out.plain.push(i);
            continue;
        };
        if vs.is_none() {
            vs = Some(spans(ra.along, rb.along, height, tol, tol + delta)?);
        }
        let heights = vs.as_deref().unwrap_or(&[]);
        if heights.is_empty() {
            // The extents share no heights: nothing of the pair meets here.
            continue;
        }
        // `a`'s band, cut where either wall's seam falls in it; each cut's angle on `b` is
        // the angle of `a`'s point there, put in `b`'s pieces.
        let point_a = |x: f64| {
            let (s, c) = fmath::sin_cos(x);
            Point2::new(r1 * c, r1 * s)
        };
        let b_cuts: Vec<f64> = on_b.iter().flat_map(|&[x0, x1]| [x0, x1]).collect();
        let mut cuts: Vec<f64> = on_a.iter().flat_map(|&[x0, x1]| [x0, x1]).collect();
        // Map `b`'s piece ends back onto `a` by the angle of `b`'s point there seen from `a`.
        let back = |xb: f64| {
            let (s, c) = fmath::sin_cos(xb);
            let lb = [r2 * c, r2 * s, 0.0];
            let p = ra.axes.local(rb.axes.point(lb));
            fmath::atan2(p[1], p[0])
        };
        for &xb in &b_cuts {
            let xa = back(xb);
            for &[x0, x1] in &on_a {
                let t = x0 + (xa - x0).rem_euclid(TAU);
                if x0 < t && t < x1 {
                    cuts.push(t);
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        // `b`'s angle of `a`'s point at `x`, unwrapped about `near`.
        let b_of = |x: f64, near: f64| near + wrap(angle_b(point_a(x)) - near);
        let mut us = Vec::new();
        for w in cuts.windows(2) {
            let &[x0, x1] = w else { continue };
            if !on_a.iter().any(|&[l, h]| l <= x0 && x1 <= h) || x1 <= x0 {
                continue;
            }
            // The piece's middle placed in `b`'s pieces, its ends about it.
            let raw = angle_b(point_a(0.5 * (x0 + x1)));
            let Some(mid) = on_b.iter().find_map(|&[l, h]| {
                let t = l + (raw - l).rem_euclid(TAU);
                (t <= h).then_some(t)
            }) else {
                continue;
            };
            us.push(Span1 {
                a: [x0, x1],
                b: [b_of(x0, mid), b_of(x1, mid)],
            });
        }
        out.overlaps.extend(rectangles(a, b, &us, heights)?);
        for (m, near) in [(m0, n0), (m1, n1)] {
            let raw = Raw::new(
                Shape::Line {
                    o: ra.axes.point([m.x, m.y, 0.0]),
                    d: za,
                },
                Transversal,
            );
            let mut curves = Vec::new();
            let mut points = Vec::new();
            clip.clip(vec![raw], &mut curves, &mut points)?;
            for mut k in curves {
                k.near = Length::from_mm(near);
                debug_assert!(matches!(k.curve, Curve::Line(_)));
                out.curves.push(k);
            }
        }
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_band_ends_are_where_the_gap_is_the_tolerance() {
        // Two unit circles 1e-3 apart: a's points at gap 1e-5 to b.
        let c = Point2::new(0.0, -1e-3);
        let q = Point2::new(1.0, -5e-4);
        for s in [1.0, -1.0] {
            let p = meet(1.0, c, 1.0 + s * 1e-5, q).unwrap();
            assert!((p.to_vec().length() - 1.0).abs() < 1e-14);
            assert!(((p - c).length() - 1.0 - s * 1e-5).abs() < 1e-14);
            assert!(p.x > 0.0);
        }
    }

    #[test]
    fn a_band_across_a_whole_turns_seam_is_two_pieces() {
        assert_eq!(in_turn(-0.1, 0.1, [0.0, TAU]).unwrap().len(), 2);
        assert_eq!(in_turn(1.0, 1.2, [0.0, TAU]).unwrap().len(), 1);
        assert!(in_turn(1.0, 1.2, [0.0, 1.1]).is_none());
    }
}
