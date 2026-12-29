// Written for solidcorex. Apache-2.0.
//! A ring torus touching a cylinder from outside, or standing apart from it (PF5039): a rod
//! lying on a ring, wherever it lies and however it leans.
//!
//! # The reading
//!
//! Every point of the torus stands `r_t` from its centre circle and every point of the
//! cylinder `r_c` from its axis. So where the two meet, some point `q` of the circle stands
//! within `r_t + r_c` of the axis: with `d(q)` the distance of `q` from the axis, the surfaces
//! part by at least `f(q) = d(q) - (r_t + r_c)` about `q`, and by exactly that at the point
//! `r_t` from `q` toward the axis. `f` is a function of the one angle about the torus's axis:
//!
//! - `f` more than the tolerance all round: the surfaces are apart (`Empty`);
//! - each place where `f` is no more than the tolerance is a touch at the least `f` there, where
//!   the walls are no deeper in each other than the depth rule of [`super`] takes for one touch
//!   ([`Depth`]), or stand a rounding in where a lens is asked to be kept ([`ThinLens::Cross`]);
//! - anything deeper crosses: the general intersector's.
//!
//! The square of `d` is a trigonometric polynomial of degree two in the angle, so its least
//! places are among the roots of a quartic in the tangent of the half angle, and there are at
//! most two of them.
//!
//! # A rod along the ring's flat circle
//!
//! A cylinder square to the torus's axis whose lowest generator lies in the plane of the torus's
//! top circle meets it where that line meets that circle. The line may cross the circle (two
//! touches), miss it, or be tangent to it: there `f` leaves its least value as the fourth power
//! of the angle, for neither wall bends along the generator. The relative second form is
//! semidefinite at such a contact, so no reading of it to second order tells a touch from a
//! crossing, and the general intersector leaves the place unresolved. `f` itself does tell: it
//! is not negative anywhere. The pin's tacnode of a cylinder on the *inner* side of the same
//! circle is another figure, two branches through the contact (`general::tacnode`).
//!
//! Where `f` stays within the tolerance all round, as for a rod that fills the ring's bore, no
//! least place stands alone: on one axis the coaxial sections answer before this is asked, and
//! a little off it the pair is the general intersector's.
//!
//! Two least places are one touch where `f` between them rises above the higher one, or above
//! nought, by no more than its own rounding: a contact of fourth order has its three critical
//! places within about the cube root of the rounding of each other.

use core::f64::consts::{PI, TAU};

use scx_algo::polynomial::solve_quartic;
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Closed;

use super::Contact::Tangent;
use super::clip::Clip;
use super::coaxial::{Depth, Form, Revolution};
use super::{Intersection, ThinLens};

/// The gap between a torus and a cylinder outside it, over the angle about the torus's axis.
struct Gap<'a> {
    ring: &'a Revolution,
    /// The cylinder's axis in the torus's axes: a point and the unit direction.
    p: Vec3,
    d: Vec3,
    big: f64,
    r_t: f64,
    r_c: f64,
}

impl Gap<'_> {
    /// The centre circle's point at `angle`, and the way from it straight to the cylinder's axis.
    fn way(&self, angle: f64) -> (Vec3, Vec3) {
        let (sn, cs) = fmath::sin_cos(angle);
        let q = Vec3::new(self.big * cs, self.big * sn, 0.0);
        let w = self.p - q;
        (q, w - self.d * w.dot(self.d))
    }

    /// `f` at `angle` (module docs).
    fn at(&self, angle: f64) -> f64 {
        self.way(angle).1.length() - (self.r_t + self.r_c)
    }

    /// The torus's point at `angle` nearest the cylinder's axis, moved `aside` along the
    /// generator's normal in the walls' common tangent plane; `None` on the cylinder's axis.
    fn point(&self, angle: f64, aside: f64) -> Option<Point3> {
        let (q, w) = self.way(angle);
        let n = w.normalized()?.as_vec();
        let l = q + n * self.r_t + self.d.cross(n) * aside;
        Some(self.ring.axes.point([l.x, l.y, l.z]))
    }

    /// The angles where `d` squared stops falling or rising, ascending in `[0, 2 pi)`.
    ///
    /// Half its derivative over the major radius is `A sin - B cos - s (D cos - C sin)`, `A` and
    /// `B` the axis point's part in the torus's plane, `C` and `D` the direction's, `s = big (C
    /// cos + D sin) - k`, `k` the axis point's run along the direction. With `t` the tangent of
    /// half the angle, times `(1 + t^2)^2`, it is a quartic. The half turn itself is no `t`, so it
    /// is always asked beside the roots: a place that is no least one is passed over later.
    fn turns(&self) -> Vec<f64> {
        let k = self.p.dot(self.d);
        let (c, d) = (self.d.x, self.d.y);
        // g' = a sin + b cos + e sin 2x + h cos 2x
        let a = self.p.x - k * c;
        let b = k * d - self.p.y;
        let e = 0.5 * self.big * (c * c - d * d);
        let h = -self.big * c * d;
        let quartic = [b + h, 2.0 * a + 4.0 * e, -6.0 * h, 2.0 * a - 4.0 * e, h - b];
        let mut out: Vec<f64> = solve_quartic(&quartic, 0.0)
            .as_slice()
            .iter()
            .map(|t| (2.0 * fmath::atan2(*t, 1.0)).rem_euclid(TAU))
            .collect();
        out.push(PI);
        out.sort_by(f64::total_cmp);
        out.dedup();
        out
    }
}

/// A place where `f` is least among the places beside it.
#[derive(Clone, Copy)]
struct Least {
    angle: f64,
    f: f64,
    /// The angles beside it where `f` stops rising, below and above, unwrapped about `angle`.
    beside: [f64; 2],
}

/// The least places of `gap`, at most two, those told apart by no more than `rounding` one
/// (module docs), and the highest `f`.
fn least(gap: &Gap<'_>, rounding: f64) -> (Vec<Least>, f64) {
    let turns: Vec<(f64, f64)> = gap.turns().into_iter().map(|x| (x, gap.at(x))).collect();
    let n = turns.len();
    let Some(&(top, high)) = turns.iter().max_by(|x, y| x.1.total_cmp(&y.1)) else {
        return (Vec::new(), f64::NAN);
    };
    // Once round from the highest place, so that no low place is cut in two.
    let mut round: Vec<(f64, f64)> = turns
        .iter()
        .map(|&(x, f)| (if x < top { x + TAU } else { x }, f))
        .collect();
    round.sort_by(|x, y| x.0.total_cmp(&y.0));
    if let Some(&(x, f)) = round.first() {
        round.push((x + TAU, f));
    }
    debug_assert!(round.len() == n + 1, "once round and back");
    let mut out: Vec<Least> = Vec::new();
    // The highest place since the last least one kept.
    let mut pass = (top, f64::INFINITY);
    let mut falling = true;
    for w in round.windows(2) {
        let &[(x, f), (y, g)] = w else { continue };
        if g < f {
            falling = true;
            continue;
        }
        // `f` rises from `x`: least there if it fell to it.
        if falling {
            falling = false;
            match out.last_mut() {
                Some(l) if pass.1 <= rounding.max(l.f.max(f) + rounding) => {
                    if f < l.f {
                        (l.angle, l.f) = (x, f);
                    }
                }
                Some(l) => {
                    l.beside[1] = pass.0;
                    out.push(Least {
                        angle: x,
                        f,
                        beside: [pass.0, top + TAU],
                    });
                }
                None => out.push(Least {
                    angle: x,
                    f,
                    beside: [top, top + TAU],
                }),
            }
        }
        pass = (y, g);
    }
    (out, high)
}

/// The torus and the cylinder of `ra` and `rb` (either order) touching from outside or apart
/// (module docs); `None` for any other pair, for walls deeper in each other than a touch, and
/// where a side of a face cuts a lens read as one touch: the general intersector's.
/// And whether a lens was read as one touch: that no side of a face cuts it is asked at five places
/// of it, its middle and the corners of its box, and not proved.
///
/// perf: one quartic and at most five distances for each pair of a ring torus and a cylinder.
pub(super) fn touch(
    ra: &Revolution,
    rb: &Revolution,
    clip: &Clip<'_>,
    tol: f64,
    zone: f64,
    lens: ThinLens,
) -> Option<(Closed<Intersection>, bool)> {
    let (ring, big, r_t, rod, r_c) = match (ra.form, rb.form) {
        (Form::Torus { big, small }, Form::Cylinder { r }) if big > small => {
            (ra, big, small, rb, r)
        }
        (Form::Cylinder { r }, Form::Torus { big, small }) if big > small => {
            (rb, big, small, ra, r)
        }
        _ => return None,
    };
    let v = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
    let gap = Gap {
        ring,
        p: v(ring.axes.local(rod.axes.o)),
        d: v(ring.axes.local_vec(rod.axes.z)),
        big,
        r_t,
        r_c,
    };
    let far = |r: &Revolution| (r.axes.o - Point3::ORIGIN).length() + r.reach;
    let size = far(ring) + far(rod);
    let rounding = gamma(64) * size;
    let depth = Depth::Zone {
        zone,
        moved: rounding,
        copies: rounding_of_copies(far(ring).max(far(rod))).mm(),
    };
    let (places, high) = least(&gap, rounding);
    // Within the tolerance all round (a rod in the ring's bore, its axis a little off the
    // ring's): no place of it is the touch.
    if high.is_nan() || high <= tol + rounding {
        return None;
    }
    let (mut points, mut sampled) = (Vec::new(), false);
    for l in &places {
        if l.f > tol {
            // Past the tolerance but not by its own rounding: neither a touch nor apart.
            if l.f <= tol + rounding {
                return None;
            }
            continue;
        }
        if l.f < -rounding {
            if lens != ThinLens::Touch || !depth.under(-l.f, size, tol) {
                return None;
            }
            // The lens: from where `f` comes down to nought to where it leaves it, and as wide
            // as two circles of the walls' radii so deep in each other.
            let end = |mut hi: f64| {
                let mut lo = l.angle;
                for _ in 0..f64::MANTISSA_DIGITS {
                    let m = 0.5 * (lo + hi);
                    if gap.at(m) < 0.0 { lo = m } else { hi = m }
                }
                hi
            };
            let wide = (-2.0 * l.f * r_t * r_c / (r_t + r_c)).sqrt();
            sampled = true;
            let middle = clip.contains(gap.point(l.angle, 0.0)?);
            for x in l.beside.map(end) {
                for aside in [-wide, wide] {
                    if clip.contains(gap.point(x, aside)?) != middle {
                        return None;
                    }
                }
            }
        }
        clip.point(gap.point(l.angle, 0.0)?, Tangent, &mut points);
    }
    let met = if points.is_empty() {
        Intersection::Empty
    } else {
        Intersection::pieces(Vec::new(), points)
    };
    Some((Closed::Solved(met), sampled))
}
