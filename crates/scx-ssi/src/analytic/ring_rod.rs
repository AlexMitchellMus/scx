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
//!   the walls are not in each other or no deeper than the depth rule of [`super`] takes for one
//!   touch;
//! - anything deeper crosses: the general intersector's.
//!
//! The square of `d` is a trigonometric polynomial of degree two in the angle, so its least
//! places are among the roots of a quartic in the tangent of the half angle, and there are at
//! most two of them.
//!
//! # What is told exactly
//!
//! Doubles say only that the walls are clear of each other or cross deeply. Beside a contact the
//! stored numbers are asked themselves ([`exact`]): the circle by its centre, its two axes and its
//! radius, the rod by a point of its axis and the direction. Whether `d` is anywhere less than the
//! sum of the two radii (the walls are in each other), whether it is anywhere less than that by a
//! given depth, and where it is least have no rounding in them. How far out the pair stands does not
//! matter, nor how far along its axis the rod's origin is. So:
//!
//! - walls that are nowhere in each other touch, for every caller, and nothing is owed;
//! - walls in each other are one touch only where they are nowhere as deep as the resolution, less
//!   what a copy of them may round, and only for a caller that leaves a lens out; or, for one that
//!   asks for them as they were placed ([`Places::Rounded`](super::Places::Rounded)), where the dip is one
//!   the pair may have got by being stored: no deeper than half a unit in the last place of each stored
//!   number, as far as that number moves the gap ([`Gap::as_given`]). Where the pair stands grants no more
//!   than that. For walls read off nets ([`Places::Read`](super::Places::Read)) what the reading is off by
//!   comes to it: their numbers are not the caller's. Two steps of the doubles that hold the places are a dip the caller gave, and cross;
//! - anything else crosses.
//!
//! Two least places are two touches, each asked of the faces by itself, however little `f` rises
//! between them: a rise of `6e-14` parts two contacts by a hundredth. They are one only where the
//! walls are in each other all the way from one to the other, which is one lens, or where they
//! stand less than the resolution apart.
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

use core::f64::consts::{PI, TAU};

use scx_algo::polynomial::solve_quartic;
use scx_num::certified::gamma;
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::tol::rounding_of_copies;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Closed;

use super::Contact::Tangent;
use super::clip::Clip;
use super::coaxial::{Form, Revolution};
use super::{Intersection, ThinLens};

mod exact;

/// The gap between a torus and a cylinder outside it, over the angle about the torus's axis.
struct Gap<'a> {
    ring: &'a Revolution,
    /// The cylinder's axis in the torus's axes: its point beside the torus's centre and the unit
    /// direction.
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

    /// How deep the walls can stand in each other at `angle` by the storing of their numbers alone:
    /// half a unit in the last place of each, as far as it moves one wall towards the other.
    ///
    /// A double stands for every number that rounds to it, so a caller who meant a touch gives a pair up to
    /// this deep, and the gap that was meant may be nought. A number that does not move the gap adds nothing,
    /// and neither does what a computation in world coordinates would lose: the gap is read exactly.
    fn as_given(&self, angle: f64, rod: &Revolution) -> Option<f64> {
        let (sn, cs) = fmath::sin_cos(angle);
        let (q, w) = self.way(angle);
        let l = w.normalized()?.as_vec();
        let axes = &self.ring.axes;
        let n = axes.x * l.x + axes.y * l.y + axes.z * l.z;
        let along = |v: Vec3| {
            n.x.abs() * half_a_unit(v.x)
                + n.y.abs() * half_a_unit(v.y)
                + n.z.abs() * half_a_unit(v.z)
        };
        // How far along the rod the place lies from the rod's stored origin.
        let run = (axes.point([q.x, q.y, q.z]) - rod.axes.o)
            .dot(rod.axes.z)
            .abs();
        let places = along(axes.o.to_vec()) + along(rod.axes.o.to_vec());
        let radii = half_a_unit(self.r_t)
            + half_a_unit(self.r_c)
            + half_a_unit(self.big) * (l.x * cs + l.y * sn).abs();
        let ways = run * along(rod.axes.z)
            + self.big * (cs.abs() * along(axes.x) + sn.abs() * along(axes.y));
        Some(places + radii + ways)
    }

    /// The angles where `d` squared stops falling or rising, ascending in `[0, 2 pi)`.
    ///
    /// Half its derivative over the major radius is `A sin - B cos - s (D cos - C sin)`, `A` and
    /// `B` the axis point's part in the torus's plane, `C` and `D` the direction's, `s = big (C
    /// cos + D sin) - k`, `k` the axis point's run along the direction. With `t` the tangent of
    /// half the angle, times `(1 + t^2)^2`, it is a quartic. The half turn itself is no `t`, and
    /// where the rod's line touches the flat circle just there only `t = 0` is left of the quartic, a line the
    /// solver does not read. So both are always asked beside the roots: a place that is no least one is passed
    /// over later.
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
        out.retain(|x| x.is_finite());
        out.extend([0.0, PI]);
        out.sort_by(f64::total_cmp);
        out.dedup();
        out
    }
}

/// Half the step from the double `x` to the next one away from nought: a number that rounds to `x` lies no
/// further off. Nought is exact.
fn half_a_unit(x: f64) -> f64 {
    if x == 0.0 {
        0.0
    } else {
        0.5 * (x.abs().next_up() - x.abs())
    }
}

/// A point of the cylinder's axis near the torus's centre, from that centre, rounded by no more than
/// a few of the pair's own size: the stored origin if it is no further off than four times that
/// `size`, else the point of the line through it along the stored direction beside the centre.
fn beside(ring: &Revolution, rod: &Revolution, size: f64) -> Vec3 {
    let (o, c, d) = (rod.axes.o, ring.axes.o, rod.axes.z);
    if (o - c).length() <= 4.0 * size {
        return o - c;
    }
    let run = Expansion::of((o - c).dot(d));
    let part = |o: f64, c: f64, d: f64| {
        let to = Expansion::difference(o, c).sub(&run.mul(&Expansion::of(d)));
        to.enclosure().mid()
    };
    Vec3::new(
        part(o.x, c.x, d.x),
        part(o.y, c.y, d.y),
        part(o.z, c.z, d.z),
    )
}

/// Least places the walls are in each other all the way between, or one.
struct Place {
    /// The least of them all, and `f` there.
    angle: f64,
    f: f64,
    /// The others.
    more: Vec<f64>,
    /// The angles beside them where `f` stops rising.
    beside: [f64; 2],
}

/// The torus and the cylinder of `ra` and `rb` (either order) touching from outside or apart
/// (module docs); `None` for any other pair, for walls deeper in each other than a touch, and
/// where a side of a face cuts a lens read as one touch: the general intersector's.
/// And whether a lens was read as one touch: that no side of a face cuts it is asked at five places
/// of it, its middle and the corners of its box, and not proved.
///
/// perf: one quartic and at most five distances for each pair of a ring torus and a cylinder; for one
/// that comes within the tolerance and no deeper than the resolution, two or three Sturm sequences of
/// quartics in exact numbers besides.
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
        p: v(ring.axes.local_vec(beside(ring, rod, big + r_t + r_c))),
        d: v(ring.axes.local_vec(rod.axes.z)),
        big,
        r_t,
        r_c,
    };
    // What `f` may be off by, computed: of the pair's own size, wherever it stands.
    let rounding = gamma(64) * (gap.p.length() + big + r_t + r_c);
    let turns = gap.turns();
    let (low, high) = turns
        .iter()
        .map(|x| gap.at(*x))
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
            (lo.min(f), hi.max(f))
        });
    // Within the tolerance all round (a rod in the ring's bore, its axis a little off the
    // ring's): no place of it is the touch.
    if !rounding.is_finite() || high <= tol + rounding {
        return None;
    }
    if low > tol + rounding {
        return Some((Closed::Solved(Intersection::Empty), false));
    }
    // Deeper than any touch, or in each other at all where that is a crossing.
    let reads = lens == ThinLens::Touch || clip.rounded();
    if low < -(if reads { zone } else { 0.0 } + rounding) {
        return None;
    }
    let near: Vec<f64> = (turns.into_iter())
        .filter(|x| gap.at(*x) <= tol + rounding)
        .collect();
    let circle = (ring.axes.o, [ring.axes.x, ring.axes.y], big);
    let apart = exact::Apart::new(circle, (rod.axes.o, rod.axes.z), &near).ok()?;
    let clear = apart.all_beyond(&[r_t, r_c]).ok()?;
    let least = apart.least().ok()?;
    if !clear {
        // How deep in each other the walls may be: less than the resolution by what a later reading
        // of the pair, off copies of it, may round, so that every one of them tells the same.
        let far = |r: &Revolution| (r.axes.o - Point3::ORIGIN).length() + r.reach;
        let deep = if lens == ThinLens::Touch {
            zone - rounding_of_copies(far(ring).max(far(rod)))
                .mm()
                .min(0.5 * zone)
        } else if clip.rounded() {
            (least.iter())
                .map(|l| (gap.as_given(l.angle, rod)).map_or(0.0, |given| given + clip.off_nets()))
                .fold(0.5 * zone, f64::min)
        } else {
            return None;
        };
        if !apart.all_beyond(&[r_t, r_c, -deep]).ok()? {
            return None;
        }
    }
    let mut places: Vec<Place> = Vec::new();
    for l in &least {
        let f = gap.at(l.angle);
        if f > tol {
            // Past the tolerance but not by its own rounding: neither a touch nor apart.
            if f <= tol + rounding {
                return None;
            }
            continue;
        }
        match places.last_mut() {
            // One lens with two least places.
            Some(p) if gap.at(l.beside[0]) < -rounding => {
                p.beside[1] = l.beside[1];
                if f < p.f {
                    p.more.push(core::mem::replace(&mut p.angle, l.angle));
                    p.f = f;
                } else {
                    p.more.push(l.angle);
                }
            }
            _ => places.push(Place {
                angle: l.angle,
                f,
                more: Vec::new(),
                beside: l.beside,
            }),
        }
    }
    let (mut points, mut sampled) = (Vec::new(), false);
    for l in &places {
        if !clear && l.f <= rounding {
            // The lens: from where `f` comes down to nought to where it leaves it, and as wide
            // as two circles of the walls' radii so deep in each other.
            if l.beside.iter().any(|x| gap.at(*x) < -rounding) {
                return None;
            }
            let end = |mut hi: f64| {
                let mut lo = l.angle;
                for _ in 0..f64::MANTISSA_DIGITS {
                    let m = 0.5 * (lo + hi);
                    if gap.at(m) < rounding { lo = m } else { hi = m }
                }
                hi
            };
            let wide = (2.0 * (rounding - l.f) * r_t * r_c / (r_t + r_c)).sqrt();
            sampled = true;
            let middle = clip.contains(gap.point(l.angle, 0.0)?);
            for x in l.beside.map(end) {
                for aside in [-wide, wide] {
                    if clip.contains(gap.point(x, aside)?) != middle {
                        return None;
                    }
                }
            }
            for x in &l.more {
                if clip.contains(gap.point(*x, 0.0)?) != middle {
                    return None;
                }
            }
        }
        // Clipped first, then told one with a touch the faces hold already: the two are one place.
        let held = points.len();
        clip.point(gap.point(l.angle, 0.0)?, Tangent, &mut points);
        if let Some((new, held)) = points
            .get(held..)
            .and_then(|n| n.first())
            .zip(points.get(..held))
            && held.iter().any(|q| (q.point - new.point).length() < zone)
        {
            points.pop();
        }
    }
    let met = if points.is_empty() {
        Intersection::Empty
    } else {
        Intersection::pieces(Vec::new(), points)
    };
    Some((Closed::Solved(met), sampled))
}
