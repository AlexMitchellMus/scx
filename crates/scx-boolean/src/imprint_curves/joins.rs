// Written for solidcorex. Apache-2.0.
//! Where two cuts end at one point and go on as one another (row `PF10770`): a drawn line parted at a
//! point of it, a rounded square's lines and arcs. No crossing tells such a meet, as neither passes
//! from one side of the other to the other.
//!
//! **What the two share** is told first ([`shared`]), on their own line or circle and not piece by
//! piece: two pieces of one curve may run over each other by the resolution in all, a rounding of the
//! parting. Past it they are drawn twice and refused ([`CutRefusal::Overlap`]). On a circle all of it
//! counts, at both ends of the two arcs: a tiny circle's pieces may join at one end and run over each
//! other at the other, which the crossings of its atoms do not always tell.
//!
//! **In space**, not in the plane they are drawn on: a cut lies within the resolution of the plane, so a
//! short line may lean to it and a small circle be tilted, and seen from above both are shorter than they
//! are, and an angle on the circle is another one. So a line is measured along itself, and of two circles
//! the second is laid on the first, turned the least that brings their planes together. What is told of
//! the crossings' shared stretches, which are seen from above, is held to the least that a stretch of the
//! resolution's length can look ([`seen`]).
//!
//! **Far from the origin** a point has lost the bits that tell a part of the resolution. So nothing here is
//! read back from one: an angle is the parameter's, from its frame's own direction; an end is its
//! curve's origin and the way from there, and two ends are compared by the difference of the origins and
//! that of the ways. What rounding is left ([`Laid::rounds`]) counts as shared, or as a gap: a pair that it
//! leaves in doubt is refused, not joined.
//!
//! **A join** is granted where an end of each lies within the resolution of the other's, whichever
//! way each leaves it. Two arcs of circles that differ by more than the resolution and less than
//! [`APART`] of it are granted none: neither is what they share told, nor are they two shapes.

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use super::{CutRefusal, Read};
use crate::error::{BooleanError, BooleanRefusal};
use crate::planar::local;

/// How many times the resolution two circles differ by, in centres, radii and tilt together, for their arcs to
/// join. From here they lie within the resolution of each other only near where they touch or cross: of
/// two that touch inside, `apart (1 - cos t)` from each other at the angle `t`, within 29 degrees.
const APART: f64 = 8.0;

/// Two cuts that join, or run along one circle.
pub(super) struct Joined {
    /// The cuts, by index, ascending.
    pub(super) pair: [usize; 2],
    /// Where they join.
    pub(super) at: Vec<Point2>,
    /// Whether what they share is told here in full, and lies within the resolution.
    pub(super) told: bool,
}

/// The least that a stretch of the cut `c` of length 1 is seen as from above the plane of `frame`: 1 for one
/// level with it.
pub(super) fn seen(c: &Read, frame: &Frame) -> f64 {
    let up = frame.z().as_vec();
    let least = match &c.curve {
        Curve::Line(l) => l.direction().cross(up).length() / l.direction().length(),
        // where the circle runs straight up the tilt
        Curve::Circle(k) => k.frame().z().dot(up).abs(),
        _ => 1.0,
    };
    least.min(1.0)
}

/// A cut as it lies in space.
struct Laid {
    /// Its line's origin, or its circle's centre.
    from: Point3,
    /// The way from there to its start and to its end.
    ways: [Vec3; 2],
    /// Its start and its end in the plane.
    ends: [Point2; 2],
    round: Option<Round>,
    /// The longest length its ways are reckoned from.
    size: f64,
    closed: bool,
}

/// A cut's circle.
struct Round {
    frame: Frame,
    r: f64,
    /// The angle in the frame at which the cut starts, taken counter-clockwise, and how far it goes.
    from: f64,
    goes: f64,
}

impl Laid {
    fn of(c: &Read, frame: &Frame) -> Option<Self> {
        let span = [c.span.min(), c.span.max()];
        let far = span[0].abs().max(span[1].abs());
        let (from, ways, round, size) = match &c.curve {
            Curve::Line(l) => {
                let d = l.direction();
                (l.origin(), span.map(|t| d * t), None, d.length() * far)
            }
            Curve::Circle(k) => {
                let (f, r) = (*k.frame(), k.radius().mm());
                let ccw = k.sense() == Sense::Forward;
                let [a, b] = span.map(|t| if ccw { t } else { -t });
                let way = |t: f64| (*f.x() * fmath::cos(t) + *f.y() * fmath::sin(t)) * r;
                let round = Round {
                    frame: f,
                    r,
                    from: if ccw { a } else { b },
                    goes: c.span.length().min(TAU),
                };
                (f.origin(), [way(a), way(b)], Some(round), r * (TAU + far))
            }
            _ => return None,
        };
        Some(Self {
            from,
            ways,
            ends: span.map(|t| local(frame, c.curve.point(t)).0),
            round,
            size,
            closed: c.closed,
        })
    }

    /// The most that rounding moves an end of this against one of `d`, `between` their origins.
    fn rounds(&self, d: &Self, between: Vec3) -> f64 {
        8.0 * f64::EPSILON * (self.size + d.size + between.length())
    }
}

/// What two cuts share.
enum Shared {
    /// No more than this length, on one line or one circle.
    Length(f64),
    /// They lie on two circles too near each other to tell.
    Unsure,
    /// The crossings tell it.
    Other,
}

/// What `c` and `d` share, `between` the way from `c`'s origin to `d`'s, on a plane of normal `up`.
fn shared(c: &Laid, d: &Laid, between: Vec3, up: Vec3, zone: f64) -> Shared {
    let rounds = c.rounds(d, between);
    match (&c.round, &d.round) {
        (Some(p), Some(q)) => {
            // The least turn that lays `q`'s plane on `p`'s, its z along `p`'s or against it.
            let z = p.frame.z().as_vec();
            let same = z.dot(*q.frame.z()) >= 0.0;
            let w = *q.frame.z() * if same { 1.0 } else { -1.0 };
            let r = p.r.max(q.r);
            let apart = between.length() + (p.r - q.r).abs() + r * (z - w).length();
            if apart > zone {
                return if apart > APART * zone {
                    Shared::Other
                } else {
                    Shared::Unsure
                };
            }
            let x = q.frame.x().as_vec();
            let x = x - (z + w) * (x.dot(z) / (1.0 + z.dot(w)));
            let zero = fmath::atan2(x.dot(*p.frame.y()), x.dot(*p.frame.x()));
            // against it, `q`'s angles run the other way: its arc starts where it ended
            let at = zero + if same { q.from } else { -(q.from + q.goes) };
            // `d`'s arc from where `c`'s starts, and the same a turn back: the two stretches of `c`'s
            // that it can lie along. Two circles a hair apart place an end of either by as much
            // otherwise, which is counted as shared.
            let start = (at - p.from).rem_euclid(TAU);
            let along = |start: f64| {
                let over = p.goes.min(start + q.goes) - start.max(0.0);
                (over * r + 2.0 * (apart + rounds)).max(0.0)
            };
            Shared::Length((along(start) + along(start - TAU)).min(TAU * r))
        }
        // along either: the two may lean to each other
        (None, None) => {
            let one = beside(c.ways, d.ways.map(|w| between + w), up, zone, rounds);
            let other = beside(d.ways, c.ways.map(|w| w - between), up, zone, rounds);
            match (one, other) {
                (Shared::Length(a), Shared::Length(b)) => Shared::Length(a.max(b)),
                (Shared::Length(a), _) | (_, Shared::Length(a)) if a > zone => Shared::Length(a),
                _ => Shared::Other,
            }
        }
        _ => Shared::Other,
    }
}

/// How much of the line from `a` to `b` the one between the ends `to` runs along, within `zone` of it as
/// seen along `up`; each length up to `rounds` off at either end.
fn beside([a, b]: [Vec3; 2], to: [Vec3; 2], up: Vec3, zone: f64, rounds: f64) -> Shared {
    let long = (b - a).length();
    let u = (b - a) * (1.0 / long);
    // where its ends stand along the line, and off it in the plane
    let [p, q] = to.map(|w| {
        let along = (w - a).dot(u);
        let off = w - a - u * along;
        (along, off - up * off.dot(up))
    });
    let (lo, hi) = (p.0.min(q.0).max(0.0), p.0.max(q.0).min(long));
    let length = hi - lo + 2.0 * rounds;
    if length <= zone {
        return Shared::Length(length.max(0.0));
    }
    let off = |t: f64| {
        let part = if p.0 == q.0 {
            0.0
        } else {
            (t - p.0) / (q.0 - p.0)
        };
        (p.1 + (q.1 - p.1) * part).length()
    };
    if off(lo).max(off(hi)) <= zone + rounds {
        Shared::Length(length)
    } else {
        Shared::Other
    }
}

/// The pairs of `cuts` that join or lie on one circle (module docs), in order.
///
/// # Errors
///
/// [`CutRefusal::Overlap`], and `pay`'s, asked for each cut and for each pair before it is read.
pub(super) fn joined(
    cuts: &[Read],
    frame: &Frame,
    zone: f64,
    pay: &mut dyn FnMut() -> Result<(), BooleanError>,
) -> Result<Vec<Joined>, BooleanError> {
    let mut laid = Vec::with_capacity(cuts.len());
    for c in cuts {
        pay()?;
        laid.push(Laid::of(c, frame));
    }
    let mut out = Vec::new();
    for (i, c) in laid.iter().enumerate() {
        for (j, d) in laid.iter().enumerate().skip(i + 1) {
            pay()?;
            let (Some(c), Some(d)) = (c, d) else { continue };
            let between = d.from - c.from;
            let told = match shared(c, d, between, frame.z().as_vec(), zone) {
                Shared::Length(l) if l > zone => {
                    let twice = CutRefusal::Overlap([i, j]);
                    return Err(BooleanError::Refused(BooleanRefusal::Cut(twice)));
                }
                Shared::Length(_) => c.round.is_some(),
                Shared::Unsure => continue,
                Shared::Other => false,
            };
            let mut at = Vec::new();
            if !c.closed && !d.closed {
                let near = zone - c.rounds(d, between);
                for (p, w) in c.ends.into_iter().zip(c.ways) {
                    if d.ways.iter().any(|x| (between + (*x - w)).length() <= near) {
                        at.push(p);
                    }
                }
            }
            if told || !at.is_empty() {
                out.push(Joined {
                    pair: [i, j],
                    at,
                    told,
                });
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
