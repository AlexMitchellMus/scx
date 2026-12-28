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
//! **Far from the origin** a point has lost the bits that tell a part of the resolution. So nothing here is
//! read back from one: an angle is the parameter's, turned by its frame's own direction; an end is its
//! curve's origin and the way from there, and two ends are compared by the difference of the origins and
//! that of the ways. What rounding is left ([`Flat::rounds`]) counts as shared, or as a gap: a pair that it
//! leaves in doubt is refused, not joined.
//!
//! **A join** is granted where an end of each lies within the resolution of the other's, whichever
//! way each leaves it. Two arcs of circles that differ by more than the resolution and less than
//! [`APART`] of it are granted none: neither is what they share told, nor are they two shapes.

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

use super::{CutRefusal, Read};
use crate::error::{BooleanError, BooleanRefusal};
use crate::planar::local;

/// How many times the resolution two circles differ by, in centres and radii together, for their arcs to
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

/// A cut in the plane.
struct Flat {
    /// Its line's origin, or its circle's centre.
    from: Point3,
    /// The way from there to its start and to its end.
    ways: [Vec2; 2],
    /// Its start and its end.
    ends: [Point2; 2],
    /// Its circle: the radius, the angle at which it starts counter-clockwise, and how far it goes.
    round: Option<(f64, f64, f64)>,
    /// The longest length its ways are reckoned from.
    size: f64,
    closed: bool,
}

/// The part of `v` in the plane of `frame`.
fn in_plane(frame: &Frame, v: Vec3) -> Vec2 {
    Vec2::new(v.dot(*frame.x()), v.dot(*frame.y()))
}

impl Flat {
    fn of(c: &Read, frame: &Frame) -> Option<Self> {
        let span = [c.span.min(), c.span.max()];
        let far = span[0].abs().max(span[1].abs());
        let (from, ways, round, size) = match &c.curve {
            Curve::Line(l) => {
                let along = in_plane(frame, l.direction());
                let size = l.direction().length() * far;
                (l.origin(), span.map(|t| along * t), None, size)
            }
            Curve::Circle(k) => {
                let (f, r) = (k.frame(), k.radius().mm());
                let x = in_plane(frame, *f.x());
                let ccw = (k.sense() == Sense::Reversed) == (f.z().dot(*frame.z()) < 0.0);
                let turn = if ccw { 1.0 } else { -1.0 };
                let [a, b] = span.map(|t| fmath::atan2(x.y, x.x) + turn * t);
                let way = |t: f64| Vec2::new(r * fmath::cos(t), r * fmath::sin(t));
                let round = (r, if ccw { a } else { b }, c.span.length().min(TAU));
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
    fn rounds(&self, d: &Self, between: Vec2) -> f64 {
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

/// What `c` and `d` share, `between` the way from `c`'s origin to `d`'s.
fn shared(c: &Flat, d: &Flat, between: Vec2, zone: f64) -> Shared {
    let rounds = c.rounds(d, between);
    match (c.round, d.round) {
        (Some((r, from, la)), Some((s, at, lb))) => {
            let apart = between.length() + (r - s).abs();
            if apart > zone {
                return if apart > APART * zone {
                    Shared::Other
                } else {
                    Shared::Unsure
                };
            }
            // `d`'s arc from where `c`'s starts, and the same a turn back: the two stretches of `c`'s
            // that it can lie along. Two circles a hair apart place an end of either by as much
            // otherwise, which is counted as shared.
            let start = (at - from).rem_euclid(TAU);
            let along = |start: f64| {
                let over = la.min(start + lb) - start.max(0.0);
                (over * r.max(s) + 2.0 * (apart + rounds)).max(0.0)
            };
            Shared::Length((along(start) + along(start - TAU)).min(TAU * r.max(s)))
        }
        (None, None) => {
            let whole = c.ways[1] - c.ways[0];
            let long = whole.length();
            let u = whole * (1.0 / long);
            // where `d`'s ends stand along `c`'s line, and off it
            let [p, q] = d.ways.map(|w| {
                let w = between + (w - c.ways[0]);
                (w.dot(u), u.cross(w))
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
                p.1 + (q.1 - p.1) * part
            };
            if off(lo).abs().max(off(hi).abs()) <= zone + rounds {
                Shared::Length(length)
            } else {
                Shared::Other
            }
        }
        _ => Shared::Other,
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
    let mut flats = Vec::with_capacity(cuts.len());
    for c in cuts {
        pay()?;
        flats.push(Flat::of(c, frame));
    }
    let mut out = Vec::new();
    for (i, c) in flats.iter().enumerate() {
        for (j, d) in flats.iter().enumerate().skip(i + 1) {
            pay()?;
            let (Some(c), Some(d)) = (c, d) else { continue };
            let between = in_plane(frame, d.from - c.from);
            let told = match shared(c, d, between, zone) {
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
