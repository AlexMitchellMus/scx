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
//! **A join** is granted where an end of each lies within the resolution of the other's, whichever
//! way each leaves it. Two arcs of circles that differ by more than the resolution and less than
//! [`APART`] of it are granted none: neither is what they share told, nor are they two shapes.

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;

use super::{CutRefusal, Read};
use crate::error::{BooleanError, BooleanRefusal};
use crate::planar::{dist, local};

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
    /// Its start and its end.
    ends: [Point2; 2],
    /// Its circle: the centre, the radius, the angle at which it starts counter-clockwise, and how far
    /// it goes.
    round: Option<(Point2, f64, f64, f64)>,
    closed: bool,
}

fn flat(c: &Read, frame: &Frame) -> Option<Flat> {
    let [a, b] = [c.span.min(), c.span.max()].map(|t| local(frame, c.curve.point(t)).0);
    let round = match &c.curve {
        Curve::Line(_) => None,
        Curve::Circle(k) => {
            let f = k.frame();
            let o = local(frame, f.origin()).0;
            let ccw = (k.sense() == Sense::Reversed) == (f.z().dot(*frame.z()) < 0.0);
            let first = if ccw { a } else { b } - o;
            let from = fmath::atan2(first.y, first.x);
            Some((o, k.radius().mm(), from, c.span.length().min(TAU)))
        }
        _ => return None,
    };
    Some(Flat {
        ends: [a, b],
        round,
        closed: c.closed,
    })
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

fn shared(c: &Flat, d: &Flat, zone: f64) -> Shared {
    match (c.round, d.round) {
        (Some((o, r, from, la)), Some((q, s, at, lb))) => {
            let apart = dist(o, q) + (r - s).abs();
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
                (over * r.max(s) + 2.0 * apart).max(0.0)
            };
            Shared::Length((along(start) + along(start - TAU)).min(TAU * r.max(s)))
        }
        (None, None) => {
            let [a, b] = c.ends;
            let long = dist(a, b);
            let u = (b - a) * (1.0 / long);
            // where `d`'s ends stand along `c`'s line, and off it
            let [p, q] = d.ends.map(|p| ((p - a).dot(u), u.cross(p - a)));
            let (lo, hi) = (p.0.min(q.0).max(0.0), p.0.max(q.0).min(long));
            if hi - lo <= zone {
                return Shared::Length((hi - lo).max(0.0));
            }
            let off = |t: f64| p.1 + (q.1 - p.1) * (t - p.0) / (q.0 - p.0);
            if off(lo).abs().max(off(hi).abs()) <= zone {
                Shared::Length(hi - lo)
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
        flats.push(flat(c, frame));
    }
    let mut out = Vec::new();
    for (i, c) in flats.iter().enumerate() {
        for (j, d) in flats.iter().enumerate().skip(i + 1) {
            pay()?;
            let (Some(c), Some(d)) = (c, d) else { continue };
            let told = match shared(c, d, zone) {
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
                for p in c.ends {
                    if d.ends.iter().any(|q| dist(p, *q) <= zone) {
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
