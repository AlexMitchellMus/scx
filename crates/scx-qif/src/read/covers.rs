// Written for solidcorex. Apache-2.0.
//! Whether the line or circle a datum target states is the edges it lists.
//!
//! A record of a target on edges has the edges alone, so what the document states beside them is
//! lost unless they are the same: of the same kind, in the same place, and all of it once, whether
//! one edge has it or several one after another.
//!
//! Each edge and vertex has the accuracy it has on record as its allowance, the body's resolution
//! where that is no smaller; what the document allows elsewhere has no part in it, nor has how
//! well a difference is known (`agree`).

use std::f64::consts::TAU;

use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::cert::Recorded;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_down};
use scx_num::vector3d::Point3;

use super::agree::{Fit, between, cross, dot, judge, known, size, unit_known, within};
use super::document::{
    Document, R, Unread, V3, cross as flat_cross, direction, direction_digits, dot as flat_dot,
    moved as flat_moved, need, unit,
};
use super::model::MAX_ACCURACY;
use super::tree::At;

/// An edge and its body's resolution, mm.
pub(super) type On<'a> = (Edge<'a>, f64);

/// The ends of the `Line` of the zone `z`.
pub(super) fn line<'t, 'a>(d: &Document<'t, 'a>, z: At<'t, 'a>) -> R<[V3; 2]> {
    let l = need(z, "Line")?;
    Ok([
        d.point(need(l, "StartPoint")?)?,
        d.point(need(l, "EndPoint")?)?,
    ])
}

/// The centre, diameter and normal of the `Circle` of the zone `z`.
pub(super) fn circle<'t, 'a>(d: &Document<'t, 'a>, z: At<'t, 'a>) -> R<(V3, f64, V3)> {
    let c = need(z, "Circle")?;
    Ok((
        d.point(need(c, "CenterPoint")?)?,
        d.size(c, "Diameter")?,
        direction(need(c, "Normal")?)?,
    ))
}

/// Whether the line or circle of the curve zone `z` is all of `edges`, each of them there once,
/// and nothing else: [`Fit::Same`], or [`Fit::Open`] where the document does not settle it.
///
/// # Errors
///
/// [`Unread::Undecided`] with the element that is another line or circle than the edges.
pub(super) fn fit<'t, 'a>(d: &Document<'t, 'a>, z: At<'t, 'a>, edges: &[On<'_>]) -> R<Fit> {
    let (name, found) = match z.name() {
        "FeatureZoneCurveLine" => {
            let e = need(z, "Line")?;
            let digits = finest(d, e, ["StartPoint", "EndPoint"])?;
            ("Line", on_line(line(d, z)?, digits, edges))
        }
        "FeatureZoneCurveCircular" => {
            let e = need(z, "Circle")?;
            let digits = finest(d, e, ["CenterPoint", "Diameter"])?;
            let (centre, diameter, normal) = circle(d, z)?;
            let radius = 0.5 * diameter;
            let turned = radius * direction_digits(need(e, "Normal")?)?;
            let round = Round {
                centre,
                radius,
                normal,
            };
            ("Circle", round.on([digits, turned], edges))
        }
        _ => return Err(Unread::kind_of(z)),
    };
    match found {
        Some(fit) if fit < Fit::Not => Ok(fit),
        _ => Err(Unread::Undecided(name)),
    }
}

/// How far a place may be from the one it was rounded from, mm: its numbers are as fine as the
/// finest of them, for `40` beside `40.04` is no number of two digits. Three may each be off.
fn finest<'t, 'a>(d: &Document<'t, 'a>, e: At<'t, 'a>, places: [&'static str; 2]) -> R<f64> {
    let [a, b] = places;
    Ok(3.0 * d.half_unit(need(e, a)?)?.min(d.half_unit(need(e, b)?)?))
}

/// The greater of two numbers.
fn greater(a: Ivl, b: Ivl) -> Ivl {
    Ivl::new(a.lo.max(b.lo), a.hi.max(b.hi))
}

fn magnitude(x: Ivl) -> Ivl {
    Ivl::new(x.mig(), x.mag())
}

const fn place(p: Point3) -> V3 {
    [p.x, p.y, p.z]
}

/// The part of a line or circle that an edge is: where along it that starts and ends, mm, and
/// how far each of the two may be off.
struct Span {
    from: Ivl,
    to: Ivl,
    allowed: f64,
}

/// Whether each of `spans`, which are sorted, starts where the one before it ends. Two edges
/// meet at a vertex that each may be off from.
fn in_a_row(spans: &[Span]) -> Fit {
    let pairs = spans.iter().zip(spans.iter().skip(1));
    pairs
        .map(|(a, b)| judge(b.from - a.to, a.allowed + b.allowed, 0.0))
        .max()
        .unwrap_or(Fit::Same)
}

/// What the edge on the body of the resolution `zone` may be off by, mm: its curve from what it
/// stands for, and a vertex from its curve.
fn allowance(edge: Edge<'_>, zone: f64) -> f64 {
    let own = |r| accuracy(r, zone);
    own(edge.accuracy()) + own(edge.start().accuracy()).max(own(edge.end().accuracy()))
}

/// How the line from `a` to `b`, whose places may be `digits` off by what is written, is all of
/// `edges`; `None` where one of them is no line.
fn on_line([a, b]: [V3; 2], digits: f64, edges: &[On<'_>]) -> Option<Fit> {
    let ab = between(b, a);
    let length = size(ab);
    let along = |p: V3| dot(between(p, a), ab) / length;
    // How far a place is from the whole line.
    let off = |p: V3| size(cross(between(p, a), ab)) / length;
    let mut fit = Fit::Same;
    let mut spans = Vec::with_capacity(edges.len());
    // The places at either end so far, by where along the line they are.
    let mut first: Option<(Ivl, V3, f64)> = None;
    let mut last: Option<(Ivl, V3, f64)> = None;
    for (edge, zone) in edges {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let allowed = allowance(*edge, *zone);
        let ends = [edge.start().point(), edge.end().point()].map(place);
        let mut far = greater(off(ends[0]), off(ends[1]));
        match curve {
            Curve::Line(_) => {}
            // A spline is as straight as its control points, which lie about the chord of its
            // ends: how far it is from that and that from the line have one allowance together.
            Curve::Nurbs(_) => {
                for t in [interval.min(), interval.max()] {
                    far = greater(far, off(place(curve.point(t))));
                }
                let straight = |by: f64| by >= 0.0 && curve.line_within(*interval, by).is_some();
                if !straight(round_down(allowed - far.hi)) {
                    let open = allowed + digits - far.lo.max(0.0);
                    if !straight(open.min(MAX_ACCURACY - far.hi)) {
                        return None;
                    }
                    fit = fit.max(Fit::Open);
                }
            }
            // An arc is no line, whatever its ends.
            _ => return None,
        }
        fit = fit.max(judge(far, allowed, digits));
        let mut at = ends.map(|p| (along(p), p, allowed));
        if at[0].0.mid() > at[1].0.mid() {
            at.reverse();
        }
        if first.is_none_or(|f| at[0].0.mid() < f.0.mid()) {
            first = Some(at[0]);
        }
        if last.is_none_or(|l| at[1].0.mid() > l.0.mid()) {
            last = Some(at[1]);
        }
        spans.push(Span {
            from: at[0].0,
            to: at[1].0,
            allowed,
        });
    }
    spans.sort_by(|a, b| a.from.mid().total_cmp(&b.from.mid()));
    for (end, own) in [(first?, a), (last?, b)] {
        fit = fit.max(judge(size(between(end.1, own)), end.2, digits));
    }
    Some(fit.max(in_a_row(&spans)))
}

/// A circle that is stated, mm.
struct Round {
    centre: V3,
    radius: f64,
    normal: V3,
}

impl Round {
    /// How it is all of `edges`, whose places and normal may each be off by what is written; `None` where
    /// one of them is no circle. Nothing here proves a spline to be one.
    fn on(&self, [places, turned]: [f64; 2], edges: &[On<'_>]) -> Option<Fit> {
        let (radius, normal) = (known(self.radius), unit_known(self.normal));
        let mut fit = Fit::Same;
        let mut spans: Vec<Span> = Vec::with_capacity(edges.len());
        // Where the first edge starts, about the centre: the others are counted from there.
        let mut start = None;
        let mut turn = 0.0;
        let rounding = 16.0 * f64::EPSILON * TAU * self.radius;
        for (edge, zone) in edges {
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                interval,
            } = edge.shape()
            else {
                return None;
            };
            let allowed = allowance(*edge, *zone);
            let z = c.frame().z();
            let z = [z.x, z.y, z.z];
            // No point of the one is farther from the other than the two together. How few digits
            // a place has says nothing of the normal.
            let apart = size(between(place(c.frame().origin()), self.centre))
                + magnitude(known(c.radius().mm()) - radius);
            let tilt = radius * size(cross(unit_known(z), normal));
            fit = fit
                .max(judge(apart, allowed, places))
                .max(judge(tilt, allowed, turned))
                .max(judge(apart + tilt, allowed, places + turned));
            let forward = (flat_dot(z, self.normal) > 0.0) == (c.sense() == Sense::Forward);
            let first = if forward { edge.start() } else { edge.end() };
            let first = between(place(first.point()), self.centre);
            let v = first.map(Ivl::mid);
            // How far off along the circle the two places at most put it.
            let wide: f64 = first.iter().map(|x| x.hi - x.lo).sum();
            let from = if let Some(x) = start {
                let y = flat_cross(self.normal, x);
                fmath::atan2(flat_dot(v, y), flat_dot(v, x)).rem_euclid(TAU) * self.radius
            } else {
                let flat = flat_dot(v, self.normal);
                start = Some(unit(flat_moved(v, self.normal, -flat))?);
                0.0
            };
            let from = within(Ivl::from(from), 2.0 * wide + rounding);
            turn = interval.length();
            let sweep = within(Ivl::from(turn * self.radius), rounding);
            spans.push(Span {
                from,
                to: from + sweep,
                allowed,
            });
        }
        spans.sort_by(|a, b| a.from.mid().total_cmp(&b.from.mid()));
        // The last ends where the first starts, once round. One edge alone meets itself.
        let (first, last) = (spans.first()?, spans.last()?);
        let round = Ivl::from(TAU) * Ivl::from(self.radius);
        let (gap, allowed) = if spans.len() == 1 {
            (
                within(Ivl::from(turn * self.radius), rounding) - round,
                last.allowed,
            )
        } else {
            (last.to - first.from - round, last.allowed + first.allowed)
        };
        Some(fit.max(judge(gap, allowed, 0.0)).max(in_a_row(&spans)))
    }
}

/// The accuracy `r` states, mm, but the body's resolution where it is no larger.
fn accuracy(r: Option<&Recorded>, zone: f64) -> f64 {
    r.and_then(Recorded::stated)
        .map_or(zone, |a| a.length().mm().max(zone))
}
