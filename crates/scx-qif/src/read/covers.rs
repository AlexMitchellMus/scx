// Written for solidcorex. Apache-2.0.
//! Whether the line or circle a datum target states is the edges it lists.
//!
//! A record of a target on edges has the edges alone, so what the document states beside them is
//! lost unless they are the same: of the same kind, in the same place, and all of it once, whether
//! one edge has it or several one after another.
//!
//! Two places are the same if they are no farther apart than the accuracies of the edge and the
//! vertices compared, each the body's resolution where the body has no larger one on record, and
//! the rounding of the doubles. What the document allows elsewhere has no part in it. A number
//! written to few digits may be off by more: that is told apart ([`Fit::Digits`]), and the caller
//! names it.

use std::f64::consts::TAU;

use scx_brep::{Edge, EdgeShape};
use scx_curve::Curve;
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;

use super::document::{Document, R, Unread, V3, cross, direction, dot, moved, need, unit};
use super::model::MAX_ACCURACY;
use super::tree::At;

/// How well two statements of one thing agree.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Fit {
    /// To the accuracy of what is compared.
    Same,
    /// Only to the digits that are written.
    Digits,
}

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
/// and nothing else.
///
/// # Errors
///
/// [`Unread::Undecided`] with the element that is another line or circle than the edges.
pub(super) fn fit<'t, 'a>(d: &Document<'t, 'a>, z: At<'t, 'a>, edges: &[On<'_>]) -> R<Fit> {
    let (name, places, shape) = match z.name() {
        "FeatureZoneCurveLine" => {
            let [a, b] = line(d, z)?;
            let ab = minus(b, a);
            let along = unit(ab).ok_or(Unread::Degenerate)?;
            let shape = Shape::Line {
                from: a,
                along,
                length: dot(ab, along),
            };
            ("Line", ["StartPoint", "EndPoint"], shape)
        }
        "FeatureZoneCurveCircular" => {
            let (centre, diameter, normal) = circle(d, z)?;
            let shape = Shape::Circle {
                centre,
                radius: 0.5 * diameter,
                normal,
            };
            ("Circle", ["CenterPoint", "Diameter"], shape)
        }
        _ => return Err(Unread::kind_of(z)),
    };
    if shape.is(edges, 0.0) {
        return Ok(Fit::Same);
    }
    // The document's numbers are as fine as the finest of them: `40` beside `40.04` is no number
    // of two digits. Three coordinates may each be off.
    let e = need(z, name)?;
    let mut finest = f64::INFINITY;
    for p in places {
        finest = finest.min(d.half_unit(need(e, p)?)?);
    }
    if shape.is(edges, (3.0 * finest).min(MAX_ACCURACY)) {
        return Ok(Fit::Digits);
    }
    Err(Unread::Undecided(name))
}

fn minus(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn size(v: V3) -> f64 {
    dot(v, v).sqrt()
}

const fn place(p: Point3) -> V3 {
    [p.x, p.y, p.z]
}

/// What a zone states, mm.
enum Shape {
    Line { from: V3, along: V3, length: f64 },
    Circle { centre: V3, radius: f64, normal: V3 },
}

/// The part of a line or circle that an edge is: where it starts and ends along it, and how far
/// off those may be, mm.
struct Span {
    from: f64,
    to: f64,
    slack: f64,
}

impl Shape {
    /// Whether `edges` are all of it, each off by no more than its own accuracy and `more`.
    fn is(&self, edges: &[On<'_>], more: f64) -> bool {
        let mut spans = Vec::with_capacity(edges.len());
        // Where round a circle the first edge starts: the others are counted from there.
        let mut start = None;
        for (edge, zone) in edges {
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return false;
            };
            let ends = [curve.point(interval.min()), curve.point(interval.max())].map(place);
            let slack = accuracy(edge.accuracy(), *zone)
                + accuracy(edge.start().accuracy(), *zone)
                    .max(accuracy(edge.end().accuracy(), *zone))
                + self.rounding(ends)
                + more;
            match self.span(curve, *interval, ends, [slack, more], &mut start) {
                Some(s) => spans.push(s),
                None => return false,
            }
        }
        spans.sort_by(|a, b| a.from.total_cmp(&b.from));
        let whole = match self {
            Self::Line { length, .. } => *length,
            Self::Circle { radius, .. } => TAU * radius,
        };
        // Each starts where the one before it ends, from the start to the end.
        let (mut at, mut slack) = (0.0, more);
        for s in &spans {
            if (s.from - at).abs() > s.slack + slack {
                return false;
            }
            (at, slack) = (s.to, s.slack);
        }
        !spans.is_empty() && (whole - at).abs() <= slack + more
    }

    /// What the roundings of the places compared, and of their differences, come to at most.
    fn rounding(&self, ends: [V3; 2]) -> f64 {
        let own = match self {
            Self::Line { from, length, .. } => size(*from) + length,
            Self::Circle { centre, radius, .. } => size(*centre) + TAU * radius,
        };
        16.0 * f64::EPSILON * (own + size(ends[0]) + size(ends[1]))
    }

    /// The part of it that `curve` is over `interval`, whose ends are `ends`; `None` where it is
    /// farther from it than `slack` anywhere, of which `more` is for the digits of places, or of a
    /// kind that does not tell.
    fn span(
        &self,
        curve: &Curve,
        interval: Extent1d,
        ends: [V3; 2],
        [slack, more]: [f64; 2],
        start: &mut Option<V3>,
    ) -> Option<Span> {
        match self {
            Self::Line { from, along, .. } => {
                // A spline is as straight as its control points; an arc is not, whatever its ends.
                curve.line_within(interval, slack)?;
                let mut at = [0.0; 2];
                for (at, p) in at.iter_mut().zip(ends) {
                    let v = minus(p, *from);
                    *at = dot(v, *along);
                    if size(moved(v, *along, -*at)) > slack {
                        return None;
                    }
                }
                Some(Span {
                    from: at[0].min(at[1]),
                    to: at[0].max(at[1]),
                    slack,
                })
            }
            Self::Circle {
                centre,
                radius,
                normal,
            } => {
                // Nothing here proves a spline a circle: it is named.
                let Curve::Circle(c) = curve else { return None };
                let z = c.frame().z();
                let z = [z.x, z.y, z.z];
                // How few digits a place has says nothing of the direction.
                let tilt = radius * size(cross(z, *normal));
                let off = size(minus(place(c.frame().origin()), *centre))
                    + (c.radius().mm() - radius).abs();
                if tilt > slack - more || tilt + off > slack {
                    return None;
                }
                let forward = (dot(z, *normal) > 0.0) == (c.sense() == Sense::Forward);
                let first = minus(if forward { ends[0] } else { ends[1] }, *centre);
                let from = if let Some(x) = *start {
                    let y = cross(*normal, x);
                    fmath::atan2(dot(first, y), dot(first, x)).rem_euclid(TAU)
                } else {
                    *start = Some(unit(moved(first, *normal, -dot(first, *normal)))?);
                    0.0
                };
                Some(Span {
                    from: from * radius,
                    to: (from + interval.length()) * radius,
                    slack,
                })
            }
        }
    }
}

/// The accuracy `r` states, mm, but the body's resolution where it is no larger.
fn accuracy(r: Option<&Recorded>, zone: f64) -> f64 {
    r.and_then(Recorded::stated)
        .map_or(zone, |a| a.length().mm().max(zone))
}
