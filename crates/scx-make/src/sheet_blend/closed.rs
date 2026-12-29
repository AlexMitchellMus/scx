// Written for solidcorex. Apache-2.0.
//! [`blend_edges`](super::blend_edges) between two closed edges: one band all the way round.
//!
//! **Pairing.** The first rim is read from its own vertex, the way its edge runs. The second runs
//! the way round that the band itself carries over from the first ([`carried`]), from the point
//! that puts its stations closest to the first's ([`ChainLine::nearest_start`]), so that neither
//! where a rim's edge starts nor which way it was drawn turns the band. The rims' own planes
//! ([`rings_run_against`](super::rings::rings_run_against)) are not asked: round a bend of more
//! than a right angle they say the wrong way, and the band crossed itself.
//!
//! **The seam.** The stations' last is their first, and every section and derivative is the
//! periodic cubic through them ([`section_blend_closed`](crate::section_blend_closed)): the band
//! runs on over its seam as over any other station. Its sheet has the two rims, each one closed
//! edge, and the seam between them, used from both sides.
//!
//! **Refused**, by name: a rim that turns a corner at its vertex
//! ([`SheetBlendUnsupported::ClosedCorner`]), which the periodic cubic would round off, and fewer
//! than four stations ([`SheetBlendRefusal::RingStations`]), which go round nothing.

use core::ops::RangeInclusive;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Surface, SurfaceError};

use super::chain::{ChainLine, ChainPoint};
use super::definition::SectionBlendDefinition;
use super::edges::{BlendSide, EdgeBlend, Seam, SeamGap, piece_gap, tilt};
use super::error::{SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, refused};
use super::rings::{ChainWay, loop_area};
use crate::blend::{EndOrder, SectionFrame};

/// The fewest stations round a rim: three apart, and the first again.
const MIN_RING_STATIONS: usize = 4;
/// The stations two rims are paired at: the blend's own count within these. Fewer do not tell the
/// way round; the start is found between them, so more place it no better.
// perf: every start at a station is tried against every station
const PAIRED: RangeInclusive<usize> = 33..=401;

/// Whether the side's edge is a ring: a curve whose two ends are one vertex.
pub(super) fn is_ring(side: &BlendSide<'_>) -> bool {
    side.body.edge(side.edge).is_some_and(|e| {
        let [s, t] = e.ends();
        s == t && matches!(e.shape(), EdgeShape::Curve { .. })
    })
}

/// The turns a section's direction is followed in, from one rim to the other.
const SECTION_STEPS: usize = 16;

/// A point of a rim and its unit tangent the way the band runs ([`ChainLine::even`]).
type Station = (Point3, Vec3);

/// The second rim run one way round, from the start nearest the first's.
struct Pairing {
    /// How well the band carries the first's way round over to it ([`carried`]).
    carried: f64,
    /// The summed distance between the rims' stations.
    apart: f64,
    way: ChainWay,
    /// The face each rim is left by.
    faces: [FaceId; 2],
}

impl Pairing {
    /// Whether it joins the rims better than `other`: their ways round agree better, or as well
    /// to within `even` and their stations stand closer.
    fn before(&self, other: &Self, even: f64) -> bool {
        if (self.carried - other.carried).abs() <= even {
            self.apart < other.apart
        } else {
            self.carried > other.carried
        }
    }
}

/// One rim of the band.
struct Rim<'b> {
    side: BlendSide<'b>,
    line: ChainLine<'b>,
    way: ChainWay,
}

impl Rim<'_> {
    /// Station `k` of `n` round the rim the way the band runs, the last the first again.
    fn station(&self, k: usize, n: usize) -> Result<ChainPoint, SheetBlendError> {
        if k == 0 || k == n {
            return Ok(self.way.from);
        }
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let d = self.line.length() * k as f64 / n as f64;
        let from = self.way.from.along();
        self.line.exactly(if self.way.backwards {
            from - d
        } else {
            from + d
        })
    }
}

/// [`blend_edges`](super::blend_edges) for two rings ([`is_ring`]).
pub(super) fn band(
    [from, to]: [BlendSide<'_>; 2],
    stations: usize,
    crown: [f64; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<EdgeBlend, SheetBlendError> {
    if stations < MIN_RING_STATIONS {
        return Err(refused(SheetBlendRefusal::RingStations { count: stations }));
    }
    let res = cx.doc.resolution();
    let (la, lb) = (ring(&from, 0, res)?, ring(&to, 1, res)?);
    cx.stop.check().map_err(crate::MakeError::from)?;
    let count = stations.clamp(*PAIRED.start(), *PAIRED.end());
    let wa = ChainWay {
        from: la.start()?,
        backwards: false,
    };
    let at_a = la.even(wa, count)?;
    let mut best: Option<Pairing> = None;
    for backwards in [false, true] {
        cx.stop.check().map_err(crate::MakeError::from)?;
        // the starts at the stations and those between them, each read against every station
        budget
            .charge(2 * count as u64)
            .map_err(SurfaceError::Exhausted)?;
        let wb = lb.nearest_start(&at_a, &[backwards])?;
        let at_b = lb.even(wb, count)?;
        let left = [
            leaving(&la, wa, from.order, [&at_a, &at_b], res)?,
            leaving(&lb, wb, to.order, [&at_b, &at_a], res)?,
        ];
        let [(face_a, out_a), (face_b, out_b)] = left;
        let pairing = Pairing {
            carried: carried([&at_a, &at_b], [&out_a, &out_b], crown),
            apart: apart(&at_a, &at_b),
            way: wb,
            faces: [face_a, face_b],
        };
        if best
            .as_ref()
            .is_none_or(|b| pairing.before(b, even(&at_a, &at_b, res)))
        {
            best = Some(pairing);
        }
    }
    let Pairing {
        way: wb,
        faces: [face_a, face_b],
        ..
    } = best.ok_or(SheetBlendError::Defect {
        why: "a way round the second rim",
    })?;
    let rims = [
        Rim {
            line: la.left_by(face_a),
            side: from,
            way: wa,
        },
        Rim {
            line: lb.left_by(face_b),
            side: to,
            way: wb,
        },
    ];
    let frames = |r: &Rim<'_>| -> Result<Vec<SectionFrame>, SheetBlendError> {
        let from = &r.way.from;
        (r.line).frames(from, from, r.way.backwards, stations, [None; 2])
    };
    let [ra, rb] = &rims;
    let (definition, blended) = SectionBlendDefinition::new_closed(
        vec![frames(ra)?, frames(rb)?],
        [from.order, to.order],
        crown,
    )?;
    let made = crate::face_nurbs::nurbs_sheet(blended.surface.clone(), None, cx)
        .map_err(SheetBlendError::Make)?;
    let tol = Accuracy::new(res.zone()).ok_or(SheetBlendError::Defect {
        why: "the resolution as an accuracy",
    })?;
    let seam = |r: &Rim<'_>, u: f64, budget: &mut Budget| -> Result<Seam, SheetBlendError> {
        Ok(Seam {
            edge: rim_at(&made.body, made.faces, u).ok_or(SheetBlendError::Defect {
                why: "a rim of the band",
            })?,
            gap: gap(&blended.surface, r, u, stations, tol, budget, cx.stop)?,
            angle_at_stations: angle(&blended.surface, r, u, stations, res),
        })
    };
    let seams = [seam(ra, 0.0, budget)?, seam(rb, 1.0, budget)?];
    Ok(EdgeBlend {
        made,
        definition,
        through: blended.through,
        seams,
    })
}

/// The side's edge read by arc length; refused where it turns a corner at its vertex.
fn ring<'b>(
    side: &BlendSide<'b>,
    section: usize,
    res: Resolution,
) -> Result<ChainLine<'b>, SheetBlendError> {
    let line = ChainLine::ring(side.body, side.edge, side.order, res)?;
    if !line.corners()?.is_empty() {
        return Err(SheetBlendError::Unsupported(
            SheetBlendUnsupported::ClosedCorner { section },
        ));
    }
    Ok(line)
}

/// The face beside `line` that the band continues, and the way out across it at each of the rim's
/// own stations `own`: of the faces there, the one that leads furthest towards the other rim's
/// stations `to`, summed over them all, so that no one point of the rim decides, nor where it
/// starts. Two lead as far where moving a rim by the resolution could turn the choice, as at a
/// drum's edge whose flat end and wall lead to a rim twice as wide at that height: then it is the
/// one that stands most square to the rim's own plane, the wall. Held in position alone, a band
/// whose face says no way out leaves straight for the other rim.
fn leaving(
    line: &ChainLine<'_>,
    way: ChainWay,
    order: EndOrder,
    [own, to]: [&[Station]; 2],
    res: Resolution,
) -> Result<(FaceId, Vec<Vec3>), SheetBlendError> {
    let runs: Vec<Vec3> = own
        .iter()
        .zip(to)
        .map(|((p, _), (q, _))| (*q - *p).normalized().map_or(Vec3::ZERO, Vec3::from))
        .collect();
    let n = own.len().saturating_sub(1);
    let sign = if way.backwards { -1.0 } else { 1.0 };
    let outs = |face: FaceId| -> Result<Vec<Vec3>, SheetBlendError> {
        (0..own.len())
            .map(|k| {
                #[allow(clippy::cast_precision_loss)] // a count of stations
                let share = (k % n) as f64 / n as f64;
                line.out_of(
                    face,
                    &line.exactly(way.from.along() + sign * line.length() * share)?,
                )
            })
            .collect()
    };
    if let [face] = line.beside() {
        return match outs(*face) {
            Err(e) if order != EndOrder::G0 || e.ends_the_choice() => Err(e),
            read => Ok((*face, read.unwrap_or(runs))),
        };
    }
    let ring: Vec<Point3> = own.iter().map(|(p, _)| *p).collect();
    let square = loop_area(&ring).normalized().map_or(Vec3::ZERO, Vec3::from);
    #[allow(clippy::cast_precision_loss)] // a count of stations
    let even = n as f64 * even(own, to, res);
    let mut best: Option<(f64, f64, FaceId, Vec<Vec3>)> = None;
    for &face in line.beside() {
        let outs = match outs(face) {
            Ok(outs) => outs,
            Err(e) if e.ends_the_choice() => return Err(e),
            Err(_) => continue,
        };
        let sum = |by: &dyn Fn(usize) -> Vec3| -> f64 {
            let round = outs.iter().take(n).enumerate();
            round.map(|(k, o)| o.dot(by(k))).sum()
        };
        let far = sum(&|k| runs.get(k).copied().unwrap_or(Vec3::ZERO));
        let upright = sum(&|_| square).abs();
        let further = best.as_ref().is_none_or(|&(f, u, ..)| {
            if (far - f).abs() <= even {
                upright > u + even
            } else {
                far > f
            }
        });
        if further {
            best = Some((far, upright, face, outs));
        }
    }
    match (best, line.beside().first()) {
        (Some((.., face, outs)), _) => Ok((face, outs)),
        (None, Some(&face)) if order == EndOrder::G0 => Ok((face, runs)),
        _ => Err(refused(SheetBlendRefusal::NoFace)),
    }
}

/// How well the band carries the first rim's way round over to the second's, from `-1` to `1`:
/// the first's tangent at each station taken along the section there, turned only as the section
/// itself turns, against the second's, the mean over the stations. A tube that bends round onto
/// itself, whose two rims lie side by side in one plane, runs round them opposite ways as seen
/// from above, where one cup within another is joined at the lip the same way round; the rims'
/// planes alone don't tell the two apart.
///
/// The section is the cubic of tangents at the ends, `crown` its speeds
/// ([`section_blend`](crate::section_blend)), at every order: what a higher one adds near the ends
/// does not change which way it goes, and a band held in position alone is paired as one that
/// leaves the faces, or the inside of a bend would go to its outside there.
fn carried([a, b]: [&[Station]; 2], [out_a, out_b]: [&[Vec3]; 2], crown: [f64; 2]) -> f64 {
    let n = a.len().saturating_sub(1);
    let mut sum = 0.0;
    for (((p, t), (q, s)), (oa, ob)) in a.iter().zip(b).zip(out_a.iter().zip(out_b)).take(n) {
        let chord = *q - *p;
        let [ma, mb] = crown.map(|c| chord.length() / 3.0 * (1.0 + c));
        let (da, db) = (*oa * ma, *ob * -mb);
        // the cubic's direction at `x`
        let along = |x: f64| {
            let y = 1.0 - x;
            (da * (y * (1.0 - 3.0 * x)) + chord * (6.0 * x * y) + db * (x * (3.0 * x - 2.0)))
                .normalized()
                .map(Vec3::from)
        };
        let (mut turned, mut from) = (*t, along(0.0));
        for k in 1..=SECTION_STEPS {
            #[allow(clippy::cast_precision_loss)] // a few steps
            let to = along(k as f64 / SECTION_STEPS as f64);
            if let (Some(f), Some(t)) = (from, to) {
                turned = swung(turned, f, t);
            }
            from = to.or(from);
        }
        sum += turned.dot(*s);
    }
    #[allow(clippy::cast_precision_loss)] // a count of stations
    let mean = sum / n as f64;
    mean
}

/// `v` turned as the least turn from the unit vector `from` to `to` does.
fn swung(v: Vec3, from: Vec3, to: Vec3) -> Vec3 {
    let (w, c) = (from.cross(to), from.dot(to));
    if c <= -1.0 {
        return v;
    }
    let x = w.cross(v);
    v + x + w.cross(x) * (1.0 / (1.0 + c))
}

/// How far a direction from one rim to the other turns where a rim is moved by the resolution, at
/// most: choices closer than that are even.
fn even(a: &[Station], b: &[Station], res: Resolution) -> f64 {
    let near = a.iter().zip(b).map(|(p, q)| p.0.distance(q.0));
    res.zone().mm() / near.fold(f64::INFINITY, f64::min)
}

/// The summed distance of two rims' stations.
fn apart(a: &[Station], b: &[Station]) -> f64 {
    a.iter().zip(b).map(|(p, q)| p.0.distance(q.0)).sum()
}

/// The edge of the band's face along the side `u` of its surface's square.
fn rim_at(body: &Brep, face: FaceId, u: f64) -> Option<EdgeId> {
    body.face(face)?.uses().find_map(|x| {
        let UseGeom::Pcurve { curve, interval } = x.geom() else {
            return None;
        };
        let along = |t: f64| curve.point(t).x == u;
        (along(interval.min()) && along(interval.max())).then_some(x.record().edge)
    })
}

/// The proved gap between the band's side `u` and the rim, over each run of the rim from one
/// station to the next: the two are at one point there, so the bound's correspondence starts out
/// close all the way round, also over the band's seam. The run over the rim's vertex is in two
/// pieces.
fn gap(
    surface: &NurbsSurface<3>,
    r: &Rim<'_>,
    u: f64,
    stations: usize,
    tol: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SeamGap, SheetBlendError> {
    let vertex = r.line.start()?;
    let n = stations - 1;
    let mut worst = Length::ZERO;
    let mut from = r.way.from;
    for k in 0..n {
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let [v, end] = [k, k + 1].map(|k| k as f64 / n as f64);
        let to = r.station(k + 1, n)?;
        let pieces = r.line.pieces(&from, &to, r.way.backwards)?;
        let last = pieces.len().saturating_sub(1);
        let mut at = v;
        for (i, (_, curve, over)) in pieces.into_iter().enumerate() {
            let next = if i == last {
                end
            } else {
                v + r.line.between(&from, &vertex, r.way.backwards) / r.line.length()
            };
            let ends = if r.way.backwards {
                [next, at]
            } else {
                [at, next]
            };
            match piece_gap(surface, curve, over, u, ends, tol, budget, stop)? {
                SeamGap::Proved(l) if l.mm() > worst.mm() => worst = l,
                SeamGap::Proved(_) => {}
                SeamGap::Unproved => return Ok(SeamGap::Unproved),
            }
            at = next;
        }
        from = to;
    }
    Ok(SeamGap::Proved(worst))
}

/// The largest angle between the band's tangent plane at `u` and the rim's face's at the stations.
fn angle(surface: &NurbsSurface<3>, r: &Rim<'_>, u: f64, stations: usize, res: Resolution) -> f64 {
    let Some(&face) = r.line.supports().first() else {
        return f64::NAN;
    };
    // the normal takes the face's own side also where a band held in position alone does not
    let Ok(line) = ChainLine::ring(r.side.body, r.side.edge, EndOrder::G1, res) else {
        return f64::NAN;
    };
    let line = line.left_by(face);
    let band = Surface::Nurbs(Arc::new(surface.clone()));
    let n = stations - 1;
    let mut worst: f64 = 0.0;
    for k in 0..n {
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let v = k as f64 / n as f64;
        let normal = band.normal(Point2::new(u, v), [Approach::Above; 2]);
        let (Some(n1), Ok(n2)) = (normal, r.station(k, n).and_then(|at| line.normal(&at))) else {
            return f64::NAN;
        };
        worst = worst.max(tilt(n1.into(), n2));
    }
    worst
}
