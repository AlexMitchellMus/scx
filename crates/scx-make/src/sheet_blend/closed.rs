// Written for solidcorex. Apache-2.0.
//! [`blend_edges`](super::blend_edges) between two closed edges: one band all the way round.
//!
//! **Pairing.** The first rim is read from its own vertex, the way its edge runs. The second runs
//! the same way round, from the point that puts its stations closest to the first's
//! ([`rings_run_against`], [`ChainLine::nearest_start`], as `scx-surfacing` pairs two rings), so
//! that neither where a rim's edge starts nor which way it was drawn turns the band.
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
use scx_surface::Surface;

use super::chain::{ChainLine, ChainPoint};
use super::definition::SectionBlendDefinition;
use super::edges::{BlendSide, EdgeBlend, Seam, SeamGap, piece_gap, tilt};
use super::error::{SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, refused};
use super::rings::{ChainWay, rings_run_against};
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
    let on = |line: &ChainLine<'_>| -> Result<ChainWay, SheetBlendError> {
        Ok(ChainWay {
            from: line.start()?,
            backwards: false,
        })
    };
    let wa = on(&la)?;
    let at_a = la.even(wa, count)?;
    let ways: &[bool] = match rings_run_against(&at_a, &lb.even(on(&lb)?, count)?) {
        Some(false) => &[false],
        Some(true) => &[true],
        None => &[false, true],
    };
    let wb = lb.nearest_start(&at_a, ways)?;
    let at_b = lb.even(wb, count)?;
    let rims = [
        Rim {
            line: leaving(la, wa, &at_b)?,
            side: from,
            way: wa,
        },
        Rim {
            line: leaving(lb, wb, &at_a)?,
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

/// `line` leaving the face the band continues: of the faces beside the rim, the one whose way out
/// across it runs furthest towards the other rim's stations `to`, summed over its own, so that no
/// one point of the rim decides, nor where it starts.
fn leaving<'b>(
    line: ChainLine<'b>,
    way: ChainWay,
    to: &[(Point3, Vec3)],
) -> Result<ChainLine<'b>, SheetBlendError> {
    let faces = line.beside().to_vec();
    if let [_] = faces.as_slice() {
        return Ok(line);
    }
    let sign = if way.backwards { -1.0 } else { 1.0 };
    let n = to.len().saturating_sub(1);
    let mut best: Option<(f64, FaceId)> = None;
    let mut line = line;
    for face in faces {
        line = line.left_by(face);
        let towards = || -> Result<f64, SheetBlendError> {
            let mut sum = 0.0;
            for (k, (q, _)) in to.iter().take(n).enumerate() {
                #[allow(clippy::cast_precision_loss)] // a count of stations
                let share = k as f64 / n as f64;
                let at = line.exactly(way.from.along() + sign * line.length() * share)?;
                let run = (*q - at.point())
                    .normalized()
                    .map_or(Vec3::ZERO, Vec3::from);
                sum += line.out_of(&at)?.dot(run);
            }
            Ok(sum)
        };
        match towards() {
            Ok(s) if best.is_none_or(|(b, _)| s > b) => best = Some((s, face)),
            Err(e) if e.ends_the_choice() => return Err(e),
            Ok(_) | Err(_) => {}
        }
    }
    let (_, face) = best.ok_or(refused(SheetBlendRefusal::NoFace))?;
    Ok(line.left_by(face))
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
