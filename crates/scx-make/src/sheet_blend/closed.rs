// Written for solidcorex. Apache-2.0.
//! [`blend_edges`](super::blend_edges) between two closed edges: one band all the way round.
//!
//! **Pairing.** The first rim is read from its own vertex, the way its edge runs. The second runs
//! the way round that the band itself carries over from the first ([`carried`]), from the point
//! that puts its stations closest to the first's ([`ChainLine::nearest_start`]). Both ways are read
//! and weighed alike ([`chosen`]), so which of them the edge was drawn does not decide; nor does
//! where it starts, but for a second rim with several starts equally near, of which the first met
//! is taken (a rim of two lobes over one turned by a quarter). The rims' own planes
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
//! than four stations ([`SheetBlendRefusal::RingStations`]), which go round nothing; and a choice
//! the rims do not make, to within the resolution: of the way round
//! ([`SheetBlendRefusal::BothWays`]) or of the face left by ([`SheetBlendRefusal::BothFaces`]).
//!
//! **What is paid.** One grant pays for all of it, from the pairing over the frames and the sheet to
//! the seams' gaps and angles, and the stop is polled with every charge: a point of a rim
//! [`READ`] units before it is read, a unit for every 64 distances compared, and before the surface
//! is made a unit for each station of both rims.

use core::f64::consts::TAU;
use core::ops::RangeInclusive;
use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_num::budget::Budget;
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
use super::rings::{ChainWay, loop_area};
use super::uses::{READ, Work};
use crate::Bound;
use crate::blend::{EndOrder, SectionFrame};

/// The fewest stations round a rim: three apart, and the first again.
const MIN_RING_STATIONS: usize = 4;
/// The stations two rims are paired at: the blend's own count within these. Fewer do not tell the
/// way round; the start is found between them, so more place it no better.
// perf: every start at a station is tried against every station, paid for by the block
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
    /// How far that can be off where a rim is moved by the resolution ([`loose`]).
    loose: f64,
    /// The mean distance between the rims' stations.
    apart: f64,
    way: ChainWay,
    /// How each rim is left.
    left: [Left; 2],
}

/// How a rim is left ([`leaving`]).
struct Left {
    face: FaceId,
    /// The way out across `face` at each of the rim's stations.
    outs: Vec<Vec3>,
    /// Whether another face beside the rim would do as well.
    open: bool,
}

/// The one of the two ways round that joins the rims better: the one whose way the band carries
/// over better by more than both can be off, else the one whose stations stand nearer by more than
/// both rims moved by the resolution make good. The same of the two in either order.
///
/// # Errors
///
/// [`SheetBlendRefusal::BothWays`] where neither tells them apart.
fn chosen([x, y]: [Pairing; 2], res: Resolution) -> Result<Pairing, SheetBlendError> {
    let better = x.carried - y.carried;
    let nearer = y.apart - x.apart;
    let by = if better.abs() > x.loose + y.loose {
        better
    } else if nearer.abs() > 2.0 * res.zone().mm() {
        nearer
    } else {
        return Err(refused(SheetBlendRefusal::BothWays));
    };
    Ok(if by > 0.0 { x } else { y })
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
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<EdgeBlend, SheetBlendError> {
    if stations < MIN_RING_STATIONS {
        return Err(refused(SheetBlendRefusal::RingStations { count: stations }));
    }
    band_paid(
        [from, to],
        stations,
        crown,
        *cx.doc,
        &mut Work::new(budget, cx.stop),
    )
}

/// [`band`] of a fit count of stations, paid from `work`.
fn band_paid(
    [from, to]: [BlendSide<'_>; 2],
    stations: usize,
    crown: [f64; 2],
    doc: Document,
    work: &mut Work<'_>,
) -> Result<EdgeBlend, SheetBlendError> {
    let res = doc.resolution();
    let (la, lb) = (ring(&from, 0, res, work)?, ring(&to, 1, res, work)?);
    let count = stations.clamp(*PAIRED.start(), *PAIRED.end());
    let wa = ChainWay {
        from: la.start()?,
        backwards: false,
    };
    let at_a = la.even_paid(wa, count, work)?;
    let mut paired = |backwards: bool| -> Result<Pairing, SheetBlendError> {
        let wb = lb.nearest_start_paid(&at_a, &[backwards], work)?;
        let at_b = lb.even_paid(wb, count, work)?;
        let left = [
            leaving(&la, wa, from.order, [&at_a, &at_b], res, work)?,
            leaving(&lb, wb, to.order, [&at_b, &at_a], res, work)?,
        ];
        let outs = left.each_ref().map(|l| l.outs.as_slice());
        Ok(Pairing {
            carried: carried([&at_a, &at_b], outs, crown, work)?,
            loose: loose(&at_a, &at_b, res),
            apart: mean(&at_a, &at_b, Point3::distance),
            way: wb,
            left,
        })
    };
    let Pairing { way: wb, left, .. } = chosen([paired(false)?, paired(true)?], res)?;
    // a face left open stands against the way that is taken alone, not one passed over for it
    if let Some(section) = left.iter().position(|l| l.open) {
        return Err(refused(SheetBlendRefusal::BothFaces { section }));
    }
    let [face_a, face_b] = left.map(|l| l.face);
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
    let mut frames = |r: &Rim<'_>| -> Result<Vec<SectionFrame>, SheetBlendError> {
        let from = &r.way.from;
        (r.line).frames_paid([from; 2], r.way.backwards, stations, [None; 2], work)
    };
    let [ra, rb] = &rims;
    let sections = vec![frames(ra)?, frames(rb)?];
    work.charge(2 * stations as u64)?;
    let (definition, blended) =
        SectionBlendDefinition::new_closed(sections, [from.order, to.order], crown)?;
    work.charge(1)?;
    let surface = Arc::new(blended.surface);
    let made = crate::face_nurbs::nurbs_face(
        &Surface::Nurbs(Arc::clone(&surface)),
        &surface,
        &Bound::Box(surface.domain()),
        work.budget,
        doc,
    )
    .map_err(SheetBlendError::Make)?;
    let tol = Accuracy::new(res.zone()).ok_or(SheetBlendError::Defect {
        why: "the resolution as an accuracy",
    })?;
    let mut seam = |r: &Rim<'_>, u: f64| -> Result<Seam, SheetBlendError> {
        Ok(Seam {
            edge: rim_at(&made.body, made.faces, u).ok_or(SheetBlendError::Defect {
                why: "a rim of the band",
            })?,
            gap: gap(&surface, r, u, stations, tol, work)?,
            angle_at_stations: angle(&surface, r, u, stations, res, work)?,
        })
    };
    let seams = [seam(ra, 0.0)?, seam(rb, 1.0)?];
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
    work: &mut Work<'_>,
) -> Result<ChainLine<'b>, SheetBlendError> {
    let line = ChainLine::ring(side.body, side.edge, side.order, res, work)?;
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
/// one that stands most square to the rim's own plane, the wall. Two that stand alike there too leave
/// it open ([`Left::open`]), but for a band held in position alone, which is the same by either.
/// Such a band whose face says no way out leaves straight for the other rim. Every face is held
/// against the one that leads furthest, so their order says nothing.
fn leaving(
    line: &ChainLine<'_>,
    way: ChainWay,
    order: EndOrder,
    [own, to]: [&[Station]; 2],
    res: Resolution,
    work: &mut Work<'_>,
) -> Result<Left, SheetBlendError> {
    let left = |face, outs| Left {
        face,
        outs,
        open: false,
    };
    let runs: Vec<Vec3> = own
        .iter()
        .zip(to)
        .map(|((p, _), (q, _))| (*q - *p).normalized().map_or(Vec3::ZERO, Vec3::from))
        .collect();
    let n = own.len().saturating_sub(1);
    let sign = if way.backwards { -1.0 } else { 1.0 };
    let mut outs = |face: FaceId| -> Result<Vec<Vec3>, SheetBlendError> {
        (0..own.len())
            .map(|k| {
                work.charge(READ)?;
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
            read => Ok(left(*face, read.unwrap_or(runs))),
        };
    }
    let ring: Vec<Point3> = own.iter().map(|(p, _)| *p).collect();
    let square = loop_area(&ring).normalized().map_or(Vec3::ZERO, Vec3::from);
    let mut read: Vec<(f64, f64, FaceId, Vec<Vec3>)> = Vec::new();
    for &face in line.beside() {
        let outs = match outs(face) {
            Ok(outs) => outs,
            Err(e) if e.ends_the_choice() => return Err(e),
            Err(_) => continue,
        };
        let over = |by: &dyn Fn(usize) -> Vec3| -> f64 {
            let round = outs.iter().take(n).enumerate();
            let sum: f64 = round.map(|(k, o)| o.dot(by(k))).sum();
            #[allow(clippy::cast_precision_loss)] // a count of stations
            let mean = sum / n as f64;
            mean
        };
        let far = over(&|k| runs.get(k).copied().unwrap_or(Vec3::ZERO));
        let upright = over(&|_| square).abs();
        read.push((far, upright, face, outs));
    }
    // each of the two sums can be off by as much, and so can each face's stand by the turn of a rim
    // of that length
    let even = 2.0 * loose(own, to, res);
    let level = 2.0 * TAU * res.zone().mm() / line.length();
    let most = |of: &[(f64, f64, FaceId, Vec<Vec3>)], by: fn(&(f64, f64)) -> f64| {
        of.iter()
            .map(|(f, u, ..)| by(&(*f, *u)))
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let furthest = most(&read, |r| r.0);
    read.retain(|r| furthest - r.0 <= even);
    let squarest = most(&read, |r| r.1);
    read.retain(|r| squarest - r.1 <= level);
    let open = read.len() > 1 && order != EndOrder::G0;
    match (read.into_iter().next(), line.beside().first()) {
        (Some((.., face, outs)), _) => Ok(Left { face, outs, open }),
        (None, Some(&face)) if order == EndOrder::G0 => Ok(left(face, runs)),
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
fn carried(
    [a, b]: [&[Station]; 2],
    [out_a, out_b]: [&[Vec3]; 2],
    crown: [f64; 2],
    work: &mut Work<'_>,
) -> Result<f64, SheetBlendError> {
    let n = a.len().saturating_sub(1);
    let mut sum = 0.0;
    for (((p, t), (q, s)), (oa, ob)) in a.iter().zip(b).zip(out_a.iter().zip(out_b)).take(n) {
        work.charge(1)?;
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
    Ok(mean)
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

/// How far a mean over the stations of a direction's part along another can be off where a rim is
/// moved by the resolution: at each station by the turn of the way across to the other rim, and by
/// no more than from one end of its range to the other. So a station where the rims all but meet says
/// nothing itself, and takes nothing from what the others say.
fn loose(a: &[Station], b: &[Station], res: Resolution) -> f64 {
    let zone = res.zone().mm();
    mean(a, b, |p, q| {
        let d = p.distance(q);
        if d > 0.5 * zone { zone / d } else { 2.0 }
    })
}

/// The mean of `of` over two rims' stations, the last, which is the first again, left out.
fn mean(a: &[Station], b: &[Station], of: impl Fn(Point3, Point3) -> f64) -> f64 {
    let n = a.len().saturating_sub(1);
    let sum: f64 = a.iter().zip(b).take(n).map(|(p, q)| of(p.0, q.0)).sum();
    #[allow(clippy::cast_precision_loss)] // a count of stations
    let mean = sum / n as f64;
    mean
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
    work: &mut Work<'_>,
) -> Result<SeamGap, SheetBlendError> {
    let vertex = r.line.start()?;
    let n = stations - 1;
    let mut worst = Length::ZERO;
    let mut from = r.way.from;
    for k in 0..n {
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let [v, end] = [k, k + 1].map(|k| k as f64 / n as f64);
        work.charge(READ)?;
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
            match piece_gap(surface, curve, over, u, ends, tol, work.budget, work.stop)? {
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

/// The largest angle between the band's tangent plane at `u` and the rim's face's at the stations;
/// not a number where one of them has none.
///
/// # Errors
///
/// Where the grant runs out or the caller stops alone.
fn angle(
    surface: &Arc<NurbsSurface<3>>,
    r: &Rim<'_>,
    u: f64,
    stations: usize,
    res: Resolution,
    work: &mut Work<'_>,
) -> Result<f64, SheetBlendError> {
    match worst_tilt(surface, r, u, stations, res, work) {
        Err(e) if !e.ends_the_choice() || e.is_no_way() => Ok(f64::NAN),
        read => read,
    }
}

/// [`angle`], whatever is missing an error.
fn worst_tilt(
    surface: &Arc<NurbsSurface<3>>,
    r: &Rim<'_>,
    u: f64,
    stations: usize,
    res: Resolution,
    work: &mut Work<'_>,
) -> Result<f64, SheetBlendError> {
    let none = refused(SheetBlendRefusal::NoSupport);
    let face = *r.line.supports().first().ok_or_else(|| none.clone())?;
    // the normal takes the face's own side also where a band held in position alone does not
    let line = ChainLine::ring(r.side.body, r.side.edge, EndOrder::G1, res, work)?.left_by(face);
    let band = Surface::Nurbs(Arc::clone(surface));
    let n = stations - 1;
    let mut worst: f64 = 0.0;
    for k in 0..n {
        work.charge(READ)?;
        #[allow(clippy::cast_precision_loss)] // a count of stations
        let v = k as f64 / n as f64;
        let normal = band.normal(Point2::new(u, v), [Approach::Above; 2]);
        let of_band = normal.ok_or_else(|| none.clone())?;
        worst = worst.max(tilt(of_band.into(), line.normal(&r.station(k, n)?)?));
    }
    Ok(worst)
}

#[cfg(test)]
mod tests {
    use scx_brep::op::PlainCx;
    use scx_num::budget::Stop;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cylinder, SurfaceError};

    use super::*;

    /// The tube of radius 5 from `z` up, and its rim at the height `at`.
    fn tube(z: f64, at: f64) -> (Brep, EdgeId) {
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let wall = Cylinder::new(frame, Length::from_mm(5.0), Sense::Forward).unwrap();
        let whole = Extent2d::from_bounds(0.0, 0.0, TAU * 5.0, 10.0).unwrap();
        let doc = Document::default();
        let cx = &mut PlainCx::new();
        let made = crate::face(
            &Surface::Cylinder(wall),
            &Bound::Box(whole),
            &mut cx.cx(&doc),
        );
        let body = made.unwrap().body;
        let on = |e: &scx_brep::Edge<'_>| {
            let [s, t] = [e.start(), e.end()].map(|v| v.point().z);
            (s - at).abs() < 1e-9 && (t - at).abs() < 1e-9
        };
        let rim = body.edges().find(on).unwrap().id();
        (body, rim)
    }

    /// A stop that is set while the work goes on ends it at the next charge, in whichever part:
    /// while the starts at the stations are tried, while the best is moved between them, over the
    /// frames and over the seams.
    #[test]
    fn a_stop_ends_the_band_in_every_part() {
        let ((low, a), (high, b)) = (tube(-10.0, 0.0), tube(5.0, 5.0));
        let doc = Document::default();
        for stations in [33, 401] {
            let run = |at: Option<u64>| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let side = |body, edge| BlendSide {
                    body,
                    edge,
                    order: EndOrder::G1,
                };
                let mut work = Work::new(&mut budget, &stop);
                work.stop_at = at;
                let rims = [side(&low, a), side(&high, b)];
                let made = band_paid(rims, stations, [0.0; 2], doc, &mut work);
                (made, budget.used())
            };
            let (made, all) = run(None);
            made.unwrap();
            for share in 0..=40 {
                let at = (all - READ) * share / 40;
                let (made, used) = run(Some(at));
                let stopped = SheetBlendError::Surface(SurfaceError::Stopped);
                assert_eq!(made.unwrap_err(), stopped, "{stations}: {at} of {all}");
                // where only the seams' bounds charge, they poll the stop themselves
                let next = 2 * stations as u64;
                assert!(used < at + next, "{stations}: {used} for {at} of {all}");
            }
        }
    }

    /// The two parts of the search for a start, each alone: a grant that covers the starts at the
    /// stations runs out while the best is moved, and a stop set there ends it.
    #[test]
    fn the_search_for_a_start_is_paid_and_stopped_in_both_parts() {
        let ((low, a), (high, b)) = (tube(-10.0, 0.0), tube(5.0, 5.0));
        let res = Document::default().resolution();
        for count in [33_usize, 401] {
            let (mut free, never) = (Budget::unlimited(), Stop::new());
            let mut work = Work::new(&mut free, &never);
            let [la, lb] = [(&low, a), (&high, b)]
                .map(|(body, e)| ChainLine::ring(body, e, EndOrder::G1, res, &mut work).unwrap());
            let way = ChainWay {
                from: la.start().unwrap(),
                backwards: false,
            };
            let at_a = la.even(way, count).unwrap();
            let search = |grant: u64, stop_at: Option<u64>| {
                let (mut budget, stop) = (Budget::new(grant), Stop::new());
                let mut work = Work::new(&mut budget, &stop);
                work.stop_at = stop_at;
                let found = lb.nearest_start_paid(&at_a, &[false], &mut work);
                (found, budget.used())
            };
            let (found, all) = search(u64::MAX, None);
            assert_eq!(found, lb.nearest_start(&at_a, &[false]));
            let n = count as u64 - 1;
            // the ring once, and every start against every station
            let tried = READ * (n + 1) + n * n.div_ceil(64);
            // then a pass over the ring at each end of the span and at least one between
            assert!(all >= tried + 3 * READ * n, "{count}: {all}");
            assert!((all - tried).is_multiple_of(READ * n), "{count}: {all}");
            assert!(search(all, None).0.is_ok());
            for at in [tried / 2, tried - 1, tried + READ * n / 2, all - 1] {
                let (short, used) = search(at, None);
                let e = short.unwrap_err();
                assert!(
                    matches!(e, SheetBlendError::Surface(SurfaceError::Exhausted(_))),
                    "{e}"
                );
                assert!(used <= at + READ, "{count}: {used} of {at}");
            }
            for at in [tried / 2, tried + READ * n / 2, all - READ] {
                let (ended, used) = search(u64::MAX, Some(at));
                let stopped = SheetBlendError::Surface(SurfaceError::Stopped);
                assert_eq!(ended.unwrap_err(), stopped);
                assert!(used < at + READ, "{count}: {used} at {at}");
            }
        }
    }
}
