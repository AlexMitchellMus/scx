// Written for solidcorex. Apache-2.0.
//! A plane clipping a ring beside the circle where it runs into its tangent flat (#645).
//!
//! On the inside of that circle the two walls open towards the axis. The retained side
//! of the cutting plane must be that side. The height over the flat increases as the
//! radius decreases, so the walls cannot exchange order anywhere along the cut. The
//! opposite side, where they close, is discarded. This proves the order needed by
//! [`super::Build::paired`] without sampling the walls.
//!
//! Match the straight section to the whole chain on the torus, including a split at
//! its seam. Keep the torus edges and their pcurves. Where a seam divides the strip,
//! divide the straight section at the same vertex before folding. A remaining face
//! still needs the ordinary certified signed area in the loop walk.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::Contact;
use scx_surface::{Plane, Surface, Torus};

use super::{Build, Listed, curve_error, record_gap, recorded};
use crate::classify::material_back;
use crate::error::BooleanError;
use crate::faceface::FaceFace;
use crate::geom::Side;
use crate::mouth::Pinch;

type Face = (Side, FaceId);

/// How many entries of a list are looked at for one unit: a section, a cut or a fin is a few
/// words, where a unit is about a surface's enclosure.
const ENTRIES: u64 = 64;

/// The entries looked at so far, whatever list they are in. Each block of [`ENTRIES`] is paid
/// for, and the stop asked for, before its first is read.
struct Reads<'r> {
    seen: u64,
    budget: &'r mut Budget,
    stop: &'r Stop,
}

impl<'r> Reads<'r> {
    const fn new(budget: &'r mut Budget, stop: &'r Stop) -> Self {
        Self {
            seen: 0,
            budget,
            stop,
        }
    }

    /// Asked before `n` more entries are read. A large `n` is one request: the blocks it
    /// begins are paid for together and the stop asked for once, not at each block.
    fn read(&mut self, n: usize) -> Result<(), BooleanError> {
        let after = self.seen.saturating_add(n as u64);
        let units = after.div_ceil(ENTRIES) - self.seen.div_ceil(ENTRIES);
        if units > 0 {
            self.stop.check()?;
            self.budget.charge(units)?;
        }
        self.seen = after;
        Ok(())
    }
}

/// A torus section on a cutting face, seen from one of its ends.
struct Arc {
    ring: FaceId,
    edge: EdgeId,
    to: VertexId,
}

/// The torus sections on one cutting face, by each vertex they end at, in order.
#[derive(Default)]
struct Arcs(BTreeMap<VertexId, Vec<Arc>>);

impl Arcs {
    fn add(&mut self, ring: FaceId, edge: EdgeId, [a, b]: [VertexId; 2]) {
        self.0.entry(a).or_default().push(Arc { ring, edge, to: b });
        if a != b {
            self.0.entry(b).or_default().push(Arc { ring, edge, to: a });
        }
    }

    fn at(&self, v: VertexId) -> &[Arc] {
        self.0.get(&v).map_or(&[], Vec::as_slice)
    }

    /// The rings with a section at both `ends`, ascending.
    fn rings(
        &self,
        ends: [VertexId; 2],
        reads: &mut Reads<'_>,
    ) -> Result<BTreeSet<FaceId>, BooleanError> {
        let [first, last] = ends.map(|v| self.at(v));
        let mut found = [BTreeSet::new(), BTreeSet::new()];
        if !first.is_empty() && !last.is_empty() {
            for (set, list) in found.iter_mut().zip([first, last]) {
                for arc in list {
                    reads.read(1)?;
                    set.insert(arc.ring);
                }
            }
        }
        let [first, last] = found;
        Ok(first.intersection(&last).copied().collect())
    }

    /// The sections of `ring` from `ends[0]` to `ends[1]`: the one that joins them, else the
    /// only way along them, each vertex inside it one that
    /// `passes`. `None` where
    /// there is none.
    fn chain(
        &self,
        ring: FaceId,
        ends: [VertexId; 2],
        passes: impl Fn(VertexId) -> bool,
        reads: &mut Reads<'_>,
    ) -> Result<Option<Vec<EdgeId>>, BooleanError> {
        let starts = self.at(ends[0]);
        let mut only = None;
        let mut several = false;
        for arc in starts {
            reads.read(1)?;
            if arc.ring != ring {
                continue;
            }
            if arc.to == ends[1] {
                return Ok(Some(vec![arc.edge]));
            }
            several |= only.is_some();
            only = Some(arc);
        }
        let (Some(mut arc), false) = (only, several) else {
            return Ok(None);
        };
        let mut chain = vec![arc.edge];
        while arc.to != ends[1] {
            reads.read(1)?;
            // Two sections end here, so the walk never comes back to a vertex but the first.
            if arc.to == ends[0] || !passes(arc.to) {
                return Ok(None);
            }
            let next = self.at(arc.to).iter();
            let Some(on) = next.filter(|a| a.ring == ring).find(|a| a.edge != arc.edge) else {
                return Ok(None);
            };
            arc = on;
            chain.push(arc.edge);
        }
        Ok(Some(chain))
    }
}

/// What meets at the vertices of the cutting faces: how many ends of each face's cuts, by
/// whatever wall, and whether an operand's edge is divided there.
#[derive(Default)]
struct Meeting {
    cuts: BTreeMap<Face, BTreeMap<VertexId, usize>>,
    split: BTreeSet<VertexId>,
}

impl Meeting {
    /// Whether a chain on the face passes through `v`: an operand's edge is divided there (the
    /// ring's seam), and the chain's own two sections are all the cuts of the face that
    /// end there. Another wall's cut would branch the face there.
    fn passes(&self, on: Face, v: VertexId) -> bool {
        self.split.contains(&v) && self.cuts.get(&on).and_then(|c| c.get(&v)) == Some(&2)
    }
}

/// The inside branch of the tube, measured from its tangent plane. The section is a
/// graph over the straight cut. At distance s along it from the axis's projection,
/// rho² = d² + s², and height = r - sqrt(r² - (R - rho)²).
struct Strip {
    centre: Point3<Ivl>,
    along: Vec3<Ivl>,
    distance: Ivl,
    major: Ivl,
    minor: Ivl,
    error: Ivl,
}

impl Strip {
    fn new(torus: &Torus, base: &Plane, base_back: bool, clip: &Plane, back: bool) -> Option<Self> {
        let centre = torus.frame().origin().map(Ivl::from);
        let axis = torus.frame().z().as_vec().map(Ivl::from).unit()?;
        let n = clip.frame().z().as_vec();
        let outward = (if back { n } else { -n }).map(Ivl::from).unit()?;
        let flat = base.frame().z().as_vec().map(Ivl::from).unit()?;
        let major = Ivl::from(torus.major().mm());
        let minor = Ivl::from(torus.minor().mm());
        let lean = axis.dot(outward).mag();
        let tilt = axis.cross(flat).norm().hi;
        if !(lean <= gamma(64) && tilt <= gamma(64)) {
            return None;
        }
        let offset = (centre - base.frame().origin().map(Ivl::from)).dot(flat);
        // The flat must bound the same wedge as the torus, with material on
        // the side towards the centre of the tube.
        let height = if base_back { -offset } else { offset };
        let miss = (height - minor).mag();
        let size = major + minor;
        if !miss.is_finite() || miss > gamma(64) * size.hi {
            return None;
        }
        // Allow for the measured departure from exact tangency and both planes'
        // angular errors over the ring, including their effect on the radial reach.
        let error = Ivl::from(miss) + size * Ivl::from(lean + tilt + gamma(64));
        let d = (clip.frame().origin().map(Ivl::from) - centre).dot(outward);
        let distance = d + Ivl::new(-error.hi, error.hi);
        if !(distance.lo > (major - minor).hi && distance.hi < major.lo) {
            return None;
        }
        Some(Self {
            centre,
            along: axis.cross(outward).unit()?,
            distance,
            major,
            minor,
            error,
        })
    }

    /// [`Self::height`], `None` where it is not below `zone`: a strip exactly as high stays (D190).
    fn below(&self, a: Point3<Ivl>, b: Point3<Ivl>, zone: f64) -> Option<f64> {
        self.height(a, b).filter(|&h| h < zone)
    }

    /// The least radius is at the closest approach to the axis, possibly inside
    /// the span. The height bound includes that point even if neither end sees it.
    fn height(&self, a: Point3<Ivl>, b: Point3<Ivl>) -> Option<f64> {
        let s = |p: Point3<Ivl>| (p - self.centre).dot(self.along);
        let over = s(a).hull(s(b));
        let rho = (self.distance.square() + over.square()).sqrt();
        let e = self.major - rho;
        if !(e.hi > 0.0 && e.hi < self.minor.lo) {
            return None;
        }
        let gap = Ivl::new(0.0, e.hi).square();
        let h = gap / (self.minor + (self.minor.square() - gap).sqrt()) + self.error;
        h.is_finite().then_some(h.hi)
    }
}

/// A part of the straight section and the torus edge it lies beside.
struct Span {
    edge: EdgeId,
    end: VertexId,
    chord: Extent1d,
    forward: bool,
    gap: Option<f64>,
}

/// What to do with a strip that a seam divides into parts within the resolution and others.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Mixed {
    /// Its parts within the resolution are folded, the others stay.
    Parts,
    /// It is left whole to the sampled reader ([`Build::paired_read`]), which folds or keeps
    /// it by its samples as one.
    Left,
}

/// Whether the rule keeps, of the operand `ring`, its part in the other alone
/// (`Some(true)`, a common part's) or its part outside the other alone (`Some(false)`,
/// what is cut from), nothing of the other standing by itself. `None` for any other rule.
fn kept_inside(pinch: Pinch, ring: Side) -> Option<bool> {
    let other = ring.other();
    let clip = pinch.keeps_walls(other, false);
    let (inside, outside) = (
        pinch.keeps_walls(ring, true),
        pinch.keeps_walls(ring, false),
    );
    (!clip && inside != outside).then_some(inside)
}

impl Build<'_> {
    /// Folds the parts of each ring strip that are proved within the resolution. A strip
    /// with another part beside them is `mixed`'s.
    // perf: only a rule that keeps one side of a cut, and only the cutting planes with a
    // torus section. The hull test runs only along a connected, shallow strip.
    pub(super) fn ring_strips(
        &mut self,
        ff: &FaceFace,
        pinch: Option<Pinch>,
        mixed: Mixed,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let Some(pinch) = pinch else { return Ok(()) };
        let kept = |cut: Side| kept_inside(pinch, cut.other());
        if self.sections.len() < 2 || Side::BOTH.iter().all(|&s| kept(s).is_none()) {
            return Ok(());
        }
        let reads = &mut Reads::new(budget, stop);
        let mut arcs: BTreeMap<Face, Arcs> = BTreeMap::new();
        for (s, &edge) in ff.sections.iter().zip(&self.sections) {
            reads.read(1)?;
            if s.contact != Contact::Transversal || self.folded.binary_search(&edge).is_ok() {
                continue;
            }
            let [a, b] = s.faces;
            let (Some(f), Some(g)) = (self.ops.a.face(a), self.ops.b.face(b)) else {
                continue;
            };
            let (cut, ring) = match (f.surface(), g.surface()) {
                (Surface::Plane(_), Surface::Torus(_)) => ((Side::A, a), b),
                (Surface::Torus(_), Surface::Plane(_)) => ((Side::B, b), a),
                _ => continue,
            };
            if kept(cut.0).is_none() {
                continue;
            }
            if let Some(ends) = self.geometry(edge).map(|g| g.ends) {
                arcs.entry(cut).or_default().add(ring, edge, ends);
            }
        }
        if arcs.is_empty() {
            return Ok(());
        }
        let mut meeting: Option<Meeting> = None;
        for (i, s) in ff.sections.iter().enumerate() {
            reads.read(1)?;
            if s.contact != Contact::Transversal || !matches!(s.curve, Curve::Line(_)) {
                continue;
            }
            let Some(&edge) = self.sections.get(i) else {
                continue;
            };
            let [a, b] = s.faces;
            for (on, other) in [((Side::A, a), (Side::B, b)), ((Side::B, b), (Side::A, a))] {
                let (Some(list), Some(inside)) = (arcs.get(&on), kept(on.0)) else {
                    continue;
                };
                let Some(ends) = self.geometry(edge).map(|g| g.ends) else {
                    continue;
                };
                if ends[0] == ends[1] || self.folded.binary_search(&edge).is_ok() {
                    continue;
                }
                for ring in list.rings(ends, reads)? {
                    let meeting = match &mut meeting {
                        Some(m) => m,
                        none => none.insert(self.meeting(arcs.keys(), reads)?),
                    };
                    let passes = |v| meeting.passes(on, v);
                    let Some(chain) = list.chain(ring, ends, passes, reads)? else {
                        continue;
                    };
                    let line = Listed {
                        edge,
                        on,
                        other,
                        faces: s.faces,
                    };
                    let Some(spans) = self.strip(&line, ring, inside, chain, reads)? else {
                        continue;
                    };
                    let apart = spans.iter().filter(|p| p.gap.is_none()).count();
                    if apart == spans.len() || (apart > 0 && mixed == Mixed::Left) {
                        continue;
                    }
                    self.fold_strip(&line, &spans, meeting, reads)?;
                    break;
                }
            }
        }
        Ok(())
    }

    /// What meets at the vertices of the cutting faces `on`, each list read once.
    fn meeting<'f>(
        &self,
        on: impl Iterator<Item = &'f Face>,
        reads: &mut Reads<'_>,
    ) -> Result<Meeting, BooleanError> {
        let mut found = Meeting::default();
        for face in on {
            let list = self.cut.get(face).map_or(&[][..], Vec::as_slice);
            let count = found.cuts.entry(*face).or_default();
            for &edge in list {
                reads.read(1)?;
                for v in self.geometry(edge).into_iter().flat_map(|g| g.ends) {
                    *count.entry(v).or_default() += 1;
                }
            }
        }
        for pieces in self.edges.values() {
            reads.read(1)?;
            for piece in pieces {
                reads.read(1)?;
                found.split.extend(piece.ends);
            }
        }
        Ok(found)
    }

    /// Folds the parts of `line` proved within the resolution, `line` cut between a part that
    /// is and one that is not. Each fold and cut looks through the draft's lists of cuts, paid
    /// for before it in one request.
    fn fold_strip(
        &mut self,
        line: &Listed,
        spans: &[Span],
        meeting: &mut Meeting,
        reads: &mut Reads<'_>,
    ) -> Result<(), BooleanError> {
        // a cut adds a few entries
        let entries = self.cut_entries(reads)? + 8 * spans.len();
        let mut current = line.edge;
        for (i, span) in spans.iter().enumerate() {
            let part = current;
            // Never split at a vertex of a retained arc away from the flat.
            if let Some(next) = spans.get(i + 1)
                && (span.gap.is_some() || next.gap.is_some())
            {
                reads.read(entries)?;
                current = self.cut_section(line, part, span.chord.max(), span.end)?;
                for face in [line.on, line.other] {
                    if let Some(count) = meeting.cuts.get_mut(&face) {
                        *count.entry(span.end).or_default() += 2;
                    }
                }
            }
            if let Some(d) = span.gap {
                let ends = self.geometry(part).map(|g| g.ends);
                reads.read(entries)?;
                self.fold(part, span.edge)?;
                record_gap(&mut self.draft, span.edge, d)?;
                // The torus's edge stands in for the part on the flat, and was on the cutting
                // face before.
                if let Some(count) = meeting.cuts.get_mut(&line.on) {
                    for v in ends.into_iter().flatten() {
                        if let Some(n) = count.get_mut(&v) {
                            *n = n.saturating_sub(1);
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// How many entries the lists hold that [`Build::fold`] and [`Build::cut_section`] rewrite.
    fn cut_entries(&self, reads: &mut Reads<'_>) -> Result<usize, BooleanError> {
        let mut n = self.cuts.len() + self.sections.len() + self.folded.len() + self.made.len();
        for list in self.cut.values() {
            reads.read(1)?;
            n += list.len();
        }
        for list in self.given.values() {
            reads.read(1)?;
            n += list.len();
        }
        Ok(n)
    }

    fn strip(
        &self,
        line: &Listed,
        ring: FaceId,
        inside: bool,
        chain: Vec<EdgeId>,
        reads: &mut Reads<'_>,
    ) -> Result<Option<Vec<Span>>, BooleanError> {
        let (side, base) = line.other;
        let body = self.ops.of(side);
        let (Some(f), Some(g), Some(c)) = (
            body.face(base),
            body.face(ring),
            self.ops.of(line.on.0).face(line.on.1),
        ) else {
            return Ok(None);
        };
        let (Surface::Plane(plane), Surface::Torus(torus), Surface::Plane(clip)) =
            (f.surface(), g.surface(), c.surface())
        else {
            return Ok(None);
        };
        // The ring bounds material outside the tube, ending on this flat along
        // their common circle. A neighbouring face at the same height is not enough.
        if material_back(body, ring)? == (torus.sense().sign() > 0.0) {
            return Ok(None);
        }
        let Some(strip) = Strip::new(
            torus,
            plane,
            material_back(body, base)?,
            clip,
            material_back(self.ops.of(line.on.0), line.on.1)? == inside,
        ) else {
            return Ok(None);
        };
        if !share_a_circle(body, ring, base, reads)? {
            return Ok(None);
        }
        let Some(mut spans) = self.strip_spans(line.edge, chain, &strip, reads)? else {
            return Ok(None);
        };
        // Prove the bound on the actual trace, too. The analytic surface alone
        // does not bound the error of the fitted intersection at a seam.
        let zone = self.doc.resolution().zone().mm();
        let Some(straight) = self.geometry(line.edge) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve: lc, .. } = &straight.shape else {
            return Ok(None);
        };
        for span in &mut spans {
            let Some(height) = span.gap else { continue };
            let Some(g) = self.geometry(span.edge) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                return Ok(None);
            };
            let had = recorded(g.accuracy.as_deref()).map_or(0.0, |a| a.length().mm());
            span.gap = trace_gap(
                (curve, interval),
                (lc, span),
                zone,
                reads.budget,
                reads.stop,
            )
            .map_err(|e| curve_error(e, line))?
            .map(|d| d.max(height).max(had));
        }
        Ok(Some(spans))
    }

    /// The parts of the straight section `edge` beside each of `chain`'s, with the height
    /// over each. A unit is paid, and the stop asked for, before each part's enclosure.
    /// `None` where they do not follow each other along it.
    fn strip_spans(
        &self,
        edge: EdgeId,
        chain: Vec<EdgeId>,
        strip: &Strip,
        reads: &mut Reads<'_>,
    ) -> Result<Option<Vec<Span>>, BooleanError> {
        let Some(g) = self.geometry(edge) else {
            return Ok(None);
        };
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } = &g.shape
        else {
            return Ok(None);
        };
        let [mut v, last] = g.ends;
        let zone = self.doc.resolution().zone().mm();
        if zone >= strip.minor.lo {
            return Ok(None);
        }
        let mut from = interval.min();
        let mut spans = Vec::new();
        for edge in chain {
            reads.stop.check()?;
            reads.budget.charge(1)?;
            let part = || {
                let g = self.geometry(edge)?;
                let forward = g.ends[0] == v;
                let end = if forward { g.ends[1] } else { g.ends[0] };
                let to = if end == last {
                    interval.max()
                } else {
                    let p = self.draft.vertex(end)?.point();
                    (p - l.origin()).dot(l.direction()) / l.direction().length_squared()
                };
                if !(from < to && to <= interval.max()) || (end != last && to == interval.max()) {
                    return None;
                }
                let (a, b) = (l.point_over(Ivl::from(from)), l.point_over(Ivl::from(to)));
                Some(Span {
                    edge,
                    end,
                    chord: Extent1d::new(from, to)?,
                    forward,
                    gap: strip.below(a, b, zone),
                })
            };
            let Some(span) = part() else {
                return Ok(None);
            };
            v = span.end;
            from = span.chord.max();
            spans.push(span);
        }
        Ok(Some(spans))
    }
}

/// Whether a circle of `ring`'s boundary is `base`'s too.
fn share_a_circle(
    body: &Brep,
    ring: FaceId,
    base: FaceId,
    reads: &mut Reads<'_>,
) -> Result<bool, BooleanError> {
    let Some(face) = body.face(ring) else {
        return Ok(false);
    };
    for l in face.loops() {
        reads.read(1)?;
        for u in l.uses() {
            reads.read(1)?;
            let e = u.edge();
            let EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            } = e.shape()
            else {
                continue;
            };
            for fin in e.fins() {
                reads.read(1)?;
                if fin.face == base {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// How far the trace `curve` over `interval` is proved to stand from the part `span` of the
/// straight section `line`, the ends included. `None` where that is not proved within `zone`.
///
/// The hull is measured against the segment between the line's rounded ends. The true part
/// stands no farther from that segment than its own ends do from their roundings, which is
/// added. Continuity covers every projection between the ends. For a missed end the
/// corresponding curve endpoint bounds the remaining tail.
fn trace_gap(
    (curve, interval): (&Curve, &Extent1d),
    (line, span): (&Curve, &Span),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    let mut at = [span.chord.min(), span.chord.max()];
    if !span.forward {
        at.reverse();
    }
    let rounded = at.map(|t| line.point(t));
    let (mut ends, mut off) = (0.0_f64, 0.0_f64);
    for ((s, t), p) in [interval.min(), interval.max()]
        .into_iter()
        .zip(at)
        .zip(rounded)
    {
        let on = line.point_about(Ivl::from(t), p);
        let end = (curve.point_about(Ivl::from(s), p) - on).norm().hi;
        let on = on.norm().hi;
        if !(end <= zone && on < zone) {
            return Ok(None);
        }
        ends = ends.max(end);
        off = off.max(on);
    }
    let near = curve.near_segment(interval, rounded, round_down(zone - off), budget, stop)?;
    Ok(near.map(|d| round_up(d + off).min(zone).max(ends)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc as Shared;
    use std::sync::atomic::{AtomicU64, Ordering};

    use scx_brep::{Document, EdgeGeom, VertexRecord};
    use scx_curve::Line;
    use scx_num::cert::Proofs;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::made::block;

    use super::*;
    use crate::cells::{Faces, Membership, Rule};
    use crate::faceface::Section;
    use crate::geom::Operands;
    use crate::imprint::Piece;

    #[test]
    fn a_height_not_proved_within_the_zone_cannot_fold() {
        let centre = Point3::new(0.0, 0.0, 1.0);
        let ring = Torus::new(
            Frame::new(centre, Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(6.0),
            Length::from_mm(1.0),
            Sense::Reversed,
        )
        .unwrap();
        let zone = Resolution::DEFAULT.zone().mm();
        let limit = (zone * (2.0 - zone)).sqrt();
        let upper = |over: f64| {
            let d = 6.0 - over;
            let y = (over * (12.0 - over)).sqrt();
            let at = |s| Point3::new(d, s, 0.0);
            let clip = Plane::new(Frame::new(at(0.0), Vec3::X, Vec3::Y).unwrap());
            let base = Plane::new(Frame::WORLD);
            let strip = Strip::new(&ring, &base, false, &clip, true).unwrap();
            // The ends have zero height. The maximum is in the interior.
            strip
                .height(at(-y).map(Ivl::from), at(y).map(Ivl::from))
                .unwrap()
        };
        assert!(upper(limit - 1e-8) < zone);
        assert!(upper(limit) > zone);
        assert!(upper(limit + 1e-8) > zone);
        // exactly as high as the zone is not below it (D190)
        let clip = Plane::new(Frame::new(Point3::new(5.99, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap());
        let strip = Strip::new(&ring, &Plane::new(Frame::WORLD), false, &clip, true).unwrap();
        let ends = [-0.1, 0.1].map(|s| Point3::new(5.99, s, 0.0).map(Ivl::from));
        let h = strip.height(ends[0], ends[1]).unwrap();
        assert_eq!(strip.below(ends[0], ends[1], h), None);
        assert_eq!(strip.below(ends[0], ends[1], h.next_up()), Some(h));
    }

    fn go() -> (Budget, Stop) {
        (Budget::unlimited(), Stop::new())
    }

    fn line(a: Point3, b: Point3) -> Curve {
        Curve::Line(Line::through(a, b).unwrap())
    }

    /// Two arcs of one ring meet at `v1`, where the ring's seam ends. With nothing else there
    /// they are one chain. Another wall's section of the cutting face from `v1` branches it,
    /// though the ring has two arcs there and the operand's edge is divided there all the same.
    #[test]
    fn a_chain_passes_a_seam_but_no_vertex_another_wall_s_cut_ends_at() {
        let doc = Document::default();
        let unit = || {
            let sides = [Length::from_mm(1.0); 3];
            block(&Frame::WORLD, sides, &doc).unwrap().body
        };
        let (a, other) = (unit(), unit());
        let on = (Side::A, a.faces().next().unwrap().id());
        let ring = other.faces().next().unwrap().id();
        for (branch, split) in [(false, true), (true, true), (false, false)] {
            let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
            let at = [0.0, 1.0, 2.0, 1.0].map(|x| Point3::new(x, x * (2.0 - x), 0.0));
            let at = [at[0], at[1], at[2], Point3::new(1.0, 5.0, 0.0)];
            let v = at.map(|p| b.draft.add_vertex(VertexRecord::new(p)).unwrap());
            let mut cut = |i: usize, j: usize| {
                let (p, q) = (*at.get(i).unwrap(), *at.get(j).unwrap());
                let ends = [*v.get(i).unwrap(), *v.get(j).unwrap()];
                let shape = EdgeShape::Curve {
                    curve: line(p, q),
                    interval: Extent1d::new(0.0, (q - p).length()).unwrap(),
                };
                let e = b.draft.add_edge(EdgeGeom::new(shape, ends)).unwrap();
                b.cut.entry(on).or_default().push(e);
                (e, ends)
            };
            // one along the chain, one against it, and the straight section over both
            let (first, second) = (cut(0, 1), cut(2, 1));
            cut(0, 2);
            if branch {
                cut(1, 3);
            }
            if split {
                let piece = Piece {
                    edge: EdgeId::from_raw(8),
                    reversed: false,
                    shared: false,
                    t: None,
                    ends: [v[1], v[3]],
                };
                b.edges.insert((Side::B, EdgeId::from_raw(7)), vec![piece]);
            }
            let mut arcs = Arcs::default();
            arcs.add(ring, first.0, first.1);
            arcs.add(ring, second.0, second.1);
            let ends = [v[0], v[2]];
            let (mut budget, stop) = go();
            let reads = &mut Reads::new(&mut budget, &stop);
            let meeting = b.meeting([on].iter(), reads).unwrap();
            // each cut, each operand edge and its piece
            assert_eq!(reads.seen, 3 + u64::from(branch) + 2 * u64::from(split));
            let rings = arcs.rings(ends, reads).unwrap();
            assert_eq!(rings, BTreeSet::from([ring]));
            let passes = |v| meeting.passes(on, v);
            let chain = arcs.chain(ring, ends, passes, reads).unwrap();
            let want = (split && !branch).then(|| vec![first.0, second.0]);
            assert_eq!(chain, want, "branch {branch}, split {split}");
        }
    }

    /// A chain of many arcs is paid for as it is walked, and a stop inside the walk ends it.
    #[test]
    fn a_long_chain_ends_with_its_budget_or_a_stop() {
        let (n, ring) = (500_u32, FaceId::from_raw(1));
        let mut arcs = Arcs::default();
        for i in 0..n {
            let ends = [i, i + 1].map(VertexId::from_raw);
            arcs.add(ring, EdgeId::from_raw(i), ends);
        }
        let ends = [0, n].map(VertexId::from_raw);
        // What the walk answers, the units it took and the vertices it asked about; a stop is
        // asked for at the `halt`th.
        let walk = |limit: u64, halt: u64| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let asked = AtomicU64::new(0);
            let passes = |_| {
                if asked.fetch_add(1, Ordering::Relaxed) + 1 == halt {
                    stop.set();
                }
                true
            };
            let got = arcs.chain(ring, ends, passes, &mut Reads::new(&mut budget, &stop));
            (got, budget.used(), asked.into_inner())
        };
        let (got, used, _) = walk(u64::MAX, 0);
        assert_eq!((got.unwrap().unwrap().len(), used), (500, 8));
        // A unit is a block of 64. The first holds the start and 63 vertices.
        for limit in [0, 1, 2, 7] {
            let (got, _, asked) = walk(limit, 0);
            assert!(
                matches!(got, Err(BooleanError::Exhausted { .. })),
                "{got:?}"
            );
            assert_eq!(asked, (64 * limit).saturating_sub(1), "{limit}");
        }
        let (got, _, asked) = walk(u64::MAX, 3);
        assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
        assert_eq!(asked, 63);
    }

    /// Many sections and no torus among them: they are paid for a block at a time before they
    /// are read, and a stop asked before ends it with nothing charged.
    #[test]
    fn sections_that_make_no_strip_are_paid_for() {
        let doc = Document::default();
        let sides = [Length::from_mm(1.0); 3];
        let made = block(&Frame::WORLD, sides, &doc).unwrap().body;
        let ops = Operands { a: &made, b: &made };
        let face = made.faces().next().unwrap().id();
        let section = Section {
            faces: [face, face],
            curve: line(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)),
            t: Extent1d::new(0.0, 1.0).unwrap(),
            contact: Contact::Transversal,
            ends: None,
            pcurves: [None, None],
            stated: None,
            gaps: [None, None],
            near: Length::from_mm(0.0),
            near_faces: false,
            sampled: None,
        };
        let both = |m| m == Membership::BOTH;
        let pinch = Pinch::of(&Rule {
            solid: &both,
            faces: Faces::Boundary,
        });
        // Fewer than two sections make no strip, and nothing is read.
        for (n, units) in [(1, 0), (2, 1), (64, 1), (65, 2), (133, 3)] {
            let ff = FaceFace {
                sections: vec![section.clone(); n],
                ..FaceFace::default()
            };
            let mut b = Build::new(ops, doc, Proofs::Prove);
            b.sections = vec![made.edges().next().unwrap().id(); n];
            let mut run = |budget: &mut Budget, stop: &Stop| {
                b.ring_strips(&ff, pinch, Mixed::Parts, budget, stop)
            };
            let (mut budget, stop) = go();
            run(&mut budget, &stop).unwrap();
            assert_eq!(budget.used(), units, "{n}");
            for limit in 0..units {
                let mut budget = Budget::new(limit);
                let e = run(&mut budget, &stop);
                assert!(matches!(e, Err(BooleanError::Exhausted { .. })), "{e:?}");
                // the block refused, and none after it
                assert_eq!(budget.used(), limit + 1, "{n}");
            }
            stop.set();
            let mut budget = Budget::unlimited();
            let e = run(&mut budget, &stop);
            assert_eq!(
                matches!(e, Err(BooleanError::Cancelled)),
                units > 0,
                "{e:?}"
            );
            assert_eq!(budget.used(), 0, "{n}");
        }
    }

    /// Entries are counted over every list, a unit for each block of 64 begun.
    #[test]
    fn each_block_of_entries_is_paid_for_before_its_first() {
        let used = |limit: u64, reads: &[usize]| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut r = Reads::new(&mut budget, &stop);
            let done = reads.iter().try_for_each(|&n| r.read(n)).is_ok();
            (done, budget.used())
        };
        for (reads, units) in [
            (&[1][..], 1),
            (&[64], 1),
            (&[65], 2),
            (&[1, 63], 1),
            (&[1, 63, 1], 2),
            (&[640], 10),
        ] {
            assert_eq!(used(units, reads), (true, units), "{reads:?}");
            assert!(!used(units - 1, reads).0, "{reads:?}");
        }
        assert_eq!(used(0, &[]), (true, 0));
        assert_eq!(used(0, &[0]), (true, 0));
    }

    /// A strip of two parts, the first within the resolution: the straight section is cut at
    /// the seam and its first part folded. With the grant one unit short of the cut nothing is
    /// changed, and one short of the fold the cut is made and the fold is not.
    #[test]
    fn a_mixed_strip_is_not_cut_or_folded_before_it_is_paid_for() {
        let doc = Document::default();
        let sides = [Length::from_mm(1.0); 3];
        let made = block(&Frame::WORLD, sides, &doc).unwrap().body;
        let ops = Operands { a: &made, b: &made };
        let mut faces = made.faces().map(scx_brep::Face::id);
        let (fa, fb) = (faces.next().unwrap(), faces.next().unwrap());
        // Whether the section was cut, whether its first part was folded, and the units taken.
        let run = |limit: u64| {
            let mut b = Build::new(ops, doc, Proofs::Prove);
            let at = [0.0, 1.0, 3.0].map(|x| Point3::new(x, 0.0, 0.0));
            let v = at.map(|p| b.draft.add_vertex(VertexRecord::new(p)).unwrap());
            let mut edge = |i: usize, j: usize| {
                let (p, q) = (*at.get(i).unwrap(), *at.get(j).unwrap());
                let shape = EdgeShape::Curve {
                    curve: line(p, q),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let ends = [*v.get(i).unwrap(), *v.get(j).unwrap()];
                b.draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
            };
            let (long, arcs) = (edge(0, 2), [edge(0, 1), edge(1, 2)]);
            let on = (Side::A, fa);
            b.cut.insert(on, vec![long, arcs[0], arcs[1]]);
            b.cut.insert((Side::B, fb), vec![long]);
            // enough entries that each edit begins a block
            b.made = vec![arcs[1]; 100];
            let span = |k: usize, from, to, gap| Span {
                edge: *arcs.get(k).unwrap(),
                end: *v.get(k + 1).unwrap(),
                chord: Extent1d::new(from, to).unwrap(),
                forward: true,
                gap,
            };
            let third = 1.0 / 3.0;
            let spans = [span(0, 0.0, third, Some(1e-6)), span(1, third, 1.0, None)];
            let listed = Listed {
                edge: long,
                on,
                other: (Side::B, fb),
                faces: [fa, fb],
            };
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let reads = &mut Reads::new(&mut budget, &stop);
            let done = b.fold_strip(&listed, &spans, &mut Meeting::default(), reads);
            let short = matches!(done, Err(BooleanError::Exhausted { .. }));
            assert!(done.is_ok() || short, "{done:?}");
            // cut: a new edge on both faces; folded: the first part gone
            let cut = b.cut.get(&(Side::B, fb)).unwrap().len() == 2;
            let whole = b.geometry(long).map(|g| g.ends) == Some([v[0], v[2]]);
            assert_eq!(whole, !cut);
            let folded = b.geometry(long).is_none();
            assert_eq!(b.folded.contains(&arcs[0]), folded);
            (cut, folded, budget.used())
        };
        // Two lists are counted, then 120 entries a time: 104 in the lists and 16 for the cuts.
        assert_eq!(run(u64::MAX), (true, true, 4));
        assert_eq!(run(0), (false, false, 1));
        assert_eq!(run(1), (false, false, 2));
        assert_eq!(run(2), (true, false, 4));
        assert_eq!(run(3), (true, false, 4));
        assert_eq!(run(4), (true, true, 4));
    }

    /// Parts too high to fold are paid for one by one all the same, the stop asked for first.
    #[test]
    fn a_strip_whose_every_part_is_too_high_ends_with_its_budget_or_a_stop() {
        let doc = Document::default();
        let sides = [Length::from_mm(1.0); 3];
        let made = block(&Frame::WORLD, sides, &doc).unwrap().body;
        let mut b = Build::new(Operands { a: &made, b: &made }, doc, Proofs::Prove);
        let ring = Torus::new(
            Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(6.0),
            Length::from_mm(1.0),
            Sense::Reversed,
        )
        .unwrap();
        let at = |s: f64| Point3::new(5.5, s, 0.0);
        let clip = Plane::new(Frame::new(at(0.0), Vec3::X, Vec3::Y).unwrap());
        let strip = Strip::new(&ring, &Plane::new(Frame::WORLD), false, &clip, true).unwrap();
        let n = 8_u32;
        let place = |i: u32| at(f64::from(i) * 0.125 - 0.5);
        let v: Vec<VertexId> = (0..=n)
            .map(|i| b.draft.add_vertex(VertexRecord::new(place(i))).unwrap())
            .collect();
        let mut edge = |i: u32, j: u32| {
            let shape = EdgeShape::Curve {
                curve: line(place(i), place(j)),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            let ends = [i, j].map(|k| *v.get(k as usize).unwrap());
            b.draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let long = edge(0, n);
        let chain: Vec<EdgeId> = (0..n).map(|i| edge(i, i + 1)).collect();
        let run = |budget: &mut Budget, stop: &Stop| {
            b.strip_spans(long, chain.clone(), &strip, &mut Reads::new(budget, stop))
        };
        let (mut budget, stop) = go();
        let spans = run(&mut budget, &stop).unwrap().unwrap();
        assert_eq!((spans.len(), budget.used()), (8, 8));
        assert!(spans.iter().all(|s| s.gap.is_none()));
        for limit in [0, 1, 7] {
            let mut budget = Budget::new(limit);
            let short =
                run(&mut budget, &stop).is_err_and(|e| matches!(e, BooleanError::Exhausted { .. }));
            assert!(short, "{limit}");
            assert_eq!(budget.used(), limit + 1);
        }
        stop.set();
        let (mut budget, _) = go();
        let stopped = run(&mut budget, &stop).is_err_and(|e| matches!(e, BooleanError::Cancelled));
        assert!(stopped);
        assert_eq!(budget.used(), 0);
    }

    /// `x(t) = far + t` from `t = 1e-6`: far out its point there is rounded by as much, so a
    /// trace within the zone of the rounded segment may stand past it from the line.
    #[test]
    fn a_trace_is_measured_from_the_line_and_not_from_its_rounded_ends() {
        let zone = Resolution::DEFAULT.zone().mm();
        // The gap, and how far the trace's hull is from the segment of the rounded ends.
        let measured = |far: f64, start: f64, bow: f64, zone: f64| {
            let at = |x: f64| Point3::new(x, 0.0, 0.0);
            let (o, end) = (at(far), 8.0);
            // one along x for each unit of its parameter
            let straight = line(o, at(far + 1.0));
            let span = Span {
                edge: EdgeId::from_raw(1),
                end: VertexId::from_raw(1),
                chord: Extent1d::new(1e-6, end).unwrap(),
                forward: true,
                gap: None,
            };
            let net = [
                [start, 0.0, 0.0],
                [far + 4.0, bow, 0.0],
                [far + end, 0.0, 0.0],
            ];
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let trace = NurbsCurve::new(knots, net.to_vec(), None).unwrap();
            let trace = Curve::Nurbs(Shared::new(trace));
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let ends = [1e-6, end].map(|t| straight.point(t));
            let hull = trace.farthest_from_segment(0.0, 1.0, ends[0], ends[1]);
            let (mut budget, stop) = go();
            let gap = trace_gap(
                (&trace, &over),
                (&straight, &span),
                zone,
                &mut budget,
                &stop,
            );
            (gap.unwrap(), hull.unwrap())
        };
        let gap = |far, start, bow| measured(far, start, bow, zone).0;
        // Five steps below the rounded start is within the zone of it, 1.054e-5 from the true
        // one.
        let far = f64::from(1_u32 << 17) * f64::from(1_u32 << 17);
        let step = far - far.next_down();
        assert_eq!((far + 1e-6, 5.0 * step), (far, 9.536_743_164_062_5e-6));
        assert_eq!(gap(far, far - 5.0 * step, 0.0), None);
        // With room for the rounding of the hull out there, the start's own rounding is added to
        // the hull's distance from the segment.
        let (d, hull) = measured(far, far - 5.0 * step, 0.0, 1e-3);
        assert!(d.unwrap() >= hull + 1e-6, "{d:?} {hull}");
        // near the origin the start is where it is said to be
        let d = gap(0.0, 1e-6 - 9.5e-6, 0.0).unwrap();
        assert!((d - 9.5e-6).abs() < 1e-12, "{d}");
        assert_eq!(gap(0.0, 1e-6 - 1.05e-5, 0.0), None);
        // The middle pole stands past the zone, the curve half as far: told by halving, near
        // and far. Past the zone itself it is not.
        for far in [0.0, 1e6] {
            let d = gap(far, far, 1.5 * zone).unwrap();
            assert!(d >= 0.75 * zone && d <= zone, "{d}");
            assert_eq!(gap(far, far, 2.1 * zone), None);
        }
    }
}
