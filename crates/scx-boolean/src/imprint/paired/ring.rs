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

use std::collections::BTreeMap;

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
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
        let mut arcs: BTreeMap<Face, BTreeMap<FaceId, Vec<_>>> = BTreeMap::new();
        for (s, &edge) in ff.sections.iter().zip(&self.sections) {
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
                arcs.entry(cut)
                    .or_default()
                    .entry(ring)
                    .or_default()
                    .push((edge, ends));
            }
        }
        if arcs.is_empty() {
            return Ok(());
        }
        for (i, s) in ff.sections.iter().enumerate() {
            if s.contact != Contact::Transversal || !matches!(s.curve, Curve::Line(_)) {
                continue;
            }
            let Some(&edge) = self.sections.get(i) else {
                continue;
            };
            let [a, b] = s.faces;
            for (on, other) in [((Side::A, a), (Side::B, b)), ((Side::B, b), (Side::A, a))] {
                let (Some(rings), Some(inside)) = (arcs.get(&on), kept(on.0)) else {
                    continue;
                };
                for (&ring, parts) in rings {
                    stop.check()?;
                    budget.charge(1 + parts.len() as u64)?;
                    let line = Listed {
                        edge,
                        on,
                        other,
                        faces: s.faces,
                    };
                    let Some(spans) = self.strip(&line, ring, inside, parts, budget, stop)? else {
                        continue;
                    };
                    let apart = spans.iter().filter(|p| p.gap.is_none()).count();
                    if apart == spans.len() || (apart > 0 && mixed == Mixed::Left) {
                        continue;
                    }
                    let mut current = edge;
                    for (i, span) in spans.iter().enumerate() {
                        let part = current;
                        // Never split at a vertex of a retained arc away from the flat.
                        if let Some(next) = spans.get(i + 1)
                            && (span.gap.is_some() || next.gap.is_some())
                        {
                            current = self.cut_section(&line, part, span.chord.max(), span.end)?;
                        }
                        if let Some(d) = span.gap {
                            self.fold(part, span.edge)?;
                            record_gap(&mut self.draft, span.edge, d)?;
                        }
                    }
                    break;
                }
            }
        }
        Ok(())
    }

    fn strip(
        &self,
        line: &Listed,
        ring: FaceId,
        inside: bool,
        parts: &[(EdgeId, [VertexId; 2])],
        budget: &mut Budget,
        stop: &Stop,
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
        if material_back(body, ring)? == (torus.sense().sign() > 0.0)
            || !g.uses().any(|u| {
                let e = u.edge();
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                ) && e.fins().any(|fin| fin.face == base)
            })
        {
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
        let Some(mut spans) = self.strip_spans(line.edge, parts, &strip) else {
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
            let a = span.chord.min();
            let b = span.chord.max();
            let (p, q) = if span.forward {
                (lc.point(a), lc.point(b))
            } else {
                (lc.point(b), lc.point(a))
            };
            let endpoint = |t, p| curve.point_about(Ivl::from(t), p).norm().hi;
            let ends = endpoint(interval.min(), p).max(endpoint(interval.max(), q));
            // Continuity covers every projection between the ends. For a missed
            // end the corresponding curve endpoint bounds the remaining tail.
            let had = recorded(g.accuracy.as_deref()).map_or(0.0, |a| a.length().mm());
            span.gap = if ends > zone || !ends.is_finite() {
                None
            } else if let Some(d) =
                curve.farthest_from_segment(interval.min(), interval.max(), p, q)
                && d <= zone
            {
                Some(d.max(ends).max(height).max(had))
            } else if curve
                .proved_near(interval, lc, &span.chord, zone, &[], budget, stop)
                .map_err(|e| curve_error(e, line))?
            {
                // A control point outside the zone need not put the curve outside.
                // The subdivided proof certifies only the requested upper bound.
                Some(zone.max(had))
            } else {
                None
            };
        }
        Ok(Some(spans))
    }

    fn strip_spans(
        &self,
        edge: EdgeId,
        parts: &[(EdgeId, [VertexId; 2])],
        strip: &Strip,
    ) -> Option<Vec<Span>> {
        let g = self.geometry(edge)?;
        let EdgeShape::Curve {
            curve: Curve::Line(l),
            interval,
        } = &g.shape
        else {
            return None;
        };
        let [mut v, last] = g.ends;
        if v == last || self.folded.binary_search(&edge).is_ok() {
            return None;
        }
        let chain = self.chain(parts, g.ends)?;
        let zone = self.doc.resolution().zone().mm();
        if zone >= strip.minor.lo {
            return None;
        }
        let mut from = interval.min();
        let mut spans = Vec::new();
        for edge in chain {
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
            let gap = strip.height(a, b).filter(|&h| h <= zone);
            spans.push(Span {
                edge,
                end,
                chord: Extent1d::new(from, to)?,
                forward,
                gap,
            });
            v = end;
            from = to;
        }
        Some(spans)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};

    use super::{Ivl, Plane, Point3, Strip, Torus, Vec3};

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
    }
}
