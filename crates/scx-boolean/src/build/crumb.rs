// Written for solidcorex. Apache-2.0.
//! Crumbs of a face taken to a corner (PF10170; Brett's 12-12 sub-resolution ruling: under the
//! resolution is gone, with a warning, never refused).
//!
//! A tool's flat side may lie on a flat side of its target and stand up to the resolution off it: a
//! trim whose side is at `1e-5` over a box's bottom. The two bodies' corners there are then up to
//! `sqrt(2)` resolutions apart, two places to the merge ([`crate::points`]), though the tool's corner
//! lies on two of the box's edges, each less than the resolution from the box's corner. The box's
//! third face there is left with a crumb between the two corners, bounded by those two pieces of
//! edge alone. No body holds an edge that short, so the finish refused the whole result
//! ([`crate::error::BooleanRefusal::ShorterThanResolution`]). The two pieces part by more than the resolution at
//! their ends, so they are no lens either ([`super::lens`]).
//!
//! A crumb is a plane face of the result with one loop, no edge of it reaching farther than twice the
//! resolution, and one at least that the finish refuses as too short ([`Draft::edge_short`]). Not every
//! one: a side at the resolution itself is over it or not by its last bits. A result without a short edge
//! is not touched, and the lenses are taken first ([`super::lens`]), so only a result the finish would
//! refuse changes. Crumbs that meet, along an edge or at a corner, go together or not at all, so no order
//! of the faces counts. They go to one vertex where
//!
//! - they are one patch without a hole, and not a body's whole boundary (its corners less its edges
//!   plus its faces are 1);
//! - all their edges, each enclosed along its whole length, and the ends of the other edges there lie
//!   within the resolution of the vertex: a spread of twice it, the merge's own cap;
//! - every loop beside them keeps at least three edges the finish takes, and passes the vertex once.
//!   So a wall that is thin all along, whose sides would close up, is refused as before (`PF1574`);
//! - no other vertex is within the coincidence of the new one.
//!
//! Else nothing is changed, and the finish refuses the result. The vertex records how far the farthest
//! of what it stands for is, and the removal is named and recorded as a corner's is
//! ([`Imprint::record_reached`](crate::imprint::Imprint::record_reached)).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Raise, Removal, Warning, WarningKind};
use scx_brep::{Document, Draft, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_num::budget::Stop;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use super::defect;
use crate::error::BooleanError;
use crate::imprint::{ball_removed, measured};

/// The fewest edges a loop beside a crumb keeps.
const LEAST: usize = 3;

/// Takes every crumb of `draft` that may go to a corner there (module docs). Gives each face gone with a face beside
/// it, and adds the warnings. One with an edge the operation `raised` stays: the report names that edge.
///
/// # Errors
///
/// A stop asked, and a draft that does not hold its own entities (a defect).
// perf: the distance of its two vertices for each edge, and the finish's measure of an edge only where that is
// within their reach; nothing more where no edge is short.
pub(super) fn close(
    draft: &mut Draft,
    doc: Document,
    raised: &[Raise],
    warnings: &mut Vec<Warning>,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, FaceId>, BooleanError> {
    let mut gone = BTreeMap::new();
    let short = short_edges(draft, doc);
    if short.is_empty() {
        return Ok(gone);
    }
    for faces in patches(draft, &short, doc) {
        stop.check()?;
        let Some(patch) = Patch::read(draft, faces, &short, doc) else {
            continue;
        };
        let named = |r: &Raise| matches!(r.entity, Entity::Edge(e) if patch.edges.contains(&e));
        if raised.iter().any(named) {
            continue;
        }
        let across = *patch.beside.first().ok_or_else(defect)?;
        gone.extend(patch.faces.iter().map(|&f| (f, across)));
        patch.close(draft, doc, warnings)?;
    }
    Ok(gone)
}

/// The accuracy vertex `v` records, in mm.
fn accuracy(draft: &Draft, v: VertexId) -> Option<f64> {
    let rec = draft.vertex(v)?.record();
    Some(rec.accuracy.as_deref().map_or(0.0, |a| a.acc.length().mm()))
}

/// The edges between two vertices that the finish refuses as too short.
fn short_edges(draft: &Draft, doc: Document) -> BTreeSet<EdgeId> {
    let zone = doc.resolution().zone().mm();
    let near = |e: &scx_brep::Edge<'_, scx_brep::Drafting<'_>>| -> Option<bool> {
        let geom = e.geometry();
        let [a, b] = geom.ends;
        let (p, q) = (draft.vertex(a)?.point(), draft.vertex(b)?.point());
        let own = geom.accuracy.as_deref();
        let own = own.map_or(0.0, |r| r.acc.length().mm()).max(zone);
        // the edge's ends stand off its vertices by no more than their records and its own
        let off = accuracy(draft, a)?.max(zone) + accuracy(draft, b)?.max(zone);
        Some(a != b && p.distance(q) <= 3.0 * own + off)
    };
    draft
        .edges()
        .filter(|e| near(e) == Some(true))
        .map(scx_brep::Edge::id)
        .filter(|&e| draft.edge_short(e, &doc).is_some())
        .collect()
}

/// Whether `x` is over `limit`; not a number is.
fn past(x: f64, limit: f64) -> bool {
    x.is_nan() || x > limit
}

/// The vertices of `edges`.
fn ends_of(draft: &Draft, edges: impl IntoIterator<Item = EdgeId>) -> BTreeSet<VertexId> {
    edges
        .into_iter()
        .filter_map(|e| draft.edge(e))
        .flat_map(|e| e.geometry().ends)
        .collect()
}

/// Whether `edge` stays within twice the resolution of its start.
fn small(draft: &Draft, edge: EdgeId, doc: Document) -> bool {
    let within = || {
        let e = draft.edge(edge)?;
        let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
            return None;
        };
        let from = curve.point(interval.min());
        let (hull, _) = curve.hull_points(interval.min(), interval.max())?;
        let reach = 2.0 * doc.resolution().zone().mm();
        Some(hull.iter().all(|p| p.distance(from) <= reach))
    };
    within() == Some(true)
}

/// The plane faces bounded by one loop of small edges, one of them `short`, those that meet at a vertex
/// together.
fn patches(draft: &Draft, short: &BTreeSet<EdgeId>, doc: Document) -> Vec<BTreeSet<FaceId>> {
    let mut out: Vec<(BTreeSet<FaceId>, BTreeSet<VertexId>)> = Vec::new();
    for f in draft.faces() {
        let [one] = f.record().loops.as_slice() else {
            continue;
        };
        if !matches!(f.surface(), Surface::Plane(_))
            || !one.uses.iter().any(|u| short.contains(&u.edge))
            || !one.uses.iter().all(|u| small(draft, u.edge, doc))
        {
            continue;
        }
        let mut faces = BTreeSet::from([f.id()]);
        let mut at = ends_of(draft, one.uses.iter().map(|u| u.edge));
        out.retain(|(more, corners)| {
            let apart = corners.is_disjoint(&at);
            if !apart {
                faces.extend(more);
                at.extend(corners);
            }
            apart
        });
        out.push((faces, at));
    }
    out.into_iter().map(|(faces, _)| faces).collect()
}

/// Crumbs that meet, and the vertex they go to.
struct Patch {
    faces: BTreeSet<FaceId>,
    edges: BTreeSet<EdgeId>,
    corners: BTreeSet<VertexId>,
    /// The faces that lose an edge to them.
    beside: BTreeSet<FaceId>,
    at: Point3,
    /// The farthest from `at` that anything the vertex stands for is, in mm.
    gap: f64,
}

impl Patch {
    /// The crumbs `faces` as one patch, or `None` where they may not go (module docs).
    fn read(
        draft: &Draft,
        faces: BTreeSet<FaceId>,
        short: &BTreeSet<EdgeId>,
        doc: Document,
    ) -> Option<Self> {
        let zone = doc.resolution().zone().mm();
        let mut edges = BTreeSet::new();
        for &f in &faces {
            edges.extend(draft.face(f)?.uses().map(|u| u.record().edge));
        }
        let corners = ends_of(draft, edges.iter().copied());
        if corners.len() + faces.len() != edges.len() + 1 {
            return None;
        }
        let mut beside = BTreeSet::new();
        for &e in &edges {
            let fins: Vec<FaceId> = draft.edge(e)?.fins().map(|f| f.face).collect();
            let &[f, g] = fins.as_slice() else {
                return None;
            };
            if f == g {
                return None;
            }
            beside.extend([f, g].into_iter().filter(|f| !faces.contains(f)));
        }
        if !passed_once(draft, &faces, (&edges, short), &corners)? {
            return None;
        }

        // what the vertex will stand for: the edges gone, and the ends of the others there
        let mut points: Vec<Point3> = Vec::new();
        let mut rounding = 0.0_f64;
        for e in draft.edges() {
            let on = e.geometry().ends.map(|v| corners.contains(&v));
            if on == [false; 2] {
                continue;
            }
            let Some(EdgeShape::Curve { curve, interval }) = e.shape() else {
                return None;
            };
            if edges.contains(&e.id()) {
                let (hull, by) = curve.hull_points(interval.min(), interval.max())?;
                points.extend(hull);
                rounding = rounding.max(by);
            } else {
                if on == [true; 2] {
                    return None;
                }
                let end = if on[0] {
                    interval.min()
                } else {
                    interval.max()
                };
                points.push(curve.point(end));
            }
        }
        let own: Vec<(Point3, f64)> = corners
            .iter()
            .map(|&v| Some((draft.vertex(v)?.point(), accuracy(draft, v)?)))
            .collect::<Option<_>>()?;
        points.extend(own.iter().map(|&(p, _)| p));
        let at = middle(&points)?;
        let far =
            points.iter().map(|p| p.distance(at)).fold(0.0, f64::max) + rounding * 3.0_f64.sqrt();
        if past(far, zone) {
            return None;
        }
        let gap = own
            .iter()
            .map(|&(p, by)| p.distance(at) + by)
            .fold(far, f64::max);
        if past(gap, 2.0 * zone) {
            return None;
        }
        for v in draft.vertices().filter(|v| !corners.contains(&v.id())) {
            let reach = accuracy(draft, v.id())?.max(gap).max(zone);
            let off = v.point().distance(at);
            if off.is_nan() || off <= reach {
                return None;
            }
        }
        Some(Self {
            faces,
            edges,
            corners,
            beside,
            at,
            gap,
        })
    }

    /// Takes the patch out of `draft`, its corners one vertex, the first of them.
    fn close(
        &self,
        draft: &mut Draft,
        doc: Document,
        warnings: &mut Vec<Warning>,
    ) -> Result<(), BooleanError> {
        for &f in &self.faces {
            draft.remove_face(f).ok_or_else(defect)?;
            warnings.push(Warning {
                entity: Entity::Face(f),
                kind: WarningKind::FeatureRemoved {
                    how: Removal::Collapsed,
                },
            });
        }
        for &f in &self.beside {
            draft
                .edit_face(f, |rec| {
                    for l in &mut rec.loops {
                        l.uses.retain(|u| !self.edges.contains(&u.edge));
                    }
                })
                .ok_or_else(defect)?;
        }
        for &e in &self.edges {
            draft.remove_edge(e).ok_or_else(defect)?;
        }
        let &kept = self.corners.first().ok_or_else(defect)?;
        let moved: Vec<EdgeId> = draft
            .edges()
            .filter(|e| e.geometry().ends.iter().any(|v| self.corners.contains(v)))
            .map(scx_brep::Edge::id)
            .collect();
        for e in moved {
            let geom = draft.edge_mut(e).ok_or_else(defect)?;
            for v in &mut geom.ends {
                if self.corners.contains(v) {
                    *v = kept;
                }
            }
        }
        let rec = draft.vertex_mut(kept).ok_or_else(defect)?;
        rec.point = self.at;
        scx_brep::op::rewrite(
            &mut rec.accuracy,
            Some(measured(self.gap).ok_or_else(defect)?),
        );
        for &v in self.corners.iter().skip(1) {
            draft.merge_vertex(v, kept).ok_or_else(defect)?;
        }
        draft.note_removed(ball_removed(self.gap, doc.resolution().zone().mm()));
        Ok(())
    }
}

/// Whether each face but `faces` passes `corners` once at most, and each loop that loses one of `edges`
/// keeps at least [`LEAST`] that are not `short`. A loop's uses are in its order, so the ones it keeps
/// run on as they did.
fn passed_once(
    draft: &Draft,
    faces: &BTreeSet<FaceId>,
    (edges, short): (&BTreeSet<EdgeId>, &BTreeSet<EdgeId>),
    corners: &BTreeSet<VertexId>,
) -> Option<bool> {
    for f in draft.faces().filter(|f| !faces.contains(&f.id())) {
        let mut leaves = 0;
        for l in &f.record().loops {
            let mut loses = false;
            let mut keeps = 0;
            for u in &l.uses {
                if edges.contains(&u.edge) {
                    loses = true;
                    continue;
                }
                if !short.contains(&u.edge) {
                    keeps += 1;
                }
                let [a, b] = draft.edge(u.edge)?.geometry().ends;
                let from = if u.sense == scx_num::frame::Sense::Forward {
                    a
                } else {
                    b
                };
                if corners.contains(&from) {
                    leaves += 1;
                }
            }
            if loses && keeps < LEAST {
                return Some(false);
            }
        }
        if leaves > 1 {
            return Some(false);
        }
    }
    Some(true)
}

/// The middle of the box of `points`.
fn middle(points: &[Point3]) -> Option<Point3> {
    let &first = points.first()?;
    let (lo, hi) = points.iter().fold((first, first), |(lo, hi), p| {
        (
            Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
            Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
        )
    });
    Some(lo.midpoint(hi))
}

#[cfg(test)]
mod tests {
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{Brep, FinishCause, GeometryCause};
    use scx_num::frame::Frame;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Vec3;
    use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

    use super::*;

    /// The document the bodies are made in: what is a crumb to the default one it holds.
    fn fine() -> Document {
        Document::with_resolution(Resolution::new(Length::from_mm(1e-9)).unwrap())
    }

    fn block(at: &Frame, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let p = [
            [lo[0], lo[1]],
            [hi[0], lo[1]],
            [hi[0], hi[1]],
            [lo[0], hi[1]],
        ]
        .map(|[x, y]| Point2::new(x, y));
        let segs = (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect();
        let region = Region::new(segs, vec![], fine().resolution()).unwrap();
        let span = Span::new(Length::from_mm(lo[2]), Length::from_mm(hi[2]));
        extrude(&region, at, span, &fine()).unwrap().body
    }

    /// `body` less all that is on the origin's side of the plane through `p`.
    fn cut(body: &Brep, p: [[f64; 3]; 3]) -> Brep {
        let [a, b, c] = p.map(|[x, y, z]| Point3::new(x, y, z));
        let n = (b - a).cross(c - a);
        let n = if n.dot(a.to_vec()) > 0.0 { -n } else { n };
        let at = Frame::new(a, n / n.length(), b - a).unwrap();
        let tool = block(&at, [-9.0, -9.0, 0.0], [9.0, 9.0, 9.0]);
        let (doc, settings) = (fine(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        crate::boolean(body, &tool, crate::BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body
    }

    /// The faces taken out of `body` under the default document, the warnings, and the body finished there.
    fn closed(body: &Brep) -> (usize, usize, Result<Brep, FinishCause>) {
        let doc = Document::default();
        let mut draft = body.edit();
        let mut warnings = Vec::new();
        let gone = close(&mut draft, doc, &[], &mut warnings, &Stop::new()).unwrap();
        let made = draft.finish(&doc).map(|(b, _)| b).map_err(|e| e.cause);
        (gone.len(), warnings.len(), made)
    }

    fn cube() -> Brep {
        block(&Frame::WORLD, [0.0; 3], [20.0; 3])
    }

    /// Two crumbs side by side at a cube's corner, an edge between them: both go, to one place, whichever
    /// was made first.
    #[test]
    fn two_crumbs_with_an_edge_between_them_go_together() {
        let s = 6e-6;
        let (top, side) = ([0.0, 0.0, s], [0.4 * s, 0.4 * s, 0.0]);
        let first = [[s, 0.0, 0.0], side, top];
        let second = [side, [0.0, s, 0.0], top];
        let made = [[first, second], [second, first]].map(|[p, q]| {
            let b = cut(&cut(&cube(), p), q);
            assert_eq!((b.faces().count(), b.vertices().count()), (8, 11));
            let (gone, said, made) = closed(&b);
            assert_eq!((gone, said), (2, 2));
            made.unwrap()
        });
        let corner = |b: &Brep| {
            assert_eq!(
                (b.faces().count(), b.edges().count(), b.vertices().count()),
                (6, 12, 8)
            );
            let v = b
                .vertices()
                .min_by(|v, w| {
                    let by = |v: &scx_brep::Vertex<'_>| v.point().to_vec().length();
                    by(v).total_cmp(&by(w))
                })
                .unwrap();
            let gap = v.accuracy().unwrap().acc.length().mm();
            // every corner of the two crumbs is within what the vertex records
            for p in [first, second].into_iter().flatten() {
                let far = v.point().distance(Point3::new(p[0], p[1], p[2]));
                assert!(far <= gap && gap <= 1e-5, "{far} of {gap}");
            }
            v.point()
        };
        let [p, q] = made.each_ref().map(corner);
        assert!(p.distance(q) < 1e-14, "{p:?} {q:?}");
        assert_eq!(made[0].removed().len(), 1);
    }

    /// A side a bit over the resolution beside one under it: the finish refuses the one alone, and the
    /// crumb goes all the same.
    #[test]
    fn a_crumb_with_one_edge_at_the_resolution_goes() {
        let (s, over) = (6e-6, 1e-5 + 2e-15);
        let b = cut(&cube(), [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, over]]);
        let (gone, said, made) = closed(&b);
        assert_eq!((gone, said, made.unwrap().faces().count()), (1, 1, 6));
    }

    /// A crumb wider than twice the resolution holds edges the finish takes, and stays.
    #[test]
    fn a_corners_cut_wider_than_the_resolution_stays() {
        let s = 1.1e-5;
        let b = cut(&cube(), [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]]);
        let (gone, _, made) = closed(&b);
        assert_eq!((gone, made.unwrap().faces().count()), (0, 7));
    }

    /// A slab as thick as the resolution (`PF1574`) is refused as before, and so is one with a corner of
    /// it cut off, though that cut is a crumb: its walls would keep two edges.
    #[test]
    fn a_slab_as_thin_as_the_resolution_stays_refused() {
        let slab = block(&Frame::WORLD, [0.0; 3], [20.0, 20.0, 1e-5]);
        let s = 6e-6;
        let cornered = cut(&slab, [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, s, 1.0]]);
        for (b, faces) in [(slab, 6), (cornered, 7)] {
            assert_eq!(b.faces().count(), faces);
            let (gone, said, made) = closed(&b);
            assert_eq!((gone, said), (0, 0));
            assert!(matches!(
                made,
                Err(FinishCause::Geometry(GeometryCause::EdgeTooShort { .. }))
            ));
        }
    }

    /// A solid under the resolution all round is no corner of anything.
    #[test]
    fn a_grain_is_not_taken_to_a_point() {
        let grain = block(&Frame::WORLD, [0.0; 3], [6e-6; 3]);
        let (gone, _, made) = closed(&grain);
        assert_eq!(gone, 0);
        assert!(made.is_err());
    }

    /// One crumb's vertex stands in the middle of its corners' box.
    #[test]
    fn a_crumb_goes_to_the_middle_of_its_corners() {
        let s = 6e-6;
        let b = cut(&cube(), [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]]);
        let (gone, said, made) = closed(&b);
        assert_eq!((gone, said), (1, 1));
        let middle = Point3::ORIGIN + Vec3::new(0.5 * s, 0.5 * s, 0.5 * s);
        let made = made.unwrap();
        assert!(made.vertices().any(|v| v.point().distance(middle) < 1e-13));
    }
}
