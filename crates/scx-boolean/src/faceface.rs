// Written for solidcorex. Apache-2.0.
//! Stage 4: face against face (72 §5.4 stage 3; BO2, 72 §14.24).
//!
//! For each face pair of stage 1, [`analytic::intersect`] gives where the two surfaces meet
//! over the faces' uv boxes: curve pieces and isolated points, a coincident overlap, or
//! nothing. Nothing here searches: an answer without a closed form is
//! [`BooleanUnsupported::SsiPair`], never a grid or a marcher, unless the two faces are
//! proved apart (an enclosure of each surface's distance over boxes holding both faces,
//! bisected a bounded number of times): such a pair has nothing to answer and is dropped.
//!
//! - **Curves.** Each piece is cut at the merged points of stage 3 that pass through both
//!   faces (an edge or vertex of the face, or the face itself) and lie on the curve, found
//!   by the curve's inversion. Between two cuts the curve crosses neither face's boundary
//!   where it is inside the other face, so one place decides each sub-span: it is kept as a
//!   [`Section`] when its sample lies inside both faces, dropped when outside either, and
//!   dropped as well when it runs along a boundary edge of either face: that stretch is an
//!   operand edge lying on the other face, a [`Lying`] piece. A sample near a boundary that
//!   decides nothing is refined by halving, at most [`REFINE`] levels, then it is
//!   [`BooleanDefect::UndecidedSpan`].
//! - **Edges on faces.** The spans of stage 2 (an edge within coincidence of the other
//!   operand's surface over the surface's uv box) are cut the same way, at the merged points
//!   on the edge, and each sub-span is kept as a [`Lying`] piece when inside the face or
//!   along one of its boundary edges (`along`), dropped when outside it.
//! - **Coincident faces** (SS4). The overlap's pieces as `analytic::intersect` gives them,
//!   without the pieces of no width (patches that only touch along a line), and whether the
//!   two faces' normals agree: the same-or-opposite rule BO4 classifies by. The region the
//!   faces share is bounded by their [`Lying`] pieces; the overlap is of their uv boxes.
//! - **Touch points.** An isolated point of the answer on both faces and inside at least
//!   one is a [`Touch`], the merged point there named when there is one (BO7's). A point
//!   on both boundaries is where their edges meet: stage 3 has it.
//!
//! Every kept piece ends at merged points, by index into the stage-3 list, except a closed
//! curve no merged point lies on, which is kept whole. A kept piece with an end at no merged
//! point is a defect: a face's region reaches its uv box only along its boundary, and every
//! place the boundary crosses the other face is a stage-2 contact.

use core::f64::consts::TAU;
use std::borrow::Cow;
use std::cell::OnceCell;
use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, PoisonError};

use scx_algo::box_tree::BoxTree;
use scx_algo::krawczyk::solve4;
use scx_brep::{EdgeId, EdgeShape, Face, FaceId, UvSide, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Contact, Intersection, IntersectionCurve, Overlap};
use scx_ssi::general::{self, Certificate, End, Ends, NodeKind, OnSurface, Traced};
use scx_surface::{Closed, Surface, SurfaceKind, one_period, read_as};

use crate::boolean::Interference;
use crate::build::circle_gap;
use crate::contact::{On, Span, Touched};
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::geom::{EdgeFoot, Operands, Side, edge_foot, face_foot, recorded};
use crate::points::Point;

/// The most halvings a sub-span's sample is refined by: `2^REFINE - 1` samples at most.
pub(crate) const REFINE: u32 = 3;

/// How many periods away from an edge's interval a span on a closed edge is looked for.
const PERIODS: i32 = 2;

/// A closed conic's span is a whole turn when this long: the closed forms give `[0, 2 pi]`.
const FULL_TURN: f64 = TAU - 1e-9;

/// A kept piece of an intersection curve: inside both faces, a new edge for BO3.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Section {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The curve, an exact kind; it runs along `n_a x n_b`.
    pub(crate) curve: Curve,
    /// The curve's parameters over the piece (a closed conic's may pass `2 pi`).
    pub(crate) t: Extent1d,
    /// How the surfaces meet along it.
    pub(crate) contact: Contact,
    /// The merged points at the start and the end, by index into the merged points (stage
    /// 3's, then the branch points stage 4 adds); `None`
    /// for a closed curve no merged point lies on, kept whole.
    pub(crate) ends: Option<[usize; 2]>,
    /// The curve's pcurve on `a`'s face's surface, then on `b`'s, on the curve's own
    /// parameter, where the general intersector traced and certified one that still holds
    /// after the joins and turns of this stage (`BO23c`): stage 5 writes it where the surface
    /// has no exact pcurve, in place of a fit. `None` for the closed forms' curves (whose
    /// pcurves are exact) and for a side whose pcurve jumps (a seam crossed).
    pub(crate) pcurves: [Option<Curve2>; 2],
    /// What the general intersector's certificate states of the curve (`QK3c`): carried to
    /// the edge as its recorded accuracy and to the uses as their bounds. `None` for the
    /// closed forms' curves, which are exact.
    pub(crate) stated: Option<Stated>,
    /// The record of a curve taken by the pin's sampled span test (BO40): its sampled
    /// deviation, [`Basis::Sampled`] owing `Owed::TracedSpan`; `None` for a certified or
    /// closed-form curve. Stage 5 writes it as the section's edge's accuracy, in place of what
    /// `stated` would give.
    pub(crate) sampled: Option<Arc<Recorded>>,
}

/// The record of a branch taken by the sampled span test with deviation `dev`.
fn sampled_record(dev: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(dev)).unwrap_or(Accuracy::ZERO),
        basis: Basis::Sampled {
            owed: Owed::TracedSpan,
        },
    })
}

/// What a traced branch's certificate (73 §4.8) states, in mm, carried from the
/// intersector to the edge and its uses (`QK3c`): the curve is within `to_intersection` of
/// the true intersection, and each side's traced pcurve within `on_surface` of the curve
/// on its surface (0 for the surface's chart inverse, whose gap the chart's own rule
/// bounds from `to_intersection`, [`scx_brep::chart_gap`]). Joined arcs state the larger
/// of each.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Stated {
    /// The 3D curve's distance from the true intersection, at most.
    pub(crate) to_intersection: f64,
    /// Each traced pcurve's residual on its surface, at most: the first surface's, then
    /// the second's.
    pub(crate) on_surface: [f64; 2],
}

impl Stated {
    /// The certificate's bounds.
    fn of(c: &Certificate) -> Self {
        Self {
            to_intersection: c.to_intersection.mm(),
            on_surface: c.on_surface.map(|o| match o {
                OnSurface::Within(w) => w.mm(),
                OnSurface::Exact => 0.0,
            }),
        }
    }

    /// The larger of each bound: what a curve joined from two arcs states.
    fn max(self, o: Self) -> Self {
        let [a0, a1] = self.on_surface;
        let [b0, b1] = o.on_surface;
        Self {
            to_intersection: self.to_intersection.max(o.to_intersection),
            on_surface: [a0.max(b0), a1.max(b1)],
        }
    }
}

/// An operand edge lying on a face of the other operand over a piece inside that face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Lying {
    /// The edge's side.
    pub(crate) side: Side,
    /// The edge.
    pub(crate) edge: EdgeId,
    /// The face, of the other side.
    pub(crate) face: FaceId,
    /// The edge's parameters over the piece.
    pub(crate) t: Extent1d,
    /// The face's boundary edge it runs along, when it does (collinear edges); `None`
    /// inside the face.
    pub(crate) along: Option<EdgeId>,
    /// The merged points at the piece's start and end.
    pub(crate) ends: [usize; 2],
}

/// Two faces on one surface, within coincidence, over pieces of their uv boxes' overlap.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Coincidence {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// Whether the faces' normals agree there (else they are opposite).
    pub(crate) same: bool,
    /// The overlap's pieces of some width, as SS4 gives them (in each surface's uv).
    pub(crate) overlaps: Vec<Overlap>,
}

/// An isolated point where the surfaces touch, on both faces and inside one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Touch {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The point.
    pub(crate) at: Point3,
    /// The merged point there, if any.
    pub(crate) point: Option<usize>,
}

/// What stage 4 found, each list in pair order (then the order of construction).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct FaceFace {
    /// The kept curve pieces.
    pub(crate) sections: Vec<Section>,
    /// The operand edges lying on faces of the other, by side, edge, face, start.
    pub(crate) lying: Vec<Lying>,
    /// The coincident pairs.
    pub(crate) coincident: Vec<Coincidence>,
    /// The touch points.
    pub(crate) touches: Vec<Touch>,
    /// The curved NURBS edges a sample or a contact was placed on through its foot, by
    /// side: what builds from them owes
    /// [`Owed::NurbsEdgeFoot`](scx_num::cert::Owed::NurbsEdgeFoot) (80 `BO23k` as built).
    pub(crate) feet: BTreeSet<(Side, EdgeId)>,
}

impl FaceFace {
    /// `e` from a later stage, refused as [`BooleanUnsupported::Nurbs`] at the first of
    /// [`FaceFace::feet`] where it is a defect: imprint and the build do not yet read every
    /// point placed on a curved NURBS edge, so a failure after one is that edge's, as
    /// `BO23h` refuses a failed trace or loop bounded by a NURBS edge (80 `BO23k` as built).
    pub(crate) fn after_feet(&self, e: BooleanError) -> BooleanError {
        match (e, self.feet.first()) {
            (BooleanError::Defect(_), Some(&(side, edge))) => crate::geom::nurbs_at(edge, side),
            (e, _) => e,
        }
    }
}

/// Which merged points pass through which faces and edges, per side: read once.
struct Index {
    /// The points through each face (its interior, an edge or a vertex of it), ascending.
    faces: [BTreeMap<FaceId, Vec<usize>>; 2],
    /// The points on each edge inside it, with the edge's parameter there.
    edges: [BTreeMap<EdgeId, Vec<(f64, usize)>>; 2],
    /// The point at each vertex.
    vertices: [BTreeMap<VertexId, usize>; 2],
    /// Each touched face's boundary edges with their boxes, in a tree.
    rims: [BTreeMap<FaceId, Rim>; 2],
    /// The curved NURBS edges a sample was placed on through its foot, by side
    /// ([`FaceFace::feet`]): gathered as the read-only stage tests place samples.
    feet: Mutex<BTreeSet<(Side, EdgeId)>>,
}

/// A face's boundary edges with their boxes and accuracies (each derived once per edge),
/// in a box tree: a sample's boundary test reads only the edges whose box it is in.
struct Rim {
    edges: Vec<(EdgeId, Option<Accuracy>)>,
    tree: BoxTree<Extent3d>,
    /// The least accurate edge's accuracy: the tree query's reach.
    worst: Option<Accuracy>,
}

impl Rim {
    /// The boundary edges whose box holds `p` within coincidence of `acc`, ascending.
    fn near(&self, ops: Operands<'_>, p: Point3, acc: Option<Accuracy>) -> Vec<(EdgeId, f64)> {
        let Some(q) = Extent3d::from_point(p) else {
            return Vec::new();
        };
        self.tree
            .overlapping(&q, ops.coincidence(self.worst, acc))
            .into_iter()
            .filter_map(|i| {
                let &(e, ea) = self.edges.get(i)?;
                Some((e, ops.coincidence(ea, acc)))
            })
            .collect()
    }
}

/// The rims of the touched faces of `side`, each edge's box derived once.
fn rims(ops: Operands<'_>, touched: &Touched, side: Side) -> BTreeMap<FaceId, Rim> {
    let body = ops.of(side);
    let mut boxes: BTreeMap<EdgeId, Option<(Extent3d, Option<Accuracy>)>> = BTreeMap::new();
    let mut out = BTreeMap::new();
    for (&f, parts) in touched.faces(side) {
        let mut edges = Vec::new();
        let mut at = Vec::new();
        for &e in &parts.edges {
            let b = *boxes.entry(e).or_insert_with(|| {
                let ed = body.edge(e)?;
                Some((ed.bounding_box()?, recorded(ed.accuracy())))
            });
            if let Some((bx, acc)) = b {
                edges.push((e, acc));
                at.push(bx);
            }
        }
        let worst = edges
            .iter()
            .map(|&(_, a)| a)
            .fold(None, |w, a| if a > w { a } else { w });
        out.insert(
            f,
            Rim {
                tree: BoxTree::new(&at),
                edges,
                worst,
            },
        );
    }
    out
}

impl Index {
    fn of(ops: Operands<'_>, touched: &Touched, points: &[Point]) -> Self {
        let mut ix = Self {
            faces: [BTreeMap::new(), BTreeMap::new()],
            edges: [BTreeMap::new(), BTreeMap::new()],
            vertices: [BTreeMap::new(), BTreeMap::new()],
            rims: Side::BOTH.map(|side| rims(ops, touched, side)),
            feet: Mutex::new(BTreeSet::new()),
        };
        for (k, side) in Side::BOTH.into_iter().enumerate() {
            // The faces each vertex and edge bounds, among the touched.
            let mut of_vertex: BTreeMap<VertexId, Vec<FaceId>> = BTreeMap::new();
            let mut of_edge: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
            for (&f, parts) in touched.faces(side) {
                for &v in &parts.vertices {
                    of_vertex.entry(v).or_default().push(f);
                }
                for &e in &parts.edges {
                    of_edge.entry(e).or_default().push(f);
                }
            }
            let (Some(faces), Some(edges), Some(vertices)) = (
                ix.faces.get_mut(k),
                ix.edges.get_mut(k),
                ix.vertices.get_mut(k),
            ) else {
                continue;
            };
            for (i, p) in points.iter().enumerate() {
                let Some(on) = p.on.get(k) else {
                    continue;
                };
                let mut through: Vec<FaceId> = Vec::new();
                for o in on {
                    match *o {
                        On::Vertex(v) => {
                            vertices.insert(v, i);
                            through.extend(of_vertex.get(&v).into_iter().flatten());
                        }
                        On::Edge { edge, t } => {
                            edges.entry(edge).or_default().push((t, i));
                            through.extend(of_edge.get(&edge).into_iter().flatten());
                        }
                        On::Face { face, .. } => through.push(face),
                    }
                }
                through.sort_unstable();
                through.dedup();
                for f in through {
                    faces.entry(f).or_default().push(i);
                }
            }
        }
        ix
    }

    /// The points through both `fa` and `fb`, ascending.
    fn through(&self, fa: FaceId, fb: FaceId) -> Vec<usize> {
        let [ma, mb] = &self.faces;
        let (Some(pa), Some(pb)) = (ma.get(&fa), mb.get(&fb)) else {
            return Vec::new();
        };
        // The shorter list looked up in the longer: a cap face of an N-gon prism is in N
        // pairs with N points, each wall in one with a few.
        let (short, long) = if pa.len() <= pb.len() {
            (pa, pb)
        } else {
            (pb, pa)
        };
        short
            .iter()
            .copied()
            .filter(|i| long.binary_search(i).is_ok())
            .collect()
    }
}

/// The edges a lying piece's boundary samples share so far: their side, each edge with its
/// largest distance, and the first sample's first edge.
type Along = (Side, Vec<(EdgeId, f64)>, EdgeId);

/// Where a sample lies against a face.
#[derive(Debug, Clone, PartialEq)]
enum Place {
    /// Inside, away from the boundary.
    Inside,
    /// Outside.
    Outside,
    /// Within coincidence of these boundary edges (at least one), inside them, each with
    /// its distance, in the order the rim gives them.
    Boundary(Vec<(EdgeId, f64)>),
    /// Near the boundary to the boundary test, with no edge within coincidence.
    Near,
}

/// Which boundary edges a sample's place has to report.
#[derive(Clone, Copy)]
enum Want<'a> {
    /// The first within coincidence: only whether the sample is on the boundary is read.
    First,
    /// Every one within coincidence: the first boundary sample of a piece.
    All,
    /// Which of these are within coincidence (each edge a piece's earlier samples were all
    /// within it of); the others are tested, up to the first hit, only when none of these is.
    Among(&'a [(EdgeId, f64)]),
}

/// A face of one side, with what the tests read of it.
#[derive(Clone, Copy)]
struct Of<'a> {
    side: Side,
    face: Face<'a>,
}

/// Where `p` (on an entity of accuracy `acc` of the other side) lies against `of`.
fn place(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    p: Point3,
    acc: Option<Accuracy>,
    want: Want<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Place, BooleanError> {
    let id = of.face.id();
    // Along the boundary first: a curve within coincidence of an edge runs on it, whatever
    // the rounding of the uv test says.
    let k = usize::from(of.side == Side::B);
    if let Some(rim) = ix.rims.get(k).and_then(|m| m.get(&id)) {
        let body = ops.of(of.side);
        let held = |e: EdgeId| match want {
            Want::Among(h) => h.iter().any(|&(f, _)| f == e),
            Want::First | Want::All => false,
        };
        let near = rim.near(ops, p, acc);
        // The held edges first; then the rest, all of them or up to the first hit.
        let (first, rest): (Vec<_>, Vec<_>) = near.into_iter().partition(|&(e, _)| held(e));
        let mut on = Vec::new();
        for (pass, edges) in [first, rest].into_iter().enumerate() {
            if pass == 1 && !on.is_empty() {
                break;
            }
            for (e, reach) in edges {
                let Some(ed) = body.edge(e) else {
                    continue;
                };
                if let Some(f) = edge_foot(ed, of.side, p, reach, budget, stop)?
                    && f.distance <= reach
                {
                    if f.owed.is_some() {
                        ix.feet
                            .lock()
                            .unwrap_or_else(PoisonError::into_inner)
                            .insert((of.side, e));
                    }
                    on.push((e, f.distance));
                    if pass == 1 && !matches!(want, Want::All) {
                        break;
                    }
                }
            }
        }
        if !on.is_empty() {
            return Ok(Place::Boundary(on));
        }
    }
    let foot = face_foot(of.face, of.side, p, budget, stop)?;
    match foot.side {
        Some(UvSide::Inside) => Ok(Place::Inside),
        Some(UvSide::Outside) => Ok(Place::Outside),
        Some(UvSide::Near) => Ok(Place::Near),
        None => Err(BooleanError::Defect(BooleanDefect::UvUndecided {
            operand: of.side.operand(),
            face: id,
        })),
    }
}

/// What a sub-span is, from its samples.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Verdict {
    /// Inside every face.
    Keep,
    /// Outside one.
    Drop,
    /// Along this boundary edge of a face of this side, inside or along the others.
    Along(Side, EdgeId),
}

/// The fractions of a sub-span sampled, in order: the middle, then each halving.
fn fractions() -> impl Iterator<Item = f64> {
    (1..=REFINE).flat_map(|level| {
        let n = 1_u32 << level;
        (1..n).step_by(2).map(move |k| f64::from(k) / f64::from(n))
    })
}

/// The verdict on the piece of `curve` over `t` against `faces`.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn judge(
    ops: Operands<'_>,
    ix: &Index,
    faces: &[Of<'_>],
    curve: &Curve,
    t: Extent1d,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Verdict, BooleanError> {
    // The edges every boundary sample so far was within coincidence of, of the first
    // boundary sample's side, each with its largest distance; and that sample's first edge.
    let mut along: Option<Along> = None;
    let mut near = None;
    for f in fractions() {
        stop.check()?;
        let p = curve.point(t.min() + f * t.length());
        let mut verdict = Some(Verdict::Keep);
        let mut sample_along = None;
        for of in faces {
            // Only the first boundary face of a sample gives edges, and only those of the
            // side held: all of them at the piece's first boundary sample, after it only
            // which of the held ones the sample is within coincidence of.
            let want = match (&sample_along, &along) {
                (None, None) => Want::All,
                (None, Some((side, held, _))) if *side == of.side => Want::Among(held),
                _ => Want::First,
            };
            match place(ops, ix, *of, p, acc, want, budget, stop)? {
                Place::Inside => {}
                Place::Outside => return Ok(Verdict::Drop),
                Place::Boundary(edges) => {
                    if sample_along.is_none() {
                        sample_along = Some((of.side, edges));
                    }
                    verdict = None;
                }
                Place::Near => {
                    near.get_or_insert(*of);
                    verdict = None;
                }
            }
        }
        if let Some(v) = verdict {
            return Ok(v);
        }
        match (&mut along, sample_along) {
            (None, Some((side, edges))) => {
                let first = edges.first().map(|&(e, _)| e);
                along = first.map(|e| (side, edges, e));
            }
            (Some((side, held, _)), Some((s, edges))) if *side == s => {
                held.retain_mut(|(e, d)| {
                    edges.iter().find(|(f, _)| f == e).is_some_and(|&(_, df)| {
                        *d = d.max(df);
                        true
                    })
                });
            }
            _ => {}
        }
    }
    // Every sample on a boundary or near it: along an edge if one was found everywhere
    // nothing was only near. The edge is the nearest of those every sample is within
    // coincidence of, by its largest distance: a piece no longer than the coincidence at a
    // corner is within it of both the edge it runs along and the one across its end, and
    // runs along the first (one place or two, decided by the whole piece). With none in
    // common, the first sample's first.
    match (near, along) {
        (None, Some((side, held, first))) => {
            let nearest = held
                .iter()
                .min_by(|p, q| p.1.total_cmp(&q.1))
                .map_or(first, |&(e, _)| e);
            Ok(Verdict::Along(side, nearest))
        }
        (Some(of), _) => Err(undecided(of)),
        (None, None) => faces
            .first()
            .map_or(Ok(Verdict::Drop), |of| Err(undecided(*of))),
    }
}

/// The defect of a sub-span no sample decides against `of`.
fn undecided(of: Of<'_>) -> BooleanError {
    BooleanError::Defect(BooleanDefect::UndecidedSpan {
        operand: of.side.operand(),
        face: of.face.id(),
    })
}

/// The pieces of the curve over `span` between the cuts (parameter, point index), each
/// with its end points; `closed` for a closed curve whose parameter runs on by `period`
/// past its start (a conic's whole turn, or a closed B-spline [`turned`] to its first cut).
/// A stub at an open end that is within `reach` of the next cut is dropped (the cut is the
/// end).
fn pieces(
    curve: &Curve,
    span: Extent1d,
    closed: bool,
    period: f64,
    cuts: &[(f64, usize)],
    reach: f64,
) -> Vec<(Extent1d, [Option<usize>; 2])> {
    let mut out = Vec::new();
    let piece = |a: f64, b: f64| Extent1d::new(a, b);
    if closed {
        match (cuts.first(), cuts.last()) {
            (Some(&(t0, i0)), Some(&(tn, i_n))) => {
                for w in cuts.windows(2) {
                    if let [(a, i), (b, j)] = *w
                        && let Some(e) = piece(a, b)
                    {
                        out.push((e, [Some(i), Some(j)]));
                    }
                }
                if let Some(e) = piece(tn, t0 + period) {
                    out.push((e, [Some(i_n), Some(i0)]));
                }
            }
            _ => out.push((span, [None, None])),
        }
        return out;
    }
    let mut at = (span.min(), None);
    for &(t, i) in cuts {
        let stub = at.1.is_none() && curve.point(at.0).distance(curve.point(t)) <= reach;
        if !stub && let Some(e) = piece(at.0, t) {
            out.push((e, [at.1, Some(i)]));
        }
        at = (t, Some(i));
    }
    let end = span.max();
    let stub = at.1.is_some() && curve.point(at.0).distance(curve.point(end)) <= reach;
    if !stub && let Some(e) = piece(at.0, end) {
        out.push((e, [at.1, None]));
    }
    out
}

/// Where points are cut on a curve over a span ([`Cuts::at`]). A B-spline's windows between
/// its knots and their hull balls are read once, at the first cut a call asks for, and
/// shared by every later point along the same curve (SO1): a field path's curve has up to
/// some 574k spans, and each point read them all afresh before.
struct Cuts<'a> {
    curve: &'a Curve,
    span: &'a Extent1d,
    windows: OnceCell<Windows>,
}

impl<'a> Cuts<'a> {
    fn new(curve: &'a Curve, span: &'a Extent1d) -> Self {
        Self {
            curve,
            span,
            windows: OnceCell::new(),
        }
    }

    /// The parameter on the curve over the span of a point within `reach` of `p`, or
    /// `None`: the inversion's foot inside the span, or an end of the span the point is at.
    fn at(&self, p: Point3, reach: f64) -> Option<f64> {
        let (c, span) = (self.curve, self.span);
        if let Curve::Nurbs(n) = c {
            let w = self.windows.get_or_init(|| Windows::new(n, span));
            return nurbs_foot(n, w, p, reach);
        }
        let inv = c.invert(p, Some(span)).ok()?;
        let f = inv.foot();
        if inv.is_inside() {
            return (f.distance <= reach).then_some(f.at);
        }
        [span.min(), span.max()]
            .into_iter()
            .find(|&t| c.point(t).distance(p) <= reach)
    }
}

/// How far off a curve, in units of a point's distance from both surfaces, a cut is looked
/// for where the surfaces cross at an angle ([`oblique_cut`]): to surfaces meeting at about
/// 7 degrees.
const OBLIQUE: f64 = 16.0;

/// The cut on the curve of `cuts` at `p`, a point within `d` of both faces' surfaces that stands more than
/// `d` off the curve: where the surfaces cross at an angle, a point within `d` of both lies
/// within `d / s` of their curve, `s` the sine of half the narrower angle between them
/// (`sqrt((1 - |cos|) / 2)`, the normals read at the curve's nearest point). `None` past
/// that, past [`OBLIQUE`] times `d`, or where a surface has no normal there.
fn oblique_cut(
    of: &[Of<'_>; 2],
    cuts: &Cuts<'_>,
    p: Point3,
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let Some(t) = cuts.at(p, OBLIQUE * d) else {
        return Ok(None);
    };
    let q = cuts.curve.point(t);
    let mut normals = [Vec3::ZERO; 2];
    for (n, o) in normals.iter_mut().zip(of) {
        let foot = face_foot(o.face, o.side, q, budget, stop)?;
        let Some(u) = o.face.surface().normal(foot.uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        *n = u.as_vec();
    }
    let [na, nb] = normals;
    let s = ((1.0 - na.dot(nb).abs()) * 0.5).max(0.0).sqrt();
    Ok((q.distance(p) * s <= d).then_some(t))
}

/// The closed B-spline `c` (its end at its start) run from `t` round to `t` again: the part
/// over `[t, end]`, then the part over `[start, t]` moved on by the domain's length
/// ([`joined`]). The parameter of every point past `t` is unchanged. `None` where the split
/// fails; a `t` at (or within rounding of) either end gives the curve itself, and one within
/// rounding of a knot is cut at that knot.
fn turned<const D: usize>(c: &NurbsCurve<D>, t: f64) -> Option<NurbsCurve<D>> {
    let d = c.domain();
    // A cut within rounding of the closing point is that point: the curve as it is.
    let near = 1e-12 * d.length();
    if t <= d.min() + near || t >= d.max() - near {
        return Some(c.clone());
    }
    // A cut within rounding of a knot is that knot (QK3c): split a few units of rounding
    // past one, the piece between kept a span the move by the domain's length rounds away,
    // and the joined knots ran together past the degree (a closed section a vertex from
    // its start, cut there).
    let t = c
        .knots()
        .iter()
        .copied()
        .filter(|k| (k - t).abs() <= near)
        .min_by(|a, b| (a - t).abs().total_cmp(&(b - t).abs()))
        .unwrap_or(t);
    let (head, tail) = c.split(t).ok()?;
    joined(&tail, &head)
}

/// `a` then `b`, which starts where `a` ends: `b`'s parameter moved on to start at `a`'s
/// end, joined there by a knot of multiplicity `p` (the curve is continuous there, as both
/// pass through the joint). `b`'s first control point is dropped for `a`'s last; they are
/// the one point the two meet at. `None` for unlike degrees or rational forms, or knots
/// that do not form a vector.
fn joined<const D: usize>(a: &NurbsCurve<D>, b: &NurbsCurve<D>) -> Option<NurbsCurve<D>> {
    let p = a.degree();
    if b.degree() != p || a.is_rational() != b.is_rational() {
        return None;
    }
    let (da, db) = (a.domain(), b.domain());
    let shift = da.max() - db.min();
    let (ak, bk) = (a.knots(), b.knots());
    // `a`'s knots but its last `p + 1`, the joint `p` times, `b`'s past its first `p + 1`,
    // moved on.
    let mut knots: Vec<f64> = ak.get(..ak.len().checked_sub(p + 1)?)?.to_vec();
    knots.extend(core::iter::repeat_n(da.max(), p));
    knots.extend(bk.get(p + 1..)?.iter().map(|k| k + shift));
    let kv = KnotVector::new(p, knots).ok()?;
    let mut points: Vec<[f64; D]> = a.points().to_vec();
    points.extend(b.points().get(1..)?.iter().copied());
    if a.is_rational() {
        let mut w: Vec<f64> = a.weights()?.to_vec();
        w.extend(b.weights()?.get(1..)?.iter().copied());
        return NurbsCurve::new(kv, points, Some(w)).ok();
    }
    NurbsCurve::new(kv, points, None).ok()
}

/// How far apart in uv (relative to the coordinates' size) two pcurve ends may stand and
/// still be one point: the general intersector gives an arc's end at a node the node's uv,
/// so ends that meet are the same bits but for rounding.
const UV_MEET: f64 = 1e-12;

/// Whether the uv points `p` and `q` are one point, within [`UV_MEET`].
fn uv_meet(p: [f64; 2], q: [f64; 2]) -> bool {
    let size = 1.0 + p[0].abs().max(p[1].abs());
    (p[0] - q[0]).abs().max((p[1] - q[1]).abs()) <= UV_MEET * size
}

/// A branch's pcurve as a B-spline, where it is one (an exact chart inverse is not, and
/// is carried no further: the surface it lies on has its exact pcurve).
fn nurbs2(pc: Curve2) -> Option<NurbsCurve<2>> {
    match pc {
        Curve2::Nurbs(n) => Some(Arc::unwrap_or_clone(n)),
        _ => None,
    }
}

/// `a` then `b` as [`joined`] joins two arcs' 3D curves, where `b` starts where `a` ends in
/// uv: across a seam of the surface the two jump by a period, and no pcurve is kept.
fn joined_on(a: &NurbsCurve<2>, b: &NurbsCurve<2>) -> Option<NurbsCurve<2>> {
    let (da, db) = (a.domain(), b.domain());
    let end = a.point(da.max(), Approach::Below).ok()?;
    let start = b.point(db.min(), Approach::Above).ok()?;
    uv_meet(end, start).then(|| joined(a, b)).flatten()
}

/// Whether the pcurve `n` ends in uv where it starts.
fn closes(n: &NurbsCurve<2>) -> bool {
    let d = n.domain();
    match (
        n.point(d.min(), Approach::Above),
        n.point(d.max(), Approach::Below),
    ) {
        (Ok(p), Ok(q)) => uv_meet(p, q),
        _ => false,
    }
}

/// The parameter of the point of the B-spline `n` over its windows `w` nearest `p`, where
/// it is within `reach` of `p`; `None` otherwise. Each knot span is searched apart: a line
/// segment (degree 1, the field path's chords) by its exact foot, any other from each
/// least of `SAMPLES` samples by Newton's method on `(C - p) . C'`, kept inside the span.
fn nurbs_foot(n: &NurbsCurve<3>, w: &Windows, p: Point3, reach: f64) -> Option<f64> {
    const SAMPLES: usize = 16;
    let at = |t: f64| {
        n.point(t, Approach::Above)
            .ok()
            .map(|[x, y, z]| Point3::new(x, y, z))
    };
    let breaks = &w.breaks;
    let mut best: Option<(f64, f64)> = None;
    let offer = |t: f64, best: &mut Option<(f64, f64)>| {
        if let Some(q) = at(t) {
            let d = q.distance(p);
            if best.is_none_or(|(_, e)| d < e) {
                *best = Some((t, d));
            }
        }
    };
    let order = w.order(p);
    for (lb, j) in order {
        if lb > best.map_or(reach, |(_, e)| e.min(reach)) {
            break;
        }
        let (Some(&a), Some(&b)) = (breaks.get(j), breaks.get(j + 1)) else {
            continue;
        };
        if n.degree() == 1 {
            let (Some(qa), Some(qb)) = (at(a), at(b)) else {
                continue;
            };
            let ab = qb - qa;
            let l2 = ab.dot(ab);
            let s = if l2 > 0.0 {
                ((p - qa).dot(ab) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            offer(a + (b - a) * s, &mut best);
            continue;
        }
        let ts: Vec<f64> = (0..=SAMPLES)
            .map(|k| a + (b - a) * (k as f64 / SAMPLES as f64))
            .collect();
        let ds: Vec<f64> = ts
            .iter()
            .map(|&t| at(t).map_or(f64::INFINITY, |q| q.distance(p)))
            .collect();
        for (k, (&t0, &d0)) in ts.iter().zip(&ds).enumerate() {
            let left = k.checked_sub(1).and_then(|i| ds.get(i)).copied();
            let right = ds.get(k + 1).copied();
            if left.is_some_and(|l| l < d0) || right.is_some_and(|r| r < d0) {
                continue;
            }
            let mut t = t0;
            for _ in 0..32 {
                let Ok([c, d1, d2]) = n.derivs::<3>(t, Approach::Above) else {
                    break;
                };
                let r = [c[0] - p.x, c[1] - p.y, c[2] - p.z];
                let dot = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
                let f = dot(r, d1);
                let df = dot(d1, d1) + dot(r, d2);
                if df.is_nan() || df <= 0.0 {
                    break;
                }
                let next = (t - f / df).clamp(a, b);
                let done = (next - t).abs() <= 1e-15 * (b - a).max(1.0);
                t = next;
                if done {
                    break;
                }
            }
            offer(t, &mut best);
        }
    }
    best.filter(|&(_, d)| d <= reach).map(|(t, _)| t)
}

/// A B-spline's windows over a span: the breaks (the span's ends and the distinct knots
/// inside it) and, for each window between two, the ball about the centroid of its knot
/// span's `degree + 1` control points through the farthest of them. A polynomial span lies
/// in their hull, so in that ball. A rational span has no such hull read here and gets no
/// ball (its bound is 0).
struct Windows {
    breaks: Vec<f64>,
    balls: Vec<Option<(Point3, f64)>>,
}

impl Windows {
    fn new(n: &NurbsCurve<3>, span: &Extent1d) -> Self {
        let (lo, hi) = (span.min(), span.max());
        let mut breaks = vec![lo];
        for &k in n.knots() {
            if k > lo && k < hi && breaks.last().is_some_and(|&l| k > l) {
                breaks.push(k);
            }
        }
        breaks.push(hi);
        let knots = n.knots();
        let points = n.points();
        let deg = n.degree();
        let ball = |a: f64| -> Option<(Point3, f64)> {
            if n.is_rational() {
                return None;
            }
            let i = knots.partition_point(|&k| k <= a).saturating_sub(1);
            let i = i.clamp(deg, points.len().saturating_sub(1));
            let cps = points.get(i.saturating_sub(deg)..=i)?;
            let mut c = [0.0; 3];
            for q in cps {
                for (ck, qk) in c.iter_mut().zip(q.iter()) {
                    *ck += qk;
                }
            }
            let m = cps.len() as f64;
            let c = Point3::new(c[0] / m, c[1] / m, c[2] / m);
            let r = cps
                .iter()
                .map(|q| c.distance(Point3::new(q[0], q[1], q[2])))
                .fold(0.0, f64::max);
            Some((c, r))
        };
        let balls = breaks
            .windows(2)
            .map(|w| w.first().and_then(|&a| ball(a)))
            .collect();
        Self { breaks, balls }
    }

    /// The windows in the order of a lower bound of their distance from `p`, each with that
    /// bound: no point of a window's ball is nearer `p` than its centre's distance less its
    /// radius (less a rounding margin). Searching the nearest first lets `nurbs_foot` stop
    /// at the first window whose bound passes the best distance found: the answer is the
    /// same, as no point of that window or a later one can be nearer.
    ///
    /// The order is lazy: the windows wait in a heap keyed by `(bound, index)`, the bound
    /// keyed as [`f64::total_cmp`] orders it, and come out least first, so a search that
    /// stops after a few windows never sorts the rest (SO1). The keys are distinct (the
    /// index), so the sequence is the one a sort by that pair gives.
    fn order(&self, p: Point3) -> SpanOrder {
        let bound = |ball: &Option<(Point3, f64)>| -> f64 {
            let Some((c, r)) = *ball else {
                return 0.0;
            };
            let lb = c.distance(p) - r;
            // Rounding of the centroid, radius and distance stays far inside this margin.
            let lb = lb - 1e-12 * (c.distance(p) + r + 1.0);
            if lb.is_finite() { lb.max(0.0) } else { 0.0 }
        };
        let keys: Vec<Reverse<(i64, usize)>> = self
            .balls
            .iter()
            .enumerate()
            .map(|(j, b)| Reverse((total_key(bound(b)), j)))
            .collect();
        SpanOrder(BinaryHeap::from(keys))
    }
}

/// [`Windows::order`]'s windows still to visit, least `(bound, index)` on top.
struct SpanOrder(BinaryHeap<Reverse<(i64, usize)>>);

impl Iterator for SpanOrder {
    type Item = (f64, usize);

    fn next(&mut self) -> Option<(f64, usize)> {
        self.0.pop().map(|Reverse((k, j))| (from_total_key(k), j))
    }
}

/// `x` as an integer ordered as [`f64::total_cmp`] orders the floats (the same mapping):
/// its bits, with every bit but the sign flipped on a negative.
fn total_key(x: f64) -> i64 {
    let b = x.to_bits().cast_signed();
    b ^ ((b >> 63).cast_unsigned() >> 1).cast_signed()
}

/// The float [`total_key`] maps to `k`: the flip keeps the sign, so it is its own inverse.
fn from_total_key(k: i64) -> f64 {
    let k = (k ^ ((k >> 63).cast_unsigned() >> 1).cast_signed()).cast_unsigned();
    f64::from_bits(k)
}

/// The oriented normal of `s` at `uv`; `None` at a cone's apex and on a NURBS surface.
fn normal(s: &Surface, uv: Point2) -> Option<Vec3> {
    Some(
        match s {
            Surface::Plane(k) => k.normal(uv),
            Surface::Cylinder(k) => k.normal(uv),
            Surface::Cone(k) => k.normal(uv)?,
            Surface::Sphere(k) => k.normal(uv),
            Surface::Torus(k) => k.normal(uv),
            _ => return None,
        }
        .as_vec(),
    )
}

/// The centroid of a polygon's vertices.
pub(crate) fn centroid(poly: &[Point2]) -> Option<Point2> {
    let n = poly.len();
    if n == 0 {
        return None;
    }
    let (su, sv) = poly
        .iter()
        .fold((0.0, 0.0), |(su, sv), p| (su + p.x, sv + p.y));
    #[expect(
        clippy::cast_precision_loss,
        reason = "a polygon has at most eight vertices"
    )]
    let n = n as f64;
    Some(Point2::new(su / n, sv / n))
}

/// Whether an overlap piece has width on `s` beyond `reach`: its centroid's point is
/// farther than half of `reach` from the point at every side's middle. A piece the clip
/// made within the coincidence of a line (patches that only touch) has none: the pin's
/// one place or two, the larger tolerance and not their sum (@N3MI's survey).
fn has_width(s: &Surface, poly: &[Point2], reach: f64) -> bool {
    let Some(c) = centroid(poly) else {
        return false;
    };
    let pc = s.point(c);
    let n = poly.len();
    (0..n).all(|i| {
        let (Some(&p), Some(&q)) = (poly.get(i), poly.get((i + 1) % n)) else {
            return false;
        };
        let m = Point2::new((p.x + q.x) * 0.5, (p.y + q.y) * 0.5);
        s.point(m).distance(pc) > 0.5 * reach
    })
}

/// Whether the faces' normals agree over `o`: at the first of its centroid and vertices
/// where both have one (the polygons are matched vertex for vertex, so their centroids are
/// one point too).
fn same_sense(sa: &Surface, sb: &Surface, o: &Overlap) -> bool {
    let at = centroid(&o.on_a)
        .into_iter()
        .zip(centroid(&o.on_b))
        .chain(o.on_a.iter().copied().zip(o.on_b.iter().copied()));
    for (ua, ub) in at {
        if let (Some(na), Some(nb)) = (normal(sa, ua), normal(sb, ub)) {
            return na.dot(nb) > 0.0;
        }
    }
    true
}

/// The deepest bisection of a pair's shared box in [`apart`]: at most
/// `2^(APART_DEPTH + 1) - 1` boxes, one work unit each.
const APART_DEPTH: u32 = 8;

/// The least and greatest `|t|` over `[lo, hi]`.
fn abs_range(lo: f64, hi: f64) -> [f64; 2] {
    let near = if lo <= 0.0 && 0.0 <= hi {
        0.0
    } else {
        lo.abs().min(hi.abs())
    };
    [near, lo.abs().max(hi.abs())]
}

/// The box `x` in `f`'s coordinates, `[lo, hi]` per axis: the box of its corners'
/// coordinates, which holds every point of `x` (a box is the hull of its corners and the
/// map is affine). With a bound on the coordinates' size, for the rounding slack.
fn local(f: &Frame, x: &Extent3d) -> ([[f64; 2]; 3], f64) {
    let o = f.origin();
    let axes = [f.x().as_vec(), f.y().as_vec(), f.z().as_vec()];
    let mut out = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    let mut size: f64 = 0.0;
    for c in x.corners() {
        let d = c - o;
        size = size.max(c.x.abs() + o.x.abs() + c.y.abs() + o.y.abs() + c.z.abs() + o.z.abs());
        for (r, a) in out.iter_mut().zip(axes) {
            let t = d.dot(a);
            r[0] = r[0].min(t);
            r[1] = r[1].max(t);
        }
    }
    (out, size)
}

/// An enclosure `[lo, hi]` of `g` over the box `x`, where `g` is a function zero exactly on
/// the surface `s` and 1-Lipschitz (so `|g(p)|` is at most `p`'s distance from `s`), with
/// the size of the numbers it is computed from; `None` for a NURBS surface.
///
/// In the kind's frame, with `rho` the distance from the z axis and `h` the height: a plane
/// `h`; a cylinder `rho - r`; a sphere `|p| - r`; a cone `rho cos(a) - h sin(a) - r cos(a)`
/// (the signed distance in the half-plane of `(rho, h)` from the line `rho = r + h tan(a)`,
/// whose part at `rho >= 0` is the one nappe the cone has); a torus
/// `hypot(rho - R, h) - r` (a ring torus, `r < R`, which the kind enforces: a spindle's
/// inner part is not this zero set). Each is monotone in `|x|`, `|y|`, `rho`, `h` or `|rho - R|`,
/// so the ends of those ranges over the box give its range.
fn level_range(s: &Surface, x: &Extent3d) -> Option<([f64; 2], f64)> {
    let frame = match s {
        Surface::Plane(k) => k.frame(),
        Surface::Cylinder(k) => k.frame(),
        Surface::Cone(k) => k.frame(),
        Surface::Sphere(k) => k.frame(),
        Surface::Torus(k) => k.frame(),
        _ => return None,
    };
    let ([lx, ly, lz], size) = local(frame, x);
    let [ax, bx] = abs_range(lx[0], lx[1]);
    let [ay, by] = abs_range(ly[0], ly[1]);
    let rho = [fmath::hypot(ax, ay), fmath::hypot(bx, by)];
    Some(match s {
        Surface::Plane(_) => (lz, size),
        Surface::Cylinder(k) => {
            let r = k.radius().mm();
            ([rho[0] - r, rho[1] - r], size + r)
        }
        Surface::Sphere(k) => {
            let r = k.radius().mm();
            let [az, bz] = abs_range(lz[0], lz[1]);
            let d = [fmath::hypot(rho[0], az), fmath::hypot(rho[1], bz)];
            ([d[0] - r, d[1] - r], size + r)
        }
        Surface::Cone(k) => {
            let r = k.radius().mm();
            let (sin, cos) = fmath::sin_cos(k.half_angle());
            let [hs0, hs1] = [lz[0] * sin, lz[1] * sin];
            let (hs_lo, hs_hi) = (hs0.min(hs1), hs0.max(hs1));
            (
                [
                    rho[0] * cos - hs_hi - r * cos,
                    rho[1] * cos - hs_lo - r * cos,
                ],
                size + r,
            )
        }
        Surface::Torus(k) => {
            let (big, r) = (k.major().mm(), k.minor().mm());
            let [ar, br] = abs_range(rho[0] - big, rho[1] - big);
            let [az, bz] = abs_range(lz[0], lz[1]);
            (
                [fmath::hypot(ar, az) - r, fmath::hypot(br, bz) - r],
                size + big + r,
            )
        }
        _ => return None,
    })
}

/// Whether `s` has no point within `reach` of the box `x`, by [`level_range`] outside
/// `[-reach, reach]` with a slack for the rounding of the frame's coordinates.
fn clear_of(s: &Surface, x: &Extent3d, reach: f64) -> bool {
    level_range(s, x).is_some_and(|([lo, hi], size)| {
        let slack = 64.0 * f64::EPSILON * (1.0 + size);
        lo > reach + slack || hi < -(reach + slack)
    })
}

/// The two halves of `x` across its longest side.
fn halves(x: Extent3d) -> Option<[Extent3d; 2]> {
    let (lo, hi) = (x.min(), x.max());
    let s = x.size();
    let (mut a, mut b) = (hi, lo);
    if s.x >= s.y && s.x >= s.z {
        let m = 0.5 * (lo.x + hi.x);
        a.x = m;
        b.x = m;
    } else if s.y >= s.z {
        let m = 0.5 * (lo.y + hi.y);
        a.y = m;
        b.y = m;
    } else {
        let m = 0.5 * (lo.z + hi.z);
        a.z = m;
        b.z = m;
    }
    Some([
        Extent3d::from_corners(lo, a)?,
        Extent3d::from_corners(b, hi)?,
    ])
}

/// Whether two faces provably have no points within `reach` of each other (72
/// §14.30): asked of a pair with no closed form before refusing it, so a pair whose
/// boxes meet but whose faces do not is dropped instead.
///
/// The faces lie in their boxes `xa` and `xb`. Two points `p` of `a` and `q` of `b` within
/// `reach` both lie in the boxes each grown by `reach`, and there `p` is on `sa` and within
/// `reach` of `sb`. So if every piece of a cover of the grown boxes' overlap is clear of one
/// of the surfaces by more than `reach` ([`clear_of`]), there are no such points. The
/// overlap is bisected across its longest side, depth first, down to [`APART_DEPTH`]; the
/// first piece at that depth clear of neither is the answer (it may touch). `None` is the
/// proof that the faces do not touch; a piece is only "not proved", the region the refusal
/// names.
fn apart(
    sa: &Surface,
    xa: Extent3d,
    sb: &Surface,
    xb: Extent3d,
    reach: f64,
    budget: &mut Budget,
) -> Result<Option<Extent3d>, BooleanError> {
    let (Some(ga), Some(gb)) = (xa.expanded(reach), xb.expanded(reach)) else {
        return Ok(Some(xa.intersect(xb).unwrap_or_else(|| xa.union(xb))));
    };
    let Some(shared) = ga.intersect(gb) else {
        return Ok(None);
    };
    let mut stack = vec![(shared, 0)];
    while let Some((x, depth)) = stack.pop() {
        budget.charge(1)?;
        if clear_of(sa, &x, reach) || clear_of(sb, &x, reach) {
            continue;
        }
        if depth >= APART_DEPTH {
            return Ok(Some(x));
        }
        let Some([lo, hi]) = halves(x) else {
            return Ok(Some(x));
        };
        stack.push((hi, depth + 1));
        stack.push((lo, depth + 1));
    }
    Ok(None)
}

/// A pair's answer as this stage reads it, from the closed forms or the general
/// intersector: curves (each with whether it is closed), isolated points and coincident
/// pieces.
struct Found {
    curves: Vec<(IntersectionCurve, bool)>,
    /// Each curve's B-spline pcurves as [`Section::pcurves`] holds them, in `curves`'
    /// order.
    given: Vec<[Option<NurbsCurve<2>>; 2]>,
    /// Each curve's sampled deviation where its branch was taken by the pin's sampled span
    /// test ([`sampled_deviation`], `Owed::TracedSpan`), in `curves`' order; `None` where
    /// its certificate holds.
    sampled: Vec<Option<f64>>,
    /// Each curve's [`Stated`] bounds, in `curves`' order; `None` for a closed form.
    stated: Vec<Option<Stated>>,
    points: Vec<Point3>,
    /// Where curves cross, the surfaces tangent there (two equal cylinders whose axes
    /// meet): the curves are cut there, and the point is a vertex of each piece.
    branches: Vec<Point3>,
    coincident: Vec<Overlap>,
}

impl Found {
    /// The closed forms' answer; `None` for a kind of answer this stage does not read.
    fn closed(answer: Intersection) -> Option<Self> {
        let (curves, points, branches, coincident) = match answer {
            Intersection::Empty => (Vec::new(), Vec::new(), Vec::new(), Vec::new()),
            Intersection::Coincident(pieces) => (Vec::new(), Vec::new(), Vec::new(), pieces),
            Intersection::Pieces { curves, points } => (
                curves
                    .into_iter()
                    .map(|c| {
                        let closed = match &c.curve {
                            Curve::Circle(_) | Curve::Ellipse(_) => c.span.length() >= FULL_TURN,
                            // A loop through a node (a nodal pair's lobe): over its whole
                            // domain, its ends the same point to the bit.
                            Curve::Nurbs(n) => {
                                let d = n.domain();
                                c.span == d
                                    && matches!(
                                        (n.point(d.min(), Approach::Above), n.point(d.max(), Approach::Below)),
                                        (Ok(p), Ok(q)) if p == q
                                    )
                            }
                            _ => false,
                        };
                        (c, closed)
                    })
                    .collect(),
                points.iter().map(|p| p.point).collect(),
                points
                    .iter()
                    .filter(|p| p.contact == Contact::Tangent)
                    .map(|p| p.point)
                    .collect(),
                Vec::new(),
            ),
            _ => return None,
        };
        Some(Self {
            given: vec![[None, None]; curves.len()],
            sampled: vec![None; curves.len()],
            stated: vec![None; curves.len()],
            curves,
            points,
            branches,
            coincident,
        })
    }

    /// The general intersector's answer: each 3D B-spline over its knots' domain, with the
    /// pcurves traced beside it (stage 5 writes them where a surface has no exact pcurve;
    /// a join keeps a side's only where both arcs' run on in uv, and a closed curve's only
    /// where it closes in uv), its touches and coincident pieces. A seam or pole node splits a branch only because one surface's
    /// uv is not continuous there; the 3D curve is, so the two arcs at such a node are
    /// joined into one curve, and an arc that comes back to its own start is a closed loop.
    /// Ends at crossings (and at any node not joined) are cut there by the merged points as
    /// any curve's are, or the piece is loose. The intersector is asked for
    /// `Resolution::approx` (half the zone). A branch whose certificate is still looser
    /// (the march's, beside a node) is taken by the pin's own test instead, its spans
    /// sampled against the same bar ([`sampled_deviation`], BO40), and kept Sampled
    /// (`Owed::TracedSpan`); one that fails the samples too is refused `Uncertified`: with
    /// the whole zone as the bar the later stages built wrong or undecided bodies (73
    /// §25.2, §27). `surfaces` are the two the branches were traced on.
    fn traced(
        t: Traced,
        res: Resolution,
        seams: [[Option<f64>; 2]; 2],
        surfaces: [&Surface; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        let tol = res.approx();
        let mut arcs: Vec<Arc3> = Vec::with_capacity(t.branches.len());
        for mut b in t.branches {
            let c = &b.certificate;
            let loose = c.to_intersection > tol
                || c.on_surface
                    .iter()
                    .any(|o| matches!(o, OnSurface::Within(w) if *w > tol));
            let sampled = if loose {
                let Some((curve, pcurves, dev)) =
                    refit(&b.curve, &b.pcurves, surfaces, tol.mm(), budget, stop)?
                else {
                    let d = b.curve.domain();
                    let at = b
                        .curve
                        .point(d.min(), Approach::Above)
                        .map_or(Point3::ORIGIN, |[x, y, z]| Point3::new(x, y, z));
                    return Err(SsiError::Uncertified { at });
                };
                b.curve = Arc::new(curve);
                b.pcurves = pcurves;
                Some(dev)
            } else {
                None
            };
            let node = |e: End| match e {
                End::Node(k) => t.nodes.get(k).filter(|n| joins(n.kind)).map(|_| k),
                End::Rim(_) => None,
            };
            let d = b.curve.domain();
            let at = |t: f64| b.curve.point(t, Approach::Above).ok();
            // Both ends on the boxes' rims at one point: the rim there is a periodic box's
            // seam (the box is one period), which the curve crosses; in space it is a loop.
            let rims = match b.ends {
                Ends::Open { start, end } => [start, end].map(|e| matches!(e, End::Rim(_))),
                Ends::Closed => [false, false],
            };
            let (ends, closed) = match b.ends {
                Ends::Open {
                    start: End::Rim(_),
                    end: End::Rim(_),
                } => match (at(d.min()), at(d.max())) {
                    (Some(p), Some(q)) if dist(p, q) <= tol.mm() => ([None, None], true),
                    _ => ([None, None], false),
                },
                Ends::Open { start, end } => ([node(start), node(end)], false),
                Ends::Closed => ([None, None], true),
            };
            let [pa, pb] = b.pcurves;
            arcs.push(Arc3 {
                curve: Arc::unwrap_or_clone(b.curve),
                pcurves: [pa, pb].map(|p| nurbs2(p).filter(|n| n.domain() == d)),
                // A refitted branch states its sampled deviation (read as Sampled where the
                // edge and its uses are written), a certified one its certificate.
                stated: sampled.map_or_else(
                    || Stated::of(&b.certificate),
                    |dev| Stated {
                        to_intersection: dev,
                        on_surface: [dev, dev],
                    },
                ),
                contact: b.contact,
                ends,
                rims,
                closed,
                sampled,
            });
        }
        // Join at each seam or pole node met by exactly one arc's end and another's (or
        // the same arc's) start, in node order.
        for k in 0..t.nodes.len() {
            let at_end: Vec<usize> = (0..arcs.len())
                .filter(|&i| arcs.get(i).is_some_and(|a| a.ends[1] == Some(k)))
                .collect();
            let at_start: Vec<usize> = (0..arcs.len())
                .filter(|&i| arcs.get(i).is_some_and(|a| a.ends[0] == Some(k)))
                .collect();
            let (&[i], &[j]) = (at_end.as_slice(), at_start.as_slice()) else {
                continue;
            };
            if i == j {
                if let Some(a) = arcs.get_mut(i) {
                    a.ends = [None, None];
                    a.closed = true;
                }
                continue;
            }
            let (Some(a), Some(b)) = (arcs.get(i), arcs.get(j)) else {
                continue;
            };
            let Some(curve) = joined(&a.curve, &b.curve) else {
                continue;
            };
            let [pa, pb] = &a.pcurves;
            let [qa, qb] = &b.pcurves;
            let pcurves = [(pa, qa), (pb, qb)].map(|pq| match pq {
                (Some(p), Some(q)) => joined_on(p, q),
                _ => None,
            });
            let merged = Arc3 {
                curve,
                pcurves,
                stated: a.stated.max(b.stated),
                contact: a.contact,
                ends: [a.ends[0], b.ends[1]],
                rims: [a.rims[0], b.rims[1]],
                closed: false,
                sampled: worse(a.sampled, b.sampled),
            };
            let (lo, hi) = (i.min(j), i.max(j));
            arcs.remove(hi);
            arcs.remove(lo);
            arcs.insert(lo, merged);
        }
        // An arc leaving across a rim where another comes back in: the rim is a periodic
        // box's seam (the box is one period), which the curve crosses, on a face whose own
        // boundary has no edge there (a seam a Boolean dropped). In space it is one curve,
        // joined as at a seam node; its pcurves join where they meet in uv a whole number
        // of periods apart (75 §13.85d).
        while let Some((i, j, shift)) = rim_join(&arcs, seams, tol.mm()) {
            let (Some(a), Some(b)) = (arcs.get(i), arcs.get(j)) else {
                break;
            };
            let Some(curve) = joined(&a.curve, &b.curve) else {
                break;
            };
            let [pa, pb] = &a.pcurves;
            let [qa, qb] = &b.pcurves;
            let [sa, sb] = shift;
            let pcurves = [(pa, qa, sa), (pb, qb, sb)].map(|pq| match pq {
                (Some(p), Some(q), d) => joined_on(p, &moved(q, d)?),
                _ => None,
            });
            let d = curve.domain();
            let at = |t: f64| curve.point(t, Approach::Above).ok();
            let closed =
                matches!((at(d.min()), at(d.max())), (Some(p), Some(q)) if dist(p, q) <= tol.mm());
            let merged = Arc3 {
                curve,
                pcurves,
                stated: a.stated.max(b.stated),
                contact: a.contact,
                ends: if closed {
                    [None, None]
                } else {
                    [a.ends[0], b.ends[1]]
                },
                rims: if closed {
                    [false, false]
                } else {
                    [a.rims[0], b.rims[1]]
                },
                closed,
                sampled: worse(a.sampled, b.sampled),
            };
            let (lo, hi) = (i.min(j), i.max(j));
            arcs.remove(hi);
            arcs.remove(lo);
            arcs.insert(lo, merged);
        }
        // An arc from a seam or pole node to a rim at the same point: the node is on the
        // other box's seam too, where the curve crosses both seams at once (crossed
        // cylinders whose seams meet on the curve). In space it is a loop, closed as two
        // rim ends that meet are (73 §27). So is an arc joined at nodes whose two ends are
        // rims at one point: a loop that crosses one box's seam twice and the other's once,
        // away from those (a radial hole whose seam lies across the drum's, BO30).
        for a in &mut arcs {
            let both = a.ends.iter().zip(a.rims).all(|(e, r)| e.is_some() || r);
            if a.closed || !both {
                continue;
            }
            let d = a.curve.domain();
            let at = |t: f64| a.curve.point(t, Approach::Above).ok();
            if let (Some(p), Some(q)) = (at(d.min()), at(d.max()))
                && dist(p, q) <= tol.mm()
            {
                a.ends = [None, None];
                a.closed = true;
            }
        }
        // A closed curve's pcurve is kept only where it closes in uv too: on a NURBS face
        // whose `u` is bounded, a loop round the surface leaves across one rim and comes
        // back across the other.
        for a in &mut arcs {
            if a.closed {
                for p in &mut a.pcurves {
                    if p.as_ref().is_some_and(|n| !closes(n)) {
                        *p = None;
                    }
                }
            }
        }
        let given = arcs.iter().map(|a| a.pcurves.clone()).collect();
        let sampled = arcs.iter().map(|a| a.sampled).collect();
        let stated = arcs.iter().map(|a| Some(a.stated)).collect();
        let curves = arcs
            .into_iter()
            .map(|a| {
                let span = a.curve.domain();
                let c = IntersectionCurve {
                    curve: Curve::Nurbs(Arc::new(a.curve)),
                    span,
                    contact: a.contact,
                };
                (c, a.closed)
            })
            .collect();
        Ok(Self {
            curves,
            given,
            sampled,
            stated,
            points: t.touches.into_iter().map(|p| p.point).collect(),
            branches: t
                .nodes
                .iter()
                .filter(|n| n.kind == NodeKind::Crossing)
                .map(|n| n.point)
                .collect(),
            coincident: t.coincident,
        })
    }
}

/// The distance between two points given as coordinates.
fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    Point3::new(p[0], p[1], p[2]).distance(Point3::new(q[0], q[1], q[2]))
}

/// A traced arc while seam and pole splits are joined: its curve, contact, the seam or
/// pole node at each end (`None` for a rim, a crossing or a closed loop) and whether it
/// is a closed loop.
struct Arc3 {
    curve: NurbsCurve<3>,
    /// Its B-spline pcurves on the first and second surface, on its parameter; `None` for
    /// one that is not a B-spline over the curve's domain, or that a join dropped.
    pcurves: [Option<NurbsCurve<2>>; 2],
    /// What its certificate states.
    stated: Stated,
    contact: Contact,
    ends: [Option<usize>; 2],
    /// Whether it starts, and ends, across a rim.
    rims: [bool; 2],
    closed: bool,
    /// Its sampled deviation where it was taken by the sampled span test (`Found::sampled`).
    sampled: Option<f64>,
}

/// The larger of two sampled deviations, where either is one.
fn worse(a: Option<f64>, b: Option<f64>) -> Option<f64> {
    match (a, b) {
        (Some(x), Some(y)) => Some(x.max(y)),
        (x, y) => x.or(y),
    }
}

/// A loose branch as the pin's intersector would emit it: re-traced by Hermite cubic spans
/// whose ends are points of the intersection (the pin marches Hermite cubics, so its curves
/// have few spans where the certified march's chords, at a sag within half the bar, have
/// thousands). The branch only guides: each span end is its point solved onto both surfaces
/// ([`onto`]), and each span is kept where the pin's span test passes on it, else halved
/// ([`hermite_spans`]); the whole is then judged by [`sampled_deviation`]. `None` where the
/// spans do not pass ([`MAX_HERMITE_SPANS`] reached, a span that cannot be halved or an end
/// that does not solve) or the test fails: the branch is then refused as before.
pub(crate) fn refit(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, [Curve2; 2], f64)>, SsiError> {
    // The refit spends at most a share of what the call has left, charged to it after: a
    // branch too costly to refit stays refused, and the call keeps the rest to build with.
    // A refit that runs out records the batch it was charging past its share; the call is
    // charged the share at most.
    let share = budget.remaining() / REFIT_BUDGET_SHARE;
    let mut own = Budget::new(share);
    let out = refit_within(curve, pcurves, surfaces, tol, &mut own, stop);
    budget.charge(own.used().min(share))?;
    out
}

/// [`refit`] within the budget it is given.
fn refit_within(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, [Curve2; 2], f64)>, SsiError> {
    let [Curve2::Nurbs(na), Curve2::Nurbs(nb)] = pcurves else {
        return Ok(None);
    };
    let uv: [&NurbsCurve<2>; 2] = [na, nb];
    let Some(spans) = hermite_spans(curve, uv, surfaces, tol, budget, stop)? else {
        return Ok(None);
    };
    let (Some(c3), Some(pa), Some(pb)) = (
        chain(&spans, |s| s.space),
        chain(&spans, |s| s.uv.0),
        chain(&spans, |s| s.uv.1),
    ) else {
        return Ok(None);
    };
    let pcurves = [pa, pb].map(|p| Curve2::Nurbs(Arc::new(p)));
    Ok(sampled_deviation(&c3, &pcurves, surfaces, tol).map(|dev| (c3, pcurves, dev)))
}

/// The share of the call's remaining budget a refit may spend, as its divisor ([`refit`]).
const REFIT_BUDGET_SHARE: u64 = 4;

/// The most Hermite spans a refit makes: [`scx_nurbs::fit::MAX_CONTROL_POINTS`] control
/// points of the chain.
const MAX_HERMITE_SPANS: usize = scx_nurbs::fit::MAX_CONTROL_POINTS / 3;

/// One end of a Hermite span: the point and the first derivative of the curve and of each
/// pcurve at a parameter.
#[derive(Clone, Copy)]
struct Jet<const D: usize> {
    at: [f64; D],
    d1: [f64; D],
}

/// A span's end on the curve and its two pcurves.
#[derive(Clone, Copy)]
struct Ends3 {
    t: f64,
    space: Jet<3>,
    uv: (Jet<2>, Jet<2>),
}

/// A Hermite span's Bezier points on the curve and its two pcurves, over `[from, to]`.
#[derive(Clone, Copy)]
struct Span3 {
    from: f64,
    to: f64,
    space: [[f64; 3]; 4],
    uv: ([[f64; 2]; 4], [[f64; 2]; 4]),
}

/// The jet of `c` at `t`, on the side `side` picks.
fn jet<const D: usize>(c: &NurbsCurve<D>, t: f64, side: Approach) -> Option<Jet<D>> {
    let [at, d1] = c.derivs::<2>(t, side).ok()?;
    Some(Jet { at, d1 })
}

/// The ends at `t`, each curve on the side `side` picks.
fn ends_at(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    t: f64,
    side: Approach,
) -> Option<Ends3> {
    let [a, b] = uv;
    Some(Ends3 {
        t,
        space: jet(curve, t, side)?,
        uv: (jet(a, t, side)?, jet(b, t, side)?),
    })
}

/// The branch's ends at `t` solved onto the intersection of `surfaces`, as the pin's
/// `SurfaceLocalSurfaceIntersect` solves each traced point: Newton on the four unknowns of
/// both pcurves' points, `S_A(u, v) = S_B(s, t)` and the middle of the two on the plane
/// through the branch's point across its tangent, from the pcurves' points (at most
/// [`ONTO_STEPS`] steps, while each step is at most half the last after the first two). The
/// point is the middle of the two surface points; the curve's derivative is along
/// `n_A x n_B`, on the branch's side and of its speed, and each pcurve's is the uv velocity
/// on its surface that gives it. `None` where Newton does not settle within a sixteenth of
/// `tol` (beside a pole, where a surface's chart is singular and the uv steps do not
/// contract): there the pin's step fails too, and the branch stays refused.
fn onto(e: Ends3, surfaces: [&Surface; 2], tol: f64) -> Option<Ends3> {
    let v3 = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    let x0 = Point3::new(e.space.at[0], e.space.at[1], e.space.at[2]);
    let n = Vec3::from(v3(e.space.d1).normalized()?);
    let mut uv = [e.uv.0.at, e.uv.1.at].map(|[u, v]| Point2::new(u, v));
    let partials = |s: &Surface, q: Point2| {
        let j = s.jet::<1>(q, [Approach::Above; 2]);
        Some((s.point(q), j.get(1, 0)?, j.get(0, 1)?))
    };
    let mut last = f64::INFINITY;
    let mut settled = None;
    for step in 0..ONTO_STEPS {
        let (pa, au, av) = partials(surfaces[0], uv[0])?;
        let (pb, bu, bv) = partials(surfaces[1], uv[1])?;
        let d = pa - pb;
        let m = pa + (pb - pa) * 0.5;
        let plane = (m - x0).dot(n);
        if d.length() <= tol / 16.0 && plane.abs() <= tol / 16.0 {
            settled = Some((m, [(au, av), (bu, bv)]));
        }
        let a = [
            [au.x, av.x, -bu.x, -bv.x],
            [au.y, av.y, -bu.y, -bv.y],
            [au.z, av.z, -bu.z, -bv.z],
            [
                0.5 * au.dot(n),
                0.5 * av.dot(n),
                0.5 * bu.dot(n),
                0.5 * bv.dot(n),
            ],
        ];
        let Ok([du, dv, ds, dt]) = solve4(&a, &[-d.x, -d.y, -d.z, -plane]) else {
            break;
        };
        let size = du.abs().max(dv.abs()).max(ds.abs()).max(dt.abs());
        if !size.is_finite() || (step >= 2 && size > 0.5 * last) {
            break;
        }
        let scale = uv[0]
            .x
            .abs()
            .max(uv[0].y.abs())
            .max(uv[1].x.abs())
            .max(uv[1].y.abs())
            + 1.0;
        if size <= 4.0 * f64::EPSILON * scale {
            break;
        }
        last = size;
        uv = [
            Point2::new(uv[0].x + du, uv[0].y + dv),
            Point2::new(uv[1].x + ds, uv[1].y + dt),
        ];
        settled = None;
    }
    let (m, [(au, av), (bu, bv)]) = settled?;
    let along = Vec3::from(au.cross(av).cross(bu.cross(bv)).normalized()?);
    let speed = v3(e.space.d1).length();
    let t = if along.dot(n) < 0.0 { -along } else { along } * speed;
    let velocity = |su: Vec3, sv: Vec3| {
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = a * c - b * b;
        let (ru, rv) = (su.dot(t), sv.dot(t));
        (det > 0.0 && det.is_finite()).then(|| [(c * ru - b * rv) / det, (a * rv - b * ru) / det])
    };
    Some(Ends3 {
        t: e.t,
        space: Jet {
            at: [m.x, m.y, m.z],
            d1: [t.x, t.y, t.z],
        },
        uv: (
            Jet {
                at: uv[0].to_array(),
                d1: velocity(au, av)?,
            },
            Jet {
                at: uv[1].to_array(),
                d1: velocity(bu, bv)?,
            },
        ),
    })
}

/// The most Newton steps [`onto`] takes.
const ONTO_STEPS: usize = 16;

/// The cubic Hermite span from `a` to `b` over a parameter step `h`, as Bezier points.
fn hermite<const D: usize>(a: &Jet<D>, b: &Jet<D>, h: f64) -> [[f64; D]; 4] {
    let off = |p: [f64; D], d: [f64; D], k: f64| {
        let mut o = p;
        for (x, v) in o.iter_mut().zip(d) {
            *x += v * k;
        }
        o
    };
    [
        a.at,
        off(a.at, a.d1, h / 3.0),
        off(b.at, b.d1, -h / 3.0),
        b.at,
    ]
}

/// The cubic Bezier `p` at `s` in `[0, 1]`.
fn bezier3<const D: usize>(p: &[[f64; D]; 4], s: f64) -> [f64; D] {
    let r = 1.0 - s;
    let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let mut out = [0.0; D];
    for (q, wi) in p.iter().zip(w) {
        for (o, x) in out.iter_mut().zip(q) {
            *o += wi * x;
        }
    }
    out
}

/// The pin's march of Hermite spans (`sm_TraceCurve` with `TestSpanAccuracy`) over the
/// branch's parameter, with the branch as its predictor: each span a Hermite cubic of the
/// curve and its two pcurves through their ends solved onto the intersection ([`onto`]),
/// tested at [`SPAN_SAMPLES`] points (the pcurves' surface points within `tol` of each
/// other and of the curve's point, the pin's test), and halved at its middle parameter
/// where the test fails. The spans in order; `None` where more than [`MAX_HERMITE_SPANS`]
/// are needed, a failing span's middle is not inside it, an end does not solve, or the
/// refit's budget share runs out. The pin passes a span shorter than `1/1500` of the
/// interval untested; here every span is tested, and the span count and budget bound the
/// work instead.
fn hermite_spans(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Span3>>, SsiError> {
    let d = curve.domain();
    let (lo, hi) = (d.min(), d.max());
    let solved =
        |t: f64, side: Approach| ends_at(curve, uv, t, side).and_then(|e| onto(e, surfaces, tol));
    let Some(mut last) = solved(lo, Approach::Above) else {
        return Ok(None);
    };
    let Some(end) = solved(hi, Approach::Below) else {
        return Ok(None);
    };
    // The span ends still ahead, the nearest last (the pin's stack).
    let mut ahead = vec![end];
    let mut out = Vec::new();
    while let Some(&next) = ahead.last() {
        stop.check().map_err(|_| SsiError::Stopped)?;
        // Out of the refit's share: not refitted (the call keeps the rest).
        if budget.charge(1).is_err() {
            return Ok(None);
        }
        let h = next.t - last.t;
        let span = Span3 {
            from: last.t,
            to: next.t,
            space: hermite(&last.space, &next.space, h),
            uv: (
                hermite(&last.uv.0, &next.uv.0, h),
                hermite(&last.uv.1, &next.uv.1, h),
            ),
        };
        let within = (1..=SPAN_SAMPLES).all(|i| {
            let s = f64::from(i) / f64::from(SPAN_SAMPLES + 1);
            let [x, y, z] = bezier3(&span.space, s);
            let c = Point3::new(x, y, z);
            let [ua, va] = bezier3(&span.uv.0, s);
            let [ub, vb] = bezier3(&span.uv.1, s);
            let pa = surfaces[0].point(Point2::new(ua, va));
            let pb = surfaces[1].point(Point2::new(ub, vb));
            pa.distance(pb).max(pa.distance(c)).max(pb.distance(c)) <= tol
        });
        if within {
            out.push(span);
            last = next;
            ahead.pop();
            continue;
        }
        let mid = last.t + h / 2.0;
        if out.len() + ahead.len() >= MAX_HERMITE_SPANS || mid <= last.t || mid >= next.t {
            return Ok(None);
        }
        let Some(m) = solved(mid, Approach::Above) else {
            return Ok(None);
        };
        ahead.push(m);
    }
    Ok(Some(out))
}

/// The C1 cubic through the spans' Bezier points that `pick` takes, each span between its
/// own two knots (each inner break a triple knot), on the branch's parameter.
fn chain<const D: usize>(
    spans: &[Span3],
    pick: impl Fn(&Span3) -> [[f64; D]; 4],
) -> Option<NurbsCurve<D>> {
    let (first, rest) = spans.split_first()?;
    let mut knots = vec![first.from; 4];
    let mut points = pick(first).to_vec();
    for s in rest {
        knots.extend([s.from; 3]);
        points.extend(pick(s).into_iter().skip(1));
    }
    let last = rest.last().unwrap_or(first);
    knots.extend([last.to; 4]);
    let kv = KnotVector::new(3, knots).ok()?;
    NurbsCurve::new(kv, points, None).ok()
}

/// How many points of each span the sampled span test checks: the pin's `NUM_TEST_POINTS`.
const SPAN_SAMPLES: u32 = 5;

/// Normals closer to parallel than this (the squared sine of their angle) leave the
/// sampled span test no plane pair to solve: the branch stays refused.
const SAMPLED_PARALLEL: f64 = 1e-12;

/// The pin's sampled span test (`intersect::surface_intersector::test_span_accuracy`,
/// ported for BO40): on each knot span of `curve`, [`SPAN_SAMPLES`] interior points, each
/// the curve's point `p` and each pcurve's point `S_i(uv_i(t))` on its surface. The
/// intersection near `p` is solved to first order on the plane across the curve (the two
/// tangent planes at the surface points and the plane through `p` across `n_a x n_b`, as
/// the pin's local point solve does by Newton); the deviation at the sample is the largest
/// of `p`'s distance from that point and from both surface points. The branch's deviation,
/// where every sample is within `tol`; `None` where one is not, where a pcurve is not on
/// the curve's parameter, or where the normals are parallel (a tangent contact the solve
/// cannot place). A sampled test, not a bound: the result is Sampled (`Owed::TracedSpan`).
pub(crate) fn sampled_deviation(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
) -> Option<f64> {
    let d = curve.domain();
    if pcurves
        .iter()
        .any(|p| !matches!(p.domain(), ParamDomain::Bounded(pd) if pd == d))
    {
        return None;
    }
    let mut breaks: Vec<f64> = curve
        .knots()
        .iter()
        .copied()
        .filter(|&k| k >= d.min() && k <= d.max())
        .collect();
    breaks.dedup();
    let mut worst = 0.0_f64;
    for w in breaks.windows(2) {
        let &[k0, k1] = w else { continue };
        for i in 1..=SPAN_SAMPLES {
            let t = k0 + (k1 - k0) * f64::from(i) / f64::from(SPAN_SAMPLES + 1);
            let [x, y, z] = curve.point(t, Approach::Above).ok()?;
            let p = Point3::new(x, y, z);
            let mut on = [(Point3::ORIGIN, Vec3::ZERO); 2];
            for (o, (pc, s)) in on.iter_mut().zip(pcurves.iter().zip(surfaces)) {
                let uv = pc.point(t);
                let n = s.normal(uv, [Approach::Above; 2])?;
                *o = (s.point(uv), Vec3::from(n));
            }
            let [(sa, na), (sb, nb)] = on;
            let along = na.cross(nb);
            let den = along.dot(along);
            if den <= SAMPLED_PARALLEL {
                return None;
            }
            let delta = (nb.cross(along) * na.dot(sa - p) + along.cross(na) * nb.dot(sb - p)) / den;
            let dev = delta.length().max(sa.distance(p)).max(sb.distance(p));
            if dev.is_nan() || dev > tol {
                return None;
            }
            worst = worst.max(dev);
        }
    }
    Some(worst)
}

/// The first arc `i` ending across a rim where arc `j` starts across one at the same point
/// (within `tol` in space), with each side's pcurve of `j` to be moved by the whole periods
/// of `seams` (each side's periods, where its box spans one and its face keeps no seam
/// edge) that bring its start to `i`'s end. `None` when no two arcs meet so, or a side's
/// pcurves stand apart by other than whole periods (a bounded NURBS face's rims, which its
/// kept seam edge cuts at instead).
fn rim_join(
    arcs: &[Arc3],
    seams: [[Option<f64>; 2]; 2],
    tol: f64,
) -> Option<(usize, usize, [Point2; 2])> {
    let end = |a: &Arc3, last: bool| {
        let d = a.curve.domain();
        a.curve
            .point(if last { d.max() } else { d.min() }, Approach::Above)
            .ok()
    };
    let uv = |n: &NurbsCurve<2>, last: bool| {
        let d = n.domain();
        n.point(if last { d.max() } else { d.min() }, Approach::Above)
            .ok()
    };
    for (i, a) in arcs.iter().enumerate() {
        if a.closed || !a.rims[1] {
            continue;
        }
        let Some(p) = end(a, true) else { continue };
        for (j, b) in arcs.iter().enumerate() {
            if i == j || b.closed || !b.rims[0] {
                continue;
            }
            if !end(b, false).is_some_and(|q| dist(p, q) <= tol) {
                continue;
            }
            let mut shift = [Point2::new(0.0, 0.0); 2];
            let mut whole = true;
            for ((sh, [pu, pv]), (pc, qc)) in shift
                .iter_mut()
                .zip(seams)
                .zip(a.pcurves.iter().zip(&b.pcurves))
            {
                let (Some(pc), Some(qc)) = (pc, qc) else {
                    continue;
                };
                let (Some([eu, ev]), Some([su, sv])) = (uv(pc, true), uv(qc, false)) else {
                    whole = false;
                    break;
                };
                let k = |g: f64, per: Option<f64>| per.map_or(0.0, |per| (g / per).round() * per);
                *sh = Point2::new(k(eu - su, pu), k(ev - sv, pv));
                whole &= uv_meet([eu, ev], [su + sh.x, sv + sh.y]);
            }
            if whole {
                return Some((i, j, shift));
            }
        }
    }
    None
}

/// The pcurve `n` moved by `d` in uv.
fn moved(n: &NurbsCurve<2>, d: Point2) -> Option<NurbsCurve<2>> {
    if d.x == 0.0 && d.y == 0.0 {
        return Some(n.clone());
    }
    let kv = KnotVector::new(n.degree(), n.knots().to_vec()).ok()?;
    let points = n
        .points()
        .iter()
        .map(|&[u, v]| [u + d.x, v + d.y])
        .collect();
    NurbsCurve::new(kv, points, n.weights().map(<[f64]>::to_vec)).ok()
}

/// Whether a node splits a branch only for one surface's uv (a seam, a pole), so the arcs
/// at it are one curve in space; a crossing is a vertex of the curves through it.
const fn joins(kind: NodeKind) -> bool {
    matches!(kind, NodeKind::Seam | NodeKind::Pole)
}

/// Each direction's period where the box `uv` spans one whole period of `face`'s surface
/// and the face has no seam edge (no edge it uses twice): a face a Boolean made, whose
/// seam was dropped, so that the curve crosses the seam at no point of the face's boundary.
/// None for a face that keeps its seam, whose edge there cuts the curve as any edge does.
fn seams(face: Face<'_>, uv: Extent2d) -> [Option<f64>; 2] {
    let mut edges: Vec<EdgeId> = face
        .loops()
        .flat_map(|l| l.uses().map(|u| u.record().edge))
        .collect();
    let n = edges.len();
    edges.sort_unstable();
    edges.dedup();
    if edges.len() != n {
        return [None, None];
    }
    let d = face.surface().domain();
    let axis = |dom: ParamDomain, e: Extent1d| match dom {
        ParamDomain::Periodic { period, .. } if e.length() >= period => Some(period),
        _ => None,
    };
    [axis(d.u, uv.x_interval()), axis(d.v, uv.y_interval())]
}

/// Stage 4 over the stages before it. A branch point of a pair (where its curves cross, the
/// surfaces tangent there: two equal cylinders whose axes meet) that is inside both faces
/// and at no merged point is a merged point too, added to `found`'s: the pieces of the
/// curves end there ([`branches`]).
///
/// # Errors
///
/// [`BooleanUnsupported::SsiPair`] for a pair of analytic faces whose intersection has no
/// closed form here (72 §5.2); [`BooleanUnsupported::Nurbs`] for a procedural face in a
/// pair whose net cannot stand for it (`traced_as`; a NURBS face and a procedural face's
/// net go to the general intersector, BO23, BO32);
/// [`BooleanDefect::UndecidedSpan`], [`BooleanDefect::LooseSection`] and
/// [`BooleanDefect::LooseSpan`] for the method's own failures; [`BooleanError::Exhausted`]
/// and [`BooleanError::Cancelled`].
pub(crate) fn face_face(
    ops: Operands<'_>,
    found: &mut Interference,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFace, BooleanError> {
    let mut added = Vec::new();
    let mut out = pairs(ops, found, &mut added, budget, stop)?;
    found.points.extend(added);
    out.feet.extend(found.feet.iter().copied());
    Ok(out)
}

/// What the general intersector reads for `o` over its uv box `uv`, and the gap that adds
/// ([`read_as`]; the pair's accuracy then holds it).
///
/// # Errors
///
/// [`BooleanUnsupported::Nurbs`] for a procedural face whose net cannot stand for it (its
/// knots' box short of `uv`, or its bound past the zone).
fn traced_as<'s>(
    o: &Of<'s>,
    uv: &Extent2d,
    res: Resolution,
) -> Result<(Cow<'s, Surface>, f64), BooleanError> {
    let read = read_as(o.face.surface(), uv, res.zone().mm());
    if matches!(*read.0, Surface::Procedural(_)) {
        return Err(BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: o.side.operand(),
            at: scx_brep::Entity::Face(o.face.id()),
        }));
    }
    Ok(read)
}

/// `acc` widened by `bound` (a bound of 0 leaves it as it is).
fn widened(acc: Option<Accuracy>, bound: f64) -> Option<Accuracy> {
    if bound <= 0.0 {
        return acc;
    }
    let extra = Accuracy::new(Length::from_mm(bound));
    match (acc, extra) {
        (Some(a), Some(e)) => Accuracy::new(a.sum(e)),
        (None, e) => e,
        (a, None) => a,
    }
}

/// [`face_face`], the branch points made merged points into `added` (numbered after
/// `found`'s).
#[expect(clippy::too_many_lines, reason = "one pass over the pairs")]
fn pairs(
    ops: Operands<'_>,
    found: &Interference,
    added: &mut Vec<Point>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFace, BooleanError> {
    let touched = &found.touched;
    let ix = Index::of(ops, touched, &found.points);
    let res = ops.a.resolution();
    let mut out = FaceFace::default();
    for &(fa, fb) in &found.pairs {
        stop.check()?;
        let (Some(face_a), Some(face_b), Some(pa), Some(pb)) = (
            ops.a.face(fa),
            ops.b.face(fb),
            touched.parts(Side::A, fa),
            touched.parts(Side::B, fb),
        ) else {
            continue;
        };
        let of = [
            Of {
                side: Side::A,
                face: face_a,
            },
            Of {
                side: Side::B,
                face: face_b,
            },
        ];
        let uv = |o: &Of<'_>| {
            o.face.uv_box().ok_or_else(|| {
                BooleanError::Defect(BooleanDefect::NoUvBox {
                    operand: o.side.operand(),
                    face: o.face.id(),
                })
            })
        };
        let [oa, ob] = of;
        let (ua, ub) = (uv(&oa)?, uv(&ob)?);
        let (sa, sb) = (face_a.surface(), face_b.surface());
        let (ta, tb) = (traced_as(&oa, &ua, res)?, traced_as(&ob, &ub, res)?);
        budget.charge(1)?;
        // A procedural face is worked through its net: the intersectors read the net as
        // the exact surface it is, and the side's accuracy then holds the net's bound too,
        // so the curves found and their reach keep it (BO32).
        let acc = [
            pa.accuracy.unwrap_or(Accuracy::ZERO),
            pb.accuracy.unwrap_or(Accuracy::ZERO),
        ];
        let (acc_a, acc_b) = (widened(pa.accuracy, ta.1), widened(pb.accuracy, tb.1));
        let reach = ops.coincidence(acc_a, acc_b);
        let kinds = [SurfaceKind::of(sa), SurfaceKind::of(sb)];
        // No closed form here: the pair is dropped when its faces provably cannot touch
        // (`apart`, a few hundred box tests), else the general intersector (73 row SM9)
        // answers it, or refuses with its own cause. This is the tangent contact's third
        // tier too (BO22: stated facts, then the closed forms, then tracing): a valley the
        // intersector cannot trace is its `Untraced` or `Singular`.
        let undecided =
            |budget: &mut Budget| -> Result<Option<Extent3d>, BooleanError> {
                let xa = face_a.bounding_box().ok_or(BooleanError::Defect(
                    BooleanDefect::NoFaceBox {
                        operand: Side::A.operand(),
                        face: fa,
                    },
                ))?;
                let xb = face_b.bounding_box().ok_or(BooleanError::Defect(
                    BooleanDefect::NoFaceBox {
                        operand: Side::B.operand(),
                        face: fb,
                    },
                ))?;
                apart(sa, xa, sb, xb, reach, budget)
            };
        let found_here =
            if let Closed::Solved(answer) = analytic::intersect(sa, &ua, sb, &ub, acc, res) {
                match Found::closed(answer) {
                    Some(f) => f,
                    // A kind of answer this stage does not read yet: refused at the first
                    // region `apart` could not clear.
                    None => match undecided(budget)? {
                        Some(x) => {
                            let cause = SsiError::Unresolved {
                                at: x.mid(),
                                size: Length::from_mm(x.max_length()),
                            };
                            return Err(BooleanError::of_ssi(cause, fa, fb, kinds));
                        }
                        None => continue,
                    },
                }
            } else {
                if undecided(budget)?.is_none() {
                    continue;
                }
                let (wa, wb) = (one_period(sa, ua), one_period(sb, ub));
                let seams = [seams(face_a, wa), seams(face_b, wb)];
                let within = res.approx();
                let (na, nb) = (&*ta.0, &*tb.0);
                let traced = general::intersect(na, &wa, nb, &wb, acc, res, within, budget, stop)
                    .map_err(|e| BooleanError::of_ssi(e, fa, fb, kinds))?;
                Found::traced(traced, res, seams, [na, nb], budget, stop)
                    .map_err(|e| BooleanError::of_ssi(e, fa, fb, kinds))?
            };
        let worst = if acc_a >= acc_b { acc_a } else { acc_b };
        let overlaps: Vec<Overlap> = found_here
            .coincident
            .into_iter()
            .filter(|o| has_width(sa, &o.on_a, reach))
            .collect();
        if let Some(first) = overlaps.first() {
            out.coincident.push(Coincidence {
                faces: [fa, fb],
                same: same_sense(sa, sb, first),
                overlaps,
            });
        }
        if found_here.curves.is_empty() && found_here.points.is_empty() {
            continue;
        }
        let mut near = ix.through(fa, fb);
        branches(
            &of,
            (&found_here.curves, &found_here.branches),
            reach,
            (&found.points, added),
            &mut near,
            budget,
            stop,
        )?;
        pole_points(
            &of,
            &found_here.curves,
            res.zone().mm() + reach,
            (&found.points, added),
            &mut near,
            budget,
            stop,
        )?;
        pole_edge_along(
            ops,
            &of,
            (res.zone().mm() + reach, reach),
            [found.points.as_slice(), added.as_slice()],
            &near,
            budget,
            stop,
        )?;
        for ((((c, closed), given), sampled), stated) in found_here
            .curves
            .iter()
            .zip(&found_here.given)
            .zip(&found_here.sampled)
            .zip(&found_here.stated)
        {
            sections(
                ops,
                &ix,
                [&found.points, added],
                &near,
                &of,
                c,
                (given, *sampled),
                *stated,
                *closed,
                reach,
                worst,
                budget,
                stop,
                &mut out.sections,
            )?;
        }
        for &p in &found_here.points {
            // Kept when on both faces and inside one: a point on both boundaries is where
            // their edges meet, a stage-3 point already.
            let (mut outside, mut boundary) = (false, 0);
            for o in &of {
                match place(ops, &ix, *o, p, worst, Want::First, budget, stop)? {
                    Place::Outside => outside = true,
                    Place::Boundary(_) => boundary += 1,
                    Place::Inside | Place::Near => {}
                }
            }
            if !outside && boundary < of.len() {
                let point = near.iter().copied().find(|&i| {
                    merged([&found.points, added], i)
                        .is_some_and(|q| q.at.distance(p) <= reach + q.gap)
                });
                out.touches.push(Touch {
                    faces: [fa, fb],
                    at: p,
                    point,
                });
            }
        }
    }
    for span in &found.spans {
        lying(
            ops,
            touched,
            &ix,
            &found.points,
            span,
            budget,
            stop,
            &mut out.lying,
        )?;
    }
    out.lying.sort_by(|p, q| {
        (p.side, p.edge, p.face)
            .cmp(&(q.side, q.edge, q.face))
            .then(p.t.min().total_cmp(&q.t.min()))
    });
    out.lying.dedup();
    out.feet = ix.feet.into_inner().unwrap_or_else(PoisonError::into_inner);
    Ok(out)
}

/// The merged point `i`: stage 3's, then the branch points stage 4 adds.
fn merged([found, added]: [&[Point]; 2], i: usize) -> Option<&Point> {
    found
        .get(i)
        .or_else(|| i.checked_sub(found.len()).and_then(|k| added.get(k)))
}

/// The points where a pair's curves pass a pole of either face's surface within `zone`
/// (the pole zone of the body's check, the use's reach plus the edge's) at no merged point
/// `near` lists: each the curve's point nearest the pole, a new merged point (no anchor,
/// on both faces) pushed to `added` and to `near` when inside both faces (`BO33b`). A use
/// lifting that near a pole is at the pole there, so the body's check holds an edge that
/// passes it to end there (`PoleNotVertex`): the sections cut each curve at the point, and
/// the pieces end at a vertex beside the pole as a seam crossing there already ends them.
/// A pole within coincidence of the other face is a merged point already, and its curve
/// is cut there.
fn pole_points(
    of: &[Of<'_>; 2],
    curves: &[(IntersectionCurve, bool)],
    zone: f64,
    (found, added): (&[Point], &mut Vec<Point>),
    near: &mut Vec<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let poles: Vec<Point3> = of.iter().flat_map(|o| poles(o.face.surface())).collect();
    for (c, _) in curves {
        let cuts = Cuts::new(&c.curve, &c.span);
        for &pole in &poles {
            let taken = near.iter().any(|&i| {
                merged([found, added.as_slice()], i)
                    .is_some_and(|q| q.at.distance(pole) <= zone + q.gap)
            });
            if taken {
                continue;
            }
            // A conic's nearest point is closed form, as `branches`' distances are; a
            // B-spline's is a foot search.
            if matches!(c.curve, Curve::Nurbs(_)) {
                budget.charge(1)?;
            }
            let Some(t) = cuts.at(pole, zone) else {
                continue;
            };
            let p = c.curve.point(t);
            let mut on: [Vec<On>; 2] = Default::default();
            let mut gap = 0.0_f64;
            for (o, slot) in of.iter().zip(&mut on) {
                let foot = face_foot(o.face, o.side, p, budget, stop)?;
                if foot.side != Some(UvSide::Inside) {
                    break;
                }
                gap = gap.max(foot.distance);
                slot.push(On::Face {
                    face: o.face.id(),
                    uv: foot.uv,
                });
            }
            if on.iter().any(Vec::is_empty) {
                continue;
            }
            near.push(found.len() + added.len());
            added.push(Point {
                at: p,
                anchor: None,
                gap,
                on,
                tangent: false,
            });
        }
    }
    Ok(())
}

/// Refuses a pair where an edge of one face runs from a pole vertex along the other face
/// (`BO32d`): the vertex is a merged point at the pole (within `zone` of it, the vertex within
/// coincidence of the other face), the same edge meets the other face again at a merged
/// point beyond the zone, and the edge's point halfway between the two, by parameter, lies
/// inside the other face within `reach`. The stages read such a contact as two points and a
/// section crossing between them, where the edge lies along the face; the imprint then
/// leaves the pole's loops open or the seeds in disagreement. Refused by name
/// ([`BooleanUnsupported::PoleEdgeAlong`]) until the lying piece is read through the pole's
/// star. One foot per such edge point; a pair with no merged vertex at a pole does no work.
fn pole_edge_along(
    ops: Operands<'_>,
    of: &[Of<'_>; 2],
    (zone, reach): (f64, f64),
    points: [&[Point]; 2],
    near: &[usize],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    for (k, (o, other)) in of.iter().zip(of.iter().rev()).enumerate() {
        let body = ops.of(o.side);
        for pole in poles(o.face.surface()) {
            let at_pole = |q: &Point| q.at.distance(pole) <= zone + q.gap;
            let vertices: Vec<VertexId> = near
                .iter()
                .filter_map(|&i| merged(points, i))
                .filter(|q| at_pole(q))
                .flat_map(|q| q.on.get(k).into_iter().flatten())
                .filter_map(|on| match on {
                    On::Vertex(v) => Some(*v),
                    _ => None,
                })
                .collect();
            if vertices.is_empty() {
                continue;
            }
            for q in near.iter().filter_map(|&i| merged(points, i)) {
                if at_pole(q) {
                    continue;
                }
                // Only a crossing inside the other face: where the far point is on one of its
                // edges or vertices, the lying stretch ends at that boundary, which the stages
                // build.
                if q.on
                    .get(1 - k)
                    .into_iter()
                    .flatten()
                    .any(|on| !matches!(on, On::Face { .. }))
                {
                    continue;
                }
                for on in q.on.get(k).into_iter().flatten() {
                    let On::Edge { edge, t } = *on else {
                        continue;
                    };
                    let Some(ed) = body.edge(edge) else {
                        continue;
                    };
                    let EdgeShape::Curve { curve, interval } = ed.shape() else {
                        continue;
                    };
                    for (v, tv) in ed.ends().into_iter().zip([interval.min(), interval.max()]) {
                        if !vertices.contains(&v) {
                            continue;
                        }
                        let mid = curve.point(0.5 * (t + tv));
                        let foot = face_foot(other.face, other.side, mid, budget, stop)?;
                        if foot.side == Some(UvSide::Inside) && foot.distance <= reach {
                            return Err(BooleanError::Unsupported(
                                BooleanUnsupported::PoleEdgeAlong {
                                    operand: o.side.operand(),
                                    edge,
                                },
                            ));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// The branch points of a pair's answer (the closed forms' tangent points, the general
/// intersector's crossings) that end a curve, lie inside both faces and at no merged
/// point `near` lists: each a new merged point (no anchor, on both faces), pushed to
/// `added` and to `near`. A branch point is where the curves cross, the surfaces tangent:
/// four pieces end there and the faces get a vertex inside. A closed curve counts too: a
/// nodal pair's lobes (the tangent tee, Viviani's figure eight) each start and end at the
/// node, and without the point there the two lobes met at no vertex, so the cells read the
/// node as a contact of two pieces and refused it `non_manifold` (research 74 §85.1); with
/// it the sections cut each lobe at the node like any other. One on a face's boundary is a
/// stage-3 point already (an edge touching the other face there); one outside a face ends
/// no kept piece.
fn branches(
    of: &[Of<'_>; 2],
    (curves, points): (&[(IntersectionCurve, bool)], &[Point3]),
    reach: f64,
    (found, added): (&[Point], &mut Vec<Point>),
    near: &mut Vec<usize>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    for &p in points {
        let ends = |(c, _): &(IntersectionCurve, bool)| {
            [c.span.min(), c.span.max()]
                .into_iter()
                .any(|t| c.curve.point(t).distance(p) <= reach)
        };
        if !curves.iter().any(ends) {
            continue;
        }
        let at_merged = near.iter().any(|&i| {
            merged([found, added.as_slice()], i).is_some_and(|q| q.at.distance(p) <= reach + q.gap)
        });
        if at_merged {
            continue;
        }
        let mut on: [Vec<On>; 2] = Default::default();
        let mut gap = 0.0_f64;
        for (o, slot) in of.iter().zip(&mut on) {
            let foot = face_foot(o.face, o.side, p, budget, stop)?;
            if foot.side != Some(UvSide::Inside) {
                break;
            }
            gap = gap.max(foot.distance);
            slot.push(On::Face {
                face: o.face.id(),
                uv: foot.uv,
            });
        }
        if on.iter().any(Vec::is_empty) {
            continue;
        }
        near.push(found.len() + added.len());
        added.push(Point {
            at: p,
            anchor: None,
            gap,
            on,
            tangent: false,
        });
    }
    Ok(())
}

/// The kept pieces of one curve of a pair, into `out`.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn sections(
    ops: Operands<'_>,
    ix: &Index,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    c: &IntersectionCurve,
    (given, sampled): (&[Option<NurbsCurve<2>>; 2], Option<f64>),
    stated: Option<Stated>,
    closed: bool,
    reach: f64,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<Section>,
) -> Result<(), BooleanError> {
    let [oa, ob] = *of;
    let faces = [oa.face.id(), ob.face.id()];
    let mut cuts: Vec<(f64, usize)> = Vec::new();
    let on_curve = Cuts::new(&c.curve, &c.span);
    for &i in near {
        let Some(p) = merged(points, i) else {
            continue;
        };
        budget.charge(1)?;
        let d = reach + p.gap;
        let t = match on_curve.at(p.at, d) {
            Some(t) => Some(t),
            None => oblique_cut(of, &on_curve, p.at, d, budget, stop)?,
        };
        if let Some(t) = t {
            cuts.push((t, i));
        }
    }
    // A closed B-spline's end is its start: a cut found at (or within rounding of) the
    // end is the cut at the start, else the piece across the closing point would run on
    // past the domain (73 §27).
    if let (Curve::Nurbs(n), true) = (&c.curve, closed) {
        let d = n.domain();
        let near = 1e-12 * d.length();
        for cut in &mut cuts {
            if cut.0 >= d.max() - near {
                cut.0 = d.min();
            }
        }
    }
    cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    // No dedup: `near` lists each point once (a face's points are pushed once per point), and
    // a point gives one cut, so two cuts at one point cannot arise here (§14.43).
    // A closed B-spline is turned to start at its first cut, so the piece across its
    // closing point is one span, `[t_n, t_0 + length]`, as a conic's is `[t_n, t_0 + 2 pi]`.
    let (curve, period) = match (&c.curve, closed, cuts.first()) {
        (Curve::Nurbs(n), true, Some(&(t0, _))) => (
            Curve::Nurbs(Arc::new(turned(n, t0).ok_or(BooleanError::Defect(
                BooleanDefect::LooseSection { faces },
            ))?)),
            c.span.length(),
        ),
        _ => (c.curve.clone(), TAU),
    };
    // Each pcurve turned with its curve, on the same parameter.
    let pcurves = given.clone().map(|p| {
        let p = match (closed, cuts.first()) {
            (true, Some(&(t0, _))) => turned(&p?, t0)?,
            _ => p?,
        };
        Some(Curve2::Nurbs(Arc::new(p)))
    });
    for (t, ends) in pieces(&curve, c.span, closed, period, &cuts, reach) {
        match judge(ops, ix, of, &curve, t, acc, budget, stop)? {
            Verdict::Drop | Verdict::Along(..) => {}
            Verdict::Keep => {
                if beside_pole(of, &curve, &t, ops.a.resolution().zone().mm() + reach) {
                    return Err(BooleanError::Unsupported(
                        BooleanUnsupported::SectionBesidePole { faces },
                    ));
                }
                let ends = match ends {
                    [Some(i), Some(j)] => Some([i, j]),
                    [None, None] if closed => None,
                    _ if spread_end(
                        ops, points, near, of, &curve, t, ends, reach, budget, stop,
                    )? =>
                    {
                        return Err(BooleanError::Unsupported(BooleanUnsupported::TouchSpread {
                            faces,
                        }));
                    }
                    _ => {
                        return Err(BooleanError::Defect(BooleanDefect::LooseSection { faces }));
                    }
                };
                out.push(Section {
                    faces,
                    curve: curve.clone(),
                    t,
                    contact: c.contact,
                    ends,
                    pcurves: pcurves.clone(),
                    sampled: sampled.map(sampled_record),
                    stated,
                });
            }
        }
    }
    Ok(())
}

/// The poles of `s` the body's check holds pcurves to: a sphere's two, a cone's apex, a
/// closed torus's.
pub(crate) fn poles(s: &Surface) -> Vec<Point3> {
    match s {
        Surface::Sphere(k) => k.poles().iter().map(|p| p.point).collect(),
        Surface::Cone(k) => vec![k.pole().point],
        Surface::Torus(k) => k.pole().map(|p| p.point).into_iter().collect(),
        _ => Vec::new(),
    }
}

/// Whether the kept piece `t` of `curve` passes within `zone` of a pole of either face's
/// surface while neither of its ends is that near (`BO33b`). `zone` is the pole zone of the
/// body's check, the use's reach plus the edge's: a pcurve point lifting that near a pole
/// is at the pole there, so a use passing it must end at it. A piece cut at the pole (a
/// pole vertex within coincidence of the other face is a merged point) ends there and
/// passes. The nearest point is the curve's inversion (closed form for conics), as for the
/// cuts.
fn beside_pole(of: &[Of<'_>; 2], curve: &Curve, t: &Extent1d, zone: f64) -> bool {
    let cuts = Cuts::new(curve, t);
    of.iter().flat_map(|o| poles(o.face.surface())).any(|p| {
        let near = |s: f64| curve.point(s).distance(p) <= zone;
        !near(t.min()) && !near(t.max()) && cuts.at(p, zone).is_some()
    })
}

/// Whether a kept piece of a section ends open on an edge that dips across the other side's
/// face by less than the coincidence, beside the dip's tangent merged point.
///
/// Stage 3 collapses such a dip to one tangent point, but a third surface (another face of
/// the edge's body) meets the face in a curve that crosses the edge inside the dip, a chord
/// up to `sqrt(2 r reach)` from the point. The piece's open end is that crossing: within
/// `reach` of an edge through the point, farther than `reach` plus the point's gap from the
/// point (nearer, the cut was missed, a different failure), and with the edge between the two
/// (its point halfway along, in parameter) still within `reach` plus the gap of the other
/// side's surface, so the dip runs unbroken from the point to the end. Building it needs a
/// merged point that records the spread (60 §3.1); until then the answer is
/// [`BooleanUnsupported::TouchSpread`], not a defect.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn spread_end(
    ops: Operands<'_>,
    points: [&[Point]; 2],
    near: &[usize],
    of: &[Of<'_>; 2],
    curve: &Curve,
    t: Extent1d,
    ends: [Option<usize>; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let at = match ends {
        [Some(_), None] => t.max(),
        [None, Some(_)] => t.min(),
        _ => return Ok(false),
    };
    let p = curve.point(at);
    for &i in near {
        let Some(q) = merged(points, i).filter(|q| q.tangent) else {
            continue;
        };
        let within = reach + q.gap;
        if (p - q.at).length() <= within {
            continue;
        }
        for (side, on) in [Side::A, Side::B].into_iter().zip(&q.on) {
            let [oa, ob] = *of;
            let other = if side == Side::A { ob } else { oa };
            for on in on {
                let On::Edge { edge, t: tq } = *on else {
                    continue;
                };
                let Some(ed) = ops.of(side).edge(edge) else {
                    continue;
                };
                let EdgeShape::Curve { curve: e, .. } = ed.shape() else {
                    continue;
                };
                // A point on a curved NURBS edge is not read here yet: refused at the edge,
                // as before (80 `BO23k` as built).
                let Some(EdgeFoot {
                    t: tp, distance: d, ..
                }) = edge_foot(ed, side, p, reach, budget, stop)?
                    .map(|f| f.certified(edge, side))
                    .transpose()?
                else {
                    continue;
                };
                if d > reach {
                    continue;
                }
                let mid = e.point(0.5 * (tq + tp));
                if face_foot(other.face, other.side, mid, budget, stop)?.distance <= within {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Whether one end of a piece is open and the other is a merged point where an edge touches
/// a surface without crossing it (stage 3's tangent point).
///
/// A piece of an edge along a boundary edge of the other side's face (every sample within
/// coincidence of that edge) that ends open on one side and at such a point on the other is
/// the lens of a crossing no deeper than the coincidence: the span's end is where the edge
/// dips, by less than the coincidence, across the face's boundary. By the depth rule (04
/// 11-30, SS4 thin lens) that lens is a touch, and the tangent point stands for it, so the
/// piece adds nothing. Its length is `sqrt(2 r depth)`, which grows with the size, so judging
/// it by its length (the stub rule of [`pieces`]) made the answer change with the scale.
fn touch_end(points: &[Point], ends: [Option<usize>; 2]) -> bool {
    match ends {
        [Some(i), None] | [None, Some(i)] => points.get(i).is_some_and(|p| p.tangent),
        _ => false,
    }
}

/// Whether both ends of the piece of `curve` over `t` are within coincidence of a boundary
/// edge of `of` (each [`Place::Boundary`]).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn along_ends(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    curve: &Curve,
    t: Extent1d,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    for at in [t.min(), t.max()] {
        if !matches!(
            place(ops, ix, of, curve.point(at), acc, Want::First, budget, stop)?,
            Place::Boundary(_)
        ) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the piece of `curve` over `t`, judged along the boundary edge `e` of `of`, lies
/// within `reach` of that edge over its whole length (a touch the edge stands for). A circle
/// along a circular edge is decided by a certificate (`MR1e`: the coaxial sweeps' rims lying on
/// a prism's coplanar cap): [`circle_gap`]'s bound on the two circles, and the piece's
/// angles on the edge's circle inside the edge's interval, by `reach` over its radius. Any
/// other pair by its two ends ([`along_ends`]).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn on_edge(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    curve: &Curve,
    t: Extent1d,
    e: EdgeId,
    reach: f64,
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if let Curve::Circle(a) = curve
        && let Some(ed) = ops.of(of.side).edge(e)
        && let EdgeShape::Curve {
            curve: Curve::Circle(b),
            interval,
        } = ed.shape()
    {
        return Ok(circle_on_arc(a, t, b, *interval, reach));
    }
    along_ends(ops, ix, of, curve, t, acc, budget, stop)
}

/// Whether every point of `a` over `t` is within `reach` of `b` over `interval`: the two
/// circles within `reach` everywhere by [`circle_gap`] (either sense), and `a`'s piece, read
/// as angles on `b`, inside `interval` widened by the angle `reach` spans on `b`.
pub(crate) fn circle_on_arc(
    a: &scx_curve::Circle,
    t: Extent1d,
    b: &scx_curve::Circle,
    interval: Extent1d,
    reach: f64,
) -> bool {
    let (za, zb) = (
        a.frame().z().as_vec() * a.sense().sign(),
        b.frame().z().as_vec() * b.sense().sign(),
    );
    // `a` runs the way `b` does when their normals by sense agree.
    let flip = if za.dot(zb) >= 0.0 { 1.0 } else { -1.0 };
    let rb = b.radius().mm();
    if circle_gap(b, a, flip) > reach || rb <= reach {
        return false;
    }
    let len = t.max() - t.min();
    if interval.max() - interval.min() >= TAU {
        return true;
    }
    // `a`'s start as an angle on `b` (its x axis in `b`'s (x, sense y)).
    let fb = b.frame();
    let d = a.point(if flip > 0.0 { t.min() } else { t.max() }) - fb.origin();
    let at = fmath::atan2(
        d.dot(fb.y().as_vec()) * b.sense().sign(),
        d.dot(fb.x().as_vec()),
    );
    let slack = reach / rb;
    let lo = interval.min() - slack;
    let start = lo + (at - lo).rem_euclid(TAU);
    start + len <= interval.max() + slack
}

/// The piece of the line `curve` over `t` with its one open end carried to the nearest
/// point on the edge beyond it (in `cuts`), when the gap between them lies on one straight
/// boundary edge of `of`: both gap ends within coincidence of that edge, inside it. A segment's
/// distance to a line is convex along it and its foot runs between the ends' feet, so the whole
/// gap is within coincidence of the edge and on the face's closure (`MR1o`: a far
/// `cube-turned-a-hair`, where the window and the crossing differ by the input's rounding over
/// the angle). `None` for any other curve or edge, or no such point.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn bridged(
    ops: Operands<'_>,
    ix: &Index,
    of: Of<'_>,
    curve: &Curve,
    t: Extent1d,
    ends: [Option<usize>; 2],
    cuts: &[(f64, usize)],
    acc: Option<Accuracy>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Extent1d, [usize; 2])>, BooleanError> {
    let Curve::Line(_) = curve else {
        return Ok(None);
    };
    // The open end, and the nearest point beyond it.
    let (open, beyond) = match ends {
        [Some(_), None] => (
            t.max(),
            cuts.iter()
                .filter(|c| c.0 > t.max())
                .min_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1))),
        ),
        [None, Some(_)] => (
            t.min(),
            cuts.iter()
                .filter(|c| c.0 < t.min())
                .max_by(|p, q| p.0.total_cmp(&q.0).then(q.1.cmp(&p.1))),
        ),
        _ => return Ok(None),
    };
    let Some(&(at, i)) = beyond else {
        return Ok(None);
    };
    let on = |p: Point3, budget: &mut Budget| -> Result<Vec<EdgeId>, BooleanError> {
        Ok(match place(ops, ix, of, p, acc, Want::All, budget, stop)? {
            Place::Boundary(edges) => edges.into_iter().map(|(e, _)| e).collect(),
            _ => Vec::new(),
        })
    };
    let first = on(curve.point(open), budget)?;
    if first.is_empty() {
        return Ok(None);
    }
    let second = on(curve.point(at), budget)?;
    let body = ops.of(of.side);
    let straight = first.iter().any(|e| {
        second.contains(e)
            && body.edge(*e).is_some_and(|ed| {
                matches!(
                    ed.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            })
    });
    if !straight {
        return Ok(None);
    }
    Ok(match ends {
        [Some(j), None] => Extent1d::new(t.min(), at).map(|t| (t, [j, i])),
        [None, Some(j)] => Extent1d::new(at, t.max()).map(|t| (t, [i, j])),
        _ => None,
    })
}

/// The kept pieces of one stage-2 span, into `out`.
fn lying(
    ops: Operands<'_>,
    touched: &Touched,
    ix: &Index,
    points: &[Point],
    span: &Span,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<Lying>,
) -> Result<(), BooleanError> {
    let side = span.side;
    let fside = side.other();
    let k = usize::from(side == Side::B);
    let (Some(ed), Some(face), Some(parts)) = (
        ops.of(side).edge(span.edge),
        ops.of(fside).face(span.face),
        touched.parts(fside, span.face),
    ) else {
        return Ok(());
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok(());
    };
    let acc = recorded(ed.accuracy());
    let reach = ops.coincidence(acc, parts.accuracy);
    let lo = span.t.min();
    let hi = span.t.max();
    // The points on the edge: inside it by parameter, and at its ends.
    let edge_points = || {
        let mut cuts: Vec<(f64, usize)> = ix
            .edges
            .get(k)
            .and_then(|m| m.get(&span.edge))
            .into_iter()
            .flatten()
            .copied()
            .collect();
        for (v, t) in ed.ends().into_iter().zip([interval.min(), interval.max()]) {
            if let Some(&i) = ix.vertices.get(k).and_then(|m| m.get(&v)) {
                cuts.push((t, i));
            }
        }
        cuts
    };
    let mut cuts = edge_points();
    // A closed curve's span may be read a period away from the edge's interval (stage 2
    // takes it in the face's surface box): each point is also a cut a whole number of
    // periods away, where that falls in the span.
    if let Some(period) = curve.domain().period() {
        let shifted: Vec<(f64, usize)> = cuts
            .iter()
            .flat_map(|&(t, i)| {
                let first = ((lo - t) / period).ceil();
                let last = ((hi - t) / period).floor();
                (-PERIODS..=PERIODS)
                    .map(f64::from)
                    .filter(move |&n| n != 0.0 && n >= first && n <= last)
                    .map(move |n| (t + n * period, i))
            })
            .collect();
        cuts.extend(shifted);
    }
    let slack = |t: f64| curve.point(t);
    cuts.retain(|&(t, _)| {
        (lo..=hi).contains(&t)
            || slack(t).distance(slack(lo)) <= reach
            || slack(t).distance(slack(hi)) <= reach
    });
    cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
    // One point named twice (inside the edge and at its end) is one cut; the two ends of a
    // closed edge at one vertex are two, a curve's length apart. Same point only if the
    // curve stays within reach of it from one cut to the other (eight samples).
    cuts.dedup_by(|q, p| {
        q.1 == p.1
            && (1..8).all(|k| {
                let t = p.0 + (q.0 - p.0) * f64::from(k) / 8.0;
                slack(t).distance(slack(p.0)) <= reach
            })
    });
    let of = [Of { side: fside, face }];
    let worst = if acc >= parts.accuracy {
        acc
    } else {
        parts.accuracy
    };
    // Each piece read back into the edge's interval, where its pieces in the draft are,
    // whole periods away when the span was read beyond it.
    let period = curve.domain().period();
    let home = |t: Extent1d| -> Extent1d {
        let Some(period) = period else { return t };
        let k = ((interval.min() - t.mid()) / period).ceil();
        if k == 0.0 || t.mid() + k * period > interval.max() {
            return t;
        }
        t.translated(k * period).unwrap_or(t)
    };
    for (t, ends) in pieces(curve, span.t, false, TAU, &cuts, reach) {
        let t = home(t);
        let along = match judge(ops, ix, &of, curve, t, worst, budget, stop)? {
            Verdict::Drop => continue,
            Verdict::Keep => None,
            Verdict::Along(_, e) => Some(e),
        };
        let [Some(i), Some(j)] = ends else {
            if along.is_some() && touch_end(points, ends) {
                continue;
            }
            // An open end is where the uv-box window cut the curve, not a point of the
            // boundary. A piece within coincidence of a boundary edge over its whole length,
            // its ends included, is a touch on that boundary (the pin's rule for a curve on a
            // coplanar face; 04 SS4's depth rule): the boundary edge stands for it.
            if let Some(e) = along
                && on_edge(ops, ix, of[0], curve, t, e, reach, worst, budget, stop)?
            {
                continue;
            }
            // An open end where the window cut a line crossing a straight boundary edge at a
            // small angle: the crossing the merge holds may lie beyond it by rounding over
            // the angle. The gap to it on that edge bridges the piece to it.
            if let Some((t, ends)) = bridged(
                ops,
                ix,
                of[0],
                curve,
                t,
                ends,
                &edge_points(),
                worst,
                budget,
                stop,
            )? {
                out.push(Lying {
                    side,
                    edge: span.edge,
                    face: span.face,
                    t,
                    along,
                    ends,
                });
                continue;
            }
            return Err(BooleanError::Defect(BooleanDefect::LooseSpan {
                operand: side.operand(),
                edge: span.edge,
            }));
        };
        out.push(Lying {
            side,
            edge: span.edge,
            face: span.face,
            t,
            along,
            ends: [i, j],
        });
    }
    Ok(())
}
