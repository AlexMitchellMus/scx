// Written for solidcorex. Apache-2.0.
//! A solid sewn from face descriptions (KC-24): each face is its boundary loops (lines,
//! circular arcs and Bézier chains, counter-clockwise about the outward normal, holes
//! clockwise) and its surface (the plane of the boundary, revolved from a line, extruded from
//! an arc, or ruled between two Bézier chains). Ported from the pin's SolidCraft kernel
//! `sew.rs` (`sew`, `welded`, `key`, `Builder`, `chain`, `ruled_pcurve`, `plane_of`,
//! `revolved`, `outward`, `arc_curve`, `circumcentre`, `components`), for solids whose faces
//! are known exactly, such as folded sheet metal.
//!
//! - **Coincidence from the caller.** Vertices and edges at the same places are shared: two
//!   points are one vertex when they fall in one cell of a grid of `near`, or within `near` of
//!   each other across a cell's border (the pin's `key` grid at 1e-6 mm and its `WELD`, both
//!   1e-6 mm, taken here as the caller's one [`Length`]). An edge is shared by its two end
//!   vertices and, for an arc or a chain, the cell of a middle point.
//! - **Topology as described.** No tolerance stitching: the faces are laid out as a
//!   [`SplineBody`] (one vertex per point, one edge per shared edge, each use in its sense) and
//!   assembled by [`spline_body`], whose `finish` checks what it builds. `scx_stitch` decides
//!   coincidence itself and keeps one edge where two sheets of material meet along a line, so
//!   this is a builder of its own.
//! - **Judged before it is laid out.** Every edge is used by exactly two faces, and separate
//!   pieces share no vertex; a description that does not close, or whose pieces touch only at
//!   a point, is refused by name ([`SewFault`]).
//!
//! Not yet ported (KC-24 slice 2): the pin's touching sew (`sew_touching`: four faces on one
//! edge split into two sheets, vertex fans split, loops meeting at a vertex joined) and
//! cavities (a closed piece whose faces face into a hollow of another).

use core::fmt;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::FaceId;
use scx_brep::op::Cx;
use scx_curve::{Circle, Curve, Curve2, CurveError, Line, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cone, Cylinder, Plane, Surface};

use crate::Made;
use crate::error::MakeError;
use crate::spline_body::{BodyKind, SplineBody, SplineEdge, SplineFace, SplinePcurve, spline_body};

/// Most control points of one Bézier chain edge (the pin's `MAX_CHAIN_POINTS`).
pub const MAX_CHAIN_POINTS: usize = 3 * 1024 + 1;
/// Highest degree of a Bézier chain's pieces (the pin's `MAX_CHAIN_DEGREE`).
pub const MAX_CHAIN_DEGREE: usize = 9;
/// Fewest and most faces of a sewn solid (the pin's `sew_impl` bounds).
pub const FACES: core::ops::RangeInclusive<usize> = 4..=200_000;
/// Most edge uses of a sewn solid (the pin's `sew_impl` edge budget).
pub const MAX_EDGE_USES: usize = 500_000;

/// A boundary edge of a [`SewFace`].
#[derive(Clone, Debug, PartialEq)]
pub enum SewEdge {
    /// The straight edge from `a` to `b`.
    Line {
        /// The start.
        a: Point3,
        /// The end.
        b: Point3,
    },
    /// The circular arc from `a` to `b` through `mid`.
    Arc {
        /// The start.
        a: Point3,
        /// The end.
        b: Point3,
        /// A point of the arc between them.
        mid: Point3,
    },
    /// A chain of Bézier pieces of degree `degree` (1 to [`MAX_CHAIN_DEGREE`]): `degree`·n + 1
    /// control points (n ≥ 1); the curve passes through `ctrl[0]`, `ctrl[degree]`, …
    /// `ctrl[degree·n]`. For curves with no exact line or arc form (a font's outline, a
    /// cut-out's edge traced across a sheet metal bend).
    Chain {
        /// The pieces' degree.
        degree: usize,
        /// The control points.
        ctrl: Arc<[Point3]>,
    },
}

impl SewEdge {
    /// The start and the end.
    #[must_use]
    pub fn ends(&self) -> (Point3, Point3) {
        match self {
            Self::Line { a, b } | Self::Arc { a, b, .. } => (*a, *b),
            Self::Chain { ctrl, .. } => (
                ctrl.first().copied().unwrap_or(Point3::ORIGIN),
                ctrl.last().copied().unwrap_or(Point3::ORIGIN),
            ),
        }
    }

    /// The same edge, run the other way.
    #[must_use]
    pub fn reversed(&self) -> Self {
        match self {
            Self::Line { a, b } => Self::Line { a: *b, b: *a },
            Self::Arc { a, b, mid } => Self::Arc {
                a: *b,
                b: *a,
                mid: *mid,
            },
            Self::Chain { degree, ctrl } => Self::Chain {
                degree: *degree,
                ctrl: ctrl.iter().rev().copied().collect(),
            },
        }
    }

    /// A point telling apart edges with the same ends, whichever way they run (the pin's
    /// `mid_key`): an arc's middle, a chain's mean control point; `None` for a line.
    fn mid_key(&self, grid: Grid) -> Option<Key> {
        match self {
            Self::Line { .. } => None,
            Self::Arc { mid, .. } => Some(grid.key(*mid)),
            Self::Chain { ctrl, .. } => {
                // Summed in pairs from both ends, so the chain run either way gives the very
                // same point: a font's control points are simple fractions, whose mean can fall
                // exactly halfway between two steps of the key, where summing in another order
                // would round it to the other one.
                let n = ctrl.len();
                let sum = (0..n.div_ceil(2)).fold(Vec3::new(0.0, 0.0, 0.0), |s, i| {
                    match (ctrl.get(i), ctrl.get(n - 1 - i)) {
                        (Some(p), Some(q)) if i != n - 1 - i => s + (p.to_vec() + q.to_vec()),
                        (Some(p), _) => s + p.to_vec(),
                        _ => s,
                    }
                });
                Some(grid.key((sum * (1.0 / n.max(1) as f64)).to_point()))
            }
        }
    }

    /// Whether every point is finite and a chain's degree and count fit.
    fn valid(&self) -> bool {
        match self {
            Self::Line { a, b } => a.is_finite() && b.is_finite(),
            Self::Arc { a, b, mid } => a.is_finite() && b.is_finite() && mid.is_finite(),
            Self::Chain { degree, ctrl } => {
                (1..=MAX_CHAIN_DEGREE).contains(degree)
                    && ctrl.len() > *degree
                    && ctrl.len() <= MAX_CHAIN_POINTS
                    && (ctrl.len() - 1) % degree == 0
                    && ctrl.iter().all(|p| p.is_finite())
            }
        }
    }

    /// The edge with its ends moved by `f` (an arc's middle and a chain's inner control
    /// points stay).
    fn with_ends(&self, f: impl Fn(Point3) -> Point3) -> Self {
        match self {
            Self::Line { a, b } => Self::Line { a: f(*a), b: f(*b) },
            Self::Arc { a, b, mid } => Self::Arc {
                a: f(*a),
                b: f(*b),
                mid: *mid,
            },
            Self::Chain { degree, ctrl } => {
                let mut ctrl = ctrl.to_vec();
                let n = ctrl.len();
                for i in [0, n.saturating_sub(1)] {
                    if let Some(p) = ctrl.get_mut(i) {
                        *p = f(*p);
                    }
                }
                Self::Chain {
                    degree: *degree,
                    ctrl: ctrl.into(),
                }
            }
        }
    }
}

/// A [`SewFace`]'s surface.
#[derive(Clone, Debug, PartialEq)]
pub enum SewSurface {
    /// The plane of the boundary.
    Plane,
    /// The surface the line `a`→`b` sweeps turning about the axis through `axis_origin`
    /// along `axis`: a cylinder, a cone or a plane square to the axis.
    Revolved {
        /// The line's start.
        a: Point3,
        /// The line's end.
        b: Point3,
        /// A point of the axis.
        axis_origin: Point3,
        /// The axis direction.
        axis: Vec3,
    },
    /// The surface the arc from `a` to `b` through `mid` sweeps moving along `dir` (square to
    /// the arc's plane).
    Extruded {
        /// The arc's start.
        a: Point3,
        /// The arc's end.
        b: Point3,
        /// A point of the arc between them.
        mid: Point3,
        /// The way it moves.
        dir: Vec3,
    },
    /// The straight lines joining equal parameters of two Bézier chains of one degree with
    /// the same number of pieces, `a` and `b` running the same way; both chains lie on it as
    /// boundary edges.
    Ruled {
        /// The chain at `v = 0`.
        a: SewEdge,
        /// The chain at `v = 1`.
        b: SewEdge,
    },
}

/// A face to sew: its boundary loops (the outer one first, counter-clockwise about the
/// outward normal), its surface, and for a curved face a point on it with its outward
/// normal.
#[derive(Clone, Debug, PartialEq)]
pub struct SewFace {
    /// The loops.
    pub loops: Vec<Vec<SewEdge>>,
    /// The surface.
    pub surface: SewSurface,
    /// A point on the surface and the outward way there; `None` takes the surface's natural
    /// normal as outward (a plane's is the one its outer loop runs counter-clockwise about).
    pub probe: Option<(Point3, Vec3)>,
}

/// The faces of a [`sew`], in the order given.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SewnFaces {
    /// Face `i` is the one sewn from the `i`th description.
    pub faces: Vec<FaceId>,
}

/// Why face descriptions are refused by [`sew`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SewFault {
    /// The coincidence length is not finite and above zero.
    Coincidence {
        /// What was given (mm).
        near: f64,
    },
    /// Fewer than 4 or more than 200000 faces ([`FACES`]).
    FaceCount {
        /// How many were given.
        count: usize,
    },
    /// More than [`MAX_EDGE_USES`] edge uses.
    EdgeBudget,
    /// A face's loop has no edge.
    EmptyLoop {
        /// The face.
        face: usize,
        /// The loop.
        lp: usize,
    },
    /// An edge with a point that is not finite, a chain whose degree or control point count
    /// does not fit, or ends that are one vertex.
    DegenerateEdge {
        /// The face.
        face: usize,
        /// The loop.
        lp: usize,
        /// The edge in the loop.
        edge: usize,
    },
    /// A plane face whose boundary has no area or leaves its plane by more than 1e-6 mm
    /// (the pin's bound; the document's zone where finer).
    NotPlanar {
        /// The face.
        face: usize,
    },
    /// A surface description that makes no surface: an arc through points in line, an axis or
    /// an extrusion of no direction, a line along the axis, an arc of no radius.
    Surface {
        /// The face.
        face: usize,
    },
    /// A ruled face's chains differ in degree or in pieces, or are not chains.
    RuledChains {
        /// The face.
        face: usize,
    },
    /// A curved face's probe finds no normal on its surface.
    Probe {
        /// The face.
        face: usize,
    },
    /// An arc edge through points in line.
    ArcInLine {
        /// The face.
        face: usize,
    },
    /// More than two faces use one edge (sew them with the touching sew).
    Nonmanifold,
    /// An edge is used by one face only: the faces do not close.
    Open,
    /// Separate pieces of the faces share a vertex: bodies touching only at a point.
    VertexContact,
}

impl fmt::Display for SewFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Coincidence { near } => {
                write!(f, "a coincidence length of {near} mm is not above zero")
            }
            Self::FaceCount { count } => write!(f, "a solid needs 4 to 200000 faces, not {count}"),
            Self::EdgeBudget => write!(f, "more than {MAX_EDGE_USES} edge uses (budget)"),
            Self::EmptyLoop { face, lp } => write!(f, "face {face}: loop {lp} is empty"),
            Self::DegenerateEdge { face, lp, edge } => {
                write!(f, "face {face}: edge {edge} of loop {lp} is degenerate")
            }
            Self::NotPlanar { face } => write!(
                f,
                "face {face}: cannot attach a plane to a wire that is not on one plane"
            ),
            Self::Surface { face } => {
                write!(f, "face {face}: the surface description is degenerate")
            }
            Self::RuledChains { face } => write!(f, "face {face}: ruled chains differ in pieces"),
            Self::Probe { face } => write!(f, "face {face}: its probe finds no normal"),
            Self::ArcInLine { face } => write!(f, "face {face}: an arc through points in line"),
            Self::Nonmanifold => write!(f, "more than two faces use one edge"),
            Self::Open => write!(f, "the faces do not close"),
            Self::VertexContact => write!(f, "bodies touch only at a vertex"),
        }
    }
}

impl core::error::Error for SewFault {}

/// What [`sew`] does not make yet.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SewUnsupported {
    /// A face revolved from a line skew to its axis or across it (a hyperboloid, or two
    /// nappes).
    SkewRevolution {
        /// The face.
        face: usize,
    },
    /// An arc wall extruded askew to its arc's axis.
    AskewExtrusion {
        /// The face.
        face: usize,
    },
    /// An edge of a ruled face that is neither one of its chains nor a ruling between their
    /// ends.
    EdgeAcrossRuled {
        /// The face.
        face: usize,
    },
}

impl fmt::Display for SewUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SkewRevolution { face } => write!(
                f,
                "face {face}: a face revolved from a line skew to its axis or across it"
            ),
            Self::AskewExtrusion { face } => {
                write!(
                    f,
                    "face {face}: an arc wall extruded askew to its arc's axis"
                )
            }
            Self::EdgeAcrossRuled { face } => write!(f, "face {face}: an edge across a ruled face"),
        }
    }
}

impl core::error::Error for SewUnsupported {}

const fn refuse(fault: SewFault) -> MakeError {
    MakeError::Sew(fault)
}

const fn unsupported(u: SewUnsupported) -> MakeError {
    MakeError::SewUnsupported(u)
}

/// A cell of the coincidence grid.
type Key = (i64, i64, i64);

/// The coincidence grid: cells of `near` (the pin's `key`, `1e6` cells a millimetre).
#[derive(Clone, Copy)]
struct Grid {
    near: f64,
}

impl Grid {
    fn key(self, p: Point3) -> Key {
        // A saturating cast: a point far past the grid lands in its last cell.
        #[expect(clippy::cast_possible_truncation, reason = "the cell index saturates")]
        let q = |x: f64| (x / self.near).round() as i64;
        (q(p.x), q(p.y), q(p.z))
    }
}

/// The faces with every edge end within `near` of an end met earlier in a neighbouring cell
/// of the grid moved onto that end, so that [`Grid::key`] finds one vertex for both (the pin's
/// `welded`); `None` when no end moves. The grid alone joins ends in one cell, but not two ends
/// a hair apart on either side of a cell's border: a corner at x = 84.0764335 lies on a border,
/// and the same corner worked out again through a bend can land 1e-14 mm to the other side.
fn welded(faces: &[SewFace], grid: Grid) -> Option<Vec<SewFace>> {
    // The end each cell's ends weld to: the first met in it, or a nearer one in a neighbour.
    let mut at: BTreeMap<Key, Point3> = BTreeMap::new();
    let mut moves = false;
    for f in faces {
        // A ruled surface's chains end on the vertices of its boundary.
        let ruled: Vec<&SewEdge> = match &f.surface {
            SewSurface::Ruled { a, b } => vec![a, b],
            _ => Vec::new(),
        };
        for e in f.loops.iter().flatten().chain(ruled) {
            let (a, b) = e.ends();
            for p in [a, b] {
                let k = grid.key(p);
                if !p.is_finite() || at.contains_key(&k) {
                    continue;
                }
                let mut near = None;
                'cells: for dx in -1i64..=1 {
                    for dy in -1i64..=1 {
                        for dz in -1i64..=1 {
                            let n = (
                                k.0.saturating_add(dx),
                                k.1.saturating_add(dy),
                                k.2.saturating_add(dz),
                            );
                            if n != k
                                && let Some(q) = at.get(&n).filter(|q| q.distance(p) < grid.near)
                            {
                                near = Some(*q);
                                break 'cells;
                            }
                        }
                    }
                }
                moves |= near.is_some();
                at.insert(k, near.unwrap_or(p));
            }
        }
    }
    if !moves {
        return None;
    }
    let weld = |p: Point3| {
        if p.is_finite() {
            at.get(&grid.key(p))
                .copied()
                .filter(|q| grid.key(*q) != grid.key(p))
                .unwrap_or(p)
        } else {
            p
        }
    };
    Some(
        faces
            .iter()
            .map(|f| SewFace {
                loops: f
                    .loops
                    .iter()
                    .map(|l| l.iter().map(|e| e.with_ends(weld)).collect())
                    .collect(),
                surface: match &f.surface {
                    SewSurface::Ruled { a, b } => SewSurface::Ruled {
                        a: a.with_ends(weld),
                        b: b.with_ends(weld),
                    },
                    s => s.clone(),
                },
                probe: f.probe,
            })
            .collect(),
    )
}

/// A face's loops as uses: an edge index and its sense.
type Loops = Vec<Vec<(usize, Sense)>>;

/// The edge-sharing key: its end cells and fans, its middle's cell, and its sheet.
type EdgeKey = (Key, usize, Key, usize, Option<Key>, usize);

/// The vertices and edges of the faces being sewn, shared by key (the pin's `Builder`).
struct Builder {
    grid: Grid,
    points: Vec<Point3>,
    /// Vertices by cell and fan.
    verts: BTreeMap<(Key, usize), usize>,
    edges: Vec<SplineEdge>,
    by_key: BTreeMap<EdgeKey, usize>,
}

impl Builder {
    fn vertex(&mut self, p: Point3, fan: usize) -> usize {
        let k = (self.grid.key(p), fan);
        if let Some(v) = self.verts.get(&k) {
            return *v;
        }
        self.points.push(p);
        self.verts.insert(k, self.points.len() - 1);
        self.points.len() - 1
    }

    fn point(&self, v: usize) -> Point3 {
        self.points.get(v).copied().unwrap_or(Point3::ORIGIN)
    }

    /// Where the vertex at `p` is (the first point met in its cell), `p` itself before any.
    fn at(&self, p: Point3) -> Point3 {
        self.verts
            .get(&(self.grid.key(p), 0))
            .map_or(p, |v| self.point(*v))
    }

    /// The edge `e` on boundary sheet `sheet`, between the vertices of fans `fans` at its
    /// ends, and the sense a use running along `e` has on it.
    fn edge(
        &mut self,
        e: &SewEdge,
        face: usize,
        sheet: usize,
        (fa, fb): (usize, usize),
    ) -> Result<(usize, Sense), MakeError> {
        let (a, b) = e.ends();
        let mid = e.mid_key(self.grid);
        let (ka, kb) = (self.grid.key(a), self.grid.key(b));
        if let Some(found) = self.by_key.get(&(ka, fa, kb, fb, mid, sheet)) {
            return Ok((*found, Sense::Forward));
        }
        if let Some(found) = self.by_key.get(&(kb, fb, ka, fa, mid, sheet)) {
            return Ok((*found, Sense::Reversed));
        }
        let (va, vb) = (self.vertex(a, fa), self.vertex(b, fb));
        let (pa, pb) = (self.point(va), self.point(vb));
        let (curve, interval) = match e {
            SewEdge::Line { .. } => (Curve::Line(Line::new(pa, pb - pa)?), unit()?),
            SewEdge::Arc { mid, .. } => {
                arc_curve(pa, pb, *mid)?.ok_or_else(|| refuse(SewFault::ArcInLine { face }))?
            }
            SewEdge::Chain { .. } => {
                let (knots, points) = chain(e, pa, pb)?;
                let n = knots.last().copied().unwrap_or(1.0);
                let SewEdge::Chain { degree, .. } = e else {
                    return Err(MakeError::Defect(crate::error::Defect::Interval));
                };
                let knots = KnotVector::new(*degree, knots).map_err(CurveError::from)?;
                let curve = NurbsCurve::new(knots, points, None).map_err(CurveError::from)?;
                (Curve::Nurbs(Arc::new(curve)), span(0.0, n)?)
            }
        };
        self.edges.push(SplineEdge {
            curve,
            interval,
            ends: [va, vb],
            accuracy: None,
        });
        let id = self.edges.len() - 1;
        self.by_key.insert((ka, fa, kb, fb, mid, sheet), id);
        Ok((id, Sense::Forward))
    }
}

/// `[0, 1]`.
fn unit() -> Result<Extent1d, MakeError> {
    span(0.0, 1.0)
}

fn span(a: f64, b: f64) -> Result<Extent1d, MakeError> {
    Extent1d::new(a, b).ok_or(MakeError::Defect(crate::error::Defect::Interval))
}

/// A Bézier chain as a B-spline of its degree (inner knots as many times as the degree)
/// ending on `a` and `b` (its vertices) (the pin's `chain`). The chain
/// must be [`SewEdge::valid`].
fn chain(e: &SewEdge, a: Point3, b: Point3) -> Result<(Vec<f64>, Vec<[f64; 3]>), MakeError> {
    let SewEdge::Chain { degree, ctrl } = e else {
        return Err(MakeError::Defect(crate::error::Defect::Interval));
    };
    let d = *degree;
    let n = (ctrl.len() - 1) / d;
    let mut knots = vec![0.0; d + 1];
    for i in 1..n {
        knots.extend(core::iter::repeat_n(i as f64, d));
    }
    knots.extend(core::iter::repeat_n(n as f64, d + 1));
    let mut pts: Vec<[f64; 3]> = ctrl.iter().map(|p| p.to_array()).collect();
    if let Some(first) = pts.first_mut() {
        *first = a.to_array();
    }
    if let Some(last) = pts.last_mut() {
        *last = b.to_array();
    }
    Ok((knots, pts))
}

/// The exact pcurve of an edge of a ruled face `(1 − v)·A(u) + v·B(u)` (`rows` its chains A
/// and B, on `[0, n]`), over the edge's parameter (the pin's `ruled_pcurve`): a chain lying on
/// A or B either way round is `(t or n − t, 0 or 1)`, and a line from a corner of A to the
/// corner of B at the same `u` is a ruling, `(u, t)`. `None` for any other edge.
fn ruled_pcurve(
    e: &SplineEdge,
    knots: &[f64],
    rows: [&[[f64; 3]]; 2],
    near: f64,
) -> Option<Curve2> {
    let n = *knots.last()?;
    let close =
        |p: [f64; 3], q: &[f64; 3]| Point3::from_array(p).distance(Point3::from_array(*q)) <= near;
    match &e.curve {
        Curve::Nurbs(c) => {
            let points = c.points();
            for (v, row) in [0.0, 1.0].into_iter().zip(rows) {
                if row.len() != points.len() || c.knots() != knots {
                    continue;
                }
                let forward = points.iter().zip(row).all(|(p, q)| close(*p, q));
                let backward = points
                    .iter()
                    .zip(row.iter().rev())
                    .all(|(p, q)| close(*p, q));
                // The edge's own knots are the chain's `0..n` (both are [`chain`]'s), so `u`
                // runs with its parameter or against it.
                if forward {
                    return Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0))
                        .ok()
                        .map(Curve2::Line);
                }
                if backward {
                    return Line2::new(Point2::new(n, v), Vec2::new(-1.0, 0.0))
                        .ok()
                        .map(Curve2::Line);
                }
            }
            None
        }
        Curve::Line(line) => {
            let corner = |p: Point3| -> Option<[f64; 2]> {
                for (v, row) in [0.0, 1.0].into_iter().zip(rows) {
                    if row.first().is_some_and(|q| close(p.to_array(), q)) {
                        return Some([0.0, v]);
                    }
                    if row.last().is_some_and(|q| close(p.to_array(), q)) {
                        return Some([n, v]);
                    }
                }
                None
            };
            let start = line.point(e.interval.min());
            let end = line.point(e.interval.max());
            let (s, z) = (corner(start)?, corner(end)?);
            #[expect(clippy::float_cmp, reason = "corners are exact 0, 1 or n")]
            let ruling = s[0] == z[0] && s[1] != z[1];
            ruling
                .then(|| Line2::new(Point2::new(s[0], s[1]), Vec2::new(0.0, z[1] - s[1])).ok())
                .flatten()
                .map(Curve2::Line)
        }
        _ => None,
    }
}

/// The points of an edge a plane is fitted through: its ends, an arc's middle, a chain's
/// control points.
fn edge_points(e: &SewEdge) -> Vec<Point3> {
    match e {
        SewEdge::Line { a, b } => vec![*a, *b],
        SewEdge::Arc { a, b, mid } => vec![*a, *mid, *b],
        SewEdge::Chain { ctrl, .. } => ctrl.to_vec(),
    }
}

/// The plane of a face's boundary (the pin's `plane_of`): through the mean of its points
/// (arcs' midpoints and chains' control points included), its normal the one the outer loop
/// runs counter-clockwise about, summed about that mean (about a far origin the rounding of
/// the sum grows with the square of the distance, and turns a thin face's short normal). None
/// when the boundary has no area or leaves the plane by more than `flat`.
fn plane_of(f: &SewFace, flat: f64) -> Option<Plane> {
    let all: Vec<Point3> = f.loops.iter().flatten().flat_map(edge_points).collect();
    let sum = all
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |s, p| s + p.to_vec());
    let mean = (sum * (1.0 / all.len().max(1) as f64)).to_point();
    let n = f
        .loops
        .first()?
        .iter()
        .fold(Vec3::new(0.0, 0.0, 0.0), |n, e| {
            let p = edge_points(e);
            p.iter()
                .zip(p.iter().skip(1))
                .fold(n, |n, (a, b)| n + (*a - mean).cross(*b - mean))
        });
    let n = Vec3::from(n.normalized()?);
    if !mean.is_finite() || all.iter().any(|p| (*p - mean).dot(n).abs() > flat) {
        return None;
    }
    let t = if n.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(mean, n, t).map(Plane::new)
}

/// The surface the line `a`→`b` sweeps turning about the axis (the pin's `revolved`): a
/// cylinder (the line along the axis), a plane (square to it) or a cone (in a plane through
/// it). `Ok(None)` for a degenerate description; a line skew to the axis sweeps a hyperboloid,
/// which is unsupported.
fn revolved(
    a: Point3,
    b: Point3,
    origin: Point3,
    axis: Vec3,
    face: usize,
) -> Result<Option<Surface>, MakeError> {
    let Some(k) = axis.normalized().map(Vec3::from) else {
        return Ok(None);
    };
    let foot = |p: Point3| origin + k * (p - origin).dot(k);
    let (ra, rb) = (a - foot(a), b - foot(b));
    let along = (b - a).dot(k);
    let scale = ra.length().max(rb.length());
    // The pin's constants: 1e-12 mm of radius is on the axis, 1e-9 of the scale squared is
    // in line.
    if scale.is_nan() || scale <= 1e-12 {
        return Ok(None);
    }
    if ra.cross(rb).length() > 1e-9 * scale * scale || ra.dot(rb) < 0.0 {
        return Err(unsupported(SewUnsupported::SkewRevolution { face }));
    }
    let Some(x) = (if ra.length() >= rb.length() { ra } else { rb }).normalized() else {
        return Ok(None);
    };
    let x = Vec3::from(x);
    if along.abs() <= 1e-12 * (b - a).length() {
        return Ok(Frame::new(foot(a), k, x).map(|f| Surface::Plane(Plane::new(f))));
    }
    let slope = (rb.length() - ra.length()) / along;
    if slope.abs() <= 1e-12 {
        let Some(frame) = Frame::new(foot(a), k, x) else {
            return Ok(None);
        };
        return Ok(Some(Surface::Cylinder(Cylinder::new(
            frame,
            Length::from_mm(ra.length()),
            Sense::Forward,
        )?)));
    }
    // The cone widens along its z.
    let z = if slope > 0.0 { k } else { k * -1.0 };
    let Some(frame) = Frame::new(foot(a), z, x) else {
        return Ok(None);
    };
    Ok(Some(Surface::Cone(Cone::new(
        frame,
        Length::from_mm(ra.length()),
        fmath::atan(slope.abs()),
        Sense::Forward,
    )?)))
}

/// The centre of the circle through three points (the pin's `circumcentre`); None when they
/// are in line.
fn circumcentre(a: Point3, b: Point3, c: Point3) -> Option<Point3> {
    let (u, v) = (b - a, c - a);
    let w = u.cross(v);
    let d = 2.0 * w.dot(w);
    if d.is_nan() || d <= 1e-300 {
        return None;
    }
    let p = a + (v.cross(w) * u.dot(u) + w.cross(u) * v.dot(v)) * (1.0 / d);
    p.is_finite().then_some(p)
}

/// Below this sagitta-to-half-chord ratio an arc is the exact rational quadratic from its
/// ends and midpoint, rather than a circle about its circumcentre (the pin's `FLAT_ARC`): the
/// centre of an arc 12 mm long with a 0.08 µm sagitta (a 225 m radius) is found to about
/// 1e-6 mm, and the circle about it would miss the arc's own ends by as much.
const FLAT_ARC: f64 = 1e-2;

/// How far a planar face's points may stand from its plane (mm): the pin's `plane_of` bound.
const FLAT: f64 = 1e-6;

/// The arc from `a` to `b` through `mid` and its interval (the pin's `arc_curve`): a circle
/// (angle from `a`), or for a flat arc one rational quadratic, the middle control point on the
/// line from the chord's midpoint through `mid`, 2 / (1 − t²) as far, weight
/// (1 − t²) / (1 + t²), where t is the sagitta over the half chord. `None` for points in line.
fn arc_curve(a: Point3, b: Point3, mid: Point3) -> Result<Option<(Curve, Extent1d)>, MakeError> {
    let m = a.midpoint(b);
    let half = a.distance(b) / 2.0;
    let Some(chord) = (b - a).normalized().map(Vec3::from) else {
        return Ok(None);
    };
    let bow = mid - m;
    let t = bow.length() / half;
    if half > 1e-9 && t < FLAT_ARC && bow.dot(chord).abs() <= 1e-9 * half.max(1.0) {
        let w = (1.0 - t * t) / (1.0 + t * t);
        let apex = m + bow * (2.0 / (1.0 - t * t));
        let knots =
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).map_err(CurveError::from)?;
        let curve = NurbsCurve::new(
            knots,
            vec![a.to_array(), apex.to_array(), b.to_array()],
            Some(vec![1.0, w, 1.0]),
        )
        .map_err(CurveError::from)?;
        return Ok(Some((Curve::Nurbs(Arc::new(curve)), unit()?)));
    }
    let Some(c) = circumcentre(a, mid, b) else {
        return Ok(None);
    };
    let Some(n) = (mid - a).cross(b - mid).normalized().map(Vec3::from) else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(c, n, a - c) else {
        return Ok(None);
    };
    let (x, y) = (*frame.x(), *frame.y());
    let r = b - c;
    let end = fmath::atan2(r.dot(y), r.dot(x)).rem_euclid(core::f64::consts::TAU);
    if end.is_nan() || end <= 0.0 {
        return Ok(None);
    }
    let circle = Circle::new(frame, Length::from_mm(a.distance(c)), Sense::Forward)?;
    Ok(Some((Curve::Circle(circle), span(0.0, end)?)))
}

/// The side of `surface` that is outside: [`Sense::Forward`] when its natural normal at the
/// probe point faces the probe's outward way (the pin's `outward`), and without a probe.
fn outward(
    surface: &Surface,
    probe: Option<(Point3, Vec3)>,
    face: usize,
    cx: &Cx<'_>,
) -> Result<Sense, MakeError> {
    let Some((p, out)) = probe else {
        return Ok(Sense::Forward);
    };
    let mut budget = cx.budget();
    let uv = surface
        .invert(p, None, None, &mut budget, cx.stop)?
        .foot()
        .at;
    let n = surface
        .normal(uv, [Approach::Above; 2])
        .ok_or_else(|| refuse(SewFault::Probe { face }))?;
    Ok(if Vec3::from(n).dot(out) >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    })
}

/// Face `fi`'s surface and the side of it that is outside; on a ruled face, each use's exact
/// pcurve (the pin's `Builder::surface`).
fn surface_of(
    built: &Builder,
    fi: usize,
    f: &SewFace,
    loops: &[Vec<(usize, Sense)>],
    cx: &Cx<'_>,
) -> Result<(Surface, Sense, Vec<SplinePcurve>), MakeError> {
    // A face described as planar must be planar: its points within the pin's 1e-6 mm of one
    // plane (`plane_of`), or the document's zone where that is finer. The default zone
    // (1e-5 mm) would let a face 3e-6 mm out of flat be made a plane with nothing recording
    // the deviation, so it is not used as the bound.
    let flat = cx.doc.resolution().zone().mm().min(FLAT);
    let degenerate = || refuse(SewFault::Surface { face: fi });
    match &f.surface {
        SewSurface::Plane => plane_of(f, flat)
            .map(|p| (Surface::Plane(p), Sense::Forward, Vec::new()))
            .ok_or_else(|| refuse(SewFault::NotPlanar { face: fi })),
        SewSurface::Revolved {
            a,
            b,
            axis_origin,
            axis,
        } => {
            let s = revolved(*a, *b, *axis_origin, *axis, fi)?.ok_or_else(degenerate)?;
            let front = outward(&s, f.probe, fi, cx)?;
            Ok((s, front, Vec::new()))
        }
        SewSurface::Extruded { a, b, mid, dir } => {
            let c = circumcentre(*a, *mid, *b).ok_or_else(degenerate)?;
            let n = (*mid - *a)
                .cross(*b - *mid)
                .normalized()
                .map(Vec3::from)
                .ok_or_else(degenerate)?;
            let z = dir.normalized().map(Vec3::from).ok_or_else(degenerate)?;
            // The pin's 1e-9: an arc's axis along the extrusion.
            if n.cross(z).length() > 1e-9 {
                return Err(unsupported(SewUnsupported::AskewExtrusion { face: fi }));
            }
            let frame = Frame::new(c, z, *a - c).ok_or_else(degenerate)?;
            let s = Surface::Cylinder(Cylinder::new(
                frame,
                Length::from_mm(a.distance(c)),
                Sense::Forward,
            )?);
            let front = outward(&s, f.probe, fi, cx)?;
            Ok((s, front, Vec::new()))
        }
        SewSurface::Ruled { a, b } => {
            let chains = |e: &SewEdge| {
                let (s, t) = e.ends();
                chain(e, built.at(s), built.at(t))
            };
            let (SewEdge::Chain { degree: da, .. }, SewEdge::Chain { degree: db, .. }) = (a, b)
            else {
                return Err(refuse(SewFault::RuledChains { face: fi }));
            };
            if !a.valid() || !b.valid() {
                return Err(refuse(SewFault::RuledChains { face: fi }));
            }
            let (ka, pa) = chains(a)?;
            let (kb, pb) = chains(b)?;
            if da != db || pa.len() != pb.len() || ka != kb {
                return Err(refuse(SewFault::RuledChains { face: fi }));
            }
            let mut net = Vec::with_capacity(pa.len() * 2);
            for (p, q) in pa.iter().zip(&pb) {
                net.push(*p);
                net.push(*q);
            }
            let lin = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(CurveError::from)?;
            let net = Net::new(pa.len(), 2, net).map_err(|_| degenerate())?;
            let u = KnotVector::new(*da, ka.clone()).map_err(CurveError::from)?;
            let s = NurbsSurface::new(u, lin, net, None).map_err(|_| degenerate())?;
            let s = Surface::Nurbs(Arc::new(s));
            let near = built.grid.near;
            let mut pcurves = Vec::new();
            for &(edge, sense) in loops.iter().flatten() {
                let e = built.edges.get(edge).ok_or_else(degenerate)?;
                let pcurve = ruled_pcurve(e, &ka, [&pa, &pb], near)
                    .ok_or_else(|| unsupported(SewUnsupported::EdgeAcrossRuled { face: fi }))?;
                pcurves.push(SplinePcurve {
                    edge,
                    sense,
                    pcurve,
                    interval: e.interval,
                });
            }
            let front = outward(&s, f.probe, fi, cx)?;
            Ok((s, front, pcurves))
        }
    }
}

/// The connected groups of faces (joined through shared edges), as each face's group (the
/// pin's `components`).
fn components(faces: usize, users: &[Vec<usize>]) -> Vec<usize> {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while let Some(&p) = parent.get(i).filter(|&&p| p != i) {
            let up = parent.get(p).copied().unwrap_or(p);
            if let Some(slot) = parent.get_mut(i) {
                *slot = up;
            }
            i = p;
        }
        i
    }
    let mut parent: Vec<usize> = (0..faces).collect();
    for u in users {
        for w in u.windows(2) {
            if let [a, b] = w {
                let (ra, rb) = (root(&mut parent, *a), root(&mut parent, *b));
                if let Some(slot) = parent.get_mut(ra) {
                    *slot = rb;
                }
            }
        }
    }
    (0..faces).map(|f| root(&mut parent, f)).collect()
}

/// The solid the faces close into (the [module](self) says how).
///
/// # Errors
///
/// [`MakeError::Sew`] naming the [`SewFault`] for descriptions that do not make a closed
/// solid of pieces apart from each other; [`MakeError::SewUnsupported`] for surfaces this
/// build does not make; [`MakeError::SplineBody`] for faces `finish` refuses;
/// [`MakeError::Stopped`] when `cx` is stopped.
pub fn sew(faces: &[SewFace], near: Length, cx: &Cx<'_>) -> Result<Made<SewnFaces>, MakeError> {
    cx.stop.check()?;
    if !(near.mm() > 0.0 && near.mm().is_finite()) {
        return Err(refuse(SewFault::Coincidence { near: near.mm() }));
    }
    let grid = Grid { near: near.mm() };
    if !FACES.contains(&faces.len()) {
        return Err(refuse(SewFault::FaceCount { count: faces.len() }));
    }
    let mut edge_uses = 0usize;
    for f in faces {
        for l in &f.loops {
            edge_uses = edge_uses.saturating_add(l.len().max(1));
            if edge_uses > MAX_EDGE_USES {
                return Err(refuse(SewFault::EdgeBudget));
            }
        }
    }
    let welded = welded(faces, grid);
    let faces = welded.as_deref().unwrap_or(faces);
    for (face, f) in faces.iter().enumerate() {
        for (lp, l) in f.loops.iter().enumerate() {
            if l.is_empty() {
                return Err(refuse(SewFault::EmptyLoop { face, lp }));
            }
            for (edge, e) in l.iter().enumerate() {
                let (a, b) = e.ends();
                // Ends that weld to one vertex make an edge of no length.
                if !e.valid() || grid.key(a) == grid.key(b) {
                    return Err(refuse(SewFault::DegenerateEdge { face, lp, edge }));
                }
            }
        }
    }
    cx.stop.check()?;
    let mut built = Builder {
        grid,
        points: Vec::new(),
        verts: BTreeMap::new(),
        edges: Vec::new(),
        by_key: BTreeMap::new(),
    };
    let mut loops_of: Vec<Loops> = Vec::with_capacity(faces.len());
    for (fi, f) in faces.iter().enumerate() {
        let mut loops = Vec::with_capacity(f.loops.len());
        for l in &f.loops {
            let mut uses = Vec::with_capacity(l.len());
            for e in l {
                uses.push(built.edge(e, fi, 0, (0, 0))?);
            }
            loops.push(uses);
        }
        loops_of.push(loops);
    }
    // The surfaces first, as the pin makes them before it judges the topology.
    let mut surfaces = Vec::with_capacity(faces.len());
    for (fi, (f, loops)) in faces.iter().zip(&loops_of).enumerate() {
        let made = surface_of(&built, fi, f, loops, cx)?;
        surfaces.push(made);
    }
    // Each edge bounds two faces, and separate pieces share no vertex.
    let mut users: Vec<Vec<usize>> = vec![Vec::new(); built.edges.len()];
    for (fi, loops) in loops_of.iter().enumerate() {
        for &(e, _) in loops.iter().flatten() {
            if let Some(u) = users.get_mut(e) {
                u.push(fi);
            }
        }
    }
    if users.iter().any(|u| u.len() > 2) {
        return Err(refuse(SewFault::Nonmanifold));
    }
    if users.iter().any(|u| u.len() != 2) {
        return Err(refuse(SewFault::Open));
    }
    let group = components(faces.len(), &users);
    let mut vertex_group: Vec<Option<usize>> = vec![None; built.points.len()];
    for (e, edge) in built.edges.iter().enumerate() {
        let Some(&g) = users
            .get(e)
            .and_then(|u| u.first())
            .and_then(|f| group.get(*f))
        else {
            continue;
        };
        for v in edge.ends {
            if let Some(slot) = vertex_group.get_mut(v) {
                if slot.is_some_and(|other| other != g) {
                    return Err(refuse(SewFault::VertexContact));
                }
                *slot = Some(g);
            }
        }
    }
    cx.stop.check()?;
    let mut out = Vec::with_capacity(faces.len());
    for ((surface, front, mut pcurves), mut loops) in surfaces.into_iter().zip(loops_of) {
        // The descriptions run counter-clockwise about the outward normal; a layout runs them
        // about the surface's natural normal, so a face whose outside is behind it has each loop
        // run back.
        if front == Sense::Reversed {
            for l in &mut loops {
                l.reverse();
                for (_, sense) in l.iter_mut() {
                    *sense = sense.reversed();
                }
            }
            for p in &mut pcurves {
                p.sense = p.sense.reversed();
            }
        }
        out.push(SplineFace {
            surface,
            front,
            loops,
            pcurves,
        });
    }
    let made = spline_body(
        &SplineBody {
            points: built.points,
            edges: built.edges,
            collapsed: Vec::new(),
            faces: out,
            kind: BodyKind::Solid,
        },
        cx,
    )?;
    Ok(Made {
        body: made.body,
        faces: SewnFaces {
            faces: made.faces.faces,
        },
    })
}
