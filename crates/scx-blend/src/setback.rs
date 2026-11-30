// Written for solidcorex. Apache-2.0.
//! The Setback's geometry (row `BL14a`; research 80 §5.6, F15): the hole a setback corner
//! leaves, and the search for the least scale of its setbacks at which a property holds.
//!
//! **The hole.** Where every edge at a vertex is rounded by a ball's circular round between
//! planes and each round stops at its setback ([`setbacks`]), the rounds and faces leave a
//! hole bounded by `2n` curves in one loop: each round's end section, the circular arc of
//! its ball between its two rail ends, and on each face a spring curve from one round's
//! rail end to the next one's ([`setback_hole`]).
//!
//! - A **section** is the circle of the round's radius about its ball's centre in the plane
//!   normal to the edge at the setback, the short arc between the rail ends (it faces the
//!   edge). The centre is where the two lines through the rail ends normal to their faces
//!   meet in that plane, so it is the same for a convex and a concave round.
//! - A **spring** is the parabola `B(u) = (1-u)² P + 2u(1-u) X + u² Q` on the face, from
//!   `P`, round `i`'s rail end, to `Q`, round `j`'s, with `X` where the two rails' lines
//!   cross. It lies on the face, is tangent to both rails at their ends (G1: its end
//!   tangents are along `X - P` and `Q - X`, the rails), and lies inside the triangle
//!   `P X Q`. Its base point is its middle, `(P + 2X + Q) / 4`, where the fill's sides
//!   split it in two. It is returned as an exact [`Parabola`] over its parameter interval.
//!   `X` lies before both rail ends exactly where both setbacks pass the least on that face;
//!   at the least the spring has no room ([`HoleError::Pinched`]).
//!
//! **The scale search.** [`search_scale`] finds, on a grid of scales ([`ScaleGrid`], by
//! default thousandths in `[1, 2]`), the least scale at which a predicate holds, testing
//! the grid's first scale, its last, and bisecting between: at most `2 + ⌈log₂ n⌉` tests
//! for `n` steps. Bisection finds the least scale only if the predicate is monotone (once it
//! holds, it holds at every larger scale). The caller says which with a [`Monotone`]:
//! [`Monotone::unproven`] for any predicate, and a proved one only from this crate, with
//! its argument. A search on an unproven predicate answers [`ScaleClaim::Unproven`]: the
//! scale holds and its grid neighbour below fails, both tested, and nothing between is
//! claimed (research 61 F15: the pin's search is "monotonicity checked, not proved").
//! [`open_scale`] is the proved one built here: the least scale at which every spring has
//! room, monotone because each spring's room grows linearly with the scale.

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Circle, Curve, Parabola};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::corner::{BlendOptions, EdgeSetback, SetBack, SetbackError, ask_of, setbacks};
use crate::{BlendAsk, Corner, Plan, Size};

/// One round's end section at a setback corner: the arc of its ball between its rail ends.
#[derive(Debug, Clone, PartialEq)]
pub struct SectionArc {
    /// The round's edge.
    pub edge: EdgeId,
    /// The ball's centre.
    pub centre: Point3,
    /// The ball's radius.
    pub radius: Length,
    /// The circle (a [`Curve::Circle`]) in the plane normal to the edge at the setback.
    pub curve: Curve,
    /// The arc's parameter interval, from `ends[0]` to `ends[1]`; shorter than `π`.
    pub over: Extent1d,
    /// The arc's ends, the rail ends: on the face shared with the round before in the loop,
    /// then on the face shared with the round after.
    pub ends: [Point3; 2],
    /// The faces of `ends`, in the same order.
    pub faces: [FaceId; 2],
}

/// The spring curve on one face of a setback corner, between two rounds' rail ends.
#[derive(Debug, Clone, PartialEq)]
pub struct Spring {
    /// The face.
    pub face: FaceId,
    /// The round it leaves.
    pub from: EdgeId,
    /// The round it reaches.
    pub to: EdgeId,
    /// The parabola (a [`Curve::Parabola`]).
    pub curve: Curve,
    /// Its parameter interval, from `ends[0]` to `ends[1]`.
    pub over: Extent1d,
    /// Its ends: `from`'s rail end, then `to`'s.
    pub ends: [Point3; 2],
    /// Where the two rails' lines cross: the parabola's middle control point.
    pub crossing: Point3,
    /// The base point, its middle `(P + 2X + Q) / 4`.
    pub base: Point3,
    /// The base point's parameter, inside `over`.
    pub base_at: f64,
}

/// The hole a setback corner leaves ([`setback_hole`]): `2n` curves in one loop, each
/// round's section followed by the spring on the face it shares with the next round.
#[derive(Debug, Clone, PartialEq)]
pub struct SetbackHole {
    /// The corner's vertex.
    pub vertex: VertexId,
    /// Each round's setback, in loop order.
    pub setbacks: Vec<EdgeSetback>,
    /// Each round's section, in loop order.
    pub sections: Vec<SectionArc>,
    /// The spring after each section, from its round to the next one's.
    pub springs: Vec<Spring>,
}

/// Why [`setback_hole`] gives no hole.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum HoleError {
    /// The setbacks have no closed form ([`setbacks`]).
    Setback(SetbackError),
    /// An edge at the vertex is not rounded: the hole meets a sharp edge (row `BL14e`).
    SharpEdge {
        /// The edge.
        edge: EdgeId,
    },
    /// A round is not a ball's circular round: its section is no arc (row `BL14e`).
    NotCircle {
        /// The round's edge.
        edge: EdgeId,
    },
    /// The faces about the vertex do not close in one loop through its rounds.
    NoLoop {
        /// The vertex.
        vertex: VertexId,
    },
    /// A round's section has no ball: the lines normal to its faces through its rail ends
    /// do not meet at one distance.
    NoCentre {
        /// The round's edge.
        edge: EdgeId,
    },
    /// The rails' lines on a face cross at or past a rail end: a setback is at the least on
    /// that face, so the spring has no room.
    Pinched {
        /// The face.
        face: FaceId,
    },
}

impl HoleError {
    /// How the failure is classified.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Setback(cause) => cause.kind(),
            _ => ErrorKind::Unsupported,
        }
    }

    /// The row that builds what is refused, where it is a row's.
    #[must_use]
    pub const fn row(&self) -> Option<&'static str> {
        match self {
            Self::SharpEdge { .. } | Self::NotCircle { .. } | Self::Setback(_) => Some("BL14e"),
            _ => None,
        }
    }
}

impl fmt::Display for HoleError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Setback(cause) => write!(f, "the corner's setbacks: {cause}"),
            Self::SharpEdge { edge } => write!(f, "edge {edge:?} at the corner is not rounded"),
            Self::NotCircle { edge } => {
                write!(
                    f,
                    "the round along edge {edge:?} is not a ball's circular round"
                )
            }
            Self::NoLoop { vertex } => {
                write!(f, "the faces about vertex {vertex:?} close in no one loop")
            }
            Self::NoCentre { edge } => {
                write!(
                    f,
                    "the section of the round along edge {edge:?} has no ball"
                )
            }
            Self::Pinched { face } => write!(
                f,
                "the rails on face {face:?} cross at a rail end: no room for its spring"
            ),
        }
    }
}

impl std::error::Error for HoleError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Setback(cause) => Some(cause),
            _ => None,
        }
    }
}

impl From<SetbackError> for HoleError {
    fn from(e: SetbackError) -> Self {
        Self::Setback(e)
    }
}

/// The unit direction of line edge `e` away from its end `v`.
fn away(body: &Brep, e: EdgeId, v: VertexId) -> Option<Vec3> {
    let edge = body.edge(e)?;
    if !matches!(
        edge.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    ) {
        return None;
    }
    let [a, b] = edge.ends();
    let to = if a == v { b } else { a };
    let p0 = body.vertex(v)?.point();
    let p1 = body.vertex(to)?.point();
    Some((p1 - p0).normalized()?.as_vec())
}

/// The rounds about `v` in loop order, each with its face shared with the next: from the
/// first round, across its second face (fin order) to the round there, and so on.
fn loop_order(v: VertexId, sets: &[EdgeSetback]) -> Result<Vec<(usize, FaceId)>, HoleError> {
    let bad = HoleError::NoLoop { vertex: v };
    let n = sets.len();
    let mut out: Vec<(usize, FaceId)> = Vec::with_capacity(n);
    let mut at = 0usize;
    let mut face = sets.first().ok_or(bad)?.faces[1];
    for _ in 0..n {
        out.push((at, face));
        let next = sets
            .iter()
            .enumerate()
            .find(|(k, s)| *k != at && s.faces.contains(&face))
            .map(|(k, _)| k)
            .ok_or(bad)?;
        let s = sets.get(next).ok_or(bad)?;
        face = if s.faces[0] == face {
            s.faces[1]
        } else {
            s.faces[0]
        };
        at = next;
    }
    let mut seen: Vec<usize> = out.iter().map(|x| x.0).collect();
    seen.sort_unstable();
    seen.dedup();
    if at != 0 || seen.len() != n {
        return Err(bad);
    }
    Ok(out)
}

/// The rail end of `s` on `face`.
fn end_on(s: &EdgeSetback, face: FaceId) -> Option<Point3> {
    s.faces
        .iter()
        .zip(s.section)
        .find_map(|(f, p)| (*f == face).then_some(p))
}

/// The hole the rounds at `corner` of `plan` (planned from `asks` on `body`) leave when each
/// stops at its setback ([`setbacks`] under `opts`): each round's section and the spring on
/// each face, in one loop (module docs).
///
/// # Errors
///
/// [`HoleError::Setback`] where the setbacks have no closed form;
/// [`HoleError::SharpEdge`] for a vertex with an edge that is not rounded;
/// [`HoleError::NotCircle`] for a round whose size is not a radius or whose section is not
/// a circle; [`HoleError::Pinched`] for a setback at the least on a face;
/// [`HoleError::NoLoop`] and [`HoleError::NoCentre`] where the faces or sections do not
/// close.
pub fn setback_hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
) -> Result<SetbackHole, HoleError> {
    hole(body, plan, asks, corner, opts, false)
}

/// [`setback_hole`], taking also rounds of a Gⁿ section where `smooth` (row `BL14c`): their
/// balls are the circular rounds' (the same radius, the same feet), so the hole's setbacks,
/// rail ends and springs are the same, and its sections are still the balls' arcs (the
/// caller puts the Gⁿ curve in their place).
pub(crate) fn hole(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    smooth: bool,
) -> Result<SetbackHole, HoleError> {
    let v = corner.vertex();
    if let Some(&edge) = corner.others().first() {
        return Err(HoleError::SharpEdge { edge });
    }
    for &e in corner.blended() {
        let taken =
            |s: Section| s == Section::Circle || (smooth && matches!(s, Section::Smooth { .. }));
        if !ask_of(plan, asks, e)
            .is_some_and(|a| taken(a.section) && matches!(a.size, Size::Radius(_)))
        {
            return Err(HoleError::NotCircle { edge: e });
        }
    }
    let sets = setbacks(body, plan, asks, corner, opts)?;
    let order = loop_order(v, &sets)?;
    let at = body
        .vertex(v)
        .map(scx_brep::Vertex::point)
        .ok_or(HoleError::NoLoop { vertex: v })?;
    let scale = sets.iter().fold(0.0_f64, |m, s| m.max(s.chosen.mm()));
    let n = order.len();
    let mut out = SetbackHole {
        vertex: v,
        setbacks: Vec::with_capacity(n),
        sections: Vec::with_capacity(n),
        springs: Vec::with_capacity(n),
    };
    let bad_loop = HoleError::NoLoop { vertex: v };
    for k in 0..n {
        let (i, next_face) = *order.get(k).ok_or(bad_loop)?;
        let (_, prev_face) = *order.get((k + n - 1) % n).ok_or(bad_loop)?;
        let (j, _) = *order.get((k + 1) % n).ok_or(bad_loop)?;
        let si = sets.get(i).ok_or(bad_loop)?;
        let sj = sets.get(j).ok_or(bad_loop)?;
        let ai = away(body, si.edge, v).ok_or(HoleError::NoCentre { edge: si.edge })?;
        let aj = away(body, sj.edge, v).ok_or(HoleError::NoCentre { edge: sj.edge })?;
        let p_prev = end_on(si, prev_face).ok_or(bad_loop)?;
        let p_next = end_on(si, next_face).ok_or(bad_loop)?;
        let foot = at + ai * si.chosen.mm();
        out.sections.push(section(
            si.edge,
            ai,
            foot,
            [p_prev, p_next],
            [prev_face, next_face],
        )?);
        let q = end_on(sj, next_face).ok_or(bad_loop)?;
        out.springs.push(spring(
            next_face,
            [si.edge, sj.edge],
            [p_next, q],
            [ai, aj],
            scale,
        )?);
        out.setbacks.push(*si);
    }
    Ok(out)
}

/// The section of round `edge` (direction `a` away from the vertex) at `foot` on the edge,
/// between its rail ends `ends` on `faces`.
fn section(
    edge: EdgeId,
    a: Vec3,
    foot: Point3,
    ends: [Point3; 2],
    faces: [FaceId; 2],
) -> Result<SectionArc, HoleError> {
    let bad = HoleError::NoCentre { edge };
    let [p, q] = ends;
    // each face's normal in the section plane: square to the edge and to the rail's offset
    let n = |x: Point3| -> Option<Vec3> { Some(a.cross(x - foot).normalized()?.as_vec()) };
    let (Some(np), Some(nq)) = (n(p), n(q)) else {
        return Err(bad);
    };
    // p + l np = q + m nq: l - c m = d.np, c l - m = d.nq, d = q - p
    let d = q - p;
    let c = np.dot(nq);
    let det = c * c - 1.0;
    if !(det.abs() > 1e-12) {
        return Err(bad);
    }
    let m = (d.dot(nq) - c * d.dot(np)) / det;
    let l = d.dot(np) + c * m;
    let centre = p + np * l;
    let r = l.abs();
    let far = (centre - (q + nq * m)).length();
    if !(r > 0.0) || !((r - m.abs()).abs() <= 1e-9 * r) || !(far <= 1e-9 * r) {
        return Err(bad);
    }
    let frame = Frame::new(centre, a, p - centre).ok_or(bad)?;
    let (x, y) = (
        frame.x().as_vec(),
        frame.z().as_vec().cross(frame.x().as_vec()),
    );
    let t = fmath::atan2((q - centre).dot(y), (q - centre).dot(x));
    let sense = if t >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let over = Extent1d::new(0.0, t.abs())
        .filter(|e| e.length() > 0.0 && e.max() < core::f64::consts::PI)
        .ok_or(bad)?;
    let circle = Circle::new(frame, Length::from_mm(r), sense).map_err(|_| bad)?;
    Ok(SectionArc {
        edge,
        centre,
        radius: Length::from_mm(r),
        curve: Curve::Circle(circle),
        over,
        ends,
        faces,
    })
}

/// The spring on `face` from `ends[0]` (round `edges[0]`, direction `dirs[0]` away from the
/// vertex) to `ends[1]` (round `edges[1]`), tangent to both rails; `scale` the corner's size.
fn spring(
    face: FaceId,
    edges: [EdgeId; 2],
    ends: [Point3; 2],
    dirs: [Vec3; 2],
    scale: f64,
) -> Result<Spring, HoleError> {
    let pinched = HoleError::Pinched { face };
    let [p, q] = ends;
    let [a, b] = dirs;
    // X = p - s a = q - t b, with s, t > 0 (towards the vertex along each rail)
    let r = p - q;
    let c = a.dot(b);
    let det = c * c - 1.0;
    if !(det.abs() > 1e-12) {
        return Err(pinched);
    }
    let t = (r.dot(b) - c * r.dot(a)) / det;
    let s = r.dot(a) + t * c;
    let x = p - a * s;
    let room = 1e-12 * scale.max(1.0);
    let met = (x - (q - b * t)).length() <= 1e-9 * scale.max(1.0);
    if !(s > room && t > room && met) {
        return Err(pinched);
    }
    // B(u) = p + 2u D + u² A, D = X - p, A = p - 2X + q; its vertex at u0 = -D.A / |A|², and
    // B(u0 + τ) = V + τ² A + 2τ (D + u0 A): the parabola V + F t² x + 2F t y with
    // t = τ |A| / g, g = |D + u0 A|, F = g² / |A|
    let dv = x - p;
    let av = (p - x) + (q - x);
    let al = av.length();
    if !(al > room) {
        return Err(pinched);
    }
    let u0 = -dv.dot(av) / (al * al);
    let w = dv + av * u0;
    let g = w.length();
    if !(g > room) {
        return Err(pinched);
    }
    let vertex = p + dv * (2.0 * u0) + av * (u0 * u0);
    let xa = av * (1.0 / al);
    let ya = w * (1.0 / g);
    let frame = Frame::new(vertex, xa.cross(ya), xa).ok_or(pinched)?;
    let parabola =
        Parabola::new(frame, Length::from_mm(g * g / al), Sense::Forward).map_err(|_| pinched)?;
    let at = |u: f64| (u - u0) * al / g;
    let over = Extent1d::new(at(0.0), at(1.0)).ok_or(pinched)?;
    let base = p + (dv * 2.0 + (q - p)) * 0.25;
    Ok(Spring {
        face,
        from: edges[0],
        to: edges[1],
        curve: Curve::Parabola(parabola),
        over,
        ends,
        crossing: x,
        base,
        base_at: at(0.5),
    })
}

/// Options that ask each round at `corner` for `k` times its setback under `opts` there,
/// ahead of `opts`' own asks: the setbacks [`search_scale`] scales.
///
/// # Errors
///
/// [`HoleError::Setback`] where the setbacks under `opts` have no closed form.
pub fn scaled_options(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    k: f64,
) -> Result<BlendOptions, HoleError> {
    let sets = setbacks(body, plan, asks, corner, opts)?;
    let mut out = opts.clone();
    let mine = sets.iter().map(|s| SetBack {
        edge: s.edge,
        vertex: Some(corner.vertex()),
        distance: Length::from_mm(s.chosen.mm() * k),
    });
    out.setbacks = mine.chain(opts.setbacks.iter().copied()).collect();
    Ok(out)
}

/// A grid of scales `lo / per, (lo + 1) / per, …, hi / per` for [`search_scale`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ScaleGrid {
    lo: u32,
    hi: u32,
    per: u32,
}

impl ScaleGrid {
    /// Thousandths from 1 to 2, the pin's grid.
    pub const THOUSANDTHS: Self = Self {
        lo: 1000,
        hi: 2000,
        per: 1000,
    };

    /// The grid from `lo / per` to `hi / per`; `None` unless `0 < lo < hi` and `per > 0`.
    #[must_use]
    pub const fn new(lo: u32, hi: u32, per: u32) -> Option<Self> {
        if lo > 0 && lo < hi && per > 0 {
            Some(Self { lo, hi, per })
        } else {
            None
        }
    }

    /// The scale at grid index `i`.
    #[must_use]
    pub fn scale(&self, i: u32) -> f64 {
        f64::from(i) / f64::from(self.per)
    }

    /// The first and last grid indices.
    #[must_use]
    pub const fn ends(&self) -> [u32; 2] {
        [self.lo, self.hi]
    }
}

/// Whether a predicate of the scale is proved monotone (once it holds, it holds at every
/// larger scale). Only this crate proves one; any caller may say [`Monotone::unproven`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Monotone(Option<&'static str>);

impl Monotone {
    /// No proof: the search's answer is [`ScaleClaim::Unproven`] past the grid's first scale.
    #[must_use]
    pub const fn unproven() -> Self {
        Self(None)
    }

    /// Proved, by `argument`.
    pub(crate) const fn proved(argument: &'static str) -> Self {
        Self(Some(argument))
    }

    /// The argument, where proved.
    #[must_use]
    pub const fn argument(&self) -> Option<&'static str> {
        self.0
    }
}

/// What a [`search_scale`] answer claims.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScaleClaim {
    /// The answer is the least on the grid (or none on the grid holds), proved.
    Proved(ScaleProof),
    /// Not proved: only the tested scales are known.
    Unproven(ScaleWhy),
}

/// Why a [`ScaleClaim::Proved`] holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ScaleProof {
    /// The predicate holds at the grid's first scale.
    GridStart,
    /// The predicate is monotone, by this argument.
    Monotone(&'static str),
}

/// Why a [`ScaleClaim::Unproven`] is not proved.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ScaleWhy {
    /// The predicate is not proved monotone, so the scale is not proved least: it holds and
    /// its grid neighbour below fails (both tested), and the scales between the bracket's
    /// tests were not (research 61 F15). For [`ScaleFound::Nowhere`], only the grid's first
    /// and last scales were tested.
    NotMonotone,
}

impl fmt::Display for ScaleWhy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotMonotone => f.write_str(
                "the scale is not proved: the predicate is not proved monotone, so only the scales tested are known",
            ),
        }
    }
}

/// Where [`search_scale`] found the predicate to hold.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ScaleFound {
    /// It holds at grid index `index` (scale `scale`), and at the index below it fails
    /// (unless `index` is the grid's first).
    At {
        /// The grid index.
        index: u32,
        /// The scale.
        scale: f64,
        /// What is claimed.
        claim: ScaleClaim,
    },
    /// It fails at the grid's last scale.
    Nowhere {
        /// What is claimed of the scales below.
        claim: ScaleClaim,
    },
}

/// What [`search_scale`] finds, and its tests.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScaleSearch {
    /// The answer.
    pub found: ScaleFound,
    /// The predicate's tests.
    pub attempts: u32,
}

/// The least scale on `grid` at which `holds` is true: its first scale if it holds there,
/// none if the last fails, else by bisection of the grid indices, every bracket end tested
/// (module docs). `monotone` says whether the least is proved.
///
/// # Errors
///
/// The predicate's first error, at once.
pub fn search_scale<E>(
    grid: ScaleGrid,
    monotone: Monotone,
    mut holds: impl FnMut(f64) -> Result<bool, E>,
) -> Result<ScaleSearch, E> {
    let mut attempts = 0u32;
    let mut test = |i: u32| {
        attempts += 1;
        holds(grid.scale(i))
    };
    let claim = match monotone.argument() {
        Some(a) => ScaleClaim::Proved(ScaleProof::Monotone(a)),
        None => ScaleClaim::Unproven(ScaleWhy::NotMonotone),
    };
    let [mut lo, mut hi] = grid.ends();
    let found = if test(lo)? {
        ScaleFound::At {
            index: lo,
            scale: grid.scale(lo),
            claim: ScaleClaim::Proved(ScaleProof::GridStart),
        }
    } else if !test(hi)? {
        ScaleFound::Nowhere { claim }
    } else {
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if test(mid)? {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        ScaleFound::At {
            index: hi,
            scale: grid.scale(hi),
            claim,
        }
    };
    Ok(ScaleSearch { found, attempts })
}

/// The proof of [`open_scale`]'s monotonicity.
const OPEN_MONOTONE: &str = "at scale k each setback is k d (d its own); a spring's room along each rail is k d minus the distance to the rails' crossing, which k does not move, so it grows with k and once positive stays positive";

/// The least scale on `grid` of the setbacks at `corner` under `opts` at which the hole
/// has room for every spring ([`HoleError::Pinched`] nowhere), proved least
/// ([`ScaleProof::Monotone`]).
///
/// # Errors
///
/// Any [`setback_hole`] error but [`HoleError::Pinched`], at the first scale it meets.
pub fn open_scale(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
    opts: &BlendOptions,
    grid: ScaleGrid,
) -> Result<ScaleSearch, HoleError> {
    search_scale(grid, Monotone::proved(OPEN_MONOTONE), |k| {
        let at = scaled_options(body, plan, asks, corner, opts, k)?;
        match setback_hole(body, plan, asks, corner, &at) {
            Ok(_) => Ok(true),
            Err(HoleError::Pinched { .. }) => Ok(false),
            Err(e) => Err(e),
        }
    })
}
