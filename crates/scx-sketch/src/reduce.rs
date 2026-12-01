// Written for solidcorex. Apache-2.0.
//! Construction and elimination ahead of LM (research 79 `SK3b`, §35).
//!
//! Three steps run before the numerical solve, each exact or verified:
//!
//! 1. **Linear elimination by classes.** The constraints that say one variable equals another
//!    plus a constant ([`Constraint::Coincident`], a zero [`Constraint::Distance`],
//!    [`Constraint::Horizontal`], [`Constraint::Vertical`], [`Constraint::HorizontalDistance`],
//!    [`Constraint::VerticalDistance`], [`Constraint::EqualRadius`]) join variables into
//!    classes, a union-find with offsets: `x_v = x_root + off_v`. A class holding a fixed
//!    variable, or a radius a [`Constraint::Radius`] sets, is known; the others keep one
//!    unknown (the root's). The rows hold exactly, so they leave the solve; the
//!    verdict still checks them (two fixed members that disagree are unmet).
//! 2. **Construction** (Owen 1991 §2-3; Fudos and Hoffmann 1997, point-by-point
//!    propagation). A point with two loci anchored on known points goes to their
//!    intersection: circles (a distance to a known point, a point on a circle through three
//!    known points or on a known circle, a circle's centre at a known radius from a known
//!    point on it, a tangent circle's centre at the radii's sum or difference from a known
//!    centre), lines (a known coordinate of its class, collinearity with two known points, a
//!    tangent circle's centre on the parallel at its radius) and points (a midpoint or a mirror image of known points). Of two mirrored
//!    intersections the one on the start's side of their bisector is kept (Owen's branch rule:
//!    each constructed triangle keeps its start orientation); a start exactly on it leaves the
//!    point to LM. Extra loci pick between the two candidates; a placement whose constraints
//!    do not all hold within the zone is not made. Placed points are constants for LM.
//! 3. **Affine elimination.** A constraint that is linear in an unknown point once its other
//!    operands are known binds that point to the others: a point on a known line slides on it
//!    (one unknown, its distance along the line, in place of the pin's `SLIDE_WEIGHT`), a
//!    midpoint follows its ends, and a mirror image across a known axis follows its source (in
//!    place of `MIRROR_AXIS_WEIGHT`). Each bound variable is an affine function of at most
//!    [`MAX_TERMS`] unknowns.
//!
//! What remains (the unknowns no step reaches, and the constraints on them) goes to LM.

use core::cmp::Ordering;
use std::collections::{BTreeMap, VecDeque};

use scx_num::fmath;
use scx_num::predicates::dot_sign;
use scx_num::vector3d::{Point3, Vec3};

use crate::residual::circumcenter;
use crate::system::{Constraint, Contact, MAX_LOCAL, PointVar, Side, System};

/// The most unknowns one bound variable depends on.
pub(crate) const MAX_TERMS: usize = 4;
/// The most loci gathered for one point; more only confirm the same place.
const MAX_LOCI: usize = 16;

/// `c + Σ w_k z_k` over the unknowns `z` (keys ascending, no zero weights).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Affine {
    c: f64,
    terms: [(usize, f64); MAX_TERMS],
    len: usize,
}

impl Affine {
    const fn constant(c: f64) -> Self {
        Self {
            c,
            terms: [(0, 0.0); MAX_TERMS],
            len: 0,
        }
    }

    const fn column(k: usize, c: f64) -> Self {
        let mut a = Self::constant(c);
        a.terms[0] = (k, 1.0);
        a.len = 1;
        a
    }

    /// The terms.
    pub(crate) fn terms(&self) -> &[(usize, f64)] {
        self.terms.get(..self.len).unwrap_or(&[])
    }

    /// `c + Σ s_i a_i`, or `None` past [`MAX_TERMS`] terms.
    fn combine(parts: &[(f64, &Self)], c: f64) -> Option<Self> {
        let mut acc: BTreeMap<usize, f64> = BTreeMap::new();
        let mut out = Self::constant(c);
        for (s, a) in parts {
            out.c += s * a.c;
            for &(k, w) in a.terms() {
                *acc.entry(k).or_insert(0.0) += s * w;
            }
        }
        for (k, w) in acc {
            if w != 0.0 {
                let slot = out.terms.get_mut(out.len)?;
                *slot = (k, w);
                out.len += 1;
            }
        }
        Some(out)
    }

    fn mentions(&self, k: usize) -> bool {
        self.terms().iter().any(|t| t.0 == k)
    }

    /// The value at `z`. A single unit term with no constant is `z_k` itself, bit for bit.
    pub(crate) fn eval(&self, z: &[f64]) -> f64 {
        let at = |k: usize| z.get(k).copied().unwrap_or(f64::NAN);
        if let [(k, w)] = self.terms()
            && *w == 1.0
            && self.c == 0.0
        {
            return at(*k);
        }
        let mut s = self.c;
        for &(k, w) in self.terms() {
            s += w * at(k);
        }
        s
    }
}

/// How the solve gets a variable's value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum VarMap {
    /// A constant: fixed, or placed by construction (its value is in the reduction's `x`).
    Const,
    /// An affine function of the unknowns.
    Free(Affine),
}

/// The problem LM sees.
#[derive(Debug, Clone)]
pub(crate) struct Reduction {
    /// Every variable's value at `z`.
    pub(crate) x: Vec<f64>,
    /// Per variable, how its value follows from `z`.
    pub(crate) maps: Vec<VarMap>,
    /// The unknowns' start values.
    pub(crate) z: Vec<f64>,
    /// Per constraint: whether LM carries its rows.
    pub(crate) active: Vec<bool>,
    /// Points placed by construction.
    pub(crate) placed: u32,
    /// Constraints satisfied by elimination (classes and bindings).
    pub(crate) eliminated: u32,
    /// Whether an angle was met by turning a line held level or plumb, its sense taken from
    /// the start: a solve that leaves a constraint unmet then retries with [`Turns::Free`],
    /// since the sense the start gave may not be the one a solution has.
    pub(crate) turned: bool,
}

/// Whether reduction meets an angle by turning a held line's direction ([`Turns::Held`]), or
/// leaves every angle to the iteration ([`Turns::Free`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Turns {
    Held,
    Free,
}

/// Per variable, whether a selected constraint reads it.
fn touched(system: &System, sel: &[bool]) -> Vec<bool> {
    let mut out = vec![false; system.len_vars()];
    for (c, _) in system.constraints().iter().zip(sel).filter(|(_, s)| **s) {
        let (vars, k) = c.vars();
        for v in vars.iter().take(k) {
            if let Some(e) = out.get_mut(v.index()) {
                *e = true;
            }
        }
    }
    out
}

/// No reduction over the selected constraints `sel`: every free variable they read is its
/// own unknown, every one of them on such a variable is active (`SK3a`'s problem, bit for
/// bit). Variables they do not read keep their start values.
pub(crate) fn as_given(system: &System, start: &[f64], sel: &[bool]) -> Reduction {
    let n = system.len_vars();
    let touched = touched(system, sel);
    let mut maps = Vec::with_capacity(n);
    let mut z = Vec::new();
    for (v, &x) in start.iter().enumerate().take(n) {
        if system.is_fixed(var(v)) || !touched.get(v).copied().unwrap_or(false) {
            maps.push(VarMap::Const);
        } else {
            maps.push(VarMap::Free(Affine::column(z.len(), 0.0)));
            z.push(x);
        }
    }
    let active = system
        .constraints()
        .iter()
        .zip(sel)
        .map(|(c, s)| {
            let (vars, k) = c.vars();
            *s && vars.iter().take(k).any(|v| !system.is_fixed(*v))
        })
        .collect();
    Reduction {
        x: start.to_vec(),
        maps,
        z,
        active,
        placed: 0,
        eliminated: 0,
        turned: false,
    }
}

fn var(v: usize) -> crate::system::Var {
    crate::system::Var::new(u32::try_from(v).unwrap_or(u32::MAX))
}

/// Union-find with offsets: `x_v = x_parent + off_v`; the lower root wins.
struct Classes {
    parent: Vec<usize>,
    off: Vec<f64>,
}

impl Classes {
    fn find(&mut self, v: usize) -> (usize, f64) {
        let mut path = Vec::new();
        let mut r = v;
        while let Some(&p) = self.parent.get(r) {
            if p == r {
                break;
            }
            path.push(r);
            r = p;
        }
        // Compress from the top: each node's offset becomes its offset to the root.
        let mut acc = 0.0;
        for &u in path.iter().rev() {
            acc += self.off.get(u).copied().unwrap_or(0.0);
            if let Some(o) = self.off.get_mut(u) {
                *o = acc;
            }
            if let Some(p) = self.parent.get_mut(u) {
                *p = r;
            }
        }
        (
            r,
            self.off.get(v).copied().filter(|_| v != r).unwrap_or(0.0),
        )
    }

    /// Records `x_v = x_u + d`.
    fn union(&mut self, u: usize, v: usize, d: f64) {
        let (ru, ou) = self.find(u);
        let (rv, ov) = self.find(v);
        if ru == rv {
            return;
        }
        // x_rv = x_ru + (ou + d - ov).
        let k = ou + d - ov;
        let (child, root, off) = if ru < rv { (rv, ru, k) } else { (ru, rv, -k) };
        if let Some(p) = self.parent.get_mut(child) {
            *p = root;
        }
        if let Some(o) = self.off.get_mut(child) {
            *o = off;
        }
    }
}

type P = (f64, f64);

#[derive(Debug, Clone, Copy)]
enum Locus {
    Point(P),
    /// Through a point along a unit direction.
    Line(P, P),
    Circle(P, f64),
}

fn sub(a: P, b: P) -> P {
    (a.0 - b.0, a.1 - b.1)
}
fn add(a: P, b: P) -> P {
    (a.0 + b.0, a.1 + b.1)
}
fn scale(a: P, s: f64) -> P {
    (a.0 * s, a.1 * s)
}
fn dot(a: P, b: P) -> f64 {
    a.0 * b.0 + a.1 * b.1
}
fn cross(a: P, b: P) -> f64 {
    a.0 * b.1 - a.1 * b.0
}
fn len(a: P) -> f64 {
    fmath::hypot(a.0, a.1)
}
fn unit(a: P) -> Option<P> {
    let l = len(a);
    (l > 0.0 && l.is_finite()).then(|| scale(a, 1.0 / l))
}

/// Up to two points.
type Cands = ([P; 2], usize);

fn line_circle(p0: P, u: P, c: P, r: f64) -> Option<Cands> {
    let w = sub(c, p0);
    let foot = add(p0, scale(u, dot(w, u)));
    let q = cross(w, u).abs();
    let h2 = (r - q) * (r + q);
    if h2.is_nan() || h2 < 0.0 {
        return None;
    }
    let h = h2.sqrt();
    if h == 0.0 {
        return Some(([foot, foot], 1));
    }
    Some(([add(foot, scale(u, h)), sub(foot, scale(u, h))], 2))
}

fn intersect(a: Locus, b: Locus) -> Option<Cands> {
    match (a, b) {
        (Locus::Point(p), _) | (_, Locus::Point(p)) => Some(([p, p], 1)),
        (Locus::Line(p0, u), Locus::Line(p1, v)) => {
            let den = cross(u, v);
            if den == 0.0 {
                return None;
            }
            let t = cross(sub(p1, p0), v) / den;
            let p = add(p0, scale(u, t));
            (p.0.is_finite() && p.1.is_finite()).then_some(([p, p], 1))
        }
        (Locus::Line(p0, u), Locus::Circle(c, r)) | (Locus::Circle(c, r), Locus::Line(p0, u)) => {
            line_circle(p0, u, c, r)
        }
        (Locus::Circle(c1, r1), Locus::Circle(c2, r2)) => {
            let d = len(sub(c2, c1));
            let e = unit(sub(c2, c1))?;
            // a = (r1² - r2² + d²) / 2d, in a form that does not square the radii.
            let a = ((r1 - r2) * (r1 + r2) / d + d) * 0.5;
            let h2 = (r1 - a) * (r1 + a);
            if h2.is_nan() || h2 < 0.0 || !a.is_finite() {
                return None;
            }
            let base = add(c1, scale(e, a));
            let h = h2.sqrt();
            if h == 0.0 {
                return Some(([base, base], 1));
            }
            let n = (-e.1, e.0);
            Some(([add(base, scale(n, h)), sub(base, scale(n, h))], 2))
        }
    }
}

fn miss(l: Locus, p: P) -> f64 {
    match l {
        Locus::Point(q) => len(sub(p, q)),
        Locus::Line(p0, u) => cross(sub(p, p0), u).abs(),
        Locus::Circle(c, r) => (len(sub(p, c)) - r).abs(),
    }
}

/// `o` mirrored across the line through `a` along the unit `u`.
fn reflect(o: P, a: P, u: P) -> P {
    let w = sub(o, a);
    sub(add(a, scale(u, 2.0 * dot(w, u))), w)
}

/// The state of a root's value.
#[derive(Debug, Clone, Copy)]
enum RootMap {
    Known(f64),
    Own,
    Bound(Affine),
}

/// Where a locus is anchored in the reference pose, for the branch rule (research 79 SK8).
#[derive(Debug, Clone, Copy)]
enum Frame {
    /// A circle about this point.
    About(PointVar),
    /// A line along this direction in the reference.
    Along(P),
    /// No anchor the reference holds (a point, a circumcircle).
    None,
}

struct Work<'a> {
    system: &'a System,
    start: &'a [f64],
    /// The pose whose turns and sides a construction keeps (the previous solution).
    reference: &'a [f64],
    zone: f64,
    root: Vec<usize>,
    off: Vec<f64>,
    members: Vec<Vec<usize>>,
    roots: Vec<RootMap>,
    /// Current values: known classes written, the rest at their class's start.
    x: Vec<f64>,
    eliminated: Vec<bool>,
}

impl Work<'_> {
    fn fixed(&self, v: usize) -> bool {
        self.system.is_fixed(var(v))
    }

    fn known_var(&self, v: usize) -> bool {
        self.fixed(v)
            || matches!(
                self.root.get(v).and_then(|r| self.roots.get(*r)),
                Some(RootMap::Known(_))
            )
    }

    fn known(&self, p: PointVar) -> bool {
        self.known_var(p.x.index()) && self.known_var(p.y.index())
    }

    fn at(&self, p: PointVar) -> P {
        let g = |v: usize| self.x.get(v).copied().unwrap_or(f64::NAN);
        (g(p.x.index()), g(p.y.index()))
    }

    /// `p`'s own position in the reference pose (not its class's).
    fn at_ref(&self, p: PointVar) -> P {
        let g = |v: usize| self.reference.get(v).copied().unwrap_or(f64::NAN);
        (g(p.x.index()), g(p.y.index()))
    }

    /// The frame of a line from `a` to `b`: its direction in the reference.
    fn along(&self, a: PointVar, b: PointVar) -> Frame {
        unit(sub(self.at_ref(b), self.at_ref(a))).map_or(Frame::None, Frame::Along)
    }

    /// The reference's choice between the mirrored candidates `c1` and `c2` of loci `a` and
    /// `b` for point `p` (research 79 SK8): the one whose turn about two circles' centres,
    /// or whose side along a line from a circle's centre, is the reference's. `None` when
    /// the reference does not decide (no anchors, or `p` on the anchors' line there).
    fn by_reference(
        &self,
        p: PointVar,
        a: (Locus, Frame),
        b: (Locus, Frame),
        c1: P,
    ) -> Option<bool> {
        let pr = self.at_ref(p);
        let sign = |v: f64| i8::from(v > 0.0) - i8::from(v < 0.0);
        let (now, was) = match (a, b) {
            (
                (Locus::Circle(ca, _), Frame::About(oa)),
                (Locus::Circle(cb, _), Frame::About(ob)),
            ) => {
                let (ra, rb) = (self.at_ref(oa), self.at_ref(ob));
                (
                    cross(sub(cb, ca), sub(c1, ca)),
                    cross(sub(rb, ra), sub(pr, ra)),
                )
            }
            ((Locus::Line(_, u), Frame::Along(ur)), (Locus::Circle(c, _), Frame::About(o)))
            | ((Locus::Circle(c, _), Frame::About(o)), (Locus::Line(_, u), Frame::Along(ur))) => {
                (dot(u, sub(c1, c)), dot(ur, sub(pr, self.at_ref(o))))
            }
            _ => return None,
        };
        let (now, was) = (sign(now), sign(was));
        (now != 0 && was != 0).then_some(now == was)
    }

    fn root_of(&self, v: usize) -> usize {
        self.root.get(v).copied().unwrap_or(v)
    }

    fn off_of(&self, v: usize) -> f64 {
        self.off.get(v).copied().unwrap_or(0.0)
    }

    /// Writes root `r`'s known value into the class.
    fn set_known(&mut self, r: usize, val: f64) {
        if let Some(e) = self.roots.get_mut(r) {
            *e = RootMap::Known(val);
        }
        let members = self.members.get(r).cloned().unwrap_or_default();
        for m in members {
            if !self.fixed(m) {
                let o = self.off_of(m);
                if let Some(e) = self.x.get_mut(m) {
                    *e = val + o;
                }
            }
        }
    }

    fn set_start(&mut self, r: usize) {
        if let Some(e) = self.roots.get_mut(r) {
            *e = RootMap::Own;
        }
        let base = self.start.get(r).copied().unwrap_or(f64::NAN);
        let members = self.members.get(r).cloned().unwrap_or_default();
        for m in members {
            if !self.fixed(m) {
                let o = self.off_of(m);
                if let Some(e) = self.x.get_mut(m) {
                    *e = base + o;
                }
            }
        }
    }

    /// Moves an unknown class's start by `d`.
    fn shift(&mut self, r: usize, d: f64) {
        let members = self.members.get(r).cloned().unwrap_or_default();
        for m in members {
            if !self.fixed(m)
                && let Some(e) = self.x.get_mut(m)
            {
                *e += d;
            }
        }
    }

    /// The largest `|residual|` of constraint `ci` at the current values.
    fn worst(&self, ci: usize) -> f64 {
        let Some(c) = self.system.constraints().get(ci) else {
            return f64::INFINITY;
        };
        let xl: [f64; MAX_LOCAL] = c.gather(|v| self.x.get(v.index()).copied().unwrap_or(0.0), 0.0);
        c.value(xl).map_or(f64::INFINITY, |rows| {
            rows.r.iter().take(rows.len).fold(0.0, |m: f64, r| {
                if r.is_nan() {
                    f64::INFINITY
                } else {
                    m.max(r.abs())
                }
            })
        })
    }

    /// The loci of the unknown point `p` on the known points, in constraint order.
    fn loci(&self, p: PointVar, cons: &[usize]) -> Vec<(Locus, Frame)> {
        let mut out = Vec::new();
        let (px, py) = (p.x.index(), p.y.index());
        if self.known_var(px) {
            let x = self.x.get(px).copied().unwrap_or(f64::NAN);
            out.push((Locus::Line((x, 0.0), (0.0, 1.0)), Frame::Along((0.0, 1.0))));
        }
        if self.known_var(py) {
            let y = self.x.get(py).copied().unwrap_or(f64::NAN);
            out.push((Locus::Line((0.0, y), (1.0, 0.0)), Frame::Along((1.0, 0.0))));
        }
        for &ci in cons {
            if out.len() >= MAX_LOCI {
                break;
            }
            if self.eliminated.get(ci).copied().unwrap_or(true) {
                continue;
            }
            let Some(c) = self.system.constraints().get(ci) else {
                continue;
            };
            let (pts, k) = c.point_list();
            let pts: Vec<PointVar> = pts.iter().take(k).flatten().copied().collect();
            if pts.iter().filter(|q| **q == p).count() != 1 {
                continue;
            }
            let others_known = pts.iter().all(|q| *q == p || self.known(*q));
            match *c {
                Constraint::Distance { a, b, distance } if distance > 0.0 => {
                    let o = if a == p { b } else { a };
                    if self.known(o) {
                        out.push((Locus::Circle(self.at(o), distance), Frame::About(o)));
                    }
                }
                Constraint::PointOnLine { .. } if others_known => {
                    let mut it = pts.iter().filter(|q| **q != p);
                    if let (Some(o1), Some(o2)) = (it.next(), it.next())
                        && let Some(u) = unit(sub(self.at(*o2), self.at(*o1)))
                    {
                        let frame = self.along(*o1, *o2);
                        out.push((Locus::Line(self.at(*o1), u), frame));
                    }
                }
                Constraint::PointOnCircle { p: q, a, b, c } if q == p && others_known => {
                    let p3 = |v: P| Point3::new(v.0, v.1, 0.0);
                    if let Ok(o) = circumcenter(p3(self.at(a)), p3(self.at(b)), p3(self.at(c))) {
                        let centre = (o.x, o.y);
                        out.push((
                            Locus::Circle(centre, len(sub(self.at(a), centre))),
                            Frame::None,
                        ));
                    }
                }
                Constraint::OnCircle { p: q, circle }
                | Constraint::PointCircleDistance { p: q, circle, .. }
                    if self.known_var(circle.radius.index()) =>
                {
                    // The circle at the radius and the gap.
                    let r = self
                        .x
                        .get(circle.radius.index())
                        .copied()
                        .unwrap_or(f64::NAN)
                        + c.gap();
                    let o = if q == p { circle.centre } else { q };
                    if self.known(o) && r > 0.0 {
                        out.push((Locus::Circle(self.at(o), r), Frame::About(o)));
                    }
                }
                Constraint::PointLineDistance {
                    p: q,
                    a,
                    b,
                    side,
                    distance,
                } if q == p && others_known => {
                    if let Some(u) = unit(sub(self.at(b), self.at(a))) {
                        // The parallel at the distance, on the point's side.
                        let n = match side {
                            Side::Left => (-u.1, u.0),
                            Side::Right => (u.1, -u.0),
                        };
                        out.push((
                            Locus::Line(add(self.at(a), scale(n, distance)), u),
                            self.along(a, b),
                        ));
                    }
                }
                Constraint::TangentLine { circle, a, b, side }
                | Constraint::LineCircleDistance {
                    circle, a, b, side, ..
                } if circle.centre == p
                    && others_known
                    && self.known_var(circle.radius.index()) =>
                {
                    let r = self
                        .x
                        .get(circle.radius.index())
                        .copied()
                        .unwrap_or(f64::NAN)
                        + c.gap();
                    if let Some(u) = unit(sub(self.at(b), self.at(a))) {
                        // The parallel at the radius and the gap, on the centre's side.
                        let n = match side {
                            Side::Left => (-u.1, u.0),
                            Side::Right => (u.1, -u.0),
                        };
                        out.push((
                            Locus::Line(add(self.at(a), scale(n, r)), u),
                            self.along(a, b),
                        ));
                    }
                }
                Constraint::TangentCircles { a, b, contact }
                | Constraint::CircleCircleDistance { a, b, contact, .. }
                    if others_known
                        && self.known_var(a.radius.index())
                        && self.known_var(b.radius.index()) =>
                {
                    let rad = |c: crate::system::CircleVar| {
                        self.x.get(c.radius.index()).copied().unwrap_or(f64::NAN)
                    };
                    let g = c.gap();
                    let gap = match contact {
                        Contact::Outside => rad(a) + rad(b) + g,
                        Contact::BInsideA => rad(a) - rad(b) - g,
                        Contact::AInsideB => rad(b) - rad(a) - g,
                    };
                    let o = if a.centre == p { b.centre } else { a.centre };
                    if gap > 0.0 {
                        out.push((Locus::Circle(self.at(o), gap), Frame::About(o)));
                    }
                }
                Constraint::Midpoint { m, a, b } if others_known => {
                    let (vm, va, vb) = (self.at(m), self.at(a), self.at(b));
                    let pt = if m == p {
                        scale(add(va, vb), 0.5)
                    } else if a == p {
                        sub(scale(vm, 2.0), vb)
                    } else {
                        sub(scale(vm, 2.0), va)
                    };
                    out.push((Locus::Point(pt), Frame::None));
                }
                Constraint::Symmetric { p: s, q, a, b } if others_known && (s == p || q == p) => {
                    if let Some(u) = unit(sub(self.at(b), self.at(a))) {
                        let o = if s == p { q } else { s };
                        out.push((
                            Locus::Point(reflect(self.at(o), self.at(a), u)),
                            Frame::None,
                        ));
                    }
                }
                _ => {}
            }
        }
        out
    }

    /// Places the unknown point `p` if two of its loci decide it; true when placed.
    fn place(&mut self, p: PointVar, cons: &[usize]) -> bool {
        let (px, py) = (p.x.index(), p.y.index());
        let (rx, ry) = (self.root_of(px), self.root_of(py));
        if rx == ry {
            return false;
        }
        let framed = self.loci(p, cons);
        let loci: Vec<Locus> = framed.iter().map(|l| l.0).collect();
        let mut cands = None;
        let mut pair = None;
        if let Some(Locus::Point(q)) = loci.iter().find(|l| matches!(l, Locus::Point(_))) {
            cands = Some(([*q, *q], 1));
        } else {
            'pairs: for (i, a) in framed.iter().enumerate() {
                for b in framed.iter().skip(i + 1) {
                    if let Some(c) = intersect(a.0, b.0) {
                        cands = Some(c);
                        pair = Some((*a, *b));
                        break 'pairs;
                    }
                }
            }
        }
        let Some((pts, n)) = cands else {
            return false;
        };
        let zone = self.zone;
        let ok: Vec<P> = pts
            .iter()
            .take(n)
            .copied()
            .filter(|c| c.0.is_finite() && c.1.is_finite())
            .filter(|c| loci.iter().all(|l| miss(*l, *c) <= zone))
            .collect();
        let pick = match ok.as_slice() {
            [c] => *c,
            [c1, c2] if c1 == c2 => *c1,
            [c1, c2] => {
                // Owen's branch rule, on the reference pose: the candidate whose turn (or side)
                // about the loci's anchors is the reference's (research 79 SK8).
                if let Some(keep) = pair.and_then(|(a, b)| self.by_reference(p, a, b, *c1)) {
                    if keep { *c1 } else { *c2 }
                } else {
                    // Else the candidate on the start's side of the two's bisector; a start on it
                    // is not guessed (left to LM).
                    let s = self.at(p);
                    let mid = scale(add(*c1, *c2), 0.5);
                    let d = sub(*c1, *c2);
                    match dot_sign(
                        Point3::new(mid.0, mid.1, 0.0),
                        Point3::new(s.0, s.1, 0.0),
                        Vec3::new(d.0, d.1, 0.0),
                    ) {
                        Ordering::Greater => *c1,
                        Ordering::Less => *c2,
                        Ordering::Equal => return false,
                    }
                }
            }
            _ => return false,
        };
        let kx = self.known_var(px);
        let ky = self.known_var(py);
        if !kx {
            self.set_known(rx, pick.0 - self.off_of(px));
        }
        if !ky {
            self.set_known(ry, pick.1 - self.off_of(py));
        }
        // Every constraint on `p` whose variables are now all known must hold.
        let holds = cons.iter().all(|&ci| {
            if self.eliminated.get(ci).copied().unwrap_or(true) {
                return true;
            }
            let Some(c) = self.system.constraints().get(ci) else {
                return true;
            };
            let (vars, k) = c.vars();
            if !vars.iter().take(k).all(|v| self.known_var(v.index())) {
                return true;
            }
            self.worst(ci) <= zone
        });
        if !holds {
            if !kx {
                self.set_start(rx);
            }
            if !ky {
                self.set_start(ry);
            }
        }
        holds
    }

    /// The affine map of variable `v` in the keys (root indices).
    fn map_of(&self, v: usize) -> Affine {
        if self.fixed(v) {
            return Affine::constant(self.start.get(v).copied().unwrap_or(f64::NAN));
        }
        let r = self.root_of(v);
        let o = self.off_of(v);
        match self.roots.get(r) {
            Some(RootMap::Known(k)) => Affine::constant(k + o),
            Some(RootMap::Bound(a)) => Affine { c: a.c + o, ..*a },
            _ => Affine::column(r, o),
        }
    }

    fn point_map(&self, p: PointVar) -> (Affine, Affine) {
        (self.map_of(p.x.index()), self.map_of(p.y.index()))
    }

    /// The roots of `t` when it may be bound: both coordinates free unknowns of their own,
    /// in distinct classes, which nothing references yet.
    fn target(&self, t: PointVar, referenced: &[bool]) -> Option<(usize, usize)> {
        let (vx, vy) = (t.x.index(), t.y.index());
        if self.fixed(vx) || self.fixed(vy) {
            return None;
        }
        let (rx, ry) = (self.root_of(vx), self.root_of(vy));
        let own = |r: usize| matches!(self.roots.get(r), Some(RootMap::Own));
        let free = |r: usize| !referenced.get(r).copied().unwrap_or(true);
        (rx != ry && own(rx) && own(ry) && free(rx) && free(ry)).then_some((rx, ry))
    }

    /// Binds `t`'s roots to `(mx, my)` (the point's coordinates), when the maps do not read
    /// `t` itself.
    fn bind(
        &mut self,
        t: PointVar,
        (rx, ry): (usize, usize),
        mx: Affine,
        my: Affine,
        referenced: &mut [bool],
    ) -> bool {
        if [rx, ry].iter().any(|r| mx.mentions(*r) || my.mentions(*r)) {
            return false;
        }
        let (ox, oy) = (self.off_of(t.x.index()), self.off_of(t.y.index()));
        for (r, m, o) in [(rx, mx, ox), (ry, my, oy)] {
            for &(k, _) in m.terms() {
                if let Some(e) = referenced.get_mut(k) {
                    *e = true;
                }
            }
            if let Some(e) = self.roots.get_mut(r) {
                *e = RootMap::Bound(Affine { c: m.c - o, ..m });
            }
        }
        true
    }
}

/// Classes, construction and affine elimination (the module doc) over the selected
/// constraints `sel`, from `start` (checked by the caller), keeping the turns `reference`
/// has (research 79 SK8; `start` itself when the caller has no other), judging placements against
/// `zone` (mm). Variables the selection does not read keep their start values, and nothing
/// outside it is read but fixed values.
pub(crate) fn reduce(
    system: &System,
    start: &[f64],
    reference: &[f64],
    zone: f64,
    sel: &[bool],
    turns: Turns,
) -> Reduction {
    let n = system.len_vars();
    let cons = system.constraints();
    let touched = touched(system, sel);
    let selected = |ci: usize| sel.get(ci).copied().unwrap_or(false);
    // 1. Classes.
    let mut classes = Classes {
        parent: (0..n).collect(),
        off: vec![0.0; n],
    };
    // A constraint outside the selection counts as eliminated: no step reads it.
    let mut eliminated: Vec<bool> = (0..cons.len()).map(|ci| !selected(ci)).collect();
    for (ci, c) in cons.iter().enumerate().filter(|(ci, _)| selected(*ci)) {
        let pairs: &[(usize, usize, f64)] = &match *c {
            Constraint::Coincident { a, b }
            | Constraint::Distance {
                a,
                b,
                distance: 0.0,
            } => [
                (a.x.index(), b.x.index(), 0.0),
                (a.y.index(), b.y.index(), 0.0),
            ]
            .to_vec(),
            Constraint::Horizontal { a, b } => [(a.y.index(), b.y.index(), 0.0)].to_vec(),
            Constraint::Vertical { a, b } => [(a.x.index(), b.x.index(), 0.0)].to_vec(),
            Constraint::HorizontalDistance { a, b, distance } => {
                [(a.x.index(), b.x.index(), distance)].to_vec()
            }
            Constraint::VerticalDistance { a, b, distance } => {
                [(a.y.index(), b.y.index(), distance)].to_vec()
            }
            Constraint::EqualRadius { a, b } => {
                [(a.radius.index(), b.radius.index(), 0.0)].to_vec()
            }
            _ => Vec::new(),
        };
        if pairs.is_empty() {
            continue;
        }
        for &(u, v, d) in pairs {
            classes.union(u, v, d);
        }
        if let Some(e) = eliminated.get_mut(ci) {
            *e = true;
        }
    }
    let mut root = vec![0; n];
    let mut off = vec![0.0; n];
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); n];
    for v in 0..n {
        let (r, o) = classes.find(v);
        if let Some(e) = root.get_mut(v) {
            *e = r;
        }
        if let Some(e) = off.get_mut(v) {
            *e = o;
        }
        if let Some(m) = members.get_mut(r) {
            m.push(v);
        }
    }
    let mut work = Work {
        system,
        start,
        reference,
        zone,
        root,
        off,
        members,
        roots: vec![RootMap::Own; n],
        x: start.to_vec(),
        eliminated,
    };
    // A class holding a fixed variable is known, from its lowest fixed member.
    for v in 0..n {
        let r = work.root_of(v);
        if work.fixed(v) && !matches!(work.roots.get(r), Some(RootMap::Known(_))) {
            let val = start.get(v).copied().unwrap_or(f64::NAN) - work.off_of(v);
            work.set_known(r, val);
        }
    }
    // A radius dimension makes its class known, unless the class already is (then the
    // dimension stays a row: the verdict checks it, and LM carries it if it reads a free one).
    for (ci, c) in cons.iter().enumerate().filter(|(ci, _)| selected(*ci)) {
        if let Constraint::Radius { circle, radius } = *c {
            let v = circle.radius.index();
            if !work.known_var(v) {
                let r = work.root_of(v);
                work.set_known(r, radius - work.off_of(v));
                if let Some(e) = work.eliminated.get_mut(ci) {
                    *e = true;
                }
            }
        }
    }
    for r in 0..n {
        if work.root_of(r) == r && matches!(work.roots.get(r), Some(RootMap::Own)) {
            work.set_start(r);
        }
    }
    let mut eliminated_count = (0..cons.len())
        .filter(|ci| selected(*ci) && work.eliminated.get(*ci).copied().unwrap_or(false))
        .count();

    // 2. Construction: the points, the constraints on each, and a queue.
    let mut index: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut points: Vec<PointVar> = Vec::new();
    let mut on: Vec<Vec<usize>> = Vec::new();
    for (ci, c) in cons.iter().enumerate().filter(|(ci, _)| selected(*ci)) {
        let (pts, k) = c.point_list();
        for p in pts.iter().take(k).flatten() {
            let key = (p.x.index(), p.y.index());
            let at = *index.entry(key).or_insert_with(|| {
                points.push(*p);
                on.push(Vec::new());
                points.len() - 1
            });
            if let Some(list) = on.get_mut(at)
                && list.last() != Some(&ci)
            {
                list.push(ci);
            }
        }
    }
    // Per root, the points with a coordinate in its class (a placement wakes them).
    let mut by_root: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (i, p) in points.iter().enumerate() {
        for v in [p.x.index(), p.y.index()] {
            if let Some(l) = by_root.get_mut(work.root_of(v)) {
                l.push(i);
            }
        }
    }
    let mut queue: VecDeque<usize> = VecDeque::new();
    let mut queued = vec![false; points.len()];
    for (i, p) in points.iter().enumerate() {
        if !work.known(*p) {
            queue.push_back(i);
            if let Some(q) = queued.get_mut(i) {
                *q = true;
            }
        }
    }
    let mut placed = 0u32;
    while let Some(i) = queue.pop_front() {
        if let Some(q) = queued.get_mut(i) {
            *q = false;
        }
        let (Some(&p), Some(list)) = (points.get(i), on.get(i)) else {
            continue;
        };
        if work.known(p) || !work.place(p, list) {
            continue;
        }
        placed += 1;
        // Wake the points sharing a constraint or a class with `p`.
        let mut wake: Vec<usize> = Vec::new();
        for &ci in list {
            if let Some(c) = cons.get(ci) {
                let (pts, k) = c.point_list();
                for q in pts.iter().take(k).flatten() {
                    if let Some(&j) = index.get(&(q.x.index(), q.y.index())) {
                        wake.push(j);
                    }
                }
            }
        }
        for v in [p.x.index(), p.y.index()] {
            if let Some(l) = by_root.get(work.root_of(v)) {
                wake.extend_from_slice(l);
            }
        }
        for j in wake {
            if let (Some(q), Some(flag)) = (points.get(j), queued.get_mut(j))
                && !*flag
                && !work.known(*q)
            {
                *flag = true;
                queue.push_back(j);
            }
        }
    }

    // A point held on a circle whose centre the classes or the construction moved starts
    // carried by the centre's displacement, so a translated arc keeps its radius instead of
    // LM turning or squeezing its ends (the pin's `carry_with_seeded`, research 79 `SK10b`).
    // Each class moves once, by the first such circle in constraint order.
    let mut carried = vec![false; n];
    for c in cons
        .iter()
        .enumerate()
        .filter(|(ci, _)| selected(*ci))
        .map(|(_, c)| c)
    {
        let Constraint::OnCircle { p, circle } = *c else {
            continue;
        };
        let o = circle.centre;
        if !work.known(o) {
            continue;
        }
        let was = |v: usize| start.get(v).copied().unwrap_or(f64::NAN);
        let now = work.at(o);
        let d = (now.0 - was(o.x.index()), now.1 - was(o.y.index()));
        if d == (0.0, 0.0) || !(d.0.is_finite() && d.1.is_finite()) {
            continue;
        }
        for (v, dv) in [(p.x.index(), d.0), (p.y.index(), d.1)] {
            let r = work.root_of(v);
            if work.known_var(v) || carried.get(r).copied().unwrap_or(true) {
                continue;
            }
            if let Some(e) = carried.get_mut(r) {
                *e = true;
            }
            work.shift(r, dv);
        }
    }

    // 3. Affine elimination, in constraint order.
    let mut referenced = vec![false; n];
    let mut turned = false;
    let mut slides = Slides {
        on: vec![false; n],
        start: Vec::new(),
    };
    for (ci, c) in cons.iter().enumerate() {
        if work.eliminated.get(ci).copied().unwrap_or(true) {
            continue;
        }
        let done = match *c {
            Constraint::PointOnLine { p, a, b } => {
                let pts = [p, a, b];
                let unknown: Vec<PointVar> =
                    pts.iter().copied().filter(|q| !work.known(*q)).collect();
                match unknown.as_slice() {
                    [t] if pts.iter().filter(|q| *q == t).count() == 1 => {
                        let mut it = pts.iter().filter(|q| *q != t);
                        match (it.next(), it.next(), work.target(*t, &referenced)) {
                            (Some(o1), Some(o2), Some((rx, ry))) => {
                                let a0 = work.at(*o1);
                                match unit(sub(work.at(*o2), a0)) {
                                    Some(u) => work.slide_on(
                                        *t,
                                        (rx, ry),
                                        a0,
                                        u,
                                        &mut referenced,
                                        &mut slides,
                                    ),
                                    None => false,
                                }
                            }
                            _ => false,
                        }
                    }
                    _ => false,
                }
            }
            // An angle from a line whose direction the reduction holds turns that direction
            // into the other line's: that line's unknown end slides on the ray from its known
            // end (the pin's direction propagation, #11001). The row is then met by
            // construction, so a tiny held line is never turned to meet it.
            Constraint::Angle {
                a0,
                b0,
                a1,
                b1,
                angle,
            } if turns == Turns::Held => {
                let (st, ct) = fmath::sin_cos(angle);
                let turn = |u: P, s: f64| (u.0 * ct - u.1 * s, u.0 * s + u.1 * ct);
                let mut done = false;
                for ((f0, f1), (t0, t1), s) in [((a0, b0), (a1, b1), st), ((a1, b1), (a0, b0), -st)]
                {
                    let Some(u) = work.held_direction(f0, f1, ci) else {
                        continue;
                    };
                    let w = turn(u, s);
                    // The free end, the known one and the ray's unit from the known end.
                    let (free, anchor, along) = match (work.known(t0), work.known(t1)) {
                        (true, false) => (t1, t0, w),
                        (false, true) => (t0, t1, scale(w, -1.0)),
                        _ => continue,
                    };
                    let a = work.at(anchor);
                    // The start's foot must lie ahead on the ray: behind it the line points
                    // the opposite way, the row's pole.
                    if dot(sub(work.at(free), a), along) <= 0.0 {
                        continue;
                    }
                    let Some(roots) = work.target(free, &referenced) else {
                        continue;
                    };
                    done = work.slide_on(free, roots, a, along, &mut referenced, &mut slides);
                    turned |= done && !(work.known(f0) && work.known(f1));
                    break;
                }
                done
            }
            Constraint::Midpoint { m, a, b } => {
                if m == a || m == b || a == b {
                    false
                } else {
                    let (mx, my) = work.point_map(m);
                    let (ax, ay) = work.point_map(a);
                    let (bx, by) = work.point_map(b);
                    let tries = [
                        (m, [(0.5, ax), (0.5, bx)], [(0.5, ay), (0.5, by)]),
                        (b, [(2.0, mx), (-1.0, ax)], [(2.0, my), (-1.0, ay)]),
                        (a, [(2.0, mx), (-1.0, bx)], [(2.0, my), (-1.0, by)]),
                    ];
                    let mut done = false;
                    for (t, px, py) in tries {
                        let Some(roots) = work.target(t, &referenced) else {
                            continue;
                        };
                        let fx = Affine::combine(&[(px[0].0, &px[0].1), (px[1].0, &px[1].1)], 0.0);
                        let fy = Affine::combine(&[(py[0].0, &py[0].1), (py[1].0, &py[1].1)], 0.0);
                        if let (Some(fx), Some(fy)) = (fx, fy)
                            && work.bind(t, roots, fx, fy, &mut referenced)
                        {
                            done = true;
                            break;
                        }
                    }
                    done
                }
            }
            Constraint::Symmetric { p, q, a, b } => {
                let distinct = p != q && ![p, q].contains(&a) && ![p, q].contains(&b);
                match (distinct && work.known(a) && work.known(b))
                    .then(|| unit(sub(work.at(b), work.at(a))))
                    .flatten()
                {
                    Some(u) => {
                        // o' = R o + t, R = 2uuᵀ - I, t = a - R a.
                        let (r00, r01, r11) = (
                            2.0 * u.0 * u.0 - 1.0,
                            2.0 * u.0 * u.1,
                            2.0 * u.1 * u.1 - 1.0,
                        );
                        let va = work.at(a);
                        let t = (
                            va.0 - (r00 * va.0 + r01 * va.1),
                            va.1 - (r01 * va.0 + r11 * va.1),
                        );
                        let mut done = false;
                        for (tp, src) in [(q, p), (p, q)] {
                            let Some(roots) = work.target(tp, &referenced) else {
                                continue;
                            };
                            let (sx, sy) = work.point_map(src);
                            let fx = Affine::combine(&[(r00, &sx), (r01, &sy)], t.0);
                            let fy = Affine::combine(&[(r01, &sx), (r11, &sy)], t.1);
                            if let (Some(fx), Some(fy)) = (fx, fy)
                                && work.bind(tp, roots, fx, fy, &mut referenced)
                            {
                                done = true;
                                break;
                            }
                        }
                        done
                    }
                    None => false,
                }
            }
            _ => false,
        };
        if done {
            if let Some(e) = work.eliminated.get_mut(ci) {
                *e = true;
            }
            eliminated_count += 1;
        }
    }

    // The unknowns: own roots and slides, in key order.
    let mut col_of: Vec<Option<usize>> = vec![None; n];
    let mut z = Vec::new();
    for k in 0..n {
        let own = work.root_of(k) == k
            && touched.get(k).copied().unwrap_or(false)
            && matches!(work.roots.get(k), Some(RootMap::Own));
        let is_slide = slides.on.get(k).copied().unwrap_or(false);
        if own || is_slide {
            if let Some(e) = col_of.get_mut(k) {
                *e = Some(z.len());
            }
            z.push(if is_slide {
                slides.start.iter().find(|s| s.0 == k).map_or(0.0, |s| s.1)
            } else {
                // The root's start (its own value, as carried with a circle's centre).
                work.x.get(k).copied().unwrap_or(f64::NAN)
            });
        }
    }
    let mut maps = Vec::with_capacity(n);
    for v in 0..n {
        if work.fixed(v)
            || !touched.get(v).copied().unwrap_or(false)
            || matches!(work.roots.get(work.root_of(v)), Some(RootMap::Known(_)))
        {
            maps.push(VarMap::Const);
            continue;
        }
        let m = work.map_of(v);
        let mut out = Affine::constant(m.c);
        for &(k, w) in m.terms() {
            if let (Some(Some(c)), Some(slot)) = (col_of.get(k), out.terms.get_mut(out.len)) {
                *slot = (*c, w);
                out.len += 1;
            }
        }
        if out.len == 0 {
            // A coordinate a slide along an axis leaves fixed.
            if let Some(e) = work.x.get_mut(v) {
                *e = out.c;
            }
            maps.push(VarMap::Const);
        } else {
            maps.push(VarMap::Free(out));
        }
    }
    let mut x = work.x.clone();
    for (v, m) in maps.iter().enumerate() {
        if let (VarMap::Free(a), Some(e)) = (m, x.get_mut(v)) {
            *e = a.eval(&z);
        }
    }
    let active = cons
        .iter()
        .enumerate()
        .map(|(ci, c)| {
            if work.eliminated.get(ci).copied().unwrap_or(true) {
                return false;
            }
            let (vars, k) = c.vars();
            vars.iter()
                .take(k)
                .any(|v| matches!(maps.get(v.index()), Some(VarMap::Free(a)) if a.len > 0))
        })
        .collect();
    Reduction {
        x,
        maps,
        z,
        active,
        placed,
        eliminated: u32::try_from(eliminated_count).unwrap_or(u32::MAX),
        turned,
    }
}

/// The slides affine elimination made: `on[k]` when key `k` names one, and each slide's start.
struct Slides {
    on: Vec<bool>,
    start: Vec<(usize, f64)>,
}

impl Work<'_> {
    /// Binds `t` (roots `rx`, `ry`, free and unreferenced) to slide on the line through `a0`
    /// along the unit `u`: one unknown, keyed `rx`, the distance along the line from the foot
    /// of `t`'s start.
    fn slide_on(
        &mut self,
        t: PointVar,
        (rx, ry): (usize, usize),
        a0: P,
        u: P,
        referenced: &mut [bool],
        slides: &mut Slides,
    ) -> bool {
        let s = self.at(t);
        let foot = add(a0, scale(u, dot(sub(s, a0), u)));
        let mk = |c: f64, w: f64| {
            let mut m = Affine::constant(c);
            if w != 0.0 {
                m = Affine {
                    c,
                    ..Affine::column(rx, 0.0)
                };
                m.terms[0].1 = w;
            }
            m
        };
        let (mx, my) = (mk(foot.0, u.0), mk(foot.1, u.1));
        // `rx` is unreferenced and about to name the slide.
        if let Some(e) = self.roots.get_mut(rx) {
            *e = RootMap::Own;
        }
        let bound = self.bind_slide(t, (rx, ry), mx, my);
        if bound {
            if let Some(e) = referenced.get_mut(rx) {
                *e = true;
            }
            if let Some(e) = slides.on.get_mut(rx) {
                *e = true;
            }
            slides.start.push((rx, 0.0));
        }
        bound
    }

    /// The unit direction of the line `a -> b` that the reduction holds, for constraint `ci`:
    /// both ends known, or the ends held level (one `y` class, equal offsets) or plumb, with
    /// the free coordinates along the line read by no other remaining constraint, so the
    /// line's sense (the start's) cannot turn over while `ci` is out of the solve. `None`
    /// otherwise, or when the ends coincide.
    fn held_direction(&self, a: PointVar, b: PointVar, ci: usize) -> Option<P> {
        let d = sub(self.at(b), self.at(a));
        if self.known(a) && self.known(b) {
            return unit(d);
        }
        for (level, (va, vb), (wa, wb)) in [
            (true, (a.y, b.y), (a.x, b.x)),
            (false, (a.x, b.x), (a.y, b.y)),
        ] {
            let (va, vb) = (va.index(), vb.index());
            if self.root_of(va) != self.root_of(vb) || self.off_of(va) != self.off_of(vb) {
                continue;
            }
            let along = if level { d.0 } else { d.1 };
            if along == 0.0 || !along.is_finite() {
                return None;
            }
            for w in [wa.index(), wb.index()] {
                if !self.known_var(w) && self.read_elsewhere(self.root_of(w), ci) {
                    return None;
                }
            }
            let sense = along.signum();
            return Some(if level { (sense, 0.0) } else { (0.0, sense) });
        }
        None
    }

    /// Whether a remaining constraint other than `ci` reads root `r` (directly or through a
    /// binding).
    fn read_elsewhere(&self, r: usize, ci: usize) -> bool {
        self.system
            .constraints()
            .iter()
            .enumerate()
            .filter(|(cj, _)| *cj != ci && !self.eliminated.get(*cj).copied().unwrap_or(true))
            .any(|(_, c)| {
                let (vars, k) = c.vars();
                vars.iter()
                    .take(k)
                    .any(|v| self.root_of(v.index()) == r || self.map_of(v.index()).mentions(r))
            })
    }

    /// Binds a sliding point: its roots' maps name the slide's own key (`rx`), which `bind`
    /// would refuse as self-reference.
    fn bind_slide(
        &mut self,
        t: PointVar,
        (rx, ry): (usize, usize),
        mx: Affine,
        my: Affine,
    ) -> bool {
        let (ox, oy) = (self.off_of(t.x.index()), self.off_of(t.y.index()));
        for (r, m, o) in [(rx, mx, ox), (ry, my, oy)] {
            if let Some(e) = self.roots.get_mut(r) {
                *e = RootMap::Bound(Affine { c: m.c - o, ..m });
            }
        }
        true
    }
}
