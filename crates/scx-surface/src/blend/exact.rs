// Written for solidcorex. Apache-2.0.
//! The exact rounds (research 80 row BL4): which blends are an analytic surface, decided from
//! the definition before anything is built.
//!
//! A ball of radius `r` touching two supports has its centre where the supports' offsets by
//! `s_i r` meet. Where both supports are invariant along a common line or about a common
//! axis, that meeting is a 2-D problem, and the round is the 2-D answer swept:
//!
//! - **The line class.** Two non-parallel planes, a plane and a cylinder whose axis is
//!   parallel to it, or two cylinders with parallel axes: each support's section square to
//!   the line is a line or a circle, the centre is a point of that section, and the round is
//!   swept along the line. A circular section gives a [`Cylinder`] of radius `r` about the
//!   centre's line; a chord gives the [`Plane`] through the feet's lines.
//! - **The circle class.** Supports of revolution about one axis (a plane square to it, a
//!   cylinder, cone or torus on it, a sphere centred on it): each one's meridian, in the
//!   half-plane of `(rho, h)` (distance from the axis, height along it), is a line or a
//!   circle, and the round is the meridian answer revolved. A circular section gives a
//!   [`Torus`] (a horn torus where the centre's distance from the axis is `r`) or, with the
//!   centre on the axis, a [`Sphere`]; a chord gives the [`Plane`], [`Cylinder`] or [`Cone`]
//!   the chord between the feet sweeps.
//! - **A ball that does not move.** A cylinder of radius `r` with the ball inside offsets to
//!   its axis; where that axis meets the other support's offset at one point (an oblique
//!   plane, or another such axis), the ball's centre is fixed and a circular round is the
//!   [`Sphere`] about it. The plane square to the axis is the circle class's centre on the
//!   axis (the corner of three planes, rounded edge then corner).
//!
//! - **A rolling ball whose radius grows linearly between two planes** (research 80 row
//!   `BL56c`). A [`super::Law`] of [`super::LawRound::RollingBall`] whose values lie on a
//!   line, between two planes along their line: the ball's centre `c` runs along a line at
//!   the rate `c'` and its radius at the rate `r'`, and the envelope of the balls is the
//!   [`Cone`] about the centres' line through each ball's characteristic circle, centred at
//!   `c - (r r' / |c'|^2) c'` with radius `r cos φ` (`sin φ = r' / |c'|`), its half-angle
//!   `φ` ([`law_cone`]). Its rails are the cone's rulings where the planes touch it.
//!
//! Every other blend is `None`: a Gⁿ or conic section, a chord width or a cross-section
//! round where the radius varies along the round, a NURBS or procedural support, and the
//! classes a ball sweeps that are not one of these kinds (the pin's rational and nodal
//! classes, a spindle torus).
//!
//! The decision reads each support at its rail's point at one spine parameter (the domain's
//! middle), which seeds which of the meeting points is the centre, as the rails seed the
//! station. Sizes and directions are compared to rounding (`ROUNDING` of the scale, or of
//! one): a blend is classed when its data says it is one, not when it is near one.
//!
//! The round's orientation continues support `0`'s: its normal agrees with support `0`'s at
//! the foot, so it points away from the ball's centre exactly when the ball is on the back of
//! support `0` ([`Side::Back`]).

use scx_num::domain::ParamDomain;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use scx_curve::Curve;

use super::{Blend, Law, LawRound, Measure, Section, Side, Size, Support};
use crate::{Cone, Cylinder, Plane, Sphere, Surface, Torus};

/// How close to zero, relative to the problem's scale (lengths) or to one (directions), a
/// difference is taken as rounding: `1e-12`, some four thousand roundings of a unit.
const ROUNDING: f64 = 1e-12;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// An exact round (module docs): the analytic surface a blend is, decided from its
/// definition ([`Blend::exact`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ExactRound {
    /// A chord across the line class's wedge, or swept about an axis at one height.
    Plane(Plane),
    /// A circular round along a line, or a chord swept about an axis at one distance.
    Cylinder(Cylinder),
    /// A chord swept about an axis, its feet at different distances and heights.
    Cone(Cone),
    /// A circular round whose ball's centre does not move, or sweeps a circle of radius zero.
    Sphere(Sphere),
    /// A circular round about an axis.
    Torus(Torus),
}

impl ExactRound {
    /// The round as a surface.
    #[must_use]
    pub fn surface(&self) -> Surface {
        match *self {
            Self::Plane(s) => Surface::Plane(s),
            Self::Cylinder(s) => Surface::Cylinder(s),
            Self::Cone(s) => Surface::Cone(s),
            Self::Sphere(s) => Surface::Sphere(s),
            Self::Torus(s) => Surface::Torus(s),
        }
    }
}

impl Blend {
    /// The analytic surface this blend is, or `None` where it is no such surface (module
    /// docs): the decision on the definition that replaces the pin's try-then-check
    /// (`c3_try_analytic`) and its exact-class flag. A function of the definition alone.
    #[must_use]
    pub fn exact(&self) -> Option<ExactRound> {
        match self.section {
            Section::Circle | Section::Chord => {}
            _ => return None,
        }
        if let Size::Law(law) = self.size
            && law.round() == LawRound::RollingBall
            && law.varies()
        {
            return law_cone(&self.supports, &self.spine, &law, self.section);
        }
        let a = analyse(self)?;
        match (a.class, self.section) {
            (Class::Line(m), Section::Circle) => line_round(&m, &a),
            (Class::Line(m), _) => line_chord(&m, &a),
            (Class::Circle(m), Section::Circle) => circle_round(&m, &a),
            (Class::Circle(m), _) => circle_chord(&m, &a),
            (Class::Fixed(c), Section::Circle) => sphere(c, a.radius, a.sides[0]),
            (Class::Fixed(_), _) => None,
        }
    }
}

// ---------------------------------------------------------------- the 2-D problem

/// A support's section: a line through `p` with the support's normal `n`, or a circle about
/// `c` of radius `radius` whose support's normal points away from `c` for `away = 1`.
#[derive(Debug, Clone, Copy)]
pub(super) enum Trace {
    Line { p: Point2, n: Vec2 },
    Circle { c: Point2, radius: f64, away: f64 },
}

impl Trace {
    /// The section of the support's offset by `by` along its normal, `None` where a circle's
    /// radius reaches zero (to `tol`) or below.
    fn offset(self, by: f64, tol: f64) -> Option<Self> {
        match self {
            Self::Line { p, n } => Some(Self::Line { p: p + n * by, n }),
            Self::Circle { c, radius, away } => {
                let radius = radius + away * by;
                (radius > tol).then_some(Self::Circle { c, radius, away })
            }
        }
    }

    /// The foot of the ball centred at `x` on this section, along its normal.
    fn foot(self, x: Point2) -> Option<Point2> {
        match self {
            Self::Line { p, n } => Some(x - n * n.dot(x - p)),
            Self::Circle { c, radius, .. } => {
                let u = (x - c).normalized()?;
                Some(c + *u * radius)
            }
        }
    }
}

/// `(x, y)` turned a quarter counter-clockwise.
fn perp(v: Vec2) -> Vec2 {
    Vec2::new(-v.y, v.x)
}

/// The points where two offset sections meet (up to two), to `tol`.
fn meet(a: Trace, b: Trace, tol: f64) -> Vec<Point2> {
    match (a, b) {
        (Trace::Line { p, n }, Trace::Line { p: q, n: m }) => {
            let det = n.x * m.y - n.y * m.x;
            if det.abs() <= ROUNDING {
                return Vec::new();
            }
            let (c0, c1) = (n.dot(p.to_vec()), m.dot(q.to_vec()));
            vec![Point2::new(
                (c0 * m.y - c1 * n.y) / det,
                (n.x * c1 - m.x * c0) / det,
            )]
        }
        (Trace::Line { p, n }, Trace::Circle { c, radius, .. })
        | (Trace::Circle { c, radius, .. }, Trace::Line { p, n }) => {
            let off = n.dot(p - c);
            let h2 = radius * radius - off * off;
            if h2 < -2.0 * tol * radius {
                return Vec::new();
            }
            let base = c + n * off;
            let h = h2.max(0.0).sqrt();
            let t = perp(n);
            vec![base + t * h, base - t * h]
        }
        (
            Trace::Circle {
                c: c0, radius: r0, ..
            },
            Trace::Circle {
                c: c1, radius: r1, ..
            },
        ) => {
            let d = (c1 - c0).length();
            if d <= tol {
                return Vec::new();
            }
            let u = (c1 - c0) / d;
            let a = (d * d + r0 * r0 - r1 * r1) / (2.0 * d);
            let h2 = r0 * r0 - a * a;
            if h2 < -2.0 * tol * r0 {
                return Vec::new();
            }
            let h = h2.max(0.0).sqrt();
            let base = c0 + u * a;
            vec![base + perp(u) * h, base - perp(u) * h]
        }
    }
}

// ---------------------------------------------------------------- classes

/// The plane square to the line class's direction, through `o`, with axes `x`, `y`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Section2 {
    o: Point3,
    x: Vec3,
    y: Vec3,
    e: Vec3,
}

impl Section2 {
    fn new(o: Point3, e: Vec3) -> Option<Self> {
        let f = frame(o, e)?;
        Some(Self {
            o,
            x: *f.x(),
            y: *f.y(),
            e: *f.z(),
        })
    }

    fn to2(&self, p: Point3) -> Point2 {
        let d = p - self.o;
        Point2::new(d.dot(self.x), d.dot(self.y))
    }

    fn dir2(&self, v: Vec3) -> Vec2 {
        Vec2::new(v.dot(self.x), v.dot(self.y))
    }

    fn to3(&self, q: Point2) -> Point3 {
        self.o + self.x * q.x + self.y * q.y
    }

    fn dir3(&self, v: Vec2) -> Vec3 {
        self.x * v.x + self.y * v.y
    }
}

/// The circle class's axis through `o` along the unit `a`; a point's meridian coordinates
/// are `(rho, h)`.
#[derive(Debug, Clone, Copy)]
pub(super) struct Meridian {
    o: Point3,
    a: Vec3,
}

impl Meridian {
    fn to2(&self, p: Point3) -> Point2 {
        let d = p - self.o;
        let h = d.dot(self.a);
        Point2::new((d - self.a * h).length(), h)
    }

    /// The meridian components of the direction `v` at `p`.
    fn dir2(&self, p: Point3, v: Vec3) -> Vec2 {
        let d = p - self.o;
        let radial = d - self.a * d.dot(self.a);
        let along = v.dot(self.a);
        match radial.normalized() {
            Some(u) => Vec2::new(v.dot(*u), along),
            // On the axis the radial direction is any square to it: the part of `v` square
            // to the axis, which the line-type supports there do not have.
            None => Vec2::new((v - self.a * along).length(), along),
        }
    }

    fn at(&self, h: f64) -> Point3 {
        self.o + self.a * h
    }
}

#[derive(Debug, Clone, Copy)]
pub(super) enum Class {
    Line(Section2),
    Circle(Meridian),
    /// The ball's centre, fixed.
    Fixed(Point3),
}

/// A blend reduced to its class: the sections of its two supports, their sides, the radius
/// and the centre (in the class's 2-D coordinates; the origin for [`Class::Fixed`]).
#[derive(Debug, Clone, Copy)]
pub(super) struct Analysis {
    pub(super) class: Class,
    pub(super) traces: [Trace; 2],
    pub(super) sides: [Side; 2],
    pub(super) radius: f64,
    pub(super) centre: Point2,
    pub(super) tol: f64,
}

impl Analysis {
    /// The feet, in the class's coordinates.
    fn feet(&self) -> Option<[Point2; 2]> {
        let [a, b] = self.traces;
        Some([a.foot(self.centre)?, b.foot(self.centre)?])
    }

    /// The apex where both sections are lines (a wedge, where the round's sizes scale with
    /// its distance from the apex), else `None`.
    pub(super) fn wedge(&self) -> Option<Point2> {
        let [a @ Trace::Line { .. }, b @ Trace::Line { .. }] = self.traces else {
            return None;
        };
        meet(a, b, self.tol).first().copied()
    }

    /// The chord's line: a point on it and its normal, oriented as the round's (module docs),
    /// `None` where the feet coincide or the centre lies on the chord.
    pub(super) fn chord(&self) -> Option<(Point2, Vec2)> {
        let [f0, f1] = self.feet()?;
        let along = (f1 - f0).normalized()?;
        let mut n = perp(*along);
        let off = n.dot(f0 - self.centre);
        if off.abs() <= self.tol {
            return None;
        }
        // Away from the centre for a ball behind support 0, towards it otherwise.
        if (off > 0.0) != (self.sides[0] == Side::Back) {
            n = -n;
        }
        Some((f0.midpoint(f1), n))
    }
}

/// The geometry of an analytic support that a class reads.
#[derive(Debug, Clone, Copy)]
enum Kind {
    Plane {
        n: Vec3,
    },
    /// Of revolution about the line through `o` along the unit `a`.
    Axial {
        o: Point3,
        a: Vec3,
        shape: Axial,
    },
    Sphere {
        c: Point3,
        radius: f64,
        away: f64,
    },
}

#[derive(Debug, Clone, Copy)]
enum Axial {
    Cylinder { radius: f64, away: f64 },
    Cone,
    Torus { major: f64, minor: f64, away: f64 },
}

/// A support read at its rail's point: the kind, the point, the normal there and the side.
#[derive(Debug, Clone, Copy)]
struct Read {
    kind: Kind,
    p: Point3,
    n: Vec3,
    side: f64,
    size: f64,
}

fn kind(s: &Surface) -> Option<(Kind, f64)> {
    Some(match s {
        Surface::Plane(k) => (Kind::Plane { n: *k.frame().z() }, 0.0),
        Surface::Cylinder(k) => {
            let r = k.radius().mm();
            (
                Kind::Axial {
                    o: k.frame().origin(),
                    a: *k.frame().z(),
                    shape: Axial::Cylinder {
                        radius: r,
                        away: k.sense().sign(),
                    },
                },
                r,
            )
        }
        Surface::Cone(k) => (
            Kind::Axial {
                o: k.frame().origin(),
                a: *k.frame().z(),
                shape: Axial::Cone,
            },
            k.radius().mm(),
        ),
        Surface::Sphere(k) => {
            let r = k.radius().mm();
            (
                Kind::Sphere {
                    c: k.frame().origin(),
                    radius: r,
                    away: k.sense().sign(),
                },
                r,
            )
        }
        Surface::Torus(k) => {
            let (major, minor) = (k.major().mm(), k.minor().mm());
            (
                Kind::Axial {
                    o: k.frame().origin(),
                    a: *k.frame().z(),
                    shape: Axial::Torus {
                        major,
                        minor,
                        away: k.sense().sign(),
                    },
                },
                major + minor,
            )
        }
        Surface::Nurbs(_) | Surface::Procedural(_) => return None,
    })
}

/// The spine parameter the supports are read at: the domain's middle, or its one end.
fn seed_param(blend: &Blend) -> f64 {
    spine_seed(&blend.spine)
}

fn spine_seed(spine: &Curve) -> f64 {
    match spine.domain() {
        ParamDomain::Periodic { period, base, .. } => base + period / 2.0,
        ParamDomain::Bounded(e) => e.mid(),
        ParamDomain::AtLeast { from, .. } => from,
        ParamDomain::AtMost { to, .. } => to,
        ParamDomain::Unbounded => 0.0,
    }
}

fn read(support: &Support, t: f64) -> Option<Read> {
    let (kind, size) = kind(support.surface())?;
    let uv = support.rail().point(t);
    let p = support.surface().point(uv);
    let n = Vec3::from(support.surface().normal(uv, ABOVE)?);
    Some(Read {
        kind,
        p,
        n,
        side: support.side().sign(),
        size,
    })
}

fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= ROUNDING
}

/// The distance of `p` from the line through `o` along the unit `a`.
fn off_line(p: Point3, o: Point3, a: Vec3) -> f64 {
    let d = p - o;
    (d - a * d.dot(a)).length()
}

/// The blend's class, the supports' sections and the centre (module docs), or `None`.
pub(super) fn analyse(blend: &Blend) -> Option<Analysis> {
    let t = seed_param(blend);
    let [s0, s1] = &blend.supports;
    let reads = [read(s0, t)?, read(s1, t)?];
    let [r0, r1] = reads;
    let scale = [r0.p, r1.p]
        .iter()
        .map(|p| p.max_dimension())
        .fold(blend.size.length().mm() + r0.size + r1.size, f64::max);
    let tol = ROUNDING * scale;
    let sides = [s0.side(), s1.side()];

    if let Some((class, traces)) = line_class(&reads, tol)
        .map(|(m, tr)| (Class::Line(m), tr))
        .or_else(|| circle_class(&reads, tol).map(|(m, tr)| (Class::Circle(m), tr)))
    {
        let radii = radii(blend.size, traces, sides)?;
        let [radius, _] = radii;
        let seed = seed_centre(&reads, radii);
        let seed = match class {
            Class::Line(m) => m.to2(seed),
            Class::Circle(m) => m.to2(seed),
            Class::Fixed(_) => return None,
        };
        let [a, b] = traces;
        let centre = meet(
            a.offset(r0.side * radii[0], tol)?,
            b.offset(r1.side * radii[1], tol)?,
            tol,
        )
        .into_iter()
        .min_by(|p, q| p.distance(seed).total_cmp(&q.distance(seed)))?;
        if matches!(class, Class::Circle(_)) && centre.x < -tol {
            return None;
        }
        return Some(Analysis {
            class,
            traces,
            sides,
            radius,
            centre,
            tol,
        });
    }
    let Size::Constant(r) = blend.size else {
        return None;
    };
    let radius = r.mm();
    let c = fixed_centre(&reads, radius, tol)?;
    // The traces are not read for a fixed ball; its round is the sphere alone.
    let none = Trace::Line {
        p: Point2::ORIGIN,
        n: Vec2::new(0.0, 1.0),
    };
    Some(Analysis {
        class: Class::Fixed(c),
        traces: [none, none],
        sides,
        radius,
        centre: Point2::ORIGIN,
        tol,
    })
}

/// How far the centre stands off each support: the constant radius twice, a chord width's
/// where both sections are lines (`w / |m_0 - m_1|`, the same at every station), or the
/// two offsets; `None` for a law.
fn radii(size: Size, traces: [Trace; 2], sides: [Side; 2]) -> Option<[f64; 2]> {
    match size {
        Size::Constant(r) => Some([r.mm(); 2]),
        Size::Offsets([a, b]) => Some([a.mm(), b.mm()]),
        // a law's round is no analytic surface: the net's; held setbacks are asked only
        // where the wedge varies (research 80 BL17c), where no class holds
        Size::Law(_) | Size::Setbacks(_) => None,
        Size::ChordWidth(w) => {
            let [Trace::Line { n, .. }, Trace::Line { n: m, .. }] = traces else {
                return None;
            };
            let [s0, s1] = sides;
            let gap = (n * s0.sign() - m * s1.sign()).length();
            (gap > ROUNDING).then(|| [w.mm() / gap; 2])
        }
    }
}

/// The mean of the supports' points moved `r` towards the ball: near the centre the rails
/// seed.
fn seed_centre(reads: &[Read; 2], r: [f64; 2]) -> Point3 {
    let [a, b] = reads;
    let pa = a.p + a.n * (a.side * r[0]);
    let pb = b.p + b.n * (b.side * r[1]);
    pa + (pb - pa) * 0.5
}

fn line_class(reads: &[Read; 2], tol: f64) -> Option<(Section2, [Trace; 2])> {
    let [a, b] = reads;
    let e = match (a.kind, b.kind) {
        (Kind::Plane { n }, Kind::Plane { n: m }) => {
            let e = n.cross(m);
            if e.length() <= ROUNDING {
                return None;
            }
            e
        }
        (Kind::Plane { n }, Kind::Axial { a: ax, shape, .. })
        | (Kind::Axial { a: ax, shape, .. }, Kind::Plane { n }) => {
            if !matches!(shape, Axial::Cylinder { .. }) || n.dot(ax).abs() > ROUNDING {
                return None;
            }
            ax
        }
        (
            Kind::Axial {
                o,
                a: ax,
                shape: Axial::Cylinder { .. },
            },
            Kind::Axial {
                o: o1,
                a: ax1,
                shape: Axial::Cylinder { .. },
            },
        ) => {
            if !parallel(ax, ax1) || off_line(o1, o, ax) <= tol {
                return None;
            }
            ax
        }
        _ => return None,
    };
    let m = Section2::new(a.p, e)?;
    let trace = |r: &Read| -> Option<Trace> {
        Some(match r.kind {
            Kind::Plane { .. } => Trace::Line {
                p: m.to2(r.p),
                n: *m.dir2(r.n).normalized()?,
            },
            Kind::Axial {
                o,
                shape: Axial::Cylinder { radius, away },
                ..
            } => Trace::Circle {
                c: m.to2(o),
                radius,
                away,
            },
            _ => return None,
        })
    };
    Some((m, [trace(a)?, trace(b)?]))
}

fn circle_class(reads: &[Read; 2], tol: f64) -> Option<(Meridian, [Trace; 2])> {
    let [a, b] = reads;
    let axis = |r: &Read| match r.kind {
        Kind::Axial { o, a, .. } => Some((o, a)),
        _ => None,
    };
    let (o, ax) = match (axis(a), axis(b), a.kind, b.kind) {
        (Some(l), _, _, _) | (None, Some(l), _, _) => l,
        (None, None, Kind::Plane { n }, Kind::Sphere { c, .. })
        | (None, None, Kind::Sphere { c, .. }, Kind::Plane { n }) => (c, n),
        (None, None, Kind::Sphere { c, .. }, Kind::Sphere { c: c1, .. }) => {
            let (d, u) = (c1 - c).length_and_unit()?;
            if d <= tol {
                return None;
            }
            (c, *u)
        }
        _ => return None,
    };
    let m = Meridian { o, a: ax };
    let on_axis = |r: &Read| match r.kind {
        Kind::Plane { n } => parallel(n, ax),
        Kind::Sphere { c, .. } => off_line(c, o, ax) <= tol,
        Kind::Axial { o: o1, a: a1, .. } => parallel(a1, ax) && off_line(o1, o, ax) <= tol,
    };
    if !(on_axis(a) && on_axis(b)) {
        return None;
    }
    let trace = |r: &Read| -> Option<Trace> {
        Some(match r.kind {
            Kind::Sphere { c, radius, away } => Trace::Circle {
                c: m.to2(c),
                radius,
                away,
            },
            Kind::Axial {
                o: o1,
                shape: Axial::Torus { major, minor, away },
                ..
            } => Trace::Circle {
                c: Point2::new(major, (o1 - o).dot(ax)),
                radius: minor,
                away,
            },
            // A plane, cylinder or cone: its meridian is the tangent line at the point.
            _ => Trace::Line {
                p: m.to2(r.p),
                n: *m.dir2(r.p, r.n).normalized()?,
            },
        })
    };
    Some((m, [trace(a)?, trace(b)?]))
}

/// The fixed centre of a ball inside a cylinder of its own radius, where the cylinder's axis
/// meets the other support's offset at one point.
fn fixed_centre(reads: &[Read; 2], r: f64, tol: f64) -> Option<Point3> {
    let collapsed = |x: &Read| match x.kind {
        Kind::Axial {
            o,
            a,
            shape: Axial::Cylinder { radius, away },
        } if (radius + away * x.side * r).abs() <= tol => Some((o, a)),
        _ => None,
    };
    let [a, b] = reads;
    match (collapsed(a), collapsed(b)) {
        (Some((o, ax)), Some((o1, ax1))) => {
            // The axes' common point: the closest points of two lines that meet.
            let w = ax.cross(ax1);
            let ww = w.dot(w);
            if ww <= ROUNDING * ROUNDING {
                return None;
            }
            let d = o1 - o;
            let s = d.cross(ax1).dot(w) / ww;
            let q = d.cross(ax).dot(w) / ww;
            let (p, p1) = (o + ax * s, o1 + ax1 * q);
            (p.distance(p1) <= tol).then(|| p + (p1 - p) * 0.5)
        }
        (Some((o, ax)), None) | (None, Some((o, ax))) => {
            let other = if collapsed(a).is_some() { b } else { a };
            let Kind::Plane { n } = other.kind else {
                return None;
            };
            let along = n.dot(ax);
            if along.abs() <= ROUNDING {
                return None;
            }
            // The offset plane: points x with n . (x - p) = side r.
            let s = (n.dot(other.p - o) + other.side * r) / along;
            Some(o + ax * s)
        }
        (None, None) => None,
    }
}

// ---------------------------------------------------------------- the rounds

/// The sense whose normal points away from the ball's centre for a ball behind support 0.
fn round_sense(side0: Side) -> Sense {
    match side0 {
        Side::Back => Sense::Forward,
        Side::Front => Sense::Reversed,
    }
}

/// A frame at `o` with z along `z`, its x axis the world axis least along `z` made square.
fn frame(o: Point3, z: Vec3) -> Option<Frame> {
    let (x, y, w) = (z.x.abs(), z.y.abs(), z.z.abs());
    let hint = if x <= y && x <= w {
        Vec3::new(1.0, 0.0, 0.0)
    } else if y <= w {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    Frame::new(o, z, hint)
}

fn sphere(c: Point3, r: f64, side0: Side) -> Option<ExactRound> {
    Sphere::new(
        frame(c, Vec3::new(0.0, 0.0, 1.0))?,
        Length::from_mm(r),
        round_sense(side0),
    )
    .ok()
    .map(ExactRound::Sphere)
}

fn line_round(m: &Section2, a: &Analysis) -> Option<ExactRound> {
    let f = frame(m.to3(a.centre), m.e)?;
    Cylinder::new(f, Length::from_mm(a.radius), round_sense(a.sides[0]))
        .ok()
        .map(ExactRound::Cylinder)
}

fn line_chord(m: &Section2, a: &Analysis) -> Option<ExactRound> {
    let (p, n) = a.chord()?;
    let f = Frame::new(m.to3(p), m.dir3(n), m.e)?;
    Some(ExactRound::Plane(Plane::new(f)))
}

fn circle_round(m: &Meridian, a: &Analysis) -> Option<ExactRound> {
    let Point2 { x: rho, y: h } = a.centre;
    let (r, tol) = (a.radius, a.tol);
    if rho.abs() <= tol {
        return sphere(m.at(h), r, a.sides[0]);
    }
    let f = frame(m.at(h), m.a)?;
    let sense = round_sense(a.sides[0]);
    let torus = if (rho - r).abs() <= tol {
        Torus::horn(f, Length::from_mm(r), sense)
    } else if rho > r {
        Torus::new(f, Length::from_mm(rho), Length::from_mm(r), sense)
    } else {
        // A spindle torus: no kind here.
        return None;
    };
    torus.ok().map(ExactRound::Torus)
}

fn circle_chord(m: &Meridian, a: &Analysis) -> Option<ExactRound> {
    let [f0, f1] = a.feet()?;
    let (_, n) = a.chord()?;
    let tol = a.tol;
    if (f1.y - f0.y).abs() <= tol {
        // Swept at one height: the plane square to the axis there.
        let z = if n.y > 0.0 { m.a } else { -m.a };
        return Some(ExactRound::Plane(Plane::new(frame(m.at(f0.y), z)?)));
    }
    if (f1.x - f0.x).abs() <= tol {
        let sense = if n.x > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        return Cylinder::new(frame(m.o, m.a)?, Length::from_mm(f0.x), sense)
            .ok()
            .map(ExactRound::Cylinder);
    }
    // The cone through the foot further from the axis, its radius growing by `k` per unit
    // of height; its forward normal is along `(1, -k)` in the meridian.
    let (p, q) = if f0.x >= f1.x { (f0, f1) } else { (f1, f0) };
    let k = (q.x - p.x) / (q.y - p.y);
    let half = fmath::atan(k);
    let (half, sense) = if n.dot(Vec2::new(1.0, -k)) > 0.0 {
        (half, Sense::Forward)
    } else {
        (-half, Sense::Reversed)
    };
    Cone::new(frame(m.at(p.y), m.a)?, Length::from_mm(p.x), half, sense)
        .ok()
        .map(ExactRound::Cone)
}

// ---------------------------------------------------------------- a rolling ball's law

/// The rolling-ball round of a varying radius law where it is an analytic surface (module
/// docs, research 80 row `BL56c`): the [`Cone`] through the balls' characteristic circles,
/// for a [`Section::Circle`] between two planes along a [`Curve::Line`] spine on their line,
/// of a [`Measure::Radius`] law of [`LawRound::RollingBall`] whose Bernstein values lie on a
/// line. `None` for any other such blend, and where the centres stand still or the radius
/// grows as fast as they move (`|r'| >= |c'|`, no envelope).
///
/// The pin's law round (`NetForm::station_rows`) moves the arc's centre from `m` to
/// `m + k m'` with `k = (rho_1 - m)·m' / m'·m'`; on a straight spine between planes `m` is
/// affine in the spine parameter, so every station's circle lies on one cone, built here
/// from two stations (the seed and one unit on; for a law zero at an end, two inside its
/// run, as the seed may be where there is no ball).
pub(super) fn law_cone(
    supports: &[Support; 2],
    spine: &Curve,
    law: &Law,
    section: Section,
) -> Option<ExactRound> {
    if section != Section::Circle
        || law.measure() != Measure::Radius
        || law.round() != LawRound::RollingBall
        || !linear(law.values())
    {
        return None;
    }
    let Curve::Line(line) = spine else {
        return None;
    };
    let t0 = spine_seed(spine);
    let [s0, s1] = supports;
    let [a, b] = [read(s0, t0)?, read(s1, t0)?];
    let (Kind::Plane { n: n0 }, Kind::Plane { n: n1 }) = (a.kind, b.kind) else {
        return None;
    };
    let dir = line.direction();
    let (Some(e), Some(along)) = (dir.normalized(), n0.cross(n1).normalized()) else {
        return None;
    };
    if !parallel(e.as_vec(), along.as_vec()) {
        return None;
    }
    // the centre in the station plane at `t`: each plane's offset by its side times `r`
    let det = n0.dot(n1.cross(dir));
    let centre = |t: f64| -> Option<(Point3, f64)> {
        let r = law.at(t);
        let q = line.point(t);
        let d0 = n0.dot(a.p - q) + a.side * r;
        let d1 = n1.dot(b.p - q) + b.side * r;
        let y = (n1.cross(dir) * d0 + dir.cross(n0) * d1) * (1.0 / det);
        (det != 0.0 && y.is_finite() && r > 0.0).then(|| (q + y, r))
    };
    // a law that runs to zero at an end is above zero from its middle to its other end
    let [ta, tb] = if law.zero_end() {
        let (mid, width) = (law.origin() + 0.5 / law.scale(), 0.25 / law.scale().abs());
        [mid - width, mid + width]
    } else {
        [t0, t0 + 1.0]
    };
    let (c0, r0) = centre(ta)?;
    let (c1, r1) = centre(tb)?;
    let dc = c1 - c0;
    let w = dc.length();
    let sin = (r1 - r0) / w;
    if !(w > 0.0 && sin != 0.0 && sin.abs() < 1.0) {
        return None;
    }
    let cos = ((1.0 - sin) * (1.0 + sin)).sqrt();
    let o = c0 - dc * (r0 * (r1 - r0) / (w * w));
    let z = dc * (1.0 / w);
    // the seam (`u = 0`) opposite the feet, so a rail (a ruling) is never on it: each
    // foot is `-side n` from its centre
    let away = n0 * a.side + n1 * b.side;
    // `Reversed` runs `v` down the frame's z, so the frame takes `z` times the sense to keep
    // the radius growing along `dc`
    let sense = round_sense(s0.side());
    Cone::new(
        Frame::new(o, z * sense.sign(), away)?,
        Length::from_mm(r0 * cos),
        fmath::asin(sin),
        sense,
    )
    .ok()
    .map(ExactRound::Cone)
}

/// Whether Bernstein values lie on a line: the polynomial is of degree one at most. A
/// varying rolling-ball law off a line has no closed form ([`super::BlendError::RollingBallLaw`]).
#[must_use]
pub fn linear(values: &[f64]) -> bool {
    let (Some(&first), Some(&last)) = (values.first(), values.last()) else {
        return false;
    };
    let n = values.len().saturating_sub(1).max(1) as f64;
    let scale = values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    values.iter().enumerate().all(|(i, &v)| {
        let on = first + (last - first) * (i as f64 / n);
        (v - on).abs() <= ROUNDING * scale
    })
}
