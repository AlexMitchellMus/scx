// Written for solidcorex. Apache-2.0.
//! The inward sharp shell of a body read as a union of terms of its faces' sides
//! (research 80 `OF15`): where the face-by-face offset changes topology on a body with a
//! concave edge, so it is not the intersection of its sides (`regions`), not revolved and not
//! a prism.
//!
//! Each face's surface bounds a side `L_f` on its material side: a plane's half-space, the
//! inside or outside of a cylinder, cone or sphere. At a convex edge the body is locally
//! `L_f ∩ L_g`; at a concave one `L_f ∪ L_g`. So the body is read as the union of the terms
//! `T_D = ∩ L_f (f ∉ D)`, one per way `D` of dropping one side of every concave edge
//! (Shapiro and Vossler's construction of a body as a Boolean of its faces' half-spaces,
//! restricted to the faces' own sides: no separating half-space is added).
//!
//! **Certificate.** A term is kept only when the Boolean proves it inside the body
//! (`T − body` empty), and the reading only when the kept terms cover it (`body − ∪ T`
//! empty). Then `body = ∪ T` exactly, each side read once per term. Both are topological
//! (the result has no face), not comparisons of volume. Points of the body's own boundary
//! are tried first ([`Samples`]): they only drop a term or give up the reading, where the
//! Boolean would leave a remainder.
//!
//! **Cavity.** The sharp inward offset by the wall is the same union with every closed
//! face's side moved by the wall into the material: a moved side meets its neighbours by
//! extension (∩ at a convex edge, ∪ at a concave one), and a face whose moved side no
//! longer reaches the body's moved boundary drops out (a step face that vanishes). An open
//! face's side that holds the whole body (in no concave edge, so in every term) is dropped
//! from the cavity (a plane, with a sphere or ring torus in the body, is moved out instead),
//! so the cavity runs out through it; an open plane that meets another side in a concave
//! edge is kept un-moved in the terms that hold it so its term's cavity opens cleanly through
//! it without crossing into another term's wall. The shell is the body less the cavity.
//!
//! A body that needs a side no face lies on (a cylinder face that is half a turn, its ends
//! tangent to planes) fails the certificate, and the caller keeps its refusal: never a
//! wrong body. Every side is a plane, cylinder, cone, sphere or ring torus; at most
//! [`MAX_CONCAVE`] concave edge pairs (so at most 16 terms). A Boolean failure in the reading or
//! the shell's cavity gives `None` (the stop and the budget are passed on); after a proved
//! reading, [`inset`]'s failures are errors.
//!
//! **More terms.** A shell every other route refused is read once more ([`by_more_terms`],
//! [`Reach::More`]): with more concave pairs, whose terms are then those of the at most
//! [`MAX_TERMS`] minimal vertex covers, and with open planes in concave pairs. No other caller
//! reads so far, so what they build does not depend on it. Its cavity needs a proof of its own
//! ([`meets_alike`]): terms that cover the body may, moved, leave a part of the cavity out, where
//! two of them overlap by less than the wall or where the larger term they stand for holds both
//! sides of a concave pair, and an open side that stays beside a closed one that moves may change
//! which of them a term ends in.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_boolean::{BooleanError, BooleanOp, NoItems};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, Face, FaceId, Fin, Origin, VertexId};
use scx_make::{MakeError, block, cone, cylinder, sphere, torus};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetDefect, OffsetError};
use crate::join::Offset;
use crate::regions::{outward, transplant};
use crate::shell::{Outer, Shelled, solid_boolean as boolean};

/// The angle below which two faces are tangent (no convexity).
const SMOOTH: f64 = 1e-4;

/// The most concave side pairs of which every choice is a term (`2^4` terms at most).
const MAX_CONCAVE: usize = 4;

/// The most minimal vertex covers (terms) enumerated for more concave side pairs than that.
const MAX_TERMS: usize = 16;

/// How far [`read`] goes (module docs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Reach {
    /// At most [`MAX_CONCAVE`] concave pairs, no open side in one.
    Few,
    /// Only a body past that: more pairs, or open planes in them.
    More,
}

/// The sides each term drops: one of every concave pair, chosen in every way.
///
/// Not only the least such sets: a set that drops more leaves a larger term, and a body may need
/// it. In a U section the floor's side alone leaves the overlap of the two arms' sides, which is
/// empty; the floor's and one arm's leave the other arm.
fn choices(pairs: &[(usize, usize)]) -> BTreeSet<BTreeSet<usize>> {
    (0..1_u32 << pairs.len())
        .map(|mask| {
            pairs
                .iter()
                .enumerate()
                .map(|(i, &(a, b))| if mask >> i & 1 == 1 { b } else { a })
                .collect()
        })
        .collect()
}

/// A look at the stop, and `units` of the budget.
pub(crate) fn pay(budget: &mut Budget, stop: &Stop, units: usize) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    let units = u64::try_from(units).unwrap_or(u64::MAX);
    budget.charge(units).map_err(|_| OffsetError::Exhausted)
}

/// All minimal vertex covers of `pairs` (each a set of sides whose removal leaves no concave
/// pair), or `None` where there are more than `limit`.
///
/// What a cover leaves is a largest set of sides no two of which are a pair. From any such set `S`
/// every other, `T`, is reached: with a side of `T` that `S` lacks put in, its partners taken out
/// and the rest filled up, more of `T` is held than before. So the answer, `None` too, is the
/// pairs' own, whatever the order of the faces, and at most `limit` sets are tried for each side.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
fn covers(
    pairs: &[(usize, usize)],
    limit: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<BTreeSet<usize>>>, OffsetError> {
    pay(budget, stop, pairs.len())?;
    let mut partners: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for &(a, b) in pairs {
        partners.entry(a).or_default().insert(b);
        partners.entry(b).or_default().insert(a);
    }
    let filled = |mut held: BTreeSet<usize>, budget: &mut Budget| {
        pay(budget, stop, partners.len() + 2 * pairs.len())?;
        for (&v, with) in &partners {
            if with.is_disjoint(&held) {
                held.insert(v);
            }
        }
        Ok(held)
    };
    let first = filled(BTreeSet::new(), budget)?;
    let mut found = BTreeSet::from([first.clone()]);
    let mut next = vec![first];
    while let Some(held) = next.pop() {
        for (v, with) in partners.iter().filter(|(v, _)| !held.contains(v)) {
            let mut other: BTreeSet<usize> = held.difference(with).copied().collect();
            other.insert(*v);
            let other = filled(other, budget)?;
            if found.insert(other.clone()) {
                if found.len() > limit {
                    return Ok(None);
                }
                next.push(other);
            }
        }
    }
    let left = |held: &BTreeSet<usize>| {
        let all = partners.keys().copied();
        all.filter(|v| !held.contains(v)).collect()
    };
    Ok(Some(found.iter().map(left).collect()))
}

/// How two sides meet in an edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Bend {
    Convex,
    Concave,
    Tangent,
}

/// The bend of `edge`, proved; `None` where it changes along it or is not decided.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
fn bend(
    body: &Brep,
    edge: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Bend>, OffsetError> {
    match convex_along(body, edge, SMOOTH, budget, stop) {
        Ok(ConvexAlong::Convex) => Ok(Some(Bend::Convex)),
        Ok(ConvexAlong::Concave) => Ok(Some(Bend::Concave)),
        Ok(ConvexAlong::Tangent) => Ok(Some(Bend::Tangent)),
        Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
        Err(BodyqError::Cancelled) => Err(OffsetError::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

/// How the sides of a body meet: what [`meets_alike`] holds a cavity to.
#[derive(Debug, Default)]
struct Meets {
    /// The sides that meet in an edge, the lower first, and how.
    edges: BTreeSet<(usize, usize, Bend)>,
    /// The sides at each vertex, by its edges.
    corners: BTreeMap<VertexId, BTreeSet<usize>>,
}

impl Meets {
    /// The sides `a` and `b` lie along `edge`, with `bend` between them where they are two.
    fn along(&mut self, edge: scx_brep::Edge<'_>, a: usize, b: usize, bend: Option<Bend>) {
        for v in edge.ends() {
            self.corners.entry(v).or_default().extend([a, b]);
        }
        if let Some(bend) = bend {
            self.edges.insert((a.min(b), a.max(b), bend));
        }
    }
}

/// Whether every edge of `cavity` is of two sides that meet in an edge of the body with the same
/// bend, and every corner of it of sides that meet in one corner of the body (`met`), all of that
/// corner's or some. `at` holds where each side stands in the cavity (`None`: it is not there),
/// `bx` the box the terms are read in, whose own faces are past the openings and not asked.
///
/// Then each face of the cavity ends where the walls beside it do, as in the offset face by face.
/// Where a part of the cavity is left out, or an opening is walled up, sides meet that do not meet
/// on the body. So do some that a face gone between them brings together, which is right: a
/// `false` is no fault found, only no proof. A face that two of the sides stand on is not told
/// apart, so not proved either.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`].
fn meets_alike(
    cavity: &Brep,
    at: &[Option<Side>],
    met: &Meets,
    bx: &Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    // The number of a side of the box, which no side of the body has.
    let past = at.len();
    let tol = cavity.resolution().zone().mm();
    let walls = box_sides(bx);
    let mut of_face: BTreeMap<FaceId, usize> = BTreeMap::new();
    for face in cavity.faces() {
        pay(budget, stop, 1 + at.len() + walls.len())?;
        let Some(side) = side_of(face) else {
            return Ok(false);
        };
        let on = |s: &Option<Side>| s.is_some_and(|s| s.same(&side, tol));
        let mut on = at.iter().enumerate().filter(|(_, s)| on(s));
        let i = match (on.next(), on.next()) {
            (Some((i, _)), None) => i,
            (None, _) if walls.iter().any(|w| w.same(&side, tol)) => past,
            _ => return Ok(false),
        };
        of_face.insert(face.id(), i);
    }
    let mut own = Meets::default();
    for edge in cavity.edges() {
        pay(budget, stop, 1)?;
        if matches!(edge.shape(), EdgeShape::Collapsed) && on_sphere(cavity, edge.fins()) {
            continue;
        }
        let Some([fa, fb]) = cavity.edge_face_pair(edge.id()) else {
            return Ok(false);
        };
        let (Some(&a), Some(&b)) = (of_face.get(&fa), of_face.get(&fb)) else {
            return Ok(false);
        };
        if a == b || a == past || b == past {
            own.along(edge, a, b, None);
            continue;
        }
        let Some(bend) = bend(cavity, edge.id(), budget, stop)? else {
            return Ok(false);
        };
        if !met.edges.contains(&(a.min(b), a.max(b), bend)) {
            return Ok(false);
        }
        own.along(edge, a, b, None);
    }
    // Two sides at a vertex are where a seam ends, wherever that is.
    pay(budget, stop, met.corners.len())?;
    let known: BTreeSet<&BTreeSet<usize>> = met.corners.values().collect();
    for sides in own.corners.values() {
        pay(budget, stop, 1)?;
        if sides.len() <= 2 || sides.contains(&past) || known.contains(sides) {
            continue;
        }
        // A corner of more sides parts into several where some of them move and some do not.
        pay(budget, stop, known.len())?;
        if !known.iter().any(|k| k.is_superset(sides)) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The six sides of the box `bx`.
fn box_sides(bx: &Extent3d) -> [Side; 6] {
    let (lo, hi) = (bx.min(), bx.max());
    let [x, y, z] = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    [(hi, x), (hi, y), (hi, z), (lo, -x), (lo, -y), (lo, -z)].map(|(p, n)| Side::Plane { p, n })
}

/// Whether the unit directions `a` and `b` lie along one line (either way).
fn along(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= 1e-12
}

/// Whether the surfaces of the moved sides `a` and `b` of a concave join provably part
/// (PF1700): then no extension of the two faces meets, and the sharp wall's faces change
/// topology there. Decided in closed form for the cylinders of one direction (their
/// sections are circles: they cross when the axes are at least `|r1 - r2|` and at most
/// `r1 + r2` apart) and for a plane along a cylinder's axis (it crosses the cylinder when the
/// axis is at most `r` from it); every other pair, and a side the wall takes whole (radius
/// not above zero), is not decided here (`false`). `tol` is the body's coincidence: how far past a
/// touch they lie; below zero, a touch that near has parted.
fn parted(a: Side, b: Side, tol: f64) -> bool {
    let cylinder = |s: Side| match s {
        Side::Round { o, z, r0, k, .. } if k == 0.0 && r0 > 0.0 => Some((o, z, r0)),
        _ => None,
    };
    let plane_and_cylinder = |p: Side, c: Side| match (p, cylinder(c)) {
        (Side::Plane { p, n }, Some((o, z, r))) if n.dot(z).abs() <= 1e-12 => {
            (o - p).dot(n).abs() > r + tol
        }
        _ => false,
    };
    match (cylinder(a), cylinder(b)) {
        (Some((o1, z1, r1)), Some((o2, z2, r2))) if along(z1, z2) => {
            let d = o2 - o1;
            let apart = (d - z1 * d.dot(z1)).length();
            apart > r1 + r2 + tol || apart < (r1 - r2).abs() - tol
        }
        (Some(_), Some(_)) => false,
        _ => plane_and_cylinder(a, b) || plane_and_cylinder(b, a),
    }
}

/// A face's side, its material where the inequality holds. `own` is the face's frame, whose
/// seam a solid of the side then has: in a body with a sphere face, for the solids compared
/// with the body itself. The curve two round sides meet in is then parted where the body's
/// edge is, and no end of one lies inside the other, which the Boolean does not read on a
/// traced curve. A moved side has none.
#[derive(Debug, Clone, Copy)]
enum Side {
    /// `(q - p) . n <= 0`, `n` the unit normal away from the material.
    Plane { p: Point3, n: Vec3 },
    /// Inside (`inside`) or outside the round of radius `r0 + k v` about the axis through
    /// `o` along the unit `z`, `v = (q - o) . z`.
    Round {
        o: Point3,
        z: Vec3,
        r0: f64,
        k: f64,
        inside: bool,
        own: Option<Frame>,
    },
    /// Inside (`inside`) or outside the ball of radius `r` about `o`.
    Ball {
        o: Point3,
        r: f64,
        inside: bool,
        own: Option<Frame>,
    },
    /// Inside (`inside`) or outside the ring torus whose tube of radius `minor` circles the
    /// axis through `o` along the unit `z` at `major`.
    Ring {
        o: Point3,
        z: Vec3,
        major: f64,
        minor: f64,
        inside: bool,
        own: Option<Frame>,
    },
}

impl Side {
    /// The side moved by `w > 0` into its material.
    fn moved(self, w: f64) -> Self {
        match self {
            Self::Plane { p, n } => Self::Plane { p: p - n * w, n },
            Self::Round {
                o,
                z,
                r0,
                k,
                inside,
                ..
            } => {
                let dr = w * (1.0 + k * k).sqrt();
                Self::Round {
                    o,
                    z,
                    r0: if inside { r0 - dr } else { r0 + dr },
                    k,
                    inside,
                    own: None,
                }
            }
            Self::Ball { o, r, inside, .. } => Self::Ball {
                o,
                r: if inside { r - w } else { r + w },
                inside,
                own: None,
            },
            Self::Ring {
                o,
                z,
                major,
                minor,
                inside,
                ..
            } => Self::Ring {
                o,
                z,
                major,
                minor: if inside { minor - w } else { minor + w },
                inside,
                own: None,
            },
        }
    }

    /// Forgets the face's frame.
    const fn unframe(&mut self) {
        if let Self::Round { own, .. } | Self::Ball { own, .. } | Self::Ring { own, .. } = self {
            *own = None;
        }
    }

    /// How far inside the side `q` lies (negative outside it).
    fn depth(&self, q: Point3) -> f64 {
        let signed = |d: f64, inside: bool| if inside { d } else { -d };
        match *self {
            Self::Plane { p, n } => -(q - p).dot(n),
            Self::Round {
                o,
                z,
                r0,
                k,
                inside,
                ..
            } => {
                let d = q - o;
                let v = d.dot(z);
                let rho = (d - z * v).length();
                signed((r0 + k * v - rho) / (1.0 + k * k).sqrt(), inside)
            }
            Self::Ball { o, r, inside, .. } => signed(r - (q - o).length(), inside),
            Self::Ring {
                o,
                z,
                major,
                minor,
                inside,
                ..
            } => {
                let d = q - o;
                let v = d.dot(z);
                let rho = (d - z * v).length();
                signed(minor - scx_num::fmath::hypot(rho - major, v), inside)
            }
        }
    }

    /// Whether `self` and `other` are one side, to `tol`.
    fn same(&self, other: &Self, tol: f64) -> bool {
        let par = |a: Vec3, b: Vec3| along(a, b) && a.dot(b) > 0.0;
        match (*self, *other) {
            (Self::Plane { p, n }, Self::Plane { p: q, n: m }) => {
                par(n, m) && (q - p).dot(n).abs() <= tol
            }
            (
                Self::Round {
                    o,
                    z,
                    r0,
                    k,
                    inside,
                    ..
                },
                Self::Round {
                    o: o2,
                    z: z2,
                    r0: r2,
                    k: k2,
                    inside: i2,
                    ..
                },
            ) => {
                let d = o2 - o;
                let along = d.dot(z);
                inside == i2
                    && par(z, z2)
                    && (d - z * along).length() <= tol
                    && (k - k2).abs() <= 1e-12
                    && (r0 + k * along - r2).abs() <= tol
            }
            (
                Self::Ball { o, r, inside, .. },
                Self::Ball {
                    o: o2,
                    r: r2,
                    inside: i2,
                    ..
                },
            ) => inside == i2 && (o2 - o).length() <= tol && (r - r2).abs() <= tol,
            (
                Self::Ring {
                    o,
                    z,
                    major,
                    minor,
                    inside,
                    ..
                },
                Self::Ring {
                    o: o2,
                    z: z2,
                    major: m2,
                    minor: n2,
                    inside: i2,
                    ..
                },
            ) => {
                inside == i2
                    && (par(z, z2) || par(z, -z2))
                    && (o2 - o).length() <= tol
                    && (major - m2).abs() <= tol
                    && (minor - n2).abs() <= tol
            }
            _ => false,
        }
    }
}

/// The side face `face` bounds; `None` for a surface other than a plane, cylinder, cone,
/// sphere or ring torus.
fn side_of(face: Face<'_>) -> Option<Side> {
    let (q, n) = outward(face)?;
    // A cone's `v` runs along its frame's z times its sense (a reversed cone's runs down
    // that z), and its radius is `r0 + k v`: the side's axis is that direction.
    let (frame, r0, k, sense) = match face.surface() {
        Surface::Plane(_) => return Some(Side::Plane { p: q, n }),
        Surface::Cylinder(c) => (*c.frame(), c.radius().mm(), 0.0, 1.0),
        Surface::Cone(c) => (*c.frame(), c.radius().mm(), c.slope(), c.sense().sign()),
        Surface::Sphere(s) => {
            let o = s.frame().origin();
            return Some(Side::Ball {
                o,
                r: s.radius().mm(),
                inside: (q - o).dot(n) > 0.0,
                own: Some(*s.frame()),
            });
        }
        // A ring torus (no pole): inside its tube where the outward normal points away from
        // the tube's circle.
        Surface::Torus(k) if k.pole().is_none() => {
            let f = *k.frame();
            let (o, z, major) = (f.origin(), f.z().as_vec(), k.major().mm());
            let d = q - o;
            let radial = d - z * d.dot(z);
            let centre = o + radial.normalized()?.as_vec() * major;
            return Some(Side::Ring {
                o,
                z,
                major,
                minor: k.minor().mm(),
                inside: (q - centre).dot(n) > 0.0,
                own: Some(f),
            });
        }
        _ => return None,
    };
    let (o, z) = (frame.origin(), frame.z().as_vec() * sense);
    let radial = (q - o) - z * (q - o).dot(z);
    Some(Side::Round {
        o,
        z,
        r0,
        k,
        inside: radial.dot(n) > 0.0,
        own: Some(frame),
    })
}

/// Whether every fin is a sphere face's.
fn on_sphere(body: &Brep, mut fins: impl Iterator<Item = Fin>) -> bool {
    fins.all(|f| {
        body.face(f.face)
            .is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)))
    })
}

/// A frame at `origin` with the unit `z`.
fn frame_along(origin: Point3, z: Vec3) -> Option<Frame> {
    let hint = if z.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    Frame::new(origin, z, hint)
}

/// A frame or solid of a side that does not build: the side's closed form is read from a
/// face of the body, so it always has a frame and positive size; not building is a defect.
const fn unmade() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

/// A maker's refusal of a side's solid: the stop and a spent budget are passed on, anything else is [`unmade`].
fn made_err(e: &MakeError) -> OffsetError {
    OffsetError::of_spent(e.kind()).unwrap_or_else(unmade)
}

/// A Boolean's refusal of the terms: the stop and the budget are passed on, any other is
/// the Boolean's own, as a context frame.
fn boolean_err(e: BooleanError) -> OffsetError {
    match e {
        BooleanError::Cancelled => OffsetError::Stopped,
        BooleanError::Exhausted { .. } => OffsetError::Exhausted,
        e => OffsetError::Boolean(e),
    }
}

/// A step of the reading: the stop and the budget are passed on; any other refusal leaves
/// the reading unproved (`Ok(None)`), as in [`by_terms`].
fn unproved<T>(r: Result<T, OffsetError>) -> Result<Option<T>, OffsetError> {
    match r {
        Ok(t) => Ok(Some(t)),
        Err(e @ (OffsetError::Stopped | OffsetError::Exhausted)) => Err(e),
        Err(_) => Ok(None),
    }
}

/// The box `bx` as a block.
fn box_solid(bx: &Extent3d, cx: &mut Cx<'_>) -> Result<Brep, OffsetError> {
    let (lo, hi) = (bx.min(), bx.max());
    let fr = frame_along(lo, Vec3::new(0.0, 0.0, 1.0)).ok_or_else(unmade)?;
    let size = [hi.x - lo.x, hi.y - lo.y, hi.z - lo.z].map(Length::from_mm);
    block(&fr, size, cx)
        .map(|m| m.body)
        .map_err(|e| made_err(&e))
}

/// What a side holds of the box.
enum Piece {
    /// Nothing of it (a round wholly past its apex).
    Empty,
    /// A solid covering the side's part of the box.
    Solid(Brep),
}

/// A solid holding exactly the side `s`'s part of the box `bx` (of half-diagonal `big`);
/// a solid that does not build is [`unmade`], a Boolean's refusal [`boolean_err`].
fn side_solid(
    s: Side,
    bx: &Extent3d,
    big: f64,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Piece, OffsetError> {
    match s {
        Side::Plane { p, n } => {
            let fr = frame_along(p, -n).ok_or_else(unmade)?;
            let (x, y) = (fr.x().as_vec(), fr.y().as_vec());
            let fr = Frame::new(p - x * big - y * big, -n, x).ok_or_else(unmade)?;
            let size = Length::from_mm(2.0 * big);
            block(&fr, [size; 3], cx)
                .map(|m| Piece::Solid(m.body))
                .map_err(|e| made_err(&e))
        }
        Side::Round {
            o,
            z,
            r0,
            k,
            inside,
            own,
        } => {
            let (lo, hi) = (bx.min(), bx.max());
            let mut v = [f64::INFINITY, f64::NEG_INFINITY];
            for i in 0..8 {
                let c = Point3::new(
                    if i & 1 == 0 { lo.x } else { hi.x },
                    if i & 2 == 0 { lo.y } else { hi.y },
                    if i & 4 == 0 { lo.z } else { hi.z },
                );
                let a = (c - o).dot(z);
                v = [v[0].min(a), v[1].max(a)];
            }
            let (mut a, mut b) = (v[0] - 1.0, v[1] + 1.0);
            let r = |t: f64| r0 + k * t;
            let floor = cx.doc.resolution().zone().mm();
            // Keep the nappe where the radius is positive; an end at the apex is a point.
            let mut apex = [false; 2];
            if k != 0.0 {
                let va = -r0 / k;
                if va > a && va < b {
                    if k > 0.0 {
                        a = va;
                        apex[0] = true;
                    } else {
                        b = va;
                        apex[1] = true;
                    }
                }
            }
            let inner = if r(a).max(r(b)) <= floor || b - a <= floor {
                None
            } else {
                let fr = match own {
                    Some(f) => Frame::new(o + z * a, z, f.x().as_vec()).ok_or_else(unmade)?,
                    None => frame_along(o + z * a, z).ok_or_else(unmade)?,
                };
                let h = Length::from_mm(b - a);
                let made = if k == 0.0 {
                    cylinder(&fr, Length::from_mm(r0), h, cx)
                        .map_err(|e| made_err(&e))?
                        .body
                } else {
                    let end = |t: f64, at: bool| Length::from_mm(if at { 0.0 } else { r(t) });
                    cone(&fr, [end(a, apex[0]), end(b, apex[1])], h, cx)
                        .map_err(|e| made_err(&e))?
                        .body
                };
                Some(made)
            };
            held(inner, inside, bx, report, cx)
        }
        Side::Ball { o, r, inside, own } => {
            let inner = if r <= cx.doc.resolution().zone().mm() {
                None
            } else {
                let fr = match own {
                    Some(f) => f,
                    None => frame_along(o, Vec3::new(0.0, 0.0, 1.0)).ok_or_else(unmade)?,
                };
                Some(
                    sphere(&fr, Length::from_mm(r), cx)
                        .map_err(|e| made_err(&e))?
                        .body,
                )
            };
            held(inner, inside, bx, report, cx)
        }
        Side::Ring {
            o,
            z,
            major,
            minor,
            inside,
            own,
        } => {
            let inner = if minor <= cx.doc.resolution().zone().mm() {
                None
            } else {
                let fr = match own {
                    Some(f) => f,
                    None => frame_along(o, z).ok_or_else(unmade)?,
                };
                Some(
                    torus(&fr, Length::from_mm(major), Length::from_mm(minor), cx)
                        .map_err(|e| made_err(&e))?
                        .body,
                )
            };
            held(inner, inside, bx, report, cx)
        }
    }
}

/// The part of the box `bx` inside the solid `inner` (`None` when it is empty), or outside it.
fn held(
    inner: Option<Brep>,
    inside: bool,
    bx: &Extent3d,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Piece, OffsetError> {
    match (inside, inner) {
        (true, None) => Ok(Piece::Empty),
        (true, Some(s)) => Ok(Piece::Solid(s)),
        (false, None) => box_solid(bx, cx).map(Piece::Solid),
        (false, Some(s)) => {
            let all = box_solid(bx, cx)?;
            let d = boolean(&all, &s, BooleanOp::Subtract, cx).map_err(boolean_err)?;
            report.extend(d.report);
            Ok(Piece::Solid(d.body))
        }
    }
}

/// Points of a body's boundary, each with its accuracy: the vertices and the edges' middles.
///
/// They only ever refuse. One strictly inside every side of a term has a neighbourhood in
/// the term, and the body's complement enters it: the term is not inside the body. One
/// outside every term is body the terms do not cover. Each is past its accuracy and twice
/// the resolution, so the Booleans of the certificate would leave a remainder there too.
struct Samples(Vec<(Point3, f64)>);

impl Samples {
    fn of(body: &Brep) -> Self {
        let tol = 2.0 * body.resolution().zone().mm();
        let mut at: Vec<(Point3, f64)> = body
            .vertices()
            .map(|v| {
                (
                    v.point(),
                    tol + v.accuracy().map_or(0.0, |r| r.acc.length().mm()),
                )
            })
            .collect();
        at.extend(body.edges().filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let acc = tol + e.accuracy().map_or(0.0, |r| r.acc.length().mm());
            Some((curve.point(interval.mid()), acc))
        }));
        Self(at)
    }

    /// Whether a point lies strictly inside every side of the term.
    fn leave(&self, term: &[Side]) -> bool {
        self.0
            .iter()
            .any(|&(q, m)| term.iter().all(|s| s.depth(q) > m))
    }

    /// Whether every point lies in one of `terms`, to its margin.
    fn covered(&self, terms: &[(Vec<usize>, Vec<Side>)]) -> bool {
        self.0.iter().all(|&(q, m)| {
            terms
                .iter()
                .any(|(_, t)| t.iter().all(|s| s.depth(q) >= -m))
        })
    }
}

/// The intersection of `sides` with the box, with its Boolean work; `Ok(None)` when it is
/// empty.
///
/// # Errors
///
/// A side's solid that does not build ([`unmade`], [`made_err`]) or a Boolean's refusal
/// ([`boolean_err`]).
fn term(
    sides: &[Side],
    bx: &Extent3d,
    big: f64,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let mut acc = box_solid(bx, cx)?;
    for &s in sides {
        let solid = match side_solid(s, bx, big, report, cx)? {
            Piece::Empty => return Ok(None),
            Piece::Solid(b) => b,
        };
        let d = boolean(&acc, &solid, BooleanOp::Intersect, cx).map_err(boolean_err)?;
        report.extend(d.report);
        if empty(&d.body) {
            return Ok(None);
        }
        acc = d.body;
    }
    Ok(Some(acc))
}

fn empty(b: &Brep) -> bool {
    b.faces().len() == 0
}

/// `a op b`, with its work.
///
/// # Errors
///
/// The Boolean's refusal ([`boolean_err`]).
fn op(
    a: &Brep,
    b: &Brep,
    o: BooleanOp,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Brep, OffsetError> {
    let d = boolean(a, b, o, cx).map_err(boolean_err)?;
    report.extend(d.report);
    Ok(d.body)
}

/// The union of `terms`, each a list of sides, in the box (`None` when every one is empty).
///
/// # Errors
///
/// As [`term`] and [`op`].
fn union_of(
    terms: &[Vec<Side>],
    bx: &Extent3d,
    big: f64,
    report: &mut Report<NoItems>,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, OffsetError> {
    let mut acc: Option<Brep> = None;
    for t in terms {
        let Some(solid) = term(t, bx, big, report, cx)? else {
            continue;
        };
        acc = Some(match acc {
            None => solid,
            Some(prev) => op(&prev, &solid, BooleanOp::Union, report, cx)?,
        });
    }
    Ok(acc)
}

/// The shell of `body` by the inward wall `t < 0` with `opened` faces open, read as a union
/// of terms of its faces' sides (module docs); `None` when the reading is not proved.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads, the certificate and the cavity's Booleans.
pub(crate) fn by_terms(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    sampled(
        body,
        opened,
        outer,
        (t, Reach::Few),
        Samples::of,
        &mut 0,
        cx,
    )
}

/// [`by_terms`] of a body it does not read: with more concave pairs, or with open planes in them
/// (module docs). For a shell every other route refused. Where it makes none, its work is noted
/// in the scratch, as no report carries it.
///
/// # Errors
///
/// As [`by_terms`].
pub(crate) fn by_more_terms(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let mut work = 0;
    let made = sampled(
        body,
        opened,
        outer,
        (t, Reach::More),
        Samples::of,
        &mut work,
        cx,
    );
    if !matches!(made, Ok(Some(_))) {
        cx.scratch.note_unreported(work);
    }
    made
}

/// `body` read as the union of the kept terms of its faces' sides (module docs) with `opened`
/// faces open, for the inward wall `t < 0`, where every side is a plane: its sides, each term
/// as a convex piece of them and the concave pairs ([`crate::reach::Pieces`]), for the reach
/// of its extended offset, measured whole (row PF6299: an L prism's legs, whose walls meet
/// together). `None` where the reading is not proved, the body is one term (convex:
/// `crate::reach::convex_reach` reads it) or a side is not a plane.
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads and the
/// certificate's Booleans.
pub(crate) fn plane_pieces(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<crate::reach::Pieces>, OffsetError> {
    if !body
        .faces()
        .all(|f| matches!(f.surface(), Surface::Plane(_)))
    {
        return Ok(None);
    }
    let Some(Reading {
        sides,
        of_face,
        joins,
        pairs,
        kept,
        ..
    }) = read(body, opened, (t, Reach::Few), Samples::of, &mut 0, cx)?
    else {
        return Ok(None);
    };
    if joins == 0 {
        return Ok(None);
    }
    let sides: Option<Vec<crate::reach::PlaneSide>> = sides
        .iter()
        .enumerate()
        .map(|(i, s)| match *s {
            Side::Plane { p, n } => Some((
                n,
                p.to_vec(),
                of_face
                    .iter()
                    .filter(|&(_, &j)| j == i)
                    .map(|(&f, _)| f)
                    .collect(),
            )),
            _ => None,
        })
        .collect();
    Ok(sides.map(|sides| crate::reach::Pieces {
        sides,
        terms: kept,
        pairs,
    }))
}

/// A body proved to be the union of the kept terms of its faces' sides (module docs).
struct Reading {
    /// The sides, each once.
    sides: Vec<Side>,
    /// Each face's side.
    of_face: BTreeMap<FaceId, usize>,
    /// The open faces' sides, and those among them that meet another open side in a concave edge
    /// (kept un-moved in each term that holds them, rather than dropped, so one term's cavity
    /// cannot reach past its opening into another term's wall).
    open: BTreeSet<usize>,
    concave_open: BTreeSet<usize>,
    /// The concave side pairs: none for a body that is the intersection of its sides.
    joins: usize,
    /// The concave side pairs, by side.
    pairs: Vec<(usize, usize)>,
    /// The terms proved inside the body that cover it, by side.
    kept: Vec<Vec<usize>>,
    /// The box every term is read in, past the wall.
    bx: Extent3d,
    /// Twice the box's diagonal: a plane side's block.
    big: f64,
    /// How the sides meet on the body.
    met: Meets,
}

/// [`by_terms`] with the points tried before the certificate, which alone accepts. `work` is what
/// was spent where no shell is made.
fn sampled(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    outer: Outer<'_>,
    (t, reach): (f64, Reach),
    samples: fn(&Brep) -> Samples,
    work: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let Some(Reading {
        sides,
        open,
        concave_open,
        kept,
        bx,
        big,
        met,
        ..
    }) = read(body, opened, (t, reach), samples, work, cx)?
    else {
        return Ok(None);
    };
    let mut report = Report::<NoItems>::empty(*work);
    // The cavity: the kept terms with the closed sides moved by the wall, an open side that
    // holds the whole body dropped, and an open side meeting another open side in a concave edge
    // kept un-moved so its term's cavity opens cleanly through it without entering another term's
    // wall. With a sphere the cavity then runs on over the ball's far side past the opening; it
    // is the same in the body (every term, so the body, is inside the open plane). The open
    // plane was moved out by the wall here while the Boolean refused that union (PF763).
    let at: Vec<Option<Side>> = sides
        .iter()
        .enumerate()
        .map(
            |(i, s)| match (concave_open.contains(&i), open.contains(&i)) {
                (true, _) => Some(*s),
                (false, true) => None,
                (false, false) => Some(s.moved(-t)),
            },
        )
        .collect();
    let moved: Vec<Vec<Side>> = kept
        .iter()
        .map(|ids| {
            ids.iter()
                .filter_map(|&i| at.get(i).copied().flatten())
                .collect()
        })
        .collect();
    // No cavity: the wall fills the body; left to the caller's refusal, as is a cavity or
    // difference whose Boolean refuses (the stop and the budget are passed on).
    let cavity = union_of(&moved, &bx, big, &mut report, cx);
    *work = report.work;
    let Some(Some(cavity)) = unproved(cavity)? else {
        return Ok(None);
    };
    if reach == Reach::More {
        let mut budget = cx.budget();
        let proved = meets_alike(&cavity, &at, &met, &bx, &mut budget, cx.stop);
        *work = work.saturating_add(budget.used());
        report.work = *work;
        if !proved? {
            return Ok(None);
        }
    }
    let difference = boolean(outer.body, &cavity, BooleanOp::Subtract, cx).map_err(boolean_err);
    let Some(made) = unproved(difference)? else {
        return Ok(None);
    };
    report.extend(made.report);
    Ok(Some(Done::new(made.body, made.changes, report.kind())))
}

/// Every face of `body` offset inward by `d < 0` with [`crate::Join::Extend`], where `body`
/// is proved to be the intersection of its faces' sides (module docs: no concave join, a
/// sphere among the sides, as for [`by_terms`]): with every edge convex, the extended offset
/// is the intersection of the sides each moved by the wall into its material (PF1947). That
/// holds through any change of topology the moved faces make (the inset sides of a block in
/// a ball meeting again across the ball's band, #25013), where the face-by-face join
/// refuses; the pin's solid offset builds the same body by splitting the loop that crosses
/// itself (its `crossing_loops`, PF1948 for the general case). Decided up front from the
/// certificate, never after a refusal of the join.
///
/// `Ok(None)`, and the face-by-face join, only where the route is not taken: the reading is
/// not proved (a Boolean of the certificate that refuses leaves it unproved, as in
/// [`by_terms`]), the body has a concave join, or it is of one side (its own face moved).
/// Once the reading is proved the inset owns the answer: an empty intersection of the moved
/// sides is [`OffsetError::NoSolid`] (the pin's solid offset refuses there too, status
/// 1001), and any failure after the proof is an error, never a fall back to the join.
///
/// The faces' lineage is by the sides: an inset face is the [`Origin::Offset`] of every
/// face of `body` whose side, moved by the wall, it lies on.
///
/// # Errors
///
/// - [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads, the
///   certificate and the moved sides' Booleans;
/// - [`OffsetError::NoSolid`] when the moved sides hold nothing;
/// - [`OffsetError::Boolean`] when a Boolean of the moved sides refuses;
/// - [`OffsetError::Defect`]: a side's solid that does not build, an inset face on no
///   moved side or whose side does not read ([`OffsetDefect::Geometry`]: the box's own
///   face cannot stand in the inset, the box being wider than the body), or the inset not
///   written over the body's records (`crate::regions::transplant`).
pub(crate) fn inset(
    body: &Brep,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let mut work = 0;
    let Some(Reading {
        sides,
        of_face,
        joins,
        bx,
        big,
        ..
    }) = read(
        body,
        &BTreeSet::new(),
        (d, Reach::Few),
        Samples::of,
        &mut work,
        cx,
    )?
    else {
        return Ok(None);
    };
    let mut report = Report::<NoItems>::empty(work);
    if joins != 0 || sides.len() < 2 {
        return Ok(None);
    }
    let moved: Vec<Side> = sides.iter().map(|s| s.moved(-d)).collect();
    let Some(made) = term(&moved, &bx, big, &mut report, cx)? else {
        return Err(OffsetError::NoSolid);
    };
    let (brep, changes) = derived(body, &made, &moved, &of_face, &BTreeSet::new(), cx)?;
    Ok(Some(Done::new(brep, changes, report.kind())))
}

/// `made`, bounded by the sides `moved`, written over `body`'s records: a face is the offset of
/// every face of `body` whose moved side it lies on (`of_face`), or that face itself where it
/// is one of `opened`, left where it is.
///
/// # Errors
///
/// [`OffsetError::Defect`]: a face on no moved side (it would be the box's) or whose side does
/// not read ([`OffsetDefect::Geometry`]), or the body not written (`crate::regions::transplant`).
fn derived(
    body: &Brep,
    made: &Brep,
    moved: &[Side],
    of_face: &BTreeMap<FaceId, usize>,
    opened: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<(Brep, scx_brep::Changes), OffsetError> {
    let tol = body.resolution().zone().mm();
    let mut origins: Vec<(FaceId, Vec<Origin>)> = Vec::new();
    for face in made.faces() {
        let on = side_of(face).ok_or_else(unmade)?;
        let from: Vec<Origin> = of_face
            .iter()
            .filter(|&(_, &i)| moved.get(i).is_some_and(|m| m.same(&on, tol)))
            .map(|(&f, _)| {
                if opened.contains(&f) {
                    Origin::Face(f)
                } else {
                    Origin::Offset(Entity::Face(f))
                }
            })
            .collect();
        if from.is_empty() {
            return Err(unmade());
        }
        origins.push((face.id(), from));
    }
    transplant(body, made, &origins, cx).map_err(OffsetError::Defect)
}

/// The cavity of the inward shell of `body` by the wall `d < 0`, open through the planes
/// `opened`, where `body` is proved to be the union of the kept terms of its faces' sides
/// (module docs): the same union with every closed side moved by the wall and the open ones
/// left where they are. For a caller that knows from the faces that the offset face by face
/// loses one (`crate::landing::rib_closes`), so no offset is tried first.
///
/// `Ok(None)` only where the reading is not proved, or an open face is not a plane. Once it is
/// proved the union owns the answer, as [`inset`]'s term does.
///
/// # Errors
///
/// As [`inset`], the Booleans' being those of the union.
pub(crate) fn cavity(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    d: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let plane = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    };
    if !opened.iter().all(plane) {
        return Ok(None);
    }
    let mut work = 0;
    let Some(Reading {
        sides,
        of_face,
        open,
        kept,
        bx,
        big,
        ..
    }) = read(body, opened, (d, Reach::Few), Samples::of, &mut work, cx)?
    else {
        return Ok(None);
    };
    let mut report = Report::<NoItems>::empty(work);
    let moved: Vec<Side> = sides
        .iter()
        .enumerate()
        .map(|(i, s)| if open.contains(&i) { *s } else { s.moved(-d) })
        .collect();
    let terms: Vec<Vec<Side>> = kept
        .iter()
        .map(|ids| ids.iter().filter_map(|&i| moved.get(i).copied()).collect())
        .collect();
    let Some(made) = union_of(&terms, &bx, big, &mut report, cx)? else {
        return Err(OffsetError::NoSolid);
    };
    let (brep, changes) = derived(body, &made, &moved, &of_face, opened, cx)?;
    Ok(Some(Done::new(brep, changes, report.kind())))
}

/// How far apart two places near `body` may read by the rounding of their coordinates.
fn rounding(body: &Brep) -> f64 {
    body.bounding_box().map_or(0.0, |b| {
        let far = |p: Point3| p.to_vec().length();
        64.0 * f64::EPSILON * far(b.min()).max(far(b.max()))
    })
}

/// `body` read as a union of terms of its faces' sides and certified (module docs), for
/// the inward wall `t < 0` with `opened` faces open; `None` when the reading is not proved.
/// `work` grows by the convexity reads' and the certificate's work, whatever comes of it. Only the
/// work: the certificate's Booleans are read for emptiness and their bodies dropped, so what they
/// report is not of the result (a step's report follows its body, row `PF3482`).
///
/// # Errors
///
/// [`OffsetError::Exhausted`] or [`OffsetError::Stopped`] from the convexity reads and the certificate's Booleans.
fn read(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    how: (f64, Reach),
    samples: fn(&Brep) -> Samples,
    work: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Option<Reading>, OffsetError> {
    let mut budget = cx.budget();
    let mut report = Report::<NoItems>::empty(0);
    let made = read_paying(body, opened, how, samples, (&mut budget, &mut report), cx);
    *work = work
        .saturating_add(budget.used())
        .saturating_add(report.work);
    made
}

/// [`read`] on `budget`, its Booleans' reports in `report`.
fn read_paying(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    (t, reach): (f64, Reach),
    samples: fn(&Brep) -> Samples,
    (budget, report): (&mut Budget, &mut Report<NoItems>),
    cx: &mut Cx<'_>,
) -> Result<Option<Reading>, OffsetError> {
    // The reading for more terms pays for its walks too, the other for its Booleans and convexity
    // reads alone.
    let more = reach == Reach::More;
    if t >= 0.0 {
        return Ok(None);
    }
    let tol = body.resolution().zone().mm();
    let mut sides: Vec<Side> = Vec::new();
    let mut of_face: BTreeMap<FaceId, usize> = BTreeMap::new();
    for face in body.faces() {
        if more {
            pay(budget, cx.stop, 1 + sides.len())?;
        }
        let Some(s) = side_of(face) else {
            return Ok(None);
        };
        let i = sides
            .iter()
            .position(|q| q.same(&s, tol))
            .unwrap_or_else(|| {
                sides.push(s);
                sides.len() - 1
            });
        of_face.insert(face.id(), i);
    }
    let mut pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut met = Meets::default();
    for edge in body.edges() {
        if more {
            pay(budget, cx.stop, 1)?;
        }
        let e = edge.id();
        // A sphere's pole is a point of that one face, no join.
        if matches!(edge.shape(), EdgeShape::Collapsed) && on_sphere(body, edge.fins()) {
            continue;
        }
        let Some([fa, fb]) = body.edge_face_pair(e) else {
            return Ok(None);
        };
        let (Some(&a), Some(&b)) = (of_face.get(&fa), of_face.get(&fb)) else {
            return Ok(None);
        };
        if a == b {
            met.along(edge, a, b, None);
            continue;
        }
        let Some(bend) = bend(body, e, budget, cx.stop)? else {
            return Ok(None);
        };
        met.along(edge, a, b, Some(bend));
        if bend == Bend::Concave {
            pairs.insert((a.min(b), a.max(b)));
        }
    }
    // With no concave join the body is one term, the overlap of its sides. The sphere gets
    // that reading (a hole right through a cut ball); every other such body is the offset's.
    let balls = sides.iter().any(|s| matches!(s, Side::Ball { .. }));
    if (pairs.is_empty() && !balls) || (!more && pairs.len() > MAX_CONCAVE) {
        return Ok(None);
    }
    if !balls {
        sides.iter_mut().for_each(Side::unframe);
    }
    let pairs: Vec<(usize, usize)> = pairs.into_iter().collect();
    // A concave join whose moved faces part (two bosses' walls the wall pulls apart) has no
    // sharp wall: the cavities would stand apart with a fin between them that is thicker
    // than the wall, so the offset's change of topology stands (PF1700; the pin refuses it
    // too). Decided before any Boolean runs.
    // Read for more terms, faces that only touch have parted too: the cavities would meet in a line
    // or in less than the resolution. An overlap of just the resolution stays (D190), also where
    // the coordinates' rounding makes it read a hair less.
    let at = |i: usize| sides.get(i).map(|s| s.moved(-t));
    let touch = if more { rounding(body) - tol } else { tol };
    if pairs.iter().any(|&(a, b)| match (at(a), at(b)) {
        (Some(a), Some(b)) => parted(a, b, touch),
        _ => false,
    }) {
        return Ok(None);
    }
    // An open face's side must not be a closed face's too. In no concave pair it holds the whole
    // body. In one, it is read only for more terms, and only a plane: it stays where it is in the
    // terms that hold it, so each one's cavity ends in it and does not enter another's wall.
    let open: BTreeSet<usize> = opened
        .iter()
        .filter_map(|f| of_face.get(f).copied())
        .collect();
    let shared = of_face
        .iter()
        .any(|(f, i)| !opened.contains(f) && open.contains(i));
    if shared {
        return Ok(None);
    }
    let concave_open: BTreeSet<usize> = pairs
        .iter()
        .flat_map(|&(a, b)| [a, b])
        .filter(|i| open.contains(i))
        .collect();
    let plane = |i: &usize| matches!(sides.get(*i), Some(Side::Plane { .. }));
    let past_few = pairs.len() > MAX_CONCAVE || !concave_open.is_empty();
    if past_few != more || !concave_open.iter().all(plane) {
        return Ok(None);
    }
    let drops = if pairs.len() <= MAX_CONCAVE {
        choices(&pairs)
    } else {
        match covers(&pairs, MAX_TERMS, budget, cx.stop)? {
            Some(least) => least,
            None => return Ok(None),
        }
    };
    if more {
        pay(budget, cx.stop, body.vertices().len() + body.edges().len())?;
    }
    let samples = samples(body);
    if more {
        // every point against every side of each term, once to drop it and once to cover the body
        let each = samples.0.len().saturating_mul(sides.len());
        for _ in 0..2 * drops.len() {
            pay(budget, cx.stop, each)?;
        }
    }
    let terms: Vec<(Vec<usize>, Vec<Side>)> = drops
        .iter()
        .map(|d| {
            sides
                .iter()
                .copied()
                .enumerate()
                .filter(|(i, _)| !d.contains(i))
                .unzip()
        })
        .filter(|(_, t): &(Vec<usize>, Vec<Side>)| !samples.leave(t))
        .collect();
    if !samples.covered(&terms) {
        return Ok(None);
    }
    let Some(bb) = body.bounding_box() else {
        return Ok(None);
    };
    let (lo, hi) = (bb.min(), bb.max());
    let diag = (hi - lo).length();
    let Some(bx) = bb.expanded(-t + 0.25 * diag) else {
        return Ok(None);
    };
    let big = 2.0 * (bx.max() - bx.min()).length();
    // The certificate: each kept term inside the body, and the kept terms cover it.
    let mut kept: Vec<Vec<usize>> = Vec::new();
    let mut cover: Option<Brep> = None;
    for (ids, list) in terms {
        let Some(solid) = unproved(term(&list, &bx, big, report, cx))? else {
            return Ok(None);
        };
        let Some(solid) = solid else {
            continue;
        };
        let Some(out) = unproved(op(&solid, body, BooleanOp::Subtract, report, cx))? else {
            return Ok(None);
        };
        if !empty(&out) {
            continue;
        }
        kept.push(ids);
        cover = Some(match cover {
            None => solid,
            Some(prev) => {
                let Some(u) = unproved(op(&prev, &solid, BooleanOp::Union, report, cx))? else {
                    return Ok(None);
                };
                u
            }
        });
    }
    let Some(cover) = cover else {
        return Ok(None);
    };
    match unproved(op(body, &cover, BooleanOp::Subtract, report, cx))? {
        Some(rest) if empty(&rest) => {}
        _ => return Ok(None),
    }
    Ok(Some(Reading {
        sides,
        of_face,
        open,
        concave_open,
        joins: pairs.len(),
        pairs,
        kept,
        bx,
        big,
        met,
    }))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use core::f64::consts::PI;

    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{PlainCx, Scratch};
    use scx_mass::{RelAccuracy, volume};

    fn at(x: f64, y: f64, z: f64) -> Frame {
        frame_along(Point3::new(x, y, z), Vec3::new(0.0, 0.0, 1.0)).unwrap()
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn vol(b: &Brep) -> f64 {
        volume(
            b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    }

    /// A 20 x 20 x 10 block with a half ball of radius `r` on its top.
    fn domed(r: f64, cx: &mut Cx<'_>) -> Brep {
        let base = block(&at(0.0, 0.0, 0.0), [20.0, 20.0, 10.0].map(mm), cx);
        let dome = sphere(&at(10.0, 10.0, 10.0), mm(r), cx);
        boolean(
            &base.unwrap().body,
            &dome.unwrap().body,
            BooleanOp::Union,
            cx,
        )
        .unwrap()
        .body
    }

    /// The wall at, past and short of the dome's radius: a ball the wall takes whole is an
    /// empty term, never a ball of the radius past zero. Short of it the dome keeps the ball
    /// that is left, above the box's cavity.
    #[test]
    fn a_ball_the_wall_takes_whole_is_empty() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let shut = BTreeSet::new();
        let w = 1.0;
        for (r, left) in [
            (1.1, 0.1),
            (1.0 + 1e-9, 0.0),
            (1.0, 0.0),
            (1.0 - 1e-9, 0.0),
            (0.9, 0.0),
            (0.4, 0.0),
        ] {
            let body = domed(r, &mut cx);
            let made = by_terms(&body, &shut, Outer::own(&body, &shut), -w, &mut cx)
                .unwrap()
                .unwrap_or_else(|| panic!("dome {r}: no reading"));
            let ball = 4.0 / 3.0 * PI * left * left * left;
            let want = 4000.0 + 2.0 / 3.0 * PI * r * r * r - 18.0 * 18.0 * 8.0 - ball;
            let got = vol(&made.body);
            assert!(
                (got - want).abs() < 1e-8 * want,
                "dome {r}: {got} vs {want}"
            );
        }
    }

    /// Every term empty: no cavity, left to the caller's refusal.
    #[test]
    fn a_wall_that_fills_the_body_gives_nothing() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let shut = BTreeSet::new();
        let body = domed(3.0, &mut cx);
        for w in [5.0, 10.0] {
            let made = by_terms(&body, &shut, Outer::own(&body, &shut), -w, &mut cx).unwrap();
            assert!(made.is_none(), "wall {w}");
        }
    }

    /// The cover is proved by the Boolean, not by volume. A narrow hole ends in a wider ball
    /// `gap` above the block's bottom, so no term holds the column of material under the
    /// ball inside the hole's cylinder: 3e-9 of the body and less, and the reading is refused,
    /// by the points and, with no points to try, by the Boolean.
    #[test]
    fn a_sliver_no_term_covers_is_refused() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let shut = BTreeSet::new();
        for gap in [1e-2, 1e-3] {
            let base = domed(3.0, &mut cx);
            let hole = cylinder(&at(3.0, 3.0, 1.5), mm(0.02), mm(20.0), &mut cx);
            let ball = sphere(&at(3.0, 3.0, 1.0 + gap), mm(1.0), &mut cx);
            let cut = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
                boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
            };
            let through = cylinder(&at(3.0, 3.0, -1.0), mm(0.02), mm(20.0), &mut cx);
            let covered = cut(&base, &through.unwrap().body, &mut cx);
            let made =
                by_terms(&covered, &shut, Outer::own(&covered, &shut), -0.1, &mut cx).unwrap();
            assert!(made.is_some(), "the hole right through reads");
            let body = cut(&base, &hole.unwrap().body, &mut cx);
            let body = cut(&body, &ball.unwrap().body, &mut cx);
            assert!(Samples::of(&body).0.len() > 12);
            let made = by_terms(&body, &shut, Outer::own(&body, &shut), -0.1, &mut cx).unwrap();
            assert!(made.is_none(), "gap {gap}");
            let none = |_: &Brep| Samples(Vec::new());
            let made = sampled(
                &covered,
                &shut,
                Outer::own(&covered, &shut),
                (-0.1, Reach::Few),
                none,
                &mut 0,
                &mut cx,
            )
            .unwrap();
            assert!(
                made.is_some(),
                "the hole right through reads without points"
            );
            let made = sampled(
                &body,
                &shut,
                Outer::own(&body, &shut),
                (-0.1, Reach::Few),
                none,
                &mut 0,
                &mut cx,
            )
            .unwrap();
            assert!(made.is_none(), "gap {gap} without points");
        }
    }

    /// A ball of radius 10 cut by the plane `z = 3` (the intersection of its two sides),
    /// every face moved in by `w`: the ball of radius `10 - w` cut by `z = 3 - w`, whose
    /// volume is the ball's less its cap of height `h = r - c`, `pi h^2 (3 r - h) / 3`. Each
    /// inset face comes from the face whose moved side it lies on. A ball alone (one side)
    /// and the domed block (a concave join) are left to the face-by-face join.
    #[test]
    fn a_cut_ball_insets_to_its_moved_sides() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let cut_ball = |cx: &mut Cx<'_>| {
            let ball = sphere(&at(0.0, 0.0, 0.0), mm(10.0), cx).unwrap().body;
            let slab = block(&at(-20.0, -20.0, -20.0), [40.0, 40.0, 23.0].map(mm), cx);
            boolean(&ball, &slab.unwrap().body, BooleanOp::Intersect, cx)
                .unwrap()
                .body
        };
        let capped = |r: f64, c: f64| {
            let h = r - c;
            4.0 * PI * r * r * r / 3.0 - PI * h * h * (3.0 * r - h) / 3.0
        };
        let body = cut_ball(&mut cx);
        assert!((vol(&body) - capped(10.0, 3.0)).abs() <= 1e-9 * capped(10.0, 3.0));
        for w in [0.5, 2.0] {
            let made = inset(&body, -w, &mut cx).unwrap().unwrap();
            let want = capped(10.0 - w, 3.0 - w);
            assert!(
                (vol(&made.body) - want).abs() <= 1e-9 * want,
                "wall {w}: {} {want}",
                vol(&made.body)
            );
            assert_eq!(made.body.faces().len(), 2, "wall {w}");
            for f in made.body.faces() {
                let from = made.changes.faces.origins(f.id()).unwrap();
                let [Origin::Offset(Entity::Face(g))] = from.as_slice() else {
                    panic!("wall {w}: {from:?}");
                };
                let same = |a: &Surface, b: &Surface| {
                    core::mem::discriminant(a) == core::mem::discriminant(b)
                };
                assert!(same(body.face(*g).unwrap().surface(), f.surface()));
            }
        }
        let ball = sphere(&at(0.0, 0.0, 0.0), mm(10.0), &mut cx).unwrap().body;
        assert!(inset(&ball, -1.0, &mut cx).unwrap().is_none());
        assert!(
            inset(&domed(3.0, &mut cx), -1.0, &mut cx)
                .unwrap()
                .is_none()
        );
    }

    /// A U section 10 wide and high, 2 thick, extruded by 5: one floor concave with both arms. Each
    /// arm is a term only where the floor's side and the other arm's are dropped together, which no
    /// least choice does; without those the reading, by terms or by pieces, is lost.
    #[test]
    fn a_u_section_is_read_by_its_arms() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let whole = block(&at(0.0, 0.0, 0.0), [10.0, 10.0, 5.0].map(mm), &mut cx).unwrap();
        let slot = block(&at(2.0, 2.0, -1.0), [6.0, 9.0, 7.0].map(mm), &mut cx).unwrap();
        let body = boolean(&whole.body, &slot.body, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let shut = BTreeSet::new();
        let read = read(
            &body,
            &shut,
            (-0.5, Reach::Few),
            Samples::of,
            &mut 0,
            &mut cx,
        )
        .unwrap()
        .unwrap();
        assert_eq!((read.pairs.len(), read.kept.len()), (2, 3));
        assert_eq!(
            (
                choices(&read.pairs).len(),
                least(&read.pairs).unwrap().len()
            ),
            (4, 2)
        );
        assert!(plane_pieces(&body, &shut, -0.5, &mut cx).unwrap().is_some());
        let made = by_terms(&body, &shut, Outer::own(&body, &shut), -0.5, &mut cx)
            .unwrap()
            .unwrap();
        // the section less the U 1 thick inside it, 4 long
        let want = (100.0 - 48.0) * 5.0 - (9.0 * 9.0 - 7.0 * 8.0) * 4.0;
        assert!(
            (vol(&made.body) - want).abs() < 1e-9 * want,
            "{}",
            vol(&made.body)
        );
        // and only a body it does not read is read for more
        let more = by_more_terms(&body, &shut, Outer::own(&body, &shut), -0.5, &mut cx);
        assert!(more.unwrap().is_none());
    }

    /// The union of blocks from `z = 0` to `high` over the rectangles `[x0, y0, x1, y1]`.
    fn stepped(over: &[[f64; 4]], high: f64, cx: &mut Cx<'_>) -> Brep {
        let mut all: Option<Brep> = None;
        for &[x0, y0, x1, y1] in over {
            let one = block(&at(x0, y0, 0.0), [x1 - x0, y1 - y0, high].map(mm), cx)
                .unwrap()
                .body;
            all = Some(match all {
                None => one,
                Some(b) => boolean(&b, &one, BooleanOp::Union, cx).unwrap().body,
            });
        }
        all.unwrap()
    }

    /// The plane face of `body` with the outward normal `n` at `n . p = d`.
    fn on_plane(body: &Brep, n: Vec3, d: f64) -> FaceId {
        let tol = 1e-9;
        body.faces()
            .find(|f| {
                matches!(side_of(*f), Some(Side::Plane { p, n: m })
                    if (m - n).length() < tol && (p.to_vec().dot(n) - d).abs() < tol)
            })
            .unwrap()
            .id()
    }

    /// Terms that cover a body need not, moved, make the whole cavity. A section 6 wide and high
    /// with a stub above and one below: its middle, from x = 2 to 5 and y = 1 to 5, takes a wall of
    /// 1.125 and leaves a cavity of 0.75 by 1.75, but no term holds both x <= 5 and y <= 5, which
    /// meet in a concave edge. The least terms cover the body and their cavity is 0.75 by 0.75: a
    /// shell a block too heavy, had the cavity no proof of its own.
    #[test]
    fn a_cavity_the_terms_leave_a_part_of_is_not_taken() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let body = stepped(
            &[
                [2.0, 2.0, 6.0, 5.0],
                [0.0, 1.0, 5.0, 2.0],
                [3.0, 0.0, 5.0, 6.0],
            ],
            5.0,
            &mut cx,
        );
        let shut = BTreeSet::new();
        // read as the terms' union it is, with more than four pairs
        let more = |t: f64, cx: &mut Cx<'_>| {
            let outer = Outer::own(&body, &shut);
            by_more_terms(&body, &shut, outer, t, cx).unwrap()
        };
        let reading = read(
            &body,
            &shut,
            (-1.125, Reach::More),
            Samples::of,
            &mut 0,
            &mut cx,
        );
        let reading = reading.unwrap().unwrap();
        assert!(reading.pairs.len() > MAX_CONCAVE, "{:?}", reading.pairs);
        let before = cx.scratch.unreported();
        assert!(more(-1.125, &mut cx).is_none());
        assert!(cx.scratch.unreported() > before, "its work is noted");
    }

    /// The same where no edge tells it: two slabs crossed by a third block, where each edge of the
    /// cavity the terms make is of two sides that meet alike in the body, but at a corner three
    /// sides meet that do not meet in one of the body's.
    #[test]
    fn a_cavity_with_a_corner_the_body_has_not_is_not_taken() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let mut body: Option<Brep> = None;
        for (lo, size) in [
            ([1.0, 0.0, 1.0], [2.0, 4.0, 2.0]),
            ([1.0, 0.0, 1.0], [3.0, 3.0, 1.0]),
            ([3.0, 1.0, 0.0], [1.0, 2.0, 3.0]),
        ] {
            let one = block(&at(lo[0], lo[1], lo[2]), size.map(mm), &mut cx)
                .unwrap()
                .body;
            body = Some(match body {
                None => one,
                Some(b) => boolean(&b, &one, BooleanOp::Union, &mut cx).unwrap().body,
            });
        }
        let body = body.unwrap();
        let shut = BTreeSet::new();
        let how = (-0.75, Reach::More);
        let reading = read(&body, &shut, how, Samples::of, &mut 0, &mut cx).unwrap();
        assert!(reading.is_some(), "its terms cover it");
        let made = by_more_terms(&body, &shut, Outer::own(&body, &shut), -0.75, &mut cx);
        assert!(made.unwrap().is_none());
    }

    /// A stair whose upper riser is open and whose lower one, half as far out as the wall is
    /// thick, is closed: a term that holds both ends, once the closed one is moved and the open one
    /// is not, before the opening, and would wall it up.
    #[test]
    fn an_opening_a_closed_riser_beside_it_would_wall_up_is_not_taken() {
        let doc = Document::default();
        let mut p = PlainCx::new();
        let mut cx = p.cx(&doc);
        let body = stepped(
            &[
                [0.0, 0.0, 6.0, 2.0],
                [0.0, 0.0, 3.5, 5.0],
                [0.0, 0.0, 3.0, 8.0],
            ],
            5.0,
            &mut cx,
        );
        let x = Vec3::new(1.0, 0.0, 0.0);
        for (riser, built) in [(3.0, false), (6.0, true)] {
            let open = BTreeSet::from([on_plane(&body, x, riser)]);
            let shut = BTreeSet::new();
            // the riser at 6 holds the whole body: main's reading takes it, and not this one
            let few = by_terms(&body, &open, Outer::own(&body, &open), -1.0, &mut cx);
            let more = by_more_terms(&body, &open, Outer::own(&body, &open), -1.0, &mut cx);
            assert_eq!(few.unwrap().is_some(), built, "{riser}");
            assert!(more.unwrap().is_none(), "{riser}");
            assert!(
                read(
                    &body,
                    &shut,
                    (-1.0, Reach::Few),
                    Samples::of,
                    &mut 0,
                    &mut cx
                )
                .unwrap()
                .is_some()
            );
        }
    }

    /// Two cylinders whose overlap is thinner than the resolution have parted for the wider
    /// reading, one of just the resolution stays (D190), wherever they stand and are turned to.
    #[test]
    fn an_overlap_under_the_resolution_has_parted() {
        let tol = 1e-5;
        for far in [0.0, 1.0e3, -3.0e4] {
            for z in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.3, -0.5, 0.8)] {
                let f = frame_along(Point3::new(far, -0.7 * far, 0.3 * far), z).unwrap();
                let bar = |x: f64, r0: f64| Side::Round {
                    o: f.origin() + f.x().as_vec() * x + f.z().as_vec() * (3.0 * x),
                    z: f.z().as_vec(),
                    r0,
                    k: 0.0,
                    inside: true,
                    own: None,
                };
                let slack = 64.0 * f64::EPSILON * (far.abs() * 1.3 + 100.0);
                for (over, apart) in [(-0.1, true), (0.0, true), (0.5, true), (0.99, true)]
                    .into_iter()
                    .chain([(1.0, false), (1.01, false), (2.0, false)])
                {
                    let (a, b) = (bar(0.0, 11.0), bar(20.0 - over * tol, 9.0));
                    assert_eq!(parted(a, b, slack - tol), apart, "{over} at {far} {z:?}");
                    // main's reading takes a touch for no parting
                    assert!(!parted(a, b, tol), "{over} at {far} {z:?}");
                }
            }
        }
    }

    /// The covers are the pairs' own, however the sides are numbered, at the limit too; every
    /// grant below the need runs out, and a stop is seen.
    #[test]
    fn the_covers_do_not_depend_on_the_numbering() {
        // 2^4 covers of five pairs, and one side more: 24
        let at_limit = [(0, 1), (0, 2), (3, 4), (5, 6), (7, 8)];
        let past = [(0, 1), (1, 2), (2, 3), (4, 5), (6, 7), (8, 9)];
        assert_eq!(least(&at_limit).unwrap().len(), 16);
        assert!(least(&past).is_none());
        for turn in 1..10 {
            let to = |v: usize| (v * 7 + turn) % 10;
            let named = |p: &[(usize, usize)]| -> Vec<(usize, usize)> {
                let mut p: Vec<_> = p
                    .iter()
                    .map(|&(a, b)| (to(a).min(to(b)), to(a).max(to(b))))
                    .collect();
                p.sort_unstable();
                p
            };
            let want = least(&at_limit).unwrap();
            let want = want.iter().map(|c| c.iter().map(|&v| to(v)).collect());
            assert_eq!(least(&named(&at_limit)), Some(want.collect()));
            assert!(least(&named(&past)).is_none());
        }
        let stop = Stop::new();
        let mut whole = Budget::unlimited();
        covers(&at_limit, MAX_TERMS, &mut whole, &stop).unwrap();
        for grant in 0..whole.used() {
            let short = covers(&at_limit, MAX_TERMS, &mut Budget::new(grant), &stop);
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{grant}");
        }
        stop.set();
        let halted = covers(&at_limit, MAX_TERMS, &mut Budget::unlimited(), &stop);
        assert!(matches!(halted, Err(OffsetError::Stopped)));
    }

    /// [`covers`] up to [`MAX_TERMS`].
    fn least(pairs: &[(usize, usize)]) -> Option<BTreeSet<BTreeSet<usize>>> {
        covers(pairs, MAX_TERMS, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    #[test]
    fn minimal_vertex_covers_collapse_bipartite_and_respect_limit() {
        // Empty graph -> single empty cover.
        assert_eq!(least(&[]), Some(BTreeSet::from([BTreeSet::new()])));
        // Single edge -> two singleton covers.
        let one = least(&[(0, 1)]).unwrap();
        assert_eq!(one.len(), 2);
        assert!(one.contains(&BTreeSet::from([0])));
        assert!(one.contains(&BTreeSet::from([1])));
        // Two joined bars: 7 concave pairs across {0,2,4} and {1,3,5}.
        let two_bars = [(0, 1), (2, 3), (4, 5), (0, 5), (1, 4), (0, 3), (1, 2)];
        let got = least(&two_bars).unwrap();
        assert!(got.contains(&BTreeSet::from([0, 2, 4])));
        assert!(got.contains(&BTreeSet::from([1, 3, 5])));
        for c in &got {
            assert!(
                two_bars
                    .iter()
                    .all(|&(a, b)| c.contains(&a) || c.contains(&b))
            );
            for &x in c {
                let mut smaller = c.clone();
                smaller.remove(&x);
                assert!(
                    two_bars
                        .iter()
                        .any(|&(a, b)| !smaller.contains(&a) && !smaller.contains(&b)),
                    "non-minimal cover {c:?}"
                );
            }
        }
        // Exceeding limit returns None.
        let five_disjoint = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)];
        assert!(least(&five_disjoint).is_none());
        // However many covers there are, no more than the limit are looked for.
        let many: Vec<(usize, usize)> = (0..20).map(|i| (2 * i, 2 * i + 1)).collect();
        assert!(least(&many).is_none());
    }
}
