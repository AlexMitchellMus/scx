// Written for solidcorex. Apache-2.0.
//! Fillets found and taken off (research 78 LO6, ruling B): [`identify`] reads the chain of
//! rounds through a face, [`remove`] deletes chains with the gap closed by their supports.
//! One entry: research 80's `BL19` widens it with stored blend definitions and `BL4`'s
//! certificate ([`Identified`] grows a variant), and adds no second API.
//!
//! **What a round is (by predicate, on the body alone).** A face is a *round* when:
//!
//! 1. its surface is a cylinder, a cone or a torus;
//! 2. its *rails* are the edges along the spine: on a cylinder or a cone every line edge (a
//!    line on either is a ruling), on a torus every circle coaxial with it (a parallel), unless
//!    the face across is on the same surface (a split wall, transverse here). Each
//!    rail's other face is a *support*, and the face is proved tangent to it all along the
//!    rail (`scx_bodyq::tangent_all_along` within [`TANGENT_ANGLE`]; refuted is
//!    [`NotAFillet::NotTangent`], undecided [`NotAFillet::TangencyUndecided`]);
//! 3. the rails sit at exactly two places across the section (the angle about the axis on a
//!    cylinder or cone, the tube's angle on a torus): its two sides;
//! 4. the section the face spans from one side to the other, read from the side the face
//!    lies on at a rail (left of the rail's use seen from the surface's front), is less than
//!    half a turn: a round replaces an edge where its supports meet at an angle, and supports
//!    a half turn apart (a slot's end) or a face wrapping further meet nowhere
//!    ([`NotAFillet::FullRound`]).
//!
//! Every other edge is *transverse*. A face is a *ball* (a vertex round) when its surface is a
//! sphere and across every one of its edges it is tangent to a round of its own radius.
//!
//! **The chain.** From a round or a ball, the walk crosses each transverse edge whose other
//! face is a round or a ball and *joins* it: a smooth join (tangent across the edge), a turn
//! (two rounds of one radius sharing a support, meeting in a mitre), or a ball of the round's
//! radius. A transverse edge to any other face is an *end*. The chain is every face the walk
//! reaches, in ascending id order, so the same chain comes back from any of its faces; it is
//! *closed* when no round in it has an end (a ring, a loop of turns). A ring needs no class of
//! its own (the pin's `RingFilletRemoval`).
//!
//! **What is not ported.** The pin's `identify_fillet` fits circles through iso curves and
//! cross sections (a sampled fit with a `9999` sentinel, `identify_fillet.rs:508`); it has no
//! caller in ops or the app. Here the analytic kinds are read exactly; a NURBS or procedural
//! face is [`NotAFillet::Kind`] until `BL19` reads stored definitions.
//!
//! **Removal** is [`delete_faces`](crate::delete_faces) (`LO5`) over every face of the chains:
//! the supports close the gap at their closed-form meet. What `LO5` does not close comes back
//! with its own typed cause.
//!
//! The cost of [`identify`] is the tangency proofs: one per rail of each face reached and of
//! each round met across a transverse edge, and one per transverse edge between two rounds;
//! faces that are not curved analytic kinds cost none.

use core::f64::consts::{PI, TAU};
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::delete::{Deleted, delete_faces};
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::motion::TANGENT_ANGLE;
use crate::replace::absent;

/// What [`identify`] found: a chain, or why the face is not a fillet. Never `None` (R14).
#[derive(Debug, Clone, PartialEq)]
pub enum Recognised<T> {
    /// The face is a fillet; its chain.
    Found(T),
    /// The face is not a fillet, and why.
    NotRecognised {
        /// The reason.
        why: NotAFillet,
    },
}

/// Why a face is not a fillet (the module docs' predicate).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum NotAFillet {
    /// Its surface is not a cylinder, cone, torus or sphere (planes, NURBS and procedural
    /// faces; stored blend definitions are research 80's `BL19`).
    Kind,
    /// Its rails do not reach both sides of a section: none, or all at one place.
    NoRails,
    /// Its rails sit at more than two places across the section.
    RailsOffTwoSides,
    /// The face is not tangent to its support across this rail (refuted by proof).
    NotTangent {
        /// The rail.
        edge: EdgeId,
    },
    /// The tangency proof could not decide this edge within its budget or to rounding.
    TangencyUndecided {
        /// The edge.
        edge: EdgeId,
    },
    /// The section from one side to the other is half a turn or more: the supports do not
    /// meet in an edge the round could have replaced.
    FullRound {
        /// The section's angle, radians.
        span: f64,
    },
    /// A sphere that is not tangent, across this edge, to a round of its radius.
    BallOffRound {
        /// The edge.
        edge: EdgeId,
    },
}

/// A round's kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum RoundKind {
    /// A constant round along a line.
    Cylinder,
    /// A round whose radius runs linearly along a line.
    Cone,
    /// A constant round along a circle.
    Torus,
    /// A vertex round joining chains.
    Sphere,
}

/// How a chain was recognised.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Identified {
    /// By the module's exact predicates on the body (step 8). Research 80's `BL19` adds
    /// stored definitions and certified recognition.
    ByPredicate,
}

/// A chain of rounds (and the balls joining them), as [`identify`] reads it.
#[derive(Debug, Clone, PartialEq)]
pub struct FilletChain {
    faces: Vec<FaceId>,
    kinds: Vec<RoundKind>,
    closed: bool,
    how: Identified,
}

impl FilletChain {
    /// The faces, ascending.
    #[must_use]
    pub fn faces(&self) -> &[FaceId] {
        &self.faces
    }

    /// Each face's kind, in the order of [`FilletChain::faces`].
    #[must_use]
    pub fn kinds(&self) -> &[RoundKind] {
        &self.kinds
    }

    /// Whether no round of the chain ends on another face (a ring, a loop of turns).
    #[must_use]
    pub const fn closed(&self) -> bool {
        self.closed
    }

    /// How it was recognised.
    #[must_use]
    pub const fn how(&self) -> Identified {
        self.how
    }
}

/// The chain of rounds through `face` (the module docs), or why `face` is not a fillet.
/// A read: the body is not changed.
///
/// # Errors
///
/// - Refused: [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoFace`].
/// - [`LocalError::Stopped`] when the stop flag is set; a tangency proof that runs out of
///   budget is [`NotAFillet::TangencyUndecided`], not an error.
/// - [`LocalDefect::Tangency`] when a proof refuses an edge of a valid body.
pub fn identify(
    body: &Brep,
    face: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Recognised<FilletChain>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if body.face(face).is_none() {
        return Err(LocalRefusal::NoFace(face).into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut r = Reader {
        body,
        zone: body.resolution().zone().mm(),
        budget: cx.budget(),
        cx,
        local: BTreeMap::new(),
        tangent: BTreeMap::new(),
    };
    let first = r.local(face)?;
    if let Local::Not(why) = first {
        return Ok(Recognised::NotRecognised { why });
    }
    let mut seen: BTreeMap<FaceId, RoundKind> = BTreeMap::new();
    let mut todo = vec![face];
    let mut closed = true;
    while let Some(f) = todo.pop() {
        if seen.contains_key(&f) {
            continue;
        }
        match r.local(f)? {
            Local::Round(round) => {
                seen.insert(f, round.kind);
                for &(e, g) in &round.transverse {
                    if r.joins(&round, e, g)? {
                        todo.push(g);
                    } else {
                        closed = false;
                    }
                }
            }
            Local::Ball { rounds, .. } => {
                seen.insert(f, RoundKind::Sphere);
                todo.extend(rounds);
            }
            // Never: a face is pushed only once it is known to be a round or a ball.
            Local::Not(_) => {}
        }
    }
    let (faces, kinds) = seen.into_iter().unzip();
    Ok(Recognised::Found(FilletChain {
        faces,
        kinds,
        closed,
        how: Identified::ByPredicate,
    }))
}

/// `body` with every face of `chains` deleted and the gap closed by their supports: `LO5`'s
/// [`delete_faces`](crate::delete_faces) over the union of the chains' faces. The chains are
/// [`identify`]'s on this body.
///
/// # Errors
///
/// As [`delete_faces`](crate::delete_faces): no chain or no face is
/// [`LocalRefusal::NoFaces`]; a gap the supports do not close is its typed refusal or cause.
pub fn remove(
    body: &Brep,
    chains: &[FilletChain],
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, LocalError> {
    let faces: BTreeSet<FaceId> = chains
        .iter()
        .flat_map(|c| c.faces.iter().copied())
        .collect();
    let faces: Vec<FaceId> = faces.into_iter().collect();
    delete_faces(body, &faces, cx)
}

/// One face read on its own.
#[derive(Debug, Clone)]
enum Local {
    Round(Round),
    Ball { radius: f64, rounds: Vec<FaceId> },
    Not(NotAFillet),
}

#[derive(Debug, Clone)]
struct Round {
    kind: RoundKind,
    /// The constant radius (none for a cone).
    radius: Option<f64>,
    /// The support faces of each side.
    supports: BTreeSet<FaceId>,
    /// Each transverse edge and its other face.
    transverse: Vec<(EdgeId, FaceId)>,
}

/// How the section angle is read on a round's surface.
#[derive(Clone, Copy)]
enum Axial {
    /// The angle about the frame's axis (a cylinder or a cone).
    About(Frame),
    /// The tube's angle on a torus of this major radius.
    Tube(Frame, f64),
}

impl Axial {
    /// The section angle of `p`, in `(-pi, pi]`.
    fn angle(&self, p: Point3) -> f64 {
        match *self {
            Self::About(f) => {
                let d = p - f.origin();
                fmath::atan2(d.dot(f.y().as_vec()), d.dot(f.x().as_vec()))
            }
            Self::Tube(f, big) => {
                let d = p - f.origin();
                let h = d.dot(f.z().as_vec());
                let rho = (d - f.z().as_vec() * h).length();
                fmath::atan2(h, rho - big)
            }
        }
    }

    /// The unit direction in which the section angle grows at `p`.
    fn grows(&self, p: Point3) -> Vec3 {
        match *self {
            Self::About(f) => {
                let d = p - f.origin();
                let z = f.z().as_vec();
                z.cross(d - z * d.dot(z))
            }
            Self::Tube(f, _) => {
                let d = p - f.origin();
                let z = f.z().as_vec();
                let flat = d - z * d.dot(z);
                let out = flat * (1.0 / flat.length());
                let theta = self.angle(p);
                z * fmath::cos(theta) - out * fmath::sin(theta)
            }
        }
    }
}

struct Reader<'b, 'c, 'd> {
    body: &'b Brep,
    zone: f64,
    budget: Budget,
    cx: &'c mut Cx<'d>,
    local: BTreeMap<FaceId, Local>,
    tangent: BTreeMap<EdgeId, Result<(), NotAFillet>>,
}

impl Reader<'_, '_, '_> {
    /// Whether the faces across `e` are tangent all along it: `Ok(())`, or the reason not.
    fn tangent(&mut self, e: EdgeId) -> Result<Result<(), NotAFillet>, LocalError> {
        if let Some(t) = self.tangent.get(&e) {
            return Ok(t.clone());
        }
        let t = match tangent_all_along(self.body, e, TANGENT_ANGLE, &mut self.budget, self.cx.stop)
        {
            Ok(Tangency::Tangent { .. }) => Ok(()),
            Ok(Tangency::NotTangent { .. }) => Err(NotAFillet::NotTangent { edge: e }),
            Ok(_) | Err(BodyqError::Exhausted { .. }) => {
                Err(NotAFillet::TangencyUndecided { edge: e })
            }
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(other) => return Err(LocalDefect::Tangency(other).into()),
        };
        self.tangent.insert(e, t.clone());
        Ok(t)
    }

    /// The face read on its own, memoised.
    fn local(&mut self, f: FaceId) -> Result<Local, LocalError> {
        if let Some(l) = self.local.get(&f) {
            return Ok(l.clone());
        }
        let l = self.read(f)?;
        self.local.insert(f, l.clone());
        Ok(l)
    }

    fn read(&mut self, f: FaceId) -> Result<Local, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let surface = face.surface().clone();
        let (kind, radius, axial) = match &surface {
            Surface::Cylinder(c) => (
                RoundKind::Cylinder,
                Some(c.radius().mm()),
                Axial::About(*c.frame()),
            ),
            Surface::Cone(c) => (RoundKind::Cone, None, Axial::About(*c.frame())),
            Surface::Torus(t) => (
                RoundKind::Torus,
                Some(t.minor().mm()),
                Axial::Tube(*t.frame(), t.major().mm()),
            ),
            Surface::Sphere(s) => return self.ball(f, s.radius().mm()),
            _ => return Ok(Local::Not(NotAFillet::Kind)),
        };
        let reach = radius.unwrap_or(1.0).max(self.zone);
        let tol = self.zone / reach;
        // (angle, inward growth sign) of each rail, and the transverse edges.
        let mut rails: Vec<(EdgeId, f64, f64)> = Vec::new();
        let mut supports = BTreeSet::new();
        let mut transverse = Vec::new();
        for u in face.uses() {
            let rec = u.record();
            let e = rec.edge;
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            let others: Vec<FaceId> = edge.fins().map(|x| x.face).filter(|&g| g != f).collect();
            let [g] = others[..] else {
                // A seam (the face on both sides) or an edge of a sheet's boundary.
                continue;
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let across = self.body.face(g).ok_or_else(|| absent(g.into()))?.surface();
            if !is_rail(&surface, curve, self.zone) || same_surface(&surface, across, self.zone) {
                transverse.push((e, g));
                continue;
            }
            let t = interval.mid();
            let jet = curve.jet::<1>(t, Approach::Above);
            let p = jet.point;
            let UseGeom::Pcurve { curve: pc, .. } = &rec.geom else {
                continue;
            };
            let uv = pc.point(t);
            let Some(n) = surface.normal(uv, [Approach::Above; 2]) else {
                continue;
            };
            let along = match rec.sense {
                Sense::Forward => jet.d[0],
                Sense::Reversed => -jet.d[0],
            };
            // The face lies on the left of its use seen from the surface's front.
            let inward = n.as_vec().cross(along);
            let sign = inward.dot(axial.grows(p));
            if let Err(why) = self.tangent(e)? {
                return Ok(Local::Not(why));
            }
            rails.push((e, axial.angle(p), sign));
            supports.insert(g);
        }
        let Some(&(_, a, sign)) = rails.first() else {
            return Ok(Local::Not(NotAFillet::NoRails));
        };
        let near = |x: f64, y: f64| {
            let d = (x - y).rem_euclid(TAU);
            d.min(TAU - d) <= tol
        };
        let mut b = None;
        for &(_, x, _) in &rails {
            if near(x, a) {
                continue;
            }
            match b {
                None => b = Some(x),
                Some(y) if near(x, y) => {}
                Some(_) => return Ok(Local::Not(NotAFillet::RailsOffTwoSides)),
            }
        }
        let Some(b) = b else {
            return Ok(Local::Not(NotAFillet::NoRails));
        };
        let span = if sign >= 0.0 {
            (b - a).rem_euclid(TAU)
        } else {
            (a - b).rem_euclid(TAU)
        };
        if span >= PI - tol {
            return Ok(Local::Not(NotAFillet::FullRound { span }));
        }
        Ok(Local::Round(Round {
            kind,
            radius,
            supports,
            transverse,
        }))
    }

    /// A sphere of `radius` read as a ball: tangent across every edge to a round of its
    /// radius.
    fn ball(&mut self, f: FaceId, radius: f64) -> Result<Local, LocalError> {
        let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
        let mut across = Vec::new();
        for u in face.uses() {
            let e = u.record().edge;
            let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
            if matches!(edge.shape(), EdgeShape::Collapsed) {
                continue;
            }
            let others: Vec<FaceId> = edge.fins().map(|x| x.face).filter(|&g| g != f).collect();
            if let [g] = others[..] {
                across.push((e, g));
            }
        }
        if across.is_empty() {
            return Ok(Local::Not(NotAFillet::Kind));
        }
        let mut rounds = Vec::new();
        for (e, g) in across {
            let fits = match self.local(g)? {
                Local::Round(r) => r.radius.is_some_and(|x| (x - radius).abs() <= self.zone),
                _ => false,
            };
            if !fits {
                return Ok(Local::Not(NotAFillet::BallOffRound { edge: e }));
            }
            if self.tangent(e)?.is_err() {
                return Ok(Local::Not(NotAFillet::BallOffRound { edge: e }));
            }
            rounds.push(g);
        }
        Ok(Local::Ball { radius, rounds })
    }

    /// Whether the chain runs on from `round` across its transverse edge `e` into `g`.
    fn joins(&mut self, round: &Round, e: EdgeId, g: FaceId) -> Result<bool, LocalError> {
        match self.local(g)? {
            Local::Not(_) => Ok(false),
            Local::Ball { radius, .. } => Ok(round
                .radius
                .is_some_and(|r| (r - radius).abs() <= self.zone)),
            Local::Round(other) => {
                let same = match (round.radius, other.radius) {
                    (Some(a), Some(b)) => (a - b).abs() <= self.zone,
                    _ => false,
                };
                if same && !round.supports.is_disjoint(&other.supports) {
                    return Ok(true);
                }
                Ok(self.tangent(e)?.is_ok())
            }
        }
    }
}

/// Whether `a` and `b` are one cylinder, torus or sphere to within `zone` (a surface split
/// into faces, as a round hole's wall is). Cones are never taken as one here.
fn same_surface(a: &Surface, b: &Surface, zone: f64) -> bool {
    let coaxial = |fa: &Frame, fb: &Frame, reach: f64| {
        let z = fa.z().as_vec();
        let off = fb.origin() - fa.origin();
        fa.z().as_vec().cross(fb.z().as_vec()).length() * reach.max(1.0) <= zone
            && (off - z * off.dot(z)).length() <= zone
    };
    let near = |x: f64, y: f64| (x - y).abs() <= zone;
    match (a, b) {
        (Surface::Cylinder(x), Surface::Cylinder(y)) => {
            let r = x.radius().mm();
            near(r, y.radius().mm()) && coaxial(x.frame(), y.frame(), r)
        }
        (Surface::Torus(x), Surface::Torus(y)) => {
            let r = x.major().mm() + x.minor().mm();
            near(x.major().mm(), y.major().mm())
                && near(x.minor().mm(), y.minor().mm())
                && coaxial(x.frame(), y.frame(), r)
                && (y.frame().origin() - x.frame().origin()).length() <= zone
        }
        (Surface::Sphere(x), Surface::Sphere(y)) => {
            near(x.radius().mm(), y.radius().mm())
                && (y.frame().origin() - x.frame().origin()).length() <= zone
        }
        _ => false,
    }
}

/// Whether an edge on a face of `surface` runs along its spine: a line on a cylinder or a
/// cone (a ruling), a circle coaxial with a torus (a parallel).
fn is_rail(surface: &Surface, curve: &Curve, zone: f64) -> bool {
    match (surface, curve) {
        (Surface::Cylinder(_) | Surface::Cone(_), Curve::Line(_)) => true,
        (Surface::Torus(t), Curve::Circle(c)) => {
            let (tf, cf) = (t.frame(), c.frame());
            let z = tf.z().as_vec();
            let off = cf.origin() - tf.origin();
            let tilt = cf.z().as_vec().cross(z).length();
            let from_axis = (off - z * off.dot(z)).length();
            tilt * c.radius().mm() <= zone && from_axis <= zone
        }
        _ => false,
    }
}
