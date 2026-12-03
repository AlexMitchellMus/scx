// Written for solidcorex. Apache-2.0.
//! The bead along a curved joint, or a straight one beside a curved face (row `LP1a`, the
//! pin's foot blend #15129, `blend::foot_blend`).
//!
//! At each station `t` of the joint (its point `R`, unit tangent `e`) each toe is the point
//! of its face's surface in the plane through `R` square to `e`, at the leg `z` from `R`, on
//! the face's side: Newton on `F1 = (P - R) · e`, `F2 = |P - R|² - z²` in the surface's
//! parameters ([`newton`]), from the point `R + b z` dropped on the surface (`b` the
//! direction into the face there) and then from the previous station's toe. The section at
//! a station is the chord between the toes, or the circular arc of the asked sagitta over
//! it ([`BeadArc`]), as rational rows across.
//!
//! The crown is one net through the stations' rows: each column's homogeneous points
//! interpolated cubic along the joint at the stations ([`net_through_rows`]), checked at
//! the midpoints between the stations against a station solved there (both toes and the
//! section's middle), the stations doubled until it holds to 0.01 mm. Its two sides are the
//! toes' curves. Each side face lies on its face's own surface between the joint, the toe's
//! curve and the rungs at the segment's ends (the surface's section in the station plane, a
//! line on a plane, else a cubic through toes at shares of the leg, checked against the
//! surface). An open joint is capped by plane ends; a closed one is built in four
//! segments, a ring. The body is laid out by [`scx_make::spline_body`] (the pin's one-face
//! construction of a strip, PF110 #25235, is its fitted loops). The toes' curves and the
//! rungs off a plane lie off their faces between the stations: they are recorded sampled to
//! the fit, owed [`Owed::FootNet`]; the pin's certified nets and its enclosed sagitta bound
//! are not ported. The toes are proved over each segment before its stations are solved
//! (row `FB-b`, the [`proof`] module), and every station of the segment solves its feet from
//! the proved pieces ([`Joint::piece_foot`]).
//!
//! The sagitta is read at 32 check stations ([`Joint::check_stations`]): each station's
//! bound, the least of them, as the pin's `sagitta_fit` reads it. An arc is made only on
//! supports where that bound keeps it off the surface ([`Joint::arc_unproved`]): a plane the
//! other toe rises off, or the outside of a cylinder, a cone or a sphere.

use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, FaceSide, UvSide};
use scx_curve::{Circle, Curve, Line};
use scx_make::{BodyKind, SplineBody, SplineEdge, SplineFace, spline_body};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use crate::bead::{Bead, BeadFaces, Joint as Asked};
use crate::error::{BeadDefect, BeadError, BeadRefusal, BeadUnsupported};
use crate::section::{Crown, Legs};

/// Newton's steps per toe before it is given up (the pin's `NEWTON_STEPS`).
mod proof;

use proof::SegmentProof;

const NEWTON_STEPS: usize = 40;
/// The fit the crown net and the rungs are built to, mm (the pin's `WELD_FIT_TOLERANCE`):
/// checked at samples, not proved.
const FIT: f64 = 0.01;
/// Doublings of the net's stations before it is given up (the pin's `REFINEMENTS`).
const REFINEMENTS: usize = 9;
/// The segments a closed joint's ring is built in, each face under a turn.
const CLOSED_SEGMENTS: usize = 4;
/// A rung's first toes, doubled up to [`RUNG_POINTS_CAP`].
const RUNG_POINTS: usize = 4;
/// A rung's most toes.
const RUNG_POINTS_CAP: usize = 64;
/// The check stations the sagitta and the toes are read at, at least.
const CHECK_STATIONS: usize = 32;
/// The stations the inside corner is read at: `i / 10` of the joint, `i` 1 to 9.
const CORNER_STATIONS: usize = 10;

/// One of the joint's faces as the toes read it.
struct Support<'a> {
    /// The part the face is of.
    body: &'a Brep,
    face: FaceId,
    surface: &'a Surface,
    domain: UvDomain,
    /// `+1` where the face lies on the left of the joint's direction about the surface's
    /// natural normal (`n × e` points into it), else `-1`.
    side: f64,
    /// The face's material is on its surface's front (the natural normal's) side.
    solid_front: bool,
    /// The leg on it, mm.
    leg: f64,
}

/// The joint read from the edge.
struct Joint<'a> {
    /// The joint's edge; `None` for a joint between two faces ([`bead_between`]).
    edge: Option<EdgeId>,
    curve: &'a Curve,
    lo: f64,
    hi: f64,
    /// The edge starts and ends at one vertex over its whole curve: a ring.
    closed: bool,
    supports: [Support<'a>; 2],
    /// The interval's ends and the curve's knots between them.
    breaks: Vec<f64>,
    /// The proof the fitted edges owe.
    owed: Owed,
}

/// A station: the joint's point and unit tangent at `t`, each toe and its surface
/// parameters, and the joint's point's parameters on each surface.
#[derive(Debug, Clone, Copy)]
struct Station {
    root: Point3,
    tangent: Vec3,
    feet: [Point3; 2],
    uv: [Point2; 2],
    root_uv: [Point2; 2],
}

/// Why a toe was not found.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Miss {
    /// The surface has no toe there: Newton reached the other branch, a singular point, or
    /// the surface's rim.
    NoToe,
    /// Newton did not settle.
    NotConverged {
        residual: f64,
        step: f64,
        tolerance: f64,
    },
    /// The joint's point did not place on the surface, or its normal is not defined there.
    Stage,
    /// Solved from a proved piece ([`Joint::piece_foot`]): no piece covers the station, or
    /// the foot found is not the one the proof holds.
    NotProved,
}

/// Newton's end.
enum Newton {
    Found(Point3, Point2),
    WrongSide,
    Singular,
    NotConverged {
        residual: f64,
        step: f64,
        uv: Point2,
    },
}

/// A station's section as homogeneous rows across: the chord's two toes, or the arc's five
/// rows, `[x w, y w, z w, w]`.
type Row = Vec<[f64; 4]>;

/// The circular arc over a station's chord ([`foot`](self) module), in the station's plane.
struct BeadArc {
    centre: Point3,
    radius: f64,
    x: Vec3,
    y: Vec3,
    turn: f64,
}

impl BeadArc {
    /// The arc from `f1` to `f2` at `sagitta` (signed, positive convex), bulging along
    /// `convex` for a positive one, in the plane square to `along`; `None` for toes that
    /// meet or a `convex` along the chord or the edge.
    fn new(f1: Point3, f2: Point3, along: Vec3, convex: Vec3, sagitta: f64) -> Option<Self> {
        let chord = f2 - f1;
        let c_len = chord.length();
        let h = sagitta.abs();
        if !(c_len > 0.0 && h > 0.0) {
            return None;
        }
        let radius = (0.25 * c_len * c_len + h * h) / (2.0 * h);
        let turn = 4.0 * fmath::atan(2.0 * h / c_len);
        let c = chord.normalized()?.as_vec();
        let n = along.normalized()?.as_vec();
        let side = convex - c * convex.dot(c) - n * convex.dot(n);
        let toward = side.normalized()?.as_vec();
        let apex = f1 + chord * 0.5 + toward * sagitta;
        let centre = apex - toward * (sagitta.signum() * radius);
        let x = (f1 - centre).normalized()?.as_vec();
        let to_apex = apex - centre;
        let y = (to_apex - x * to_apex.dot(x)).normalized()?.as_vec();
        (radius.is_finite() && turn.is_finite()).then_some(Self {
            centre,
            radius,
            x,
            y,
            turn,
        })
    }

    fn point(&self, t: f64) -> Point3 {
        let (s, c) = fmath::sin_cos(t);
        self.centre + self.x * (self.radius * c) + self.y * (self.radius * s)
    }

    /// Two rational quadratic pieces, toe to apex to toe: `[toe, corner, apex, corner, toe]`
    /// with weights `[1, w, 1, w, 1]`, `w = cos(turn / 4)`.
    fn rows(&self) -> Row {
        let half = 0.5 * self.turn;
        let w = fmath::cos(0.5 * half);
        let corner = |t: f64| {
            let (s, c) = fmath::sin_cos(t);
            self.centre + (self.x * c + self.y * s) * (self.radius / w)
        };
        let h = |p: Point3, w: f64| [p.x * w, p.y * w, p.z * w, w];
        vec![
            h(self.point(0.0), 1.0),
            h(corner(0.5 * half), w),
            h(self.point(half), 1.0),
            h(corner(1.5 * half), w),
            h(self.point(self.turn), 1.0),
        ]
    }

    /// The arc as an exact circle from the first toe, over `[0, turn]`.
    fn curve(&self) -> Option<Curve> {
        let frame = Frame::new(self.centre, self.x.cross(self.y), self.x)?;
        Circle::new(frame, Length::from_mm(self.radius), Sense::Forward)
            .ok()
            .map(Curve::Circle)
    }
}

/// The bead along `asked.edge` of `body` where the edge is not a line between two planes
/// ([`crate::bead`] says which errors).
pub(crate) fn bead_along(
    body: &Brep,
    asked: Asked,
    crown: Crown,
    cx: &Cx<'_>,
) -> Result<Bead, BeadError> {
    let refused = |r| BeadError::Refused(r);
    let zone = cx.doc.resolution().zone();
    let mut budget = cx.budget();
    let id = asked.edge;
    let edge = body
        .edge(id)
        .ok_or_else(|| refused(BeadRefusal::NoEdge { edge: id }))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(refused(BeadRefusal::NotTwoFaces { edge: id }));
    };
    let Legs::Distances(legs) = asked.legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::CurvedJoint {
            edge: id,
        }));
    };
    let sagitta = legs_and_sagitta(legs, crown, zone)?;
    let mut supports: Vec<Support<'_>> = Vec::with_capacity(2);
    for u in edge.uses() {
        budget.charge(1)?;
        let face = u.face();
        if supports.len() == 2 || supports.iter().any(|s| s.face == face.id()) {
            return Err(refused(BeadRefusal::NotTwoFaces { edge: id }));
        }
        let solid = |side| face.shell(side).region().is_solid();
        let solid_front = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (true, false) => true,
            (false, true) => false,
            _ => return Err(refused(BeadRefusal::NotTwoFaces { edge: id })),
        };
        let surface = face.surface();
        supports.push(Support {
            body,
            face: face.id(),
            surface,
            domain: surface.domain(),
            // a forward use has its face on its left about the natural normal
            side: u.sense().sign(),
            solid_front,
            leg: 0.0,
        });
    }
    let [mut first, mut second] = <[Support<'_>; 2]>::try_from(supports)
        .map_err(|_| refused(BeadRefusal::NotTwoFaces { edge: id }))?;
    if let Some(f) = asked.along {
        if f == second.face {
            core::mem::swap(&mut first, &mut second);
        } else if f != first.face {
            return Err(refused(BeadRefusal::AlongNotOnEdge { face: f }));
        }
    }
    let [l1, l2] = legs;
    first.leg = l1.mm();
    second.leg = l2.mm();
    let (lo, hi) = (interval.min(), interval.max());
    let joint = Joint {
        edge: Some(id),
        curve,
        lo,
        hi,
        closed: edge.start().id() == edge.end().id(),
        supports: [first, second],
        breaks: breaks(curve, lo, hi),
        owed: Owed::FootNet,
    };
    joint.inside_corner(id, &mut budget, cx)?;
    joint.check(sagitta, &mut budget, cx)?;
    cx.stop.check()?;
    joint.build(sagitta, &mut budget, cx)
}

/// The stations [`bead_between`] reads the joint's sides and its inside corner at: `i / 10`
/// of the joint, `i` 0 to 10, its ends included (the pin's `of_faces`).
const SIDE_STATIONS: usize = 10;

/// Whether `t` lies in `domain` (any `t` in a periodic or endless direction).
fn in_domain(domain: &ParamDomain, t: f64) -> bool {
    match *domain {
        ParamDomain::Bounded(e) => t >= e.min() && t <= e.max(),
        ParamDomain::AtLeast { from, .. } => t >= from,
        ParamDomain::AtMost { to, .. } => t <= to,
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => t.is_finite(),
    }
}

/// The bead between `faces[0]` of `parts[0]` and `faces[1]` of `parts[1]` along `curve` over
/// `interval`, a piece of the line where the two faces meet (the pin's
/// `FootBlend::of_faces`, #15130): a bead between two parts, or two faces of one part that
/// share no edge. The first leg runs along the first face. Both parts are only read.
///
/// Each toe's side is read from its own face at the middle of the joint: the side `s` of
/// `s (n × e)` (`n` the surface's normal, `e` the joint's tangent) along which the face
/// holds the point [`FIT`] from the joint; where it holds both (the joint runs inside it),
/// the side heading to the other face's outer side. Then at 11 stations, the ends included,
/// each face holds its side's step and each toe heads to the other face's outer side past
/// the angle zero (an inside corner). Read at stations, not proved between them: the bead's
/// fitted edges are recorded owed [`Owed::FacesJoint`]. A joint whose ends meet within the
/// resolution's zone is a ring. The joint must lie on each surface within the zone at the
/// stations.
///
/// # Errors
///
/// Refused [`BeadRefusal::OtherDocument`], [`BeadRefusal::SameFace`],
/// [`BeadRefusal::JointCurve`], [`BeadRefusal::NoFace`], [`BeadRefusal::NoOuterSide`],
/// [`BeadRefusal::JointOffFace`], [`BeadRefusal::FacesNotInsideCorner`]; unsupported
/// [`BeadUnsupported::FacesLegs`]; then those of the toes' path, as [`bead_along`]'s.
#[allow(clippy::too_many_arguments)]
pub(crate) fn bead_between(
    parts: [&Brep; 2],
    faces: [FaceId; 2],
    legs: Legs,
    curve: &Curve,
    interval: Extent1d,
    crown: Crown,
    cx: &Cx<'_>,
) -> Result<Bead, BeadError> {
    let refused = |r| BeadError::Refused(r);
    let res = cx.doc.resolution();
    if parts.iter().any(|b| b.resolution() != res) {
        return Err(refused(BeadRefusal::OtherDocument));
    }
    let zone = res.zone();
    let mut budget = cx.budget();
    let [p1, p2] = parts;
    if core::ptr::eq(p1, p2) && faces[0] == faces[1] {
        return Err(refused(BeadRefusal::SameFace { face: faces[0] }));
    }
    let Legs::Distances(legs) = legs else {
        return Err(BeadError::Unsupported(BeadUnsupported::FacesLegs));
    };
    let sagitta = legs_and_sagitta(legs, crown, zone)?;
    let (lo, hi) = (interval.min(), interval.max());
    let domain = curve.domain();
    let inside = lo.is_finite() && hi.is_finite() && lo < hi;
    if !(inside && in_domain(&domain, lo) && in_domain(&domain, hi)) {
        return Err(refused(BeadRefusal::JointCurve));
    }
    let mut supports: Vec<Support<'_>> = Vec::with_capacity(2);
    for ((body, id), leg) in parts.into_iter().zip(faces).zip(legs) {
        budget.charge(1)?;
        let face = body
            .face(id)
            .ok_or_else(|| refused(BeadRefusal::NoFace { face: id }))?;
        let solid = |side| face.shell(side).region().is_solid();
        let solid_front = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (true, false) => true,
            (false, true) => false,
            _ => return Err(refused(BeadRefusal::NoOuterSide { face: id })),
        };
        let surface = face.surface();
        supports.push(Support {
            body,
            face: id,
            surface,
            domain: surface.domain(),
            side: 1.0,
            solid_front,
            leg: leg.mm(),
        });
    }
    let [first, second] = <[Support<'_>; 2]>::try_from(supports)
        .map_err(|_| BeadError::Defect(BeadDefect::Station))?;
    let mut joint = Joint {
        edge: None,
        curve,
        lo,
        hi,
        closed: curve.point(lo).distance(curve.point(hi)) <= zone.mm(),
        supports: [first, second],
        breaks: breaks(curve, lo, hi),
        owed: Owed::FacesJoint,
    };
    joint.read_sides(zone.mm(), &mut budget, cx)?;
    joint.check(sagitta, &mut budget, cx)?;
    cx.stop.check()?;
    joint.build(sagitta, &mut budget, cx)
}

/// `p` dropped on `surface` near `near`: its parameters, `None` where the search fails.
fn dropped(
    surface: &Surface,
    p: Point3,
    near: Option<Point2>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Point2>, BeadError> {
    use scx_surface::SurfaceError;
    match surface.invert(p, near, None, budget, cx.stop) {
        Ok(inv) => Ok(Some(inv.foot().at)),
        Err(SurfaceError::Exhausted(e)) => Err(BeadError::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(BeadError::Stopped),
        Err(_) => Ok(None),
    }
}

/// The surface's point and first partials at `uv`, all finite.
fn partials(surface: &Surface, uv: Point2) -> Option<(Point3, Vec3, Vec3)> {
    let j = surface.jet::<1>(uv, [Approach::Above; 2]);
    let (p, du, dv) = (j.point().to_point(), j.get(1, 0)?, j.get(0, 1)?);
    (p.is_finite() && du.is_finite() && dv.is_finite()).then_some((p, du, dv))
}

/// The unit natural normal `Su × Sv` at `uv`.
fn normal_at(surface: &Surface, uv: Point2) -> Option<Vec3> {
    let (_, du, dv) = partials(surface, uv)?;
    Some(du.cross(dv).normalized()?.as_vec())
}

/// The toe on `surface` in the plane through `root` square to the unit `tangent`, at `z`
/// from `root`, on the branch along `b`: Newton on `F1 = (P - root) · tangent`,
/// `F2 = |P - root|² - z²` from `uv`.
#[allow(clippy::too_many_arguments)]
fn newton(
    surface: &Surface,
    root: Point3,
    tangent: Vec3,
    b: Vec3,
    z: f64,
    uv: Point2,
    tol: f64,
) -> Newton {
    let mut uv = uv;
    let mut residual = f64::INFINITY;
    let mut step = f64::INFINITY;
    for _ in 0..NEWTON_STEPS {
        let Some((p, du, dv)) = partials(surface, uv) else {
            return Newton::Singular;
        };
        let w = p - root;
        let f1 = w.dot(tangent);
        let f2 = w.dot(w) - z * z;
        residual = f1.abs().max(f2.abs() / z.max(f64::MIN_POSITIVE));
        if f1.abs() <= tol && f2.abs() <= tol * z {
            if w.dot(b) <= 0.0 {
                return Newton::WrongSide;
            }
            return Newton::Found(p, uv);
        }
        let (a11, a12) = (du.dot(tangent), dv.dot(tangent));
        let (a21, a22) = (2.0 * w.dot(du), 2.0 * w.dot(dv));
        let det = a11 * a22 - a12 * a21;
        if det.abs() <= f64::EPSILON * (a11.abs() + a12.abs()) * (a21.abs() + a22.abs()) {
            return Newton::Singular;
        }
        let su = (f1 * a22 - f2 * a12) / det;
        let sv = (a11 * f2 - a21 * f1) / det;
        step = fmath::hypot(su, sv);
        uv = Point2::new(uv.x - su, uv.y - sv);
    }
    Newton::NotConverged { residual, step, uv }
}

/// Whether `uv` is on or past a bounded end of `domain` (within `1e-6` of the direction's
/// span of a bounded one); a periodic or endless direction has no rim.
fn on_rim(domain: &UvDomain, uv: Point2) -> bool {
    let rim = |x: f64, d: &ParamDomain| match d {
        ParamDomain::Bounded(e) => {
            let (lo, hi) = (e.min(), e.max());
            let gap = 1e-6 * (hi - lo);
            (x - lo).abs() <= gap || (x - hi).abs() <= gap || x < lo || x > hi
        }
        ParamDomain::AtLeast { from, .. } => x <= *from,
        ParamDomain::AtMost { to, .. } => x >= *to,
        _ => false,
    };
    rim(uv.x, &domain.u) || rim(uv.y, &domain.v)
}

impl Joint<'_> {
    /// The joint's point and unit tangent at `t`.
    fn root_at(&self, t: f64) -> Option<(Point3, Vec3)> {
        let j = self.curve.jet::<1>(t, Approach::Above);
        let [d] = j.d;
        Some((j.point, d.normalized()?.as_vec()))
    }

    /// Support `i`'s toe at the leg `z`, from the joint's direction into its face and then
    /// from `near`'s toe (its root's parameters and the toe's): the toe, its parameters and
    /// the root's.
    #[allow(clippy::too_many_arguments)]
    fn foot(
        &self,
        i: usize,
        root: Point3,
        tangent: Vec3,
        z: f64,
        near: Option<(Point2, Point2)>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<(Point3, Point2, Point2), Miss>, BeadError> {
        let Some(s) = self.supports.get(i) else {
            return Ok(Err(Miss::Stage));
        };
        let (near_root, near_foot) = (near.map(|n| n.0), near.map(|n| n.1));
        let Some(root_uv) = dropped(s.surface, root, near_root, budget, cx)? else {
            return Ok(Err(Miss::Stage));
        };
        let Some(n) = normal_at(s.surface, root_uv) else {
            return Ok(Err(Miss::Stage));
        };
        let b = n.cross(tangent) * s.side;
        let Some(b) = (b - tangent * b.dot(tangent)).normalized() else {
            return Ok(Err(Miss::Stage));
        };
        let b = b.as_vec();
        // to rounding: the toes are exact at their stations
        let tol = 1e-11 * (1.0 + root.max_dimension() + z);
        let first = dropped(s.surface, root + b * z, Some(root_uv), budget, cx)?;
        let mut miss: Option<Miss> = None;
        for start in [first, near_foot] {
            let Some(uv) = start else {
                miss = miss.or(Some(Miss::Stage));
                continue;
            };
            match newton(s.surface, root, tangent, b, z, uv, tol) {
                Newton::Found(p, w) => return Ok(Ok((p, w, root_uv))),
                Newton::WrongSide | Newton::Singular => miss = Some(Miss::NoToe),
                // stopped on the rim of the surface's domain: it ends within the leg
                Newton::NotConverged { uv, .. } if on_rim(&s.domain, uv) => {
                    miss = Some(Miss::NoToe);
                }
                Newton::NotConverged { residual, step, .. } => {
                    if miss != Some(Miss::NoToe) {
                        miss = Some(Miss::NotConverged {
                            residual,
                            step,
                            tolerance: tol,
                        });
                    }
                }
            }
        }
        Ok(Err(miss.unwrap_or(Miss::Stage)))
    }

    /// The station at `t` with the legs `legs`, or the first side's miss; with `proof`, each
    /// foot solved from its side's proved pieces ([`Joint::piece_foot`]).
    fn try_station(
        &self,
        t: f64,
        legs: [f64; 2],
        near: Option<&Station>,
        proof: Option<&SegmentProof>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Result<Station, (usize, Miss)>, BeadError> {
        budget.charge(1)?;
        let Some((root, tangent)) = self.root_at(t) else {
            return Ok(Err((0, Miss::Stage)));
        };
        let mut s = Station {
            root,
            tangent,
            feet: [root; 2],
            uv: [Point2::new(0.0, 0.0); 2],
            root_uv: [Point2::new(0.0, 0.0); 2],
        };
        for (i, &z) in legs.iter().enumerate() {
            let near_root = near.and_then(|n| n.root_uv.get(i).copied());
            let made = if let Some(pieces) = proof.and_then(|p| p.sides.get(i)) {
                self.piece_foot(i, pieces, root, tangent, t, z, near_root, budget, cx)?
            } else {
                let near = near.and_then(|n| Some((*n.root_uv.get(i)?, *n.uv.get(i)?)));
                self.foot(i, root, tangent, z, near, budget, cx)?
            };
            match made {
                Ok((p, w, r)) => {
                    if let (Some(f), Some(u), Some(q)) =
                        (s.feet.get_mut(i), s.uv.get_mut(i), s.root_uv.get_mut(i))
                    {
                        (*f, *u, *q) = (p, w, r);
                    }
                }
                Err(miss) => return Ok(Err((i, miss))),
            }
        }
        Ok(Ok(s))
    }

    /// The station at `t`, a miss refused.
    fn station(
        &self,
        t: f64,
        legs: [f64; 2],
        near: Option<&Station>,
        proof: Option<&SegmentProof>,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Station, BeadError> {
        match self.try_station(t, legs, near, proof, budget, cx)? {
            Ok(s) => Ok(s),
            Err((i, miss)) => Err(self.refusal(t, i, legs, miss)),
        }
    }

    /// The refusal of side `i`'s miss at `t`.
    fn refusal(&self, t: f64, i: usize, legs: [f64; 2], miss: Miss) -> BeadError {
        let face = self.supports.get(i).map(|s| s.face);
        let leg = Length::from_mm(legs.get(i).copied().unwrap_or(0.0));
        let at = self.curve.point(t);
        match (miss, face) {
            (Miss::NoToe, Some(face)) => BeadError::Refused(BeadRefusal::NoToe { face, leg, at }),
            (
                Miss::NotConverged {
                    residual,
                    step,
                    tolerance,
                },
                Some(face),
            ) => BeadError::Unsupported(BeadUnsupported::FootNotConverged {
                face,
                residual,
                step,
                tolerance,
            }),
            (Miss::NotProved, _) => BeadError::Defect(BeadDefect::FootOffProof),
            _ => BeadError::Defect(BeadDefect::Station),
        }
    }

    fn legs(&self) -> [f64; 2] {
        self.supports.each_ref().map(|s| s.leg)
    }

    /// Refuses an outside or tangent edge: at each of the corner stations the second face
    /// rises on the first one's air side.
    fn inside_corner(
        &self,
        edge: EdgeId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(), BeadError> {
        let mut near: [Option<Point2>; 2] = [None; 2];
        for i in 1..CORNER_STATIONS {
            let t = self.lo + (self.hi - self.lo) * i as f64 / CORNER_STATIONS as f64;
            let (root, tangent) = self
                .root_at(t)
                .ok_or(BeadError::Defect(BeadDefect::Station))?;
            let mut frames = [(Vec3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)); 2];
            for ((s, f), at) in self.supports.iter().zip(&mut frames).zip(&mut near) {
                let uv = dropped(s.surface, root, *at, budget, cx)?
                    .ok_or(BeadError::Defect(BeadDefect::Station))?;
                *at = Some(uv);
                let n = normal_at(s.surface, uv).ok_or(BeadError::Defect(BeadDefect::Station))?;
                let into = n.cross(tangent) * s.side;
                let out = if s.solid_front { -n } else { n };
                *f = (into, out);
            }
            let [(_, out1), (into2, _)] = frames;
            if out1.dot(into2) <= EFF_ZERO_RAD * into2.length() {
                return Err(BeadError::Refused(BeadRefusal::NotInsideCorner { edge }));
            }
        }
        Ok(())
    }

    /// Support `i`'s reading at `root` (tangent `tangent`): the root's parameters on its
    /// surface, `n × e` there, and the face's outward normal (out of its material); the
    /// joint off the surface by more than `tol` is refused.
    #[allow(clippy::too_many_arguments)]
    fn read_support(
        &self,
        i: usize,
        root: Point3,
        tangent: Vec3,
        near: Option<Point2>,
        tol: f64,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Point2, Vec3, Vec3), BeadError> {
        let sup = self
            .supports
            .get(i)
            .ok_or(BeadError::Defect(BeadDefect::Station))?;
        let off = || BeadError::Refused(BeadRefusal::JointOffFace { face: sup.face });
        let uv = dropped(sup.surface, root, near, budget, cx)?.ok_or_else(off)?;
        let (p, du, dv) = partials(sup.surface, uv).ok_or_else(off)?;
        if p.distance(root) > tol {
            return Err(off());
        }
        let n = du.cross(dv).normalized().ok_or_else(off)?.as_vec();
        let out = if sup.solid_front { -n } else { n };
        Ok((uv, n.cross(tangent), out))
    }

    /// Whether support `i`'s face holds the point of its surface [`FIT`] from `root` along
    /// `dir` (`uv` the root's parameters there).
    fn holds(
        &self,
        i: usize,
        root: Point3,
        uv: Point2,
        dir: Vec3,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, BeadError> {
        let (Some(sup), Some(step)) = (self.supports.get(i), dir.normalized()) else {
            return Ok(false);
        };
        let point = root + step.as_vec() * FIT;
        let Some(q) = dropped(sup.surface, point, Some(uv), budget, cx)? else {
            return Ok(false);
        };
        // the drop stops at the surface's domain: a step past its rim lands back on the rim
        // (on the face's edge, held), so the step must be where it was dropped from
        let Some((p, _, _)) = partials(sup.surface, q) else {
            return Ok(false);
        };
        Ok(p.distance(point) <= 0.5 * FIT && !Self::toe_off_face(sup, q))
    }

    /// Reads each support's side from its face at the joint's middle, then checks at the
    /// side stations that each face holds its side's step and that each toe heads to the
    /// other face's outer side (the pin's `of_faces`, [`bead_between`]).
    fn read_sides(&mut self, tol: f64, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), BeadError> {
        let faces = self.supports.each_ref().map(|s| s.face);
        let off = |i: usize| {
            BeadError::Refused(BeadRefusal::JointOffFace {
                face: faces.get(i).copied().unwrap_or(faces[0]),
            })
        };
        let at = |j: usize| self.lo + (self.hi - self.lo) * j as f64 / SIDE_STATIONS as f64;
        let mid = 0.5 * (self.lo + self.hi);
        let (root, tangent) = self
            .root_at(mid)
            .ok_or(BeadError::Refused(BeadRefusal::JointCurve))?;
        let r1 = self.read_support(0, root, tangent, None, tol, budget, cx)?;
        let r2 = self.read_support(1, root, tangent, None, tol, budget, cx)?;
        let mut sides = [1.0_f64; 2];
        for (i, (side, ((uv, a, _), (_, _, other)))) in
            sides.iter_mut().zip([(r1, r2), (r2, r1)]).enumerate()
        {
            *side = match (
                self.holds(i, root, uv, a, budget, cx)?,
                self.holds(i, root, uv, -a, budget, cx)?,
            ) {
                (true, false) => 1.0,
                (false, true) => -1.0,
                // the joint runs inside the face: the toe heads to the other face's outer side
                (true, true) => {
                    if a.dot(other) < 0.0 {
                        -1.0
                    } else {
                        1.0
                    }
                }
                (false, false) => return Err(off(i)),
            };
        }
        let [mut near1, mut near2] = [Some(r1.0), Some(r2.0)];
        for j in 0..=SIDE_STATIONS {
            cx.stop.check()?;
            let (root, tangent) = self
                .root_at(at(j))
                .ok_or(BeadError::Refused(BeadRefusal::JointCurve))?;
            let r1 = self.read_support(0, root, tangent, near1, tol, budget, cx)?;
            let r2 = self.read_support(1, root, tangent, near2, tol, budget, cx)?;
            (near1, near2) = (Some(r1.0), Some(r2.0));
            for (i, (side, ((uv, a, _), (_, _, other)))) in
                sides.iter().zip([(r1, r2), (r2, r1)]).enumerate()
            {
                let into = a * *side;
                if !self.holds(i, root, uv, into, budget, cx)? {
                    return Err(off(i));
                }
                // the sine of the toe's heading off the other face, out of its material
                let rise = into
                    .normalized()
                    .zip(other.normalized())
                    .map(|(a, m)| a.as_vec().dot(m.as_vec()));
                if !rise.is_some_and(|r| r > EFF_ZERO_RAD) {
                    return Err(BeadError::Refused(BeadRefusal::FacesNotInsideCorner {
                        faces,
                    }));
                }
            }
        }
        for (sup, side) in self.supports.iter_mut().zip(sides) {
            sup.side = side;
        }
        Ok(())
    }

    /// The stations the sagitta and the toes are checked at: at least [`CHECK_STATIONS`]
    /// over the joint and 4 between each two breaks.
    fn check_stations(&self) -> Vec<f64> {
        let spans = self.breaks.len().saturating_sub(1).max(1);
        let per = CHECK_STATIONS.div_ceil(spans).max(4);
        let mut ts = Vec::with_capacity(spans * per + 1);
        for pair in self.breaks.windows(2) {
            let &[lo, hi] = pair else { continue };
            ts.extend((0..per).map(|i| lo + (hi - lo) * i as f64 / per as f64));
        }
        ts.extend(self.breaks.last().copied());
        ts
    }

    /// At the check stations: each toe on its face (refused only where it is outside the
    /// face's trim at every period shift), and for an arc, the supports' proof of the arc
    /// ([`Self::arc_unproved`]) and the least bound on the sagitta ([`Self::station_bound`]).
    fn check(&self, sagitta: f64, budget: &mut Budget, cx: &Cx<'_>) -> Result<(), BeadError> {
        let legs = self.legs();
        let mut least = f64::INFINITY;
        let mut near: Option<Station> = None;
        for t in self.check_stations() {
            cx.stop.check()?;
            let s = self.station(t, legs, near.as_ref(), None, budget, cx)?;
            for (i, sup) in self.supports.iter().enumerate() {
                let (Some(&uv), Some(&at)) = (s.uv.get(i), s.feet.get(i)) else {
                    continue;
                };
                if Self::toe_off_face(sup, uv) {
                    return Err(BeadError::Refused(BeadRefusal::ToeOffFace {
                        face: sup.face,
                        leg: Length::from_mm(sup.leg),
                        at,
                    }));
                }
            }
            if sagitta != 0.0 {
                let unproved = self.arc_unproved(&s);
                if let Some(face) = unproved.and_then(|i| self.supports.get(i)).map(|s| s.face) {
                    return Err(BeadError::Unsupported(BeadUnsupported::ArcOnSupport {
                        face,
                    }));
                }
                least = least.min(self.station_bound(&s, sagitta)?);
            }
            near = Some(s);
        }
        if sagitta != 0.0 && sagitta.abs() >= least {
            let fit = if least > 0.0 { least.next_down() } else { 0.0 };
            return Err(BeadError::Refused(BeadRefusal::BeadCutsFace {
                asked: Length::from_mm(sagitta.abs()),
                fit: Length::from_mm(fit),
            }));
        }
        Ok(())
    }

    /// Whether the toe at `uv` lies outside `sup`'s face at every whole-period shift of a
    /// periodic surface's parameters.
    fn toe_off_face(sup: &Support<'_>, uv: Point2) -> bool {
        let Some(face) = sup.body.face(sup.face) else {
            return false;
        };
        let shifts = |d: &ParamDomain| match d {
            ParamDomain::Periodic { period, .. } => [-*period, 0.0, *period],
            _ => [0.0; 3],
        };
        let (su, sv) = (shifts(&sup.domain.u), shifts(&sup.domain.v));
        !su.iter().any(|&du| {
            sv.iter().any(|&dv| {
                face.contains_uv(Point2::new(uv.x + du, uv.y + dv)) != Some(UvSide::Outside)
            })
        })
    }

    /// The open bound on `|sagitta|` at the station `s`: with `c` the chord and `β_i` the
    /// angle at toe `i` between the chord and the face's direction back toward the joint in
    /// the station's plane, concave `(c / 2) tan(min β / 2)`; convex the overhang bound
    /// `(c / 2) tan((π / 2 - max β) / 2)`, 0 where a toe is square or obtuse.
    fn station_bound(&self, s: &Station, sagitta: f64) -> Result<f64, BeadError> {
        let [a, b] = s.feet;
        let mut toes = [0.0_f64; 2];
        for (i, (toe, other)) in toes.iter_mut().zip([b, a]).enumerate() {
            let (Some(sup), Some(&uv), Some(&foot)) =
                (self.supports.get(i), s.uv.get(i), s.feet.get(i))
            else {
                return Err(BeadError::Defect(BeadDefect::Station));
            };
            let n = normal_at(sup.surface, uv).ok_or(BeadError::Defect(BeadDefect::Station))?;
            let mut d = n.cross(s.tangent);
            if d.dot(s.root - foot) < 0.0 {
                d *= -1.0;
            }
            let c = other - foot;
            *toe = fmath::atan2(c.cross(d).length(), c.dot(d));
        }
        let half = 0.5 * b.distance(a);
        let [b1, b2] = toes;
        Ok(if sagitta < 0.0 {
            half * fmath::tan(0.5 * b1.min(b2))
        } else {
            let lean = (core::f64::consts::FRAC_PI_2 - b1.max(b2)).max(0.0);
            half * fmath::tan(0.5 * lean)
        })
    }

    /// The first support on which an arc at `s` is not proved clear of the surface by the
    /// bound at its toe: a plane the other toe does not rise off on the bead's side, or a
    /// surface other than the outside of a cylinder, a cone or a sphere (in the station's
    /// plane their section bounds a convex region, on one side of each of its tangents).
    fn arc_unproved(&self, s: &Station) -> Option<usize> {
        for (i, sup) in self.supports.iter().enumerate() {
            let (Some(&uv), Some(&root_uv), Some(&foot), Some(&other)) = (
                s.uv.get(i),
                s.root_uv.get(i),
                s.feet.get(i),
                s.feet.get(1 - i),
            ) else {
                return Some(i);
            };
            match sup.surface {
                Surface::Plane(_) => {
                    let (Some(across), Some(&across_uv)) =
                        (self.supports.get(1 - i), s.root_uv.get(1 - i))
                    else {
                        return Some(i);
                    };
                    let (Some(n), Some(m)) = (
                        normal_at(sup.surface, uv),
                        normal_at(across.surface, across_uv),
                    ) else {
                        return Some(i);
                    };
                    // the other face's direction from the root, and the other toe, off the
                    // plane on one side (a NaN is not)
                    let rise = n.dot(m.cross(s.tangent) * across.side);
                    let lift = rise * n.dot(other - foot);
                    if lift.is_nan() || lift <= 0.0 {
                        return Some(i);
                    }
                    continue;
                }
                Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) => {}
                _ => return Some(i),
            }
            let Some(at_root) = normal_at(sup.surface, root_uv) else {
                return Some(i);
            };
            let towards = if at_root.dot(other - s.root) < 0.0 {
                -1.0
            } else {
                1.0
            };
            let j = sup.surface.jet::<2>(uv, [Approach::Above; 2]);
            let (Some(du), Some(dv), Some(duu), Some(dvv)) =
                (j.get(1, 0), j.get(0, 1), j.get(2, 0), j.get(0, 2))
            else {
                return Some(i);
            };
            let Some(n) = du.cross(dv).normalized() else {
                return Some(i);
            };
            let n = n.as_vec() * towards;
            // the normal curvatures along u and along v, towards the bead where positive
            let (ku, kv) = (duu.dot(n) / du.dot(du), dvv.dot(n) / dv.dot(dv));
            let rounding = 1e-9 * ku.abs().max(kv.abs());
            let outside = ku <= rounding && kv <= rounding;
            if !(outside && (other - foot).dot(n) > 0.0) {
                return Some(i);
            }
        }
        None
    }

    /// The station's section rows: the chord's toes, or the arc's rows.
    fn section_rows(
        &self,
        t: f64,
        sagitta: f64,
        near: Option<&Station>,
        proof: &SegmentProof,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Row, Station), BeadError> {
        let s = self.station(t, self.legs(), near, Some(proof), budget, cx)?;
        let [a, b] = s.feet;
        if sagitta == 0.0 {
            return Ok((vec![[a.x, a.y, a.z, 1.0], [b.x, b.y, b.z, 1.0]], s));
        }
        let convex = (a + (b - a) * 0.5) - s.root;
        let arc = BeadArc::new(a, b, s.tangent, convex, sagitta)
            .ok_or(BeadError::Defect(BeadDefect::Net))?;
        Ok((arc.rows(), s))
    }

    /// `a..b` split at the joint's breaks inside it, ends included.
    fn segment_breaks(&self, a: f64, b: f64) -> Vec<f64> {
        let gap = 1e-9 * (b - a);
        let mut breaks = vec![a];
        breaks.extend(
            self.breaks
                .iter()
                .copied()
                .filter(|&x| x > a + gap && x < b - gap),
        );
        breaks.push(b);
        breaks
    }

    /// The crown's net over `[a, b]` and its two sides, the toes' curves: stations doubled
    /// until the net holds to [`FIT`] at the midpoints, each solved from the segment's
    /// proved feet `proof`.
    fn segment(
        &self,
        a: f64,
        b: f64,
        sagitta: f64,
        proof: &SegmentProof,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(NurbsSurface<3>, [NurbsCurve<3>; 2]), BeadError> {
        let breaks = self.segment_breaks(a, b);
        let spans = breaks.len().saturating_sub(1).max(1);
        // at least four stations, the cubic's least
        let mut count = 3_usize.div_ceil(spans).max(1);
        let mut worst = f64::INFINITY;
        let mut made = 0;
        for _ in 0..REFINEMENTS {
            cx.stop.check()?;
            let ts = spread(&breaks, count);
            made = ts.len();
            let mut rows = Vec::with_capacity(ts.len());
            let mut solved: Vec<Station> = Vec::with_capacity(ts.len());
            for &t in &ts {
                let (row, s) = self.section_rows(t, sagitta, solved.last(), proof, budget, cx)?;
                rows.push(row);
                solved.push(s);
            }
            let (net, feet) = net_through_rows(&ts, &rows, sagitta)?;
            let crown = Surface::Nurbs(Arc::new(net));
            worst = 0.0;
            for (j, pair) in ts.windows(2).enumerate() {
                let &[lo, hi] = pair else { continue };
                let u = 0.5 * (lo + hi);
                let (row, _) = self.section_rows(u, sagitta, solved.get(j), proof, budget, cx)?;
                let point = |h: &[f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
                let (Some(first), Some(last)) = (row.first(), row.last()) else {
                    continue;
                };
                let middle = if sagitta == 0.0 {
                    point(first).midpoint(point(last))
                } else {
                    row.get(2).map_or_else(|| point(first), point)
                };
                for (v, want) in [(0.0, point(first)), (0.5, middle), (1.0, point(last))] {
                    let got = crown.point(Point2::new(u, v));
                    worst = worst.max(got.distance(want));
                }
            }
            if worst <= FIT {
                let Surface::Nurbs(net) = crown else {
                    return Err(BeadError::Defect(BeadDefect::Net));
                };
                let net = Arc::try_unwrap(net).unwrap_or_else(|a| (*a).clone());
                return Ok((net, feet));
            }
            count *= 2;
        }
        Err(BeadError::Unsupported(BeadUnsupported::NetPastCap {
            asked: FIT,
            reached: worst,
            stations: made,
        }))
    }

    /// Support `i`'s rung at the station `full` (at `t`): a line on a plane, else the cubic
    /// through toes at shares of the leg, doubled until it holds to [`FIT`] against the
    /// surface at samples; and whether it was fitted (off the surface between its toes).
    fn rung(
        &self,
        i: usize,
        t: f64,
        full: &Station,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<(Curve, Extent1d, bool), BeadError> {
        let net = BeadError::Defect(BeadDefect::Net);
        let (Some(sup), Some(&foot)) = (self.supports.get(i), full.feet.get(i)) else {
            return Err(net);
        };
        if matches!(sup.surface, Surface::Plane(_)) {
            let line = Line::through(full.root, foot).map_err(|_| net.clone())?;
            let ivl = Extent1d::new(0.0, 1.0).ok_or_else(|| net.clone())?;
            return Ok((Curve::Line(line), ivl, false));
        }
        let mut count = RUNG_POINTS;
        loop {
            cx.stop.check()?;
            let mut points = vec![full.root];
            for k in 1..=count {
                let share = k as f64 / count as f64;
                let legs = self.legs().map(|z| z * share);
                let s = self.station(t, legs, Some(full), None, budget, cx)?;
                points.push(s.feet.get(i).copied().ok_or_else(|| net.clone())?);
            }
            let mut params = Vec::with_capacity(points.len());
            let mut run = 0.0;
            params.push(run);
            for pair in points.windows(2) {
                let &[p, q] = pair else { continue };
                run += p.distance(q);
                params.push(run);
            }
            let data: Vec<[f64; 3]> = points.iter().map(|p| p.to_array()).collect();
            let curve = interpolate(&data, &params, 3, &End::Point, &End::Point)
                .map_err(|_| net.clone())?
                .into_curve()
                .map_err(|_| net.clone())?;
            let ivl = curve.domain();
            let curve = Curve::Nurbs(Arc::new(curve));
            let samples = 2 * count;
            let mut worst = 0.0_f64;
            let mut near = None;
            for k in 1..samples {
                let p =
                    curve.point(ivl.min() + (ivl.max() - ivl.min()) * k as f64 / samples as f64);
                let uv = dropped(sup.surface, p, near, budget, cx)?.ok_or_else(|| net.clone())?;
                worst = worst.max(p.distance(sup.surface.point(uv)));
                near = Some(uv);
            }
            if worst <= FIT {
                return Ok((curve, ivl, true));
            }
            if count >= RUNG_POINTS_CAP {
                return Err(BeadError::Unsupported(BeadUnsupported::NetPastCap {
                    asked: FIT,
                    reached: worst,
                    stations: count,
                }));
            }
            count *= 2;
        }
    }

    /// The body: the joint cut into its segments (four for a ring, else one), each a crown
    /// net and two side faces, capped at an open joint's ends.
    fn build(&self, sagitta: f64, budget: &mut Budget, cx: &Cx<'_>) -> Result<Bead, BeadError> {
        let net_defect = || BeadError::Defect(BeadDefect::Net);
        let pieces = if self.closed { CLOSED_SEGMENTS } else { 1 };
        let cuts: Vec<f64> = (0..=pieces)
            .map(|i| self.lo + (self.hi - self.lo) * i as f64 / pieces as f64)
            .collect();
        // the distinct cuts: a ring's last is its first
        let distinct = if self.closed { pieces } else { pieces + 1 };
        let built = built(self.owed)?;
        // the feet proved over each segment first: every station is solved from them
        let mut proofs = Vec::with_capacity(pieces);
        for pair in cuts.windows(2) {
            let &[a, b] = pair else { continue };
            cx.stop.check()?;
            proofs.push(self.prove_segment(a, b, budget, cx)?);
        }
        let mut points: Vec<Point3> = Vec::with_capacity(3 * distinct);
        let mut edges: Vec<SplineEdge> = Vec::new();
        // per distinct cut: its station, and its rung and section edges' indices
        let mut stations: Vec<Station> = Vec::with_capacity(distinct);
        let mut cut_edges: Vec<[usize; 3]> = Vec::with_capacity(distinct);
        let mut near: Option<Station> = None;
        for (c, &t) in cuts.iter().take(distinct).enumerate() {
            cx.stop.check()?;
            // a cut starts its segment; an open joint's last ends the last one
            let proof = proofs.get(c.min(pieces - 1)).ok_or_else(net_defect)?;
            let s = self.station(t, self.legs(), near.as_ref(), Some(proof), budget, cx)?;
            let base = points.len();
            points.extend([s.root, s.feet[0], s.feet[1]]);
            let mut rungs = [0_usize; 2];
            for (i, r) in rungs.iter_mut().enumerate() {
                let (curve, interval, fitted) = self.rung(i, t, &s, budget, cx)?;
                *r = edges.len();
                edges.push(SplineEdge {
                    curve,
                    interval,
                    ends: [base, base + 1 + i],
                    accuracy: fitted.then(|| Arc::clone(&built)),
                });
            }
            let (curve, interval) = section_edge(&s, sagitta).ok_or_else(net_defect)?;
            let section = edges.len();
            edges.push(SplineEdge {
                curve,
                interval,
                ends: [base + 1, base + 2],
                accuracy: None,
            });
            cut_edges.push([rungs[0], rungs[1], section]);
            stations.push(s);
            near = Some(s);
        }
        let mut faces: Vec<SplineFace> = Vec::new();
        let mut crowns_at = Vec::with_capacity(pieces);
        let mut sides_at: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        for j in 0..pieces {
            let (Some(&a), Some(&b)) = (cuts.get(j), cuts.get(j + 1)) else {
                return Err(net_defect());
            };
            let (near_cut, far_cut) = (j, (j + 1) % distinct);
            let (Some(&[r1a, r2a, sa]), Some(&[r1b, r2b, sb])) =
                (cut_edges.get(near_cut), cut_edges.get(far_cut))
            else {
                return Err(net_defect());
            };
            let proof = proofs.get(j).ok_or_else(net_defect)?;
            let (net, [foot1, foot2]) = self.segment(a, b, sagitta, proof, budget, cx)?;
            let p = |cut: usize, k: usize| 3 * cut + k;
            let root = edges.len();
            edges.push(SplineEdge {
                curve: self.curve.clone(),
                interval: Extent1d::new(a, b).ok_or_else(net_defect)?,
                ends: [p(near_cut, 0), p(far_cut, 0)],
                accuracy: None,
            });
            let mut foot_edges = [0_usize; 2];
            for (k, (foot, e)) in [foot1, foot2].into_iter().zip(&mut foot_edges).enumerate() {
                *e = edges.len();
                edges.push(SplineEdge {
                    interval: foot.domain(),
                    curve: Curve::Nurbs(Arc::new(foot)),
                    ends: [p(near_cut, 1 + k), p(far_cut, 1 + k)],
                    accuracy: Some(Arc::clone(&built)),
                });
            }
            // the crown's loop runs counter-clockwise in (u, v): toe 1's curve at v = 0, the
            // far section, toe 2's curve back at v = 1, the near section back
            let mid = 0.5 * (a + b);
            let crown = Surface::Nurbs(Arc::new(net));
            let (cp, cu, cv) = partials(&crown, Point2::new(mid, 0.5)).ok_or_else(net_defect)?;
            let root_mid = self.curve.point(mid);
            let front = if cu.cross(cv).dot(cp - root_mid) > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            crowns_at.push(faces.len());
            faces.push(SplineFace {
                surface: crown,
                front,
                loops: vec![vec![
                    (foot_edges[0], Sense::Forward),
                    (sb, Sense::Forward),
                    (foot_edges[1], Sense::Reversed),
                    (sa, Sense::Reversed),
                ]],
            });
            // each side face on its support: joint, far rung, toe's curve back, near rung
            // back runs counter-clockwise about `e × b = side · n`
            for (i, sup) in self.supports.iter().enumerate() {
                let (ra, rb) = if i == 0 { (r1a, r1b) } else { (r2a, r2b) };
                let foot = foot_edges.get(i).copied().ok_or_else(net_defect)?;
                let ring = [
                    (root, Sense::Forward),
                    (rb, Sense::Forward),
                    (foot, Sense::Reversed),
                    (ra, Sense::Reversed),
                ];
                let lp: Vec<(usize, Sense)> = if sup.side > 0.0 {
                    ring.to_vec()
                } else {
                    ring.iter().rev().map(|&(e, s)| (e, s.reversed())).collect()
                };
                if let Some(at) = sides_at.get_mut(i) {
                    at.push(faces.len());
                }
                faces.push(SplineFace {
                    surface: sup.surface.clone(),
                    // the bead lies on the face's air side: outward from it is into the part
                    front: if sup.solid_front {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                    loops: vec![lp],
                });
            }
        }
        let mut ends_at = None;
        if !self.closed {
            let mut caps = [0_usize; 2];
            for (k, cap) in caps.iter_mut().enumerate() {
                let cut = if k == 0 { 0 } else { distinct - 1 };
                let (Some(s), Some(&[r1, r2, sec])) = (stations.get(cut), cut_edges.get(cut))
                else {
                    return Err(net_defect());
                };
                let [f1, f2] = s.feet;
                let frame = Frame::new(s.root, s.tangent, f1 - s.root).ok_or_else(net_defect)?;
                let lp = if (f1 - s.root).cross(f2 - s.root).dot(s.tangent) > 0.0 {
                    vec![
                        (r1, Sense::Forward),
                        (sec, Sense::Forward),
                        (r2, Sense::Reversed),
                    ]
                } else {
                    vec![
                        (r2, Sense::Forward),
                        (sec, Sense::Reversed),
                        (r1, Sense::Reversed),
                    ]
                };
                *cap = faces.len();
                faces.push(SplineFace {
                    surface: Surface::Plane(Plane::new(frame)),
                    // the bead runs along the tangent from the start cap, to the end cap
                    front: if k == 0 {
                        Sense::Reversed
                    } else {
                        Sense::Forward
                    },
                    loops: vec![lp],
                });
            }
            ends_at = Some(caps);
        }
        let layout = SplineBody {
            points,
            edges,
            faces,
            kind: BodyKind::Solid,
        };
        cx.stop.check()?;
        let made = spline_body(&layout, cx).map_err(|e| BeadError::Defect(BeadDefect::Build(e)))?;
        let ids = &made.faces.faces;
        let id = |k: usize| ids.get(k).copied().ok_or_else(net_defect);
        let faces = BeadFaces {
            crowns: crowns_at.iter().map(|&k| id(k)).collect::<Result<_, _>>()?,
            sides: [
                sides_at[0]
                    .iter()
                    .map(|&k| id(k))
                    .collect::<Result<_, _>>()?,
                sides_at[1]
                    .iter()
                    .map(|&k| id(k))
                    .collect::<Result<_, _>>()?,
            ],
            ends: match ends_at {
                Some([s, e]) => Some([id(s)?, id(e)?]),
                None => None,
            },
        };
        Ok(Bead {
            done: Done::new(made.body, Changes::default(), Report::empty(budget.used())),
            faces,
            section: None,
        })
    }
}

/// The stations over `breaks`: each stretch split evenly into `count`, and the last break.
fn spread(breaks: &[f64], count: usize) -> Vec<f64> {
    let mut ts = Vec::with_capacity(breaks.len() * count + 1);
    for pair in breaks.windows(2) {
        let &[lo, hi] = pair else { continue };
        ts.extend((0..count).map(|i| lo + (hi - lo) * i as f64 / count as f64));
    }
    ts.extend(breaks.last().copied());
    ts
}

/// The station's section edge from toe 1 to toe 2: the chord, or the arc as an exact
/// circle.
fn section_edge(s: &Station, sagitta: f64) -> Option<(Curve, Extent1d)> {
    let [a, b] = s.feet;
    if sagitta == 0.0 {
        return Some((
            Curve::Line(Line::through(a, b).ok()?),
            Extent1d::new(0.0, 1.0)?,
        ));
    }
    let arc = BeadArc::new(a, b, s.tangent, (a + (b - a) * 0.5) - s.root, sagitta)?;
    Some((arc.curve()?, Extent1d::new(0.0, arc.turn)?))
}

/// The rational net through the rows at the stations `ts`: each column's homogeneous points
/// interpolated cubic along `u`, across degree 1 (the chord) or 2 in two pieces (the arc);
/// and its sides, the toes' curves (their weights 1).
fn net_through_rows(
    ts: &[f64],
    rows: &[Row],
    sagitta: f64,
) -> Result<(NurbsSurface<3>, [NurbsCurve<3>; 2]), BeadError> {
    let net = || BeadError::Defect(BeadDefect::Net);
    let across = if sagitta == 0.0 { 2 } else { 5 };
    let mut columns = Vec::with_capacity(across);
    for j in 0..across {
        let data: Vec<[f64; 4]> = rows
            .iter()
            .map(|r| r.get(j).copied().ok_or_else(net))
            .collect::<Result<_, _>>()?;
        columns.push(interpolate(&data, ts, 3, &End::Point, &End::Point).map_err(|_| net())?);
    }
    let first = columns.first().ok_or_else(net)?;
    let u = first.knot_vector().clone();
    let count = first.points().len();
    let mut weighted = Vec::with_capacity(count * across);
    let mut weights = Vec::with_capacity(count * across);
    for i in 0..count {
        for c in &columns {
            let &[x, y, z, w] = c.points().get(i).ok_or_else(net)?;
            if w.is_nan() || w <= 0.0 {
                return Err(net());
            }
            weighted.push([x, y, z]);
            weights.push(w);
        }
    }
    let v = if sagitta == 0.0 {
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
    } else {
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0])
    }
    .map_err(|_| net())?;
    let surface = NurbsSurface::from_homogeneous(
        u.clone(),
        v,
        Net::new(count, across, weighted).map_err(|_| net())?,
        Net::new(count, across, weights).map_err(|_| net())?,
    )
    .map_err(|_| net())?;
    // the toes' columns, their weights 1: the cubic through the toes themselves
    let side = |c: &scx_nurbs::fit::Spline<4>| {
        let points: Vec<[f64; 3]> = c.points().iter().map(|&[x, y, z, _]| [x, y, z]).collect();
        NurbsCurve::new(u.clone(), points, None).map_err(|_| net())
    };
    let sides = [
        side(columns.first().ok_or_else(net)?)?,
        side(columns.last().ok_or_else(net)?)?,
    ];
    Ok((surface, sides))
}

/// The accuracy recorded on a fitted edge, a toe's curve or a rung off a plane: the fit it
/// was built to, checked at samples, owed `owed`'s proof ([`Owed::FootNet`] along an edge,
/// [`Owed::FacesJoint`] between faces).
fn built(owed: Owed) -> Result<Arc<Recorded>, BeadError> {
    let acc = Accuracy::new(Length::from_mm(FIT)).ok_or(BeadError::Defect(BeadDefect::Net))?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Sampled { owed },
    }))
}

/// The legs checked (finite, above the resolution's `zone`) and the crown as a signed
/// sagitta, positive convex.
fn legs_and_sagitta(legs: [Length; 2], crown: Crown, zone: Length) -> Result<f64, BeadError> {
    let refused = |r| BeadError::Refused(r);
    for d in legs {
        if !d.mm().is_finite() {
            return Err(refused(BeadRefusal::Size { value: d.mm() }));
        }
        if d.mm() <= zone.mm() {
            return Err(refused(BeadRefusal::BelowResolution {
                length: d,
                floor: zone,
            }));
        }
    }
    Ok(match crown {
        Crown::Flat => 0.0,
        Crown::Convex(h) | Crown::Concave(h) => {
            if !(h.mm().is_finite() && h.mm() > zone.mm()) {
                return Err(refused(BeadRefusal::Crown { sagitta: h }));
            }
            if matches!(crown, Crown::Convex(_)) {
                h.mm()
            } else {
                -h.mm()
            }
        }
    })
}

/// The interval's ends and `curve`'s knots strictly between them.
fn breaks(curve: &Curve, lo: f64, hi: f64) -> Vec<f64> {
    let gap = 1e-9 * (hi - lo);
    let mut out = vec![lo];
    if let Curve::Nurbs(n) = curve {
        let mut last = lo;
        for &k in n.knots() {
            if k > lo + gap && k < hi - gap && k > last {
                out.push(k);
                last = k;
            }
        }
    }
    out.push(hi);
    out
}
