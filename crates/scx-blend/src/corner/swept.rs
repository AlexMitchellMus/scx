// Written for solidcorex. Apache-2.0.
//! The swept turn (row `PT8b`; the pin's `blend_corner::swept`, its BL15 turn option): two
//! constant rounds of one radius that turn at a sharp straight side edge, square to both
//! rounded edges on a plane, end on their own sections through the side edge, and the
//! corner's face is the end section revolved about that edge, an exact torus G1 to both
//! rounds and to their shared face.
//!
//! **Where.** [`classify`] is the pin's `classify_swept`, its refusals in its order
//! ([`SweptRefusal`]): one closed round, a vertex of other than three edges, rounds that
//! share no face, rounds of both convexities, rounds that are not ball rounds of one radius,
//! a side edge of the rounds' own convexity (no radius passes it: the edge must be rounded
//! first, at least at the rounds' radius), a tangent side edge, and a side edge that is not a
//! line square (within the tolerance over the radius) to both rounded edges on a plane
//! shared face. The ball can circle the side edge only where its own side of the faces there
//! is the wide one: a concave round's ball lies in the air and a convex round's in the
//! material, so the turn passes where the side edge and the rounds differ in convexity (a
//! boss base's concave rounds about its convex upright edge) and is refused where they agree
//! (a pocket rim's concave rounds at its concave corner edge).
//!
//! **The torus.** Each round's ball at its section through the side edge is centred at
//! `C_i`, the foot of the vertex on the round's axis (the section square to the edge holds
//! the side edge, which is square to it). With `O` the common foot of the `C_i` on the side
//! edge and `R = |C_i - O|`, the ball turning about the edge sweeps the torus
//! `O + (R + r cos v)(cos u X + sin u Y) + r sin v Z`. Square to a plane shared face, the
//! side edge is that face's normal and each wall holds it, so `O` is the side edge's point
//! `r` off the shared face, where both rounds' rails on the walls end, and `R = r`: a horn
//! torus whose pole is that point (the pin's horn case, which its square cases always take).
//! The face is bounded by the two end sections (meridians from the pole to the shared face),
//! the arc on the shared face about the side edge, and the pole, a collapsed edge.
//!
//! **Deviations.** The pin's tangency test reads the walls' normals against its corner's
//! angle; here the knife-edge rule (`chain::decide_sides`, [`crate::chain`]'s rounding) reads
//! the side edge's convexity from wall 1's outward normal against round 2's edge, and calls
//! it tangent where that does not show. The torus is built where both rounds are cylinders
//! (lines between planes); a square turn on a curved wall (a round that is a torus) is
//! refused as not square, the pin builds it: research 88, "`PT8b` as built", Open.

use core::fmt;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, UseGeom};
use scx_curve::Curve;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Surface, pcurve_of};

use super::{
    At, Contact, CornerError, CornerFace, SidesFrom, arc, axis, ball_round, bend_of, end_on,
    ends_at, face_at, plane_round, size_of, trim_rail,
};
use crate::{BlendAsk, BlendFace, Corner, Plan};

/// Why a swept turn is not built at a turn of two rounds (the pin's `TurnRefusal`, its
/// texts).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SweptRefusal {
    /// One closed round meets itself at the turn: there is no second round.
    OneRound,
    /// The vertex has other than three edges.
    NotThreeEdges,
    /// The two rounds share no face, or the side edge does not part their other faces.
    NoSharedFace,
    /// A round that adds material meets one that takes it off.
    MixedConvexity,
    /// The rounds are not ball rounds of one constant radius.
    NotEqualConstant,
    /// The side edge has the rounds' own convexity: no ball of any radius passes it. The
    /// edge must be rounded first, at a radius of at least `radius`; `edge` is the first
    /// round's edge (the pin's fit edge).
    NoRoom {
        /// The first round's edge.
        edge: EdgeId,
        /// The side edge between the rounds.
        side: EdgeId,
        /// Whether the side edge is concave.
        concave: bool,
        /// The rounds' radius.
        radius: Length,
    },
    /// The side edge's faces meet tangentially at the vertex.
    TangentSide,
    /// The side edge is not a line square to both rounded edges, the shared face is not a
    /// plane, or a round is not a cylinder.
    NotSquare,
    /// The turn is so near straight that the torus's arc on the shared face, `arc` (the
    /// radius times the turn's sine), is within the section tolerance: its two meridians are
    /// one rib and there is no face between them (row `PF505`). The mitre there stands from
    /// the ball's corner by the radius times the turn's cube over 12, far within it.
    NearStraight {
        /// The torus's arc across the turn.
        arc: Length,
    },
}

impl SweptRefusal {
    /// What kind of failure: [`SweptRefusal::NoRoom`] refuses the asks (their size is not
    /// the cause, the sharp edge is), the rest are not built yet.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoRoom { .. } => ErrorKind::Refused,
            _ => ErrorKind::Unsupported,
        }
    }
}

impl fmt::Display for SweptRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OneRound => write!(
                f,
                "a swept turn is built between two rounds (not yet where one closed round \
                 meets itself)"
            ),
            Self::NotThreeEdges => write!(
                f,
                "a swept turn is built where three edges meet (not yet at a corner of four)"
            ),
            Self::NoSharedFace => {
                write!(f, "a swept turn is built where the two rounds share a face")
            }
            Self::MixedConvexity => write!(
                f,
                "a swept turn is built between rounds of one convexity (not yet between a \
                 round that adds material and one that takes it off)"
            ),
            Self::NotEqualConstant => write!(
                f,
                "a swept turn is built between constant rounds of one radius (not yet between \
                 unequal or variable rounds)"
            ),
            Self::NoRoom {
                concave, radius, ..
            } => write!(
                f,
                "a swept turn cannot pass the sharp {} corner edge between the rounds; round \
                 that edge at a radius of at least {} first",
                if *concave { "concave" } else { "convex" },
                radius.mm()
            ),
            Self::TangentSide => write!(
                f,
                "a swept turn is built at a sharp side edge (not at a tangent seam)"
            ),
            Self::NotSquare => write!(
                f,
                "a swept turn is built where the side edge is straight and square to both \
                 rounded edges on a plane (not yet at a curved or drafted side edge)"
            ),
            Self::NearStraight { arc } => write!(
                f,
                "a swept turn is built where its torus spans more than the section tolerance \
                 across the turn (here {}: the turn is too near straight)",
                arc.mm()
            ),
        }
    }
}

/// The faces of `e`.
fn faces_of(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edge(e)
        .map_or_else(Vec::new, |x| x.fins().map(|f| f.face).collect())
}

/// The unit normal of `face` out of the material at the end of `side` on vertex `v`, read
/// from `side`'s pcurve on the face.
fn outward_at(body: &Brep, side: EdgeId, face: FaceId, v: scx_brep::VertexId) -> Option<Vec3> {
    let edge = body.edge(side)?;
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return None;
    };
    let (t, approach) = if edge.start().id() == v {
        (interval.min(), Approach::Above)
    } else {
        (interval.max(), Approach::Below)
    };
    let u = edge.uses().find(|u| u.face().id() == face)?;
    let UseGeom::Pcurve { curve, .. } = u.geom() else {
        return None;
    };
    let f = u.face();
    let n = Vec3::from(f.surface().normal(curve.point(t), [approach; 2])?);
    Some(if f.shell(FaceSide::Front).region().is_solid() {
        -n
    } else {
        n
    })
}

/// Whether the pin's swept turn builds `corner`, a turn of two rounds of `plan` (planned
/// from `asks` on `body`): `Ok` where it does, else why not, in the pin's order.
pub(crate) fn classify(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    corner: &Corner,
) -> Result<(), SweptRefusal> {
    let v = corner.vertex();
    let &[e1, e2] = corner.blended() else {
        return Err(SweptRefusal::OneRound);
    };
    if e1 == e2 {
        return Err(SweptRefusal::OneRound);
    }
    let &[side] = corner.others() else {
        return Err(SweptRefusal::NotThreeEdges);
    };
    // the shared face, and each round's other face, the side edge's two
    let (f1, f2) = (faces_of(body, e1), faces_of(body, e2));
    let common = f1.iter().copied().find(|f| f2.contains(f));
    let other = |fs: &[FaceId], c: FaceId| match fs {
        [a, b] if *a == c => Some(*b),
        [a, b] if *b == c => Some(*a),
        _ => None,
    };
    let walls = common.and_then(|c| Some((c, other(&f1, c)?, other(&f2, c)?)));
    let fs = faces_of(body, side);
    let Some((common, w1, w2)) =
        walls.filter(|(_, w1, w2)| w1 != w2 && fs.contains(w1) && fs.contains(w2))
    else {
        return Err(SweptRefusal::NoSharedFace);
    };
    let bend = bend_of(plan, e1);
    if bend.is_none() || bend != bend_of(plan, e2) {
        return Err(SweptRefusal::MixedConvexity);
    }
    // what the exact torus needs, before the side edge's refusal names a size
    let tol = body.resolution().approx().mm();
    let radius = match (size_of(plan, asks, e1), size_of(plan, asks, e2)) {
        (Some(a), Some(b))
            if ball_round(plan, asks, e1)
                && ball_round(plan, asks, e2)
                && (a.mm() - b.mm()).abs() <= tol =>
        {
            a
        }
        _ => return Err(SweptRefusal::NotEqualConstant),
    };
    // the side edge's convexity: wall 1 against round 2's edge leaving the vertex (the
    // knife-edge rule), tangent where that does not show
    let (Some(n1), Some(n2), Some(t2)) = (
        outward_at(body, side, w1, v),
        outward_at(body, side, w2, v),
        crate::runout::leaving(body, e2, v),
    ) else {
        return Err(SweptRefusal::NotSquare);
    };
    let into = n1.dot(t2);
    let concave = bend == Some(crate::Bend::Concave);
    if into.abs() >= crate::chain::ROUNDING {
        let side_concave = into > 0.0;
        if side_concave == concave {
            return Err(SweptRefusal::NoRoom {
                edge: e1,
                side,
                concave: side_concave,
                radius,
            });
        }
    } else if n1.dot(n2) > 0.0 {
        return Err(SweptRefusal::TangentSide);
    }
    // square: the side edge a line, square to both rounded edges within tol / r, on a plane
    let sin_tol = tol / radius.mm();
    let line = body.edge(side).and_then(|x| match x.shape() {
        EdgeShape::Curve {
            curve: Curve::Line(l),
            ..
        } => Some(l.direction()),
        _ => None,
    });
    let t1 = crate::runout::leaving(body, e1, v);
    let plane = body
        .face(common)
        .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)));
    let square = match (line.and_then(Vec3::normalized), t1) {
        (Some(d), Some(t1)) => {
            let d = d.as_vec();
            d.dot(t1).abs() <= sin_tol && d.dot(t2).abs() <= sin_tol
        }
        _ => false,
    };
    if !(square && plane && plane_round(body, e1) && plane_round(body, e2)) {
        return Err(SweptRefusal::NotSquare);
    }
    // the torus's arc across the turn, its two meridians' distance on the shared face: within
    // the section tolerance they are one rib, and the build would fail only after the whole
    // blend (row PF505)
    let arc = t1.map_or(0.0, |t1| radius.mm() * t1.cross(t2).length());
    if arc <= body.resolution().xsect().mm() {
        return Err(SweptRefusal::NearStraight {
            arc: Length::from_mm(arc),
        });
    }
    Ok(())
}

/// The rail ends of face end `x` after its trim, by face.
type Ends = [(FaceId, Point3); 2];

/// Solves a swept turn at `v` ([`classify`] routed it): each round trimmed at its section
/// through the side edge (the plane through the vertex square to its axis), the two rails
/// on the walls ending at the torus's pole and the two on the shared face apart; the horn
/// torus about the side edge through the pole meets each round on its end section, a
/// meridian, and the shared face on the arc about the side edge between the two rails'
/// ends there, a new edge.
pub(crate) fn swept_turn(
    body: &Brep,
    all: &mut [Vec<BlendFace>],
    v: scx_brep::VertexId,
    reach: f64,
    res: Resolution,
) -> Result<CornerFace, CornerError> {
    let at = ends_at(all, v);
    let &[a, b] = at.as_slice() else {
        return Err(CornerError::Faces);
    };
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let mut balls = Vec::with_capacity(2);
    let mut ends: Vec<Ends> = Vec::with_capacity(2);
    for x in [a, b] {
        let f = face_at(all, x)?;
        let (c, u) = axis(f, x.2)?;
        let o = c.frame().origin();
        // the ball at the section through the vertex: the vertex's foot on the axis
        let centre = o + u * u.dot(vertex - o);
        let (surface, edge) = (f.surface.clone(), f.edge);
        let [r0, r1] = &mut f.rails;
        let p0 = trim_rail(body, &surface, r0, x.2, centre, u, res, edge)?;
        let p1 = trim_rail(body, &surface, r1, x.2, centre, u, res, edge)?;
        ends.push([(r0.face, p0), (r1.face, p1)]);
        balls.push((centre, u, c.radius().mm()));
    }
    let (&[ea, eb], &[(ca, ua, r), (cb, ub, rb)]) = (ends.as_slice(), balls.as_slice()) else {
        return Err(CornerError::Faces);
    };
    if !((r - rb).abs() <= reach) {
        return Err(CornerError::Apart {
            gap: (r - rb).abs(),
        });
    }
    // the shared face, and each rail's end on it and on its wall
    let common = ea
        .iter()
        .map(|(g, _)| *g)
        .find(|g| eb.iter().any(|(h, _)| h == g))
        .ok_or(CornerError::Faces)?;
    let split = |e: Ends| -> Result<(Point3, Point3), CornerError> {
        let on = e
            .iter()
            .find(|(g, _)| *g == common)
            .ok_or(CornerError::Faces)?;
        let off = e
            .iter()
            .find(|(g, _)| *g != common)
            .ok_or(CornerError::Faces)?;
        Ok((on.1, off.1))
    };
    let ((pa, sa), (pb, sb)) = (split(ea)?, split(eb)?);
    // the side edge: square to both axes, through the vertex
    let d = ua
        .cross(ub)
        .normalized()
        .ok_or(CornerError::Shape)?
        .as_vec();
    let foot = |p: Point3| vertex + d * d.dot(p - vertex);
    let (oa, ob) = (foot(ca), foot(cb));
    let gap = (oa - ob).length();
    if !(gap <= reach) {
        return Err(CornerError::AxesApart { gap });
    }
    // the pole: both walls' rails end there, and each ball is r from it (a horn torus)
    let pole = oa;
    for (s, c) in [(sa, ca), (sb, cb)] {
        let gap = (s - pole).length().max(((c - pole).length() - r).abs());
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    // the torus: z along the side edge, the seam opposite the patch
    let mid = (ca - pole) + (cb - pole);
    let frame = Frame::new(pole, d, -mid).ok_or(CornerError::Shape)?;
    let torus = scx_surface::Torus::horn(frame, Length::from_mm(r), Sense::Forward)
        .map_err(|_| CornerError::Shape)?;
    let surface = Surface::Torus(torus);
    // each round's end section, a meridian from its rail on the shared face to the pole
    let mut ribs = Vec::with_capacity(2);
    for (k, (x, (e, (c, u)))) in [a, b]
        .into_iter()
        .zip([ea, eb].into_iter().zip([(ca, ua), (cb, ub)]))
        .enumerate()
    {
        let [(_, p), (_, q)] = e;
        let (curve, over) = arc(c, u, r, p, q)?;
        end_on(all, x, v, k, &curve, over, &surface, res, &mut ribs)?;
    }
    // the arc on the shared face, r about the side edge between the rails' ends there
    let support = body.face(common).ok_or(CornerError::Faces)?.surface();
    let (curve, over) = arc(foot(pa), d, r, pa, pb)?;
    let contact = Contact {
        face: common,
        on_corner: pcurve_of(&curve, &surface, over, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve, support, over, res).map_err(CornerError::Pcurve)?,
        curve,
        over,
    };
    let like: At = a;
    Ok(CornerFace {
        vertex: v,
        surface,
        ribs,
        like,
        sides: SidesFrom::Rib,
        contacts: vec![contact],
        seams: Vec::new(),
        pole: true,
    })
}
