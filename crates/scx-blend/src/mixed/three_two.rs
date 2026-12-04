// Written for solidcorex. Apache-2.0.
//! The 3x2 mixed-convexity corner (row `PT11e`): two rounds of opposite convexity and one
//! unblended edge `Eu` at a vertex `V` ([`CornerRoute::ThreeTwo`](crate::corner::CornerRoute::ThreeTwo)),
//! the pin's `blend::fillet_corner::topology::mixed_3x2::make_3x2_mixed_corner_topology`.
//!
//! **The roles.** The two rounds share a face `T` (the common face) and each has a side
//! face: the faces `Eu` lies between. One round, the *cross* round, has its side rail meet
//! `Eu` itself (at `fv0`); the other, the *extended* round, has its side rail meet `Eu`'s
//! line past `V` (at `fv2`), on `Eu`'s extension. The pin picks the cross round by `Eu`'s
//! convexity (`cross_uses_convex_fillet`, WR-524: the round of the other convexity, so the
//! concave round in an L-shaped box, where `Eu` is convex); here the roles are read from where the rails meet `Eu`'s line, and where
//! `Eu` is sharp the pin's rule must agree or the corner is refused
//! ([`ThreeTwoStep::Roles`]). Where `Eu`'s faces are tangent at `V` the pin breaks the tie
//! by the convex round's face turn (`check_face_complimentary_corner_concavity`, WR-597);
//! here the rails' meeting with the line decides it, the same question asked of the
//! geometry the face turn stands for.
//!
//! **The face.** The rounds' rails on `T` cross at `fv1`. The corner face is the plane `P`
//! through `Eu`'s line and `fv1`, bounded by the cross round's section by `P` from `fv0` to
//! `fv1` (rib slot 0), the extended round's section from `fv1` to `fv2` (rib slot 1), and
//! the line `fv2`–`fv0` along `Eu`'s line on the extended round's side face (a contact). The
//! cross round's rails are trimmed to `fv0` (side) and `fv1` (`T`), the extended round's to
//! `fv2` and `fv1`; `Eu` re-ends at `fv0`, and `V` goes. The pin also extends the face
//! between `Eu` and the cross round past `Eu` (`find_surface_extension_dist_at_corner`) to
//! intersect its patch; the plane needs no extension, since it contains `Eu`'s line.
//!
//! **Exactness.** The vertices are closed-form crossings of lines and circles (`fv0`, `fv2`
//! with `Eu`'s line, `fv1` in `T`). A rib is the closed-form section of its round by `P`
//! where one exists (a cylinder's ellipse or line, a torus cut through its axis); else (a
//! torus cut off its axis, a quartic) it is marched between its two end feet as the pin's
//! rib is, and its record is Sampled ([`Owed::ThreeTwoRib`]). A shape outside this (a
//! curved `T`, a curved `Eu`, rails that are not lines or circles) is refused by name.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Plane, Surface, pcurve_of};

use super::{Flat, MixedError, Solved, crossings, flat, inside, lift, run_faces, surface, trim_to};
use crate::corner::{At, Contact, CornerError, CornerFace, SidesFrom, ends_at, face_at};
use crate::plan::{Bend, Character};
use crate::rib_march::Miss;
use crate::{FaceEnd, Plan, Rib};

/// One of the 3x2 corner's vertices, as the module docs name them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ThreeTwoPoint {
    /// A round's side rail across `Eu`'s line.
    OnLine,
    /// The rounds' rails crossing on `T` (`fv1`).
    Crossing,
}

/// The step of the 3x2 corner that refuses ([`MixedError::ThreeTwo`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ThreeTwoStep {
    /// The plan has no corner of two blended edges and one other at the vertex.
    NotThreeTwo {
        /// The vertex.
        vertex: VertexId,
    },
    /// The unblended edge is not a line through the vertex.
    UnblendedNotLine {
        /// The unblended edge.
        edge: EdgeId,
    },
    /// The rounds share no plane face, or their side faces are not the unblended edge's.
    Faces,
    /// A rail is not a line or a circle, or a crossing is missing or not unique.
    Crossing {
        /// Which.
        point: ThreeTwoPoint,
        /// How many were found.
        found: usize,
    },
    /// The side rails do not meet `Eu`'s line one on the edge and one past the vertex.
    Sides,
    /// The pin's role rule (`cross_uses_convex_fillet`) names the other round than the
    /// rails' meeting with `Eu`'s line.
    Roles,
    /// The corner's points coincide, so the plane or a rib has no room.
    NoRoom,
    /// A round's section by the corner's plane has no piece through both its ends, or the
    /// march between them declines.
    Section {
        /// The round's edge.
        edge: EdgeId,
    },
}

impl ThreeTwoStep {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotThreeTwo { .. } => "mixed_3x2_not_three_two",
            Self::UnblendedNotLine { .. } => "mixed_3x2_unblended_not_line",
            Self::Faces => "mixed_3x2_faces",
            Self::Crossing { .. } => "mixed_3x2_crossing",
            Self::Sides => "mixed_3x2_sides",
            Self::Roles => "mixed_3x2_roles",
            Self::NoRoom => "mixed_3x2_no_room",
            Self::Section { .. } => "mixed_3x2_section",
        }
    }
}

const fn refuse(step: ThreeTwoStep) -> CornerError {
    CornerError::Mixed(MixedError::ThreeTwo { step })
}

/// One round at the corner, read off its blend face.
struct Round {
    edge: EdgeId,
    at: At,
    side: FaceId,
    surface: Surface,
    /// The rail on the side face, then on `T`.
    rails: [(Curve, Extent1d, Curve2); 2],
}

/// A rib: its curve, run, pcurves on the round and on the plane, and its record.
struct Made {
    curve: Curve,
    over: Extent1d,
    on_blend: Curve2,
    on_plane: Curve2,
    sampled: Option<Arc<Recorded>>,
}

/// Solves the 3x2 corner at `v` of the rounds on `edges` (module docs).
///
/// Work: per round its two rails read; three closed-form crossings; one plane; per round
/// one closed-form section by the plane, or a march between its ends; four rail trims and
/// their closed-form pcurves; the ribs' and the contact's pcurves on the plane.
///
/// # Errors
///
/// [`CornerError::Mixed`] with [`MixedError::ThreeTwo`] naming the step;
/// [`CornerError::Faces`] where the rounds' face ends are not the corner's two;
/// [`CornerError::Trim`] where a rail does not reach its new end;
/// [`CornerError::Pcurve`] for a pcurve on an analytic face;
/// [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) fn corner(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<crate::BlendFace>],
    v: VertexId,
    edges: [EdgeId; 2],
    tolerance: Length,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Solved, CornerError> {
    let tol = tolerance.mm();
    let c = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == v)
        .ok_or_else(|| refuse(ThreeTwoStep::NotThreeTwo { vertex: v }))?;
    let &[eu] = c.others() else {
        return Err(refuse(ThreeTwoStep::NotThreeTwo { vertex: v }));
    };
    let vp = body
        .vertex(v)
        .ok_or_else(|| refuse(ThreeTwoStep::NotThreeTwo { vertex: v }))?
        .point();
    let (d, length, eu_faces) = unblended(body, eu, vp, tol)?;

    // the common plane face and each round's side face
    let faces = [
        run_faces(plan, edges[0]).map_err(CornerError::Mixed)?,
        run_faces(plan, edges[1]).map_err(CornerError::Mixed)?,
    ];
    let top = faces[0]
        .iter()
        .copied()
        .find(|f| faces[1].contains(f))
        .ok_or_else(|| refuse(ThreeTwoStep::Faces))?;
    let Some(Surface::Plane(top_plane)) = surface(body, top) else {
        return Err(refuse(ThreeTwoStep::Faces));
    };
    let frame = *top_plane.frame();
    let sides = faces.map(|f| f.into_iter().find(|&x| x != top));
    let [Some(s0), Some(s1)] = sides else {
        return Err(refuse(ThreeTwoStep::Faces));
    };
    if !(eu_faces.contains(&s0) && eu_faces.contains(&s1) && s0 != s1) {
        return Err(refuse(ThreeTwoStep::Faces));
    }

    // each round's face end at the corner and its rails there
    let at = ends_at(all, v);
    let mut found = [None, None];
    for &x in &at {
        let edge = face_at(all, x)?.edge;
        if let Some(k) = edges.iter().position(|&e| e == edge)
            && let Some(slot) = found.get_mut(k)
        {
            if slot.is_some() {
                return Err(CornerError::Faces);
            }
            *slot = Some(x);
        }
    }
    let ([Some(x0), Some(x1)], 2) = (found, at.len()) else {
        return Err(CornerError::Faces);
    };
    let mut read = |x: At, edge: EdgeId, side: FaceId| -> Result<Round, CornerError> {
        let f = face_at(all, x)?;
        let rail = |face: FaceId| {
            f.rails
                .iter()
                .find(|r| r.face == face)
                .map(|r| (r.curve.clone(), r.over, r.on_blend.clone()))
                .ok_or(CornerError::Faces)
        };
        Ok(Round {
            edge,
            at: x,
            side,
            surface: f.surface.clone(),
            rails: [rail(side)?, rail(top)?],
        })
    };
    let rounds = [read(x0, edges[0], s0)?, read(x1, edges[1], s1)?];

    // each side rail across Eu's line: one on the edge (the cross round), one past V
    let hit = |r: &Round| -> Result<(Point3, f64), CornerError> {
        let hits = on_line(&r.rails[0].0, vp, d, tol);
        let best = hits
            .into_iter()
            .map(|p| (p, (p - vp).dot(d)))
            .min_by(|a, b| a.1.abs().total_cmp(&b.1.abs()));
        best.ok_or_else(|| {
            refuse(ThreeTwoStep::Crossing {
                point: ThreeTwoPoint::OnLine,
                found: 0,
            })
        })
    };
    let (h0, h1) = (hit(&rounds[0])?, hit(&rounds[1])?);
    let on_edge = |s: f64| s > tol && s < length - tol;
    let cross = match (on_edge(h0.1), on_edge(h1.1)) {
        (true, false) if h1.1 < -tol => 0,
        (false, true) if h0.1 < -tol => 1,
        _ => return Err(refuse(ThreeTwoStep::Sides)),
    };
    let [rc, re] = if cross == 0 {
        let [a, b] = rounds;
        [a, b]
    } else {
        let [a, b] = rounds;
        [b, a]
    };
    let (fv0, fv2) = if cross == 0 {
        (h0.0, h1.0)
    } else {
        (h1.0, h0.0)
    };
    roles(body, plan, eu, rc.edge, (fv0 - vp).length(), budget, stop)?;

    // the rails' crossing on T nearest V, inside both runs
    let flat_of = |r: &Round| {
        flat(&r.rails[1].0, &frame, tol).ok_or_else(|| {
            refuse(ThreeTwoStep::Crossing {
                point: ThreeTwoPoint::Crossing,
                found: 0,
            })
        })
    };
    let (fc, fe) = (flat_of(&rc)?, flat_of(&re)?);
    let mut fv1s: Vec<Point3> = crossings(fc, fe)
        .into_iter()
        .filter_map(|p| lift(&rc.rails[1].0, fc, &frame, p))
        .filter(|&p| {
            inside(&(rc.rails[1].0.clone(), rc.rails[1].1), p, tol)
                && inside(&(re.rails[1].0.clone(), re.rails[1].1), p, tol)
        })
        .collect();
    fv1s.sort_by(|a, b| (*a - vp).length().total_cmp(&(*b - vp).length()));
    let fv1 = *fv1s.first().ok_or_else(|| {
        refuse(ThreeTwoStep::Crossing {
            point: ThreeTwoPoint::Crossing,
            found: 0,
        })
    })?;

    // the plane through Eu's line and fv1
    let off = fv1 - vp;
    let away = off - d * off.dot(d);
    if away.length() <= tol || (fv0 - vp).length() <= tol || (fv2 - vp).length() <= tol {
        return Err(refuse(ThreeTwoStep::NoRoom));
    }
    let normal = d.cross(away);
    let plane = Plane::new(Frame::new(vp, normal, d).ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?);
    let ps = Surface::Plane(plane);

    // the ribs: the cross round fv0 to fv1, the extended one fv1 to fv2
    let rib_c = rib(&rc, &plane, &ps, [fv0, fv1], tol, res, budget, stop)?;
    let rib_e = rib(&re, &plane, &ps, [fv2, fv1], tol, res, budget, stop)?;

    // the rails trimmed: on T to fv1, on the side faces to fv0 and fv2
    for (r, to) in [(&rc, fv0), (&re, fv2)] {
        let f = face_at(all, r.at)?;
        let (s, edge) = (f.surface.clone(), f.edge);
        for rail in &mut f.rails {
            let p = if rail.face == top {
                fv1
            } else if rail.face == r.side {
                to
            } else {
                return Err(CornerError::Faces);
            };
            trim_to(body, &s, rail, r.at.2, p, res, tol, edge)?;
        }
    }
    let mut on_plane = Vec::with_capacity(2);
    for (slot, (r, m)) in [(&rc, rib_c), (&re, rib_e)].into_iter().enumerate() {
        let f = face_at(all, r.at)?;
        if let Some(end) = f.ends.get_mut(r.at.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib: Rib {
                    curve: m.curve,
                    over: m.over,
                    on_blend: m.on_blend,
                    on_face: None,
                    sampled: m.sampled,
                    grown: None,
                },
            };
        }
        on_plane.push((slot, m.on_plane));
    }
    // the contact fv2 to fv0 on the extended round's side face, along Eu's line
    let line = Line::new(fv2, fv0 - fv2).map_err(|_| refuse(ThreeTwoStep::NoRoom))?;
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?;
    let curve = Curve::Line(line);
    let support = body.face(re.side).ok_or(CornerError::Faces)?.surface();
    let contact = Contact {
        face: re.side,
        on_corner: pcurve_of(&curve, &ps, unit, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve, support, unit, res).map_err(CornerError::Pcurve)?,
        curve,
        over: unit,
    };
    Ok(Solved {
        faces: vec![CornerFace {
            vertex: v,
            surface: ps,
            ribs: on_plane,
            like: rc.at,
            sides: SidesFrom::Rib,
            contacts: vec![contact],
            seams: Vec::new(),
            pole: false,
        }],
        points: vec![
            (fv0, vec![rc.side, re.side]),
            (fv2, vec![re.side]),
            (fv1, vec![top]),
        ],
    })
}

/// `Eu`'s unit direction from `V` into it, its length and its two faces: a line through `V`.
fn unblended(
    body: &Brep,
    eu: EdgeId,
    vp: Point3,
    tol: f64,
) -> Result<(Vec3, f64, [FaceId; 2]), CornerError> {
    let bad = refuse(ThreeTwoStep::UnblendedNotLine { edge: eu });
    let e = body.edge(eu).ok_or(bad)?;
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = e.shape()
    else {
        return Err(bad);
    };
    let (p0, p1) = (line.point(interval.min()), line.point(interval.max()));
    let (near, far) = if (p0 - vp).length() <= (p1 - vp).length() {
        (p0, p1)
    } else {
        (p1, p0)
    };
    let along = far - near;
    let len = along.length();
    if (near - vp).length() > tol || len.is_nan() || len <= tol {
        return Err(bad);
    }
    let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let [a, b] = fins[..] else {
        return Err(refuse(ThreeTwoStep::Faces));
    };
    Ok((along * (1.0 / len), len, [a, b]))
}

/// The pin's role rule (`cross_uses_convex_fillet`) against the rails: where `Eu` is sharp,
/// the cross round is the one of the other convexity (the convex round where `Eu` is
/// concave; the pin's `IsConvexRadialSector` holds for a concave edge, as its swap of the
/// rounds reads it). `size` is the ball's scale the edge's convexity is read at.
fn roles(
    body: &Brep,
    plan: &Plan,
    eu: EdgeId,
    cross: EdgeId,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let bend = plan
        .chains()
        .iter()
        .find(|c| c.chain().links().iter().any(|l| l.edge() == cross))
        .map(crate::plan::Planned::bend)
        .ok_or_else(|| refuse(ThreeTwoStep::Roles))?;
    match crate::plan::character(body, eu, size, budget, stop) {
        Ok(Character::Sharp(b)) if b != bend => Ok(()),
        // tangent faces at V (WR-597): the rails decide (module docs)
        Ok(Character::Smooth) => Ok(()),
        Err(crate::PlanError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(CornerError::Stopped),
        Ok(Character::Sharp(Bend::Convex | Bend::Concave)) | Err(_) => {
            Err(refuse(ThreeTwoStep::Roles))
        }
    }
}

/// The points of a line or circle `c` on the line through `o` along unit `d`, within `tol`.
pub(super) fn on_line(c: &Curve, o: Point3, d: Vec3, tol: f64) -> Vec<Point3> {
    match c {
        Curve::Line(l) => {
            let (q, w) = (l.origin(), l.direction());
            let n = d.cross(w);
            let nn = n.dot(n);
            if nn <= 1e-24 * w.dot(w) {
                return vec![];
            }
            // the closest points: o + s d and q + t w
            let r = q - o;
            let s = r.cross(w).dot(n) / nn;
            let t = r.cross(d).dot(n) / nn;
            let (a, b) = (o + d * s, q + w * t);
            if (a - b).length() <= tol {
                vec![a]
            } else {
                vec![]
            }
        }
        Curve::Circle(k) => {
            let (centre, z, r) = (k.frame().origin(), k.frame().z().as_vec(), k.radius().mm());
            let dz = d.dot(z);
            if dz.abs() > 1e-9 {
                let p = o + d * ((centre - o).dot(z) / dz);
                if ((p - centre).length() - r).abs() <= tol {
                    vec![p]
                } else {
                    vec![]
                }
            } else if (o - centre).dot(z).abs() <= tol {
                // the line in the circle's plane: a line-circle crossing there
                let x = k.frame().x().as_vec();
                let y = k.frame().y().as_vec();
                let to2 = |p: Point3| {
                    let q = p - centre;
                    Point2::new(q.dot(x), q.dot(y))
                };
                let line = Flat::Line {
                    o: to2(o),
                    d: Vec2::new(d.dot(x), d.dot(y)),
                };
                let circle = Flat::Circle {
                    c: Point2::new(0.0, 0.0),
                    r,
                };
                crossings(line, circle)
                    .into_iter()
                    .map(|p| centre + x * p.x + y * p.y)
                    .collect()
            } else {
                vec![]
            }
        }
        _ => vec![],
    }
}

/// The round `r`'s section by `plane` between `ends` (on its side rail, then on `T`): the
/// closed form where the analytic section has one, else the march between the ends,
/// Sampled ([`Owed::ThreeTwoRib`]).
#[allow(clippy::too_many_arguments)]
fn rib(
    r: &Round,
    plane: &Plane,
    ps: &Surface,
    ends: [Point3; 2],
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made, CornerError> {
    let bad = refuse(ThreeTwoStep::Section { edge: r.edge });
    // each end on the round, by its rail's pcurve at the rail's parameter there
    let mut uv_b = [Point2::new(0.0, 0.0); 2];
    for ((slot, (curve, over, pc)), p) in uv_b.iter_mut().zip(&r.rails).zip(ends) {
        let foot = *curve.invert(p, None).map_err(|_| bad)?.foot();
        if foot.distance.is_nan() || foot.distance > tol {
            return Err(bad);
        }
        let mut t = foot.at;
        if let Some(period) = curve.domain().period() {
            let mid = 0.5 * (over.min() + over.max());
            t += period * ((mid - t) / period).round();
        }
        *slot = pc.point(t);
    }
    let mut uv_p = [Point2::new(0.0, 0.0); 2];
    for (slot, p) in uv_p.iter_mut().zip(ends) {
        let foot = ps
            .invert(p, None, None, budget, stop)
            .map_err(|_| bad)?
            .into_foot();
        *slot = foot.at;
    }
    let boxed = |[a, b]: [Point2; 2], grow: f64| {
        let (lo, hi) = (
            Point2::new(a.x.min(b.x), a.y.min(b.y)),
            Point2::new(a.x.max(b.x), a.y.max(b.y)),
        );
        let pad = Vec2::new(grow * (hi.x - lo.x) + 1e-9, grow * (hi.y - lo.y) + 1e-9);
        Extent2d::from_corners(lo - pad, hi + pad)
    };
    let be = boxed(uv_b, 0.25).ok_or(bad)?;
    let pe = boxed(uv_p, 1.0).ok_or(bad)?;
    let reach = 4.0 * tol;
    match analytic::section_by_plane(&r.surface, &be, plane, &pe, res) {
        Closed::Solved(Intersection::Pieces { curves, .. }) => {
            for piece in curves {
                // A near pair's curve is no section to the zone.
                if piece.near > Length::ZERO {
                    continue;
                }
                let curve = piece.curve;
                let mut feet = [0.0; 2];
                let mut near = true;
                for (slot, p) in feet.iter_mut().zip(ends) {
                    match curve.invert(p, None) {
                        Ok(i) if i.foot().distance <= reach => *slot = i.foot().at,
                        _ => near = false,
                    }
                }
                if !near {
                    continue;
                }
                let [ta, mut tb] = feet;
                if matches!(curve, Curve::Circle(_) | Curve::Ellipse(_)) {
                    let tau = core::f64::consts::TAU;
                    while tb - ta > 0.5 * tau {
                        tb -= tau;
                    }
                    while ta - tb > 0.5 * tau {
                        tb += tau;
                    }
                }
                let Some(over) = Extent1d::new(ta.min(tb), ta.max(tb)).filter(|x| x.length() > 0.0)
                else {
                    continue;
                };
                return Ok(Made {
                    on_blend: pcurve_of(&curve, &r.surface, over, res)
                        .map_err(CornerError::Pcurve)?,
                    on_plane: pcurve_of(&curve, ps, over, res).map_err(CornerError::Pcurve)?,
                    curve,
                    over,
                    sampled: None,
                });
            }
            Err(bad)
        }
        Closed::Solved(_) => Err(bad),
        _ => {
            let march = crate::rib_march::between(
                &r.surface,
                ps,
                [None, None],
                [(ends[0], [uv_b[0], uv_p[0]]), (ends[1], [uv_b[1], uv_p[1]])],
                res.approx().mm(),
                reach,
                budget,
                stop,
            );
            let m = match march {
                Ok(m) => m,
                Err(Miss::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(Miss::Stopped) => return Err(CornerError::Stopped),
                Err(Miss::Declined) => return Err(bad),
            };
            let acc = Accuracy::new(Length::from_mm(m.gap.max(f64::EPSILON))).ok_or(bad)?;
            let [on_blend, on_plane] = m.on;
            Ok(Made {
                curve: m.curve,
                over: m.over,
                on_blend,
                on_plane,
                sampled: Some(Arc::new(Recorded {
                    acc,
                    basis: Basis::Sampled {
                        owed: Owed::ThreeTwoRib,
                    },
                })),
            })
        }
    }
}
