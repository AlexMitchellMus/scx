// Written for solidcorex. Apache-2.0.
//! The concave N x N corner (rows `PT67g'b1` and `PT67g'b2`): three rounds of both
//! convexities at a vertex `V` with every edge rounded
//! ([`CornerRoute::ConcaveNxN`](crate::corner::CornerRoute::ConcaveNxN)), the pin's
//! `FilletCornerKind::ConcaveNByN` (`blend::fillet_corner::topology::concave_nxn`).
//!
//! **The roles.** Each two rounds share a face. Two rounds `A` and `B` bend alike and
//! share `T`, which turns past a half turn at `V` between them (the pin's
//! `find_concave_edgeuses`, the reflex face corner); the third round `K` bends the other way
//! and meets `A` on face `F_A` and `B` on face `F_B`. Other bends are refused
//! ([`ConcaveNxNStep::Roles`]). On `T` the rails run past `V` and may cross there, but the
//! corner does not use that crossing.
//!
//! **The vertices (the pin's topology).** `fa` is where `A`'s and `K`'s rails cross on
//! `F_A` (the pin's `RailXRail` vertex), `fb` the same for `B` and `K` on `F_B`. On `T`
//! the rails do not cross, so each of `A` and `B` ends at its own section: `ta` is the
//! point of `A`'s rail on `T` on `A`'s section through `fa` (the pin's `Mate` vertex), `tb`
//! the same for `B` through `fb`. A round's section is its plane square to its axis, so
//! `A` and `B` must be cylinders ([`ConcaveNxNStep::Mate`]).
//!
//! **The sides.** The corner face has four sides: a curve on `K` from `fb` to `fa`, `A`'s
//! section from `fa` to `ta`, the conic from `ta` to `tb` on `T` (the pin's
//! `RailRailInterpolation` edge, a contact on `T` here) and `B`'s section from `tb` to
//! `fb`. Each round is written as one exact rational Bezier patch ([`super::round`]) and its
//! side is the image of a polynomial curve in its parameters: on a cylinder the line of its
//! section; on `K`'s torus, whose ends sit at different angles about its axis, a cubic in
//! u over linear v, leaving each end in the one direction where its twist agrees with the
//! neighbour's (`slope`: the two rounds' second fundamental forms must agree on the two
//! sides' directions, which for rounds of opposite bend meeting at an angle is not `K`'s
//! section). The pin cuts its B-spline round by a plane through the ends there
//! (`create_uv_curve`); both are curves on the round between the same two points. On `T`
//! the side is the pin's (`calc_rail_rail_interpolation`, on a plane
//! `interpolate_endpts_and_tangents` in 3D; [`crate::open_end::interpolant`], one
//! implementation with the open end's): from `tb` leaving along `B`'s rail to `ta` arriving
//! along `A`'s, the conic whose middle control point is where the rails' tangent lines meet
//! (the circular arc where that point is as far from both ends, else the parabola), the
//! cubic Hermite where they meet behind an end, the line where both rails run along the
//! chord (row `PF1288`). Its transversal field is `T`'s normal crossed with the numerator of
//! its derivative, square to the side for the rational arc too. The pin's cubic
//! replacement (`test_rail_rail_interpolation_curve`, WR-300's
//! `create_cubic_rail_rail_interpolant`) runs where the corner vertex lies on the side's
//! convex side; on the `box_diff_cyl` rows it lies on the concave side (checked), so it
//! does not run there and is not built here.
//!
//! **The face (`PT67g'b2`).** The bicubically blended Coons patch in homogeneous
//! coordinates of the four sides and their ribbons ([`algebra::coons`]), each ribbon in
//! the span of its side, the side's derivative and the neighbour's transversal field: the
//! round's own `S_u` along the side (exact), `T`'s in-plane normal to the conic. The
//! ribbons meet the adjacent sides at the corners ([`algebra::first_order`]) and their
//! twists agree ([`algebra::twists`], within `1e-8` of the corner's size), so the patch
//! meets each neighbour G1 along the whole side, exact to rounding. The pin builds its
//! patch from non-rational approximations of the sides and makes it tangent at stations
//! (WR-547, `make_coons_patch_tangent_to_sides`); this one interpolates the exact sides and
//! is tangent by construction, so no record is Sampled. Its interior is not the pin's: the
//! volumes are judged against the pin's at its mass record's accuracy.
//!
//! **Past the corner (`PT67h`).** Where a round's rail leaves its face past `V` (an
//! [`Overflow::Leaves`](crate::Overflow) whose window starts at `V`, accepted by
//! `overflow::past_nxn`: the corner's face cuts the rail off before it), the face is the
//! pin's `corner_blend_4` fill instead: `K`'s side the line between its ends in `K`'s
//! parameters (the pin's plane cut), each side's cross tangent the pin's tangent field
//! (`SmTangentField`, the neighbours' end derivatives blended by `0.5 + 0.5 cos(pi t)` and
//! projected into the side's support's tangent plane, fitted as a cubic Hermite spline) and
//! the twists the mean of the two fields' (`sm_CreateCoonsSrf`, [`algebra::coons_mean`]).
//! WR-547 and WR-613 do not run. That face is tangent to the rounds only to the fields' fit,
//! so its ribs are Sampled ([`Owed::MixedCorner`]). The exact face misses the pin's volume
//! there (`box_diff_cyl` r1.0, `6.6e-4`); this one is within `2.4e-5`.
//!
//! A shape outside this (other than three rounds, a non-plane `T`, `A` or `B` not a
//! cylinder, a rail that is not a line or a circle) is refused by name.

use std::sync::Arc;

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Surface, TangentField, pcurve_of};

use super::algebra::{self, Crv, MixedStep, Side, Srf, TwistTerm};
use super::round::{round_patch, to_curve, u_of};
use super::tangent_sides::tangent_to_sides;
use super::three_two::on_line;
use super::{MixedError, Solved, inside, run_faces, surface, trim_to};
use crate::corner::{At, Contact, CornerError, CornerFace, SidesFrom, ends_at, face_at};
use crate::open_end::Interpolant;
use crate::{BlendFace, FaceEnd, Plan, Rib};

/// The step of the concave N x N corner that refuses ([`MixedError::ConcaveNxN`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ConcaveNxNStep {
    /// The plan has no corner of three blended edges and no other at the vertex.
    NotThree {
        /// The vertex.
        vertex: VertexId,
    },
    /// A pair of the rounds shares no single face, a round's face ends at the vertex are
    /// not one each, or `T` is not a plane.
    Faces,
    /// The rounds' bends are not two of one and one of the other (`K` the odd one).
    Roles,
    /// `K`'s rail and a neighbour's do not cross on their shared face inside both runs.
    Crossing {
        /// The neighbour's edge.
        edge: EdgeId,
    },
    /// A round beside `T` is not a cylinder, its rail on `T` not a line along its axis, or
    /// its section misses that rail's run.
    Mate {
        /// The round's edge.
        edge: EdgeId,
    },
    /// Two of the corner's points coincide.
    NoRoom,
    /// The patch's algebra refuses (a side's tangent off its neighbour's plane at a
    /// corner, twists that do not agree, a weight not positive).
    Patch {
        /// The algebra's step.
        step: MixedStep,
    },
}

impl ConcaveNxNStep {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotThree { .. } => "concave_nxn_not_three",
            Self::Faces => "concave_nxn_faces",
            Self::Roles => "concave_nxn_roles",
            Self::Crossing { .. } => "concave_nxn_crossing",
            Self::Mate { .. } => "concave_nxn_mate",
            Self::NoRoom => "concave_nxn_no_room",
            Self::Patch { .. } => "concave_nxn_patch",
        }
    }
}

const fn refuse(step: ConcaveNxNStep) -> CornerError {
    CornerError::Mixed(MixedError::ConcaveNxN { step })
}

const fn patch(step: MixedStep) -> CornerError {
    refuse(ConcaveNxNStep::Patch { step })
}

/// Solves the concave N x N corner at `v` (module docs).
///
/// Work: two crossings of a line with a line or a circle, two closed-form mates; three
/// round patches, two slopes from four local frames, three compositions with a curve; one
/// Coons patch with eight first-order solves and one twist solve; six rail trims; three ribs' and one contact's
/// pcurves.
///
/// # Errors
///
/// [`CornerError::Mixed`] with [`MixedError::ConcaveNxN`] naming the step, or the round
/// patch's [`MixedError::NotClosedForm`]; [`CornerError::Faces`] where the rounds' face
/// ends are not the corner's three; [`CornerError::Trim`] where a rail does not reach its
/// new end; [`CornerError::Pcurve`] for a pcurve.
#[allow(clippy::too_many_lines)]
pub(crate) fn corner(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    tolerance: Length,
    res: Resolution,
) -> Result<Solved, CornerError> {
    let tol = tolerance.mm();
    let not_three = refuse(ConcaveNxNStep::NotThree { vertex: v });
    let c = plan
        .corners()
        .iter()
        .find(|c| c.vertex() == v)
        .ok_or(not_three)?;
    let (&[e0, e1, e2], []) = (c.blended(), c.others()) else {
        return Err(not_three);
    };
    let edges = [e0, e1, e2];
    let vp = body.vertex(v).ok_or(not_three)?.point();
    let faces = [
        run_faces(plan, e0).map_err(CornerError::Mixed)?,
        run_faces(plan, e1).map_err(CornerError::Mixed)?,
        run_faces(plan, e2).map_err(CornerError::Mixed)?,
    ];

    // each round's face end at the corner
    let at = ends_at(all, v);
    let mut found: [Option<At>; 3] = [None; 3];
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
    let ([Some(x0), Some(x1), Some(x2)], 3) = (found, at.len()) else {
        return Err(CornerError::Faces);
    };
    let xs = [x0, x1, x2];
    let rail = |all: &mut [Vec<BlendFace>], i: usize, f: FaceId| {
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        face_at(all, x)?
            .rails
            .iter()
            .find(|r| r.face == f)
            .map(|r| (r.curve.clone(), r.over))
            .ok_or(CornerError::Faces)
    };

    // K: the round whose bend is the odd one; A and B share T
    let bend = |e: EdgeId| {
        plan.chains()
            .iter()
            .find(|c| c.chain().links().iter().any(|l| l.edge() == e))
            .map(crate::plan::Planned::bend)
    };
    let bends = edges.map(bend);
    let odd: Vec<usize> = bends
        .iter()
        .enumerate()
        .filter(|&(_, x)| bends.iter().filter(|&y| y == x).count() == 1)
        .map(|(i, _)| i)
        .collect();
    let (&[k], true) = (odd.as_slice(), bends.iter().all(Option::is_some)) else {
        return Err(refuse(ConcaveNxNStep::Roles));
    };
    let (a, b) = match k {
        0 => (1, 2),
        1 => (0, 2),
        _ => (0, 1),
    };
    // each pair's one shared face
    let edge_of = |i: usize| edges.get(i).copied().ok_or(CornerError::Faces);
    let shared = |i: usize, j: usize| {
        let (Some(fi), Some(fj)) = (faces.get(i), faces.get(j)) else {
            return Err(CornerError::Faces);
        };
        let common: Vec<FaceId> = fi.iter().copied().filter(|f| fj.contains(f)).collect();
        match common.as_slice() {
            &[f] => Ok(f),
            _ => Err(refuse(ConcaveNxNStep::Faces)),
        }
    };
    let top = shared(a, b)?;
    // K's rail and each neighbour's cross on their shared face
    let meet = |all: &mut [Vec<BlendFace>], i: usize| {
        let f = shared(i, k)?;
        let (ri, rk) = (rail(all, i, f)?, rail(all, k, f)?);
        crossing(&ri, &rk, vp, tol)
            .map(|x| (f, x))
            .ok_or(refuse(ConcaveNxNStep::Crossing { edge: edge_of(i)? }))
    };
    let ((fa_face, fa), (fb_face, fb)) = (meet(all, a)?, meet(all, b)?);
    let Some(Surface::Plane(top_plane)) = surface(body, top) else {
        return Err(refuse(ConcaveNxNStep::Faces));
    };
    let n_top = top_plane.frame().z().as_vec();

    // the mates on T: each of A's and B's rail on T at its section through fa or fb
    let mate = |all: &mut [Vec<BlendFace>], i: usize, from: Point3| {
        let edge = edge_of(i)?;
        let bad = refuse(ConcaveNxNStep::Mate { edge });
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        let Surface::Cylinder(cyl) = face_at(all, x)?.surface.clone() else {
            return Err(bad);
        };
        let (o, z) = (cyl.frame().origin(), cyl.frame().z().as_vec());
        let r = rail(all, i, top)?;
        let Curve::Line(line) = &r.0 else {
            return Err(bad);
        };
        let (q, d) = (line.origin(), line.direction());
        let dz = d.dot(z);
        if dz.is_nan() || dz.abs() <= 1e-9 * d.length() {
            return Err(bad);
        }
        let p = q + d * ((from - o).dot(z) - (q - o).dot(z)) / dz;
        if !inside(&r, p, tol) {
            return Err(bad);
        }
        // the rail leaves its run at `p` toward `V`: `fa` (or `fb`) lies inside the round's
        // run, `K`'s rail being offset from `V` into the shared face
        let toward = (vp - p).dot(d);
        if toward.is_nan() || toward == 0.0 {
            return Err(refuse(ConcaveNxNStep::NoRoom));
        }
        Ok((p, if toward > 0.0 { d } else { -d }))
    };
    let (ta, da) = mate(all, a, fa)?;
    let (tb, db) = mate(all, b, fb)?;
    let points = [fa, fb, ta, tb];
    for (i, p) in points.iter().enumerate() {
        if points.iter().skip(i + 1).any(|q| p.distance(*q) <= tol) {
            return Err(refuse(ConcaveNxNStep::NoRoom));
        }
    }
    // the side on T from tb to ta: the pin's rail-rail interpolation
    // (`calc_rail_rail_interpolation`, on a plane `interpolate_endpts_and_tangents` in 3D),
    // leaving tb along B's rail and arriving at ta along A's
    let chart = |p: Point3| {
        let d = p - top_plane.frame().origin();
        Point2::new(d.dot(*top_plane.frame().x()), d.dot(*top_plane.frame().y()))
    };
    let flat = |d: Vec3| Vec2::new(d.dot(*top_plane.frame().x()), d.dot(*top_plane.frame().y()));
    let (bez, w) = interpolant(chart(tb), chart(ta), flat(db), flat(-da))
        .ok_or(refuse(ConcaveNxNStep::NoRoom))?;
    let lift = |q: Point2| {
        top_plane.frame().origin()
            + top_plane.frame().x().as_vec() * q.x
            + top_plane.frame().y().as_vec() * q.y
    };
    let side_t: Vec<Point3> = bez.iter().map(|&q| lift(q)).collect();

    // the sides: K fb to fa (v = 0), T tb to ta (v = 1), B fb to tb (u = 0), A fa to ta (u = 1)
    let patch_of = |e: EdgeId, from: Point3, to: Point3| -> Result<(Srf, f64, f64), CornerError> {
        let srf = round_patch(plan, e, from, to).map_err(CornerError::Mixed)?;
        let u0 = u_of(plan, e, &srf, from).map_err(CornerError::Mixed)?;
        let u1 = u_of(plan, e, &srf, to).map_err(CornerError::Mixed)?;
        Ok((srf, u0, u1))
    };
    let (ek, ea, eb) = (edge_of(k)?, edge_of(a)?, edge_of(b)?);
    let (srf_k, uk0, uk1) = patch_of(ek, fb, fa)?;
    let (srf_a, ua, _) = patch_of(ea, fa, ta)?;
    let (srf_b, ub, _) = patch_of(eb, fb, tb)?;
    // K's side leaves each end in the direction whose twist agrees with the neighbour's
    // where a round's rail leaves past `V` (row `PT67h`) the corner is the pin's fill, whose K
    // side is the line between its ends in K's parameters
    let pin = crate::overflow::leaves_past(body, plan, v);
    let (s0, s1) = if pin {
        (uk1 - uk0, uk1 - uk0)
    } else {
        (
            slope(&srf_k, [uk0, 0.0], &srf_b, [ub, 0.0]).map_err(patch)?,
            slope(&srf_k, [uk1, 1.0], &srf_a, [ua, 0.0]).map_err(patch)?,
        )
    };
    let side_k = image(&srf_k, [uk0, 0.0], [uk1, 1.0], [s0, s1]).map_err(patch)?;
    let side_a = image(&srf_a, [ua, 0.0], [ua, 1.0], [0.0, 0.0]).map_err(patch)?;
    let side_b = image(&srf_b, [ub, 0.0], [ub, 1.0], [0.0, 0.0]).map_err(patch)?;
    let conic = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![
            side_t
                .iter()
                .zip(&w)
                .map(|(&p, &wi)| algebra::point(p, wi))
                .collect(),
        ],
    };
    // T's in-plane normal to the side, n x c' (c' by the numerator of its derivative)
    let across = Crv {
        brk: vec![0.0, 1.0],
        seg: vec![
            tangent_numerator(&side_t, &w)
                .ok_or(patch(MixedStep::Table))?
                .into_iter()
                .map(|d| algebra::dir(n_top.cross(d)))
                .collect(),
        ],
    };
    let size = 1.0
        + points
            .iter()
            .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(0.0, f64::max)
        + fa.distance(tb).max(fb.distance(ta));
    let (srf, on) = if pin {
        // each side's support and its uv there: the rounds' straight lines, the conic in T's
        // chart
        let round = |srf: &Srf| -> Result<Arc<Surface>, MixedStep> {
            Ok(Arc::new(Surface::Nurbs(Arc::new(algebra::srf_to_bspline(
                srf,
            )?))))
        };
        let table = patch(MixedStep::Table);
        let on = [
            Some((
                round(&srf_k).map_err(patch)?,
                uv_curve(&[[uk0, 0.0], [uk1, 1.0]]).ok_or(table)?,
            )),
            Some((
                Arc::new(Surface::Plane(*top_plane)),
                chart_curve(&bez, &w).ok_or(table)?,
            )),
            Some((
                round(&srf_b).map_err(patch)?,
                uv_curve(&[[ub, 0.0], [ub, 1.0]]).ok_or(table)?,
            )),
            Some((
                round(&srf_a).map_err(patch)?,
                uv_curve(&[[ua, 0.0], [ua, 1.0]]).ok_or(table)?,
            )),
        ];
        let srf = pin_fill([&side_k.0, &conic, &side_b.0, &side_a.0], on.clone()).map_err(patch)?;
        (srf, Some(on))
    } else {
        let srf = exact_fill(&side_k, &side_a, &side_b, &conic, &across, size)?;
        (srf, None)
    };
    // the pin's fill refined and its side rows projected into the sides' tangent planes, as
    // the pin's WR-547 (`PF1119`)
    let face = match &on {
        Some(on) => tangent_to_sides(&srf, on),
        None => algebra::srf_to_bspline(&srf),
    };
    let face = Surface::Nurbs(Arc::new(face.map_err(patch)?));

    // the rails trimmed to the corner's points
    let unit = Extent1d::new(0.0, 1.0).ok_or(refuse(ConcaveNxNStep::NoRoom))?;
    let ends = |i: usize| -> [(FaceId, Point3); 2] {
        if i == k {
            [(fa_face, fa), (fb_face, fb)]
        } else if i == a {
            [(fa_face, fa), (top, ta)]
        } else {
            [(fb_face, fb), (top, tb)]
        }
    };
    // the pin's fill is tangent to the rounds only to its fields' fit: its ribs are Sampled
    // ([`Owed::MixedCorner`]), at the corner's tolerance
    let sampled = if pin {
        let acc = Accuracy::new(tolerance).ok_or(CornerError::Patch)?;
        Some(Arc::new(Recorded {
            acc,
            basis: Basis::Sampled {
                owed: Owed::MixedCorner,
            },
        }))
    } else {
        None
    };
    let mut ribs = Vec::with_capacity(3);
    for (slot, (i, side)) in [(k, &side_k), (a, &side_a), (b, &side_b)]
        .into_iter()
        .enumerate()
    {
        let x = *xs.get(i).ok_or(CornerError::Faces)?;
        let f = face_at(all, x)?;
        let (s, edge) = (f.surface.clone(), f.edge);
        for r in &mut f.rails {
            let p = ends(i)
                .into_iter()
                .find(|(face, _)| *face == r.face)
                .map(|(_, p)| p)
                .ok_or(CornerError::Faces)?;
            trim_to(body, &s, r, x.2, p, res, tol, edge)?;
        }
        let curve = Curve::Nurbs(Arc::new(to_curve(&side.0).map_err(CornerError::Mixed)?));
        let on_blend = pcurve_of(&curve, &s, unit, res).map_err(CornerError::Pcurve)?;
        let on_corner = pcurve_of(&curve, &face, unit, res).map_err(CornerError::Pcurve)?;
        if let Some(end) = f.ends.get_mut(x.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib: Rib {
                    curve,
                    over: unit,
                    on_blend,
                    on_face: None,
                    sampled: sampled.clone(),
                    grown: None,
                    stands: None,
                },
            };
        }
        ribs.push((slot, on_corner));
    }
    // the contact tb to ta on T
    let curve = Curve::Nurbs(Arc::new(to_curve(&conic).map_err(CornerError::Mixed)?));
    let support = body.face(top).ok_or(CornerError::Faces)?.surface();
    let contact = Contact {
        face: top,
        on_corner: pcurve_of(&curve, &face, unit, res).map_err(CornerError::Pcurve)?,
        on_face: pcurve_of(&curve, support, unit, res).map_err(CornerError::Pcurve)?,
        curve,
        over: unit,
    };
    Ok(Solved {
        faces: vec![CornerFace {
            vertex: v,
            surface: face,
            ribs,
            like: x_of(&xs, a)?,
            sides: SidesFrom::Rib,
            contacts: vec![contact],
            seams: Vec::new(),
            pole: false,
        }],
        points: vec![
            (fa, vec![fa_face]),
            (fb, vec![fb_face]),
            (ta, vec![top]),
            (tb, vec![top]),
        ],
    })
}

fn x_of(xs: &[At; 3], i: usize) -> Result<At, CornerError> {
    xs.get(i).copied().ok_or(CornerError::Faces)
}

/// The exact G1 fill (`PT67g'b2`, module docs): the Coons patch of the four sides and their
/// ribbons, each ribbon meeting the adjacent sides at the corners and the twists agreeing.
fn exact_fill(
    side_k: &(Crv, Crv),
    side_a: &(Crv, Crv),
    side_b: &(Crv, Crv),
    conic: &Crv,
    across: &Crv,
    size: f64,
) -> Result<Srf, CornerError> {
    let mut sides: [Side; 4] = Default::default();
    for (s, (c, dir)) in sides.iter_mut().zip([
        side_k.clone(),
        (conic.clone(), across.clone()),
        side_b.clone(),
        side_a.clone(),
    ]) {
        s.c = c;
        s.dir = dir;
        algebra::side_ends(s).map_err(patch)?;
    }
    // first order: each ribbon's end = the adjacent side's tangent there
    for (s, e, from, at) in [
        (0, 0, 2, 0.0),
        (0, 1, 3, 0.0),
        (1, 0, 2, 1.0),
        (1, 1, 3, 1.0),
        (2, 0, 0, 0.0),
        (2, 1, 1, 0.0),
        (3, 0, 0, 1.0),
        (3, 1, 1, 1.0),
    ] {
        let table = patch(MixedStep::Table);
        let target =
            algebra::crv_deriv_at(&sides.get(from).ok_or(table)?.c, at, 1).map_err(patch)?;
        algebra::first_order(sides.get_mut(s).ok_or(table)?, e, target, size).map_err(patch)?;
    }
    let term = |side: usize, e: usize, sign: f64| TwistTerm { side, e, sign };
    algebra::twists(
        &mut sides,
        &[
            [term(0, 0, 1.0), term(2, 0, -1.0)],
            [term(0, 1, 1.0), term(3, 0, -1.0)],
            [term(1, 0, 1.0), term(2, 1, -1.0)],
            [term(1, 1, 1.0), term(3, 1, -1.0)],
        ],
        size,
        false,
    )
    .map_err(patch)?;
    let [s0, s1, s2, s3] = &sides;
    algebra::coons(s0, s1, s2, s3).map_err(patch)
}

/// Pieces of the cubic Hermite fit of a pin tangent field (`approximate_tangent_field`, which
/// is adaptive). On `box_diff_cyl` r1.0 the volume moves `1e-6` relative from 4 to 16 pieces
/// while the cost is five times, so four.
const FIELD_PIECES: usize = 4;

/// The pin's corner fill (`corner_blend_4` before WR-547 and WR-613): the bicubically blended
/// Coons patch of the four sides (`v = 0`, `v = 1`, `u = 0`, `u = 1`), each one's cross
/// tangent the pin's tangent field ([`TangentField`], `SmTangentField`: the two adjacent
/// sides' end derivatives blended and projected into the side's support's tangent plane),
/// fitted by its value and exact derivative as [`FIELD_PIECES`] cubic Hermite pieces (the
/// derivative at a stored end read just inside it, [`TangentField::fit_jet`]), the
/// corners' twists the mean of the two fields' (`sm_CreateCoonsSrf`). `on` holds each side's
/// support and the side's uv on it over `[0, 1]`; a side without one must be a point (a
/// three-sided patch's free side, the pin's degenerate curve that lies on no surface in
/// `corner_blend_4`), its cross tangent the cubic `t0, t0, t1, t1` between the two
/// neighbours' end tangents.
///
/// # Errors
///
/// [`MixedStep::FreeSideNotPoint`] for a side without support that is not a point;
/// [`MixedStep::SideLeavesTangentPlane`] where a field has no normal; [`MixedStep::Table`].
pub(crate) fn pin_fill(
    sides: [&Crv; 4],
    on: [Option<(Arc<Surface>, Curve2)>; 4],
) -> Result<Srf, MixedStep> {
    let [c0, c1, d0, d1] = sides;
    // each side's ends' neighbours: the v sides' fields run from d0's to d1's derivative,
    // the u sides' from c0's to c1's, at the side's own end parameter
    let ends = [(d0, d1, 0.0), (d0, d1, 1.0), (c0, c1, 0.0), (c0, c1, 1.0)];
    let unit_over = Extent1d::new(0.0, 1.0).ok_or(MixedStep::Table)?;
    let mut ribbons = Vec::with_capacity(4);
    for ((side, support), (from, to, at)) in sides.into_iter().zip(on).zip(ends) {
        let (t0, t1) = (tangent(from, at)?, tangent(to, at)?);
        let f = if let Some((support, uv)) = support {
            let field =
                TangentField::new(uv, unit_over, support, t0, t1).map_err(|_| MixedStep::Table)?;
            let jet = |t: f64, toward: f64| {
                field
                    .fit_jet(t, toward)
                    .map_err(|_| MixedStep::SideLeavesTangentPlane)
            };
            let mut f = Crv::default();
            for i in 0..=FIELD_PIECES {
                f.brk.push(i as f64 / FIELD_PIECES as f64);
            }
            for w in f.brk.clone().windows(2) {
                let &[a, b] = w else { continue };
                let ((pa, da), (pb, db)) = (jet(a, b)?, jet(b, a)?);
                let (ma, mb) = (da * (b - a), db * (b - a));
                f.seg.push(vec![
                    algebra::dir(pa),
                    algebra::dir(pa + ma * (1.0 / 3.0)),
                    algebra::dir(pb - mb * (1.0 / 3.0)),
                    algebra::dir(pb),
                ]);
            }
            f
        } else {
            let p = algebra::project(algebra::eval(side, 0.0)?);
            let reach = 1e-9 * (1.0 + p.x.abs().max(p.y.abs()).max(p.z.abs()));
            let point = side
                .seg
                .iter()
                .flatten()
                .all(|&q| q[3] > 0.0 && algebra::project(q).distance(p) <= reach);
            if !point {
                return Err(MixedStep::FreeSideNotPoint);
            }
            Crv {
                brk: vec![0.0, 1.0],
                seg: vec![vec![
                    algebra::dir(t0),
                    algebra::dir(t0),
                    algebra::dir(t1),
                    algebra::dir(t1),
                ]],
            }
        };
        // the homogeneous ribbon w F + lambda c, lambda running between the neighbours' end
        // weight derivatives, its ends the neighbours' homogeneous derivatives, so the patch
        // takes the sides and stays positive
        let (h0, h1) = (
            algebra::crv_deriv_at(from, at, 1)?,
            algebra::crv_deriv_at(to, at, 1)?,
        );
        let w = algebra::map(side, |q| [q[3], 0.0, 0.0, 0.0]);
        let lambda = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[h0[3], 0.0, 0.0, 0.0], [h1[3], 0.0, 0.0, 0.0]]],
        };
        let mut r = algebra::sum(
            &algebra::times(&w, &f)?,
            &algebra::times(&lambda, side)?,
            1.0,
            1.0,
        )?;
        if let Some(q) = r.seg.first_mut().and_then(|b| b.first_mut()) {
            *q = h0;
        }
        if let Some(q) = r.seg.last_mut().and_then(|b| b.last_mut()) {
            *q = h1;
        }
        ribbons.push(r);
    }
    let [r0, r1, r2, r3] = ribbons.as_slice() else {
        return Err(MixedStep::Table);
    };
    algebra::coons_mean([c0, c1, d0, d1], [r0, r1, r2, r3])
}

/// The Euclidean derivative of a rational curve or surface at the homogeneous point `h`
/// given its homogeneous derivative `dh`.
fn euclid(h: algebra::V4, dh: algebra::V4) -> Vec3 {
    let p = algebra::project(h);
    Vec3::new(
        (dh[0] - p.x * dh[3]) / h[3],
        (dh[1] - p.y * dh[3]) / h[3],
        (dh[2] - p.z * dh[3]) / h[3],
    )
}

/// The Euclidean tangent of `c` at `t`.
fn tangent(c: &Crv, t: f64) -> Result<Vec3, MixedStep> {
    Ok(euclid(
        algebra::eval(c, t)?,
        algebra::crv_deriv_at(c, t, 1)?,
    ))
}

/// The polynomial uv curve over `[0, 1]` with Bezier control points `pts` (`None` for fewer
/// than two).
fn uv_curve(pts: &[[f64; 2]]) -> Option<Curve2> {
    let p = pts.len().checked_sub(1).filter(|&p| p > 0)?;
    let knots: Vec<f64> = std::iter::repeat_n(0.0, p + 1)
        .chain(std::iter::repeat_n(1.0, p + 1))
        .collect();
    let knots = KnotVector::new(p, knots).ok()?;
    NurbsCurve::new(knots, pts.to_vec(), None)
        .ok()
        .map(|c| Curve2::Nurbs(Arc::new(c)))
}

/// The crossing of two rails on their shared face nearest `vp`, inside both runs, where one
/// is a line and the other a line or a circle; `None` where they do not cross there.
fn crossing(a: &(Curve, Extent1d), b: &(Curve, Extent1d), vp: Point3, tol: f64) -> Option<Point3> {
    let hits = match (&a.0, &b.0) {
        (_, Curve::Line(l)) => on_line(&a.0, l.origin(), unit(l.direction())?, tol),
        (Curve::Line(l), _) => on_line(&b.0, l.origin(), unit(l.direction())?, tol),
        _ => Vec::new(),
    };
    hits.into_iter()
        .filter(|&p| inside(a, p, tol) && inside(b, p, tol))
        .min_by(|p, q| p.distance(vp).total_cmp(&q.distance(vp)))
}

/// The pin's rail-rail interpolation on a plane ([`crate::open_end::interpolant`]) from
/// `start` leaving along `ds` to `end` arriving along `de`, as Bezier control points and
/// weights (end weights 1); `None` where the pin's refuses.
fn interpolant(start: Point2, end: Point2, ds: Vec2, de: Vec2) -> Option<(Vec<Point2>, Vec<f64>)> {
    match crate::open_end::interpolant(start, end, ds, de)? {
        Interpolant::Line => Some((vec![start, end], vec![1.0, 1.0])),
        Interpolant::Bezier { points, weights } => {
            let w = weights.unwrap_or_else(|| vec![1.0; points.len()]);
            Some((points, w))
        }
    }
}

/// The Bezier control points of the numerator of the derivative of the rational Bezier
/// curve with points `p` and weights `w`: the hodograph where every weight is 1, and for a
/// conic with end weights 1 and middle weight `m` the quadratic `2m (P1 - P0)`, `P2 - P0`,
/// `2m (P2 - P1)` (`(P' w - P w')`, whose cubic terms cancel). `None` for another rational
/// curve.
fn tangent_numerator(p: &[Point3], w: &[f64]) -> Option<Vec<Vec3>> {
    if w.iter().all(|&x| x == 1.0) {
        let d = p.len().checked_sub(1)? as f64;
        return Some(
            p.iter()
                .zip(p.iter().skip(1))
                .map(|(&a, &b)| (b - a) * d)
                .collect(),
        );
    }
    let (&[p0, p1, p2], &[1.0, m, 1.0]) = (p, w) else {
        return None;
    };
    Some(vec![(p1 - p0) * (2.0 * m), p2 - p0, (p2 - p1) * (2.0 * m)])
}

/// The uv curve over `[0, 1]` with Bezier control points `pts` and weights `w`.
fn chart_curve(pts: &[Point2], w: &[f64]) -> Option<Curve2> {
    let p = pts.len().checked_sub(1).filter(|&p| p > 0)?;
    let knots: Vec<f64> = std::iter::repeat_n(0.0, p + 1)
        .chain(std::iter::repeat_n(1.0, p + 1))
        .collect();
    let knots = KnotVector::new(p, knots).ok()?;
    let rational = w.iter().any(|&x| x != 1.0);
    NurbsCurve::new(
        knots,
        pts.iter().map(|q| [q.x, q.y]).collect(),
        rational.then(|| w.to_vec()),
    )
    .ok()
    .map(|c| Curve2::Nurbs(Arc::new(c)))
}

/// The surface's point, unit normal, first derivatives and normal curvatures along u and v
/// at `(u, v)`, read off two iso lines toward the patch's middle.
fn local(srf: &Srf, [u, v]: [f64; 2]) -> Result<[Vec3; 4], MixedStep> {
    let (Some(&ua), Some(&ub), Some(&va), Some(&vb)) =
        (srf.ub.first(), srf.ub.last(), srf.vb.first(), srf.vb.last())
    else {
        return Err(MixedStep::Table);
    };
    let step = |x: f64, a: f64, b: f64| {
        if x < 0.5 * (a + b) {
            0.25 * (b - a)
        } else {
            -0.25 * (b - a)
        }
    };
    let (hu, hv) = (step(u, ua, ub), step(v, va, vb));
    let derivs = |to: [f64; 2], h: f64| -> Result<[[f64; 4]; 3], MixedStep> {
        let pc = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[u, v, 0.0, 1.0], [to[0], to[1], 0.0, 1.0]]],
        };
        let c = algebra::compose(srf, &pc)?;
        Ok([
            algebra::crv_deriv_at(&c, 0.0, 0)?,
            algebra::mul(algebra::crv_deriv_at(&c, 0.0, 1)?, 1.0 / h),
            algebra::mul(algebra::crv_deriv_at(&c, 0.0, 2)?, 1.0 / (h * h)),
        ])
    };
    let [h, hu1, huu] = derivs([u + hu, v], hu)?;
    let [_, hv1, hvv] = derivs([u, v + hv], hv)?;
    let xyz = |q: [f64; 4]| Vec3::new(q[0], q[1], q[2]);
    let w = h[3];
    let p = xyz(h) * (1.0 / w);
    let pu = (xyz(hu1) - p * hu1[3]) * (1.0 / w);
    let pv = (xyz(hv1) - p * hv1[3]) * (1.0 / w);
    let n = unit(pu.cross(pv)).ok_or(MixedStep::Table)?;
    let ku = n.dot((xyz(huu) - p * huu[3]) * (1.0 / w)) / pu.dot(pu);
    let kv = n.dot((xyz(hvv) - p * hvv[3]) * (1.0 / w)) / pv.dot(pv);
    Ok([n, pu, pv, Vec3::new(ku, kv, 0.0)])
}

/// The slope `du/dv` at which a side of `K`'s patch leaves `(u, v)` so the twists agree there
/// with the neighbour's side, its section (the v line at `nb`, a principal direction of a
/// cylinder round): the second fundamental forms must agree on the two sides' directions,
/// `II_K(t, f) = II_N(f, t)`, with `II_K` diagonal in `K`'s u and v (a torus's principal
/// directions) and `II_N(f, .) = kappa_N f.(.)`.
fn slope(k: &Srf, at: [f64; 2], nb: &Srf, nb_at: [f64; 2]) -> Result<f64, MixedStep> {
    let [n, pu, pv, kk] = local(k, at)?;
    let [m, _, f, kn] = local(nb, nb_at)?;
    let (k2, k1) = (kk.x, kk.y);
    let kf = if m.dot(n) < 0.0 { -kn.y } else { kn.y };
    let (e1, e2, f1) = (
        unit(pv).ok_or(MixedStep::Table)?,
        unit(pu).ok_or(MixedStep::Table)?,
        unit(f).ok_or(MixedStep::Table)?,
    );
    let (a, b) = (e1.dot(f1), e2.dot(f1));
    let den = b * (k2 - kf);
    let q = if den.abs() <= 1e-12 * (k1.abs() + k2.abs() + kf.abs()) {
        0.0
    } else {
        a * (kf - k1) / den
    };
    Ok(q * pv.length() / pu.length())
}

fn unit(d: Vec3) -> Option<Vec3> {
    d.normalized().map(UnitVec3::as_vec)
}

/// The image in `srf` of the curve in its parameters from `p0` to `p1`, v linear from 0 to
/// 1 and u a cubic leaving its ends at the slopes `du/dv` given: the side (end weights 1)
/// and the patch's `S_u` along it, the transversal field. A side of constant u and no
/// slopes is the line's image.
fn image(srf: &Srf, p0: [f64; 2], p1: [f64; 2], slopes: [f64; 2]) -> Result<(Crv, Crv), MixedStep> {
    let (u0, u1) = (p0[0], p1[0]);
    let dv = p1[1] - p0[1];
    let pc = if u0.to_bits() == u1.to_bits() && slopes == [0.0, 0.0] {
        Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![[u0, p0[1], 0.0, 1.0], [u1, p1[1], 0.0, 1.0]]],
        }
    } else {
        let v = |t: f64| p0[1] + dv * t;
        Crv {
            brk: vec![0.0, 1.0],
            seg: vec![vec![
                [u0, v(0.0), 0.0, 1.0],
                [u0 + slopes[0] * dv / 3.0, v(1.0 / 3.0), 0.0, 1.0],
                [u1 - slopes[1] * dv / 3.0, v(2.0 / 3.0), 0.0, 1.0],
                [u1, v(1.0), 0.0, 1.0],
            ]],
        }
    };
    let c = algebra::unit_weights(&algebra::compose(srf, &pc)?)?;
    let su = algebra::srf_transpose(&algebra::srf_deriv_v(&algebra::srf_transpose(srf)?)?)?;
    let d = algebra::compose(&su, &pc)?;
    Ok((c, d))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p3(q: Point2) -> Point3 {
        Point3::new(q.x, q.y, 0.0)
    }

    /// The side as an algebra curve, and its unit tangent at `t` read off the curve itself.
    fn side(pts: &[Point2], w: &[f64]) -> (Crv, Vec<Point3>) {
        let p: Vec<Point3> = pts.iter().map(|&q| p3(q)).collect();
        let c = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![
                p.iter()
                    .zip(w)
                    .map(|(&q, &x)| algebra::point(q, x))
                    .collect(),
            ],
        };
        (c, p)
    }

    fn tangent(c: &Crv, t: f64) -> Vec3 {
        let h = 1e-6;
        let a = algebra::project(algebra::eval(c, t - h).unwrap());
        let b = algebra::project(algebra::eval(c, t + h).unwrap());
        let d = b - a;
        d * (1.0 / d.length())
    }

    /// The pin's `interpolate_endpts_and_tangents` cases on `T`: rails at the same distance
    /// from their tangent lines' meeting give the circular arc (middle weight the cosine of
    /// the half turn), unequal ones the parabola, a meeting behind an end the cubic Hermite,
    /// and the numerator of the derivative is along the curve's tangent in every case.
    #[test]
    fn the_side_on_t_is_the_pins_interpolant_and_its_field_is_square_to_it() {
        let (s, e) = (Point2::new(0.0, -2.0), Point2::new(2.0, 0.0));
        // arc: meeting at the origin, 2 from both ends
        let (pts, w) = interpolant(s, e, Vec2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap();
        assert_eq!(pts.len(), 3);
        assert!((w[1] - std::f64::consts::FRAC_1_SQRT_2).abs() < 1e-15);
        let (c, p) = side(&pts, &w);
        let mid = algebra::project(algebra::eval(&c, 0.5).unwrap());
        // a quarter circle about (2, -2) of radius 2
        assert!((mid.distance(Point3::new(2.0, -2.0, 0.0)) - 2.0).abs() < 1e-12);
        let num = tangent_numerator(&p, &w).unwrap();
        let n = Crv {
            brk: vec![0.0, 1.0],
            seg: vec![num.iter().map(|&d| algebra::dir(d)).collect()],
        };
        for t in [0.1, 0.3, 0.5, 0.7, 0.9] {
            let d = algebra::eval(&n, t).unwrap();
            let d = Vec3::new(d[0], d[1], d[2]);
            assert!(
                d.cross(tangent(&c, t)).length() < 1e-6 * d.length(),
                "t {t}"
            );
        }
        // parabola: meeting at (0, 1), 3 from s and 2 from e
        let e2 = Point2::new(2.0, 1.0);
        let (pts, w) = interpolant(s, e2, Vec2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap();
        assert_eq!((pts.len(), w.as_slice()), (3, [1.0, 1.0, 1.0].as_slice()));
        // Hermite: the meeting lies behind the start
        let (pts, w) = interpolant(s, e, Vec2::new(0.0, -1.0), Vec2::new(1.0, 0.0)).unwrap();
        assert_eq!(pts.len(), 4);
        let (c, p) = side(&pts, &w);
        let num = tangent_numerator(&p, &w).unwrap();
        assert_eq!(num.len(), 3);
        let d0 = Vec3::new(num[0].x, num[0].y, 0.0);
        assert!(d0.cross(tangent(&c, 1e-5)).length() < 1e-4 * d0.length());
        // parallel rails: no interpolant
        assert!(interpolant(s, e, Vec2::new(0.0, 1.0), Vec2::new(0.0, 1.0)).is_none());
    }

    #[test]
    fn the_uv_side_is_rational_only_for_the_arc() {
        let pts = [
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 0.0),
            Point2::new(1.0, 1.0),
        ];
        let Some(Curve2::Nurbs(c)) = chart_curve(&pts, &[1.0, 0.5, 1.0]) else {
            panic!("a curve");
        };
        assert_eq!(c.weights(), Some([1.0, 0.5, 1.0].as_slice()));
        let Some(Curve2::Nurbs(c)) = chart_curve(&pts, &[1.0; 3]) else {
            panic!("a curve");
        };
        assert_eq!(c.weights(), None);
        assert!(tangent_numerator(&[Point3::ORIGIN; 4], &[1.0, 2.0, 1.0, 1.0]).is_none());
    }
}
