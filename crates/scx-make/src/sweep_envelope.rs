// Written for solidcorex. Apache-2.0.
//! The envelope route of a convex body slid (the pin's `swept_volume` envelope shell,
//! `solidcore_ops::swept_volume` with the kernel's `solidcore::sweep::swept_volume`).
//!
//! A body moved by `t v`, `t` in `[0, 1]`, fills `B + [0, 1] v`. Each point of its boundary
//! either leaves the body (`n . v > 0`, a front point), enters it (`n . v < 0`) or slides
//! along itself; front and back meet on the characteristic curves where `n . v = 0`. Every
//! face is first cut on its characteristic (a plane through a cylinder's axis square to the
//! slide's part across it, a cone's pair of rulings through its apex, a sphere's great
//! circle square to the slide: the pin's `slide_characteristic`), so each piece moves one
//! way. Then, for a convex body, the boundary of the sum is the envelope shell:
//!
//! - the faces that do not lead, where they are;
//! - the leading faces, moved by `v`;
//! - on each edge between a leading face and one that does not lead, the wall the edge
//!   sweeps (`sweep_selected`'s slid surface: a plane for a line and for a circle slid in its
//!   plane, the pin's flat wall; a cylinder for a circle slid along its axis; the exact NURBS
//!   extrusion of another arc), bounded by the edge, its
//!   moved copy and the segments its two ends slide along.
//!
//! The pieces of a convex body's sum meet only where they are built to (every line along
//! `v` meets a convex body in one segment, entering on a back point and leaving on a front
//! one), so the shell is written face by face with no Boolean. The body is certified convex
//! up front, as the pin certifies it: one solid bounded by one shell, every face bulging out
//! (a plane, or a cylinder, cone or sphere with the material inside), and every edge between
//! two surfaces turning by the same angle all along (`edge_turn_constant`) and convex at its
//! middle (`edge_convex`). A closed connected set locally convex everywhere is convex.
//!
//! A body that is not certified takes the pin's prism route: the cut body united with the
//! solid each leading face sweeps (`sweep_selected::slid_piece`; a face moving one way is
//! met once by each line along the slide, the pin's `prism_embeds` for a plane or quadric).
//!
//! `sweep_solid` takes this module where its own routes refuse a slide (curved faces on
//! several quadrics, or a leading planar face with an oblique arc): the pin takes it for
//! every slide.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, Tool, boolean_all, split_faces};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Face, FaceId, FaceRecord, FaceSide,
    LoopRecord, RegionId, ShellRecord, VertexId,
};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Surface};

use crate::MakeError;
use crate::sweep_selected::{slid_piece, slid_wall};
use crate::sweep_solid::{
    Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, joined, moved,
};

/// The pin's `MAX_CUTS`: the most characteristic tools the cut takes in turn before the
/// slide is refused.
pub(crate) const MAX_CUTS: usize = 256;

/// The pin's tolerance on unit normals and directions (`swept_volume`'s `1e-9` in
/// `edge_turn_constant` and `edge_convex`): two unit vectors this close are taken as one.
const UNIT: f64 = 1e-9;

/// The pin's `SMALL`: a slide's part across a cylinder or cone axis this much smaller than
/// the slide is none (the surface slides along itself).
const SMALL: f64 = 1e-12;

fn defect(why: &'static str) -> SweepSolidError {
    SweepSolidError::Defect { why }
}

/// The swept solid of `body` slid by `v` (the pin's `swept_volume` of a slide): `body` cut on
/// its characteristics, then the envelope shell of a body certified convex, and otherwise the
/// cut body united with the solid each leading face sweeps (the pin's prism route).
///
/// # Errors
///
/// - [`SweepSolidRefusal::NotSolid`] for a face with no material side, and
///   [`SweepSolidUnsupported::Lean`] for a face whose lean is not decided after the cut.
/// - [`SweepSolidUnsupported::SlidEdge`] for an edge whose slid surface is not built (a curve
///   that turns back across the slide), and [`SweepSolidUnsupported::CurvedSlide`] for a
///   leading face with a pole on the prism route.
/// - The cut's and the union's errors ([`SweepSolidError::Boolean`]),
///   [`SweepSolidUnsupported::Surface`] past the pin's limit of cuts, and
///   [`SweepSolidError::Make`] or [`SweepSolidError::Finish`] where a shell is not written; a
///   defect for a slid body with no leading face (the pin's `Exception`).
pub(crate) fn slide(body: &Brep, v: Vec3, cx: &mut Cx<'_>) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let dir = v
        .normalized()
        .ok_or_else(|| defect("a slide with no direction"))?;
    let convex = convex(body, cx)?;
    let cut = cut_at_characteristics(body, dir, cx)?;
    let mut front = BTreeSet::new();
    for face in cut.faces() {
        if leads(face, v)? {
            front.insert(face.id());
        }
    }
    if front.is_empty() {
        return Err(defect("a slid body has no leading face"));
    }
    if convex {
        let far = moved(&cut, &Affine::translation(v), doc)?;
        let body = envelope(&cut, &far, &front, v, cx)?;
        return Ok(Swept {
            body,
            route: Route::Envelope,
            pieces: 1,
        });
    }
    // the prism route: the cut body and each leading face's prism
    let mut pieces = Vec::with_capacity(front.len());
    for face in cut.faces().filter(|f| front.contains(&f.id())) {
        // A leading face moves to its outside: to the front of its surface's normal where
        // that side is outside, else away from it (a reversed surface, or a hole's wall).
        let s = if front_out(face) { 1.0 } else { -1.0 };
        pieces.push(slid_piece(face, v, s, cx)?);
    }
    let refs: Vec<&Brep> = pieces.iter().collect();
    let done = boolean_all(&cut, &refs, BooleanOp::Union, cx)?;
    Ok(Swept {
        body: joined(done.body, cx)?,
        route: Route::SlideFaces,
        pieces: pieces.len(),
    })
}

/// The pin's `characteristic` under a slide along the unit `d`: the surfaces that cut a face
/// on `surface` where `n . d` changes sign, none where it keeps its sign or vanishes over
/// the whole surface (a plane; a cylinder or cone slid along its axis; a cone whose every
/// ruling leans one way). A plane for a cylinder, cone or sphere; for a torus slid along its
/// axis the plane of its equators, and slid square to it the plane of the two meridians
/// square to `d` with the cylinder of the major radius about its axis (it holds the top and
/// bottom circles, and parts the tube's inner and outer halves, so a line along `d` meets
/// each piece once: the pin's `prism_embeds` for a slid torus piece). A torus slid aslant
/// has no tool ([`torus_slides_aslant`]). The tools are unbounded: [`Tool::Surface`] cuts
/// only where one crosses the face.
pub(crate) fn characteristic(surface: &Surface, d: Vec3) -> Vec<Surface> {
    characteristic_one(surface, d)
        .into_iter()
        .chain(torus_tools(surface, d).into_iter().flatten())
        .collect()
}

/// Whether a face on `surface` is a torus slid along the unit `d` neither along nor square
/// to its axis: its silhouette is a curve of degree eight, which no tool cuts (the pin's
/// `Refusal::TorusSlidAslant`).
pub(crate) fn torus_slides_aslant(surface: &Surface, d: Vec3) -> bool {
    let Surface::Torus(t) = surface else {
        return false;
    };
    let z = t.frame().z().as_vec();
    let dz = d.dot(z);
    (d - z * dz).length() > SMALL && dz.abs() > SMALL
}

/// The torus arms of [`characteristic`]; `None` for any other surface, or a torus slid
/// aslant.
fn torus_tools(surface: &Surface, d: Vec3) -> Option<Vec<Surface>> {
    let Surface::Torus(t) = surface else {
        return None;
    };
    let frame = *t.frame();
    let z = frame.z().as_vec();
    let o = frame.origin();
    let dz = d.dot(z);
    if (d - z * dz).length() <= SMALL {
        // the outer and inner equators
        return Some(vec![Surface::Plane(Plane::new(frame))]);
    }
    if dz.abs() > SMALL {
        return None;
    }
    // the two meridians square to d, and the top and bottom circles
    let meridians = Frame::new(o, d, z).map(|f| Surface::Plane(Plane::new(f)))?;
    let cylinder = scx_surface::Cylinder::new(frame, t.major(), Sense::Forward).ok()?;
    Some(vec![meridians, Surface::Cylinder(cylinder)])
}

/// [`characteristic`] for a cylinder, cone or sphere: the one plane.
pub(crate) fn characteristic_one(surface: &Surface, d: Vec3) -> Option<Surface> {
    let plane = |origin: Point3, normal: Vec3| {
        let seed = if normal.x.abs() < 0.6 {
            Vec3::X
        } else {
            Vec3::Y
        };
        Frame::new(origin, normal, normal.cross(seed)).map(|f| Surface::Plane(Plane::new(f)))
    };
    match surface {
        Surface::Cylinder(c) => {
            let z = c.frame().z().as_vec();
            let perp = d - z * d.dot(z);
            if perp.length() <= SMALL {
                return None;
            }
            // the silhouette rulings lie in the plane through the axis square to d's part
            // across it
            plane(c.frame().origin(), perp)
        }
        Surface::Cone(k) => {
            // the axis the radius grows along, and the slope by which it grows
            let z = k.frame().z().as_vec();
            let t = slope_up(k);
            let dz = d.dot(z);
            let perp = d - z * dz;
            let p = perp.length();
            // n is along rho - t z, so n . d = p cos(u - phi) - t dz
            let c = t * dz;
            if p <= SMALL || c.abs() >= p {
                return None;
            }
            let (x, y) = (k.frame().x().as_vec(), k.frame().y().as_vec());
            let phi = scx_num::fmath::atan2(perp.dot(y), perp.dot(x));
            let half = scx_num::fmath::acos(c / p);
            let apex = k.frame().origin() - z * (k.radius().mm() / t);
            let ruling = |u: f64| {
                let (s, co) = (scx_num::fmath::sin(u), scx_num::fmath::cos(u));
                z + (x * co + y * s) * t
            };
            plane(apex, ruling(phi + half).cross(ruling(phi - half)))
        }
        Surface::Sphere(s) => plane(s.frame().origin(), d),
        _ => None,
    }
}

/// A copy of `body` with every face cut on its characteristic under the slide along the
/// unit `d` ([`cut_at`] with [`characteristic`]).
fn cut_at_characteristics(
    body: &Brep,
    d: UnitVec3,
    cx: &mut Cx<'_>,
) -> Result<Brep, SweepSolidError> {
    let d = d.as_vec();
    cut_at(body, |face| Ok(characteristic(face.surface(), d)), cx)
}

/// A copy of `body` with every face cut on the tools `tools` gives it (its characteristic
/// under the motion, unbounded surfaces): each tool in turn on the faces that need it, until
/// no face needs one it has not had (the pin's `cut_at_characteristics`, one tool a pass so a
/// tool cuts only the faces it is the characteristic of). A face `tools` refuses refuses the
/// cut.
pub(crate) fn cut_at(
    body: &Brep,
    tools: impl Fn(Face<'_>) -> Result<Vec<Surface>, SweepSolidError>,
    cx: &mut Cx<'_>,
) -> Result<Brep, SweepSolidError> {
    let mut current = body.clone();
    let mut done: Vec<Surface> = Vec::new();
    for _ in 0..MAX_CUTS {
        let mut wanted: Vec<(Surface, FaceId)> = Vec::new();
        for f in current.faces() {
            wanted.extend(tools(f)?.into_iter().map(|t| (t, f.id())));
        }
        let Some((next, _)) = wanted.iter().find(|(t, _)| !done.contains(t)) else {
            return Ok(current);
        };
        let next = next.clone();
        let faces: Vec<FaceId> = wanted
            .iter()
            .filter(|(t, _)| *t == next)
            .map(|&(_, f)| f)
            .collect();
        let split = split_faces(&current, &faces, &[Tool::Surface(&next)], cx)?;
        done.push(next);
        current = split.body;
    }
    let face = current
        .faces()
        .next()
        .ok_or_else(|| defect("a cut body has no face"))?
        .id();
    Err(SweepSolidError::Unsupported(
        SweepSolidUnsupported::Surface { face },
    ))
}

/// Whether `face` (cut on its characteristic, so moving one way) leaves the body under the
/// slide `v`: the pin's `sort`, the sign of `n . v` at a point inside the face for the
/// outward normal `n`, beyond a billionth of the speed (`Motion::side`). Where that point
/// moves along the surface and the surface does not slide along itself everywhere, the
/// next point inside the face is read (the pin's `side_inside`, over its grid).
///
/// # Errors
///
/// [`SweepSolidRefusal::NotSolid`] for a face with material on both sides or none, and
/// [`SweepSolidUnsupported::Lean`] where no point inside the face tells.
fn leads(face: Face<'_>, v: Vec3) -> Result<bool, SweepSolidError> {
    let along = along_itself(face.surface(), v);
    leads_by(face, |_| v, along)
}

/// [`leads`] under any steady motion: `velocity` the motion's velocity at a point (the same
/// at every instant in the moving body), `along` whether the motion carries the face's
/// surface along itself everywhere (then a point moving along it decides nothing). The
/// pin's `sort` with `Motion::side`: `n . v` beyond a billionth of the speed there.
pub(crate) fn leads_by(
    face: Face<'_>,
    velocity: impl Fn(Point3) -> Vec3,
    along: bool,
) -> Result<bool, SweepSolidError> {
    let id = face.id();
    let solid = |side| face.shell(side).region().is_solid();
    if solid(FaceSide::Front) == solid(FaceSide::Back) {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::NotSolid {
            face: id,
        }));
    }
    let s = face.surface();
    let sign = if front_out(face) { 1.0 } else { -1.0 };
    let first = face.inner_uv();
    for uv in first.into_iter().chain(face.record().inner_uvs()) {
        let Some(n) = s.normal(uv, [Approach::Above; 2]) else {
            continue;
        };
        let v = velocity(s.point(uv));
        let tol = UNIT * v.length();
        let f = sign * n.as_vec().dot(v);
        if f > tol {
            return Ok(true);
        }
        if f < -tol {
            return Ok(false);
        }
        if along {
            return Ok(false);
        }
    }
    Err(SweepSolidError::Unsupported(SweepSolidUnsupported::Lean {
        face: id,
    }))
}

/// Whether the slide `v` carries `surface` along itself everywhere: a plane holding `v`, a
/// cylinder along it (the pin's `Characteristic::Along`).
fn along_itself(surface: &Surface, v: Vec3) -> bool {
    let Some(d) = v.normalized() else {
        return false;
    };
    let d = d.as_vec();
    match surface {
        Surface::Plane(p) => p.frame().z().as_vec().dot(d).abs() <= SMALL,
        Surface::Cylinder(c) => {
            let z = c.frame().z().as_vec();
            (d - z * d.dot(z)).length() <= SMALL
        }
        _ => false,
    }
}

/// Whether the material is behind `face`'s natural normal (its front side is outside).
pub(crate) fn front_out(face: Face<'_>) -> bool {
    !face.shell(FaceSide::Front).region().is_solid()
}

/// The outward unit normal of `face` at `p`, a point of it.
fn outward(face: Face<'_>, p: Point3, cx: &Cx<'_>) -> Result<Option<Vec3>, SweepSolidError> {
    let s = face.surface();
    let uv = s
        .invert(p, None, None, &mut cx.budget(), cx.stop)
        .map_err(MakeError::from)?
        .into_foot()
        .at;
    Ok(s.normal(uv, [Approach::Above; 2]).map(|n| {
        let n = n.as_vec();
        if front_out(face) { n } else { -n }
    }))
}

/// The cone's slope up its frame's `z`: the radius grows by this per unit of height along
/// `frame.z`. The surface's `v` runs along `z` times its sense, so a reversed cone's stored
/// slope is the opposite (`Cone::point`: `O + (r + k v) D + v s z`).
pub(crate) fn slope_up(k: &scx_surface::Cone) -> f64 {
    k.slope() * k.sense().sign()
}

/// The pin's `bulges_out`: a face of `surface` with the material inside it, its outward
/// normal at `p` being `n`: a plane, or a cylinder, cone or sphere with the material inside.
fn bulges_out(surface: &Surface, p: Point3, n: Vec3) -> bool {
    match surface {
        Surface::Plane(_) => true,
        Surface::Sphere(s) => n.dot(p - s.frame().origin()) > 0.0,
        Surface::Cylinder(c) => {
            let z = c.frame().z().as_vec();
            let r = p - c.frame().origin();
            n.dot(r - z * r.dot(z)) > 0.0
        }
        Surface::Cone(k) => {
            // n is along rho - t z (t the slope along z) where the material is inside
            let z = k.frame().z().as_vec();
            let r = p - k.frame().origin();
            let radial = r - z * r.dot(z);
            n.dot(radial - z * (slope_up(k) * radial.length())) > 0.0
        }
        _ => false,
    }
}

/// The pin's `edge_turn_constant`: whether two faces on `surfaces` meet at the same angle all
/// along an edge on `curve`. A line on planes, on cylinders it runs along and on cones whose
/// apex it passes through; a circle on planes square to its axis, and on spheres, cylinders
/// and cones about that axis.
fn edge_turn_constant(curve: &Curve, surfaces: [&Surface; 2]) -> bool {
    match curve {
        Curve::Line(l) => {
            let Some(d) = l.direction().normalized() else {
                return false;
            };
            let d = d.as_vec();
            let start = l.origin();
            surfaces.iter().all(|s| match s {
                Surface::Plane(_) => true,
                Surface::Cylinder(c) => d.cross(c.frame().z().as_vec()).length() <= UNIT,
                Surface::Cone(k) => {
                    let z = k.frame().z().as_vec();
                    let apex = k.frame().origin() - z * (k.radius().mm() / slope_up(k));
                    let off = apex - start;
                    off.cross(d).length() <= UNIT * (1.0 + off.length())
                }
                _ => false,
            })
        }
        Curve::Circle(k) => {
            let c = k.frame().origin();
            let a = k.frame().z().as_vec();
            let on_axis = |p: Point3| {
                let r = p - c;
                r.cross(a).length() <= UNIT * (1.0 + r.length())
            };
            surfaces.iter().all(|s| match s {
                Surface::Plane(p) => p.frame().z().as_vec().cross(a).length() <= UNIT,
                Surface::Sphere(sp) => on_axis(sp.frame().origin()),
                Surface::Cylinder(cy) => {
                    on_axis(cy.frame().origin())
                        && cy.frame().z().as_vec().cross(a).length() <= UNIT
                }
                Surface::Cone(co) => {
                    on_axis(co.frame().origin())
                        && co.frame().z().as_vec().cross(a).length() <= UNIT
                }
                _ => false,
            })
        }
        _ => false,
    }
}

/// The pin's `edge_convex`: whether an edge whose faces have outward unit normals `n1` and
/// `n2` where the edge runs along `t` is convex there (the material within the wedge, or the
/// faces tangent). `along`: the first face's boundary, seen from outside, runs the way `t`
/// points.
fn edge_convex(n1: Vec3, n2: Vec3, t: Vec3, along: bool) -> bool {
    let turn = n1.cross(n2).dot(t);
    if along { turn >= -UNIT } else { turn <= UNIT }
}

/// The pin's convexity certificate (`swept_volume`'s `convex`): one solid region bounded by
/// one shell, every face bulging out ([`bulges_out`]), and every edge between two surfaces
/// turning the same all along ([`edge_turn_constant`]) and convex at its middle
/// ([`edge_convex`]).
fn convex(body: &Brep, cx: &Cx<'_>) -> Result<bool, SweepSolidError> {
    let solids: Vec<_> = body.regions().filter(|r| r.is_solid()).collect();
    let [solid] = solids.as_slice() else {
        return Ok(false);
    };
    if solid.shells().count() != 1 || body.shells().count() != 2 {
        return Ok(false);
    }
    // each face bulges out at the middle of its first edge
    for face in body.faces() {
        let Some(u) = face
            .uses()
            .find(|u| matches!(u.edge().shape(), EdgeShape::Curve { .. }))
        else {
            return Ok(false);
        };
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            return Ok(false);
        };
        let p = curve.point(interval.mid());
        let Some(n) = outward(face, p, cx)? else {
            return Ok(false);
        };
        if !bulges_out(face.surface(), p, n) {
            return Ok(false);
        }
    }
    for edge in body.edges() {
        let fins: Vec<_> = edge.fins().collect();
        if matches!(edge.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let [a, b] = fins.as_slice() else {
            return Ok(false);
        };
        if a.face == b.face {
            continue;
        }
        let (Some(fa), Some(fb)) = (body.face(a.face), body.face(b.face)) else {
            return Err(defect("a fin's face is gone"));
        };
        // an edge inside one surface (a seam, a cut) is smooth
        if fa.surface() == fb.surface() {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(false);
        };
        if !edge_turn_constant(curve, [fa.surface(), fb.surface()]) {
            return Ok(false);
        }
        let mid = interval.mid();
        let p = curve.point(mid);
        let Some(t) = curve.tangent_dir(mid, Approach::Above) else {
            return Ok(false);
        };
        let (Some(na), Some(nb)) = (outward(fa, p, cx)?, outward(fb, p, cx)?) else {
            return Ok(false);
        };
        let along = (a.sense == Sense::Forward) == front_out(fa);
        if !edge_convex(na, nb, t.as_vec(), along) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The envelope shell of `cut` (every face moving one way) slid by `v`, `far` its copy moved
/// by `v` with the same ids: the faces not in `front` from `cut`, those in `front` from
/// `far`, and a wall on each edge the leading faces use once (the pin's `assemble` of the
/// envelope).
fn envelope(
    cut: &Brep,
    far: &Brep,
    front: &BTreeSet<FaceId>,
    v: Vec3,
    cx: &Cx<'_>,
) -> Result<Brep, SweepSolidError> {
    let doc = cx.doc;
    let zone = doc.resolution().zone().mm();
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(MakeError::from)?;
    let region = draft.add_region(true).map_err(MakeError::from)?;
    let solid = draft
        .add_shell(ShellRecord::new(region))
        .map_err(MakeError::from)?;
    let sides = |out: bool| {
        if out {
            [outside, solid]
        } else {
            [solid, outside]
        }
    };

    // the edges the leading faces use once stand a wall, with that use's face
    let mut uses: BTreeMap<EdgeId, Vec<(FaceId, Sense)>> = BTreeMap::new();
    for face in cut.faces().filter(|f| front.contains(&f.id())) {
        for u in face.uses() {
            uses.entry(u.edge().id())
                .or_default()
                .push((face.id(), u.sense()));
        }
    }
    let walled: Vec<(EdgeId, FaceId, Sense)> = uses
        .iter()
        .filter_map(|(&e, list)| match list.as_slice() {
            [(f, s)] => Some((e, *f, *s)),
            _ => None,
        })
        .collect();

    // copies: at the start for the faces that stay, at the end for those that move
    let mut near = Copies::default();
    let mut later = Copies::default();

    // the faces: those that stay from `cut`, the leading ones from `far`
    for face in cut.faces() {
        let id = face.id();
        let moves = front.contains(&id);
        let (source, copies) = if moves {
            (far, &mut later)
        } else {
            (cut, &mut near)
        };
        let src = source
            .face(id)
            .ok_or_else(|| defect("a moved face is gone"))?;
        let mut loops = Vec::new();
        for lp in &src.record().loops {
            let mut list = Vec::new();
            for u in &lp.uses {
                let mut u: EdgeUse = u.clone();
                u.edge = copies.edge(&mut draft, source, u.edge)?;
                list.push(u);
            }
            loops.push(LoopRecord::new(list));
        }
        draft
            .add_face(FaceRecord::new(
                src.surface().clone(),
                sides(front_out(src)),
                loops,
            ))
            .map_err(MakeError::from)?;
    }

    // the walls
    let mut paths: BTreeMap<VertexId, EdgeId> = BTreeMap::new();
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| defect("the unit interval"))?;
    for (e, fid, sense) in walled {
        cx.stop.check().map_err(MakeError::from)?;
        let edge = cut.edge(e).ok_or_else(|| defect("a walled edge is gone"))?;
        // a collapsed edge (a pole) sweeps no wall: its vertex's path is its neighbours'
        if matches!(edge.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let (curve, interval, surface) = slid_wall(edge, v, zone)?;
        let start = near.edge(&mut draft, cut, e)?;
        let end = later.edge(&mut draft, far, e)?;
        let mut path = |draft: &mut Draft, x: VertexId| -> Result<EdgeId, SweepSolidError> {
            if let Some(&p) = paths.get(&x) {
                return Ok(p);
            }
            let a = near.vertex(draft, cut, x)?;
            let b = later.vertex(draft, far, x)?;
            let p = cut
                .vertex(x)
                .ok_or_else(|| defect("a walled edge's vertex is gone"))?
                .point();
            let line = Line::new(p, v).map_err(MakeError::from)?;
            let id = draft
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(line),
                        interval: unit,
                    },
                    [a, b],
                ))
                .map_err(MakeError::from)?;
            paths.insert(x, id);
            Ok(id)
        };
        let [a, b] = edge.ends();
        let pa = path(&mut draft, a)?;
        let pb = path(&mut draft, b)?;
        // the wall's loop, counter-clockwise about `t x v` (`t` the edge's direction), turned
        // to run counter-clockwise about its surface's normal
        let mut ring = vec![
            (start, Sense::Forward),
            (pb, Sense::Forward),
            (end, Sense::Reversed),
            (pa, Sense::Reversed),
        ];
        let mid = interval.mid();
        let x = curve.point(mid);
        let t = curve
            .tangent_dir(mid, Approach::Above)
            .ok_or_else(|| defect("a walled edge has no direction at its middle"))?
            .as_vec();
        let uv = surface
            .invert(x, None, None, &mut cx.budget(), cx.stop)
            .map_err(MakeError::from)?
            .into_foot()
            .at;
        let normal = surface
            .normal(uv, [Approach::Above; 2])
            .ok_or_else(|| defect("a wall has no normal at its edge's middle"))?
            .as_vec();
        let along = normal.dot(t.cross(v));
        if along < 0.0 {
            ring.reverse();
            for u in &mut ring {
                u.1 = u.1.reversed();
            }
        }
        // `t x v` points out of the swept solid where the leading face's outward boundary
        // runs with the edge: the face lies left of its use seen from outside `n`, so its
        // outward side there is `t_use x n`, and `(t x v) . (t x n) = |t|^2 (v . n) > 0`.
        let face = cut
            .face(fid)
            .ok_or_else(|| defect("a leading face is gone"))?;
        let with_out = (sense == Sense::Forward) == front_out(face);
        let records = draft
            .exact_loops(&surface, &[ring], doc)
            .map_err(MakeError::from)?;
        draft
            .add_face(FaceRecord::new(
                surface,
                sides((along > 0.0) == with_out),
                records,
            ))
            .map_err(MakeError::from)?;
    }
    let (body, _) = draft
        .finish(doc)
        .map_err(|un| SweepSolidError::Finish(un.cause))?;
    Ok(body)
}

/// A source body's vertices and edges copied into the draft, each once.
#[derive(Default)]
struct Copies {
    vertices: BTreeMap<VertexId, VertexId>,
    edges: BTreeMap<EdgeId, EdgeId>,
}

impl Copies {
    /// The draft's copy of `source`'s vertex `id`, made the first time.
    fn vertex(
        &mut self,
        draft: &mut Draft,
        source: &Brep,
        id: VertexId,
    ) -> Result<VertexId, SweepSolidError> {
        if let Some(&w) = self.vertices.get(&id) {
            return Ok(w);
        }
        let rec = source
            .vertex(id)
            .ok_or_else(|| defect("a cut body's vertex is gone"))?
            .record()
            .clone();
        let w = draft.add_vertex(rec).map_err(MakeError::from)?;
        self.vertices.insert(id, w);
        Ok(w)
    }

    /// The draft's copy of `source`'s edge `id` with its ends, made the first time.
    fn edge(
        &mut self,
        draft: &mut Draft,
        source: &Brep,
        id: EdgeId,
    ) -> Result<EdgeId, SweepSolidError> {
        if let Some(&w) = self.edges.get(&id) {
            return Ok(w);
        }
        let mut geom: EdgeGeom = source
            .edge(id)
            .ok_or_else(|| defect("a cut body's edge is gone"))?
            .geometry()
            .clone();
        let [a, b] = geom.ends;
        geom.ends = [
            self.vertex(draft, source, a)?,
            self.vertex(draft, source, b)?,
        ];
        let w = draft.add_edge(geom).map_err(MakeError::from)?;
        self.edges.insert(id, w);
        Ok(w)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// A box's edge is convex seen either way round, and a notch's is not.
    #[test]
    fn a_box_edge_is_convex_either_way_round() {
        // the top face (outward +z) meets the side y+ (outward +y); the top's boundary seen
        // from above runs along -x there
        assert!(edge_convex(Vec3::Z, Vec3::Y, -Vec3::X, true));
        assert!(edge_convex(Vec3::Z, Vec3::Y, Vec3::X, false));
        assert!(!edge_convex(Vec3::Z, -Vec3::Y, -Vec3::X, true));
        // tangent faces are convex
        assert!(edge_convex(Vec3::Z, Vec3::Z, Vec3::X, true));
    }

    /// A cone's characteristic under a slide holds its silhouette: the plane through the
    /// apex and the two rulings where the normal is square to the slide, for either sense
    /// and either sign of the half-angle (a reversed cone's `v` runs down its frame's `z`;
    /// the mirrored frustum of the sweep relations cut a reversed cone in two hyperbolas
    /// with a plane through the point the apex would be if it were not).
    #[test]
    fn a_cones_characteristic_holds_its_silhouette_in_either_sense() {
        use scx_num::units::Length;
        use scx_num::vector2d::Point2;
        use scx_surface::Cone;
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.2, -0.3, 1.0),
            Vec3::new(1.0, 0.0, -0.2),
        )
        .unwrap();
        let d = Vec3::new(3.0, -1.0, 2.0).normalized().unwrap().as_vec();
        for sense in [Sense::Forward, Sense::Reversed] {
            for half in [0.38, -0.38] {
                let k = Cone::new(frame, Length::from_mm(4.0), half, sense).unwrap();
                let Some(Surface::Plane(cut)) = characteristic_one(&Surface::Cone(k), d) else {
                    panic!("no plane for {sense:?} {half}");
                };
                let n = cut.frame().z().as_vec();
                let off = |p: Point3| n.dot(p - cut.frame().origin());
                assert!(
                    off(k.pole().point).abs() < 1e-9,
                    "{sense:?} {half}: apex off"
                );
                // the silhouette at two heights: the roots in u of normal . d, by bisection
                let mut found = 0;
                for v in [-2.0, 1.5] {
                    let g = |u: f64| k.normal(Point2::new(u, v)).unwrap().as_vec().dot(d);
                    let steps = 720;
                    for i in 0..steps {
                        let (mut a, mut b) = (
                            f64::from(i) / f64::from(steps),
                            f64::from(i + 1) / f64::from(steps),
                        );
                        if g(a).signum() == g(b).signum() {
                            continue;
                        }
                        for _ in 0..60 {
                            let m = 0.5 * (a + b);
                            if g(a).signum() == g(m).signum() {
                                a = m;
                            } else {
                                b = m;
                            }
                        }
                        let p = k.point(Point2::new(a, v));
                        assert!(
                            off(p).abs() < 1e-9,
                            "{sense:?} {half}: silhouette off by {}",
                            off(p)
                        );
                        found += 1;
                    }
                }
                assert_eq!(found, 4, "{sense:?} {half}");
            }
        }
    }
}
