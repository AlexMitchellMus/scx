// Written for solidcorex. Apache-2.0.
//! A flat open face smooth to a face that stays (#25032): a box open at its top, with the
//! top's edge rounded. The round's offset is nowhere nearer the open plane than the wall is
//! thick, so the cavity's wall never meets it, and the wall ends in a flat face instead: along
//! the smooth edge the cavity goes up to the open plane square to it, and the wall's thickness
//! under the edge is the thickness asked.
//!
//! **How.** The body is shelled with such a face closed, which leaves its offset as the
//! cavity's ceiling, and the opening is cut through from there: the solid between the ceiling
//! and the open plane, each of its sides on the ceiling's neighbour there (the wall's offset,
//! extended as for any open face), or square to the plane where the neighbour is smooth to the
//! ceiling.
//!
//! **Which faces** ([`crests`]). Only where the whole surface of the face that stays lies on
//! one side of the open plane and touches it: a cylinder, a sphere or a torus read from its
//! stored parameters. Behind the plane (a convex round under the open face) its offset is then
//! at the wall's thickness from the plane or further, everywhere. In front of it (a concave
//! round beside the open face, PF771) its offset comes back through the plane, and the pin
//! ends that wall flat at the round's edge too: the cavity steps square up from the round's
//! offset to the opening. A round that passes through the plane is not bridged, and neither
//! is one on a surface of another kind, whose reach is not read.

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, Fact, Incidences, boolean_given};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Entity, FaceId, Operand, Origin};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetError, OffsetUnsupported, ShellWhy};
use crate::join::Join;
use crate::regions::outward;
use crate::sheets::offset_sheets;
use crate::shell::{Shelled, hollow};
use crate::thicken::{Thicken, thicken};

/// Whether the whole of `s` lies on one side of the plane through `p` with the unit normal
/// `n`, to within `zone`, and touches it: the plane is tangent to `s` along its crest (a
/// convex round under an open face, behind the plane) or its trough (a concave round beside
/// one, in front of it; its offset comes back through the plane, PF771).
fn crests(s: &Surface, p: Point3, n: Vec3, zone: f64) -> bool {
    // The surface's centre's height over the plane, and its half-extent along `n`.
    let (height, reach) = match s {
        // Only a cylinder along the plane has a highest or lowest line.
        Surface::Cylinder(c) => {
            let axis = c.frame().z().as_vec();
            if axis.dot(n).abs() > 1e-12 {
                return false;
            }
            ((c.frame().origin() - p).dot(n), c.radius().mm())
        }
        Surface::Sphere(c) => ((c.frame().origin() - p).dot(n), c.radius().mm()),
        Surface::Torus(c) => {
            let across = c.frame().z().as_vec().cross(n).length();
            (
                (c.frame().origin() - p).dot(n),
                c.major().mm() * across + c.minor().mm(),
            )
        }
        _ => return false,
    };
    (height + reach).abs() <= zone || (height - reach).abs() <= zone
}

/// The open faces to bridge: flat, with a neighbour that stays and [`crests`] at its plane.
fn bridged(body: &Brep, opened: &BTreeSet<FaceId>) -> Vec<FaceId> {
    let zone = body.resolution().zone().mm();
    opened
        .iter()
        .copied()
        .filter(|&o| {
            let Some(face) = body.face(o) else {
                return false;
            };
            if !matches!(face.surface(), Surface::Plane(_)) {
                return false;
            }
            let Some((p, n)) = outward(face) else {
                return false;
            };
            face.uses().any(|u| {
                u.edge().fins().any(|fin| {
                    !opened.contains(&fin.face)
                        && body
                            .face(fin.face)
                            .is_some_and(|f| crests(f.surface(), p, n, zone))
                })
            })
        })
        .collect()
}

/// The inward shell of `body` by `thickness` (negative) with its flat open faces that a kept
/// face is smooth to bridged (module docs). `None` when there is no such face; where there is,
/// the bridge is the route, and its steps' refusals are the shell's.
///
/// # Errors
///
/// The shell with those faces closed ([`hollow`]), each opening's refusal: [`ShellWhy::Opening`]
/// where the ceiling is not there to bridge from, [`OffsetError::Ceiling`],
/// the plug's thicken and replacement, the cut's [`OffsetError::Boolean`].
pub(crate) fn shell_bridged(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    let opened: BTreeSet<FaceId> = open.iter().copied().collect();
    let flat = bridged(body, &opened);
    if flat.is_empty() {
        return Ok(None);
    }
    let rest: Vec<FaceId> = open.iter().copied().filter(|f| !flat.contains(f)).collect();
    let mut done = hollow(body, &rest, thickness, Join::Extend, cx)?;
    // The cavity is operand 1 where the shell was a Boolean; each opening's tool is the next.
    for (o, tool) in flat.into_iter().zip(2..) {
        done = opening(
            body,
            done,
            (o, Operand::from_raw(tool)),
            -thickness.mm(),
            cx,
        )?;
    }
    Ok(Some(done))
}

/// `shelled`, the shell of `body` with its face `o` closed, cut through from the cavity's
/// ceiling under `o` to `o`.
///
/// # Errors
///
/// [`ShellWhy::Opening`] where the ceiling is not one plane face at depth `t` facing away
/// from `o`, or its sheet does not keep its loops; each step's own refusal.
fn opening(
    body: &Brep,
    shelled: Done<Shelled>,
    (o, tool): (FaceId, Operand),
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let missing =
        || OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::Opening { face: o }));
    let (p, n) = body.face(o).and_then(outward).ok_or_else(missing)?;
    let zone = body.resolution().zone().mm();
    let mut under = shelled
        .changes
        .faces
        .created
        .iter()
        .filter(|(_, from)| {
            // Written directly, or kept from the cavity (operand 1) by the Boolean.
            from.contains(Origin::Offset(Entity::Face(o)))
                || from.contains(Origin::Operand(Operand::from_raw(1), Entity::Face(o)))
        })
        .map(|&(f, _)| f);
    let (Some(ceiling), None) = (under.next(), under.next()) else {
        return Err(missing());
    };
    let face = shelled.body.face(ceiling).ok_or_else(missing)?;
    let (q, down) = outward(face).ok_or_else(missing)?;
    let depth = (p - q).dot(n);
    if !matches!(face.surface(), Surface::Plane(_)) || (depth - t).abs() > zone || down.dot(n) > 0.0
    {
        return Err(missing());
    }
    // The ceiling as a sheet, its loops' uses in the ceiling's order.
    let sheet = offset_sheets(&shelled.body, &[(ceiling, Length::from_mm(0.0))], zone, cx)
        .map_err(OffsetError::Ceiling)?;
    let bottom = sheet.faces.first().ok_or_else(missing)?.face;
    let plug = thicken(
        &sheet.done.body,
        Thicken::Toward {
            point: p,
            thickness: Length::from_mm(depth),
        },
        Join::Extend,
        cx,
    )?;
    let made = |from: Entity| {
        plug.changes
            .faces
            .created
            .iter()
            .filter(move |(_, o)| match from {
                Entity::Face(_) => o.contains(Origin::Offset(from)),
                _ => o.contains(Origin::Edge(match from {
                    Entity::Edge(e) => e,
                    _ => return false,
                })),
            })
            .map(|&(f, _)| f)
    };
    let top = made(Entity::Face(bottom)).next().ok_or_else(missing)?;
    // Each side on the ceiling's neighbour there, unless that is smooth to the ceiling.
    let own = sheet.done.body.face(bottom).ok_or_else(missing)?;
    if own.uses().count() != face.uses().count() {
        return Err(missing());
    }
    let mut sides = Vec::new();
    for (u, w) in face.uses().zip(own.uses()) {
        let next = u
            .edge()
            .fins()
            .find(|fin| fin.face != ceiling)
            .and_then(|fin| shelled.body.face(fin.face))
            .ok_or_else(missing)?;
        if crests(next.surface(), q, n, zone) {
            continue;
        }
        if let Some(side) = made(Entity::Edge(w.edge().id())).next() {
            sides.push((side, next.surface().clone()));
        }
    }
    let plug = scx_local::replace_faces(&plug.body, &sides, cx)
        .map_err(OffsetError::Local)?
        .body;
    let facts: Incidences = [
        Fact::FaceOnFace { a: o, b: top },
        Fact::FaceOnFace {
            a: ceiling,
            b: bottom,
        },
    ]
    .into_iter()
    .collect();
    let cut = boolean_given(&shelled.body, &plug, BooleanOp::Subtract, &facts, cx)
        .map_err(OffsetError::Boolean)?;
    scx_boolean::manifold(&cut.body).map_err(OffsetError::Boolean)?;
    let work = shelled.report.work.saturating_add(cut.report.work);
    let changes = shelled.changes.then(cut.changes, &cut.body, |_| tool);
    Ok(Done::new(cut.body, changes, Report::empty(work)))
}

/// The step route under [`shell_bridged`]'s faces: the cavity's walls stepped to the flat open
/// face inside the offset (`scx_local`'s step, the pin's `is_step_across_edge` and
/// `create_step_wall` under `shell_tangent_gap`), with no bridge. Each builds the bridge's
/// closed form, so the step route can take the bridge's place once it covers every bridge case
/// (PF1283).
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use core::f64::consts::PI;

    use super::*;
    use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
    use scx_boolean::boolean;
    use scx_brep::EdgeShape;
    use scx_brep::op::PlainCx;
    use scx_brep::{Document, Edge, Face};
    use scx_mass::{RelAccuracy, volume};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_surface::blend::Section;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn vol(b: &Brep) -> f64 {
        volume(
            b,
            RelAccuracy::new(1e-11).unwrap(),
            &mut scx_brep::op::Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    }

    fn near(got: f64, want: f64, case: &str) {
        assert!(
            (got - want).abs() < 1e-9 * want.abs(),
            "{case}: {got} {want}"
        );
    }

    fn at(o: [f64; 3], seam: f64) -> Frame {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.0),
        )
        .unwrap()
    }

    /// `body` with the edges whose points at 0.1, 0.5 and 0.8 along lie where `on` says
    /// rounded by `r`.
    fn rounded(body: &Brep, r: f64, on: impl Fn(Point3) -> bool, cx: &mut Cx<'_>) -> Brep {
        let edges = body
            .edges()
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.8]
                    .iter()
                    .all(|s| on(curve.point(interval.min() + s * interval.length()))),
                EdgeShape::Collapsed => false,
            })
            .map(Edge::id)
            .collect();
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        blend_with(body, &[ask], &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body
    }

    /// The plane face at height `z`.
    fn level(b: &Brep, z: f64) -> FaceId {
        let found: Vec<FaceId> = b
            .faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-9
                    && (p.frame().origin().z - z).abs() < 1e-9)
            })
            .map(Face::id)
            .collect();
        let [f] = found[..] else {
            panic!("{} faces at {z}", found.len())
        };
        f
    }

    /// PF1285: the L of the block 20 x 10 x 5 and the upright 5 x 10 x 15, its inside edge
    /// rounded r 3 (concave), shelled `t` inward open at the base's top. The round grows to
    /// r 3 + t and still steps square up to the opening at x = 8, as the pin bridges every wall
    /// tangent to a flat open face (`a_concave_round_beside_a_flat_open_face_ends_the_wall_flat`
    /// in `tests/shell_open_smooth.rs` gives the closed form; the pin builds 731.845130 and
    /// 1211.123890).
    #[test]
    fn a_concave_round_beside_a_flat_open_face_steps_to_it() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = |o: [f64; 3], s: [f64; 3], cx: &mut Cx<'_>| {
            scx_make::block(&at(o, 0.0), s.map(mm), cx).unwrap().body
        };
        let (a, b) = (
            block([0.0; 3], [20.0, 10.0, 5.0], cx),
            block([0.0; 3], [5.0, 10.0, 15.0], cx),
        );
        let base = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        let b = rounded(
            &base,
            3.0,
            |p| (p.x - 5.0).abs() < 1e-9 && (p.z - 5.0).abs() < 1e-9,
            cx,
        );
        let solid = 1500.0 + 10.0 * (9.0 - 9.0 * PI / 4.0);
        for t in [1.0, 2.0] {
            let r: f64 = 3.0 + t;
            let section = (5.0 - 2.0 * t) * (15.0 - 2.0 * t) + (8.0 - (5.0 - t)) * (8.0 - t)
                - PI * r * r / 4.0
                + (20.0 - t - 8.0) * (5.0 - t);
            let cavity = (10.0 - 2.0 * t) * section;
            let done = hollow(&b, &[level(&b, 5.0)], mm(-t), Join::Extend, cx).unwrap();
            near(vol(&done.body), solid - cavity, &format!("wall {t}"));
        }
    }

    /// PF1284: a cylinder r 5, 10 high, its bottom rim rounded r 2, shelled 1 inward open at
    /// its bottom: the round's offset torus steps down to the bottom along a cylinder r 3 (a
    /// ring step), as the bridge's flat end does.
    #[test]
    fn a_rounded_bottom_open_steps_down_round_its_torus() {
        let off = |r: f64, q: f64| {
            2.0 * PI * (q * q * (r - 0.5 * q) - 0.25 * PI * q * q * (r - q) - q * q * q / 3.0)
        };
        for seam in [0.0, 0.6131] {
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let c = scx_make::cylinder(&at([0.0; 3], seam), mm(5.0), mm(10.0), cx)
                .unwrap()
                .body;
            let b = rounded(&c, 2.0, |p| p.z.abs() < 1e-9, cx);
            let solid = 250.0 * PI - off(5.0, 2.0);
            // The cavity: the cylinder r 3 from 0 to 1, and r 4 from 1 to 9 less its bottom
            // rim rounded 1.
            let cavity = 9.0 * PI + 128.0 * PI - off(4.0, 1.0);
            let done = hollow(&b, &[level(&b, 0.0)], mm(-1.0), Join::Extend, cx).unwrap();
            near(vol(&done.body), solid - cavity, &format!("seam {seam}"));
        }
    }

    /// PF1283: the box 0 <= x <= 10, |y| <= 6, 0 <= z <= 14, its top edge at y = 6 rounded 3,
    /// less the hole r 2.5 about x = 5, y = 0, shelled 1 inward open at its top. The hole's
    /// wall moves out to a tube r 3.5 that crosses the round's step under the open top
    /// (y = 3): the tube passes through the step wall, down through the round and back up
    /// (`scx_local` crossing's chain). The step route builds what the bridge builds
    /// (`tests/shell_round_to_hole.rs` holds that to the pin's closed form, 867.724484031).
    #[test]
    fn a_hole_s_tube_crossing_the_step_cuts_through_the_round_below() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let block = scx_make::block(&at([0.0, -6.0, 0.0], 0.0), [10.0, 12.0, 14.0].map(mm), cx)
            .unwrap()
            .body;
        let b = rounded(
            &block,
            3.0,
            |p| (p.y - 6.0).abs() < 1e-9 && (p.z - 14.0).abs() < 1e-9,
            cx,
        );
        let hole = scx_make::cylinder(&at([5.0, 0.0, -1.0], 0.6131), mm(2.5), mm(16.0), cx)
            .unwrap()
            .body;
        let b = boolean(&b, &hole, BooleanOp::Subtract, cx).unwrap().body;
        let top = level(&b, 14.0);
        let bridged = shell_bridged(&b, &[top], mm(-1.0), cx).unwrap().unwrap();
        let stepped = hollow(&b, &[top], mm(-1.0), Join::Extend, cx).unwrap();
        near(vol(&stepped.body), vol(&bridged.body), "r 3");
        near(vol(&stepped.body), 867.724484031, "r 3 against the pin");
    }
}
