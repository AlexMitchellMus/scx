// Written for solidcorex. Apache-2.0.
//! The foot blends of posts that run out over a carried round (solidcore's #39443, rows `PF10346`
//! and `PF10364`). A plate's side moves and takes its rounded corner along; a boss stands so near that
//! the blend round its foot runs out over that corner. The corner does not come off from under the
//! foot, and beside a foot that stays it goes back without cutting it. So the foot comes off first and
//! goes back last ([`super::carried_offset`]), as if it had been made after the move.
//!
//! A foot that runs over a face that moves itself stays on: the corner ends on it there, and follows
//! its side beside it.
//!
//! Decided up front, from the body alone: a torus or a cone from a plane that stays to the wall of a
//! cylinder standing on it, which one of the carried rounds ends on, and nothing cuts but that
//! corner: beside the foot are only its two faces, the carried rounds and theirs.

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::Chamfer;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::units::Length;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{AskSize, Carried, Links, Moves, Route, analytic, feet};
use crate::error::OffsetError;
use crate::thin::outward_plane;

/// The feet over the rounds `carried` as the faces `asked` move, none of them in `open`.
///
/// # Errors
///
/// A read that ran out of budget or was stopped ([`OffsetError::spent`]): it says nothing of the foot.
///
/// **Cost.** A walk of the edges of each carried round and of each face beside one, and one reading
/// of the chain for each torus among these that has the shape of a foot: all on one balance.
pub(super) fn feet(
    body: &Brep,
    carried: &[Carried],
    asked: &BTreeMap<FaceId, Length>,
    open: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Vec<Carried>, OffsetError> {
    cx.counted(|cx| {
        let mut balance = cx.budget();
        let found = feet_on(body, carried, (asked, open), &mut balance, cx);
        (found, balance.used())
    })
}

/// [`feet`], its walks and readings charged to `balance`.
fn feet_on(
    body: &Brep,
    carried: &[Carried],
    (asked, open): (&BTreeMap<FaceId, Length>, &BTreeSet<FaceId>),
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Vec<Carried>, OffsetError> {
    let mut near: BTreeSet<FaceId> = BTreeSet::new();
    for c in carried
        .iter()
        .filter(|c| !matches!(c.route, Route::Moved(_) | Route::Stays(_)))
    {
        let beside = feet::beside(body, c.face, (&mut *balance, cx.stop))?;
        near.extend(beside.into_iter().filter(|g| !c.supports.contains(g)));
    }
    near.retain(|g| {
        !asked.contains_key(g) && !open.contains(g) && carried.iter().all(|c| c.face != *g)
    });
    let mut out = Vec::new();
    for g in near {
        let Some(surface) = body.face(g).map(scx_brep::Face::surface) else {
            continue;
        };
        if !matches!(surface, Surface::Torus(_) | Surface::Cone(_))
            || !feet::is_foot_shape(body, g, (&mut *balance, cx.stop))?
        {
            continue;
        }
        let beside = feet::beside(body, g, (&mut *balance, cx.stop))?;
        if beside.iter().any(|f| asked.contains_key(f)) {
            continue;
        }
        // Whole but for the corner: a hole through the foot, a slot, a rib or another foot across it,
        // or a flat on the post, is not put back by a new blend, and the foot stays on as before.
        let cut = |on: [FaceId; 2]| {
            let corner = |f: &FaceId| {
                carried
                    .iter()
                    .any(|c| c.face == *f || c.supports.contains(f))
            };
            beside.iter().any(|f| !on.contains(f) && !corner(f))
        };
        let read = match surface {
            Surface::Torus(t) => {
                let (mut linked, mut split) = (Links::default(), BTreeSet::new());
                let marks = (&mut linked, &mut split);
                let how = (asked, Moves::Offset, marks, (true, true));
                let read = cx.metered(&mut *balance, |cx| analytic(body, g, t.minor(), how, cx));
                match read {
                    Err(e) if e.spent() => return Err(e),
                    Ok(Some((on, size, section))) if linked.is_empty() && split.is_empty() => {
                        stands(body, on).then_some((on, size, section))
                    }
                    // (a face the read refuses, one of a chain or one beside a face in pieces is no
                    // clean foot alone)
                    _ => None,
                }
            }
            _ => chamfer(body, g, &beside),
        };
        if let Some((supports, size, section)) = read.filter(|r| !cut(r.0)) {
            out.push(Carried {
                face: g,
                supports,
                size,
                section,
                route: Route::Reblend,
                linked: false,
                picked: false,
                stretches: None,
            });
        }
    }
    Ok(out)
}

/// Whether the two faces `on` are a plane and the wall of a cylinder square to it.
fn stands(body: &Brep, on: [FaceId; 2]) -> bool {
    let [a, b] = on;
    [(a, b), (b, a)].into_iter().any(|(flat, wall)| {
        let flat = body.face(flat).and_then(outward_plane);
        let Some(Surface::Cylinder(wall)) = body.face(wall).map(scx_brep::Face::surface) else {
            return false;
        };
        flat.is_some_and(|(_, n)| {
            n.cross(wall.frame().z().as_vec()).length() <= scx_local::TANGENT_ANGLE
        })
    })
}

/// The cone `g` as a chamfer between a plane and a cylinder about its axis, two of the faces
/// `beside` it, its setbacks read from its circles on them; `None` where it is no such chamfer.
fn chamfer(
    body: &Brep,
    g: FaceId,
    beside: &BTreeSet<FaceId>,
) -> Option<([FaceId; 2], AskSize, Section)> {
    let face = body.face(g)?;
    let Surface::Cone(cone) = face.surface() else {
        return None;
    };
    let axis = cone.frame().z().as_vec();
    // the circles about the axis, each with the face across it
    let mut rims: Vec<(FaceId, scx_num::vector3d::Point3, f64)> = Vec::new();
    for u in face.uses() {
        let edge = u.edge();
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = edge.shape()
        else {
            continue;
        };
        if c.frame().z().as_vec().cross(axis).length() > scx_local::TANGENT_ANGLE {
            continue;
        }
        for n in edge.fins().filter(|n| n.face != g) {
            if rims.iter().all(|r| r.0 != n.face) {
                rims.push((n.face, c.frame().origin(), c.radius().mm()));
            }
        }
    }
    let on = |plane: bool| {
        let mut found = rims.iter().filter(|r| {
            beside.contains(&r.0)
                && match body.face(r.0).map(scx_brep::Face::surface) {
                    Some(Surface::Plane(_)) => plane,
                    Some(Surface::Cylinder(_)) => !plane,
                    _ => false,
                }
        });
        let one = found.next()?;
        found.next().is_none().then_some(*one)
    };
    let ((flat, at, wide), (wall, up, narrow)) = (on(true)?, on(false)?);
    if !stands(body, [flat, wall]) {
        return None;
    }
    let (first, second) = (wide - narrow, (up - at).dot(axis).abs());
    let zone = body.resolution().zone().mm();
    if first <= zone || second <= zone {
        return None;
    }
    let size = if (first - second).abs() <= zone {
        Chamfer::Equal(Length::from_mm(first))
    } else {
        Chamfer::Distances {
            first: Length::from_mm(first),
            second: Length::from_mm(second),
            along: flat,
        }
    };
    Some(([flat, wall], AskSize::Chamfer(size), Section::Chord))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_blend::{BlendAsk, Size, blend};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// `f` on a budget of `limit`, and what it charged.
    fn on<T>(limit: u64, f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, u64) {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let made = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
        (made, scratch.charged())
    }

    /// `body` with a round of `r` on its edge whose middle is nearest `p`.
    fn rounded(body: &Brep, p: [f64; 3], r: f64, cx: &mut Cx<'_>) -> Brep {
        let p = Point3::new(p[0], p[1], p[2]);
        let off = |e: &scx_brep::Edge<'_>| {
            let x = e.bounding_box().unwrap();
            x.min().midpoint(x.max()).distance(p)
        };
        let edge = body.edges().min_by(|a, b| off(a).total_cmp(&off(b)));
        let ask = BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        blend(body, &[ask], cx).unwrap().done.body
    }

    /// The walks and the readings of the feet are on one balance: what they charge together is
    /// enough, and one unit less is not.
    #[test]
    fn the_feet_are_read_on_one_budget() {
        let whole = Settings::new().budget().remaining();
        // a plate 40 x 40 x 10, its corner at (40, 40) rounded 8, the foot of a boss 1.3 over it
        let (body, _) = on(whole, |cx| {
            let at = |x, z| Frame::new(Point3::new(x, x, z), Vec3::Z, Vec3::X).unwrap();
            let plate = scx_make::block(&at(0.0, 0.0), [40.0, 40.0, 10.0].map(mm), cx).unwrap();
            let plate = rounded(&plate.body, [40.0, 40.0, 5.0], 8.0, cx);
            let boss = scx_make::cylinder(&at(33.4, 9.0), mm(5.0), mm(11.0), cx).unwrap();
            let body = boolean(&plate, &boss.body, BooleanOp::Union, cx).unwrap();
            rounded(&body.body, [33.4, 33.4, 10.0], 1.3, cx)
        });
        let corner = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(8.0)))
            .unwrap()
            .id();
        let (sides, _) = on(whole, |cx| {
            feet::beside(&body, corner, (&mut cx.budget(), cx.stop)).unwrap()
        });
        let upright = |f: &FaceId| {
            outward_plane(body.face(*f).unwrap()).is_some_and(|(_, n)| n.z.abs() < 0.5)
        };
        let sides: Vec<FaceId> = sides.into_iter().filter(upright).collect();
        let [a, b] = sides[..] else {
            unreachable!("the corner lies between two sides: {sides:?}")
        };
        let round = Carried {
            face: corner,
            supports: [a, b],
            size: AskSize::Radius(mm(8.0)),
            section: Section::Circle,
            route: Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        };
        let asked = BTreeMap::from([(a, mm(0.4))]);
        let read = |limit| {
            on(limit, |cx| {
                let found = feet(
                    &body,
                    std::slice::from_ref(&round),
                    &asked,
                    &BTreeSet::new(),
                    cx,
                );
                found.map(|f| f.len())
            })
        };
        let (found, charged) = read(whole);
        assert_eq!(found.unwrap(), 1);
        assert_eq!(read(charged).0.unwrap(), 1);
        assert!(matches!(read(charged - 1).0, Err(OffsetError::Exhausted)));
    }
}
