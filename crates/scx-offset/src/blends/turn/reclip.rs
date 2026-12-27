// Written for solidcorex. Apache-2.0.
//! A bevel on a circular edge clipped by a flat runs out on that flat, or, where its small circle
//! passes inside the flat, stops on a triangle square to it. Which of the two is known before
//! anything is cut: the wall and the cone stand still, so the circle's radius at the moved cap and
//! the flat's distance from the axis there are read off the request ([`Recut::plan`]). Where a stop
//! is lost or gained the bevel comes off, the stock is moved, and the same cone is cut again, with
//! the round on the other side of the cap put back after it. Every other edit keeps its route.
use super::super::{BlendWhy, Moves, Picks, Route, found, unsupported};
use super::{
    AskSize, Brep, Carried, Cx, Done, FaceId, Length, OffsetError, OwnSurfaces, Section, Surface,
    Turn,
};
use crate::thin::outward_plane;
use scx_brep::{EdgeShape, Face};
use scx_curve::{Circle, Curve};
use scx_local::Moved;
use scx_num::error::ErrorKind;
use scx_num::vector3d::{Point3, Vec3};

/// How far two stored unit directions may part and still be one: the rounding of a turn.
const EPS: f64 = 128. * f64::EPSILON;

/// A bevel of equal setbacks between a flat cap and a cylinder, clipped by a flat at each end.
struct Land<'a> {
    face: FaceId,
    cap: FaceId,
    wall: FaceId,
    /// The small circle, on the cap.
    near: &'a Circle,
    /// The cap's outward normal.
    axis: Vec3,
    /// The setback.
    width: f64,
    /// The clipping flat of each end, with the triangle the bevel stops on.
    ends: [(FaceId, Option<FaceId>); 2],
}

/// How a bevel ends at a clipping flat.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum End {
    /// The flat cuts the small circle.
    Through,
    /// The small circle meets the flat in one point, to the body's zone: no stop is made.
    Touching,
    /// The small circle passes inside the flat: the bevel stops on a triangle.
    Stopped,
}

impl End {
    /// The end of a bevel whose small circle, of `radius` about `center`, lies in the plane square
    /// to `axis`, at the flat through `p` with outward normal `n`. The distance is that of the line
    /// the flat cuts in that plane: a leaning flat is read at the cap's own height. `None` where
    /// the flat is parallel to the cap, or leaves the axis no room.
    fn at(
        (p, n): (Point3, Vec3),
        (center, axis, radius): (Point3, Vec3, f64),
        zone: f64,
    ) -> Option<Self> {
        let sine = n.cross(axis).length();
        if sine <= EPS {
            return None;
        }
        let away = (p - center).dot(n) / sine;
        (away > zone).then(|| {
            if (away - radius).abs() <= zone {
                Self::Touching
            } else if away > radius {
                Self::Stopped
            } else {
                Self::Through
            }
        })
    }
}

fn across<'a>(body: &'a Brep, edge: scx_brep::Edge<'a>, id: FaceId) -> Option<Face<'a>> {
    if edge.fins().len() != 2 {
        return None;
    }
    body.face(edge.fins().find(|f| f.face != id)?.face)
}

fn triangle(face: Face<'_>) -> bool {
    face.loops().len() == 1
        && face.loops().next().is_some_and(|l| l.len() == 3)
        && face.uses().all(|u| {
            matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
}

// An end stop is radial and square to the clipping plane. Never
// absorb a triangle just because it has an edge on the cone.
fn stop(body: &Brep, face: Face<'_>, tip: Face<'_>, cap: FaceId) -> Option<FaceId> {
    if !triangle(tip) {
        return None;
    }
    let Surface::Cone(cone) = face.surface() else {
        return None;
    };
    let (p, v) = outward_plane(tip)?;
    // Test the plane on the finite triangle. A normal computed
    // from the difference of two close world points is a poor
    // angular witness for a small stop far from the origin.
    let zone = body.resolution().zone().mm();
    let axis = cone.frame().z().as_vec();
    let origin = cone.frame().origin();
    if (origin - p).dot(v).abs() > zone {
        return None;
    }
    let mut side = None;
    let mut foot = false;
    for u in tip.uses() {
        let next = across(body, u.edge(), tip.id())?;
        if next.id() == face.id() {
            continue;
        }
        if next.id() == cap {
            foot = true;
            continue;
        }
        let (_, n) = outward_plane(next)?;
        let radial = axis.cross(n).normalized()?.as_vec();
        if tip
            .uses()
            .any(|e| (e.start().point() - origin).dot(radial).abs() > zone)
            || side.replace(next.id()).is_some()
        {
            return None;
        }
    }
    foot.then_some(side?)
}

/// `face` read as such a bevel.
fn recognize<'a>(body: &'a Brep, face: Face<'a>) -> Option<Land<'a>> {
    let Surface::Cone(cone) = face.surface() else {
        return None;
    };
    if (cone.slope().abs() - 1.).abs() > EPS
        || face.loops().len() != 1
        || !(4..=6).contains(&face.loops().next()?.len())
    {
        return None;
    }
    let mut cap = None;
    let mut wall = None;
    let mut ends = Vec::new();
    for u in face.uses() {
        let edge = u.edge();
        let other = across(body, edge, face.id())?;
        if let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = edge.shape()
        {
            if edge.start().id() == edge.end().id()
                || c.frame()
                    .z()
                    .as_vec()
                    .cross(cone.frame().z().as_vec())
                    .length()
                    > EPS
            {
                return None;
            }
            match other.surface() {
                Surface::Plane(_) if cap.is_none() => cap = Some((other, c)),
                Surface::Cylinder(_) if wall.is_none() => wall = Some((other, c)),
                _ => return None,
            }
        } else {
            outward_plane(other)?;
            ends.push((
                other,
                matches!(
                    edge.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                ),
            ));
        }
    }
    let (cap, near) = cap?;
    let (wall, far) = wall?;
    let mut tips = Vec::new();
    let mut sides = Vec::new();
    for (other, line) in ends {
        if line {
            tips.push((other.id(), stop(body, face, other, cap.id())?));
        } else {
            sides.push(other.id());
        }
    }
    let [first, second] = sides.as_slice() else {
        return None;
    };
    if first == second || tips.len() > 2 || tips.iter().any(|(_, s)| !sides.contains(s)) {
        return None;
    }
    let tip = |side| {
        let mut own = tips.iter().filter(|t| t.1 == side).map(|t| t.0);
        let tip = own.next();
        own.next().is_none().then_some((side, tip))
    };
    let (_, axis) = outward_plane(cap)?;
    let width = (near.frame().origin() - far.frame().origin()).dot(axis);
    let zone = body.resolution().zone().mm();
    if cone.radius().mm() <= zone
        || axis.cross(cone.frame().z().as_vec()).length() > EPS
        || width <= zone
        || (far.radius().mm() - near.radius().mm() - width).abs() > zone
    {
        return None;
    }
    Some(Land {
        face: face.id(),
        cap: cap.id(),
        wall: wall.id(),
        near,
        axis,
        width,
        ends: [tip(*first)?, tip(*second)?],
    })
}

impl Land<'_> {
    /// Whether `faces`, each going out by its distance in `by`, change how an end of the bevel is
    /// made. `None` where the bevel or its wall moves too, or is not left as such a bevel: those
    /// are other edits.
    fn changes(&self, body: &Brep, by: &[(FaceId, Length)]) -> Option<bool> {
        let zone = body.resolution().zone().mm();
        let out = |id| by.iter().find(|m| m.0 == id).map_or(0., |m| m.1.mm());
        let picked = |id| by.iter().any(|m| m.0 == id);
        let [(a, _), (b, _)] = self.ends;
        // Where the two flats share an edge the small circle can pass their corner and part
        // before it touches either: the section of the whole taper decides which arcs stay.
        let corner = body
            .face(a)?
            .uses()
            .any(|u| u.edge().fins().any(|f| f.face == b));
        if corner
            || picked(self.face)
            || picked(self.wall)
            || self.ends.iter().any(|e| e.1.is_some_and(picked))
        {
            return None;
        }
        let lift = out(self.cap);
        let center = self.near.frame().origin();
        let radius = self.near.radius().mm();
        if radius - lift <= zone || self.width + lift <= zone {
            return None;
        }
        let mut changed = false;
        for (side, tip) in self.ends {
            let (p, n) = outward_plane(body.face(side)?)?;
            let was = End::at((p, n), (center, self.axis, radius), zone)?;
            if (was == End::Stopped) != tip.is_some() {
                return None;
            }
            let small = (center + self.axis * lift, self.axis, radius - lift);
            changed |= was != End::at((p + n * out(side), n), small, zone)?;
        }
        Some(changed)
    }
}

/// An edit that changes how a clipped bevel ends, with what comes off for it.
pub(crate) struct Recut {
    face: FaceId,
    cap: FaceId,
    wall: FaceId,
    tips: Vec<FaceId>,
    /// The round on the other side of the cap, put back after the bevel.
    round: Vec<Carried>,
}

impl Recut {
    /// The recut the move of `faces` by the distances `levels` needs, read on the unchanged body
    /// before anything is built. `turn` is the blends the move takes off. `None` where no end of a
    /// bevel changes, or where the cap carries more than one round, or another bevel.
    pub(crate) fn plan(
        body: &Brep,
        faces: &[FaceId],
        turn: Option<&Turn>,
        levels: impl FnOnce() -> Option<Vec<(FaceId, Length)>>,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Self>, OffsetError> {
        if turn.is_some_and(|t| t.corner.is_some()) {
            return Ok(None);
        }
        let read = || {
            let mut cone = None;
            for &id in faces {
                let face = body.face(id)?;
                outward_plane(face)?;
                for u in face.uses() {
                    let Some(other) = across(body, u.edge(), id) else {
                        continue;
                    };
                    if matches!(other.surface(), Surface::Cone(_))
                        && cone.replace(other.id()).is_some_and(|c| c != other.id())
                    {
                        return None;
                    }
                }
            }
            let land = recognize(body, body.face(cone?)?)?;
            land.changes(body, &levels()?)?.then_some(land)
        };
        let Some(land) = read() else {
            return Ok(None);
        };
        // A side that moves along the round need not take it off: it is read on the cap.
        let round = match turn {
            Some(turn) => turn.carried.clone(),
            None if faces.contains(&land.cap) => Vec::new(),
            None => {
                let before = cx.scratch.overruns();
                let read = found(
                    body,
                    &OwnSurfaces::new(),
                    &[(land.cap, Length::ZERO)],
                    Moves::Turned,
                    (Picks::Not, &std::collections::BTreeSet::new()),
                    cx,
                );
                match read {
                    // a reading cut short is no answer about the body
                    Ok(_) if cx.scratch.overruns() > before => return Err(OffsetError::Exhausted),
                    Ok(round) => round,
                    Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => {
                        return Ok(None);
                    }
                    Err(e) => return Err(e),
                }
            }
        };
        let carries = match round.as_slice() {
            [] => true,
            [round] => {
                round.section == Section::Circle
                    && matches!(round.size, AskSize::Radius(_))
                    && round.supports.contains(&land.cap)
                    && !round.supports.contains(&land.wall)
            }
            _ => false,
        };
        Ok(carries.then(|| Self {
            face: land.face,
            cap: land.cap,
            wall: land.wall,
            tips: land.ends.iter().filter_map(|e| e.1).collect(),
            round,
        }))
    }

    /// The edit: the bevel, its stops and the round off `body`, `step` on what is left, and both
    /// cut again on it. A refusal on the way is the answer.
    pub(crate) fn build(
        self,
        body: &Brep,
        faces: &[FaceId],
        cx: &mut Cx<'_>,
        step: impl FnOnce(&Brep, &mut Cx<'_>) -> Result<Done<Moved>, OffsetError>,
    ) -> Result<Done<Moved>, OffsetError> {
        let land = self;
        let carried = land.round.as_slice();
        let mut budget = cx.budget();
        let bad = || unsupported(land.face, BlendWhy::Supports);
        // Removing these in sequence can require proving clearance from a
        // wall which is itself part of the repair. Heal them in one call.
        let mut gone = land.tips;
        gone.push(land.face);
        gone.extend(carried.iter().map(|r| r.face));
        super::super::flat_end::include(body, carried, faces, &mut gone, cx)?;
        let mut removed = crate::direct::stage(
            cx,
            &mut budget,
            |cx| scx_local::delete_picks_alone(body, &gone, cx).map_err(OffsetError::Local),
            |out| Some(&out.report),
        )?;
        for id in carried
            .iter()
            .flat_map(|r| r.supports)
            .chain([land.wall, land.cap])
            .chain(faces.iter().copied())
        {
            if removed.changes.faces.kept(id) != [id]
                || removed.body.face(id).map(Face::surface) != body.face(id).map(Face::surface)
            {
                return Err(bad());
            }
        }
        cx.metered(&mut budget, |cx| crate::join::gate(&mut removed.body, cx))?;
        let moved = cx.metered(&mut budget, |cx| step(&removed.body, cx))?;
        let (p, n) = outward_plane(moved.body.face(land.cap).ok_or_else(bad)?).ok_or_else(bad)?;
        let (_, before) = outward_plane(body.face(land.cap).ok_or_else(bad)?).ok_or_else(bad)?;
        if n.cross(before).length() > EPS
            || n.dot(before) <= 0.
            || moved.body.face(land.wall).map(Face::surface)
                != body.face(land.wall).map(Face::surface)
        {
            return Err(bad());
        }
        // A split or a second rim between these supports would make the
        // edge to chamfer ambiguous. The wall also has to be unchanged.
        {
            let cap = moved.body.face(land.cap).ok_or_else(bad)?;
            let mut rails = cap
                .uses()
                .filter(|u| u.edge().fins().any(|f| f.face == land.wall));
            if !rails.next().is_some_and(|u| {
                matches!(
                    u.edge().shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_),
                        ..
                    }
                )
            }) || rails.next().is_some()
            {
                return Err(bad());
            }
        }
        let old = body.face(land.face).ok_or_else(bad)?;
        // The old outer rail fixes the cone in space: the original setback would move the cone
        // along with the cap. Its circle is exact, a vertex on it is not.
        let foot = old
            .uses()
            .filter(|u| u.edge().fins().any(|f| f.face == land.wall))
            .find_map(|u| match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => Some(c.frame().origin()),
                _ => None,
            })
            .ok_or_else(bad)?;
        let width = (p - foot).dot(n);
        if width <= body.resolution().zone().mm() {
            return Err(bad());
        }
        let carry = Carried {
            face: land.face,
            supports: [land.wall, land.cap],
            size: AskSize::Chamfer(scx_blend::Chamfer::Equal(Length::from_mm(width))),
            section: Section::Chord,
            route: Route::Reblend,
            linked: false,
            picked: false,
            stretches: None,
        };
        let stock = removed.kind().then(moved);
        let cut = cx.metered(&mut budget, |cx| {
            super::rebuild(
                body,
                &OwnSurfaces::new(),
                &[carry],
                stock,
                (&[], super::Offsetting::Faces, super::MixedPatch::Current),
                cx,
                |_, _| Ok(None),
            )
        })?;
        let out = if carried.is_empty() {
            cut
        } else {
            cx.metered(&mut budget, |cx| {
                super::apply_turn(
                    body,
                    carried,
                    cut,
                    (&[], super::MixedPatch::Current),
                    cx,
                    |_, _| Ok(None),
                )
            })?
        };
        let fresh = out.changes.faces.kept(land.face);
        let [new] = fresh.as_slice() else {
            return Err(bad());
        };
        let now = out.body.face(*new).ok_or_else(bad)?.surface();
        let extent = out.body.bounding_box().ok_or_else(bad)?;
        if !matches!(now, Surface::Cone(_))
            || !scx_surface::same_surface(old.surface(), now, &extent, body.resolution())
            || !scx_surface::same_surface(now, old.surface(), &extent, body.resolution())
        {
            return Err(bad());
        }
        Ok(out)
    }
}
