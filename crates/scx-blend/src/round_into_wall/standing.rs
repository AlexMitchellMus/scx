// Written for solidcorex. Apache-2.0.
//! What closes a blend at an end where a wall stands in the part as drawn (row `PF12843`).
//!
//! [`super::blend_into_walls`] blends the part without what stands above a face. A wall that goes on
//! below that face is left level with it, and at such a made level end
//! [`SurfaceExtension::Tangent`] would close a round flat, as at a wall drawn so. But the wall stands
//! there, and its own surface carried on is where the blend ends.
//!
//! The wall is met twice at the pick's end `v`: `W`, with a foot of the column there on one of the pick's
//! faces, and `F`, which meets the pick's other face there and is what the blend on the cut part ends
//! on. They are one face where the wall is whole, and several where it is divided at `v`. So `F` is
//! looked for from `W` across the edges the wall's faces share at `v` ([`joined`]):
//!
//! - no way there but over a crease: `F` is another wall, which does stop. The caller's choice stands;
//! - one surface, a net read as the plane, cylinder or cone it is: the blend follows it;
//! - smooth, and two surfaces: what is outside `W` carried on is not given back by the column, so the end
//!   may only lie within it. That is told by how the two bend beside their common line, a plane or a
//!   cylinder each: `F`'s end has to turn into the wall no less than `W` does. Where the asked
//!   end does, it stands; where only `F` itself does, the blend follows `F`. But where `W`'s foot runs
//!   along the common line, what lies past that line is `F`'s: there the blend ends on `F`, and `W`,
//!   which the column carries on past the line, has to turn no less than `F` ([`past_line`]). That is
//!   asked too where `F` is cut away with `W` and the pick runs on past `v`;
//! - anything else is not told, and the route is not taken: its flat end would be made, not drawn.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Convexity};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Pick, WallColumn, ends};
use crate::insert::InsertError;
use crate::opening::pay;
use crate::past_opening::faces_of;
use crate::turned_back::RUN_ON_SIN;
use crate::{BlendOptions, EdgeExtension, SurfaceExtension};

/// The rounding two bends may differ by, as a part of the larger.
const ALIKE: f64 = 1e-9;

/// What a blend ends on at a pick's end where a wall stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Stands {
    /// What the caller asks: no wall stands there, or the asked end is right beside it.
    Asked,
    /// The wall, carried on.
    Wall,
    /// Not told: neither may be built in silence.
    Untold,
}

/// What the blend on the part `without` the walls carries on at the ends of its edges.
#[derive(Debug, Clone, PartialEq)]
pub(super) enum Ends {
    /// What `opts` say.
    AsAsked,
    /// These, at every end of every edge.
    These(Vec<EdgeExtension>),
    /// An end is not told ([`Stands::Untold`]).
    Untold,
}

/// How the faces of a wall about a vertex hang together from one of them.
#[derive(Debug, Default)]
struct Joined {
    /// The faces reached over smooth edges alone.
    smooth: BTreeSet<FaceId>,
    /// Those reached only over an edge that is not told smooth or sharp.
    unsure: BTreeSet<FaceId>,
}

/// What the blend on the part without the walls comes to at a pick's end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ending {
    /// Its end is there too, with this asked of it.
    Here(Option<SurfaceExtension>),
    /// It runs on past there, and the columns alone bound what is given back.
    Past,
}

impl Ending {
    fn follows(self) -> bool {
        self == Self::Here(Some(SurfaceExtension::Follow))
    }
}

/// An end read: the vertex, the pick and its faces, and what the blend comes to there.
#[derive(Clone, Copy)]
struct At<'a> {
    vertex: VertexId,
    pick: EdgeId,
    sides: &'a [FaceId],
    ending: Ending,
}

/// The ends of the blend of `found`, the images on `without` of the picks `each` of `body`.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
pub(super) fn ends_on_walls(
    (body, without): (&Brep, &Brep),
    columns: &[WallColumn],
    (each, found): (&[Pick], &[Vec<EdgeId>]),
    opts: &BlendOptions,
    tolerance: f64,
    (budget, cx): (&mut Budget, &Cx<'_>),
) -> Result<Ends, InsertError> {
    let mut walls: BTreeMap<EdgeId, FaceId> = BTreeMap::new();
    for c in columns {
        for &g in &c.feet {
            pay(budget, cx.stop)?;
            let wall = faces_of(body, g).into_iter().find(|w| *w != c.face);
            walls.extend(wall.map(|w| (g, w)));
        }
    }
    let mut any = false;
    let mut out = Vec::new();
    for (p, pieces) in each.iter().zip(found) {
        let sides: Vec<FaceId> = faces_of(body, p.edge).into_iter().collect();
        // the ends of the pick's images, with what is asked there
        let mut images = Vec::new();
        for &e in pieces {
            for w in ends(without, e).into_iter().flatten() {
                pay(budget, cx.stop)?;
                let asked = crate::corner::extension_at(
                    opts.surface_extension,
                    &opts.edge_extensions,
                    e,
                    w,
                );
                let place = without.vertex(w).map(scx_brep::Vertex::point);
                images.push((e, w, place, asked));
            }
        }
        for v in ends(body, p.edge).into_iter().flatten() {
            let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
                continue;
            };
            let mut end = At {
                vertex: v,
                pick: p.edge,
                sides: &sides,
                ending: Ending::Past,
            };
            let mut past = true;
            for (_, _, place, asked) in &mut images {
                if place.is_none_or(|q| (q - at).length() > tolerance) {
                    continue;
                }
                past = false;
                end.ending = Ending::Here(*asked);
                match stands(body, &walls, end, budget, cx)? {
                    Stands::Asked => {}
                    Stands::Wall => {
                        any = true;
                        *asked = Some(SurfaceExtension::Follow);
                    }
                    Stands::Untold => return Ok(Ends::Untold),
                }
            }
            if past && stands(body, &walls, end, budget, cx)? == Stands::Untold {
                return Ok(Ends::Untold);
            }
        }
        out.extend(images.into_iter().filter_map(|(edge, w, _, asked)| {
            asked.map(|extension| EdgeExtension {
                edge,
                extension,
                vertex: Some(w),
            })
        }));
    }
    Ok(if any { Ends::These(out) } else { Ends::AsAsked })
}

/// What the end `at` ends on, `walls` the walls of the columns by their feet (module docs).
fn stands(
    body: &Brep,
    walls: &BTreeMap<EdgeId, FaceId>,
    at: At<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Stands, InsertError> {
    let Some(vertex) = body.vertex(at.vertex) else {
        return Ok(Stands::Asked);
    };
    // the walls with a foot here on one side of the pick, and the faces that meet either side here
    let mut feet = BTreeSet::new();
    let mut met: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for e in vertex.edges().filter(|e| e.id() != at.pick) {
        pay(budget, cx.stop)?;
        let on = faces_of(body, e.id());
        for &side in on.iter().filter(|f| at.sides.contains(f)) {
            let wall = walls.get(&e.id()).filter(|w| **w != side);
            feet.extend(wall.map(|&w| (w, side, e.id())));
            for &f in on.iter().filter(|f| **f != side) {
                met.entry(f).or_default().insert(side);
            }
        }
    }
    let mut told = Stands::Asked;
    for &(w, side, foot) in &feet {
        // whether `f` meets the pick's other side here (an edge has two)
        let across = |f: FaceId| met.get(&f).is_some_and(|s| s.iter().any(|x| *x != side));
        if across(w) {
            told = Stands::Wall;
            continue;
        }
        let joined = joined(body, w, at, budget, cx)?;
        let smooth = joined.smooth.iter().map(|&f| (f, true));
        for (f, sure) in smooth.chain(joined.unsure.iter().map(|&f| (f, false))) {
            pay(budget, cx.stop)?;
            if f == w || !across(f) {
                continue;
            }
            match beside(body, (w, f), (foot, sure), at, budget, cx)? {
                Stands::Asked => {}
                Stands::Wall => told = Stands::Wall,
                Stands::Untold => return Ok(Stands::Untold),
            }
        }
    }
    Ok(told)
}

/// The faces of the wall of `w` about the vertex of `at`, across the edges they share there: none of the
/// pick's own, and over no crease.
fn joined(
    body: &Brep,
    w: FaceId,
    at: At<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Joined, InsertError> {
    let mut links: Vec<([FaceId; 2], bool)> = Vec::new();
    for e in body
        .vertex(at.vertex)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
    {
        pay(budget, cx.stop)?;
        let on: Vec<FaceId> = faces_of(body, e.id()).into_iter().collect();
        let &[a, b] = on.as_slice() else { continue };
        if at.sides.contains(&a) || at.sides.contains(&b) {
            continue;
        }
        let read =
            scx_bodyq::convex_at_metered(body, e.id(), at.vertex, RUN_ON_SIN, budget, cx.stop);
        match read {
            Ok(Convexity::Convex | Convexity::Concave) => {}
            Ok(Convexity::Tangent) => links.push(([a, b], true)),
            Err(BodyqError::Exhausted { limit }) => {
                return Err(InsertError::Exhausted(Exhausted { limit }));
            }
            Err(BodyqError::Cancelled) => return Err(InsertError::Stopped),
            Ok(_) | Err(_) => links.push(([a, b], false)),
        }
    }
    let mut out = Joined::default();
    // over the smooth edges first, then on over any that are left
    let mut all = BTreeSet::from([w]);
    for smooth_only in [true, false] {
        loop {
            let mut more = Vec::new();
            for &([a, b], smooth) in &links {
                pay(budget, cx.stop)?;
                if (smooth || !smooth_only) && all.contains(&a) != all.contains(&b) {
                    more.extend([a, b]);
                }
            }
            if more.is_empty() {
                break;
            }
            all.extend(more);
        }
        if smooth_only {
            out.smooth.clone_from(&all);
        }
    }
    out.unsure = all.difference(&out.smooth).copied().collect();
    Ok(out)
}

/// What a blend ends on where the wall `w` over `foot` runs on into the face `f`, smoothly where `sure`.
fn beside(
    body: &Brep,
    (w, f): (FaceId, FaceId),
    (foot, sure): (EdgeId, bool),
    at: At<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Stands, InsertError> {
    let read = crate::keep_features::read_walls(body, &BTreeSet::from([w, f]), budget, cx)?;
    let of = |x: FaceId| read.iter().find(|(g, _)| *g == x);
    let follows = at.ending.follows();
    // what is asked to follow has no made flat end to be spared
    let untold = if follows {
        Stands::Asked
    } else {
        Stands::Untold
    };
    let (Some(wall), Some(end)) = (of(w), of(f)) else {
        return Ok(untold);
    };
    if crate::keep_features::one_wall(body, wall, end) {
        // a plane carried on is one plane under every choice
        let flat = matches!(wall.1, Surface::Plane(_));
        return Ok(if flat { Stands::Asked } else { Stands::Wall });
    }
    let p = body.vertex(at.vertex).map(scx_brep::Vertex::point);
    let bends = |p| Some((bend(body, wall, p)?, bend(body, end, p)?));
    let Some(((kw, along), (kf, own))) = p.filter(|_| sure).and_then(bends) else {
        return Ok(untold);
    };
    let apart = |a: Vec3, b: Vec3| a.cross(b).length() > RUN_ON_SIN;
    // two cylinders bend beside one line only where their axes run along it
    if along.zip(own).is_some_and(|(a, b)| apart(a, b)) {
        return Ok(untold);
    }
    let within = |end: f64, wall: f64| end >= wall - ALIKE * wall.abs().max(end.abs());
    let foot = super::leaving(body, foot, at.vertex).and_then(Vec3::normalized);
    if (along.or(own).zip(foot)).is_some_and(|(line, foot)| !apart(line, foot.into())) {
        return Ok(past_line((kw, kf), at.ending, within));
    }
    let asked = if follows { kf } else { kf.min(0.0) };
    Ok(if at.ending == Ending::Past || within(asked, kw) {
        Stands::Asked
    } else if within(kf, kw) {
        Stands::Wall
    } else {
        // every end there is stands out of the wall
        Stands::Untold
    })
}

/// [`beside`] where the foot of the wall that bends by `kw` runs along the line it shares with the one that
/// bends by `kf`: the material past that line is the other's.
fn past_line((kw, kf): (f64, f64), ending: Ending, within: impl Fn(f64, f64) -> bool) -> Stands {
    if !within(kw, kf) {
        // the column gives back more than stands there
        Stands::Untold
    } else if ending == Ending::Past || ending.follows() || kf == 0.0 {
        Stands::Asked
    } else {
        Stands::Wall
    }
}

/// How fast a plane or a cylinder turns into its material at `p`, negative where it turns out of it, with
/// the cylinder's axis.
fn bend(body: &Brep, (f, surface): &(FaceId, Surface), p: Point3) -> Option<(f64, Option<Vec3>)> {
    match surface {
        Surface::Plane(_) => Some((0.0, None)),
        Surface::Cylinder(c) => {
            let axis = Vec3::from(c.frame().z());
            let from = p - c.frame().origin();
            let out = from - axis * from.dot(axis);
            let normal = crate::cliff::outward_on(body, *f, surface, p)?;
            let turn = 1.0 / c.radius().mm();
            let turn = if normal.dot(out) > 0.0 { turn } else { -turn };
            turn.is_finite().then_some((turn, Some(axis)))
        }
        _ => None,
    }
}
