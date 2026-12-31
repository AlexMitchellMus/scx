// Written for solidcorex. Apache-2.0.
//! A chamfer or round of the rim of a flat face, wider than that face is there, beside a bent wall (row
//! `PF12949`, issue #3668): the inner rim of a hollow part's open end, blended by more than the wall is
//! thick.
//!
//! The blend's contact on the flat face, the *mouth*, runs past the mouth's other rim. The rail goes on
//! in the mouth's plane, and the blend comes out through the wall's far side: what is left of the wall
//! ends lower there. The crease trim builds that where every other face at the rim is a plane, or stands
//! about its edge's own axis, for the region the blend takes is then a prism or a turned one. In a bent
//! wall (a torus, a cylinder that leans, a net) it is neither.
//!
//! **Here** the region is read off a body whose mouth has room:
//! 1. a block under the mouth's plane, wider than the mouth and deeper than the blend;
//! 2. the piece of the block's emptiness that lies on the picked edges' walls (the hollow, for an inner
//!    rim) is cut from the whole block, so its top is the mouth carried on to all sides, whatever the
//!    wall's far side is;
//! 3. the edges are blended there as any others, their corners and ends too: a blend runs on past the end
//!    of an arc, or stops there, by the rule every blend has;
//! 4. the block less the blended block is the region, and the part less the region is the result.
//!
//! So a size past the wall gives what a size within it gives, cut off where the part ends, and nothing
//! changes at the wall's own thickness.
//!
//! **What it takes** ([`read`]) is read from the plan before anything is made: convex chains alone, each on
//! one flat face that a blend of the plan is off, one of the edges there no line, and its wall neither flat
//! nor about the edge's axis. Several mouths are cut one after the other. A choice that names an edge or a
//! vertex of the part (a setback, an end) is not carried to the block, so such a blend is left as it was.
//!
//! **What is checked after.** The hollow and the outside are two pieces of the block's emptiness (a mouth
//! whose hollow is open at the side is refused as before). The cut leaves as many solids as there were,
//! opens no other space, and changes only the mouth, the picked edges' own walls and faces that border the
//! mouth ([`RollWhy::Blocked`]): a peg on the wall's far side, or a rib in the hollow, is told, not cut.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Operand, Origin, RegionId,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

use crate::carry_on::{piece, stopped, stops};
use crate::crease_trim::Creased;
use crate::fill_past_rim::seen;
use crate::past_opening::{edge_middle_along, edges_beside, edges_through, prism};
use crate::{
    Bend, BlendAsk, BlendOptions, Chamfer, InsertError, MadeFace, NamedFit, Overflow, Plan,
    RollWhy, Size, TraceError,
};

/// How far the block goes past the blend, in the blend's reach from its edges.
const PAST: f64 = 1.5;

/// A picked edge on a mouth.
struct Rim {
    edge: EdgeId,
    /// The face across it.
    wall: FaceId,
    chain: usize,
    ask: usize,
}

/// A flat face and the picked edges on it.
struct Mouth {
    face: FaceId,
    /// Its normal, away from the part.
    up: Vec3,
    rims: Vec<Rim>,
    /// How far from its edges the blend reaches.
    reach: f64,
    /// The overflow a refusal names.
    overflow: Overflow,
}

/// The blends this module takes, read from the body; never empty.
pub(crate) struct Mouths(Vec<Mouth>);

impl Mouths {
    /// The overflow of the first.
    pub(crate) fn overflow(&self) -> Option<Overflow> {
        self.0.first().map(|m| m.overflow)
    }
}

/// The blends of `plan`, where they are this module's (module docs, "What it takes"); `None` for any
/// other plan.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn read(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Mouths>, InsertError> {
    let mut mouths: BTreeMap<FaceId, Mouth> = BTreeMap::new();
    for o in plan.overflows() {
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Overflow::Off { face, .. } = *o else {
            continue;
        };
        // a net whose control points lie in one plane is flat too
        if !mouths.contains_key(&face)
            && let Some(n) = crate::flat::exact_plane(body, face, budget, stop)?
            && let Some(up) = crate::chain::outward(body, face, n)
        {
            let mouth = Mouth {
                face,
                up,
                rims: Vec::new(),
                reach: 0.0,
                overflow: *o,
            };
            mouths.insert(face, mouth);
        }
    }
    let named = !(opts.setbacks.is_empty()
        && opts.edge_turns.is_empty()
        && opts.corner_at.is_empty()
        && opts.opened.is_empty()
        && opts.edge_extensions.is_empty()
        && opts.end_at.is_empty());
    if mouths.is_empty() || named {
        return Ok(None);
    }
    let mut bent = false;
    for (chain, planned) in plan.chains().iter().enumerate() {
        let Some(ask) = asks.get(planned.ask()) else {
            return Ok(None);
        };
        if planned.bend() != Bend::Convex {
            return Ok(None);
        }
        for edge in planned
            .chain()
            .links()
            .iter()
            .flat_map(|l| l.pieces().iter())
        {
            budget.charge(1).map_err(InsertError::Exhausted)?;
            stop.check().map_err(|_| InsertError::Stopped)?;
            let Some(e) = body.edge(edge) else {
                return Ok(None);
            };
            let on: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            let (face, wall) = match on[..] {
                [a, b] if mouths.contains_key(&a) && !mouths.contains_key(&b) => (a, b),
                [a, b] if mouths.contains_key(&b) && !mouths.contains_key(&a) => (b, a),
                _ => return Ok(None),
            };
            let (Some(m), EdgeShape::Curve { curve, .. }, Some(w)) =
                (mouths.get_mut(&face), e.shape(), body.face(wall))
            else {
                return Ok(None);
            };
            bent |= curve.as_line().is_none() && !turned(curve, w.surface(), tol);
            let reach = match crate::query::outward(body, edge, budget, stop) {
                Ok([(_, a), (_, b)]) => reach(ask, a.dot(b)),
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(TraceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => return Ok(None),
            };
            m.reach = m.reach.max(reach);
            m.rims.push(Rim {
                edge,
                wall,
                chain,
                ask: planned.ask(),
            });
        }
    }
    let mouths: Vec<Mouth> = mouths.into_values().collect();
    let whole = mouths
        .iter()
        .all(|m| !m.rims.is_empty() && m.reach.is_finite());
    Ok((bent && whole).then_some(Mouths(mouths)))
}

/// Whether the wall `s` is flat, or the edge `c` a circle it stands about: the crease trim's, whose region
/// is then turned about that axis.
fn turned(c: &Curve, s: &Surface, tol: f64) -> bool {
    let Curve::Circle(c) = c else {
        return matches!(s, Surface::Plane(_));
    };
    let (o, axis) = (c.frame().origin(), Vec3::from(c.frame().z()));
    let about = |p: Point3| {
        let off = p - o;
        (off - axis * off.dot(axis)).length() <= tol
    };
    let along = |f: &Frame| Vec3::from(f.z()).cross(axis).length() <= 1e-9 && about(f.origin());
    match s {
        Surface::Plane(_) => true,
        Surface::Cylinder(s) => along(s.frame()),
        Surface::Cone(s) => along(s.frame()),
        Surface::Torus(s) => along(s.frame()),
        Surface::Sphere(s) => about(s.frame().origin()),
        _ => false,
    }
}

/// The body with the blends `on` made (module docs); `None` where a step gives nothing, so the refusal
/// the blend had stands.
///
/// # Errors
///
/// [`InsertError::Unrolled`] where a region reaches a face it may not; a spent budget or a stop.
pub(crate) fn blend(
    body: &Brep,
    asks: &[BlendAsk],
    on: &Mouths,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Creased>, InsertError> {
    // perf: PF12949: a mouth costs four Booleans, three of a block with one pocket and one with the part,
    // and the blend made once on the block; only for sizes this module takes, refused before
    let mut regions: Vec<Region> = Vec::with_capacity(on.0.len());
    for m in &on.0 {
        let Some(r) = region(body, asks, m, opts, cx)? else {
            return Ok(None);
        };
        // one takes nothing another was made from
        let zone = cx.doc.resolution().zone().mm();
        if regions.iter().any(|o| !o.held.are_disjoint(&r.held, zone)) {
            return Ok(None);
        }
        regions.push(r);
    }
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    for (step, (r, m)) in regions.iter().zip(&on.0).enumerate() {
        let Some(first) = m.rims.first() else {
            return Ok(None);
        };
        let done = match crate::set_aside::cut(&at, first.edge, &r.body, cx) {
            Ok(done) => done.ok_or(InsertError::InTheWay { edge: first.edge })?,
            Err(e) => return failed(e, first.chain, cx).map(|()| None),
        };
        if crate::crease::solids(&done.body) != crate::crease::solids(&at) {
            return Ok(None);
        }
        let picked = (first.edge, first.ask);
        let so_far = (&at, changes.as_ref());
        if let Some(refused) =
            crate::room::opened(body, so_far, picked, None, &done.body, &done.changes)
        {
            return Err(refused);
        }
        let k = u32::try_from(step + 1).unwrap_or(u32::MAX);
        let renumber = |o: Operand| {
            if o.raw() == 1 {
                Operand::from_raw(k)
            } else {
                o
            }
        };
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, renumber),
        });
        at = done.body;
    }
    let changes = changes.unwrap_or_default();
    // the blend's own faces in the result, each by the pieces of the region's face it is
    let mut made = Vec::new();
    for (step, r) in regions.iter().enumerate() {
        let k = u32::try_from(step + 1).unwrap_or(u32::MAX);
        let before = made.len();
        for (face, f) in &r.faces {
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let from = Origin::Operand(Operand::from_raw(k), Entity::Face(*face));
            let pieces = changes.faces.created.iter();
            let pieces = pieces.filter(|(_, os)| os.iter().any(|o| *o == from));
            made.extend(pieces.map(|(p, _)| MadeFace {
                face: *p,
                ..f.clone()
            }));
        }
        let Some(new) = made.get(before..).filter(|m| !m.is_empty()) else {
            return Ok(None);
        };
        if let Some((basis, far)) = r.sampled {
            let Some(b) = crate::crease_sheet::record_sampled(&at, basis, far, new, cx)? else {
                return Ok(None);
            };
            at = b;
        }
    }
    let table: Vec<crate::crease::Owned> = regions
        .iter()
        .map(|r| {
            let rounds = r.faces.iter().map(|(f, m)| (*f, m.edge));
            crate::crease::Owned::rounds(rounds.collect())
        })
        .collect();
    let (changes, _) = crate::crease::own_tools(changes, &table);
    untouched(body, on, (&at, &changes), budget)?;
    Ok(Some((at, changes, made, Vec::new())))
}

/// Refuses a cut (`out`, `changes`) that reached a face other than a mouth, a picked edge's wall and those
/// that border a mouth.
fn untouched(
    body: &Brep,
    on: &Mouths,
    (out, changes): (&Brep, &Changes),
    budget: &mut Budget,
) -> Result<(), InsertError> {
    let mut ok = BTreeSet::new();
    for m in &on.0 {
        for u in body.face(m.face).into_iter().flat_map(scx_brep::Face::uses) {
            budget.charge(1).map_err(InsertError::Exhausted)?;
            ok.extend(u.edge().fins().map(|f| f.face));
        }
    }
    let mut charge = || budget.charge(1).map_err(InsertError::Exhausted);
    let changed = crate::crease::without_rewritten(body, out, changes, &mut charge)?;
    let mut reached = crate::room::touched(&changed).filter(|f| !ok.contains(f));
    let (Some(face), Some(m)) = (reached.next(), on.0.first()) else {
        return Ok(());
    };
    Err(InsertError::Unrolled {
        overflow: Box::new(m.overflow),
        why: RollWhy::Blocked { face },
    })
}

/// What the blend of one mouth takes from the part, made on a body whose mouth has room.
struct Region {
    body: Brep,
    held: Extent3d,
    /// Its faces the blend made, each as the blend's own of the part's edge.
    faces: Vec<(FaceId, MadeFace)>,
    /// What the blend's sampled rails owe, and how far they may be off.
    sampled: Option<(Basis, f64)>,
}

/// The region of the mouth `m` (module docs); `None` where a step gives nothing.
///
/// # Errors
///
/// A spent budget or a stop.
fn region(
    body: &Brep,
    asks: &[BlendAsk],
    m: &Mouth,
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Region>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some(block) = block(body, m, cx)? else {
        return Ok(None);
    };
    let Some(wide) = widened(body, &block, m, cx)? else {
        return Ok(None);
    };
    // the picked edges on it, each ask's together
    let beside = edges_beside(&wide, cx)?;
    let mut of: BTreeMap<EdgeId, &Rim> = BTreeMap::new();
    let mut on: BTreeMap<usize, Vec<EdgeId>> = BTreeMap::new();
    for r in &m.rims {
        let Some(middle) = edge_middle_along(body, r.edge) else {
            return Ok(None);
        };
        let Some(found) = edges_through(&wide, &beside, middle, tol, None, cx)? else {
            return Ok(None);
        };
        let [e] = found[..] else {
            return Ok(None);
        };
        of.insert(e, r);
        on.entry(r.ask).or_default().push(e);
    }
    let on = on
        .iter()
        .map(|(ask, edges)| carried(asks.get(*ask)?, m, (&wide, edges)));
    let Some(on) = on.collect::<Option<Vec<BlendAsk>>>() else {
        return Ok(None);
    };
    let opts = BlendOptions {
        named_fit: NamedFit::Estimated,
        ..opts.clone()
    };
    let earlier = crate::plan::Earlier::default();
    let made = match crate::insert::blend_placed(&wide, &on, &opts, earlier, cx) {
        Ok(made) => made,
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        Err(e) if e.kind() == ErrorKind::Defect => return Err(e),
        Err(_) => return Ok(None),
    };
    // a face of its own at a corner is not told of on the part
    if made.corners.iter().any(|c| !c.faces().is_empty()) {
        return Ok(None);
    }
    let blended = &made.done.body;
    let Some(cut) = less(&wide, blended, m, cx)? else {
        return Ok(None);
    };
    let mut faces = Vec::new();
    for f in &made.made {
        let Some(r) = of.get(&f.edge) else {
            return Ok(None);
        };
        for piece in from_operand(&cut.changes, &BTreeSet::from([f.face])) {
            let own = MadeFace {
                face: piece,
                edge: r.edge,
                chain: r.chain,
                ask: r.ask,
                blend: f.blend.clone(),
            };
            faces.push((piece, own));
        }
    }
    let sampled = (made.made.iter().filter_map(|f| blended.face(f.face)))
        .flat_map(|f| f.uses().filter_map(|u| u.edge().accuracy()))
        .filter(|r| r.basis.owes().is_some())
        .map(|r| (r.basis, r.acc.length().mm()))
        .reduce(|(a, x), (b, y)| (a.join(b), x.max(y)));
    let held = cut.body.bounding_box();
    Ok(held.filter(|_| !faces.is_empty()).map(|held| Region {
        body: cut.body,
        held,
        faces,
        sampled,
    }))
}

/// `ask` for the edges the block has for its own, its first size on the same side of them; `None` where the
/// size names a wall while the ask has several edges here, or is a law along the part's own edges.
fn carried(ask: &BlendAsk, m: &Mouth, (wide, edges): (&Brep, &[EdgeId])) -> Option<BlendAsk> {
    let side = |along: FaceId| {
        let mut on = BTreeSet::new();
        for e in edges {
            for f in wide.edge(*e)?.fins().map(|f| f.face) {
                let top = crate::runout::outward(wide, f).is_some_and(|n| n.dot(m.up) > 0.5);
                if top == (along == m.face) {
                    on.insert(f);
                }
            }
        }
        let mut on = on.into_iter();
        on.next().filter(|_| on.next().is_none())
    };
    let mut size = ask.size.clone();
    match &mut size {
        Size::Radius(_)
        | Size::Touches(_)
        | Size::ChordWidth(_)
        | Size::Chamfer(Chamfer::Equal(_)) => {}
        Size::Chamfer(
            Chamfer::Distances { along, .. }
            | Chamfer::Offsets { along, .. }
            | Chamfer::DistanceAngle { along, .. },
        ) => *along = side(*along)?,
        Size::Law(_) => return None,
    }
    Some(BlendAsk {
        edges: edges.to_vec(),
        size,
        ..ask.clone()
    })
}

/// How far from the edge a blend of `ask` reaches where the faces' outward normals make the angle of cosine
/// `along`: [`crate::past_voids::reach`], and for a distance and an angle the longer of the two sides at
/// the edge.
fn reach(ask: &BlendAsk, along: f64) -> f64 {
    if let Size::Chamfer(Chamfer::DistanceAngle {
        distance, angle, ..
    }) = ask.size
    {
        let wedge = core::f64::consts::PI - fmath::acos(along.clamp(-1.0, 1.0));
        let far = fmath::sin(wedge + angle);
        return if far > 0.0 {
            distance.mm() * (fmath::sin(angle) / far).max(1.0)
        } else {
            f64::INFINITY
        };
    }
    crate::past_voids::reach(ask, along)
}

/// The block under the mouth's plane, as deep as the blend reaches and wider than the mouth.
fn block(body: &Brep, m: &Mouth, cx: &mut Cx<'_>) -> Result<Option<Brep>, InsertError> {
    let read = || {
        let face = body.face(m.face)?;
        let (at, along) = match face.surface() {
            Surface::Plane(p) => (p.frame().origin(), Vec3::from(p.frame().x())),
            _ => edge_middle_along(body, m.rims.first()?.edge)?,
        };
        let frame = Frame::new(at, m.up, along)?;
        let b = face.bounding_box()?;
        let (lo, hi) = (b.min(), b.max());
        let corners = (0..8_u8).map(|i| {
            let of = |k: u8, a: f64, b: f64| if (i >> k) & 1 == 0 { a } else { b };
            seen(
                &frame,
                Point3::new(of(0, lo.x, hi.x), of(1, lo.y, hi.y), of(2, lo.z, hi.z)),
            )
        });
        let over = corners
            .map(Extent2d::from_point)
            .reduce(|a, b| Some(a?.union(b?)))??;
        Some((frame, over.expanded(PAST * m.reach)?))
    };
    let Some((frame, b)) = read() else {
        return Ok(None);
    };
    let (lo, hi) = (b.min(), b.max());
    let (right, left) = (Point2::new(hi.x, lo.y), Point2::new(lo.x, hi.y));
    let sides = [(lo, right), (right, hi), (hi, left), (left, lo)];
    let sides = sides
        .into_iter()
        .map(|(a, b)| Segment::line(a, b))
        .collect();
    prism(&frame, sides, Vec::new(), [-PAST * m.reach, 0.0], cx)
}

/// `block` less the piece of its emptiness that lies on the picked edges' walls; `None` where that is all
/// of the emptiness, or not one piece.
fn widened(
    body: &Brep,
    block: &Brep,
    m: &Mouth,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let Some(empty) = less(block, body, m, cx)? else {
        return Ok(None);
    };
    let walls: BTreeSet<FaceId> = m.rims.iter().map(|r| r.wall).collect();
    let beside: BTreeSet<RegionId> = (from_operand(&empty.changes, &walls).into_iter())
        .filter_map(|f| empty.body.face(f))
        .flat_map(|f| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).region()))
        .filter(|r| r.is_solid())
        .map(scx_brep::Region::id)
        .collect();
    let mut beside = beside.into_iter();
    let (Some(held), None) = (beside.next(), beside.next()) else {
        return Ok(None);
    };
    if crate::crease::solids(&empty.body) < 2 {
        return Ok(None);
    }
    let Some(hollow) = piece(&empty.body, held, cx)? else {
        return Ok(None);
    };
    Ok(less(block, &hollow, m, cx)?.map(|d| d.body))
}

/// `a` less `b` for the mouth `m`; `None` where the Boolean refuses.
fn less(
    a: &Brep,
    b: &Brep,
    m: &Mouth,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<scx_boolean::NoItems>>, InsertError> {
    match boolean(a, b, BooleanOp::Subtract, cx) {
        Ok(done) => Ok(Some(done)),
        Err(e) => {
            let chain = m.rims.first().map_or(0, |r| r.chain);
            failed(e, chain, cx).map(|()| None)
        }
    }
}

/// A Boolean's failure `e` for the chain `chain`: a refusal leaves the refusal the blend had.
///
/// # Errors
///
/// A stop, a spent budget or a defect.
fn failed(e: BooleanError, chain: usize, cx: &Cx<'_>) -> Result<(), InsertError> {
    if stops(e.kind()) {
        return Err(stopped(e.kind(), cx));
    }
    if e.kind() == ErrorKind::Defect {
        return Err(InsertError::Crease {
            chain,
            cause: crate::crease::CreaseError::Boolean(e),
        });
    }
    Ok(())
}

/// The faces a step made of the faces `of` of the body it was given beside its own.
fn from_operand(c: &Changes, of: &BTreeSet<FaceId>) -> Vec<FaceId> {
    let is = |o: &Origin| matches!(o, Origin::Operand(_, Entity::Face(f)) if of.contains(f));
    let made = c.faces.created.iter().filter(|(_, os)| os.iter().any(is));
    made.map(|(f, _)| *f).collect()
}
