// Written for solidcorex. Apache-2.0.
//! The solids of a result that took no part in the Boolean (row `PF9998`).
//!
//! The pin copies every face its Boolean keeps, a net that is a plane, cone or sphere as that
//! surface ([`crate::analytics`]), and trims every pcurve to its vertex. Here that is done to the
//! solids the Boolean works on alone. One of the operand's that the result has as it was keeps its
//! records: its nets, its pcurves, and a history that says nothing of it.
//!
//! **What tells it**: which faces bound it, and each face's edges, by id, never a box or a distance. A
//! tool closed inside a solid touches no face of it and leaves a cavity: there the result's solid has
//! faces of both. One the other operand only touches, at a point, along an edge or flush, takes part
//! too, though the result has it whole: the contacts found before the build tell it ([`met`]). Two flat
//! faces in one plane are recorded as a pair where their boxes overlap, so one standing in a notch of
//! the other is a pair and touches nothing: there the class of their pieces tells it.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, FaceId, FaceRecord, RegionId, ShellId};

use super::{Absorbed, Kept};
use crate::classify::{Class, Classes, Joins};
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;

/// A body's faces by what they bound together: those round one solid (a cavity's with it), and the
/// faces of a sheet, joined over its edges.
struct Pieces(BTreeMap<FaceId, BTreeSet<FaceId>>);

impl Pieces {
    /// Of `faces`, `solid` telling the solid region a shell bounds, if it is one's.
    fn of<'a>(
        faces: impl Iterator<Item = (FaceId, &'a FaceRecord)> + Clone,
        solid: impl Fn(ShellId) -> Option<RegionId>,
    ) -> Self {
        let mut set = Joins::new(faces.clone().map(|(f, _)| f));
        let mut round: BTreeMap<RegionId, FaceId> = BTreeMap::new();
        let mut along: BTreeMap<EdgeId, FaceId> = BTreeMap::new();
        for (f, rec) in faces.clone() {
            let mut sheet = true;
            for r in rec.sides.iter().filter_map(|&s| solid(s)) {
                sheet = false;
                set.join(f, *round.entry(r).or_insert(f));
            }
            if sheet {
                for u in rec.loops.iter().flat_map(|l| &l.uses) {
                    set.join(f, *along.entry(u.edge).or_insert(f));
                }
            }
        }
        let mut all: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
        for (f, _) in faces {
            all.entry(set.root(f)).or_default().insert(f);
        }
        Self(all)
    }
}

/// Whether `now`, the draft's face of `was` of the operand `side`, has its loops, use for use: of the
/// edited body on the same edges, whose ids stay; the other operand's edges have new ids here.
fn same_loops(side: Side, was: &FaceRecord, now: &FaceRecord) -> bool {
    was.loops.len() == now.loops.len()
        && was.loops.iter().zip(&now.loops).all(|(p, q)| {
            p.uses.len() == q.uses.len()
                && (side == Side::B
                    || (p.uses.iter().zip(&q.uses))
                        .all(|(u, v)| (u.edge, u.sense) == (v.edge, v.sense)))
        })
}

/// The operand faces a contact names, and those with a piece on a face of the other. One at a point of an edge or a corner names none, and is a
/// merged point ([`Imprint::points`]).
fn met(ops: Operands<'_>, ff: &FaceFace, cls: &Classes) -> BTreeSet<(Side, FaceId)> {
    let pairs = (ff.sections.iter().map(|x| x.faces))
        .chain(ff.touches.iter().chain(&ff.edge_touches).map(|x| x.faces))
        .chain(ff.welds.iter().chain(&ff.held).map(|x| x.faces))
        .chain(ff.near.iter().map(|x| x.faces));
    let mut met: BTreeSet<_> = pairs
        .flat_map(|[a, b]| [(Side::A, a), (Side::B, b)])
        .collect();
    for (p, class) in &cls.class {
        if let (Class::On { .. }, Some(&(side, of))) = (class, cls.owner.get(p)) {
            met.insert((side, of));
            met.extend(cls.hosts.get(p).map(|&g| (side.other(), g)));
        }
    }
    for l in &ff.lying {
        met.insert((l.side.other(), l.face));
        let fins = ops.of(l.side).edge(l.edge).into_iter();
        met.extend(
            fins.flat_map(scx_brep::Edge::fins)
                .map(|u| (l.side, u.face)),
        );
    }
    met
}

/// The faces of `m`'s draft that bound a solid, or are a sheet, of one operand and all of it, as it
/// was there: each of its faces once, with the loops it had, none beside them, and no contact on it.
///
/// perf: a pass over the faces of both operands and of the draft each Boolean, and none of a face
/// told here is read as another surface or trimmed again.
pub(super) fn faces(
    ops: Operands<'_>,
    m: &Imprint,
    (ff, cls): (&FaceFace, &Classes),
    kept: &BTreeMap<FaceId, Kept>,
    absorbed: &Absorbed,
) -> BTreeSet<FaceId> {
    let was = [Side::A, Side::B].map(|side| {
        let body = ops.of(side);
        Pieces::of(body.faces().map(|f| (f.id(), f.record())), |s| {
            let r = body.shell(s)?.region();
            r.is_solid().then(|| r.id())
        })
    });
    let now = Pieces::of(m.draft.faces().map(|f| (f.id(), f.record())), |s| {
        let r = m.draft.shell(s)?.region()?;
        r.is_solid().then(|| r.id())
    });
    let survivors: BTreeSet<FaceId> = absorbed.values().map(|&(s, ..)| s).collect();
    let met = met(ops, ff, cls);
    let points: BTreeSet<_> = m.points.iter().copied().collect();
    let touched = |rec: &FaceRecord| {
        (rec.loops.iter().flat_map(|l| &l.uses))
            .filter_map(|u| m.draft.edge(u.edge))
            .any(|e| e.geometry().ends.iter().any(|v| points.contains(v)))
    };
    // the operand all of `on` are of, and each one's face there
    let whole = |on: &BTreeSet<FaceId>| {
        let side = kept.get(on.first()?)?.side;
        let mut of = BTreeSet::new();
        for f in on {
            let k = kept.get(f).filter(|k| k.side == side)?;
            let (a, b) = (ops.of(side).face(k.of)?, m.draft.face(*f)?);
            let alone = !survivors.contains(f) && of.insert(k.of);
            if !alone
                || met.contains(&(side, k.of))
                || touched(b.record())
                || !same_loops(side, a.record(), b.record())
            {
                return None;
            }
        }
        let [a, b] = &was;
        let had = if side == Side::A { a } else { b };
        // a piece's key is its lowest face, so the same faces have the same key
        (had.0.get(of.first()?) == Some(&of)).then_some(())
    };
    (now.0.into_values())
        .filter(|on| whole(on).is_some())
        .flatten()
        .collect()
}
