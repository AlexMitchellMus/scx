// Written for solidcorex. Apache-2.0.
//! The rounds of one corner deleted together with the face between them (row `PF10639`), after the
//! pin's `heal_features`, which closes a whole inside corner by its walls' planes: a pocket's
//! upright round, its two floor rounds and their ball.
//!
//! Going round the gap, a wall and an end take turns: each round (an *arm*) lies between two walls
//! and stops on an end face. The walls meet again at one point `T`, and from it the edge of the
//! two walls runs along each arm to the point where it leaves the part through the end. There the
//! end's two junctions become one, on both its spokes. So nothing is chosen but `T`: the crossing
//! nearest the gap, on every wall.
//!
//! The shape is decided from the topology alone ([`order`]). Whatever then doesn't close is left to
//! the closures asked after this one.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::vector3d::Point3;
use scx_ssi::analytic::Contact;

use super::{Bound, Candidate, Cut, NewEdge, Run, arc, bound_use, extend, gap_edge, nth, pay};
use crate::error::{LocalDefect, LocalError};
use crate::places::Placed;
use crate::replace::{NewCurve, Work, absent};

/// The deleted face across the gap edge of `b`, where there is just one.
fn across(body: &Brep, gone: &BTreeSet<FaceId>, b: &Bound) -> Result<Option<FaceId>, LocalError> {
    let e = bound_use(body, b)?.edge;
    let e = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let mut on = e.fins().map(|f| f.face).filter(|f| gone.contains(f));
    Ok(on.next().filter(|_| on.next().is_none()))
}

/// The runs of the one cycle turned so that a wall comes first, an end after it and so on, where
/// they are three or more arms round a corner: every end is met by one deleted face alone, which
/// is the first or the last the walls beside it meet, and no two ends by the same.
pub(super) fn order(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    mut runs: Vec<Run>,
) -> Result<Option<Vec<Run>>, LocalError> {
    let k = runs.len();
    if k < 6 || !k.is_multiple_of(2) {
        return Ok(None);
    }
    pay(work, faces.len())?;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    // Of each run, the deleted faces its first and its last bound are on, and whether that is all.
    let mut met = Vec::with_capacity(k);
    for r in &runs {
        let (mut first, mut last, mut one) = (None, None, true);
        for b in &r.bounds {
            pay(work, 1)?;
            let Some(g) = across(work.body, &gone, b)? else {
                return Ok(None);
            };
            one &= *first.get_or_insert(g) == g;
            last = Some(g);
        }
        met.push((first, last, one));
    }
    for start in 0..2 {
        let mut arms = BTreeSet::new();
        let mut fits = true;
        for i in (0..k).step_by(2) {
            let (_, before, alone) = *nth(&met, (start + i) % k)?;
            let (arm, _, one) = *nth(&met, (start + i + 1) % k)?;
            let (after, ..) = *nth(&met, (start + i + 2) % k)?;
            fits &= !alone && one && before == arm && after == arm && arms.insert(arm);
        }
        if fits {
            runs.rotate_left(start);
            return Ok(Some(runs));
        }
    }
    Ok(None)
}

/// The closure of `runs`, in [`order`], on their `spokes`, one for each junction; `None` where the
/// walls and the ends don't meet so.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    corners: &[Point3; 8],
    prior: &dyn Placed,
) -> Result<Option<Candidate>, LocalError> {
    let k = runs.len();
    let tol = work.tol;
    // Where each arm's edge leaves through its end.
    let (mut survivor, mut places) = (BTreeMap::new(), BTreeMap::new());
    let mut outs = Vec::with_capacity(k / 2);
    for i in (0..k).step_by(2) {
        let (wall, end) = (nth(runs, i)?, nth(runs, i + 1)?);
        let next = nth(runs, (i + 2) % k)?;
        let at = work
            .body
            .vertex(wall.junction)
            .ok_or(LocalDefect::Boundary)?;
        let on = work.surface_of(next.face)?.clone();
        let Some(p) = work.hit(&nth(spokes, i)?.1, &on, at.point(), corners)? else {
            return Ok(None);
        };
        for r in [wall, end, next] {
            let s = work.surface_of(r.face)?.clone();
            if work.foot(&s, p)?.1 > tol {
                return Ok(None);
            }
        }
        if work.foot_on(&nth(spokes, i + 1)?.1, p)?.foot().distance > tol {
            return Ok(None);
        }
        survivor.insert(wall.junction, wall.junction);
        survivor.insert(end.junction, wall.junction);
        places.insert(wall.junction, p);
        outs.push(p);
    }
    // The section of each arm's two walls that passes its way out.
    let mut through: Vec<Vec<Curve>> = Vec::with_capacity(k / 2);
    for (i, p) in (0..k).step_by(2).zip(&outs) {
        let (wall, next) = (nth(runs, i)?, nth(runs, (i + 2) % k)?);
        let NewCurve::Pieces(pieces, _) =
            work.section(gap_edge(work.body, wall)?, wall.face, next.face, corners)?
        else {
            return Ok(None);
        };
        let mut on = Vec::new();
        for pc in pieces {
            if pc.contact != Contact::Tangent && work.foot_on(&pc.curve, *p)?.foot().distance <= tol
            {
                on.push(pc.curve);
            }
        }
        through.push(on);
    }
    // A vertex of the gap inside a wall's run: nothing else stands on it, and it becomes `T`.
    let first = nth(runs, 0)?;
    let keep = nth(&first.bounds, 0)?.to;
    let near = work.body.vertex(keep).ok_or(LocalDefect::Boundary)?.point();
    let third = work.surface_of(nth(runs, 4)?.face)?.clone();
    let mut t: Option<Point3> = None;
    for c in nth(&through, 0)?.clone() {
        let Some(p) = work.hit(&c, &third, near, corners)? else {
            continue;
        };
        match t {
            Some(old) if (p.distance(near) - old.distance(near)).abs() <= tol => {
                if p.distance(old) > tol {
                    return Ok(None);
                }
            }
            Some(old) if old.distance(near) < p.distance(near) => {}
            _ => t = Some(p),
        }
    }
    let Some(t) = t else {
        return Ok(None);
    };
    for i in (0..k).step_by(2) {
        let s = work.surface_of(nth(runs, i)?.face)?.clone();
        if work.foot(&s, t)?.1 > tol {
            return Ok(None);
        }
    }
    let mut edges = Vec::with_capacity(k / 2);
    for (n, p) in outs.iter().enumerate() {
        let i = 2 * n;
        if p.distance(t) <= tol {
            return Ok(None);
        }
        let mid = Point3::new(0.5 * (p.x + t.x), 0.5 * (p.y + t.y), 0.5 * (p.z + t.z));
        let mut found = None;
        for c in nth(&through, n)? {
            if work.foot_on(c, t)?.foot().distance > tol {
                continue;
            }
            if let Some(a) = arc(work, c, *p, t, mid)? {
                if found.is_some() {
                    return Ok(None);
                }
                found = Some(a);
            }
        }
        let Some((curve, ivl)) = found else {
            return Ok(None);
        };
        let wall = nth(runs, i)?;
        edges.push(NewEdge {
            curve,
            cuts: vec![Cut {
                ivl,
                ends: [wall.junction, keep],
                at: [0, wall.bounds.len().saturating_sub(1)],
            }],
            runs: [(i + 2) % k, i],
        });
    }
    let moved: BTreeMap<VertexId, Point3> = survivor
        .iter()
        .filter_map(|(j, s)| Some((*j, *places.get(s)?)))
        .collect();
    let Some(spokes) = extend(work, spokes, &moved, prior)? else {
        return Ok(None);
    };
    places.insert(keep, t);
    Ok(Some(Candidate {
        survivor,
        places,
        spokes,
        edges,
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Brep, Document, FaceId};
    use scx_mass::{RelAccuracy, volume};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Surface;

    use crate::delete::DeleteUnsupported;
    use crate::delete::slide::tests::{Step, with_errors};
    use crate::error::{LocalDefect, LocalError};

    /// A block 10 wide, the three edges at one corner or at two opposite ones cut off by planes
    /// at 45 degrees, 2 from the edge along each side; and those faces.
    fn cut(corners: usize) -> (Brep, Vec<FaceId>) {
        let (doc, mut cx) = (Document::default(), PlainCx::new());
        let size = |x: f64| [Length::from_mm(x); 3];
        let made = scx_make::block(&Frame::WORLD, size(10.0), &mut cx.cx(&doc));
        let mut b = made.unwrap().body;
        for (at, to) in [(0.0, 1.0), (10.0, -1.0)].into_iter().take(corners) {
            for axis in 0..3 {
                // The way into the block across the edge along `axis`.
                let mut n = [to; 3];
                n[axis] = 0.0;
                let n = Vec3::new(n[0], n[1], n[2]);
                let along = Vec3::new(
                    f64::from(u8::from(axis == 0)),
                    f64::from(u8::from(axis == 1)),
                    f64::from(u8::from(axis == 2)),
                );
                // A block 40 wide whose top is the plane, the edge under its middle.
                let y = n.cross(along).normalized().unwrap().as_vec();
                let on = Point3::new(at, at, at) + n;
                let up = n.normalized().unwrap().as_vec();
                let from = on - up * 40.0 - along * 20.0 - y * 20.0;
                let tool = scx_make::block(
                    &Frame::new(from, up, along).unwrap(),
                    size(40.0),
                    &mut cx.cx(&doc),
                );
                let op = BooleanOp::Subtract;
                b = boolean(&b, &tool.unwrap().body, op, &mut cx.cx(&doc))
                    .unwrap()
                    .body;
            }
        }
        let slanted = |f: &scx_brep::Face<'_>| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = p.frame().z().as_vec();
            [n.x, n.y, n.z].iter().all(|c| c.abs() < 0.9)
        };
        let gone: Vec<FaceId> = b.faces().filter(slanted).map(scx_brep::Face::id).collect();
        assert_eq!(gone.len(), 3 * corners);
        (b, gone)
    }

    type Ran = (Result<Brep, LocalError>, u64);

    fn run(body: &Brep, gone: &[FaceId], limit: u64, errors: Vec<(Step, LocalError)>) -> Ran {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop, mut budget) = (Scratch::new(), Stop::new(), Budget::new(limit));
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = with_errors(&stop, errors, || {
            cx.metered(&mut budget, |cx| crate::delete_faces(body, gone, cx))
        });
        (out.map(|d| d.body), budget.used())
    }

    /// The block as it was before its corners were cut, on so many `edges`.
    fn is_whole(b: &Brep, edges: usize) {
        let rel = RelAccuracy::new(1e-11).unwrap();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let v = volume(b, rel, &mut scratch, &mut Budget::unlimited(), &stop);
        let v = v.unwrap().value;
        assert!((v - 1000.0).abs() < 1e-7, "{v}");
        assert_eq!((b.faces().len(), b.edges().len()), (6, edges));
    }

    /// The block comes back whole from one corner and from two, each at the same cost; every
    /// shorter grant is spent, and a stop is heard as late as in the second corner.
    #[test]
    fn corners_cost_alike_and_stop_anywhere() {
        let mut used = Vec::new();
        for corners in [1, 2] {
            let (body, gone) = cut(corners);
            let (made, full) = run(&body, &gone, u64::MAX, vec![]);
            is_whole(&made.unwrap(), 12);
            assert!(run(&body, &gone, full, vec![]).0.is_ok());
            for limit in 0..full {
                let e = run(&body, &gone, limit, vec![]).0.unwrap_err();
                assert!(e.spent(), "{corners}, {limit} of {full}: {e:?}");
            }
            used.push(full);
        }
        assert_eq!(used[1], 2 * used[0]);
    }

    /// A search that comes to nothing leaves the gap to the closures after it, which take this one,
    /// its neighbours all planes; a defect in it, and a stop, are the answer.
    #[test]
    fn only_a_decline_is_passed_on() {
        let (body, gone) = cut(1);
        let refusal: LocalError = DeleteUnsupported::NeighbourCount {
            faces: gone.clone(),
            count: 6,
        }
        .into();
        let past = run(&body, &gone, u64::MAX, vec![(Step::Closure, refusal)]).0;
        // They leave each of the corner's edges in three.
        is_whole(&past.unwrap(), 18);
        for e in [LocalError::from(LocalDefect::Boundary), LocalError::Stopped] {
            let out = run(&body, &gone, u64::MAX, vec![(Step::Closure, e.clone())]).0;
            assert_eq!(out.unwrap_err(), e);
        }
    }
}
