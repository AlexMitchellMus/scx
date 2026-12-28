// Written for solidcorex. Apache-2.0.
//! A blend that reaches past the end of the blend beside it (row `PF9585`).
//!
//! Two walls of a notch meet at its inside corner, on an upright edge that is hollow, and the top
//! edge of one of them is blended already. That first blend ends on the second wall, in an edge
//! that is hollow too and runs from the top down to the upright. A blend of the second wall's
//! top edge ends on the first one. While it is the shallower of the two along the upright, its line
//! on the wall crosses the first blend's end, and one face cuts it. Once it is the deeper one, that
//! line runs on over the upright: below the first blend's end it is the first wall that stands in
//! its way, and both faces cut it in turn, each carried on past its old end as itself, up to the line
//! they share.
//!
//! [`at`] tells the second case from the edges at that end alone, before anything is
//! built: where the line on the wall leaves it, over which edge, and how that edge and the first
//! blend's end stand. The end is then cut by those two faces meeting along their one shared edge, as for a rail
//! that runs past its end face onto the face beyond (row `PF953`), but the edges are hollow, so the
//! two faces grow where there they are cut back. Nothing is asked of the slope of the upright, the
//! sizes, or the kind of the faces. Where the two ends meet in one point the crossing is at the rail's
//! end, and one face cuts the blend.
//!
//! Two ends that look alike are not this one:
//! - The line the two faces share, carried on, comes out through the blend's other support before it is as far in
//!   as the rail there: a shelf on the one support, its plane falling steeply. The wall then stands at both
//!   rails and the first face cuts the middle of the section only ([`rises_between`]).
//! - The wall stands on the blend's other support too, where that line ends: a shelf whose plane falls away from
//!   the blend, so its foot on that support ends at the wall. The first face is no more than the corner between the two.
//! - The rail stays on its face past the blended edge's own end, up to the plane of a flat end face, and leaves
//!   it over a wall that draws back behind that plane. The blend fits, and ends on the plane (Brett, D132;
//!   row `PF6593`).
//! - The first face and the wall are both flat and both written as nets. The chain marches its edges on
//!   nets, and the volume of a thin strip beside such an edge is not read; the routes for flat walls write
//!   lines there, or refuse.
//!
//! Nothing asks whether the first face is a blend either: a wall that turns out and then in again past
//! its corner is the same geometry, and a round of the edge above them stops on both walls.
//!
//! The pin refuses the case (`NoRoom`, `TooLarge`); it builds the same body where the deeper
//! blend is made first.

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::plan::{Bend, Character, character};
use crate::{Leave, PlanError, Run};

/// The end of a convex blend that runs on past the blend beside it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct PastFirst {
    /// The blended edge, and its vertex there.
    pub(crate) edge: EdgeId,
    pub(crate) vertex: VertexId,
    /// The rail that crosses the hollow edge.
    pub(crate) rail: usize,
    /// The blend beside it: the one end face at the vertex.
    pub(crate) first: FaceId,
    /// The wall that rail crosses onto.
    pub(crate) wall: FaceId,
    /// The one edge `first` and `wall` share: the cut goes over from one to the other on its line.
    pub(crate) fold: EdgeId,
}

impl PastFirst {
    /// The faces the two rails end on, in the rails' order: the two that cut the end, meeting along
    /// [`PastFirst::fold`].
    pub(crate) fn onto(&self) -> [FaceId; 2] {
        [0, 1].map(|k| {
            if k == self.rail {
                self.wall
            } else {
                self.first
            }
        })
    }
}

/// The end at `v` of the convex blend `run` of `e`, where `l`, of `ls`, crosses a hollow edge onto a
/// wall, the one end face at `v` meets both blended faces there, the blended wall in a hollow edge too,
/// and the three edges (that one, the edge crossed, and the one between the end face and the wall)
/// meet in one vertex. `None` for any other end, where the crossing is only a near pass
/// ([`Leave::contact`]), and where the blend fits (`tol` the resolution).
///
/// # Errors
///
/// An edge whose bend is not read, a spent budget or a stop.
// perf: PF9585: at an end where a rail leaves over a sharp edge, the edges at two vertices walked,
// one unit each, and two bends read
pub(crate) fn at(
    body: &Brep,
    (run, e): (&Run, EdgeId),
    (ls, l): (&[Leave], &Leave),
    v: VertexId,
    (size, tol): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<PastFirst>, PlanError> {
    let wall = l.onto();
    let supports = run.faces();
    let alone = !ls
        .iter()
        .any(|o| o.end() == l.end() && o.rail() != l.rail());
    if l.smooth() || l.contact().is_some() || supports.contains(&wall) || !alone {
        return Ok(None);
    }
    let (Some(&own), Some(&other)) = (supports.get(l.rail()), supports.get(1 - l.rail().min(1)))
    else {
        return Ok(None);
    };
    let Some((first, side)) = end_between(body, (v, e), (own, other), budget, stop)? else {
        return Ok(None);
    };
    let far = body
        .edge(side)
        .and_then(|x| x.ends().into_iter().find(|&w| w != v));
    let Some(far) = far else {
        return Ok(None);
    };
    if first == wall || !body.edge(l.edge()).is_some_and(|x| x.ends().contains(&far)) {
        return Ok(None);
    }
    let flat = [
        flat_outward(body, first, tol, budget, stop)?,
        flat_outward(body, wall, tol, budget, stop)?,
    ];
    // two flat nets: the chain would march its edges on them, where the routes for flat walls write
    // lines or refuse
    let net = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    if matches!(flat, [Some(_), Some(_)]) && net(first) && net(wall) {
        return Ok(None);
    }
    // one wall in two pieces cuts the blend once
    if let [Some((a, _)), Some((b, _))] = flat
        && a.cross(b).length() * size <= tol * a.length() * b.length()
    {
        return Ok(None);
    }
    // a flat net whose side is not proved does not tell whether the blend fits
    if flat[0].is_some_and(|(n, told)| !told || fits_on_the_plane(body, (e, v), n, l, tol)) {
        return Ok(None);
    }
    let Some(fold) = meet_at(body, far, [first, wall], budget, stop)? else {
        return Ok(None);
    };
    // the wall stands on the other support itself, past the first face
    let round = body
        .edge(fold)
        .and_then(|x| x.ends().into_iter().find(|&w| w != far));
    if let Some(w) = round
        && meet_at(body, w, [wall, other], budget, stop)?.is_some()
    {
        return Ok(None);
    }
    if !rises_between(body, (run, l), (e, v), other, (fold, far), tol) {
        return Ok(None);
    }
    for x in [side, l.edge()] {
        if character(body, x, size, budget, stop)? != Character::Sharp(Bend::Concave) {
            return Ok(None);
        }
    }
    if !only_edge(body, fold, [first, wall], budget, stop)? {
        return Ok(None);
    }
    Ok(Some(PastFirst {
        edge: e,
        vertex: v,
        rail: l.rail(),
        first,
        wall,
        fold,
    }))
}

/// The two faces of `x`; `None` where it has not two uses.
fn faces_of(x: &scx_brep::Edge<'_>) -> Option<[FaceId; 2]> {
    let mut on = x.fins().map(|f| f.face);
    match (on.next(), on.next(), on.next()) {
        (Some(a), Some(b), None) => Some([a, b]),
        _ => None,
    }
}

/// The one face that stands at `v` between the two faces `own` and `other` of `e`, and its edge with `own`.
/// `None` where more than that face stands there.
fn end_between(
    body: &Brep,
    (v, e): (VertexId, EdgeId),
    (own, other): (FaceId, FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, EdgeId)>, PlanError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let mut side: Option<(EdgeId, FaceId)> = None;
    let mut top: Option<(EdgeId, FaceId)> = None;
    for x in vertex.edges() {
        stop.check()?;
        budget.charge(1)?;
        if x.id() == e || matches!(x.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let Some([a, b]) = faces_of(&x) else {
            return Ok(None);
        };
        // a seam of one face stands between no two
        if a == b {
            continue;
        }
        let (slot, to) = match (a, b) {
            (s, f) | (f, s) if s == own && f != other => (&mut side, f),
            (s, f) | (f, s) if s == other && f != own => (&mut top, f),
            _ => return Ok(None),
        };
        if slot.is_some_and(|(y, _)| y != x.id()) {
            return Ok(None);
        }
        *slot = Some((x.id(), to));
    }
    Ok(match (side, top) {
        (Some((side, f)), Some((_, g))) if f == g => Some((f, side)),
        _ => None,
    })
}

/// The edge between the two faces `on` that ends at `v`; `None` for none, or for more than one.
fn meet_at(
    body: &Brep,
    v: VertexId,
    on: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, PlanError> {
    let Some(vertex) = body.vertex(v) else {
        return Ok(None);
    };
    let mut found = None;
    for x in vertex.edges() {
        stop.check()?;
        budget.charge(1)?;
        if faces_of(&x).is_some_and(|[a, b]| on == [a, b] || on == [b, a])
            && found.replace(x.id()).is_some_and(|y| y != x.id())
        {
            return Ok(None);
        }
    }
    Ok(found)
}

/// Whether `fold` is the one edge the two faces share. Where a hole parts the line they meet on, which piece the
/// cut goes over on is not asked.
// perf: PF9585: one unit a use of the first face, read only where all else holds
fn only_edge(
    body: &Brep,
    fold: EdgeId,
    [f, g]: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    for u in face.uses() {
        stop.check()?;
        budget.charge(1)?;
        let x = u.edge();
        if x.id() != fold && x.fins().any(|fin| fin.face == g) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How far along a line that starts at `rate` in from an edge and bends in by `bend` it is `whole` in, by its
/// tangent and curvature: the first place forward, where it still goes in. `None` where it turns
/// back before that.
fn forward(rate: f64, bend: f64, whole: f64) -> Option<f64> {
    let left = rate * rate + 2.0 * bend * whole;
    (rate > 0.0 && whole > 0.0 && left > 0.0).then(|| 2.0 * whole / (rate + left.sqrt()))
}

/// Whether `fold`, the edge of the first face and the wall, carried on past its end `far`, is still under the
/// support `other` by more than `tol` where it is as far in from the edge `e` as the rail there. It
/// then leaves the section between the two rails, so the first face ends the rail on `other` and the wall the one
/// left at `l`. Exact where `fold` is a line and `other` a plane. A curved one is not proved: its tangent and
/// its curvature at `far` predict where it goes, and both must say so; where the curvature turns it back
/// before it is that far in, it does not ([`forward`]).
fn rises_between(
    body: &Brep,
    (run, l): (&Run, &Leave),
    (e, v): (EdgeId, VertexId),
    other: FaceId,
    (fold, far): (EdgeId, VertexId),
    tol: f64,
) -> bool {
    let point = |v: VertexId| body.vertex(v).map(scx_brep::Vertex::point);
    let (Some(p), Some(q), Some(back), Some(face), Some(support), Some(x)) = (
        point(v),
        point(far),
        crate::runout::leaving(body, e, v),
        body.face(other),
        run.blend().supports().get(1 - l.rail().min(1)),
        body.edge(fold),
    ) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = x.shape() else {
        return false;
    };
    let [a, b] = l.t();
    let uv = support.rail().point(0.5 * (a + b));
    let c = support.surface().point(uv);
    let Some(n) = support.surface().normal(uv, [Approach::Above; 2]) else {
        return false;
    };
    // out of the solid
    let n = if face.shell(FaceSide::Front).region().is_solid() {
        -Vec3::from(n)
    } else {
        Vec3::from(n)
    };
    // in from the edge, square to it
    let inward = (c - p) - back * (c - p).dot(back);
    let (t, side, way) = if x.start().id() == far {
        (interval.min(), Approach::Above, -1.0)
    } else {
        (interval.max(), Approach::Below, 1.0)
    };
    let [d1, d2] = curve.jet::<2>(t, side).d;
    let speed = d1.length();
    let on = d1 * (way / speed);
    let bend = (d2 - on * d2.dot(on)) * (1.0 / (speed * speed));
    let (rate, whole) = (on.dot(inward), (c - q).dot(inward));
    let (Some(s), Some(r)) = (
        forward(rate, 0.0, whole),
        forward(rate, bend.dot(inward), whole),
    ) else {
        return false;
    };
    let under = |at: Vec3| (at - (c - q)).dot(n) < -tol;
    under(on * s) && under(on * r + bend * (0.5 * r * r))
}

/// The normal of face `f` where it is flat, a net proved within `tol` of a plane too, away from the solid
/// where the second is `true` ([`crate::flat::flat_normal`]).
fn flat_outward(
    body: &Brep,
    f: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Vec3, bool)>, PlanError> {
    let (Some(acc), Some(face)) = (Accuracy::new(Length::from_mm(tol)), body.face(f)) else {
        return Ok(None);
    };
    let solid = face.shell(FaceSide::Front).region().is_solid();
    let flat = crate::flat::flat_normal(body, f, acc, budget, stop)?;
    Ok(flat.map(|(n, told)| (if solid { -n } else { n }, told)))
}

/// Whether the rail left at `l` is on its face as far as the section at `v`, the end of `e`, and as far as
/// the plane of the flat end face whose outward normal is `n`, `tol` allowed: the blend fits there and ends on that plane,
/// whatever stands behind it (Brett, D132; rows `PF6593` and `PF7818`, `past_end` in
/// [`crate::insert`] and `ends_on_wall` in [`crate::crease`]).
fn fits_on_the_plane(
    body: &Brep,
    (e, v): (EdgeId, VertexId),
    n: Vec3,
    l: &Leave,
    tol: f64,
) -> bool {
    let (Some(p), Some(back)) = (
        body.vertex(v).map(scx_brep::Vertex::point),
        crate::runout::leaving(body, e, v),
    ) else {
        return false;
    };
    let past = l.point() - p;
    past.dot(back) <= tol && past.dot(n) <= tol
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    const TOL: f64 = 5e-6;

    /// A plate 3 thick, its outline a regular polygon of `n` sides; `cut` takes a slot out of the middle of
    /// the top edge of that side, 1 deep, so the side and the top share two edges.
    fn plate(n: u32, cut: Option<u32>) -> Brep {
        let doc = Document::default();
        let mm = Length::from_mm;
        let at = |i: f64| {
            let t = core::f64::consts::TAU * i / f64::from(n);
            [
                100.0 * scx_num::fmath::cos(t),
                100.0 * scx_num::fmath::sin(t),
            ]
        };
        let q = |i: u32| {
            let [x, y] = at(f64::from(i % n));
            Point2::new(x, y)
        };
        let sides = (0..n).map(|i| Segment::line(q(i), q(i + 1))).collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let whole = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(3.0)), &doc)
            .unwrap()
            .body;
        let Some(i) = cut else {
            return whole;
        };
        let [x, y] = at(f64::from(i) + 0.5);
        let c = Point3::new(x, y, 2.0);
        let out = Vec3::new(x, y, 0.0) * 0.01;
        let along = Vec3::Z.cross(out);
        let frame = Frame::new(c - out * 2.0 - along * 0.2, Vec3::Z, out).unwrap();
        let mut plain = PlainCx::new();
        let tool = scx_make::block(&frame, [4.0, 0.4, 5.0].map(mm), &mut plain.cx(&doc))
            .unwrap()
            .body;
        boolean(&whole, &tool, BooleanOp::Subtract, &mut plain.cx(&doc))
            .unwrap()
            .body
    }

    /// The top of [`plate`], and the edges it shares with side `i`, with that side.
    fn top_and_side(b: &Brep, n: u32, i: u32) -> (FaceId, FaceId, Vec<EdgeId>) {
        let top = b
            .faces()
            .find(|f| f.uses().all(|u| (u.end().point().z - 3.0).abs() < 1e-9))
            .unwrap();
        let t = core::f64::consts::TAU * (f64::from(i) + 0.5) / f64::from(n);
        let out = Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.0);
        let reach = 100.0 * scx_num::fmath::cos(core::f64::consts::PI / f64::from(n));
        let side = b
            .faces()
            .find(|f| {
                f.uses().all(|u| {
                    let p = u.end().point();
                    ((p - Point3::new(0.0, 0.0, 0.0)).dot(out) - reach).abs() < 1e-7
                })
            })
            .unwrap();
        (top.id(), side.id(), b.shared_edges(top.id(), side.id()))
    }

    /// `read`, paid for by `least` units or more, ended by a short grant where it runs out, and by a stop
    /// before anything is paid. What it gives and what it used.
    fn paid<T>(least: u64, read: impl Fn(&mut Budget, &Stop) -> Result<T, PlanError>) -> (T, u64) {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = read(&mut budget, &stop).unwrap();
        let used = budget.used();
        assert!(used >= least, "{used} of {least}");
        for grant in [0, used / 2, used - 1] {
            let mut few = Budget::new(grant);
            let spent = read(&mut few, &stop);
            assert!(matches!(spent, Err(PlanError::Exhausted(_))), "{grant}");
        }
        stop.set();
        let mut free = Budget::unlimited();
        assert!(matches!(read(&mut free, &stop), Err(PlanError::Stopped)));
        assert_eq!(free.used(), 0);
        (got, used)
    }

    /// The fold is the one edge its two faces share, or it is not taken: a second one found late on a
    /// large face, and none on it, are both paid for as the face is walked (t2, 1368U).
    #[test]
    fn a_second_shared_edge_is_found_wherever_it_stands_and_paid_for() {
        let mut most = [0; 2];
        for (k, n) in [48, 192].into_iter().enumerate() {
            let b = plate(n, None);
            let (top, side, on) = top_and_side(&b, n, 5);
            assert_eq!(on.len(), 1);
            let (one, used) = paid(u64::from(n), |budget, stop| {
                only_edge(&b, on[0], [top, side], budget, stop)
            });
            assert!(one);
            assert_eq!(used, u64::from(n));
            for i in [0, n / 4, n / 2, 3 * n / 4] {
                let b = plate(n, Some(i));
                let (top, side, on) = top_and_side(&b, n, i);
                assert_eq!(on.len(), 2);
                for x in on {
                    let (one, used) = paid(1, |budget, stop| {
                        only_edge(&b, x, [top, side], budget, stop)
                    });
                    assert!(!one);
                    most[k] = most[k].max(used);
                }
            }
            assert!(most[k] > u64::from(n) / 2, "none stood late: {most:?}");
        }
        assert!(most[1] <= 5 * most[0], "{most:?}");
    }

    /// Whether a face is flat, a net or not, is read in paid steps, its box's first read too; and the
    /// normal of a net proved flat is on its own side, whichever way its parameters turn (t2, 1368U).
    #[test]
    fn a_large_net_is_told_flat_and_its_side_in_paid_steps() {
        for n in [48, 192] {
            let plain = plate(n, None);
            let nets = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
            let (top, side, _) = top_and_side(&nets, n, 5);
            let is_net = |f| matches!(nets.face(f).unwrap().surface(), Surface::Nurbs(_));
            assert!(is_net(top) && is_net(side));
            // each time of a body made anew, whose boxes are not read yet
            let (flat, _) = paid(u64::from(n), |budget, stop| {
                let cold = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
                flat_outward(&cold, top, TOL, budget, stop)
            });
            let (up, told) = flat.unwrap();
            assert!(told && (up - Vec3::Z).length() < 1e-9, "{up:?} {told}");
            for f in nets.faces().map(scx_brep::Face::id) {
                let read = |b: &Brep| {
                    flat_outward(b, f, TOL, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                        .unwrap()
                };
                let ((a, x), (b, y)) = (read(&nets), read(&plain));
                assert!(x && y && (a - b).length() < 1e-9, "{a:?} {b:?}");
            }
        }
    }

    /// A curved fold is followed forward only: one that turns back before it is far enough in gives no
    /// place, though its tangent does.
    #[test]
    fn a_fold_that_turns_back_first_gives_no_place() {
        // half its length in, bent back by a quarter: r / 2 - r^2 / 8 is never more than 1/2
        assert_eq!(forward(0.5, -0.25, 1.0), None);
        assert_eq!(forward(0.5, 0.0, 1.0), Some(2.0));
        let at = forward(0.5, -0.25, 0.375).unwrap();
        assert!((at - 1.0).abs() < 1e-15, "{at}");
        let at = forward(0.5, 0.25, 1.5).unwrap();
        assert!((at - 2.0).abs() < 1e-15, "{at}");
        assert_eq!(forward(0.0, 0.25, 1.0), None);
        assert_eq!(forward(-0.5, 0.25, 1.0), None);
        assert_eq!(forward(0.5, 0.25, 0.0), None);
    }
}
