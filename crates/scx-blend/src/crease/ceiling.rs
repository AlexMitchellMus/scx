// Written for solidcorex. Apache-2.0.

//! Row `PF11822`: an end whose opening widens before the wall beside the edge ends.
//!
//! A hole open at a block's side has its mouth countersunk, and a plate lies on the block. The
//! hole's upright edges end on the countersink, below the plate. A blend no wider than the mouth
//! ends there whole. A wider one passes beside the mouth: its rail runs on up the block's side as
//! far as that side goes, to the plate's underside. The end face carried on (the countersink's
//! cone, a chamfered mouth's plane) meets that rail only farther up, inside the plate, so a
//! region ended on it alone cuts a notch in the plate.
//!
//! **What ends the blend there.** The face the rail leaves its support through: past it the wall
//! that is blended is no more. [`over_end`] finds it on the support's own boundary, followed from
//! the edge's end to the first side that reaches the rail. The region is kept before that face's
//! plane as well as before the end face carried on, so what lies past it stays as it was, and the
//! blend below is the one the part has with nothing on it.
//!
//! It does so only where that face looks back at the end, across a concave side of the support
//! (the plate's underside, the plate standing out past the wall), and where the edge does not run
//! up against a wall at its end (a window's edge under its filled corner). A face that looks away
//! ends nothing: material past its plane may well be the blend's to take.
//!
//! **Not taken**: a turned round, a side that is no plane, and a wall that goes on beside the
//! opening past the plate (flush with it), where no face ends the rail.
//!
//! [`past_support`] asks the same of an edge between supports of any kind, for a blend written
//! as a solid of its own ([`crate::cone_wall`]).
//!
//! The pin's `end_under_a_ceiling` reads the first of the two, and cuts its sheet on that plane
//! alone. Both are kept here: where the opening narrows again before the plate, the end face
//! still ends the blend.

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Check, Continued, Cut, FillWall, Round, at_end, end_hull};
use crate::flat::Flats;
use crate::outline::DIR_TOL;
use crate::own_plane::{OwnPlane, of_net};
use crate::plan::{Character, character};
use crate::{Bend, InsertError, PlanError, RollWhy};

/// The planes that end the straight round `r` past its end `v`, besides its cut there: one, or
/// none where the cut ends the region first or no plane does (module docs). Refused where the two
/// supports end on different planes.
#[allow(clippy::too_many_arguments)] // the end, and what reads it
pub(super) fn over_end(
    body: &Brep,
    r: &Round,
    v: VertexId,
    cut: &Cut,
    flats: &mut Flats,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Check<Option<FillWall>>, InsertError> {
    let Some(at) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(Ok(None));
    };
    if r.turned.is_some() || cut.touches {
        return Ok(Ok(None));
    }
    let (d, feet, _) = at_end(r, v);
    let hull = end_hull(r, v).map_or([Vec3::new(0.0, 0.0, 0.0), feet[0], feet[1], feet[1]], |h| {
        h.1
    });
    let mut found: Option<(Vec3, f64, FaceId)> = None;
    for (face, foot) in r.faces.into_iter().zip(feet) {
        let Some(side) = side_reached(body, (face, r.edge, v), (at, d), foot.length(), budget, cx)?
        else {
            continue;
        };
        let Some(p) = flats.plane(body, side, r.chain, budget, cx)? else {
            continue;
        };
        let Some(n) = crate::runout::outward_of(body, side, &p) else {
            continue;
        };
        // away from the end, and how far past it along the edge
        let up = if n.dot(d) > 0.0 { -n } else { n };
        let rise = -up.dot(d);
        if rise <= DIR_TOL {
            continue;
        }
        let high = (p.frame().origin() - at).dot(up);
        if high / rise <= tol {
            continue;
        }
        // it looks away
        if up.dot(n) > 0.0 {
            continue;
        }
        // the cut ends every line of the region before the plane
        let steep = -cut.normal.dot(d);
        let ended = steep < 0.0
            && hull.iter().all(|h| {
                let t = (cut.at - (at + *h)).dot(cut.normal) / steep;
                let q = at + *h - d * t;
                (q - at).dot(up) <= high + tol
            });
        if ended {
            continue;
        }
        match found {
            Some((o, h, _)) if (o - up).length() > DIR_TOL || (h - high).abs() > tol => {
                return Ok(Err(RollWhy::Cap { vertex: v }));
            }
            Some(_) => {}
            None => found = Some((up, high, side)),
        }
    }
    Ok(Ok(found.map(|(up, high, face)| FillWall {
        wall: Continued::Plane {
            at: at + up * high,
            normal: up,
        },
        face,
        within: None,
    })))
}

/// The most pieces [`straight`] encloses a curve in.
const PIECES: usize = 256;

/// Whether `curve` over `over` is proved to stay within `tol` of the line through `at` along the
/// unit `d`, its chord: a line, a net whose stored poles all do, with positive weights
/// ([`Curve::line_within_paid`]), else a curve whose enclosures over halvings of the range do. A
/// curve not told in [`PIECES`] of them is not proved. The same in both modes.
///
/// perf: one step a pole; past that a step a pole for each piece, and a bent curve is told at the
/// first middle that stands off.
///
/// # Errors
///
/// A spent budget or a stop.
fn straight(
    curve: &Curve,
    over: Extent1d,
    (at, d): (Point3, Vec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    budget.charge(1)?;
    stop.check()?;
    if matches!(curve, Curve::Line(_)) {
        return Ok(true);
    }
    let (poles, within) = match curve {
        // a pole says nothing of the end pieces run on past the knots
        Curve::Nurbs(n) => (
            n.points().len(),
            n.domain().min() <= over.min() && over.max() <= n.domain().max(),
        ),
        _ => (1, false),
    };
    if within {
        let paid = || -> Result<(), InsertError> {
            budget.charge(1)?;
            Ok(stop.check()?)
        };
        if curve.line_within_paid(over, tol, paid)?.is_some() {
            return Ok(true);
        }
    }
    let step = u64::try_from(poles).unwrap_or(u64::MAX);
    // the direction's own rounding
    let most = tol * (1.0 - 8.0 * f64::EPSILON);
    let [dx, dy, dz] = [d.x, d.y, d.z].map(Ivl::from);
    let off = |p: Point3<Ivl>| {
        let (x, y, z) = (p.x - at.x.into(), p.y - at.y.into(), p.z - at.z.into());
        norm3_upper([y * dz - z * dy, z * dx - x * dz, x * dy - y * dx].map(Ivl::mag))
    };
    let mut left = vec![(over.min(), over.max())];
    for _ in 0..PIECES {
        let Some((a, b)) = left.pop() else {
            return Ok(true);
        };
        budget.charge(step)?;
        stop.check()?;
        if off(curve.enclose_over(a, b)) <= most {
            continue;
        }
        let m = f64::midpoint(a, b);
        if !(a < m && m < b) || (curve.point(m) - at).cross(d).length() > tol {
            return Ok(false);
        }
        left.extend([(m, b), (a, m)]);
    }
    Ok(left.is_empty())
}

/// The plane of the face the rails leave their supports through past the end `v` of the straight
/// edge `edge`, as [`over_end`] finds it: a point and the unit normal that looks back at the
/// edge. `faces` are the edge's two supports, each with its foot at `v`. `Ok(None)` where no plane
/// does, `Err` where the two supports end on different ones.
///
/// A net is read as the plane its own corners span where the whole face is proved on it
/// ([`crate::own_plane`]), whether or not geometry is promoted: only the place of the cut is
/// taken from it. An edge not proved straight has none ([`straight`]).
///
/// # Errors
///
/// A spent budget or a stop.
#[allow(clippy::type_complexity)] // a refusal inside the call's own errors
pub(crate) fn past_support(
    body: &Brep,
    edge: EdgeId,
    v: VertexId,
    faces: [(FaceId, Point3); 2],
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Result<Option<(Point3, Vec3)>, ()>, InsertError> {
    let (Some(e), Some(at)) = (body.edge(edge), body.vertex(v).map(scx_brep::Vertex::point)) else {
        return Ok(Ok(None));
    };
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Ok(Ok(None));
    };
    let [a, b] = [e.start(), e.end()].map(scx_brep::Vertex::point);
    let other = if e.start().id() == v { b } else { a };
    // from the end into the edge
    let Some(d) = (other - at).normalized() else {
        return Ok(Ok(None));
    };
    let off = |q: Point3| {
        let w = q - at;
        (w - *d * w.dot(*d)).length()
    };
    if !straight(curve, *interval, (at, *d), tol, budget, cx.stop)? {
        return Ok(Ok(None));
    }
    let mut found: Option<(Point3, Vec3)> = None;
    for (face, foot) in faces {
        let Some(side) = side_reached(body, (face, edge, v), (at, *d), off(foot), budget, cx)?
        else {
            continue;
        };
        let Some((on, n)) = plane_of(body, side, *d, tol) else {
            continue;
        };
        let up = if n.dot(*d) < 0.0 { -n } else { n };
        let rise = up.dot(*d);
        let high = (on - at).dot(up);
        if rise <= DIR_TOL || -high / rise <= tol {
            continue;
        }
        match found {
            Some((o, m)) if (m - up).length() > DIR_TOL || (on - o).dot(up).abs() > tol => {
                return Ok(Err(()));
            }
            Some(_) => {}
            None => found = Some((at + up * high, up)),
        }
    }
    Ok(Ok(found))
}

/// A point and the unit normal of the plane `face` lies on: its own, or a net's corners' where
/// the whole net is proved on it and it is not square to `toward`.
fn plane_of(body: &Brep, face: FaceId, toward: Vec3, tol: f64) -> Option<(Point3, Vec3)> {
    let f = body.face(face)?;
    if let Surface::Plane(p) = f.surface() {
        return Some((p.frame().origin(), p.frame().z().into()));
    }
    let on = f.uses().next()?.start().point();
    match of_net(body, face, on, None, toward, tol)? {
        OwnPlane::On { at, normal } => Some((at, normal)),
        _ => None,
    }
}

/// The face across the first edge of `face`'s boundary, followed from the end `v` of the blended
/// edge, that comes `width` away from that edge's line (through `at` along `d`). `None` where the
/// edge next to the blended one does so (the rail ends on the end face) or is concave (the blended
/// edge runs up against a wall), and where the edge reached is not concave: a face across a concave
/// one looks back at the end.
fn side_reached(
    body: &Brep,
    (face, edge, v): (FaceId, EdgeId, VertexId),
    (at, d): (Point3, Vec3),
    width: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<FaceId>, InsertError> {
    let Some(first) = body
        .face(face)
        .and_then(|f| f.uses().find(|u| u.record().edge == edge))
    else {
        return Ok(None);
    };
    let onward = first.end().id() == v;
    let mut u = first;
    for k in 0.. {
        budget.charge(1)?;
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        u = if onward { u.next() } else { u.prev() };
        let id = u.record().edge;
        let far = if onward { u.end() } else { u.start() };
        if id == edge {
            return Ok(None);
        }
        let concave = |budget: &mut Budget| match character(body, id, width, budget, cx.stop) {
            Ok(c) => Ok(matches!(c, Character::Sharp(Bend::Concave))),
            Err(PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
            Err(PlanError::Stopped) => Err(InsertError::Stopped),
            Err(_) => Ok(false),
        };
        if k == 0 && concave(budget)? {
            return Ok(None);
        }
        let w = far.point() - at;
        if (w - d * w.dot(d)).length() < width {
            continue;
        }
        if k == 0 || !concave(budget)? {
            return Ok(None);
        }
        let across = body
            .edge(id)
            .and_then(|e| e.fins().map(|x| x.face).find(|x| *x != face));
        return Ok(across);
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Proofs, Scratch, Settings};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};
    use scx_testkit::bodies::made;

    use super::*;

    /// How far along the edge the wave below stands on its chord, besides both ends.
    const STILL: [f64; 5] = [0.1, 0.3, 0.5, 0.7, 0.9];

    /// The controls of degree 7 of a wave as high as `high` between its zeros at both ends and at
    /// [`STILL`].
    fn wave(high: f64) -> Vec<f64> {
        let choose = |n: usize, k: usize| {
            (0..k).fold(1.0, |c, i| {
                c * f64::from(u32::try_from(n - i).unwrap())
                    / f64::from(u32::try_from(i + 1).unwrap())
            })
        };
        let mut c = vec![1.0];
        for zero in STILL.into_iter().chain([0.0, 1.0]) {
            let n = c.len() - 1;
            let by = [-zero, 1.0 - zero];
            c = (0..=n + 1)
                .map(|k| {
                    let low = if k <= n {
                        c[k] * by[0] * choose(n, k)
                    } else {
                        0.0
                    };
                    let up = if k > 0 {
                        c[k - 1] * by[1] * choose(n, k - 1)
                    } else {
                        0.0
                    };
                    (low + up) / choose(n + 1, k)
                })
                .collect();
        }
        let at = |t: f64| t * (1.0 - t) * STILL.iter().map(|z| t - z).product::<f64>();
        let most = (0..=1000)
            .map(|i| at(f64::from(i) / 1000.0).abs())
            .fold(0.0, f64::max);
        c.iter().map(|x| x * high / most).collect()
    }

    /// A block 12 x 16 x 6 under a plate that stands 3 out past its side x = 0, a slot cut through
    /// both, its mouth sloped below the plate. The slot's side at y = 10 waves by `high` up to the
    /// mouth, at z = 5.5. With it the edge of that side at x = 0, its upper end, and the side at
    /// x = 0 and the slot's.
    fn waved(high: f64, cx: &mut Cx<'_>) -> (Brep, EdgeId, VertexId, [FaceId; 2]) {
        let mm = Length::from_mm;
        let corner = |x: f64, z: f64| Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let low = made::block(&corner(0.0, 0.0), [12.0, 16.0, 6.0].map(mm), cx.doc)
            .unwrap()
            .body;
        let top = made::block(&corner(-3.0, 6.0), [15.0, 16.0, 3.0].map(mm), cx.doc)
            .unwrap()
            .body;
        let body = boolean(&low, &top, BooleanOp::Union, cx).unwrap().body;
        let p = Point2::new;
        let side: Vec<Point2> = wave(high)
            .iter()
            .zip(0_u8..)
            .map(|(y, k)| p(10.0 + y, 5.5 * f64::from(k) / 7.0))
            .collect();
        let ring = [
            p(10.0, 5.5),
            p(10.5, 6.0),
            p(10.5, 10.0),
            p(6.0, 10.0),
            p(6.0, -1.0),
            p(10.0, -1.0),
            p(10.0, 0.0),
        ];
        let mut outline = vec![Segment::bezier(&side).unwrap()];
        outline.extend(ring.windows(2).map(|w| Segment::line(w[0], w[1])));
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let across = Frame::new(Point3::new(-9.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let slot = scx_make::extrude(&region, &across, scx_make::Span::new(mm(0.0), mm(13.0)), cx);
        let body = boolean(&body, &slot.unwrap().body, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let near = |v: Point3, w: [f64; 3]| (v - Point3::new(w[0], w[1], w[2])).length() < 1e-6;
        let edge = body
            .edges()
            .find(|e| {
                let ends = [e.start().point(), e.end().point()];
                ends.iter().any(|q| near(*q, [0.0, 10.0, 0.0]))
                    && ends.iter().any(|q| near(*q, [0.0, 10.0, 5.5]))
            })
            .unwrap();
        let v = [edge.start(), edge.end()]
            .into_iter()
            .find(|v| v.point().z > 5.0)
            .unwrap()
            .id();
        let mut faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        faces.sort_by_key(|f| !matches!(body.face(*f).unwrap().surface(), Surface::Plane(_)));
        let (edge, faces) = (edge.id(), <[FaceId; 2]>::try_from(faces).unwrap());
        (body, edge, v, faces)
    }

    fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// An edge that waves between five places on its chord is no straight one, in either mode; the
    /// same edge with no wave ends at the plate's underside.
    #[test]
    fn a_wave_through_five_places_of_its_chord_is_not_straight() {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (high, ends) in [(0.0, true), (0.05, false)] {
                within(proofs, |cx| {
                    let (body, edge, v, [side, wall]) = waved(high, cx);
                    let EdgeShape::Curve { curve, interval } = body.edge(edge).unwrap().shape()
                    else {
                        panic!("no curve");
                    };
                    let y = |k: f64| curve.point(interval.evaluate(k)).y - 10.0;
                    assert!(matches!(curve, Curve::Nurbs(_)));
                    assert!(STILL.iter().all(|k| y(*k).abs() < 1e-9), "{high}");
                    assert_eq!(y(0.03).abs() > 1e-3, high > 0.0);
                    let feet = [
                        (side, Point3::new(0.0, 11.2, 5.5)),
                        (wall, Point3::new(1.2, 10.0, 5.5)),
                    ];
                    let mut budget = Budget::unlimited();
                    let got = past_support(&body, edge, v, feet, 1e-5, &mut budget, cx);
                    let got = got.unwrap().unwrap();
                    assert_eq!(got.is_some(), ends, "{proofs:?} {high}: {got:?}");
                    if let Some((at, back)) = got {
                        assert!((at.z - 6.0).abs() < 1e-9 && (back + Vec3::Z).length() < 1e-9);
                    }
                });
            }
        }
    }

    /// A wave lower than the tolerance whose controls stand off by more is told by its enclosures;
    /// the reading is paid for and stops when told.
    #[test]
    fn a_wave_within_the_tolerance_is_straight_and_the_reading_is_paid() {
        let curve = |high: f64| {
            let y = wave(high);
            let points: Vec<[f64; 3]> = y
                .iter()
                .zip(0_u8..)
                .map(|(y, k)| [0.0, *y, f64::from(k)])
                .collect();
            let knots = [[0.0; 8], [1.0; 8]].concat();
            let knots = scx_nurbs::KnotVector::new(7, knots).unwrap();
            Curve::Nurbs(
                scx_nurbs::NurbsCurve::new(knots, points, None)
                    .unwrap()
                    .into(),
            )
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let line = (Point3::ORIGIN, Vec3::Z);
        let read = |c: &Curve, budget: &mut Budget, stop: &Stop| {
            straight(c, over, line, 1e-5, budget, stop)
        };
        let (low, stop) = (curve(8e-6), Stop::new());
        assert!(low.line_within(over, 1e-5).is_none());
        assert!(read(&low, &mut Budget::unlimited(), &stop).unwrap());
        assert!(!read(&curve(1.2e-5), &mut Budget::unlimited(), &stop).unwrap());
        let few = read(&low, &mut Budget::new(12), &stop);
        assert!(matches!(few, Err(InsertError::Exhausted(_))), "{few:?}");
        stop.set();
        let halted = read(&low, &mut Budget::unlimited(), &stop);
        assert!(matches!(halted, Err(InsertError::Stopped)), "{halted:?}");
    }
}
