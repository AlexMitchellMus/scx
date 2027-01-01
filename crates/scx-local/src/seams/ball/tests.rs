// Written for solidcorex. Apache-2.0.
//! What a ball's seam is laid again from: which edges go and which are rims, and where a pole is
//! to a rim (row `PF7666`).

use super::*;
use crate::extend::{ExtendUnsupported, ball_unbounded};
use core::f64::consts::PI;
use core::sync::atomic::{AtomicUsize, Ordering};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_brep::{FinishCause, FitCause, GeometryCause, PcurveWriteError};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_planar::{Region, Segment};
use scx_surface::Plane;
use std::sync::Mutex;

/// The faces asked for a seam to lay again, in order, by the watched calls: each by its stop's address,
/// so that the tests running beside it are not counted.
static READS: Mutex<BTreeMap<usize, Vec<FaceId>>> = Mutex::new(BTreeMap::new());

fn key(stop: &Stop) -> usize {
    core::ptr::from_ref(stop) as usize
}

/// The hook at the start of each such read.
pub(super) fn asked(face: FaceId, stop: &Stop) {
    if let Some(reads) = READS.lock().unwrap().get_mut(&key(stop)) {
        reads.push(face);
    }
}

/// What `f` gives, and the faces it asked.
fn watched<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, Vec<FaceId>) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    READS.lock().unwrap().insert(key(&stop), Vec::new());
    let made = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    let reads = READS.lock().unwrap().remove(&key(&stop));
    (made, reads.unwrap())
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// `body` less all of it from the height `from` to `from + 20`.
fn cut(body: &Brep, from: f64) -> Brep {
    let mm = Length::from_mm;
    with_cx(|cx| {
        let off = frame([-20.0, -20.0, from], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let off = scx_make::block(&off, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
        boolean(body, &off.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// A ball of 5 about the origin, its axis leaning by `lean`.
fn ball(lean: f64) -> Brep {
    let f = frame([0.0; 3], [0.0, -sin(lean), cos(lean)], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::sphere(&f, Length::from_mm(5.0), cx).unwrap().body)
}

fn on_ball(b: &Brep) -> BTreeSet<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(Face::id)
        .collect()
}

/// `body` without its flat faces: a sheet, open where they were.
fn opened(body: &Brep) -> Brep {
    let flats: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(Face::id)
        .collect();
    with_cx(|cx| crate::remove_faces(body, &flats, cx).unwrap().done.body)
}

/// The ball's faces of `body` parted by the plane through `at` square to `n`.
fn parted(body: &Brep, at: [f64; 3], n: [f64; 3]) -> Brep {
    let plane = Surface::Plane(Plane::new(frame(at, n, [0.3, 1.0, 0.1])));
    let on: Vec<FaceId> = on_ball(body).into_iter().collect();
    with_cx(|cx| split_faces(body, &on, &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

/// The edges with one use.
fn free(b: &Brep) -> BTreeSet<EdgeId> {
    b.edges()
        .filter(|e| e.fins().len() == 1 && !matches!(e.shape(), EdgeShape::Collapsed))
        .map(scx_brep::Edge::id)
        .collect()
}

fn area_of(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    area(b, acc, &mut s, &mut n, &Stop::new()).unwrap().value
}

/// A half ball as a sheet, its equator free, in two halves: they are joined into the half ball, not
/// into a whole one, and the equator is still its open rim. So is a band's at both ends.
#[test]
fn a_split_sheet_keeps_its_free_rims() {
    for lean in [0.0, 0.4, 1.2] {
        let half = cut(&ball(lean), 0.0);
        let band = {
            let under = frame([-20.0, -20.0, -23.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            with_cx(|cx| {
                let mm = Length::from_mm;
                let under = scx_make::block(&under, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
                boolean(&half, &under.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            })
        };
        // a part of a ball between two parallel planes has the area 2 pi r h
        for (what, solid, want) in [("half", half, 50.0 * PI), ("band", band, 30.0 * PI)] {
            let sheet = parted(&opened(&solid), [0.3, 0.0, 0.0], [1.0, 0.0, 0.0]);
            let pieces = on_ball(&sheet);
            assert!(pieces.len() > 1, "{what} at {lean}");
            assert!((area_of(&sheet) - want).abs() < 1e-9 * want);
            let mut draft = sheet.edit();
            assert!(with_cx(|cx| ball_in_one(&mut draft, &pieces, cx)).unwrap());
            let made = draft.finish(&Document::default()).unwrap().0;
            assert_eq!(made.faces().count(), 1, "{what} at {lean}");
            assert!(
                (area_of(&made) - want).abs() < 1e-9 * want,
                "{what} at {lean}: {} for {want}",
                area_of(&made)
            );
            assert!(free(&sheet).is_subset(&free(&made)), "{what} at {lean}");
            let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
            assert!(
                report.is_clean() && report.class == Class::Sheet,
                "{what} at {lean}: {report:?}"
            );
        }
    }
}

/// Pieces that are not one part of one ball are left as they are: the two caps of a ball in three,
/// which do not meet, and faces of two balls.
#[test]
fn pieces_that_are_not_one_part_of_one_ball_are_left() {
    let b = parted(&ball(0.0), [0.0, 0.0, 2.0], [0.0, 0.0, 1.0]);
    let b = parted(&b, [0.0, 0.0, -2.0], [0.0, 0.0, 1.0]);
    let caps: BTreeSet<FaceId> = (b.faces())
        .filter(|f| {
            f.uses()
                .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
        })
        .map(Face::id)
        .collect();
    assert_eq!((caps.len(), b.faces().count()), (2, 3));
    let mut draft = b.edit();
    assert!(!with_cx(|cx| ball_in_one(&mut draft, &caps, cx)).unwrap());
    let all = on_ball(&b);
    assert!(with_cx(|cx| ball_in_one(&mut draft, &all, cx)).unwrap());

    let other = frame([4.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let two = with_cx(|cx| {
        let other = scx_make::sphere(&other, Length::from_mm(5.0), cx).unwrap();
        boolean(&ball(0.0), &other.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let both = on_ball(&two);
    assert_eq!(both.len(), 2);
    assert!(!with_cx(|cx| ball_in_one(&mut two.edit(), &both, cx)).unwrap());
}

/// A leaning ball on a rod, cut off flat above and the flat left open: when the rod's wall moves,
/// the seam is lifted and the free rim is not. The same with a free hole in the ball's side.
#[test]
fn a_moved_wall_leaves_a_free_rim_of_the_ball() {
    let mm = Length::from_mm;
    let (rod, drill) = with_cx(|cx| {
        let up = frame([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let side = frame([0.0; 3], [0.0, 1.0, 0.7], [1.0, 0.0, 0.0]);
        (
            scx_make::cylinder(&up, mm(5.0), mm(10.0), cx).unwrap().body,
            scx_make::cylinder(&side, mm(1.0), mm(20.0), cx)
                .unwrap()
                .body,
        )
    });
    let whole = with_cx(|cx| boolean(&rod, &ball(0.4), BooleanOp::Union, cx))
        .unwrap()
        .body;
    let strip = opened(&cut(&whole, 4.0));
    let holed = with_cx(|cx| {
        let holed = boolean(&whole, &drill, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let inside: Vec<FaceId> = (holed.faces())
            .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 2.0))
            .map(Face::id)
            .collect();
        crate::remove_faces(&holed, &inside, cx).unwrap().done.body
    });
    for (what, b) in [("strip", strip), ("holed", holed)] {
        let (wall, dome) = (
            b.faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap(),
            b.face(*on_ball(&b).first().unwrap()).unwrap(),
        );
        let Surface::Cylinder(c) = wall.surface() else {
            unreachable!()
        };
        let to = scx_surface::Cylinder::new(*c.frame(), mm(4.0), c.sense()).unwrap();
        let to = Surface::Cylinder(to);
        let zone = Document::default().resolution().zone().mm();
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        let to = |f| (f == wall.id()).then_some(&to);
        let lifted = (lifted(&b, dome, to, zone, &mut all, &stop).unwrap()).unwrap();
        let rims: BTreeSet<EdgeId> = (dome.uses().map(|u| u.edge().id()))
            .filter(|e| free(&b).contains(e))
            .collect();
        assert!(!rims.is_empty(), "{what}");
        assert!(lifted.own.is_disjoint(&rims), "{what}");
        assert_eq!(lifted.sides.len(), 2, "{what}");
        assert!(lifted.sides.iter().any(|(s, _)| *s == rims), "{what}");
    }
}

/// Where a pole is to a rim is measured to its circle. The rims are of 4 and of 0.01 on a ball of 5:
/// off the smaller by 0.001 a place is 2e-6 over its plane.
#[test]
fn a_pole_is_on_a_rim_only_where_the_rim_can_be_cut_at_it() {
    let (mut all, stop) = (Budget::unlimited(), Stop::new());
    let res = Document::default().resolution();
    for rim in [4.0_f64, 0.01] {
        let height = (25.0 - rim * rim).sqrt();
        let b = cut(&ball(0.0), height);
        let dome = b.face(*on_ball(&b).first().unwrap()).unwrap();
        let Surface::Sphere(sphere) = dome.surface() else {
            unreachable!()
        };
        let of = Ball::of(sphere).unwrap();
        let own = own_with(&b, dome.id(), &BTreeSet::new()).unwrap();
        let uses: Vec<EdgeUse> = (dome.record().loops.iter())
            .flat_map(|l| l.uses.iter().cloned())
            .filter(|u| !own.contains(&u.edge))
            .collect();
        for off in [0.0, 4e-6, 6e-6, 9.9e-6, 1.01e-5, 1.5e-5, 1e-3] {
            for side in [1.0, -1.0] {
                // a place `off` from the rim, over it where the ball is cut away or under it
                let a = atan2(rim, height) + side * off / 5.0;
                let z = Vec3::new(0.0, sin(a), cos(a));
                // nearer than a check tells a rim from a pole it passes, it is on it
                let right = match beside(&b.edit(), &uses, &of, z, res, &mut all, &stop).unwrap() {
                    Some(Beside::On) => off < 1e-5,
                    Some(Beside::Off { held }) => off > 1e-5 && held == (side > 0.0),
                    None => false,
                };
                assert!(right, "rim {rim}, {off} to {side}");
            }
        }
    }
}

/// A regular prism of `n` sides about `z`, its sides `far` from the axis, from `from` to `to`.
fn prism(n: usize, far: f64, from: f64, to: f64) -> Brep {
    let turn = core::f64::consts::TAU / f64::from(u32::try_from(n).unwrap());
    let r = far / cos(0.5 * turn);
    let at = |i: usize| {
        let a = turn * f64::from(u32::try_from(i % n).unwrap());
        Point2::new(r * cos(a), r * sin(a))
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let mm = Length::from_mm;
    let span = scx_make::Span::new(mm(from), mm(to));
    with_cx(|cx| {
        scx_make::extrude(&region, &Frame::WORLD, span, cx)
            .unwrap()
            .body
    })
}

/// The flat faces of `body` that stand upright, each moved out by `by`.
fn sides_out(body: &Brep, by: f64) -> Vec<(FaceId, Surface)> {
    let upright = |f: Face<'_>| match f.surface() {
        Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 0.5 => {
            let (o, z, x) = (p.frame().origin(), p.frame().z(), p.frame().x());
            let n = z.as_vec();
            let moved = Plane::new(Frame::new(o + n * by, n, x.as_vec()).unwrap());
            Some((f.id(), Surface::Plane(moved)))
        }
        _ => None,
    };
    body.faces().filter_map(upright).collect()
}

/// A prism whose sides all move at once: its two flat ends are each asked once, and told from their
/// surface to be no ball, however many sides there are. None of their edges is read for it, which
/// would be paid.
#[test]
fn a_flat_face_beside_many_moved_ones_is_asked_once() {
    for n in [16, 64, 256] {
        let body = prism(n, 40.0, 0.0, 5.0);
        let with = sides_out(&body, 0.1);
        assert_eq!(with.len(), n);
        let (made, reads) = watched(|cx| crate::replace_faces(&body, &with, cx));
        assert_eq!(made.unwrap().body.faces().len(), n + 2);
        assert_eq!(reads.len(), 2, "{n}: {reads:?}");
        let (zone, mut none, stop) = (1e-5, Budget::new(0), Stop::new());
        for f in reads {
            let new = |_| -> Option<&Surface> { unreachable!("a flat face's edge was read") };
            let face = body.face(f).unwrap();
            assert!(
                lifted(&body, face, new, zone, &mut none, &stop)
                    .unwrap()
                    .is_none()
            );
        }
        assert_eq!(none.used(), 0);
    }
}

/// A ball cut by many flat sides, whose edges are no circles on one plane: it keeps its seam, and that
/// is found out once, for a replacement of all the sides and for a mate of all its edges.
#[test]
fn a_ball_that_keeps_its_seam_is_read_once() {
    for n in [8, 32] {
        let body = with_cx(|cx| {
            let whole = scx_make::sphere(&Frame::WORLD, Length::from_mm(10.0), cx).unwrap();
            boolean(
                &whole.body,
                &prism(n, 9.0, -20.0, 20.0),
                BooleanOp::Intersect,
                cx,
            )
            .unwrap()
        })
        .body;
        let balls = on_ball(&body);
        let with = sides_out(&body, 0.1);
        assert_eq!(with.len(), n);
        // (what becomes of the move is not asked here)
        let (_, reads) = watched(|cx| crate::replace_faces(&body, &with, cx));
        for b in &balls {
            let times = reads.iter().filter(|f| *f == b).count();
            // once by the plan, and once before it, for the seams that are turned out of the way
            assert!((1..=2).contains(&times), "{n}: {times}");
        }

        let sheet = opened(&body);
        let onto: Vec<(EdgeId, &Surface)> = (free(&sheet).into_iter())
            .map(|e| {
                let mid = |s: &Surface| {
                    let Surface::Plane(p) = s else { unreachable!() };
                    let edge = sheet.edge(e).unwrap();
                    let [a, b] = edge
                        .geometry()
                        .ends
                        .map(|v| sheet.vertex(v).unwrap().point());
                    let off =
                        |q: Point3| (q - p.frame().origin()).dot(p.frame().z().as_vec()).abs();
                    off(a).max(off(b))
                };
                let near = with
                    .iter()
                    .min_by(|(_, a), (_, b)| mid(a).total_cmp(&mid(b)));
                (e, &near.unwrap().1)
            })
            .collect();
        assert!(onto.len() >= n);
        let (_, reads) = watched(|cx| crate::mate_sheet_edges(&sheet, &onto, cx));
        assert_eq!(reads.len(), on_ball(&sheet).len(), "{n}: {reads:?}");
    }
}

/// A leaning ball of 5 standing in a prism of `n` sides, its one rim on the prism's top: laying its seam
/// again costs the same whatever `n` is, and the pass for the old seam's corners a unit for each edge at
/// most. Exactly what it costs is enough, each unit less ends as spent, and a stop as itself.
#[test]
fn a_seam_laid_beside_many_edges_is_paid_for() {
    let res = Document::default().resolution();
    let mut alone = None;
    for n in [16, 64, 256] {
        let body = with_cx(|cx| {
            let foot = prism(n, 9.0, -12.0, -2.0);
            boolean(&foot, &ball(0.4), BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        let dome = *on_ball(&body).first().unwrap();
        let own = own_with(&body, dome, &BTreeSet::new()).unwrap();
        let lay = |grant: u64, stop: &Stop| {
            let (mut budget, mut draft) = (Budget::new(grant), body.edit());
            let made = (|| {
                let laying = laid(read(&draft, &[dome], &own, res, &mut budget, stop))?.unwrap();
                let written = write(&mut draft, dome, &own, laying, res, &mut budget, stop)?;
                let before = budget.used();
                drop_loose(&mut draft, written.loose, &mut budget, stop)?;
                Ok::<_, LocalError>(before)
            })();
            (made, budget.used(), draft.edges().len())
        };
        let (made, all, edges) = lay(u64::MAX, &Stop::new());
        let before = made.unwrap();
        assert_eq!(*alone.get_or_insert(before), before, "{n}");
        assert!(
            all - before <= edges as u64 + 8,
            "{n}: {all} {before} {edges}"
        );
        assert!(lay(all, &Stop::new()).0.is_ok());
        for grant in (0..all)
            .step_by(if n == 16 { 1 } else { 17 })
            .chain([all - 1])
        {
            let (made, spent, _) = lay(grant, &Stop::new());
            assert_eq!(
                made.unwrap_err().kind(),
                ErrorKind::Exhausted,
                "{n}: {grant} of {all}"
            );
            assert!(spent > grant, "{spent} of {grant}");
        }
        let stop = Stop::new();
        stop.set();
        let (made, spent, _) = lay(u64::MAX, &stop);
        assert_eq!((made.unwrap_err(), spent), (LocalError::Stopped, 0));
    }
}

/// A ball with a row of open holes down its seam: the seam is laid through each of them, and twice the
/// holes cost twice the work. Every smaller grant ends as spent.
#[test]
fn a_seam_through_many_holes_costs_as_much_for_each() {
    let res = Document::default().resolution();
    let cost = |holes: u32| {
        let mut body = ball(0.0);
        for i in 0..holes {
            let a = 0.35 + 2.4 * f64::from(i) / 8.0;
            let n = [sin(a), 0.0, cos(a)];
            body = parted(&body, n.map(|x| 4.98 * x), n);
        }
        let uses = |f: &Face<'_>| f.uses().count();
        let dome = body.faces().max_by_key(uses).unwrap().id();
        let caps: Vec<FaceId> = body.faces().map(Face::id).filter(|f| *f != dome).collect();
        let body = with_cx(|cx| crate::remove_faces(&body, &caps, cx).unwrap().done.body);
        let dome = *on_ball(&body).first().unwrap();
        let own = own_with(&body, dome, &BTreeSet::new()).unwrap();
        // the two poles, and a piece of the seam on each side of every hole
        assert_eq!(own.len(), holes as usize + 3);
        let lay = |grant: u64| {
            let (mut budget, mut draft) = (Budget::new(grant), body.edit());
            let (stop, budget_) = (Stop::new(), &mut budget);
            let made = laid(read(&draft, &[dome], &own, res, budget_, &stop))
                .and_then(|l| write_one(&mut draft, dome, &own, l.unwrap(), res, budget_, &stop));
            (made, budget.used(), draft)
        };
        let (made, all, mut draft) = lay(u64::MAX);
        assert!(!made.unwrap());
        with_cx(|cx| {
            draft.write_pcurves(dome, cx.doc).unwrap();
            let (made, _) = draft.finish(cx.doc).unwrap();
            assert!((area_of(&made) / area_of(&body) - 1.0).abs() < 1e-9);
            let report = scx_check::check(&made, cx, Scope::Full).unwrap();
            assert!(
                report.is_clean() && report.class == Class::Sheet,
                "{report:?}"
            );
        });
        for grant in 0..all {
            assert_eq!(
                lay(grant).0.unwrap_err().kind(),
                ErrorKind::Exhausted,
                "{grant}"
            );
        }
        all
    };
    let [two, four, eight] = [2, 4, 8].map(cost);
    assert!(eight - four <= 2 * (four - two) + 8, "{two} {four} {eight}");
}

/// A stop set while the edges of a ball are gone over ends the reading at the next one.
#[test]
fn a_stop_in_the_middle_of_a_balls_edges_ends_the_reading() {
    let body = with_cx(|cx| {
        let whole = scx_make::sphere(&Frame::WORLD, Length::from_mm(10.0), cx).unwrap();
        boolean(
            &whole.body,
            &prism(8, 9.0, -20.0, 20.0),
            BooleanOp::Intersect,
            cx,
        )
        .unwrap()
    })
    .body;
    let dome = body.face(*on_ball(&body).first().unwrap()).unwrap();
    let uses: Vec<EdgeUse> = (dome.record().loops.iter())
        .flat_map(|l| l.uses.iter().cloned())
        .collect();
    let (stop, seen, mut all) = (Stop::new(), AtomicUsize::new(0), Budget::unlimited());
    let count = || {
        if seen.fetch_add(1, Ordering::Relaxed) == 2 {
            stop.set();
        }
    };
    let onto = |_: &EdgeUse| -> Option<&Surface> {
        count();
        None
    };
    let read = lifted_onto(&body, dome, onto, 1e-5, &mut all, &stop);
    assert_eq!(
        (read.err(), seen.load(Ordering::Relaxed)),
        (Some(LocalError::Stopped), 3)
    );

    let (stop, seen) = (Stop::new(), AtomicUsize::new(0));
    let watched = uses.iter().inspect(|_| {
        if seen.fetch_add(1, Ordering::Relaxed) == 2 {
            stop.set();
        }
    });
    let far = Point3::new(99.0, 0.0, 0.0);
    let place = place_at(&body.edit(), watched, far, 1e-5, &mut all, &stop);
    assert_eq!(
        (place.err(), seen.load(Ordering::Relaxed)),
        (Some(LocalError::Stopped), 3)
    );
}

/// A mated ball that kept its seam is named only where its loops don't close with that seam. A spent
/// budget and a stop inside the cause stay themselves, and so does what says nothing of the seam, or is
/// said of a flat face, or of a ball whose seam was laid again.
#[test]
fn a_ball_is_blamed_for_its_seam_alone() {
    let body = cut(&ball(0.4), 2.0);
    let dome = *on_ball(&body).first().unwrap();
    let flat = body.faces().map(Face::id).find(|f| *f != dome).unwrap();
    let own = own_with(&body, dome, &BTreeSet::new()).unwrap();
    let (&seam, rim) = (own.first().unwrap(), {
        let mut edges = body.edges().map(scx_brep::Edge::id);
        edges.find(|e| !own.contains(e)).unwrap()
    });
    let none = BTreeMap::new();
    let (given, lp, at) = (Some(&none), 0, 0);
    let named = |f, why: &LocalDefect, balls| {
        let e = ball_unbounded(&body, f, balls, why.clone());
        let told = e == ExtendUnsupported::BallSeam(f).into();
        assert!(told || e == LocalError::Defect(why.clone()), "{e}");
        told
    };
    let fit = |cause| LocalDefect::Pcurves(PcurveWriteError::Fit { edge: seam, cause });
    for (cause, kind) in [
        (
            FitCause::Exhausted(Exhausted { limit: 7 }),
            ErrorKind::Exhausted,
        ),
        (FitCause::Stopped, ErrorKind::Cancelled),
    ] {
        assert!(!named(dome, &fit(cause), given));
        assert_eq!(ball_unbounded(&body, dome, given, fit(cause)).kind(), kind);
    }
    assert!(!named(dome, &fit(FitCause::WideBand), given));
    let winds = LocalDefect::Pcurves(PcurveWriteError::Winds { lp });
    assert!(named(dome, &winds, given));
    assert!(!named(flat, &winds, given));
    assert!(!named(dome, &winds, None));
    let laid = Lifted {
        own: own.clone(),
        sides: Vec::new(),
    };
    let again = BTreeMap::from([(dome, laid)]);
    assert!(!named(dome, &winds, Some(&again)));
    let open = PcurveWriteError::PoleNeedsEdge { lp, at };
    assert!(named(dome, &LocalDefect::Pcurves(open), given));
    for (edge, right) in [(seam, true), (rim, false)] {
        let length = Length::from_mm(0.0);
        let short = GeometryCause::EdgeTooShort {
            edge,
            length,
            allowed: length,
        };
        let short = LocalDefect::Finish(FinishCause::Geometry(short));
        assert_eq!(named(dome, &short, given), right);
    }
}
