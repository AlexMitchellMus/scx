// Written for solidcorex. Apache-2.0.
//! What was relied on, held to the faces built (row PF9819).
#![allow(clippy::unwrap_used)]
use super::{Claim, Names, Relied, Spread, became, before, unheld, whole};
use crate::OffsetError;
use crate::blends::turn::Circle;
use crate::shell::solid_boolean;
use scx_brep::op::{Cx, Done, PlainCx};
use scx_brep::{Brep, Document, EntityChanges, FaceId, Merge, Origin};
use scx_local::{Motion, Moved};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};
use std::collections::BTreeSet;
use std::sync::Arc;

const ZONE: f64 = 1e-5;

fn block(corner: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let [x, y, z] = corner;
    let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let made = scx_make::block(&f, size.map(Length::from_mm), cx);
    made.unwrap().body
}

/// The face at the height 10 over `x`.
fn top(b: &Brep, x: f64) -> FaceId {
    let over = |f: &scx_brep::Face<'_>| {
        let ends: Vec<_> = f.uses().map(|u| u.start().point()).collect();
        ends.iter().all(|p| (p.z - 10.0).abs() < 1e-9)
            && ends.iter().any(|p| p.x < x)
            && ends.iter().any(|p| p.x > x)
    };
    b.faces().find(over).unwrap().id()
}

/// A groove 1 wide through the top of `b` at `x`.
fn groove(b: &Brep, x: f64, cx: &mut Cx<'_>) -> Done<Moved> {
    let tool = block([x - 0.5, -1.0, 8.0], [1.0, 12.0, 5.0], cx);
    let done = solid_boolean(b, &tool, scx_boolean::BooleanOp::Subtract, cx);
    done.unwrap().kind()
}

/// A removal before an edit cuts a wall in two, and the edit cuts the new piece again. What is said
/// of that piece is followed to both its own from the body as it was before the removal: where the
/// piece that is new there is moved off the plane afterwards, the finished body is refused, though
/// the edit held. The changes of the whole start at the first body, which has neither.
#[test]
fn a_wall_made_by_the_removal_is_followed_into_the_finished_body() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let start = block([0.0, 0.0, 0.0], [30.0, 10.0, 10.0], cx);
    let lid = top(&start, 15.0);
    let removal = groove(&start, 10.0, cx);
    let new = [5.0, 20.0].map(|x| (x, top(&removal.body, x)));
    let &(x, piece) = new.iter().find(|(_, f)| *f != lid).unwrap();
    let at = if x < 10.0 { [2.0, 7.0] } else { [12.0, 25.0] };
    let edit = groove(&removal.body, 0.5 * (at[0] + at[1]), cx);
    let halves = at.map(|x| top(&edit.body, x));
    let &later = halves.iter().find(|f| **f != piece).unwrap();
    let flat = |on| Relied::new(lid, on, Claim::Flat([Vec3::Z * 10.0, Vec3::Z], 1e-7));
    for (by, holds) in [(Some(1.0), false), (None, true)] {
        let mut noted = Vec::new();
        let inner = Relied::hold_noted(vec![flat(piece)], &mut noted, edit.clone(), cx).unwrap();
        // what is done to the body after the edit
        let whole = match by {
            None => inner,
            Some(by) => {
                let by = Motion::Translate(Vec3::Z * by);
                let done = scx_local::move_faces(&inner.body, &[later], by, cx).unwrap();
                inner.then(done.kind())
            }
        };
        let whole = removal.clone().then(whole);
        // one walk of the changes says what each face became as they do themselves
        let all = || start.faces().map(scx_brep::Face::id);
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let own: Names = all().map(|f| (f, BTreeSet::from([f]))).collect();
        let now = became(own, &whole.changes.faces, budget, &stop).unwrap();
        for f in all() {
            let kept: BTreeSet<_> = whole.changes.faces.kept(f).into_iter().collect();
            assert_eq!(now.get(&f), Some(&kept), "{f:?}");
        }
        let (from, mut outer) = (&removal.changes.faces, Vec::new());
        let held = Relied::hold_whole(noted, from, &mut outer, whole, cx);
        assert_eq!(held.is_ok(), holds, "{by:?}");
        assert!(holds || matches!(held, Err(OffsetError::Unsupported(_))));
        assert_eq!(outer.len(), usize::from(holds));
        assert!(outer.iter().all(|r| *r.on == BTreeSet::from([lid])));
    }
}

/// The lid, facing up or down, of a prism whose far side bows out along `x`, its plane's own origin
/// 2^29 away along `x`: the parameter of its farthest point, and the prism.
fn bowed() -> (f64, Brep, FaceId) {
    let far = 536_870_912.0;
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let p = |x: f64, y: f64| Point2::new(far + x, y);
    let outline = vec![
        Segment::cubic(p(0.0, 0.0), p(8.0, 1.0), p(1.0, 6.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0 - far, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(1.0));
    let body = scx_make::extrude(&region, &frame, span, cx).unwrap().body;
    let high = |f: &scx_brep::Face<'_>| f.uses().all(|u| u.start().point().z > 0.5);
    let lid = body.faces().find(high).unwrap().id();
    // the bow is 24t - 45t^2 + 21t^3
    let t = (90.0 - 2052.0_f64.sqrt()) / 126.0;
    (t * (24.0 - t * (45.0 - 21.0 * t)), body, lid)
}

/// The extent of a bowed face stops short of its farthest point where the parameters are large, and a
/// face that leaves a plane only there would pass. The box a claim is held over has that point in it.
#[test]
fn a_bowed_face_is_held_to_its_farthest_point() {
    let far = 536_870_912.0;
    let (bow, body, lid) = bowed();
    let face = body.face(lid).unwrap();
    let read = face.uv_extent().unwrap().x_max() - far;
    let held = whole(face, &mut Budget::unlimited(), &Stop::new());
    let held = held.unwrap().unwrap().x_max() - far;
    assert!(read < bow - 2e-7, "read {read}, bow {bow}");
    assert!(
        held >= bow - 1.2e-7 && held < bow + 0.01,
        "held {held}, bow {bow}"
    );
    // against a plane through the lid's straight edge, a slope of 3 in 4 off it
    let claim = |most: f64| Claim::Flat([Vec3::Z, Vec3::new(0.6, 0.0, 0.8)], most);
    let holds = |most| {
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        claim(most).holds(face, budget, &stop).unwrap()
    };
    assert!(!holds(0.6 * 0.5 * (read + bow)));
    assert!(holds(0.6 * bow + 0.01));
}

/// The search for the extent and the walk of the changes are paid for, by a face read before as by
/// one that is not: one unit too few is the caller's exhaustion, and a stop goes through. So for a
/// wall that is gone, of which there is nothing to prove.
#[test]
fn what_is_held_is_paid_for_cold_and_read() {
    let doc = Document::default();
    let top = Vec3::Z;
    let ball = Frame::new(Point3::new(0.0, 0.0, 5.0), Vec3::X, Vec3::Y).unwrap();
    let ball = Cylinder::new(ball, Length::from_mm(0.1), Sense::Reversed).unwrap();
    let ball = Circle::of(&Surface::Cylinder(ball), Point3::new(0.0, 0.0, 5.0)).unwrap();
    let asked = |gone: bool, reads: u32, budget: &mut Budget, stop: &Stop| {
        let (_, body, lid) = bowed();
        let (body, mut changes) = body.edit().finish(&doc).unwrap();
        let claim = if gone {
            changes.faces.removed.push(lid);
            Claim::Apart(ball.clone(), ZONE)
        } else {
            Claim::Flat([top, Vec3::Z], 1e-7)
        };
        let relied = [Relied::new(lid, lid, claim)];
        for _ in 0..reads {
            let budget = &mut Budget::unlimited();
            unheld(&relied, &body, &changes.faces, budget, &Stop::new()).unwrap();
        }
        unheld(&relied, &body, &changes.faces, budget, stop)
    };
    for gone in [false, true] {
        let mut cost = None;
        for reads in [0, 1] {
            let budget = &mut Budget::unlimited();
            let all = asked(gone, reads, budget, &Stop::new());
            assert!(matches!(all, Ok(None)), "{gone} {reads}");
            let used = budget.used();
            assert!(used > if gone { 1 } else { 8 }, "{gone} {reads}: {used}");
            assert_eq!(*cost.get_or_insert(used), used, "{gone} {reads}");
            for less in [1, used / 2, used] {
                let budget = &mut Budget::new(used - less);
                let short = asked(gone, reads, budget, &Stop::new());
                assert!(
                    matches!(short, Err(OffsetError::Exhausted)),
                    "{gone} {reads}"
                );
            }
            let stop = Stop::new();
            stop.set();
            let stopped = asked(gone, reads, &mut Budget::unlimited(), &stop);
            assert!(
                matches!(stopped, Err(OffsetError::Stopped)),
                "{gone} {reads}"
            );
        }
    }
}

/// Many answers about one wall, which a removal left of as many, share the list of what it came from:
/// taken back through the removal and followed into the finished body, twice as many cost twice as
/// much. Each name is paid for before it is taken in, one that comes again and an origin that is no
/// face too: with only the walk of the changes paid for, and one unit short, it is the caller's
/// exhaustion, and a stop goes through.
#[test]
fn many_answers_about_one_wall_share_its_names() {
    let face = FaceId::from_raw;
    let doc = Document::default();
    let body = block([0.0; 3], [1.0; 3], &mut PlainCx::new().cx(&doc));
    let mut unit = None;
    for n in [32, 512, 1024] {
        let wall = face(10_000);
        let flat = |r| Relied::new(face(5000 + r), wall, Claim::Flat([Vec3::Z, Vec3::Z], 1.0));
        let claims: Vec<Relied> = (0..n).map(flat).collect();
        let merge = |taken| Merge {
            survivor: wall,
            absorbed: (2..=n).map(face).collect(),
            taken,
        };
        let mut removal = EntityChanges::default();
        removal.merged.push(merge(Vec::new()));
        let back = |changes: &EntityChanges<FaceId>, budget: &mut Budget, stop: &Stop| {
            before(claims.clone(), changes, budget, stop)
        };
        let budget = &mut Budget::unlimited();
        let named = back(&removal, budget, &Stop::new()).unwrap();
        let used = budget.used();
        let first = &named.first().unwrap().on;
        assert!(
            first.iter().copied().eq((2..=n).map(face).chain([wall])),
            "{n}"
        );
        assert!(named.iter().all(|r| Arc::ptr_eq(&r.on, first)), "{n}");
        assert!(used <= 8 * u64::from(n), "{n}: {used}");
        // the answers, their walls and rounds, the merge and what it absorbed
        let walk = 4 * u64::from(n);
        for budget in [walk, used - 1] {
            let short = back(&removal, &mut Budget::new(budget), &Stop::new());
            assert!(matches!(short, Err(OffsetError::Exhausted)), "{n} {budget}");
        }
        // the same names come again, and as many origins that are no faces
        let more = |origin: Origin| {
            let mut again = EntityChanges::default();
            again.merged.push(merge(vec![origin; n as usize]));
            let budget = &mut Budget::unlimited();
            let named = back(&again, budget, &Stop::new()).unwrap();
            assert_eq!(named.first().unwrap().on, *first, "{n}");
            assert_eq!(budget.used(), used + u64::from(n), "{n}");
        };
        more(Origin::Face(face(2)));
        more(Origin::Edge(scx_brep::EdgeId::from_raw(2)));
        // every one of them is the wall again at the end, and that is gone from the body
        let whole =
            |budget: &mut Budget, stop: &Stop| unheld(&named, &body, &removal, budget, stop);
        let budget = &mut Budget::unlimited();
        assert!(whole(budget, &Stop::new()).unwrap().is_some(), "{n}");
        let held = budget.used();
        assert!(held <= 8 * u64::from(n), "{n}: {held}");
        let short = whole(&mut Budget::new(held - 1), &Stop::new());
        assert!(matches!(short, Err(OffsetError::Exhausted)), "{n}");
        let stop = Stop::new();
        stop.set();
        // the names alone, once the walk is done: a unit for the question, one for the wall
        let from = Names::from([(wall, (**first).clone())]);
        let list = Arc::new(BTreeSet::from([wall]));
        let spread = |limit: u64, stop: &Stop| {
            let budget = &mut Budget::new(limit);
            let made = Spread::new(&from).of(&list, budget, stop);
            (made, budget.used())
        };
        let all = u64::from(n) + 2;
        assert_eq!(spread(all, &Stop::new()), (Ok(Arc::clone(first)), all));
        for limit in [0, 2, all - 1] {
            let short = (Err(OffsetError::Exhausted), limit + 1);
            assert_eq!(spread(limit, &Stop::new()), short, "{n}");
        }
        assert_eq!(spread(all, &stop), (Err(OffsetError::Stopped), 0), "{n}");
        let stopped = [
            back(&removal, &mut Budget::unlimited(), &stop).map(|_| None),
            whole(&mut Budget::unlimited(), &stop),
        ];
        assert!(
            stopped
                .iter()
                .all(|s| matches!(s, Err(OffsetError::Stopped)))
        );
        let each = [used, held].map(|used| used / u64::from(n));
        assert_eq!(*unit.get_or_insert(each), each);
    }
}

/// What a clearance rests on is held to the faces built: a lid moved from 1 to 2 lies on the plane it
/// was read on, and one said to be a hundredth of the resolution off it is refused by the round.
#[test]
fn a_built_face_is_held_to_the_plane_it_was_read_on() {
    let doc = Document::default();
    let cx = &mut PlainCx::new();
    let side = [Length::from_mm(1.0); 3];
    let made = scx_make::block(&Frame::WORLD, side, &mut cx.cx(&doc)).unwrap();
    let lid = made.body.faces().find(|f| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        p.frame().z().as_vec().dot(Vec3::Z).abs() > 0.5 && p.frame().origin().z > 0.4
    });
    let lid = lid.unwrap().id();
    let from = made.body.face(lid).unwrap().surface().clone();
    let Surface::Plane(from) = from else {
        panic!("no plane")
    };
    for (slip, holds) in [(0.0, true), (1e-7, false)] {
        let by = Motion::Translate(Vec3::Z);
        let done = scx_local::move_faces(&made.body, &[lid], by, &mut cx.cx(&doc)).unwrap();
        let at = from.frame().origin().to_vec() + Vec3::Z * (1.0 + slip);
        let relied = Relied::new(lid, lid, Claim::Flat([at, Vec3::Z], 1e-9));
        let held = Relied::hold(&[relied], done, &mut cx.cx(&doc));
        assert_eq!(held.is_ok(), holds, "slip {slip}");
        assert!(holds || !matches!(held, Err(OffsetError::Stopped | OffsetError::Exhausted)));
    }
    // the lid, a unit up now, beside a round of a tenth whose ball it touches, and one it does not:
    // both were clear of it where it was
    let top = from.frame().origin();
    for (high, holds) in [(1.1, false), (1.2, true)] {
        let by = Motion::Translate(Vec3::Z);
        let done = scx_local::move_faces(&made.body, &[lid], by, &mut cx.cx(&doc)).unwrap();
        let frame = Frame::new(top + Vec3::Z * high, Vec3::X, Vec3::Y).unwrap();
        let ball = Cylinder::new(frame, Length::from_mm(0.1), Sense::Reversed).unwrap();
        let circle = Circle::of(&Surface::Cylinder(ball), top + Vec3::Z * high).unwrap();
        let relied = Relied::new(lid, lid, Claim::Apart(circle, ZONE));
        let held = Relied::hold(&[relied], done, &mut cx.cx(&doc));
        assert_eq!(held.is_ok(), holds, "high {high}");
    }
}
