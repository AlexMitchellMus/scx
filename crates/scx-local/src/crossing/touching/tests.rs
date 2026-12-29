// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::fmath::atan;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_planar::Region;
use scx_surface::Plane;

use super::super::{paid, resolve_crossing_loops};
use super::*;

const NEVER: usize = usize::MAX;

/// A plate 2 thick over `[0, 8 n + 4] x [0, 10]`.
fn plate(n: u32, holes: Vec<Vec<Segment>>) -> Brep {
    let p = Point2::new;
    let ring = |at: [Point2; 4]| -> Vec<Segment> {
        (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect()
    };
    let long = 8.0 * f64::from(n) + 4.0;
    let outer = ring([p(0.0, 0.0), p(long, 0.0), p(long, 10.0), p(0.0, 10.0)]);
    let doc = Document::default();
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(2.0));
    let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc));
    made.unwrap().body
}

/// `n` round holes of radius 2, their rims `gap(i)` short of where the side at y = 0 comes at the
/// top, y = 1.
fn drilled(n: u32, gap: impl Fn(u32) -> f64) -> Brep {
    let hole = |i: u32| {
        let c = Point2::new(8.0 * f64::from(i) + 4.0, 3.0 + gap(i));
        vec![Segment::circle(c, 2.0, Sense::Forward)]
    };
    plate(n, (0..n).map(hole).collect())
}

/// The caps of a plate.
fn caps(b: &Brep) -> BTreeSet<FaceId> {
    let cap = |f: &Face<'_>| match f.surface() {
        Surface::Plane(p) => p.frame().z().as_vec().z.abs() > 0.5,
        _ => false,
    };
    b.faces().filter(cap).map(Face::id).collect()
}

/// The payments and units of one draft of the side at y = 0, by 1 in 2, onto the holes, or how
/// it failed, with the stop set after `after` payments and `limit` units a step.
fn drafted(b: &Brep, after: usize, limit: u64) -> (Result<Brep, LocalError>, [u64; 2]) {
    let side = b.faces().find(|f| {
        let low = |u: scx_brep::Use<'_>| u.start().point().y.abs() < 1e-9;
        f.uses().all(low)
    });
    let side = side.unwrap().id();
    let doc = Document::default();
    let (mut own, stop) = (PlainCx::with_budget(limit), Stop::new());
    paid::with(&stop, after, || {
        let cx = &mut own.cx_stopping(&doc, &stop);
        let up = Vec3::Z.normalized().unwrap();
        crate::draft::draft_faces(b, &[side], &Plane::new(Frame::WORLD), up, atan(0.5), cx)
            .map(|d| d.body)
    })
}

/// Every payment ends the walk it stands in, where the stop is set at it.
fn stops_anywhere(payments: u64, run: impl Fn(usize) -> (bool, [u64; 2])) {
    let payments = usize::try_from(payments).unwrap();
    for after in (0..payments).step_by(payments / 60 + 1) {
        let (stopped, told) = run(after);
        assert!(stopped, "{after} of {payments}");
        assert_eq!(told[0], u64::try_from(after).unwrap() + 1);
    }
}

/// Two caps full of holes, none near another or the sides: the look is paid for, by what it
/// reads, on the way out that finds nothing.
#[test]
fn a_look_that_finds_nothing_is_paid_for() {
    let square = |i: u32| {
        let (x, p) = (8.0 * f64::from(i) + 2.0, Point2::new);
        let at = [p(x, 2.0), p(x + 4.0, 2.0), p(x + 4.0, 6.0), p(x, 6.0)];
        (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let doc = Document::default();
    let mut paid_for = Vec::new();
    for n in [1, 32, 64, 128] {
        let b = plate(n, (0..n).map(square).collect());
        let caps = caps(&b);
        assert_eq!(caps.len(), 2);
        let run = |after: usize, limit: u64| {
            let (mut own, stop) = (PlainCx::with_budget(limit), Stop::new());
            let (made, told) = paid::with(&stop, after, || {
                let cx = &mut own.cx_stopping(&doc, &stop);
                resolve_crossing_loops(&b, &caps, &BTreeSet::new(), cx).map(|m| m.is_some())
            });
            (made, told, own.charged())
        };
        let (made, told, _) = run(NEVER, u64::MAX);
        assert!(matches!(made, Ok(false)));
        // a grant of what it takes is enough, and one unit less is not
        assert!(matches!(run(NEVER, told[1]).0, Ok(false)));
        for short in [0, told[1] / 3, told[1] - 1] {
            let (made, spent, _) = run(NEVER, short);
            let e = made.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{n} {short}: {e:?}");
            // it ends at the payment that passes the grant
            assert!(spent[1] > short && spent[1] <= short + 4 * u64::from(n) + 4);
        }
        stops_anywhere(told[0], |after| {
            let (made, told, _) = run(after, u64::MAX);
            (matches!(made, Err(LocalError::Stopped)), told)
        });
        paid_for.push(told[1]);
    }
    // linear but for the nesting, each hole against the four sides
    assert!(paid_for[2] * 10 < paid_for[1] * 23, "{paid_for:?}");
    assert!(paid_for[3] * 10 < paid_for[2] * 23, "{paid_for:?}");
}

/// The last of the holes touched, and all of them: what is paid grows with the holes, and with
/// their number times the face's loops where each is joined.
#[test]
fn touches_are_paid_for_by_the_holes_and_the_joins() {
    let far = 1.0;
    let one = |n: u32| drilled(n, move |i| if i + 1 == n { 0.0 } else { far });
    let all = |n: u32| drilled(n, |_| 0.0);
    for (what, make, most) in [
        ("one late", &one as &dyn Fn(u32) -> Brep, 23),
        ("all", &all, 45),
    ] {
        let mut paid_for = Vec::new();
        for n in [6, 12] {
            let b = make(n);
            let (made, told) = drafted(&b, NEVER, u64::MAX);
            let made = made.unwrap();
            let loops = |b: &Brep| b.faces().map(|f| f.loops().len()).max();
            let joined = if what == "all" { n } else { 1 };
            // the top's loops: the outer with every touched rim, and the rest
            let top = made
                .faces()
                .find(|f| f.uses().all(|u| (u.start().point().z - 2.0).abs() < 1e-9));
            let top = top.unwrap().loops().len();
            assert_eq!(top, usize::try_from(1 + n - joined).unwrap(), "{what} {n}");
            assert_eq!(
                loops(&made),
                Some(usize::try_from(1 + n).unwrap()),
                "{what} {n}"
            );
            stops_anywhere(told[0], |after| {
                let (made, told) = drafted(&b, after, u64::MAX);
                (matches!(made, Err(LocalError::Stopped)), told)
            });
            let short = drafted(&b, NEVER, told[1] - 1).0.unwrap_err();
            assert_eq!(short.kind(), ErrorKind::Exhausted, "{what} {n}: {short:?}");
            paid_for.push(told[1]);
        }
        assert!(
            paid_for[1] * 10 < paid_for[0] * most,
            "{what}: {paid_for:?}"
        );
    }
}
