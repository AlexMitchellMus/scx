// Written for solidcorex. Apache-2.0.
//! What each look at a move that was made, or was not, spends, and that it ends where the grant does or the stop is set.
use super::*;
use crate::Moved;
use scx_boolean::{Imprint, imprint};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::frame::Frame;

type Look = fn(&mut EndsPassed, &Brep, &Done<Moved>, &mut Cx<'_>) -> Result<bool, LocalError>;

fn on<T>(grant: u64, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_budget(grant));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A slope that rises to 8 over x from 0 to 10, and a step of 10 behind it, 10 deep.
fn step(cx: &mut Cx<'_>) -> Brep {
    let section = [
        [0., 0.],
        [20., 0.],
        [20., 10.],
        [10., 10.],
        [10., 8.],
        [0., 6.],
    ];
    let at = |y: f64| section.map(|[x, z]| Point3::new(x, y, z));
    let corners: Vec<Point3> = at(0.).into_iter().chain(at(10.)).collect();
    let mut rings = vec![(0..6).collect::<Vec<_>>(), (6..12).rev().collect()];
    rings.extend((0..6).map(|i| vec![6 + i, 6 + (i + 1) % 6, (i + 1) % 6, i]));
    scx_make::polyhedron(&corners, &rings, cx).unwrap().body
}

/// `body` with a line drawn on it where a block's side passes.
fn drawn(body: &Brep, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(-5., -5., -5.), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&at, [40., 9., 40.].map(Length::from_mm), cx).unwrap();
    imprint(body, &block.body, Imprint::Edges, cx).unwrap().body
}

/// The step's top lowered by 2.5, past the slope's upper end. Each look afterwards is paid on what the reading and the move left:
/// one unit short it ends as a spent grant, and a stop set on the way ends it as a stop.
#[test]
fn each_look_ends_with_its_grant_and_at_a_stop() {
    let looks: [(&str, bool, Look); 5] = [
        ("a hair off", false, |e, b, _, cx| e.a_hair_off(b, cx)),
        ("round two", false, |e, b, _, cx| {
            let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
            e.round_two(b, &all, cx)
        }),
        ("missed", true, |e, _, d, cx| Ok(e.missed(d, cx)?.is_some())),
        ("stands", true, |e, _, d, cx| e.stands(d, cx)),
        ("settled", false, |e, b, d, cx| {
            // A move that was refused: every look before the stopped one, and that one.
            let refused = |_: &mut Cx<'_>| {
                Err::<Done<Moved>, LocalError>(d.body.faces().next().map_or_else(
                    || LocalError::Stopped,
                    |f| {
                        MoveRefusal::PassesEnd {
                            faces: vec![f.id()],
                        }
                        .into()
                    },
                ))
            };
            let made = e.settle(b, refused, EndsPassed::open, cx)?;
            Ok(made.is_ok())
        }),
    ];
    for lines in [false, true] {
        let (body, picks, made) = on(u64::MAX, |cx| {
            let plain = step(cx);
            let body = if lines { drawn(&plain, cx) } else { plain };
            let top = |f: &scx_brep::Face<'_>| {
                f.outward_flat()
                    .is_some_and(|(at, n)| n.z > 0.9 && (at.z - 10.).abs() < 1e-9)
            };
            let picks: Vec<FaceId> = body.faces().filter(top).map(scx_brep::Face::id).collect();
            let by = Motion::Offset(Length::from_mm(-2.5));
            let made = crate::move_faces(&body, &picks, by, cx).unwrap();
            (body, picks, made)
        });
        assert_eq!(picks.len(), if lines { 2 } else { 1 });
        let ends = || {
            let ask = |i: usize| picks.get(i).map(|&f| (f, Goes::Out(-2.5)));
            on(u64::MAX, |cx| {
                EndsPassed::read(&body, (picks.len(), ask), PastEnd::Stop, cx)
            })
            .unwrap()
        };
        assert!(!ends().places.is_empty());
        for (name, after, look) in looks {
            let run = |grant: u64, stop_after: Option<u64>| {
                let mut ends = ends();
                ends.stop_after = stop_after;
                let was = ends.work;
                let got = on(grant, |cx| {
                    let got = look(&mut ends, &body, &made, cx);
                    let spent = cx.scratch.charged();
                    (
                        got.map_err(|e| (e.kind(), matches!(e, LocalError::Stopped))),
                        spent,
                    )
                });
                (got.0, was + if after { made.report.work } else { 0 }, got.1)
            };
            let (found, before, spent) = run(u64::MAX, None);
            let case = format!("{name}, lines {lines}: {spent} after {before}");
            assert!(found.is_ok() && spent > 0, "{case}: {found:?}");
            assert_eq!(run(before + spent, None).0, found, "{case}");
            let by = (spent / 200).max(1) as usize;
            for grant in (0..spent).step_by(by).chain([spent - 1]) {
                let got = run(before + grant, None).0;
                assert_eq!(got, Err((ErrorKind::Exhausted, false)), "{case}, {grant}");
            }
            for at in [0, spent / 3, spent / 2] {
                let (got, _, used) = run(u64::MAX, Some(before + at));
                assert_eq!(
                    got,
                    Err((ErrorKind::Cancelled, true)),
                    "{case}, stopped at {at}"
                );
                assert!(used < spent, "{case}, stopped at {at}: {used}");
            }
        }
    }
}

/// A plate 10 thick with `n` holes in a row, each a rim of a cone 2 deep over a bore of 2.
fn holed(n: u32, cx: &mut Cx<'_>) -> Brep {
    let on = |x: f64, z: f64| Frame::new(Point3::new(x, 5., z), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let size = [10. * f64::from(n), 10., 10.].map(mm);
    let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let mut b = scx_make::block(&at, size, cx).unwrap().body;
    for i in 0..n {
        let x = 10. * f64::from(i) + 5.;
        let bore = scx_make::cylinder(&on(x, -5.), mm(2.), mm(20.), cx).unwrap();
        let rim = scx_make::cone(&on(x, 8.), [mm(2.), mm(4.)], mm(2.), cx).unwrap();
        for tool in [&bore.body, &rim.body] {
            let op = scx_boolean::BooleanOp::Subtract;
            b = scx_boolean::boolean(&b, tool, op, cx).unwrap().body;
        }
    }
    b
}

/// The top lowered by 3 passes the rim of each hole. Decided, with work that grows as the holes do, and each grant short of it, and a
/// stop at any time, end as such.
#[test]
fn passing_rims_is_paid_for_and_grows_with_them() {
    let mut works = Vec::new();
    for n in [2, 8] {
        let body = on(u64::MAX, |cx| holed(n, cx));
        let top =
            |f: &scx_brep::Face<'_>| f.uses().all(|u| (u.start().point().z - 10.).abs() < 1e-9);
        let top = body.faces().find(top).unwrap().id();
        let asks = [(top, Goes::Out(-3.))];
        let picks = BTreeSet::from([top]);
        let look = |grant: u64, stop_after: Option<u64>| {
            let (mut budget, stop) = (scx_num::budget::Budget::new(grant), Stop::new());
            let mut meter = Meter::new(&mut budget, &stop);
            meter.stop_after = stop_after;
            let found = read(&body, (&asks, &picks), PastEnd::Stop, &mut meter);
            (
                found.map(|f| (f.places.len(), f.undecided.len())),
                budget.used(),
            )
        };
        let (found, whole) = look(u64::MAX, None);
        assert_eq!(found, Ok((0, 0)), "{n}");
        assert_eq!(look(whole, None).0, Ok((0, 0)));
        for grant in (0..whole)
            .step_by((whole / 97).max(1) as usize)
            .chain([whole - 1])
        {
            let e = look(grant, None).0.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{n}, {grant} of {whole}");
        }
        for k in 0..8 {
            let after = whole * k / 8;
            assert_eq!(
                look(u64::MAX, Some(after)).0,
                Err(LocalError::Stopped),
                "{n}, {after}"
            );
        }
        works.push(whole);
    }
    assert!(works[1] < 5 * works[0], "{works:?}");
}

/// A rational curve a hair off an arc is none: with its weight up by 9e-10, half way along it lies 2e-5 outside the circle of 100000 that its ends and
/// its corner have.
#[test]
fn a_curve_a_hair_off_an_arc_is_no_arc() {
    let c = 0.5_f64.sqrt();
    for r in [10., 1e5, 1e6] {
        for (w, arc) in [(c, true), (c + 9e-10, false), (c - 9e-10, false)] {
            let mut hull = vec![
                [r * c, -r * c, 0., 1.],
                [r * w / c, 0., 0., w],
                [r * c, r * c, 0., 1.],
            ];
            for turn in ["on", "back"] {
                let found = sweep::circle(&hull);
                assert_eq!(found.is_some(), arc, "{r}, {w}, {turn}");
                if let Some((middle, own)) = found {
                    assert!(
                        (middle - Point3::ORIGIN).length() <= 1e-13 * r,
                        "{middle:?}"
                    );
                    assert!((own - r).abs() <= 1e-13 * r, "{own}");
                }
                hull.reverse();
            }
        }
    }
}
