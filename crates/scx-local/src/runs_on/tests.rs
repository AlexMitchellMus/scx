// Written for solidcorex. Apache-2.0.
//! What the reading of a passed corner spends, and what is left of it where its grant ends early.
use super::*;
use crate::{Motion, move_faces};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The upright prism with `n` sides round `(x, y)`, from z `lo` to `hi`.
fn prism(n: usize, [x, y]: [f64; 2], r: f64, lo: f64, hi: f64, cx: &mut Cx<'_>) -> Brep {
    let ring = |z: f64| {
        (0..n).map(move |i| {
            let (sin, cos) = scx_num::fmath::sin_cos(core::f64::consts::TAU * i as f64 / n as f64);
            Point3::new(x + r * cos, y + r * sin, z)
        })
    };
    let corners: Vec<Point3> = ring(lo).chain(ring(hi)).collect();
    let mut rings = vec![(0..n).rev().collect(), (n..2 * n).collect::<Vec<_>>()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    scx_make::polyhedron(&corners, &rings, cx).unwrap().body
}

fn between(a: [f64; 3], b: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(a[0], a[1], a[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [b[0] - a[0], b[1] - a[1], b[2] - a[2]].map(Length::from_mm);
    scx_make::block(&at, size, cx).unwrap().body
}

fn facing(body: &Brep, n: Vec3, z: f64) -> FaceId {
    let n = n * (1. / n.length());
    let on = |f: &Face<'_>| {
        f.outward_flat()
            .is_some_and(|(_, m)| (m - n).length() < 1e-9)
            && f.uses().any(|u| (u.start().point().z - z).abs() < 1e-9)
    };
    body.faces().find(on).unwrap().id()
}

fn spent(e: &LocalError) -> bool {
    e.kind() == ErrorKind::Exhausted
}

/// A slope `z = 1.5 y - 11` in half of a plate, raised by 8 past the plate's top, which is said; and then a
/// post of 200 sides on the plate, asked for after it. Wherever the grant ends, a lip that was found stays said,
/// and the face not read to the end is named. A set stop is passed on.
#[test]
fn a_known_lip_outlives_a_costly_pick() {
    with_cx(|cx| {
        let plate = between([-20., -20., 0.], [20., 20., 20.], cx);
        let corner = |x: f64, y: f64| Point3::new(x, y, 1.5 * y - 11.);
        // The stock over the slope: a prism along x with its section in y and z.
        let section = [
            corner(0., -10.),
            corner(0., 26.),
            Point3::new(0., -10., 60.),
        ];
        let far = section.map(|p| p + Vec3::X * 30.);
        let corners: Vec<Point3> = section.into_iter().chain(far).collect();
        let rings = [
            vec![2, 1, 0],
            vec![3, 4, 5],
            vec![0, 1, 4, 3],
            vec![1, 2, 5, 4],
            vec![2, 0, 3, 5],
        ];
        let off = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        let body = boolean(&plate, &off, BooleanOp::Subtract, cx).unwrap().body;
        let post = prism(200, [-10., 0.], 5., 20., 25., cx);
        let body = boolean(&body, &post, BooleanOp::Union, cx).unwrap().body;
        let slope = facing(&body, Vec3::new(0., -1.5, 1.), 19.);
        let (top, end) = (facing(&body, Vec3::Z, 20.), facing(&body, Vec3::Z, 25.));
        let up = Goes::By(Vec3::Z * 8.);
        let made = move_faces(&body, &[slope], Motion::Translate(Vec3::Z * 8.), cx).unwrap();
        let asks = [(slope, up), (end, Goes::By(-Vec3::Z))];
        let said = |grant: u64| {
            let mut bare = made.clone();
            bare.report.warnings.clear();
            let done = say_within(bare, &body, &asks, grant, cx.stop).unwrap();
            let mut lip = false;
            let mut unread = None;
            for w in done.report.warnings {
                match w.kind {
                    WarningKind::EndRunsOn { beside } => {
                        assert_eq!((w.entity, beside), (Entity::Face(slope), top));
                        lip = true;
                    }
                    WarningKind::EndRunsOnUnread => unread = Some(w.entity),
                    k => panic!("{k:?}"),
                }
            }
            (lip, unread)
        };
        let mut seen = BTreeSet::new();
        for grant in (0..600).chain((600..GRANT).step_by(100)) {
            let (lip, unread) = said(grant);
            assert!(lip || unread == Some(Entity::Face(slope)), "{grant}");
            seen.insert((lip, unread));
        }
        // The grant ended before the lip, after it in the same face, in the other face, and nowhere.
        assert_eq!(
            seen,
            BTreeSet::from([
                (false, Some(Entity::Face(slope))),
                (true, Some(Entity::Face(slope))),
                (true, Some(Entity::Face(end))),
                (true, None)
            ])
        );
        let stop = Stop::new();
        stop.set();
        let stopped = say_within(made.clone(), &body, &asks, GRANT, &stop);
        assert!(matches!(stopped, Err(LocalError::Stopped)));
    });
}

/// The route's reading of a prism of 1,000 sides: its end pushed in, and every side pushed in, each a miss. It
/// goes with the corners, not with their square, and is paid for as it goes: a grant one short is
/// refused, and a stop is passed on. An end of a block costs the same for each corner.
#[test]
fn a_miss_on_a_large_face_is_paid_for_by_its_corners() {
    with_cx(|cx| {
        let block = between([0.; 3], [20.; 3], cx);
        let top = [(facing(&block, Vec3::Z, 20.), Goes::Out(-1.))];
        let (mut four, stop) = (Budget::unlimited(), Stop::new());
        assert!(!only_a_lip(&block, &top, &mut Meter::new(&mut four, &stop)).unwrap());
        assert!(four.used() < 4 * 45, "{}", four.used());
        let n = 1000;
        let body = prism(n, [0., 0.], 50., 0., 20., cx);
        let end = [(facing(&body, Vec3::Z, 20.), Goes::Out(-1.))];
        let flat = |f: &Face<'_>| f.outward_flat().unwrap().1.z.abs() > 0.5;
        let sides: Vec<_> = body
            .faces()
            .filter(|f| !flat(f))
            .map(|f| (f.id(), Goes::Out(-1.)))
            .collect();
        assert_eq!(sides.len(), n);
        for (asks, each) in [(&end[..], 45), (&sides[..], 60)] {
            let mut all = Budget::unlimited();
            let stop = Stop::new();
            assert!(!only_a_lip(&body, asks, &mut Meter::new(&mut all, &stop)).unwrap());
            assert!(all.used() < each * n as u64, "{}", all.used());
            for grant in [0, 1, all.used() / 2, all.used() - 1] {
                let mut short = Budget::new(grant);
                let e = only_a_lip(&body, asks, &mut Meter::new(&mut short, &stop)).unwrap_err();
                assert!(spent(&e) && short.used() <= grant + 1000, "{e:?}");
            }
            stop.set();
            let e = only_a_lip(&body, asks, &mut Meter::new(&mut all, &stop)).unwrap_err();
            assert!(matches!(e, LocalError::Stopped));
        }
    });
}

/// Three faces behind the corners of one held face, each level with the next and the first not with the last. The end
/// goes on up from the first and the second, and comes down to the last: that one lies wide for the second alone,
/// whichever of the three is known first.
#[test]
fn faces_level_with_a_third_are_not_taken_for_level() {
    let zone = 1e-5;
    let offs = [0.0, 0.75 * zone, 1.5 * zone];
    let comes = [(0.0, true), (2.0, true), (3.0, false)].map(|(at, up)| Contact { at, up });
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        // The face `k` goes by the name `order[k]`, and names are met in their order.
        let mut known: BTreeMap<usize, Reached> = BTreeMap::new();
        let mut off = [0.0_f64; 3];
        for ((name, c), o) in order.into_iter().zip(comes).zip(offs) {
            known.entry(name).or_default().note(c);
            off[name] = o;
        }
        let level = |a: usize, b: usize| Ok((off[a] - off[b]).abs() <= zone);
        let wide = [0, 1, 2].map(|k| lies_wide(order[k], comes[k], &known, zone, level).unwrap());
        assert_eq!(wide, [false, true, true], "{order:?}");
    }
}
