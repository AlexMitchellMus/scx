// Written for solidcorex. Apache-2.0.
//! The bands of a thread as they are planned and proved, on two flanks given as sweeps
//! (row `PF10713`): what little room, a short budget and a stop do, and that each flank answers for
//! its own nets. Whole shells are in `tests/thread_bands.rs`.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Definition, Generator, Motion, Procedural, Screw, Sweep};

use super::*;

/// The flank from the radius `inner` to 3, `rise` a millimetre of radius going inwards, `up` or
/// down from the middle, swept by three turns of pitch 1; and the way it grows.
fn flank(up: f64, inner: f64, rise: f64) -> (FlankLine, f64) {
    let screw = Screw::stationed(
        Point3::ORIGIN,
        Vec3::Z.normalized().unwrap(),
        1.0,
        None,
        (0..=30).map(|i| TAU * f64::from(i) / 10.0).collect(),
    )
    .unwrap();
    let at = |r: f64| Point3::new(r, 0.0, up * (0.0625 + (3.0 - r) * rise));
    let (from, to) = (at(3.0), at(inner));
    let line = Generator::Line {
        origin: from,
        direction: to - from,
    };
    let sweep = Sweep::from_generator(
        &line,
        Extent1d::new(0.0, 1.0).unwrap(),
        Motion::Screw(screw),
    )
    .unwrap();
    let made = Procedural::new(Definition::Sweep(sweep)).unwrap();
    let line = FlankLine::of(&Surface::Procedural(Arc::new(made))).unwrap();
    let along = Vec3::Z * (1.0 / TAU) + Vec3::Z.cross(from - Point3::ORIGIN);
    let grows = (along.cross(to - from).z * up).signum();
    (line, grows)
}

/// A groove in a bore of 2.4585 grown by `wall`, each flank with an inner end and a net gap of its
/// own, in either order.
fn thread(rise: f64, wall: f64, inner: [f64; 2], net: [f64; 2], exchanged: bool) -> Thread {
    let (low, high) = (flank(-1.0, inner[0], rise), flank(1.0, inner[1], rise));
    let radii = [2.4585 + wall, 3.0 + wall];
    let slack = |line: &FlankLine, net: f64| allowed(line, Gaps { input: net, net }, radii[1], 0.0);
    let mut of = [
        ((&low.0, low.1), slack(&low.0, net[0])),
        ((&high.0, high.1), slack(&high.0, net[1])),
    ];
    if exchanged {
        of.reverse();
    }
    Thread {
        groove: ThreadGroove::new(of.map(|x| x.0)).unwrap(),
        radii,
        wall,
        slack: of.map(|x| x.1),
    }
}

const FLANKS: [FaceId; 2] = [FaceId::from_raw(1), FaceId::from_raw(2)];

/// How many bands, `None` where none are proved.
fn count(thread: &Thread, budget: &mut Budget, stop: &Stop) -> Result<Option<usize>, Halted> {
    let read = thread.turns(FLANKS, &mut Work { budget, stop })?;
    Ok(read.map(|t| match t {
        Turns::Apart => 1,
        Turns::Meet { bands, .. } => bands.moves().count(),
    }))
}

const M6: f64 = 0.577_350_269_189_625_8;

#[test]
fn a_thread_with_next_to_no_room_plans_no_bands_and_stores_none() {
    let stop = Stop::new();
    let (mut most, mut declined) = (0, false);
    // From the M6 flank to one so flat that the groove's widths differ by all of the pitch.
    for i in 0..=60 {
        let rise = M6 + (0.923 - M6) * (1.0 - fmath::powi(0.5, i));
        let t = thread(rise, 1.2, [2.3; 2], [0.0; 2], false);
        let mut budget = Budget::unlimited();
        match count(&t, &mut budget, &stop).unwrap() {
            Some(n) => most = most.max(n),
            None => declined = true,
        }
        assert!(budget.used() < 2_000_000, "{i}: {}", budget.used());
    }
    assert!(most > 5 && most <= 64 && declined, "{most} {declined}");
}

#[test]
fn a_short_grant_and_a_stop_end_the_plan() {
    let t = thread(M6, 1.2, [2.3; 2], [0.0; 2], false);
    let mut whole = Budget::unlimited();
    assert_eq!(count(&t, &mut whole, &Stop::new()).unwrap(), Some(5));
    for part in [0, 1, whole.used() / 4, whole.used() / 2, whole.used() - 1] {
        let got = count(&t, &mut Budget::new(part), &Stop::new());
        assert!(matches!(got, Err(Halted::Exhausted(_))), "{part}: {got:?}");
    }
    let stop = Stop::new();
    stop.set();
    let got = count(&t, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(Halted::Stopped)), "{got:?}");
}

/// The flank whose line comes nearer the axis is off by more, whichever of the two it is and in
/// whichever order the faces come.
#[test]
fn each_flank_answers_for_its_own_nets_in_either_order() {
    let stop = Stop::new();
    let mut seen = BTreeSet::new();
    for step in 0..=20 {
        let net = 1.0e-3 * f64::from(step);
        for (inner, net) in [
            ([2.3, 1.2], [net, net]),
            ([1.2, 2.3], [net, net]),
            ([2.3, 1.2], [0.0, net]),
        ] {
            let of = [false, true].map(|exchanged| {
                let t = thread(M6, 1.2, inner, net, exchanged);
                count(&t, &mut Budget::unlimited(), &stop).unwrap()
            });
            assert_eq!(of[0], of[1], "{inner:?} {net:?}");
            seen.insert(of[0]);
        }
    }
    assert_eq!(seen, BTreeSet::from([None, Some(5)]));
    let far = 4.2;
    let gaps = Gaps {
        input: 1.0,
        net: 1.0,
    };
    let [near, out] = [1.2, 2.3].map(|inner| allowed(&flank(1.0, inner, M6).0, gaps, far, 0.5));
    assert!((near - (2.5 + far / 1.2)).abs() < 1e-12 && (out - (2.5 + far / 2.3)).abs() < 1e-12);
}
