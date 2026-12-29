// Written for solidcorex. Apache-2.0.
//! PF11682: a pocket's floor raised and joined where the pocket's round wall leans by less than
//! the resolution over its depth. The post raised from the floor stands upright, so the two walls
//! are one within the resolution over the pocket's depth and part beyond it only higher up, where
//! the pocket's wall has ended. The join is one closed solid with no film beside the post.
//!
//! The truth is the outline's area times the heights: a leaning cylinder's level cuts all have
//! the same area to the square of the lean. The film closed between the walls is no wider than
//! the resolution, so it is worth no more than the outline's length times the depth times that.
//! PF11914 is the same shape: a blind hole that leans and an upright boss joined from its floor.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// A square plate and the round pocket in the middle of it, in mm.
#[derive(Clone, Copy, Debug)]
struct Sizes {
    side: f64,
    high: f64,
    deep: f64,
    r: f64,
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, what: &str) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let found = scx_check::check(&made.body, &mut cx, Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    made.body
}

impl Sizes {
    fn slab(self, from: f64, high: f64) -> Brep {
        let on = Frame::new(Point3::new(0.0, 0.0, from), Vec3::Z, Vec3::X).unwrap();
        block(
            &on,
            [self.side, self.side, high].map(mm),
            &Document::default(),
        )
        .unwrap()
        .body
    }

    /// A cylinder of the pocket's radius whose axis passes the middle of its floor, leaning by
    /// `lean` along `way`, from `below` under the floor.
    fn rod(self, lean: f64, way: Vec3, below: f64, high: f64) -> Brep {
        let mid = 0.5 * self.side;
        let floor = Point3::new(mid, mid, self.high - self.deep);
        let z = Vec3::Z + way * lean;
        let on = Frame::new(floor - z * below, z, way - Vec3::Z * lean).unwrap();
        cylinder(&on, mm(self.r), mm(high), &Document::default())
            .unwrap()
            .body
    }
}

/// A plate of 20, one 200 across with a shallow pocket and one of 0.6, whose walls are one within
/// 1e-6 only ([`scx_num::tol::zone_for_size`]); leaning along, square to and aslant of the plate.
/// What the join leaves out is said by its record: the crescent the leaning wall takes from the
/// plate beside the post, `r * lean * deep^2`.
#[test]
fn a_floor_raised_between_walls_that_lean_by_a_hair_joins_as_one_solid() {
    let sizes = |side, high, deep, r| Sizes {
        side,
        high,
        deep,
        r,
    };
    for (s, leans) in [
        (sizes(20.0, 6.0, 1.0, 3.0), [0.0, 1e-6, 5e-6, 9e-6]),
        (sizes(200.0, 10.0, 0.5, 30.0), [0.0, 1e-6, 1e-5, 1.9e-5]),
        (sizes(0.6, 0.2, 0.05, 0.1), [0.0, 1e-6, 1e-5, 1.9e-5]),
    ] {
        for lean in leans {
            for way in [Vec3::X, Vec3::Y, Vec3::X * -0.8 + Vec3::Y * -0.6] {
                raised(s, lean, way);
            }
        }
    }
}

fn raised(s: Sizes, lean: f64, way: Vec3) {
    let area = PI * s.r * s.r;
    let film = 2.0 * PI * s.r * s.deep * Document::default().resolution().zone().mm();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let what = format!("{s:?}, {proofs:?}, lean {lean:e} along {way:?}");
        let tool = run(
            &s.rod(lean, way, s.deep, 4.0 * s.deep),
            &s.slab(s.high - s.deep, 2.0 * s.deep),
            BooleanOp::Intersect,
            proofs,
            &what,
        );
        let plate = run(
            &s.slab(0.0, s.high),
            &tool,
            BooleanOp::Subtract,
            proofs,
            &what,
        );
        for up in [2.0 * s.deep, 5.0 * s.deep] {
            let post = s.rod(0.0, way, 0.0, up);
            for (a, b) in [(&plate, &post), (&post, &plate)] {
                let what = format!("{what}, raised {up}");
                let made = run(a, b, BooleanOp::Union, proofs, &what);
                assert_eq!(made.lumps().count(), 1, "{what}: lumps");
                assert_eq!(made.faces().count(), 8, "{what}: faces");
                let volume = scx_mass::volume(
                    &made,
                    scx_mass::RelAccuracy::new(1e-12).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let want = s.side * s.side * s.high + area * (up - s.deep);
                assert!((volume - want).abs() <= film, "{what}: {volume} for {want}");
                let said: f64 = made.removed().iter().map(|x| x.bound).sum();
                assert!(
                    said >= s.r * lean * s.deep * s.deep,
                    "{what}: {said:e} said to be left out"
                );
            }
        }
    }
}

/// PF12137: a pin through a plate 1.5 thick, flush below and 100 long, leaning 1e-7 or 1e-6 in a hole
/// 2e-6 wider or narrower than it. The walls stand within 3.5e-6 of each other wherever both are, so the
/// pin fills the hole: one solid, a plain pin's length less the plate, whichever comes first. The join
/// was refused (`NonManifold`) where the pin is the narrower one and comes in one of the two orders, the
/// pin standing in a gap all round that no edge closes.
#[test]
fn a_pin_that_leans_by_a_hair_in_a_hole_a_hair_wider_joins_in_either_order() {
    let s = Sizes {
        side: 12.0,
        high: 1.5,
        deep: 1.5,
        r: 2.0,
    };
    let volume = |b: &Brep| {
        let good = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let v = scx_mass::volume(b, good, &mut scratch, &mut budget, &Stop::new());
        v.unwrap().value
    };
    let long = 100.0;
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let hole = s.rod(0.0, Vec3::X, 1.0, 3.5);
        let plate = run(
            &s.slab(0.0, 1.5),
            &hole,
            BooleanOp::Subtract,
            proofs,
            "plate",
        );
        for lean in [1e-7, 1e-6] {
            for wider in [-2e-6, 2e-6] {
                let pin = Sizes {
                    r: s.r + wider,
                    ..s
                };
                let post = pin.rod(lean, Vec3::X, 0.0, long);
                for (a, b) in [(&plate, &post), (&post, &plate)] {
                    let what = format!("{proofs:?}, lean {lean:e}, {wider:e} wider");
                    let made = run(a, b, BooleanOp::Union, proofs, &what);
                    assert_eq!(made.lumps().count(), 1, "{what}: lumps");
                    assert_eq!(made.faces().count(), 8, "{what}: faces");
                    let want = s.side * s.side * 1.5 + PI * pin.r * pin.r * (long - 1.5);
                    let film = 2.0 * PI * s.r * 1.5 * (wider.abs() + lean * 1.5) * 1.01;
                    let got = volume(&made);
                    assert!((got - want).abs() <= film, "{what}: {got} for {want}");
                }
            }
        }
    }
}

/// PF12137: a pin cut from the plate whose hole it fills, or the plate from the pin, where the walls lean
/// by a hair and stay within the resolution. What the exact cut would take between them is thinner than
/// that and stays, and the result says so with a bound no less than what the volume is off by. The pin is
/// wider all round (the gap is a ring, `pi (R^2 - r^2)` by the thickness), or wider on one side by the
/// height only.
#[test]
fn a_cut_that_leaves_a_hair_between_leaning_walls_says_so() {
    let s = Sizes {
        side: 12.0,
        high: 1.5,
        deep: 1.5,
        r: 2.0,
    };
    let zone = Document::default().resolution().zone().mm();
    let volume = |b: &Brep| {
        let good = scx_mass::RelAccuracy::new(1e-12).unwrap();
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let v = scx_mass::volume(b, good, &mut scratch, &mut budget, &Stop::new());
        v.unwrap().value
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let hole = s.rod(0.0, Vec3::X, 1.0, 3.5);
        let plate = run(
            &s.slab(0.0, 1.5),
            &hole,
            BooleanOp::Subtract,
            proofs,
            "plate",
        );
        for (lean, wider) in [(1e-6, 2e-6), (1e-7, 2e-6), (4e-6, 1e-6), (4e-6, -1e-6)] {
            for way in [Vec3::X, Vec3::X * -1.0, Vec3::Y] {
                let pin = Sizes {
                    r: s.r + wider,
                    ..s
                };
                let post = pin.rod(lean, way, 50.0, 100.0);
                let ring = PI * (pin.r * pin.r - s.r * s.r) * 1.5;
                // What of the pin is outside the hole, at height `z`: `lean z cos t + wider` where
                // that is over nothing, by the round.
                let steps = 400_u32;
                let mut outside = 0.0;
                for i in 0..steps {
                    let z = 1.5 * (f64::from(i) + 0.5) / f64::from(steps);
                    for k in 0..steps {
                        let t = 2.0 * PI * (f64::from(k) + 0.5) / f64::from(steps);
                        outside += (lean * z * scx_num::fmath::cos(t) + wider).max(0.0);
                    }
                }
                outside *= 2.0 * PI * s.r * 1.5 / f64::from(steps * steps);
                if wider > 1.5 * lean {
                    assert!(
                        (outside - ring).abs() <= 1e-3 * ring,
                        "{outside} for {ring}"
                    );
                }
                for (a, b, want) in [
                    (&plate, &post, volume(&plate) - outside),
                    (&post, &plate, volume(&post) - outside),
                ] {
                    let what = format!("{proofs:?}, lean {lean:e} along {way:?}, {wider:e} wider");
                    let made = run(a, b, BooleanOp::Subtract, proofs, &what);
                    let off = (volume(&made) - want).abs();
                    let said: f64 = made.removed().iter().map(|x| x.bound).sum();
                    // (the volumes themselves are read to 1e-12 of 1300)
                    assert!(off <= said + 1e-8, "{what}: {off:e} off, {said:e} said");
                    let most = 2.0 * PI * s.r * 1.5 * zone;
                    assert!(off <= most, "{what}: {off:e} off");
                    // (the bound counts the room it leaves beside the walls, three times as much in all)
                    assert!(said <= 4.0 * most, "{what}: {said:e} said for {most:e}");
                    assert!(
                        made.removed().iter().all(|x| x.owed.is_none()),
                        "{what}: {:?}",
                        made.removed()
                    );
                }
            }
        }
    }
}
