// Written for solidcorex. Apache-2.0.
//! The pin's boolean bare and as SolidCraft runs it ([`scx_lab_pin::booleans`]), on the plates of
//! tangency-labs/solidcraft#37335: a spline side that dips through a box's top and runs flush with
//! it nearby. The volumes wanted are integrals of the side's own polynomial, not a kernel's.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_lab_pin::booleans::{self, Refusal};
use solidcore_ops as ops;
use solidcore_ops::Body;
use solidcore_ops::boolean::BooleanOp;
use solidcore_ops::check::CheckLevel;
use solidcore_ops::sweep::{Curve, DraftCorner, extrude};

fn prism(curves: &[Curve], height: f64) -> Body {
    let up = [0.0, 0.0, 1.0];
    extrude(curves, up, height, 0.0, DraftCorner::default(), true).unwrap()
}

fn chain(points: &[[f64; 3]]) -> Vec<Curve> {
    let line = |w: &[[f64; 3]]| Curve::Line {
        start: w[0],
        end: w[1],
    };
    points.windows(2).map(line).collect()
}

/// A plate `height` thick from y = 3 down to a spline of `degree` with its poles at x = 0, 1, 2, ...
/// and uniform knots, at y = 0 but for the poles `off`.
fn plate(n: u32, degree: u32, off: &[(usize, f64)], height: f64) -> Body {
    let mut points: Vec<[f64; 4]> = (0..n).map(|x| [f64::from(x), 0.0, 0.0, 1.0]).collect();
    for &(i, y) in off {
        points[i][1] = y;
    }
    let (first, last) = (points[0], points[points.len() - 1]);
    let knots = (0..=n + degree)
        .map(|k| f64::from(k.clamp(degree, n) - degree))
        .collect();
    let mut curves = vec![Curve::Nurbs {
        degree: degree as usize,
        points,
        knots,
    }];
    curves.extend(chain(&[
        [last[0], last[1], 0.0],
        [last[0], 3.0, 0.0],
        [first[0], 3.0, 0.0],
        [first[0], first[1], 0.0],
    ]));
    prism(&curves, height)
}

/// The box under y = 0, from (-1, -5, -1) to (`x`, 0, `z`).
fn under(x: f64, z: f64) -> Body {
    let ring = [
        [-1.0, -5.0, -1.0],
        [x, -5.0, -1.0],
        [x, 0.0, -1.0],
        [-1.0, 0.0, -1.0],
        [-1.0, -5.0, -1.0],
    ];
    prism(&chain(&ring), z + 1.0)
}

/// `body` as its record gives it, as SolidCraft imports a boolean's operands.
fn read_back(body: &Body) -> Body {
    let (record, _) = body.to_record().unwrap();
    Body::from_record(&record, true).unwrap().0
}

/// What SolidCraft's boolean is to give.
enum Held {
    /// A valid body of this volume, within the tolerance.
    Volume(f64, f64),
    /// A refusal.
    Refused,
}

/// Four overlaps and cuts where the bare call gives a body its own check passes and whose volume
/// is wrong: the first low rise is then built right and the second dip refused, as the
/// application's tests (`flush_side_that_dips.rs`) ask. The other low rise is nearer but still
/// 0.00108 mm3 short of 0.143195 (docs/12 `pin-low-rise-gap-left-out`). Of the plate that dips
/// between two flush runs the overlap is right both ways, and the cut, whose bare body fails the
/// check, is refused.
#[test]
fn solidcrafts_boolean_is_not_the_bare_one_on_the_plates_of_37335() {
    use BooleanOp::{Intersect, Subtract};
    ops::session::set_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied()).unwrap();
    let low = -0.035_721_324_735_526_33;
    let dip = -0.006_041_811_619_078_899;
    let first = [
        (0, low),
        (1, low),
        (9, 0.006_879_887_058_081_202_5),
        (10, -0.3),
    ];
    let second = [(0, -0.01), (1, -0.01), (9, 0.02), (10, -0.3)];
    let twice = [
        (0, dip),
        (1, dip),
        (5, 0.002_859_669_353_450_010_6),
        (6, -0.081_390_317_665_073_35),
    ];
    let sides = [(3, 0.1), (4, -0.5)];
    let (low_a, low_b) = (plate(14, 5, &first, 0.5), plate(14, 4, &second, 0.5));
    let (dip_a, side_a) = (plate(16, 5, &twice, 8.0), plate(15, 5, &sides, 2.0));
    let (low_box, dip_box, side_box) = (under(14.0, 1.5), under(16.0, 9.0), under(15.0, 3.0));
    let near = |want| Held::Volume(want, 2e-4);
    for (what, a, b, op, bare, held) in [
        (
            "rise 0.0003",
            &low_a,
            &low_box,
            Intersect,
            0.140_438,
            near(0.168_395),
        ),
        (
            "rise 0.0033",
            &low_b,
            &low_box,
            Intersect,
            0.135_481,
            near(0.142_115),
        ),
        (
            "dip, overlap",
            &dip_a,
            &dip_box,
            Intersect,
            0.075_346,
            Held::Refused,
        ),
        (
            "dip, cut",
            &dip_a,
            &dip_box,
            Subtract,
            360.629_870,
            Held::Refused,
        ),
        (
            "sides, overlap",
            &side_a,
            &side_box,
            Intersect,
            0.798_992,
            near(0.798_992),
        ),
        (
            "sides, cut",
            &side_a,
            &side_box,
            Subtract,
            83.986_053,
            Held::Refused,
        ),
    ] {
        let made = ops::boolean::boolean(a.copy().unwrap(), b.copy().unwrap(), op);
        let v = made.unwrap().unwrap().volume(1e-9).unwrap();
        assert!((v - bare).abs() < 1e-5, "{what}, bare: {v}");
        let made = booleans::boolean(&read_back(a), &read_back(b), op);
        match (made, held) {
            (Ok(Some(body)), Held::Volume(want, tol)) => {
                let v = body.volume(1e-9).unwrap();
                assert!((v - want).abs() < tol, "{what}: {v}");
                let failures = body.check(CheckLevel::All).unwrap().failures;
                assert_eq!(failures, 0, "{what}");
            }
            (Err(Refusal::Pin(_) | Refusal::Refuted), Held::Refused) => {}
            (made, _) => panic!("{what}: built {}", matches!(made, Ok(Some(_)))),
        }
    }
}
