// Written for solidcorex. Apache-2.0.
//! The search for where along a path a profile is drawn (row `PF11954`): its work and its stops.
#![allow(clippy::unwrap_used)]

use scx_num::budget::Stopped;
use scx_num::units::Resolution;

use super::*;

/// A closed path that crosses the plane `y = 0` on each of its first `n` pieces, going to and fro,
/// and comes back below it.
fn zigzag(n: u32) -> Path {
    let mut at = vec![Point3::ORIGIN];
    for i in 1..=n {
        let y = if i % 2 == 1 { 10.0 } else { -10.0 };
        at.push(Point3::new(10.0 * f64::from(i), y, 0.0));
    }
    at.push(Point3::new(10.0 * f64::from(n), -30.0, 0.0));
    at.push(Point3::new(0.0, -30.0, 0.0));
    at.push(Point3::ORIGIN);
    let lines: Vec<Piece> = (at.iter().zip(at.iter().skip(1)))
        .map(|(&from, &to)| Piece::Line { from, to })
        .collect();
    Path::new(&lines, Resolution::DEFAULT).unwrap()
}

fn square() -> Polycurve {
    let at = [[-0.2, -0.2], [0.2, -0.2], [0.2, 0.2], [-0.2, 0.2]].map(|[x, y]| Point2::new(x, y));
    let sides = at.iter().zip(at.iter().cycle().skip(1));
    let sides = sides.map(|(a, b)| Segment::line(*a, *b)).collect();
    Polycurve::new(sides, Resolution::DEFAULT).unwrap()
}

/// The search for [`square`] in the plane `y = 0` at `x`, `pay` asked for its work.
fn search(path: &Path, x: f64, pay: Pay<'_>) -> Result<Option<Moved>, MakeError> {
    let plane = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
    let zone = Resolution::DEFAULT.zone().mm();
    let how = (Beside::Stays, true);
    carried_back(Profile::Chain(&square()), &plane, path, zone, how, pay)
}

#[test]
fn a_path_is_read_once_however_often_it_crosses_the_plane() {
    for n in [64, 128, 256, 512, 992] {
        let path = zigzag(n);
        let pieces = path.joints().count();
        // at the start, which is chosen without a walk, and near the far end
        for (x, walks) in [(0.0, 1), (10.0 * f64::from(n) - 5.0, 2)] {
            let mut paid = 0;
            let mut pay = |work: usize| {
                paid += work;
                Ok(())
            };
            search(&path, x, &mut pay).unwrap();
            assert_eq!(paid, 4 + walks * pieces, "{n} pieces from {x}");
        }
    }
}

#[test]
fn a_stop_during_the_search_ends_it() {
    let path = zigzag(992);
    let run = |stop_at: usize| {
        let mut asked = 0;
        let mut pay = |_| {
            asked += 1;
            if asked == stop_at {
                Err(Stopped.into())
            } else {
                Ok(())
            }
        };
        let made = search(&path, 9915.0, &mut pay).map(|_| ());
        (made, asked)
    };
    let (made, steps) = run(usize::MAX);
    assert!(made.is_ok() && steps > 10, "{made:?} in {steps}");
    for k in 1..=steps {
        assert_eq!(run(k), (Err(MakeError::Stopped(Stopped)), k));
    }
}

#[test]
fn of_two_crossings_equally_near_the_start_is_taken_else_the_first() {
    // legs up at 40, down at 10, up at -10 and down at -40, joined above and below
    let at = [
        [40.0, 0.0],
        [40.0, 30.0],
        [10.0, 30.0],
        [10.0, -10.0],
        [-10.0, -10.0],
        [-10.0, 30.0],
        [-40.0, 30.0],
        [-40.0, -30.0],
        [40.0, -30.0],
        [40.0, 0.0],
    ]
    .map(|[x, y]| Point3::new(x, y, 0.0));
    let lines: Vec<Piece> = (at.iter().zip(at.iter().skip(1)))
        .map(|(&from, &to)| Piece::Line { from, to })
        .collect();
    let path = Path::new(&lines, Resolution::DEFAULT).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let zone = Resolution::DEFAULT.zone().mm();
    let found = |x: f64| {
        let q = Point3::new(x, 0.0, 0.0);
        let (f, d) = nearest_crossing(&path, &plane, q, zone, &mut |_| Ok(()))
            .unwrap()
            .unwrap();
        (f * path.length(), d)
    };
    // midway between 10 and -10, and a hair to either side within the resolution
    for x in [0.0, 1e-9, -1e-9] {
        let (along, d) = found(x);
        assert!(
            (along - 90.0).abs() < 1e-9 && (d - 10.0).abs() < 1e-8,
            "{x}: {along} {d}"
        );
    }
    assert!((found(-1.0).0 - 130.0).abs() < 1e-9);
    // midway between the start's leg and the next
    assert!(found(25.0).0.abs() < 1e-9);
}
