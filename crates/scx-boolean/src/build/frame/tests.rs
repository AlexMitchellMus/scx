// Written for solidcorex. Apache-2.0.
//! What two surfaces cost to compare, and where the reading ends early.

#![allow(clippy::unwrap_used)]

use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::Net;
use scx_surface::{Offset, Procedural};

use super::*;

/// A flat net of `n` by 2 points, the last of them `up` high.
fn net(n: u32, up: f64) -> Surface {
    let mut knots: Vec<f64> = (0..n).map(f64::from).collect();
    knots.insert(0, 0.0);
    knots.push(f64::from(n - 1));
    let mut points: Vec<[f64; 3]> = (0..n)
        .flat_map(|i| [0.0, 1.0].map(|y| [f64::from(i), y, 0.0]))
        .collect();
    points.last_mut().unwrap()[2] = up;
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(points.len() / 2, 2, points).unwrap(),
            None,
        )
        .unwrap(),
    ))
}

fn ask(a: &Surface, b: &Surface, limit: u64) -> (Result<bool, BooleanError>, u64) {
    let (mut budget, stop) = (Budget::new(limit), Stop::new());
    let got = same_surface(a, b, &mut Pace::new(&mut budget, &stop));
    (got, budget.used())
}

/// One net held twice is the same without a look; an equal copy, and one whose last point stands
/// `1e-8` off, are read to the end, a unit before each 64th of `n + 2` and 4 knots and `2n` points.
#[test]
fn a_net_is_compared_a_record_at_a_time() {
    for n in [1000, 2000] {
        let a = net(n, 0.0);
        let whole = u64::from(3 * n + 6) / 64;
        for (b, same, used) in [
            (a.clone(), true, 0),
            (net(n, 0.0), true, whole),
            (net(n, 1e-8), false, whole),
            (net(n + 1, 0.0), false, 0),
        ] {
            let (got, spent) = ask(&a, &b, u64::MAX);
            assert_eq!((got.unwrap(), spent), (same, used), "{n}");
            assert_eq!(a == b, same);
        }
        let copy = net(n, 0.0);
        for limit in [0, 1, whole - 1] {
            let got = ask(&a, &copy, limit).0.unwrap_err();
            assert_eq!(got.kind(), ErrorKind::Exhausted, "{limit} of {whole}");
        }
        assert!(ask(&a, &copy, whole).0.unwrap());
    }
}

/// The offset by 1 of a flat base of `n` by 2 points over the unit square, the last of them `up`
/// high, its net the square of 2 by 2 points at the height 1.
fn offset(n: u32, up: f64) -> Surface {
    let flat = |n: u32, z: f64, up: f64| {
        let at: Vec<f64> = (0..n).map(|i| f64::from(i) / f64::from(n - 1)).collect();
        let mut points: Vec<[f64; 3]> = at
            .iter()
            .flat_map(|&x| [0.0, 1.0].map(|y| [x, y, z]))
            .collect();
        points.last_mut().unwrap()[2] += up;
        let knots = [&[0.0][..], &at, &[1.0]].concat();
        NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(at.len(), 2, points).unwrap(),
            None,
        )
        .unwrap()
    };
    let made = Offset::from_net(
        Surface::Nurbs(Arc::new(flat(n, 0.0, up))),
        Length::from_mm(1.0),
        flat(2, 1.0, 0.0),
        1e-6,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    Surface::Procedural(Arc::new(Procedural::new(made.unwrap()).unwrap()))
}

/// A dense definition under a net of four points is never read, equal or parted by its last point:
/// one object is the same as itself, two objects are not, at no grant and with the stop set.
#[test]
fn a_definition_larger_than_its_net_is_not_read() {
    for n in [50, 100] {
        let a = offset(n, 0.0);
        for (b, same) in [
            (a.clone(), true),
            (offset(n, 0.0), false),
            (offset(n, 1e-9), false),
        ] {
            let (mut budget, stop) = (Budget::new(0), Stop::new());
            stop.set();
            let got = same_surface(&a, &b, &mut Pace::new(&mut budget, &stop));
            assert_eq!((got.unwrap(), budget.used()), (same, 0), "{n}");
        }
        assert!(a == offset(n, 0.0) && a != offset(n, 1e-9));
    }
}

/// A record that sets the stop when it is the `at`th compared.
struct Late<'a>(&'a Stop, &'a AtomicUsize, usize);

impl PartialEq for Late<'_> {
    fn eq(&self, _: &Self) -> bool {
        if self.1.fetch_add(1, Relaxed) + 1 == self.2 {
            self.0.set();
        }
        true
    }
}

/// A stop that comes while a net is compared ends that within one block.
#[test]
fn a_late_stop_ends_a_comparison_within_a_block() {
    let (stop, seen, mut budget) = (Stop::new(), AtomicUsize::new(0), Budget::unlimited());
    let list: Vec<Late<'_>> = (0..5000).map(|_| Late(&stop, &seen, 3000)).collect();
    let got = same(&list, &list, &mut Pace::new(&mut budget, &stop));
    assert_eq!(got.unwrap_err().kind(), ErrorKind::Cancelled);
    assert_eq!((seen.load(Relaxed), budget.used()), (3008, 47));
}
