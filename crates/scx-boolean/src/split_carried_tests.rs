// Written for solidcorex. Apache-2.0.
//! Which sides of a sheet end in the body ([`sides_in_material`]) is paid for by the body's own
//! length and stops.
#![allow(clippy::unwrap_used)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_testkit::bodies::made::{Region as Profile, Segment, Span, extrude};

use super::*;

/// A prism of `n` sides about (12, 9), 30 to its corners, z 0 to 10.
fn prism(n: u32) -> Brep {
    let doc = Document::default();
    let corner = |i: u32| {
        let at = TAU * f64::from(i % n) / f64::from(n);
        Point2::new(12.0 + 30.0 * fmath::cos(at), 9.0 + 30.0 * fmath::sin(at))
    };
    let sides = (0..n)
        .map(|i| Segment::line(corner(i), corner(i + 1)))
        .collect();
    let profile = Profile::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    extrude(&profile, &Frame::WORLD, span, &doc).unwrap().body
}

/// A cubic step from (6, 8) to (18, 11), z 3 to 7: all of it inside the prism.
fn step() -> Surface {
    let rows = [[6.0, 8.0], [10.0, 8.0], [14.0, 11.0], [18.0, 11.0]];
    let points = rows.iter().flat_map(|&[x, y]| [[x, y, 3.0], [x, y, 7.0]]);
    let n = NurbsSurface::new(
        KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, points.collect()).unwrap(),
        None,
    );
    Surface::Nurbs(Arc::new(n.unwrap()))
}

#[test]
fn the_walk_over_a_long_body_is_paid_for_and_stops() {
    let walked = |n: u32| {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let body = prism(n);
        let (sheet, facing) = iso_tool::sheet(&step(), doc).unwrap().unwrap();
        let met = sheet_met(&body, &sheet, &mut Budget::unlimited(), &mut cx).unwrap();
        let run = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let found = sides_in_material(&met, &sheet, facing, &mut budget, stop);
            (found, budget.used())
        };
        let (found, used) = run(u64::MAX, &stop);
        assert_eq!(found, Ok([true; 4]));
        // every use of the body's faces and more
        let uses: usize = body.faces().map(|f| f.uses().count()).sum();
        assert!(used > uses as u64, "{used} for {uses}");
        assert_eq!(run(used, &stop), (Ok([true; 4]), used));
        // short by any amount it runs out where it is, no farther
        for limit in (0..used).step_by(7).chain([used - 1]) {
            let (found, spent) = run(limit, &stop);
            assert_eq!(found, Err(BooleanError::Exhausted { limit }));
            assert_eq!(spent, limit + 1);
        }
        let set = Stop::new();
        set.set();
        assert_eq!(run(u64::MAX, &set), (Err(BooleanError::Cancelled), 0));
        used
    };
    let (short, long) = (walked(24), walked(96));
    // four times the walls, and what does not grow with them
    assert!(long > 3 * short && long <= 4 * short, "{short} and {long}");
}
