// Written for solidcorex. Apache-2.0.
//! The walk over the pairs of cuts: paid, and ended wherever it is stopped.

#![allow(clippy::unwrap_used)]

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use super::{Read, joined};
use crate::error::BooleanError;

/// 40 lines side by side, a millimetre apart, none near another: each is read once and each pair once,
/// and the walk goes no step past the one it is stopped at.
#[test]
fn a_walk_over_cuts_that_all_miss_is_paid_and_stops_where_it_is_asked_to() {
    let cuts: Vec<Read> = (0..40)
        .map(|i| Read {
            curve: Curve::Line(Line::new(Point3::new(0.0, f64::from(i), 0.0), Vec3::X).unwrap()),
            span: Extent1d::new(0.0, 9.0).unwrap(),
            closed: false,
            atoms: Vec::new(),
        })
        .collect();
    let run = |end: u32| {
        let mut paid = 0;
        let made = joined(&cuts, &Frame::WORLD, 1e-5, &mut || {
            paid += 1;
            if paid > end {
                Err(BooleanError::Cancelled)
            } else {
                Ok(())
            }
        });
        (made.map(|j| j.len()), paid)
    };
    let all = 40 + 40 * 39 / 2;
    assert_eq!(run(u32::MAX), (Ok(0), all));
    for end in 0..all {
        assert_eq!(run(end), (Err(BooleanError::Cancelled), end + 1));
    }
}
