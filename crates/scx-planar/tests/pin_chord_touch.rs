// Written for solidcorex. Apache-2.0.
//! Pin port truths (research 88, `PT26d`): the pin's `chord_crossing_from_sampling` (sketch
//! `profiles.rs`) in [`scx_planar::find_profiles`]. A cubic tangent to a circle where it ends
//! and bending less than the circle stays outside it, but its first chord cuts into the disc
//! and out again: that second crossing is sampling, not the drawing, and the regions are the
//! disc and the cap between the cubic and the circle, against closed forms.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_planar::{Profiles, Segment, find_profiles};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn find(pieces: &[Segment]) -> Profiles {
    find_profiles(
        pieces,
        Resolution::DEFAULT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e}"))
}

/// The cubic from `(r, 0)` over the top to `(-r, 0)`, its inner control points `k` above
/// its ends: tangent to the circle of radius `r` about the origin at both ends (vertical
/// there), bending `4 / (3 k^2)` there, less than the circle's `1 / r` for `k > 2 r / sqrt 3`.
fn hood(r: f64, k: f64) -> Segment {
    Segment::cubic(p(r, 0.0), p(r, k), p(-r, k), p(-r, 0.0))
}

fn sorted_areas(found: &Profiles) -> Vec<f64> {
    let mut a: Vec<f64> = found.profiles.iter().map(|q| q.region.area()).collect();
    a.sort_by(f64::total_cmp);
    a
}

/// A circle of radius `r` under a hood tangent to it at both ends is the disc and the cap
/// between them: `pi r^2` and the hood's `3/5 (2 r) k` less the half disc. Both ways round
/// and for a few hoods, the sampled touch reported.
#[test]
fn a_cubic_tangent_to_a_circle_at_its_ends_bounds_the_disc_and_the_cap() {
    for (r, k) in [(1.0, 4.0), (1.0, 2.0), (3.0, 5.0), (0.5, 1.0)] {
        for flip in [false, true] {
            let mut hood = hood(r, k);
            if flip {
                hood = hood.reversed();
            }
            let pieces = [Segment::circle(p(0.0, 0.0), r, Sense::Forward), hood];
            let found = find(&pieces);
            let got = sorted_areas(&found);
            let disc = PI * r * r;
            let cap = 0.6 * 2.0 * r * k - 0.5 * disc;
            let mut want = [disc, cap];
            want.sort_by(f64::total_cmp);
            assert_eq!(got.len(), 2, "{r} {k} {flip}: {got:?}");
            for (g, w) in got.iter().zip(want) {
                assert!(
                    (g - w).abs() <= 1e-9 * w.max(1.0),
                    "{r} {k} {flip}: {got:?} vs {want:?}"
                );
            }
            assert_eq!(
                found.basis,
                Some(Basis::Sampled {
                    owed: Owed::ChordTouch
                }),
                "{r} {k} {flip}"
            );
        }
    }
}

/// The cap's pieces are the hood and the circle's upper half; the disc's the whole circle.
#[test]
fn the_cap_is_bounded_by_the_hood_and_the_circle() {
    let pieces = [
        Segment::circle(p(0.0, 0.0), 1.0, Sense::Forward),
        hood(1.0, 4.0),
    ];
    let found = find(&pieces);
    for q in &found.profiles {
        assert!(q.hole_pieces.is_empty());
        assert!(
            q.outer_pieces == vec![0] || q.outer_pieces == vec![0, 1],
            "{:?}",
            q.outer_pieces
        );
    }
}

/// Lines and arcs alone take no sampled step, and neither does a cubic that crosses a line
/// away from its ends.
#[test]
fn no_sampled_touch_is_reported_without_one() {
    let square = [
        Segment::line(p(-2.0, -2.0), p(2.0, -2.0)),
        Segment::line(p(2.0, -2.0), p(2.0, 2.0)),
        Segment::line(p(2.0, 2.0), p(-2.0, 2.0)),
        Segment::line(p(-2.0, 2.0), p(-2.0, -2.0)),
        Segment::circle(p(0.0, 0.0), 1.0, Sense::Forward),
    ];
    assert_eq!(find(&square).basis, None);
    let bump = [
        Segment::cubic(p(0.0, 0.0), p(0.0, 4.0), p(10.0, 4.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(0.0, 0.0)),
        Segment::line(p(5.0, -1.0), p(5.0, 5.0)),
    ];
    let found = find(&bump);
    assert_eq!(found.basis, None);
    assert_eq!(found.profiles.len(), 2);
}
