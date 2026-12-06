// Written for solidcorex. Apache-2.0.
//! Loose profile data made checked (PF1589): `Segment::from_loose` and `Region::from_loose`
//! decide each loose value, refusing with a typed cause.

use core::f64::consts::{PI, TAU};

use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{
    Bezier, Degenerate, Loop2, LoopId, LooseFault, PlanarError, Region, Region2, Seg2, Segment,
    SegmentKind, SegmentRef,
};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-6)).unwrap_or(Resolution::DEFAULT)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn arc(radius: f64, start: f64, sweep: f64) -> Seg2 {
    Seg2::Arc {
        centre: p(0.0, 0.0),
        radius,
        start,
        sweep,
    }
}

fn kind(seg: &Seg2) -> Result<SegmentKind, LooseFault> {
    Segment::from_loose(seg, res()).map(|s| s.kind())
}

fn square(side: f64) -> Loop2 {
    let c = [p(0.0, 0.0), p(side, 0.0), p(side, side), p(0.0, side)];
    Loop2 {
        segs: c
            .iter()
            .zip(c.iter().cycle().skip(1))
            .map(|(&a, &b)| Seg2::Line { a, b })
            .collect(),
    }
}

#[test]
fn a_whole_turn_is_a_circle_seamed_at_its_start() {
    let Ok(Segment::Circle {
        radius,
        seam,
        sense,
        ..
    }) = Segment::from_loose(&arc(2.0, PI / 2.0, -TAU), res())
    else {
        panic!("a whole turn makes a circle");
    };
    assert_eq!(radius, 2.0);
    assert!((seam.as_vec().x).abs() < 1e-15 && (seam.as_vec().y - 1.0).abs() < 1e-15);
    assert_eq!(sense, scx_num::frame::Sense::Reversed);
}

#[test]
fn an_arc_ending_within_the_resolution_of_its_start_is_the_circle() {
    // radius 1, short of a turn by half the resolution: its end is within it of its start
    assert_eq!(kind(&arc(1.0, 0.0, TAU - 5e-7)), Ok(SegmentKind::Circle));
    assert_eq!(kind(&arc(1.0, 0.0, TAU + 5e-7)), Ok(SegmentKind::Circle));
}

#[test]
fn an_arc_short_of_a_turn_by_more_than_the_resolution_stays_an_arc() {
    // 1e-4 rad short (inside the pin's 0.01 degree window, which is SMLib's): an arc whose
    // ends are 1e-4 apart, more than the resolution
    assert_eq!(kind(&arc(1.0, 0.0, TAU - 1e-4)), Ok(SegmentKind::Arc));
    assert_eq!(kind(&arc(1.0, 0.0, PI)), Ok(SegmentKind::Arc));
}

#[test]
fn an_arc_past_a_turn_by_more_than_the_resolution_is_refused() {
    assert_eq!(
        kind(&arc(1.0, 0.0, TAU + 1e-4)),
        Err(LooseFault::Degenerate(Degenerate::PastTurn))
    );
    assert_eq!(
        kind(&arc(1.0, 0.0, -2.0 * TAU)),
        Err(LooseFault::Degenerate(Degenerate::PastTurn))
    );
}

#[test]
fn an_arc_of_no_positive_radius_or_a_number_not_finite_is_refused() {
    assert_eq!(
        kind(&arc(0.0, 0.0, PI)),
        Err(LooseFault::Degenerate(Degenerate::Radius))
    );
    assert_eq!(
        kind(&arc(-1.0, 0.0, PI)),
        Err(LooseFault::Degenerate(Degenerate::Radius))
    );
    assert_eq!(kind(&arc(f64::NAN, 0.0, PI)), Err(LooseFault::NotFinite));
    assert_eq!(
        kind(&arc(1.0, 0.0, f64::INFINITY)),
        Err(LooseFault::NotFinite)
    );
}

#[test]
fn a_conic_takes_the_one_kind_its_weight_gives() {
    let conic = |w: f64| Seg2::Conic {
        a: p(1.0, 0.0),
        apex: p(1.0, 1.0),
        b: p(0.0, 1.0),
        w,
    };
    assert_eq!(kind(&conic(0.5)), Ok(SegmentKind::Ellipse));
    assert_eq!(kind(&conic(1.0)), Ok(SegmentKind::Cubic));
    assert_eq!(kind(&conic(2.0)), Ok(SegmentKind::Conic));
    assert_eq!(
        kind(&conic(0.0)),
        Err(LooseFault::Degenerate(Degenerate::Weight))
    );
    assert_eq!(kind(&conic(f64::NAN)), Err(LooseFault::NotFinite));
    // the pin's check_regions floor: a weight not above 1e-9 is no conic
    assert_eq!(
        kind(&conic(1e-10)),
        Err(LooseFault::Degenerate(Degenerate::Weight))
    );
    // within the certified construction's margin below 1: the ellipse is not certified, so
    // the conic is held as its rational form, exactly (PF1614)
    assert_eq!(kind(&conic(1.0 - 1e-9)), Ok(SegmentKind::Conic));
    assert_eq!(kind(&conic(1.0 - 1e-7)), Ok(SegmentKind::Conic));
}

#[test]
fn a_bezier_takes_one_form_per_curve() {
    let b = |n: usize| {
        let pts: Vec<Point2> = (0..=n).map(|i| p(i as f64, (i % 2) as f64)).collect();
        Seg2::Bezier(Bezier::new(&pts).unwrap_or_else(|e| panic!("{e}")))
    };
    assert_eq!(kind(&b(1)), Ok(SegmentKind::Line));
    assert_eq!(kind(&b(2)), Ok(SegmentKind::Cubic));
    assert_eq!(kind(&b(3)), Ok(SegmentKind::Cubic));
    for n in 4..=9 {
        assert_eq!(kind(&b(n)), Ok(SegmentKind::Bezier), "degree {n}");
    }
}

#[test]
fn a_loose_region_with_a_hole_builds_and_keeps_its_area() {
    let mut hole = Loop2 {
        segs: vec![Seg2::Arc {
            centre: p(5.0, 5.0),
            radius: 2.0,
            start: 0.0,
            sweep: TAU,
        }],
    };
    hole = hole.reversed();
    let loose = Region2::new(square(10.0), vec![hole]);
    let region = Region::from_loose(&loose, res()).unwrap_or_else(|e| panic!("{e}"));
    let want = 100.0 - PI * 4.0;
    assert!((region.area() - want).abs() < 1e-9, "{}", region.area());
    assert!(!region.outer_reversed());
}

#[test]
fn a_loose_fault_names_its_segment() {
    let mut hole = square(2.0);
    hole.segs.push(arc(1.0, 0.0, 3.0 * TAU));
    let loose = Region2::new(square(10.0), vec![square(1.0), hole]);
    assert_eq!(
        Region::from_loose(&loose, res()).err(),
        Some(PlanarError::Degenerate {
            at: SegmentRef {
                in_loop: LoopId::Hole(1),
                segment: 4,
            },
            why: Degenerate::PastTurn,
        })
    );
}

#[test]
fn region_checks_follow_the_loose_ones() {
    // an open loop is Region::new's cause, after every segment is made
    let mut open = square(10.0);
    open.segs.pop();
    assert!(matches!(
        Region::from_loose(&Region2::new(open, Vec::new()), res()),
        Err(PlanarError::Open { .. })
    ));
}
