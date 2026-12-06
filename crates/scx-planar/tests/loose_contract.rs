// Written for solidcorex. Apache-2.0.
//! PF1593 contract: loose profiles made checked through `Region::from_loose` accept and refuse
//! as the pin's profile check (`prism::profile::check_regions` with `arc_build`) does on the
//! pin's own profile cases (`solidcore-sweep` `prism/tests.rs`), with the zone `1e-5` they use.
//!
//! Where scx differs it is on purpose (docs/12 `arc-near-whole-turn-refused`): an arc short of
//! a whole turn by more than the zone but by less than 0.01 degrees is SMLib's circle
//! builder's limit, not the geometry's, so scx builds it; and a whole circle closed by a line
//! shorter than the zone is a degenerate segment, so scx refuses that loop (the circle alone
//! builds).

use core::f64::consts::{FRAC_1_SQRT_2, TAU};

use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_planar::{Loop2, Region, Region2, Seg2};

/// The pin tests' zone tolerance (`ZONE`, the kernel default).
const ZONE: f64 = 1e-5;

fn res(zone: f64) -> Resolution {
    Resolution::new(Length::from_mm(zone)).unwrap_or(Resolution::DEFAULT)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(pts: &[Point2]) -> Loop2 {
    Loop2 {
        segs: pts
            .iter()
            .zip(pts.iter().cycle().skip(1))
            .map(|(&a, &b)| Seg2::Line { a, b })
            .collect(),
    }
}

fn rectangle(a: Point2, b: Point2) -> Region2 {
    Region2::new(polygon(&[a, p(b.x, a.y), b, p(a.x, b.y)]), Vec::new())
}

/// The pin's `ellipse`: four conic quarters of weight `1/sqrt 2`.
fn ellipse(c: Point2, a: f64, b: f64) -> Loop2 {
    let corners = [
        p(c.x + a, c.y),
        p(c.x, c.y + b),
        p(c.x - a, c.y),
        p(c.x, c.y - b),
    ];
    Loop2 {
        segs: corners
            .iter()
            .zip(corners.iter().cycle().skip(1))
            .map(|(&s, &e)| Seg2::Conic {
                a: s,
                apex: p(s.x + e.x - c.x, s.y + e.y - c.y),
                b: e,
                w: FRAC_1_SQRT_2,
            })
            .collect(),
    }
}

fn builds(region: &Region2, zone: f64) -> Result<(), &'static str> {
    Region::from_loose(region, res(zone))
        .map(|_| ())
        .map_err(|e| e.name())
}

/// The pin's `hostile_profiles_are_refused_by_kind`: a NaN line, a NaN conic apex and an open
/// loop are refused, the plate builds.
#[test]
fn hostile_profiles_are_refused_as_the_pin_refuses_them() {
    let plate = rectangle(p(0.0, 0.0), p(10.0, 10.0));
    let mut bad = plate.clone();
    if let Some(s) = bad.outer.segs.first_mut() {
        *s = Seg2::Line {
            a: p(f64::NAN, 0.0),
            b: p(1.0, 0.0),
        };
    }
    assert_eq!(builds(&bad, ZONE), Err("NotFinite"));
    let mut conic = Region2::new(ellipse(p(40.0, 30.0), 15.0, 8.0), Vec::new());
    if let Some(Seg2::Conic { apex, .. }) = conic.outer.segs.get_mut(1) {
        apex.x = f64::NAN;
    }
    assert_eq!(builds(&conic, ZONE), Err("NotFinite"));
    let mut open = plate.clone();
    open.outer.segs.truncate(3);
    assert_eq!(builds(&open, ZONE), Err("Open"));
    assert_eq!(builds(&plate, ZONE), Ok(()));
    assert_eq!(
        builds(
            &Region2::new(ellipse(p(40.0, 30.0), 15.0, 8.0), Vec::new()),
            ZONE
        ),
        Ok(())
    );
}

/// The pin's arc table (`an_arc_builds_by_its_sweep...`, the profile-check half): the arc at
/// start 0.5, in a loop a line closes where its ends are more than 1e-6 apart, at radii 1 and
/// 1e8. `win` is the pin's near-turn window (0.01 degrees plus its margin), `floor` its least
/// sweep (1e-6 degrees plus the margin).
#[test]
fn arcs_build_and_refuse_by_their_sweep_as_the_pin_checks_them() {
    let win = (0.01_f64 + 1e-11).to_radians();
    let floor = (1e-6_f64 + 1e-11).to_radians();
    for r in [1.0, 1e8] {
        let smallest = (ZONE / r).max(floor);
        let arc = |sweep: f64| Seg2::Arc {
            centre: p(0.0, 0.0),
            radius: r,
            start: 0.5,
            sweep,
        };
        let pin_loop = |sweep: f64| {
            let seg = arc(sweep);
            let mut segs = vec![seg];
            if let (Some(a), Some(b)) = (seg.start(), seg.end())
                && (a - b).length() > 1e-6
            {
                segs.push(Seg2::Line { a: b, b: a });
            }
            Region2::new(Loop2 { segs }, Vec::new())
        };
        let alone = |sweep: f64| {
            Region2::new(
                Loop2 {
                    segs: vec![arc(sweep)],
                },
                Vec::new(),
            )
        };
        // refused by both
        let mut refused = vec![0.0, 0.5 * ZONE / r, TAU + 2.0 * ZONE / r, 7.0];
        if r == 1.0 {
            // at r 1 the floor sweeps are within the zone: too short for both.
            refused.extend([0.99 * floor, smallest]);
        }
        // the pin's closed circle: scx's circle, the arc alone (the pin's closing line, under
        // the zone, is a degenerate segment scx refuses beside a circle)
        let closed = [TAU, TAU + 0.5 * ZONE / r, TAU - 0.5 * ZONE / r];
        // an arc for both, closed by its chord
        let open = [TAU - 1.01 * win, 2.0, 1.2 * (8.0 * ZONE / r).sqrt()];
        // built by the pin, refused by scx (on purpose, docs/12 `arc-chord-sliver-accepted`):
        // the arc and its chord lie within the zone of each other along their whole length
        let sliver = [1.01 * smallest, 0.9 * (8.0 * ZONE / r).sqrt()];
        // refused by the pin inside SMLib's near-turn window, built by scx (on purpose)
        let window = [TAU - 2.0 * ZONE / r, TAU - 0.99 * win];
        for sweep in refused.iter().flat_map(|&s| [s, -s]) {
            assert!(
                builds(&pin_loop(sweep), ZONE).is_err(),
                "r {r}, sweep {sweep}"
            );
        }
        for sweep in sliver.iter().flat_map(|&s| [s, -s]) {
            assert_eq!(
                builds(&pin_loop(sweep), ZONE),
                Err("Touching"),
                "r {r}, sweep {sweep}"
            );
        }
        for sweep in closed.iter().flat_map(|&s| [s, -s]) {
            assert_eq!(builds(&alone(sweep), ZONE), Ok(()), "r {r}, sweep {sweep}");
        }
        for sweep in open.iter().chain(&window).flat_map(|&s| [s, -s]) {
            assert_eq!(
                builds(&pin_loop(sweep), ZONE),
                Ok(()),
                "r {r}, sweep {sweep}"
            );
        }
    }
}

/// The pin's `an_arc_on_a_circle_within_the_zone_tolerance_is_refused`: at r 1e-7 every sweep
/// is refused.
#[test]
fn an_arc_on_a_circle_within_the_zone_is_refused() {
    for sweep in [101.0, -101.0, TAU, 1.0, 105.0] {
        let seg = Seg2::Arc {
            centre: p(0.0, 0.0),
            radius: 1e-7,
            start: 0.5,
            sweep,
        };
        assert!(
            builds(&Region2::new(Loop2 { segs: vec![seg] }, Vec::new()), ZONE).is_err(),
            "{sweep}"
        );
    }
}

/// The pin's `the_profile_check_holds_the_building_kernels_zone_tolerance`: at r 1 a sweep of
/// 5e-6 closed by its chord is refused at the zone 1e-5 and builds at 1e-7. scx refuses it at
/// 1e-7 too, on purpose (PF1605, docs/12 `arc-chord-sliver-accepted`): its sagitta, 3e-12, is
/// under that zone. A sweep of 5e-3 (sagitta 3e-6) holds the resolution instead: refused at
/// 1e-5, built at 1e-7.
#[test]
fn the_check_holds_the_resolution_it_is_given() {
    let pin_loop = |sweep: f64| {
        let seg = Seg2::Arc {
            centre: p(0.0, 0.0),
            radius: 1.0,
            start: 0.5,
            sweep,
        };
        let (Some(a), Some(b)) = (seg.start(), seg.end()) else {
            panic!("a finite arc has ends");
        };
        Region2::new(
            Loop2 {
                segs: vec![seg, Seg2::Line { a: b, b: a }],
            },
            Vec::new(),
        )
    };
    assert!(builds(&pin_loop(5e-6), ZONE).is_err());
    assert_eq!(builds(&pin_loop(5e-6), 1e-7), Err("Touching"));
    assert_eq!(builds(&pin_loop(5e-3), ZONE), Err("Touching"));
    assert_eq!(builds(&pin_loop(5e-3), 1e-7), Ok(()));
}

/// PF1605: a loop of two arcs on the same chord (a lens) whose middles are within the zone
/// lies within the zone of itself along its whole length: refused as touching, as the outer
/// loop or as a hole. A lens whose middles are farther apart builds. The chord is 2 long and
/// the upper arc of radius 1e8, so every point is within the joints' reach.
#[test]
fn a_lens_thinner_than_the_zone_is_refused() {
    let c = 1.0;
    // An arc from (c, 0) over to (-c, 0) when `up`, else from (-c, 0) under to (c, 0),
    // bulging `sag` from the chord.
    let arc = |sag: f64, up: bool| {
        let radius = (c * c + sag * sag) / (2.0 * sag);
        let d = radius - sag;
        let sweep = core::f64::consts::PI - 2.0 * fmath::atan2(d, c);
        if up {
            Seg2::Arc {
                centre: p(0.0, -d),
                radius,
                start: fmath::atan2(d, c),
                sweep,
            }
        } else {
            Seg2::Arc {
                centre: p(0.0, d),
                radius,
                start: fmath::atan2(-d, -c),
                sweep,
            }
        }
    };
    let up_sag = c * c / 2e8;
    let lens = |down_sag: f64| Loop2 {
        segs: vec![arc(up_sag, true), arc(down_sag, false)],
    };
    let square = Loop2 {
        segs: vec![
            Seg2::Line {
                a: p(-10.0, -10.0),
                b: p(10.0, -10.0),
            },
            Seg2::Line {
                a: p(10.0, -10.0),
                b: p(10.0, 10.0),
            },
            Seg2::Line {
                a: p(10.0, 10.0),
                b: p(-10.0, 10.0),
            },
            Seg2::Line {
                a: p(-10.0, 10.0),
                b: p(-10.0, -10.0),
            },
        ],
    };
    let thin = 0.5 * ZONE;
    let wide = 4.0 * ZONE;
    assert_eq!(
        builds(&Region2::new(lens(thin), Vec::new()), ZONE),
        Err("Touching")
    );
    assert_eq!(builds(&Region2::new(lens(wide), Vec::new()), ZONE), Ok(()));
    assert_eq!(
        builds(&Region2::new(square.clone(), vec![lens(thin)]), ZONE),
        Err("Touching")
    );
    assert_eq!(
        builds(&Region2::new(square, vec![lens(wide)]), ZONE),
        Ok(())
    );
}
