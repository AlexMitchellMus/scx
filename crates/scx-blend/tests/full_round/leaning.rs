// Written for solidcorex. Apache-2.0.
//! Issue 669: full rounds on a tapered rib and in the matching groove.
//! The middle is z = 0. At depth d each side is w(x) + m d from y = 0,
//! where w(x) = 15 - k x. The two walls can have different slopes m.

use super::*;
use crate::sc::b3::{full_clean, p3, with_cx};
use scx_surface::Surface;

const RUN: f64 = 60.0;
const WIDE: f64 = 15.0;

fn part(narrow: f64, slopes: [f64; 2], height: f64, groove: bool) -> Brep {
    let k = (WIDE - narrow) / RUN;
    let (a, b, levels) = if groove {
        (-1.0, RUN + 1.0, [0.0, height + 1.0])
    } else {
        (0.0, RUN, [-height, 0.0])
    };
    let mut points = Vec::new();
    for z in levels {
        let w = |x: f64, m: f64| WIDE - k * x + m * z.abs();
        points.extend([
            p3(a, -w(a, slopes[0]), z),
            p3(b, -w(b, slopes[0]), z),
            p3(b, w(b, slopes[1]), z),
            p3(a, w(a, slopes[1]), z),
        ]);
    }
    let rings = [
        [3, 2, 1, 0],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let tool = with_cx(|cx| scx_make::polyhedron(&points, &rings, cx))
        .unwrap()
        .body;
    if groove {
        combine(
            &rect(0.0, -40.0, RUN, 40.0, -10.0, height),
            &tool,
            BooleanOp::Subtract,
        )
    } else {
        tool
    }
}

fn picks(narrow: f64) -> [Point3; 2] {
    [-1.0, 1.0].map(|s| p3(RUN / 2.0, s * (WIDE + narrow) / 2.0, 0.0))
}

// Independent section integral for equal leans. A ball centred at (u,0,h w(u))
// has radius h w(u) by distance to either wall. Eliminate u from its sphere
// and the derivative in u: y² = 2 h w(x) d - B d². Integrate the area between
// the two walls and this ellipse from the middle to the tangent point. Each
// section scales as w², including the end sections cut from the continued cone.
fn volume_taken(narrow: f64, m: f64) -> f64 {
    let k = (WIDE - narrow) / RUN;
    let n = (1.0 + k * k + m * m).sqrt();
    let h = 1.0 / (n - m);
    let b = 1.0 - (k * h) * (k * h);
    let depth = (n - m) / (1.0 + m * m - m * n);
    let cos = 1.0 - b * depth / h;
    let angle = fmath::acos(cos);
    let ellipse = h * h * (angle - fmath::sin(angle) * cos) / (b * b.sqrt());
    let area = 2.0 * depth + m * depth * depth - ellipse;
    area * RUN * (WIDE * WIDE + WIDE * narrow + narrow * narrow) / 3.0
}

#[test]
fn the_wall_feet_and_the_crown_end_on_both_cuts() {
    let narrow = 9.0;
    let k = (WIDE - narrow) / RUN;
    for (m, groove) in [(0.25, false), (-0.125, false), (0.25, true)] {
        let b = part(narrow, [m; 2], 30.0, groove);
        let (sides, middle) = full_faces(&b, picks(narrow));
        let n = (1.0 + k * k + m * m).sqrt();
        // The wall foot of the ball at u is at x = u + k r / n.
        // At x = 0 its centre therefore precedes the wide end.
        let foot = |w: f64| w / (1.0 + m * m - m * n);
        for walls in [sides, [sides[1], sides[0]]] {
            let out = full(&b, &[full_ask(walls, middle)]).unwrap();
            let body = &out.done.body;
            full_clean(body, "leaning wedge");
            contacts(&out, 0, walls, middle);
            close(out.radii[0][0].mm(), narrow / (n - m));
            close(out.radii[0][1].mm(), WIDE / (n - m));
            close(out.construction_radii[0][0].mm(), narrow / (n - m));
            close(out.construction_radii[0][1].mm(), n * foot(WIDE));
            let sign = if groove { 1.0 } else { -1.0 };
            close(vol(body) - vol(&b), sign * volume_taken(narrow, m));
            for made in &out.made {
                let face = body.face(made.face()).unwrap();
                assert!(matches!(face.surface(), Surface::Cone(_)));
                let mut cuts = [false; 2];
                for e in face.uses().map(scx_brep::Use::edge) {
                    let p = e.start().point();
                    let q = e.end().point();
                    let narrow_end = p.x > RUN / 2.0;
                    let (x, w) = if narrow_end {
                        (RUN, narrow)
                    } else {
                        (0.0, WIDE)
                    };
                    close(p.x, x);
                    if p.y.abs() < 1e-7 {
                        close(p.z, 0.0);
                    } else {
                        close(p.y.abs(), foot(w));
                        close(p.z, sign * (n - m) * foot(w));
                    }
                    if (q.x - x).abs() < 1e-7 {
                        close(e.middle().unwrap().x, x);
                        cuts[usize::from(narrow_end)] = true;
                    }
                }
                assert_eq!(cuts, [true; 2]);
            }
        }
    }
}

#[test]
fn unequal_leans_share_one_ball_at_each_station() {
    let b = part(9.0, [0.0, 0.25], 30.0, false);
    let (sides, middle) = full_faces(&b, picks(9.0));
    // Add the two wall distance equations to eliminate the transverse coordinate.
    let width_per_radius = 1.01_f64.sqrt() + (1.01_f64 + 0.25 * 0.25).sqrt() - 0.25;
    for walls in [sides, [sides[1], sides[0]]] {
        let out = full(&b, &[full_ask(walls, middle)]).unwrap();
        full_clean(&out.done.body, "unequal leans");
        contacts(&out, 0, walls, middle);
        close(out.radii[0][0].mm(), 18.0 / width_per_radius);
        close(out.radii[0][1].mm(), 30.0 / width_per_radius);
    }
}

#[test]
fn converging_rims_reach_the_parallel_limit_from_both_sides_of_the_cutoff() {
    let m = 0.25;
    let parallel = WIDE * ((1.0_f64 + m * m).sqrt() + m);
    for closing in [0.0, 9.0e-7, 1.1e-6, 1.0e-4] {
        let narrow = WIDE - closing / 2.0;
        let b = part(narrow, [m; 2], 30.0, false);
        let (walls, middle) = full_faces(&b, picks(narrow));
        let out = full(&b, &[full_ask(walls, middle)]).unwrap();
        full_clean(&out.done.body, "parallel limit");
        for radius in out.radii[0] {
            assert!((radius.mm() - parallel).abs() < closing + 1e-8);
        }
        let removed = vol(&b) - vol(&out.done.body);
        assert!(
            (removed - volume_taken(narrow, m)).abs() < 5e-4,
            "{removed}"
        );
    }
}

#[test]
fn a_tip_below_the_minimum_and_a_wall_short_of_the_contact_are_refused() {
    for (narrow, height) in [(5e-5, 30.0), (9.0, 10.0)] {
        let b = part(narrow, [0.25; 2], height, false);
        let (sides, middle) = full_faces(&b, picks(narrow));
        for walls in [sides, [sides[1], sides[0]]] {
            let error = full(&b, &[full_ask(walls, middle)]).unwrap_err();
            if narrow < 1.0 {
                assert!(
                    matches!(error, FullError::TooNarrow { radius } if radius.mm() < 8e-5),
                    "{error:?}"
                );
            } else {
                let FullError::TooShort {
                    face,
                    reaches,
                    needed,
                    radius,
                } = error
                else {
                    panic!("{error:?}");
                };
                assert!(walls.contains(&face));
                assert!(reaches < needed && needed < radius);
            }
        }
    }
}

#[test]
fn the_two_rims_already_meet_on_the_middle() {
    // At x = 60 the top has already closed but the foot is still 12 wide.
    let points = [
        p3(0., -21., -30.),
        p3(RUN, -6., -30.),
        p3(RUN, 6., -30.),
        p3(0., 21., -30.),
        p3(0., -WIDE, 0.),
        p3(RUN, 0., 0.),
        p3(0., WIDE, 0.),
    ];
    let rings: [&[usize]; 6] = [
        &[3, 2, 1, 0],
        &[4, 5, 6],
        &[0, 1, 5, 4],
        &[1, 2, 5],
        &[2, 3, 6, 5],
        &[3, 0, 4, 6],
    ];
    let b = with_cx(|cx| scx_make::polyhedron(&points, &rings, cx))
        .unwrap()
        .body;
    let (walls, middle) = full_faces(&b, picks(0.0));
    let err = full(&b, &[full_ask(walls, middle)]).unwrap_err();
    assert_eq!(err, FullError::TooNarrow { radius: mm(0.0) });
}
