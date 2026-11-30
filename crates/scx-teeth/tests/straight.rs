// Derived from solidcore `solidcore/crates/solidcore/src/teeth/tests/straight.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): Straight-sided
// splines and serrations: every piece exact, every piece where its construction puts it, the
// hub at the clearance asked for all round, and the turning play the same as the play found by
// turning the hub.
// Changes: the truths only, each asserting geometry against a closed form or an oracle built
// here: the spline's flanks are lines of constant `y` at half the width (bit for bit), the
// serration's flanks meet at the stated angle and cross the mean circle at a quarter pitch, the
// chamfer is at 45 degrees and the rounds touch what they should, the lower half is the upper
// mirrored bit for bit, the hub stands off the shaft by the side clearance and the least gap
// all round is the least clearance (distance of dense samples of the shaft to the hub's exact
// segments), the turning play against the closed form of its first corner and against the
// distance falling to zero at it, the rounds refused where the measured gap falls below the
// clearance, and each refusal by its cause. The pin's mesh and pair measurements (`Body`,
// `gap`, `through_a_cycle`, `spline_pair`) are TE5's; the hostile and plausible sweeps stay.
//! Straight-sided splines and serrations: exact pieces where their construction puts them.
#![allow(clippy::panic, clippy::indexing_slicing)] // a test helper names the case it fails on

use core::f64::consts::{PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_teeth::straight::{
    SerratedHub, Serration, StraightFit, StraightHub, StraightSpline, TipCorner, hub_for,
    serration_hub_for,
};
use scx_teeth::{Outline, Piece, TeethError, TeethRefusal};

/// The aim of the turning play in these tests, a distance.
const AIM: f64 = 1e-7;

fn turning_play(shaft: &StraightSpline, f: &StraightFit) -> Result<f64, TeethError> {
    let mut budget = Budget::new(5_000_000);
    scx_teeth::straight::turning_play(shaft, f, AIM, &mut budget, &Stop::default()).map(|p| p.turn)
}

fn serration_play(shaft: &Serration, f: &StraightFit) -> Result<f64, TeethError> {
    let mut budget = Budget::new(5_000_000);
    scx_teeth::straight::serration_play(shaft, f, AIM, &mut budget, &Stop::default())
        .map(|p| p.turn)
}

type P = [f64; 2];

fn p2(p: Point2) -> P {
    [p.x, p.y]
}

fn segments(o: &Outline) -> Vec<Segment> {
    o.tooth()
        .iter()
        .map(|p| match p {
            Piece::Segment(s) => *s,
            other => panic!("not a segment: {other:?}"),
        })
        .collect()
}

fn lines(o: &Outline) -> Vec<(P, P)> {
    segments(o)
        .iter()
        .filter_map(|s| match s {
            Segment::Line { start, end } => Some((p2(*start), p2(*end))),
            _ => None,
        })
        .collect()
}

fn arcs(o: &Outline) -> Vec<(P, P, P, Sense)> {
    segments(o)
        .iter()
        .filter_map(|s| match s {
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => Some((p2(*centre), p2(*start), p2(*end), *sense)),
            _ => None,
        })
        .collect()
}

fn len(a: P) -> f64 {
    fmath::hypot(a[0], a[1])
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1]]
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

fn cross(a: P, b: P) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn spline(tip: TipCorner, root_round: f64) -> StraightSpline {
    StraightSpline {
        teeth: 6,
        major_diameter: 28.0,
        minor_diameter: 23.0,
        tooth_width: 6.0,
        root_round,
        tip,
    }
}

fn fit(side: f64, major: f64, minor: f64) -> StraightFit {
    StraightFit {
        side_clearance: side,
        major_clearance: major,
        minor_clearance: minor,
        hub_root_round: 0.2,
        hub_tip_round: 0.3,
    }
}

fn splines() -> Vec<(&'static str, StraightSpline)> {
    vec![
        ("sharp", spline(TipCorner::Plain, 0.0)),
        (
            "chamfered, rounded roots",
            spline(TipCorner::Chamfer { size: 0.3 }, 0.3),
        ),
        (
            "rounded tips and roots",
            spline(TipCorner::Round { radius: 0.4 }, 0.3),
        ),
        (
            "ten narrow teeth",
            StraightSpline {
                teeth: 10,
                major_diameter: 52.0,
                minor_diameter: 46.0,
                tooth_width: 5.0,
                root_round: 0.4,
                tip: TipCorner::Chamfer { size: 0.4 },
            },
        ),
    ]
}

fn serration(tip: TipCorner, root_round: f64) -> Serration {
    Serration {
        teeth: 36,
        major_diameter: 20.0,
        minor_diameter: 18.8,
        flank_angle: 90.0,
        tip,
        root_round,
    }
}

/// Serrated shafts, each with the rounds of its hub's corners.
fn serrations() -> Vec<(&'static str, Serration, [f64; 2])> {
    vec![
        (
            "90 degrees, flats",
            serration(TipCorner::Plain, 0.0),
            [0.0, 0.0],
        ),
        (
            "90 degrees, rounds",
            serration(TipCorner::Round { radius: 0.1 }, 0.03),
            [0.03, 0.05],
        ),
        (
            "60 degrees, chamfered",
            Serration {
                teeth: 24,
                major_diameter: 30.0,
                minor_diameter: 28.2,
                flank_angle: 60.0,
                tip: TipCorner::Chamfer { size: 0.08 },
                root_round: 0.1,
            },
            [0.05, 0.15],
        ),
    ]
}

fn serration_fit(side: f64, major: f64, minor: f64, [root, tip]: [f64; 2]) -> StraightFit {
    StraightFit {
        side_clearance: side,
        major_clearance: major,
        minor_clearance: minor,
        hub_root_round: root,
        hub_tip_round: tip,
    }
}

/// The outline closes within its proved gap, counter-clockwise, the lower half is the upper
/// mirrored bit for bit, and the radii run between the circles.
fn sound_outline(name: &str, o: &Outline, inner: f64, outer: f64) {
    assert!(o.gap() <= 1e-13 * outer, "{name}: gap {}", o.gap());
    let segs = segments(o);
    for pair in segs.windows(2) {
        let (a, b) = (p2(pair[0].end()), p2(pair[1].start()));
        assert!(
            len(sub(a, b)) <= o.gap(),
            "{name}: chain broken {a:?} {b:?}"
        );
    }
    // The mirror: piece `i` and piece `n - 1 - i` are mirrors, run the other way.
    let n = segs.len();
    for i in 0..n / 2 {
        let (a, b) = (segs[i], segs[n - 1 - i]);
        let mirrored = match b {
            Segment::Line { start, end } => {
                Segment::line(Point2::new(end.x, -end.y), Point2::new(start.x, -start.y))
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => Segment::arc(
                Point2::new(centre.x, -centre.y),
                Point2::new(end.x, -end.y),
                Point2::new(start.x, -start.y),
                sense,
            ),
            other => panic!("{other:?}"),
        };
        assert_eq!(
            a,
            mirrored,
            "{name}: piece {i} is not the mirror of {}",
            n - 1 - i
        );
    }
    // Area by the shoelace over the endpoints: counter-clockwise.
    let mut area = 0.0;
    for s in &segs {
        area += cross(p2(s.start()), p2(s.end()));
    }
    assert!(area > 0.0, "{name}: area {area}");
    for s in &segs {
        for p in [s.start(), s.end()] {
            let r = len(p2(p));
            assert!(
                r >= inner * (1.0 - 1e-14) && r <= outer * (1.0 + 1e-14),
                "{name}: radius {r} outside {inner}..{outer}"
            );
        }
    }
}

#[test]
fn a_splines_flanks_are_lines_of_constant_y_at_half_the_width() {
    for (name, shaft) in splines() {
        let o = shaft.outline().unwrap_or_else(|e| panic!("{name}: {e}"));
        sound_outline(
            name,
            &o,
            shaft.minor_diameter / 2.0,
            shaft.major_diameter / 2.0,
        );
        let half = shaft.tooth_width / 2.0;
        // The long lines are the flanks: lower at `-half`, upper at `half`, to the bit.
        let flanks: Vec<_> = lines(&o)
            .into_iter()
            .filter(|(a, b)| a[1] == b[1] && a[1].abs() == half)
            .collect();
        assert_eq!(flanks.len(), 2, "{name}");
        let (lower, upper) = (flanks[0], flanks[1]);
        assert_eq!((lower.0[1], upper.0[1]), (-half, half), "{name}");
        // Parallel to the middle line: a line of one y. Upper runs towards the axis, lower away.
        assert!(upper.1[0] < upper.0[0] && lower.1[0] > lower.0[0], "{name}");
        // Where a sharp corner meets a circle: the x of the closed form.
        let (ro, ri) = (shaft.major_diameter / 2.0, shaft.minor_diameter / 2.0);
        if name == "sharp" {
            let x = |r: f64| ((r - half) * (r + half)).sqrt();
            assert!((upper.0[0] - x(ro)).abs() <= 4e-16 * ro, "{name}");
            assert!((upper.1[0] - x(ri)).abs() <= 4e-16 * ri, "{name}");
            // The tip arc is the half angle `asin(half / ro)` each side of the axis.
            let tip = arcs(&o)
                .into_iter()
                .find(|(c, a, _, _)| *c == [0.0, 0.0] && (len(*a) - ro).abs() < 1e-12)
                .unwrap_or_else(|| panic!("{name}: no tip arc"));
            let want = fmath::asin(half / ro);
            assert!(
                (fmath::atan2(tip.2[1], tip.2[0]) - want).abs() < 1e-14,
                "{name}"
            );
        }
    }
}

#[test]
fn a_chamfer_is_at_45_degrees_to_the_flank_and_the_rounds_touch_what_they_should() {
    let o = spline(TipCorner::Chamfer { size: 0.3 }, 0.0)
        .outline()
        .unwrap_or_else(|e| panic!("{e}"));
    let ls = lines(&o);
    let flank = ls
        .iter()
        .find(|(a, b)| a[1] == b[1] && a[1] > 0.0)
        .unwrap_or_else(|| panic!());
    let chamfer = ls
        .iter()
        .find(|(a, b)| a[1] != b[1] && a[1] > 0.0 && b[1] > 0.0)
        .unwrap_or_else(|| panic!());
    let (d, e) = (sub(flank.1, flank.0), sub(chamfer.1, chamfer.0));
    let angle = fmath::acos((dot(d, e) / (len(d) * len(e))).abs());
    assert!((angle - PI / 4.0).abs() < 1e-14, "angle {angle}");
    // It starts 0.3 down the flank from the sharp corner and ends on the major circle.
    let x = ((14.0f64 - 3.0) * (14.0 + 3.0)).sqrt();
    assert!(((x - chamfer.1[0]).abs() - 0.3).abs() < 1e-14);
    assert!((len(chamfer.0) - 14.0).abs() < 1e-13);

    // The rounds: the tip round touches the flank and the major circle, the root round the
    // flank and the minor circle.
    let shaft = spline(TipCorner::Round { radius: 0.4 }, 0.3);
    let o = shaft.outline().unwrap_or_else(|e| panic!("{e}"));
    for (centre, from, to, sense) in arcs(&o) {
        if centre == [0.0, 0.0] {
            continue;
        }
        let rho = len(sub(from, centre));
        assert!((len(sub(to, centre)) - rho).abs() < 1e-14 * 14.0);
        let outer = sense == Sense::Forward;
        if outer {
            assert!((rho - 0.4).abs() < 1e-14);
            // Its centre is `rho` inside the major circle and `rho` below the flank.
            assert!((len(centre) + rho - 14.0).abs() < 1e-13);
            assert!((centre[1].abs() + rho - 3.0).abs() < 1e-13);
        } else {
            assert!((rho - 0.3).abs() < 1e-14);
            assert!((len(centre) - rho - 11.5).abs() < 1e-13);
            assert!((centre[1].abs() - rho - 3.0).abs() < 1e-13);
        }
    }
}

#[test]
fn a_serrations_flanks_meet_at_the_stated_angle_and_cross_the_mean_circle_at_a_quarter_pitch() {
    for (name, shaft, _) in serrations() {
        let o = shaft.outline().unwrap_or_else(|e| panic!("{name}: {e}"));
        sound_outline(
            name,
            &o,
            shaft.minor_diameter / 2.0,
            shaft.major_diameter / 2.0,
        );
        // The two flanks are the long, slanting lines; find them by being the longest pair.
        let mut ls = lines(&o);
        ls.sort_by(|a, b| len(sub(b.1, b.0)).total_cmp(&len(sub(a.1, a.0))));
        let (upper, lower) = if ls[0].0[1] > 0.0 {
            (ls[0], ls[1])
        } else {
            (ls[1], ls[0])
        };
        assert!(upper.0[1] > 0.0 && lower.0[1] < 0.0, "{name}");
        // The lower flank is the upper one mirrored: the angle between them is twice the angle
        // of one to the axis; the lines meet at the stated angle.
        let (du, dl) = (sub(upper.1, upper.0), sub(lower.1, lower.0));
        // The lines of the two flanks meet at the stated angle (or its supplement, as lines).
        let between = fmath::acos((dot(du, dl) / (len(du) * len(dl))).abs()).to_degrees();
        let stated = shaft.flank_angle;
        let want = stated.min(180.0 - stated);
        assert!(
            (between - want).abs() < 1e-12,
            "{name}: {between} against {want}"
        );
        // And through the mean circle at a quarter of a pitch from the middle of the tooth.
        let z = f64::from(shaft.teeth);
        let mean = (shaft.major_diameter + shaft.minor_diameter) / 4.0;
        let at = [
            mean * fmath::cos(PI / (2.0 * z)),
            mean * fmath::sin(PI / (2.0 * z)),
        ];
        let off = cross(du, sub(at, upper.0)) / len(du);
        assert!(off.abs() < 1e-14 * mean, "{name}: {off} off the flank");
        // The sharp point of the tooth is on the axis at the stated half angle.
        let tip = shaft
            .sharp_tip_radius()
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let half = (stated / 2.0).to_radians();
        let reach = cross(du, sub([tip, 0.0], upper.0)) / len(du);
        assert!(reach.abs() < 1e-13 * tip, "{name}: {reach}");
        // The flank's angle to the axis (the tooth's middle line) is the half angle.
        let slope = fmath::acos(dot(du, [-1.0, 0.0]) / len(du));
        assert!((slope - half).abs() < 1e-13, "{name}: {slope}");
    }
}

#[test]
fn a_ninety_degree_serration_has_exactly_perpendicular_flanks() {
    // Half the angle is 45 degrees: `sincosd` gives the same bits for sine and cosine, so the
    // flank's direction is `(-c, c)` to the bit and the pair is exactly perpendicular.
    let o = serration(TipCorner::Plain, 0.0)
        .outline()
        .unwrap_or_else(|e| panic!("{e}"));
    let ls = lines(&o);
    let long: Vec<_> = ls.iter().filter(|(a, b)| len(sub(*b, *a)) > 0.1).collect();
    assert_eq!(long.len(), 2);
    let (a, b) = (sub(long[0].1, long[0].0), sub(long[1].1, long[1].0));
    assert!(dot(a, b).abs() <= 8.0 * f64::EPSILON * len(a) * len(b));
}

/// The distance from `p` to a segment, exact.
fn distance(p: P, s: &Segment) -> f64 {
    match *s {
        Segment::Line { start, end } => {
            let (a, b) = (p2(start), p2(end));
            let ab = sub(b, a);
            let t = (dot(sub(p, a), ab) / dot(ab, ab)).clamp(0.0, 1.0);
            len(sub(p, [a[0] + t * ab[0], a[1] + t * ab[1]]))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (c, a, b) = (p2(centre), p2(start), p2(end));
            let r = len(sub(a, c));
            let sign = sense.sign();
            let first = fmath::atan2(a[1] - c[1], a[0] - c[0]);
            let sweep = ((fmath::atan2(b[1] - c[1], b[0] - c[0]) - first) * sign).rem_euclid(TAU);
            let into = ((fmath::atan2(p[1] - c[1], p[0] - c[0]) - first) * sign).rem_euclid(TAU);
            if into <= sweep {
                (len(sub(p, c)) - r).abs()
            } else {
                len(sub(p, a)).min(len(sub(p, b)))
            }
        }
        other => panic!("{other:?}"),
    }
}

/// Dense samples of a segment, its ends among them.
fn samples(s: &Segment, steps: usize) -> Vec<P> {
    match *s {
        Segment::Line { start, end } => (0..=steps)
            .map(|i| {
                let t = i as f64 / steps as f64;
                [
                    start.x + t * (end.x - start.x),
                    start.y + t * (end.y - start.y),
                ]
            })
            .collect(),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (c, a, b) = (p2(centre), p2(start), p2(end));
            let sign = sense.sign();
            let first = fmath::atan2(a[1] - c[1], a[0] - c[0]);
            let sweep = ((fmath::atan2(b[1] - c[1], b[0] - c[0]) - first) * sign).rem_euclid(TAU);
            let r = len(sub(a, c));
            let mut out: Vec<P> = (0..steps)
                .map(|i| {
                    let t = first + sign * sweep * i as f64 / steps as f64;
                    [c[0] + r * fmath::cos(t), c[1] + r * fmath::sin(t)]
                })
                .collect();
            out.push(b);
            out
        }
        other => panic!("{other:?}"),
    }
}

fn turned(s: &Segment, angle: f64) -> Segment {
    let (sn, cs) = fmath::sin_cos(angle);
    let t = |p: Point2| Point2::new(p.x * cs - p.y * sn, p.x * sn + p.y * cs);
    match *s {
        Segment::Line { start, end } => Segment::line(t(start), t(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(t(centre), t(start), t(end), sense),
        other => other,
    }
}

/// Every tooth of the outline, each turned by `extra` as well.
fn whole(o: &Outline, extra: f64) -> Vec<Segment> {
    let mut out = Vec::new();
    for k in 0..o.teeth() {
        let [c, s] = o.turn(k);
        let angle = fmath::atan2(s, c) + extra;
        out.extend(segments(o).iter().map(|seg| turned(seg, angle)));
    }
    out
}

/// The least distance from the shaft's boundary to the hub's turned by `turn`: dense samples
/// of the shaft's pieces against the hub's exact segments.
fn least_gap(shaft: &Outline, hub: &Outline, turn: f64, steps: usize) -> f64 {
    let hub_all = whole(hub, turn);
    let mut least = f64::INFINITY;
    for seg in segments(shaft) {
        for q in samples(&seg, steps) {
            for h in &hub_all {
                least = least.min(distance(q, h));
            }
        }
    }
    least
}

#[test]
fn a_spline_sits_in_its_hub_with_the_smallest_clearance_all_round() {
    for (name, shaft) in splines() {
        for f in [fit(0.05, 0.3, 0.2), fit(0.2, 0.1, 0.4), fit(0.3, 0.5, 0.5)] {
            let hub = hub_for(&shaft, &f).unwrap_or_else(|e| panic!("{name} {f:?}: {e}"));
            let (so, ho) = (
                shaft.outline().unwrap_or_else(|e| panic!("{e}")),
                hub.outline().unwrap_or_else(|e| panic!("{name}: {e}")),
            );
            sound_outline(
                name,
                &ho,
                hub.minor_diameter / 2.0,
                hub.major_diameter / 2.0,
            );
            // The numbers: flanks, bottoms and tips are where the fit says, to the bit.
            assert_eq!(
                hub.space_width,
                2.0 * (shaft.tooth_width / 2.0 + f.side_clearance)
            );
            assert_eq!(
                hub.major_diameter,
                2.0 * (shaft.major_diameter / 2.0 + f.major_clearance)
            );
            assert_eq!(
                hub.minor_diameter,
                2.0 * (shaft.minor_diameter / 2.0 + f.minor_clearance)
            );
            let least = f
                .side_clearance
                .min(f.major_clearance)
                .min(f.minor_clearance);
            let gap = least_gap(&so, &ho, 0.0, 400);
            assert!(gap >= least - 1e-9, "{name} {f:?}: gap {gap} below {least}");
            assert!(gap <= least + 2e-4, "{name} {f:?}: gap {gap} above {least}");
        }
    }
}

#[test]
fn a_serrated_shaft_sits_in_its_hub_with_the_smallest_clearance() {
    for (name, shaft, rounds) in serrations() {
        for f in [
            serration_fit(0.01, 0.02, 0.02, rounds),
            serration_fit(0.03, 0.02, 0.05, rounds),
        ] {
            let hub = serration_hub_for(&shaft, &f).unwrap_or_else(|e| panic!("{name}: {e}"));
            let (so, ho) = (
                shaft.outline().unwrap_or_else(|e| panic!("{e}")),
                hub.outline().unwrap_or_else(|e| panic!("{name}: {e}")),
            );
            let least = f
                .side_clearance
                .min(f.major_clearance)
                .min(f.minor_clearance);
            let gap = least_gap(&so, &ho, 0.0, 300);
            assert!(gap >= least - 1e-9, "{name} {f:?}: gap {gap} below {least}");
            assert!(gap <= least + 2e-4, "{name} {f:?}: gap {gap} above {least}");
            // The side clearance is at right angles to the flank: the hub's flank line is
            // parallel to the shaft's and `side` away.
            let (ls, lh) = (lines(&so), lines(&ho));
            let longest = |v: &[(P, P)]| {
                v.iter()
                    .copied()
                    .filter(|(a, _)| a[1] > 0.0)
                    .max_by(|a, b| len(sub(a.1, a.0)).total_cmp(&len(sub(b.1, b.0))))
                    .unwrap_or_else(|| panic!())
            };
            let (a, b) = (longest(&ls), longest(&lh));
            let d = sub(a.1, a.0);
            let slant = cross(d, sub(b.1, b.0)) / (len(d) * len(sub(b.1, b.0)));
            assert!(slant.abs() < 1e-14, "{name}: not parallel, {slant}");
            let off = cross(d, sub(b.0, a.0)).abs() / len(d);
            assert!((off - f.side_clearance).abs() < 1e-13, "{name}: {off}");
            assert!(hub.major_diameter().is_ok() && hub.minor_diameter().is_ok());
        }
    }
}

/// The turn at which the lower flank's line of a hub (in the hub's frame, the line through
/// `(0, -c - side)` along the axis for a spline) reaches the point `q` of the shaft's lower
/// side, turning counter-clockwise: from `R sin(a - turn) = -(c + side)`.
fn first_contact_with_line(q: P, level: f64) -> f64 {
    let (r, a) = (len(q), fmath::atan2(q[1], q[0]));
    (a + fmath::asin(level / r)).rem_euclid(TAU)
}

#[test]
fn the_turning_play_is_the_turn_of_the_first_corner_to_reach_the_hub_flank() {
    // Sharp and chamfered spline: the play is the least turn of the shaft's lower corners (in the
    // hub's frame) onto the hub's lower flank, `R sin(a - turn) = -(c + side)`.
    for (tip, round) in [
        (TipCorner::Plain, 0.0),
        (TipCorner::Chamfer { size: 0.3 }, 0.0),
    ] {
        let shaft = spline(tip, round);
        let f = StraightFit {
            hub_root_round: 0.0,
            hub_tip_round: 0.0,
            ..fit(0.05, 0.3, 0.2)
        };
        let play = turning_play(&shaft, &f).unwrap_or_else(|e| panic!("{e}"));
        let o = shaft.outline().unwrap_or_else(|e| panic!("{e}"));
        let level = shaft.tooth_width / 2.0 + f.side_clearance;
        let want = lines(&o)
            .iter()
            .flat_map(|(a, b)| [*a, *b])
            .filter(|q| q[1] < 0.0)
            .map(|q| first_contact_with_line(q, level))
            .fold(f64::INFINITY, f64::min);
        assert!(
            play <= want + 1e-12 && want - play < 1e-6,
            "{tip:?}: {play} against {want}"
        );
        // For the sharp corner it is `asin((c + side)/R) - asin(c/R)`.
        if tip == TipCorner::Plain {
            let (c, r) = (shaft.tooth_width / 2.0, shaft.major_diameter / 2.0);
            let closed = fmath::asin(level / r) - fmath::asin(c / r);
            assert!(
                play <= closed + 1e-12 && closed - play < 1e-6,
                "{play} against {closed}"
            );
        }
    }
}

#[test]
fn a_hub_turns_by_its_play_and_no_further() {
    // The least distance from shaft to the hub turned by the play is zero (to the sampling) and
    // falls from the clearance towards it as the hub turns; just short of the play it is not.
    for (name, shaft) in splines() {
        let f = fit(0.05, 0.3, 0.2);
        let play = turning_play(&shaft, &f).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(
            play > 0.0 && play < TAU / f64::from(shaft.teeth),
            "{name}: {play}"
        );
        let (so, ho) = (
            shaft.outline().unwrap_or_else(|e| panic!("{e}")),
            hub_for(&shaft, &f)
                .and_then(|h| h.outline())
                .unwrap_or_else(|e| panic!("{name}: {e}")),
        );
        let at = least_gap(&so, &ho, play, 1200);
        assert!(at < 2e-4, "{name}: gap {at} at the play {play}");
        let before = least_gap(&so, &ho, 0.97 * play, 400);
        let r = shaft.minor_diameter / 2.0;
        assert!(
            before > 0.01 * play * r,
            "{name}: gap {before} short of the play"
        );
        // Turning the other way is the same by symmetry: the play is the same.
        let back = least_gap(&so, &ho, -play, 1200);
        assert!(back < 2e-4, "{name}: gap {back} at minus the play");
    }
    for (name, shaft, rounds) in serrations() {
        let f = serration_fit(0.01, 0.02, 0.02, rounds);
        let play = serration_play(&shaft, &f).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(
            play > 0.0 && play < TAU / f64::from(shaft.teeth),
            "{name}: {play}"
        );
        let ho = serration_hub_for(&shaft, &f)
            .and_then(|h| h.outline())
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let so = shaft.outline().unwrap_or_else(|e| panic!("{e}"));
        let at = least_gap(&so, &ho, play, 600);
        assert!(at < 2e-4, "{name}: gap {at} at the play {play}");
        let before = least_gap(&so, &ho, 0.97 * play, 300);
        assert!(
            before > 1e-4 * play,
            "{name}: gap {before} short of the play"
        );
    }
}

fn why(e: Result<impl core::fmt::Debug, TeethError>) -> TeethRefusal {
    match e {
        Err(TeethError::Refused(r)) => r,
        other => panic!("not refused: {other:?}"),
    }
}

#[test]
fn what_cannot_be_made_is_refused_by_its_cause() {
    let good = spline(TipCorner::Chamfer { size: 0.3 }, 0.3);
    let out = |s: StraightSpline| why(s.outline());
    // Neighbouring teeth meeting at the root; a flank that misses the minor circle.
    assert_eq!(
        out(StraightSpline {
            teeth: 12,
            tooth_width: 6.5,
            ..good
        }),
        TeethRefusal::TeethMeetAtRoot
    );
    assert_eq!(
        out(StraightSpline {
            tooth_width: 24.0,
            ..good
        }),
        TeethRefusal::FlankMissesCircles
    );
    assert_eq!(
        out(StraightSpline {
            tip: TipCorner::Round { radius: 3.5 },
            ..good
        }),
        TeethRefusal::PointedBelowTip
    );
    assert_eq!(
        out(StraightSpline {
            tip: TipCorner::Round { radius: 14.5 },
            ..good
        }),
        TeethRefusal::OuterRoundTooLarge
    );
    assert_eq!(
        out(StraightSpline {
            tip: TipCorner::Chamfer { size: 4.0 },
            ..good
        }),
        TeethRefusal::PointedBelowTip
    );
    // A chamfer that starts past the axis, beyond the major circle on the far side.
    assert_eq!(
        out(StraightSpline {
            tip: TipCorner::Chamfer { size: 30.0 },
            ..good
        }),
        TeethRefusal::ChamferTooLarge
    );
    assert_eq!(
        out(StraightSpline {
            root_round: 5.0,
            ..good
        }),
        TeethRefusal::NoFlankLeft
    );
    assert_eq!(
        out(StraightSpline {
            minor_diameter: 28.0,
            ..good
        }),
        TeethRefusal::MinorNotBelowMajor
    );
    assert!(matches!(
        out(StraightSpline { teeth: 1, ..good }),
        TeethRefusal::OutOfRange { .. }
    ));
    // Rounds at the hub's corners that would come closer to the shaft than the clearance.
    let close = |hub_root_round: f64, hub_tip_round: f64| StraightFit {
        hub_root_round,
        hub_tip_round,
        ..fit(0.05, 0.3, 0.2)
    };
    assert_eq!(
        why(hub_for(&good, &close(1.0, 0.3))),
        TeethRefusal::HubRootRoundsTooClose
    );
    assert_eq!(
        why(hub_for(&good, &close(0.2, 0.0))),
        TeethRefusal::HubTipsTooClose
    );
    assert!(hub_for(&good, &close(0.2, 0.3)).is_ok());
    // A minor clearance that takes the hub's teeth past the shaft's major circle.
    assert_eq!(
        why(hub_for(&good, &fit(0.05, 0.3, 3.0))),
        TeethRefusal::MinorClearanceTooLarge
    );
    // A serration whose flanks would meet below the major circle, and so many teeth that the
    // quarter-pitch construction is pointed.
    let s = serration(TipCorner::Plain, 0.0);
    assert_eq!(
        why(Serration {
            teeth: 2,
            minor_diameter: 14.0,
            flank_angle: 160.0,
            ..s
        }
        .outline()),
        TeethRefusal::PointedBelowTip
    );
    // A flank at 150 degrees on 36 teeth lies beyond the minor circle: it misses it.
    assert_eq!(
        why(Serration {
            flank_angle: 150.0,
            ..s
        }
        .outline()),
        TeethRefusal::FlankMissesCircles
    );
    assert_eq!(
        why(Serration { teeth: 200, ..s }.outline()),
        TeethRefusal::PointedBelowTip
    );
    assert!(matches!(
        why(Serration {
            flank_angle: 180.0,
            ..s
        }
        .outline()),
        TeethRefusal::OutOfRange { .. }
    ));
    assert!(matches!(
        why(Serration {
            flank_angle: f64::NAN,
            ..s
        }
        .outline()),
        TeethRefusal::OutOfRange { .. }
    ));
}

#[test]
fn the_refusal_of_hub_rounds_is_where_the_measured_gap_falls_below_the_clearance() {
    let shaft = spline(TipCorner::Round { radius: 0.4 }, 0.3);
    let base = fit(0.05, 0.3, 0.2);
    let so = shaft.outline().unwrap_or_else(|e| panic!("{e}"));
    let accepted = |f: StraightFit| hub_for(&shaft, &f).is_ok();
    // The largest hub root round accepted, by halving between accepted and refused.
    let (mut good, mut bad) = (0.0, 2.9);
    let with_root = |r: f64| StraightFit {
        hub_root_round: r,
        ..base
    };
    assert!(accepted(with_root(good)) && !accepted(with_root(bad)));
    for _ in 0..50 {
        let middle = 0.5 * (good + bad);
        if accepted(with_root(middle)) {
            good = middle;
        } else {
            bad = middle;
        }
    }
    assert!(good > 0.4, "{good}");
    let hub = hub_for(&shaft, &with_root(good)).unwrap_or_else(|e| panic!("{e}"));
    let gap = |hub: &StraightHub| {
        let ho = hub.outline().unwrap_or_else(|e| panic!("{e}"));
        least_gap(&so, &ho, 0.0, 1500)
    };
    let at_limit = gap(&hub);
    assert!(
        (at_limit - 0.05).abs() < 3e-5,
        "at the limit: least gap {at_limit}"
    );
    let beyond = gap(&StraightHub {
        root_round: good + 0.05,
        ..hub
    });
    assert!(beyond < 0.05 - 1e-3, "beyond the limit: least gap {beyond}");
    // The same at the tips of the hub's teeth: the smallest round accepted.
    let with_tip = |r: f64| StraightFit {
        hub_tip_round: r,
        ..base
    };
    let (mut bad, mut good) = (0.0, 0.3);
    assert!(accepted(with_tip(good)) && !accepted(with_tip(bad)));
    for _ in 0..50 {
        let middle = 0.5 * (good + bad);
        if accepted(with_tip(middle)) {
            good = middle;
        } else {
            bad = middle;
        }
    }
    let hub = hub_for(&shaft, &with_tip(good)).unwrap_or_else(|e| panic!("{e}"));
    let at_limit = gap(&hub);
    assert!(
        (at_limit - 0.05).abs() < 3e-5,
        "at the limit: least gap {at_limit}"
    );
    let beyond = gap(&StraightHub {
        tip_round: (good - 0.03).max(0.0),
        ..hub
    });
    assert!(beyond < 0.05 - 1e-3, "beyond the limit: least gap {beyond}");
}

/// A small deterministic generator for the sweeps.
struct Dice(u64);

impl Dice {
    fn roll(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn pick<T: Copy>(&mut self, from: &[T]) -> T {
        from[(self.roll() % from.len() as u64) as usize]
    }
}

const HOSTILE: [f64; 14] = [
    f64::NAN,
    f64::INFINITY,
    f64::NEG_INFINITY,
    f64::MAX,
    -1.0,
    0.0,
    -0.0,
    1e-300,
    1e-9,
    0.3,
    3.0,
    23.0,
    28.0,
    1e150,
];
const HOSTILE_COUNTS: [u32; 7] = [0, 1, 2, 6, 36, 1000, u32::MAX];

fn sound(r: &Result<Outline, TeethError>) -> bool {
    match r {
        Ok(o) => {
            assert!(o.gap().is_finite());
            for p in o.tooth() {
                assert!(p.start().x.is_finite() && p.end().y.is_finite());
            }
            true
        }
        Err(_) => false,
    }
}

#[test]
fn hostile_numbers_never_panic() {
    let mut dice = Dice(7);
    let tips = |dice: &mut Dice| match dice.roll() % 3 {
        0 => TipCorner::Plain,
        1 => TipCorner::Chamfer {
            size: dice.pick(&HOSTILE),
        },
        _ => TipCorner::Round {
            radius: dice.pick(&HOSTILE),
        },
    };
    for _ in 0..3000 {
        let shaft = StraightSpline {
            teeth: dice.pick(&HOSTILE_COUNTS),
            major_diameter: dice.pick(&HOSTILE),
            minor_diameter: dice.pick(&HOSTILE),
            tooth_width: dice.pick(&HOSTILE),
            root_round: dice.pick(&HOSTILE),
            tip: tips(&mut dice),
        };
        let f = StraightFit {
            side_clearance: dice.pick(&HOSTILE),
            major_clearance: dice.pick(&HOSTILE),
            minor_clearance: dice.pick(&HOSTILE),
            hub_root_round: dice.pick(&HOSTILE),
            hub_tip_round: dice.pick(&HOSTILE),
        };
        sound(&shaft.outline());
        if let Ok(hub) = hub_for(&shaft, &f) {
            sound(&hub.outline());
        }
        let _ = turning_play(&shaft, &f).map(|p| assert!(p.is_finite() && p >= 0.0));
        let hub = StraightHub {
            teeth: dice.pick(&HOSTILE_COUNTS),
            major_diameter: dice.pick(&HOSTILE),
            minor_diameter: dice.pick(&HOSTILE),
            space_width: dice.pick(&HOSTILE),
            root_round: dice.pick(&HOSTILE),
            tip_round: dice.pick(&HOSTILE),
        };
        sound(&hub.outline());
        let serrated = Serration {
            teeth: dice.pick(&HOSTILE_COUNTS),
            major_diameter: dice.pick(&HOSTILE),
            minor_diameter: dice.pick(&HOSTILE),
            flank_angle: dice.pick(&[f64::NAN, 0.0, 1e-300, 45.0, 90.0, 179.0, 180.0, 1e9]),
            tip: tips(&mut dice),
            root_round: dice.pick(&HOSTILE),
        };
        sound(&serrated.outline());
        let _ = serrated.sharp_tip_radius().map(|r| assert!(r.is_finite()));
        if let Ok(hub) = serration_hub_for(&serrated, &f) {
            sound(&hub.outline());
            let _ = SerratedHub::major_diameter(&hub).map(|d| assert!(d.is_finite()));
            let _ = hub.minor_diameter().map(|d| assert!(d.is_finite()));
        }
        let _ = serration_play(&serrated, &f).map(|p| assert!(p.is_finite() && p >= 0.0));
    }
}

#[test]
fn plausible_numbers_give_a_sound_spline_or_a_refusal() {
    let mut dice = Dice(11);
    let (mut made, mut fitted) = (0, 0);
    for _ in 0..1500 {
        let major = dice.pick(&[8.0, 16.0, 28.0, 50.0, 120.0]);
        let shaft = StraightSpline {
            teeth: dice.pick(&[2, 3, 4, 6, 8, 10, 16, 24]),
            major_diameter: major,
            minor_diameter: major * dice.pick(&[0.6, 0.8, 0.9, 0.97]),
            tooth_width: major * dice.pick(&[0.05, 0.1, 0.2, 0.3, 0.5]),
            root_round: major * dice.pick(&[0.0, 0.005, 0.01, 0.05]),
            tip: match dice.roll() % 3 {
                0 => TipCorner::Plain,
                1 => TipCorner::Chamfer {
                    size: major * dice.pick(&[0.002, 0.01, 0.05]),
                },
                _ => TipCorner::Round {
                    radius: major * dice.pick(&[0.002, 0.01, 0.05]),
                },
            },
        };
        let f = StraightFit {
            side_clearance: dice.pick(&[0.0, 0.01, 0.05, 0.2]),
            major_clearance: dice.pick(&[0.0, 0.05, 0.3]),
            minor_clearance: dice.pick(&[0.0, 0.05, 0.3]),
            hub_root_round: major * dice.pick(&[0.0, 0.005, 0.02]),
            hub_tip_round: major * dice.pick(&[0.0, 0.005, 0.02]),
        };
        let o = shaft.outline();
        if sound(&o) {
            made += 1;
            if let Ok(hub) = hub_for(&shaft, &f) {
                assert!(sound(&hub.outline()), "{shaft:?} {f:?}");
                // The play is a certified search (a gap per step): one fit in eight.
                if fitted % 8 == 0 {
                    let play =
                        turning_play(&shaft, &f).unwrap_or_else(|e| panic!("{shaft:?} {f:?}: {e}"));
                    assert!(play.is_finite() && play >= 0.0 && play < TAU / f64::from(shaft.teeth));
                }
                fitted += 1;
            }
        }
    }
    assert!(made > 300 && fitted > 150, "{made} made, {fitted} fitted");
    let mut made = 0;
    for _ in 0..800 {
        let major = dice.pick(&[6.0, 12.0, 20.0, 40.0]);
        let shaft = Serration {
            teeth: dice.pick(&[12, 24, 36, 48, 72]),
            major_diameter: major,
            minor_diameter: major * dice.pick(&[0.9, 0.93, 0.96]),
            flank_angle: dice.pick(&[45.0, 60.0, 90.0, 120.0]),
            tip: if dice.roll().is_multiple_of(2) {
                TipCorner::Plain
            } else {
                TipCorner::Round {
                    radius: major * 0.003,
                }
            },
            root_round: major * dice.pick(&[0.0, 0.002, 0.004]),
        };
        if sound(&shaft.outline()) {
            made += 1;
            let f = serration_fit(0.01, 0.02, 0.02, [0.0, 0.0]);
            if serration_hub_for(&shaft, &f).is_ok() && made % 4 == 0 {
                let play = serration_play(&shaft, &f).unwrap_or_else(|e| panic!("{shaft:?}: {e}"));
                assert!(play.is_finite() && play > 0.0);
            }
        }
    }
    assert!(made > 100, "{made} serrations made");
}

/// A serration whose flanks are all but parallel has no sharp tip to give: the answer is
/// a refusal or a finite radius, never a number that is not one.
#[test]
fn a_serration_with_all_but_parallel_flanks_has_no_sharp_tip_to_give() {
    for flank_angle in [f64::MIN_POSITIVE, 1e-300, 1e-12] {
        let serration = Serration {
            teeth: 36,
            major_diameter: 20.0,
            minor_diameter: 18.8,
            flank_angle,
            tip: TipCorner::Round { radius: 0.1 },
            root_round: 0.03,
        };
        match serration.sharp_tip_radius() {
            Ok(r) => assert!(r.is_finite(), "{flank_angle:e}: {r}"),
            Err(TeethError::Refused(_)) => {}
            Err(e) => panic!("{flank_angle:e}: {e:?}"),
        }
    }
}
