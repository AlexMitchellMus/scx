// Written for solidcorex. Apache-2.0.
//! Truths of the views (TE6): chords within the aim of the exact piece, every spline span's
//! bound holding against it at dense parameters, and the sections against closed forms.
#![allow(clippy::panic, clippy::indexing_slicing, clippy::expect_used)] // a test helper names the case it fails on

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs::fit::{CurveFn, Ended};
use scx_planar::Segment;
use scx_teeth::section::{
    ChamferRefusal, EndChamfer, Kind, chamfer_plane, chamfer_section, cutter_section, outline_loop,
    space_region, tooth_at,
};
use scx_teeth::{
    Drawn, HubFit, InvoluteRack, MOST_ITEMS, Outline, Piece, SectionRefusal, Side, TooMany,
    ViewError, external, hub,
};

fn budget() -> Budget {
    Budget::unlimited()
}

fn shaft_of(module: f64, teeth: u32, shift: f64) -> InvoluteRack {
    InvoluteRack {
        module,
        teeth,
        pressure_angle: 20.0_f64.to_radians(),
        addendum: 1.0,
        dedendum: 1.25,
        shift,
        tip_round: 0.3,
        thinning: 0.0,
    }
}

fn fit() -> HubFit {
    HubFit {
        side_clearance: 0.06,
        hub_addendum: 0.5,
        tip_clearance: 0.2,
        hub_fillet_radius: 0.3,
        form_clearance: 0.05,
    }
}

/// Outlines of a plain shaft, an undercut one, a shifted one, a sharp-tooled one and a hub.
fn outlines() -> Vec<(&'static str, Outline)> {
    let make = |r: &InvoluteRack| external(r, &mut budget(), &Stop::new()).expect("shaft");
    vec![
        ("shaft 20", make(&shaft_of(2.0, 20, 0.0))),
        ("shaft 7 undercut", make(&shaft_of(3.0, 7, 0.0))),
        ("shaft 10 shifted", make(&shaft_of(3.0, 10, 0.5))),
        (
            "sharp tool",
            make(&InvoluteRack {
                tip_round: 0.0,
                ..shaft_of(2.0, 30, 0.0)
            }),
        ),
        (
            "hub 20",
            hub(&shaft_of(2.0, 20, 0.0), &fit(), &mut budget(), &Stop::new()).expect("hub"),
        ),
    ]
}

/// The exact piece at `t`, in the view's parameter: a segment has none here.
fn exact(piece: &Piece, t: f64) -> [f64; 2] {
    match piece {
        Piece::Flank(c, Side::Lower) => mirror(c.eval(t)),
        Piece::Flank(c, Side::Upper) => c.eval(-t),
        Piece::Fillet(c, Side::Lower) => mirror(c.eval(t)),
        Piece::Fillet(c, Side::Upper) => c.eval(-t),
        Piece::HubFlank(c, Side::Lower) => mirror(c.eval(t)),
        Piece::HubFlank(c, Side::Upper) => c.eval(-t),
        _ => panic!("a segment has no parameter here"),
    }
}

fn mirror([x, y]: [f64; 2]) -> [f64; 2] {
    [x, -y]
}

/// The domain of the view of a curve piece.
fn domain(piece: &Piece) -> (f64, f64) {
    let (d, upper) = match piece {
        Piece::Flank(c, s) => (c.domain(), *s == Side::Upper),
        Piece::Fillet(c, s) => (c.domain(), *s == Side::Upper),
        Piece::HubFlank(c, s) => (c.domain(), *s == Side::Upper),
        _ => panic!("a segment has no domain here"),
    };
    if upper {
        (-d.max(), -d.min())
    } else {
        (d.min(), d.max())
    }
}

/// Distance from `p` to the segment `a b`.
fn to_chord(p: [f64; 2], a: Point2, b: Point2) -> f64 {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let len2 = dx * dx + dy * dy;
    let u = if len2 == 0.0 {
        0.0
    } else {
        (((p[0] - a.x) * dx + (p[1] - a.y) * dy) / len2).clamp(0.0, 1.0)
    };
    fmath::hypot(p[0] - a.x - u * dx, p[1] - a.y - u * dy)
}

fn to_chain(p: [f64; 2], chain: &[Point2], closed: bool) -> f64 {
    let n = chain.len();
    let last = if closed { n } else { n - 1 };
    (0..last)
        .map(|i| to_chord(p, chain[i], chain[(i + 1) % n]))
        .fold(f64::INFINITY, f64::min)
}

/// Dense points of any piece: a curve by its parameter, an arc or line by `point_at`.
fn dense(piece: &Piece, count: usize) -> Vec<[f64; 2]> {
    (0..=count)
        .map(|i| {
            let u = i as f64 / count as f64;
            if let Piece::Segment(s) = piece {
                let p = s.point_at(u);
                [p.x, p.y]
            } else {
                let (lo, hi) = domain(piece);
                exact(piece, lo + (hi - lo) * u)
            }
        })
        .collect()
}

#[test]
fn every_piece_chord_is_within_the_aim_of_the_exact_piece() {
    for (name, o) in outlines() {
        let scale = o
            .tooth()
            .iter()
            .map(|p| fmath::hypot(p.start().x, p.start().y))
            .fold(0.0, f64::max);
        for aim in [scale * 1e-3, scale * 1e-5, scale * 1e-8] {
            for (k, piece) in o.tooth().iter().enumerate() {
                let chain = piece
                    .sampled(aim, &mut budget(), &Stop::new())
                    .unwrap_or_else(|e| panic!("{name} piece {k} aim {aim}: {e}"));
                assert!(
                    chain.bound() <= aim,
                    "{name} {k}: bound {} aim {aim}",
                    chain.bound()
                );
                let pts = chain.points();
                assert_eq!(
                    pts.first().copied(),
                    Some(piece.start()),
                    "{name} {k}: start"
                );
                let worst = dense(piece, 3000)
                    .into_iter()
                    .map(|p| to_chain(p, pts, false))
                    .fold(0.0, f64::max);
                assert!(
                    worst <= chain.bound(),
                    "{name} piece {k} aim {aim}: worst {worst} over bound {}",
                    chain.bound()
                );
            }
        }
    }
}

#[test]
fn a_finer_aim_never_gives_fewer_points() {
    for (name, o) in outlines() {
        for (k, piece) in o.tooth().iter().enumerate() {
            let mut last = 0;
            for aim in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
                let n = piece
                    .sampled(aim, &mut budget(), &Stop::new())
                    .expect("chain")
                    .points()
                    .len();
                assert!(
                    n >= last,
                    "{name} piece {k}: {n} points at {aim} after {last}"
                );
                last = n;
            }
        }
    }
}

#[test]
fn an_arc_takes_the_chords_its_sagitta_needs() {
    // A quarter of a circle of radius 10: n chords leave a sagitta 10 (1 - cos(pi/4n)).
    let arc = Piece::Segment(Segment::arc(
        Point2::new(0.0, 0.0),
        Point2::new(10.0, 0.0),
        Point2::new(0.0, 10.0),
        Sense::Forward,
    ));
    for aim in [1e-1, 1e-2, 1e-3, 1e-5] {
        let c = arc.sampled(aim, &mut budget(), &Stop::new()).expect("arc");
        let n = c.points().len() - 1;
        let sag = |n: usize| 10.0 * (1.0 - fmath::cos(FRAC_PI_2 / (2.0 * n as f64)));
        assert!(
            sag(n) <= aim,
            "n={n}: sagitta {} over the aim {aim}",
            sag(n)
        );
        // Within a few chords of the least (the margin and the quarter-turn floor).
        assert!(
            n == 1 || sag(n - 1) > aim * 0.5,
            "n={n} is far over the least for {aim}"
        );
        for p in c.points() {
            assert!(
                (fmath::hypot(p.x, p.y) - 10.0).abs() < 1e-13,
                "vertex off the circle"
            );
        }
        assert!(c.bound() <= aim);
    }
    // A half turn takes at least two chords (a chord of a half turn is a diameter, not the
    // arc's chord).
    let half = Piece::Segment(Segment::arc(
        Point2::new(0.0, 0.0),
        Point2::new(10.0, 0.0),
        Point2::new(-10.0, 0.0),
        Sense::Reversed,
    ));
    let c = half
        .sampled(1e6, &mut budget(), &Stop::new())
        .expect("half");
    assert!(c.points().len() >= 3);
    assert!(
        c.points().iter().all(|p| p.y <= 1e-12),
        "the clockwise half runs below the axis"
    );
}

#[test]
fn the_aim_and_the_budget_are_refused_by_cause() {
    let o = &outlines()[0].1;
    let p = &o.tooth()[1];
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            p.sampled(bad, &mut budget(), &Stop::new()),
            Err(ViewError::Aim { .. })
        ));
        assert!(matches!(
            p.nurbs(bad, 3, &mut budget(), &Stop::new()),
            Err(ViewError::Fit(_))
        ));
    }
    // An aim under the rounding of the evaluation.
    assert!(matches!(
        p.sampled(1e-300, &mut budget(), &Stop::new()),
        Err(ViewError::AimTooFine { .. })
    ));
    // A budget too small.
    assert!(matches!(
        p.sampled(1e-6, &mut Budget::new(3), &Stop::new()),
        Err(ViewError::Exhausted(_))
    ));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        p.sampled(1e-6, &mut budget(), &stop),
        Err(ViewError::Stopped(_))
    ));
}

#[test]
fn the_outline_points_are_closed_symmetric_and_within_the_aim() {
    for (name, o) in outlines() {
        let aim = 1e-3;
        let s = o.points(aim, &mut budget(), &Stop::new()).expect(name);
        assert!(s.bound() <= aim);
        let pts = s.points();
        let per = pts.len() / o.teeth() as usize;
        assert_eq!(per * o.teeth() as usize, pts.len(), "{name}: whole teeth");
        // Tooth k is the first turned by the exact turn, vertex for vertex.
        for k in [1, o.teeth() / 2, o.teeth() - 1] {
            let [c, sn] = o.turn(k);
            for i in 0..per {
                let p = pts[i];
                let q = pts[k as usize * per + i];
                let want = [p.x * c - p.y * sn, p.x * sn + p.y * c];
                assert_eq!([q.x, q.y], want, "{name}: tooth {k} vertex {i}");
            }
        }
        // The exact outline, every tooth, is within the bound of the closed chain.
        for k in 0..o.teeth() {
            let [c, sn] = o.turn(k);
            for piece in o.tooth() {
                for p in dense(piece, 200) {
                    let q = [p[0] * c - p[1] * sn, p[0] * sn + p[1] * c];
                    let d = to_chain(q, pts, true);
                    assert!(d <= s.bound(), "{name}: tooth {k} point {q:?} is {d} off");
                }
            }
        }
        // And the chain is counter-clockwise about the axis.
        let area: f64 = (0..pts.len())
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
                a.x * b.y - a.y * b.x
            })
            .sum::<f64>()
            / 2.0;
        assert!(area > 0.0, "{name}: area {area}");
    }
}

#[test]
fn every_nurbs_span_bound_holds_against_the_exact_piece() {
    for (name, o) in outlines() {
        for (k, piece) in o.tooth().iter().enumerate() {
            let aim = 2e-4;
            for degree in [2, 3, 5] {
                let fit = piece
                    .nurbs(aim, degree, &mut budget(), &Stop::new())
                    .unwrap_or_else(|e| panic!("{name} {k} degree {degree}: {e}"));
                let Some(fit) = fit else {
                    assert!(matches!(piece, Piece::Segment(_)), "{name} {k}");
                    continue;
                };
                assert_eq!(fit.ended, Ended::Within, "{name} {k} degree {degree}");
                assert!(
                    fit.bound <= aim,
                    "{name} {k}: bound {} over {aim}",
                    fit.bound
                );
                let (lo, hi) = domain(piece);
                assert_eq!(
                    (fit.curve.domain().min(), fit.curve.domain().max()),
                    (lo, hi)
                );
                // The fit starts and ends on the piece's ends.
                let ends = [piece.start(), piece.end()];
                let c = &fit.curve;
                let at = |t: f64| c.point(t, Approach::Above).expect("point");
                let (p0, p1) = (at(lo), c.point(hi, Approach::Below).expect("end"));
                assert!(
                    fmath::hypot(p0[0] - ends[0].x, p0[1] - ends[0].y) < 1e-12,
                    "{name} {k} start"
                );
                assert!(
                    fmath::hypot(p1[0] - ends[1].x, p1[1] - ends[1].y) < 1e-12,
                    "{name} {k} end"
                );
                // Every span's bound against the exact piece at 400 parameters inside it.
                for sb in &fit.spans {
                    for i in 0..=400 {
                        let t =
                            sb.span.min() + (sb.span.max() - sb.span.min()) * f64::from(i) / 400.0;
                        let (f, e) = (c.point(t, Approach::Above).expect("fit"), exact(piece, t));
                        let d = fmath::hypot(f[0] - e[0], f[1] - e[1]);
                        assert!(
                            d <= sb.bound + 1e-13,
                            "{name} {k} degree {degree}: |fit - exact| = {d} over bound {} at {t}",
                            sb.bound
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_looser_aim_never_needs_more_spans() {
    for (name, o) in outlines() {
        for piece in o.tooth().iter().filter(|p| !matches!(p, Piece::Segment(_))) {
            let mut last = usize::MAX;
            for aim in [1e-6, 1e-5, 1e-4, 1e-3, 1e-2] {
                let n = piece
                    .nurbs(aim, 3, &mut budget(), &Stop::new())
                    .expect("fit")
                    .expect("curve")
                    .spans
                    .len();
                assert!(n <= last, "{name}: {n} spans at {aim} after {last}");
                last = n;
            }
        }
    }
}

#[test]
fn drawn_pieces_are_joined_cubics_within_their_bound() {
    for (name, o) in outlines() {
        for (k, piece) in o.tooth().iter().enumerate() {
            let d = piece.draw(1e-4, &mut budget(), &Stop::new()).expect(name);
            let segs = d.segments();
            assert!(d.bound() <= 1e-4);
            if let Piece::Segment(s) = piece {
                assert_eq!(segs, [*s]);
                assert_eq!(d.bound(), 0.0);
                continue;
            }
            assert!(segs.iter().all(|s| matches!(s, Segment::Cubic { .. })));
            for w in segs.windows(2) {
                assert_eq!(w[0].end(), w[1].start(), "{name} {k}: spans share ends");
            }
            assert_eq!(d.joints().count(), segs.len() - 1);
            // Each exact point is within the bound of the dense chain of the cubics.
            let chain: Vec<Point2> = segs
                .iter()
                .flat_map(|s| (0..=400).map(|i| s.point_at(f64::from(i) / 400.0)))
                .collect();
            for p in dense(piece, 400) {
                // The chain's own chords add a sagitta far under the bound here.
                assert!(to_chain(p, &chain, false) <= d.bound() + 1e-9, "{name} {k}");
            }
            let rev = d.reversed();
            assert_eq!(
                rev.segments().first().map(Segment::start),
                Some(piece.end())
            );
            assert_eq!(rev.reversed(), d);
        }
    }
}

/// The area of a closed run of segments, by their dense points.
fn area_of(segs: &[Segment]) -> f64 {
    let mut pts = Vec::new();
    for s in segs {
        pts.extend((0..2000).map(|i| s.point_at(f64::from(i) / 2000.0)));
    }
    let n = pts.len();
    (0..n)
        .map(|i| pts[i].x * pts[(i + 1) % n].y - pts[i].y * pts[(i + 1) % n].x)
        .sum::<f64>()
        / 2.0
}

#[test]
fn the_loop_is_closed_turned_and_has_the_chord_area() {
    for (name, o) in outlines() {
        let l = outline_loop(&o, 0.0, 1e-5, &mut budget(), &Stop::new()).expect(name);
        let m = o.tooth().len();
        assert_eq!(l.pieces.len(), m * o.teeth() as usize);
        assert!(l.bound >= o.gap());
        // Closed: every end meets the next start within the bound; counter-clockwise.
        let n = l.segments.len();
        for i in 0..n {
            let (a, b) = (l.segments[i].end(), l.segments[(i + 1) % n].start());
            assert!(
                fmath::hypot(a.x - b.x, a.y - b.y) <= l.bound,
                "{name}: join {i}"
            );
        }
        assert!(area_of(&l.segments) > 0.0, "{name}");
        // The turn: a loop turned by `turn` is the same segments rotated, with the same area.
        let l2 = outline_loop(&o, 0.3, 1e-5, &mut budget(), &Stop::new()).expect(name);
        let (a1, a2) = (area_of(&l.segments), area_of(&l2.segments));
        assert!((a1 - a2).abs() < 1e-9 * a1, "{name}: {a1} vs {a2}");
        let (s, c) = fmath::sin_cos(0.3);
        let p = l.segments[3].start();
        let q = l2.segments[3].start();
        assert!(fmath::hypot(q.x - (p.x * c - p.y * s), q.y - (p.x * s + p.y * c)) < 1e-12);
        // Each tooth is the first turned: kinds repeat, and tops lie on the largest circle.
        for (j, piece) in l.pieces.iter().enumerate() {
            assert_eq!(piece.kind, l.pieces[j % m].kind);
            assert_eq!(piece.top, l.pieces[j % m].top);
        }
    }
    // A shaft's tooth has a top, and its middle is at its tooth's centre angle: tooth k at
    // 2 pi k / z.
    let o = &outlines()[0].1;
    let l = outline_loop(o, 0.0, 1e-5, &mut budget(), &Stop::new()).expect("loop");
    let tops: Vec<_> = l.pieces.iter().filter(|p| p.top).collect();
    assert_eq!(tops.len(), 20);
    for (k, t) in tops.iter().enumerate() {
        let want = TAU * k as f64 / 20.0;
        let d = (t.middle - want + PI).rem_euclid(TAU) - PI;
        assert!(d.abs() < 1e-12, "tooth {k}: top at {} not {want}", t.middle);
        assert_eq!(tooth_at(20, 0.0, t.middle), Some(k as u32));
    }
    assert_eq!(
        l.pieces.iter().filter(|p| p.kind == Kind::Flank).count(),
        40
    );
}

#[test]
fn tooth_at_counts_pitches_round_the_axis() {
    assert_eq!(tooth_at(12, 0.0, 0.0), Some(0));
    assert_eq!(tooth_at(12, 0.0, TAU / 12.0 * 5.0 + 0.1), Some(5));
    assert_eq!(tooth_at(12, 0.0, -TAU / 12.0), Some(11));
    assert_eq!(tooth_at(12, 1.0, 1.0 + TAU / 12.0 * 3.0), Some(3));
    assert_eq!(tooth_at(12, 0.0, TAU * 7.0 + 0.01), Some(0));
    assert_eq!(tooth_at(0, 0.0, 1.0), None);
    assert_eq!(tooth_at(12, 0.0, f64::NAN), None);
    assert_eq!(tooth_at(12, f64::INFINITY, 1.0), None);
}

/// The floor of the space between tooth 0 and tooth 1 of the loop, from the corner of tooth 1
/// down to the corner of tooth 0, and the loop's largest and its tip radius.
fn floor_of(o: &Outline) -> (Vec<Drawn>, f64) {
    let l = outline_loop(o, 0.0, 1e-6, &mut budget(), &Stop::new()).expect("loop");
    let m = o.tooth().len();
    // Pieces after tooth 0's tip arc, to tooth 1's tip arc (not including): flank, fillet, root
    // half; root half, fillet, flank.
    let tip = l.pieces.iter().position(|p| p.top).expect("a top");
    let (a, b) = (tip + 1, m + tip);
    let first = l.pieces[a].first;
    let end = l.pieces[b - 1].first + l.pieces[b - 1].segments;
    let segs: Vec<Segment> = l.segments[first..end]
        .iter()
        .rev()
        .map(Segment::reversed)
        .collect();
    let tip_radius = match l.segments[l.pieces[tip].first] {
        Segment::Arc { start, .. } => fmath::hypot(start.x, start.y),
        _ => panic!("the top is an arc"),
    };
    (
        vec![Drawn::from_segments(segs, l.bound).expect("floor")],
        tip_radius,
    )
}

#[test]
fn the_space_region_and_the_disc_add_up() {
    for (name, o) in outlines().into_iter().take(4) {
        let (floor, tip) = floor_of(&o);
        let z = f64::from(o.teeth());
        let out_to = tip * 1.25;
        let region = space_region(&floor, out_to).expect(name);
        // Counter-clockwise and closed exactly at the ends it was given.
        let segs = &region.segments;
        assert_eq!(
            segs.last().map(Segment::end),
            floor[0].segments().first().map(Segment::start)
        );
        for w in segs.windows(2) {
            let (a, b) = (w[0].end(), w[1].start());
            assert!(
                fmath::hypot(a.x - b.x, a.y - b.y) < 1e-9,
                "{name}: region joins"
            );
        }
        let space = area_of(segs);
        assert!(space > 0.0, "{name}");
        // The disc of radius `out_to` is the outline's area, `z` spaces and `z` tops' rings.
        let l = outline_loop(&o, 0.0, 1e-6, &mut budget(), &Stop::new()).expect(name);
        let outline_area = area_of(&l.segments);
        let sweep: f64 = l
            .pieces
            .iter()
            .filter(|p| p.top)
            .map(|p| match l.segments[p.first] {
                Segment::Arc {
                    centre,
                    start,
                    end,
                    sense,
                } => {
                    let a = fmath::atan2(start.y - centre.y, start.x - centre.x);
                    let b = fmath::atan2(end.y - centre.y, end.x - centre.x);
                    (sense.sign() * (b - a)).rem_euclid(TAU)
                }
                _ => 0.0,
            })
            .sum();
        let rings = 0.5 * (out_to * out_to - tip * tip) * sweep;
        let disc = PI * out_to * out_to;
        let sum = outline_area + z * space + rings;
        assert!(
            ((sum - disc) / disc).abs() < 2e-6,
            "{name}: {sum} vs the disc {disc}"
        );
    }
}

#[test]
fn the_cutter_section_stands_on_the_middle_line() {
    let o = &outlines()[0].1;
    let (floor, tip) = floor_of(o);
    let z = f64::from(o.teeth());
    let out_to = tip + 3.0;
    let c = cutter_section(&floor, 10.0, 4.0, out_to).expect("cutter");
    // The space between tooth 0 and tooth 1 is centred at pi / z.
    assert!((c.middle - PI / z).abs() < 1e-12, "middle {}", c.middle);
    // Seen with the middle line on angle 0 the two corners are mirrors of each other.
    assert!((c.from[0] - c.to[0]).abs() < 1e-12 && (c.from[1] + c.to[1]).abs() < 1e-12);
    assert!(c.from[1] < 0.0 && c.to[1] > 0.0);
    // The walls rise along the middle line to `out_to` from the axis; the top is square to it.
    let (s, co) = fmath::sin_cos(c.middle);
    let n = c.segments.len();
    for seg in &c.segments[n - 3..] {
        assert!(matches!(seg, Segment::Line { .. }));
    }
    let top = c.segments[n - 2];
    for p in [top.start(), top.end()] {
        assert!((p.x * co + p.y * s - out_to).abs() < 1e-12);
    }
    assert_eq!(c.spans.iter().sum::<usize>(), n - 3);
    assert!((fmath::hypot(c.axis_at.x, c.axis_at.y) - 14.0).abs() < 1e-12);
    assert!(
        (c.axis_dir[0] * co + c.axis_dir[1] * s).abs() < 1e-15,
        "axis square to the middle"
    );
}

fn line_floor(a: [f64; 2], b: [f64; 2]) -> Vec<Drawn> {
    let d = Drawn::from_segments(
        vec![Segment::line(
            Point2::new(a[0], a[1]),
            Point2::new(b[0], b[1]),
        )],
        0.0,
    );
    vec![d.expect("one segment")]
}

#[test]
fn a_section_refuses_by_cause() {
    let at = |deg: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        [10.0 * c, 10.0 * s]
    };
    // The floor runs from `after` to `before`: the space is the angle from `before` round to
    // `after`.
    let floor = |wide: f64| line_floor(at(wide), at(0.0));
    assert!(cutter_section(&floor(169.0), 8.0, 1.0, 12.0).is_ok());
    assert_eq!(
        cutter_section(&floor(170.5), 8.0, 1.0, 12.0).unwrap_err(),
        SectionRefusal::TooWide
    );
    assert!(
        space_region(&floor(170.5), 12.0).is_ok(),
        "a wide space ends square"
    );
    assert!(space_region(&floor(359.0), 12.0).is_ok());
    assert_eq!(
        space_region(&floor(0.0), 12.0).unwrap_err(),
        SectionRefusal::NoWidth
    );
    assert_eq!(
        space_region(&floor(90.0), 10.0).unwrap_err(),
        SectionRefusal::CircleInside
    );
    assert_eq!(
        space_region(&floor(90.0), f64::NAN).unwrap_err(),
        SectionRefusal::CircleInside
    );
    assert_eq!(
        cutter_section(&line_floor([f64::NAN, 1.0], [1.0, 0.0]), 1.0, 1.0, 5.0).unwrap_err(),
        SectionRefusal::NotFinite
    );
    assert_eq!(
        space_region(&[], 12.0).unwrap_err(),
        SectionRefusal::EmptyFloor
    );
    // The region's arc is the circle's, `wide` round, counter-clockwise.
    let r = space_region(&floor(90.0), 12.0).expect("region");
    let n = r.segments.len();
    assert!((area_of(&r.segments) - (0.5 * 144.0 * FRAC_PI_2 - 50.0)).abs() < 1e-3);
    assert!(matches!(
        r.segments[n - 2],
        Segment::Arc {
            sense: Sense::Forward,
            ..
        }
    ));
}

fn shoelace(p: &[Point2]) -> f64 {
    (0..p.len())
        .map(|i| p[i].x * p[(i + 1) % p.len()].y - p[i].y * p[(i + 1) % p.len()].x)
        .sum::<f64>()
        / 2.0
}

#[test]
fn the_chamfer_section_is_its_closed_form() {
    let c = EndChamfer {
        radius: 10.0,
        radial: 1.0,
        axial: 2.0,
        past: 0.0,
        flush: None,
    };
    // No margin: the right triangle on the end and the face, legs 1 and 2.
    let s = chamfer_section(&c, 0.0, true).expect("outside");
    assert_eq!(
        s.points,
        [
            Point2::new(9.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(10.0, 2.0)
        ]
    );
    assert_eq!(s.slope, 2);
    assert!((shoelace(&s.points) - 1.0).abs() < 1e-15);
    // A margin of 0.5 runs the slope past both ends by `margin / min(radial, axial)`.
    let s = chamfer_section(&c, 0.5, true).expect("margin");
    assert_eq!(
        s.points,
        [
            Point2::new(8.5, -1.0),
            Point2::new(10.5, -1.0),
            Point2::new(10.5, 3.0)
        ]
    );
    assert!((shoelace(&s.points) - 4.0).abs() < 1e-15);
    // The slope side runs through the two ends of the chamfer.
    let (a, b) = (s.points[s.slope], s.points[(s.slope + 1) % 3]);
    for p in [Point2::new(9.0, 0.0), Point2::new(10.0, 2.0)] {
        let cross = (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x);
        assert!(cross.abs() < 1e-15);
    }
    // In a bore it widens the entry, outward.
    let s = chamfer_section(&c, 0.0, false).expect("bore");
    assert_eq!(
        s.points,
        [
            Point2::new(10.0, 0.0),
            Point2::new(11.0, 0.0),
            Point2::new(10.0, 2.0)
        ]
    );
    assert_eq!(s.slope, 1);
    // A step: the tool stops at the neck.
    let step = EndChamfer {
        flush: Some(9.5),
        ..c
    };
    let s = chamfer_section(&step, 0.0, true).expect("step");
    assert_eq!(s.points.len(), 4);
    assert!((shoelace(&s.points) - 0.75).abs() < 1e-15, "{:?}", s.points);
    // Refusals.
    let no = |c: EndChamfer, m: f64, out: bool| chamfer_section(&c, m, out).unwrap_err();
    assert_eq!(
        no(EndChamfer { radial: 0.0, ..c }, 0.0, true),
        ChamferRefusal::NoSize
    );
    assert_eq!(
        no(
            EndChamfer {
                radius: f64::NAN,
                ..c
            },
            0.0,
            true
        ),
        ChamferRefusal::NotFinite
    );
    assert_eq!(no(c, f64::INFINITY, true), ChamferRefusal::NotFinite);
    assert_eq!(
        no(EndChamfer { radial: 11.0, ..c }, 0.0, true),
        ChamferRefusal::ReachesAxis
    );
    assert_eq!(
        no(
            EndChamfer {
                flush: Some(10.0),
                ..c
            },
            0.0,
            true
        ),
        ChamferRefusal::NoCorner
    );
    assert_eq!(
        no(
            EndChamfer {
                flush: Some(10.0),
                ..c
            },
            0.0,
            false
        ),
        ChamferRefusal::NoCorner
    );
}

#[test]
fn the_chamfer_plane_is_a_right_handed_frame_with_y_along_the_axis() {
    let plane = Frame::WORLD;
    let f = chamfer_plane(&plane, Sense::Forward, 0.0).expect("frame");
    let (x, y) = (f.x(), f.y());
    assert_eq!((x.x, x.y, x.z), (1.0, 0.0, 0.0));
    assert_eq!((y.x, y.y, y.z), (0.0, 0.0, 1.0));
    let f = chamfer_plane(&plane, Sense::Reversed, FRAC_PI_2).expect("frame");
    let (x, y) = (f.x(), f.y());
    assert!((x.x).abs() < 1e-15 && (x.y - 1.0).abs() < 1e-15);
    assert!((y.z + 1.0).abs() < 1e-15);
    assert!(chamfer_plane(&plane, Sense::Forward, f64::NAN).is_err());
}

#[test]
fn every_view_is_the_same_on_every_run() {
    for (name, o) in outlines().into_iter().take(3) {
        let run = || {
            let mut b = Budget::unlimited();
            let stop = Stop::new();
            let pts = o.points(1e-4, &mut b, &stop).expect(name);
            let lp = outline_loop(&o, 0.1, 1e-4, &mut b, &stop).expect(name);
            let fits: Vec<_> = o
                .tooth()
                .iter()
                .map(|p| p.nurbs(1e-4, 3, &mut b, &stop).expect(name))
                .collect();
            (pts, lp, fits, b.used())
        };
        assert_eq!(run(), run(), "{name}");
    }
}

/// An outline of more teeth than may be laid out is refused by its count, without a budget that
/// ends and before memory is taken for it.
#[test]
fn an_outline_of_too_many_teeth_is_refused_before_it_is_laid_out() {
    let of = |teeth| {
        shaft_of(1e-3, teeth, 0.0)
            .cut(&mut budget(), &Stop::new())
            .and_then(|c| c.outline())
            .expect("outline")
    };
    let most = u32::try_from(MOST_ITEMS).expect("the limit is a u32");
    for teeth in [most, 1 << 31, u32::MAX] {
        let o = of(teeth);
        for got in [
            outline_loop(&o, 0.0, 1e-3, &mut budget(), &Stop::new()).err(),
            o.points(1e-2, &mut budget(), &Stop::new()).err(),
        ] {
            assert!(
                matches!(got, Some(ViewError::TooMany(TooMany { teeth: n, items, .. }))
                    if n == teeth && items > MOST_ITEMS),
                "{teeth}: {got:?}"
            );
        }
    }
}
