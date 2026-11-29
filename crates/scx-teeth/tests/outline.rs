// Derived from solidcore `solidcore/crates/solidcore/src/teeth/tests/involute.rs`, `basics.rs`
// and `hostile.rs` at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none of the three has one at the pin, so the first module-doc paragraph of
// each, in that order, verbatim):
// Involute splines, the shaft's teeth and the hub's tooth spaces, checked against their
// definition rather than against their formulas: a shaft's tooth must be exactly what the
// rack-shaped tool leaves. No outline that is accepted crosses itself, and a hub whose root
// rounds would reach the shaft's tips is refused exactly there: each shaft and hub the functions
// accept is turned and must run clear; each they refuse for an overlap is put together by hand,
// turned, and must overlap.
// The shared core: pairs, outlines made of lines and splines, and the spline evaluation; the
// measurement's work bounded whatever the reach and however many steps a pair is turned through;
// outlines that cross themselves or run the wrong way refused by `Outline::new` and `Body::new`
// whichever module made them; and parts placed where they are not numbers refused by the
// measurement. Also the certificates of the chords: the enclosures of `bound`, the proved
// sampling of curves, arcs and splines, and the old sampling kept as the oracle that the proved
// one is never coarser.
// Hostile numbers and counts through every public function and method of the tooth modules:
// nothing may panic, and whatever is accepted must be finite (numbers) or a finite, closed
// outline (outlines, pairs and plans).
// Changes: the outline truths only, each by its cause: the chain of pieces (order, radii,
// counter-clockwise, the rounds tangent and touching the root circle), the hub that follows its
// shaft, the rounds refused exactly where they reach the turned shaft's tip corners (judged by
// the distance from a round's centre to the corner, not by turning a pair of point outlines),
// no accepted outline crossing itself (a dense-sample oracle here, on 1,000 random shafts
// rather than 3,000, since each is traced), the plausible grid, and hostile numbers through
// the outline functions. Added: the exact turn (periodic, mirrored, exact quarter turns, inside
// the enclosure of the true turn), the proved gap at the joins, the hub's flank turned off the
// shaft's by `side/(2r)` at every radius, and the form clearance met exactly at its limit.
// Dropped: everything of points, chords, tolerances, splines, pairs and meshes (the views and
// the pairs are TE5's and TE6's).
//! Truths of the outline: exact symmetry, closure, and the hub's clearances on its shaft.
#![allow(clippy::panic)] // a test helper names the case it fails on

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector2d::Point2;
use scx_nurbs::fit::CurveFn;
use scx_planar::Segment;
use scx_teeth::{
    HubFit, InvoluteRack, Outline, Piece, RackCut, Side, TeethError, TeethRefusal, external, hub,
    hub_for,
};

type Point = [f64; 2];

fn deg(d: f64) -> f64 {
    d.to_radians()
}

fn shaft_of(module: f64, teeth: u32, shift: f64) -> InvoluteRack {
    InvoluteRack {
        module,
        teeth,
        pressure_angle: deg(20.0),
        addendum: 1.0,
        dedendum: 1.25,
        shift,
        tip_round: 0.3,
        thinning: 0.0,
    }
}

fn spline_shaft() -> InvoluteRack {
    InvoluteRack {
        module: 1.5,
        teeth: 20,
        pressure_angle: deg(30.0),
        addendum: 0.5,
        dedendum: 0.85,
        shift: 0.0,
        tip_round: 0.4,
        thinning: 0.0,
    }
}

/// The pin's fit: side clearance 0.06, hub addendum 0.5 modules, tip clearance 0.2, rounds
/// 0.3, form clearance 0.05.
fn fit() -> HubFit {
    HubFit {
        side_clearance: 0.06,
        hub_addendum: 0.5,
        tip_clearance: 0.2,
        hub_fillet_radius: 0.3,
        form_clearance: 0.05,
    }
}

fn cases() -> Vec<(&'static str, InvoluteRack)> {
    vec![
        ("shaft 20", shaft_of(2.0, 20, 0.0)),
        ("shaft 7, undercut", shaft_of(3.0, 7, 0.0)),
        ("shaft 9, undercut", shaft_of(1.0, 9, -0.1)),
        ("shaft 10 shifted", shaft_of(3.0, 10, 0.5)),
        ("shaft 120", shaft_of(0.5, 120, 0.2)),
        ("spline shaft", spline_shaft()),
        (
            "sharp tool",
            InvoluteRack {
                tip_round: 0.0,
                ..shaft_of(2.0, 30, 0.0)
            },
        ),
        (
            "thinned",
            InvoluteRack {
                thinning: 0.1,
                ..shaft_of(2.0, 24, 0.0)
            },
        ),
    ]
}

fn cut(name: &str, e: &InvoluteRack) -> RackCut {
    e.cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|err| panic!("{name}: refused: {err}"))
}

fn refusal<T>(r: &Result<T, TeethError>) -> Option<TeethRefusal> {
    r.as_ref().err().and_then(TeethError::refusal)
}

fn xy(p: Point2) -> Point {
    [p.x, p.y]
}

fn norm(p: Point) -> f64 {
    fmath::hypot(p[0], p[1])
}

fn dist(a: Point, b: Point) -> f64 {
    fmath::hypot(a[0] - b[0], a[1] - b[1])
}

fn turned(p: Point, [c, s]: [f64; 2]) -> Point {
    [p[0] * c - p[1] * s, p[0] * s + p[1] * c]
}

/// `n + 1` points along `piece`, in the outline's direction.
fn trace(piece: &Piece, n: u32) -> Vec<Point> {
    let along = |curve: &dyn Fn(f64) -> Point, (lo, hi): (f64, f64), side: Side| {
        (0..=n)
            .map(|i| {
                let t = f64::from(i) / f64::from(n);
                match side {
                    Side::Lower => {
                        let [x, y] = curve(lo + (hi - lo) * t);
                        [x, -y]
                    }
                    Side::Upper => curve(hi - (hi - lo) * t),
                }
            })
            .collect()
    };
    match piece {
        Piece::Segment(Segment::Arc {
            centre, start, end, ..
        }) => {
            let (c, s, e) = (xy(*centre), xy(*start), xy(*end));
            let a0 = fmath::atan2(s[1] - c[1], s[0] - c[0]);
            let a1 = fmath::atan2(e[1] - c[1], e[0] - c[0]);
            let sweep = (a1 - a0).rem_euclid(TAU);
            let r = dist(s, c);
            (0..=n)
                .map(|i| {
                    let a = a0 + sweep * f64::from(i) / f64::from(n);
                    [c[0] + r * fmath::cos(a), c[1] + r * fmath::sin(a)]
                })
                .collect()
        }
        Piece::Flank(f, side) => {
            let d = f.domain();
            along(&|t| f.point(t), (d.min(), d.max()), *side)
        }
        Piece::Fillet(f, side) => {
            let d = f.domain();
            along(&|t| f.point(t), (d.min(), d.max()), *side)
        }
        Piece::HubFlank(f, side) => {
            let d = f.domain();
            along(&|t| f.point(t), (d.min(), d.max()), *side)
        }
        _ => panic!("a piece no outline makes: {piece:?}"),
    }
}

/// The kinds of the pieces, as letters: `a` an arc about the axis, `r` an arc about another
/// centre (a hub's root round), `f` a flank, `l` a fillet, `h` a hub flank; capitals for the
/// upper side.
fn kinds(o: &Outline) -> String {
    o.tooth()
        .iter()
        .map(|p| match p {
            Piece::Segment(Segment::Arc { centre, .. }) => {
                if centre.x == 0.0 && centre.y == 0.0 {
                    'a'
                } else {
                    'r'
                }
            }
            Piece::Flank(_, Side::Lower) => 'f',
            Piece::Flank(_, Side::Upper) => 'F',
            Piece::Fillet(_, Side::Lower) => 'l',
            Piece::Fillet(_, Side::Upper) => 'L',
            Piece::HubFlank(_, Side::Lower) => 'h',
            Piece::HubFlank(_, Side::Upper) => 'H',
            _ => '?',
        })
        .collect()
}

/// A closed chain: each piece ends where the next starts (in `f64`, the last turned onto the
/// next tooth's first), the proved gap is within a few roundings of the size, the tooth spans
/// the window `[-pi/z, pi/z]` counter-clockwise, and its radii run from `low` to `high`.
fn check_chain(name: &str, o: &Outline, low: f64, high: f64) {
    let tooth = o.tooth();
    let scale = high;
    assert!(o.gap() <= 1e-13 * scale, "{name}: gap {}", o.gap());
    for pair in tooth.windows(2) {
        if let [a, b] = pair {
            let d = dist(xy(a.end()), xy(b.start()));
            assert!(
                d <= o.gap(),
                "{name}: {d} at a join, beyond the gap {}",
                o.gap()
            );
        }
    }
    let (Some(first), Some(last)) = (tooth.first(), tooth.last()) else {
        panic!("{name}: no pieces");
    };
    let seam = dist(xy(last.end()), turned(xy(first.start()), o.turn(1)));
    assert!(
        seam <= o.gap() + 4.0 * f64::EPSILON * scale,
        "{name}: seam {seam}"
    );
    // The window's ends are mirrors bit for bit.
    let (s, e) = (first.start(), last.end());
    assert!(s.x == e.x && s.y == -e.y, "{name}: {s:?} {e:?}");
    let half = PI / f64::from(o.teeth());
    assert!((fmath::atan2(e.y, e.x) - half).abs() < 1e-12, "{name}");
    // Counter-clockwise: the tooth and the axis enclose a positive area, more than the
    // window's sector of the inner circle and less than that of the outer. (The polar angle
    // alone may turn back, on an undercut fillet.)
    let (mut lo, mut hi, mut area) = (f64::INFINITY, 0.0_f64, 0.0);
    let mut prev: Option<Point> = None;
    for piece in tooth {
        for p in trace(piece, 48) {
            let r = norm(p);
            (lo, hi) = (lo.min(r), hi.max(r));
            if let Some(q) = prev {
                area += 0.5 * (q[0] * p[1] - q[1] * p[0]);
            }
            prev = Some(p);
        }
    }
    let disc = |r: f64| half * r * r;
    assert!(
        disc(low) < area && area < disc(high),
        "{name}: area {area} not between {} and {}",
        disc(low),
        disc(high)
    );
    assert!(
        (lo - low).abs() <= 1e-9 * scale && (hi - high).abs() <= 1e-9 * scale,
        "{name}: radii {lo}..{hi}, not {low}..{high}"
    );
}

#[test]
fn every_outline_is_a_closed_chain_between_root_and_tip() {
    for (name, e) in cases() {
        let c = cut(name, &e);
        let o = c.outline().unwrap_or_else(|err| panic!("{name}: {err}"));
        assert_eq!(o.teeth(), e.teeth, "{name}");
        assert_eq!(kinds(&o), "alfaFLa", "{name}");
        check_chain(name, &o, c.root_radius(), c.tip_radius());
        // The same outline through the free function.
        let free = external(&e, &mut Budget::unlimited(), &Stop::new());
        assert_eq!(free.as_ref().ok(), Some(&o), "{name}");
    }
}

/// The turn to tooth `k` depends only on `k mod z`, the turns to `k` and `z - k` are mirrors bit
/// for bit, quarter and half turns are exact, and each turn lies in the enclosure of the true
/// `2 pi k / z`.
#[test]
fn the_turn_between_teeth_is_exact() {
    for z in [6_u32, 7, 8, 9, 12, 20, 24, 30, 97, 120, 360, 1000, 4096] {
        let o = cut("turn", &shaft_of(1.0, z, 0.3))
            .outline()
            .unwrap_or_else(|e| panic!("{z}: {e}"));
        assert_eq!(o.turn(0), [1.0, 0.0]);
        assert_eq!(o.turn(z), [1.0, 0.0]);
        let pitch = Ivl::new(PI, PI.next_up()) * Ivl::from(2.0) / Ivl::from(f64::from(z));
        for k in 0..z.min(400) {
            let t = o.turn(k);
            assert_eq!(o.turn(k + z), t, "{z} {k}");
            assert_eq!(o.turn(k + 7 * z), t, "{z} {k}");
            let [c, s] = o.turn(z - k);
            assert!(c == t[0] && s == -t[1], "{z} {k}");
            let (sin, cos) = Trig::sin_cos(pitch * Ivl::from(f64::from(k)));
            assert!(
                cos.lo <= t[0] && t[0] <= cos.hi && sin.lo <= t[1] && t[1] <= sin.hi,
                "{z} {k}: {t:?} outside {cos:?} {sin:?}"
            );
        }
        if z % 4 == 0 {
            assert_eq!(o.turn(z / 4), [0.0, 1.0], "{z}");
            assert_eq!(o.turn(3 * z / 4), [0.0, -1.0], "{z}");
        }
        if z % 2 == 0 {
            assert_eq!(o.turn(z / 2), [-1.0, 0.0], "{z}");
        }
    }
    // The count of teeth is the only cap: the largest count turns as well.
    let mut budget = Budget::new(1 << 20);
    if let Ok(o) = external(&shaft_of(1e-6, u32::MAX, 0.0), &mut budget, &Stop::new()) {
        let [c, s] = o.turn(u32::MAX - 1);
        assert_eq!([c, -s], o.turn(1));
    }
}

#[test]
fn a_hub_follows_its_shaft() {
    let shaft = spline_shaft();
    let c = cut("spline shaft", &shaft);
    let h = hub_for(&c, &fit()).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(
        (h.teeth, h.module, h.pressure_angle),
        (shaft.teeth, shaft.module, shaft.pressure_angle)
    );
    assert!((h.space_width - (c.tooth_thickness() + 0.06)).abs() < 1e-12);
    assert!((h.major_radius - (c.tip_radius() + 0.2)).abs() < 1e-12);
    assert!((h.minor_radius - (c.pitch_radius() - 0.75)).abs() < 1e-12);
    assert!(h.minor_radius >= c.form_radius() + 0.05);
    assert_eq!(h.fillet_radius, 0.3);
    let with = |f: HubFit| refusal(&hub_for(&c, &f));
    assert_eq!(
        with(HubFit {
            hub_addendum: 0.7,
            ..fit()
        }),
        Some(TeethRefusal::HubReachesFillet)
    );
    assert!(matches!(
        with(HubFit {
            side_clearance: -0.1,
            ..fit()
        }),
        Some(TeethRefusal::OutOfRange { .. })
    ));
    assert!(matches!(
        with(HubFit {
            hub_fillet_radius: 5.0,
            ..fit()
        }),
        Some(TeethRefusal::RootsInsideRound | TeethRefusal::RootRoundsOverlap)
    ));
    let free = hub(&shaft, &fit(), &mut Budget::unlimited(), &Stop::new());
    let made = h.form().and_then(|f| f.outline());
    assert_eq!(free.ok(), made.ok());
}

#[test]
fn a_hub_outline_is_a_closed_chain_with_round_corners_that_touch() {
    let c = cut("spline shaft", &spline_shaft());
    for (rho, shape) in [(0.3, "ahrarHa"), (0.0, "ahaHa"), (0.05, "ahrarHa")] {
        let name = format!("hub, rounds {rho}");
        let h = hub_for(
            &c,
            &HubFit {
                hub_fillet_radius: rho,
                ..fit()
            },
        )
        .and_then(|h| h.form())
        .unwrap_or_else(|e| panic!("{name}: {e}"));
        let o = h.outline().unwrap_or_else(|e| panic!("{name}: {e}"));
        assert_eq!(kinds(&o), shape, "{name}");
        check_chain(&name, &o, h.minor_radius(), h.major_radius());
        // Each round leaves the flank without a corner (the radius to the join is normal to
        // the flank there) and touches the root circle (its centre is `major - rho` out).
        let (cr, _) = h.round_centre();
        assert!(
            (cr + rho - h.major_radius()).abs() <= 1e-12 * h.major_radius(),
            "{name}"
        );
        let flank = h.flank();
        let l = flank.domain().max();
        let p = flank.point(l);
        let q = flank.point(l - 1e-6);
        let tangent = [p[0] - q[0], p[1] - q[1]];
        for piece in o.tooth() {
            let Piece::Segment(Segment::Arc {
                centre, start, end, ..
            }) = piece
            else {
                continue;
            };
            if centre.x == 0.0 && centre.y == 0.0 {
                continue;
            }
            // The upper round ends on the upper flank's outer end; the lower starts on its
            // mirror.
            let (join, centre) = if centre.y > 0.0 {
                (xy(*end), xy(*centre))
            } else {
                let [x, y] = xy(*start);
                ([x, -y], [centre.x, -centre.y])
            };
            assert!(dist(join, p) <= 1e-12 * h.major_radius(), "{name}");
            assert!(
                (dist(join, centre) - rho).abs() <= 1e-12 * h.major_radius(),
                "{name}"
            );
            let radial = [join[0] - centre[0], join[1] - centre[1]];
            let cos =
                (radial[0] * tangent[0] + radial[1] * tangent[1]) / (norm(radial) * norm(tangent));
            assert!(
                cos.abs() < 1e-6,
                "{name}: the round meets the flank at {cos}"
            );
        }
    }
}

/// On every radius the two meet, the hub's flank is the shaft's turned by `side/(2r)` (half
/// the side clearance as an arc on the pitch circle): the same involute, so the gap along the
/// common normal is `rb side/(2r)` everywhere on the flanks.
#[test]
fn the_hub_flank_stands_off_the_shafts_by_the_side_clearance() {
    for (name, e) in cases() {
        let c = cut(name, &e);
        for side in [0.0, 0.01, 0.06, 0.2] {
            let f = HubFit {
                side_clearance: side * e.module,
                hub_addendum: 0.3,
                tip_clearance: 0.1 * e.module,
                hub_fillet_radius: 0.0,
                form_clearance: 0.0,
            };
            let Ok(h) = hub_for(&c, &f).and_then(|h| h.form()) else {
                continue;
            };
            let off = f.side_clearance / (2.0 * c.pitch_radius());
            let (rb, hub_flank) = (c.base_radius(), h.flank());
            let shaft_flank = c.flank();
            let d = shaft_flank.domain();
            let hd = hub_flank.domain();
            let mut met = 0;
            for i in 0..=64 {
                let p = shaft_flank.point(d.min() + (d.max() - d.min()) * f64::from(i) / 64.0);
                let r = norm(p);
                let roll = (r * r - rb * rb).max(0.0).sqrt();
                if roll < hd.min() || roll > hd.max() {
                    continue;
                }
                met += 1;
                let q = hub_flank.point(roll);
                assert!((norm(q) - r).abs() <= 1e-12 * r, "{name} {side}");
                let turn = fmath::atan2(q[1], q[0]) - fmath::atan2(p[1], p[0]);
                assert!(
                    (turn - off).abs() <= 1e-12,
                    "{name} {side}: turned {turn}, not {off}"
                );
            }
            assert!(met > 0, "{name} {side}: the flanks never meet");
        }
    }
}

/// The hub's tips come no nearer the shaft's form radius than the form clearance, and at the
/// largest hub addendum accepted the gap is the form clearance.
#[test]
fn the_hub_tips_keep_the_form_clearance_exactly() {
    for (name, e) in cases() {
        let c = cut(name, &e);
        for form in [0.0, 0.05, 0.3] {
            let f = |reach: f64| HubFit {
                side_clearance: 0.05 * e.module,
                hub_addendum: reach,
                tip_clearance: 0.1 * e.module,
                hub_fillet_radius: 0.0,
                form_clearance: form * e.module,
            };
            let lowest = c.form_radius() + form * e.module;
            let (mut fits, mut reaches) = (-1.0, 3.0);
            let ok = |r: f64| hub_for(&c, &f(r));
            if ok(fits).is_err() || refusal(&ok(reaches)) != Some(TeethRefusal::HubReachesFillet) {
                continue;
            }
            for _ in 0..80 {
                let mid = 0.5 * (fits + reaches);
                if ok(mid).is_ok() {
                    fits = mid;
                } else {
                    assert_eq!(
                        refusal(&ok(mid)),
                        Some(TeethRefusal::HubReachesFillet),
                        "{name}"
                    );
                    reaches = mid;
                }
            }
            let minor = ok(fits).map_or(f64::NAN, |h| h.minor_radius);
            assert!(minor >= lowest, "{name} {form}");
            assert!(
                minor - lowest <= 4.0 * f64::EPSILON * c.pitch_radius(),
                "{name} {form}"
            );
        }
    }
}

/// Where the hub's root rounds reach beyond its form radius, the hub is refused exactly where,
/// turned on the shaft as far as the side clearance lets it, a round would reach the shaft's
/// tip corner: at the limit, the corner is the round's radius from its centre.
#[test]
fn a_hub_whose_root_rounds_would_reach_the_shafts_tips_is_refused_exactly_there() {
    let c = cut("spline shaft", &spline_shaft());
    for (side, tip) in [(0.0, 0.05), (0.02, 0.05), (0.06, 0.1)] {
        let f = |round: f64| HubFit {
            side_clearance: side,
            hub_addendum: 0.5,
            tip_clearance: tip,
            hub_fillet_radius: round,
            form_clearance: 0.05,
        };
        let (mut fits, mut reaches) = (0.0, 1.0);
        assert!(hub_for(&c, &f(fits)).is_ok());
        assert_eq!(
            refusal(&hub_for(&c, &f(reaches))),
            Some(TeethRefusal::HubRoundsReachTips)
        );
        for _ in 0..60 {
            let mid = 0.5 * (fits + reaches);
            if hub_for(&c, &f(mid)).is_ok() {
                fits = mid;
            } else {
                reaches = mid;
            }
        }
        let h = hub_for(&c, &f(fits))
            .and_then(|h| h.form())
            .unwrap_or_else(|e| panic!("{side} {tip}: {e}"));
        assert!(h.form_radius() < c.tip_radius(), "{side} {tip}");
        let (cr, ca) = h.round_centre();
        let corner_angle = c.tip_half_angle() + side / (2.0 * c.pitch_radius());
        let corner = [
            c.tip_radius() * fmath::cos(corner_angle),
            c.tip_radius() * fmath::sin(corner_angle),
        ];
        let centre = [cr * fmath::cos(ca), cr * fmath::sin(ca)];
        let gap = dist(corner, centre) - h.fillet_radius();
        assert!(
            gap.abs() < 1e-9,
            "{side} {tip}: the corner is {gap} off the round at the limit"
        );
        assert_eq!(
            refusal(&hub_for(&c, &f(fits + 1e-6))),
            Some(TeethRefusal::HubRoundsReachTips)
        );
    }
}

// -------------------------------------------------------------------------------------------
// No accepted outline crosses itself
// -------------------------------------------------------------------------------------------

/// Whether segments `ab` and `cd` cross properly (not merely touch at an end).
fn cross(a: Point, b: Point, c: Point, d: Point) -> bool {
    let orient = |p: Point, q: Point, r: Point| {
        (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    };
    let (d1, d2) = (orient(c, d, a), orient(c, d, b));
    let (d3, d4) = (orient(a, b, c), orient(a, b, d));
    d1 * d2 < 0.0 && d3 * d4 < 0.0
}

/// The crossings of a dense trace of the outline: within one tooth, and between it and the
/// next (by the symmetry, every pair of teeth that can meet).
fn crossings(o: &Outline, n: u32) -> usize {
    let tooth: Vec<Point> = o
        .tooth()
        .iter()
        .flat_map(|p| {
            let mut t = trace(p, n);
            t.pop();
            t
        })
        .collect();
    let next: Vec<Point> = tooth.iter().map(|&p| turned(p, o.turn(1))).collect();
    let edges = |pts: &[Point]| -> Vec<(Point, Point)> {
        pts.windows(2)
            .filter_map(|w| if let [a, b] = w { Some((*a, *b)) } else { None })
            .collect()
    };
    let (mine, theirs) = (edges(&tooth), edges(&next));
    let mut found = 0;
    for (i, &(a, b)) in mine.iter().enumerate() {
        for &(c, d) in mine.iter().skip(i + 2) {
            found += usize::from(cross(a, b, c, d));
        }
        if o.teeth() > 1 {
            for &(c, d) in &theirs {
                found += usize::from(cross(a, b, c, d));
            }
        }
    }
    found
}

/// A sweep of rolls, the pin's dice.
struct Dice(u64);

impl Dice {
    fn roll(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn within(&mut self, lo: f64, hi: f64) -> f64 {
        let k = u32::try_from(self.roll() % 10_000).unwrap_or(0);
        lo + (hi - lo) * f64::from(k) / 10_000.0
    }
}

#[test]
fn involute_outlines_are_accepted_only_when_they_do_not_cross_themselves() {
    let outline = |e: &InvoluteRack| external(e, &mut Budget::new(1 << 24), &Stop::new());
    let mut accepted = 0;
    for pressure_angle in [14.5, 17.5, 20.0] {
        for teeth in [6, 8, 10, 12] {
            for shift in [-0.6, -0.4, -0.2, 0.0] {
                for tip_round in [0.0, 0.3] {
                    for thinning in [0.0, 0.1] {
                        let e = InvoluteRack {
                            module: 2.0,
                            teeth,
                            pressure_angle: deg(pressure_angle),
                            addendum: 1.0,
                            dedendum: 1.25,
                            shift,
                            tip_round,
                            thinning,
                        };
                        if let Ok(o) = outline(&e) {
                            accepted += 1;
                            assert_eq!(crossings(&o, 40), 0, "accepted but crossing: {e:?}");
                        }
                    }
                }
            }
        }
    }
    assert!(accepted > 0);
    let x12 = InvoluteRack {
        module: 2.0,
        teeth: 6,
        pressure_angle: deg(14.5),
        addendum: 1.0,
        dedendum: 1.25,
        shift: -0.6,
        tip_round: 0.0,
        thinning: 0.0,
    };
    assert!(
        outline(&x12).is_err(),
        "a shaft whose outline would cross itself in twelve places"
    );
    let mut dice = Dice(99);
    for round in 0..1000 {
        let wide = round % 2 == 0;
        let e = InvoluteRack {
            module: dice.within(0.5, 4.0),
            teeth: u32::try_from(dice.roll() % 40).unwrap_or(0) + if wide { 3 } else { 8 },
            pressure_angle: deg(if wide {
                dice.within(8.0, 40.0)
            } else {
                dice.within(14.0, 25.0)
            }),
            addendum: dice.within(0.3, 1.8),
            dedendum: dice.within(0.5, 2.0),
            shift: if wide {
                dice.within(-1.5, 2.0)
            } else {
                dice.within(-0.5, 0.8)
            },
            tip_round: dice.within(0.0, 0.5),
            thinning: dice.within(0.0, 0.2),
        };
        if let Ok(o) = outline(&e) {
            assert_eq!(crossings(&o, 16), 0, "accepted but crossing: {e:?}");
        }
    }
}

// -------------------------------------------------------------------------------------------
// Plausible and hostile numbers
// -------------------------------------------------------------------------------------------

/// Every end finite, the gap proved and small, the turn finite.
fn sound(name: &str, o: &Outline) {
    assert!(o.teeth() >= 1, "{name}");
    let mut scale = 0.0_f64;
    for piece in o.tooth() {
        let (s, e) = (piece.start(), piece.end());
        assert!(
            [s.x, s.y, e.x, e.y].iter().all(|v| v.is_finite()),
            "{name}: {piece:?}"
        );
        scale = scale.max(norm(xy(s))).max(norm(xy(e)));
    }
    assert!(o.gap().is_finite() && o.gap() >= 0.0, "{name}");
    assert!(
        o.gap() <= 1e-12 * scale.max(f64::MIN_POSITIVE),
        "{name}: gap {}",
        o.gap()
    );
    let [c, s] = o.turn(1);
    assert!(c.is_finite() && s.is_finite(), "{name}");
}

#[test]
fn plausible_numbers_give_sound_outlines_or_a_refusal() {
    let mut accepted = 0_u32;
    for teeth in [3, 4, 5, 6, 8, 11, 17, 40, 200] {
        for pressure_angle in [14.5, 20.0, 25.0, 30.0, 37.5, 45.0] {
            for shift in [-0.6, -0.2, 0.0, 0.3, 0.8] {
                for (addendum, dedendum) in [(1.0, 1.25), (0.5, 0.6), (0.8, 1.0), (1.2, 1.5)] {
                    for tip_round in [0.0, 0.1, 0.25, 0.4] {
                        let e = InvoluteRack {
                            module: 1.75,
                            teeth,
                            pressure_angle: deg(pressure_angle),
                            addendum,
                            dedendum,
                            shift,
                            tip_round,
                            thinning: 0.02,
                        };
                        if let Ok(o) = external(&e, &mut Budget::new(1 << 24), &Stop::new()) {
                            sound("plausible", &o);
                            accepted += 1;
                        }
                    }
                }
            }
        }
    }
    assert!(accepted > 1500, "{accepted}");
}

const HOSTILE: [f64; 14] = [
    f64::NAN,
    f64::INFINITY,
    f64::NEG_INFINITY,
    f64::MAX,
    -f64::MAX,
    f64::MIN_POSITIVE,
    -0.0,
    0.0,
    1e-300,
    -1.0,
    1e300,
    FRAC_PI_2,
    0.5,
    1.0,
];

/// Hostile numbers in each place through the outline functions: no panic, and what is
/// accepted is sound; a refusal is the crate's own.
#[test]
fn hostile_numbers_through_the_outline_functions_never_panic() {
    let base = spline_shaft();
    let place = |e: &InvoluteRack, k: usize, v: f64| -> InvoluteRack {
        let mut e = *e;
        match k {
            0 => e.module = v,
            1 => e.pressure_angle = v,
            2 => e.addendum = v,
            3 => e.dedendum = v,
            4 => e.shift = v,
            5 => e.tip_round = v,
            _ => e.thinning = v,
        }
        e
    };
    let fit_place = |k: usize, v: f64| -> HubFit {
        let mut f = fit();
        match k {
            0 => f.side_clearance = v,
            1 => f.hub_addendum = v,
            2 => f.tip_clearance = v,
            3 => f.hub_fillet_radius = v,
            _ => f.form_clearance = v,
        }
        f
    };
    let check = |name: &str, r: Result<Outline, TeethError>| match r {
        Ok(o) => sound(name, &o),
        Err(e) => assert!(!e.to_string().is_empty(), "{name}"),
    };
    for teeth in [0, 1, 2, 3, 1000, u32::MAX] {
        for k in 0..7 {
            for v in HOSTILE {
                let e = InvoluteRack {
                    teeth,
                    ..place(&base, k, v)
                };
                let mut budget = Budget::new(1 << 16);
                check("external", external(&e, &mut budget, &Stop::new()));
                for j in 0..5 {
                    for w in [f64::NAN, 0.0, 0.3, f64::MAX] {
                        let mut budget = Budget::new(1 << 16);
                        check("hub", hub(&e, &fit_place(j, w), &mut budget, &Stop::new()));
                    }
                }
            }
        }
    }
    let c = cut("spline shaft", &base);
    for j in 0..5 {
        for w in HOSTILE {
            if let Ok(h) = hub_for(&c, &fit_place(j, w)) {
                check("hub_for", h.form().and_then(|f| f.outline()));
            }
        }
    }
}
