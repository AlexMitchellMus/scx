// Written for solidcorex. Apache-2.0.
//! The rim of a bore that touches a side of the box it goes through, or is open there, blended
//! past the box's other sides and corners (row PF9482).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::WarningKind;
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, frame, mm, sound, vol, with_cx};

/// The box's side and the bore's radius.
const SIDE: f64 = 20.0;
const BORE: f64 = 5.0;

/// The turn of the circle of radius `rho` about (`SIDE / 2`, `z`) that lies in the box's face
/// `[0, SIDE]^2`: the full turn less the union of what each side cuts off.
fn turn_inside(rho: f64, z: f64) -> f64 {
    let mut off: Vec<(f64, f64)> = [
        (0.0, SIDE / 2.0),
        (0.5 * PI, SIDE - z),
        (PI, SIDE / 2.0),
        (1.5 * PI, z),
    ]
    .iter()
    .filter(|(_, d)| rho > *d)
    .flat_map(|&(at, d)| {
        let half = fmath::acos(d / rho);
        [(at - half, at + half), (at - half + TAU, at + half + TAU)]
    })
    .collect();
    off.sort_by(|a, b| a.0.total_cmp(&b.0));
    // over one turn from the middle of the top's stretch, which no other side's reaches past
    let (from, to) = (0.5 * PI, 0.5 * PI + TAU);
    let mut at = from;
    let mut inside = 0.0;
    for (a, b) in off {
        inside += (a.min(to) - at).max(0.0);
        at = at.max(b);
    }
    inside + (to - at).max(0.0)
}

/// The integral of `f` over `[a, b]`, by the midpoint rule in the angle of `cos`, which takes a
/// square root at either end, and Richardson's step, which takes the rule's error in `1 / n^2`.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let rule = |n: u32| -> f64 {
        let h = PI / f64::from(n);
        (0..n)
            .map(|i| {
                let p = h * (f64::from(i) + 0.5);
                0.5 * (b - a) * fmath::sin(p) * h * f(0.5 * (a + b) - 0.5 * (b - a) * fmath::cos(p))
            })
            .sum()
    };
    (4.0 * rule(4000) - rule(2000)) / 3.0
}

/// What is left of the box: less the bore, and less the blend of size `s`, `depth(w)` deep at
/// `w` out from the bore's wall, over the circles' turns inside the box's face.
fn left(z: f64, s: f64, depth: impl Fn(f64) -> f64) -> f64 {
    let mut at = vec![0.0, BORE, BORE + s];
    let corners = [z, SIDE - z].map(|d| fmath::hypot(SIDE / 2.0, d));
    at.extend(
        [z, SIDE - z, SIDE / 2.0]
            .into_iter()
            .chain(corners)
            .filter(|&x| x > 0.0 && x < BORE + s),
    );
    at.sort_by(f64::total_cmp);
    let taken: f64 = at
        .windows(2)
        .map(|w| {
            let deep = |rho: f64| if rho < BORE { SIDE } else { depth(rho - BORE) };
            integral(w[0], w[1], |rho| rho * turn_inside(rho, z) * deep(rho))
        })
        .sum();
    SIDE * SIDE * SIDE - taken
}

fn chamfered(z: f64, s: f64) -> f64 {
    left(z, s, |w| s - w)
}

fn rounded(z: f64, s: f64) -> f64 {
    left(z, s, |w| s - (s * s - (s - w) * (s - w)).max(0.0).sqrt())
}

/// The box with the bore about (`SIDE / 2`, `z`) along y through it.
fn bored(z: f64) -> Brep {
    let axis = frame([SIDE / 2.0, -1.0, z], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let tool = with_cx(|cx| scx_make::cylinder(&axis, mm(BORE), mm(SIDE + 2.0), cx));
    cut(&block([0.0; 3], [SIDE; 3]), &tool.unwrap().body)
}

/// The bore's rim at y = `SIDE`.
fn rim(b: &Brep, z: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.37, 0.8].iter().all(|k| {
                let q = curve.point(interval.min() + k * interval.length());
                (fmath::hypot(q.x - SIDE / 2.0, q.z - z) - BORE).abs() < 1e-7
                    && (q.y - SIDE).abs() < 1e-7
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The rim's blend of size `s`.
fn asked(b: &Brep, z: f64, s: f64, round: bool) -> BlendAsk {
    BlendAsk {
        edges: rim(b, z),
        size: if round {
            Size::Radius(mm(s))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(s)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    }
}

/// The rim blended is sound, within the box and of the volume `want`.
fn holds(z: f64, s: f64, round: bool, proofs: Proofs) {
    let b = bored(z);
    let ask = asked(&b, z, s, round);
    let (case, want) = if round {
        (format!("round {s}, axis at {z}, {proofs:?}"), rounded(z, s))
    } else {
        (
            format!("chamfer {s}, axis at {z}, {proofs:?}"),
            chamfered(z, s),
        )
    };
    let made = crate::sc_taper_spline_pick::with_proofs(proofs, |cx| blend(&b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{case}: {e}"))
        .done
        .body;
    sound(&case, &made);
    for v in made.vertices() {
        let p = v.point();
        for x in [p.x, p.y, p.z] {
            assert!(
                (-1e-5..=SIDE + 1e-5).contains(&x),
                "{case}: a corner at {p:?}"
            );
        }
    }
    let got = vol(&made);
    // the touch is opened a zone (1e-5) deep, 0.02 wide and up to 20 long
    assert!((got - want).abs() < 2e-5, "{case}: {got} for {want}");
}

/// The bore that touches the box's bottom: the chamfer runs out of the sides (over 5), of the
/// top's corners and past the bottom's (over 6.18). Before, 5.02 to 5.9 gave horns past y = 20 or
/// a refusal naming 4.99, as the size's last digits fell.
#[test]
fn a_touching_bore_is_chamfered_past_the_sides() {
    for s in [4.9, 5.02, 5.1, 5.5, 6.2, 7.1, 8.0] {
        holds(BORE, s, false, Proofs::Sample);
    }
    for s in [5.1, 6.2] {
        holds(BORE, s, false, Proofs::Prove);
    }
}

/// A bore open to the bottom by 0.01 is a slot: its rim's chamfer and round past the bottom's
/// corners, refused before.
#[test]
fn a_slots_round_end_is_blended_past_the_corners() {
    for s in [6.0, 6.3, 8.0] {
        holds(BORE - 0.01, s, false, Proofs::Sample);
        holds(BORE - 0.01, s, true, Proofs::Sample);
    }
}

/// A bore 0.01 clear of the bottom keeps its rim whole: right before, and still.
#[test]
fn a_bore_clear_of_the_bottom_is_chamfered() {
    for s in [5.1, 6.2, 8.0] {
        holds(BORE + 0.01, s, false, Proofs::Sample);
    }
}

/// On the touching bore's nets the rail's leave over the opening's edge is found too, and the
/// refusal is the trim's, which wants plane faces. It was one of size that named 4.99.
#[test]
fn a_touching_bores_net_is_not_refused_for_its_size() {
    let net = scx_bodyq::nurbs_twin(&bored(BORE), &[]).unwrap().body;
    for s in [5.1, 8.0] {
        let ask = asked(&net, BORE, s, false);
        let out = with_cx(|cx| blend(&net, &[ask], cx).map(|_| ()));
        assert!(
            matches!(out, Err(InsertError::Unrolled { .. })),
            "{s}: {out:?}"
        );
    }
}

/// The rim is let past the end face by the wall rail's leave. At the touch Sample finds that leave
/// at samples, and the body says that it rests on it; Prove certifies it. The slot's leave is a
/// closed form in either mode, so nothing is owed for it.
#[test]
fn a_rim_let_past_its_end_says_when_the_leave_was_sampled() {
    for (z, proofs, owes) in [
        (BORE, Proofs::Sample, true),
        (BORE, Proofs::Prove, false),
        (BORE - 0.01, Proofs::Sample, false),
    ] {
        let b = bored(z);
        let ask = asked(&b, z, 8.0, false);
        let made = crate::sc_taper_spline_pick::with_proofs(proofs, |cx| blend(&b, &[ask], cx));
        let warnings = made.unwrap().done.report.warnings;
        let said = warnings.iter().any(|w| {
            w.kind
                == WarningKind::Decided {
                    owed: Owed::LeaveCross,
                }
        });
        assert_eq!(said, owes, "axis at {z}, {proofs:?}: {warnings:?}");
    }
}

/// The box `far` along x, its bottom touched by the bore about an axis that runs along y or, `back`,
/// against it.
fn touched(far: f64, back: bool) -> Brep {
    let (y, along) = if back {
        (SIDE + 1.0, -1.0)
    } else {
        (-1.0, 1.0)
    };
    let axis = frame(
        [far + SIDE / 2.0, y, BORE],
        [0.0, along, 0.0],
        [0.0, 0.0, 1.0],
    );
    let tool = with_cx(|cx| scx_make::cylinder(&axis, mm(BORE), mm(SIDE + 2.0), cx));
    cut(&block([far, 0.0, 0.0], [SIDE; 3]), &tool.unwrap().body)
}

/// The arcs of the bore's rim at `y`.
fn rim_at(b: &Brep, far: f64, y: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.37, 0.8].iter().all(|k| {
                let q = curve.point(interval.min() + k * interval.length());
                (fmath::hypot(q.x - far - SIDE / 2.0, q.z - BORE) - BORE).abs() < 1e-7
                    && (q.y - y).abs() < 1e-7
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The chamfer that passes the bottom's corners, `sqrt(125) - 5` = 6.18034 wide, about 1e-5 either way of
/// that (row PF10170). Under it the trim's corner stands beside the box's on two of its edges, and the
/// crumb of the end face between the two is under the resolution (6.1803265 to 6.180335, refused as
/// `ShorterThanResolution`). Over it the chamfer cuts the long bottom edges short of the corner by less
/// than the resolution (6.1803425 to 6.180347, `LooseSpan`). The bands' ends, the sizes just outside
/// them, and 1e-5 beyond.
#[test]
fn a_chamfer_that_just_passes_the_corner_is_built() {
    let sizes = [
        6.180_316_5,
        6.180_325,
        6.180_326,
        6.180_326_5,
        6.180_330,
        6.180_335,
        6.180_335_5,
        6.180_34,
        6.180_342,
        6.180_342_5,
        6.180_344,
        6.180_347,
        6.180_347_5,
        6.180_352_5,
        6.180_357,
    ];
    // by the integral of the cut over the box's face, apart from this file's
    assert!((chamfered(BORE, 6.180_344) - 5_792.668_179_395).abs() < 1e-6);
    let mut bad = Vec::new();
    for (far, back) in [(0.0, false), (50.0, false), (0.0, true)] {
        let b = touched(far, back);
        let edges = rim_at(&b, far, SIDE);
        for s in sizes {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let case = format!("chamfer {s}, {far} off, back {back}, {proofs:?}");
                let ask = BlendAsk {
                    edges: edges.clone(),
                    size: Size::Chamfer(Chamfer::Equal(mm(s))),
                    section: Section::Chord,
                };
                let made =
                    crate::sc_taper_spline_pick::with_proofs(proofs, |cx| blend(&b, &[ask], cx));
                let made = match made {
                    Ok(made) => made.done,
                    Err(e) => {
                        bad.push(format!("{case}: {e}"));
                        continue;
                    }
                };
                let body = &made.body;
                sound(&case, body);
                let (got, want) = (vol(body), chamfered(BORE, s));
                assert!((got - want).abs() < 2e-5, "{case}: {got} for {want}");
                let corners: Vec<_> = body.vertices().map(scx_brep::Vertex::point).collect();
                for p in &corners {
                    for x in [p.x - far, p.y, p.z] {
                        assert!(
                            (-1e-5..=SIDE + 1e-5).contains(&x),
                            "{case}: a corner at {p:?}"
                        );
                    }
                }
                // where the long bottom edges end: at the box's corner, or where the cone cuts them
                let y = SIDE.min(SIDE + fmath::hypot(SIDE / 2.0, BORE) - BORE - s);
                for x in [far, far + SIDE] {
                    let at = scx_num::vector3d::Point3::new(x, y, 0.0);
                    let (near, says) = body
                        .vertices()
                        .map(|v| {
                            let says = v.accuracy().map_or(0.0, |r| r.acc.length().mm());
                            (v.point().distance(at), says)
                        })
                        .min_by(|a, b| a.0.total_cmp(&b.0))
                        .unwrap();
                    // two of the trim's points are one there: at most 1.1e-5 off, and the corner says so
                    assert!(
                        near <= 1e-5 || (near <= 1.1e-5 && near <= says),
                        "{case}: no corner at {at:?}, {near} off, {says} recorded"
                    );
                }
                // the crumb left out is said; over the corner no face or edge goes, two points are one
                if s == 6.180_330 || s == 6.180_335 {
                    let gone = made
                        .report
                        .warnings
                        .iter()
                        .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
                    assert!(gone, "{case}: {:?}", made.report.warnings);
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// Both rims chamfered at once, each leaving a crumb out at its two corners: the warnings name picked edges
/// of the body given, the same ones whichever rim is picked first.
#[test]
fn a_crumb_left_out_is_said_on_a_pick_in_any_order() {
    let b = touched(0.0, false);
    let picks: Vec<EdgeId> = [0.0, SIDE]
        .iter()
        .flat_map(|&y| rim_at(&b, 0.0, y))
        .collect();
    let mut seen = Vec::new();
    for back in [false, true] {
        let mut edges = picks.clone();
        if back {
            edges.reverse();
        }
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(6.180_33))),
            section: Section::Chord,
        };
        let made = crate::sc_taper_spline_pick::with_proofs(Proofs::Sample, |cx| {
            blend(&b, &[ask], cx).unwrap().done
        });
        sound("both rims", &made.body);
        let gone: Vec<_> = (made.report.warnings.iter())
            .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
            .map(|w| w.entity)
            .collect();
        assert!(!gone.is_empty(), "{:?}", made.report.warnings);
        for e in &gone {
            assert!(
                matches!(e, scx_brep::Entity::Edge(e) if picks.contains(e)),
                "{e:?} of {picks:?}"
            );
        }
        seen.push(gone);
    }
    assert_eq!(seen.first(), seen.last());
}
