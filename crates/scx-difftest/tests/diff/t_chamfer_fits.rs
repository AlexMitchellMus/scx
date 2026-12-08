// Written for solidcorex. Apache-2.0.
//! Equal chamfers refused as too large name the distance that fits, on the pin's own input
//! bodies, as its tests captured them (rows PF1979, PF1980), and are judged passing over
//! their end faces as rounds are (rows PF1989, PF1990, PF1991).
//!
//! An equal chamfer of distance `d` is, in the pin and in scx alike, the chord of one constant
//! ball between two faces: its offset `o` is the ball's radius at the wedge measured at the
//! middle of the edge's parameter interval, `d = o cot(w / 2)` there (the pin's
//! `prepare_sized_offsets`, `wedge_at(interval.evaluate(0.5))`; scx's
//! `chain::measure_chain`). Where the wedge varies along the edge the setback is `d` only at
//! that station (the pin's own note: "with fixed offsets on a curved face, the sizes hold
//! where the wedge was measured"). A radius fit `r` of such a chamfer is named as the
//! distance `r cot(w / 2)` (the pin's `chamfer_fit`), so where the two kernels parameterise
//! the edge differently they name different distances for one ball, and build one chamfer
//! for one ball.

use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_blend::{GeomError, InsertError};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;

/// The body `key` of the captured record `path` (under the pin cases' directory), opened as
/// the rig opens it.
fn opened(path: &str, key: &str) -> scx_import_sc::Opened {
    let gz = std::fs::File::open(super::pin_cases::pin_tests().join("..").join(path)).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let doc = Document::default();
    scx_rig::record::open(&tree(&all[key]).unwrap(), &mut PlainCx::new().cx(&doc)).unwrap()
}

/// The blend of `kind` and `size` on the record edges `picks` of `o`, as the rig maps the
/// app's call, or its refusal.
fn blended(
    o: &scx_import_sc::Opened,
    picks: &[u64],
    kind: &str,
    size: f64,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let picked: Vec<Json> = picks
        .iter()
        .map(|i| serde_json::json!({ "index": i }))
        .collect();
    let p = serde_json::json!({
        "edges": { "kind": "edge", "picked": picked },
        "kind": kind,
        "sizes": [size],
        "turn": "mitre",
    });
    let (asks, opts) = {
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        scx_rig::blend::asks(
            "blend_dropping",
            &tree(&p).unwrap(),
            scx_rig::Operand::opened(&o.body, &o.index),
            &cx,
        )
        .map_err(|l| format!("{l:?}"))
        .unwrap()
    };
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(&o.body, &asks, &opts, &mut cx).map(|b| b.done.body)
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(body: &Brep) -> bool {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class
        == Class::Solid
}

/// The cause and fit of an End's too-large refusal, `None` for any other refusal.
fn end_fit(e: &InsertError) -> Option<(&'static str, f64)> {
    match e {
        InsertError::Geom {
            cause:
                cause @ (GeomError::PastSideEdge { fits, .. }
                | GeomError::OverflowsSideEdge { fits, .. }
                | GeomError::PassesOverEndFace { fits, .. }),
            ..
        } => Some((cause.name(), *fits)),
        _ => None,
    }
}

/// The wedge between two faces whose outward normals are `a` and `b`, inside the body.
fn wedge(a: [f64; 3], b: [f64; 3]) -> f64 {
    let c = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    std::f64::consts::PI - fmath::acos(c.clamp(-1.0, 1.0))
}

/// The setback per ball radius of an equal chamfer in a wedge `w`: `cot(w / 2)`.
fn per_radius(w: f64) -> f64 {
    1.0 / fmath::tan(0.5 * w)
}

/// The pin's test `open_sloped_boss_end_refusals_name_the_interior_peak_that_fits` (boss
/// 2..2.6, its record): r 3 cylinder, top cut by the plane through (0, 0, 8) turned 30
/// degrees about x, a slot x in [2, 2.6]. The rim edge from the cylinder's seam at 90 degrees
/// round to the slot at `360 - acos(2 / 3)` degrees is an exact ellipse whose parameter is the
/// angle, so its middle station is at the mean of the two. A chamfer of 1 is refused past
/// its side edge, the ball that fits being the peak 1 less the fit margin (1000 tolerances of
/// 1e-5, as the pin's round fits): named as `0.99 cot(w / 2)` at that station, 0.8266356. The
/// pin names 0.8324581 for the same ball, its edge's middle lying at about 200.07 degrees, not
/// 200.91. Built at the two kernels' distances for one ball, the chamfers are one: the volume
/// the pin builds at its own named distance (0.8324581, 211.29131165668161) and at 0.5
/// (214.88161423053327) is scx's at the distances naming those balls (row PF1979).
#[test]
fn a_sloped_boss_chamfer_names_its_ball_as_the_distance_at_its_edges_middle() {
    let boss = opened(
        "pin_tests/fillets/bodies/05e7fb6d8168c499.bodies.json.gz",
        "b0",
    );
    let (s, c) = (
        fmath::sin(30_f64.to_radians()),
        fmath::cos(30_f64.to_radians()),
    );
    let top = [0.0, -s, c];
    let phi = 0.5 * (90_f64.to_radians() + 2.0 * std::f64::consts::PI - fmath::acos(2.0 / 3.0));
    let wall = [fmath::cos(phi), fmath::sin(phi), 0.0];
    let per = per_radius(wedge(top, wall));
    let ball = 1.0 - 1000.0 * 1e-5;
    let e = blended(&boss, &[4], "chamfer", 1.0).unwrap_err();
    let (cause, named) = end_fit(&e).expect("an End's too-large refusal");
    assert_eq!(cause, "geom_past_side_edge");
    assert!((named - ball * per).abs() < 1e-9, "{named} {}", ball * per);
    // the pin's distance per radius at its own station, from its answer for the same ball
    let pin_per = 0.832_458_074_108_084_5 / ball;
    for (pin_d, pin_volume) in [
        (0.832_458_074_108_084_5, 211.291_311_656_681_6),
        (0.5, 214.881_614_230_533_27),
    ] {
        let d = pin_d / pin_per * per;
        let made = blended(&boss, &[4], "chamfer", d).unwrap();
        assert!(solid(&made), "chamfer {d}");
        let v = volume(&made);
        assert!(
            (v - pin_volume).abs() < 1e-9 * pin_volume,
            "chamfer {d} (the pin's {pin_d}): {v} {pin_volume}"
        );
    }
}

/// The kernel case `cov-junction-boss-tilt-20-root-round`: an R 6 boss on the axis along
/// (sin 20, 0, cos 20) joined into the plate z = 0, its root (two edges) chamfered. Its rail
/// on the wall runs over the boss's cap rim, an edge of the other convexity, past the radius
/// `r* = (6 sin 20 - 2 cos 20) / (1 - sin 20)` less the part's tolerance 1e-5 (the case's
/// closed form). A chamfer of 1.5 or 0.5 is refused naming that ball's distance at the chain's
/// narrowest middle wedge, `r* cot(w / 2)`, as the pin names it (0.31100896285333424), where
/// it named the radius (row PF1980).
#[test]
fn a_chamfer_over_a_side_edge_of_the_other_convexity_names_its_distance() {
    let root = opened(
        "kernel_cases/fillets/cov-junction-boss-tilt-20-root-round.bodies.json.gz",
        "b12",
    );
    let (s, c) = (
        fmath::sin(20_f64.to_radians()),
        fmath::cos(20_f64.to_radians()),
    );
    let r_star = (6.0 * s - 2.0 * c) / (1.0 - s) - 1e-5;
    let axis = [s, 0.0, c];
    // the narrowest wedge over the two root edges' middles, between the plate and the wall
    let narrowest = [5usize, 6]
        .into_iter()
        .map(|i| {
            let e = root.body.edges().nth(i).unwrap();
            let (curve, interval) = match e.shape() {
                EdgeShape::Curve { curve, interval } => Some((curve, interval)),
                EdgeShape::Collapsed => None,
            }
            .expect("a root edge's curve");
            let p = curve.point(interval.evaluate(0.5));
            let along = p.x * axis[0] + p.y * axis[1] + p.z * axis[2];
            let q = [
                p.x - along * axis[0],
                p.y - along * axis[1],
                p.z - along * axis[2],
            ];
            let n = fmath::hypot(fmath::hypot(q[0], q[1]), q[2]);
            assert!((n - 6.0).abs() < 1e-9, "on the wall: {n}");
            // the plate's top faces up; the wall's outward normal points out from the axis
            wedge([0.0, 0.0, 1.0], [q[0] / n, q[1] / n, q[2] / n])
        })
        .fold(f64::INFINITY, f64::min);
    let want = r_star * per_radius(narrowest);
    for d in [1.5, 0.5] {
        let e = blended(&root, &[5, 6], "chamfer", d).unwrap_err();
        let (cause, named) = end_fit(&e).expect("an End's too-large refusal");
        assert_eq!(cause, "geom_overflows_side_edge");
        assert!((named - want).abs() < 1e-9, "chamfer {d}: {named} {want}");
        assert!(
            (named - 0.311_008_962_853_334_24).abs() < 1e-9,
            "chamfer {d}: {named}"
        );
    }
    // a round names the radius itself
    let e = blended(&root, &[5, 6], "round", 1.5).unwrap_err();
    let (_, fits) = end_fit(&e).expect("an End's too-large refusal");
    assert!((fits - r_star).abs() < 1e-9);
}

/// The largest ball's rail meeting end face `F` on a box with a crowned top: the tile chain
/// (record edges 22, 23, 21) is the concave edge where a boss's front wall (y = 3, its corners
/// rounded r 1) meets the top's cylinder (axis along x, r 5). Its End at (3.29, 3.29) is on
/// the hip into the other cylinder `F` (axis along y). Up to a ball of about 0.47 the wall
/// rail comes down onto `F` on the corner's cylinder; past it the rail stays above `F` round
/// the whole corner (at a chamfer of 0.5 it reaches the next wall at z 10.64, over `F`'s
/// 9.58 there), so the blend passes over `F`. The pin refuses every larger size, round or
/// chamfer, naming that ball less the margin: 0.46 for a round, 0.3174873 for the chamfer
/// (its distance at the chain's middle wedge). scx built the chamfer there on an end cut that
/// misses `F` (PF1990), and refused the round only where its rib failed to trace.
#[test]
fn a_tile_chamfer_passing_over_its_end_face_is_refused_as_a_round_is() {
    let o = opened(
        "pin_tests/fillets/bodies/76736a981347dfb3.bodies.json.gz",
        "b0",
    );
    let chain = [22, 23, 21];
    // below the fit: the wall rail ends on the end face, on the corner's cylinder
    let built = blended(&o, &chain, "chamfer", 0.3).expect("a chamfer under the fit");
    assert!(solid(&built));
    let on_f = built
        .faces()
        .flat_map(|f| f.uses().map(|u| u.edge()))
        .any(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.0, 1.0].into_iter().any(|t| {
                let p = curve.point(interval.evaluate(t));
                let (fx, fz) = (p.x - 5.0, p.z - 5.0);
                let f = (fx * fx + fz * fz).sqrt() - 5.0;
                let (cx, cy) = (p.x - 4.0, p.y - 4.0);
                let corner = (cx * cx + cy * cy).sqrt() - 1.0;
                p.x < 4.0 - 1e-3 && p.y < 4.0 - 1e-3 && f.abs() < 1e-6 && corner.abs() < 1e-6
            })
        });
    assert!(on_f, "the wall rail ends on the end face");
    for size in [0.38, 0.5, 1.0] {
        let e = blended(&o, &chain, "chamfer", size).expect_err("a chamfer over the fit");
        let (cause, named) = end_fit(&e).expect("an End's too-large refusal");
        assert_eq!(cause, "geom_passes_over_end_face", "chamfer {size}");
        // the pin's 0.3174873, its middle station a little apart from scx's (PF1979)
        assert!(
            (named - 0.317_487_3).abs() < 1e-5,
            "chamfer {size}: {named}"
        );
    }
    for size in [0.6, 1.0] {
        let e = blended(&o, &chain, "round", size).expect_err("a round over the fit");
        let (cause, named) = end_fit(&e).expect("an End's too-large refusal");
        assert_eq!(cause, "geom_passes_over_end_face", "round {size}");
        assert!((named - 0.46).abs() < 1e-9, "round {size}: {named}");
    }
}

/// The ridge chain (record edge 27) ends on a face its rail passes over. A round so large
/// that its rail also runs past its side edge's far end is still named by the ball that ends
/// on the face, 0.65667, the pin's judgement replacing the side edge's (PF1989: scx named the
/// side edge's 1.5). The chamfer's distance on the tile's round is a chord since PF2094 (pin
/// #25592), so its two offsets differ and neither the pin nor scx judges it by a ball: the
/// pin (all fixes) builds 0.41 and fails 0.42 to 1 at its vertices without a fit (it named
/// 0.4298892 when both offsets were the distance, PF1991), and scx refuses 0.42 and 0.5 as a
/// run-out on the ridge's end face and names the side edge's fit at 1.
#[test]
fn a_ridge_blend_passing_over_its_end_face_names_the_ball_that_ends_on_it() {
    let o = opened(
        "pin_tests/fillets/bodies/e3719a18c317241a.bodies.json.gz",
        "b0",
    );
    assert!(blended(&o, &[27], "chamfer", 0.41).is_ok());
    for size in [0.42, 0.5] {
        let e = blended(&o, &[27], "chamfer", size).expect_err("a chamfer over the fit");
        assert!(
            matches!(
                e,
                InsertError::Geom {
                    cause: GeomError::RunOut { .. },
                    ..
                }
            ),
            "chamfer {size}: {e:?}"
        );
    }
    assert!(blended(&o, &[27], "chamfer", 1.0).is_err());
    for size in [1.0, 1.527_522] {
        let e = blended(&o, &[27], "round", size).expect_err("a round over the fit");
        let (cause, named) = end_fit(&e).expect("an End's too-large refusal");
        assert_eq!(cause, "geom_passes_over_end_face", "round {size}");
        assert!((named - 0.656_67).abs() < 1e-5, "round {size}: {named}");
    }
}
