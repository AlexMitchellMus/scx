// Written for solidcorex. Apache-2.0.
//! The exact pcurve writer (`Draft::write_pcurves`, research 63 §6.11) on every generated
//! body, judged against truth.
//!
//! Each face of each body is rewritten by the writer and finished, twice (the two bodies
//! equal). An input is one curve use: its pcurve's lift onto the face's surface must lie on
//! the edge's curve within the zone at every sample. Until QK14 the uses were also set beside
//! the pin's `exact_pcurves` (its uv mapped from STEP parameters, agreement up to a whole
//! period); that comparison only ever judged scx by the same lift test, which this file now
//! runs on every use. Prints `difftest pcurve_write: <n> inputs, <m> misses,
//! <d> nondeterministic`.

#![allow(clippy::expect_used, clippy::panic)]

use scx_brep::{Brep, Document, EdgeShape, FaceId, UseGeom};
use scx_curve::Curve;
use scx_num::vector2d::Point2;
use scx_surface::Surface;
use scx_testkit::bodies::{Kind, generate};

/// Samples per use.
const SAMPLES: u32 = 32;

#[derive(Default)]
struct Tally {
    inputs: usize,
    misses: Vec<String>,
    nondeterministic: usize,
}

/// The largest distance from a pcurve's lift (`uv` per sample) to the curve.
fn miss(s: &Surface, c: &Curve, ts: &[f64], uv: &[Point2]) -> f64 {
    ts.iter()
        .zip(uv)
        .map(|(&t, &p)| (s.point(p) - c.point(t)).length())
        .fold(0.0, f64::max)
}

/// Every curve use of `face`: its lift on its edge's curve.
fn face(b: &Brep, id: FaceId, zone: f64, at: &str, t: &mut Tally) {
    let f = b.face(id).unwrap();
    let s = f.surface();
    for (w, l) in f.loops().enumerate() {
        for (i, u) in l.uses().enumerate() {
            let e = u.edge();
            let EdgeShape::Curve {
                curve,
                interval: iv,
            } = e.shape()
            else {
                continue;
            };
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                panic!("{at}: a curve edge's use is a point");
            };
            t.inputs += 1;
            let ts: Vec<f64> = (0..=SAMPLES)
                .map(|k| iv.min() + (iv.max() - iv.min()) * f64::from(k) / f64::from(SAMPLES))
                .collect();
            let a: Vec<Point2> = ts.iter().map(|&x| pc.point(x)).collect();
            let a_miss = miss(s, curve, &ts, &a);
            if a_miss > zone {
                t.misses.push(format!(
                    "{at} face {id} loop {w} use {i} ({curve:?}): the lift misses by {a_miss:e}"
                ));
            }
        }
    }
}

#[test]
fn pcurve_write_lifts_onto_the_curves() {
    let doc = Document::default();
    let zone = doc.resolution().zone().mm();
    let mut t = Tally::default();
    for kind in Kind::ALL {
        for seed in 0..3 {
            for size in 1..=3 {
                let write = || {
                    let mut d = generate(kind, seed, size).unwrap().draft;
                    let faces: Vec<FaceId> = d.faces().map(|f| f.id()).collect();
                    for &f in &faces {
                        d.write_pcurves(f, &doc).unwrap();
                    }
                    (d.finish(&doc).unwrap().0, faces)
                };
                let (b, faces) = write();
                let (again, _) = write();
                if format!("{b:?}") != format!("{again:?}") {
                    t.nondeterministic += 1;
                }
                let at = format!("{} seed {seed} size {size}", kind.name());
                for f in faces {
                    face(&b, f, zone, &at, &mut t);
                }
            }
        }
    }
    println!(
        "difftest pcurve_write: {} inputs, {} misses, {} nondeterministic",
        t.inputs,
        t.misses.len(),
        t.nondeterministic
    );
    for m in t.misses.iter().take(20) {
        println!("  miss: {m}");
    }
    assert!(t.inputs > 1000, "{} inputs", t.inputs);
    assert_eq!(t.nondeterministic, 0);
    assert!(t.misses.is_empty(), "{} misses", t.misses.len());
}
