// Written for solidcorex. Apache-2.0.
//! The pin's coil spring wires (`a_coil_spring_wire_with_its_surface_a_little_off_its_edges_
//! imports_in_bounded_work`, `a_coil_spring_wire_with_a_surface_off_its_edges_measures_the_
//! wire_below_its_end_plane`, #20575 and #20686), as scx's importer reads them: a fitted
//! B-spline tube closed in `u`, its seam pcurves wandering a few ten-thousandths about the
//! period line. The pin measures both at its accuracy, 1e-8; scx gave up with `StepControl`
//! at 1e-5 and 1e-7 (PF1779): the crossings of the period line were searched at sixteen
//! samples over the whole seam, so most were missed and a piece kept the jump of the
//! integrand across the line. They are searched span by span now, as the pin's
//! `trim_curve_breaks` does.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use std::f64::consts::PI;

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::DEFAULT).unwrap()
}

/// The wire's volume at relative accuracy `acc`, and the work it took: no defect and no retry. (Its stated error is
/// not held to `acc`: the edges carry a recorded accuracy of 2.5e-3 mm, and the tube between
/// the recorded surface and the closed one, `pi tol^2 L`, is in it.)
fn volume(b: &Brep, acc: f64) -> (f64, u64) {
    let spec = MassSpec::new(RelAccuracy::new(acc).unwrap());
    let mut budget = Budget::new(1 << 32);
    let m = mass(b, &spec, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap_or_else(|e| panic!("{acc:e}: {e:?}"));
    assert_eq!(m.owed, None, "{acc:e}");
    assert!(m.error.volume.is_finite(), "{acc:e}: {}", m.error.volume);
    (m.volume, budget.used())
}

/// The volumes at each of `accs` (the coarsest first), which agree to the coarser one's
/// accuracy, and the work each took.
fn volumes(b: &Brep, accs: &[f64]) -> Vec<(f64, u64)> {
    let v: Vec<(f64, u64)> = accs.iter().map(|&a| volume(b, a)).collect();
    for (w, a) in v.windows(2).zip(accs) {
        assert!(
            rel(w[1].0, w[0].0) <= *a,
            "{a:e}: {:?} against {:?}",
            w[1],
            w[0]
        );
    }
    v
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The pin's `coil_wire_volume_below`: two turns of a tube of radius 0.55 round a helix of
/// radius 7.5 and the given pitch, below the plane `z = z_end`, by the midpoint rule.
fn coil_wire_volume_below(pitch: f64, z_end: f64) -> f64 {
    let (radius, tube) = (7.5_f64, 0.55_f64);
    let c = pitch / (2.0 * PI);
    let (nt, ns, nf) = (800_usize, 16_usize, 48_usize);
    let mut sum = 0.0;
    for i in 0..nt {
        let z0 = c * (i as f64 + 0.5) / nt as f64 * 4.0 * PI;
        for j in 0..ns {
            let s = (j as f64 + 0.5) / ns as f64 * tube;
            for k in 0..nf {
                let f = (k as f64 + 0.5) / nf as f64 * 2.0 * PI;
                if z0 + s * fmath::sin(f) < z_end {
                    sum += (radius + s * fmath::cos(f)) * s;
                }
            }
        }
    }
    sum * (4.0 * PI / nt as f64) * (tube / ns as f64) * (2.0 * PI / nf as f64)
}

/// The control wire (pitch 3, its surface on the tube) measures about a tube of its length,
/// at the pin's accuracy and finer.
#[test]
fn the_coil_wire_on_its_surface_measures_its_tube() {
    let b = read(include_str!("data/pf1779/coil-wire-control.txt"));
    let (pitch, cut) = (3.0_f64, 11.416_770_509_082_95_f64);
    let length = fmath::hypot(7.5, pitch / (2.0 * PI)) * cut;
    let tube = PI * 0.55 * 0.55 * length;
    for (v, _) in volumes(&b, &[1e-5, 1e-8, 1e-9]) {
        assert!(rel(v, tube) < 0.02, "{v} against {tube}");
    }
}

/// The closely wound wire whose surface lies 0.2 % outside its edges, cut at `z = 1.7`,
/// measures the wire below that plane within 1 %, at the pin's accuracy and finer. Its seam
/// pcurves run over the period line and back by a knot a rounding short of it: split there
/// and read from inside their cells, the pin's accuracy takes about 208,000 evaluations
/// (SD139: 1,073,000 when the integrand jumped across the line at the rounding's scale).
#[test]
fn the_coil_wire_off_its_surface_measures_the_wire_below_its_end() {
    let b = read(include_str!("data/pf1779/coil-wire-below.txt"));
    let want = coil_wire_volume_below(1.125, 1.7);
    let got = volumes(&b, &[1e-7, 1e-8, 1e-9]);
    for &(v, _) in &got {
        assert!(rel(v, want) < 0.01, "{v} against {want}");
    }
    assert!(got[1].1 <= 300_000, "{:?}", got[1]);
}
