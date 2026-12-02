// Written for solidcorex. Apache-2.0.
//! The fit-spline difftest (research 88 PT26): `scx_planar::spline::fit_beziers` and the
//! pin's `curve::fit_projection::fit_beziers` on the same fit points, open and closed,
//! compared by whether each refuses and by every Bézier control.
//!
//! **Same operations.** scx ports the pin's natural and cyclic interpolation in the pin's
//! operation order (component division, `hypot` chords). The chord is `scx_num::fmath::hypot`
//! (platform-independent) where the pin calls the platform's `f64::hypot`, which may differ
//! by an ulp, so controls agree to 1e-12 relative (1 mm floor); the bit-identical fits are
//! counted.
//! One shape is departed from on purpose: fewer than two points is the pin's empty answer
//! and scx's typed [`SplineError::TooFewPoints`]; the two count as agreeing.
//!
//! **Run twice.** scx's fit is run twice per case and must be equal.

#![allow(clippy::disallowed_methods, clippy::expect_used)]

use scx_num::vector2d::Point2;
use scx_planar::spline::{self, Closure, SplineError};

use crate::pin_cache::{self, Dec, Pins};

/// A case: a name, its points and whether it closes.
type Case = (&'static str, Vec<(f64, f64)>, bool);

fn wave(n: usize, scale: f64) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let x = i as f64;
            (
                scale * x,
                scale * (0.37 * x * x - 2.1 * x + ((i * 7) % 5) as f64),
            )
        })
        .collect()
}

fn ring(n: usize, rx: f64, ry: f64) -> Vec<(f64, f64)> {
    let mut v: Vec<(f64, f64)> = (0..n)
        .map(|i| {
            // Rational points on a lopsided loop, no trigonometry (the two sides share no
            // sin/cos rounding).
            let t = i as f64 / n as f64 * 4.0 - 2.0;
            let d = 1.0 + t * t;
            (rx * (1.0 - t * t) / d + 0.3 * t, ry * 2.0 * t / d)
        })
        .collect();
    v.push(v[0]);
    v
}

fn cases() -> Vec<Case> {
    vec![
        ("empty", vec![], false),
        ("one", vec![(1.0, 2.0)], false),
        ("two", vec![(1.0, 2.0), (4.0, -3.0)], false),
        ("three", vec![(0.0, 0.0), (5.0, 3.0), (9.0, -1.0)], false),
        ("wave8", wave(8, 1.0), false),
        ("wave40 small", wave(40, 1e-3), false),
        ("wave40 large", wave(40, 1e5), false),
        (
            "repeated point",
            vec![(0.0, 0.0), (1.0, 1.0), (1.0, 1.0), (3.0, 0.0)],
            false,
        ),
        (
            "collinear",
            vec![(0.0, 0.0), (1.0, 2.0), (2.5, 5.0), (6.0, 12.0)],
            false,
        ),
        ("nan", vec![(0.0, 0.0), (f64::NAN, 1.0), (2.0, 0.0)], false),
        ("ring5 closed", ring(5, 10.0, 6.0), true),
        ("ring12 closed", ring(12, 40.0, 7.0), true),
        ("ring64 closed", ring(64, 3.0, 2.0), true),
        (
            "square closed",
            vec![(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0), (0.0, 0.0)],
            true,
        ),
        (
            "closed too few",
            vec![(0.0, 0.0), (4.0, 0.0), (0.0, 0.0)],
            true,
        ),
        (
            "closed not closing",
            vec![(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)],
            true,
        ),
        (
            "closed back and forth",
            vec![(0.0, 0.0), (4.0, 0.0), (0.0, 0.0), (4.0, 0.0), (0.0, 0.0)],
            true,
        ),
        (
            "closed far",
            vec![(0.0, 0.0), (2e9, 0.0), (1.0, 1.0), (0.0, 0.0)],
            true,
        ),
        (
            "closed zero chord",
            vec![(0.0, 0.0), (4.0, 0.0), (4.0, 0.0), (0.0, 4.0), (0.0, 0.0)],
            true,
        ),
        ("open ring", ring(9, 5.0, 5.0), false),
    ]
}

/// A fit's answer: `None` refused, else every control's coordinates in order.
type Answer = Option<Vec<f64>>;

fn flat(b: &[[(f64, f64); 4]]) -> Vec<f64> {
    b.iter()
        .flat_map(|c| c.iter().flat_map(|&(x, y)| [x, y]))
        .collect()
}

const PIN_RECORD: &str = "spline_fit_pin.txt";
const PIN_DRIVERS: [&str; 1] = ["t_spline_fit.rs"];

fn row(c: &Case) -> (String, u64) {
    (
        c.0.to_owned(),
        pin_cache::hash(&format!("{:?} {}", c.1, c.2)),
    )
}

fn dec_answer(d: &mut Dec<'_>) -> Result<Answer, String> {
    if d.u()? == 0 {
        return Ok(None);
    }
    let n = d.u()?;
    (0..n)
        .map(|_| d.f())
        .collect::<Result<Vec<_>, _>>()
        .map(Some)
}

// pin driver: begin
/// The pin's side (the recorder's only).
#[cfg(scx_pin_recorder)]
mod pin_side {
    use super::{Answer, Case, flat};
    use solidcore::curve::fit_projection::fit_beziers;
    use solidcore::math::Vec2;

    pub fn answer(c: &Case) -> Answer {
        let pts: Vec<Vec2> = c.1.iter().map(|&(x, y)| Vec2::new(x, y)).collect();
        let b = fit_beziers(&pts, c.2).ok()?;
        let b: Vec<[(f64, f64); 4]> = b
            .iter()
            .map(|c| [0, 1, 2, 3].map(|k| (c[k].x, c[k].y)))
            .collect();
        Some(flat(&b))
    }
}

/// Records the pin's fits on every case (the recorder's `spline_fit`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let pins = Pins::open("spline_fit", PIN_RECORD, &PIN_DRIVERS);
    for c in cases() {
        let (name, inputs) = row(&c);
        pins.record(
            &name,
            inputs,
            || pin_side::answer(&c),
            |a| {
                let mut e = pin_cache::Enc::default();
                match a {
                    None => e.u(0),
                    Some(v) => {
                        e.u(1);
                        e.u(v.len() as u64);
                        for &x in v {
                            e.f(x);
                        }
                    }
                }
                e.0
            },
        );
    }
    pins.finish();
}
// pin driver: end

/// The difference of two controls relative to their size (at least 1 mm).
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.abs().max(b.abs()).max(1.0)
}

#[test]
fn t_spline_fit() {
    let pins = Pins::open("spline_fit", PIN_RECORD, &PIN_DRIVERS);
    let (mut n, mut controls, mut bad) = (0, 0, Vec::new());
    let (mut exact, mut worst) = (0, 0.0_f64);
    for c in cases() {
        let pts: Vec<Point2> = c.1.iter().map(|&(x, y)| Point2::new(x, y)).collect();
        let closure = if c.2 { Closure::Closed } else { Closure::Open };
        let run = || spline::fit_beziers(&pts, closure);
        let x = run();
        assert_eq!(x, run(), "not deterministic");
        let xs: Answer = x.as_ref().ok().map(|b| {
            let b: Vec<[(f64, f64); 4]> = b.iter().map(|c| c.map(|p| (p.x, p.y))).collect();
            flat(&b)
        });
        controls += xs.as_ref().map_or(0, |v| v.len() / 2);
        let (name, inputs) = row(&c);
        let ps: Answer = pins.answer(&name, inputs, dec_answer);
        n += 1;
        let same = match (&xs, &ps) {
            (None, None) => true,
            (None, Some(p)) => p.is_empty() && matches!(x, Err(SplineError::TooFewPoints { .. })),
            (Some(a), Some(b)) => {
                exact += usize::from(a == b);
                worst = a.iter().zip(b).fold(worst, |w, (u, v)| w.max(rel(*u, *v)));
                a.len() == b.len() && a.iter().zip(b).all(|(u, v)| rel(*u, *v) <= 1e-12)
            }
            (Some(_), None) => false,
        };
        let line = format!(
            "{name}: scx {:?} pin {:?}",
            x.as_ref().map(Vec::len),
            ps.as_ref().map(|v| v.len() / 8)
        );
        eprintln!("{}{line}", if same { "  " } else { "! " });
        if !same {
            bad.push(line);
        }
    }
    eprintln!(
        "difftest spline_fit: {n} inputs, {} agree ({exact} fits bit for bit, worst {worst:.1e} \
         relative), {controls} scx controls, {} mismatches",
        n - bad.len(),
        bad.len()
    );
    assert!(bad.is_empty(), "{bad:#?}");
}
