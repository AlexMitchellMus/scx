// Written for solidcorex. Apache-2.0.
//! The column evaluations a vertex's bound relies on (research 74 §53c) give the same bits
//! as one de Casteljau evaluation per column, written out plainly here (research 74 §53e).

use super::*;

/// De Casteljau as written before §53e: a fresh copy, levels in turn, `(1 - t) a + t b`.
fn plain(c: &[f64], t: f64) -> f64 {
    let mut w = c.to_vec();
    let n = w.len();
    for level in 1..n {
        for k in 0..n - level {
            if let (Some(&a), Some(&b)) = (w.get(k), w.get(k + 1))
                && let Some(x) = w.get_mut(k)
            {
                *x = (1.0 - t) * a + t * b;
            }
        }
    }
    w.first().copied().unwrap_or(0.0)
}

const SCALES: [f64; 7] = [1e-3, 1e-2, 0.1, 1.0, 10.0, 100.0, 1e3];

/// Coefficients of mixed signs and magnitudes, the same on every run.
fn coefficients(n: usize, seed: u64) -> Vec<f64> {
    let mut x = seed;
    (0..n)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let m = ((x >> 11) as f64 / (1_u64 << 53) as f64) - 0.5;
            m * SCALES.get(((x >> 3) % 7) as usize).copied().unwrap_or(1.0)
        })
        .collect()
}

const PLACES: [f64; 7] = [0.0, 1.0, 0.5, 0.1, 0.37, 0.999_999_9, 1e-9];

#[test]
fn columns_are_one_casteljau_each() {
    let mut out = Vec::new();
    let mut w = Vec::new();
    for du in 0..7 {
        for dv in 0..7 {
            let c = coefficients((du + 1) * (dv + 1), (du * 7 + dv) as u64);
            let b = Bernstein2::new(du, dv, c);
            assert!(b.is_ok(), "degrees {du}, {dv}");
            let Ok(b) = b else { continue };
            for s in PLACES {
                at_first_in(&b, s, &mut out, &mut w);
                let want: Vec<u64> = (0..=dv)
                    .map(|j| plain(&column(&b, j), s).to_bits())
                    .collect();
                let got: Vec<u64> = out.iter().map(|x| x.to_bits()).collect();
                assert_eq!(got, want, "degrees {du}, {dv} at {s}");
            }
        }
    }
}

#[test]
fn a_pair_is_two_casteljaus() {
    let (mut w, mut wd) = (Vec::new(), Vec::new());
    for n in 1..9 {
        let c = coefficients(n, n as u64);
        let d = coefficients(n.saturating_sub(1).max(1), 100 + n as u64);
        for t in PLACES {
            let (f, g) = eval1_pair(&c, &d, t, &mut w, &mut wd);
            assert_eq!(f.to_bits(), plain(&c, t).to_bits(), "{n} at {t}");
            assert_eq!(g.to_bits(), plain(&d, t).to_bits(), "{n} at {t}");
            assert_eq!(eval1(&c, t).to_bits(), plain(&c, t).to_bits(), "{n} at {t}");
        }
    }
}
