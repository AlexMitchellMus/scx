// Written for solidcorex. Apache-2.0.
//! The star proof of a dome's outline (the pin's `dome.rs`, kept nearly verbatim).
//!
//! With `C` the centre, `n` the outward unit normal and `B(t)` the outline, write
//! `g(t) = ((B(t) - C) x B'(t)) . n`. A simple closed outline whose polar angle about `C` is
//! strictly monotone winds once about `C`, so every ray from `C` meets it once: `g` must keep
//! one strict sign along the whole outline. A B-spline's `g` is a rational function whose
//! numerator is a polynomial on each Bezier span, and its Bernstein coefficients bound it
//! (the convex hull property, Piegl and Tiller, *The NURBS Book*, 2nd ed., sec. 2.4 and
//! A2.2): all coefficients of one sign prove the sign. A span whose coefficients disagree is
//! split in two, down to [`MAX_SUBDIVISIONS`] times. A span still undecided there is
//! [`Verdict::Unproven`], with the limit it ran out at; the pin called it not star-shaped.
//!
//! What the pin could not say, this can: two opposite signs, or a coefficient pair at the
//! ends of a span of opposite signs (the ends' values are coefficients), prove that the
//! outline is not star-shaped ([`Verdict::Mixed`]).

use super::spline::Hom;

/// How many times a Bezier span whose sign is not yet proved is split in two, at most.
pub(super) const MAX_SUBDIVISIONS: usize = 8;

/// A coefficient smaller than this share of the span's largest is not trusted for a proof
/// of the opposite sign: it may be rounding.
const TRUST: f64 = 1e-9;

/// The sign of `g`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Turn {
    /// `g > 0`: the outline runs counter-clockwise about the normal.
    Positive,
    /// `g < 0`.
    Negative,
}

/// What the proof decided about a span, an edge or an outline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Verdict {
    /// `g` keeps this one strict sign.
    Sign(Turn),
    /// `g` takes both signs (or vanishes): the outline is not star-shaped, proved.
    Mixed,
    /// The coefficients stayed undecided at [`MAX_SUBDIVISIONS`] splits.
    Unproven,
}

impl Verdict {
    /// The verdict of two parts of one whole.
    pub(super) fn and(self, other: Self) -> Self {
        match (self, other) {
            (Self::Mixed, _) | (_, Self::Mixed) => Self::Mixed,
            (Self::Sign(a), Self::Sign(b)) if a == b => Self::Sign(a),
            (Self::Sign(_), Self::Sign(_)) => Self::Mixed,
            _ => Self::Unproven,
        }
    }
}

/// The verdict on a clamped curve's Bezier `spans`; `steps` counts every span examined, split
/// halves included.
pub(super) fn verdict(
    spans: &[Vec<Hom>],
    centre: [f64; 3],
    normal: [f64; 3],
    steps: &mut u64,
) -> Verdict {
    let mut all: Option<Verdict> = None;
    for span in spans {
        let v = span_verdict(span, centre, normal, 0, steps);
        all = Some(all.map_or(v, |a| a.and(v)));
    }
    all.unwrap_or(Verdict::Unproven)
}

/// The sign of `g` on a Bezier span of homogeneous control points `pts` (degree `p = len - 1`),
/// from the Bernstein coefficients of its numerator, of degree `3p - 1`:
/// `N(t) = sum b_i H_i`, `W(t) = sum b_i w_i`, `g = (N - C W) x (N' W - N W') . n / W^3`, and
/// `N' W - N W' = p sum_j b^{p-1}_j sum_m b_m [(H_{j+1} - H_j) w_m - H_m (w_{j+1} - w_j)]`.
/// The triple product of Bernstein bases is a Bernstein basis of degree `3p - 1` with the
/// coefficient `C(p,i) C(p-1,j) C(p,m) / C(3p-1,k)`, `k = i + j + m`; the convex hull
/// property gives the sign (`W > 0`, so `W^3` does not change it).
fn span_verdict(
    pts: &[Hom],
    centre: [f64; 3],
    normal: [f64; 3],
    depth: usize,
    steps: &mut u64,
) -> Verdict {
    *steps += 1;
    let Some(p) = pts.len().checked_sub(1) else {
        return Verdict::Unproven;
    };
    if p == 0 || pts.iter().any(|&(_, w)| w <= 0.0) {
        return Verdict::Unproven;
    }
    let total = 3 * p - 1;
    let mut values = Vec::with_capacity(total + 1);
    for k in 0..=total {
        let mut sum = 0.0;
        for i in 0..=p {
            for j in 0..p {
                if k < i + j || k - i - j > p {
                    continue;
                }
                let m = k - i - j;
                let coeff =
                    binomial(p, i) * binomial(p - 1, j) * binomial(p, m) / binomial(total, k);
                let (Some(&(hi, wi)), Some(&(h0, w0)), Some(&(h1, w1)), Some(&(hm, wm))) =
                    (pts.get(i), pts.get(j), pts.get(j + 1), pts.get(m))
                else {
                    return Verdict::Unproven;
                };
                let rel = [
                    hi[0] - centre[0] * wi,
                    hi[1] - centre[1] * wi,
                    hi[2] - centre[2] * wi,
                ];
                let dw = w1 - w0;
                let diff = [
                    (h1[0] - h0[0]) * wm - hm[0] * dw,
                    (h1[1] - h0[1]) * wm - hm[1] * dw,
                    (h1[2] - h0[2]) * wm - hm[2] * dw,
                ];
                sum += coeff * dot(cross(rel, diff), normal);
            }
        }
        values.push(p as f64 * sum);
    }
    let lo = values.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if lo > 0.0 {
        return Verdict::Sign(Turn::Positive);
    }
    if hi < 0.0 {
        return Verdict::Sign(Turn::Negative);
    }
    // the first and last coefficients are the values of the numerator at the span's ends
    if let (Some(&first), Some(&last)) = (values.first(), values.last()) {
        let trusted = TRUST * lo.abs().max(hi.abs());
        let opposed = (first > trusted && last < -trusted) || (first < -trusted && last > trusted);
        if opposed {
            return Verdict::Mixed;
        }
    }
    if depth >= MAX_SUBDIVISIONS {
        return Verdict::Unproven;
    }
    let Some((left, right)) = split(pts) else {
        return Verdict::Unproven;
    };
    let a = span_verdict(&left, centre, normal, depth + 1, steps);
    if a == Verdict::Mixed {
        return a;
    }
    a.and(span_verdict(&right, centre, normal, depth + 1, steps))
}

/// The two Bezier pieces of `pts` split at the middle of its parameter range (de Casteljau).
/// Homogeneous points split linearly, so the weights go with the points.
fn split(pts: &[Hom]) -> Option<(Vec<Hom>, Vec<Hom>)> {
    let mut row = pts.to_vec();
    let mut left = vec![*row.first()?];
    let mut right = vec![*row.last()?];
    while row.len() > 1 {
        row = row
            .iter()
            .zip(row.iter().skip(1))
            .map(|(&(a, aw), &(b, bw))| {
                (
                    [
                        0.5 * (a[0] + b[0]),
                        0.5 * (a[1] + b[1]),
                        0.5 * (a[2] + b[2]),
                    ],
                    0.5 * (aw + bw),
                )
            })
            .collect();
        left.push(*row.first()?);
        right.push(*row.last()?);
    }
    right.reverse();
    Some((left, right))
}

/// The binomial coefficient `C(n, k)` as a float, for the small degrees a dome uses.
fn binomial(n: usize, k: usize) -> f64 {
    if k > n {
        return 0.0;
    }
    let mut out = 1.0;
    for i in 0..k {
        out = out * (n - i) as f64 / (i + 1) as f64;
    }
    out
}

pub(super) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
