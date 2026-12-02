// Derived from solidcore `solidcore/crates/solidcore/src/query/tangent_edge.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib; SMLib's
// `IsTangentSector` samples five fixed stations,
// [`crate::topology::edgeuse::p2::is_tangent_sector`]).
// Changes: only `bernstein_value`, `bernstein_halves` and `bernstein_roots` (the lines from
// the first one's doc to the item after the last), made public; every line is the pin's but
// for the visibility. Made by the build script until 80 QK14, now kept here so the difftest
// builds without the pin checkout. Included by `berns::pinr`, the oracle of the root
// defects' checks.
/// The value at `s` of the polynomial with Bernstein coefficients `c` on `[0, 1]` (de
/// Casteljau); `None` for no coefficients.
pub fn bernstein_value(c: &[f64], s: f64) -> Option<f64> {
    let mut b = c.to_vec();
    while b.len() > 1 {
        b = b
            .windows(2)
            .map(|w| {
                if let [x, y] = w {
                    x * (1.0 - s) + y * s
                } else {
                    0.0
                }
            })
            .collect();
    }
    b.first().copied()
}

/// The Bernstein coefficients of the polynomial `c` on `[0, 1/2]` and `[1/2, 1]`.
pub fn bernstein_halves(c: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut left = Vec::new();
    let mut right = Vec::new();
    let mut b = c.to_vec();
    while let (Some(&f), Some(&l)) = (b.first(), b.last()) {
        left.push(f);
        right.push(l);
        b = b
            .windows(2)
            .map(|w| if let [x, y] = w { 0.5 * (x + y) } else { 0.0 })
            .collect();
    }
    right.reverse();
    (left, right)
}

/// The roots in `[lo, hi]` of the polynomial with Bernstein coefficients `c` there, as places
/// in `[0, 1]`: none where the coefficients keep one sign, exactly one where they change sign
/// once (found by bisection to rounding), otherwise those of each half. Out of depth or work,
/// the piece's two ends stand for the roots it holds, and the result is `false`: the roots were
/// not all isolated (a root of even multiplicity, or roots closer than the depth resolves).
/// Crate-visible for `sweep::stations`' rail crossings.
pub fn bernstein_roots(
    c: &[f64],
    lo: f64,
    hi: f64,
    depth: u32,
    work: &mut usize,
    out: &mut Vec<f64>,
) -> bool {
    let (Some(&first), Some(&last)) = (c.first(), c.last()) else {
        return true;
    };
    if first == 0.0 {
        out.push(lo);
    }
    if last == 0.0 {
        out.push(hi);
    }
    let signs: Vec<bool> = c.iter().filter(|x| **x != 0.0).map(|x| *x > 0.0).collect();
    let changes = signs
        .windows(2)
        .filter(|w| matches!(w, [x, y] if x != y))
        .count();
    if changes == 0 {
        return true;
    }
    if changes == 1 && first != 0.0 && last != 0.0 {
        let (mut a, mut b) = (0.0, 1.0);
        for _ in 0..64 {
            let m = 0.5 * (a + b);
            if !(m > a && m < b) {
                break;
            }
            let Some(value) = bernstein_value(c, m) else {
                break;
            };
            if (value > 0.0) == (first > 0.0) {
                a = m;
            } else {
                b = m;
            }
        }
        out.push(lo + (hi - lo) * 0.5 * (a + b));
        return true;
    }
    if depth == 0 || *work == 0 {
        out.extend([lo, hi]);
        return false;
    }
    *work -= 1;
    let mid = 0.5 * (lo + hi);
    let (l, r) = bernstein_halves(c);
    let left = bernstein_roots(&l, lo, mid, depth - 1, work, out);
    let right = bernstein_roots(&r, mid, hi, depth - 1, work, out);
    left && right
}
