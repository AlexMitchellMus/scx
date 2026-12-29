// Written for solidcorex. Apache-2.0.
//! Bezier spans with certified error bounds: the homogeneous points `(w P, w)` of a B-spline's
//! spans, read off by blossoming ([`spans`]: each Bezier point is the blossom
//! `f(a^(p - k), b^k)` of the span `[a, b]`, by de Boor's levels), and the nets of one or two
//! parameters they make, halved and split by de Casteljau's levels ([`halved`],
//! [`split_at`]). Every coefficient carries its own bound of its distance from the exact one
//! ([`Hb`]): a step at a knot is exact, and a step is taken from its nearer end, so a tiny
//! weight's coefficient keeps a tiny error beside a large one.
//!
//! The curve certificates of `scx-curve` and the patches of `scx-nurbs-surface`
//! (`scx_nurbs_surface::bezier`, with the inversion and the certificates of `scx-surface` on
//! them) read the same spans.

use core::cmp::Ordering;

/// A homogeneous point `(w x, w y, w z, w)`.
pub type H = [f64; 4];

/// A homogeneous point as computed, with a bound of each coordinate's error.
pub type Hb = (H, H);

/// `x (1 + 4 eps)` and a little more: an error bound rounded up, underflow included.
pub fn up(x: f64) -> f64 {
    x * (1.0 + 4.0 * f64::EPSILON) + 4.0 * f64::MIN_POSITIVE
}

/// The knot `i` of `t`.
pub fn knot(t: &[f64], i: usize) -> f64 {
    t.get(i).copied().unwrap_or(f64::NAN)
}

/// The coordinate `k` of a homogeneous point.
pub fn at(h: &H, k: usize) -> f64 {
    h.get(k).copied().unwrap_or(f64::NAN)
}

/// How far a fraction computed below the least normal number, nought included, can be from its
/// own value, which is then no more than that number and its rounding.
pub const SMALL_SHARE: f64 = 2.0 * f64::MIN_POSITIVE;

/// The blossom step at `x` between the knots `tj < tk`: `(1 - s) a + s b` with
/// `s = (x - tj) / (tk - tj)`, and its error.
///
/// It is computed from the nearer end, `a + s (b - a)` or `b + r (a - b)` with
/// `r = (tk - x) / (tk - tj)` taken from the knots itself, so the small fraction carries its
/// own `3 eps` relative error and the result stays accurate where it is tiny beside a large
/// end (a tiny weight beside a clustered knot). The error is the inputs' errors mixed as the
/// values are (`r e_a + s e_b`, with `8 eps` to spare for the rounding of `r` and `s`) and
/// the rounding of the fraction, the difference, the product and the sum, under
/// `5 eps t |b - a| + eps |out|` for the fraction `t` used, taken as
/// `6 eps (t |b - a| + |out|)`; rounded up. `x` lies in `[tj, tk]`, so `r` and `s` are in
/// `[0, 1]`.
///
/// Those relative errors are of normal numbers (t2 1264T). Knots further apart than the
/// largest number are read halved, which leaves the fractions as they are. A fraction below
/// the least normal number, or gone to nought, for an `x` between the knots is within
/// [`SMALL_SHARE`] of its own value, and what that much of the step and of the inputs' errors
/// comes to is added: nothing beside like ends, and past a tiny weight beside a huge one, so
/// that such a cut certifies nothing.
pub fn lerp(a: &Hb, b: &Hb, x: f64, tj: f64, tk: f64) -> Hb {
    let shares = |x: f64, tj: f64, tk: f64| ((x - tj) / (tk - tj), (tk - x) / (tk - tj));
    let (s, r) = if (tk - tj).is_finite() {
        shares(x, tj, tk)
    } else {
        shares(0.5 * x, 0.5 * tj, 0.5 * tk)
    };
    let small = tj < x && x < tk && s.min(r) < f64::MIN_POSITIVE;
    let mut out = ([0.0; 4], [0.0; 4]);
    for k in 0..4 {
        let (va, vb) = (at(&a.0, k), at(&b.0, k));
        let (v, t) = if s <= r {
            (va + s * (vb - va), s)
        } else {
            (vb + r * (va - vb), r)
        };
        let mixed = r * at(&a.1, k) + s * at(&b.1, k);
        let mut e = mixed * (1.0 + 8.0 * f64::EPSILON)
            + 6.0 * f64::EPSILON * (t * (vb - va).abs() + v.abs());
        if small {
            e += SMALL_SHARE * ((vb - va).abs() + at(&a.1, k) + at(&b.1, k));
        }
        if let (Some(slot), Some(err)) = (out.0.get_mut(k), out.1.get_mut(k)) {
            *slot = v;
            *err = up(e);
        }
    }
    out
}

/// The midpoint `(a + b) / 2` and its error: the mean of the errors and one rounding of
/// the sum (the halving is exact), as `eps |m|`, rounded up.
pub fn mid(a: &Hb, b: &Hb) -> Hb {
    let mut out = ([0.0; 4], [0.0; 4]);
    for k in 0..4 {
        let m = 0.5 * (at(&a.0, k) + at(&b.0, k));
        let e = 0.5 * (at(&a.1, k) + at(&b.1, k)) + f64::EPSILON * m.abs();
        if let (Some(slot), Some(err)) = (out.0.get_mut(k), out.1.get_mut(k)) {
            *slot = m;
            *err = up(e);
        }
    }
    out
}

/// The Bezier points of each span of the B-spline of degree `p` on knots `t` with points
/// `c`: `(a, b, points)` for every span `[a, b]` of positive length, in order.
pub fn spans(t: &[f64], p: usize, c: &[Hb]) -> Vec<(f64, f64, Vec<Hb>)> {
    let mut out = Vec::new();
    // De Boor's levels, one buffer for every blossom.
    let mut d: Vec<Hb> = Vec::with_capacity(p + 1);
    for s in p..c.len() {
        let (a, b) = (knot(t, s), knot(t, s + 1));
        if a.partial_cmp(&b) != Some(Ordering::Less) {
            continue;
        }
        let Some(window) = c.get(s - p..=s) else {
            continue;
        };
        out.push((a, b, blossoms(t, p, window, s, (a, b), &mut d)));
    }
    out
}

/// The Bezier points over `[a, b]` of the span `s` (`t[s] <= a < b <= t[s + 1]`) of the
/// B-spline of degree `p` on knots `t`, its points `window` (`c[s - p..=s]`): the blossoms
/// `f(a^(p - k), b^k)`, by de Boor's levels, sharing those at `a`. Each step is [`lerp`]'s, its
/// fraction's rounding counted, so the points are those of the exact polynomial over the
/// exact `[a, b]`, each within its bound.
pub fn blossoms(
    t: &[f64],
    p: usize,
    window: &[Hb],
    s: usize,
    (a, b): (f64, f64),
    d: &mut Vec<Hb>,
) -> Vec<Hb> {
    // Level r combines adjacent entries from left to right, writing over the left one.
    // Its live row starts at knot index s - p + r instead of keeping the dead prefix.
    let level = |row: &mut [Hb], r: usize, x: f64| {
        for i in 0..=p - r {
            let j = s - p + r + i;
            let (tj, tk) = (knot(t, j), knot(t, j + p + 1 - r));
            // At a knot keep the point itself, including its error.
            if x == tj || tk <= tj {
                continue;
            }
            let Some(&right) = row.get(i + 1) else {
                continue;
            };
            if let Some(left) = row.get_mut(i) {
                *left = if x == tk {
                    right
                } else {
                    lerp(left, &right, x, tj, tk)
                };
            }
        }
    };
    // After r levels at a, finish point p - r with the remaining levels at b in d.
    // One more level at a frees its slot and serves every point still to its left.
    let mut out = window.to_vec();
    let mut live = out.as_mut_slice();
    for r in 0..p {
        d.clear();
        d.extend_from_slice(live);
        for k in r + 1..=p {
            level(d, k, b);
        }
        level(live, r + 1, a);
        let Some((slot, rest)) = live.split_last_mut() else {
            break;
        };
        *slot = d.first().copied().unwrap_or(([f64::NAN; 4], [f64::NAN; 4]));
        live = rest;
    }
    out
}

/// A net of degrees `(du, dv)` halved in `u` (`along_u`) or in `v`.
pub fn halved(net: &[Hb], degrees: (usize, usize), along_u: bool) -> (Vec<Hb>, Vec<Hb>) {
    halved_by(net, degrees, along_u, mid)
}

/// A net split in `u` (`along_u`) or in `v`, `step` making each level's points.
pub fn halved_by(
    net: &[Hb],
    degrees: (usize, usize),
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb,
) -> (Vec<Hb>, Vec<Hb>) {
    if degrees == (3, 3)
        && let Ok(net) = <&[Hb; 16]>::try_from(net)
    {
        return halved_bicubic(net, along_u, step);
    }
    split_net(net, degrees, along_u, step)
}

/// [`halved_by`] of a bicubic net: each line's de Casteljau levels written out, the same
/// points as [`split_net`] makes, so the same parts bit for bit
/// (row SD157: the patches a NURBS inversion halves are bicubic, and the general levels'
/// buffer and lookups were most of a halving's work).
fn halved_bicubic(
    net: &[Hb; 16],
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb,
) -> (Vec<Hb>, Vec<Hb>) {
    let (mut lower, mut upper) = (*net, *net);
    let put = |part: &mut [Hb; 16], k: usize, x: Hb| {
        if let Some(slot) = part.get_mut(k) {
            *slot = x;
        }
    };
    for line in 0..4 {
        let idx = |t: usize| if along_u { t * 4 + line } else { line * 4 + t };
        let p = |t: usize| {
            net.get(idx(t))
                .copied()
                .unwrap_or(([f64::NAN; 4], [f64::NAN; 4]))
        };
        let (p0, p1, p2, p3) = (p(0), p(1), p(2), p(3));
        let (a, b, c) = (step(&p0, &p1), step(&p1, &p2), step(&p2, &p3));
        let (d, e) = (step(&a, &b), step(&b, &c));
        let f = step(&d, &e);
        for (k, x) in [(0, p0), (1, a), (2, d), (3, f)] {
            put(&mut lower, idx(k), x);
        }
        for (k, x) in [(3, p3), (2, c), (1, e), (0, f)] {
            put(&mut upper, idx(k), x);
        }
    }
    (lower.to_vec(), upper.to_vec())
}

/// A net of degrees `(du, dv)` over `lo..hi` in `u` (`along_u`) or in `v`, split there at the
/// parameter `t` between them: each part's net is the surface over the exact `lo..t` and
/// `t..hi`, its error included. The step takes its fraction from the parameters ([`lerp`]),
/// so the fraction's rounding is charged; a fraction rounded before it is not, where the
/// step is taken from the far end (row PF8274).
pub fn split_at(
    net: &[Hb],
    degrees: (usize, usize),
    along_u: bool,
    t: f64,
    (lo, hi): (f64, f64),
) -> (Vec<Hb>, Vec<Hb>) {
    split_net(net, degrees, along_u, |a, b| lerp(a, b, t, lo, hi))
}

/// A net of degrees `(du, dv)` split in `u` (`along_u`) or in `v`, each line by de
/// Casteljau's levels, each level's points made by `step` from the level before. The levels
/// are made in place in one buffer for every line (row SD157: a vector per level and per
/// line was a tenth of a NURBS inversion's work); the parts are the first and the last point
/// of each level, the same points as a level made whole.
fn split_net(
    net: &[Hb],
    (du, dv): (usize, usize),
    along_u: bool,
    step: impl Fn(&Hb, &Hb) -> Hb,
) -> (Vec<Hb>, Vec<Hb>) {
    let (mut lower, mut upper) = (net.to_vec(), net.to_vec());
    let (lines, len) = if along_u {
        (dv + 1, du + 1)
    } else {
        (du + 1, dv + 1)
    };
    let mut level: Vec<Hb> = Vec::with_capacity(len);
    for line in 0..lines {
        let idx = |t: usize| {
            if along_u {
                t * (dv + 1) + line
            } else {
                line * (dv + 1) + t
            }
        };
        level.clear();
        level.extend((0..len).filter_map(|t| net.get(idx(t)).copied()));
        let n = level.len();
        for r in 0..n {
            if r > 0 {
                for j in 0..n - r {
                    if let (Some(a), Some(b)) = (level.get(j), level.get(j + 1)) {
                        let m = step(a, b);
                        if let Some(slot) = level.get_mut(j) {
                            *slot = m;
                        }
                    }
                }
            }
            // Level `r` holds `n - r` points: its first is the lower part's point `r`, its
            // last the upper part's point `n - 1 - r`.
            let last = n - 1 - r;
            if let (Some(&x), Some(l)) = (level.first(), lower.get_mut(idx(r))) {
                *l = x;
            }
            if let (Some(&y), Some(u)) = (level.get(last), upper.get_mut(idx(last))) {
                *u = y;
            }
        }
    }
    (lower, upper)
}

/// Compare every homogeneous coordinate and its rounding bound with a fresh de Boor
/// triangle per point, including the shifted knot index of a derivative patch.
#[test]
#[allow(clippy::indexing_slicing)]
fn shared_levels_match_separate_blossoms() {
    for degree in [0_u16, 1, 2, 3, 4, 11, 12] {
        let p = usize::from(degree);
        let window: Vec<Hb> = (0..=degree)
            .map(|i| {
                let x = f64::from(i) - 3.5;
                (
                    [x, x * x, -0.0, 1.0 / (x.abs() + 1.0)],
                    [x.abs() * f64::EPSILON; 4],
                )
            })
            .collect();
        let mut d = Vec::new();
        for s in [p, p + 1] {
            for step in [0.0, 0.25] {
                let offsets = (0..=degree + 1).take(s + 1).map(|i| step * f64::from(i));
                let mut t: Vec<_> = offsets.clone().rev().map(|x| -2.0 - x).collect();
                t.extend(offsets.map(|x| 4.0 + x));
                for (a, b) in [(-2.0, 4.0), (-2.0, 0.1), (0.2, 4.0), (-0.3, 0.7)] {
                    let got = blossoms(&t, p, &window, s, (a, b), &mut d);
                    assert_eq!(got.len(), p + 1);
                    for (k, (point, error)) in got.iter().enumerate() {
                        let mut row = window.clone();
                        for r in 1..=p {
                            let x = if r <= p - k { a } else { b };
                            for j in (s - p + r..=s).rev() {
                                let i = j - (s - p);
                                let (lo, hi) = (t[j], t[j + p + 1 - r]);
                                row[i] = if x == lo || hi <= lo {
                                    row[i - 1]
                                } else if x == hi {
                                    row[i]
                                } else {
                                    lerp(&row[i - 1], &row[i], x, lo, hi)
                                };
                            }
                        }
                        assert_eq!(point.map(f64::to_bits), row[p].0.map(f64::to_bits));
                        assert_eq!(error.map(f64::to_bits), row[p].1.map(f64::to_bits));
                    }
                }
            }
        }
    }
}
