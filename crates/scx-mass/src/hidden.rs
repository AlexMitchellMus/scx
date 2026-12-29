// Written for solidcorex. Apache-2.0.
//! Where a trim passes a break line between two samples of it, and neither shows it.
//!
//! The integrals over a face are cut where its trims cross the knot lines of its net. The
//! crossings are found from sign changes between samples, so a trim that runs over a line and
//! back between two of them hides both, and the outer rule can miss the bump too: its samples
//! then agree with each other, and the error it states is that of a face without the bump. No
//! finer sampling ends that. Here a stretch of a trim is left alone only once its enclosure says
//! that it hides nothing: no line lies inside its range, or it goes one way, so that its ends show
//! every line it crosses. Any other stretch is halved, until the area it can hide is too small to
//! matter; that area is told, for the stated error.

use scx_num::interval::Ivl;

/// The range of each coordinate of a trim over a stretch, and of its derivative there.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Over {
    pub(crate) at: [Ivl; 2],
    pub(crate) slope: [Ivl; 2],
}

/// A parameter of a trim and its `[u, v]` there.
pub(crate) type At = (f64, [f64; 2]);

/// What a trim may pass a line by and still be left.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Least {
    /// How far, along each coordinate: what the coordinate rounds.
    pub(crate) far: [f64; 2],
    /// The area between a whole trim and the lines it passes unseen, in `u v`.
    pub(crate) area: f64,
}

/// Where a trim passes its lines unseen.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Hidden {
    /// The places that show it, in order.
    pub(crate) at: Vec<At>,
    /// What is left: no more than this area lies between the trim and a line it passes with
    /// no sample to show it.
    pub(crate) left: f64,
}

fn wide(x: Ivl) -> f64 {
    x.hi - x.lo
}

/// How far a stretch in the range `at` may run past one of the ascending `lines` and still be on
/// both sides of it: the most any line lies inside the range.
fn depth(lines: &[f64], at: Ivl) -> f64 {
    let mid = 0.5 * (at.lo + at.hi);
    let i = lines.partition_point(|&l| l < mid);
    lines
        .get(i.saturating_sub(1)..(i + 1).min(lines.len()))
        .unwrap_or_default()
        .iter()
        .map(|&l| (l - at.lo).min(at.hi - l))
        .fold(0.0, f64::max)
}

/// The area that may lie between the stretch `o` and a line of either kind it passes and comes back
/// over: none along a coordinate that goes one way there, or that passes no line by more than `far`.
fn unseen(o: &Over, lines: [&[f64]; 2], far: [f64; 2]) -> f64 {
    let [u, v] = o.at;
    let of = |at: Ivl, slope: Ivl, lines: &[f64], far: f64, across: Ivl| {
        if slope.lo >= 0.0 || slope.hi <= 0.0 {
            return 0.0;
        }
        let deep = depth(lines, at);
        if deep <= far {
            0.0
        } else {
            deep * wide(across)
        }
    };
    of(u, o.slope[0], lines[0], far[0], v) + of(v, o.slope[1], lines[1], far[1], u)
}

/// The parameters between the `samples` of a trim (in order) that show, with them, where it passes
/// the `lines` (across `u` and across `v`, ascending); none where the samples show it all.
///
/// `over` encloses a stretch. What is passed by less than `least` is left, and so is a stretch no
/// wider than the enclosure of one point, both with the area they may hide; a stretch whose
/// enclosure is not finite is halved down to the pairs of samples and no further, and says nothing.
///
/// # Errors
///
/// `pay`'s, asked before each enclosure with the samples it runs over.
pub(crate) fn hidden<E>(
    samples: &[At],
    lines: [&[f64]; 2],
    least: Least,
    mut over: impl FnMut(f64, f64) -> Over,
    mut point: impl FnMut(f64) -> [f64; 2],
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Hidden, E> {
    let mut out = Hidden::default();
    let (Some(first), Some(last)) = (samples.first(), samples.last()) else {
        return Ok(out);
    };
    if lines.iter().all(|l| l.is_empty()) {
        return Ok(out);
    }
    let share = least.area / (last.0 - first.0);
    let mut todo = vec![(0, samples.len() - 1)];
    // Of one pair of samples: the stretches left and the parameters it was halved at.
    let (mut left, mut cuts): (Vec<(f64, f64)>, Vec<At>) = (Vec::new(), Vec::new());
    while let Some((i, j)) = todo.pop() {
        let (Some(&a), Some(&b)) = (samples.get(i), samples.get(j)) else {
            continue;
        };
        if a.0.partial_cmp(&b.0) != Some(core::cmp::Ordering::Less) {
            continue;
        }
        let one = j - i == 1;
        left.push((a.0, b.0));
        while let Some((s, t)) = left.pop() {
            pay(j - i)?;
            let o = over(s, t);
            let finite = o.at.iter().all(|x| x.is_finite());
            if finite {
                let area = unseen(&o, lines, least.far);
                if area <= share * (t - s) {
                    out.left += area;
                    continue;
                }
            }
            if !one {
                let m = i + (j - i) / 2;
                todo.extend([(m, j), (i, m)]);
                continue;
            }
            let m = 0.5 * (s + t);
            if !finite {
                continue;
            }
            if !(s < m && m < t) || all_rounding(&o, m, &mut over) {
                out.left += unseen(&o, lines, least.far);
                continue;
            }
            cuts.push((m, point(m)));
            left.extend([(m, t), (s, m)]);
        }
        if one && !cuts.is_empty() {
            cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
            let more = |d: usize, lines: &[f64]| more_changes(a, &cuts, b, d, lines);
            if more(0, lines[0]) || more(1, lines[1]) {
                out.at.append(&mut cuts);
            }
            cuts.clear();
        }
    }
    Ok(out)
}

/// Whether the range of the stretch `o` about `m` is no more than what its enclosure rounds: as
/// wide, to four times, as that of one point.
fn all_rounding(o: &Over, m: f64, over: &mut impl FnMut(f64, f64) -> Over) -> bool {
    // perf: asked only of a range that could be: narrower than a 2^30th of its place
    let narrow = |x: &Ivl| wide(*x) * (1_u64 << 30) as f64 <= x.lo.abs().max(x.hi.abs());
    if !o.at.iter().any(narrow) {
        return false;
    }
    let point = over(m, m.next_up());
    let rounds = |(x, p): (&Ivl, &Ivl)| wide(*x) <= 4.0 * wide(*p);
    o.at.iter().zip(&point.at).all(rounds)
}

/// Whether the coordinate `d` changes sides of one of the `lines` more often over `a`, `cuts` and
/// `b` than over `a` and `b` alone.
fn more_changes(a: At, cuts: &[At], b: At, d: usize, lines: &[f64]) -> bool {
    let of = |p: &At| p.1.get(d).copied().unwrap_or(f64::NAN);
    let all = || {
        core::iter::once(&a)
            .chain(cuts)
            .chain(core::iter::once(&b))
            .map(of)
    };
    let (lo, hi) = all().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
        (lo.min(x), hi.max(x))
    });
    let from = lines.partition_point(|&l| l <= lo);
    let to = lines.partition_point(|&l| l < hi).max(from);
    lines.get(from..to).unwrap_or_default().iter().any(|&l| {
        let mut side = 0.0;
        let mut changes = 0;
        for x in all().map(|x| x - l).filter(|x| *x != 0.0) {
            changes += usize::from(side * x < 0.0);
            side = x.signum();
        }
        changes > 1
    })
}

#[cfg(test)]
mod tests {
    use super::{Hidden, Least, Over, hidden};
    use scx_num::interval::Ivl;

    /// `way (1 - (t - top)^2)` along both coordinates, as [`hidden`] reads it, `samples` even steps
    /// over `[0, 1]`: what is found for a line at `line` across `u`, and the enclosures taken.
    fn found(line: f64, top: f64, way: f64, area: f64) -> (Hidden, usize) {
        let at = |t: f64| way * (1.0 - (t - top) * (t - top));
        let samples: Vec<_> = (0..=16)
            .map(|i| f64::from(i) / 16.0)
            .map(|t| (t, [at(t); 2]))
            .collect();
        let over = |a: f64, b: f64| {
            let t = Ivl::new(a, b) - Ivl::from(top);
            let most = a.max(top.min(b));
            let ends = Ivl::from(at(a)).hull(Ivl::from(at(b)));
            Over {
                at: [ends.hull(Ivl::from(at(most))); 2],
                slope: [t * Ivl::from(-2.0 * way); 2],
            }
        };
        let mut looks = 0;
        let pay = |_| {
            looks += 1;
            Ok::<_, ()>(())
        };
        let lines = [&[way * line][..], &[]];
        let far = [1e-15; 2];
        let out = hidden(
            &samples,
            lines,
            Least { far, area },
            over,
            |t| [at(t); 2],
            pay,
        );
        let out = out.unwrap();
        (out, looks)
    }

    /// PF12234: a parabola's top between two samples, midway or beside one, and on either side. A
    /// place past the line is given; none where it stays short of the line, passes it by a rounding
    /// or by less area than asked, which is then told. No enclosure but the first where no line is
    /// near.
    #[test]
    fn a_turn_past_a_line_between_two_samples_is_found() {
        for way in [1.0, -1.0] {
            for top in [0.53125, 0.51] {
                let (out, looks) = found(0.99999, top, way, 1e-12);
                assert!(
                    out.at.iter().any(|(_, [u, _])| u * way > 0.99999),
                    "{out:?}"
                );
                assert!(
                    out.at.is_sorted_by(|a, b| a.0 < b.0) && looks < 60,
                    "{looks}"
                );
                assert!(out.left <= 1e-12);
                // 1e-5 deep, over 1e-5 of the other coordinate: 6.7e-11 and what encloses it
                let (out, _) = found(0.99999, top, way, 1e-2);
                assert!(out.at.is_empty() && 6.7e-11 < out.left && out.left < 1e-2);
                assert!(found(1.0 - 1e-16, top, way, 0.0).0.at.is_empty());
                assert_eq!(found(1.00001, top, way, 0.0), (Hidden::default(), 1));
            }
        }
    }

    /// `pay` ends the search.
    #[test]
    fn an_unpaid_search_ends() {
        let samples = [(0.0, [0.0; 2]), (1.0, [0.0; 2])];
        let over = |_, _| Over {
            at: [Ivl::new(-1.0, 1.0); 2],
            slope: [Ivl::new(-1.0, 1.0); 2],
        };
        let mut left = 3;
        let pay = |_| {
            left -= 1;
            if left == 0 { Err(()) } else { Ok(()) }
        };
        let lines = [&[0.5][..], &[]];
        let least = Least {
            far: [0.0; 2],
            area: 0.0,
        };
        assert!(hidden(&samples, lines, least, over, |_| [0.0; 2], pay).is_err());
    }
}
