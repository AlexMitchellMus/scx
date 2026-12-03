// Written for solidcorex. Apache-2.0.
//! Properties of the inch families (and the hose coupling threads) over the whole range their functions accept, beyond the rows of the database:
//! every limits result is a sound thread (ordered limits, an external thread that fits the internal one, no jump
//! for a tiny step in the diameter), the tolerance grows with the diameter and the pitch, and the pairs the review
//! found refused stay refused. The grids are those of the pin's tests, thinned: the exact comparison with every
//! database row (`limits_file_every_row` of each family) already holds the rows to the handbook, so these tests
//! look only at what the rows do not reach.

use scx_num::fmath;

use std::collections::BTreeSet;

use crate::hose;
use crate::pipe;
use crate::sti;
use crate::types::{Inches, Limits, Side};
use crate::unified;
use crate::unj;

/// Collects the violations of a property and fails with the first ones.
#[derive(Default)]
struct Report {
    bad: Vec<String>,
    checked: usize,
}

impl Report {
    fn check(&mut self, ok: bool, what: impl FnOnce() -> String) {
        self.checked += 1;
        if !ok {
            self.bad.push(what());
        }
    }

    fn finish(self, name: &str) {
        assert!(
            self.bad.is_empty(),
            "{name}: {} of {} checks fail; first:\n{}",
            self.bad.len(),
            self.checked,
            self.bad
                .iter()
                .take(25)
                .cloned()
                .collect::<Vec<_>>()
                .join("\n")
        );
        assert!(self.checked > 0, "{name}: nothing was checked");
    }
}

fn inch(x: f64) -> Inches {
    Inches::new(x)
}

/// The properties of one set of limits on its own: it is a thread by the crate's one rule
/// ([`Limits::checked_as_thread`]), every limit is finite and positive, a largest diameter is not below its
/// smallest, and the major diameter is above the pitch diameter, which is above the minor diameter, compared end
/// to end (only the ends both given).
fn limits_sound(r: &mut Report, ctx: &str, l: &Limits<Inches>) {
    r.check(l.checked_as_thread().is_ok(), || {
        format!("{ctx}: {l:?} is not a thread by Limits::checked_as_thread")
    });
    for (name, v) in l.named() {
        if let Some(x) = v.map(Inches::inches) {
            r.check(x.is_finite() && x > 0.0, || {
                format!("{ctx}: {name} = {x} is not a positive finite diameter")
            });
        }
    }
    for (name, max, min) in [
        ("major", l.major_max, l.major_min),
        ("pitch", l.pitch_max, l.pitch_min),
        ("minor", l.minor_max, l.minor_min),
    ] {
        if let (Some(a), Some(b)) = (max, min) {
            r.check(a >= b, || format!("{ctx}: {name} max {a:?} < min {b:?}"));
        }
    }
    for (upper, lower, what) in [
        (l.major_max, l.pitch_max, "major above pitch (largest)"),
        (l.major_min, l.pitch_min, "major above pitch (smallest)"),
        (l.pitch_max, l.minor_max, "pitch above minor (largest)"),
        (l.pitch_min, l.minor_min, "pitch above minor (smallest)"),
    ] {
        if let (Some(u), Some(w)) = (upper, lower) {
            r.check(u > w, || format!("{ctx}: {what}: {u:?} <= {w:?}"));
        }
    }
}

/// The fit of an external thread with an internal one: the screw's largest major, pitch and minor diameters do
/// not exceed the nut's smallest (where both are given).
fn fits(r: &mut Report, ctx: &str, ext: &Limits<Inches>, int: &Limits<Inches>) {
    for (name, e, i) in [
        ("major", ext.major_max, int.major_min),
        ("pitch", ext.pitch_max, int.pitch_min),
        ("minor", ext.minor_max, int.minor_min),
    ] {
        if let (Some(e), Some(i)) = (e, i) {
            r.check(e <= i, || {
                format!("{ctx}: external {name} max {e:?} > internal {name} min {i:?}")
            });
        }
    }
}

/// How far a limit may move for a tiny step in the diameter: the pitch.
fn no_jump(r: &mut Report, ctx: &str, a: &Limits<Inches>, b: &Limits<Inches>, pitch: f64) {
    for ((name, x), (_, y)) in a.named().into_iter().zip(b.named()) {
        match (x, y) {
            (Some(x), Some(y)) => r.check((x.inches() - y.inches()).abs() <= pitch, || {
                format!("{ctx}: {name} jumps {x:?} -> {y:?} (pitch {pitch})")
            }),
            (None, None) => {}
            _ => r.check(false, || {
                format!("{ctx}: {name} is given on one side of the step only")
            }),
        }
    }
}

/// A grid from `lo` to `hi`, `n` points spaced evenly on a log scale, plus each bound and just inside it.
fn log_grid(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    let mut out: Vec<f64> = (0..=n)
        .map(|i| lo * fmath::powf(hi / lo, i as f64 / n as f64))
        .collect();
    out.push(lo * (1.0 + 1e-9));
    out.push(hi * (1.0 - 1e-12));
    out.push(hi);
    out.retain(|&x| x > 0.0 && x <= hi && x >= lo);
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

fn unified_limits(
    d: f64,
    n: f64,
    s: unified::Series,
    c: unified::Class,
) -> crate::Result<unified::ClassLimits> {
    unified::limits(inch(d), n, s, c, unified::Options::default())
}

/// Every series of the unified family is sorted and no designation stands twice.
#[test]
fn unified_series_sorted_and_designations_unique() {
    let mut r = Report::default();
    let mut seen = BTreeSet::new();
    for s in unified::Series::ALL {
        let threads = s.threads();
        for w in threads.windows(2) {
            let key = |t: &unified::Thread| (t.size(), t.tpi_exact());
            r.check(key(&w[0]) < key(&w[1]), || {
                format!("{}: not sorted and unique at {}", s.name(), w[1])
            });
        }
        for t in threads {
            r.check(seen.insert(t.designation()), || format!("{t} twice"));
        }
    }
    r.finish("unified series");
}

/// Growth along a series: at one pitch the class 2A tolerance does not shrink as the diameter grows, and at one
/// diameter it does not shrink as the pitch coarsens (checked with the series fixed, since a series fixes the
/// length of engagement).
#[test]
fn unified_tolerance_grows_with_diameter_and_pitch() {
    let mut r = Report::default();
    for series in [unified::Series::Unc, unified::Series::Uns] {
        for n in [40.0, 13.0, 4.0] {
            let mut last: Option<(f64, f64)> = None;
            for d in log_grid(0.06, 40.0, 60) {
                let Ok(l) = unified_limits(d, n, series, unified::Class::A2) else {
                    continue;
                };
                let t = l.pitch_tolerance.inches();
                if let Some((d0, t0)) = last {
                    r.check(t >= t0, || {
                        format!("{series:?} {n} tpi: tolerance {t0} at {d0} > {t} at {d}")
                    });
                }
                last = Some((d, t));
            }
        }
        for d in [0.25, 2.0, 20.0] {
            let mut last: Option<(f64, f64)> = None;
            for n in log_grid(1.0, 200.0, 40).into_iter().rev() {
                let Ok(l) = unified_limits(d, n, series, unified::Class::A2) else {
                    continue;
                };
                let t = l.pitch_tolerance.inches();
                if let Some((n0, t0)) = last {
                    r.check(t >= t0, || {
                        format!("{series:?} d {d}: tolerance {t0} at {n0} tpi > {t} at {n} tpi")
                    });
                }
                last = Some((n, t));
            }
        }
    }
    r.finish("unified growth");
}

/// The whole accepted range: above 0 up to 1000 in and above 0 up to 1000 threads per inch (the handbook's tables
/// stop at 80). Every limits result is sound, and some points are refused.
#[test]
fn unified_beyond_the_tables() {
    let mut r = Report::default();
    let tpis = [0.5, 4.5, 8.0, 13.0, 20.0, 32.0, 80.0, 370.0];
    let (mut points, mut refused) = (0, 0);
    for series in [unified::Series::Unc, unified::Series::Uns] {
        for &n in &tpis {
            let p = 1.0 / n;
            for d in log_grid(1e-3, unified::MAX_DIAMETER_IN, 14) {
                for c in unified::Class::ALL {
                    let Ok(l) = unified_limits(d, n, series, c) else {
                        refused += 1;
                        continue;
                    };
                    points += 1;
                    let ctx = format!("unified::limits({d}, {n}, {series:?}, {c})");
                    limits_sound(&mut r, &ctx, &l.limits);
                    r.check(l.pitch_tolerance > inch(0.0), || {
                        format!("{ctx}: tolerance {:?}", l.pitch_tolerance)
                    });
                    if let Some(a) = l.allowance {
                        r.check(a >= inch(0.0), || format!("{ctx}: allowance {a:?}"));
                    }
                    if let Ok(l2) = unified_limits(d * (1.0 + 1e-9), n, series, c) {
                        no_jump(&mut r, &ctx, &l.limits, &l2.limits, p);
                    }
                    if c.side() == Side::External
                        && let Ok(li) = unified_limits(d, n, series, unified::Class::B3)
                    {
                        fits(&mut r, &ctx, &l.limits, &li.limits);
                    }
                }
            }
        }
    }
    assert!(
        points > 0 && refused > 0,
        "{points} points, {refused} refused"
    );
    r.finish("unified beyond the tables");
}

/// The tapped hole's limits are sound over the accepted range, and class 2B's minor tolerance
/// 0.25 p - 0.4 p^2, which would not be above zero from about 1.6 threads per inch, is refused.
#[test]
fn sti_beyond_the_tables() {
    let mut r = Report::default();
    let (mut points, mut refused) = (0, 0);
    for n in [0.5, 1.5, 4.0, 7.0, 13.0, 32.0, 80.0, 1000.0] {
        for d in log_grid(0.001, sti::MAX_DIAMETER_IN, 20) {
            for c in sti::Class::ALL {
                let Ok(l) = sti::limits(inch(d), n, c, sti::Options::default()) else {
                    refused += 1;
                    continue;
                };
                points += 1;
                let ctx = format!("sti::limits({d}, {n}, {c})");
                limits_sound(&mut r, &ctx, &l.limits);
                r.check(
                    l.screw_pitch_tolerance > l.amount_off && l.minor_tolerance > inch(0.0),
                    || format!("{ctx}: tolerances {l:?}"),
                );
                if let Ok(l2) = sti::limits(inch(d * (1.0 + 1e-9)), n, c, sti::Options::default()) {
                    no_jump(&mut r, &ctx, &l.limits, &l2.limits, 1.0 / n);
                }
            }
        }
    }
    assert!(
        points > 0 && refused > 0,
        "{points} points, {refused} refused"
    );
    r.finish("sti beyond the tables");
}

/// UNJ limits are sound over the accepted range: the pitch zone is the class tolerance (to the printed digits),
/// the root radius is between its bounds, and the external thread fits the internal one.
#[test]
fn unj_beyond_the_tables() {
    let mut r = Report::default();
    let (mut points, mut refused) = (0, 0);
    for series in [unified::Series::Unc, unified::Series::Uns] {
        for n in [1.0, 4.0, 8.0, 13.0, 32.0, 80.0, 370.0] {
            for d in log_grid(0.001, unj::MAX_DIAMETER_IN, 20) {
                let o = unj::Options::default();
                let (Ok(a), Ok(b)) = (
                    unj::limits(inch(d), n, series, unj::Class::A3, o),
                    unj::limits(inch(d), n, series, unj::Class::B3, o),
                ) else {
                    refused += 1;
                    continue;
                };
                points += 2;
                let ctx = format!("unj::limits({d}, {n}, {series:?})");
                for l in [&a, &b] {
                    limits_sound(&mut r, &ctx, &l.limits);
                    r.check(l.pitch_tolerance > inch(0.0), || {
                        format!("{ctx}: tolerance")
                    });
                    if let (Some(hi), Some(lo)) = (l.limits.pitch_max, l.limits.pitch_min) {
                        let w = hi.inches() - lo.inches();
                        r.check((w - l.pitch_tolerance.inches()).abs() < 1.5e-4, || {
                            format!("{ctx}: pitch zone {w} vs {:?}", l.pitch_tolerance)
                        });
                    }
                    if let (Some(x), Some(y)) = (l.root_radius_min, l.root_radius_max) {
                        r.check(inch(0.0) < x && x <= y, || {
                            format!("{ctx}: root radius {x:?} {y:?}")
                        });
                    }
                }
                fits(&mut r, &ctx, &a.limits, &b.limits);
                if let Ok(a2) = unj::limits(inch(d * (1.0 + 1e-9)), n, series, unj::Class::A3, o) {
                    no_jump(&mut r, &ctx, &a.limits, &a2.limits, 1.0 / n);
                }
            }
        }
    }
    assert!(
        points > 0 && refused > 0,
        "{points} points, {refused} refused"
    );
    r.finish("unj beyond the tables");
}

// ---------------------------------------------------------------------------------------------------------------
// Hose coupling threads
// ---------------------------------------------------------------------------------------------------------------

fn hose_checks(r: &mut Report, ctx: &str, l: &hose::ClassLimits) {
    limits_sound(r, ctx, &l.limits);
    let (tolerance, allowance) = (l.pitch_tolerance.inches(), l.allowance.inches());
    r.check(tolerance > 0.0 && allowance >= 0.0, || {
        format!("{ctx}: tolerance {tolerance} allowance {allowance}")
    });
    if let (Some(hi), Some(lo)) = (l.limits.pitch_max, l.limits.pitch_min) {
        let w = hi.inches() - lo.inches();
        r.check((w - tolerance).abs() < 1e-9, || {
            format!("{ctx}: pitch zone {w} vs {tolerance}")
        });
    }
    // Every limit is given on both members (module doc, "Limits").
    r.check(l.limits.named().iter().all(|(_, v)| v.is_some()), || {
        format!("{ctx}: a limit is missing")
    });
}

fn hose_pair(r: &mut Report, ctx: &str, n: &hose::ClassLimits, c: &hose::ClassLimits) {
    // Fit: the coupling's smallest sizes are the nipple's largest plus the allowance (section X par. 4 (a)).
    fits(r, ctx, &n.limits, &c.limits);
    for (name, e, i) in [
        ("major", n.limits.major_max, c.limits.major_min),
        ("pitch", n.limits.pitch_max, c.limits.pitch_min),
        ("minor", n.limits.minor_max, c.limits.minor_min),
    ] {
        if let (Some(e), Some(i)) = (e, i) {
            let (e, i) = (e.inches(), i.inches());
            r.check((i - e - n.allowance.inches()).abs() < 1e-9, || {
                format!(
                    "{ctx}: {name}: coupling min {i} - nipple max {e} is not the allowance {:?}",
                    n.allowance
                )
            });
        }
    }
}

#[test]
fn hose_every_thread_and_class() {
    let mut r = Report::default();
    let mut seen = BTreeSet::new();
    for t in hose::all_threads() {
        let ctx = t.designation();
        r.check(seen.insert(ctx.clone()), || format!("{ctx} twice"));
        r.check(hose::Thread::from_designation(&ctx) == Ok(t), || {
            format!("{ctx}: from_designation")
        });
        r.check(hose::find(t.hose_size().inches(), t.tpi()) == Ok(t), || {
            format!("{ctx}: find")
        });
        let b = t.basic().unwrap();
        r.check(
            b.major > b.pitch_diameter && b.pitch_diameter > b.minor,
            || format!("{ctx}: basic {b:?}"),
        );
        // The form constant: the basic height is 0.649519 p (section X, 2.3).
        r.check(
            (b.height.inches() - 0.649519 * b.pitch.inches()).abs() < 1e-12,
            || format!("{ctx}: height"),
        );
        let got: Vec<hose::ClassLimits> = t
            .classes()
            .into_iter()
            .map(|c| t.limits(c).unwrap())
            .collect();
        for l in &got {
            hose_checks(&mut r, &format!("{ctx} {}", l.class), l);
        }
        if let [n, c] = got.as_slice() {
            hose_pair(&mut r, &ctx, n, c);
        }
    }
    r.finish("hose");
}

#[test]
fn hose_beyond_the_tables() {
    let mut r = Report::default();
    let mut refused = 0;
    // The whole accepted range: a largest nipple major diameter above 0 up to 100 in, each pitch table X.6 has, an
    // allowance from 0 up to 1 in.
    for &n in &[4.0, 6.0, 7.5, 8.0, 9.0, 11.5, 14.0] {
        for &a in &[0.0, 0.01, 0.03, 0.08, 0.5, 1.0] {
            for d in log_grid(0.001, 100.0, 120) {
                let (Ok(ni), Ok(co)) = (
                    hose::limits(inch(d), n, inch(a), hose::Class::Nipple),
                    hose::limits(inch(d), n, inch(a), hose::Class::Coupling),
                ) else {
                    refused += 1;
                    continue;
                };
                let ctx = format!("hose::limits({d}, {n}, {a})");
                hose_checks(&mut r, &ctx, &ni);
                hose_checks(&mut r, &ctx, &co);
                hose_pair(&mut r, &ctx, &ni, &co);
                if let Ok(n2) =
                    hose::limits(inch(d * (1.0 + 1e-9)), n, inch(a), hose::Class::Nipple)
                {
                    no_jump(&mut r, &ctx, &ni.limits, &n2.limits, 1.0 / n);
                }
            }
        }
    }
    // NPSH on every NPT size with allowances over the accepted range (the handbook gives none over 2 in).
    for size in pipe::Series::Npt.sizes() {
        for &a in &[0.0, 0.01, 0.1, 1.0] {
            for class in hose::Class::ALL {
                if hose::npsh_limits(size, inch(a), class).is_err() {
                    refused += 1;
                }
            }
            let (Ok(ni), Ok(co)) = (
                hose::npsh_limits(size, inch(a), hose::Class::Nipple),
                hose::npsh_limits(size, inch(a), hose::Class::Coupling),
            ) else {
                continue;
            };
            let ctx = format!("hose::npsh_limits({}, {a})", size.inches().inches());
            hose_checks(&mut r, &ctx, &ni);
            hose_checks(&mut r, &ctx, &co);
            hose_pair(&mut r, &ctx, &ni, &co);
        }
    }
    assert!(refused > 0);
    r.finish("hose beyond the tables");
}
