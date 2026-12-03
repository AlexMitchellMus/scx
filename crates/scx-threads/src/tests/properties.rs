// Written for solidcorex. Apache-2.0.
//! Properties of the inch families (and the hose coupling threads) over the whole range their functions accept, beyond the rows of the database:
//! every limits result is a sound thread (ordered limits, an external thread that fits the internal one, no jump
//! for a tiny step in the diameter), the tolerance grows with the diameter and the pitch, and the pairs the review
//! found refused stay refused. The grids are those of the pin's tests, thinned: the exact comparison with every
//! database row (`limits_file_every_row` of each family) already holds the rows to the handbook, so these tests
//! look only at what the rows do not reach.

use scx_num::fmath;
use scx_num::units::Length;

use std::collections::BTreeSet;

use crate::hose;
use crate::pipe;
use crate::sti;
use crate::tap_drills;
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

// ---------------------------------------------------------------------------------------------------------------
// Tap drills
// ---------------------------------------------------------------------------------------------------------------

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

#[test]
fn tap_drills_every_thread_and_class() {
    let mut r = Report::default();
    let mut drills = 0;
    for s in tap_drills::Series::ALL {
        for t in s.threads() {
            let ctx = format!("{} {}", s.name(), t.designation());
            let numbers = match t.of() {
                tap_drills::Of::Metric(m) => tap_drills::Numbers::Metric {
                    diameter: m.diameter(),
                    pitch: m.pitch(),
                },
                tap_drills::Of::Unified(u) => tap_drills::Numbers::Inch {
                    nominal: u.diameter(),
                    tpi: u.tpi(),
                },
                tap_drills::Of::Pipe(p) => tap_drills::Numbers::Inch {
                    nominal: p.size().inches(),
                    tpi: p.tpi(),
                },
            };
            r.check(tap_drills::find(s, numbers) == Ok(t), || {
                format!("{ctx}: find")
            });
            r.check(tap_drills::Thread::new(s, t.of()) == Some(t), || {
                format!("{ctx}: new")
            });
            let b = t.basic().unwrap();
            for c in t.classes() {
                let ds = t.drills(c).unwrap();
                r.check(!ds.is_empty(), || format!("{ctx} {c}: no drill"));
                for w in ds.windows(2) {
                    r.check(w[0].diameter.value() < w[1].diameter.value(), || {
                        format!("{ctx} {c}: drills not smallest first")
                    });
                }
                for d in &ds {
                    drills += 1;
                    let dia = d.diameter.value();
                    let cc = format!("{ctx} {c} drill {dia}");
                    // A tap drill is smaller than the thread's major diameter and leaves some thread.
                    r.check(dia > 0.0 && dia < b.major.value(), || {
                        format!("{cc}: not below the major {}", b.major.value())
                    });
                    if let Some(pc) = d.percent_of_thread {
                        r.check(pc > 0 && pc <= 100, || {
                            format!("{cc}: percent of thread {pc}")
                        });
                    }
                    if let Some(h) = d.probable {
                        r.check(h.oversize.inches() > 0.0 && h.hole.inches() > dia, || {
                            format!("{cc}: oversize {:?} hole {:?}", h.oversize, h.hole)
                        });
                        // The hole in millimetres and in inches agree within half a unit of the fourth place.
                        r.check(
                            (h.hole_mm.mm() - h.hole.inches() * 25.4).abs() <= 5e-5 + 1e-12,
                            || {
                                format!(
                                    "{cc}: hole {} mm vs {} in",
                                    h.hole_mm.mm(),
                                    h.hole.inches()
                                )
                            },
                        );
                    }
                    // Millimetres and inches of one value agree within half a unit of the fourth place.
                    let in_mm = match d.diameter {
                        tap_drills::Measured::Inches(i) => i.inches() * 25.4,
                        tap_drills::Measured::Millimetres(l) => l.mm(),
                    };
                    r.check((d.diameter_mm.mm() - in_mm).abs() <= 5e-5 + 1e-12, || {
                        format!("{cc}: {} mm vs {in_mm}", d.diameter_mm.mm())
                    });
                }
            }
        }
    }
    eprintln!("tap drills: {drills} drills, {} checks", r.checked);
    r.finish("tap drills");
}

#[test]
fn tap_drill_free_functions() {
    let mut r = Report::default();
    let mut points = 0;
    // iso_metric_drill: D - P', P' the pitch, rounded to 0.1 mm from 0.5 mm up (ISO 2306 clause 3): the drill
    // is below the diameter, within 0.05 mm of D - P, and moves with the diameter one for one.
    for ph in (20..=800).step_by(5) {
        let p = f64::from(ph) / 100.0;
        let mut last: Option<(f64, f64)> = None;
        for dh in (100..=60000).step_by(7) {
            let d = f64::from(dh) / 100.0;
            let Ok(x) = tap_drills::iso_metric_drill(mm(d), mm(p)) else {
                continue;
            };
            let x = x.mm();
            points += 1;
            let ctx = format!("iso_metric_drill({d}, {p})");
            r.check(x > 0.0 && x < d, || format!("{ctx} = {x}"));
            r.check((x - (d - p)).abs() <= 0.05 + 1e-9, || {
                format!("{ctx} = {x}, not within 0.05 of D - P")
            });
            if let Some((d0, x0)) = last {
                r.check(((x - x0) - (d - d0)).abs() < 1e-9, || {
                    format!("{ctx}: {x0} at {d0} -> {x}")
                });
            }
            last = Some((d, x));
        }
    }
    // percent_of_thread: (D - hole) / (1.299038 P), so it falls as the hole grows and is 100 at D - 1.299038 P.
    for &p in &[0.0125, 0.05, 0.1, 0.25, 1.0, 2.5] {
        for &major in &[0.1, 0.5, 2.0, 10.0, 100.0] {
            let full = major - tap_drills::FULL_THREAD * p;
            if full > 0.0 {
                let v = tap_drills::percent_of_thread(mm(major), mm(full), mm(p)).unwrap();
                r.check((v - 100.0).abs() < 1e-6, || {
                    format!("percent_of_thread({major}, {full}, {p}) = {v}")
                });
            }
            let mut last = f64::INFINITY;
            for i in 1..200 {
                let hole = major * f64::from(i) / 200.0;
                let Ok(v) = tap_drills::percent_of_thread(mm(major), mm(hole), mm(p)) else {
                    continue;
                };
                points += 1;
                r.check(
                    v.is_finite() && v > 0.0 && v <= 100.0 + 1e-9 && v < last,
                    || format!("percent_of_thread({major}, {hole}, {p}) = {v} after {last}"),
                );
                last = v;
            }
        }
    }
    // probable_oversize and probable_hole: a larger drill never has a smaller oversize (the handbook's table of
    // oversizes rises with the drill), and the hole is the drill plus the oversize.
    let mut last: Option<(f64, f64)> = None;
    for i in 1..=12000 {
        let drill = f64::from(i) / 10000.0;
        let o = tap_drills::probable_oversize(inch(drill)).unwrap();
        let h = tap_drills::probable_hole(inch(drill)).unwrap();
        points += 1;
        match (o, h) {
            (Some(o), Some(h)) => {
                let (o, h) = (o.inches(), h.inches());
                r.check(o > 0.0 && (h - (drill + o)).abs() <= 5e-5 + 1e-12, || {
                    format!("probable_hole({drill}) = {h}, oversize {o}")
                });
                if let Some((d0, o0)) = last {
                    r.check(o >= o0, || {
                        format!("probable_oversize: {o0} at {d0} > {o} at {drill}")
                    });
                }
                last = Some((drill, o));
            }
            // None above the table's last step and below the smallest drill of the handbook's tables (L2).
            (None, None) => r.check(drill > 1.0625 || drill < 0.0465, || {
                format!("probable_oversize({drill}) is None")
            }),
            _ => r.check(false, || {
                format!("probable_hole and probable_oversize disagree at {drill}")
            }),
        }
    }
    r.check(
        tap_drills::probable_oversize(inch(0.0465))
            .unwrap()
            .is_some(),
        || "probable_oversize(0.0465) is None".to_string(),
    );
    // The review's calls (L1, L2): a pitch below a hundredth is no pitch of 0, and absurd magnitudes are refused.
    for p in [1e-10, 5e-10] {
        let got = tap_drills::iso_metric_drill(mm(10.0), mm(p));
        r.check(got.is_err(), || {
            format!("iso_metric_drill(10, {p}) is {got:?}")
        });
    }
    for (major, hole, p) in [(10.0, 1e-9, 1.5), (10.0, 9.0, 1e-9), (1e-12, 5e-13, 1e-6)] {
        let got = tap_drills::percent_of_thread(mm(major), mm(hole), mm(p));
        r.check(got.is_err(), || {
            format!("percent_of_thread({major}, {hole}, {p}) is {got:?}")
        });
    }
    r.check(
        tap_drills::probable_oversize(inch(1e-9)) == Ok(None),
        || "probable_oversize(1e-9) is not None".to_string(),
    );
    eprintln!("tap drill free function points: {points}");
    r.finish("tap drill free functions");
}

/// Every ISO 2306 drill is the rule's drill for its thread, and every handbook drill's percentage is the
/// percentage of thread its diameter leaves (to a whole number, half up) unless the cell is kept as printed.
#[test]
fn tap_drills_follow_their_rules() {
    let mut r = Report::default();
    for s in tap_drills::Series::ALL {
        for t in s.threads() {
            let b = t.basic().unwrap();
            for c in t.classes() {
                for d in t.drills(c).unwrap() {
                    let ctx = format!(
                        "{} {} {c} drill {}",
                        s.name(),
                        t.designation(),
                        d.diameter.value()
                    );
                    if let tap_drills::Of::Metric(m) = t.of() {
                        let rule = tap_drills::iso_metric_drill(m.diameter(), m.pitch()).unwrap();
                        r.check(
                            d.diameter_mm == rule || !d.kept_as_printed.is_empty(),
                            || format!("{ctx}: rule gives {rule:?}"),
                        );
                    }
                    if let (Some(pc), tap_drills::Measured::Inches(drill)) =
                        (d.percent_of_thread, d.diameter)
                    {
                        let v = tap_drills::percent_of_thread(
                            Inches::new(b.major.value()),
                            drill,
                            Inches::new(b.pitch.value()),
                        )
                        .unwrap();
                        let kept = d
                            .kept_as_printed
                            .iter()
                            .any(|k| k.quantity() == tap_drills::Quantity::PercentOfThread);
                        r.check(kept || (v + 0.5).floor() as i64 == pc, || {
                            format!("{ctx}: percent {pc}, rule {v}")
                        });
                    }
                }
            }
        }
    }
    r.finish("tap drill rules");
}
