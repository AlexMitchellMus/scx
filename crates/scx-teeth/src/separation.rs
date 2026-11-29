// Derived from solidcore `solidcore/crates/solidcore/src/teeth/involute.rs` (`Wedge`,
// `Fillet::signed_height`, `value`, `value_and_slope`, `enclosure`, `separation`, `keeps`,
// `higher`) and `solidcore/crates/solidcore/src/teeth/bound.rs` (`half_width`, `taylor`,
// `taylor_from_end`) at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (involute.rs has none at the pin, so its first module-doc paragraph, then
// bound.rs's record, verbatim):
// Involute splines: the teeth of the shaft and the tooth spaces of its hub.
// Not upstream: SolidCraft's tooth outlines (see [`crate::teeth`]). No recursion.
// Changes: the test's function is evaluated through the fillet's one generic evaluator over
// `Ivl` (a point) and `Jet2` (the value and slope at a point; the second derivative over a
// stretch), where the pin hand-wrote `local` (the unturned vectors of `P`, `P'`, `P''`) and
// turned them with `bound.rs`'s own sine and cosine series; the turn is `fmath`'s over `Ivl`
// (79 §15). The stretch count `MAX_SEPARATION_PIECES` (4,096) is the caller's budget, one
// unit per evaluation of the fillet. `NotProved` carries no least lower end. A stretch is
// still halved until it cannot be, and the decisions and their order are the pin's.
//! The proof that each root fillet of an external tooth stays strictly inside the wedge
//! between the middle of its tooth and the middle of the next space.

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::trig::Trig;
use scx_nurbs::fit::CurveFn;

use crate::error::{Proof, TeethError, TeethRefusal, refused};
use crate::piece::Fillet;

/// Which side of the wedge a test keeps the upper root fillet on.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Wedge {
    /// Above the middle of the tooth: the test's function is the height `y` of the fillet's
    /// point. Else the two fillets of one tooth meet.
    AboveMiddle,
    /// Below the middle of the space: the test's function is `sin(pi/z) x - cos(pi/z) y`,
    /// minus the height of the point turned back by `pi/z`. Else the fillets of
    /// neighbouring teeth cross.
    BelowSpace,
}

/// A ring the test's function is formed in, with interval constants: [`Ivl`] and [`Jet2`].
trait Over: Trig {
    fn constant(c: Ivl) -> Self;
}

impl Over for Ivl {
    fn constant(c: Ivl) -> Self {
        c
    }
}

impl Over for Jet2 {
    fn constant(c: Ivl) -> Self {
        Jet2::lift_ivl(c)
    }
}

/// The two tests over one fillet, charging the budget one unit per evaluation of it.
struct Tests<'a> {
    fillet: &'a Fillet,
    /// `sin(pi/z)` and `cos(pi/z)`, enclosed.
    beta: (Ivl, Ivl),
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Tests<'_> {
    /// The test's function at `phi`, over the ring of `phi`.
    fn height<T: Over>(&mut self, wedge: Wedge, phi: T) -> Result<T, TeethError> {
        self.stop.check()?;
        self.budget.charge(1)?;
        let [x, y] = self.fillet.eval(phi);
        Ok(match wedge {
            Wedge::AboveMiddle => y,
            Wedge::BelowSpace => {
                let (s, c) = self.beta;
                T::constant(s) * x - T::constant(c) * y
            }
        })
    }

    /// The function at the point `phi`, enclosed.
    fn value(&mut self, wedge: Wedge, phi: f64) -> Result<Ivl, TeethError> {
        self.height(wedge, Ivl::from(phi))
    }

    /// The function and its slope at the point `phi`, enclosed.
    fn value_and_slope(&mut self, wedge: Wedge, phi: f64) -> Result<(Ivl, Ivl), TeethError> {
        let j = self.height(wedge, Jet2::variable(Ivl::from(phi)))?;
        Ok((j.f, j.d1))
    }

    /// An enclosure of the function over every angle of `[p0, p1]`: the second-order Taylor
    /// form about the middle, the second derivative enclosed over the whole stretch; where
    /// the stretch starts at the fillet's first end (`at_start`) or ends at its last
    /// (`at_end`), the form anchored there too, and the enclosure with the larger lower end
    /// is kept (each is sound).
    fn enclosure(
        &mut self,
        wedge: Wedge,
        p0: f64,
        p1: f64,
        at_start: bool,
        at_end: bool,
    ) -> Result<Ivl, TeethError> {
        let (m, r) = half_width(p0, p1);
        let (value, slope) = self.value_and_slope(wedge, m)?;
        let curvature = self.height(wedge, Jet2::variable(Ivl::new(p0, p1)))?.d2;
        let mut best = taylor(value, slope, curvature, r);
        let h = (p1 - p0).next_up();
        if at_start {
            let (value, slope) = self.value_and_slope(wedge, p0)?;
            best = higher(best, taylor_from_end(value, slope, curvature, h, true));
        }
        if at_end {
            let (value, slope) = self.value_and_slope(wedge, p1)?;
            best = higher(best, taylor_from_end(value, slope, curvature, h, false));
        }
        Ok(best)
    }

    /// One test over the fillet's whole stretch `[lo, hi]`.
    fn keeps(&mut self, wedge: Wedge, lo: f64, hi: f64) -> Result<(), TeethError> {
        let refusal = refused(match wedge {
            Wedge::AboveMiddle => TeethRefusal::CutThrough,
            Wedge::BelowSpace => TeethRefusal::FilletsCross,
        });
        let unproved = TeethError::NotProved(Proof::FilletSeparation);
        if lo == hi {
            let at = self.value(wedge, lo)?;
            return if at.lo > 0.0 {
                Ok(())
            } else if at.hi <= 0.0 {
                Err(refusal)
            } else {
                Err(unproved)
            };
        }
        let mut waiting = vec![(lo, hi)];
        while let Some((p0, p1)) = waiting.pop() {
            let enclosed = self.enclosure(wedge, p0, p1, p0 == lo, p1 == hi)?;
            if enclosed.lo > 0.0 {
                continue;
            }
            let (m, _) = half_width(p0, p1);
            for t in [p0, m, p1] {
                if self.value(wedge, t)?.hi <= 0.0 {
                    return Err(refusal);
                }
            }
            if m > p0 && m < p1 {
                waiting.push((m, p1));
                waiting.push((p0, m));
            } else {
                return Err(unproved);
            }
        }
        Ok(())
    }
}

/// Proves that every point of the upper root fillet over its whole stretch lies strictly
/// inside the wedge `0 < theta < pi/z` between the middle of its tooth and the middle of the
/// next space (`z` the count of teeth); refuses where a point is shown outside it.
///
/// First the whole stretch is kept above the middle of the tooth (else
/// [`TeethRefusal::CutThrough`]), then below the middle of the space (else
/// [`TeethRefusal::FilletsCross`]). For each, a stack of stretches starting with the whole:
/// a stretch whose enclosure has its lower end above 0 is proved; one whose function is
/// shown at most 0 at its start, middle or end refuses; another is halved. A stretch that
/// cannot be halved is [`TeethError::NotProved`] ([`Proof::FilletSeparation`]).
///
/// Counted: every operation is a rounded interval one on the fillet's doubles as its
/// definition, the turn's sine and cosine from `fmath` over [`Ivl`] (79 §15); pi is
/// `[PI, next_up(PI)]`; the half width is rounded up; the Taylor remainder comes from the
/// enclosure of the second derivative over the whole stretch.
pub(crate) fn separation(
    fillet: &Fillet,
    z: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TeethError> {
    let beta = Ivl::new(PI, PI.next_up()) / Ivl::from(z);
    let mut tests = Tests {
        fillet,
        beta: Trig::sin_cos(beta),
        budget,
        stop,
    };
    let d = fillet.domain();
    tests.keeps(Wedge::AboveMiddle, d.min(), d.max())?;
    tests.keeps(Wedge::BelowSpace, d.min(), d.max())
}

/// Of two enclosures of one value, the one with the larger lower end (a NaN lower end never
/// wins).
fn higher(a: Ivl, b: Ivl) -> Ivl {
    if b.lo > a.lo || (a.lo.is_nan() && !b.lo.is_nan()) {
        b
    } else {
        a
    }
}

/// The middle `m = 0.5 (lo + hi)` of a stretch and a half width `r >= max(m - lo, hi - m)`,
/// rounded up (`r = next_up(max(m - lo, hi - m))`), infinite where a difference is not a
/// number. Takes `lo <= hi`.
fn half_width(lo: f64, hi: f64) -> (f64, f64) {
    let m = 0.5 * (lo + hi);
    let below = m - lo;
    let above = hi - m;
    let r = if below.is_nan() || above.is_nan() {
        f64::INFINITY
    } else {
        below.max(above).next_up()
    };
    (m, r)
}

/// `q = r^2 / 2` rounded up.
fn half_square(r: f64) -> f64 {
    (Ivl::from(r) * Ivl::from(r) * Ivl::from(0.5)).hi
}

/// The second-order Taylor form over a stretch of half width `r` about its middle:
/// `value + slope [-r, r] + curvature [0, r^2/2]`.
fn taylor(value: Ivl, slope: Ivl, curvature: Ivl, r: f64) -> Ivl {
    value + slope * Ivl::new(-r, r) + curvature * Ivl::new(0.0, half_square(r))
}

/// The same form anchored at an end of a stretch of width at most `h`: forward
/// `value + slope [0, h] + curvature [0, h^2/2]`, backward with `[-h, 0]`.
fn taylor_from_end(value: Ivl, slope: Ivl, curvature: Ivl, h: f64, forward: bool) -> Ivl {
    let step = if forward {
        Ivl::new(0.0, h)
    } else {
        Ivl::new(-h, 0.0)
    };
    value + slope * step + curvature * Ivl::new(0.0, half_square(h))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rack::InvoluteRack;

    /// The pin's corpus of the fillet proof: module 1, addendum 1, dedendum 1.25.
    fn corpus() -> Vec<InvoluteRack> {
        let mut out = Vec::new();
        for teeth in [6, 7, 8, 9, 10, 12, 15, 20, 30, 50, 80] {
            for pa in [14.5_f64, 20.0, 25.0, 30.0] {
                for shift in [-0.8, -0.4, 0.0, 0.4, 0.8] {
                    for tip_round in [0.0, 0.1, 0.25, 0.4] {
                        out.push(InvoluteRack {
                            module: 1.0,
                            teeth,
                            pressure_angle: pa.to_radians(),
                            addendum: 1.0,
                            dedendum: 1.25,
                            shift,
                            tip_round,
                            thinning: 0.0,
                        });
                    }
                }
            }
        }
        out
    }

    /// The least and the largest angle from the middle of the tooth of the points of the
    /// fillet, sampled at 256 steps and refined by thirds about the extreme step (the pin's
    /// old `fillet_angles`).
    fn sampled_angles(fillet: &Fillet) -> (f64, f64) {
        const STEPS: u32 = 256;
        let d = fillet.domain();
        let angle = |phi: f64| {
            let [x, y] = fillet.point(phi);
            scx_num::fmath::atan2(y, x)
        };
        let at = |i: u32| d.min() + (d.max() - d.min()) * f64::from(i) / f64::from(STEPS);
        let extreme = |sign: f64| {
            let (mut best, mut best_i) = (f64::INFINITY, 0);
            for i in 0..=STEPS {
                let value = sign * angle(at(i));
                if value < best {
                    (best, best_i) = (value, i);
                }
            }
            let (mut lo, mut hi) = (at(best_i.saturating_sub(1)), at((best_i + 1).min(STEPS)));
            for _ in 0..100 {
                let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
                if sign * angle(a) < sign * angle(b) {
                    hi = b;
                } else {
                    lo = a;
                }
            }
            sign * best.min(sign * angle(0.5 * (lo + hi)))
        };
        (extreme(1.0), extreme(-1.0))
    }

    /// The proof decides as dense sampling does wherever the sampled margin (the least angle
    /// of the fillet from the middle of the tooth or of the space) is at least 1e-9, and never
    /// leaves such a fillet unproved; nearer the edge it is only counted.
    #[test]
    fn the_proof_decides_as_dense_sampling_does() {
        let (mut checked, mut near, mut differ) = (0, 0, Vec::new());
        for e in corpus() {
            let Ok(cut) = e.joined(&mut Budget::unlimited(), &Stop::new()) else {
                continue;
            };
            checked += 1;
            let fillet = cut.fillet();
            let z = f64::from(e.teeth);
            let (lowest, highest) = sampled_angles(&fillet);
            let beta = PI / z;
            let sampled = if lowest <= 0.0 {
                Err(refused(TeethRefusal::CutThrough))
            } else if highest >= beta {
                Err(refused(TeethRefusal::FilletsCross))
            } else {
                Ok(())
            };
            if lowest.min(beta - highest).abs() < 1e-9 {
                near += 1;
                continue;
            }
            let proved = separation(&fillet, z, &mut Budget::unlimited(), &Stop::new());
            if proved != sampled {
                differ.push(format!("{e:?}: sampled {sampled:?}, proved {proved:?}"));
            }
        }
        assert!(
            checked > 600 && near < 100,
            "checked {checked}, near {near}"
        );
        assert!(
            differ.is_empty(),
            "{} differ: {:?}",
            differ.len(),
            differ.first()
        );
    }

    #[test]
    fn a_spent_budget_or_a_stop_ends_the_proof() {
        let e = InvoluteRack {
            module: 1.0,
            teeth: 20,
            pressure_angle: 20.0_f64.to_radians(),
            addendum: 1.0,
            dedendum: 1.25,
            shift: 0.0,
            tip_round: 0.3,
            thinning: 0.0,
        };
        let Ok(cut) = e.joined(&mut Budget::unlimited(), &Stop::new()) else {
            panic!("a plain tooth");
        };
        let got = separation(&cut.fillet(), 20.0, &mut Budget::new(3), &Stop::new());
        assert!(matches!(got, Err(TeethError::Exhausted(_))), "{got:?}");
        let stop = Stop::new();
        stop.set();
        let got = separation(&cut.fillet(), 20.0, &mut Budget::unlimited(), &stop);
        assert_eq!(got, Err(TeethError::Stopped(scx_num::budget::Stopped)));
    }

    #[test]
    fn the_half_width_covers_both_halves() {
        for (lo, hi) in [(0.1, 0.3), (1.0, 1.0 + 1e-15), (-2.0, 5.0)] {
            let (m, r) = half_width(lo, hi);
            assert!(m - r <= lo && m + r >= hi);
        }
        assert_eq!(half_width(0.0, f64::NAN).1, f64::INFINITY);
    }

    #[test]
    fn the_end_forms_hold_a_parabola() {
        // f(t) = t^2 on [0, 1]: value and slope at an end, curvature 2.
        let (c, h) = (Ivl::from(2.0), 1.0_f64.next_up());
        let fwd = taylor_from_end(Ivl::from(0.0), Ivl::from(0.0), c, h, true);
        let back = taylor_from_end(Ivl::from(1.0), Ivl::from(2.0), c, h, false);
        let mid = taylor(Ivl::from(0.25), Ivl::from(1.0), c, half_width(0.0, 1.0).1);
        for i in 0..=100 {
            let t = f64::from(i) / 100.0;
            for e in [fwd, back, mid] {
                assert!(e.lo <= t * t && t * t <= e.hi, "{t} {e:?}");
            }
        }
    }
}
