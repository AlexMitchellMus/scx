// Written for solidcorex. Apache-2.0.
//! How the work of an operation run inside a blend (a sweep, a Boolean, a split) stands to the budget its
//! caller charges its own steps to.
//!
//! A sweep notes its work in the scratch ([`scx_brep::op::Scratch::charged`]), a Boolean and a split state
//! theirs in the report, and where they fail note it as in no report. A route that cuts several regions one
//! after another has all of it on one budget ([`Share::One`]): each operation starts on what is left, and
//! what it spent is charged to the budget and noted in the scratch once, finished or not.

use scx_brep::op::Cx;
use scx_num::budget::{Budget, Exhausted};

/// Whether the operations run inside a step share the budget of its caller.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Share {
    /// Each has the context's own budget, and the caller accounts for the steps it charged alone.
    Apart,
    /// All are on the caller's budget.
    One,
}

impl Share {
    /// `f` run by this share of `budget`; `work` is what only its report states.
    ///
    /// # Errors
    ///
    /// A spent budget.
    pub(crate) fn run<T>(
        self,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
        f: impl FnOnce(&mut Cx<'_>) -> T,
        work: impl FnOnce(&T) -> u64,
    ) -> Result<T, Exhausted> {
        match self {
            Self::Apart => Ok(f(cx)),
            Self::One => on_balance(budget, cx, f, work),
        }
    }
}

/// `f` run on what `budget` has left, what it spent charged to it once: what the scratch notes inside, and
/// what only its report, `work`, carries.
///
/// # Errors
///
/// A spent budget.
pub(crate) fn on_balance<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Cx<'_>) -> T,
    work: impl FnOnce(&T) -> u64,
) -> Result<T, Exhausted> {
    let (before, since) = (budget.used(), cx.scratch.unreported());
    let made = cx.metered(budget, f);
    let inside = budget.used().saturating_sub(before);
    let lost = cx.scratch.take_unreported(since);
    let rest = work(&made).saturating_sub(inside).saturating_add(lost);
    cx.scratch.note_charged(rest);
    budget.charge(rest)?;
    Ok(made)
}

/// `f`, a reading that charges its steps to `budget` and notes nothing itself, with what it spent noted in
/// the scratch, finished or not.
pub(crate) fn noted<T>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> T,
) -> T {
    let before = budget.used();
    let read = f(budget, cx);
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    read
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use scx_boolean::{BooleanError, BooleanRefusal, SplitRefusal, Tool, split};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};
    use scx_testkit::bodies::made::block;

    /// What the caller's budget had spent before.
    const BEFORE: u64 = 7;

    /// A 10 mm cube split by `by` on `grant` units left of a budget: what came of it, and what it spent.
    /// The scratch notes the same, and holds nothing back as in no report.
    fn halved(by: &Surface, grant: u64) -> (Result<(), BooleanError>, u64) {
        let doc = Document::default();
        let cube = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut budget = Budget::new(BEFORE.saturating_add(grant));
        budget.charge(BEFORE).unwrap();
        let made = Share::One.run(
            &mut budget,
            &mut cx,
            |cx| split(&cube, &Tool::Surface(by), cx),
            |r| r.as_ref().map_or(0, |s| s.done.report.work),
        );
        let made = match made {
            Ok(made) => made.map(|_| ()),
            Err(Exhausted { limit }) => Err(BooleanError::Exhausted { limit }),
        };
        let spent = budget.used() - BEFORE;
        assert_eq!(scratch.charged(), spent, "{grant}");
        assert_eq!(scratch.unreported(), 0, "{grant}");
        (made, spent)
    }

    fn at_five() -> Frame {
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        Frame::new(Point3::new(0.0, 0.0, 5.0), z, x).unwrap()
    }

    /// A split that runs out has spent what it was given, and the caller's budget says so.
    #[test]
    fn a_split_that_runs_out_is_paid_for() {
        let by = Surface::Plane(Plane::new(at_five()));
        let (made, all) = halved(&by, u64::MAX - BEFORE);
        made.unwrap();
        assert!(all > 1);
        assert_eq!(halved(&by, all), (Ok(()), all));
        for grant in [1, all / 2, all - 1] {
            let (made, spent) = halved(&by, grant);
            assert!(
                matches!(made, Err(BooleanError::Exhausted { .. })),
                "{grant}"
            );
            assert!(spent > grant, "{spent} of {grant}");
        }
    }

    /// So has one refused at its end, when the sheet it met the body with does not part it, or short of
    /// that.
    #[test]
    fn a_split_by_a_sheet_that_fails_is_paid_for() {
        let across = |hi: f64| {
            let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let at = |x: f64, y: f64| [x, y, 5.0];
            let points = vec![at(-1.0, -1.0), at(-1.0, 11.0), at(hi, -1.0), at(hi, 11.0)];
            let net = Net::new(2, 2, points).unwrap();
            let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
            Surface::Nurbs(Arc::new(net))
        };
        let (made, all) = halved(&across(11.0), u64::MAX - BEFORE);
        made.unwrap();
        assert_eq!(halved(&across(11.0), all), (Ok(()), all));
        let (made, spent) = halved(&across(11.0), all - 1);
        assert!(matches!(made, Err(BooleanError::Exhausted { .. })));
        assert!(spent >= all, "{spent} of {all}");
        // the sheet ends inside the cube
        let (made, spent) = halved(&across(5.0), u64::MAX - BEFORE);
        assert!(matches!(
            made,
            Err(BooleanError::Refused(BooleanRefusal::Split(
                SplitRefusal::DoesNotDivide
            )))
        ));
        assert!(spent > 1);
    }
}
