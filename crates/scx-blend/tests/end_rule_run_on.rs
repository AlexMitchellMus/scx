// Written for solidcorex. Apache-2.0.
//! Row `PF11166` (Brett, D193): a blend asked to run on ([`EndStyle::RunOn`]) at an end where the opening
//! widens behind the wall it ends on follows the opening to the wall that stands there, at every size, over
//! the opening alone, and says which edge, which end and how far. Never straight on through the stock.
//!
//! The wall is 3 thick (`x` 0 to 3), the opening `z` 15 to 45, the edge `x = 0, z = 45`. With `w(x)` the
//! opening's width at `x` and `h` the section's height over the ceiling, the blend takes `int h w dx`: `h` is
//! `d - x` for a chamfer and `c - sqrt(r^2 - (r - x)^2)` for a round, `c = r` up to 3 and, past the wall's
//! thickness, where the round rests on the ceiling's far edge, `sqrt(r^2 - (r - 3)^2)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{
    BlendAsk, BlendEnd, BlendOptions, Blended, Chamfer, EdgeLaw, EndAt, EndAtWhy, EndChoice,
    EndStyle, InsertError, NoChoice, RunOnWhy, Size, WallFoot, blend_ends, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_num::budget::Stop;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::{
    block, common, cut, edge_at, extrude_in, extrude_xy, frame, mm, polygon, sound, vol,
};

const TOP: [f64; 3] = [0.0, 0.0, 45.0];
const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];
const FEET: [WallFoot; 2] = [WallFoot::Stop, WallFoot::CutUnder];

/// One side of the opening from the front to the back: `(x, |y|)`.
type SideLine = Vec<[f64; 2]>;

/// The side of the plain fold: in by 22.5 degrees to 1 deep, then out by 45.
fn fold() -> SideLine {
    let s = core::f64::consts::SQRT_2 - 1.0;
    vec![[-1.0, 15.0 + s], [1.0, 15.0 - s], [4.0, 18.0 - s]]
}

/// A front skin 1 thick, and a recess `wide` behind it.
fn recess(wide: f64) -> SideLine {
    vec![
        [-1.0, 15.0],
        [1.0, 15.0],
        [1.0, 15.0 + wide],
        [4.0, 15.0 + wide],
    ]
}

fn square() -> SideLine {
    vec![[-1.0, 15.0], [4.0, 15.0]]
}

/// The wall with an opening between the side `near` (`y < 0`) and `far`.
fn wall(near: &SideLine, far: &SideLine) -> Brep {
    let mut ring: SideLine = near.iter().map(|[x, y]| [*x, -y]).collect();
    ring.extend(far.iter().rev());
    cut(
        &block([0.0, -80.0, 0.0], [3.0, 160.0, 60.0]),
        &extrude_xy(polygon(&ring), Vec::new(), 15.0, 45.0),
    )
}

/// `|y|` of the side at `x`, the farther one where it steps.
fn at(side: &SideLine, x: f64) -> f64 {
    let on = side.windows(2).rfind(|p| p[0][0] <= x && x < p[1][0]);
    let [[a, u], [b, v]] = <[[f64; 2]; 2]>::try_from(on.unwrap()).unwrap();
    u + (v - u) * (x - a) / (b - a)
}

fn height((round, d): (bool, f64), x: f64) -> f64 {
    if !round {
        return d - x;
    }
    let c = if d > 3.0 {
        (d * d - (d - 3.0) * (d - 3.0)).sqrt()
    } else {
        d
    };
    c - (d * d - (d - x) * (d - x)).sqrt()
}

/// What the blend takes between two sides: `int h w dx`, in `x = t^2`, smooth at the edge, a piece for
/// each side of `x = 1`.
fn taken(ask: (bool, f64), [near, far]: [&SideLine; 2]) -> f64 {
    let f = |t: f64| {
        let x = t * t;
        height(ask, x) * (at(near, x) + at(far, x)) * 2.0 * t
    };
    let piece = |a: f64, b: f64| {
        let n = 2000_u32;
        let s = (b - a) / f64::from(n);
        let step = |i: u32| {
            // off the ends, where a side may step
            let (p, q) = (a + f64::from(i) * s, a + f64::from(i + 1) * s);
            let g = 0.774_596_669_241_483_4 * s / 2.0;
            let m = f64::midpoint(p, q);
            (5.0 * f(m - g) + 8.0 * f(m) + 5.0 * f(m + g)) * s / 18.0
        };
        (0..n).map(step).sum::<f64>()
    };
    piece(0.0, 1.0) + piece(1.0, ask.1.min(3.0).sqrt())
}

fn ask_of(b: &Brep, picks: &[[f64; 3]], (round, d): (bool, f64)) -> BlendAsk {
    let (size, section) = if round {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    BlendAsk {
        edges: picks.iter().map(|&p| edge_at(b, p)).collect(),
        size,
        section,
    }
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn styled(ends: EndStyle, wall_foot: WallFoot) -> BlendOptions {
    BlendOptions {
        ends,
        wall_foot,
        ..BlendOptions::default()
    }
}

fn blended(
    b: &Brep,
    picks: &[[f64; 3]],
    ask: (bool, f64),
    opts: &BlendOptions,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let ask = [ask_of(b, picks, ask)];
    with(proofs, |cx| blend_with(b, &ask, opts, cx))
}

/// The ends of the blend of the top edge, at `y < 0` and `y > 0`.
fn ends(b: &Brep, ask: (bool, f64), opts: &BlendOptions) -> [BlendEnd; 2] {
    let ask = [ask_of(b, &[TOP], ask)];
    let mut found = with(Proofs::Sample, |cx| blend_ends(b, &ask, opts, cx)).unwrap();
    found.sort_by(|a, b| a.point.y.total_cmp(&b.point.y));
    <[BlendEnd; 2]>::try_from(found).unwrap()
}

/// How far the blend says it runs past the top edge's ends, at `y < 0` and `y > 0`.
fn told(b: &Brep, made: &Blended) -> [Vec<f64>; 2] {
    let mut out = [Vec::new(), Vec::new()];
    for w in &made.done.report.warnings {
        if let WarningKind::BlendRanPastEnd { end, by } = w.kind {
            assert_eq!(w.entity, Entity::Edge(edge_at(b, TOP)));
            let far = b.vertex(end).unwrap().point().y > 0.0;
            out[usize::from(far)].push(by.expect("how far it runs is known").mm());
        }
    }
    out
}

/// The recess, 5 and 40 wide, beside a square side: at 2.5, which fits on the front, as at 3.1, which does
/// not, the blend goes on to the recess's far wall and says so at that end alone. The chamfers take 99.375
/// and 138.75, 155 and 232.
#[test]
fn a_run_on_follows_a_recess_to_its_far_wall_at_every_size() {
    let mut wrong = Vec::new();
    for (wide, d, figure) in [
        (5.0, 2.5, 99.375),
        (40.0, 2.5, 138.75),
        (5.0, 3.1, 155.0),
        (40.0, 3.1, 232.0),
    ] {
        let sides = [&square(), &recess(wide)];
        assert!((taken((false, d), sides) - figure).abs() < 1e-9);
        let b = wall(sides[0], sides[1]);
        for round in [false, true] {
            let ask = (round, d);
            for foot in FEET {
                let opts = styled(EndStyle::RunOn, foot);
                let found = ends(&b, ask, &opts);
                if found[1].choice != EndChoice::Offered || found[0].choice == EndChoice::Offered {
                    wrong.push(format!("{wide} {ask:?} {foot:?}: offers {found:?}"));
                }
                for proofs in MODES {
                    let what = format!("{wide} {ask:?} {foot:?} {proofs:?}");
                    match blended(&b, &[TOP], ask, &opts, proofs) {
                        Ok(made) => {
                            sound(&what, &made.done.body);
                            let took = vol(&b) - vol(&made.done.body);
                            let want = taken(ask, sides);
                            if (took - want).abs() > 1e-5 {
                                wrong.push(format!("{what}: {took} for {want}"));
                            }
                            let said = told(&b, &made);
                            let right = matches!((&said[0][..], &said[1][..]), ([], [by]) if (by - wide).abs() < 1e-9);
                            if !right {
                                wrong.push(format!("{what}: said {said:?}"));
                            }
                        }
                        Err(e) => wrong.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The plain fold, drawn, or made of plain widening sides by chamfers of 1.41421 on the two front uprights,
/// before the top edge's blend or after it: asked to run on, one body every way. At 2.8 the chamfer takes
/// 117.318293 and the round 50.065150.
#[test]
fn a_run_on_past_a_fold_gives_one_body_whichever_opening_is_made_first() {
    let sides = fold();
    let drawn = wall(&sides, &sides);
    // the sides before their front corners are cut off
    let s = core::f64::consts::SQRT_2 - 1.0;
    let plain: SideLine = vec![[-1.0, 13.0 - s], [4.0, 18.0 - s]];
    let bare = wall(&plain, &plain);
    let edge = 14.0 - s;
    let uprights = [[0.0, -edge, 30.0], [0.0, edge, 30.0]];
    let first = (false, core::f64::consts::SQRT_2);
    let mut wrong = Vec::new();
    for (round, figure) in [(false, 117.318_293), (true, 50.065_150)] {
        let ask = (round, 2.8);
        assert!((taken(ask, [&sides, &sides]) - figure).abs() < 1e-6);
        let want = vol(&drawn) - taken(ask, [&sides, &sides]);
        for foot in FEET {
            let opts = styled(EndStyle::RunOn, foot);
            for proofs in MODES {
                let step = |b: &Brep, picks: &[[f64; 3]], ask, opts: &BlendOptions| {
                    blended(b, picks, ask, opts, proofs).map(|m| m.done.body)
                };
                let made = [
                    ("drawn", step(&drawn, &[TOP], ask, &opts)),
                    (
                        "uprights first",
                        step(&bare, &uprights, first, &opts)
                            .and_then(|b| step(&b, &[TOP], ask, &opts)),
                    ),
                    (
                        "top first",
                        step(&bare, &[TOP], ask, &opts)
                            .and_then(|b| step(&b, &uprights, first, &opts)),
                    ),
                ];
                for (order, made) in made {
                    let what = format!("{order} {ask:?} {foot:?} {proofs:?}");
                    match made {
                        Ok(b) => {
                            sound(&what, &b);
                            if (vol(&b) - want).abs() > 1e-5 {
                                wrong.push(format!("{what}: {} left for {want}", vol(&b)));
                            }
                        }
                        Err(e) => wrong.push(format!("{what}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Each end by its own style: over recesses at both, one asked to run on and one to stop. The one that
/// stops ends on the front's plane.
#[test]
fn each_end_of_a_blend_beside_two_recesses_goes_by_its_own_style() {
    let b = wall(&recess(5.0), &recess(40.0));
    let mut wrong = Vec::new();
    for d in [2.5, 3.1] {
        for round in [false, true] {
            let ask = (round, d);
            let [near, far] = ends(&b, ask, &styled(EndStyle::Square, WallFoot::Stop));
            for (on, sides, by) in [
                (&near, [&recess(5.0), &square()], [Some(5.0), None]),
                (&far, [&square(), &recess(40.0)], [None, Some(40.0)]),
            ] {
                let opts = BlendOptions {
                    end_at: vec![EndAt {
                        edge: on.edge,
                        vertex: on.vertex,
                        style: EndStyle::RunOn,
                    }],
                    ..styled(EndStyle::Square, WallFoot::Stop)
                };
                for proofs in MODES {
                    let what = format!("{ask:?} on {by:?} {proofs:?}");
                    let made = match blended(&b, &[TOP], ask, &opts, proofs) {
                        Ok(made) => made,
                        Err(e) => {
                            wrong.push(format!("{what}: {e:?}"));
                            continue;
                        }
                    };
                    sound(&what, &made.done.body);
                    let (took, want) = (vol(&b) - vol(&made.done.body), taken(ask, sides));
                    if (took - want).abs() > 1e-5 {
                        wrong.push(format!("{what}: {took} for {want}"));
                    }
                    let said = told(&b, &made);
                    let right = said.iter().zip(by).all(|(said, by)| match (&said[..], by) {
                        ([], None) => true,
                        ([a], Some(b)) => (a - b).abs() < 1e-9,
                        _ => false,
                    });
                    if !right {
                        wrong.push(format!("{what}: said {said:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Beside an end that runs on, one that keeps the rule before does what that rule does there alone, whichever is
/// listed first: it stops on the front, in silence, where the blend fits on the front, and follows the opening where
/// it does not.
#[test]
fn an_end_by_the_rule_before_keeps_it_beside_one_that_runs_on() {
    let deep = recess(5.0);
    let short: SideLine = vec![[-1.0, 15.6], [1.0, 14.4], [1.0, 14.6], [4.0, 14.6]];
    let mut wrong = Vec::new();
    for (kept, to) in [(&deep, &square()), (&short, &short)] {
        let (alone, b) = (wall(kept, kept), wall(kept, &recess(40.0)));
        for round in [false, true] {
            let ask = (round, 2.5);
            let old = styled(EndStyle::AsBefore, WallFoot::Stop);
            let made = blended(&alone, &[TOP], ask, &old, Proofs::Sample).unwrap();
            let took = vol(&alone) - vol(&made.done.body);
            assert!((took - taken(ask, [to, to])).abs() < 1e-5, "{took}");
            let [near, far] = ends(&b, ask, &styled(EndStyle::Square, WallFoot::Stop));
            let at = |x: &BlendEnd, style| EndAt {
                edge: x.edge,
                vertex: x.vertex,
                style,
            };
            let list = [at(&near, EndStyle::AsBefore), at(&far, EndStyle::RunOn)];
            for end_at in [list.to_vec(), list.iter().rev().copied().collect()] {
                for proofs in MODES {
                    let opts = BlendOptions {
                        end_at: end_at.clone(),
                        ..styled(EndStyle::Square, WallFoot::Stop)
                    };
                    let made = blended(&b, &[TOP], ask, &opts, proofs).unwrap();
                    sound("kept", &made.done.body);
                    let took = vol(&b) - vol(&made.done.body);
                    let want = taken(ask, [to, &recess(40.0)]);
                    if (took - want).abs() > 1e-5 {
                        wrong.push(format!("{ask:?} {end_at:?} {proofs:?}: {took} for {want}"));
                    }
                    let stopped = (made.done.report.warnings.iter())
                        .any(|w| matches!(w.kind, WarningKind::BlendStoppedAtEnd { .. }));
                    assert!(!stopped, "said of a rule nobody asked: {end_at:?}");
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Beside a wall that leans far over the edge the rule before takes what neither style gives: kept at an opening whose
/// wall leans while the other end runs on, it is refused by name.
#[test]
fn the_rule_before_at_a_shelf_is_refused_beside_an_end_that_runs_on() {
    let fold: SideLine = vec![[-1.0, 15.5], [1.0, 14.5], [4.0, 15.4]];
    let mut ring: SideLine = fold.iter().map(|[x, y]| [*x, -y]).collect();
    ring.extend(fold.iter().rev());
    let lean: f64 = 6.0;
    let seen = (ring.iter()).map(|[x, y]| [*x, y / (1.0 + lean * lean).sqrt()]);
    let f = frame([0.0, 0.0, 45.0], [0.0, lean, 1.0], [1.0, 0.0, 0.0]);
    let seen = polygon(&seen.collect::<Vec<_>>());
    let through = extrude_in(&f, seen, Vec::new(), -200.0, 60.0);
    let level = block([-2.0, -139.0, 35.0], [8.0, 278.0, 10.0]);
    let b = cut(
        &block([0.0, -140.0, 0.0], [3.0, 280.0, 60.0]),
        &common(&through, &level),
    );
    let ask = (false, 2.5);
    let found = ends(&b, ask, &styled(EndStyle::Square, WallFoot::Stop));
    let asked = |styles: [EndStyle; 2]| {
        let end_at = found.iter().zip(styles).map(|(x, style)| EndAt {
            edge: x.edge,
            vertex: x.vertex,
            style,
        });
        let opts = BlendOptions {
            end_at: end_at.collect(),
            ..styled(EndStyle::Square, WallFoot::Stop)
        };
        blended(&b, &[TOP], ask, &opts, Proofs::Sample)
    };
    let (old, on) = (EndStyle::AsBefore, EndStyle::RunOn);
    assert!(asked([old, old]).is_ok() && asked([on, on]).is_ok());
    let refused = [[old, on], [on, old]].map(|styles| {
        matches!(
            asked(styles),
            Err(InsertError::EndStyle {
                why: EndAtWhy::RuleBefore(_),
                ..
            })
        )
    });
    assert_eq!(refused, [true; 2]);
}

/// Where the side itself ends the blend there is nothing to run on to: no choice is offered, asked by name
/// it is refused before anything is built, and asked for the whole blend it changes nothing.
#[test]
fn a_run_on_is_not_offered_where_the_opening_does_not_widen_behind_the_front() {
    let widening: SideLine = vec![[-1.0, 14.0], [4.0, 19.0]];
    for (side, d) in [(square(), 2.0), (widening, 2.0)] {
        let b = wall(&side, &side);
        for foot in FEET {
            let opts = styled(EndStyle::RunOn, foot);
            for end in ends(&b, (false, d), &opts) {
                assert!(matches!(end.choice, EndChoice::None(_)), "{end:?}");
                let pick = BlendOptions {
                    end_at: vec![EndAt {
                        edge: end.edge,
                        vertex: end.vertex,
                        style: EndStyle::RunOn,
                    }],
                    ..styled(EndStyle::Square, foot)
                };
                let refused = blended(&b, &[TOP], (false, d), &pick, Proofs::Sample);
                assert!(
                    matches!(
                        refused,
                        Err(InsertError::EndStyle {
                            why: EndAtWhy::NoChoice(_),
                            ..
                        })
                    ),
                    "{refused:?}"
                );
            }
            let made = blended(&b, &[TOP], (false, d), &opts, Proofs::Sample).unwrap();
            let took = vol(&b) - vol(&made.done.body);
            assert!((took - taken((false, d), [&side, &side])).abs() < 1e-6);
            let idle =
                |w: &scx_brep::op::Warning| matches!(w.kind, WarningKind::RunOnChangedNothing);
            assert!(made.done.report.warnings.iter().any(idle));
        }
    }
}

/// Row `PF11167`: the window's sides narrow by 0.5 for each unit to 1 deep and then widen by 0.3. Asked to
/// stop, the blend ends on the narrowing front's plane at every size, the wall's own thickness included
/// (130.5 for a chamfer of 3, 139.05 for 3.1); asked to run on it goes to the sides behind it at every size.
#[test]
fn a_blend_as_deep_as_the_wall_goes_by_the_style_where_the_sides_narrow_first() {
    let side: SideLine = vec![[-1.0, 15.5], [1.0, 14.5], [4.0, 15.4]];
    let front: SideLine = vec![[-1.0, 15.5], [4.0, 13.0]];
    let b = wall(&side, &side);
    for (d, figure) in [(3.0, 130.5), (3.1, 139.05)] {
        assert!((taken((false, d), [&front, &front]) - figure).abs() < 1e-9);
    }
    let mut wrong = Vec::new();
    for d in [
        2.0,
        2.9,
        3.0 - 4e-6,
        3.0,
        3.0 + 4e-6,
        3.0 + 1.1e-5,
        3.1,
        5.0,
    ] {
        for round in [false, true] {
            let ask = (round, d);
            for (style, to) in [(EndStyle::Square, &front), (EndStyle::RunOn, &side)] {
                for foot in FEET {
                    for proofs in MODES {
                        let what = format!("{ask:?} {style:?} {foot:?} {proofs:?}");
                        match blended(&b, &[TOP], ask, &styled(style, foot), proofs) {
                            Ok(made) => {
                                sound(&what, &made.done.body);
                                let took = vol(&b) - vol(&made.done.body);
                                let want = taken(ask, [to, to]);
                                if (took - want).abs() > 1e-4 {
                                    wrong.push(format!("{what}: {took} for {want}"));
                                }
                            }
                            Err(e) => wrong.push(format!("{what}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A law's round is not built on over an opening: that is not offered, and asked for the end or for the whole
/// blend it is refused by name, never stopped instead.
#[test]
fn a_run_on_over_an_opening_that_cannot_be_built_is_not_offered() {
    let b = wall(&square(), &recess(5.0));
    let e = edge_at(&b, TOP);
    let from = b.edge(e).unwrap().start().id();
    let law = EdgeLaw::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[mm(2.0), mm(2.5)],
        from,
    );
    let ask = [BlendAsk {
        edges: vec![e],
        size: Size::law(law.unwrap()),
        section: Section::Circle,
    }];
    let opts = styled(EndStyle::RunOn, WallFoot::Stop);
    let found = with(Proofs::Sample, |cx| blend_ends(&b, &ask, &opts, cx)).unwrap();
    let far = found.iter().find(|x| x.point.y > 0.0).unwrap();
    assert_eq!(far.choice, EndChoice::None(NoChoice::NotFollowed));
    let at_end = BlendOptions {
        end_at: vec![EndAt {
            edge: far.edge,
            vertex: far.vertex,
            style: EndStyle::RunOn,
        }],
        ..styled(EndStyle::Square, WallFoot::Stop)
    };
    for opts in [opts, at_end] {
        let made = with(Proofs::Sample, |cx| blend_with(&b, &ask, &opts, cx));
        assert!(
            matches!(
                made,
                Err(InsertError::EndStyle {
                    why: EndAtWhy::NoChoice(NoChoice::NotFollowed),
                    ..
                })
            ),
            "{made:?}"
        );
    }
}

/// The two uprights of a widening opening rounded first, by 1: the front runs into the wall behind without a
/// fold, so there is no plane to stop on, no choice is offered, and either style takes the blend on to the
/// wall, below, at and above the depth the round ends at.
#[test]
fn past_a_round_made_first_both_styles_go_on_to_the_wall() {
    let s = core::f64::consts::SQRT_2;
    let plain: SideLine = vec![[-1.0, 13.0], [4.0, 18.0]];
    let bare = wall(&plain, &plain);
    let uprights = [[0.0, -14.0, 30.0], [0.0, 14.0, 30.0]];
    let square = styled(EndStyle::Square, WallFoot::Stop);
    let b = blended(&bare, &uprights, (true, 1.0), &square, Proofs::Prove)
        .unwrap()
        .done
        .body;
    // the round's centre is 1 behind the front, and it leaves the side at 1 + 1 / sqrt(2)
    let to = 1.0 + 1.0 / s;
    let half = |x: f64| {
        if x < to {
            15.0 + s - (1.0 - (x - 1.0) * (x - 1.0)).sqrt()
        } else {
            14.0 + x
        }
    };
    let taken = |d: f64| {
        let piece = |a: f64, b: f64| {
            let n = 4000_u32;
            let h = (b - a) / f64::from(n);
            (0..n)
                .map(|i| {
                    // `x = t^2`, smooth where the round's own profile starts upright
                    let t = a + (f64::from(i) + 0.5) * h;
                    (d - t * t) * 2.0 * half(t * t) * 2.0 * t * h
                })
                .sum::<f64>()
        };
        let end = d.min(3.0);
        piece(0.0, to.min(end).sqrt()) + piece(to.min(end).sqrt(), end.sqrt())
    };
    let mut wrong = Vec::new();
    for d in [0.5, 1.5, to - 1e-3, to, to + 1e-3, 2.5] {
        for style in [EndStyle::Square, EndStyle::RunOn] {
            let opts = styled(style, WallFoot::Stop);
            for end in ends(&b, (false, d), &opts) {
                if end.choice == EndChoice::Offered {
                    wrong.push(format!("{d}: offered"));
                }
            }
            match blended(&b, &[TOP], (false, d), &opts, Proofs::Sample) {
                Ok(made) => {
                    let took = vol(&b) - vol(&made.done.body);
                    if (took - taken(d)).abs() > 1e-4 {
                        wrong.push(format!("{d} {style:?}: {took} for {}", taken(d)));
                    }
                }
                Err(e) => wrong.push(format!("{d} {style:?}: {e:?}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The fold with its sides leaning by 0.2 along the edge: stopped, the blend ends on the leaning front's plane,
/// and run on it goes to the leaning sides behind, at sizes that fit on the front and past them. Both sides
/// lean one way, so over the ceiling what one gives the other takes; beside a square side it is one end alone.
#[test]
fn a_run_on_past_a_leaning_fold_goes_to_the_leaning_walls() {
    let side: SideLine = vec![[-1.0, 15.5], [1.0, 14.5], [4.0, 15.4]];
    let front: SideLine = vec![[-1.0, 15.5], [4.0, 13.0]];
    let square: SideLine = vec![[-1.0, 15.0], [4.0, 15.0]];
    let folds = [
        (0.2, [&side, &side], [&front, &front]),
        (0.2, [&side, &square], [&front, &square]),
    ];
    let mut wrong = Vec::new();
    for (lean, sides, fronts) in folds {
        let b = leaning(lean, sides);
        for d in [2.0, 2.9, 3.0, 3.1, 5.0] {
            for (style, to) in [(EndStyle::Square, fronts), (EndStyle::RunOn, sides)] {
                for foot in FEET {
                    for proofs in MODES {
                        let what = format!("{lean} {d} {style:?} {foot:?} {proofs:?}");
                        match blended(&b, &[TOP], (false, d), &styled(style, foot), proofs) {
                            Ok(made) => {
                                sound(&what, &made.done.body);
                                let took = vol(&b) - vol(&made.done.body);
                                let want = taken((false, d), to);
                                if (took - want).abs() > 1e-5 {
                                    wrong.push(format!("{what}: {took} for {want}"));
                                }
                            }
                            Err(e) => wrong.push(format!("{what}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The wall with an opening whose `sides` lean by `lean` along the picked edge, as they are at its ceiling.
fn leaning(lean: f64, sides: [&SideLine; 2]) -> Brep {
    let mut ring: SideLine = sides[0].iter().map(|[x, y]| [*x, -y]).collect();
    ring.extend(sides[1].iter().rev());
    let seen = ring
        .iter()
        .map(|[x, y]| [*x, y / (1.0 + lean * lean).sqrt()]);
    let f = frame([0.0, 0.0, 45.0], [0.0, lean, 1.0], [1.0, 0.0, 0.0]);
    let seen = polygon(&seen.collect::<Vec<_>>());
    let through = extrude_in(&f, seen, Vec::new(), -60.0, 20.0);
    let level = block([-2.0, -40.0, 15.0], [8.0, 80.0, 30.0]);
    cut(
        &block([0.0, -40.0, 0.0], [3.0, 80.0, 60.0]),
        &common(&through, &level),
    )
}

/// One end beside a fold and the other at a plain side that leans away, where Run on goes straight on: both in
/// one request are refused by name, and the fold's end alone is built.
#[test]
fn a_run_on_over_an_opening_and_one_straight_on_are_not_one_request() {
    let fold: SideLine = vec![[-1.0, 15.5], [1.0, 14.5], [4.0, 15.4]];
    let square: SideLine = vec![[-1.0, 15.0], [4.0, 15.0]];
    let b = leaning(-0.2, [&fold, &square]);
    let all = styled(EndStyle::RunOn, WallFoot::Stop);
    let made = blended(&b, &[TOP], (false, 3.1), &all, Proofs::Sample);
    assert!(
        matches!(
            made,
            Err(InsertError::RunOn {
                why: RunOnWhy::OverOpening,
                ..
            })
        ),
        "{made:?}"
    );
    let found = ends(&b, (false, 3.1), &all);
    let at = found.iter().find(|x| x.point.y < 0.0).unwrap();
    let one = BlendOptions {
        end_at: vec![EndAt {
            edge: at.edge,
            vertex: at.vertex,
            style: EndStyle::RunOn,
        }],
        ..styled(EndStyle::Square, WallFoot::Stop)
    };
    let made = blended(&b, &[TOP], (false, 3.1), &one, Proofs::Prove).unwrap();
    let took = vol(&b) - vol(&made.done.body);
    let want = taken((false, 3.1), [&fold, &square]);
    assert!((took - want).abs() < 1e-5, "{took} for {want}");
}

/// The top and the bottom edge of an opening with a recess at either side, in one request: each runs on over its own
/// end of the recess, whole.
#[test]
fn two_edges_of_one_opening_run_on_in_one_request() {
    let b = wall(&recess(5.0), &recess(5.0));
    let picks = [TOP, [0.0, 0.0, 15.0]];
    for ask in [(false, 2.5), (true, 2.5), (true, 3.1)] {
        for proofs in MODES {
            let opts = styled(EndStyle::RunOn, WallFoot::Stop);
            let made = blended(&b, &picks, ask, &opts, proofs).unwrap().done;
            sound("both edges", &made.body);
            let took = vol(&b) - vol(&made.body);
            let want = 2.0 * taken(ask, [&recess(5.0), &recess(5.0)]);
            assert!((took - want).abs() < 1e-5, "{ask:?}: {took} for {want}");
            let said =
                |x: &&scx_brep::op::Warning| matches!(x.kind, WarningKind::BlendRanPastEnd { .. });
            assert_eq!(made.report.warnings.iter().filter(said).count(), 4);
        }
    }
}

/// Behind the front the wall runs out to an open side of the ceiling: whether the opening goes on there, and how far, is
/// not known. Run on is not offered at that end, and asked for the end or for the whole blend it is refused by name.
#[test]
fn a_run_on_is_refused_where_what_stands_behind_is_not_read() {
    let ring = [
        [-1.0, -31.0],
        [5.0, -31.0],
        [5.0, 25.0],
        [3.25, 25.0],
        [3.0, 18.0],
        [1.0, 15.0],
        [-1.0, 15.0],
    ];
    let slot = polygon(&[[3.0, 18.0], [3.25, 25.0], [2.6, 25.0]]);
    let b = cut(
        &block([0.0, -30.0, 0.0], [4.0, 70.0, 60.0]),
        &extrude_xy(slot, Vec::new(), -1.0, 61.0),
    );
    let b = cut(&b, &extrude_xy(polygon(&ring), Vec::new(), 15.0, 45.0));
    let whole = styled(EndStyle::RunOn, WallFoot::Stop);
    let found = ends(&b, (false, 3.5), &whole);
    let at = found.iter().find(|x| x.point.y > 0.0).unwrap();
    assert_eq!(at.choice, EndChoice::None(NoChoice::BehindUnread));
    let one = BlendOptions {
        end_at: vec![EndAt {
            edge: at.edge,
            vertex: at.vertex,
            style: EndStyle::RunOn,
        }],
        ..styled(EndStyle::Square, WallFoot::Stop)
    };
    for opts in [whole, one] {
        let made = blended(&b, &[TOP], (false, 3.5), &opts, Proofs::Sample);
        assert!(
            matches!(
                made,
                Err(InsertError::EndStyle {
                    why: EndAtWhy::NoChoice(NoChoice::BehindUnread),
                    ..
                })
            ),
            "{made:?}"
        );
    }
}
