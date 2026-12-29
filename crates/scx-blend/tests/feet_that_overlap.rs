// Written for solidcorex. Apache-2.0.
//! Row PF10873 (Brett, D97): two bosses on a plate, one foot's blend so wide that it runs onto the
//! other's. The two blends meet in the line where their surfaces cross, sharp, as they do at every size
//! up to the touch: the material added is both rings together, cut by the plate's sides, and no ball
//! is rolled over the other blend.
//!
//! Straight bosses R 10 and 7.5, 20 high, 30 apart on a plate 80 long and 10 high. Each boss's part of
//! what is added is read about its own axis: the circle of radius `rho` counts where its ring is the
//! higher one, which is where the other axis is further off than the other ring is that high, so the
//! part is one integral over `rho`, the angle in closed form.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The bosses: the axis' `x` and the radius.
const A: [f64; 2] = [-15.0, 10.0];
const B: [f64; 2] = [15.0, 7.5];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// The plate, `half` to each side of the line of the axes, with both bosses, each one's circle
/// starting at `seams` (degrees).
fn plate(half: f64, seams: [f64; 2]) -> Brep {
    let doc = Document::default();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let at = |x: f64, y: f64, z: f64, turn: f64| {
        let a = turn.to_radians();
        let way = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        Frame::new(Point3::new(x, y, z), up, way).unwrap()
    };
    let size = [80.0, 2.0 * half, 10.0].map(mm);
    let mut body = made::block(&at(-40.0, -half, 0.0, 0.0), size, &doc)
        .unwrap()
        .body;
    for ([x, radius], seam) in [A, B].into_iter().zip(seams) {
        let boss = made::cylinder(&at(x, 0.0, 10.0, seam), mm(radius), mm(20.0), &doc).unwrap();
        body = with_cx(Proofs::Prove, |cx| {
            boolean(&body, &boss.body, BooleanOp::Union, cx)
        })
        .unwrap()
        .body;
    }
    body
}

/// The plate with `B` straight and `A` leaning in by `lean`.
fn leaning(lean: f64, half: f64) -> Brep {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [80.0, 2.0 * half, 10.0].map(mm);
    let block = made::block(&at(-40.0, -half, 0.0), size, &doc).unwrap();
    let top = A[1] - 20.0 * fmath::tan(lean);
    let a = if lean > 0.0 {
        made::cone(&at(A[0], 0.0, 10.0), [mm(A[1]), mm(top)], mm(20.0), &doc)
            .unwrap()
            .body
    } else {
        made::cylinder(&at(A[0], 0.0, 10.0), mm(A[1]), mm(20.0), &doc)
            .unwrap()
            .body
    };
    let b = made::cylinder(&at(B[0], 0.0, 10.0), mm(B[1]), mm(20.0), &doc).unwrap();
    [a, b.body].iter().fold(block.body, |body, boss| {
        with_cx(Proofs::Prove, |cx| {
            boolean(&body, boss, BooleanOp::Union, cx)
        })
        .unwrap()
        .body
    })
}

/// The foot of `boss`: its circle on the plate's top.
fn foot(body: &Brep, boss: [f64; 2]) -> EdgeId {
    body.edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if (c.radius().mm() - boss[1]).abs() < 1e-9
                    && c.frame().origin().distance(Point3::new(boss[0], 0.0, 10.0)) < 1e-9)
        })
        .unwrap()
        .id()
}

fn ask(body: &Brep, boss: [f64; 2], r: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![foot(body, boss)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn round(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    with_cx(proofs, |cx| {
        blend_with(body, asks, &BlendOptions::default(), cx)
    })
    .map(|b| {
        // every foot asked has its round, under its own edge
        for e in asks.iter().flat_map(|a| &a.edges) {
            assert!(b.made.iter().any(|m| m.edge() == *e), "{e:?} made nothing");
        }
        b.done.body
    })
}

/// What the round `r` of `boss` adds where it is higher than the round `other_r` of `other`.
fn part(boss: [f64; 2], r: f64, other: [f64; 2], other_r: f64, half: f64) -> f64 {
    let (far, apart) = (boss[1] + r, (boss[0] - other[0]).abs());
    let n = 40_000_u32;
    let mut sum = 0.0;
    for i in 0..n {
        // rho = R + r sin^2 u takes the root at the contact smooth
        let u = FRAC_PI_2 * (f64::from(i) + 0.5) / f64::from(n);
        let (s, c) = (fmath::sin(u), fmath::cos(u));
        let rho = boss[1] + r * s * s;
        let height = r - (r * r - (far - rho) * (far - rho)).max(0.0).sqrt();
        // the other ring is this high there, as far from its own axis
        let there = if height >= other_r {
            other[1]
        } else {
            other[1] + other_r - (2.0 * other_r * height - height * height).sqrt()
        };
        let from = fmath::acos(
            ((apart * apart + rho * rho - there * there) / (2.0 * apart * rho)).min(1.0),
        );
        // half a turn, less what the plate's side takes and what the other ring is higher on
        let side = fmath::asin((half / rho).min(1.0));
        let angle = if side < FRAC_PI_2 {
            (side - from).max(0.0) + side
        } else {
            PI - from
        };
        sum += 2.0 * angle * rho * height * r * 2.0 * s * c * FRAC_PI_2 / f64::from(n);
    }
    sum
}

fn wanted(a: f64, b: f64, half: f64) -> f64 {
    let bosses = PI * (A[1] * A[1] + B[1] * B[1]) * 20.0;
    80.0 * 2.0 * half * 10.0 + bosses + part(A, a, B, b, half) + part(B, b, A, a, half)
}

fn assert_right(body: &Brep, [a, b]: [f64; 2], half: f64, what: &str) {
    let class = with_cx(Proofs::Prove, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap().class
    });
    assert_eq!(class, Class::Solid, "{what}");
    let (got, want) = (vol(body), wanted(a, b, half));
    assert!((got - want).abs() < 1e-4, "{what}: {got} for {want}");
    // both rounds stand, each on its own ball's torus
    for ([x, radius], r) in [(A, a), (B, b)] {
        let own = body.faces().any(|f| {
            matches!(f.surface(), Surface::Torus(t)
                if (t.minor().mm() - r).abs() < 1e-9
                    && (t.major().mm() - radius - r).abs() < 1e-9
                    && t.frame().origin().distance(Point3::new(x, 0.0, 10.0 + r)) < 1e-9)
        });
        assert!(own, "{what}: no round {r}");
    }
}

/// Over the plate's sides and clear of them; either foot first; both in one pick; unequal and equal
/// rounds, whose line is then no plane one's (the bosses differ).
#[test]
fn a_foot_round_that_runs_onto_another_meets_it_in_a_sharp_line() {
    for half in [12.0, 30.0] {
        let body = plate(half, [0.0, 0.0]);
        for [a, b] in [[5.0, 7.0], [5.0, 9.0], [8.0, 8.0]] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = |how: &str| format!("half {half}, {a} and {b}, {how}, {proofs:?}");
                let one = round(&body, &[ask(&body, A, a)], proofs).unwrap();
                let one = round(&one, &[ask(&one, B, b)], proofs).unwrap();
                assert_right(&one, [a, b], half, &what("A first"));
                let two = round(&body, &[ask(&body, B, b)], proofs).unwrap();
                let two = round(&two, &[ask(&two, A, a)], proofs).unwrap();
                assert_right(&two, [a, b], half, &what("B first"));
                let both = [ask(&body, A, a), ask(&body, B, b)];
                let at_once = round(&body, &both, proofs).unwrap();
                assert_right(&at_once, [a, b], half, &what("at once"));
            }
        }
    }
}

/// One round so wide that it reaches the other boss's own circle and runs up its wall, above that
/// boss's round: the same body with that foot rounded before and in one pick, the boss straight or not.
#[test]
fn a_round_that_reaches_the_other_boss_runs_up_its_wall() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for lean in [0.0_f64, 6.5] {
            let body = leaning(lean.to_radians(), 30.0);
            for a in [2.0, 5.0] {
                let one = round(&body, &[ask(&body, A, a)], proofs).unwrap();
                let one = round(&one, &[ask(&one, B, 14.0)], proofs).unwrap();
                let both = [ask(&body, A, a), ask(&body, B, 14.0)];
                let at_once = round(&body, &both, proofs).unwrap();
                let what = format!("lean {lean}, {a} and 14, {proofs:?}");
                for x in [&one, &at_once] {
                    let class = with_cx(Proofs::Prove, |cx| {
                        scx_check::check(x, cx, Scope::Full).unwrap().class
                    });
                    assert_eq!(class, Class::Solid, "{what}");
                }
                assert!((vol(&one) - vol(&at_once)).abs() < 1e-6, "{what}");
                if lean == 0.0 {
                    let (got, want) = (vol(&one), wanted(a, 14.0, 30.0));
                    assert!((got - want).abs() < 1e-3, "{what}: {got} for {want}");
                }
            }
        }
    }
}

/// Clear of each other, the wider round past the plate's sides: the other foot's contact line, smooth to
/// the floor, stands beside it and stops nothing, whichever foot comes first.
#[test]
fn a_wide_round_beside_a_rounded_foot_builds_in_either_order() {
    for lean in [0.0_f64, 6.5] {
        let body = leaning(lean.to_radians(), 12.0);
        let first = round(&body, &[ask(&body, A, 7.0)], Proofs::Prove).unwrap();
        let first = round(&first, &[ask(&first, B, 5.0)], Proofs::Prove).unwrap();
        let last = round(&body, &[ask(&body, B, 5.0)], Proofs::Prove).unwrap();
        let last = round(&last, &[ask(&last, A, 7.0)], Proofs::Prove).unwrap();
        assert!((vol(&first) - vol(&last)).abs() < 1e-6, "{lean}");
        if lean == 0.0 {
            assert_right(&last, [7.0, 5.0], 12.0, "B first");
        }
    }
}

/// The circles' starts where the rounds meet: a seam there is crossed like any other place.
#[test]
fn a_seam_where_two_feet_meet_changes_nothing() {
    for seams in [[0.0, 180.0], [0.0, 90.0], [20.0, 170.0]] {
        let body = plate(12.0, seams);
        let one = round(&body, &[ask(&body, A, 5.0)], Proofs::Prove).unwrap();
        let one = round(&one, &[ask(&one, B, 9.0)], Proofs::Prove).unwrap();
        assert_right(&one, [5.0, 9.0], 12.0, &format!("seams {seams:?}"));
    }
}

/// A chamfer on the other foot is a blend the round runs onto; a boss's own wall is none, square to
/// the floor or leaning: a round that reaches a boss with a sharp foot is refused either way.
#[test]
fn a_leaning_wall_is_no_chamfer() {
    let body = plate(30.0, [0.0, 0.0]);
    let cut = BlendAsk {
        edges: vec![foot(&body, A)],
        size: Size::Chamfer(Chamfer::Equal(mm(5.0))),
        section: Section::Chord,
    };
    let one = round(&body, &[cut], Proofs::Prove).unwrap();
    let one = round(&one, &[ask(&one, B, 9.0)], Proofs::Prove).unwrap();
    assert!(
        one.faces()
            .any(|f| matches!(f.surface(), Surface::Torus(_)))
    );
    // B's foot 14 reaches 21.5 from its axis, A's wall stands 20 from it
    for lean in [0.0_f64, 0.5, 6.5] {
        let body = leaning(lean.to_radians(), 30.0);
        let refused = round(&body, &[ask(&body, B, 14.0)], Proofs::Prove);
        assert!(
            matches!(refused, Err(InsertError::TooLarge { .. })),
            "{lean}: {refused:?}"
        );
    }
}

/// A plate from `x` -40 to `long`, 24 wide and 10 high, with `A`, `B` and the boss `more` on it.
fn with_a_third(long: f64, more: [f64; 2]) -> Brep {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let size = [long + 40.0, 24.0, 10.0].map(mm);
    let block = made::block(&at(-40.0, -12.0, 0.0), size, &doc).unwrap();
    [A, B, more].into_iter().fold(block.body, |body, [x, r]| {
        let boss = made::cylinder(&at(x, 0.0, 10.0), mm(r), mm(20.0), &doc).unwrap();
        with_cx(Proofs::Prove, |cx| {
            boolean(&body, &boss.body, BooleanOp::Union, cx)
        })
        .unwrap()
        .body
    })
}

/// Two feet that meet and a third one elsewhere on the same floor, inside it or past its sides: it adds
/// its own ring, in one pick (in any order) as one by one.
#[test]
fn a_third_foot_elsewhere_is_no_part_of_the_meeting() {
    let c = [65.0, 5.0];
    let body = with_a_third(90.0, c);
    let plain = vol(&body);
    let pair = part(A, 5.0, B, 9.0, 12.0) + part(B, 9.0, A, 5.0, 12.0);
    for size in [4.0, 9.0] {
        let alone = vol(&round(&body, &[ask(&body, c, size)], Proofs::Prove).unwrap()) - plain;
        let asks = [ask(&body, A, 5.0), ask(&body, B, 9.0), ask(&body, c, size)];
        let mut one = body.clone();
        for (boss, r) in [(A, 5.0), (c, size), (B, 9.0)] {
            one = round(&one, &[ask(&one, boss, r)], Proofs::Prove).unwrap();
        }
        let mut turned = asks.clone();
        turned.rotate_right(1);
        for (got, how) in [
            (one, "one by one"),
            (round(&body, &asks, Proofs::Prove).unwrap(), "at once"),
            (round(&body, &turned, Proofs::Prove).unwrap(), "third first"),
        ] {
            let class = with_cx(Proofs::Prove, |cx| {
                scx_check::check(&got, cx, Scope::Full).unwrap().class
            });
            assert_eq!(class, Class::Solid, "{size} {how}");
            let (got, want) = (vol(&got), plain + pair + alone);
            assert!((got - want).abs() < 1e-4, "{size} {how}: {got} for {want}");
        }
    }
}

/// Two rings that have nothing to do with each other, each past the sides of its own floor or of one they
/// share: in one pick each adds what it adds alone.
#[test]
fn two_rounds_past_their_floors_sides_that_do_not_meet_add_up() {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    for step in [0.0, 4.0] {
        // the plate's far half `step` higher, a boss on each
        let low = made::block(&at(-44.0, -12.0, 0.0), [44.0, 24.0, 10.0].map(mm), &doc).unwrap();
        let size = [44.0, 24.0, 10.0 + step].map(mm);
        let high = made::block(&at(0.0, -12.0, 0.0), size, &doc).unwrap();
        let one = made::cylinder(&at(-22.0, 0.0, 10.0), mm(10.0), mm(20.0), &doc).unwrap();
        let two = made::cylinder(&at(22.0, 0.0, 10.0 + step), mm(7.5), mm(20.0), &doc).unwrap();
        let body = [high.body, one.body, two.body]
            .iter()
            .fold(low.body, |body, more| {
                with_cx(Proofs::Prove, |cx| {
                    boolean(&body, more, BooleanOp::Union, cx)
                })
                .unwrap()
                .body
            });
        let foot = |x: f64, z: f64, radius: f64, r: f64| BlendAsk {
            edges: body
                .edges()
                .filter(|e| {
                    matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                        if (c.radius().mm() - radius).abs() < 1e-9
                            && c.frame().origin().distance(Point3::new(x, 0.0, z)) < 1e-9)
                })
                .map(scx_brep::Edge::id)
                .collect(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let asks = [
            foot(-22.0, 10.0, 10.0, 6.0),
            foot(22.0, 10.0 + step, 7.5, 9.0),
        ];
        let plain = vol(&body);
        let alone: f64 = asks
            .iter()
            .map(|a| vol(&round(&body, core::slice::from_ref(a), Proofs::Prove).unwrap()) - plain)
            .sum();
        let both = round(&body, &asks, Proofs::Prove).unwrap();
        let class = with_cx(Proofs::Prove, |cx| {
            scx_check::check(&both, cx, Scope::Full).unwrap().class
        });
        assert_eq!(class, Class::Solid, "{step}");
        let (got, want) = (vol(&both), plain + alone);
        assert!((got - want).abs() < 1e-6, "{step}: {got} for {want}");
    }
}

/// Both feet in many arcs: the same body.
#[test]
fn feet_split_into_many_arcs_meet_as_whole_ones_do() {
    let mut body = plate(12.0, [0.0, 0.0]);
    let mut arcs = [vec![foot(&body, A)], vec![foot(&body, B)]];
    for own in &mut arcs {
        for _ in 0..7 {
            // the longest arc is halved
            let length = |e: &EdgeId| match body.edge(*e).unwrap().shape() {
                EdgeShape::Curve { interval, .. } => interval.length(),
                EdgeShape::Collapsed => 0.0,
            };
            let at = own.iter().copied();
            let e = at.max_by(|a, b| length(a).total_cmp(&length(b))).unwrap();
            let EdgeShape::Curve { interval, .. } = body.edge(e).unwrap().shape() else {
                panic!("{e:?}");
            };
            let t = interval.mid();
            let split =
                with_cx(Proofs::Prove, |cx| scx_local::split_edge(&body, e, t, cx)).unwrap();
            let scx_local::SplitAt::Made { edge, .. } = split.at else {
                panic!("{e:?} not split");
            };
            own.push(edge);
            body = split.done.body;
        }
    }
    let of = |edges: &[EdgeId], r: f64| BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let asks = [of(&arcs[0], 5.0), of(&arcs[1], 9.0)];
    // the arcs of one foot make one round, under one of them
    let round = |body: &Brep, asks: &[BlendAsk]| {
        with_cx(Proofs::Prove, |cx| {
            blend_with(body, asks, &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body
    };
    let both = round(&body, &asks);
    assert_right(&both, [5.0, 9.0], 12.0, "at once");
    let one = round(&round(&body, &asks[..1]), &asks[1..]);
    assert_right(&one, [5.0, 9.0], 12.0, "A first");
}

/// Blocks 10 high from `z` 0, each `[x0, x1, y0, y1]`, joined, with straight bosses `[x, y, radius]` 20
/// high on them.
fn joined(blocks: &[[f64; 4]], bosses: &[[f64; 3]]) -> Brep {
    let doc = Document::default();
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let blocks = blocks.iter().map(|&[x0, x1, y0, y1]| {
        let size = [x1 - x0, y1 - y0, 10.0].map(mm);
        made::block(&at(x0, y0, 0.0), size, &doc).unwrap().body
    });
    let bosses = bosses.iter().map(|&[x, y, r]| {
        let on = at(x, y, 10.0);
        made::cylinder(&on, mm(r), mm(20.0), &doc).unwrap().body
    });
    let all: Vec<Brep> = blocks.chain(bosses).collect();
    all.into_iter()
        .reduce(|body, more| {
            with_cx(Proofs::Prove, |cx| {
                boolean(&body, &more, BooleanOp::Union, cx)
            })
            .unwrap()
            .body
        })
        .unwrap()
}

/// The feet `[x, y, radius, round]` rounded one after the other.
fn in_turn(body: &Brep, feet: &[[f64; 4]]) -> Result<Brep, InsertError> {
    feet.iter()
        .try_fold(body.clone(), |body, &[x, y, radius, r]| {
            let foot = body.edges().find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                if (c.radius().mm() - radius).abs() < 1e-9
                    && c.frame().origin().distance(Point3::new(x, y, 10.0)) < 1e-9)
            });
            let ask = BlendAsk {
                edges: vec![foot.unwrap().id()],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            round(&body, &[ask], Proofs::Prove)
        })
}

/// Two feet rounded before, `b` and `c`, whose contact lines cross on the floor: a third round that runs
/// onto `b` alone gives the same body as with it made first, out on the floor, with `c` over the plate's
/// side, and with a tab of the plate hidden under `c`.
#[test]
fn a_round_onto_one_of_two_feet_that_meet_leaves_the_other_alone() {
    let a = [-15.0, 0.0, 10.0, 9.0];
    let b = [15.0, 0.0, 7.5, 6.0];
    let wide: &[[f64; 4]] = &[[-40.0, 60.0, -40.0, 40.0]];
    let side: &[[f64; 4]] = &[[-40.0, 60.0, -28.0, 28.0]];
    let tab: &[[f64; 4]] = &[[-40.0, 60.0, -28.0, 28.0], [28.0, 32.0, -31.0, -20.0]];
    for (what, blocks, c) in [
        ("out on the floor", wide, [39.0, 0.0, 7.5, 6.0]),
        ("over the side", side, [30.0, -19.0, 7.5, 6.0]),
        ("over a tab", tab, [30.0, -19.0, 7.5, 6.0]),
    ] {
        let body = joined(blocks, &[a, b, c].map(|[x, y, r, _]| [x, y, r]));
        let first = in_turn(&body, &[a, b, c]).unwrap_or_else(|e| panic!("{what}, a first: {e}"));
        let last = in_turn(&body, &[b, c, a]).unwrap_or_else(|e| panic!("{what}, a last: {e}"));
        for x in [&first, &last] {
            let class = with_cx(Proofs::Prove, |cx| {
                scx_check::check(x, cx, Scope::Full).unwrap().class
            });
            assert_eq!(class, Class::Solid, "{what}");
        }
        let (got, want) = (vol(&last), vol(&first));
        assert!((got - want).abs() < 1e-6, "{what}: {got} for {want}");
    }
}

/// The upright plane faces of `body` with a corner that `of` takes, by where it is and the face's normal, each
/// cut in two along the planes `z = level + slope * (x + y + 5)`, one after the other.
fn divided(body: &Brep, cuts: &[[f64; 2]], of: impl Fn(Point3, Vec3) -> bool) -> Brep {
    use scx_num::frame::Sense::{Forward, Reversed};
    let doc = Document::default();
    let mut body = body.clone();
    for &[level, slope] in cuts {
        let height = |p: Point3| p.z - level - slope * (p.x - 7.0 + p.y + 12.0);
        let mut faces = Vec::new();
        let mut at = std::collections::BTreeMap::new();
        for f in body.faces() {
            let Surface::Plane(p) = f.surface() else {
                continue;
            };
            let n = Vec3::from(p.frame().z());
            if n.z.abs() > 1e-8 || !f.uses().any(|u| of(u.start().point(), n)) {
                continue;
            }
            let mut met = Vec::new();
            for u in f.uses() {
                let ends = [u.edge().start().point(), u.edge().end().point()];
                let [a, b] = ends.map(height);
                let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                    panic!()
                };
                if a * b < 0.0 {
                    let t = if let Curve::Line(_) = curve {
                        // the parameter whose height is the level's to the bit, where there is one
                        let t = interval.min() + interval.length() * a / (a - b);
                        let near = (0..32).scan((t, t), |(lo, hi), _| {
                            let now = [*lo, *hi];
                            (*lo, *hi) = (lo.next_down(), hi.next_up());
                            Some(now)
                        });
                        near.flatten()
                            .find(|t| height(curve.point(*t)) == 0.0)
                            .unwrap_or(t)
                    } else {
                        let (mut lo, mut hi) = (interval.min(), interval.max());
                        for _ in 0..80 {
                            let mid = 0.5 * (lo + hi);
                            if height(curve.point(mid)) * a > 0.0 {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        lo
                    };
                    met.push((u.edge().id(), t));
                }
            }
            if met.len() == 2 {
                faces.push(f.id());
                at.extend(met);
            }
        }
        assert!(!faces.is_empty(), "nothing cut at {level}");
        let mut draft = body.edit();
        for (e, t) in at {
            draft.split_edge(e, t).unwrap();
        }
        for id in faces {
            let face = draft.face(id).unwrap();
            let on: Vec<_> = face
                .uses()
                .enumerate()
                .filter_map(|(i, u)| {
                    let v = u.start().unwrap();
                    (height(v.point()).abs() < 1e-9).then_some((i, v.point(), v.id()))
                })
                .collect();
            let [(i, p, v), (j, q, w)] = on[..] else {
                panic!("{} on the cut", on.len())
            };
            let mut keep = face.record().clone();
            let e = draft
                .add_edge(scx_brep::EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(scx_curve::Line::through(p, q).unwrap()),
                        interval: scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
                    },
                    [v, w],
                ))
                .unwrap();
            let edges = draft
                .exact_loop(&keep.surface, &[(e, Forward), (e, Reversed)], &doc)
                .unwrap()
                .into_record();
            let mut other = keep.clone();
            other.loops[0].uses = keep.loops[0].uses.drain(i..j).collect();
            keep.loops[0].uses.insert(i, edges.uses[0].clone());
            other.loops[0].uses.push(edges.uses[1].clone());
            draft.edit_face(id, |f| f.loops = keep.loops).unwrap();
            draft.add_face(other).unwrap();
        }
        body = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    }
    body
}

/// The plate 80 x 21 with a tab from `x` 5 to `end` at its side, the far side of the tab cut off aslant, so that
/// a round on the boss at 15 sees every side of the tab from within; with the bosses of radius `a` at -12 and
/// `b` at 15.
fn tabbed(end: f64, [a, b]: [f64; 2]) -> Brep {
    let blocks = [[-40.0, 40.0, -10.5, 10.5], [5.0, end, -12.5, -8.0]];
    let body = joined(&blocks, &[[-12.0, 0.0, a], [15.0, 0.0, b]]);
    let aslant = Vec3::new(-1.0, -1.0, 0.0);
    let on = Frame::new(Point3::new(end, -10.5, -1.0), Vec3::Z, aslant).unwrap();
    let cut = made::block(&on, [8.0, 8.0, 12.0].map(mm), &Document::default()).unwrap();
    with_cx(Proofs::Prove, |cx| {
        boolean(&body, &cut.body, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body
}

/// A tab of the plate wholly under `b`'s round, so that no rim of the floor shows it: a round that runs onto
/// `b`'s builds where it stays clear of the tab, and is refused where it reaches over it, however the tab's
/// walls are divided. The plate's side carried on under `b`'s round would cut it short there: at 13 by
/// 0.084531, at 14 by 0.393756 (29688.875704 for 29689.269460), from the heights of the two rings
/// integrated over the tab.
#[test]
fn a_tab_hidden_under_the_other_round_is_not_lost() {
    let b = [15.0, 0.0, 7.5, 9.0];
    let a = |r: f64| [-12.0, 0.0, 10.0, r];
    let any = |p: Point3, _: Vec3| p.y < -10.51;
    let one_wall = |p: Point3, n: Vec3| p.y < -10.51 && n.x.abs() < 0.1;
    // (level, slope) of each cut: over the floor, under it, at it, aslant, and many
    let many: Vec<[f64; 2]> = (1..9).map(|k| [10.0 + 1e-3 * f64::from(k), 0.0]).collect();
    let plain = in_turn(&tabbed(9.0, [10.0, 7.5]), &[b]).unwrap();
    assert!(
        (vol(&plain) - 27_621.987_354_7).abs() < 1e-6,
        "{}",
        vol(&plain)
    );
    let bodies = [
        ("whole", plain.clone()),
        ("once", divided(&plain, &[[10.001, 0.0]], any)),
        (
            "twice",
            divided(&plain, &[[10.001, 0.0], [10.002, 0.0]], any),
        ),
        ("eight times", divided(&plain, &many, any)),
        (
            "aslant",
            divided(&plain, &[[10.002, 2e-4], [10.004, -2e-4]], any),
        ),
        (
            "through the floor",
            divided(&plain, &[[10.0, 2e-4], [9.99, 1e-3]], any),
        ),
        (
            "at the floor",
            divided(&plain, &[[10.0, 0.0], [10.001, 0.0]], any),
        ),
        (
            "one wall",
            divided(&plain, &[[10.001, 0.0], [10.002, 0.0]], one_wall),
        ),
        ("long", in_turn(&tabbed(10.0, [10.0, 7.5]), &[b]).unwrap()),
    ];
    for (what, body) in &bodies {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for r in [13.0, 14.0] {
                let over = turned_on(body, a(r), proofs).map(|x| vol(&x));
                // the long tab is met by both; the short one from 12.6 on
                assert!(
                    matches!(over, Err(InsertError::TooLarge { .. })),
                    "{what} {r} {proofs:?}: {over:?}"
                );
            }
            let clear = turned_on(body, a(9.0), proofs).unwrap();
            let want = if *what == "long" {
                28_557.614_961_6
            } else {
                28_536.283_812_3
            };
            assert!(
                (vol(&clear) - want).abs() < 1e-5,
                "{what} {proofs:?}: {}",
                vol(&clear)
            );
        }
    }
}

/// The foot `[x, y, radius, round]` rounded.
fn turned_on(
    body: &Brep,
    [x, y, radius, r]: [f64; 4],
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let foot = body.edges().find(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
            if (c.radius().mm() - radius).abs() < 1e-9
                && c.frame().origin().distance(Point3::new(x, y, 10.0)) < 1e-9)
    });
    let ask = BlendAsk {
        edges: vec![foot.unwrap().id()],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    round(body, &[ask], proofs)
}

/// The same with the tab under the wide boss's round and the narrow one rounded second.
#[test]
fn a_tab_hidden_under_the_wide_round_is_not_lost() {
    let first = in_turn(&tabbed(9.0, [7.5, 10.0]), &[[15.0, 0.0, 10.0, 7.0]]).unwrap();
    let cuts = [[10.001, 0.0], [10.002, 0.0], [10.004, 2e-4]];
    let split = divided(&first, &cuts, |p, _| p.y < -10.51);
    for body in [&first, &split] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let clear = turned_on(body, [-12.0, 0.0, 7.5, 9.0], proofs).unwrap();
            assert!(
                (vol(&clear) - 28_196.363_147).abs() < 1e-5,
                "{}",
                vol(&clear)
            );
            let over = turned_on(body, [-12.0, 0.0, 7.5, 15.5], proofs).map(|x| vol(&x));
            assert!(
                matches!(over, Err(InsertError::TooLarge { .. })),
                "{over:?}"
            );
        }
    }
}

/// The plate's own side divided under the floor, and drilled below the floor, is still the side carried
/// on: the second round builds the same.
#[test]
fn a_side_divided_under_the_floor_is_still_the_side() {
    let body = joined(
        &[[-40.0, 40.0, -12.0, 12.0]],
        &[[-15.0, 0.0, 10.0], [15.0, 0.0, 7.5]],
    );
    let first = turned_on(&body, [-15.0, 0.0, 10.0, 5.0], Proofs::Prove).unwrap();
    let second = |b: &Brep, proofs| vol(&turned_on(b, [15.0, 0.0, 7.5, 13.0], proofs).unwrap());
    let want = second(&first, Proofs::Prove);
    let side = |p: Point3, n: Vec3| n.y < -0.9 && p.y < -11.9;
    for cuts in [
        &[[9.999, 0.0]][..],
        &[[9.999, 0.0], [9.998, 0.0], [9.997, 0.0]],
        &[[9.0, 0.0], [9.9999, 0.0]],
        &[[9.9, 1e-3], [9.5, 0.0]],
    ] {
        let split = divided(&first, cuts, side);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = second(&split, proofs);
            assert!((got - want).abs() < 1e-6, "{cuts:?}: {got} for {want}");
        }
    }
    let doc = Document::default();
    let on = Frame::new(Point3::new(-2.0, -13.0, 4.0), Vec3::Y, Vec3::X).unwrap();
    let hole = made::cylinder(&on, mm(2.0), mm(26.0), &doc).unwrap().body;
    let drilled = with_cx(Proofs::Prove, |cx| {
        boolean(&first, &hole, BooleanOp::Subtract, cx)
    });
    let got = second(&drilled.unwrap().body, Proofs::Prove);
    assert!((got - want + PI * 4.0 * 24.0).abs() < 1e-5, "{got}");
}

/// A pocket from below whose top lies in the first round, wholly under it.
fn pocketed() -> Brep {
    let body = in_turn(&tabbed(9.0, [10.0, 7.5]), &[[15.0, 0.0, 7.5, 9.0]]).unwrap();
    let on = Frame::new(Point3::new(4.0, -2.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let cut = made::block(&on, [2.5, 4.0, 11.3].map(mm), &Document::default()).unwrap();
    with_cx(Proofs::Prove, |cx| {
        boolean(&body, &cut.body, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body
}

/// The pocket shows on no rim of the floor. A round that reaches over it is refused, also where all its walls
/// are divided midway between the floor and the highest edge under it, a remote one, or next to that height.
#[test]
fn a_pocket_split_at_the_level_of_the_section() {
    let body = pocketed();
    let a = |r: f64| [-12.0, 0.0, 10.0, r];
    let want = vol(&turned_on(&body, a(2.0), Proofs::Prove).unwrap());
    let d = 1.0 / 131_072.0; // under the resolution, and twice it is over it
    let pocket = |p: Point3, _: Vec3| p.y.abs() < 2.1 && p.x > 3.9 && p.x < 6.6;
    let remote = |p: Point3, n: Vec3| p.x < -39.0 && n.x < -0.9;
    let far = divided(&body, &[[10.0 - 2.0 * d, 0.0]], remote);
    for (what, b) in [
        ("whole", body.clone()),
        ("remote only", far.clone()),
        ("at the level", divided(&far, &[[10.0 - d, 0.0]], pocket)),
        ("above", divided(&far, &[[10.0 - 0.5 * d, 0.0]], pocket)),
        ("below", divided(&far, &[[10.0 - 1.5 * d, 0.0]], pocket)),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let clear = vol(&turned_on(&b, a(2.0), proofs).unwrap());
            assert!(
                (clear - want).abs() < 1e-6,
                "{what} {proofs:?}: {clear} for {want}"
            );
            let over = turned_on(&b, a(9.0), proofs).map(|x| vol(&x));
            assert!(
                matches!(over, Err(InsertError::TooLarge { .. })),
                "{what} {proofs:?}: {over:?}"
            );
        }
    }
}

/// The plate's side runs up under the first round, to an arch: divided over the floor too, it is the side
/// carried on.
#[test]
fn a_side_divided_over_the_floor_is_still_the_side() {
    let body = joined(
        &[[-40.0, 40.0, -12.0, 12.0]],
        &[[-15.0, 0.0, 10.0], [15.0, 0.0, 7.5]],
    );
    let first = turned_on(&body, [-15.0, 0.0, 10.0, 5.0], Proofs::Prove).unwrap();
    let second = |b: &Brep, proofs| turned_on(b, [15.0, 0.0, 7.5, 13.0], proofs).map(|x| vol(&x));
    let want = second(&first, Proofs::Prove).unwrap();
    let arch = first.edges().find_map(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let top = curve.point(interval.mid());
        (top.y < -11.9 && top.z > 10.05).then_some((e.id(), interval.mid(), top.z))
    });
    let (arch, middle, top) = arch.unwrap();
    let halved = with_cx(Proofs::Prove, |cx| {
        scx_local::split_edge(&first, arch, middle, cx)
    });
    let halved = halved.unwrap().done.body;
    let side = |p: Point3, n: Vec3| n.y < -0.9 && p.y < -11.9;
    for part in [0.25, 0.5] {
        let split = divided(&halved, &[[10.0 + part * (top - 10.0), 0.0]], side);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = second(&split, proofs).unwrap();
            assert!(
                (got - want).abs() < 1e-6,
                "{part} {proofs:?}: {got} for {want}"
            );
        }
    }
}
