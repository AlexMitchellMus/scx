// Written for solidcorex. Apache-2.0.
//! SH3: the development's core, judged against closed forms: the L bracket's bend deduction
//! (each flange `θ (R + K T)` past the other's tangent line, `2 x setback` less than the outside
//! lengths add to), the hem's anchors (a zone at its tangent lines), the roll at its neutral
//! radius, the cone's sector, and the ring of bends' mismatch. The pin's `develop/tests.rs`
//! cases are the fixtures; each number is recomputed from the closed form in its test's doc.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};

use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_sheetmetal::{
    Aim, Anchor, Bend, BendMap, BendRule, BendSide, Corner, CornerRelief, Cut, Datum, Development,
    Joint, JointFrame, JointId, JointKind, Lap, Material, Outline, Panel, PanelId, Refusal, Relief,
    Rigid2, Rip, RollNeutral, Seg, Sheet, SheetCause, SheetError, SheetParts, Side, Surface, Tail,
    ZoneEnds, develop,
};

const T: f64 = 2.0;
const R: f64 = 2.0;
const K: f64 = 0.5;

fn len(mm: f64) -> Length {
    Length::from_mm(mm)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Outline {
    let c = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Seg::Line {
            start: c[i],
            end: c[(i + 1) % 4],
        })
        .collect();
    Outline::new(segs, Vec::new()).unwrap()
}

fn plane(name: &str, region: Outline) -> Panel {
    Panel {
        name: name.into(),
        surface: Surface::Plane,
        region: Some(region),
    }
}

fn anchor(panel: u32, origin: Point2, dir: Vec2) -> Anchor {
    Anchor {
        panel: PanelId::new(panel),
        origin,
        dir,
    }
}

/// A bend of radius `R` toward the material, its zone's ends `span` along both edges.
fn bend(angle: f64, datum: Datum, span: (f64, f64)) -> Bend {
    Bend {
        angle,
        radius: len(R),
        side: BendSide::TowardMaterial,
        datum,
        ends: ZoneEnds {
            length: len(span.1),
            near: span,
            far: span,
        },
        tails: (Tail::Keep, Tail::Trim),
        relief: (Relief::None, Relief::None),
    }
}

fn sheet(parts: SheetParts) -> Sheet {
    Sheet::new(
        len(T),
        BendRule::new(K).unwrap(),
        RollNeutral::default(),
        parts,
    )
    .unwrap()
}

fn at_origin(panel: u32) -> Vec<(PanelId, Rigid2)> {
    vec![(PanelId::new(panel), Rigid2::IDENTITY)]
}

fn laid(sheet: &Sheet, anchors: &[(PanelId, Rigid2)]) -> Development {
    develop(sheet, anchors, Aim::default()).expect("laid out")
}

fn bounds(o: &Outline) -> Extent2d {
    o.outer()
        .iter()
        .map(|s| s.hull().unwrap())
        .reduce(Extent2d::union)
        .unwrap()
}

/// The flange's own chart: turned and shifted off the base's, so that nothing lines up by luck.
fn flange_chart() -> Rigid2 {
    let (s, c) = (1.1_f64.sin(), 1.1_f64.cos());
    Rigid2::onto(
        p(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        p(7.0, -3.0),
        Vec2::new(c, s),
    )
    .unwrap()
}

/// A base 100 x 60 and a flange 100 x 20 drawn in its own chart, joined along the base's x axis.
fn bracket_parts(b: Bend) -> SheetParts {
    let chart = flange_chart();
    SheetParts {
        panels: vec![
            plane("base", rect(0.0, 0.0, 100.0, 60.0)),
            plane("flange", chart.outline(&rect(0.0, -20.0, 100.0, 0.0))),
        ],
        joints: vec![Joint {
            a: anchor(0, p(0.0, 0.0), Vec2::new(1.0, 0.0)),
            b: anchor(
                1,
                chart.point(p(0.0, 0.0)),
                chart.vector(Vec2::new(1.0, 0.0)),
            ),
            kind: JointKind::Bend(b),
        }],
        ..SheetParts::default()
    }
}

fn bracket(b: Bend) -> Sheet {
    sheet(bracket_parts(b))
}

/// The neutral arc of a quarter turn at radius `R`: `π/2 (R + K T)`.
fn ba() -> f64 {
    FRAC_PI_2 * (R + K * T)
}

#[test]
fn a_rigid_motion_moves_every_kind_exactly_and_undoes() {
    let m = Rigid2::new(0.7, Vec2::new(3.0, -2.0)).unwrap();
    let segs = [
        Seg::Line {
            start: p(1.0, 2.0),
            end: p(4.0, -1.0),
        },
        Seg::Arc {
            centre: p(0.0, 0.0),
            start: p(1.0, 0.0),
            end: p(0.0, 1.0),
            sense: Sense::Reversed,
        },
        Seg::Conic {
            start: p(1.0, 0.0),
            apex: p(1.0, 1.0),
            end: p(0.0, 1.0),
            weight: 0.3,
        },
        Seg::Cubic {
            points: [p(0.0, 0.0), p(1.0, 2.0), p(2.0, -1.0), p(3.0, 0.0)],
        },
        Seg::Bezier {
            points: vec![
                p(0.0, 0.0),
                p(1.0, 1.0),
                p(2.0, 0.0),
                p(3.0, 1.0),
                p(4.0, 0.0),
            ],
        },
    ];
    for s in &segs {
        let moved = m.seg(s);
        // Each control point moves as the point does; an arc's sense and a conic's weight stay.
        for (a, b) in s.control_points().iter().zip(moved.control_points().iter()) {
            assert!(m.point(*a).distance(*b) == 0.0, "{s:?}");
        }
        match (s, &moved) {
            (Seg::Arc { sense: a, .. }, Seg::Arc { sense: b, .. }) => assert_eq!(a, b),
            (Seg::Conic { weight: a, .. }, Seg::Conic { weight: b, .. }) => assert_eq!(a, b),
            (Seg::Line { .. }, Seg::Line { .. })
            | (Seg::Cubic { .. }, Seg::Cubic { .. })
            | (Seg::Bezier { .. }, Seg::Bezier { .. }) => {}
            _ => panic!("kind changed: {s:?} {moved:?}"),
        }
    }
    let round = m.then(&m.inverse());
    assert!(round.angle().abs() < 1e-15 && round.shift().length() < 1e-15);
    assert!(close(m.angle(), 0.7));
    let onto = Rigid2::onto(
        p(1.0, 1.0),
        Vec2::new(0.0, 2.0),
        p(5.0, 5.0),
        Vec2::new(-3.0, 0.0),
    )
    .unwrap();
    assert!(onto.point(p(1.0, 1.0)).distance(p(5.0, 5.0)) < 1e-15);
    assert!(close(onto.angle(), FRAC_PI_2));
    assert!(Rigid2::new(f64::NAN, Vec2::ZERO).is_none());
    assert!(Rigid2::onto(p(0.0, 0.0), Vec2::ZERO, p(0.0, 0.0), Vec2::new(1.0, 0.0)).is_none());
}

/// The L bracket at its sharp, a quarter turn at `R` 2, `T` 2, K ½: the setback is
/// `(R + T) tan(π/4)` = 4 and the zone `π/2 x 3` wide, so the flange starts `4 − BA + 4` past
/// the base's line: the bend deduction is `2 x 4 − BA`. The zone runs from the base's tangent
/// line (4 inside it) a whole `BA` across, 100 long. The base keeps its tail, so its trim runs
/// from its tangent line past the sharp; the flange trims its own, past both of its ends.
#[test]
fn the_l_bracket_lays_out_by_its_bend_deduction() {
    let dev = laid(
        &bracket(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0))),
        &at_origin(0),
    );
    let ba = ba();
    assert_eq!(dev.pieces(), [vec![PanelId::new(0), PanelId::new(1)]]);
    assert_eq!(dev.anchored(), 1);
    let flange = bounds(&dev.panel(PanelId::new(1)).unwrap().outline);
    assert!(close(flange.y_max(), 8.0 - ba), "{flange:?}");
    assert!(close(flange.y_min(), 8.0 - ba - 20.0), "{flange:?}");
    assert!(
        close(flange.x_min(), 0.0) && close(flange.x_max(), 100.0),
        "{flange:?}"
    );

    let [zone] = dev.zones() else {
        panic!("{:?}", dev.zones())
    };
    assert_eq!(zone.joint, JointId::new(0));
    assert_eq!(zone.panels, [PanelId::new(0), PanelId::new(1)]);
    let z = bounds(&zone.region);
    assert!(close(z.y_max(), 4.0) && close(z.y_min(), 4.0 - ba), "{z:?}");
    assert!(close(zone.region.area().value, 100.0 * ba));

    let base: Vec<_> = dev
        .trims()
        .iter()
        .filter(|t| t.panel.index() == 0)
        .collect();
    let flange_trims: Vec<_> = dev
        .trims()
        .iter()
        .filter(|t| t.panel.index() == 1)
        .collect();
    let ([base], [flange_trim]) = (base.as_slice(), flange_trims.as_slice()) else {
        panic!("{:?}", dev.trims())
    };
    let b = bounds(&base.region);
    assert!(close(b.y_max(), 4.0) && b.y_min() < 0.0, "{b:?}");
    let f = bounds(&flange_trim.region);
    assert!(
        f.x_min() < 0.0 && f.x_max() > 100.0 && close(f.y_min(), 4.0 - ba),
        "{f:?}"
    );
    assert!(dev.loops().is_empty());
    assert_eq!(dev.deviation(), 0.0);
}

/// Laid out from either panel, the bracket is the same flat: the base placed from the flange is
/// the flange placed from the base, undone.
#[test]
fn a_bracket_lays_out_the_same_from_either_panel() {
    let s = bracket(bend(1.2, Datum::Sharp, (10.0, 90.0)));
    let from_base = laid(&s, &at_origin(0));
    let from_flange = laid(&s, &at_origin(1));
    let f = from_base.placement(PanelId::new(1)).unwrap();
    let b = from_flange.placement(PanelId::new(0)).unwrap();
    let round = f.then(&b);
    assert!(
        round.angle().abs() < 1e-12 && round.shift().length() < 1e-12,
        "{round:?}"
    );
    assert_eq!(
        from_flange.placement(PanelId::new(1)),
        Some(Rigid2::IDENTITY)
    );
}

/// A hem anchored at its tangent lines: the zone starts on the base's line and the flange's
/// starts `π (R + K T)` past it, `R` 0.01.
#[test]
fn a_hem_starts_its_flange_one_neutral_half_turn_on() {
    let mut b = bend(PI, Datum::Tangent, (0.0, 100.0));
    b.radius = len(0.01);
    let dev = laid(&bracket(b.clone()), &at_origin(0));
    let flange = bounds(&dev.panel(PanelId::new(1)).unwrap().outline);
    assert!(close(flange.y_max(), -PI * (0.01 + K * T)), "{flange:?}");
    let z = bounds(&dev.zones()[0].region);
    assert!(
        close(z.y_max(), 0.0) && close(z.y_min(), -PI * (0.01 + K * T)),
        "{z:?}"
    );
    // The same half turn at its sharp has no sharp to hold.
    b.datum = Datum::Sharp;
    let rule = BendRule::new(K).unwrap();
    assert!(Sheet::new(len(T), rule, RollNeutral::default(), bracket_parts(b)).is_err());
}

/// A zone whose far edge runs from 0 and its near one from 5, both to 95: a trapezium `BA`
/// high, its sides 90 and 95.
#[test]
fn a_slanted_zone_end_makes_a_trapezium() {
    let mut b = bend(FRAC_PI_2, Datum::Sharp, (5.0, 95.0));
    b.ends.far = (0.0, 95.0);
    let dev = laid(&bracket(b), &at_origin(0));
    assert!(close(
        dev.zones()[0].region.area().value,
        ba() * (90.0 + 95.0) / 2.0
    ));
}

/// The base keeps its tail past a zone 5 to 95 along. With no relief its trim stops at the
/// zone's ends; notched at the start, it runs on past the panel's own start, there being no
/// metal to tear.
#[test]
fn a_notched_end_trims_past_the_panel() {
    let b = bend(FRAC_PI_2, Datum::Sharp, (5.0, 95.0));
    let base_trim = |b: Bend| {
        let dev = laid(&bracket(b), &at_origin(0));
        let t = dev.trims().iter().find(|t| t.panel.index() == 0).unwrap();
        bounds(&t.region)
    };
    let plain = base_trim(b.clone());
    assert!(
        close(plain.x_min(), 5.0) && close(plain.x_max(), 95.0),
        "{plain:?}"
    );
    let mut notched = b;
    notched.relief = (Relief::Notch, Relief::None);
    let n = base_trim(notched);
    assert!(n.x_min() < 0.0 && close(n.x_max(), 95.0), "{n:?}");
}

/// Four walls 100 x 40 joined end to end by quarter bends at their sharps. Laid out from the
/// first, the chain opens flat: the last joint closes it and is reported, its far panel laid
/// four walls on, `4 (40 + BA − 2 x 4)` from where the bend would put it, square to it.
#[test]
fn a_ring_of_bends_reports_its_closing_mismatch() {
    let ring = |n: usize| {
        let joint = |a: u32, b: u32| Joint {
            a: anchor(a, p(100.0, 40.0), Vec2::new(-1.0, 0.0)),
            b: anchor(b, p(100.0, 0.0), Vec2::new(-1.0, 0.0)),
            kind: JointKind::Bend(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0))),
        };
        sheet(SheetParts {
            panels: (0..4)
                .map(|_| plane("", rect(0.0, 0.0, 100.0, 40.0)))
                .collect(),
            joints: [(0, 1), (1, 2), (2, 3), (3, 0)]
                .into_iter()
                .take(n)
                .map(|(a, b)| joint(a, b))
                .collect(),
            ..SheetParts::default()
        })
    };
    let dev = laid(&ring(4), &at_origin(0));
    let [m] = dev.loops() else {
        panic!("{:?}", dev.loops())
    };
    assert_eq!(m.joint, JointId::new(2));
    assert!(close(m.distance, 4.0 * (40.0 + ba() - 8.0)), "{m:?}");
    assert!(m.angle < 1e-12, "{m:?}");
    assert_eq!(dev.zones().len(), 4);
    assert!(laid(&ring(3), &at_origin(0)).loops().is_empty());
}

fn roll(radius: f64, material: Material, length: f64, angle: f64) -> Panel {
    Panel {
        name: "roll".into(),
        surface: Surface::Cylinder {
            radius: len(radius),
            material,
        },
        region: Some(rect(0.0, 0.0, length, angle)),
    }
}

/// Panels 100 long whose seam runs along x: `a`'s at `ya` with its material below, `b`'s at `yb`
/// with its material above.
fn seam(a: u32, ya: f64, b: u32, yb: f64) -> Joint {
    Joint {
        a: anchor(a, p(100.0, ya), Vec2::new(-1.0, 0.0)),
        b: anchor(b, p(100.0, yb), Vec2::new(-1.0, 0.0)),
        kind: JointKind::Seam,
    }
}

/// A floor 40 wide, a quarter roll of radius 30 and a wall 30 wide joined by seams: the roll
/// lays out its neutral arc's length, `π/2` times `r + K T` with the material outside the
/// surface, `r − (1 − K) T` inside it.
#[test]
fn a_roll_lays_out_at_its_neutral_radius() {
    let r = 30.0;
    for (material, neutral) in [
        (Material::Outside, r + K * T),
        (Material::Inside, r - (1.0 - K) * T),
    ] {
        let dev = laid(
            &sheet(SheetParts {
                panels: vec![
                    plane("floor", rect(0.0, 0.0, 100.0, 40.0)),
                    roll(r, material, 100.0, FRAC_PI_2),
                    plane("wall", rect(0.0, 0.0, 100.0, 30.0)),
                ],
                joints: vec![seam(0, 40.0, 1, 0.0), seam(1, FRAC_PI_2, 2, 0.0)],
                ..SheetParts::default()
            }),
            &at_origin(0),
        );
        assert!(dev.loops().is_empty() && dev.zones().is_empty() && dev.trims().is_empty());
        assert_eq!(dev.pieces().len(), 1);
        let wall = bounds(&dev.panel(PanelId::new(2)).unwrap().outline);
        assert!(
            close(wall.y_max(), 40.0 + FRAC_PI_2 * neutral + 30.0),
            "{material:?} {wall:?}"
        );
    }
}

/// A cone of half angle ½ opened along a ruling: a sector of a ring, its arcs about the apex
/// sweeping a whole turn times `sin ½`, at 40 and 90 along the rulings moved out by the neutral
/// surface's `K T / tan ½`. Its rulings stay single lines.
#[test]
fn a_cone_lays_out_as_a_sector_at_its_neutral_radii() {
    let half: f64 = 0.5;
    let sweep = TAU * half.sin();
    let dev = laid(
        &sheet(SheetParts {
            panels: vec![Panel {
                name: "hopper".into(),
                surface: Surface::Cone {
                    half_angle: half,
                    material: Material::Outside,
                },
                region: Some(rect(40.0, 0.0, 90.0, TAU)),
            }],
            ..SheetParts::default()
        }),
        &at_origin(0),
    );
    let flat = &dev.panel(PanelId::new(0)).unwrap().outline;
    let d = K * T / half.tan();
    let arcs: Vec<(f64, f64)> = flat
        .outer()
        .iter()
        .filter_map(|s| match *s {
            Seg::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (u, v) = (start - centre, end - centre);
                let turn = (u.x * v.y - u.y * v.x).atan2(u.dot(v));
                let turn = match sense {
                    Sense::Forward => turn.rem_euclid(TAU),
                    Sense::Reversed => -(-turn).rem_euclid(TAU),
                };
                Some((u.length(), turn))
            }
            _ => None,
        })
        .collect();
    assert_eq!(
        flat.outer().len(),
        4,
        "the rulings stay single lines: {flat:?}"
    );
    assert!(
        arcs.iter()
            .any(|&(r, s)| (r - (90.0 + d)).abs() < 1e-12 && (s - sweep).abs() < 1e-12),
        "{arcs:?}"
    );
    assert!(
        arcs.iter()
            .any(|&(r, s)| (r - (40.0 + d)).abs() < 1e-12 && (s + sweep).abs() < 1e-12),
        "{arcs:?}"
    );
}

/// Two half rolls seamed along both edges close a tube, reported as a ring; ripping one seam is
/// SH4's.
#[test]
fn a_tube_of_rolls_reports_its_ring() {
    let mut parts = SheetParts {
        panels: vec![
            roll(25.0, Material::Inside, 100.0, PI),
            roll(25.0, Material::Inside, 100.0, PI),
        ],
        joints: vec![seam(0, PI, 1, 0.0), seam(1, PI, 0, 0.0)],
        ..SheetParts::default()
    };
    let dev = laid(&sheet(parts.clone()), &at_origin(0));
    assert_eq!(dev.loops().len(), 1);
    parts.joints[1].kind = JointKind::Rip(Rip {
        edges: (
            vec![p(100.0, PI), p(0.0, PI)],
            vec![p(100.0, 0.0), p(0.0, 0.0)],
        ),
        curves: (Vec::new(), Vec::new()),
        turns: vec![0.0; 2],
        lap: Lap::Cut(len(0.0), len(0.0)),
    });
    assert_eq!(
        develop(&sheet(parts), &at_origin(0), Aim::default()),
        Err(SheetError::Unsupported(SheetCause::Rip(JointId::new(1))))
    );
}

/// A piece no anchor holds lies beside the held one, `max(10 T, 5)` on, their lowest edges level;
/// with no anchors at all, the piece with the most material keeps the flat frame.
#[test]
fn free_pieces_lie_beside_the_held_ones() {
    let s = sheet(SheetParts {
        panels: vec![
            plane("tab", rect(-3.0, 7.0, 7.0, 17.0)),
            plane("base", rect(0.0, 0.0, 100.0, 60.0)),
        ],
        ..SheetParts::default()
    });
    let dev = laid(&s, &at_origin(1));
    assert_eq!(dev.anchored(), 1);
    assert_eq!(dev.pieces(), [vec![PanelId::new(1)], vec![PanelId::new(0)]]);
    let tab = bounds(&dev.panel(PanelId::new(0)).unwrap().outline);
    assert!(
        close(tab.x_min(), 100.0 + 10.0 * T) && close(tab.y_min(), 0.0),
        "{tab:?}"
    );
    let free = laid(&s, &[]);
    assert_eq!(free.placement(PanelId::new(1)), Some(Rigid2::IDENTITY));
    assert_eq!(free.pieces()[0], [PanelId::new(1)]);
}

/// A cut through the flange is laid out where the flange is.
#[test]
fn a_cut_moves_with_its_panel() {
    let mut parts = bracket_parts(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0)));
    let hole = flange_chart().outline(&rect(40.0, -15.0, 60.0, -5.0));
    parts.cuts = vec![Cut {
        panel: PanelId::new(1),
        region: hole.clone(),
    }];
    let dev = laid(&sheet(parts), &at_origin(0));
    let place = dev.placement(PanelId::new(1)).unwrap();
    assert_eq!(dev.cuts(), [place.outline(&hole)]);
    let b = bounds(&dev.cuts()[0]);
    assert!(
        close(b.y_max(), 8.0 - ba() - 5.0) && close(b.x_min(), 40.0),
        "{b:?}"
    );
}

/// The map under a quarter bend at its sharp, `R` 2, `T` 2, K ½: the panel's surface radius is
/// `R + T` = 4 and the setback 4, so the sharp lands `3 atan(1)` = `3π/4` past the tangent line,
/// half the zone's `3π/2`; each tangent line lands on itself.
#[test]
fn the_bend_map_carries_the_sharp_to_the_zone_middle() {
    let b = bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0));
    let rule = BendRule::new(K).unwrap();
    let map = BendMap::of(&b, len(T), rule).unwrap();
    assert!(close(map.in_zone(4.0), ba() / 2.0));
    assert_eq!(map.in_zone(0.0), 0.0);
    let joint = &bracket_parts(b.clone()).joints[0];
    let frame = JointFrame::from_a(joint, &Rigid2::IDENTITY).unwrap();
    let across = |q: Point2| frame.read(q).1;
    // Each panel's tangent line stays; its sharp, laid flat the setback past that line (on the
    // flange, `BA - 8` across), goes to the zone's middle.
    assert!(close(across(map.carry(&frame, Side::A, p(3.0, 4.0))), -4.0));
    let mid = map.carry(&frame, Side::A, p(3.0, 0.0));
    assert!(close(across(mid), ba() / 2.0 - 4.0) && close(frame.read(mid).0, 3.0));
    assert!(close(
        across(map.carry(&frame, Side::B, frame.at(3.0, ba() - 8.0))),
        ba() / 2.0 - 4.0
    ));
    assert!(close(
        across(map.carry(&frame, Side::B, frame.at(3.0, ba() - 4.0))),
        ba() - 4.0
    ));
    // Along the joint a rate stays; across it at the tangent line it is stretched by 3/4.
    let (_, d) = map.carry_rate(&frame, Side::A, p(3.0, 4.0), Vec2::new(1.0, -1.0));
    assert!(close(d.x, 1.0) && close(d.y, -0.75), "{d:?}");
    let mut hem = b;
    hem.datum = Datum::Tangent;
    assert!(BendMap::of(&hem, len(T), rule).is_none());
}

/// A mitre's cut: at a quarter turn toward the material the panels' metal meets `T + gap/√2`
/// back, away from it `gap/√2`, through a flat panel `gap/2`; back to back (a half turn) the
/// lean is nothing and so is the cut. A plain cut is what it says.
#[test]
fn a_laps_cuts_are_its_closed_forms() {
    let gap = 0.6;
    let miter = Lap::Miter { gap: len(gap) };
    for (turn, want) in [
        (FRAC_PI_2, T + gap / SQRT_2),
        (-FRAC_PI_2, gap / SQRT_2),
        (0.0, gap / 2.0),
        (PI, 0.0),
    ] {
        let (a, b) = miter.cuts(turn, len(T));
        assert!(close(a.mm(), want) && a == b, "{turn}: {a:?} {b:?}");
    }
    assert_eq!(
        Lap::Cut(len(1.0), len(2.0)).cuts(1.0, len(T)),
        (len(1.0), len(2.0))
    );
}

#[test]
fn what_the_layout_cannot_take_is_refused_by_name() {
    let s = bracket(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0)));
    let at = |i| (PanelId::new(i), Rigid2::IDENTITY);
    assert_eq!(
        develop(&s, &[at(5)], Aim::default()),
        Err(SheetError::Refused(Refusal::NoPanel(PanelId::new(5))))
    );
    assert_eq!(
        develop(&s, &[at(1), at(0), at(1)], Aim::default()),
        Err(SheetError::Refused(Refusal::AnchoredTwice(PanelId::new(1))))
    );

    let mut b = bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0));
    b.relief = (Relief::None, Relief::Outline);
    assert_eq!(
        develop(&bracket(b), &at_origin(0), Aim::default()),
        Err(SheetError::Unsupported(SheetCause::Relief(JointId::new(0))))
    );

    let mut parts = bracket_parts(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0)));
    parts.corners = vec![Corner {
        joints: [JointId::new(0), JointId::new(0)],
        relief: CornerRelief::Round,
        size: len(1.0),
    }];
    assert_eq!(
        develop(&sheet(parts), &at_origin(0), Aim::default()),
        Err(SheetError::Unsupported(SheetCause::Corner(0)))
    );

    // The base's side a cubic (straight, but a cubic) reaching into the band of its kept tail.
    let mut parts = bracket_parts(bend(FRAC_PI_2, Datum::Sharp, (0.0, 100.0)));
    let mut outer = rect(0.0, 0.0, 100.0, 60.0).outer().to_vec();
    outer[3] = Seg::Cubic {
        points: [p(0.0, 60.0), p(0.0, 40.0), p(0.0, 20.0), p(0.0, 0.0)],
    };
    parts.panels[0].region = Some(Outline::new(outer, Vec::new()).unwrap());
    assert_eq!(
        develop(&sheet(parts), &at_origin(0), Aim::default()),
        Err(SheetError::Unsupported(SheetCause::CurveInBand {
            joint: JointId::new(0),
            panel: PanelId::new(0),
        }))
    );
}
