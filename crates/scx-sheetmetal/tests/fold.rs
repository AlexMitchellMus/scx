// Written for solidcorex. Apache-2.0.
//! SH5: the fold, judged against closed forms: the L bracket's flange square on its base round
//! an axis the sheet's radius from both, the roll on its cylinder between its neighbours, the
//! cone's flat back to its parameters, the ring of bends closing in space, and folded → flat →
//! folded the identity, through bends and panels, within rounding (the maps are closed-form
//! inverses). The pin's `develop/tests.rs` cases are the fixtures; each number is recomputed
//! from the closed form in its test's doc.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, FRAC_PI_6, PI, TAU};

use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_sheetmetal::{
    Aim, Anchor, Bend, BendRule, BendSide, Datum, Development, Fold, Joint, JointId, JointKind,
    Lap, Material, Outline, Panel, PanelId, Refusal, Relief, Rigid2, Rigid3, Rip, RollNeutral,
    Sheet, SheetError, SheetParts, Surface, Tail, ZoneEnds, develop, fold,
};

const T: f64 = 2.0;
const R: f64 = 2.0;
const K: f64 = 0.5;
/// Rounding on parts some 100 mm across: the maps are closed forms and their inverses.
const TOL: f64 = 1e-9;

fn len(mm: f64) -> Length {
    Length::from_mm(mm)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn lerp(a: Point2, b: Point2, t: f64) -> Point2 {
    a + (b - a) * t
}

fn near3(a: Point3, b: Point3) -> bool {
    a.distance(b) < TOL
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Outline {
    let c = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
    let segs = (0..4)
        .map(|i| Segment::Line {
            start: c[i],
            end: c[(i + 1) % 4],
        })
        .collect();
    Outline::of_segments(segs, Vec::new()).unwrap()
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

/// A quarter bend of radius `R` at its sharp, turned `side`, its zone's ends 0 and 100 along
/// both edges.
fn bend(side: BendSide) -> Bend {
    Bend {
        angle: FRAC_PI_2,
        radius: len(R),
        side,
        datum: Datum::Sharp,
        ends: ZoneEnds {
            length: len(100.0),
            near: (0.0, 100.0),
            far: (0.0, 100.0),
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

fn laid(sheet: &Sheet) -> Development {
    develop(
        sheet,
        &[(PanelId::new(0), Rigid2::IDENTITY)],
        Aim::default(),
    )
    .expect("laid out")
}

/// Folded with panel 0 where it lies.
fn folded(sheet: &Sheet, dev: &Development) -> Fold {
    fold(sheet, dev, &[(PanelId::new(0), Rigid3::IDENTITY)]).expect("folded")
}

fn bounds(o: &Outline) -> Extent2d {
    o.outer()
        .iter()
        .map(|s| s.bounds().unwrap())
        .reduce(Extent2d::union)
        .unwrap()
}

/// A base 100 x 60 and a flange 100 x 20 drawn in its own chart (turned 1.1 and shifted, so
/// that nothing lines up by luck), joined along the base's x axis by `b`.
fn bracket(b: Bend) -> Sheet {
    let (s, c) = (1.1_f64.sin(), 1.1_f64.cos());
    let chart = Rigid2::onto(
        p(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        p(7.0, -3.0),
        Vec2::new(c, s),
    )
    .unwrap();
    sheet(SheetParts {
        panels: vec![
            plane("base", rect(0.0, 0.0, 100.0, 60.0)),
            plane("flange", rect(0.0, -20.0, 100.0, 0.0).moved(&chart)),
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
    })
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

/// A floor 100 x 40, a quarter roll of radius `r` and a wall 100 x 30, joined by seams.
fn floor_roll_wall(r: f64, material: Material) -> Sheet {
    sheet(SheetParts {
        panels: vec![
            plane("floor", rect(0.0, 0.0, 100.0, 40.0)),
            roll(r, material, 100.0, FRAC_PI_2),
            plane("wall", rect(0.0, 0.0, 100.0, 30.0)),
        ],
        joints: vec![seam(0, 40.0, 1, 0.0), seam(1, FRAC_PI_2, 2, 0.0)],
        ..SheetParts::default()
    })
}

/// A surface's first fundamental form is its closed form, and its own points bear it out (the
/// pin's `fold.rs:533`): a parameter line along `u` runs √E per unit, the two ways are square
/// (F = 0), and a line round the axis is a circle of radius √G, whose points half a turn apart
/// lie 2√G apart. A plane's parameters are lengths: [1, 0, 1] at (3, −7). A cylinder of radius
/// 40 runs 1 along its axis and 40 round it per radian: [1, 0, 1600] at (5, 1.2); (5, 0) and
/// (12, 0) lie 7 apart, and (5, 0) and (5, π) 2 · 40 = 80. On a cone at 30° (sine ½), a point 80
/// from the apex along a ruling lies 40 from the axis: [1, 0, 1600] at (80, 1.2); (80, 0) and
/// (100, 0) lie 20 apart, and (80, 0) and (80, π) 80. One 10 from the apex lies 5 from the axis:
/// [1, 0, 25] at (10, 1.2). A depth moves square off the surface by itself.
#[test]
fn a_surfaces_metric_is_its_closed_form() {
    let cylinder = Surface::Cylinder {
        radius: len(40.0),
        material: Material::Inside,
    };
    let cone = Surface::Cone {
        half_angle: FRAC_PI_6,
        material: Material::Outside,
    };
    for (surface, q, want) in [
        (Surface::Plane, p(3.0, -7.0), [1.0, 0.0, 1.0]),
        (cylinder, p(5.0, 1.2), [1.0, 0.0, 1600.0]),
        (cone, p(80.0, 1.2), [1.0, 0.0, 1600.0]),
        (cone, p(10.0, 1.2), [1.0, 0.0, 25.0]),
    ] {
        let got = surface.metric(q);
        assert!(
            got.iter().zip(want).all(|(g, w)| (g - w).abs() < 1e-9),
            "{surface:?} at {q:?}: {got:?} vs {want:?}"
        );
        let su = surface.tangent(q, Vec2::new(1.0, 0.0)).unwrap();
        let sv = surface.tangent(q, Vec2::new(0.0, 1.0)).unwrap();
        assert!(su.dot(*sv).abs() < 1e-12, "{surface:?} at {q:?}");
        let (at, normal) = surface.embed(q, 0.0);
        let (deep, _) = surface.embed(q, T);
        assert!((deep.distance(at) - T).abs() < 1e-12 && normal.dot(*su).abs() < 1e-12);
        assert!((normal.length() - 1.0).abs() < 1e-15);
    }
    let apart = |s: &Surface, a: Point2, b: Point2| s.embed(a, 0.0).0.distance(s.embed(b, 0.0).0);
    for (s, a, b, want) in [
        (&cylinder, p(5.0, 0.0), p(12.0, 0.0), 7.0),
        (&cylinder, p(5.0, 0.0), p(5.0, PI), 80.0),
        (&cone, p(80.0, 0.0), p(100.0, 0.0), 20.0),
        (&cone, p(80.0, 0.0), p(80.0, PI), 80.0),
    ] {
        let d = apart(s, a, b);
        assert!((d - want).abs() < 1e-9, "{s:?} from {a:?} to {b:?}: {d}");
    }
    assert!(cone.tangent(p(0.0, 1.0), Vec2::new(0.0, 1.0)).is_none());
}

/// Folded, the bracket's flange stands square on its base. Its anchors are at the sharp, the x
/// axis of the base; the base's material is on its left (+y) and its normal toward the material
/// +z. Turned toward the material (`side` 1) the flange rises, its surface the plane y = 0 and
/// its material toward the base (+y); turned away (`side` −1) it drops, its material away: the
/// flange's point 30 along and 20 in from its anchor lands at (30, side · depth, side · 20).
/// Its zone wraps round an axis along x, at y = r and z = side · r, `r` the sheet's radius on
/// the panels' side (`R + T` toward the material, `R` away), turning positively about `−side x`;
/// each zone edge lands where its panel's own does, at every depth; and halfway round, the
/// metal at a depth lies `r − side · depth` from the axis.
#[test]
fn an_l_bracket_folds_square_round_its_bend() {
    for (way, side) in [
        (BendSide::TowardMaterial, 1.0),
        (BendSide::AwayFromMaterial, -1.0),
    ] {
        let sheet = bracket(bend(way));
        let dev = laid(&sheet);
        let folded = folded(&sheet, &dev);
        let at = sheet.joints()[0].b;
        let q = at.origin + at.dir * 30.0 + Vec2::new(at.dir.y, -at.dir.x) * 20.0;
        let flange = folded.panel(PanelId::new(1)).unwrap();
        for depth in [0.0, T] {
            let got = flange.surface_point(q, depth);
            assert!(
                near3(got, Point3::new(30.0, side * depth, side * 20.0)),
                "{way:?}: {got:?} at {depth}"
            );
        }
        let bent = folded.bend(JointId::new(0)).unwrap();
        let r = if side > 0.0 { R + T } else { R };
        let (axis_at, axis) = bent.axis();
        assert!(
            (axis_at.y - r).abs() < TOL
                && (axis_at.z - side * r).abs() < TOL
                && (axis - Vec3::X * -side).length() < TOL,
            "{axis_at:?} {axis:?}"
        );
        let [zone] = dev.zones() else {
            panic!("one zone")
        };
        let base = folded.panel(PanelId::new(0)).unwrap();
        for depth in [0.0, T] {
            for k in 0..2 {
                let (n, f) = (zone.near[k], zone.far[k]);
                assert!(
                    near3(bent.point(n, depth).unwrap(), base.point(n, depth))
                        && near3(bent.point(f, depth).unwrap(), flange.point(f, depth)),
                    "{way:?}: zone end {k} at {depth}"
                );
            }
            let along = bent.along(zone.near[0]);
            let m = bent.at(along, FRAC_PI_4, depth) - axis_at;
            let rho = m - axis * m.dot(axis);
            assert!(
                (rho.length() - (r - side * depth)).abs() < TOL,
                "{way:?}: {rho:?} at {depth}"
            );
        }
        assert!(folded.loops().is_empty());
        assert_eq!(bent.angle(), FRAC_PI_2);
    }
}

/// Folded, a floor, a quarter roll of radius 30 and a wall joined by seams stand as drawn: the
/// roll curls up round an axis along x on the material's side with its material inside, down
/// with it outside, its surface (depth 0) at radius 30 from the floor's edge at y = 40; and the
/// wall runs on square from its end, its top at (50, 40 + 30, rise · (30 + 30)). The seams'
/// flat lines land as one at every depth, and the roll's points lie 30 from its axis.
#[test]
fn a_roll_folds_onto_its_cylinder_between_its_neighbours() {
    let r = 30.0;
    for (material, rise) in [(Material::Inside, 1.0), (Material::Outside, -1.0)] {
        let sheet = floor_roll_wall(r, material);
        let dev = laid(&sheet);
        let folded = folded(&sheet, &dev);
        assert!(folded.loops().is_empty());
        assert!(sheet.joint_ids().all(|j| folded.bend(j).is_none()));
        let roll_flat = bounds(&dev.panel(PanelId::new(1)).unwrap().outline);
        let wall_flat = bounds(&dev.panel(PanelId::new(2)).unwrap().outline);
        let (seam_a, seam_b, top) = (40.0, roll_flat.y_max(), wall_flat.y_max());
        let at = |i: u32, y: f64, depth: f64| {
            folded
                .panel(PanelId::new(i))
                .unwrap()
                .point(p(50.0, y), depth)
        };
        for depth in [0.0, T] {
            assert!(
                near3(at(0, seam_a, depth), at(1, seam_a, depth))
                    && near3(at(1, seam_b, depth), at(2, seam_b, depth)),
                "{material:?}: seams at {depth}"
            );
        }
        let got = at(2, top, 0.0);
        assert!(
            near3(got, Point3::new(50.0, 40.0 + r, rise * (r + 30.0))),
            "{material:?}: {got:?}"
        );
        let (o, axis) = folded.panel(PanelId::new(1)).unwrap().axis().unwrap();
        let m = at(1, (seam_a + seam_b) / 2.0, 0.0) - o;
        assert!(
            ((m - axis * m.dot(axis)).length() - r).abs() < TOL
                && (axis.x.abs() - 1.0).abs() < 1e-12,
            "{material:?}: {m:?}"
        );
        assert!(folded.panel(PanelId::new(0)).unwrap().axis().is_none());
    }
}

/// A cone's flat sector maps back to the parameters it came from, whichever way round its angle
/// runs; a point `d` along a ruling lies `d` from the apex (the root's origin), and a depth into
/// the material moves square off the cone by that much.
#[test]
fn a_cones_flat_maps_back_to_its_parameters() {
    for material in [Material::Inside, Material::Outside] {
        let sheet = sheet(SheetParts {
            panels: vec![Panel {
                name: "hopper".into(),
                surface: Surface::Cone {
                    half_angle: 0.5,
                    material,
                },
                region: Some(rect(40.0, 0.5, 90.0, 5.5)),
            }],
            ..SheetParts::default()
        });
        let dev = laid(&sheet);
        let folded = folded(&sheet, &dev);
        let (chart, place) = (
            sheet.chart(PanelId::new(0)).unwrap(),
            dev.placement(PanelId::new(0)).unwrap(),
        );
        let cone = folded.panel(PanelId::new(0)).unwrap();
        for q in [p(40.0, 0.5), p(90.0, 5.5), p(65.0, 3.0)] {
            let at = place.point(chart.point(q));
            let back = cone.param(at);
            assert!(back.distance(q) < TOL, "{material:?}: {back:?} vs {q:?}");
            let (surface, deep) = (cone.point(at, 0.0), cone.point(at, T));
            assert!(
                (surface.to_vec().length() - q.x).abs() < TOL
                    && (deep.distance(surface) - T).abs() < TOL,
                "{material:?}: {surface:?} {deep:?}"
            );
            assert!(cone.flat_point(q).distance(at) < TOL);
        }
    }
}

/// Four walls 100 x 40 joined end to end by quarter bends: the ring the flat cannot close (its
/// mismatch is `4 (40 + BA − 8)`), space can. Folded, the bend the walk left out fits where the
/// other three put its walls, to rounding. Each piece takes one root: none is
/// [`Refusal::Unrooted`], a second in the piece [`Refusal::RootedTwice`], and a root off the
/// sheet [`Refusal::NoPanel`].
#[test]
fn a_ring_of_bends_closes_in_space() {
    let joint = |a: u32, b: u32| Joint {
        a: anchor(a, p(100.0, 40.0), Vec2::new(-1.0, 0.0)),
        b: anchor(b, p(100.0, 0.0), Vec2::new(-1.0, 0.0)),
        kind: JointKind::Bend(bend(BendSide::TowardMaterial)),
    };
    let sheet = sheet(SheetParts {
        panels: (0..4)
            .map(|_| plane("wall", rect(0.0, 0.0, 100.0, 40.0)))
            .collect(),
        joints: vec![joint(0, 1), joint(1, 2), joint(2, 3), joint(3, 0)],
        ..SheetParts::default()
    });
    let dev = laid(&sheet);
    assert_eq!(dev.loops().len(), 1);
    let folded = folded(&sheet, &dev);
    let [miss] = folded.loops() else {
        panic!("one ring: {:?}", folded.loops())
    };
    assert!(miss.distance < TOL && miss.angle < TOL, "{miss:?}");
    let refused = |roots: &[(PanelId, Rigid3)]| fold(&sheet, &dev, roots).err();
    assert_eq!(
        refused(&[]),
        Some(SheetError::Refused(Refusal::Unrooted(PanelId::new(0))))
    );
    let id = Rigid3::IDENTITY;
    assert_eq!(
        refused(&[(PanelId::new(0), id), (PanelId::new(2), id)]),
        Some(SheetError::Refused(Refusal::RootedTwice(PanelId::new(2))))
    );
    assert_eq!(
        refused(&[(PanelId::new(1), id), (PanelId::new(1), id)]),
        Some(SheetError::Refused(Refusal::RootedTwice(PanelId::new(1))))
    );
    assert_eq!(
        refused(&[(PanelId::new(9), id)]),
        Some(SheetError::Refused(Refusal::NoPanel(PanelId::new(9))))
    );
}

/// A root may be on any panel of its piece: rooted at the flange where the base's root put it,
/// the bracket folds to the same place, base and bend, to rounding. A rip holds nothing, so a
/// ripped tube is two pieces and takes two roots, the second named [`Refusal::Unrooted`] when
/// it is missing.
#[test]
fn any_panel_of_a_piece_can_root_it() {
    let sheet = bracket(bend(BendSide::TowardMaterial));
    let dev = laid(&sheet);
    let from_base = folded(&sheet, &dev);
    let flange = from_base.panel(PanelId::new(1)).unwrap().place();
    let from_flange = fold(&sheet, &dev, &[(PanelId::new(1), flange)]).unwrap();
    let corner = Point3::new(100.0, 60.0, 0.0);
    let (a, b) = (
        from_base.panel(PanelId::new(0)).unwrap().place(),
        from_flange.panel(PanelId::new(0)).unwrap().place(),
    );
    assert!(near3(a.point(corner), b.point(corner)) && a.angle_to(&b) < TOL);
    let edge = dev.zones()[0].near[0];
    let bent = |f: &Fold| f.bend(JointId::new(0)).unwrap().point(edge, T).unwrap();
    assert!(near3(bent(&from_base), bent(&from_flange)));

    let mut parts = SheetParts {
        panels: vec![
            roll(25.0, Material::Inside, 100.0, PI),
            roll(25.0, Material::Inside, 100.0, PI),
        ],
        joints: vec![seam(0, PI, 1, 0.0), seam(1, PI, 0, 0.0)],
        ..SheetParts::default()
    };
    parts.joints[0].kind = JointKind::Rip(Rip {
        edges: (
            vec![p(100.0, PI), p(0.0, PI)],
            vec![p(100.0, 0.0), p(0.0, 0.0)],
        ),
        curves: (Vec::new(), Vec::new()),
        turns: vec![0.0; 2],
        lap: Lap::Cut(len(0.0), len(0.0)),
    });
    parts.joints[1].kind = parts.joints[0].kind.clone();
    let tube = sheet_of(parts);
    let dev = laid(&tube);
    assert_eq!(dev.pieces().len(), 2);
    assert_eq!(
        fold(&tube, &dev, &[(PanelId::new(0), Rigid3::IDENTITY)]).err(),
        Some(SheetError::Refused(Refusal::Unrooted(PanelId::new(1))))
    );
    let both = [
        (PanelId::new(0), Rigid3::IDENTITY),
        (PanelId::new(1), Rigid3::IDENTITY),
    ];
    assert!(fold(&tube, &dev, &both).unwrap().loops().is_empty());
}

fn sheet_of(parts: SheetParts) -> Sheet {
    sheet(parts)
}

/// Folded → flat → folded is the identity. Through a bend: a point of space in its metal
/// unwraps to the point of the zone whose fibre runs through it, its depth and the way deeper
/// (the depth's rate of [`Bent::point`]), and wraps back onto itself. Through a panel: a point of
/// its surface's parameters goes to the flat and back, and a point of the flat to the surface
/// and back, a roll's angle a whole turn on landing on the same flat point. Both are closed-form
/// inverses, so the bound is rounding.
#[test]
fn a_point_of_the_folded_sheet_maps_back_to_the_flat() {
    for way in [BendSide::TowardMaterial, BendSide::AwayFromMaterial] {
        let sheet = bracket(bend(way));
        let dev = laid(&sheet);
        let folded = folded(&sheet, &dev);
        let (bent, [zone]) = (folded.bend(JointId::new(0)).unwrap(), dev.zones()) else {
            panic!("one bend")
        };
        for (u, v) in [(0.2, 0.1), (0.5, 0.5), (0.9, 0.97)] {
            let at = lerp(
                lerp(zone.near[0], zone.near[1], u),
                lerp(zone.far[0], zone.far[1], u),
                v,
            );
            for depth in [0.0, 0.4 * T, T] {
                let space = bent.point(at, depth).unwrap();
                let back = bent.unwrapped(space).expect("off the axis");
                let step = (bent.point(at, depth + 1e-6).unwrap() - space) * 1e6;
                assert!(
                    back.flat.distance(at) < TOL
                        && (back.depth - depth).abs() < TOL
                        && (back.deeper - step).length() < 1e-6,
                    "{way:?}: {back:?} vs {at:?} {depth} {step:?}"
                );
                assert!(near3(bent.point(back.flat, back.depth).unwrap(), space));
            }
        }
    }
    let sheet = floor_roll_wall(30.0, Material::Inside);
    let dev = laid(&sheet);
    let folded = folded(&sheet, &dev);
    for (i, at) in [(0, p(30.0, 20.0)), (1, p(60.0, 50.0)), (1, p(10.0, 80.0))] {
        let panel = folded.panel(PanelId::new(i)).unwrap();
        let back = panel.flat_point(panel.param(at));
        assert!(back.distance(at) < TOL, "panel {i}: {back:?} vs {at:?}");
    }
    let roll = folded.panel(PanelId::new(1)).unwrap();
    for q in [p(10.0, 0.3), p(90.0, 1.4)] {
        let flat = roll.flat_point(q);
        assert!(roll.param(flat).distance(q) < TOL, "{q:?}");
        assert!(roll.flat_point(p(q.x, q.y + TAU)).distance(flat) < TOL);
        assert!(near3(roll.point(flat, T), roll.surface_point(q, T)));
    }
}
