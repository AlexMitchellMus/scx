// Written for solidcorex. Apache-2.0.
//! The sheet-metal outcome difftest (research 78 SH7): `scx-sheetmetal`'s `develop` and
//! `fold`, and the pin's, each judged against closed forms on the same parts.
//!
//! **Truth, not the other side.** Every case states its truths (`Want`):
//! - the bend deduction (a flange `2 r tan(θ/2) − θ (R + K T)` nearer than its outside lengths
//!   add to, `r` the drawn face's radius);
//! - the zone `θ (R + K T)` wide;
//! - a roll's flat `r_n` wide per radian, `r_n` its neutral radius;
//! - a cone's flat sector;
//! - a ring's flat mismatch, `4 (40 + BA − 2 setback)`;
//! - and in space, where the folded flange, wall and roll lie, and the loops that close.
//!
//! The fold and the development are checked against each other too (fold ∘ develop):
//! - each zone's ends land where its panels' edges do;
//! - `unwrapped ∘ point` is the identity;
//! - `flat_point ∘ param` is the identity within a turn;
//! - a torn end, folded, keeps off its plane by its share of the gap (the pin's 1168).
//!
//! No answer is read from either side.
//!
//! **One fixture, two builders.** A case's part is written once (`Fixture`) and built as an
//! `scx_sheetmetal::Sheet` and as the pin's `develop::Sheet`. Every measure reads one trait
//! (`Laid`) that both sides answer, so the two are asked the same thing.
//!
//! **Findings.** A pin answer that contradicts truth must be covered by a
//! `pin_defects::sheet` entry naming the case and the quantity, with its reason. An entry that
//! covers nothing fails the run. Every scx check must pass.
//!
//! **Run twice.** scx's development and fold are built twice per case, and their `Debug` text
//! (each `f64` printed shortest round-trip, so equal text is equal bits) and every measure's
//! bits must agree. There is no work row: `develop` and `fold` keep no counter.

#![allow(clippy::disallowed_methods, clippy::expect_used)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_3, TAU};
use std::collections::BTreeSet;

use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_sheetmetal as sm;

#[cfg(scx_pin_recorder)]
use crate::pin_cache::Enc;
use crate::pin_cache::{self, Pins};
#[cfg(not(scx_pin_recorder))]
use crate::pin_defects;

const T: f64 = 2.0;
const K: f64 = 0.5;
/// Rounding on parts some 100 mm across: the maps are closed forms and their inverses.
const TOL: f64 = 1e-9;

type P2 = [f64; 2];
type P3 = [f64; 3];

fn sub3(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot3(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn dist3(a: P3, b: P3) -> f64 {
    dot3(sub3(a, b), sub3(a, b)).sqrt()
}

fn dist2(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn lerp2(a: P2, b: P2, t: f64) -> P2 {
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]
}

/// How far `x` lies from the line through `o` along the unit `d`.
fn off_line(x: P3, o: P3, d: P3) -> f64 {
    let m = sub3(x, o);
    let along = dot3(m, d);
    (dot3(m, m) - along * along).max(0.0).sqrt()
}

// ---------------------------------------------------------------------------------------
// The fixture: one part, built for both sides

#[derive(Clone, Copy, Debug)]
enum Face {
    Plane,
    /// A roll of `radius`, its material inside (toward the axis) or not.
    Roll {
        radius: f64,
        inside: bool,
    },
    /// A cone of `half` angle, its material inside or not.
    Cone {
        half: f64,
        inside: bool,
    },
}

#[derive(Clone, Debug)]
struct PanelDesc {
    face: Face,
    /// The outer loop, counter-clockwise, as lines between these points.
    corners: Vec<P2>,
}

#[derive(Clone, Copy, Debug)]
struct AnchorDesc {
    panel: usize,
    origin: P2,
    dir: P2,
}

#[derive(Clone, Copy, Debug)]
struct BendDesc {
    angle: f64,
    radius: f64,
    toward: bool,
    /// The zone's ends along both edges.
    ends: (f64, f64),
    /// A torn far end: the plane's normal (in the bend's frame) and offset.
    tear: Option<(P3, f64)>,
}

#[derive(Clone, Copy, Debug)]
enum KindDesc {
    Bend(BendDesc),
    Seam,
}

#[derive(Clone, Copy, Debug)]
struct JointDesc {
    a: AnchorDesc,
    b: AnchorDesc,
    kind: KindDesc,
}

#[derive(Clone, Debug)]
struct Fixture {
    panels: Vec<PanelDesc>,
    joints: Vec<JointDesc>,
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<P2> {
    vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]]
}

/// The chart a bracket's flange is drawn in: turned 1.1 and shifted, so that nothing lines up
/// by luck.
fn flange_chart(p: P2) -> P2 {
    let (s, c) = 1.1_f64.sin_cos();
    [7.0 + c * p[0] - s * p[1], -3.0 + s * p[0] + c * p[1]]
}

fn flange_dir(v: P2) -> P2 {
    let (s, c) = 1.1_f64.sin_cos();
    [c * v[0] - s * v[1], s * v[0] + c * v[1]]
}

/// A base 100 x 60 and a flange 100 x 20 drawn in its own chart, joined along the base's x
/// axis at their sharp by `b`.
fn bracket(b: BendDesc) -> Fixture {
    Fixture {
        panels: vec![
            PanelDesc {
                face: Face::Plane,
                corners: rect(0.0, 0.0, 100.0, 60.0),
            },
            PanelDesc {
                face: Face::Plane,
                corners: rect(0.0, -20.0, 100.0, 0.0)
                    .into_iter()
                    .map(flange_chart)
                    .collect(),
            },
        ],
        joints: vec![JointDesc {
            a: AnchorDesc {
                panel: 0,
                origin: [0.0, 0.0],
                dir: [1.0, 0.0],
            },
            b: AnchorDesc {
                panel: 1,
                origin: flange_chart([0.0, 0.0]),
                dir: flange_dir([1.0, 0.0]),
            },
            kind: KindDesc::Bend(b),
        }],
    }
}

/// Panels 100 long whose seam runs along x: `a`'s at `ya` with its material below, `b`'s at
/// `yb` with its material above.
fn seam(a: usize, ya: f64, b: usize, yb: f64) -> JointDesc {
    JointDesc {
        a: AnchorDesc {
            panel: a,
            origin: [100.0, ya],
            dir: [-1.0, 0.0],
        },
        b: AnchorDesc {
            panel: b,
            origin: [100.0, yb],
            dir: [-1.0, 0.0],
        },
        kind: KindDesc::Seam,
    }
}

/// A floor 100 x 40, a quarter roll of radius `r` and a wall 100 x 30, joined by seams.
fn floor_roll_wall(r: f64, inside: bool) -> Fixture {
    Fixture {
        panels: vec![
            PanelDesc {
                face: Face::Plane,
                corners: rect(0.0, 0.0, 100.0, 40.0),
            },
            PanelDesc {
                face: Face::Roll { radius: r, inside },
                corners: rect(0.0, 0.0, 100.0, FRAC_PI_2),
            },
            PanelDesc {
                face: Face::Plane,
                corners: rect(0.0, 0.0, 100.0, 30.0),
            },
        ],
        joints: vec![seam(0, 40.0, 1, 0.0), seam(1, FRAC_PI_2, 2, 0.0)],
    }
}

/// Four walls 100 x 40 joined end to end by quarter bends of radius 2 toward the material.
fn ring() -> Fixture {
    let b = BendDesc {
        angle: FRAC_PI_2,
        radius: 2.0,
        toward: true,
        ends: (0.0, 100.0),
        tear: None,
    };
    let joint = |a: usize, c: usize| JointDesc {
        a: AnchorDesc {
            panel: a,
            origin: [100.0, 40.0],
            dir: [-1.0, 0.0],
        },
        b: AnchorDesc {
            panel: c,
            origin: [100.0, 0.0],
            dir: [-1.0, 0.0],
        },
        kind: KindDesc::Bend(b),
    };
    Fixture {
        panels: (0..4)
            .map(|_| PanelDesc {
                face: Face::Plane,
                corners: rect(0.0, 0.0, 100.0, 40.0),
            })
            .collect(),
        joints: vec![joint(0, 1), joint(1, 2), joint(2, 3), joint(3, 0)],
    }
}

fn one_panel(face: Face, corners: Vec<P2>) -> Fixture {
    Fixture {
        panels: vec![PanelDesc { face, corners }],
        joints: Vec::new(),
    }
}

// ---------------------------------------------------------------------------------------
// What both sides answer

/// A development and its fold, rooted at panel 0 where it lies, asked the same questions on
/// either side. Joints are named by their index; a zone by its joint's.
trait Laid {
    /// A panel's flat outline's box: `[x_min, y_min, x_max, y_max]`.
    fn panel_box(&self, i: usize) -> [f64; 4];
    /// A panel's flat outline's area.
    fn panel_area(&self, i: usize) -> f64;
    /// A panel's flat outline's segments' starts.
    fn panel_vertices(&self, i: usize) -> Vec<P2>;
    /// Joint `j`'s zone's area.
    fn zone_area(&self, j: usize) -> f64;
    /// Joint `j`'s zone's near and far edges.
    fn zone_ends(&self, j: usize) -> ([P2; 2], [P2; 2]);
    /// Points along joint `j`'s zone's curved segments (its torn or followed ends), `per` + 1
    /// on each.
    fn zone_curve_points(&self, j: usize, per: usize) -> Vec<P2>;
    /// The development's loop mismatches (mm).
    fn flat_misses(&self) -> Vec<f64>;
    /// Where panel `i`'s flat point `p` goes, `depth` into the material.
    fn point(&self, i: usize, p: P2, depth: f64) -> P3;
    /// Panel `i`'s surface at the parameters `q`, `depth` into the material.
    fn surface_point(&self, i: usize, q: P2, depth: f64) -> P3;
    fn param(&self, i: usize, p: P2) -> P2;
    fn flat_point(&self, i: usize, q: P2) -> P2;
    /// A roll's or a cone's axis (a cone's at its apex) and its unit direction.
    fn axis(&self, i: usize) -> Option<(P3, P3)>;
    /// Where joint `j`'s bend takes the zone's flat point `p`.
    fn bend_point(&self, j: usize, p: P2, depth: f64) -> Option<P3>;
    /// The flat zone point and the depth of a point in space in joint `j`'s bend.
    fn unwrapped(&self, j: usize, x: P3) -> Option<(P2, f64)>;
    /// How far round joint `j`'s bend the flat point `p` lies.
    fn turned(&self, j: usize, p: P2) -> Option<f64>;
    fn bend_angle(&self, j: usize) -> Option<f64>;
    /// The fold's loop mismatches: distance (mm) and angle (radians).
    fn fold_misses(&self) -> Vec<(f64, f64)>;
    /// The whole development and fold as text: equal text is equal bits.
    fn fingerprint(&self) -> String;
}

fn p2(p: P2) -> Point2 {
    Point2::new(p[0], p[1])
}

fn v2(v: P2) -> Vec2 {
    Vec2::new(v[0], v[1])
}

fn of2(p: Point2) -> P2 {
    [p.x, p.y]
}

fn of3(p: scx_num::vector3d::Point3) -> P3 {
    [p.x, p.y, p.z]
}

// ---- scx

struct ScxLaid {
    dev: sm::Development,
    fold: sm::Fold,
}

fn scx_outline(corners: &[P2]) -> Result<sm::Outline, String> {
    let n = corners.len();
    let segs = (0..n)
        .map(|i| sm::Seg::Line {
            start: p2(corners[i]),
            end: p2(corners[(i + 1) % n]),
        })
        .collect();
    sm::Outline::new(segs, Vec::new()).map_err(|e| format!("{e:?}"))
}

fn scx_anchor(a: AnchorDesc) -> sm::Anchor {
    sm::Anchor {
        panel: sm::PanelId::new(a.panel as u32),
        origin: p2(a.origin),
        dir: v2(a.dir),
    }
}

fn scx_sheet(fx: &Fixture) -> Result<sm::Sheet, String> {
    let material = |inside: bool| {
        if inside {
            sm::Material::Inside
        } else {
            sm::Material::Outside
        }
    };
    let mut panels = Vec::new();
    for pd in &fx.panels {
        panels.push(sm::Panel {
            name: "panel".into(),
            surface: match pd.face {
                Face::Plane => sm::Surface::Plane,
                Face::Roll { radius, inside } => sm::Surface::Cylinder {
                    radius: Length::from_mm(radius),
                    material: material(inside),
                },
                Face::Cone { half, inside } => sm::Surface::Cone {
                    half_angle: half,
                    material: material(inside),
                },
            },
            region: Some(scx_outline(&pd.corners)?),
        });
    }
    let joints = fx
        .joints
        .iter()
        .map(|j| sm::Joint {
            a: scx_anchor(j.a),
            b: scx_anchor(j.b),
            kind: match j.kind {
                KindDesc::Seam => sm::JointKind::Seam,
                KindDesc::Bend(b) => sm::JointKind::Bend(sm::Bend {
                    angle: b.angle,
                    radius: Length::from_mm(b.radius),
                    side: if b.toward {
                        sm::BendSide::TowardMaterial
                    } else {
                        sm::BendSide::AwayFromMaterial
                    },
                    datum: sm::Datum::Sharp,
                    ends: sm::ZoneEnds {
                        length: Length::from_mm(b.ends.1),
                        near: b.ends,
                        far: b.ends,
                    },
                    tails: (sm::Tail::Keep, sm::Tail::Trim),
                    relief: (
                        sm::Relief::None,
                        b.tear
                            .map_or(sm::Relief::None, |(n, offset)| sm::Relief::Tear {
                                normal: Vec3::new(n[0], n[1], n[2]),
                                offset: Length::from_mm(offset),
                            }),
                    ),
                }),
            },
        })
        .collect();
    sm::Sheet::new(
        Length::from_mm(T),
        sm::BendRule::new(K).map_err(|e| format!("{e:?}"))?,
        sm::RollNeutral::default(),
        sm::SheetParts {
            panels,
            joints,
            ..sm::SheetParts::default()
        },
    )
    .map_err(|e| format!("{e:?}"))
}

fn scx_lay(fx: &Fixture) -> Result<ScxLaid, String> {
    let sheet = scx_sheet(fx)?;
    let dev = sm::develop(
        &sheet,
        &[(sm::PanelId::new(0), sm::Rigid2::IDENTITY)],
        sm::Aim::default(),
    )
    .map_err(|e| format!("develop: {e:?}"))?;
    let fold = sm::fold(&sheet, &dev, &[(sm::PanelId::new(0), sm::Rigid3::IDENTITY)])
        .map_err(|e| format!("fold: {e:?}"))?;
    Ok(ScxLaid { dev, fold })
}

impl ScxLaid {
    fn flat(&self, i: usize) -> &sm::Outline {
        &self
            .dev
            .panel(sm::PanelId::new(i as u32))
            .expect("a panel with material")
            .outline
    }

    fn zone(&self, j: usize) -> &sm::Zone {
        self.dev
            .zones()
            .iter()
            .find(|z| z.joint.index() == j)
            .expect("the joint's zone")
    }

    fn folded(&self, i: usize) -> &sm::FoldedPanel {
        self.fold
            .panel(sm::PanelId::new(i as u32))
            .expect("a folded panel")
    }

    fn bent(&self, j: usize) -> Option<&sm::Bent> {
        self.fold.bend(sm::JointId::new(j as u32))
    }
}

impl Laid for ScxLaid {
    fn panel_box(&self, i: usize) -> [f64; 4] {
        let b = self
            .flat(i)
            .outer()
            .iter()
            .filter_map(sm::Seg::hull)
            .reduce(scx_num::extent2d::Extent2d::union)
            .expect("a bounded outline");
        [b.x_min(), b.y_min(), b.x_max(), b.y_max()]
    }

    fn panel_area(&self, i: usize) -> f64 {
        self.flat(i).area().value
    }

    fn panel_vertices(&self, i: usize) -> Vec<P2> {
        self.flat(i)
            .outer()
            .iter()
            .map(|s| of2(s.start()))
            .collect()
    }

    fn zone_area(&self, j: usize) -> f64 {
        self.zone(j).region.area().value
    }

    fn zone_ends(&self, j: usize) -> ([P2; 2], [P2; 2]) {
        let z = self.zone(j);
        (z.near.map(of2), z.far.map(of2))
    }

    fn zone_curve_points(&self, j: usize, per: usize) -> Vec<P2> {
        self.zone(j)
            .region
            .outer()
            .iter()
            .filter(|s| !matches!(s, sm::Seg::Line { .. }))
            .flat_map(|s| (0..=per).map(move |k| of2(s.point_at(k as f64 / per as f64))))
            .collect()
    }

    fn flat_misses(&self) -> Vec<f64> {
        self.dev.loops().iter().map(|m| m.distance).collect()
    }

    fn point(&self, i: usize, p: P2, depth: f64) -> P3 {
        of3(self.folded(i).point(p2(p), depth))
    }

    fn surface_point(&self, i: usize, q: P2, depth: f64) -> P3 {
        of3(self.folded(i).surface_point(p2(q), depth))
    }

    fn param(&self, i: usize, p: P2) -> P2 {
        of2(self.folded(i).param(p2(p)))
    }

    fn flat_point(&self, i: usize, q: P2) -> P2 {
        of2(self.folded(i).flat_point(p2(q)))
    }

    fn axis(&self, i: usize) -> Option<(P3, P3)> {
        self.folded(i)
            .axis()
            .map(|(o, d)| (of3(o), [d.x, d.y, d.z]))
    }

    fn bend_point(&self, j: usize, p: P2, depth: f64) -> Option<P3> {
        self.bent(j)?.point(p2(p), depth).map(of3)
    }

    fn unwrapped(&self, j: usize, x: P3) -> Option<(P2, f64)> {
        let u = self
            .bent(j)?
            .unwrapped(scx_num::vector3d::Point3::new(x[0], x[1], x[2]))?;
        Some((of2(u.flat), u.depth))
    }

    fn turned(&self, j: usize, p: P2) -> Option<f64> {
        self.bent(j)?.wrapped(p2(p)).map(|(_, phi)| phi)
    }

    fn bend_angle(&self, j: usize) -> Option<f64> {
        self.bent(j).map(sm::Bent::angle)
    }

    fn fold_misses(&self) -> Vec<(f64, f64)> {
        self.fold
            .loops()
            .iter()
            .map(|m| (m.distance, m.angle))
            .collect()
    }

    fn fingerprint(&self) -> String {
        format!("{:?}\n{:?}", self.dev, self.fold)
    }
}

// ---- the pin: built by the recorder only (`cfg(scx_pin_recorder)`, 80 QK10, QK13). The pin's
// answer on a case is the list of its measures that miss the case's wants, so the whole file
// is the driver (the measures are shared with scx's side).

#[cfg(scx_pin_recorder)]
mod pin_side {
    use super::*;
    use solidcore::develop as pd;
    use solidcore::math as pm;
    use solidcore::prism::profile as pp;

    struct PinLaid {
        dev: pd::Development,
        fold: pd::Fold,
    }

    fn pv(p: P2) -> pm::Vec2 {
        pm::Vec2::new(p[0], p[1])
    }

    fn pof2(p: pm::Vec2) -> P2 {
        [p.x, p.y]
    }

    fn pof3(p: pm::Vec3) -> P3 {
        [p.x, p.y, p.z]
    }

    fn pin_region(corners: &[P2]) -> pp::Region2 {
        let n = corners.len();
        pp::Region2 {
            outer: pp::Loop2 {
                segs: (0..n)
                    .map(|i| pp::Seg2::Line {
                        a: pv(corners[i]),
                        b: pv(corners[(i + 1) % n]),
                    })
                    .collect(),
            },
            holes: Vec::new(),
        }
    }

    fn pin_anchor(a: AnchorDesc) -> pd::Anchor {
        pd::Anchor {
            panel: a.panel,
            origin: pv(a.origin),
            dir: pv(a.dir),
        }
    }

    fn pin_sheet(fx: &Fixture) -> pd::Sheet {
        pd::Sheet {
            thickness: T,
            k_factor: K,
            panels: fx
                .panels
                .iter()
                .map(|p| pd::Panel {
                    name: "panel".into(),
                    surface: match p.face {
                        Face::Plane => pd::Surface::Plane,
                        Face::Roll { radius, inside } => pd::Surface::Cylinder {
                            radius,
                            material_inward: inside,
                        },
                        Face::Cone { half, inside } => pd::Surface::Cone {
                            half_angle: half,
                            material_inward: inside,
                        },
                    },
                    region: pin_region(&p.corners),
                })
                .collect(),
            joints: fx
                .joints
                .iter()
                .map(|j| pd::Joint {
                    a: pin_anchor(j.a),
                    b: pin_anchor(j.b),
                    kind: match j.kind {
                        KindDesc::Seam => pd::JointKind::Seam,
                        KindDesc::Bend(b) => pd::JointKind::Bend(pd::Bend {
                            angle: b.angle,
                            radius: b.radius,
                            toward_material: b.toward,
                            datum: pd::Datum::Sharp,
                            length: b.ends.1,
                            ends: pd::ZoneEnds {
                                near: b.ends,
                                far: b.ends,
                            },
                            tails: (pd::Tail::Keep, pd::Tail::Trim),
                            relief: (
                                pd::Relief::None,
                                b.tear
                                    .map_or(pd::Relief::None, |(n, offset)| pd::Relief::Tear {
                                        normal: pm::Vec3::new(n[0], n[1], n[2]),
                                        offset,
                                    }),
                            ),
                        }),
                    },
                })
                .collect(),
            corners: Vec::new(),
            cuts: Vec::new(),
        }
    }

    fn pin_lay(fx: &Fixture) -> Result<PinLaid, String> {
        let sheet = pin_sheet(fx);
        let dev = pd::develop(&sheet, &[(0, pd::Rigid2::IDENTITY)])
            .map_err(|e| format!("develop: {e:?}"))?;
        let roots = vec![pd::Rigid3::IDENTITY; dev.pieces.len()];
        let fold = pd::fold(&sheet, &dev, &roots).map_err(|e| format!("fold: {e:?}"))?;
        Ok(PinLaid { dev, fold })
    }

    impl PinLaid {
        fn flat(&self, i: usize) -> &pp::Region2 {
            &self.dev.panels[i]
                .as_ref()
                .expect("a panel with material")
                .region
        }

        fn zone(&self, j: usize) -> &pd::Zone {
            self.dev
                .zones
                .iter()
                .find(|z| z.joint == j)
                .expect("the joint's zone")
        }

        fn bent(&self, j: usize) -> Option<&pd::Bent> {
            self.fold.bends.get(j)?.as_ref()
        }
    }

    fn pin_seg_points(s: &pp::Seg2, per: usize) -> impl Iterator<Item = P2> + '_ {
        (0..=per).map(move |k| pof2(s.point_at(k as f64 / per as f64)))
    }

    impl Laid for PinLaid {
        fn panel_box(&self, i: usize) -> [f64; 4] {
            let mut b = [
                f64::INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
            ];
            for s in &self.flat(i).outer.segs {
                for p in pin_seg_points(s, 64) {
                    b = [
                        b[0].min(p[0]),
                        b[1].min(p[1]),
                        b[2].max(p[0]),
                        b[3].max(p[1]),
                    ];
                }
            }
            b
        }

        fn panel_area(&self, i: usize) -> f64 {
            self.flat(i).signed_area().map_or(f64::NAN, |a| a.value)
        }

        fn panel_vertices(&self, i: usize) -> Vec<P2> {
            self.flat(i)
                .outer
                .segs
                .iter()
                .map(|s| pof2(s.point_at(0.0)))
                .collect()
        }

        fn zone_area(&self, j: usize) -> f64 {
            self.zone(j)
                .region
                .signed_area()
                .map_or(f64::NAN, |a| a.value)
        }

        fn zone_ends(&self, j: usize) -> ([P2; 2], [P2; 2]) {
            let z = self.zone(j);
            (z.near.map(pof2), z.far.map(pof2))
        }

        fn zone_curve_points(&self, j: usize, per: usize) -> Vec<P2> {
            self.zone(j)
                .region
                .outer
                .segs
                .iter()
                .filter(|s| !matches!(s, pp::Seg2::Line { .. }))
                .flat_map(|s| pin_seg_points(s, per))
                .collect()
        }

        fn flat_misses(&self) -> Vec<f64> {
            self.dev.loops.iter().map(|m| m.distance).collect()
        }

        fn point(&self, i: usize, p: P2, depth: f64) -> P3 {
            self.fold
                .panel_point(i, pv(p), depth)
                .map_or([f64::NAN; 3], pof3)
        }

        fn surface_point(&self, i: usize, q: P2, depth: f64) -> P3 {
            self.fold
                .surface_point(i, pv(q), depth)
                .map_or([f64::NAN; 3], pof3)
        }

        fn param(&self, i: usize, p: P2) -> P2 {
            self.fold.param(i, pv(p)).map_or([f64::NAN; 2], pof2)
        }

        fn flat_point(&self, i: usize, q: P2) -> P2 {
            self.fold.flat_point(i, pv(q)).map_or([f64::NAN; 2], pof2)
        }

        fn axis(&self, i: usize) -> Option<(P3, P3)> {
            self.fold.axis(i).map(|(o, d)| (pof3(o), pof3(d)))
        }

        fn bend_point(&self, j: usize, p: P2, depth: f64) -> Option<P3> {
            Some(pof3(self.bent(j)?.point(pv(p), depth)))
        }

        fn unwrapped(&self, j: usize, x: P3) -> Option<(P2, f64)> {
            let (p, depth, _) = self.bent(j)?.unwrapped(pm::Vec3::new(x[0], x[1], x[2]))?;
            Some((pof2(p), depth))
        }

        fn turned(&self, j: usize, p: P2) -> Option<f64> {
            Some(self.bent(j)?.wrapped(pv(p)).1)
        }

        fn bend_angle(&self, j: usize) -> Option<f64> {
            Some(self.bent(j)?.angle())
        }

        fn fold_misses(&self) -> Vec<(f64, f64)> {
            self.fold
                .loops
                .iter()
                .map(|m| (m.distance, m.angle))
                .collect()
        }

        fn fingerprint(&self) -> String {
            format!("{:?}", self.dev)
        }
    }

    /// The pin's measures of `c` that miss its wants: `(what, text)`.
    pub fn found(c: &Case) -> Vec<(&'static str, String)> {
        match pin_lay(&c.fixture) {
            Ok(l) => misses(c, &(c.measure)(&l)),
            Err(e) => c.wants.iter().map(|w| (w.what, e.clone())).collect(),
        }
    }
}

const PIN_RECORD: &str = "sheet_pin.txt";
const PIN_DRIVERS: [&str; 1] = ["t_sheet.rs"];

/// What the pin is given: the case's name and fixture.
fn pin_inputs(c: &Case) -> u64 {
    pin_cache::hash(&format!("{} {:?}", c.name, c.fixture))
}

/// Records the pin's findings on every case (the recorder's `sheet`).
#[cfg(scx_pin_recorder)]
pub fn record() {
    let pins = Pins::open("sheet", PIN_RECORD, &PIN_DRIVERS);
    pin_cache::par(
        &cases(),
        || {},
        |c| {
            pins.record(
                &c.name,
                pin_inputs(c),
                || pin_side::found(c),
                |f| {
                    let mut e = Enc::default();
                    e.u(f.len() as u64);
                    for (what, text) in f {
                        e.s(what);
                        e.s(text);
                    }
                    e.0
                },
            );
        },
    );
    pins.finish();
}

// ---------------------------------------------------------------------------------------
// The cases

type Got = Vec<(&'static str, f64)>;
type Measure = Box<dyn Fn(&dyn Laid) -> Got + Sync>;

/// A closed-form truth: `|got − value| <= abs + rel |value|`.
#[derive(Clone, Copy, Debug)]
struct Want {
    what: &'static str,
    value: f64,
    abs: f64,
}

impl Want {
    fn holds(&self, got: f64) -> bool {
        (got - self.value).abs() <= self.abs + 1e-9 * self.value.abs()
    }
}

/// A length or an area some 100 mm across, to rounding.
fn want(what: &'static str, value: f64) -> Want {
    Want {
        what,
        value,
        abs: TOL,
    }
}

/// A distance off truth that is 0 to rounding.
fn zero(what: &'static str) -> Want {
    want(what, 0.0)
}

struct Case {
    name: String,
    fixture: Fixture,
    measure: Measure,
    wants: Vec<Want>,
}

/// The zone's ends land where the panels' edges do, at both depths; `unwrapped` undoes the
/// bend's `point` at three depths along both ends and the middle.
fn zone_round_trip(l: &dyn Laid, j: usize, a: usize, b: usize) -> Got {
    let (near, far) = l.zone_ends(j);
    let (mut meet, mut back) = (0.0_f64, 0.0_f64);
    for depth in [0.0, T] {
        for k in 0..2 {
            let on = |p: P2, i: usize| match l.bend_point(j, p, depth) {
                Some(x) => dist3(x, l.point(i, p, depth)),
                None => f64::INFINITY,
            };
            meet = meet.max(on(near[k], a)).max(on(far[k], b));
        }
    }
    for t in [0.0, 0.3, 1.0] {
        for s in [0.0, 0.5, 1.0] {
            let p = lerp2(lerp2(near[0], near[1], t), lerp2(far[0], far[1], t), s);
            for depth in [0.0, 0.4 * T, T] {
                let miss = l
                    .bend_point(j, p, depth)
                    .and_then(|x| l.unwrapped(j, x))
                    .map_or(f64::INFINITY, |(q, d)| dist2(q, p).max((d - depth).abs()));
                back = back.max(miss);
            }
        }
    }
    vec![("zone-ends-meet", meet), ("unwrap-point", back)]
}

/// `flat_point ∘ param` over a panel's flat vertices and their middle.
fn param_round_trip(l: &dyn Laid, i: usize) -> f64 {
    let vs = l.panel_vertices(i);
    let n = vs.len() as f64;
    let mid = vs
        .iter()
        .fold([0.0, 0.0], |m, v| [m[0] + v[0] / n, m[1] + v[1] / n]);
    vs.iter()
        .chain(core::iter::once(&mid))
        .map(|&p| dist2(l.flat_point(i, l.param(i, p)), p))
        .fold(0.0, f64::max)
}

/// An L bracket turned `angle` at radius `r`, toward the material or away: its flat by the
/// bend deduction, its flange in space where the turn puts it, and the round trips.
fn bracket_case(angle: f64, r: f64, toward: bool, tag: &str) -> Case {
    let b = BendDesc {
        angle,
        radius: r,
        toward,
        ends: (0.0, 100.0),
        tear: None,
    };
    let face_r = if toward { r + T } else { r };
    let setback = face_r * (angle / 2.0).tan();
    let ba = angle * (r + K * T);
    // The flange leaves the sharp (the base's x axis) along `d`, its material along `m`.
    let side = if toward { 1.0 } else { -1.0 };
    let (s, c) = angle.sin_cos();
    let (d, m) = ([0.0, -c, side * s], [0.0, side * s, c]);
    let q = flange_chart([30.0, -20.0]);
    let measure: Measure = Box::new(move |l: &dyn Laid| {
        let mut got = vec![
            ("flat-length", l.panel_box(0)[3] - l.panel_box(1)[1]),
            ("zone-width", l.zone_area(0) / 100.0),
            ("bend-angle", l.bend_angle(0).unwrap_or(f64::NAN)),
            (
                "loops",
                (l.flat_misses().len() + l.fold_misses().len()) as f64,
            ),
        ];
        let mut flange = 0.0_f64;
        for depth in [0.0, T] {
            let want = [30.0, 20.0 * d[1] + depth * m[1], 20.0 * d[2] + depth * m[2]];
            flange = flange.max(dist3(l.surface_point(1, q, depth), want));
        }
        got.push(("flange-in-space", flange));
        got.extend(zone_round_trip(l, 0, 0, 1));
        got.push(("param-flat", param_round_trip(l, 1)));
        got
    });
    Case {
        name: format!("bracket-{tag}"),
        fixture: bracket(b),
        measure,
        wants: vec![
            want("flat-length", 60.0 + 20.0 - 2.0 * setback + ba),
            want("zone-width", ba),
            want("bend-angle", angle),
            want("loops", 0.0),
            zero("flange-in-space"),
            zero("zone-ends-meet"),
            zero("unwrap-point"),
            zero("param-flat"),
        ],
    }
}

/// A floor, a quarter roll of radius 30 and a wall, material inside or out: the roll's flat
/// `r_n π/2` wide (`r_n` = 30 ∓ T/2, the mid-thickness), every panel's flat area its own, the
/// seams landing as one, the wall's top at (50, 40 + 30, ±(30 + 30)), and the roll's drawn
/// face 30 from its axis, its far face `30 ∓ T`.
fn roll_case(inside: bool) -> Case {
    let r = 30.0;
    let (rn, rise, deep) = if inside {
        (r - T / 2.0, 1.0, r - T)
    } else {
        (r + T / 2.0, -1.0, r + T)
    };
    let measure: Measure = Box::new(move |l: &dyn Laid| {
        let (roll, wall) = (l.panel_box(1), l.panel_box(2));
        let mut gap = 0.0_f64;
        for x in [10.0, 50.0, 90.0] {
            for depth in [0.0, T] {
                gap = gap
                    .max(dist3(
                        l.point(0, [x, 40.0], depth),
                        l.point(1, [x, 40.0], depth),
                    ))
                    .max(dist3(
                        l.point(1, [x, roll[3]], depth),
                        l.point(2, [x, roll[3]], depth),
                    ));
            }
        }
        let mid = [50.0, (40.0 + roll[3]) / 2.0];
        let (from_axis, from_axis_deep) = l.axis(1).map_or((f64::NAN, f64::NAN), |(o, d)| {
            (
                off_line(l.point(1, mid, 0.0), o, d),
                off_line(l.point(1, mid, T), o, d),
            )
        });
        vec![
            ("flat-length", wall[3] - l.panel_box(0)[1]),
            ("roll-width", roll[3] - roll[1]),
            ("flat-area", (0..3).map(|i| l.panel_area(i)).sum::<f64>()),
            ("seam-gap", gap),
            (
                "wall-top",
                dist3(
                    l.point(2, [50.0, wall[3]], 0.0),
                    [50.0, 40.0 + r, rise * (r + 30.0)],
                ),
            ),
            ("roll-radius", from_axis),
            ("roll-radius-deep", from_axis_deep),
            ("param-flat", param_round_trip(l, 1)),
        ]
    });
    Case {
        name: format!("roll-{}", if inside { "inside" } else { "outside" }),
        fixture: floor_roll_wall(r, inside),
        measure,
        wants: vec![
            want("flat-length", 40.0 + rn * FRAC_PI_2 + 30.0),
            want("roll-width", rn * FRAC_PI_2),
            want("flat-area", 100.0 * (40.0 + rn * FRAC_PI_2 + 30.0)),
            zero("seam-gap"),
            zero("wall-top"),
            want("roll-radius", r),
            want("roll-radius-deep", deep),
            zero("param-flat"),
        ],
    }
}

/// A cone of half angle ½, region 40 to 90 along its rulings and ½ to 5½ round its axis: its
/// flat the annular sector of radii `40 + s`, `90 + s` (`s = ±(T/2) / tan ½`, the neutral
/// surface's shift along the rulings) and angle `5 sin ½`; a point `q.x` along a ruling lies
/// `q.x` from the apex, its far face `T` off it, and `flat_point ∘ param` is the identity.
fn cone_case(inside: bool) -> Case {
    let half: f64 = 0.5;
    let shift = if inside { -1.0 } else { 1.0 } * (T / 2.0) / half.tan();
    let qs: [P2; 3] = [[40.0, 0.5], [90.0, 5.5], [65.0, 3.0]];
    let measure: Measure = Box::new(move |l: &dyn Laid| {
        let (mut apex, mut deep) = (0.0_f64, 0.0_f64);
        let o = l.axis(0).map_or([f64::NAN; 3], |(o, _)| o);
        for q in qs {
            let (x0, x1) = (l.surface_point(0, q, 0.0), l.surface_point(0, q, T));
            apex = apex.max((dist3(x0, o) - q[0]).abs());
            deep = deep.max((dist3(x0, x1) - T).abs());
        }
        vec![
            ("flat-area", l.panel_area(0)),
            ("apex-distance", apex),
            ("depth", deep),
            ("param-flat", param_round_trip(l, 0)),
        ]
    });
    let (r0, r1) = (40.0 + shift, 90.0 + shift);
    Case {
        name: format!("cone-{}", if inside { "inside" } else { "outside" }),
        fixture: one_panel(Face::Cone { half, inside }, rect(40.0, 0.5, 90.0, 5.5)),
        measure,
        wants: vec![
            want("flat-area", 0.5 * (r1 * r1 - r0 * r0) * 5.0 * half.sin()),
            zero("apex-distance"),
            zero("depth"),
            zero("param-flat"),
        ],
    }
}

/// The ring of four walls and four quarter bends: flat, the bend left out misses by
/// `4 (40 + BA − 2 setback)`; folded, it fits to rounding.
fn ring_case() -> Case {
    let ba = FRAC_PI_2 * (2.0 + K * T);
    let setback = 2.0 + T;
    let measure: Measure = Box::new(|l: &dyn Laid| {
        let flat = l.flat_misses();
        let folded = l.fold_misses();
        let (dist, angle) = folded.first().copied().unwrap_or((f64::NAN, f64::NAN));
        vec![
            ("flat-loops", flat.len() as f64),
            ("flat-miss", flat.first().copied().unwrap_or(f64::NAN)),
            ("fold-loops", folded.len() as f64),
            ("fold-miss", dist),
            ("fold-miss-angle", angle),
            ("zone-area", (0..4).map(|j| l.zone_area(j)).sum::<f64>()),
        ]
    });
    Case {
        name: "ring".into(),
        fixture: ring(),
        measure,
        wants: vec![
            want("flat-loops", 1.0),
            want("flat-miss", 4.0 * (40.0 + ba - 2.0 * setback)),
            want("fold-loops", 1.0),
            zero("fold-miss"),
            zero("fold-miss-angle"),
            want("zone-area", 400.0 * ba),
        ],
    }
}

/// A helical strip on a roll of radius 50, material outside: the parallelogram (0, 0), (20, 0),
/// (110, 6π), (90, 6π), three whole turns round the axis, each 30 along it, the strip 20 wide
/// along it. It overlaps nothing in space (the pitch, 30, passes its width), and its flat is the
/// parallelogram scaled round the axis by the neutral radius 51: area `20 · 6π · 51`. Folded,
/// every flat corner lands on its surface point, the strip's far edge lies 10 from its near
/// edge a turn on, and its faces 50 and 52 from the axis. The case a whole-turn refusal would
/// refuse wrongly (the spiral-wound duct).
fn strip_case() -> Case {
    let (r, rn, pitch, width) = (50.0, 51.0, 30.0, 20.0);
    let corners = vec![
        [0.0, 0.0],
        [width, 0.0],
        [width + 3.0 * pitch, 3.0 * TAU],
        [3.0 * pitch, 3.0 * TAU],
    ];
    let params = corners.clone();
    let measure: Measure = Box::new(move |l: &dyn Laid| {
        let flat: Vec<P3> = l
            .panel_vertices(0)
            .into_iter()
            .map(|p| l.point(0, p, 0.0))
            .collect();
        let land = params
            .iter()
            .map(|&q| {
                let at = l.surface_point(0, q, 0.0);
                flat.iter()
                    .map(|&x| dist3(x, at))
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(0.0, f64::max);
        // A turn on along the near edge `x = pitch · y / 2π`, from the far edge's point at y.
        let y = 1.3;
        let far = l.surface_point(0, [width + pitch * y / TAU, y], 0.0);
        let near = l.surface_point(0, [pitch * (y + TAU) / TAU, y + TAU], 0.0);
        let (from_axis, deep) = l.axis(0).map_or((f64::NAN, f64::NAN), |(o, d)| {
            let q = [40.0, 4.0];
            (
                off_line(l.surface_point(0, q, 0.0), o, d),
                off_line(l.surface_point(0, q, T), o, d),
            )
        });
        vec![
            ("flat-area", l.panel_area(0)),
            ("corners-land", land),
            ("turn-gap", dist3(far, near)),
            ("radius", from_axis),
            ("radius-deep", deep),
        ]
    });
    Case {
        name: "roll-helical-strip".into(),
        fixture: one_panel(
            Face::Roll {
                radius: r,
                inside: false,
            },
            corners,
        ),
        measure,
        wants: vec![
            want("flat-area", width * 3.0 * TAU * rn),
            zero("corners-land"),
            want("turn-gap", pitch - width),
            want("radius", r),
            want("radius-deep", r + T),
        ],
    }
}

/// The pin's 1168 fold half: the bracket's quarter bend (R 2, toward the material) torn at its
/// far end along the plane `n · p = 0`, `n` ∝ (1, ½, ½) in the bend's frame (x along the joint,
/// y toward the material, z toward the flange; with the base where it lies that frame is the
/// world's (x, z, −y)). Folded, each point of the torn cubic pieces keeps its metal, through the
/// whole thickness, off the plane by the share of the end's gap for how far it has turned:
/// `least(off at depth 0, off at T) = c0 + (c1 − c0) φ / θ`, `c0` and `c1` the least distances
/// at its two ends, within the fit's bound (1e-3).
fn torn_case() -> Case {
    let len = (1.0_f64 + 0.25 + 0.25).sqrt();
    let n = [1.0 / len, 0.5 / len, 0.5 / len];
    let (r, theta) = (2.0, FRAC_PI_2);
    let (setback, sheet_r) = (r + T, r + T);
    let b = BendDesc {
        angle: theta,
        radius: r,
        toward: true,
        ends: (0.0, 100.0),
        tear: Some((n, 0.0)),
    };
    let off = move |along: f64, phi: f64, d: f64| {
        let rho = sheet_r - d;
        n[0] * along + n[1] * (sheet_r - rho * phi.cos()) + n[2] * (rho * phi.sin() - setback)
    };
    let least = move |along: f64, phi: f64| off(along, phi, 0.0).min(off(along, phi, T));
    let (c0, c1) = (least(100.0, 0.0), least(100.0, theta));
    let measure: Measure = Box::new(move |l: &dyn Laid| {
        let pts = l.zone_curve_points(0, 8);
        let mut worst = 0.0_f64;
        for &p in &pts {
            let Some(phi) = l.turned(0, p) else {
                return vec![("torn-pieces", pts.len() as f64), ("torn-off", f64::NAN)];
            };
            let local = |depth: f64| {
                l.bend_point(0, p, depth)
                    .map_or(f64::NAN, |w| dot3(n, [w[0], w[2], -w[1]]))
            };
            let got = local(0.0).min(local(T));
            worst = worst.max((got - (c0 + (c1 - c0) * phi / theta)).abs());
        }
        vec![
            ("torn-pieces", (!pts.is_empty()) as u8 as f64),
            ("torn-off", worst),
        ]
    });
    Case {
        name: "bracket-torn-end".into(),
        fixture: bracket(b),
        measure,
        wants: vec![
            want("torn-pieces", 1.0),
            Want {
                what: "torn-off",
                value: 0.0,
                abs: 1e-3,
            },
        ],
    }
}

fn cases() -> Vec<Case> {
    let mut cs = Vec::new();
    for (angle, a) in [
        (FRAC_PI_2, "90"),
        (FRAC_PI_3, "60"),
        (2.0 * FRAC_PI_3, "120"),
    ] {
        for r in [2.0, 0.5] {
            for toward in [true, false] {
                let way = if toward { "toward" } else { "away" };
                cs.push(bracket_case(angle, r, toward, &format!("{a}-r{r}-{way}")));
            }
        }
    }
    cs.push(roll_case(true));
    cs.push(roll_case(false));
    cs.push(cone_case(true));
    cs.push(cone_case(false));
    cs.push(ring_case());
    cs.push(strip_case());
    cs.push(torn_case());
    cs
}

// ---------------------------------------------------------------------------------------
// The run

/// Each want not held, as text: `what got (want value)`.
fn misses(c: &Case, got: &Got) -> Vec<(&'static str, String)> {
    c.wants
        .iter()
        .filter_map(|w| match got.iter().find(|(k, _)| *k == w.what) {
            Some(&(_, g)) if w.holds(g) => None,
            Some(&(_, g)) => Some((w.what, format!("{} {g:e} (want {:e})", w.what, w.value))),
            None => Some((w.what, format!("{} not measured", w.what))),
        })
        .collect()
}

fn same_bits(a: &Got, b: &Got) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(x, y)| x.0 == y.0 && x.1.to_bits() == y.1.to_bits())
}

#[cfg(not(scx_pin_recorder))]
#[test]
fn t_sheet() {
    let defects = pin_defects::sheet();
    let pins = Pins::open("sheet", PIN_RECORD, &PIN_DRIVERS);
    let mut used: BTreeSet<usize> = BTreeSet::new();
    let mut failures: Vec<String> = Vec::new();
    let (mut checks, mut pin_agree, mut pin_found) = (0, 0, 0);
    for c in cases() {
        // scx: run twice, judged against truth, the same to the bit.
        let runs: Vec<Result<(Got, String), String>> = (0..2)
            .map(|_| scx_lay(&c.fixture).map(|l| ((c.measure)(&l), l.fingerprint())))
            .collect();
        match (&runs[0], &runs[1]) {
            (Ok((g1, f1)), Ok((g2, f2))) => {
                checks += g1.len();
                for (_, m) in misses(&c, g1) {
                    failures.push(format!("scx {}: {m}", c.name));
                }
                if f1 != f2 || !same_bits(g1, g2) {
                    failures.push(format!("scx {}: two runs differ", c.name));
                }
            }
            (Err(e), _) | (_, Err(e)) => failures.push(format!("scx {}: {e}", c.name)),
        }
        // The pin: judged against the same truths; each contradiction a recorded defect.
        let found: Vec<(&'static str, String)> = pins.answer(&c.name, pin_inputs(&c), |d| {
            (0..d.u()?)
                .map(|_| {
                    let what = d.s()?;
                    let w = c
                        .wants
                        .iter()
                        .find(|w| w.what == what)
                        .ok_or_else(|| format!("`{what}` is not a want of the case"))?;
                    Ok((w.what, d.s()?))
                })
                .collect()
        });
        if found.is_empty() {
            pin_agree += 1;
        }
        for (what, text) in found {
            pin_found += 1;
            match defects
                .iter()
                .position(|d| d.case == c.name && d.what == what)
            {
                Some(i) => {
                    used.insert(i);
                }
                None => failures.push(format!(
                    "pin {}: {text} (no pin_defects::sheet entry)",
                    c.name
                )),
            }
        }
    }
    for (i, d) in defects.iter().enumerate() {
        if !used.contains(&i) {
            failures.push(format!(
                "pin_defects::sheet entry {} {} covers nothing: remove it",
                d.case, d.what
            ));
        }
    }
    let n = cases().len();
    println!(
        "difftest t_sheet: {n} cases, {checks} scx checks, run twice; the pin agrees on \
         {pin_agree}, {pin_found} recorded pin findings"
    );
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
