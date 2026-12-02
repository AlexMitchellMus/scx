// Written for solidcorex. Apache-2.0.
//! SH1: the sheet's rule checks and typed refusals, judged against the rules' stated bounds
//! (a thickness above 0 and finite; a K-factor from 0 to 1), with the pin's L bracket as the
//! fixture. The pin's `a_rule_no_sheet_can_have_is_refused` is the case list; the bounds are
//! the truth, so the cases here also include the edges the pin did not try.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::error::ErrorKind;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{Region, Segment};
use scx_sheetmetal::{
    Anchor, Bend, BendRule, BendSide, Corner, CornerRelief, Cut, Datum, Joint, JointId, JointKind,
    JointRefusal, Lap, MAX_JOINTS, MAX_PANELS, Material, Outline, Panel, PanelId, PanelRefusal,
    Refusal, Relief, Rip, RollNeutral, RuleRefusal, Seg, Sheet, SheetCause, SheetError, SheetParts,
    Surface, Tail, ZoneEnds,
};

const T: f64 = 2.0;
const K: f64 = 0.5;
const R: f64 = 2.0;

fn len(mm: f64) -> Length {
    Length::from_mm(mm)
}

fn panel(surface: Surface) -> Panel {
    Panel {
        name: String::new(),
        surface,
        region: None,
    }
}

fn anchor(panel: u32) -> Anchor {
    Anchor {
        panel: PanelId::new(panel),
        origin: Point2::new(0.0, 0.0),
        dir: Vec2::new(1.0, 0.0),
    }
}

fn bend(angle: f64, datum: Datum) -> Bend {
    Bend {
        angle,
        radius: len(R),
        side: BendSide::TowardMaterial,
        datum,
        ends: ZoneEnds {
            length: len(100.0),
            near: (0.0, 100.0),
            far: (0.0, 100.0),
        },
        tails: (Tail::Keep, Tail::Keep),
        relief: (Relief::None, Relief::None),
    }
}

fn joint(a: u32, b: u32, kind: JointKind) -> Joint {
    Joint {
        a: anchor(a),
        b: anchor(b),
        kind,
    }
}

/// Two flat panels and a 90 degree bend between them.
fn bracket_parts() -> SheetParts {
    SheetParts {
        panels: vec![panel(Surface::Plane), panel(Surface::Plane)],
        joints: vec![joint(0, 1, JointKind::Bend(bend(FRAC_PI_2, Datum::Sharp)))],
        ..SheetParts::default()
    }
}

fn make(t: f64, k: f64, parts: SheetParts) -> Result<Sheet, Refusal> {
    let rule = BendRule::new(k).map_err(Refusal::Rule)?;
    Sheet::new(len(t), rule, RollNeutral::default(), parts)
}

fn refused(parts: SheetParts) -> Refusal {
    make(T, K, parts).expect_err("refused")
}

fn joint_refusal(why: JointRefusal) -> Refusal {
    Refusal::Joint {
        joint: JointId::new(0),
        why,
    }
}

#[test]
fn the_bracket_builds_and_reads_back() {
    let s = make(T, K, bracket_parts()).expect("a bracket");
    assert_eq!(s.thickness(), len(T));
    assert_eq!(s.rule().k(), K);
    assert_eq!(s.roll().k(), 0.5);
    assert_eq!(s.panels().len(), 2);
    assert_eq!(
        s.panel_ids().collect::<Vec<_>>(),
        [PanelId::new(0), PanelId::new(1)]
    );
    assert_eq!(s.joint_ids().collect::<Vec<_>>(), [JointId::new(0)]);
    assert!(s.panel(PanelId::new(2)).is_none());
    assert!(s.joint(JointId::new(0)).is_some());
}

/// The pin's case list: a thickness of NaN, 0, -T or infinite is no sheet; a K of NaN, -0.1 or
/// 1.5 puts the neutral surface off it. Each names the value, never another.
#[test]
fn a_rule_no_sheet_can_have_is_refused() {
    let thickness = Refusal::Rule(RuleRefusal::Thickness);
    for t in [
        f64::NAN,
        0.0,
        -0.0,
        -T,
        f64::INFINITY,
        f64::NEG_INFINITY,
        -f64::MIN_POSITIVE,
    ] {
        assert_eq!(make(t, K, bracket_parts()), Err(thickness), "T {t}");
    }
    for k in [
        f64::NAN,
        -0.1,
        1.5,
        f64::INFINITY,
        f64::NEG_INFINITY,
        -f64::MIN_POSITIVE,
        1.0 + f64::EPSILON,
    ] {
        assert_eq!(
            make(T, k, bracket_parts()),
            Err(Refusal::Rule(RuleRefusal::KFactor)),
            "K {k}"
        );
    }
    // The K values are checked where the rule is made, so a caller holding one has none wrong.
    assert_eq!(BendRule::new(f64::NAN), Err(RuleRefusal::KFactor));
}

/// The bounds are closed: K at 0 or 1 lays out, and the bracket's zone is `θ (R + K T)` wide,
/// π/2 × (2 + 0) = 3.14 and π/2 × (2 + 2) = 6.28 (the pin's check, a closed form).
#[test]
fn k_at_either_end_builds_and_the_allowance_is_the_closed_form() {
    for k in [0.0, 1.0, 0.25] {
        let s = make(T, k, bracket_parts()).expect("K in range");
        let JointKind::Bend(b) = &s.joints()[0].kind else {
            panic!("a bend")
        };
        let width = s.rule().allowance(b, s.thickness()).mm();
        assert!(
            (width - FRAC_PI_2 * (R + k * T)).abs() < 1e-12,
            "K {k}: {width}"
        );
    }
    // The smallest thickness above 0 builds.
    assert!(make(f64::MIN_POSITIVE, K, bracket_parts()).is_ok());
}

/// A sharp's setback is `(R + T) tan(θ/2)` toward the material, `R tan(θ/2)` away: the
/// bracket's 90 degrees, R 2, T 2 gives 4 and 2 (the pin's comment, a closed form).
#[test]
fn setback_is_the_closed_form() {
    let mut b = bend(FRAC_PI_2, Datum::Sharp);
    assert!((b.setback(len(T)).mm() - 4.0).abs() < 1e-12);
    b.side = BendSide::AwayFromMaterial;
    assert!((b.setback(len(T)).mm() - 2.0).abs() < 1e-12);
    b.datum = Datum::Tangent;
    assert_eq!(b.setback(len(T)), Length::ZERO);
}

#[test]
fn the_roll_k_is_stated_checked_and_defaults_to_one_half() {
    assert_eq!(RollNeutral::default().k(), 0.5);
    for k in [f64::NAN, -0.1, 1.1] {
        assert_eq!(RollNeutral::new(k), Err(RuleRefusal::RollK));
    }
    // DIN 6935's end of range: at K 1 the neutral surface of a material-outside roll is at T.
    let t = len(T);
    for (k, out, inn) in [(0.5, 1.0, -1.0), (1.0, 2.0, 0.0), (0.0, 0.0, -2.0)] {
        let r = RollNeutral::new(k).unwrap();
        assert!((r.neutral_offset(Material::Outside, t).mm() - out).abs() < 1e-12);
        assert!((r.neutral_offset(Material::Inside, t).mm() - inn).abs() < 1e-12);
    }
}

/// A roll's neutral radius is its radius plus the offset (the pin's `Flatten::of`): 3 at
/// radius 2 with the material outward, 1 at radius 2 inward, and none inward at radius 1.
#[test]
fn rolls_and_cones_are_checked_at_the_roll_k() {
    let roll = |radius: f64, material| SheetParts {
        panels: vec![panel(Surface::Cylinder {
            radius: len(radius),
            material,
        })],
        ..SheetParts::default()
    };
    let panel0 = |why| Refusal::Panel {
        panel: PanelId::new(0),
        why,
    };
    assert!(make(T, K, roll(2.0, Material::Outside)).is_ok());
    assert!(make(T, K, roll(2.0, Material::Inside)).is_ok());
    assert_eq!(
        make(T, K, roll(1.0, Material::Inside)),
        Err(panel0(PanelRefusal::RollRadius))
    );
    // Radius 1, material inward, T 2: the neutral radius is 1 - (1-K) 2, which is 0 at K 0.5,
    // -1 at K 0 and 1 at K 1: only the last builds.
    let at = |k, parts| {
        Sheet::new(
            len(T),
            BendRule::new(K).unwrap(),
            RollNeutral::new(k).unwrap(),
            parts,
        )
    };
    assert!(at(1.0, roll(1.0, Material::Inside)).is_ok());
    assert!(at(0.0, roll(1.0, Material::Inside)).is_err());
    for r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            make(T, K, roll(r, Material::Outside)),
            Err(panel0(PanelRefusal::RollRadius)),
            "radius {r}"
        );
    }
    let cone = |half_angle| SheetParts {
        panels: vec![panel(Surface::Cone {
            half_angle,
            material: Material::Outside,
        })],
        ..SheetParts::default()
    };
    assert!(make(T, K, cone(0.3)).is_ok());
    for a in [0.0, -0.1, FRAC_PI_2, 2.0, f64::NAN] {
        assert_eq!(
            make(T, K, cone(a)),
            Err(panel0(PanelRefusal::ConeHalfAngle)),
            "half angle {a}"
        );
    }
}

#[test]
fn anchors_are_checked_in_order() {
    let with = |f: &dyn Fn(&mut Joint)| {
        let mut p = bracket_parts();
        f(&mut p.joints[0]);
        refused(p)
    };
    assert_eq!(
        with(&|j| j.b.panel = PanelId::new(7)),
        Refusal::NoPanel(PanelId::new(7))
    );
    assert_eq!(
        with(&|j| j.a.dir = Vec2::new(0.0, 0.0)),
        joint_refusal(JointRefusal::NoDirection)
    );
    assert_eq!(
        with(&|j| j.a.dir = Vec2::new(2.0, 0.0)),
        joint_refusal(JointRefusal::NotUnit)
    );
    assert_eq!(
        with(&|j| j.b.dir = Vec2::new(f64::NAN, 0.0)),
        joint_refusal(JointRefusal::NotUnit)
    );
    assert_eq!(
        with(&|j| j.b.origin = Point2::new(f64::INFINITY, 0.0)),
        joint_refusal(JointRefusal::NotUnit)
    );
    // Within 1e-9 of unit is unit.
    let mut p = bracket_parts();
    p.joints[0].a.dir = Vec2::new(1.0 + 5e-10, 0.0);
    assert!(make(T, K, p).is_ok());
    assert_eq!(
        with(&|j| j.b.panel = PanelId::new(0)),
        joint_refusal(JointRefusal::OnePanel)
    );
}

#[test]
fn bends_are_checked() {
    let with = |b: Bend| {
        let mut p = bracket_parts();
        p.joints[0].kind = JointKind::Bend(b);
        make(T, K, p)
    };
    for angle in [0.0, -0.1, PI + 1e-9, f64::NAN] {
        assert_eq!(
            with(bend(angle, Datum::Tangent)),
            Err(joint_refusal(JointRefusal::BendRange)),
            "angle {angle}"
        );
    }
    let mut b = bend(1.0, Datum::Tangent);
    for r in [-1.0, f64::NAN, f64::INFINITY] {
        b.radius = len(r);
        assert_eq!(
            with(b.clone()),
            Err(joint_refusal(JointRefusal::BendRange)),
            "radius {r}"
        );
    }
    // A half turn: fine at a tangent line (a hem), none at the sharp.
    assert!(with(bend(PI, Datum::Tangent)).is_ok());
    assert_eq!(
        with(bend(PI, Datum::Sharp)),
        Err(joint_refusal(JointRefusal::HalfTurnSharp))
    );
    let mut b = bend(1.0, Datum::Sharp);
    b.ends.far.1 = f64::NAN;
    assert_eq!(with(b), Err(joint_refusal(JointRefusal::ZoneEnds)));
    // An edge that ends before it starts.
    for (near, far) in [((60.0, 40.0), (0.0, 100.0)), ((0.0, 100.0), (60.0, 40.0))] {
        let mut b = bend(1.0, Datum::Sharp);
        b.ends.near = near;
        b.ends.far = far;
        assert_eq!(
            with(b),
            Err(joint_refusal(JointRefusal::ZoneEnds)),
            "{near:?} {far:?}"
        );
    }
    // A bend on a roll is not laid out yet.
    let mut p = bracket_parts();
    p.panels[1].surface = Surface::Cylinder {
        radius: len(10.0),
        material: Material::Outside,
    };
    assert_eq!(refused(p), joint_refusal(JointRefusal::BendOnRoll));
}

fn rip(n: usize, lap: Lap) -> Rip {
    let pts: Vec<_> = (0..n).map(|i| Point2::new(i as f64, 0.0)).collect();
    Rip {
        edges: (pts.clone(), pts),
        curves: (Vec::new(), Vec::new()),
        turns: vec![0.0; n],
        lap,
    }
}

#[test]
fn rips_are_checked_and_may_part_a_panel_from_itself() {
    let with = |a: u32, b: u32, r: Rip| {
        let mut p = bracket_parts();
        p.joints[0] = joint(a, b, JointKind::Rip(r));
        make(T, K, p)
    };
    let miter = Lap::Miter { gap: len(0.1) };
    assert!(with(0, 1, rip(2, miter)).is_ok());
    assert!(with(0, 0, rip(3, Lap::Cut(len(0.0), len(1.0)))).is_ok());
    assert_eq!(
        with(0, 1, rip(1, miter)),
        Err(joint_refusal(JointRefusal::RipPoints))
    );
    let mut r = rip(2, miter);
    r.turns.push(0.0);
    assert_eq!(with(0, 1, r), Err(joint_refusal(JointRefusal::RipPoints)));
    let mut r = rip(2, miter);
    r.turns[1] = f64::NAN;
    assert_eq!(
        with(0, 1, r),
        Err(joint_refusal(JointRefusal::RipNotFinite))
    );
    let mut r = rip(2, miter);
    r.edges.1[0] = Point2::new(f64::INFINITY, 0.0);
    assert_eq!(
        with(0, 1, r),
        Err(joint_refusal(JointRefusal::RipNotFinite))
    );
    // The exact curves, end to end; a curve that is not finite, is no segment, or leaves a
    // gap is refused.
    let line = |a: (f64, f64), b: (f64, f64)| Seg::Line {
        start: Point2::new(a.0, a.1),
        end: Point2::new(b.0, b.1),
    };
    let mut r = rip(2, miter);
    r.curves.0 = vec![line((0.0, 0.0), (0.5, 0.0)), line((0.5, 0.0), (1.0, 0.0))];
    assert!(with(0, 1, r).is_ok());
    let mut r = rip(2, miter);
    r.curves.1 = vec![line((0.0, 0.0), (f64::NAN, 0.0))];
    assert_eq!(
        with(0, 1, r),
        Err(joint_refusal(JointRefusal::RipNotFinite))
    );
    for bad in [
        vec![line((0.0, 0.0), (0.0, 0.0))],
        vec![line((0.0, 0.0), (0.5, 0.0)), line((0.6, 0.0), (1.0, 0.0))],
    ] {
        let mut r = rip(2, miter);
        r.curves.0 = bad;
        assert_eq!(with(0, 1, r), Err(joint_refusal(JointRefusal::RipCurve)));
    }
    for lap in [
        Lap::Miter { gap: len(-0.1) },
        Lap::Miter { gap: len(f64::NAN) },
        Lap::Cut(len(1.0), len(-1.0)),
        Lap::Cut(len(f64::INFINITY), len(1.0)),
    ] {
        assert_eq!(
            with(0, 1, rip(2, lap)),
            Err(joint_refusal(JointRefusal::RipLap)),
            "{lap:?}"
        );
    }
}

#[test]
fn corners_and_cuts_name_what_they_miss() {
    let square = Region::new(
        vec![
            Segment::Line {
                start: Point2::new(0.0, 0.0),
                end: Point2::new(1.0, 0.0),
            },
            Segment::Line {
                start: Point2::new(1.0, 0.0),
                end: Point2::new(1.0, 1.0),
            },
            Segment::Line {
                start: Point2::new(1.0, 1.0),
                end: Point2::new(0.0, 1.0),
            },
            Segment::Line {
                start: Point2::new(0.0, 1.0),
                end: Point2::new(0.0, 0.0),
            },
        ],
        vec![],
        Resolution::DEFAULT,
    )
    .expect("a unit square");
    let square = Outline::try_from(&square).expect("a planar region is an outline");
    let corner = |j| Corner {
        joints: [JointId::new(0), JointId::new(j)],
        relief: CornerRelief::Round,
        size: len(1.0),
    };
    let mut p = bracket_parts();
    p.corners = vec![corner(0)];
    p.cuts = vec![Cut {
        panel: PanelId::new(1),
        region: square.clone(),
    }];
    assert!(make(T, K, p).is_ok());
    let mut p = bracket_parts();
    p.corners = vec![corner(3)];
    assert_eq!(refused(p), Refusal::NoJoint(JointId::new(3)));
    let mut p = bracket_parts();
    p.cuts = vec![Cut {
        panel: PanelId::new(5),
        region: square,
    }];
    assert_eq!(refused(p), Refusal::NoPanel(PanelId::new(5)));
    // A panel's material is a region, or none.
    let mut p = bracket_parts();
    p.panels[0].region = None;
    assert!(make(T, K, p).is_ok());
}

#[test]
fn work_limits_refuse_and_never_truncate() {
    let planes = |n| vec![panel(Surface::Plane); n];
    let at = SheetParts {
        panels: planes(MAX_PANELS),
        ..SheetParts::default()
    };
    assert!(make(T, K, at).is_ok());
    let over = SheetParts {
        panels: planes(MAX_PANELS + 1),
        ..SheetParts::default()
    };
    assert_eq!(make(T, K, over), Err(Refusal::TooLarge));
    let seams = |n| vec![joint(0, 1, JointKind::Seam); n];
    let mut p = bracket_parts();
    p.joints = seams(MAX_JOINTS);
    assert!(make(T, K, p).is_ok());
    let mut p = bracket_parts();
    p.joints = seams(MAX_JOINTS + 1);
    assert_eq!(make(T, K, p), Err(Refusal::TooLarge));
    // The limit is checked before the thickness.
    let over = SheetParts {
        panels: planes(MAX_PANELS + 1),
        ..SheetParts::default()
    };
    assert_eq!(make(f64::NAN, K, over), Err(Refusal::TooLarge));
}

#[test]
fn first_failure_in_the_documented_order() {
    // Thickness before panels before joints.
    let mut p = bracket_parts();
    p.panels[0].surface = Surface::Cone {
        half_angle: 0.0,
        material: Material::Inside,
    };
    p.joints[0].a.dir = Vec2::new(0.0, 0.0);
    assert_eq!(
        make(0.0, K, p.clone()),
        Err(Refusal::Rule(RuleRefusal::Thickness))
    );
    assert_eq!(
        refused(p),
        Refusal::Panel {
            panel: PanelId::new(0),
            why: PanelRefusal::ConeHalfAngle
        }
    );
}

#[test]
fn errors_have_kinds_and_words() {
    assert_eq!(
        SheetError::from(Refusal::TooLarge).kind(),
        ErrorKind::Exhausted
    );
    assert_eq!(
        SheetError::from(Refusal::Rule(RuleRefusal::KFactor)).kind(),
        ErrorKind::Refused
    );
    let e = SheetError::Unsupported(SheetCause::CurvedAcross(PanelId::new(2)));
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert_eq!(
        e.to_string(),
        "panel 2: width across a curved panel is not measured"
    );
    assert_eq!(Refusal::NoPanel(PanelId::new(4)).to_string(), "no panel 4");
}

fn overlap(covering_a: bool, amount: Option<f64>, gap: f64) -> Lap {
    Lap::Overlap {
        covering_a,
        amount: amount.map(len),
        gap: len(gap),
    }
}

#[test]
fn an_overlap_rip_is_checked_against_the_sheets_thickness_and_its_turns() {
    let with = |r: Rip| {
        let mut p = bracket_parts();
        p.joints[0] = joint(0, 1, JointKind::Rip(r));
        make(T, K, p)
    };
    let turned = |lap: Lap, turns: [f64; 2]| {
        let mut r = rip(2, lap);
        r.turns = turns.to_vec();
        r
    };
    let quarter = [FRAC_PI_2, FRAC_PI_2];
    // Full, and partial up to the thickness, with a gap above 0.
    for amount in [None, Some(T), Some(0.5)] {
        assert!(with(turned(overlap(true, amount, 0.1), quarter)).is_ok());
    }
    // The gap, and the amount covered.
    for lap in [
        overlap(true, None, 0.0),
        overlap(true, None, -0.1),
        overlap(true, None, f64::NAN),
        overlap(false, Some(0.0), 0.1),
        overlap(false, Some(T + 0.001), 0.1),
        overlap(false, Some(f64::INFINITY), 0.1),
    ] {
        assert_eq!(
            with(turned(lap, quarter)),
            Err(joint_refusal(JointRefusal::OverlapRange)),
            "{lap:?}"
        );
    }
    // A sheet running straight on, turning a half turn, or turning both ways has no corner.
    for turns in [
        [0.0, 0.0],
        [PI, PI],
        [FRAC_PI_2, 0.0],
        [FRAC_PI_2, -FRAC_PI_2],
    ] {
        assert_eq!(
            with(turned(overlap(true, None, 0.1), turns)),
            Err(joint_refusal(JointRefusal::OverlapTurn)),
            "{turns:?}"
        );
    }
    // Turning away from the material is a corner too.
    assert!(with(turned(overlap(true, None, 0.1), [-FRAC_PI_2, -FRAC_PI_2])).is_ok());
}

/// Truth at a square corner (the sheet turns a quarter turn toward the material): the covering
/// panel runs to the edge less the thickness it leaves uncovered, the covered one is cut back by
/// the covering panel's thickness and the gap, and `covering_a` only says which panel is which.
#[test]
fn an_overlap_cuts_a_square_corner_by_the_thickness_it_covers_and_the_gap() {
    let gap = 0.1;
    let turn = FRAC_PI_2;
    for (amount, covering) in [(None, 0.0), (Some(T), 0.0), (Some(T / 2.0), T / 2.0)] {
        let (a, b) = overlap(true, amount, gap).cuts(turn, len(T));
        assert!(
            (a.mm() - covering).abs() < 1e-9,
            "{amount:?} covering {a:?}"
        );
        assert!(
            (b.mm() - (T + gap)).abs() < 1e-9,
            "{amount:?} covered {b:?}"
        );
        let (a2, b2) = overlap(false, amount, gap).cuts(turn, len(T));
        assert_eq!((a2, b2), (b, a), "{amount:?}");
    }
}
