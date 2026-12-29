// Written for solidcorex. Apache-2.0.
//! The shaft spline plan (research 79 TE8): the plan's module from a major radius inverts
//! `module_for_major_radius`, the standard's defaults equal the cited standard's values, the
//! numbers the plan reports are the geometry's, the master spline and seams are placed as the
//! count of teeth says, and every refusal names a number to change.
#![allow(clippy::panic, clippy::indexing_slicing)] // a test helper names the case it fails on

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_teeth::pair::Motion;
use scx_teeth::shaft_spline::{
    Chamfer, ChamferShape, InvoluteNumbers, PlanError, PlanRefusal, SerrationNumbers, SplineForm,
    SplineMake, SplineMaster, SplineNumbers, SplinePlan, SplineQuantity, StraightNumbers,
    cutter_radius, fit_to_shaft_within, module_for_major_radius, plan, same_size, tool_margin,
};
use scx_teeth::straight::{Serration, StraightFit, TipCorner};
use scx_teeth::{HubFit, InvoluteRack, TeethError, TeethRefusal, TooMany};

fn run(n: &SplineNumbers) -> Result<SplinePlan, PlanError> {
    plan(n, &mut Budget::unlimited(), &Stop::new())
}

fn ok(n: &SplineNumbers) -> SplinePlan {
    run(n).unwrap_or_else(|e| panic!("{e}"))
}

fn involute() -> InvoluteNumbers {
    InvoluteNumbers {
        module: Some(1.5),
        side_clearance: 0.05,
        tip_clearance: 0.1,
        ..InvoluteNumbers::default()
    }
}

fn numbers(form: SplineForm, teeth: u32) -> SplineNumbers {
    SplineNumbers {
        form,
        teeth,
        length: 20.0,
        make: SplineMake::Shaft,
        master: SplineMaster::None,
        cutter_diameter: None,
        end_chamfer: None,
        entry_chamfer: None,
    }
}

fn straight() -> StraightNumbers {
    StraightNumbers {
        major_diameter: Some(20.0),
        minor_diameter: 16.0,
        tooth_width: 3.0,
        root_round: 0.0,
        tip: TipCorner::Plain,
        fit: StraightFit {
            side_clearance: 0.05,
            major_clearance: 0.1,
            minor_clearance: 0.1,
            hub_root_round: 0.0,
            hub_tip_round: 0.0,
        },
    }
}

fn serration() -> SerrationNumbers {
    SerrationNumbers {
        major_diameter: Some(20.0),
        minor_diameter: 19.0,
        flank_angle: None,
        root_round: 0.0,
        tip: TipCorner::Plain,
        fit: straight().fit,
    }
}

/// The values the standard gives the 30 degree fillet root basic rack (ISO 4156-1, table of
/// the basic rack; ANSI B92.1 agrees on the major and minor diameters, `(z + 1) / P` and
/// `(z - 1.8) / P`), written out here on their own so a change to the library's constants
/// cannot move them.
#[test]
fn the_standard_defaults_are_the_standards_values() {
    let m = 2.5;
    let rack = InvoluteRack::standard(m, 24);
    assert_eq!(rack.module, m);
    assert_eq!(rack.teeth, 24);
    assert_eq!(rack.pressure_angle, 30.0_f64.to_radians());
    assert_eq!(rack.addendum, 0.5);
    assert_eq!(rack.dedendum, 0.9);
    assert_eq!(rack.tip_round, 0.4);
    assert_eq!((rack.shift, rack.thinning), (0.0, 0.0));
    // The diameters ANSI B92.1 gives a 30 degree fillet root external spline of diametral pitch
    // `P = 1/m` and `N` teeth: major `(N + 1)/P`, minor `(N - 1.8)/P`.
    let cut = rack
        .cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"));
    assert!((2.0 * cut.tip_radius() - (24.0 + 1.0) * m).abs() < 1e-12);
    assert!((2.0 * cut.root_radius() - (24.0 - 1.8) * m).abs() < 1e-12);
    // The hub: its teeth reach half a module inside the pitch circle, sharp roots, no form
    // clearance; the two clearances are the caller's.
    let fit = HubFit::standard(0.05, 0.1);
    assert_eq!(
        (fit.side_clearance, fit.tip_clearance, fit.hub_addendum),
        (0.05, 0.1, 0.5)
    );
    assert_eq!((fit.hub_fillet_radius, fit.form_clearance), (0.0, 0.0));
    assert_eq!(Serration::DEFAULT_FLANK_ANGLE, 90.0);
    // A plan with nothing but the required numbers makes exactly the standard rack.
    let made = ok(&numbers(SplineForm::Involute(involute()), 24)).made;
    let want = InvoluteRack::standard(1.5, 24)
        .cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(made.shaft_major_diameter, 2.0 * want.tip_radius());
    assert_eq!(made.shaft_minor_diameter, 2.0 * want.root_radius());
    assert_eq!(made.pitch_diameter, Some(1.5 * 24.0));
}

#[test]
fn a_given_number_replaces_the_standard_and_only_it() {
    let mut i = involute();
    i.addendum = Some(0.6);
    i.dedendum = Some(1.0);
    i.pressure_angle = Some(25.0);
    i.profile_shift = Some(0.1);
    i.hub_addendum = Some(0.3);
    let made = ok(&numbers(SplineForm::Involute(i), 30)).made;
    let r = 1.5 * 30.0 / 2.0;
    assert!((made.shaft_major_diameter / 2.0 - (r + (0.6 + 0.1) * 1.5)).abs() < 1e-12);
    assert!((made.shaft_minor_diameter / 2.0 - (r - (1.0 - 0.1) * 1.5)).abs() < 1e-12);
    let rb = r * fmath::cos(25.0_f64.to_radians());
    assert!((made.base_diameter.unwrap_or(0.0) / 2.0 - rb).abs() < 1e-12);
}

#[test]
fn the_plans_module_from_a_major_radius_inverts_module_for_major_radius() {
    for (teeth, radius, shift) in [
        (20, 15.0, 0.0),
        (36, 31.25, 0.2),
        (12, 7.0, -0.1),
        (60, 80.0, 0.0),
    ] {
        let mut i = involute();
        i.module = None;
        i.profile_shift = Some(shift);
        i.hub_addendum = Some(0.2);
        let asked = numbers(SplineForm::Involute(i), teeth);
        let fitted = fit_to_shaft_within(&asked, radius);
        let SplineForm::Involute(f) = fitted.form else {
            panic!("form")
        };
        let want = module_for_major_radius(teeth, 0.5, shift, radius);
        assert_eq!(f.module, want);
        let plan = ok(&fitted);
        // The tips lie on the shaft's circle, and the plan's module is the inverse.
        assert!((plan.made.shaft_major_diameter / 2.0 - radius).abs() < 1e-12 * radius);
        let m = plan.made.module.unwrap_or(0.0);
        assert_eq!(Some(m), want);
        assert!((m * (f64::from(teeth) / 2.0 + 0.5 + shift) - radius).abs() < 1e-12 * radius);
    }
    // The inverse is refused where there is none.
    assert_eq!(module_for_major_radius(4, -3.0, 0.0, 5.0), None);
    assert_eq!(module_for_major_radius(4, 0.5, 0.0, -5.0), None);
    assert_eq!(module_for_major_radius(4, 0.5, 0.0, f64::NAN), None);
    // A module that is not there and not fixed is required, naming the module.
    let mut i = involute();
    i.module = None;
    let e = run(&numbers(SplineForm::Involute(i), 20)).err();
    assert_eq!(e.and_then(|e| e.change()), Some(SplineQuantity::Module));
}

#[test]
fn a_size_within_a_thousandth_of_the_shaft_is_the_shafts() {
    let teeth = 20;
    let radius = 15.0;
    let exact = module_for_major_radius(teeth, 0.5, 0.0, radius).unwrap_or(0.0);
    // Given to a few places: the shaft's own, exactly.
    let mut i = involute();
    i.module = Some((exact * 1e4).round() / 1e4);
    let fitted = fit_to_shaft_within(&numbers(SplineForm::Involute(i), teeth), radius);
    let SplineForm::Involute(f) = fitted.form else {
        panic!("form")
    };
    assert_eq!(f.module, Some(exact));
    // A size well off stays.
    i.module = Some(exact * 1.05);
    let fitted = fit_to_shaft_within(&numbers(SplineForm::Involute(i), teeth), radius);
    let SplineForm::Involute(f) = fitted.form else {
        panic!("form")
    };
    assert_eq!(f.module, i.module);
    assert!((same_size(15.0) - 0.015).abs() < 1e-15);
    assert_eq!(same_size(0.1), 1e-3);
    // The straight kinds' major diameter.
    let mut s = straight();
    s.major_diameter = None;
    let fitted = fit_to_shaft_within(&numbers(SplineForm::Straight(s), 6), 10.0);
    let SplineForm::Straight(f) = fitted.form else {
        panic!("form")
    };
    assert_eq!(f.major_diameter, Some(20.0));
    s.major_diameter = Some(20.01);
    let fitted = fit_to_shaft_within(&numbers(SplineForm::Straight(s), 6), 10.0);
    let SplineForm::Straight(f) = fitted.form else {
        panic!("form")
    };
    assert_eq!(f.major_diameter, Some(20.0));
    s.major_diameter = Some(21.0);
    let fitted = fit_to_shaft_within(&numbers(SplineForm::Straight(s), 6), 10.0);
    let SplineForm::Straight(f) = fitted.form else {
        panic!("form")
    };
    assert_eq!(f.major_diameter, Some(21.0));
}

#[test]
fn an_involute_plan_reports_the_geometry_it_made() {
    let p = ok(&numbers(SplineForm::Involute(involute()), 20));
    let m = &p.made;
    let (r, rb) = (15.0, 15.0 * fmath::cos(30.0_f64.to_radians()));
    assert_eq!(m.teeth, 20);
    assert_eq!(m.positions, 20);
    assert!((m.pitch_diameter.unwrap_or(0.0) - 2.0 * r).abs() < 1e-12);
    assert!((m.base_diameter.unwrap_or(0.0) - 2.0 * rb).abs() < 1e-12);
    // The hub clears the shaft by the stated amounts.
    assert!((m.tip_gap - 0.1).abs() < 1e-12);
    assert!((m.hub_minor_diameter / 2.0 - (r - 0.5 * 1.5)).abs() < 1e-12);
    assert!((m.root_gap - (m.hub_minor_diameter - m.shaft_minor_diameter) / 2.0).abs() < 1e-12);
    assert_eq!(m.side_clearance_each, 0.025);
    // The hub turns by half the clearance over the pitch radius each way before it touches.
    assert!((m.turning_play.unwrap_or(0.0) - 0.05 / (2.0 * r)).abs() < 1e-15);
    assert_eq!(m.undercut, Some(false));
    // The pair turns as one, one pitch to a cycle, the hub centred.
    assert_eq!(p.pair.second_start, 0.0);
    assert_eq!(p.pair.motion, Motion::Turning { ratio: 1.0 });
    assert_eq!(p.pair.cycle, TAU / 20.0);
    assert_eq!(p.tooth_pitch, TAU / 20.0);
    assert_eq!(p.tooth_at, 0.0);
    assert!(p.master.is_none() && p.hub_arc_on_shaft.is_none());
    assert_eq!(p.spaced_teeth.len(), 20);
}

#[test]
fn straight_and_serrated_plans_report_the_diameters() {
    let s = ok(&numbers(SplineForm::Straight(straight()), 8)).made;
    assert_eq!(
        (s.shaft_major_diameter, s.shaft_minor_diameter),
        (20.0, 16.0)
    );
    // The hub's spaces reach the major clearance past the tips, its teeth the minor clearance
    // inside the roots.
    assert!((s.tip_gap - 0.1).abs() < 1e-12);
    assert!((s.hub_major_diameter - 20.2).abs() < 1e-12);
    assert!(s.pitch_diameter.is_none() && s.turning_play.is_none());
    let sr = ok(&numbers(SplineForm::Serration(serration()), 30)).made;
    assert_eq!(
        (sr.shaft_major_diameter, sr.shaft_minor_diameter),
        (20.0, 19.0)
    );
    // The right-angled serration's flanks meet where its tooth is a point: a tooth's flank
    // runs from the mean circle a quarter pitch off the middle line, at 45 degrees.
    let tip = sr.sharp_tip_diameter.unwrap_or(0.0);
    let mean = (20.0 + 19.0) / 4.0;
    let (qs, qc) = fmath::sin_cos(core::f64::consts::PI / 60.0);
    let want = (mean * qc + mean * qs) * 2.0;
    assert!((tip - want).abs() < 1e-12, "{tip} {want}");
}

#[test]
fn a_master_spline_is_placed_by_the_count_of_teeth() {
    let mut n = numbers(SplineForm::Involute(involute()), 20);
    n.master = SplineMaster::ToothOut { angle: 90.0 };
    let p = ok(&n);
    let place = p
        .master
        .map_or_else(|| panic!("no master"), |m| m.placement);
    // The middle at 90 degrees is tooth 5 of 20 (18 degrees apiece), with no turn.
    assert_eq!(place.tooth, 5);
    assert_eq!(p.made.positions, 1);
    assert_eq!(p.made.master_tooth, Some(5));
    assert!(p.made.master_turn.unwrap_or(1.0).abs() < 1e-14);
    assert_eq!(p.pair.cycle, TAU);
    // The tooth opposite it stands, and the tooth left out has no space of its own.
    assert!((p.tooth_at - TAU * 15.0 / 20.0).abs() < 1e-12);
    assert_eq!(p.spaced_teeth.len(), 19);
    assert!(p.spaced_teeth.iter().all(|t| t.tooth != 5));
    // A seam lies half a pitch past a spaced tooth on the shaft and on a tooth over the hub.
    let pitch = TAU / 20.0;
    assert!((p.shaft_seam - 0.5 * pitch).abs() < 1e-12);
    assert!(p.hub_seam.abs() < 1e-12);
    // An angle between two teeth turns the whole spline by the difference, at most half a
    // pitch.
    n.master = SplineMaster::ToothOut { angle: 95.0 };
    let q = ok(&n);
    assert!((q.made.master_turn.unwrap_or(0.0) - 5.0_f64.to_radians()).abs() < 1e-12);
    assert!(q.made.master_turn.unwrap_or(9.0).abs() <= pitch / 2.0);
    // A wide tooth lies half a pitch on: the space between teeth 4 and 5 at 81 degrees.
    n.master = SplineMaster::WideTooth { angle: 81.0 };
    let w = ok(&n);
    assert_eq!(w.made.master_tooth, Some(4));
    assert!(w.made.master_turn.unwrap_or(1.0).abs() < 1e-12);
    // The hub's arc, laid over the shaft, starts where the hub's start puts it.
    let on = w.hub_arc_on_shaft.unwrap_or_else(|| panic!("no arc"));
    let own = w.master.map_or_else(|| panic!("no master"), |m| m.hub_arc);
    assert_eq!(on.start, own.start + w.pair.second_start);
}

#[test]
fn chamfers_make_their_sizes() {
    let mut n = numbers(SplineForm::Involute(involute()), 20);
    n.end_chamfer = Some(Chamfer {
        size: 0.5,
        shape: ChamferShape::Equal,
    });
    n.entry_chamfer = Some(Chamfer {
        size: 0.4,
        shape: ChamferShape::Across(0.8),
    });
    let p = ok(&n);
    let e = p.end_chamfer.unwrap_or_else(|| panic!("no chamfer"));
    assert_eq!((e.axial, e.radial), (0.5, 0.5));
    let e = p.entry_chamfer.unwrap_or_else(|| panic!("no chamfer"));
    assert_eq!((e.axial, e.radial), (0.4, 0.8));
    // An angle to the round face: 60 degrees across `size tan 60`; 45 degrees across `size`.
    n.end_chamfer = Some(Chamfer {
        size: 1.0,
        shape: ChamferShape::Angle(60.0),
    });
    let e = ok(&n).end_chamfer.unwrap_or_else(|| panic!("no chamfer"));
    assert!((e.radial - 3.0_f64.sqrt()).abs() < 1e-14);
    n.end_chamfer = Some(Chamfer {
        size: 1.0,
        shape: ChamferShape::Angle(45.0),
    });
    let e = ok(&n).end_chamfer.unwrap_or_else(|| panic!("no chamfer"));
    assert!((e.radial - 1.0).abs() < 1e-14);
    // A size of 0 is no chamfer; bad numbers are refused naming themselves.
    n.end_chamfer = Some(Chamfer {
        size: 0.0,
        shape: ChamferShape::Equal,
    });
    assert!(ok(&n).end_chamfer.is_none());
    for (c, want) in [
        (
            Chamfer {
                size: -1.0,
                shape: ChamferShape::Equal,
            },
            SplineQuantity::EndChamfer,
        ),
        (
            Chamfer {
                size: f64::NAN,
                shape: ChamferShape::Equal,
            },
            SplineQuantity::EndChamfer,
        ),
        (
            Chamfer {
                size: 1.0,
                shape: ChamferShape::Across(0.0),
            },
            SplineQuantity::EndChamferDistance2,
        ),
        (
            Chamfer {
                size: 1.0,
                shape: ChamferShape::Angle(90.0),
            },
            SplineQuantity::EndChamferAngle,
        ),
        (
            Chamfer {
                size: 1.0,
                shape: ChamferShape::Angle(0.0),
            },
            SplineQuantity::EndChamferAngle,
        ),
    ] {
        n.end_chamfer = Some(c);
        assert_eq!(run(&n).err().and_then(|e| e.change()), Some(want), "{c:?}");
    }
}

#[test]
fn a_hub_and_a_cutter_need_room() {
    let mut n = numbers(SplineForm::Involute(involute()), 20);
    let base = ok(&n).made;
    let (major, shaft_minor) = (
        base.hub_major_diameter / 2.0,
        base.shaft_minor_diameter / 2.0,
    );
    let least = 2.0 * (major + 0.5 * (major - shaft_minor));
    n.make = SplineMake::Both {
        hub_diameter: least * 1.001,
    };
    ok(&n);
    n.make = SplineMake::Hub { diameter: least };
    match run(&n) {
        Err(PlanError::Refused(PlanRefusal::NoRim { above })) => {
            assert!((above - least).abs() < 1e-12);
        }
        other => panic!("{other:?}"),
    }
    n.make = SplineMake::Hub {
        diameter: f64::INFINITY,
    };
    assert_eq!(
        run(&n).err().and_then(|e| e.change()),
        Some(SplineQuantity::HubDiameter)
    );
    // The cutter must reach past the depth with its margin: radius above `depth + 2 margin`.
    n.make = SplineMake::Shaft;
    let (root, top) = (
        base.shaft_minor_diameter / 2.0,
        base.shaft_major_diameter / 2.0,
    );
    let margin = tool_margin(top - root);
    assert_eq!(margin, 0.1 * (top - root));
    let least = 2.0 * (top + margin - root + margin);
    n.cutter_diameter = Some(least * 1.0001);
    ok(&n);
    n.cutter_diameter = Some(least);
    assert!(matches!(
        run(&n),
        Err(PlanError::Refused(PlanRefusal::CutterTooSmall { .. }))
    ));
    assert_eq!(
        cutter_radius(least * 1.0001, root, top + margin, margin),
        Ok(least * 1.0001 / 2.0)
    );
    assert!(cutter_radius(f64::NAN, root, top, margin).is_err());
    assert_eq!(tool_margin(-5.0), 1e-3);
    assert_eq!(tool_margin(0.0), 1e-3);
}

#[test]
fn refusals_name_the_number_to_change() {
    let case = |f: &dyn Fn(&mut InvoluteNumbers), teeth: u32| {
        let mut i = involute();
        f(&mut i);
        run(&numbers(SplineForm::Involute(i), teeth)).err()
    };
    let named = |e: Option<PlanError>| e.and_then(|e| e.change());
    assert_eq!(
        named(case(&|i| i.module = Some(-1.0), 20)),
        Some(SplineQuantity::Module)
    );
    assert_eq!(named(case(&|_| {}, 0)), Some(SplineQuantity::Teeth));
    assert_eq!(
        named(case(&|i| i.pressure_angle = Some(0.0), 20)),
        Some(SplineQuantity::PressureAngle)
    );
    assert_eq!(
        named(case(&|i| i.pressure_angle = Some(f64::NAN), 20)),
        Some(SplineQuantity::PressureAngle)
    );
    assert_eq!(
        named(case(&|i| i.thinning = Some(5.0), 20)),
        Some(SplineQuantity::Thinning)
    );
    assert_eq!(
        named(case(&|i| i.dedendum = Some(11.0), 20)),
        Some(SplineQuantity::Dedendum)
    );
    assert_eq!(
        named(case(&|i| i.root_fillet = Some(2.0), 20)),
        Some(SplineQuantity::RootFillet)
    );
    assert_eq!(
        named(case(&|i| i.side_clearance = -1.0, 20)),
        Some(SplineQuantity::SideClearance)
    );
    assert_eq!(
        named(case(&|i| i.tip_clearance = -1.0, 20)),
        Some(SplineQuantity::TipClearance)
    );
    assert_eq!(
        named(case(&|i| i.hub_addendum = Some(100.0), 20)),
        Some(SplineQuantity::HubAddendum)
    );
    // The error carries the tooth modules' own cause.
    let e = case(&|i| i.dedendum = Some(11.0), 20).unwrap_or_else(|| panic!("accepted"));
    assert!(matches!(
        e,
        PlanError::Teeth {
            cause: TeethError::Refused(TeethRefusal::RootInsideAxis),
            ..
        }
    ));
    // The planner's own numbers.
    let mut n = numbers(SplineForm::Involute(involute()), 20);
    for length in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        n.length = length;
        assert_eq!(named(run(&n).err()), Some(SplineQuantity::Length));
    }
    n.length = 1.0;
    n.master = SplineMaster::ToothOut { angle: 400.0 };
    assert_eq!(named(run(&n).err()), Some(SplineQuantity::MasterAngle));
    n.master = SplineMaster::ToothOut { angle: f64::NAN };
    assert_eq!(named(run(&n).err()), Some(SplineQuantity::MasterAngle));
    // Straight kinds.
    let mut s = straight();
    s.minor_diameter = 25.0;
    assert_eq!(
        named(run(&numbers(SplineForm::Straight(s), 6)).err()),
        Some(SplineQuantity::MinorDiameter)
    );
    let mut s = straight();
    s.tooth_width = 30.0;
    assert_eq!(
        named(run(&numbers(SplineForm::Straight(s), 6)).err()),
        Some(SplineQuantity::ToothWidth)
    );
    let mut s = straight();
    s.major_diameter = None;
    assert_eq!(
        named(run(&numbers(SplineForm::Straight(s), 6)).err()),
        Some(SplineQuantity::MajorDiameter)
    );
    let mut s = serration();
    s.flank_angle = Some(180.0);
    assert_eq!(
        named(run(&numbers(SplineForm::Serration(s), 20)).err()),
        Some(SplineQuantity::FlankAngle)
    );
}

#[test]
fn the_work_is_the_callers_budget() {
    let n = numbers(SplineForm::Involute(involute()), 20);
    let mut one = Budget::new(1);
    let e = plan(&n, &mut one, &Stop::new()).err();
    assert!(matches!(
        e,
        Some(PlanError::Teeth {
            cause: TeethError::Exhausted(_),
            change: None
        })
    ));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        plan(&n, &mut Budget::unlimited(), &stop).err(),
        Some(PlanError::Teeth {
            cause: TeethError::Stopped(_),
            ..
        })
    ));
}

#[test]
fn plausible_and_hostile_numbers_give_a_plan_or_a_named_refusal() {
    let mut accepted = 0;
    let mut state = 17_u64;
    let mut next = move || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    for _ in 0..300 {
        let teeth = 3 + (next() * 60.0) as u32;
        let mut i = involute();
        i.module = Some(0.3 + 4.0 * next());
        i.pressure_angle = Some(20.0 + 25.0 * next());
        i.profile_shift = Some(next() - 0.5);
        i.thinning = Some(next() * 0.1);
        i.hub_addendum = Some(0.2);
        let n = numbers(SplineForm::Involute(i), teeth);
        match run(&n) {
            Ok(p) => {
                accepted += 1;
                assert!(p.made.shaft_minor_diameter < p.made.shaft_major_diameter);
                assert!(p.made.hub_minor_diameter < p.made.hub_major_diameter);
                assert!(p.made.tip_gap >= 0.0);
            }
            Err(e) => assert!(
                e.change().is_some() || matches!(e.kind(), scx_num::error::ErrorKind::Refused),
                "{e}"
            ),
        }
    }
    assert!(accepted > 50, "{accepted}");
    // Hostile numbers anywhere never panic.
    for h in [
        f64::NAN,
        f64::INFINITY,
        -f64::INFINITY,
        0.0,
        -0.0,
        1e300,
        -1e300,
        f64::MIN_POSITIVE,
    ] {
        let mut i = involute();
        i.module = Some(h);
        i.addendum = Some(h);
        i.side_clearance = h;
        let _ = run(&numbers(SplineForm::Involute(i), 20));
        let mut s = straight();
        s.major_diameter = Some(h);
        s.tooth_width = h;
        let _ = run(&numbers(SplineForm::Straight(s), 6));
        let mut r = serration();
        r.minor_diameter = h;
        r.flank_angle = Some(h);
        let _ = run(&numbers(SplineForm::Serration(r), 6));
    }
    for teeth in [0, 1, 2, u32::MAX] {
        let _ = plan(
            &numbers(SplineForm::Involute(involute()), teeth),
            &mut Budget::new(10_000),
            &Stop::new(),
        );
    }
}

/// More teeth than a plan may list are refused by the count, for every form and without a budget
/// that ends, before the list is made.
#[test]
fn too_many_teeth_are_refused_before_they_are_listed() {
    for form in [
        SplineForm::Involute(involute()),
        SplineForm::Straight(straight()),
        SplineForm::Serration(serration()),
    ] {
        for teeth in [1 + (1 << 20), u32::MAX] {
            let got = plan(
                &numbers(form, teeth),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            assert!(
                matches!(
                    got,
                    Err(PlanError::Teeth {
                        change: Some(SplineQuantity::Teeth),
                        cause: TeethError::TooMany(TooMany { teeth: n, .. }),
                    }) if n == teeth
                ),
                "{teeth}: {got:?}"
            );
        }
    }
}
