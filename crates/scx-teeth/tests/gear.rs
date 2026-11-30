// Written for solidcorex. Apache-2.0.
// (docs/research/79-layer4-sketch-teeth-dxf.md TE9 truths, §32.)
//! Spur gears from the one rack: the base radius, the contact ratio against a construction of
//! the line of action in the plane, the tight centre distance and the backlash against the
//! textbook closed forms, undercut exactly below `z_min = 2/sin^2 a`, and internal pairs that
//! mesh clear where theory says so (certified gaps through a cycle) and are refused by name
//! where they would not.
#![allow(clippy::panic, clippy::indexing_slicing)] // a test helper names the case it fails on

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_teeth::gear::{GearMesh, InternalGear, Wheel, inv_inverse, mesh, tight_centre_distance};
use scx_teeth::mesh::{Gap, Material};
use scx_teeth::pair::{Motion, Pair, Part};
use scx_teeth::{InvoluteRack, Member, Quantity, RackCut, TeethError, TeethRefusal, inv};

fn sq(x: f64) -> f64 {
    x * x
}

fn deg(d: f64) -> f64 {
    d.to_radians()
}

fn cut(rack: &InvoluteRack) -> RackCut {
    rack.cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"))
}

fn ring(rack: &InvoluteRack) -> InternalGear {
    rack.internal().unwrap_or_else(|e| panic!("{e}"))
}

fn spur(module: f64, teeth: u32, shift: f64, thinning: f64) -> InvoluteRack {
    InvoluteRack {
        shift,
        thinning,
        ..InvoluteRack::spur(module, teeth)
    }
}

/// The ISO rack with a smaller tip round (0.1 modules): its straight flank reaches deeper, so
/// the pinion's involute does too. Profile A's form circle is where a standard external mate's
/// tip meets the flank; an internal mate reaches deeper (refused by name below).
fn fine(module: f64, teeth: u32, shift: f64, thinning: f64) -> InvoluteRack {
    InvoluteRack {
        tip_round: 0.1,
        ..spur(module, teeth, shift, thinning)
    }
}

/// [`fine`] with the addendum shortened to 0.8 modules: for an internal gear, whose tips reach
/// deeper into the pinion than an external gear's.
fn short(module: f64, teeth: u32, shift: f64, thinning: f64) -> InvoluteRack {
    InvoluteRack {
        addendum: 0.8,
        ..fine(module, teeth, shift, thinning)
    }
}

fn worked(p: &RackCut, w: Wheel<'_>, a: f64) -> GearMesh {
    mesh(p, w, a).unwrap_or_else(|e| panic!("{e}"))
}

fn refusal(e: Result<GearMesh, TeethError>) -> TeethRefusal {
    match e {
        Err(e) => e.refusal().unwrap_or_else(|| panic!("{e}")),
        Ok(m) => panic!("accepted: {m:?}"),
    }
}

fn close(got: f64, want: f64, rel: f64) -> bool {
    (got - want).abs() <= rel * want.abs().max(1.0)
}

#[test]
fn base_radius_is_pitch_radius_times_cos_a_for_both_kinds() {
    for (m, z, a) in [
        (1.0, 40, 20.0),
        (2.5, 71, 14.5),
        (0.8, 57, 25.0),
        (3.0, 40, 30.0),
    ] {
        let rack = InvoluteRack {
            pressure_angle: deg(a),
            tip_round: 0.05,
            // A full dedendum (1.25) would point the internal gear's spaces at 30 degrees.
            dedendum: 1.0,
            ..InvoluteRack::spur(m, z)
        };
        let want = m * f64::from(z) / 2.0 * fmath::cos(deg(a));
        let (g, r) = (cut(&rack), ring(&rack));
        assert!(close(g.base_radius(), want, 1e-15), "{m} {z} {a}");
        assert!(close(r.base_radius(), want, 1e-15), "{m} {z} {a}");
        assert!(close(r.pitch_radius(), m * f64::from(z) / 2.0, 1e-15));
        // The internal gear's tips are an addendum inside the pitch circle, its roots a
        // dedendum outside, its teeth half the pitch thick.
        assert!(close(r.tip_radius(), r.pitch_radius() - m, 1e-15));
        assert!(close(r.root_radius(), r.pitch_radius() + m, 1e-15));
        assert!(close(r.tooth_thickness(), PI * m / 2.0, 1e-15));
    }
}

/// The contact ratio from the plane: the line of action through the pitch point at the working
/// pressure angle, cut by the tip discs (external: inside both; internal: inside the pinion's,
/// outside the wheel's, the stretch through the pitch point), over the base pitch.
fn contact_ratio_in_the_plane(
    internal: bool,
    a: f64,
    rb: [f64; 2],
    ra: [f64; 2],
    base_pitch: f64,
) -> f64 {
    let between = if internal {
        rb[1] - rb[0]
    } else {
        rb[1] + rb[0]
    };
    let aw = fmath::acos(between / a);
    let r1 = a * rb[0] / between;
    let p = [r1, 0.0];
    let d = [fmath::sin(aw), fmath::cos(aw)];
    let o2 = if internal { [-a, 0.0] } else { [a, 0.0] };
    // `t` with |p + t d - o| = r: t^2 + 2 t (p - o).d + |p - o|^2 - r^2 = 0.
    let crossings = |o: [f64; 2], r: f64| {
        let q = [p[0] - o[0], p[1] - o[1]];
        let b = q[0] * d[0] + q[1] * d[1];
        let c = q[0] * q[0] + q[1] * q[1] - r * r;
        let s = (b * b - c).sqrt();
        (-b - s, -b + s)
    };
    let (p_lo, p_hi) = crossings([0.0, 0.0], ra[0]);
    let (w_lo, w_hi) = crossings(o2, ra[1]);
    let (lo, hi) = if internal {
        // Outside the wheel's tip disc, through t = 0.
        if w_hi <= 0.0 {
            (p_lo.max(w_hi), p_hi)
        } else {
            (p_lo, p_hi.min(w_lo))
        }
    } else {
        (p_lo.max(w_lo), p_hi.min(w_hi))
    };
    (hi - lo) / base_pitch
}

#[test]
fn contact_ratio_is_the_closed_form_and_the_construction_in_the_plane() {
    let pb = |m: f64, a: f64| PI * m * fmath::cos(a);
    for (z1, z2, x1, x2, slack) in [
        (20, 40, 0.0, 0.0, 0.0),
        (18, 61, 0.2, -0.1, 0.0),
        (25, 25, 0.0, 0.0, 0.3),
        (17, 30, 0.4, 0.3, 0.1),
    ] {
        let (p, w) = (cut(&spur(2.0, z1, x1, 0.0)), cut(&spur(2.0, z2, x2, 0.0)));
        let a = tight_centre_distance(&p, Wheel::External(&w)).unwrap_or_else(|e| panic!("{e}"))
            + slack;
        let g = worked(&p, Wheel::External(&w), a);
        let want = contact_ratio_in_the_plane(
            false,
            a,
            [p.base_radius(), w.base_radius()],
            [p.tip_radius(), w.tip_radius()],
            pb(2.0, deg(20.0)),
        );
        assert!(
            close(g.contact_ratio(), want, 1e-12),
            "{z1} {z2}: {g:?} {want}"
        );
        assert!(close(g.base_pitch(), pb(2.0, deg(20.0)), 1e-15));
    }
    // The standard 20/40 pair of the ISO rack: the textbook number, from the closed form.
    let (p, w) = (
        cut(&InvoluteRack::spur(1.0, 20)),
        cut(&InvoluteRack::spur(1.0, 40)),
    );
    // At exactly `m (z1 + z2) / 2`: the pair touches on both sides, a rounding either way.
    let g = worked(&p, Wheel::External(&w), 30.0);
    assert_eq!(g.backlash(), 0.0);
    let a20 = deg(20.0);
    let rb = |z: f64| z / 2.0 * fmath::cos(a20);
    let want = ((121.0 - sq(rb(20.0))).sqrt() + (441.0 - sq(rb(40.0))).sqrt()
        - 30.0 * fmath::sin(a20))
        / (PI * fmath::cos(a20));
    assert!(
        close(g.contact_ratio(), want, 1e-14),
        "{} {want}",
        g.contact_ratio()
    );
    // Internal pairs.
    for (z1, z2, x1, x2) in [(24, 40, 0.0, 0.0), (24, 60, 0.1, 0.1), (30, 50, 0.2, -0.1)] {
        let p = cut(&fine(1.5, z1, x1, 0.0));
        let w = ring(&short(1.5, z2, x2, 0.0));
        let a = tight_centre_distance(&p, Wheel::Internal(&w)).unwrap_or_else(|e| panic!("{e}"));
        let g = worked(&p, Wheel::Internal(&w), a);
        let want = contact_ratio_in_the_plane(
            true,
            a,
            [p.base_radius(), w.base_radius()],
            [p.tip_radius(), w.tip_radius()],
            pb(1.5, deg(20.0)),
        );
        assert!(g.is_internal());
        assert!(
            close(g.contact_ratio(), want, 1e-12),
            "{z1} {z2}: {g:?} {want}"
        );
    }
}

#[test]
fn the_tight_centre_is_the_textbook_one_and_has_no_backlash() {
    let a = deg(20.0);
    let t = fmath::tan(a);
    for (z1, z2, x1, x2) in [
        (20, 45, 0.0, 0.0),
        (13, 40, 0.3, 0.2),
        (19, 33, -0.2, 0.5),
        (30, 31, 0.1, 0.0),
    ] {
        let (p, w) = (cut(&spur(2.0, z1, x1, 0.0)), cut(&spur(2.0, z2, x2, 0.0)));
        let c = tight_centre_distance(&p, Wheel::External(&w)).unwrap_or_else(|e| panic!("{e}"));
        let (f1, f2) = (f64::from(z1), f64::from(z2));
        let aw = inv_inverse(inv(a) + 2.0 * t * (x1 + x2) / (f1 + f2))
            .unwrap_or_else(|| panic!("no angle"));
        let want = (f1 + f2) * 2.0 / 2.0 * fmath::cos(a) / fmath::cos(aw);
        assert!(close(c, want, 1e-13), "{z1} {z2}: {c} {want}");
        if x1 == 0.0 && x2 == 0.0 {
            assert!(close(c, f1 + f2, 1e-15), "{c}");
        }
        let g = worked(&p, Wheel::External(&w), c);
        assert!(g.backlash().abs() < 1e-12, "{g:?}");
        assert!(close(g.working_pressure_angle(), aw, 1e-13));
        let [r1, r2] = g.working_pitch_radii();
        assert!(close(r1 + r2, c, 1e-14) && close(r2 / r1, f2 / f1, 1e-14));
    }
    for (z1, z2, x1, x2) in [(24, 40, 0.0, 0.0), (24, 60, 0.1, 0.1), (30, 50, 0.2, -0.1)] {
        let p = cut(&fine(1.0, z1, x1, 0.0));
        let w = ring(&short(1.0, z2, x2, 0.0));
        let c = tight_centre_distance(&p, Wheel::Internal(&w)).unwrap_or_else(|e| panic!("{e}"));
        let (f1, f2) = (f64::from(z1), f64::from(z2));
        let aw = inv_inverse(inv(a) - 2.0 * t * (x1 + x2) / (f2 - f1))
            .unwrap_or_else(|| panic!("no angle"));
        let want = (f2 - f1) / 2.0 * fmath::cos(a) / fmath::cos(aw);
        assert!(close(c, want, 1e-13), "{z1} {z2}: {c} {want}");
        let g = worked(&p, Wheel::Internal(&w), c);
        assert!(g.backlash().abs() < 1e-12, "{g:?}");
        let [r1, r2] = g.working_pitch_radii();
        assert!(close(r2 - r1, c, 1e-14) && close(r2 / r1, f2 / f1, 1e-14));
    }
}

#[test]
fn backlash_is_the_thinning_on_the_pitch_circle_and_its_normal_times_cos_a() {
    let a = deg(20.0);
    for (t1, t2) in [(0.05, 0.0), (0.02, 0.07), (0.0, 0.1)] {
        let p = cut(&spur(2.0, 21, 0.0, t1));
        let w = cut(&spur(2.0, 50, 0.0, t2));
        let g = worked(&p, Wheel::External(&w), 71.0);
        assert!(close(g.backlash(), t1 + t2, 1e-13), "{g:?}");
        assert!(close(g.normal_backlash(), (t1 + t2) * fmath::cos(a), 1e-13));
        let p = cut(&fine(2.0, 21, 0.0, t1));
        let w = ring(&short(2.0, 56, 0.0, t2));
        let g = worked(&p, Wheel::Internal(&w), 35.0);
        assert!(close(g.backlash(), t1 + t2, 1e-13), "{g:?}");
        assert!(close(g.normal_backlash(), (t1 + t2) * fmath::cos(a), 1e-13));
    }
    // Opening the centre distance by `da` adds `2 da sin(a_w)` of normal backlash, to first
    // order: `j_n(a + da) - j_n(a)` against it, the second order small. An internal pair gains
    // it by closing the centre distance.
    let (p, w) = (cut(&spur(2.0, 21, 0.0, 0.0)), cut(&spur(2.0, 50, 0.0, 0.0)));
    let da = 1e-4;
    let g = worked(&p, Wheel::External(&w), 71.0 + da);
    let want = 2.0 * da * fmath::sin(a);
    assert!((g.normal_backlash() - want).abs() < 1e-7, "{g:?}");
    let (p, w) = (
        cut(&fine(2.0, 21, 0.0, 0.0)),
        ring(&short(2.0, 56, 0.0, 0.0)),
    );
    let g = worked(&p, Wheel::Internal(&w), 35.0 - da);
    assert!((g.normal_backlash() - want).abs() < 1e-7, "{g:?}");
}

#[test]
fn undercut_appears_exactly_below_z_min() {
    // A sharp rack of dedendum 1: undercut below `2 / sin^2 a`.
    for a in [14.5, 17.5, 20.0, 22.5, 25.0, 27.0] {
        let z_min = 2.0 / sq(fmath::sin(deg(a)));
        assert!(z_min.fract() > 1e-6, "{a}");
        let first = z_min.ceil() as u32;
        for z in (first.saturating_sub(4).max(3))..first + 4 {
            let rack = InvoluteRack {
                module: 1.0,
                teeth: z,
                pressure_angle: deg(a),
                addendum: 1.0,
                dedendum: 1.0,
                shift: 0.0,
                tip_round: 0.0,
                thinning: 0.0,
            };
            let g = rack.cut(&mut Budget::unlimited(), &Stop::new());
            let undercut = g.map(|g| g.is_undercut());
            assert_eq!(
                undercut.ok(),
                Some(f64::from(z) < z_min),
                "a {a} z {z} z_min {z_min}"
            );
        }
    }
    // At 30 degrees `z_min` is 8: 7 teeth undercut, 8 not (the rack's tangent point is on the
    // base circle, which is not below it).
    for (z, want) in [(7, true), (8, false)] {
        let rack = InvoluteRack {
            pressure_angle: deg(30.0),
            dedendum: 1.0,
            tip_round: 0.0,
            ..InvoluteRack::spur(1.0, z)
        };
        assert_eq!(cut(&rack).is_undercut(), want, "{z}");
    }
    // A rounded rack undercuts below `2 (h - x) / sin^2 a`, `h = dedendum - tip_round (1 - sin a)`
    // the depth of its straight flank: for ISO 53 profile A at 20 degrees, 17.1.
    for x in [0.0, 0.2, -0.3] {
        let a = deg(20.0);
        let h = 1.25 - 0.38 * (1.0 - fmath::sin(a));
        let z_min = 2.0 * (h - x) / sq(fmath::sin(a));
        let first = z_min.ceil() as u32;
        for z in first - 2..first + 2 {
            let g = cut(&spur(1.0, z, x, 0.0));
            assert_eq!(g.is_undercut(), f64::from(z) < z_min, "x {x} z {z} {z_min}");
        }
    }
}

/// A pair placed as the mesh says: the pinion at the origin, its tooth on +x; an external wheel
/// at `(a, 0)` with a space facing it, turning `-z1/z2` as far; an internal one at `(-a, 0)`,
/// its space on +x, turning `z1/z2` as far.
fn placed(p: &RackCut, w: Wheel<'_>, a: f64) -> Pair {
    let pinion = p.outline().unwrap_or_else(|e| panic!("{e}"));
    let z1 = f64::from(p.teeth());
    let (second, axis, ratio, start) = match w {
        Wheel::External(g) => {
            let z2 = f64::from(g.teeth());
            let o = g.outline().unwrap_or_else(|e| panic!("{e}"));
            (
                Part::new(&o, Material::Inside),
                Point2::new(a, 0.0),
                -z1 / z2,
                PI - PI / z2,
            )
        }
        Wheel::Internal(g) => {
            let z2 = f64::from(g.teeth());
            let o = g.outline().unwrap_or_else(|e| panic!("{e}"));
            (
                Part::new(&o, Material::Outside),
                Point2::new(-a, 0.0),
                z1 / z2,
                0.0,
            )
        }
    };
    Pair {
        first: Part::new(&pinion, Material::Inside),
        second: Part { axis, ..second },
        motion: Motion::Turning { ratio },
        second_start: start,
        cycle: 2.0 * PI / z1,
    }
}

#[test]
fn accepted_pairs_run_clear_with_half_the_normal_backlash_each_side() {
    // Conjugate involutes are parallel along the line of action: where the contact is on the
    // involutes, each side's gap is half the normal backlash, at every turn.
    let thin = 0.04;
    let (p, q) = (
        cut(&spur(1.0, 20, 0.0, thin)),
        cut(&fine(1.0, 24, 0.0, thin)),
    );
    let ext = cut(&spur(1.0, 37, 0.0, thin));
    let int = ring(&short(1.0, 40, 0.0, thin));
    for (p, w, a) in [
        (&p, Wheel::External(&ext), 28.5),
        (&q, Wheel::Internal(&int), 8.0),
    ] {
        let g = worked(p, w, a);
        let half = g.normal_backlash() / 2.0;
        let pair = placed(p, w, a);
        let found = pair
            .through_a_cycle(24, half / 50.0, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{e}"));
        let Gap::Apart { low, high, .. } = found.least else {
            panic!("{found:?}")
        };
        assert!(
            low <= half * (1.0 + 1e-9) && half * 0.97 <= high,
            "{g:?}: {low} {high} {half}"
        );
    }
}

#[test]
fn an_internal_pair_with_too_few_more_teeth_is_refused_and_its_tips_meet() {
    // A pinion of 30 in an internal gear of a few more teeth (the short rack at 20 degrees, at
    // the standard centre distance, with backlash): the tip circles cross where the pinion's
    // tooth, leaving the wheel's space, swings its tip into the wheel's tooth (the textbook
    // trochoid interference). Refused below some count of teeth, accepted from it on.
    let thin = 0.04;
    let p = cut(&fine(1.0, 30, 0.0, thin));
    let at = |z2: u32| {
        let w = ring(&short(1.0, z2, 0.0, thin));
        let a = f64::from(z2 - 30) / 2.0;
        (
            mesh(&p, Wheel::Internal(&w), a),
            placed(&p, Wheel::Internal(&w), a),
        )
    };
    let first = (32..60)
        .find(|&z2| at(z2).0.is_ok())
        .unwrap_or_else(|| panic!("none accepted"));
    assert!(first > 34, "{first}");
    for z2 in 32..60 {
        if z2 < first {
            assert_eq!(
                refusal(at(z2).0),
                TeethRefusal::TrochoidInterference,
                "{z2}"
            );
        } else {
            assert!(at(z2).0.is_ok(), "{z2}");
        }
    }
    // The pair as placed: with flanks half the backlash apart, the parts still meet or overlap
    // at some turn of the cycle, where the tips swing past each other.
    let found = at(32)
        .1
        .through_a_cycle(48, 1e-3, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"));
    assert!(!found.least.is_apart(), "{found:?}");
    // With 40 teeth the same pinion runs clear.
    let (g, pair) = at(40);
    let found = pair
        .through_a_cycle(48, 1e-3, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{e}"));
    assert!(found.least.is_apart(), "{g:?} {found:?}");
    println!("first accepted {first}");
}

#[test]
fn every_other_pair_that_cannot_run_is_refused_by_name() {
    let p = cut(&InvoluteRack::spur(1.0, 20));
    let w = cut(&InvoluteRack::spur(1.0, 40));
    let other = cut(&InvoluteRack::spur(1.25, 40));
    let r = ring(&InvoluteRack::spur(1.0, 60));
    let (p40, r40) = (
        cut(&InvoluteRack::spur(1.0, 40)),
        ring(&InvoluteRack::spur(1.0, 40)),
    );
    let ext = Wheel::External(&w);
    assert_eq!(
        refusal(mesh(&p, Wheel::External(&other), 35.0)),
        TeethRefusal::BasePitchesDiffer
    );
    assert_eq!(
        refusal(mesh(&p40, Wheel::Internal(&r40), 1.0)),
        TeethRefusal::InternalNotLarger
    );
    // Nearer than the tight centre (an internal pair: farther, which pushes the pinion into the
    // wheel's teeth): the teeth overlap.
    assert_eq!(refusal(mesh(&p, ext, 29.99)), TeethRefusal::TeethJam);
    assert_eq!(refusal(mesh(&p, ext, 10.0)), TeethRefusal::TeethJam);
    assert_eq!(
        refusal(mesh(&p, Wheel::Internal(&r), 20.01)),
        TeethRefusal::TeethJam
    );
    // Far enough apart that the tip circles leave the line of action (an internal pair: near
    // enough that there is no line of action, `a < rb2 - rb1`).
    assert_eq!(refusal(mesh(&p, ext, 32.1)), TeethRefusal::NoContact);
    assert_eq!(
        refusal(mesh(&p, Wheel::Internal(&r), 18.5)),
        TeethRefusal::NoContact
    );
    // A pinion of few teeth on a large wheel: the wheel's tip reaches past the pinion's base
    // circle's tangent point.
    let few = InvoluteRack {
        dedendum: 1.0,
        tip_round: 0.0,
        ..InvoluteRack::spur(1.0, 12)
    };
    let few = cut(&few);
    let big = cut(&InvoluteRack::spur(1.0, 200));
    assert_eq!(
        refusal(mesh(&few, Wheel::External(&big), 106.0)),
        TeethRefusal::InvoluteInterference { of: Member::Pinion }
    );
    // The same with the members exchanged: the pinion's tip past the wheel's tangent point,
    // and beyond the wheel's involute.
    let sharp = |z: u32| {
        cut(&InvoluteRack {
            dedendum: 1.0,
            tip_round: 0.0,
            ..InvoluteRack::spur(1.0, z)
        })
    };
    assert_eq!(
        refusal(mesh(&p40, Wheel::External(&sharp(12)), 26.01)),
        TeethRefusal::InvoluteInterference { of: Member::Wheel }
    );
    assert_eq!(
        refusal(mesh(&p, Wheel::External(&sharp(14)), 17.01)),
        TeethRefusal::TipReachesFillet { of: Member::Wheel }
    );
    // Standard internal gears of the ISO rack: their tips reach below the pinion's base circle
    // tangent point (20 in 60, the textbook involute interference), or onto the pinion's root
    // fillet (30 in 50).
    let iso = |z: u32| ring(&InvoluteRack::spur(1.0, z));
    let p30 = cut(&InvoluteRack::spur(1.0, 30));
    assert_eq!(
        refusal(mesh(&p, Wheel::Internal(&iso(60)), 20.0)),
        TeethRefusal::InvoluteInterference { of: Member::Pinion }
    );
    assert_eq!(
        refusal(mesh(&p30, Wheel::Internal(&iso(50)), 10.0)),
        TeethRefusal::TipReachesFillet { of: Member::Pinion }
    );
    // With its addendum shortened to 0.75, the pinion's tip reaches its root rounds instead.
    let thin = |r: InvoluteRack| InvoluteRack {
        thinning: 0.04,
        ..r
    };
    let p30 = cut(&thin(InvoluteRack::spur(1.0, 30)));
    let w = ring(&thin(InvoluteRack {
        addendum: 0.75,
        ..InvoluteRack::spur(1.0, 50)
    }));
    let a = tight_centre_distance(&p30, Wheel::Internal(&w)).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(
        refusal(mesh(&p30, Wheel::Internal(&w), a)),
        TeethRefusal::TipReachesFillet { of: Member::Wheel }
    );
    // Too little root depth for the other's tip: a sharp rack of dedendum 0.98 against an
    // addendum of 1, either way round, and an internal gear of root depth 0.98.
    let shallow = InvoluteRack {
        dedendum: 0.98,
        tip_round: 0.0,
        ..InvoluteRack::spur(1.0, 20)
    };
    let (s, iso20) = (cut(&shallow), cut(&InvoluteRack::spur(1.0, 20)));
    assert_eq!(
        refusal(mesh(&s, Wheel::External(&iso20), 20.0)),
        TeethRefusal::TipReachesRoot { of: Member::Pinion }
    );
    assert_eq!(
        refusal(mesh(&iso20, Wheel::External(&s), 20.0)),
        TeethRefusal::TipReachesRoot { of: Member::Wheel }
    );
    let w = ring(&InvoluteRack {
        dedendum: 0.98,
        tip_round: 0.0,
        ..short(1.0, 40, 0.0, 0.0)
    });
    assert_eq!(
        refusal(mesh(
            &cut(&fine(1.0, 24, 0.0, 0.0)),
            Wheel::Internal(&w),
            8.0
        )),
        TeethRefusal::TipReachesRoot { of: Member::Wheel }
    );
    // Hostile numbers.
    for a in [f64::NAN, 0.0, -1.0, f64::INFINITY] {
        assert!(
            matches!(
                refusal(mesh(&p, ext, a)),
                TeethRefusal::OutOfRange {
                    what: Quantity::CentreDistance,
                    ..
                }
            ),
            "{a}"
        );
    }
    // A standard internal gear of 33 teeth at 20 degrees has its tips inside the base circle.
    assert_eq!(
        InvoluteRack::spur(1.0, 33).internal().map(|_| ()),
        Err(TeethError::Refused(TeethRefusal::TipsBelowBase))
    );
    assert!(InvoluteRack::spur(1.0, 34).internal().is_ok());
    assert_eq!(
        spur(1.0, 60, 0.0, 2.0).internal().map(|_| ()),
        Err(TeethError::Refused(TeethRefusal::ToothThickness))
    );
    assert!(matches!(
        InvoluteRack::spur(f64::NAN, 60).internal(),
        Err(TeethError::Refused(TeethRefusal::OutOfRange {
            what: Quantity::Module,
            ..
        }))
    ));
}

#[test]
fn inv_inverse_inverts_inv_to_the_nearest_double() {
    for d in [0.5, 5.0, 14.5, 20.0, 25.0, 37.0, 60.0, 85.0, 89.9] {
        let a = deg(d);
        let back = inv_inverse(inv(a)).unwrap_or_else(|| panic!("{d}"));
        // `inv` is flat near 0 (`a^3/3`), so the angle is as near as its slope `tan^2 a` lets
        // the doubles of `inv` tell.
        let slope = fmath::tan(a) * fmath::tan(a);
        assert!(
            (back - a).abs() <= 4.0 * f64::EPSILON * (a + a / slope),
            "{d}: {back} {a}"
        );
        // No neighbouring double's inv is nearer.
        let v = inv(a);
        let (lo, hi) = (
            f64::from_bits(back.to_bits() - 1),
            f64::from_bits(back.to_bits() + 1),
        );
        let e = (inv(back) - v).abs();
        assert!(e <= (inv(lo) - v).abs() && e <= (inv(hi) - v).abs(), "{d}");
    }
    for v in [0.0, -1.0, f64::NAN, f64::INFINITY, 1e300] {
        assert_eq!(inv_inverse(v), None, "{v}");
    }
}
