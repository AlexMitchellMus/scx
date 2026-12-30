// Written for solidcorex. Apache-2.0.
//! A screw sweep of a cubic profile cut by a cylinder on its axis ([`super::screw_cylinder_under`],
//! row PF4280): the profile runs from `(5, 0, 0)` to `(6, 0, 0.5)` bowed off the chord, screwed
//! about `z` at pitch 2 through two turns, and the cylinder of radius 5.5 stands on `z`. The
//! profile crosses the radius once, so the wall meets the cylinder along one helix of radius
//! 5.5 through both turns. The certified form reads only straight spans; the sampled arm finds
//! the crossing by samples.

use core::f64::consts::TAU;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Procedural, Screw, Surface, Sweep, offset_screwed};

use super::{Closed, Intersection, intersect, screw_cylinder_under};

const RADIUS: f64 = 5.5;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

fn within() -> Length {
    res().approx()
}

/// The bowed cubic flank screwed about `z` at pitch 2 through two turns, and its extent.
fn flank() -> (Procedural, Extent2d) {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res()).unwrap();
    let cubic = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [5.0, 0.0, 0.0],
            [5.3, 0.0, 0.25],
            [5.7, 0.0, 0.3],
            [6.0, 0.0, 0.5],
        ],
        None,
    )
    .unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(cubic.into()), range, m).unwrap();
    (
        Procedural::new(sweep).unwrap(),
        Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap(),
    )
}

/// The cylinder of radius 5.5 on `z`, from height -1 to 9.
fn cylinder() -> (Surface, Extent2d) {
    let f = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(f, Length::from_mm(RADIUS), Sense::Forward).unwrap();
    (
        Surface::Cylinder(c),
        Extent2d::from_bounds(0.0, 0.0, TAU * RADIUS, 10.0).unwrap(),
    )
}

/// Under Sample the sampled arm answers one helix on the cylinder through both turns, its
/// mark the site's; under Prove the certified form has no answer for a cubic profile and no
/// mark is made (the caller traces the net).
#[test]
fn a_cubic_flank_meets_a_coaxial_cylinder_by_sampled_rows_under_sample_only() {
    let (wall, we) = flank();
    let (c, ce) = cylinder();
    let mut mark = None;
    let proved = screw_cylinder_under(Proofs::Prove, (&wall, &we), (&c, &ce), within(), true)
        .settle_with(|m| mark = Some(m));
    assert!(proved.is_none(), "{proved:?}");
    assert!(mark.is_none());
    let sampled = screw_cylinder_under(Proofs::Sample, (&wall, &we), (&c, &ce), within(), true)
        .settle_with(|m| mark = Some(m));
    assert_eq!(
        mark.map(|m| m.site().owed()),
        Some(Owed::ScrewCylinderSampled)
    );
    let Some(Intersection::Pieces { curves, .. }) = sampled else {
        panic!("{sampled:?}");
    };
    assert_eq!(curves.len(), 1);
    let c = &curves[0];
    let mut lowest = f64::INFINITY;
    let mut highest = f64::NEG_INFINITY;
    for i in 0..=64 {
        let p = c
            .curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 64.0);
        let rho = scx_num::fmath::hypot(p.x, p.y);
        assert!((rho - RADIUS).abs() < 1e-6, "{rho}");
        lowest = lowest.min(p.z);
        highest = highest.max(p.z);
    }
    // Two turns at pitch 2: the helix rises 4.
    assert!((highest - lowest - 4.0).abs() < 1e-6, "{lowest} {highest}");
    // The curve is the net's own row: its given pcurve on the net maps onto it.
    let on_net = c.pcurves[0].as_ref().expect("the net's row is given");
    for i in 0..=64 {
        let t = c.span.min() + c.span.length() * f64::from(i) / 64.0;
        let [u, v] = on_net.curve.point(t, Approach::Above).unwrap();
        let q = Point3::from_array(wall.net().point([u, v], [Approach::Above; 2]).unwrap());
        assert!((q - c.curve.point(t)).length() < 1e-9, "{t}");
    }
}

/// The same flank as a plain net, as a face moved off a thread is stored, is cut by the cylinder in
/// closed form with nothing sampled, whichever comes first (row PF11534): one row of the net itself, at
/// the radius, through both turns. A cylinder the profile stands clear of meets it nowhere; one about
/// another axis, and a net that is no screw's sweep, go the general way as before.
#[test]
fn a_flank_stored_as_a_net_meets_a_coaxial_cylinder_along_its_own_row() {
    let (wall, we) = flank();
    // A move leaves its rounding on the net: every other row off by more than an exact arc may be.
    let n = wall.shared_net();
    let mut pts = n.points().clone();
    for i in (3..pts.nrows()).step_by(2) {
        for p in pts.row_mut(i).unwrap() {
            p[0] += 3e-10;
        }
    }
    let net = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        pts,
        n.weights().cloned(),
    );
    let net = Surface::Nurbs(net.unwrap().into());
    let acc = [Accuracy::ZERO; 2];
    let (c, ce) = cylinder();
    for wall_first in [true, false] {
        let found = if wall_first {
            intersect(&net, &we, &c, &ce, acc, res())
        } else {
            intersect(&c, &ce, &net, &we, acc, res())
        };
        let Closed::Solved(Intersection::Pieces { curves, points }) = found else {
            panic!("{found:?}");
        };
        assert!(points.is_empty());
        assert_eq!(curves.len(), 1);
        let got = &curves[0];
        let row = got.pcurves[usize::from(!wall_first)].as_ref().unwrap();
        let mut heights = [f64::INFINITY, f64::NEG_INFINITY];
        for i in 0..=64 {
            let t = got.span.min() + got.span.length() * f64::from(i) / 64.0;
            let p = got.curve.point(t);
            let rho = scx_num::fmath::hypot(p.x, p.y);
            assert!((rho - RADIUS).abs() < 1e-9, "{rho}");
            let [u, v] = row.curve.point(t, Approach::Above).unwrap();
            assert!(net.point(Point2::new(u, v)).distance(p) < 1e-9, "{t}");
            heights = [heights[0].min(p.z), heights[1].max(p.z)];
        }
        // two turns at pitch 2
        assert!((heights[1] - heights[0] - 4.0).abs() < 1e-9, "{heights:?}");
    }
    let about = |x: f64, r: f64| {
        let f = Frame::new(Point3::new(x, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
        let ce = Extent2d::from_bounds(0.0, 0.0, TAU * r, 10.0).unwrap();
        intersect(&net, &we, &Surface::Cylinder(c), &ce, acc, res())
    };
    assert!(matches!(
        about(0.0, 6.01),
        Closed::Solved(Intersection::Empty)
    ));
    assert!(matches!(about(0.01, RADIUS), Closed::General));
    let Surface::Nurbs(n) = &net else { panic!() };
    let mut pts = n.points().clone();
    pts.row_mut(6).unwrap()[1][2] += 1e-3;
    let bent = NurbsSurface::new(
        n.knot_vector(ParamAxis::U).clone(),
        n.knot_vector(ParamAxis::V).clone(),
        pts,
        n.weights().cloned(),
    )
    .unwrap();
    let bent = intersect(&Surface::Nurbs(bent.into()), &we, &c, &ce, acc, res());
    assert!(matches!(bent, Closed::General));
}

/// A straight flank's offset (the pin's linear fit, row PF4397) is a screw sweep of straight
/// spans, so the certified form answers it under Prove with no mark: the route the pin's
/// `thread_cylinder_section` certifies on its linear profile, which the sampled arm stands
/// in for only on a profile of other spans.
#[test]
fn a_straight_flanks_offset_meets_a_coaxial_cylinder_by_the_certified_form() {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res()).unwrap();
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[5.0, 0.0, 0.0], [6.0, 0.0, 0.5]],
        None,
    )
    .unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(line.into()), range, m).unwrap();
    let flank = Surface::Procedural(std::sync::Arc::new(Procedural::new(sweep).unwrap()));
    let offset = offset_screwed(
        &flank,
        0.05,
        within().mm() * 0.5,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .expect("a screwed line offsets");
    let Surface::Procedural(wall) = &offset.surface else {
        panic!("{:?}", offset.surface);
    };
    let we = Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap();
    let (c, ce) = cylinder();
    // The flank itself as a net keeps the traced meeting (row PF11534).
    let Surface::Procedural(own) = &flank else {
        panic!("{flank:?}");
    };
    let net = Surface::Nurbs(own.shared_net().clone());
    let met = intersect(&net, &we, &c, &ce, [Accuracy::ZERO; 2], res());
    assert!(matches!(met, Closed::General), "{met:?}");
    let mut mark = None;
    let proved = screw_cylinder_under(Proofs::Prove, (wall, &we), (&c, &ce), within(), true)
        .settle_with(|m| mark = Some(m));
    assert!(mark.is_none());
    let Some(Intersection::Pieces { curves, .. }) = proved else {
        panic!("{proved:?}");
    };
    assert_eq!(curves.len(), 1);
    let c = &curves[0];
    for i in 0..=64 {
        let p = c
            .curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 64.0);
        let rho = scx_num::fmath::hypot(p.x, p.y);
        assert!((rho - RADIUS).abs() < 1e-6, "{rho}");
    }
}

/// The pin certifies its offset flank's rail against the exact offset section
/// (`cylinder_section::exact_section_rail_error`, and `wall_chart_error` for the trim, row
/// PF4459). scx takes the rail on the net, the face itself ([`super::screw::On::Net`]), and
/// keeps the net's distance from the exact offset as the face's fit: the rail stands from the
/// exact offset `S + d n` of the source at its own `uv` within the fit's bound and the net's,
/// which is what the pin's pair bounds, here over the whole flank and not at the rail alone.
#[test]
fn an_offset_flanks_rail_stands_within_the_fit_of_the_exact_offset() {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, 2.0, turn, None, res()).unwrap();
    let line = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[5.0, 0.0, 0.0], [6.0, 0.0, 0.5]],
        None,
    )
    .unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(line.into()), range, m).unwrap();
    let source = Procedural::new(sweep).unwrap();
    let d = 0.05;
    let offset = offset_screwed(
        &Surface::Procedural(std::sync::Arc::new(source.clone())),
        d,
        within().mm() * 0.5,
        Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .expect("a screwed line offsets");
    let Surface::Procedural(wall) = &offset.surface else {
        panic!("{:?}", offset.surface);
    };
    let we = Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap();
    let (c, ce) = cylinder();
    let proved = screw_cylinder_under(Proofs::Prove, (wall, &we), (&c, &ce), within(), true)
        .settle_with(|_| ());
    let Some(Intersection::Pieces { curves, .. }) = proved else {
        panic!("{proved:?}");
    };
    let [rail] = curves.as_slice() else {
        panic!("one helix, got {}", curves.len());
    };
    let on_net = rail.pcurves[0].as_ref().expect("the net's row is given");
    let bound = offset.bound + wall.bound() + on_net.gap.mm();
    let mut worst: f64 = 0.0;
    for i in 0..=256 {
        let t = rail.span.min() + rail.span.length() * f64::from(i) / 256.0;
        let [u, v] = on_net.curve.point(t, Approach::Above).unwrap();
        let uv = Point2::new(u, v);
        let n = source.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
        let exact = source.point(uv) + n * d;
        worst = worst.max((rail.curve.point(t) - exact).length());
    }
    assert!(
        worst <= bound,
        "the rail stands {worst:e} from the exact offset, past {bound:e}"
    );
}
