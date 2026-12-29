// Written for solidcorex. Apache-2.0.
//! Holes cut through curved sheets by a tube, patched tangent to the sheet. The rim
//! is the traced crossing of the two, many short spans a side, which the ring fill replaces by a
//! simpler side: that one has to stay near enough to the edge for a curve on the patch to follow
//! the edge within the resolution, however large the body is.
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{Cut, trim, trim_by_dropped_curves};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_curve::{Circle, Curve};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Polycurve, Segment};
use scx_repair::{Continuity, patch_loop};
use scx_stitch::open_edges;
use scx_surface::{Cone, Cylinder, Surface};

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn swept(segments: Vec<Segment>, on: &Frame, from: f64, to: f64) -> Brep {
    let profile = Polycurve::new(segments, Document::default().resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(from), Length::from_mm(to));
    under(Proofs::Prove, |cx| {
        scx_make::extrude_sheet(&profile, on, span, cx)
    })
    .unwrap()
    .body
}

/// How far an arc of radius `r` has dropped at `x` from its top.
fn drop(r: f64, x: f64) -> f64 {
    r - (r * r - x * x).sqrt()
}

/// A sheet 100 square bent to the radius `r` about y, its top at the origin.
fn bent(r: f64) -> Brep {
    let at = |x: f64| Point2::new(x, -drop(r, 50.0));
    let arc = Segment::arc(Point2::new(0.0, -r), at(-50.0), at(50.0), Sense::Reversed);
    let on = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    swept(vec![arc], &on, -50.0, 50.0)
}

/// The four quarters of the ellipse of half axes `a` and `b` about the origin.
fn ellipse(a: f64, b: f64) -> Vec<Segment> {
    let p = Point2::new;
    let e = [p(a, 0.0), p(0.0, b), p(-a, 0.0), p(0.0, -b)];
    (0..4)
        .map(|k| {
            Segment::ellipse(
                p(0.0, 0.0),
                Vec2::new(a, 0.0),
                b / a,
                [e[k], e[(k + 1) % 4]],
                Sense::Forward,
            )
        })
        .collect()
}

/// `sheet` cut by `tube` and its hole patched, both under `proofs`: a clean sheet whose patch
/// follows its rim within the resolution with no edge raised, and has the area of what was cut
/// out within `share` of it.
fn cut_and_patched(
    name: &str,
    sheet: &Brep,
    tube: &Brep,
    keep: Point3,
    share: f64,
    proofs: Proofs,
) {
    let cut = under(proofs, |cx| trim(sheet, tube, &[keep], cx))
        .unwrap()
        .body;
    patched(name, sheet, &cut, share, proofs);
}

/// `cut`, which is `sheet` with one hole in it, patched as [`cut_and_patched`] says.
fn patched(name: &str, sheet: &Brep, cut: &Brep, share: f64, proofs: Proofs) {
    let outer = open_edges(sheet).len();
    let hole: Vec<_> = open_edges(cut)
        .into_iter()
        .filter(|&e| {
            // The rim's edges, none of which ends at a corner of the sheet.
            let on_border = |v| {
                let p: Point3 = cut.vertex(v).unwrap().point();
                sheet.vertices().any(|w| w.point().distance(p) < 1e-3)
            };
            !cut.edge(e)
                .unwrap()
                .geometry()
                .ends
                .iter()
                .any(|&v| on_border(v))
        })
        .collect();
    assert_eq!(open_edges(cut).len(), outer + hole.len(), "{name}");
    let p = under(proofs, |cx| {
        patch_loop(cut, &hole, Continuity::G1, &[], 0.0, cx)
    })
    .unwrap_or_else(|e| panic!("{name} {proofs:?}: {e:?}"));
    let body = &p.done.body;
    // Under Prove the check leaves a patch and the wall it is tangent to undecided at some points
    // of the rim, as it did beside the one-face fill; Sample decides them.
    let proved = under(Proofs::Prove, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert!(proved.list.is_empty(), "{name} {proofs:?}: {proved:?}");
    let findings = under(Proofs::Sample, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert!(findings.is_clean(), "{name} {proofs:?}: {findings:?}");
    assert!(p.done.report.raised.is_empty(), "{name} {proofs:?}");
    let gap = body
        .faces()
        .flat_map(|f| {
            f.uses()
                .filter_map(|u| u.bound().map(|b| b.acc.length().mm()))
                .collect::<Vec<_>>()
        })
        .fold(0.0, f64::max);
    assert!(gap <= 1e-5, "{name} {proofs:?}: a gap of {gap}");
    let whole = area(sheet);
    let off = (area(body) - whole) / (whole - area(cut));
    println!("{name} {proofs:?}: gap {gap:.1e}, area off by {off:.1e} of the hole's");
    assert!(off.abs() < share, "{name} {proofs:?}: {off}");
}

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

#[test]
fn an_elliptical_hole_through_a_gently_bent_sheet_is_patched() {
    for r in [200.0, 500.0] {
        let tube = swept(ellipse(10.0, 4.0), &Frame::WORLD, -10.0, 10.0);
        let keep = Point3::new(45.0, 45.0, -drop(r, 45.0));
        for proofs in MODES {
            cut_and_patched(&format!("bent to {r}"), &bent(r), &tube, keep, 2e-4, proofs);
        }
    }
}

/// A rounder hole in the same kind of sheet, whose rim was near enough before.
#[test]
fn a_rounder_hole_through_the_same_sheet_is_patched() {
    let tube = swept(ellipse(6.0, 5.0), &Frame::WORLD, -10.0, 10.0);
    let keep = Point3::new(45.0, 45.0, -drop(500.0, 45.0));
    for proofs in MODES {
        cut_and_patched("rounder", &bent(500.0), &tube, keep, 2e-4, proofs);
    }
}

/// On a wall of several hundred millimetres the side was off its edge by more than the whole
/// resolution, and refused under Sample too.
#[test]
fn a_round_hole_through_a_large_cone_is_patched() {
    let cone = Surface::Cone(
        Cone::new(Frame::WORLD, Length::from_mm(600.0), 0.3, Sense::Forward).unwrap(),
    );
    let bound =
        Extent2d::from_corners(Point2::new(0.05, -300.0), Point2::new(0.45, 300.0)).unwrap();
    let sheet = under(Proofs::Prove, |cx| {
        scx_make::face(&cone, &scx_make::Bound::Box(bound), cx)
    })
    .unwrap()
    .body;
    // Along y through the wall, 100 in radius.
    let on = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let ring = vec![Segment::circle(
        Point2::new(0.0, 0.0),
        100.0,
        Sense::Forward,
    )];
    let tube = swept(ring, &on, 300.0, 900.0);
    let keep = cone.point(Point2::new(0.06, -280.0));
    for proofs in MODES {
        cut_and_patched("cone", &sheet, &tube, keep, 5e-4, proofs);
    }
}

/// A circle dropped on a net: the march over it ended a rounding short and left an empty span in
/// the rim, over which the patch's equations had no answer.
#[test]
fn a_circle_dropped_on_a_net_is_patched() {
    let r = 10.0;
    let round = core::f64::consts::TAU * r;
    let wall =
        Surface::Cylinder(Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap());
    let bound = Extent2d::from_corners(
        Point2::new(0.2 * round, -8.0),
        Point2::new(0.55 * round, 9.0),
    )
    .unwrap();
    let sheet = under(Proofs::Prove, |cx| {
        scx_make::face(&wall, &scx_make::Bound::Box(bound), cx)
    })
    .unwrap()
    .body;
    let net = scx_bodyq::nurbs_twin(&sheet, &[]).unwrap().body;
    let place = Point2::new(0.375 * round, 0.3);
    let out = wall.normal(place, [Approach::Above; 2]).unwrap().as_vec();
    let along = out.cross(Vec3::Z);
    let on = Frame::new(wall.point(place) + out, out, Vec3::Z * 0.35 - along).unwrap();
    let ring = Circle::new(on, Length::from_mm(2.0), Sense::Forward).unwrap();
    let keep = wall.point(Point2::new(0.21 * round, -7.5));
    for proofs in MODES {
        let cuts = vec![Cut::whole(Curve::Circle(ring))];
        let cut = under(proofs, |cx| {
            trim_by_dropped_curves(&net, &[cuts], &[keep], cx)
        })
        .unwrap()
        .body;
        patched("dropped", &net, &cut, 5e-4, proofs);
    }
}
