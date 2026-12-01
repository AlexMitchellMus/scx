// Written for solidcorex. Apache-2.0.
//! The seam placement (research 80 SE1a, `scx_brep::seam::{Hull, place}`) against the pin's
//! `surface::step_seam::seam_into_widest_gap`, on the pin's own step_seam test faces: the
//! same edges built on both sides (scx's circles in radians, the pin's in STEP degrees).
//!
//! The pin finds each edge's extreme angles exactly and puts the seam at the gap's middle;
//! scx encloses each edge in a certified hull, widened by its reach, and puts the seam at
//! the coarsest dyadic turn inside the gap's middle third. So an input agrees when the gaps
//! are the same within scx's widening (plus rounding), scx's turn lies in the middle third
//! of the pin's gap, and the pin's angle in scx's; and where the pin keeps the seam (the
//! face covers the whole turn), scx finds no gap, or, for a face with no boundary, the
//! whole turn clear. Only the turn about the axis is compared: scx does not turn a torus's
//! tube seam (research 80 SE1a as built, Open). A mismatch is any other outcome.

use scx_brep::FaceId;
use scx_brep::seam::{Hull, SeamError, SeamRoom, place};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_num::extent1d::Extent1d as XExtent;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3 as XP, Vec3 as XV};
use solidcore::Kernel;
use solidcore::curve::curve::Curve as PCurve;
use solidcore::curve::ellipse::Ellipse as PEllipse;
use solidcore::curve::line::Line as PLine;
use solidcore::geom::axis2_placement::Axis2Placement;
use solidcore::geom::extent1d::Extent1d;
use solidcore::nurbs::b_spline_curve::{BSplineCurve, BSplineCurveForm, CanonicalData, KnotType};
use solidcore::surface::cone::Cone;
use solidcore::surface::sphere::Sphere;
use solidcore::surface::step_seam::seam_into_widest_gap as pin_seam_into_widest_gap;
use solidcore::surface::step_window::BoundaryEdge;
use solidcore::surface::surface::Surface;
use solidcore::surface::torus::{Torus, TorusOptions};
use solidcore::{Point3, Vec3};
use std::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

/// The pin's tolerance in its tests.
const TOL: f64 = 1e-6;

/// One edge, as both sides build it.
#[derive(Clone, Copy)]
enum Spec {
    /// The circle about `c` with its 0 degree point along `x` and 90 along `y`, from `lo` to
    /// `hi` degrees.
    Circle {
        c: [f64; 3],
        x: [f64; 3],
        y: [f64; 3],
        r: f64,
        lo: f64,
        hi: f64,
    },
    /// The segment from `a` to `b`.
    Line { a: [f64; 3], b: [f64; 3] },
    /// The ellipse in the frame `(c, x, y)` with semi-axes `sx`, `sy`, from `lo` to `hi`
    /// degrees.
    Ellipse {
        c: [f64; 3],
        x: [f64; 3],
        y: [f64; 3],
        sx: f64,
        sy: f64,
        lo: f64,
        hi: f64,
    },
    /// The quarter circle of radius 1 at height 0, 0..90 degrees, as a rational quadratic.
    Quarter,
}

struct Case {
    name: &'static str,
    surface: fn(&Kernel) -> Surface,
    /// The surface's frame: origin, x, y (the pin's `Axis2Placement::new` order).
    frame: [[f64; 3]; 3],
    /// The loops: each edge and whether the loop runs along it.
    loops: Vec<Vec<(Spec, bool)>>,
}

fn p(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn v(a: [f64; 3]) -> Vec3 {
    Vec3::new(a[0], a[1], a[2])
}

fn xp(a: [f64; 3]) -> XP {
    XP::new(a[0], a[1], a[2])
}

fn xv(a: [f64; 3]) -> XV {
    XV::new(a[0], a[1], a[2])
}

fn identity() -> [[f64; 3]; 3] {
    [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]
}

fn place_of(f: &[[f64; 3]; 3]) -> Axis2Placement {
    Axis2Placement::new(p(f[0]), v(f[1]), v(f[2]))
}

/// scx's frame of `(origin, x, y)`: `x` and `y` made unit, `z = x × y`.
fn xframe(f: &[[f64; 3]; 3]) -> Frame {
    let x = xv(f[1]).normalized().unwrap();
    let y = xv(f[2]).normalized().unwrap();
    Frame::from_axes(
        xp(f[0]),
        x.as_vec(),
        x.as_vec().cross(y.as_vec()).normalized().unwrap().as_vec(),
    )
    .unwrap()
}

fn pin_curve(k: &Kernel, s: Spec) -> (PCurve, f64, f64) {
    match s {
        Spec::Circle { c, x, y, r, lo, hi } => {
            let f = Axis2Placement::new(p(c), v(x), v(y));
            let e = PEllipse::create_canonical_circle(k, &f, r, None, None).unwrap();
            (PCurve::from(e), lo, hi)
        }
        Spec::Line { a, b } => (
            PCurve::from(PLine::create_line_segment(3, p(a), p(b), None).unwrap()),
            0.0,
            1.0,
        ),
        Spec::Ellipse {
            c,
            x,
            y,
            sx,
            sy,
            lo,
            hi,
        } => {
            let f = Axis2Placement::new(p(c), v(x), v(y));
            let e = PEllipse::create_canonical(k, &f, sx, sy, None, None).unwrap();
            (PCurve::from(e), lo, hi)
        }
        Spec::Quarter => {
            let points = [p([1.0, 0.0, 0.0]), p([1.0, 1.0, 0.0]), p([0.0, 1.0, 0.0])];
            let b = BSplineCurve::create_canonical(&CanonicalData {
                dim: 3,
                degree: 2,
                control_points: &points,
                form: BSplineCurveForm::Unspecified,
                knot_multiplicities: &[3, 3],
                knots: &[0.0, 1.0],
                knot_type: KnotType::Unspecified,
                weights: Some(&[1.0, FRAC_1_SQRT_2, 1.0]),
                trim: None,
            })
            .unwrap();
            (PCurve::from(b), 0.0, 1.0)
        }
    }
}

fn scx_curve(s: Spec) -> (Curve, XExtent) {
    match s {
        Spec::Circle { c, x, y, r, lo, hi } => {
            let f = xframe(&[c, x, y]);
            let circle = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
            let iv = XExtent::new(lo.to_radians(), hi.to_radians()).unwrap();
            (circle.into(), iv)
        }
        Spec::Line { a, b } => {
            let l = Line::new(xp(a), xp(b) - xp(a)).unwrap();
            (l.into(), XExtent::new(0.0, 1.0).unwrap())
        }
        Spec::Ellipse {
            c,
            x,
            y,
            sx,
            sy,
            lo,
            hi,
        } => {
            let f = xframe(&[c, x, y]);
            let e =
                Ellipse::new(f, Length::from_mm(sx), Length::from_mm(sy), Sense::Forward).unwrap();
            let iv = XExtent::new(lo.to_radians(), hi.to_radians()).unwrap();
            (e.into(), iv)
        }
        Spec::Quarter => {
            let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let n = scx_nurbs::NurbsCurve::new(
                knots,
                vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
                Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
            )
            .unwrap();
            (Curve::Nurbs(Arc::new(n)), XExtent::new(0.0, 1.0).unwrap())
        }
    }
}

fn circle(c: [f64; 3], x: [f64; 3], y: [f64; 3], r: f64, lo: f64, hi: f64) -> Spec {
    Spec::Circle { c, x, y, r, lo, hi }
}

fn line(a: [f64; 3], b: [f64; 3]) -> Spec {
    Spec::Line { a, b }
}

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];
const O: [f64; 3] = [0.0, 0.0, 0.0];

fn add(a: [f64; 3], b: [f64; 3], k: f64) -> [f64; 3] {
    [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]]
}

fn cylinder(r: f64, f: [[f64; 3]; 3]) -> impl Fn(&Kernel) -> Surface {
    move |k| Surface::from(Cone::create_canonical_cylinder(k, &place_of(&f), r).unwrap())
}

/// The pin's half cylinder of radius 2 between heights 0 and 3, over 0..180 degrees.
fn half_cylinder(f: [[f64; 3]; 3]) -> Vec<Vec<(Spec, bool)>> {
    let (o, x, y) = (f[0], f[1], f[2]);
    let z = {
        let (a, b) = (xv(x), xv(y));
        let c = a.cross(b);
        [c.x, c.y, c.z]
    };
    let top = add(o, z, 3.0);
    vec![vec![
        (circle(o, x, y, 2.0, 0.0, 90.0), true),
        (circle(o, x, y, 2.0, 90.0, 180.0), true),
        (line(add(o, x, -2.0), add(top, x, -2.0)), true),
        (circle(top, x, y, 2.0, 90.0, 180.0), false),
        (circle(top, x, y, 2.0, 0.0, 90.0), false),
        (line(add(o, x, 2.0), add(top, x, 2.0)), false),
    ]]
}

fn torus(k: &Kernel) -> Surface {
    Surface::from(
        Torus::create_canonical(
            k,
            &Axis2Placement::IDENTITY,
            3.0,
            1.0,
            TorusOptions::default(),
            None,
        )
        .unwrap(),
    )
}

fn sphere2(k: &Kernel) -> Surface {
    Surface::from(Sphere::create_canonical(k, &Axis2Placement::IDENTITY, 2.0).unwrap())
}

fn cases() -> Vec<Case> {
    let general = [[1.0, 2.0, 3.0], [0.6, 0.8, 0.0], Z];
    let h = 3.0_f64.sqrt();
    let apex = [0.0, 0.0, -h];
    let tr = 3.0 + h / 2.0;
    vec![
        Case {
            name: "cylinder_seam_into_its_widest_gap",
            surface: |k| cylinder(2.0, identity())(k),
            frame: identity(),
            loops: half_cylinder(identity()),
        },
        Case {
            name: "cylinder_seam_in_a_general_frame",
            surface: |k| cylinder(2.0, [[1.0, 2.0, 3.0], [0.6, 0.8, 0.0], Z])(k),
            frame: general,
            loops: half_cylinder(general),
        },
        Case {
            name: "cylinder_full_band_keeps_its_seam",
            surface: |k| cylinder(2.0, identity())(k),
            frame: identity(),
            loops: vec![
                vec![(circle(O, X, Y, 2.0, 0.0, 360.0), true)],
                vec![(circle([0.0, 0.0, 3.0], X, Y, 2.0, 0.0, 360.0), false)],
            ],
        },
        Case {
            name: "cylinder_oblique_ellipse_across_the_seam",
            surface: |k| cylinder(1.0, identity())(k),
            frame: identity(),
            loops: vec![vec![
                (circle([0.0, 0.0, -2.0], X, Y, 1.0, -90.0, 90.0), true),
                (line([0.0, 1.0, -2.0], [0.0, 1.0, 0.0]), true),
                (
                    Spec::Ellipse {
                        c: O,
                        x: [1.0, 0.0, 1.0],
                        y: Y,
                        sx: 2.0_f64.sqrt(),
                        sy: 1.0,
                        lo: -90.0,
                        hi: 90.0,
                    },
                    false,
                ),
                (line([0.0, -1.0, 0.0], [0.0, -1.0, -2.0]), true),
            ]],
        },
        Case {
            name: "cylinder_with_a_spline_edge",
            surface: |k| cylinder(1.0, identity())(k),
            frame: identity(),
            loops: vec![vec![
                (Spec::Quarter, true),
                (line([0.0, 1.0, 0.0], [0.0, 1.0, 1.0]), true),
                (circle(Z, X, Y, 1.0, 0.0, 90.0), false),
                (line([1.0, 0.0, 1.0], [1.0, 0.0, 0.0]), true),
            ]],
        },
        Case {
            name: "cone_seam_with_its_apex_on_the_boundary",
            surface: |k| {
                Surface::from(
                    Cone::create_canonical_with_semi_angle(
                        k,
                        &Axis2Placement::IDENTITY,
                        1.0,
                        30.0,
                        None,
                        false,
                        false,
                    )
                    .unwrap(),
                )
            },
            frame: identity(),
            loops: vec![vec![
                (line(apex, [-1.0, 0.0, 0.0]), true),
                (circle(O, X, Y, 1.0, 90.0, 180.0), false),
                (line([0.0, 1.0, 0.0], apex), true),
            ]],
        },
        Case {
            name: "sphere_lune_seam_into_its_longitude_gap",
            surface: sphere2,
            frame: identity(),
            loops: vec![vec![
                (circle(O, Y, Z, 2.0, -90.0, 0.0), true),
                (circle(O, Y, Z, 2.0, 0.0, 90.0), true),
                (circle(O, X, Z, 2.0, 0.0, 90.0), false),
                (circle(O, X, Z, 2.0, -90.0, 0.0), false),
            ]],
        },
        Case {
            name: "sphere_cap_at_the_pole",
            surface: sphere2,
            frame: identity(),
            loops: vec![vec![(circle([0.0, 0.0, h], X, Y, 1.0, 0.0, 360.0), true)]],
        },
        Case {
            name: "a_face_without_boundary_keeps_its_seam",
            surface: |k| {
                Surface::from(Sphere::create_canonical(k, &Axis2Placement::IDENTITY, 1.0).unwrap())
            },
            frame: identity(),
            loops: Vec::new(),
        },
        Case {
            name: "torus_seam_about_its_axis",
            surface: torus,
            frame: identity(),
            loops: vec![vec![
                (circle(O, X, Y, 4.0, 0.0, 180.0), true),
                (
                    circle([-3.0, 0.0, 0.0], [-1.0, 0.0, 0.0], Z, 1.0, 0.0, 360.0),
                    true,
                ),
                (circle(O, X, Y, 4.0, 0.0, 180.0), false),
                (circle([3.0, 0.0, 0.0], X, Z, 1.0, 0.0, 360.0), false),
            ]],
        },
        Case {
            name: "torus_seam_round_its_tube",
            surface: torus,
            frame: identity(),
            loops: vec![
                vec![(circle([0.0, 0.0, -0.5], X, Y, tr, 0.0, 360.0), true)],
                vec![(circle([0.0, 0.0, 0.5], X, Y, tr, 0.0, 360.0), false)],
            ],
        },
    ]
}

/// The angle `t` (turns) in the middle third of the arc from `start`, `width` long, within
/// `slack` turns.
fn in_middle_third(t: f64, start: f64, width: f64, slack: f64) -> bool {
    let off = (t - start).rem_euclid(1.0);
    off >= width / 3.0 - slack && off <= 2.0 * width / 3.0 + slack
}

/// Turns apart, through the period.
fn apart(a: f64, b: f64) -> f64 {
    let d = (a - b).rem_euclid(1.0);
    d.min(1.0 - d)
}

#[test]
fn seam_into_widest_gap() {
    let k = Kernel::default();
    let face = FaceId::from_raw(0);
    let (mut inputs, mut within) = (0, 0);
    let mut nondeterministic = 0;
    let mut bad: Vec<String> = Vec::new();
    for c in cases() {
        inputs += 1;
        let s = (c.surface)(&k);
        let built: Vec<Vec<(PCurve, f64, f64, bool)>> = c
            .loops
            .iter()
            .map(|l| {
                l.iter()
                    .map(|&(spec, fwd)| {
                        let (pc, lo, hi) = pin_curve(&k, spec);
                        (pc, lo, hi, fwd)
                    })
                    .collect()
            })
            .collect();
        let loops: Vec<Vec<BoundaryEdge<'_>>> = built
            .iter()
            .map(|l| {
                l.iter()
                    .map(|(pc, lo, hi, fwd)| BoundaryEdge {
                        curve: pc,
                        interval: Extent1d::from_min_max(*lo, *hi),
                        forward: *fwd,
                    })
                    .collect()
            })
            .collect();
        let pin = pin_seam_into_widest_gap(&k, &s, &loops, &[], None, TOL).unwrap();
        let frame = xframe(&c.frame);
        let hull_of = || {
            let mut hull = Hull::new();
            for &(spec, _) in c.loops.iter().flatten() {
                let (curve, iv) = scx_curve(spec);
                hull.add_curve(&frame, &curve, iv, TOL);
            }
            hull
        };
        let hull = hull_of();
        let room = place(&hull, face);
        if hull_of() != hull || place(&hull_of(), face) != room {
            nondeterministic += 1;
        }
        let slack = 2.0 * hull.tolerance_angle() + 1e-12;
        let ok = match (pin.u.angle, pin.u.gap, &room) {
            // The pin keeps the seam: the face covers the whole turn, or has no boundary.
            (None, None, Err(SeamError::NoGap { .. })) => !c.loops.is_empty(),
            (None, None, Ok(SeamRoom::Clear { gap })) => c.loops.is_empty() && gap.width() >= 1.0,
            (Some(angle), Some(pg), Ok(r)) => {
                let (gap, by) = match *r {
                    SeamRoom::Clear { gap } => (gap, 0.0),
                    SeamRoom::Turn { by, gap } => (gap, by),
                };
                let (ps, pw) = (pg.min() / 360.0, pg.length() / 360.0);
                apart(gap.start(), ps) <= slack
                    && (gap.width() - pw).abs() <= 2.0 * slack
                    && in_middle_third(by, ps, pw, 0.0)
                    && in_middle_third(angle / 360.0, gap.start(), gap.width(), 0.0)
            }
            _ => false,
        };
        if ok {
            within += 1;
        } else {
            bad.push(format!(
                "{}: pin {:?} gap {:?}, scx {room:?}",
                c.name, pin.u.angle, pin.u.gap
            ));
        }
    }
    println!(
        "difftest seam_into_widest_gap: {inputs} inputs, 0 exact, {within} within tolerance, 0 pin defects, {} mismatches, {nondeterministic} nondeterministic",
        bad.len()
    );
    assert_eq!(nondeterministic, 0);
    assert!(bad.is_empty(), "{bad:#?}");
}
