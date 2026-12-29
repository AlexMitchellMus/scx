// Written for solidcorex. Apache-2.0.
//! Open polynomial cubic directrices, including an inflection and a
//! tightest bend strictly between the two caps.

use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::*;

pub(super) const INFLECTION: [[f64; 3]; 4] =
    [[0.; 3], [10., 0., 0.], [10., 10., 0.], [20., 10., 0.]];

/// C(t) = (12t - 4t³, 12t², 0), speed 12(1+t²), bend radius 6(1+t²)².
const ARCH: [[f64; 3]; 4] = [[0.; 3], [4., 0., 0.], [8., 4., 0.], [8., 12., 0.]];

fn file(points: [[f64; 3]; 4], radius: f64, span: [f64; 2]) -> String {
    let mut d = Drawing::new(PLAIN);
    let list = d.list(&points);
    let path = d.add(&format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({list}),.UNSPECIFIED.,.F.,.F.,(4,4),(2.,6.),.UNSPECIFIED.)"
    ));
    let records = PLAIN.records() + &d.disc(40, path, (radius, None), span);
    part(Unit::Mm, "#40", &records)
}

fn centre(t: f64) -> Point3 {
    Point3::new(t * (12. - 4. * t * t), 12. * t * t, 0.)
}

fn tangent(t: f64) -> Vec3 {
    Vec3::new(1. - t * t, 2. * t, 0.) / (1. + t * t)
}

fn solid(text: &str) -> (Brep, f64) {
    let got = read(text);
    assert!(got.unbuilt.is_empty(), "{:?}", got.unbuilt);
    assert_eq!(got.built.len(), 1);
    let built = got.built.into_iter().next().unwrap();
    assert_eq!(built.body.faces().len(), 3);
    assert_eq!(built.findings.class, scx_check::Class::Solid);
    assert!(
        built.findings.list.is_empty() && built.findings.undecided.is_empty(),
        "{:?}",
        built.findings
    );
    let [Note::DirectrixMoved { solid: 40, by }] = built.notes[..] else {
        panic!("{:?}", built.notes)
    };
    assert!(
        by > 0. && by <= Document::default().resolution().zone().mm(),
        "{by}"
    );
    (built.body, by)
}

/// Find the normal plane through the point by bisection in the analytic
/// example. A closest circle at a cap includes the axial miss as well.
fn distance(p: Point3, [mut lo, mut hi]: [f64; 2], radius: f64) -> f64 {
    for _ in 0..55 {
        let t = (lo + hi) * 0.5;
        if (p - centre(t)).dot(tangent(t)) > 0. {
            lo = t;
        } else {
            hi = t;
        }
    }
    let offset = p - centre(lo);
    let axial = offset.dot(tangent(lo));
    let radial = (offset - tangent(lo) * axial).length() - radius;
    (axial * axial + radial * radial).sqrt()
}

fn check_arch(radius: f64, [lo, hi]: [f64; 2], backwards: bool) {
    let mut points = ARCH;
    let ends = if backwards {
        points.reverse();
        [1. - hi, 1. - lo]
    } else {
        [lo, hi]
    };
    let (body, by) = solid(&file(points, radius, ends.map(|t| 2. + 4. * t)));
    let mut caps = [false; 2];
    let mut walls = 0;
    for face in body.faces() {
        let side = if face.shell(scx_brep::FaceSide::Front).region().id() == body.outside().id() {
            1.
        } else {
            -1.
        };
        match face.surface() {
            Surface::Plane(plane) => {
                let frame = plane.frame();
                let normal = frame.z().as_vec() * side;
                for (i, (t, sign)) in [(lo, -1.), (hi, 1.)].into_iter().enumerate() {
                    let off = (centre(t) - frame.origin()).dot(normal);
                    if off.abs() < 1e-9 && normal.dot(tangent(t)) * sign > 1. - 1e-10 {
                        caps[i] = true;
                    }
                }
            }
            Surface::Nurbs(n) => {
                walls += 1;
                let point = |u, v| face.surface().point(Point2::new(u, v));
                for (v, t) in [
                    (0., if backwards { hi } else { lo }),
                    (1., if backwards { lo } else { hi }),
                ] {
                    let p = point(0., v);
                    assert!(p.midpoint(point(0.5, v)).distance(centre(t)) < 1e-9);
                    assert!((p.distance(centre(t)) - radius).abs() < 1e-9);
                }
                for k in n.knots(ParamAxis::V).windows(2).filter(|k| k[0] < k[1]) {
                    for fraction in [0.125, 0.5, 0.875] {
                        let v = k[0] + (k[1] - k[0]) * fraction;
                        for j in 0..16 {
                            let u = f64::from(j) / 16.;
                            let error = distance(point(u, v), [lo, hi], radius);
                            assert!(error <= by, "({u},{v}) off by {error}, reported {by}");
                        }
                    }
                }
            }
            _ => panic!("expected a wall and two plane caps"),
        }
    }
    assert_eq!((walls, caps), (1, [true, true]));
    let length = |t: f64| 12. * t + 4. * t * t * t;
    let along = length(hi) - length(lo);
    let m = measure(&body);
    let volume = PI * radius * radius * along;
    let area = TAU * radius * (along + radius);
    assert!(
        (m.volume - volume).abs() < 1e-7 * volume,
        "{} vs {volume}",
        m.volume
    );
    assert!((m.area - area).abs() < 1e-7 * area, "{} vs {area}", m.area);
}

#[test]
fn full_and_reversed_cubic() {
    check_arch(1., [0., 1.], false);
    check_arch(1., [0., 1.], true);
}

#[test]
fn trim_removes_the_first_pinch() {
    check_arch(6.1, [0.25, 0.75], false);
    check_arch(1., [0.25, 0.75], true);
}

#[test]
fn near_the_first_pinch() {
    check_arch(5.99, [0., 1.], false);
}

#[test]
fn first_pinch_at_an_end_or_inside() {
    // The same C on [-3/8,3/4]. The minimum at t=0 is a third
    // of the way along the parameter, between dyadic samples.
    let inside = [
        [-4.2890625, 1.6875, 0.],
        [-0.421875, -1.6875, 0.],
        [5.34375, 0., 0.],
        [7.3125, 6.75, 0.],
    ];
    for points in [ARCH, inside] {
        for radius in [6., 6.01] {
            let why = why_not(&file(points, radius, [2., 6.]));
            assert!(
                matches!(why,BuildError::Directrix{cause:DirectrixFault::Tight(bend),..} if (bend-6.).abs()<1e-5),
                "{why:?}"
            );
        }
    }
}

#[test]
fn across_an_inflection_and_out_of_plane() {
    solid(&file(INFLECTION, 2., [2., 6.]));
    let mut points = ARCH;
    points[3][2] = 3.;
    solid(&file(points, 1., [2., 6.]));
}

#[test]
fn invalid_cut_unproved_wall_and_work_limit() {
    let why = why_not(&file(ARCH, 1., [1., 4.]));
    assert!(
        matches!(
            why,
            BuildError::Directrix {
                cause: DirectrixFault::Outside,
                ..
            }
        ),
        "{why:?}"
    );
    let cusp = [[-1., 3., 0.], [1., -1., 0.], [-1., -1., 0.], [1., 3., 0.]];
    let why = why_not(&file(cusp, 0.1, [2., 6.]));
    assert!(
        matches!(
            why,
            BuildError::Directrix {
                cause: DirectrixFault::Wall,
                ..
            }
        ),
        "{why:?}"
    );
    assert_eq!(why.kind(), ErrorKind::Refused);
    let ex = exchange(&file(ARCH, 1., [2., 6.]));
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let (doc, stop) = (Document::default(), Stop::new());
    let failure = |budget| {
        let settings = Settings::new().with_budget(budget);
        let mut scratch = Scratch::default();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_step::build(&ex, &read.bodies[0], &mut cx).unwrap_err()
    };
    for budget in [60, 1000] {
        let why = failure(budget);
        assert_eq!(why.kind(), ErrorKind::Exhausted, "{why:?}");
    }
    stop.set();
    assert_eq!(failure(u64::MAX).kind(), ErrorKind::Cancelled);
}
