// Written for solidcorex. Apache-2.0.
//! `scx_surface::intersect_curve` on the analytic pairs, a line segment, circle or ellipse
//! against a plane, cylinder, cone, sphere or torus (SU6, 63 §4.2), held on every input to
//! testkit T2's exact roots (80 QK15; until then against the pin's
//! `SmApiIntersectCurveSurface`, with T2 judging only where the two disagreed).
//!
//! The answer is fingerprinted as whether there is an overlap and the points, sorted by
//! `x`. The surfaces are forward and bounded as the pin's were (the extents the comparison
//! used are kept, so the inputs mean what they did):
//! - plane: `[-10, 10]^2`, uv the plane's coordinates;
//! - cylinder and cone: a turn by heights `[0, 6]` (`[0, 2 pi r]` or `[0, 1]` by `[0, 6]`);
//! - sphere and torus: the whole surface;
//! - the line through its two points over `[0, 1]`; the circle and ellipse a whole turn.
//!
//! The truth ([`truth`]): an overlap exactly where T2
//! has the curve on the surface, every crossing within `1e-9` of a T2 root, every tangent
//! within the tolerance of the surface, and every T2 root inside the extents found. scx is
//! called with the pin's tolerance, `0.001`.

use crate::harness::{Gen, Law, SplitMix64, run_law};

/// The pin's tolerance, which scx is called with.
pub const TOL: f64 = 0.001;
/// The bounded cylinders' and cones' height, and the plane's half side.
pub const HEIGHT: f64 = 6.0;
pub const PLANE: f64 = 10.0;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Kind {
    Plane,
    Cylinder {
        r: f64,
    },
    /// Radius at `v = 0`, half-angle in radians (either sign; the top radius stays above
    /// zero).
    Cone {
        r: f64,
        a: f64,
    },
    Sphere {
        r: f64,
    },
    Torus {
        big: f64,
        small: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shape {
    /// From `p` to `q`.
    Segment { p: [f64; 3], q: [f64; 3] },
    /// Centre, `x`, `y` (orthonormal) and the semi-axes (equal for a circle).
    Conic {
        c: [f64; 3],
        x: [f64; 3],
        y: [f64; 3],
        a: f64,
        b: f64,
        circle: bool,
    },
}

/// One input: a surface in a frame (origin, z, x) and a curve.
#[derive(Clone, Debug)]
pub struct Case {
    pub kind: Kind,
    pub frame: [[f64; 3]; 3],
    pub curve: Shape,
}

/// The fingerprint: an overlap, and the points sorted by `x`.
pub type Answer = (bool, Vec<[f64; 3]>);

fn sorted(overlap: bool, mut pts: Vec<[f64; 3]>) -> Answer {
    pts.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    (overlap, pts)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn unit(rng: &mut SplitMix64) -> [f64; 3] {
    loop {
        let v = [
            rng.uniform(-1.0, 1.0),
            rng.uniform(-1.0, 1.0),
            rng.uniform(-1.0, 1.0),
        ];
        let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if l > 0.2 && l <= 1.0 {
            return v.map(|x| x / l);
        }
    }
}

fn at(o: [f64; 3], d: [f64; 3], s: f64) -> [f64; 3] {
    [o[0] + d[0] * s, o[1] + d[1] * s, o[2] + d[2] * s]
}

impl Case {
    /// The frame as the kinds take it.
    pub fn frame(&self) -> scx_num::frame::Frame {
        use scx_num::vector3d::{Point3, Vec3};
        let [o, z, x] = self.frame;
        scx_num::frame::Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
    }

    /// A point about the surface: the frame's origin, out to the kind's size.
    fn about(&self, rng: &mut SplitMix64) -> [f64; 3] {
        let reach = match self.kind {
            Kind::Plane => 8.0,
            Kind::Cylinder { r } | Kind::Sphere { r } => r * 1.3,
            Kind::Cone { r, .. } => r + 2.0,
            Kind::Torus { big, small } => big + small,
        };
        let f = self.frame();
        let up = match self.kind {
            Kind::Cylinder { .. } | Kind::Cone { .. } => rng.uniform(0.5, HEIGHT - 0.5),
            _ => 0.0,
        };
        let o = f.origin() + *f.z() * up;
        at(o.to_array(), unit(rng), rng.uniform(0.0, reach))
    }
}

impl Gen for Case {
    /// 30 surfaces of each kind, each with three segments, a circle and an ellipse about it:
    /// 750 inputs.
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut out = Vec::new();
        for i in 0..150 {
            let o = [
                rng.uniform(-10.0, 10.0),
                rng.uniform(-10.0, 10.0),
                rng.uniform(-10.0, 10.0),
            ];
            let (z, x) = (unit(rng), unit(rng));
            if cross(z, x).iter().map(|c| c * c).sum::<f64>() < 0.05 {
                continue;
            }
            let kind = match i % 5 {
                0 => Kind::Plane,
                1 => Kind::Cylinder {
                    r: rng.uniform(0.5, 10.0),
                },
                2 => {
                    let r = rng.uniform(0.5, 8.0);
                    let lim = scx_num::fmath::atan(r / HEIGHT).min(1.2);
                    let a = if rng.below(2) == 0 {
                        rng.uniform(0.1, 1.2)
                    } else {
                        -rng.uniform(0.05, 0.9 * lim)
                    };
                    Kind::Cone { r, a }
                }
                3 => Kind::Sphere {
                    r: rng.uniform(0.5, 10.0),
                },
                _ => {
                    let big = rng.uniform(2.0, 10.0);
                    Kind::Torus {
                        big,
                        small: big * rng.uniform(0.2, 0.8),
                    }
                }
            };
            let base = Case {
                kind,
                frame: [o, z, x],
                curve: Shape::Segment { p: o, q: o },
            };
            for j in 0..5 {
                let p = base.about(rng);
                let curve = if j < 3 {
                    let d = unit(rng);
                    let h = rng.uniform(5.0, 25.0);
                    Shape::Segment {
                        p: at(p, d, -h),
                        q: at(p, d, h),
                    }
                } else {
                    let x = unit(rng);
                    let n = cross(x, unit(rng));
                    let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                    if l < 0.2 {
                        continue;
                    }
                    let y = cross(n.map(|c| c / l), x);
                    let a = rng.uniform(0.5, 12.0);
                    let circle = j == 3;
                    let b = if circle {
                        a
                    } else {
                        a * rng.uniform(0.2, 0.95)
                    };
                    Shape::Conic {
                        c: p,
                        x,
                        y,
                        a,
                        b,
                        circle,
                    }
                };
                out.push(Case {
                    curve,
                    ..base.clone()
                });
            }
        }
        out
    }
}

/// scx's side.
pub mod x {
    use super::{Answer, Case, HEIGHT, Kind, PLANE, Shape, TOL, sorted};
    use core::f64::consts::{PI, TAU};
    use scx_curve::{Circle, Curve, Ellipse, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cone, CurveSurfaceHit, Cylinder, Plane, Sphere, Surface, Torus};

    /// The surface and its extent.
    pub fn surface(c: &Case) -> (Surface, Extent2d) {
        let f = c.frame();
        let (len, fw) = (Length::from_mm, Sense::Forward);
        let b = |u0, v0, u1, v1| Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
        match c.kind {
            Kind::Plane => (Plane::new(f).into(), b(-PLANE, -PLANE, PLANE, PLANE)),
            Kind::Cylinder { r } => (
                Cylinder::new(f, len(r), fw).unwrap().into(),
                b(0.0, 0.0, 2.0 * PI * r, HEIGHT),
            ),
            Kind::Cone { r, a } => (
                Cone::new(f, len(r), a, fw).unwrap().into(),
                b(0.0, 0.0, 1.0, HEIGHT),
            ),
            Kind::Sphere { r } => (
                Sphere::new(f, len(r), fw).unwrap().into(),
                b(0.0, 0.0, 1.0, 1.0),
            ),
            Kind::Torus { big, small } => (
                Torus::new(f, len(big), len(small), fw).unwrap().into(),
                b(0.0, 0.0, 1.0, 1.0),
            ),
        }
    }

    /// The curve and its extent.
    pub fn curve(c: &Case) -> (Curve, Extent1d) {
        match c.curve {
            Shape::Segment { p, q } => (
                Line::through(Point3::from(p), Point3::from(q))
                    .unwrap()
                    .into(),
                Extent1d::new(0.0, 1.0).unwrap(),
            ),
            Shape::Conic {
                c: o,
                x,
                y,
                a,
                b,
                circle,
            } => {
                let (x, y) = (Vec3::from(x), Vec3::from(y));
                let f = Frame::new(Point3::from(o), x.cross(y), x).unwrap();
                let turn = Extent1d::new(0.0, TAU).unwrap();
                let len = Length::from_mm;
                let k: Curve = if circle {
                    Circle::new(f, len(a), Sense::Forward).unwrap().into()
                } else {
                    Ellipse::new(f, len(a), len(b), Sense::Forward)
                        .unwrap()
                        .into()
                };
                (k, turn)
            }
        }
    }

    pub fn hits(c: &Case) -> Vec<CurveSurfaceHit> {
        let (s, se) = surface(c);
        let (k, ce) = curve(c);
        scx_surface::intersect_curve(
            &k,
            &ce,
            &s,
            &se,
            scx_num::units::Resolution::new(Length::from_mm(TOL)).unwrap(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    pub fn answer(c: &Case) -> Answer {
        let h = hits(c);
        let overlap = h
            .iter()
            .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }));
        let pts = h
            .iter()
            .filter_map(|h| match h {
                CurveSurfaceHit::Point { point, .. } => Some(point.to_array()),
                CurveSurfaceHit::Overlap { .. } => None,
            })
            .collect();
        sorted(overlap, pts)
    }
}

/// The truth (80 QK15), judged on every input; it was `pin_defects::curve_surface`'s
/// check, which judged only where scx and the pin disagreed, with which T2 roots count as
/// inside the extents now read from the root's point instead of the pin's uv (that missed
/// a cylinder's roots past `u = 4 pi` mapped onto `[0, 2 pi r]`, and a narrowing cone's,
/// whose frame it turned over):
/// - an overlap exactly where T2 has the curve on the surface;
/// - every crossing within `1e-9` of a T2 root inside the extents (by `1e-7`);
/// - every tangent within the tolerance of the surface;
/// - every T2 root inside the extents (by `-1e-7`) found: by a crossing within `1e-9`, or
///   by a tangent joined to it by a stretch of curve within the tolerance (roots the
///   tolerance does not tell apart).
pub fn truth(c: &Case) -> Result<(), String> {
    use core::f64::consts::{PI, TAU};
    use scx_surface::{Contact, CurveSurfaceHit};
    use scx_testkit::analytic::{self, Frame as KFrame};
    use scx_testkit::curve_surface::{self as t2, CurveKind, Meeting, SurfaceKind};

    let f = c.frame();
    let (o, fx, fy, fz) = (
        f.origin().to_array(),
        f.x().as_vec().to_array(),
        f.y().as_vec().to_array(),
        f.z().as_vec().to_array(),
    );
    let kf = |z_sign: f64| KFrame {
        origin: o,
        x: fx,
        y: fy,
        z: fz.map(|c| c * z_sign),
    };
    let ks = match c.kind {
        Kind::Plane => SurfaceKind::Plane(analytic::Plane { frame: kf(1.0) }),
        Kind::Cylinder { r } => SurfaceKind::Cylinder(analytic::Cylinder {
            frame: kf(1.0),
            radius: r,
        }),
        Kind::Cone { r, a } => SurfaceKind::Cone(analytic::Cone {
            frame: kf(a.signum()),
            radius: r,
            semi_angle: a.abs(),
        }),
        Kind::Sphere { r } => SurfaceKind::Sphere(analytic::Sphere {
            frame: kf(1.0),
            radius: r,
        }),
        Kind::Torus { big, small } => SurfaceKind::Torus(analytic::Torus {
            frame: kf(1.0),
            major: big,
            minor: small,
        }),
    };
    let kc = match c.curve {
        Shape::Segment { p, q } => CurveKind::Line(analytic::Line {
            origin: p,
            direction: [q[0] - p[0], q[1] - p[1], q[2] - p[2]],
        }),
        Shape::Conic {
            c: o,
            x,
            y,
            a,
            b,
            circle,
        } => {
            let frame = KFrame {
                origin: o,
                x,
                y,
                z: cross(x, y),
            };
            if circle {
                CurveKind::Circle(analytic::Circle { frame, radius: a })
            } else {
                CurveKind::Ellipse(analytic::Ellipse {
                    frame,
                    semi_x: a,
                    semi_y: b,
                })
            }
        }
    };
    let line = matches!(c.curve, Shape::Segment { .. });
    let (curve, _) = x::curve(c);
    let hits = x::hits(c);
    let meeting = t2::intersect(&kc, &ks).map_err(|e| format!("T2: {e}"))?;
    let roots = match meeting {
        Meeting::OnSurface => {
            return match hits[..] {
                [CurveSurfaceHit::Overlap { .. }] => Ok(()),
                _ => Err(format!("T2 has the curve on the surface; scx {hits:?}")),
            };
        }
        Meeting::Points(r) => r,
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let sub = |a: [f64; 3], b: [f64; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let len = |a: [f64; 3]| dot(a, a).sqrt();
    // Inside the surface's extent, by the root's point: the plane's square, the bounded
    // kinds' heights (and the cone's near nappe), all of a sphere or torus.
    let on_extent = |p: [f64; 3], m: f64| {
        let d = sub(p, o);
        let (u, v, h) = (dot(d, fx), dot(d, fy), dot(d, fz));
        match c.kind {
            Kind::Plane => u.abs() <= PLANE + m && v.abs() <= PLANE + m,
            Kind::Cylinder { .. } => (-m..=HEIGHT + m).contains(&h),
            Kind::Cone { r, a } => {
                (-m..=HEIGHT + m).contains(&h) && r + scx_num::fmath::tan(a) * h > 0.0
            }
            Kind::Sphere { .. } | Kind::Torus { .. } => true,
        }
    };
    let margin = 1e-7;
    let inside = |r: &t2::Hit, m: f64| {
        let t = r.t.to_f64();
        (!line || (-m..=1.0 + m).contains(&t)) && on_extent(r.point.map(|x| x.to_f64()), m)
    };
    let distance = |t: f64| t2::distance(&ks, curve.point(t).to_array()).unwrap_or(f64::INFINITY);
    let joined = |from: f64, to: f64| {
        let to = if line {
            to
        } else {
            from + (to - from + PI).rem_euclid(TAU) - PI
        };
        (0..=32).all(|i| distance(from + (to - from) * f64::from(i) / 32.0) <= TOL * 1.01 + 1e-9)
    };
    for h in &hits {
        match *h {
            CurveSurfaceHit::Overlap { .. } => {
                return Err(format!("an overlap where T2 has points: {hits:?}"));
            }
            CurveSurfaceHit::Point {
                point,
                contact: Contact::Crossing,
                ..
            } => {
                let near = roots
                    .iter()
                    .filter(|r| inside(r, margin))
                    .map(|r| len(sub(point.to_array(), r.point.map(|x| x.to_f64()))))
                    .fold(f64::INFINITY, f64::min);
                if near > 1e-9 {
                    return Err(format!("a crossing {near} from every T2 root: {point:?}"));
                }
            }
            CurveSurfaceHit::Point {
                t,
                contact: Contact::Tangent,
                ..
            } => {
                if distance(t) > TOL * 1.01 + 1e-9 {
                    return Err(format!("a tangent {} from the surface", distance(t)));
                }
            }
        }
    }
    for r in roots.iter().filter(|r| inside(r, -margin)) {
        let q = r.point.map(|x| x.to_f64());
        let tq = r.t.to_f64();
        let found = hits.iter().any(|h| match *h {
            CurveSurfaceHit::Point {
                point,
                contact: Contact::Crossing,
                ..
            } => len(sub(point.to_array(), q)) <= 1e-9,
            CurveSurfaceHit::Point {
                t,
                contact: Contact::Tangent,
                ..
            } => joined(t, tq),
            CurveSurfaceHit::Overlap { .. } => false,
        });
        if !found {
            return Err(format!("T2's root {q:?} (t {tq}) missed: {hits:?}"));
        }
    }
    Ok(())
}

fn law() -> Law<(Case,), Answer> {
    Law::new("testkit T2's exact roots", |(c,), _| truth(c))
}

#[test]
fn curve_surface_intersect() {
    // The pool keeps its seed, the test's old name.
    run_law(
        "curve_surface_intersect",
        "curve_surface_intersect",
        (0, 1),
        &law(),
        |(c,): (Case,)| x::answer(&c),
    );
}
