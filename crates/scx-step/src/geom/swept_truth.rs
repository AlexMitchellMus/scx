// Written for solidcorex. Apache-2.0.
//! Swept and offset surfaces (SP6, research 74 §63) judged against ISO 10303-42's
//! definitions, computed here from the numbers written in each snippet:
//! `S(u, v) = C + r cos u + (r . V) V (1 - cos u) + (V x r) sin u` for a revolution,
//! `G(u) + v A` for an extrusion, `S + d N` for an offset, each normal along `S_u x S_v`.
//! Every point of the standard's surface must lie on the made surface (exactly, or within
//! the deviation the recognition states) with the normal agreeing, and every point of an
//! exact NURBS form must lie on the standard's. No pin output is used.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::many_single_char_names,
    clippy::too_many_lines
)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::fmt::Write as _;

use scx_num::budget::{Budget, Stop};
use scx_num::domain::Clamp;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_p21::part42::geom;
use scx_p21::part42::read::Reader;
use scx_p21::units::Units;
use scx_p21::{Exchange, parse};
use scx_surface::{OffsetError, ProceduralError, Surface, SurfaceError};

use super::swept::{extrusion, revolution};
use super::{NotMade, Recognize, cornered};
use crate::{GeomCause, Waits};

const MM: Units = Units { len: 1.0, ang: 1.0 };
const ABOVE: [Approach; 2] = [Approach::Above; 2];
const ACC: f64 = 1e-3;

fn real(x: f64) -> String {
    format!("{x:.17E}")
}

/// A STEP data section written one entity at a time.
#[derive(Default)]
struct W {
    s: String,
    n: u64,
}

impl W {
    fn add(&mut self, body: impl AsRef<str>) -> u64 {
        self.n += 1;
        let _ = write!(self.s, "#{}={};", self.n, body.as_ref());
        self.n
    }
    fn pt(&mut self, p: Point3) -> u64 {
        self.add(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            real(p.x),
            real(p.y),
            real(p.z)
        ))
    }
    fn dir(&mut self, d: Vec3) -> u64 {
        self.add(format!(
            "DIRECTION('',({},{},{}))",
            real(d.x),
            real(d.y),
            real(d.z)
        ))
    }
    fn vector(&mut self, d: Vec3, magnitude: f64) -> u64 {
        let d = self.dir(d);
        self.add(format!("VECTOR('',#{d},{})", real(magnitude)))
    }
    fn place(&mut self, o: Point3, z: Vec3, x: Vec3) -> u64 {
        let (o, z, x) = (self.pt(o), self.dir(z), self.dir(x));
        self.add(format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }
    fn line(&mut self, o: Point3, d: Vec3, magnitude: f64) -> u64 {
        let (o, v) = (self.pt(o), self.vector(d, magnitude));
        self.add(format!("LINE('',#{o},#{v})"))
    }
    fn circle(&mut self, c: Point3, z: Vec3, x: Vec3, r: f64) -> u64 {
        let a = self.place(c, z, x);
        self.add(format!("CIRCLE('',#{a},{})", real(r)))
    }
    fn trimmed(&mut self, basis: u64, t: [f64; 2], sense: bool) -> u64 {
        let s = if sense { ".T." } else { ".F." };
        self.add(format!(
            "TRIMMED_CURVE('',#{basis},(PARAMETER_VALUE({})),(PARAMETER_VALUE({})),{s},.PARAMETER.)",
            real(t[0]),
            real(t[1])
        ))
    }
    /// A clamped B-spline of one Bezier piece over `[0, 1]` through the control points `ps`.
    fn bezier(&mut self, ps: &[Point3]) -> u64 {
        let ids: Vec<String> = ps.iter().map(|&p| format!("#{}", self.pt(p))).collect();
        let n = ps.len();
        self.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',{},({}),.UNSPECIFIED.,.F.,.F.,({n},{n}),(0.,1.),.UNSPECIFIED.)",
            n - 1,
            ids.join(",")
        ))
    }
    fn polyline(&mut self, ps: &[Point3]) -> u64 {
        let ids: Vec<String> = ps.iter().map(|&p| format!("#{}", self.pt(p))).collect();
        self.add(format!("POLYLINE('',({}))", ids.join(",")))
    }
    fn revolved(&mut self, curve: u64, ax: &Ax) -> u64 {
        let (o, d) = (self.pt(ax.c), self.dir(ax.v));
        let a = self.add(format!("AXIS1_PLACEMENT('',#{o},#{d})"));
        self.add(format!("SURFACE_OF_REVOLUTION('',#{curve},#{a})"))
    }
    fn extruded(&mut self, curve: u64, d: Vec3, magnitude: f64) -> u64 {
        let v = self.vector(d, magnitude);
        self.add(format!("SURFACE_OF_LINEAR_EXTRUSION('',#{curve},#{v})"))
    }
    fn offset(&mut self, basis: u64, d: f64) -> u64 {
        self.add(format!("OFFSET_SURFACE('',#{basis},{},.F.)", real(d)))
    }
    fn read(&self, id: u64, units: Units) -> geom::Surface {
        let t = format!(
            "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}\nENDSEC;\nEND-ISO-10303-21;\n",
            self.s
        );
        let ex: Exchange = match parse(&t) {
            Ok(p) => p.exchange,
            Err(e) => panic!("{}\n{t}", e.one_line()),
        };
        (*Reader::new(&ex, units).surface(id).unwrap()).clone()
    }
}

/// The axis of the revolutions: through `c` along `v = (1, 2, 2) / 3`, with `x` and
/// `y = v x x` square to it, so a point is written by its coordinates in that frame.
struct Ax {
    c: Point3,
    v: Vec3,
    x: Vec3,
    y: Vec3,
}

fn ax() -> Ax {
    Ax {
        c: Point3::new(1.0, -2.0, 3.0),
        v: Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0),
        x: Vec3::new(2.0, 1.0, -2.0) * (1.0 / 3.0),
        y: Vec3::new(-2.0, 2.0, -1.0) * (1.0 / 3.0),
    }
}

impl Ax {
    fn at(&self, x: f64, y: f64, z: f64) -> Point3 {
        self.c + self.x * x + self.y * y + self.v * z
    }
    fn dir(&self, x: f64, y: f64, z: f64) -> Vec3 {
        self.x * x + self.y * y + self.v * z
    }
}

/// `w` turned by `u` about the unit `v`, as ISO 10303-42 writes the turn.
fn turn(v: Vec3, w: Vec3, u: f64) -> Vec3 {
    let (s, c) = fmath::sin_cos(u);
    w * c + v * (w.dot(v) * (1.0 - c)) + v.cross(w) * s
}

/// The standard's revolution of the generator point `g` (tangent `t`) by `u`: the point and
/// `S_u x S_v`.
fn revolved(a: &Ax, g: Point3, t: Vec3, u: f64) -> (Point3, Vec3) {
    let r = g - a.c;
    let p = a.c + turn(a.v, r, u);
    (p, turn(a.v, a.v.cross(r), u).cross(turn(a.v, t, u)))
}

fn made(
    s: &geom::Surface,
    procedural: Option<&Extent3d>,
) -> Result<(Surface, Option<Length>), NotMade> {
    made_within(s, procedural, ACC)
}

/// [`made`] at the accuracy `acc`.
fn made_within(
    s: &geom::Surface,
    procedural: Option<&Extent3d>,
    acc: f64,
) -> Result<(Surface, Option<Length>), NotMade> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut rec = Recognize {
        accuracy: Accuracy::new(Length::from_mm(acc)).unwrap(),
        budget: &mut budget,
        stop: &stop,
    };
    match s {
        geom::Surface::Revolution { profile, axis } => {
            revolution(profile, axis, &mut rec, procedural)
        }
        geom::Surface::Extrusion { profile, vector } => {
            extrusion(profile, vector, &mut rec, procedural)
        }
        other => cornered(other, &mut rec, &[], procedural),
    }
}

/// `p` lies on `s` within `tol`, and where `n` points, `s`'s normal at the foot agrees.
#[track_caller]
fn on(s: &Surface, p: Point3, n: Vec3, tol: f64) {
    let f = s
        .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .into_foot();
    assert!(f.distance <= tol, "{p:?} is {} off {s:?}", f.distance);
    if n.length() > 1e-9
        && let Some(m) = s.normal(f.at, ABOVE)
    {
        assert!(
            m.as_vec().dot(n) > 0.0,
            "normal {m:?} against {n:?} at {p:?}"
        );
    }
}

/// Every standard point of the generator over `ts` turned by a set of angles lies on `s`.
#[track_caller]
fn revolution_on(s: &Surface, a: &Ax, g: impl Fn(f64) -> (Point3, Vec3), ts: &[f64], tol: f64) {
    for &t in ts {
        let (q, d) = g(t);
        for k in 0..12 {
            let (p, n) = revolved(a, q, d, f64::from(k) * PI / 6.0 + 0.1);
            on(s, p, n, tol);
        }
    }
}

fn line_g(o: Point3, d: Vec3) -> impl Fn(f64) -> (Point3, Vec3) {
    move |t| (o + d * t, d)
}

fn circle_g(c: Point3, x: Vec3, y: Vec3, r: f64) -> impl Fn(f64) -> (Point3, Vec3) {
    move |t| {
        let (s, k) = fmath::sin_cos(t);
        (c + (x * k + y * s) * r, (x * -s + y * k) * r)
    }
}

/// Runs `g` backwards: a trimmed curve against its basis.
fn back(g: impl Fn(f64) -> (Point3, Vec3)) -> impl Fn(f64) -> (Point3, Vec3) {
    move |t| {
        let (p, d) = g(t);
        (p, -d)
    }
}

fn kind(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Sphere(_) => "sphere",
        Surface::Torus(_) => "torus",
        Surface::Nurbs(_) => "nurbs",
        Surface::Procedural(_) => "procedural",
        _ => "other",
    }
}

fn box_around(p: Point3, h: f64) -> Extent3d {
    let d = Vec3::new(h, h, h);
    Extent3d::from_corners(p - d, p + d).unwrap()
}

fn refused(e: ProceduralError) -> NotMade {
    NotMade::Bad(GeomCause::Surface(SurfaceError::Procedural(e)))
}

/// A line along the axis sweeps the cylinder of its distance, its normal outward or inward
/// as the line runs with the axis or against it.
#[test]
fn a_line_along_the_axis_revolves_to_its_cylinder() {
    let a = ax();
    for sign in [1.0, -1.0] {
        let mut w = W::default();
        let (o, d) = (a.at(5.0, 0.0, 1.0), a.v * (2.0 * sign));
        let l = w.line(o, d, 2.0);
        let id = w.revolved(l, &a);
        let (s, dev) = made(&w.read(id, MM), None).unwrap();
        assert_eq!(dev, Some(Length::ZERO));
        let Surface::Cylinder(c) = &s else {
            panic!("{s:?}")
        };
        assert!((c.radius().mm() - 5.0).abs() < 1e-12);
        revolution_on(&s, &a, line_g(o, d), &[-3.0, 0.0, 2.5], 1e-12);
    }
}

/// A line square to the axis turns in a plane, whose normal is the standard's on the piece
/// the file trims: the same line trimmed to either side of the axis, or run backwards,
/// gives the opposite normal.
#[test]
fn a_line_square_to_the_axis_revolves_to_its_plane_facing_as_trimmed() {
    let a = ax();
    for (range, sense) in [
        ([1.0, 3.0], true),
        ([1.0, 3.0], false),
        ([-3.0, -1.0], true),
    ] {
        let mut w = W::default();
        let (o, d) = (a.at(0.0, 0.0, 4.0), a.x);
        let l = w.line(o, d, 1.0);
        let t = w.trimmed(l, range, sense);
        let id = w.revolved(t, &a);
        let (s, dev) = made(&w.read(id, MM), None).unwrap();
        assert_eq!((kind(&s), dev), ("plane", Some(Length::ZERO)));
        let ts = [range[0], 0.5 * (range[0] + range[1]), range[1]];
        if sense {
            revolution_on(&s, &a, line_g(o, d), &ts, 1e-12);
        } else {
            revolution_on(&s, &a, back(line_g(o, d)), &ts, 1e-12);
        }
    }
}

/// A line that meets the axis sweeps the cone with its apex there; one that passes within
/// `e` of the axis sweeps a hyperboloid within `e` of that cone, recognised with deviation
/// `e` up to the allowance and procedural past it.
#[test]
fn an_oblique_line_revolves_to_a_cone_or_a_hyperboloid() {
    let a = ax();
    let d = a.dir(1.0, 0.0, 1.0) * 0.5_f64.sqrt();
    for (e, want) in [(0.0, Some(0.0)), (1e-4, Some(1e-4)), (0.5, None)] {
        let mut w = W::default();
        let o = a.at(0.0, e, 2.0);
        let l = w.line(o, d, 1.0);
        let t = w.trimmed(l, [1.0, 6.0], true);
        let id = w.revolved(t, &a);
        let read = w.read(id, MM);
        let ts = [1.0, 3.0, 6.0];
        if let Some(dev) = want {
            let (s, got) = made(&read, None).unwrap();
            assert_eq!(kind(&s), "cone");
            assert!((got.unwrap().mm() - dev).abs() <= 1e-15, "{got:?}");
            let Surface::Cone(c) = &s else { unreachable!() };
            assert!((c.half_angle().abs() - PI / 4.0).abs() < 1e-12);
            revolution_on(&s, &a, line_g(o, d), &ts, dev * (1.0 + 1e-9) + 1e-12);
        } else {
            assert_eq!(made(&read, None), Err(NotMade::Waits(Waits::Revolution)));
            let bx = box_around(a.at(0.0, 0.0, 6.0), 8.0);
            let (s, dev) = made(&read, Some(&bx)).unwrap();
            assert_eq!((kind(&s), dev), ("procedural", None));
            revolution_on(&s, &a, line_g(o, d), &ts, 1e-9);
            // Every point of it is on the hyperboloid: at its height, the line's radius.
            let dom = s.domain();
            let (us, vs) = (dom.u.working(Clamp::Sample), dom.v.working(Clamp::Sample));
            for i in 0..=8 {
                for j in 0..=8 {
                    let uv = Point2::new(
                        us.min() + (us.max() - us.min()) * f64::from(i) / 8.0,
                        vs.min() + (vs.max() - vs.min()) * f64::from(j) / 8.0,
                    );
                    let p = s.point(uv);
                    let z = (p - a.c).dot(a.v);
                    let q = o + d * ((z - (o - a.c).dot(a.v)) / d.dot(a.v));
                    let radius = |p: Point3| {
                        let w = p - a.c;
                        (w - a.v * w.dot(a.v)).length()
                    };
                    assert!((radius(p) - radius(q)).abs() < 1e-9, "{uv:?}");
                }
            }
        }
    }
}

/// A circle centred on the axis sweeps its sphere, facing as the trimmed half runs; one
/// centred within the allowance of the axis is that sphere within its distance.
#[test]
fn a_circle_about_a_point_of_the_axis_revolves_to_its_sphere() {
    let a = ax();
    for (off, sense) in [(0.0, true), (0.0, false), (5e-4, true)] {
        let mut w = W::default();
        let c = a.at(off, 0.0, 1.0);
        // In the plane of the axis and x: angle 0 on the axis, pi / 2 on the +x side.
        let k = w.circle(c, a.y, a.v, 3.0);
        // Read backwards, `[pi, 0]` is the same half run from `pi` down to 0.
        let t = w.trimmed(k, if sense { [0.0, PI] } else { [PI, 0.0] }, sense);
        let id = w.revolved(t, &a);
        let (s, dev) = made(&w.read(id, MM), None).unwrap();
        assert_eq!(kind(&s), "sphere");
        assert!((dev.unwrap().mm() - off).abs() < 1e-15);
        let g = circle_g(c, a.v, a.x, 3.0);
        let ts = [0.3, FRAC_PI_2, 2.8];
        if sense {
            revolution_on(&s, &a, g, &ts, off * (1.0 + 1e-9) + 1e-12);
        } else {
            revolution_on(&s, &a, back(g), &ts, off * (1.0 + 1e-9) + 1e-12);
        }
    }
}

/// A circle in a plane through the axis sweeps its torus; one turned out of that plane by
/// `gamma` is that torus within `2 r sin(gamma / 2)` while that is within the allowance, and
/// past it the procedural revolution of its whole turn, for a caller that can place it.
#[test]
fn a_circle_in_a_plane_of_the_axis_revolves_to_its_torus() {
    let a = ax();
    for gamma in [0.0, 2e-4, 1e-2] {
        let mut w = W::default();
        let c = a.at(10.0, 0.0, 0.0);
        let (sg, cg) = fmath::sin_cos(gamma);
        let n = a.y * cg + a.v * sg;
        let k = w.circle(c, n, a.x, 2.0);
        let id = w.revolved(k, &a);
        let read = w.read(id, MM);
        let chord = 2.0 * 2.0 * fmath::sin(gamma / 2.0);
        if chord > ACC {
            assert_eq!(made(&read, None), Err(NotMade::Waits(Waits::Revolution)));
            let (s, dev) = made(&read, Some(&box_around(a.c, 20.0))).unwrap();
            assert_eq!((kind(&s), dev), ("procedural", None));
            let g = circle_g(c, a.x, n.cross(a.x), 2.0);
            revolution_on(&s, &a, g, &[0.0, 1.0, 2.0, 4.0, 5.5], 1e-9);
            continue;
        }
        let (s, dev) = made(&read, None).unwrap();
        let Surface::Torus(t) = &s else {
            panic!("{s:?}")
        };
        assert!((t.major().mm() - 10.0).abs() < 1e-12 && (t.minor().mm() - 2.0).abs() < 1e-12);
        assert!((dev.unwrap().mm() - chord).abs() <= 1e-15);
        let g = circle_g(c, a.x, n.cross(a.x), 2.0);
        revolution_on(
            &s,
            &a,
            g,
            &[0.0, 1.0, 2.0, 4.0, 5.5],
            chord * (1.0 + 1e-9) + 1e-12,
        );
    }
}

/// An ellipse in a plane of the axis sweeps no quadric: its whole turn is the procedural
/// revolution of the standard's surface, for a caller that can place it (one giving a box),
/// point for point both ways.
#[test]
fn an_ellipse_revolves_to_the_procedural_surface_of_the_standard() {
    let a = ax();
    let mut w = W::default();
    let c = a.at(10.0, 0.0, 1.0);
    let place = w.place(c, a.y, a.x);
    let e = w.add(format!("ELLIPSE('',#{place},3.,1.5)"));
    let id = w.revolved(e, &a);
    let read = w.read(id, MM);
    assert_eq!(made(&read, None), Err(NotMade::Waits(Waits::Revolution)));
    let (s, dev) = made(&read, Some(&box_around(a.c, 20.0))).unwrap();
    assert_eq!((kind(&s), dev), ("procedural", None));
    // The ellipse's y axis is n x x = y x x = -v.
    let g = move |t: f64| {
        let (sn, cs) = fmath::sin_cos(t);
        (
            c + a.x * (3.0 * cs) - a.v * (1.5 * sn),
            a.x * (-3.0 * sn) - a.v * (1.5 * cs),
        )
    };
    let a2 = ax();
    revolution_on(&s, &a2, g, &[0.0, 1.0, 2.0, 3.5, 5.0], 1e-9);
    let dom = s.domain();
    let (us, vs) = (dom.u.working(Clamp::Sample), dom.v.working(Clamp::Sample));
    for i in 0..=8 {
        for j in 0..=8 {
            let uv = Point2::new(
                us.min() + (us.max() - us.min()) * f64::from(i) / 8.0,
                vs.min() + (vs.max() - vs.min()) * f64::from(j) / 8.0,
            );
            let p = s.point(uv);
            // Turned back into the ellipse's half-plane, it satisfies the ellipse.
            let w = p - a2.c;
            let z = w.dot(a2.v);
            let q = a2.c + a2.x * (w - a2.v * z).length() + a2.v * z - c;
            let (x, y) = (q.dot(a2.x) / 3.0, q.dot(a2.v) / 1.5);
            assert!((x * x + y * y - 1.0).abs() < 1e-9, "{uv:?}");
        }
    }
}

/// A generator the turn cannot make a surface of is refused with the procedural kind's
/// cause: a line on the axis, a circle in a plane square to it.
#[test]
fn a_line_on_the_axis_or_a_circle_square_to_it_is_refused() {
    let a = ax();
    let mut w = W::default();
    let l = w.line(a.at(0.0, 0.0, 2.0), a.v, 1.0);
    let id = w.revolved(l, &a);
    assert_eq!(
        made(&w.read(id, MM), None),
        Err(refused(ProceduralError::OnAxis))
    );
    let mut w = W::default();
    let k = w.circle(a.at(5.0, 0.0, 0.0), a.v, a.x, 2.0);
    let id = w.revolved(k, &a);
    assert_eq!(
        made(&w.read(id, MM), None),
        Err(refused(ProceduralError::Flat))
    );
}

/// An extruded line is the plane of its line and vector, facing `G' x A`; an extruded
/// circle square to the vector its cylinder; an ellipse whose section square to the vector
/// is a circle that cylinder too.
#[test]
fn an_extruded_line_or_circle_is_its_plane_or_cylinder() {
    let along = |g: &dyn Fn(f64) -> (Point3, Vec3), av: Vec3, s: &Surface, tol: f64| {
        for t in [0.0, 0.7, 2.0, 4.0] {
            let (q, d) = g(t);
            for v in [-2.0, 0.0, 1.5] {
                on(s, q + av * v, d.cross(av), tol);
            }
        }
    };
    // A line along x, the vector 2 (0, 1, 1) / |(0, 1, 1)|.
    let mut w = W::default();
    let o = Point3::new(1.0, 2.0, 3.0);
    let l = w.line(o, Vec3::X, 1.0);
    let av = Vec3::new(0.0, 1.0, 1.0) * (2.0 / 2.0_f64.sqrt());
    let id = w.extruded(l, Vec3::new(0.0, 1.0, 1.0), 2.0);
    let (s, dev) = made(&w.read(id, MM), None).unwrap();
    assert_eq!((kind(&s), dev), ("plane", Some(Length::ZERO)));
    along(&line_g(o, Vec3::X), av, &s, 1e-12);
    // A circle about +z or -z extruded along +z: outward or inward.
    for z in [1.0, -1.0] {
        let mut w = W::default();
        let c = Point3::new(-1.0, 0.5, 2.0);
        let k = w.circle(c, Vec3::Z * z, Vec3::X, 4.0);
        let id = w.extruded(k, Vec3::Z, 3.0);
        let (s, dev) = made(&w.read(id, MM), None).unwrap();
        let Surface::Cylinder(cy) = &s else {
            panic!("{s:?}")
        };
        assert_eq!(dev, Some(Length::ZERO));
        assert!((cy.radius().mm() - 4.0).abs() < 1e-12);
        let g = circle_g(c, Vec3::X, Vec3::Z.cross(Vec3::X) * z, 4.0);
        along(&g, Vec3::Z * 3.0, &s, 1e-12);
    }
    // The ellipse of semi-axes 4 / cos 0.3 along x and 4 along y, extruded along
    // (sin 0.3, 0, cos 0.3): its section is the circle of radius 4.
    let mut w = W::default();
    let (sn, cs) = fmath::sin_cos(0.3);
    let c = Point3::new(0.0, 0.0, 0.0);
    let place = w.place(c, Vec3::Z, Vec3::X);
    let e = w.add(format!("ELLIPSE('',#{place},{},4.)", real(4.0 / cs)));
    let dir = Vec3::new(sn, 0.0, cs);
    let id = w.extruded(e, dir, 1.0);
    let (s, dev) = made(&w.read(id, MM), None).unwrap();
    let Surface::Cylinder(cy) = &s else {
        panic!("{s:?}")
    };
    assert!((cy.radius().mm() - 4.0).abs() < 1e-12);
    assert!(dev.unwrap().mm() < 1e-12);
    let g = move |t: f64| {
        let (s, k) = fmath::sin_cos(t);
        (
            c + Vec3::X * (4.0 / cs * k) + Vec3::Y * (4.0 * s),
            Vec3::X * (-4.0 / cs * s) + Vec3::Y * (4.0 * k),
        )
    };
    along(&g, dir, &s, 1e-11);
}

/// A circle extruded askew is the exact extrusion of the standard over the box's piece of
/// `v`: `S(u, v)` is the circle's point plus `v` times the vector in millimetres (an inch
/// file's magnitude scaled), and every point of it projects along the vector onto the circle.
#[test]
fn a_circle_extruded_askew_is_the_exact_extrusion_of_the_standard() {
    let inch = Units {
        len: 25.4,
        ang: 1.0,
    };
    let mut w = W::default();
    let c = Point3::new(0.0, 0.0, 0.0);
    let k = w.circle(c, Vec3::Z, Vec3::X, 1.0);
    let id = w.extruded(k, Vec3::new(1.0, 0.0, 1.0), 2.0);
    let read = w.read(id, inch);
    assert_eq!(made(&read, None), Err(NotMade::Waits(Waits::Extrusion)));
    let (s, dev) = made(&read, Some(&box_around(c, 200.0))).unwrap();
    assert_eq!((kind(&s), dev), ("nurbs", None));
    let av = Vec3::new(1.0, 0.0, 1.0) * (2.0 * 25.4 / 2.0_f64.sqrt());
    let r = 25.4;
    let o = s.point(Point2::new(0.0, 0.0));
    let one = s.point(Point2::new(0.0, 1.0));
    assert!((one - o - av).length() < 1e-9, "{:?}", one - o);
    for t in [0.0, 1.0, 2.5, 4.0] {
        let (sn, cs) = fmath::sin_cos(t);
        let q = c + (Vec3::X * cs + Vec3::Y * sn) * r;
        let d = (Vec3::X * -sn + Vec3::Y * cs) * r;
        for v in [-1.0, 0.0, 1.5] {
            on(&s, q + av * v, d.cross(av), 1e-9);
        }
    }
    let dom = s.domain();
    let (us, vs) = (dom.u.working(Clamp::Sample), dom.v.working(Clamp::Sample));
    for i in 0..=8 {
        for j in 0..=8 {
            let p = s.point(Point2::new(
                us.min() + (us.max() - us.min()) * f64::from(i) / 8.0,
                vs.min() + (vs.max() - vs.min()) * f64::from(j) / 8.0,
            ));
            let back = p - av * ((p - c).dot(Vec3::Z) / av.dot(Vec3::Z));
            assert!(((back - c).length() - r).abs() < 1e-9);
        }
    }
}

/// An `OFFSET_SURFACE` of a revolution that is a quadric is that quadric's closed-form
/// offset: the standard's `S + d N` lies on it. A basis recognised only within a deviation
/// still waits.
#[test]
fn an_offset_of_a_revolved_quadric_is_its_closed_form() {
    let a = ax();
    let mut w = W::default();
    let c = a.at(10.0, 0.0, 0.0);
    let k = w.circle(c, a.y, a.x, 2.0);
    let rev = w.revolved(k, &a);
    let id = w.offset(rev, 0.5);
    let (s, _) = made(&w.read(id, MM), None).unwrap();
    assert_eq!(kind(&s), "torus");
    let g = circle_g(c, a.x, a.y.cross(a.x), 2.0);
    for t in [0.0, 1.0, 2.0, 4.0] {
        let (q, d) = g(t);
        for i in 0..12 {
            let (p, n) = revolved(&a, q, d, f64::from(i) * PI / 6.0);
            let unit = n * (1.0 / n.length());
            on(&s, p + unit * 0.5, n, 1e-12);
        }
    }
    // The skew line within the allowance: a cone within 1e-4, so its offset waits.
    let mut w = W::default();
    let l = w.line(a.at(0.0, 1e-4, 2.0), a.dir(1.0, 0.0, 1.0), 1.0);
    let rev = w.revolved(l, &a);
    let id = w.offset(rev, 0.5);
    assert_eq!(
        made(&w.read(id, MM), None),
        Err(NotMade::Waits(Waits::OffsetSurface))
    );
}

/// The quadratic Bezier through `p` with its derivative, the generator of the spline tests.
fn bezier_g(p: [Point3; 3]) -> impl Fn(f64) -> (Point3, Vec3) {
    move |t| {
        let (a, b, c) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t);
        let at = Point3::new(
            a * p[0].x + b * p[1].x + c * p[2].x,
            a * p[0].y + b * p[1].y + c * p[2].y,
            a * p[0].z + b * p[1].z + c * p[2].z,
        );
        let d = (p[1] - p[0]) * (2.0 * (1.0 - t)) + (p[2] - p[1]) * (2.0 * t);
        (at, d)
    }
}

/// Every point of `s` over its domain lies within `tol` of the standard's surface, judged by
/// `off` (the distance of a point from it).
#[track_caller]
fn all_on(s: &Surface, off: impl Fn(Point3) -> f64, tol: f64) {
    let dom = s.domain();
    let (us, vs) = (dom.u.working(Clamp::Sample), dom.v.working(Clamp::Sample));
    for i in 0..=8 {
        for j in 0..=8 {
            let uv = Point2::new(
                us.min() + (us.max() - us.min()) * f64::from(i) / 8.0,
                vs.min() + (vs.max() - vs.min()) * f64::from(j) / 8.0,
            );
            let p = s.point(uv);
            assert!(off(p) <= tol, "{uv:?}: {p:?} is {} off", off(p));
        }
    }
}

/// The pin's `swept_and_offset_surfaces_are_the_files_own`, its B-spline revolution: a B-spline
/// profile revolved is the procedural revolution of its whole turn (the pin's placed revolution
/// of the whole spline), for a caller that can place it: the standard's points lie on it with STEP's normal, and its own
/// points turned back into the profile's half-plane lie on the profile. A trimmed profile run
/// against its basis turns the normal.
#[test]
fn a_spline_profile_revolves_to_its_exact_surface() {
    let a = ax();
    let p = [
        a.at(4.0, 0.0, 0.0),
        a.at(6.0, 0.0, 2.0),
        a.at(5.0, 0.0, 5.0),
    ];
    for sense in [true, false] {
        let mut w = W::default();
        let k = w.bezier(&p);
        let k = if sense {
            k
        } else {
            w.trimmed(k, [0.0, 1.0], false)
        };
        let id = w.revolved(k, &a);
        let read = w.read(id, MM);
        assert_eq!(made(&read, None), Err(NotMade::Waits(Waits::Revolution)));
        let (s, dev) = made(&read, Some(&box_around(a.c, 20.0))).unwrap();
        assert_eq!((kind(&s), dev), ("procedural", None));
        let ts = [0.0, 0.2, 0.5, 0.9, 1.0];
        if sense {
            revolution_on(&s, &a, bezier_g(p), &ts, 1e-9);
        } else {
            revolution_on(&s, &a, back(bezier_g(p)), &ts, 1e-9);
        }
        // In the profile's half-plane, `(radius, height)` is the planar Bezier's point: the
        // nearest of a fine run of its points within rounding.
        let g = bezier_g(p);
        let plane = |q: Point3| {
            let w = q - a.c;
            let z = w.dot(a.v);
            ((w - a.v * z).length(), z)
        };
        let off = |q: Point3| {
            let (r, z) = plane(q);
            (0..=4000)
                .map(|i| {
                    let (rg, zg) = plane(g(f64::from(i) / 4000.0).0);
                    fmath::hypot(r - rg, z - zg)
                })
                .fold(f64::INFINITY, f64::min)
        };
        all_on(&s, off, 2e-3);
    }
}

/// The pin's B-spline extrusion: the whole profile along `u`, degree 1 along the vector over
/// the piece of `v` the face's box needs (the pin's `extruded`); with no box it waits. Every
/// point of the standard's surface in the box lies on it with STEP's normal `G' x A`, and
/// every point of it slides along the vector onto the profile.
#[test]
fn a_spline_profile_extrudes_to_its_exact_surface_over_the_box() {
    let p = [
        Point3::new(4.0, 0.0, 0.0),
        Point3::new(6.0, 1.0, 0.0),
        Point3::new(5.0, 3.0, 0.0),
    ];
    let dir = Vec3::new(0.2, 0.0, 1.0);
    let mut w = W::default();
    let k = w.bezier(&p);
    let id = w.extruded(k, dir, 3.0);
    let read = w.read(id, MM);
    assert_eq!(made(&read, None), Err(NotMade::Waits(Waits::Extrusion)));
    let bx =
        Extent3d::from_corners(Point3::new(3.0, -1.0, -2.0), Point3::new(8.0, 4.0, 7.0)).unwrap();
    let (s, dev) = made(&read, Some(&bx)).unwrap();
    assert_eq!((kind(&s), dev), ("nurbs", None));
    let av = dir * (3.0 / dir.length());
    let g = bezier_g(p);
    for t in [0.0, 0.3, 0.7, 1.0] {
        let (q, d) = g(t);
        // Heights -2 to 7 along z: v from -2/av.z to 7/av.z holds them all.
        for v in [-0.6, 0.0, 1.0, 2.2] {
            on(&s, q + av * v, d.cross(av), 1e-9);
        }
    }
    // The surface reaches the box along the vector and no further than the profile's hull
    // allows: its v ends are the box's z ends less the profile's (all at z = 0).
    let vs = s.domain().v.working(Clamp::Sample);
    assert!(vs.min() * av.z <= -2.0 + 1e-12 && vs.max() * av.z >= 7.0 - 1e-12);
    let off = |q: Point3| {
        let back = q - av * (q.z / av.z);
        (0..=4000)
            .map(|i| (g(f64::from(i) / 4000.0).0 - back).length())
            .fold(f64::INFINITY, f64::min)
    };
    all_on(&s, off, 2e-3);
}

/// A polyline extruded is the strip of planes through its segments, exactly (the pin's
/// `polyline_spline`, segment `i` over `[i, i + 1]`).
#[test]
fn a_polyline_profile_extrudes_to_its_exact_strip() {
    let ps = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(10.0, 5.0, 0.0),
    ];
    let mut w = W::default();
    let k = w.polyline(&ps);
    let id = w.extruded(k, Vec3::Z, 1.0);
    let bx =
        Extent3d::from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 5.0, 4.0)).unwrap();
    let (s, dev) = made(&w.read(id, MM), Some(&bx)).unwrap();
    assert_eq!((kind(&s), dev), ("nurbs", None));
    // Normals G' x Z: -y on the first leg, +x on the second.
    on(
        &s,
        Point3::new(4.0, 0.0, 2.0),
        Vec3::new(0.0, -1.0, 0.0),
        1e-12,
    );
    on(
        &s,
        Point3::new(10.0, 3.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        1e-12,
    );
    all_on(
        &s,
        |q| {
            if q.x < 10.0 - 1e-12 {
                q.y.abs()
            } else {
                (q.x - 10.0).abs()
            }
        },
        1e-12,
    );
}

/// The pin's askew ellipse extrusion (9 by 4, along `(0.5, 0.25, 1)`): no cylinder, so the
/// exact rational extrusion over the box.
#[test]
fn an_ellipse_extruded_askew_is_its_exact_extrusion() {
    let mut w = W::default();
    let place = w.place(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X);
    let e = w.add(format!("ELLIPSE('',#{place},9.,4.)"));
    let dir = Vec3::new(0.5, 0.25, 1.0);
    let id = w.extruded(e, dir, 2.0);
    let read = w.read(id, MM);
    assert_eq!(made(&read, None), Err(NotMade::Waits(Waits::Extrusion)));
    let (s, dev) = made(&read, Some(&box_around(Point3::new(0.0, 0.0, 5.0), 15.0))).unwrap();
    assert_eq!((kind(&s), dev), ("nurbs", None));
    let av = dir * (2.0 / dir.length());
    for t in [0.0, 1.0, 2.5, 4.0] {
        let (sn, cs) = fmath::sin_cos(t);
        let q = Point3::new(9.0 * cs, 4.0 * sn, 0.0);
        let d = Vec3::new(-9.0 * sn, 4.0 * cs, 0.0);
        for v in [0.0, 1.0, 3.0] {
            on(&s, q + av * v, d.cross(av), 1e-9);
        }
    }
    all_on(
        &s,
        |q| {
            let b = q - av * (q.z / av.z);
            let (x, y) = (b.x / 9.0, b.y / 4.0);
            (x * x + y * y - 1.0).abs()
        },
        1e-9,
    );
}

/// The pin's `offset_of_a_spline_is_its_certified_offset`, its sweep: an `OFFSET_SURFACE` of
/// the ellipse (9 by 4) extruded along z is the certified offset of the extrusion's exact net
/// over the box the face needs, grown by the distance (io5 slice 2, the pin's `swept::offset`
/// of the spline `map_surface_in` reads the sweep as). Out along STEP's normal `G' x A` by
/// the pin's 2.5, and in by 1.5, every point `S + d N` of the standard over the pin's
/// parameters lies on it within the file's accuracy (the pin's `1e-6`), with that normal;
/// with no box it waits for one, as the extrusion does.
///
/// The pin's other distance, 2.5 in, passes the centre of curvature at the ends of the major
/// axis (radius `4^2 / 9 = 16 / 9`, inside the pin's parameters at `u = 0`), so the offset
/// folds there: it is refused as self-intersecting, where the pin builds it
/// (`bug:step-offset-past-curvature`).
#[test]
fn an_offset_of_an_extruded_ellipse_is_its_certified_offset() {
    const TOL: f64 = 1e-6;
    let file = |d: f64| {
        let mut w = W::default();
        let place = w.place(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X);
        let e = w.add(format!("ELLIPSE('',#{place},9.,4.)"));
        let ex = w.extruded(e, Vec3::Z, 1.0);
        let id = w.offset(ex, d);
        w.read(id, MM)
    };
    let bx = box_around(Point3::new(0.0, 0.0, 2.0), 13.0);
    assert!(matches!(
        made_within(&file(-2.5), Some(&bx), TOL),
        Err(NotMade::Bad(GeomCause::Offset(OffsetError::Definition(
            ProceduralError::SelfIntersecting { .. }
        ))))
    ));
    for d in [2.5, -1.5] {
        let read = file(d);
        assert_eq!(
            made_within(&read, None, TOL),
            Err(NotMade::Waits(Waits::Extrusion))
        );
        let pts: Vec<(Point3, Vec3)> = (0..=8)
            .flat_map(|i| (0..=8).map(move |j| (f64::from(i), f64::from(j))))
            .map(|(i, j)| {
                let (u, v) = (-1.0 + 3.0 * i / 8.0, 4.0 * j / 8.0);
                let (sn, cs) = fmath::sin_cos(u);
                let n = Vec3::new(-9.0 * sn, 4.0 * cs, 0.0).cross(Vec3::Z);
                let q = Point3::new(9.0 * cs, 4.0 * sn, v);
                (q + n * (d / n.length()), n)
            })
            .collect();
        let bx = Extent3d::hull(pts.iter().map(|&(p, _)| p)).unwrap();
        let (s, dev) = made_within(&read, Some(&bx), TOL).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        assert_eq!(kind(&s), "nurbs", "{d}");
        assert!(dev.is_some_and(|b| b.mm() <= TOL), "{d}: {dev:?}");
        for &(p, n) in &pts {
            on(&s, p, n, TOL);
        }
    }
}

/// An `OFFSET_SURFACE` of a B-spline profile revolved (the pin's `swept::offset` of the
/// revolution `map_surface_in` reads) is the revolution of its offset meridian, whole round
/// its axis, for a caller with a box: either way along STEP's normal, every point
/// `S + d N` of the standard lies on it within the accuracy, with that normal. With no box
/// it waits, as the revolution does; a basis recognised within a deviation still waits
/// ([`an_offset_of_a_revolved_quadric_is_its_closed_form`]).
#[test]
fn an_offset_of_a_revolved_spline_is_the_revolution_of_its_offset_meridian() {
    let a = ax();
    let p = [
        a.at(4.0, 0.0, 0.0),
        a.at(6.0, 0.0, 2.0),
        a.at(5.0, 0.0, 5.0),
    ];
    let g = bezier_g(p);
    for d in [0.5, -0.5] {
        let mut w = W::default();
        let k = w.bezier(&p);
        let rev = w.revolved(k, &a);
        let id = w.offset(rev, d);
        let read = w.read(id, MM);
        assert_eq!(made(&read, None), Err(NotMade::Waits(Waits::Revolution)));
        let (s, dev) =
            made(&read, Some(&box_around(a.c, 20.0))).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        assert_eq!(kind(&s), "procedural", "{d}");
        assert!(dev.is_some_and(|b| b.mm() <= ACC), "{d}: {dev:?}");
        for t in [0.0, 0.2, 0.5, 0.9, 1.0] {
            let (q, tq) = g(t);
            for k in 0..12 {
                let (at, n) = revolved(&a, q, tq, f64::from(k) * PI / 6.0 + 0.1);
                on(&s, at + n * (d / n.length()), n, ACC);
            }
        }
    }
}
