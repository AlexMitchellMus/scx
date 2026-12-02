// Written for solidcorex. Apache-2.0.
//! `scx_surface::pcurve_of` of an oblique cylinder section (an ellipse on a cylinder),
//! whose exact uv curve is an `AngleWave2` in the ellipse's angle (63 §4.14), held on every
//! input to the section's exact uv (80 QK15; until then against the pin's
//! `SmApiDropCurveToSrf`, with the exact uv judging only where the two disagreed).
//!
//! The fingerprint is the pcurve at the angles `t_k`, evenly over the arc. The truth
//! ([`truth`]) at each station is the ellipse's point
//! mapped onto the cylinder: `v` its height above the base and `u` testkit T4's arcs
//! parameter of its azimuth (double-double), each within `1e-9` of size; a pcurve that is
//! not an `AngleWave2` fails.
//!
//! The arcs keep off the cylinder's seam and inside its heights `[0, 6]`, as the pin's
//! construction needed; the pool is unchanged.

use crate::harness::{Gen, Law, SplitMix64, run_law};

/// The cylinders' height.
pub const HEIGHT: f64 = 6.0;
/// The stations along each arc.
pub const STATIONS: usize = 16;

/// One input: a cylinder (frame origin, z, x and radius) and an arc of a plane section.
#[derive(Clone, Debug)]
pub struct Case {
    pub frame: [[f64; 3]; 3],
    pub r: f64,
    /// The ellipse's centre, `x` and `y` (orthonormal), semi-axes and angles.
    pub c: [f64; 3],
    pub x: [f64; 3],
    pub y: [f64; 3],
    pub a: f64,
    pub b: f64,
    pub t: [f64; 2],
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn comb(p: [f64; 3], s: f64, q: [f64; 3]) -> [f64; 3] {
    [p[0] + s * q[0], p[1] + s * q[1], p[2] + s * q[2]]
}

fn unit(rng: &mut SplitMix64) -> [f64; 3] {
    loop {
        let v = [
            rng.uniform(-1.0, 1.0),
            rng.uniform(-1.0, 1.0),
            rng.uniform(-1.0, 1.0),
        ];
        let l = dot(v, v).sqrt();
        if l > 0.2 && l <= 1.0 {
            return v.map(|x| x / l);
        }
    }
}

impl Case {
    fn frame(&self) -> scx_num::frame::Frame {
        use scx_num::vector3d::{Point3, Vec3};
        let [o, z, x] = self.frame;
        scx_num::frame::Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
    }

    /// The stations' angles.
    fn stations(&self) -> impl Iterator<Item = f64> + '_ {
        let [t0, t1] = self.t;
        (0..=STATIONS).map(move |k| t0 + (t1 - t0) * (k as f64 / STATIONS as f64))
    }
}

impl Gen for Case {
    /// 120 cylinders, each with two arcs of one section: 240 inputs.
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut out = Vec::new();
        while out.len() < 240 {
            let o = [
                rng.uniform(-10.0, 10.0),
                rng.uniform(-10.0, 10.0),
                rng.uniform(-10.0, 10.0),
            ];
            let (z, x) = (unit(rng), unit(rng));
            let yl = cross(z, x);
            if dot(yl, yl) < 0.05 {
                continue;
            }
            let base = Case {
                frame: [o, z, x],
                r: rng.uniform(0.5, 10.0),
                c: o,
                x,
                y: x,
                a: 1.0,
                b: 1.0,
                t: [0.0, 1.0],
            };
            let f = base.frame();
            let (fz, fx, fy) = (
                f.z().as_vec().to_array(),
                f.x().as_vec().to_array(),
                f.y().as_vec().to_array(),
            );
            let r = base.r;
            // The plane's tilt off square, kept within the heights.
            let tilt = rng.uniform(0.05, scx_num::fmath::atan(1.8 / r).min(1.2));
            let turn = rng.uniform(0.0, core::f64::consts::TAU);
            let (ct, st) = (scx_num::fmath::cos(turn), scx_num::fmath::sin(turn));
            // Across the axis (horizontal) and up the plane.
            let across = comb([0.0; 3], ct, fx);
            let across = comb(across, st, fy);
            let side = cross(fz, across);
            let up = comb(
                side.map(|c| c * scx_num::fmath::cos(tilt)),
                scx_num::fmath::sin(tilt),
                fz,
            );
            let c = comb(f.origin().to_array(), rng.uniform(2.0, 4.0), fz);
            let (ra, rb) = (r, r / scx_num::fmath::cos(tilt));
            // Either axis first, either sense.
            let flip = if rng.below(2) == 0 { 1.0 } else { -1.0 };
            let (ex, ey, a, b) = if rng.below(2) == 0 {
                (across, up.map(|c| c * flip), ra, rb)
            } else {
                (up, across.map(|c| c * flip), rb, ra)
            };
            // The angle where the section crosses the seam: its offset across the axis,
            // `a cos t ex + b sin t ey`, along `fx`.
            let (ay, by) = (a * dot(ex, fy), b * dot(ey, fy));
            let mut seam = scx_num::fmath::atan2(-ay, by);
            let along = a * scx_num::fmath::cos(seam) * dot(ex, fx)
                + b * scx_num::fmath::sin(seam) * dot(ey, fx);
            if along < 0.0 {
                seam += core::f64::consts::PI;
            }
            let seam = seam.rem_euclid(core::f64::consts::TAU);
            for _ in 0..2 {
                let room = core::f64::consts::TAU - 0.1;
                let t0 = seam + 0.05 + rng.uniform(0.0, room - 0.5);
                let t1 = t0 + rng.uniform(0.5, seam + 0.05 + room - t0);
                out.push(Case {
                    c,
                    x: ex,
                    y: ey,
                    a,
                    b,
                    t: [t0, t1],
                    ..base.clone()
                });
            }
        }
        out
    }
}

/// scx's side.
pub mod x {
    use super::{Case, HEIGHT};
    use scx_curve::{Curve, Curve2, Ellipse};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::units::Resolution;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, Surface, pcurve_of};

    /// The pcurve at the stations; `None` when it is not an
    /// `AngleWave2`.
    pub fn answer(c: &Case) -> Option<Vec<[f64; 2]>> {
        let s: Surface = Cylinder::new(c.frame(), Length::from_mm(c.r), Sense::Forward)
            .unwrap()
            .into();
        let (x, y) = (Vec3::from(c.x), Vec3::from(c.y));
        let f = Frame::new(Point3::from(c.c), x.cross(y), x).unwrap();
        let k: Curve = Ellipse::new(
            f,
            Length::from_mm(c.a),
            Length::from_mm(c.b),
            Sense::Forward,
        )
        .unwrap()
        .into();
        let over = Extent1d::new(c.t[0], c.t[1]).unwrap();
        let size = 10.0 + c.a.max(c.b) + HEIGHT;
        let pc = pcurve_of(
            &k,
            &s,
            over,
            Resolution::new(Length::from_mm(2e-9 * size)).unwrap(),
        )
        .ok()?;
        if !matches!(pc, Curve2::AngleWave(_)) {
            return None;
        }
        Some(
            c.stations()
                .map(|t| {
                    let p = pc.point(t);
                    [p.x, p.y]
                })
                .collect(),
        )
    }
}

/// The truth (80 QK15), judged on every input; it was `pin_defects::oblique_pcurve`'s
/// check, which judged only the inputs scx and the pin disagreed on: at each station, the
/// ellipse's point in the cylinder's frame, its angle through the cylinder's quarter-arc
/// parameter (research 63 D13; testkit's inverse) and its height, within `1e-9` of the
/// case's size.
pub fn truth(c: &Case, got: Option<&[[f64; 2]]>) -> Result<(), String> {
    use scx_testkit::dd::{self, Dd};
    use scx_testkit::quadric::Param;
    let got = got.ok_or("scx gave no AngleWave2")?;
    let [o, z, x] = c.frame;
    let f = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::from(o),
        scx_num::vector3d::Vec3::from(z),
        scx_num::vector3d::Vec3::from(x),
    )
    .ok_or("the case's frame is degenerate")?;
    let (fx, fy, fz) = (
        f.x().as_vec().to_array(),
        f.y().as_vec().to_array(),
        f.z().as_vec().to_array(),
    );
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let turn = Param::arcs(
        (0.0, core::f64::consts::TAU * c.r),
        Dd::new(0.0),
        dd::consts().pi * 2.0,
    );
    let size = 10.0 + c.a.max(c.b) + HEIGHT;
    let [t0, t1] = c.t;
    if got.len() != STATIONS + 1 {
        return Err(format!("{} stations", got.len()));
    }
    for (k, uv) in got.iter().enumerate() {
        let t = t0 + (t1 - t0) * (k as f64 / STATIONS as f64);
        let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
        let d: [f64; 3] =
            core::array::from_fn(|i| c.c[i] + c.a * ct * c.x[i] + c.b * st * c.y[i] - o[i]);
        let phi = scx_num::fmath::atan2(dot(d, fy), dot(d, fx)).rem_euclid(core::f64::consts::TAU);
        let want = [turn.to_nurb(Dd::new(phi)).to_f64(), dot(d, fz)];
        if (0..2).any(|i| (uv[i] - want[i]).abs() > 1e-9 * size) {
            return Err(format!("station {k}: {uv:?}, the truth {want:?}"));
        }
    }
    Ok(())
}

fn law() -> Law<(Case,), Option<Vec<[f64; 2]>>> {
    Law::new("the section's exact uv", |(c,), got| {
        truth(c, got.as_deref())
    })
}

#[test]
fn oblique_cylinder_pcurve() {
    // The pool keeps its seed, the test's old name.
    run_law(
        "oblique_cylinder_pcurve",
        "oblique_cylinder_pcurve",
        (0, 1),
        &law(),
        |(c,): (Case,)| x::answer(&c),
    );
}
