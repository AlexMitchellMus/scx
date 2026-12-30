// Written for solidcorex. Apache-2.0.
//! Inward shells, the top open, of drafted prisms with rounded corners (rows `PF12068`,
//! `PF12069`, `PF12072`): a wall tangent to its corner's cone at any draft, a corner that the wall
//! uses up on the way or whole, and a wall exactly as thick as the corner's radius. Every volume is
//! held to its integral over the height, whose sections are polygons with rounded or sharp corners.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use core::ops::RangeInclusive;

use scx_brep::Document;
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings};
use scx_check::{Class, Scope, check};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Shelled, shell};
use scx_planar::{Corner, Region, Segment};
use scx_taper::{Span, Taper, extrude};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A convex polygon, counter-clockwise, its corners rounded by `r`.
struct Outline {
    corners: Vec<[f64; 2]>,
    r: f64,
}

impl Outline {
    fn rectangle(a: f64, b: f64, r: f64) -> Self {
        let (x, y) = (0.5 * a, 0.5 * b);
        let corners = vec![[-x, -y], [x, -y], [x, y], [-x, y]];
        Self { corners, r }
    }

    /// Its base `a` along x, `b` high.
    fn triangle(a: f64, b: f64, r: f64) -> Self {
        let corners = vec![[-0.5 * a, 0.0], [0.5 * a, 0.0], [0.0, b]];
        Self { corners, r }
    }

    /// The unit direction of side `i`.
    fn along(&self, i: usize) -> [f64; 2] {
        let n = self.corners.len();
        let (a, b) = (self.corners[i % n], self.corners[(i + 1) % n]);
        let d = [b[0] - a[0], b[1] - a[1]];
        let l = fmath::hypot(d[0], d[1]);
        [d[0] / l, d[1] / l]
    }

    /// The tangent of half the turn at corner `i`.
    fn half_turn(&self, i: usize) -> f64 {
        let (e, f) = (self.along(i + self.corners.len() - 1), self.along(i));
        let turn = fmath::atan2(e[0] * f[1] - e[1] * f[0], e[0] * f[0] + e[1] * f[1]);
        fmath::tan(0.5 * turn)
    }

    fn region(&self) -> Region {
        let n = self.corners.len();
        let ends: Vec<[Point2; 3]> = (0..n)
            .map(|i| {
                let (e, f, v) = (self.along(i + n - 1), self.along(i), self.corners[i]);
                let l = self.r * self.half_turn(i);
                let a = [v[0] - e[0] * l, v[1] - e[1] * l];
                [
                    Point2::new(a[0], a[1]),
                    Point2::new(v[0] + f[0] * l, v[1] + f[1] * l),
                    Point2::new(a[0] - e[1] * self.r, a[1] + e[0] * self.r),
                ]
            })
            .collect();
        let mut sides = Vec::new();
        for (i, &[a, b, centre]) in ends.iter().enumerate() {
            sides.push(Segment::arc(centre, a, b, Sense::Forward));
            sides.push(Segment::line(b, ends[(i + 1) % n][0]));
        }
        Region::new(sides, Vec::new(), Document::default().resolution()).unwrap()
    }

    /// The volume from `z0` to `z1` of the outline whose sides stand `d + g z` out at the height
    /// `z`: a corner keeps the radius `r + d + g z` while that is above zero, and is sharp past it.
    fn volume(&self, [d, g]: [f64; 2], [z0, z1]: [f64; 2]) -> f64 {
        let n = self.corners.len();
        let (mut area, mut around, mut turns) = (0.0, 0.0, 0.0);
        for i in 0..n {
            let (p, q) = (self.corners[i], self.corners[(i + 1) % n]);
            area += 0.5 * (p[0] * q[1] - q[0] * p[1]);
            around += fmath::hypot(q[0] - p[0], q[1] - p[1]);
            turns += self.half_turn(i);
        }
        let section = |z: f64| {
            let (out, left) = (d + g * z, self.r + d + g * z);
            let rounds = if left > 0.0 { left * left } else { 0.0 };
            area + around * out + turns * out * out - (turns - PI) * rounds
        };
        let simpson = |a: f64, b: f64| {
            (b - a) / 6.0 * (section(a) + 4.0 * section(0.5 * (a + b)) + section(b))
        };
        let used_up = -(self.r + d) / g;
        if used_up > z0 && used_up < z1 {
            simpson(z0, used_up) + simpson(used_up, z1)
        } else {
            simpson(z0, z1)
        }
    }

    /// The shell, `wall` thick and the top open, of the outline extruded `h`, its walls leaning
    /// out by `degrees` on the way up.
    fn shelled(
        &self,
        h: f64,
        degrees: f64,
        wall: f64,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Shelled>, OffsetError> {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let span = Span::new(Length::ZERO, Length::from_mm(h));
        let taper = Taper::new(-degrees * (PI / 180.0), Corner::Extend);
        let made = extrude(&self.region(), &frame, span, taper, cx).unwrap();
        let wall = Length::from_mm(-wall);
        shell(&made.body, &made.faces.ends, wall, Join::Extend, cx)
    }

    /// The volume of [`Self::shelled`]: a wall `t` thick along its normal stands `t / cos` off
    /// across the height.
    fn shell_volume(&self, h: f64, degrees: f64, wall: f64) -> f64 {
        let angle = degrees * (PI / 180.0);
        let g = fmath::tan(angle);
        let inside = [-wall / fmath::cos(angle), g];
        self.volume([0.0, g], [0.0, h]) - self.volume(inside, [wall, h])
    }

    /// [`Self::shelled`] in both modes: a clean solid of its integral's volume and `faces` faces.
    fn holds(&self, values: [f64; 3], faces: usize) {
        self.holds_told(values, faces..=faces, false);
    }

    /// [`Self::holds`], with a word on the body where `told`.
    fn holds_told(&self, [h, degrees, wall]: [f64; 3], faces: RangeInclusive<usize>, told: bool) {
        let want = self.shell_volume(h, degrees, wall);
        for proofs in MODES {
            let case = format!("{degrees} degrees, wall {wall}, {proofs:?}");
            with_cx(proofs, |cx| {
                let done = self.shelled(h, degrees, wall, cx);
                let done = done.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                assert_eq!(
                    !done.report.warnings.is_empty(),
                    told,
                    "{case}: {:?}",
                    done.report
                );
                let body = done.body;
                let report = check(&body, cx, Scope::Full).unwrap();
                assert!(
                    report.is_clean() && report.class == Class::Solid,
                    "{case}: {report:?}"
                );
                let (acc, stop) = (RelAccuracy::new(1e-11).unwrap(), Stop::new());
                let got = volume(
                    &body,
                    acc,
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &stop,
                );
                let got = got.unwrap().value;
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{case}: {got} for {want}"
                );
                let made = body.faces().count();
                assert!(faces.contains(&made), "{case}: {made} faces");
            });
        }
    }
}

/// The drafts at which the sine and the tangent of the angle round to either side of one another:
/// every wall still meets its corner's cone along the one line they touch on (row `PF12068`).
#[test]
fn a_drafted_rounded_box_is_shelled_at_every_draft() {
    let outline = Outline::rectangle(30.0, 22.0, 4.0);
    for degrees in [
        1.0, 1.5, 2.0, 2.5, 3.0, 5.0, 5.1, 7.0, 9.0, 10.0, 13.0, 15.0, 18.0, 21.0,
    ] {
        outline.holds([9.0, degrees, 1.0], 19);
    }
    for degrees in [-1.0, -1.5, -2.0, -2.5, -3.0, -5.0, -5.1, -7.0, -9.0, -10.0] {
        outline.holds([9.0, degrees, 1.0], 19);
    }
}

/// A wall as thick as the corner's radius uses the corner up exactly, however sharp the corner: the
/// radius of an arc given by its ends is off the number written by its rounding (row `PF12072`).
#[test]
fn a_wall_as_thick_as_a_triangle_s_corner_leaves_it_sharp_inside() {
    for (a, b, r) in [
        (24.0, 20.0, 1.0),
        (24.0, 20.0, 2.5),
        (40.0, 35.0, 3.0),
        (18.0, 32.0, 2.0),
    ] {
        Outline::triangle(a, b, r).holds([12.0, 0.0, r], 12);
    }
}

/// A hair before the corner is used up, where the round left of one corner is within the zone of its
/// sharp edge and the next corner's is not: no corner is sharpened alone. The rounds left are shorter
/// than the resolution, so each has a face of its own or none.
#[test]
fn a_wall_a_hair_under_a_triangle_s_corners_leaves_them_all_round() {
    Outline::triangle(24.0, 20.0, 2.5).holds_told([12.0, 0.0, 2.499_994_3], 12..=15, true);
    Outline::triangle(14.0, 40.0, 2.0).holds_told([12.0, 0.0, 1.999_998], 12..=15, true);
}
