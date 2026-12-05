// Written for solidcorex. Apache-2.0.
//! #21215: the tube joined to a flared ruled loft, shelled open at both ends (the pin's
//! `a_tube_joined_to_a_flared_loft_shells_open_at_both_ends`, solidcore-ops offset tests).
//!
//! At 6 the offset of the flare's round corner face comes within its radius of curvature
//! (about 6.17 at its tightest): the fold check's enclosures stop short there, and the
//! pin's Bernstein test of `(1 - k1 d)(1 - k2 d)` proves it (row PF1103). At the crease the
//! offsets of the tube's round and the flare's are tangent where both touch the side
//! x = 100's offset: that end of their section is a proved touch end of the march (row
//! PF1102). The pin's volume oracle is ported whole ([`erosion_wedge`]); it runs on each
//! thickness that builds. Neither builds yet: at 2 the corner where the tube's top, its
//! round and the flare's top and round meet splits (the pin's `curved_corner_split`, not
//! ported), and at 6 the section of the two rounds runs on from its touch end nearly
//! tangent, which the survey cannot resolve.
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, Section};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The frame of the plane `y`: 2D (u, v) is (x, y, z) = (u, y, v).
fn at_y(y: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, y, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn rounded([x0, x1, z0, z1]: [f64; 4]) -> Vec<Segment> {
    let r = 8.0;
    let p = Point2::new;
    vec![
        Segment::line(p(x0 + r, z0), p(x1 - r, z0)),
        Segment::arc(
            p(x1 - r, z0 + r),
            p(x1 - r, z0),
            p(x1, z0 + r),
            Sense::Forward,
        ),
        Segment::line(p(x1, z0 + r), p(x1, z1 - r)),
        Segment::arc(
            p(x1 - r, z1 - r),
            p(x1, z1 - r),
            p(x1 - r, z1),
            Sense::Forward,
        ),
        Segment::line(p(x1 - r, z1), p(x0 + r, z1)),
        Segment::arc(
            p(x0 + r, z1 - r),
            p(x0 + r, z1),
            p(x0, z1 - r),
            Sense::Forward,
        ),
        Segment::line(p(x0, z1 - r), p(x0, z0 + r)),
        Segment::arc(
            p(x0 + r, z0 + r),
            p(x0, z0 + r),
            p(x0 + r, z0),
            Sense::Forward,
        ),
    ]
}

const TUBE: [f64; 4] = [0.0, 100.0, 0.0, 100.0];
const FLARE: [f64; 4] = [-28.0, 100.0, 0.0, 128.0];

fn flare() -> Brep {
    let sections = [
        Section::new(at_y(-80.0), rounded(TUBE)),
        Section::new(at_y(-150.0), rounded(FLARE)),
    ];
    with_cx(|cx| scx_make::loft::loft(&sections, &Loft::new(), cx))
        .unwrap()
        .body
}

fn tube() -> Brep {
    let region = Region::new(rounded(TUBE), vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude(
            &region,
            &at_y(0.0),
            scx_make::Span {
                start: mm(0.0),
                end: mm(80.0),
            },
            cx,
        )
    })
    .unwrap()
    .body
}

fn plane_through(b: &Brep, y: f64) -> FaceId {
    let fs: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().y - y).abs() < 1e-9 && p.frame().z().as_vec().y.abs() > 0.99
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(fs.len(), 1, "the end at y {y}");
    fs[0]
}

/// The volume of the part of the tube's erosion by `t` (its inset section, swept along y)
/// past y = -80 that lies outside the flare's erosion: per slice y, the inset section's area
/// outside the flare's erosion section, integrated by Simpson's rule from y = -80 to
/// y = -80 - 0.4 t (past every crease's wedge, t tan(lean / 2) deep: under 0.27 t for the
/// steepest lean, atan(0.4 sqrt 2), where the round between the two flared sides leans both
/// ways). Both are convex: a section of an erosion is the intersection of the half-planes
/// the supporting planes moved in by t cut from it, here those at the outward normals of 65
/// angles a quarter turn (each straight side's among them). A ruling of the flare joins its
/// sections' points of one outward normal angle phi, and its supporting plane's normal is
/// (cos phi, a, sin phi), square to the ruling. The pin's oracle (`erosion_wedge`,
/// solidcore-ops offset tests), as it is.
fn erosion_wedge(t: f64) -> f64 {
    const STEPS: usize = 64;
    const SLICES: usize = 64;
    // the point of section `s` (x0, x1, z0, z1) whose outward normal is at angle phi
    let support = |s: [f64; 4], phi: f64| -> [f64; 2] {
        let (sin, cos) = phi.sin_cos();
        let pick = |c: f64, lo: f64, hi: f64| {
            if c > 1e-12 {
                hi - 8.0
            } else if c < -1e-12 {
                lo + 8.0
            } else {
                (lo + hi) / 2.0
            }
        };
        [
            pick(cos, s[0], s[1]) + 8.0 * cos,
            pick(sin, s[2], s[3]) + 8.0 * sin,
        ]
    };
    let angles: Vec<f64> = (0..4)
        .flat_map(|q| (0..=STEPS).map(move |i| (q * STEPS + i) as f64 * PI / (2 * STEPS) as f64))
        .collect();
    // the half-planes a x + b z <= c
    let tube: Vec<[f64; 3]> = angles
        .iter()
        .map(|&phi| {
            let p = support(TUBE, phi);
            [
                phi.cos(),
                phi.sin(),
                phi.cos() * p[0] + phi.sin() * p[1] - t,
            ]
        })
        .collect();
    let flare_at = |y: f64| -> Vec<[f64; 3]> {
        angles
            .iter()
            .map(|&phi| {
                let (p, q) = (support(TUBE, phi), support(FLARE, phi));
                let (cos, sin) = (phi.cos(), phi.sin());
                let a = (cos * (q[0] - p[0]) + sin * (q[1] - p[1])) / 70.0;
                let n = (1.0 + a * a).sqrt();
                let at = (cos * p[0] + a * -80.0 + sin * p[1]) / n - t - a / n * y;
                [cos / n, sin / n, at]
            })
            .collect()
    };
    let clip = |poly: Vec<[f64; 2]>, [a, b, c]: [f64; 3]| -> Vec<[f64; 2]> {
        let mut out = Vec::new();
        for (k, &p) in poly.iter().enumerate() {
            let q = poly[(k + 1) % poly.len()];
            let (fp, fq) = (a * p[0] + b * p[1] - c, a * q[0] + b * q[1] - c);
            if fp <= 0.0 {
                out.push(p);
            }
            if (fp < 0.0 && fq > 0.0) || (fq < 0.0 && fp > 0.0) {
                let u = fp / (fp - fq);
                out.push([p[0] + u * (q[0] - p[0]), p[1] + u * (q[1] - p[1])]);
            }
        }
        out
    };
    let shoelace = |poly: &[[f64; 2]]| -> f64 {
        (0..poly.len())
            .map(|k| {
                let (p, q) = (poly[k], poly[(k + 1) % poly.len()]);
                p[0] * q[1] - q[0] * p[1]
            })
            .sum::<f64>()
            / 2.0
    };
    let big = vec![[-1e3, -1e3], [1e3, -1e3], [1e3, 1e3], [-1e3, 1e3]];
    let inset = tube.iter().fold(big, |poly, &h| clip(poly, h));
    let outside = |y: f64| {
        let both = flare_at(y).into_iter().fold(inset.clone(), |poly, h| {
            if poly.is_empty() { poly } else { clip(poly, h) }
        });
        shoelace(&inset) - shoelace(&both)
    };
    let h = 0.4 * t / SLICES as f64;
    (0..=SLICES)
        .map(|k| {
            let weight = if k == 0 || k == SLICES {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * outside(-80.0 - k as f64 * h)
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// #21215 shelled `t` inward, open at both ends (y = 0 and y = -150), is a solid of the
/// pin's volume: the tube's shell (open at y = 0, with a wall `t` thick at y = -80) and the
/// flare's (open at both ends), less that wall (`t` times the tube's inset section) and
/// less the part of the tube's erosion past y = -80 outside the flare's
/// ([`erosion_wedge`]). The pin's `a_tube_joined_to_a_flared_loft_shells_open_at_both_ends`.
/// Until it builds, each thickness refuses where the module docs say.
#[test]
fn a_tube_joined_to_a_flared_loft_shells_open_at_both_ends() {
    let inset = |t: f64| (100.0 - 2.0 * t).powi(2) - (4.0 - PI) * (8.0 - t).powi(2);
    let f = flare();
    let t = tube();
    let b = with_cx(|cx| boolean(&t, &f, BooleanOp::Union, cx))
        .unwrap()
        .body;
    assert!((vol(&b) - vol(&f) - vol(&t)).abs() < 1e-6 * vol(&b));
    let ends = [plane_through(&b, 0.0), plane_through(&b, -150.0)];
    let flare_ends = [plane_through(&f, -80.0), plane_through(&f, -150.0)];
    for (th, refusal) in [
        (
            2.0,
            "TopologyChanges { faces: [FaceId(4), FaceId(5), FaceId(14), FaceId(15)] }",
        ),
        (6.0, "Replace(Section { edge: EdgeId(16), cause: Unresolved"),
    ] {
        let s = match with_cx(|cx| scx_offset::shell(&b, &ends, mm(-th), Join::Extend, cx)) {
            Ok(done) => done.body,
            Err(e) => {
                let e = format!("{e:?}");
                assert!(e.contains(refusal), "t {th}: {e}");
                continue;
            }
        };
        let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "t {th}");
        let alone = with_cx(|cx| scx_offset::shell(&f, &flare_ends, mm(-th), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("flare t {th}: {e:?}"))
            .body;
        let tube = 80.0 * inset(0.0) - (80.0 - th) * inset(th);
        let want = tube + vol(&alone) - th * inset(th) - erosion_wedge(th);
        let got = vol(&s);
        assert!((got - want).abs() < 1e-7 * want, "t {th}: {got} vs {want}");
    }
}
