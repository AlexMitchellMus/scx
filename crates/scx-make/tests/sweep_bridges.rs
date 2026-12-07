// Written for solidcorex. Apache-2.0.
//! The path the exact sweep reads for a profile (`scx_make::sweep_path`, area port nurbs,
//! slice 26): near-tangent joints read smooth where the profile moves by at most the zone
//! across them, and the pin's short bridges (#23576) swept along the arriving tangent.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, is_smooth_joint, sweep, sweep_path};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn zone() -> f64 {
    doc().resolution().zone().mm()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn circle(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The unit vector at angle `a` in the xy plane.
fn dir(a: f64) -> Vec3 {
    Vec3::new(fmath::cos(a), fmath::sin(a), 0.0)
}

/// In the xy plane: a lead along x, a left turn of radius 50 by `a1`, a bridge `len` long
/// whose end is pushed `tilt` square to the arc's end tangent, a left turn of 50 by `a2`
/// leaving along that tangent, and a lead out. The bridge's chord is tilted `~tilt / len`
/// off both neighbours, which are tangent to each other.
fn bridged(len: f64, tilt: f64) -> (Vec<Piece>, f64) {
    let (r, a1, a2, lead) = (50.0, 0.6_f64, 0.5_f64, 20.0);
    let z = UnitVec3::checked(Vec3::Z).unwrap();
    let a = p3(lead, 0.0, 0.0);
    let c1 = p3(lead, r, 0.0);
    let b = c1 + Vec3::new(r * fmath::sin(a1), -r * fmath::cos(a1), 0.0);
    let t = dir(a1);
    let side = dir(a1 + 0.5 * PI);
    let b2 = b + t * len + side * tilt;
    let c2 = b2 + side * r;
    let e = c2 + Vec3::new(r * fmath::sin(a1 + a2), -r * fmath::cos(a1 + a2), 0.0);
    let out = e + dir(a1 + a2) * lead;
    let pieces = vec![
        Piece::Line {
            from: Point3::ORIGIN,
            to: a,
        },
        Piece::Arc {
            centre: c1,
            axis: z,
            start: a,
            angle: a1,
        },
        Piece::Line { from: b, to: b2 },
        Piece::Arc {
            centre: c2,
            axis: z,
            start: b2,
            angle: a2,
        },
        Piece::Line { from: e, to: out },
    ];
    (pieces, 2.0 * lead + len + r * (a1 + a2))
}

/// The most two placed sections differ at each joint of `path`: the arriving piece's end
/// section and the leaving piece's start section of a profile reaching `reach`, each square
/// to its own piece's tangent at its own point, matched by the least rotation between the
/// tangents (the frame carried across a joint with no corner).
fn joint_gaps(path: &Path, reach: f64) -> Vec<f64> {
    let joints: Vec<Piece> = path.joints().map(|(p, ..)| *p).collect();
    let end = |p: &Piece| match *p {
        Piece::Line { to, .. } => to,
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        }
        | Piece::Helix {
            centre,
            axis,
            start,
            angle,
            ..
        } => {
            let r = start - centre;
            let a = axis.as_vec();
            centre
                + r * fmath::cos(angle)
                + a.cross(r) * fmath::sin(angle)
                + a * (a.dot(r) * (1.0 - fmath::cos(angle)))
        }
    };
    let start = |p: &Piece| match *p {
        Piece::Line { from, .. } => from,
        Piece::Arc { start, .. } | Piece::Helix { start, .. } => start,
    };
    joints
        .windows(2)
        .map(|w| {
            let (t0, t1) = (
                w[0].tangents().unwrap().1.as_vec(),
                w[1].tangents().unwrap().0.as_vec(),
            );
            let (p0, p1) = (end(&w[0]), start(&w[1]));
            // a unit e square to t0, and its image square to t1 under the least rotation
            let mut most = 0.0_f64;
            for k in 0..64 {
                let phi = f64::from(k) * PI / 32.0;
                let u = if t0.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
                let x = (u - t0 * u.dot(t0)).normalized().unwrap().as_vec();
                let y = t0.cross(x);
                let e = x * fmath::cos(phi) + y * fmath::sin(phi);
                let axis = t0.cross(t1);
                let s = axis.length();
                let e1 = if s == 0.0 {
                    e
                } else {
                    let k = axis * (1.0 / s);
                    let c = t0.dot(t1);
                    e * c + k.cross(e) * s + k * (k.dot(e) * (1.0 - c))
                };
                most = most.max(((p1 + e1 * reach) - (p0 + e * reach)).length());
            }
            most
        })
        .collect()
}

/// A joint whose tangent jump moves the profile by at most the zone is smooth for that
/// profile; one that moves it farther is a corner; [`Path::new`]'s rule is unchanged.
#[test]
fn a_joint_is_smooth_where_the_profile_moves_within_the_zone() {
    let res = doc().resolution();
    let jump = 1e-7;
    let pieces = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: p3(10.0, 0.0, 0.0),
        },
        Piece::Line {
            from: p3(10.0, 0.0, 0.0),
            to: p3(20.0, 10.0 * jump, 0.0),
        },
    ];
    assert_eq!(
        Path::new(&pieces, res).unwrap().corners().count(),
        1,
        "G1_TANGENTS"
    );
    let near = Path::reaching(&pieces, res, 3.0).unwrap();
    assert_eq!(near.corners().count(), 0, "3 * 1e-7 within the zone");
    assert_eq!(
        near.alike(&pieces, res).unwrap().corners().count(),
        0,
        "alike keeps the rule"
    );
    let far = 2.0 * zone() / jump;
    assert_eq!(
        Path::reaching(&pieces, res, far).unwrap().corners().count(),
        1,
        "reach past"
    );
    assert_eq!(
        Path::reaching(&pieces, res, f64::NAN)
            .unwrap()
            .corners()
            .count(),
        1
    );
    let (t0, t1) = (
        pieces[0].tangents().unwrap().1,
        pieces[1].tangents().unwrap().0,
    );
    assert!(is_smooth_joint(t0, t1, 3.0, res));
    assert!(!is_smooth_joint(t0, t1, far, res));
}

/// #23576's shape in a plane: a 0.0009 bridge tilted ~7e-4 between tangent arcs. Read for a
/// profile of radius 3 it is swept along the arc's end tangent: no corner, the sections either
/// side of every joint meet within the zone, and the tube's volume is `pi r^2 L`. On frames'
/// own rule the bridge is two corners next to arcs.
#[test]
fn a_short_tilted_bridge_between_tangent_arcs_is_swept_along_the_arcs() {
    let res = doc().resolution();
    let (len, r) = (0.0009, 3.0);
    let (pieces, length) = bridged(len, 7e-4 * len);
    assert_eq!(Path::new(&pieces, res).unwrap().corners().count(), 2);
    let profile = circle(r);
    let path = sweep_path(&pieces, &profile, res).unwrap();
    assert_eq!(path.corners().count(), 0);
    let gaps = joint_gaps(&path, r);
    assert!(gaps.iter().all(|g| *g <= zone()), "{gaps:?}");
    let at = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    let made = sweep(&profile, &at, &path, &plain, &mut PlainCx::new().cx(&doc())).unwrap();
    let want = PI * r * r * length;
    let got = volume(&made.body);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
}

/// Not a bridge, as the pin: a short line whose tilt moves its end past the zone (`L kink`)
/// keeps its corners; one whose tilt the profile does not feel is a smooth joint, not a
/// bridge; a line no shorter than both neighbours is left as given.
#[test]
fn what_is_not_a_bridge_keeps_its_corners() {
    let res = doc().resolution();
    let profile = circle(3.0);
    // the end moved 1.4e-4 off the arcs' tangent: past the zone
    let (pieces, _) = bridged(0.2, 1.4e-4);
    assert_eq!(
        sweep_path(&pieces, &profile, res)
            .unwrap()
            .corners()
            .count(),
        2
    );
    // tilted 1.1e-7: 3 * 1.1e-7 within the zone, a smooth joint, the line as given
    let (pieces, _) = bridged(0.0009, 1e-10);
    let p = sweep_path(&pieces, &profile, res).unwrap();
    assert_eq!(p.corners().count(), 0);
    assert_eq!(p.joints().nth(2).map(|(q, ..)| *q), Some(pieces[2]));
    // a long middle line is not a local minimum of length
    let (pieces, _) = bridged(200.0, 7e-4 * 1e-3);
    let p = sweep_path(&pieces, &profile, res).unwrap();
    assert_eq!(
        p.joints().nth(2).map(|(q, ..)| *q),
        Some(pieces[2]),
        "left as given"
    );
}

/// SolidCraft's pipe (PF1780, the pin's
/// `sweep_pipe_along_contiguous_tangent_3d_arcs_in_different_planes`, case 2): a 20 lead,
/// arcs of 50 by 53, 60 and 45 degrees in three planes through 6-decimal rounded points with
/// a 0.0009 bridge between the first two, and a 20 lead out, as SolidCraft passes it. Read
/// for the r3 disc by `sweep_path` the chain is one pipe of `pi 9 (40.0009 + 50 (sum of the
/// arcs' angles))` (the pin holds its fitted sweep to 1e-3 of that). `Path::new` does not know
/// the profile's reach, so it reads the bridge's 1e-3 rad turns as corners next to arcs.
#[test]
fn solidcraft_pipe_across_a_rounded_bridge_is_one_pipe() {
    let arc = |a: [f64; 3], c: [f64; 3], ax: [f64; 3], angle: f64| Piece::Arc {
        centre: p3(c[0], c[1], c[2]),
        axis: UnitVec3::checked(Vec3::new(ax[0], ax[1], ax[2])).unwrap(),
        start: p3(a[0], a[1], a[2]),
        angle,
    };
    let line = |a: [f64; 3], b: [f64; 3]| Piece::Line {
        from: p3(a[0], a[1], a[2]),
        to: p3(b[0], b[1], b[2]),
    };
    let (a1, a2, a3) = (0.9250245002990906, 1.0471974984343042, 0.7853982600538431);
    let pieces = vec![
        line([0.0, 0.0, 0.0], [20.0, 0.0, 0.0]),
        arc(
            [20.0, 0.0, 0.0],
            [20.000000009319304, 50.00000074121088, 0.0],
            [0.0, 0.0, 1.0],
            a1,
        ),
        line([59.931776, 19.909249, 0.0], [59.932317, 19.909968, 0.0]),
        arc(
            [59.932317, 19.909968, 0.0],
            [59.932312342092885, 19.90996988631342, 50.00000232336069],
            [0.798635475408545, -0.6018150691192088, 9.71036295887729e-8],
            a2,
        ),
        arc(
            [85.991672, 54.4919, 25.0],
            [46.05990243089946, 84.582648941649, 25.00000242267238],
            [-0.5211871084959938, -0.6916386418477578, 0.499999987040574],
            a3,
        ),
        line(
            [84.934613, 77.423291, 55.618622],
            [77.895676, 91.581447, 67.86607],
        ),
    ];
    let res = doc().resolution();
    let profile = circle(3.0);
    let at = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    let path = sweep_path(&pieces, &profile, res).unwrap();
    let made = sweep(&profile, &at, &path, &plain, &mut PlainCx::new().cx(&doc())).unwrap();
    let want = PI * 9.0 * (40.0009 + 50.0 * (a1 + a2 + a3));
    let got = volume(&made.body);
    assert!((got - want).abs() <= 1e-6 * want, "{got} vs {want}");
    assert_eq!(made.body.faces().count(), 8);
}
