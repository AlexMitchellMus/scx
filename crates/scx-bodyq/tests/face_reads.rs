// Written for solidcorex. Apache-2.0.
//! Face reads against closed forms (TP-bodyq-a): the outward normal of each round face at
//! many uv, its nearest-face answers on a block, ports of the pin's `query/normal.rs` and
//! `face_closest_point_live_box` cases. Each is judged by the shape's own geometry (radial,
//! from the tube's centre, along the cone's slant), not by what the pin returned.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{closest_to_point, face_surface, outward_normal};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{block, cone, cylinder, sphere, torus};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::default()
}

/// A frame off every axis and off the origin, so no closed form is axis-aligned by luck.
fn turned() -> Frame {
    Frame::new(
        Point3::new(3.1, -2.7, 1.9),
        Vec3::new(0.3, -0.5, 0.81),
        Vec3::new(1.0, 0.2, 0.0),
    )
    .unwrap()
}

/// The frame's axes: x, y and z, orthonormal.
fn axes(f: &Frame) -> [Vec3; 3] {
    let (x, z) = (*f.x(), *f.z());
    [x, z.cross(x), z]
}

/// The local coordinates of `p` in `f`.
fn local(f: &Frame, p: Point3) -> [f64; 3] {
    let d = p - f.origin();
    axes(f).map(|a| d.dot(a))
}

/// The world vector with local components `l`.
fn world(f: &Frame, l: [f64; 3]) -> Vec3 {
    let [x, y, z] = axes(f);
    x * l[0] + y * l[1] + z * l[2]
}

/// Whatever uv fractions of the face's uv box, away from its ends.
fn samples(body: &Brep, face: FaceId) -> Vec<(Point2, Point3)> {
    let fs = face_surface(body, face).unwrap();
    let d = fs.domain();
    let mut out = Vec::new();
    for i in 1..8 {
        for j in 1..8 {
            let uv = Point2::new(
                d.x_min() + (d.x_max() - d.x_min()) * f64::from(i) / 8.0,
                d.y_min() + (d.y_max() - d.y_min()) * f64::from(j) / 8.0,
            );
            out.push((uv, fs.point(uv).unwrap()));
        }
    }
    out
}

fn check(body: &Brep, face: FaceId, what: &str, want: impl Fn(Point3) -> Vec3) {
    let pts = samples(body, face);
    assert!(pts.len() >= 49);
    for (uv, p) in pts {
        let n = outward_normal(body, face, uv).unwrap().unwrap();
        let e = want(p);
        assert!(
            (n - e).length() < 1e-12 && (n.length() - 1.0).abs() < 1e-14,
            "{what} at {uv:?}: {n:?}, closed form {e:?}"
        );
    }
}

#[test]
fn a_spheres_normal_is_radial_out_of_its_material() {
    for frame in [Frame::WORLD, turned()] {
        let m = sphere(&frame, mm(3.0), &doc()).unwrap();
        let c = frame.origin();
        check(&m.body, m.faces.face, "sphere", |p| (p - c) / 3.0);
    }
}

#[test]
fn a_tori_normal_points_from_its_tube_centre() {
    for frame in [Frame::WORLD, turned()] {
        let m = torus(&frame, mm(4.0), mm(1.0), &doc()).unwrap();
        check(&m.body, m.faces.face, "torus", |p| {
            let l = local(&frame, p);
            let rho = fmath::hypot(l[0], l[1]);
            let tube = [4.0 * l[0] / rho, 4.0 * l[1] / rho, 0.0];
            world(&frame, [l[0] - tube[0], l[1] - tube[1], l[2] - tube[2]]) / 1.0
        });
    }
}

#[test]
fn a_cylinders_wall_and_caps_have_their_radial_and_axial_normals() {
    for frame in [Frame::WORLD, turned()] {
        let m = cylinder(&frame, mm(2.5), mm(6.0), &doc()).unwrap();
        check(&m.body, m.faces.wall, "wall", |p| {
            let l = local(&frame, p);
            world(&frame, [l[0] / 2.5, l[1] / 2.5, 0.0])
        });
        // The caps are discs: (u, v) is the plane's, not an angle and a height.
        let uv = Point2::new(0.3, -0.2);
        let z = *frame.z();
        let top = outward_normal(&m.body, m.faces.top, uv).unwrap().unwrap();
        let bottom = outward_normal(&m.body, m.faces.bottom, uv)
            .unwrap()
            .unwrap();
        assert!((top - z).length() < 1e-14 && (bottom + z).length() < 1e-14);
    }
}

#[test]
fn a_cones_side_leans_out_by_its_half_angle_and_its_apex_has_none() {
    // Base radius 2, apex 4 up: the slant's outward normal is (4 cos, 4 sin, 2) / sqrt 20.
    for frame in [Frame::WORLD, turned()] {
        let m = cone(&frame, [mm(2.0), mm(0.0)], mm(4.0), &doc()).unwrap();
        check(&m.body, m.faces.wall, "cone", |p| {
            let l = local(&frame, p);
            let rho = fmath::hypot(l[0], l[1]);
            world(
                &frame,
                [
                    4.0 * l[0] / rho / 20.0_f64.sqrt(),
                    4.0 * l[1] / rho / 20.0_f64.sqrt(),
                    2.0 / 20.0_f64.sqrt(),
                ],
            )
        });
        // The apex is the surface's pole, where it has no normal; a hair short of it, the
        // slant's own.
        let fs = face_surface(&m.body, m.faces.wall).unwrap();
        let Surface::Cone(c) = fs.surface() else {
            panic!("a cone's wall is a cone");
        };
        let pole = c.pole();
        let d = fs.domain();
        assert!((pole.point - (frame.origin() + *frame.z() * 4.0)).length() < 1e-12);
        for u in [d.x_min(), 0.5 * (d.x_min() + d.x_max()), d.x_max()] {
            let at = Point2::new(u, pole.v);
            assert_eq!(
                outward_normal(&m.body, m.faces.wall, at).unwrap(),
                None,
                "{at:?}"
            );
            let near = Point2::new(u, pole.v + (d.y_min() - pole.v) * 1e-6);
            let n = outward_normal(&m.body, m.faces.wall, near)
                .unwrap()
                .unwrap();
            assert!(
                n.dot(*frame.z()) > 0.4 && n.dot(*frame.z()) < 0.5,
                "{near:?}: {n:?}"
            );
        }
        // The base cap is flat and faces down the axis.
        let bottom = m.faces.bottom.unwrap();
        let n = outward_normal(&m.body, bottom, Point2::new(0.1, 0.1))
            .unwrap()
            .unwrap();
        assert!((n + *frame.z()).length() < 1e-14);
    }
}

#[test]
fn each_face_of_a_block_is_as_far_as_its_nearest_edge_or_foot() {
    // A 30 x 20 x 10 block, a point 10 above the middle of the top: the top's foot is
    // 10 below; each y side's nearest is its top edge, sqrt(10^2 + 10^2); each x side's
    // is its top edge too, sqrt(15^2 + 10^2 + ...) via the face's boundary; the bottom's foot
    // is 20 below.
    let m = block(&Frame::WORLD, [mm(30.0), mm(20.0), mm(10.0)], &doc()).unwrap();
    let p = Point3::new(15.0, 10.0, 20.0);
    let stop = Stop::new();
    let mut found = Vec::new();
    for f in std::iter::once(m.faces.top)
        .chain(std::iter::once(m.faces.bottom))
        .chain(m.faces.sides)
    {
        let n = closest_to_point(&m.body, &[f], &[], p, &mut Budget::unlimited(), &stop)
            .unwrap()
            .unwrap();
        assert_eq!(n.member, Entity::Face(f));
        assert!(n.exact, "a plane's answer is exact: {n:?}");
        // The point answered lies on the face's plane and no farther than the distance said.
        assert!(((n.point - p).length() - n.distance.mm()).abs() < 1e-12);
        found.push(n);
    }
    let mut d: Vec<f64> = found.iter().map(|n| n.distance.mm()).collect();
    d.sort_by(f64::total_cmp);
    let side_y = 200.0_f64.sqrt(); // the y = 0 and y = 20 walls: over the top edge, 10 sideways
    let side_x = 325.0_f64.sqrt(); // the x = 0 and x = 30 walls: 15 sideways
    let want = [10.0, side_y, side_y, side_x, side_x, 20.0];
    for (g, w) in d.iter().zip(want) {
        assert!((g - w).abs() <= 1e-12 * w, "{d:?} against {want:?}");
    }
    // The top's foot is the point straight below; the bottom's, the one at z = 0.
    assert_eq!(found[0].point, Point3::new(15.0, 10.0, 10.0));
    assert_eq!(found[1].point, Point3::new(15.0, 10.0, 0.0));
    // Each face of the block takes the centre of its own as its own nearest point, at 0.
    let c = [
        (m.faces.top, Point3::new(15.0, 10.0, 10.0)),
        (m.faces.bottom, Point3::new(15.0, 10.0, 0.0)),
        (m.faces.sides[0], Point3::new(15.0, 0.0, 5.0)),
        (m.faces.sides[1], Point3::new(30.0, 10.0, 5.0)),
        (m.faces.sides[2], Point3::new(15.0, 20.0, 5.0)),
        (m.faces.sides[3], Point3::new(0.0, 10.0, 5.0)),
    ];
    for (own, centre) in c {
        let mut on = 0;
        for f in std::iter::once(m.faces.top)
            .chain(std::iter::once(m.faces.bottom))
            .chain(m.faces.sides)
        {
            let n = closest_to_point(&m.body, &[f], &[], centre, &mut Budget::unlimited(), &stop)
                .unwrap()
                .unwrap();
            if n.distance.mm() <= 1e-9 {
                assert_eq!(f, own, "{centre:?}");
                assert!((n.point - centre).length() <= 1e-9);
                on += 1;
            }
        }
        assert_eq!(on, 1, "{centre:?} is on exactly its own face");
    }
}

#[test]
fn a_long_thin_cylinder_is_outward_at_any_seam_and_length() {
    // The pin's tool discs of radius 0.5, from `lo` to 0.9 along z (up to 181.9 long, 364
    // times its radius), seam at 0 and at 0.613 rad: the wall's normal is radial out of the
    // material, the caps' are along the axis, and the axis midway is inside.
    for lo in [-181.0, -100.0, -10.0] {
        for seam in [0.0_f64, 0.613] {
            let frame = Frame::new(
                Point3::new(0.0, 24.0, lo),
                Vec3::Z,
                Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0),
            )
            .unwrap();
            let h = 0.9 - lo;
            let m = cylinder(&frame, mm(0.5), mm(h), &doc()).unwrap();
            check(&m.body, m.faces.wall, "thin wall", |p| {
                let l = local(&frame, p);
                world(&frame, [l[0] / 0.5, l[1] / 0.5, 0.0])
            });
            let uv = Point2::new(0.1, 0.1);
            let top = outward_normal(&m.body, m.faces.top, uv).unwrap().unwrap();
            let bottom = outward_normal(&m.body, m.faces.bottom, uv)
                .unwrap()
                .unwrap();
            assert!((top - Vec3::Z).length() < 1e-14 && (bottom + Vec3::Z).length() < 1e-14);
            let mid = Point3::new(0.0, 24.0, lo + 0.5 * h);
            let s = m.body.regions().find(|r| r.is_solid()).unwrap().id();
            let got =
                scx_bodyq::classify_point(&m.body, mid, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
            assert_eq!(got, scx_bodyq::PointClass::In(s), "lo {lo}, seam {seam}");
        }
    }
}

#[test]
fn a_blocks_corners_and_edges_belong_to_their_faces_and_read_their_normals() {
    // The pin's `face_normal_at_vertex...` and `point_normals_use_trim...` on a 1 x 2 x 3 box:
    // each of the 8 corners is on exactly 3 faces (24 pairs of 48), and at each the face's
    // outward normal is its axis; a point on the x = 0 face has that face's normal alone, a
    // point past its edge has none, and a point that is not a number is refused.
    let m = block(&Frame::WORLD, [mm(1.0), mm(2.0), mm(3.0)], &doc()).unwrap();
    let stop = Stop::new();
    let faces = [
        (m.faces.bottom, Vec3::new(0.0, 0.0, -1.0)),
        (m.faces.top, Vec3::new(0.0, 0.0, 1.0)),
        (m.faces.sides[0], Vec3::new(0.0, -1.0, 0.0)),
        (m.faces.sides[1], Vec3::new(1.0, 0.0, 0.0)),
        (m.faces.sides[2], Vec3::new(0.0, 1.0, 0.0)),
        (m.faces.sides[3], Vec3::new(-1.0, 0.0, 0.0)),
    ];
    let (mut on, mut off) = (0, 0);
    for x in [0.0, 1.0] {
        for y in [0.0, 2.0] {
            for z in [0.0, 3.0] {
                let p = Point3::new(x, y, z);
                for (f, axis) in faces {
                    let held =
                        scx_bodyq::face_contains(&m.body, f, p, &mut Budget::unlimited(), &stop)
                            .unwrap();
                    // the face is on the corner exactly when the corner lies on its plane
                    let plane = match axis {
                        a if a.x != 0.0 => (p.x - if a.x > 0.0 { 1.0 } else { 0.0 }).abs() < 1e-12,
                        a if a.y != 0.0 => (p.y - if a.y > 0.0 { 2.0 } else { 0.0 }).abs() < 1e-12,
                        _ => (p.z - if axis.z > 0.0 { 3.0 } else { 0.0 }).abs() < 1e-12,
                    };
                    assert_eq!(held, plane, "{p:?} {f:?}");
                    if held {
                        let foot =
                            scx_bodyq::face_uv(&m.body, f, p, &mut Budget::unlimited(), &stop)
                                .unwrap();
                        let n = outward_normal(&m.body, f, foot.uv).unwrap().unwrap();
                        assert!((n - axis).length() < 1e-14, "{p:?} {f:?}: {n:?}");
                        on += 1;
                    } else {
                        off += 1;
                    }
                }
            }
        }
    }
    assert_eq!((on, off), (24, 24));
    // A point on the x = 0 face: that face and no other holds it, and past its edge none does.
    let p = Point3::new(0.0, 1.0, 1.5);
    let held: Vec<_> = faces
        .iter()
        .filter(|(f, _)| {
            scx_bodyq::face_contains(&m.body, *f, p, &mut Budget::unlimited(), &stop).unwrap()
        })
        .collect();
    assert_eq!(held.len(), 1);
    assert_eq!(held[0].1, Vec3::new(-1.0, 0.0, 0.0));
    let off_trim = Point3::new(0.0, 3.0, 1.5);
    assert!(faces.iter().all(|(f, _)| {
        !scx_bodyq::face_contains(&m.body, *f, off_trim, &mut Budget::unlimited(), &stop).unwrap()
    }));
    assert_eq!(
        scx_bodyq::face_contains(
            &m.body,
            m.faces.top,
            Point3::new(f64::NAN, 1.0, 1.5),
            &mut Budget::unlimited(),
            &stop
        ),
        Err(scx_bodyq::BodyqError::Refused(
            scx_bodyq::BodyqRefusal::NotFinite
        ))
    );
}
