// Written for solidcorex. Apache-2.0.
//! `split_faces` against closed forms where the pin's `split/tests.rs` reads the same cases:
//! the faces asked in any order are split the same (`a_face_list_out_of_id_order_splits_the_faces_asked`),
//! and a cylinder as the tool (`faces_by_a_cylinder`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, Tool, split_faces};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::block;

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn cube() -> Brep {
    let size = [10.0; 3].map(Length::from_mm);
    block(&Frame::WORLD, size, &Document::default())
        .unwrap()
        .body
}

fn cut(
    body: &Brep,
    faces: &[FaceId],
    tools: &[Tool<'_>],
) -> Result<Done<scx_boolean::NoItems>, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    split_faces(body, faces, tools, &mut cx)
}

/// The body passes the structure contract (closed, manifold, regions proved).
fn sound(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(b, &mut cx, scx_check::Contacts::Radial).unwrap();
}

fn area(b: &Brep, f: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(f).unwrap(),
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn all_faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// The areas of the pieces `f` became in `done`, ascending (the face itself if it was not split).
fn piece_areas(done: &Done<scx_boolean::NoItems>, f: FaceId) -> Vec<f64> {
    let pieces = done
        .changes
        .faces
        .split_of(f)
        .map_or_else(|| vec![f], |s| s.pieces.clone());
    let mut a: Vec<f64> = pieces.into_iter().map(|p| area(&done.body, p)).collect();
    a.sort_by(f64::total_cmp);
    a
}

fn same(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "pieces {got:?}, want {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() <= 1e-6 * w.max(1.0), "{got:?} vs {want:?}");
    }
}

/// The faces of a cube asked in id order and in reverse are split alike by the plane x = 5: the
/// four faces it crosses into halves of 50, the two ends whole, ten faces, volume 1000.
#[test]
fn the_faces_asked_in_any_order_are_split_alike() {
    let body = cube();
    let x = Surface::Plane(Plane::new(frame([5.0, 0.0, 0.0], [1.0, 0.0, 0.0])));
    let tools = [Tool::Surface(&x)];
    let forward = all_faces(&body);
    let mut backward = forward.clone();
    backward.reverse();
    let mut rotated = forward.clone();
    rotated.rotate_left(2);
    let done = cut(&body, &forward, &tools).unwrap();
    assert_eq!(done.body.faces().len(), 10);
    assert!((volume(&done.body) - 1000.0).abs() < 1e-6);
    for order in [&backward, &rotated] {
        let other = cut(&body, order, &tools).unwrap();
        assert_eq!(other.body.faces().len(), 10);
        assert!((volume(&other.body) - 1000.0).abs() < 1e-6);
        for &f in &forward {
            assert_eq!(piece_areas(&other, f).len(), piece_areas(&done, f).len());
            same(&piece_areas(&other, f), &piece_areas(&done, f));
        }
    }
    let halves = forward
        .iter()
        .filter(|&&f| piece_areas(&done, f).len() == 2)
        .count();
    assert_eq!(halves, 4);
    for &f in &forward {
        let a = piece_areas(&done, f);
        if a.len() == 2 {
            same(&a, &[50.0, 50.0]);
        } else {
            same(&a, &[100.0]);
        }
    }
}

/// A cylinder of radius 3 standing through the cube's top and bottom (axis z through (5, 5)):
/// each of those faces becomes a disc of 9 pi and the face around it, 100 - 9 pi; the four sides
/// and the volume are untouched, so the cube has 8 faces.
#[test]
fn a_cylinder_tool_splits_the_faces_it_crosses() {
    let body = cube();
    let tool = Surface::Cylinder(
        Cylinder::new(
            frame([5.0, 5.0, 0.0], [0.0, 0.0, 1.0]),
            Length::from_mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let all = all_faces(&body);
    let done = cut(&body, &all, &[Tool::Surface(&tool)]).unwrap();
    assert_eq!(done.body.faces().len(), 8);
    assert!((volume(&done.body) - 1000.0).abs() < 1e-6);
    let mut split = 0;
    for &f in &all {
        let a = piece_areas(&done, f);
        if a.len() == 2 {
            split += 1;
            same(&a, &[9.0 * PI, 100.0 - 9.0 * PI]);
        } else {
            same(&a, &[100.0]);
        }
    }
    assert_eq!(split, 2);
}

// ---------------------------------------------------------------------------------------
// Quadric tools (FX4): a cylinder, cone or sphere is one face of its own surface cut down to
// reach past the body. Every case below has a closed-form area for each piece.

fn cylinder_tool(o: [f64; 3], z: [f64; 3], r: f64, sense: Sense) -> Surface {
    Surface::Cylinder(Cylinder::new(frame(o, z), Length::from_mm(r), sense).unwrap())
}

/// Splits `all` faces of the cube by `tool` and checks: the face count, the volume, and for
/// every face either whole (area 100) or the listed pieces; `pieces` lists how many faces are
/// split and the sorted areas each gives.
fn check_cube(tool: &Surface, faces: usize, split: &[Vec<f64>]) {
    let body = cube();
    let all = all_faces(&body);
    let done = cut(&body, &all, &[Tool::Surface(tool)]).unwrap();
    assert_eq!(done.body.faces().len(), faces);
    sound(&done.body);
    assert!((volume(&done.body) - 1000.0).abs() < 1e-6);
    let mut got: Vec<Vec<f64>> = Vec::new();
    for &f in &all {
        let a = piece_areas(&done, f);
        if a.len() > 1 {
            got.push(a);
        } else {
            same(&a, &[100.0]);
        }
    }
    let mut want: Vec<Vec<f64>> = split.to_vec();
    for set in want.iter_mut().chain(got.iter_mut()) {
        set.sort_by(f64::total_cmp);
    }
    got.sort_by(|a, b| a[0].total_cmp(&b[0]));
    want.sort_by(|a, b| a[0].total_cmp(&b[0]));
    assert_eq!(got.len(), want.len(), "split faces {got:?}");
    for (g, w) in got.iter().zip(&want) {
        same(g, w);
    }
}

/// A cylinder of the other sense is the same set of points, so the same cut.
#[test]
fn a_reversed_cylinder_cuts_as_the_forward_one() {
    let tool = cylinder_tool([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], 3.0, Sense::Reversed);
    let piece = vec![9.0 * PI, 100.0 - 9.0 * PI];
    check_cube(&tool, 8, &[piece.clone(), piece]);
}

/// An axis tilted 30 degrees from the faces' normal through the cube's middle meets the top and
/// the bottom in ellipses of area pi r^2 / cos 30 (radius 1.5 keeps both clear of the sides).
#[test]
fn a_tilted_cylinder_cuts_ellipses() {
    let t = PI / 6.0;
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    let tool = cylinder_tool([5.0, 5.0, 5.0], [s, 0.0, c], 1.5, Sense::Forward);
    let e = PI * 2.25 / c;
    let piece = vec![e, 100.0 - e];
    check_cube(&tool, 8, &[piece.clone(), piece]);
}

/// A cylinder whose wall misses the cube leaves it as it was.
#[test]
fn a_cylinder_that_misses_the_body_cuts_nothing() {
    let body = cube();
    let tool = cylinder_tool([30.0, 5.0, 0.0], [0.0, 0.0, 1.0], 3.0, Sense::Forward);
    let done = cut(&body, &all_faces(&body), &[Tool::Surface(&tool)]).unwrap();
    assert_eq!(done.body.faces().len(), 6);
    assert!((volume(&done.body) - 1000.0).abs() < 1e-6);
}

/// A sphere of radius 6 about the cube's middle meets each face in a circle of radius
/// sqrt(36 - 25): a disc of 11 pi and the rest of the face, on all six.
#[test]
fn a_sphere_tool_cuts_a_disc_from_each_face() {
    let tool = Surface::Sphere(
        scx_surface::Sphere::new(
            frame([5.0, 5.0, 5.0], [0.0, 0.0, 1.0]),
            Length::from_mm(6.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let piece = vec![11.0 * PI, 100.0 - 11.0 * PI];
    check_cube(&tool, 12, &vec![piece; 6]);
}

fn cone_tool(o: [f64; 3], r: f64, half_angle: f64) -> Surface {
    Surface::Cone(
        scx_surface::Cone::new(
            frame(o, [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            half_angle,
            Sense::Forward,
        )
        .unwrap(),
    )
}

/// A cone narrowing up to its apex at z = 12 (radius 4 at z = 0) meets the bottom in a circle
/// of radius 4 and the top in one of radius 4 (12 - 10) / 12 = 2/3.
#[test]
fn a_cone_narrowing_upward_cuts_discs_by_its_radii() {
    let tool = cone_tool([5.0, 5.0, 0.0], 4.0, -fmath::atan(4.0 / 12.0));
    let (big, small) = (16.0 * PI, 4.0 * PI / 9.0);
    check_cube(
        &tool,
        8,
        &[vec![small, 100.0 - small], vec![big, 100.0 - big]],
    );
}

/// The same cone opening upward from an apex at z = -2: radius 4 at z = 10 and 2/3 at z = 0.
#[test]
fn a_cone_widening_upward_cuts_discs_by_its_radii() {
    let tool = cone_tool([5.0, 5.0, 10.0], 4.0, fmath::atan(4.0 / 12.0));
    let (big, small) = (16.0 * PI, 4.0 * PI / 9.0);
    check_cube(
        &tool,
        8,
        &[vec![small, 100.0 - small], vec![big, 100.0 - big]],
    );
}

/// Only the nappe the cone's domain holds is the tool: this cone's apex is above the cube and
/// it opens upward, so the nappe through the cube (the other one) is not met.
#[test]
fn a_cone_meets_only_its_own_nappe() {
    let body = cube();
    // Radius 4 at z = 20 widening up: the apex is at z = 8, inside the cube's height, and the
    // nappe above it widens past z = 10 to radius 2/3; the other nappe lies below the apex.
    let tool = cone_tool([5.0, 5.0, 20.0], 4.0, fmath::atan(4.0 / 12.0));
    let done = cut(&body, &all_faces(&body), &[Tool::Surface(&tool)]);
    // Apex at z = 8; nappe above: radius at z = 10 is 2/3 (one disc on the top); the other
    // nappe would also meet the bottom.
    let done = done.unwrap();
    assert_eq!(done.body.faces().len(), 7);
    let tops: Vec<Vec<f64>> = all_faces(&body)
        .into_iter()
        .map(|f| piece_areas(&done, f))
        .filter(|a| a.len() == 2)
        .collect();
    assert_eq!(tops.len(), 1);
    let small = 4.0 * PI / 9.0;
    same(&tops[0], &[small, 100.0 - small]);
}

/// A plane and a cylinder together: the plane x = 5 halves the cylinder's discs, so the top and
/// the bottom each become two half discs and two halves of the rest.
#[test]
fn a_plane_and_a_cylinder_cut_together() {
    let body = cube();
    let x = Surface::Plane(Plane::new(frame([5.0, 0.0, 0.0], [1.0, 0.0, 0.0])));
    let cyl = cylinder_tool([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], 3.0, Sense::Forward);
    let all = all_faces(&body);
    let done = cut(&body, &all, &[Tool::Surface(&x), Tool::Surface(&cyl)]).unwrap();
    assert!((volume(&done.body) - 1000.0).abs() < 1e-6);
    let half = 4.5 * PI;
    let rest = 50.0 - half;
    let mut four = 0;
    for &f in &all {
        let a = piece_areas(&done, f);
        if a.len() == 4 {
            four += 1;
            same(
                &a,
                &[
                    half.min(rest),
                    half.min(rest),
                    half.max(rest),
                    half.max(rest),
                ],
            );
        }
    }
    assert_eq!(four, 2);
}

/// A cylinder of radius 3 on the cube's edge x = y = 0: the top and the bottom each lose a
/// quarter disc of 9 pi / 4, and the two sides through the axis are cut along a ruling at 3
/// from the corner, into 30 and 70. The seam of the tool's wall lies in the side y = 0 (the
/// section there is the seam itself, an edge of the tool lying in the face).
#[test]
fn a_cylinder_on_the_cubes_edge_cuts_quarter_discs_and_the_two_sides() {
    let tool = cylinder_tool([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], 3.0, Sense::Forward);
    let quarter = 9.0 * PI / 4.0;
    let piece = vec![quarter, 100.0 - quarter];
    check_cube(
        &tool,
        10,
        &[piece.clone(), piece, vec![30.0, 70.0], vec![30.0, 70.0]],
    );
}

/// A cylinder of radius 5 about the cube's axis touches each side along a ruling: the sides
/// are cut in two halves along it, and the top and bottom each become the disc of 25 pi and
/// four corners of 25 - 25 pi / 4. The seam lies in the side x = 10, on the tangent ruling.
#[test]
fn a_cylinder_tangent_to_the_four_sides_cuts_them_in_halves() {
    let tool = cylinder_tool([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], 5.0, Sense::Forward);
    let corner = 25.0 - 25.0 * PI / 4.0;
    let end = vec![corner, corner, corner, corner, 25.0 * PI];
    check_cube(
        &tool,
        18,
        &[
            end.clone(),
            end,
            vec![50.0, 50.0],
            vec![50.0, 50.0],
            vec![50.0, 50.0],
            vec![50.0, 50.0],
        ],
    );
}

/// A sphere of radius 6 about the middle of a bar of radius 4 and height 10 meets the ends in
/// circles of radius sqrt(11) and the wall at z = 5 +- sqrt(20): each end a disc of 11 pi and
/// an annulus of 5 pi; the wall two caps of 2 pi 4 (5 - sqrt(20)) and the band between.
#[test]
fn a_sphere_cuts_the_faces_of_a_bar() {
    let doc = Document::default();
    let body = scx_testkit::bodies::made::cylinder(
        &Frame::WORLD,
        Length::from_mm(4.0),
        Length::from_mm(10.0),
        &doc,
    )
    .unwrap()
    .body;
    let tool = Surface::Sphere(
        scx_surface::Sphere::new(
            frame([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]),
            Length::from_mm(6.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let all = all_faces(&body);
    let done = cut(&body, &all, &[Tool::Surface(&tool)]).unwrap();
    assert_eq!(done.body.faces().len(), 7);
    sound(&done.body);
    assert!((volume(&done.body) - 40.0 * PI * 4.0).abs() < 1e-6);
    let dz = 20f64.sqrt();
    let cap = 2.0 * PI * 4.0 * (5.0 - dz);
    let band = 2.0 * PI * 4.0 * 2.0 * dz;
    let mut sets: Vec<Vec<f64>> = all.iter().map(|&f| piece_areas(&done, f)).collect();
    sets.sort_by(|a, b| a.len().cmp(&b.len()).then(a[0].total_cmp(&b[0])));
    same(&sets[0], &[5.0 * PI, 11.0 * PI]);
    same(&sets[1], &[5.0 * PI, 11.0 * PI]);
    same(&sets[2], &[cap, cap, band]);
}
