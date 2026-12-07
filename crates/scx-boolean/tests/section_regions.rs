// Written for solidcorex. Apache-2.0.
//! [`plane_section_regions`] and [`planar_faces_on`] (LP3-C) judged against closed forms:
//! a box with a through hole cut across the hole is a square less a disc, a cylinder cut at
//! a slant an ellipse of `pi r^2 / cos(theta)`, two lumps two regions, a box's caps its
//! faces on their planes with their outward normals. The pin's
//! `plane_section_and_faces_on_a_plane` box cases are ported as the box cases. No answer is
//! read from the pin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{
    BooleanError, BooleanOp, BooleanUnsupported, SectionUnsupported, boolean, planar_faces_on,
    plane_section_regions, section,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Place, Region, Segment, regions_overlap};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn plane(o: [f64; 3], n: [f64; 3]) -> Plane {
    Plane::new(frame(o, n))
}

fn cuboid(lo: [f64; 3], hi: [f64; 3], doc: Document) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo, [0.0, 0.0, 1.0]), size, &doc).unwrap().body
}

fn cyl(o: [f64; 3], r: f64, h: f64, doc: Document) -> Brep {
    cylinder(
        &frame(o, [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Length::from_mm(h),
        &doc,
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp, doc: Document) -> Brep {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, how, &mut cx).unwrap().body
}

fn regions(body: &Brep, by: &Plane, doc: Document) -> Result<Vec<Region>, BooleanError> {
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    plane_section_regions(body, by, &mut cx)
}

/// A 10 mm box with a through hole of radius 2 on its z axis at (5, 5).
fn holed(doc: Document) -> Brep {
    let b = cuboid([0.0; 3], [10.0; 3], doc);
    let c = cyl([5.0, 5.0, -1.0], 2.0, 12.0, doc);
    op(&b, &c, BooleanOp::Subtract, doc)
}

#[track_caller]
fn near(got: f64, want: f64, tol: f64) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{got} against {want}"
    );
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// A box with a through hole cut across the hole at z = 5: one region, the 10 mm square
/// less the disc of radius 2 (area 100 - 4 pi), its hole a whole circle about (5, 5) in the
/// plane's frame (x along world x, origin at the world origin).
#[test]
fn a_holed_box_cut_across_the_hole_is_an_annulus() {
    let doc = Document::default();
    let got = regions(&holed(doc), &plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]), doc).unwrap();
    assert_eq!(got.len(), 1);
    let r = &got[0];
    near(r.area(), 100.0 - 4.0 * PI, 1e-12);
    near(r.outer().signed_area(), 100.0, 1e-12);
    assert_eq!(r.holes().len(), 1);
    near(-r.holes()[0].signed_area(), 4.0 * PI, 1e-12);
    assert_eq!(r.classify(p(5.0, 5.0)).unwrap(), Place::Outside);
    assert_eq!(r.classify(p(1.0, 1.0)).unwrap(), Place::Inside);
    assert_eq!(r.classify(p(11.0, 5.0)).unwrap(), Place::Outside);
}

/// The same box cut along the hole's axis by x = 5: two 3 by 10 rectangles either side of
/// the bore, 60 in all, each sharing no area with the other.
#[test]
fn a_holed_box_cut_along_the_hole_is_two_strips() {
    let doc = Document::default();
    let got = regions(&holed(doc), &plane([5.0, 5.0, 5.0], [1.0, 0.0, 0.0]), doc).unwrap();
    assert_eq!(got.len(), 2);
    for r in &got {
        near(r.area(), 30.0, 1e-12);
        assert!(r.holes().is_empty());
    }
    let res = got[0].resolution();
    let overlap = regions_overlap(
        &got[0],
        &got[1],
        res,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert_eq!(overlap, Ok(false));
}

/// A cylinder of radius 1.5 cut through its wall only at a slant of 0.3 rad: an ellipse of
/// area pi r^2 / cos(theta), semi-axes r / cos(theta) and r, its boundary ellipse arcs.
#[test]
fn a_cylinder_cut_at_a_slant_is_an_ellipse() {
    let doc = Document::default();
    let r = 1.5;
    let theta = 0.3_f64;
    let n = [fmath::sin(theta), 0.0, fmath::cos(theta)];
    let got = regions(&cyl([0.0; 3], r, 4.0, doc), &plane([0.0, 0.0, 2.0], n), doc).unwrap();
    assert_eq!(got.len(), 1);
    let e = &got[0];
    near(e.area(), PI * r * r / fmath::cos(theta), 1e-9);
    assert!(e.holes().is_empty());
    assert!(
        e.outer()
            .segments()
            .iter()
            .all(|s| matches!(s, Segment::Ellipse { .. }))
    );
    for s in e.outer().segments() {
        let Segment::Ellipse { major, ratio, .. } = *s else {
            unreachable!()
        };
        let a = major.length();
        let (big, small) = if ratio < 1.0 {
            (a, a * ratio)
        } else {
            (a * ratio, a)
        };
        near(big, r / fmath::cos(theta), 1e-12);
        near(small, r, 1e-12);
    }
}

/// Two boxes apart, united into one body of two lumps: two squares.
#[test]
fn two_lumps_are_two_regions() {
    let doc = Document::default();
    let two = op(
        &cuboid([0.0; 3], [2.0; 3], doc),
        &cuboid([5.0, 0.0, 0.0], [8.0, 3.0, 2.0], doc),
        BooleanOp::Union,
        doc,
    );
    let got = regions(&two, &plane([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]), doc).unwrap();
    let mut areas: Vec<f64> = got.iter().map(Region::area).collect();
    areas.sort_by(f64::total_cmp);
    assert_eq!(areas.len(), 2);
    near(areas[0], 4.0, 1e-12);
    near(areas[1], 9.0, 1e-12);
}

/// A plane that misses, or only touches along a face's edge, bounds no area.
#[test]
fn a_miss_or_a_touch_has_no_regions() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [1.0; 3], doc);
    assert!(
        regions(&b, &plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]), doc)
            .unwrap()
            .is_empty()
    );
    let slant = [1.0, 0.0, 1.0];
    assert!(
        regions(&b, &plane([1.0, 0.0, 1.0], slant), doc)
            .unwrap()
            .is_empty()
    );
}

/// A sheet's section is a wire, which bounds nothing: refused by name.
#[test]
fn a_sheet_is_refused() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [10.0; 3], doc);
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let by = Surface::Plane(plane([5.0; 3], [1.0, 0.0, 0.0]));
    let square = section(&b, &by, &mut cx).unwrap().body;
    assert_eq!(
        regions(&square, &plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]), doc).err(),
        Some(BooleanError::Unsupported(BooleanUnsupported::Section(
            SectionUnsupported::SheetRegions
        )))
    );
}

/// The holed box's caps: at z = 10 the top face, outward +z, the square less the disc; at
/// z = 0 the bottom, outward -z; at z = 5 no face lies in the plane.
#[test]
fn a_holed_box_s_caps_are_its_faces_on_their_planes() {
    let doc = Document::default();
    let b = holed(doc);
    let top = planar_faces_on(&b, &plane([0.0, 0.0, 10.0], [0.0, 0.0, 1.0])).unwrap();
    assert_eq!(top.len(), 1);
    let out = top[0].outward.unwrap();
    near(out.z, 1.0, 1e-15);
    near(top[0].region.area(), 100.0 - 4.0 * PI, 1e-12);
    assert_eq!(top[0].region.holes().len(), 1);
    let bottom = planar_faces_on(&b, &plane([3.0, 3.0, 0.0], [0.0, 0.0, 1.0])).unwrap();
    assert_eq!(bottom.len(), 1);
    near(bottom[0].outward.unwrap().z, -1.0, 1e-15);
    near(bottom[0].region.area(), 100.0 - 4.0 * PI, 1e-12);
    assert!(
        planar_faces_on(&b, &plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]))
            .unwrap()
            .is_empty()
    );
    // a side face, x = 0, outward -x, 10 by 10 in the plane's frame
    let side = planar_faces_on(&b, &plane([0.0; 3], [1.0, 0.0, 0.0])).unwrap();
    assert_eq!(side.len(), 1);
    near(side[0].outward.unwrap().x, -1.0, 1e-15);
    near(side[0].region.area(), 100.0, 1e-12);
}

/// A sheet's face lies in its plane with material on neither side: no outward normal.
#[test]
fn a_sheet_s_face_has_no_outward_side() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [10.0; 3], doc);
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let by = plane([5.0; 3], [1.0, 0.0, 0.0]);
    let square = section(&b, &Surface::Plane(by), &mut cx).unwrap().body;
    let on = planar_faces_on(&square, &by).unwrap();
    assert_eq!(on.len(), 1);
    assert_eq!(on[0].outward, None);
    near(on[0].region.area(), 100.0, 1e-12);
}

/// The pin's `a_box_is_read_by_the_plane_through_its_top_and_a_plane_through_it`: a 20 by 10
/// by 5 box's top face lies in z = 5, outward +z, area 200; no face lies in z = 2, where the
/// section is one rectangle of area 200.
#[test]
fn a_box_is_read_by_the_plane_through_its_top_and_a_plane_through_it() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [20.0, 10.0, 5.0], doc);
    let top = planar_faces_on(&b, &plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0])).unwrap();
    assert_eq!(top.len(), 1);
    near(top[0].outward.unwrap().z, 1.0, 1e-15);
    near(top[0].region.area(), 200.0, 1e-12);
    let mid = plane([0.0, 0.0, 2.0], [0.0, 0.0, 1.0]);
    assert!(planar_faces_on(&b, &mid).unwrap().is_empty());
    let got = regions(&b, &mid, doc).unwrap();
    assert_eq!(got.len(), 1);
    near(got[0].area(), 200.0, 1e-12);
    assert!(got[0].holes().is_empty());
}

/// PF1373: a whole circle read from a body's closed circle edge starts at the edge's vertex,
/// as the pin's readers start a whole turn there, not at angle 0 of the plane's frame. A
/// cylinder whose frame is turned a quarter about z has its cap edges' vertex at `(0, r)`:
/// each cap reads as one circle seamed there, either way round.
#[test]
fn a_cap_s_circle_starts_at_its_edge_s_vertex() {
    let doc = Document::default();
    let turned = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let b = cylinder(&turned, Length::from_mm(3.0), Length::from_mm(4.0), &doc)
        .unwrap()
        .body;
    for z in [0.0, 4.0] {
        let on = planar_faces_on(&b, &plane([0.0, 0.0, z], [0.0, 0.0, 1.0])).unwrap();
        assert_eq!(on.len(), 1, "z = {z}");
        let [circle] = on[0].region.outer().segments() else {
            panic!("{:?}", on[0].region.outer())
        };
        assert!(matches!(circle, Segment::Circle { .. }), "{circle:?}");
        assert!(
            circle.start().distance(Point2::new(0.0, 3.0)) < 1e-12,
            "{circle:?}"
        );
        near(on[0].region.area(), 9.0 * PI, 1e-12);
    }
}

/// A plane through only a vertex of a box bounds no area; one through only an edge, with
/// the box on both sides of it, cuts the diagonal rectangle `1 x sqrt 2`, not an empty or
/// degenerate one, and lies in none of the box's faces.
#[test]
fn a_plane_through_a_vertex_or_along_an_edge_is_read_exactly() {
    let doc = Document::default();
    let b = cuboid([0.0; 3], [1.0; 3], doc);
    let s3 = 1.0 / f64::sqrt(3.0);
    let corner = plane([1.0, 1.0, 1.0], [s3, s3, s3]);
    assert!(regions(&b, &corner, doc).unwrap().is_empty());
    assert!(planar_faces_on(&b, &corner).unwrap().is_empty());
    // y = z holds the edge y = z = 0 and the far edge y = z = 1.
    let s2 = 1.0 / f64::sqrt(2.0);
    let diagonal = plane([0.0; 3], [0.0, s2, -s2]);
    let got = regions(&b, &diagonal, doc).unwrap();
    assert_eq!(got.len(), 1);
    near(got[0].area(), f64::sqrt(2.0), 1e-12);
    assert!(got[0].holes().is_empty());
    assert_eq!(got[0].outer().segments().len(), 4);
    assert!(planar_faces_on(&b, &diagonal).unwrap().is_empty());
}
