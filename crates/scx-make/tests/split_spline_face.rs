// Written for solidcorex. Apache-2.0.
//! `split_faces` on a face of a NURBS surface, cut by four plane strips that end inside it,
//! each running corner to corner of a square, so together they cut a square out of the face
//! (the pin's `a_spline_sheet_is_cut_by_strips_inside_it`, `O/split/tests.rs:349`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::{nurbs_sheet, sheet};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn area(body: &Brep, face: FaceId) -> f64 {
    scx_mass::face_area(
        body.face(face).unwrap(),
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The pin's sheet: a cubic in x (z from the control polygon `(0,0) (13,-8) (27,8) (40,0)`)
/// extruded 40 along y, over its whole domain.
fn spline() -> (Brep, FaceId) {
    let curve = [[0.0, 0.0], [13.0, -8.0], [27.0, 8.0], [40.0, 0.0]];
    let points: Vec<[f64; 3]> = curve
        .iter()
        .flat_map(|&[x, z]| [[x, 0.0, z], [x, 40.0, z]])
        .collect();
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 40.0, 40.0]).unwrap();
    let s = NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap();
    let made = nurbs_sheet(s, None, &mut scx_brep::op::PlainCx::new().cx(&doc())).unwrap();
    (made.body, made.faces)
}

/// The strip standing on the line from `o` along the unit `d` (16 long), reaching from
/// z = -60 to 60, past the sheet: a plane sheet in the plane of `d` and z.
fn strip(o: [f64; 3], d: [f64; 3]) -> Brep {
    let d = Vec3::new(d[0], d[1], d[2]);
    let z = Vec3::new(0.0, 0.0, 1.0);
    // x along d, y along z: the normal is d x z.
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), d.cross(z), d).unwrap();
    let p = [[0.0, -60.0], [16.0, -60.0], [16.0, 60.0], [0.0, 60.0]];
    let segs = (0..4)
        .map(|i| Segment::line(Point2::from(p[i]), Point2::from(p[(i + 1) % 4])))
        .collect();
    let region = Region::new(segs, Vec::new(), doc().resolution()).unwrap();
    sheet(
        &[region],
        &frame,
        &mut scx_brep::op::PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn a_spline_sheet_is_cut_by_strips_inside_it() {
    let (body, face) = spline();
    let counts = |b: &Brep| [b.faces().len(), b.edges().len(), b.vertices().len()];
    assert_eq!(counts(&body), [1, 4, 4]);
    let whole = area(&body, face);
    let strips = [
        strip([12.0, 12.0, 0.0], [1.0, 0.0, 0.0]),
        strip([28.0, 12.0, 0.0], [0.0, 1.0, 0.0]),
        strip([28.0, 28.0, 0.0], [-1.0, 0.0, 0.0]),
        strip([12.0, 28.0, 0.0], [0.0, -1.0, 0.0]),
    ];
    let tools: Vec<Tool<'_>> = strips
        .iter()
        .map(|s| Tool::Sheet {
            sheet: s,
            facing: s.faces().next().unwrap().id(),
        })
        .collect();
    let (d, settings, stop) = (doc(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let done = split_faces(&body, &[face], &tools, &mut cx).expect("the strips cut the sheet");
    let checked = scx_check::check(&done.body, &mut cx, scx_check::Scope::Import).unwrap();
    assert_eq!(checked.class, scx_check::Class::Sheet, "{checked:?}");
    // The pin's counts: the square cut out is a second face, its four edges and corners new.
    assert_eq!(counts(&done.body), [2, 8, 8]);
    let pieces = done.changes.faces.split_of(face).unwrap().pieces.clone();
    assert_eq!(pieces.len(), 2);
    let got: f64 = pieces.iter().map(|&p| area(&done.body, p)).sum();
    assert!((got - whole).abs() <= 1e-9 * whole, "{got} against {whole}");
    // The square's piece lies over x, y in [12, 28]: its area is the surface's over that
    // square, so it is smaller than the rest's (the sheet is 40 by 40 in x, y).
    let mut areas: Vec<f64> = pieces.iter().map(|&p| area(&done.body, p)).collect();
    areas.sort_by(f64::total_cmp);
    assert!(areas[0] > 256.0 && areas[0] < areas[1], "{areas:?}");
}
