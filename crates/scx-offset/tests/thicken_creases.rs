// Written for solidcorex. Apache-2.0.
//! `thicken` of sheets creased between faces that are not both planes (row `PF1049`, the pin's
//! `thicken` through its general shell executive): the crease's image is where the two faces'
//! offsets meet in closed form (a line or a circle here), and its ends where that curve
//! crosses the wall plane at the rim. Each result is held to its closed-form volume, the check
//! (`Solid`) and equal record bytes on a second run.
//!
//! - a floor creased at right angles into a quarter cylinder standing on its edge: the
//!   offsets meet in a line along the cylinder's axis, each way (a cross-section of lines and
//!   arcs, integrated in closed form);
//! - a half disc creased into the half cylinder standing on its arc: the offsets meet in a
//!   half circle, each way (Pappus over half a turn of an L-shaped section).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Bound, face};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, Thicken, thicken};
use scx_planar::{Region, Segment};
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Surface};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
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

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8 * b.abs().max(1.0), "{a} != {b}");
}

fn thick(b: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    with_cx(|cx| thicken(b, how, Join::Extend, cx)).map(|d| d.body)
}

/// Holds a thicken to its volume, the check and a second run's bytes.
fn held(b: &Brep, how: Thicken, want: f64) {
    let made = thick(b, how).unwrap_or_else(|e| panic!("{e:?}"));
    close(vol(&made), want);
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    let again = thick(b, how).unwrap();
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&again).unwrap()
    );
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The face of `s` over a uv box (a cylinder's `u` is its arc length).
fn on_box(s: &Surface, u0: f64, v0: f64, u1: f64, v1: f64) -> Brep {
    let b = Bound::Box(Extent2d::from_bounds(u0, v0, u1, v1).unwrap());
    face(s, &b, &mut PlainCx::new().cx(&doc())).unwrap().body
}

fn region_sheet(f: Frame, segs: Vec<Segment>) -> Brep {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    scx_make::sheet(&[region], &f, &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn joined(parts: &[Brep]) -> Brep {
    let refs: Vec<&Brep> = parts.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

fn toward(q: [f64; 3], t: f64) -> Thicken {
    Thicken::Toward {
        point: Point3::new(q[0], q[1], q[2]),
        thickness: mm(t),
    }
}

fn cylinder(f: Frame, r: f64) -> Surface {
    Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap())
}

/// `int_a^b sqrt(r^2 - z^2) dz`.
fn under(r: f64, a: f64, b: f64) -> f64 {
    let f = |z: f64| z / 2.0 * (r * r - z * z).sqrt() + r * r / 2.0 * fmath::asin(z / r);
    f(b) - f(a)
}

/// The floor `x -10..0, y 0..8` at `z = 0`, creased at `x = 0` into the quarter cylinder of
/// radius 5 about the line `x = 5, z = 0` that rises from it to `(5, ., 5)`.
fn floor_and_quarter() -> Brep {
    let floor = region_sheet(
        frame([-10.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 8.0)),
            Segment::line(p(10.0, 8.0), p(0.0, 8.0)),
            Segment::line(p(0.0, 8.0), p(0.0, 0.0)),
        ],
    );
    let quarter = on_box(
        &cylinder(
            frame([5.0, 0.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]),
            5.0,
        ),
        0.0,
        0.0,
        5.0 * FRAC_PI_2,
        8.0,
    );
    joined(&[floor, quarter])
}

#[test]
fn a_floor_creased_into_a_quarter_cylinder_thickens_inside_its_corner() {
    // Up is the corner's inside: the floor's offset z = 1 meets the cylinder's of radius 6 at
    // x = 5 - sqrt 35. Section by height: z 0..1 from x = -10 to the radius 5 arc, z 1..5
    // between the arcs of radius 6 and 5, z 5..6 from the radius 6 arc to the wall x = 5.
    let section = 15.0 - under(5.0, 0.0, 1.0) + under(6.0, 1.0, 6.0) - under(5.0, 1.0, 5.0);
    held(
        &floor_and_quarter(),
        toward([-5.0, 4.0, 0.5], 1.0),
        8.0 * section,
    );
}

#[test]
fn a_floor_creased_into_a_quarter_cylinder_thickens_outside_its_corner() {
    // Down: the floor's offset z = -1 meets the cylinder's of radius 4 extended past the
    // crease, at x = 5 - sqrt 15. Section: z -1..0 from x = -10 to the radius 4 arc, z 0..4
    // between the arcs of radius 5 and 4, z 4..5 from the radius 5 arc to the wall.
    let section = 15.0 - under(4.0, -1.0, 0.0) + under(5.0, 0.0, 5.0) - under(4.0, 0.0, 4.0);
    held(
        &floor_and_quarter(),
        toward([-5.0, 4.0, -0.5], 1.0),
        8.0 * section,
    );
}

/// The half disc of radius 5 (`y >= 0`) at `z = 0`, creased along its arc into the half
/// cylinder that stands on it to `z = 6`.
fn half_cup() -> Brep {
    let disc = region_sheet(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        vec![
            Segment::line(p(-5.0, 0.0), p(5.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
        ],
    );
    let wall = on_box(
        &cylinder(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 5.0),
        0.0,
        0.0,
        5.0 * PI,
        6.0,
    );
    joined(&[disc, wall])
}

#[test]
fn a_half_disc_creased_into_its_standing_half_cylinder_thickens_each_way() {
    let (r, h) = (5.0, 6.0);
    // Inside: the section {r 0..5, z 0..1} with {r 4..5, z 1..6}, half a turn about z.
    let inside = r * r / 2.0 + (r * r - (r - 1.0) * (r - 1.0)) / 2.0 * (h - 1.0);
    held(&half_cup(), toward([0.0, 2.0, 0.5], 1.0), PI * inside);
    // Outside: {r 0..6, z -1..0} with {r 5..6, z 0..6}.
    let outside = (r + 1.0) * (r + 1.0) / 2.0 + ((r + 1.0) * (r + 1.0) - r * r) / 2.0 * h;
    held(&half_cup(), toward([0.0, 2.0, -0.5], 1.0), PI * outside);
}
