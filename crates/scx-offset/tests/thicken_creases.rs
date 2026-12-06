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
//! - a plate creased into a quarter of a torus's upper half: the offsets (a plane and a torus)
//!   have no closed-form meet, so the crease's image is the general intersector's traced
//!   branch, held to the volume of the slab-and-shell union integrated independently.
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
use scx_surface::{Cylinder, Surface, Torus};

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

/// The plate `x 4..16, z 0..5` in the plane `y = 0` less the half disc of radius 3 about
/// `(10, 0, 0)`, creased along that half circle into the quarter of the upper half of the torus
/// (major 10, minor 3, about `z`) that runs from it into `y > 0`. The plate's rims beside the
/// crease ends run along `z = 0`, as the torus's equators do, so both layers share the wall
/// plane `z = 0` there.
fn plate_and_tube() -> Brep {
    let plate = region_sheet(
        frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        vec![
            Segment::arc(p(10.0, 0.0), p(13.0, 0.0), p(7.0, 0.0), Sense::Forward),
            Segment::line(p(7.0, 0.0), p(4.0, 0.0)),
            Segment::line(p(4.0, 0.0), p(4.0, 5.0)),
            Segment::line(p(4.0, 5.0), p(16.0, 5.0)),
            Segment::line(p(16.0, 5.0), p(16.0, 0.0)),
            Segment::line(p(16.0, 0.0), p(13.0, 0.0)),
        ],
    );
    let torus = Surface::Torus(
        Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(10.0),
            mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    joined(&[plate, on_box(&torus, 0.0, 0.0, 0.25, 0.5)])
}

/// The torus shell `3..4` about its tube circle over a quarter turn, for `z >= 0`.
fn quarter_shell() -> f64 {
    // Pappus: the half annulus of area pi (16 - 9) / 2 at centroid radius 10 (it is centred on
    // the tube circle, so its centroid's radius is the major radius), over a quarter turn.
    PI * (16.0 - 9.0) / 2.0 * 10.0 * FRAC_PI_2
}

/// Composite Simpson's rule of `f` over `a..b` in `n` (even) steps.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let inner: f64 = (1..n)
        .map(|k| f64::from(if k % 2 == 1 { 4 } else { 2 }) * f(a + h * f64::from(k)))
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// The thickened plate-and-tube: the union of the plate's slab `S` (`y 0..1` over the plate)
/// less the tube's inside (`d < 3`, `d` the distance to the tube circle) and the torus shell
/// `T`, which is `|S| + |T| - |S n {d <= 4}|` (the slab lies in `x, y, z >= 0`, inside the
/// quarter turn). For each `y` and `z <= 4` the slab's `x` with `d <= 4` is the interval
/// `sqrt((10 -+ s)^2 - y^2)`, `s = sqrt(16 - z^2)`, which holds the half disc's cut-out
/// `10 -+ sqrt(9 - z^2)` and lies inside `4..16`; its length less the cut-out, integrated with
/// `z = 4 sin(t)`, is analytic in `t` and `y`.
fn plate_and_tube_inside() -> f64 {
    let rows = |y: f64| {
        simpson(
            |t: f64| {
                let s = 4.0 * fmath::cos(t);
                let x = |r: f64| (r * r - y * y).sqrt();
                (x(10.0 + s) - x(10.0 - s)) * s
            },
            0.0,
            FRAC_PI_2,
            512,
        )
    };
    let near = simpson(rows, 0.0, 1.0, 64) - PI * 9.0 / 2.0;
    let slab = 12.0 * 5.0 - PI * 9.0 / 2.0;
    slab + quarter_shell() - near
}

/// Where the plate's and the torus's offsets meet (`y = 1` and the tube of radius 4) there is
/// no closed form: the crease's image is the general intersector's traced branch, its ends
/// where it crosses the shared wall plane `z = 0`. The result is held to its volume (the
/// union of the plate's slab outside the tube and the torus's shell, integrated
/// independently), the check, a second run's bytes and a spline crease edge.
#[test]
fn a_plate_creased_into_a_torus_thickens_inside_its_corner_by_a_traced_meet() {
    let sheet = plate_and_tube();
    let how = toward([10.0, 0.5, 4.0], 1.0);
    let made = thick(&sheet, how).unwrap_or_else(|e| panic!("{e:?}"));
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    let again = thick(&sheet, how).unwrap();
    assert_eq!(
        scx_record::encode(&made).unwrap(),
        scx_record::encode(&again).unwrap()
    );
    let v = vol(&made);
    let want = plate_and_tube_inside();
    close(v, want);
    // A crease edge whose meet is traced: no line or circle among the result's edges joins
    // the two layers' offsets there.
    let traced = made
        .edges()
        .filter(|e| {
            matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Nurbs(_),
                    ..
                }
            )
        })
        .count();
    assert!(traced >= 1, "{traced}");
}
