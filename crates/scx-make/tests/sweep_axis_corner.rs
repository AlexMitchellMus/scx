// Written for solidcorex. Apache-2.0.
//! A profile corner on a turn's axis (the pin's #24715, solidcraft#24712): a hexagon whose top
//! corner touches the axis of the path's quarter turn, as the sketch solver leaves it (a hair
//! off) or exact, and a rectangle whose top side lies on the axis. Judged by Pappus (the area
//! times the way the centroid goes), the counts and a clean check.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{MakeError, Path, PathFrame, Piece, Shape, SweepFaces, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// solidcraft#24712's path moved by `s`: a line of 15 in y, a quarter turn of radius 20 about
/// x up to z = 20, a line of 15 in z.
fn line_turn_line(s: Vec3) -> Vec<Piece> {
    vec![
        Piece::Line {
            from: p3(0.0, 0.0, 0.0) + s,
            to: p3(0.0, 15.0, 0.0) + s,
        },
        Piece::Arc {
            centre: p3(0.0, 15.0, 20.0) + s,
            axis: UnitVec3::X,
            start: p3(0.0, 15.0, 0.0) + s,
            angle: FRAC_PI_2,
        },
        Piece::Line {
            from: p3(0.0, 35.0, 20.0) + s,
            to: p3(0.0, 35.0, 35.0) + s,
        },
    ]
}

/// The hexagon of solidcraft#24712, circumradius 20 in the plane y = 0 as (x, z): corners as
/// the sketch solver left them (up to 1.4e-10 off the exact ones), or exact.
fn hexagon(exact: bool) -> [[f64; 2]; 6] {
    if exact {
        let s = 10.0 * 3.0_f64.sqrt(); // 20 sin(pi / 3)
        [
            [s, -10.0],
            [s, 10.0],
            [0.0, 20.0],
            [-s, 10.0],
            [-s, -10.0],
            [0.0, -20.0],
        ]
    } else {
        [
            [17.320508075768473, -10.00000000013016],
            [17.320508075769897, 9.999999999991259],
            [2.320731563091557e-11, 20.000000000133557],
            [-17.320508075785835, 10.000000000098659],
            [-17.320508075828922, -10.00000000002355],
            [-6.130231604787143e-11, -20.00000000013283],
        ]
    }
}

/// The profile plane at `o` (on y = `o.y`) square to +y, its x axis +x: a profile point
/// (x, z) of the plane y = 0 lies at (x, -z) in it (its y axis is +y x +x = -z).
fn at(o: Point3) -> Frame {
    Frame::new(o, Vec3::Y, Vec3::X).unwrap()
}

/// The polygon of world (x, z) `corners` in the plane of [`at`], with holes.
fn polygon(corners: &[[f64; 2]], holes: Vec<Vec<Segment>>) -> Region {
    let p: Vec<Point2> = corners.iter().map(|&[x, z]| Point2::new(x, -z)).collect();
    let n = p.len();
    let segs = (0..n)
        .map(|i| Segment::line(p[i], p[(i + 1) % n]))
        .collect();
    Region::new(segs, holes, doc().resolution()).unwrap()
}

fn swept(profile: &Region, s: Vec3) -> Result<(Brep, SweepFaces), MakeError> {
    let path = Path::new(&line_turn_line(s), doc().resolution()).unwrap();
    let plane = at(Point3::ORIGIN + s);
    sweep(
        profile,
        &plane,
        &path,
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .map(|m| (m.body, m.faces))
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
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

/// `scx_check` at import scope: a clean solid.
fn checked(b: &Brep) {
    let d = doc();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The hexagon with a hole of diameter 22 about its centre.
fn holed_hexagon(corners: &[[f64; 2]; 6]) -> Region {
    let hole = vec![Segment::circle(Point2::ORIGIN, 11.0, Sense::Reversed)];
    polygon(corners, vec![hole])
}

/// The pin's `a_hexagon_touching_a_turns_axis_sweeps_along_line_turn_line` (#24715): the holed
/// hexagon along line, turn and line; the turn's axis (x through (0, 15, 20)) touches the top
/// corner. With the solver's corners (that one 1.3e-10 above the axis) as with exact ones, the
/// solid of `A 30 + A (20 - zc) pi / 2` (Pappus), area and centroid by the shoelace; 23 faces,
/// 27 vertices (that corner one vertex at both ends of the turn) and the pin's 48 edges (no
/// rail round the turn for the corner on its axis) with one more each for the two cones the
/// corner's sides sweep round the turn: the collapsed edge at each cone's apex, by which a
/// face's loop passes a pole here (50).
#[test]
fn a_hexagon_touching_a_turns_axis_sweeps_along_line_turn_line() {
    for exact in [true, false] {
        let corners = hexagon(exact);
        let (mut twice_area, mut moment) = (0.0, 0.0);
        for i in 0..6 {
            let (a, b) = (corners[i], corners[(i + 1) % 6]);
            let cross = a[0] * b[1] - b[0] * a[1];
            twice_area += cross;
            moment += cross * (a[1] + b[1]);
        }
        let hex = twice_area / 2.0;
        let zc_hex = moment / (3.0 * twice_area);
        let area = hex - PI * 121.0;
        let zc = hex * zc_hex / area;
        let want = area * 30.0 + area * (20.0 - zc) * FRAC_PI_2;
        let (b, _) = swept(&holed_hexagon(&corners), Vec3::ZERO)
            .unwrap_or_else(|e| panic!("exact corners {exact}: {e:?}"));
        checked(&b);
        assert_eq!(counts(&b), [23, 50, 27], "exact corners {exact}");
        let v = volume(&b);
        assert!(rel(v, want) < 1e-9, "exact corners {exact}: {v} vs {want}");
    }
}

/// The pin's `a_hexagon_touching_a_turns_axis_far_from_the_origin_sweeps` (#24715): the case a
/// million from the origin in x, y and z, the solver's corners: a clean solid of the counts it
/// has at the origin (50 edges: the pin's 48 and the two cones' collapsed apex edges).
#[test]
fn a_hexagon_touching_a_turns_axis_far_from_the_origin_sweeps() {
    let s = Vec3::new(1e6, 1e6, 1e6);
    let (b, _) = swept(&holed_hexagon(&hexagon(false)), s).unwrap();
    checked(&b);
    assert_eq!(counts(&b), [23, 50, 27]);
}

/// The pin's `a_side_square_to_a_turns_axis_ending_on_it_sweeps_a_quarter_disc` (#24715): a
/// 10 x (30 + d) rectangle, x 0 to 10 and z -10 to 20 + d, its top side on the turn's axis
/// (d = 0) or a hair past it (d = 1.3e-10): the solid of `A 30 + A (20 - zc) pi / 2`; 13 faces
/// (no wall round the turn for the top side), 25 edges and 14 vertices.
#[test]
fn a_side_square_to_a_turns_axis_ending_on_it_sweeps_a_quarter_disc() {
    for d in [0.0, 1.3e-10] {
        let top = 20.0 + d;
        let profile = polygon(
            &[[0.0, -10.0], [10.0, -10.0], [10.0, top], [0.0, top]],
            vec![],
        );
        let (b, _) = swept(&profile, Vec3::ZERO).unwrap_or_else(|e| panic!("d {d}: {e:?}"));
        checked(&b);
        assert_eq!(counts(&b), [13, 25, 14], "d {d}");
        let area = 10.0 * (top + 10.0);
        let zc = (top - 10.0) / 2.0;
        let want = area * 30.0 + area * (20.0 - zc) * FRAC_PI_2;
        let v = volume(&b);
        assert!(rel(v, want) < 1e-9, "d {d}: {v} vs {want}");
    }
}
