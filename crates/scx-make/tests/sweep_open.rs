// Written for solidcorex. Apache-2.0.
// After SolidCraft's `crates/kernel/src/surfaces.rs` tests `sweep_sheet_areas`,
// `sweep_sheet_refuses_bad_input` and the open hexagon of `thicken_closed_bodies` (#2693), as
// the pin at 303f928276 carries them.
// Changes: the areas the application measured on meshes (within 2e-3) are held to their exact
// values here, the walls being exact; the open hexagon's frame stands on the path's start.
//! The open plain sweep of a chain (`KC-18`, SolidCraft's `sweep_sheet`): the walls alone as one
//! sheet, mitred in closed form at corners between lines.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{MakeError, Path, Piece, Refusal, SweepFaces, Unsupported, sweep_open};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Segment};

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The XY plane at the origin: the start of a path going up `+z`.
fn xy() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The chain through `points`, closed when the last is the first.
fn chain(points: &[[f64; 2]]) -> Polycurve {
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let segments = points
        .windows(2)
        .map(|w| Segment::line(at(w[0]), at(w[1])))
        .collect();
    Polycurve::new(segments, doc().resolution()).unwrap()
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

fn polyline(points: &[Point3]) -> Vec<Piece> {
    points.windows(2).map(|w| line(w[0], w[1])).collect()
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap()
}

#[track_caller]
fn swept(profile: &Polycurve, frame: &Frame, pieces: &[Piece]) -> (Brep, SweepFaces) {
    let m = sweep_open(
        profile,
        frame,
        &path(pieces),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let found = scx_check::check(&m.body, &mut PlainCx::new().cx(&doc()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Sheet);
    assert_eq!((m.faces.start, m.faces.end), (None, None));
    (m.body, m.faces)
}

fn refused(profile: &Polycurve, frame: &Frame, pieces: &[Piece]) -> MakeError {
    sweep_open(
        profile,
        frame,
        &path(pieces),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err()
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want, "{got} vs {want}");
}

/// Edges that bound something, and the free ones.
fn edges(b: &Brep) -> (usize, usize) {
    let edges = b
        .edges()
        .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed));
    let free = edges.clone().filter(|e| e.uses().len() == 1).count();
    (edges.count(), free)
}

/// The application's `sweep_sheet_areas`: a line along x swept up z, straight (length times
/// height), round a quarter turn (a quarter cylinder of radius 5 about an axis along x), along a
/// path with a corner (mitred walls, 10 times both legs), a closed square's four walls, a
/// polyline along z, and the polylines through a quarter circle.
#[test]
fn open_sweep_areas() {
    let line10 = chain(&[[0.0, 0.0], [10.0, 0.0]]);
    let up = line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    let (straight, f) = swept(&line10, &xy(), &[up]);
    near(area_of(&straight), 50.0, 1e-12);
    assert_eq!(f.walls.len(), 1);
    assert_eq!(edges(&straight), (4, 4));

    let bend = Piece::Arc {
        centre: p3(0.0, 5.0, 5.0),
        axis: (-Vec3::X).normalized().unwrap(),
        start: p3(0.0, 0.0, 5.0),
        angle: FRAC_PI_2,
    };
    let (smooth, _) = swept(&line10, &xy(), &[up, bend]);
    near(area_of(&smooth), 50.0 + 10.0 * 5.0 * FRAC_PI_2, 1e-12);

    let over = line(p3(0.0, 0.0, 5.0), p3(0.0, 5.0, 5.0));
    let (cornered, f) = swept(&line10, &xy(), &[up, over]);
    near(area_of(&cornered), 100.0, 1e-12);
    assert_eq!(cornered.faces().len(), 2);
    assert_eq!(f.walls.len(), 2);
    // the two walls share the mitre's edge, the line at the corner
    assert_eq!(edges(&cornered), (7, 6));

    let square = chain(&[[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0], [0.0, 0.0]]);
    let (walls, f) = swept(&square, &xy(), &[up]);
    assert_eq!(walls.faces().len(), 4);
    assert_eq!(f.walls[0][0].len(), 4);
    near(area_of(&walls), 80.0, 1e-12);

    // Ten collinear lines are one line: one wall.
    let pts: Vec<Point3> = (0..=10).map(|i| p3(0.0, 0.0, f64::from(i))).collect();
    let (tall, f) = swept(&line10, &xy(), &polyline(&pts));
    near(area_of(&tall), 100.0, 1e-12);
    assert_eq!(tall.faces().len(), 1);
    assert_eq!(f.walls.len(), 10);

    // A polyline through a quarter circle of radius 30 in the yz plane: a wall along each of
    // the 40 lines, mitred at each joint about the profile's line, so 10 times its length
    // exactly (the application held 10 x 15 pi within 2e-3).
    let arc: Vec<Point3> = (0..=40)
        .map(|i| {
            let t = f64::from(i) / 40.0 * FRAC_PI_2;
            p3(0.0, 30.0 * (1.0 - fmath::cos(t)), 30.0 * fmath::sin(t))
        })
        .collect();
    // The profile stands square to the first line (the application tilted it by half a step).
    let first = Frame::new(Point3::ORIGIN, arc[1] - arc[0], Vec3::X).unwrap();
    let (curved, _) = swept(&line10, &first, &polyline(&arc));
    assert_eq!(curved.faces().len(), 40, "a wall along each line");
    let length = 40.0 * 2.0 * 30.0 * fmath::sin(FRAC_PI_2 / 80.0);
    near(area_of(&curved), 10.0 * length, 1e-11);
    near(10.0 * length, 10.0 * 30.0 * FRAC_PI_2, 2e-3);

    // A bent chain along the same path: two walls along each line, sharing every seam: the
    // profile's two segments at each of the 41 points and its three vertices along each of
    // the 40 lines.
    let bent = chain(&[[0.0, 0.0], [10.0, 0.0], [10.0, 5.0]]);
    let (two, _) = swept(&bent, &first, &polyline(&arc));
    assert_eq!(two.faces().len(), 2 * 40);
    assert_eq!(
        edges(&two).0,
        2 * 41 + 3 * 40,
        "the walls share their seams"
    );
}

/// The open hexagon of the application's `thicken_closed_bodies` (#2693): five sides of a regular
/// hexagon of circumradius 10 centred 40 from the z axis, swept round the circle of radius 40: a
/// wall per side, closed round the path, each by Pappus its length times the turn of its middle.
#[test]
fn an_open_hexagon_round_a_circle_is_five_rings() {
    let r0 = 5.0 * 3.0_f64.sqrt();
    // In the frame at the path's start (40, 0, 0), its z along the path (+y), x out (+x).
    let start = p3(40.0, 0.0, 0.0);
    let frame = Frame::new(start, Vec3::Y, Vec3::X).unwrap();
    let hex = [
        [10.0, 0.0],
        [5.0, -r0],
        [-5.0, -r0],
        [-10.0, 0.0],
        [-5.0, r0],
        [5.0, r0],
    ];
    let open: Vec<[f64; 2]> = hex.to_vec();
    let round = Piece::Arc {
        centre: Point3::ORIGIN,
        axis: Vec3::Z.normalized().unwrap(),
        start,
        angle: TAU,
    };
    let (b, f) = swept(&chain(&open), &frame, &[round]);
    assert_eq!(b.faces().len(), 5);
    assert_eq!(f.walls[0][0].len(), 5);
    // every middle's distance from the axis: 40 plus the side's middle x
    let middles: f64 = open
        .windows(2)
        .map(|w| 40.0 + 0.5 * (w[0][0] + w[1][0]))
        .sum();
    near(area_of(&b), 10.0 * TAU * middles, 1e-11);
    // the chain's two ends each sweep a circle: the sheet's free boundary
    assert_eq!(edges(&b).1, 2);
}

/// The application's `sweep_sheet_refuses_bad_input`, as scx names each refusal; and a corner next
/// to an arc piece, whose mitre is no conic, is refused by name (the solid sweep takes it by its
/// runs' Booleans).
#[test]
fn bad_open_sweeps_are_refused() {
    let line10 = chain(&[[0.0, 0.0], [10.0, 0.0]]);
    let up = line(Point3::ORIGIN, p3(0.0, 0.0, 5.0));
    // A frame off the path's start, or tilted from its tangent.
    let off = Frame::new(p3(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap();
    assert!(matches!(
        refused(&line10, &off, &[up]),
        MakeError::Refused(Refusal::Placement { .. })
    ));
    let tilted = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.1, 1.0), Vec3::X).unwrap();
    assert!(matches!(
        refused(&line10, &tilted, &[up]),
        MakeError::Refused(Refusal::Placement { .. })
    ));
    // An arc piece whose axis the chain crosses.
    let tight = Piece::Arc {
        centre: p3(5.0, 0.0, 5.0),
        axis: Vec3::Y.normalized().unwrap(),
        start: p3(0.0, 0.0, 5.0),
        angle: PI / 3.0,
    };
    assert!(matches!(
        refused(&line10, &xy(), &[up, tight]),
        MakeError::Refused(Refusal::TightArc { piece: 1, .. })
    ));
    let over = line(p3(0.0, 0.0, 5.0), p3(0.0, 5.0, 5.0));
    // turning up +z from the over line's +y: a corner onto the arc
    let bend = Piece::Arc {
        centre: p3(0.0, 10.0, 5.0),
        axis: (-Vec3::X).normalized().unwrap(),
        start: p3(0.0, 5.0, 5.0),
        angle: FRAC_PI_2,
    };
    // Across a corner next to an arc piece, a chain off the corner's axis reaches the mitre
    // plane on the arc's walls on one side and on a line on the other: the two runs' cuts
    // are not one curve, and the corner is refused by name (KC-18 ruling, 12-06).
    let across = chain(&[[0.0, -1.0], [0.0, 1.0]]);
    assert_eq!(
        refused(&across, &xy(), &[up, over, bend]),
        MakeError::Unsupported(Unsupported::CornerOnArc { corner: 1 })
    );
}

/// The arc piece `r` 5 about `-x` through `(0, 5, 0)`: from the origin going up `+z`, a
/// quarter turn on to `(0, 5, 5)` going `+y`.
fn quarter() -> Piece {
    Piece::Arc {
        centre: p3(0.0, 5.0, 0.0),
        axis: (-Vec3::X).normalized().unwrap(),
        start: Point3::ORIGIN,
        angle: FRAC_PI_2,
    }
}

/// A corner next to an arc piece where the runs meet on one curve (module `sweep::cornered`,
/// "Sheets"): each run cut back to the mitre plane and the runs stitched into one sheet,
/// with no edge left open on the mitre.
///
/// - A chain along the corner's axis lies in the mitre plane: the quarter turn's wall
///   (Pappus: 2 times 5 pi / 2) and the line's (2 times 10), as in the application's
///   probe (which built 3 faces, 10 of 11 edges free, area 37.91: docs/12
///   `sheet-arc-corner-sewn-over`).
/// - Line, corner, then an arc piece, the chain again along the corner's axis (the corner
///   `bad_open_sweeps_are_refused` refused before KC-18 item 1): 50 + 50 + 10 times 5 pi / 2.
/// - A chain wholly behind the mitre plane of a corner after the arc (radii 6 to 7, the
///   leaving line skew, a right-angle turn): it reaches the plane on the leads alone, mitred
///   as lines are: the arc's wall (1 times 6.5 pi / 2), the line's (1 times 10) and both
///   leads' stretches to the plane, a point `r` out reaching it `r / sqrt 2` past the joint
///   on each side (`2 r / sqrt 2` over `r` from 1 to 2: `1.5 sqrt 2`).
#[test]
fn corners_next_to_arcs_where_the_runs_meet() {
    let skew = Vec3::new(1.0, 0.0, -1.0).normalized().unwrap().as_vec() * 10.0;
    let j = p3(0.0, 5.0, 5.0);
    let cases: [(Polycurve, Vec<Piece>, f64); 3] = [
        (
            chain(&[[-1.0, 0.0], [1.0, 0.0]]),
            vec![quarter(), line(j, p3(0.0, 5.0, 15.0))],
            2.0 * 5.0 * FRAC_PI_2 + 20.0,
        ),
        (
            chain(&[[0.0, 0.0], [10.0, 0.0]]),
            vec![
                line(Point3::ORIGIN, p3(0.0, 0.0, 5.0)),
                line(p3(0.0, 0.0, 5.0), p3(0.0, 5.0, 5.0)),
                Piece::Arc {
                    centre: p3(0.0, 10.0, 5.0),
                    axis: (-Vec3::X).normalized().unwrap(),
                    start: p3(0.0, 5.0, 5.0),
                    angle: FRAC_PI_2,
                },
            ],
            100.0 + 10.0 * 5.0 * FRAC_PI_2,
        ),
        (
            chain(&[[0.0, -1.0], [0.0, -2.0]]),
            vec![quarter(), line(j, j + skew)],
            6.5 * FRAC_PI_2 + 10.0 + 1.5 * SQRT_2,
        ),
    ];
    for (k, (profile, pieces, want)) in cases.iter().enumerate() {
        let (body, faces) = swept(profile, &xy(), pieces);
        near(area_of(&body), *want, 1e-9);
        // one sheet, each face sharing its edges with its neighbours: the free edges are the
        // chain's two ends' paths and the chain at the path's two ends
        let (all, free) = edges(&body);
        let faces_n = body.faces().len();
        assert_eq!(
            all - free,
            faces_n - 1,
            "case {k}: {all} edges, {free} free, {faces_n} faces"
        );
        assert_eq!(faces.walls.len(), pieces.len(), "case {k}");
    }
}
