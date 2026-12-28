// Written for solidcorex. Apache-2.0.
// After solidcore's `cad-geom` (its tests of #33302, #36749, #37377, #37350, #38815, #33859).
//! What a panel has left beside a bend or a wall, and a panel cut by a plane, against plain values.

#![allow(clippy::unwrap_used, clippy::float_cmp)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Segment;
use scx_sheetmetal::{
    BendTangent, Outline, Rigid3, band_beside, cell_middles, flat_beside, panel_cut, slab_depths,
    square_cut,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn down() -> UnitVec2 {
    -UnitVec2::Y
}

/// An edge along x from 0 to 10, its panel above. A bend's line 3 up beside part of it leaves 3 of
/// flat, whichever way it runs; one below, past its end, slanted or on it leaves none.
#[test]
fn the_flat_between_an_edge_and_a_bend_beside_it() {
    let edge = [p(0.0, 0.0), p(10.0, 0.0)];
    let flat = |from, to| flat_beside(edge, [from, to], down());
    assert_eq!(flat(p(-5.0, 3.0), p(3.0, 3.0)), Some(3.0));
    assert_eq!(flat(p(12.0, 3.0), p(8.0, 3.0)), Some(3.0));
    assert_eq!(flat(p(2.0, -3.0), p(6.0, -3.0)), None);
    assert_eq!(flat(p(11.0, 3.0), p(15.0, 3.0)), None);
    assert_eq!(flat(p(-4.0, 3.0), p(0.0, 3.0)), None, "only its end");
    assert_eq!(flat(p(2.0, 3.0), p(6.0, 3.004)), None, "slanted");
    assert_eq!(flat(p(2.0, 0.0), p(6.0, 0.0)), None);
    assert_eq!(flat(p(2.0, 3.0), p(2.0, 3.0)), None);
    assert_eq!(flat(p(2.0, 3.0), p(f64::NAN, 3.0)), None);
    let none = [p(0.0, 0.0), p(0.0, 0.0)];
    assert_eq!(flat_beside(none, [p(2.0, 3.0), p(6.0, 3.0)], down()), None);
}

/// A bend over a slot folds away from the edge: its flat is on its far side, and it takes none of
/// the flat by the edge.
#[test]
fn a_bend_facing_away_leaves_the_edge_its_flat() {
    let edge = [p(0.0, 0.0), p(10.0, 0.0)];
    let line = [p(2.0, 3.0), p(6.0, 3.0)];
    assert_eq!(flat_beside(edge, line, down()), Some(3.0));
    assert_eq!(flat_beside(edge, line, UnitVec2::Y), None);
}

/// A bend's tangent along x from (0, 4) to (40, 4), the panel above. A run up from y = 0 is 4 in
/// the bend at its low end; one with the slope 3-4-5 is 5; one off the tangent's end, one along it
/// and one within the tolerance are not in it.
#[test]
fn a_run_into_a_bend_is_measured_along_the_run() {
    let bend = BendTangent {
        from: p(0.0, 4.0),
        along: UnitVec2::X,
        length: 40.0,
        inward: UnitVec2::Y,
    };
    let read = |a, b| bend.overruns([a, b], 1e-6);
    assert_eq!(read(p(0.0, 0.0), p(0.0, 30.0)), [4.0, 0.0]);
    assert_eq!(read(p(0.0, 30.0), p(0.0, 0.0)), [0.0, 4.0]);
    let [slanted, none] = read(p(0.0, 0.0), p(6.0, 8.0));
    assert!((slanted - 5.0).abs() < 1e-12 && none == 0.0, "{slanted}");
    assert_eq!(read(p(-1.0, 0.0), p(-1.0, 30.0)), [0.0; 2]);
    assert_eq!(read(p(41.0, 0.0), p(41.0, 30.0)), [0.0; 2]);
    assert_eq!(read(p(0.0, 30.0), p(40.0, 30.0)), [0.0; 2]);
    assert_eq!(read(p(0.0, 1.0), p(40.0, 1.0)), [0.0; 2], "along it");
    assert_eq!(read(p(0.0, 0.0), p(0.0, 3.0)), [0.0; 2], "never out of it");
    assert_eq!(read(p(0.0, 4.0 - 1e-7), p(0.0, 30.0)), [0.0; 2]);
    assert_eq!(read(p(0.0, 0.0), p(0.0, 0.0)), [0.0; 2]);
}

/// A slab 1.5 thick, 2 above a plane, wherever its point lies; turned over it runs back to 0.5; on
/// its side it has no depth.
#[test]
fn a_slab_over_a_plane_has_two_depths() {
    let plane = (Point3::new(5.0, -3.0, 2.0), UnitVec3::Z);
    let on = Point3::new(40.0, 7.0, 4.0);
    let depths = |up| slab_depths(plane, (on, up), 1.5);
    assert_eq!(depths(UnitVec3::Z), Some([2.0, 3.5]));
    assert_eq!(depths(-UnitVec3::Z), Some([2.0, 0.5]));
    assert_eq!(depths(UnitVec3::X), None);
}

/// Twice the area a polygon encloses, above 0 counter-clockwise.
fn twice(q: &[Point2; 4]) -> f64 {
    let next = q.iter().skip(1).chain(q.first());
    q.iter()
        .zip(next)
        .map(|(a, b)| a.to_vec().cross(b.to_vec()))
        .sum()
}

/// The stretch 2 to 5 of a line up from (1, 0), moved 4 to either side: 3 x 4 = 12,
/// counter-clockwise on both.
#[test]
fn a_band_beside_a_line_is_the_rectangle_on_that_side() {
    for (aside, x) in [(4.0, [1.0, 5.0]), (-4.0, [-3.0, 1.0])] {
        let q = band_beside(p(1.0, 0.0), UnitVec2::Y, [2.0, 5.0], Vec2::new(aside, 0.0));
        assert_eq!(twice(&q), 24.0, "{aside}");
        let on = |c: &Point2| x.contains(&c.x) && [2.0, 5.0].contains(&c.y);
        assert!(q.iter().all(on), "{q:?}");
    }
}

/// A box 4 by 1 in 4 by 1 cells, and one standing the other way in 2 by 1.
#[test]
fn a_box_in_cells_has_their_middles() {
    let over = |lo, hi, along, across| -> Vec<Point2> {
        cell_middles(Extent2d::hull([lo, hi]).unwrap(), along, across).collect()
    };
    let lying = over(p(1.0, 2.0), p(5.0, 3.0), 4, 1);
    assert_eq!(lying, [p(1.5, 2.5), p(2.5, 2.5), p(3.5, 2.5), p(4.5, 2.5)]);
    let standing = over(p(0.0, 0.0), p(1.0, 4.0), 2, 1);
    assert_eq!(standing, [p(0.5, 1.0), p(0.5, 3.0)]);
}

fn rectangle(lo: Point2, hi: Point2) -> Outline {
    let q = [lo, p(hi.x, lo.y), hi, p(lo.x, hi.y)];
    let next = q.iter().skip(1).chain(q.first());
    let sides = q
        .iter()
        .zip(next)
        .map(|(&start, &end)| Segment::Line { start, end });
    Outline::of_segments(sides.collect(), Vec::new()).unwrap()
}

/// The least and the greatest x of a mask, which reaches past y -20 and 20.
fn reach(mask: &[Point2; 4]) -> [f64; 2] {
    let of = |f: fn(f64, f64) -> f64, c: fn(&Point2) -> f64| mask.iter().map(c).reduce(f).unwrap();
    assert!(of(f64::min, |q| q.y) < -20.0 && of(f64::max, |q| q.y) > 20.0);
    [of(f64::min, |q| q.x), of(f64::max, |q| q.x)]
}

/// A 100 x 40 panel 2.5 thick about (25, 0). The plane x + z = 40 meets its skins at 15 and 12.5
/// of its own x: the positive side keeps x above 15, the other below 12.5, and 2.5 between is
/// lost. The plane turned over swaps the sides.
#[test]
fn a_slanted_plane_leaves_each_side_its_full_thickness() {
    let frame = Rigid3::frame(Point3::new(25.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let panel = rectangle(p(-50.0, -20.0), p(50.0, 20.0));
    let at = Point3::new(40.0, 0.0, 0.0);
    let normal = Vec3::new(1.0, 0.0, 1.0).normalized().unwrap();
    let cut = panel_cut(&frame, &panel, 2.5, (at, normal)).unwrap();
    let [ahead, behind] = cut.keep;
    assert!((reach(&ahead)[0] - 15.0).abs() < 1e-12);
    assert!((reach(&behind)[1] - 12.5).abs() < 1e-12);
    assert!(reach(&ahead)[1] > 50.0 && reach(&behind)[0] < -50.0);
    assert!((cut.lost - 2.5).abs() < 1e-12);
    assert!(twice(&ahead) > 0.0 && twice(&behind) > 0.0);
    let turned = panel_cut(&frame, &panel, 2.5, (at, -normal)).unwrap();
    assert!((reach(&turned.keep[0])[1] - 12.5).abs() < 1e-12);
    assert!((reach(&turned.keep[1])[0] - 15.0).abs() < 1e-12);
    assert!((turned.lost - 2.5).abs() < 1e-12);
}

/// A plane square to a panel loses nothing; one along it cuts nothing; one at 45 degrees 5 from
/// its end leaves the near side no full thickness of a sheet 6 thick.
#[test]
fn a_panel_cut_needs_full_thickness_on_both_sides() {
    let panel = rectangle(p(0.0, 0.0), p(100.0, 100.0));
    let at = Point3::new(5.0, 0.0, 0.0);
    let cut = |thick, normal| panel_cut(&Rigid3::IDENTITY, &panel, thick, (at, normal));
    assert_eq!(cut(5.0, UnitVec3::X).unwrap().lost, 0.0);
    assert_eq!(cut(5.0, UnitVec3::Z), None);
    let slanted = Vec3::new(FRAC_1_SQRT_2, 0.0, FRAC_1_SQRT_2)
        .normalized()
        .unwrap();
    assert!(cut(4.0, slanted).is_some());
    assert_eq!(cut(6.0, slanted), None);
}

/// A bend's line 30 long, along world y, cut at y = 17 where it starts at 5: 12 and 18, on this flat
/// and on one that has it from (0, 1) downward.
#[test]
fn a_square_cut_parts_a_line_and_its_stretches() {
    let frame = Rigid3::frame(Point3::ORIGIN, Vec3::Y, -Vec3::X).unwrap();
    let plane = (Point3::new(0.0, 17.0, 0.0), -UnitVec3::Y);
    let line = (p(5.0, 4.0), UnitVec2::X);
    let cut = square_cut(&frame, line, 30.0, plane).unwrap();
    assert!(cut.starts_ahead);
    assert_eq!([cut.before, cut.after], [12.0, 18.0]);
    assert_eq!(cut.point_on(line.0, line.1), p(17.0, 4.0));
    assert_eq!(cut.point_on(p(0.0, 1.0), down()), p(0.0, -11.0));
    assert_eq!(cut.parted([1.0, 28.0]), Some([[1.0, 12.0], [0.0, 16.0]]));
    assert_eq!(cut.parted([12.0, 29.0]), None);
    assert_eq!(square_cut(&frame, line, 12.0, plane), None, "at its end");
    let across = (line.0, UnitVec2::Y);
    assert_eq!(square_cut(&frame, across, 30.0, plane), None);
}

/// A line that crosses the edge has no flat beside it, whichever end it is given from; one that leans
/// within the limit has the flat of its nearer end, within the stretch beside the edge.
#[test]
fn a_leaning_line_has_the_flat_of_its_nearer_end() {
    let edge = [p(0.0, 0.0), p(1000.0, 0.0)];
    let both = |a, b| {
        [
            flat_beside(edge, [a, b], down()),
            flat_beside(edge, [b, a], down()),
        ]
    };
    let crossing = both(p(0.0, 0.0004), p(1000.0, -0.0004));
    assert_eq!(crossing, [None; 2]);
    for d in both(p(0.0, 0.0012), p(1000.0, 0.0004)) {
        assert!((d.unwrap() - 0.0004).abs() < 1e-12, "{d:?}");
    }
    // 0.0004 at x = 1000, 0 at x = 1500 and less than none past it.
    for d in both(p(0.0, 0.0012), p(2000.0, -0.0004)) {
        assert!((d.unwrap() - 0.0004).abs() < 1e-12, "{d:?}");
    }
}

/// A run 0.0002 in the bend at its start and as far out of it 1000 on is in it for 500, however flat; one
/// that ends on the tangent is in it to its end, and one that ends short of it never comes out.
#[test]
fn a_shallow_run_overruns_as_far_as_its_crossing() {
    let bend = BendTangent {
        from: p(0.0, 0.0),
        along: UnitVec2::X,
        length: 1000.0,
        inward: UnitVec2::Y,
    };
    let run = |a, b| bend.overruns([p(0.0, a), p(1000.0, b)], 1e-6);
    let [past, none] = run(-0.0002, 0.0002);
    assert!((past - 500.0).abs() < 1e-6 && none == 0.0, "{past}");
    let [none, past] = run(0.0002, -0.0002);
    assert!((past - 500.0).abs() < 1e-6 && none == 0.0, "{past}");
    let [past, none] = run(-0.0002, 0.0);
    assert!((past - 1000.0).abs() < 1e-6 && none == 0.0, "{past}");
    assert_eq!(run(-0.0002, -0.0001), [0.0; 2]);
}

/// The plane x + z = 0 through the origin and through (2^55, 0, -2^55), a panel's frame at (1, 0, 0): its
/// skins are met at x = -1 and -3.5. The same far point of x = 0 cuts a line from there square at -1.
#[test]
fn a_far_point_of_the_plane_cuts_the_panel_alike() {
    let frame = Rigid3::frame(Point3::new(1.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let panel = rectangle(p(-10.0, -10.0), p(10.0, 10.0));
    let normal = Vec3::new(1.0, 0.0, 1.0).normalized().unwrap();
    let far = 36_028_797_018_963_968.0;
    for at in [Point3::ORIGIN, Point3::new(far, 0.0, -far)] {
        let cut = panel_cut(&frame, &panel, 2.5, (at, normal)).unwrap();
        let ends = |mask: &[Point2; 4]| {
            let xs = mask.map(|q| q.x);
            [
                xs.into_iter().fold(f64::MAX, f64::min),
                xs.into_iter().fold(f64::MIN, f64::max),
            ]
        };
        assert!((ends(&cut.keep[0])[0] + 1.0).abs() < 1e-12, "{cut:?}");
        assert!((ends(&cut.keep[1])[1] + 3.5).abs() < 1e-12, "{cut:?}");
        assert!((cut.lost - 2.5).abs() < 1e-12, "{cut:?}");
    }
    let line = (p(0.0, 0.0), -UnitVec2::X);
    let square = square_cut(&frame, line, 5.0, (Point3::new(0.0, far, far), UnitVec3::X));
    assert_eq!(square.map(|c| [c.before, c.after]), Some([1.0, 4.0]));
}
