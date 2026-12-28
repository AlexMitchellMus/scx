// Written for solidcorex. Apache-2.0.
// After solidcore's `cad-geom` (`vec_geom.rs`, `sheet_crossing.rs`, `plane_geom.rs`, `loop_lines.rs`,
// `sketch.rs`; #33302, #36749, #37377, #37350, #38815).
//! What a panel has left beside a bend or a wall: the measures that tell, before anything is
//! folded, that two bends run through each other, that a hem runs on through a bend, or that two
//! panels lie on each other.
//!
//! | the pin's `cad_geom` | here |
//! |---|---|
//! | `vec_geom::parallel_inside(a, b, origin, dir, length, faces_left)` | [`flat_beside`], the flat's side given by its direction |
//! | `sheet_crossing::bend_end_overruns` | [`BendTangent::overruns`] |
//! | `plane_geom::slab_depths` | [`slab_depths`] |
//! | `loop_lines::band_beside` | [`band_beside`], its corners |
//! | `sketch::points_over` | [`cell_middles`] |

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3};

/// How near (mm) two lengths lie to count as one: the pin's `vec_geom::EPS`.
const NEAR: f64 = 1e-9;

/// The largest sine of the angle between two lines read as parallel in [`flat_beside`] (the
/// pin's own number).
const PARALLEL: f64 = 1e-6;

/// The largest sine of the angle between a slab and a plane it lies along in [`slab_depths`]
/// (the pin's own number).
const LEVEL: f64 = 1e-9;

/// How much flat (mm) lies between the straight edge `edge` and a bend's tangent line `line`
/// parallel to it, the bend's flat on the side `flat` points to. The panel is on the edge's left,
/// seen from its first end.
///
/// Of a line that leans within the limit, the least over the stretch where the two are beside
/// each other. `None` where they do not bound a flat between them: the line is not parallel to the
/// edge (a sine of 1e-6), lies on it or outside it or crosses it there, stands beside none of it, or
/// has its flat on its far side (a bend that folds away from the edge, as over a slot).
#[must_use]
pub fn flat_beside(edge: [Point2; 2], line: [Point2; 2], flat: UnitVec2) -> Option<f64> {
    let [a, b] = edge;
    let [from, to] = line;
    let (length, along) = (b - a).length_and_unit()?;
    let way = (to - from).normalized()?;
    let inward = along.perp();
    if way.cross(*along).abs() > PARALLEL || flat.dot(*inward) >= 0.0 {
        return None;
    }
    let [s, t] = [from, to].map(|p| (p - a).dot(*along));
    let [d, e] = [from, to].map(|p| (p - a).dot(*inward));
    let (first, last) = (s.min(t).max(0.0), s.max(t).min(length));
    let depth = |at: f64| d + (e - d) * ((at - s) / (t - s));
    let inside = depth(first).min(depth(last));
    (last - first > NEAR && inside > NEAR).then_some(inside)
}

/// The line a bend starts on in its panel: the panel is flat ahead of it and bends behind it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BendTangent {
    /// Its first end.
    pub from: Point2,
    /// The way it runs.
    pub along: UnitVec2,
    /// How long it is (mm).
    pub length: f64,
    /// The way into the panel, square to it.
    pub inward: UnitVec2,
}

impl BendTangent {
    /// How far (mm) each end of the straight run `run` lies past the tangent, into the bend,
    /// measured along the run; 0 for an end that does not, and for a run that crosses the
    /// tangent's line clear of the tangent itself. An end within `tolerance` (mm) of the
    /// tangent's line is on it.
    #[must_use]
    pub fn overruns(&self, run: [Point2; 2], tolerance: f64) -> [f64; 2] {
        let span = (run[1] - run[0]).length();
        // Each end's depth in the bend, and its station along the tangent.
        let read = |p: Point2| {
            let from = p - self.from;
            (-from.dot(*self.inward), from.dot(*self.along))
        };
        let past = |(depth, station): (f64, f64), (far, other): (f64, f64)| {
            // A run that stays in the bend never comes out; NaN is no overrun either.
            if !(depth > tolerance && far <= tolerance) {
                return 0.0;
            }
            let share = if far < 0.0 {
                depth / (depth - far)
            } else {
                1.0
            };
            let at = station + (other - station) * share;
            let on = (-tolerance..=self.length + tolerance).contains(&at);
            if on { span * share } else { 0.0 }
        };
        let [a, b] = run.map(read);
        [past(a, b), past(b, a)]
    }
}

/// How high the two faces of a flat slab lie over the plane through `at` square to `normal`:
/// first the face through `on`, then the one `thickness` further along `up`. `None` where the slab
/// leans from the plane (a sine above 1e-9).
#[must_use]
pub fn slab_depths(
    (at, normal): (Point3, UnitVec3),
    (on, up): (Point3, UnitVec3),
    thickness: f64,
) -> Option<[f64; 2]> {
    if normal.cross(*up).length() > LEVEL {
        return None;
    }
    let near = (on - at).dot(*normal);
    Some([near, near + thickness * up.dot(*normal)])
}

/// The corners, counter-clockwise, of the rectangle between a stretch of the line from `start`
/// along `way` (`stretch`, from and to) and the same stretch moved by `aside`.
#[must_use]
pub fn band_beside(start: Point2, way: UnitVec2, stretch: [f64; 2], aside: Vec2) -> [Point2; 4] {
    let [from, to] = stretch.map(|s| start + *way * s);
    if (to - from).cross(aside) >= 0.0 {
        [from, to, to + aside, from + aside]
    } else {
        [from + aside, to + aside, to, from]
    }
}

/// The middles of the cells of `region` cut into `along` by `across`, `along` of them its longer
/// way (its x where it is square), row by row along y in each column.
pub fn cell_middles(
    region: Extent2d,
    along: u32,
    across: u32,
) -> impl Iterator<Item = Point2> + use<> {
    let (lo, size) = (region.min(), region.max() - region.min());
    let [nx, ny] = if size.x >= size.y {
        [along, across]
    } else {
        [across, along]
    };
    let middle = |i: u32, n: u32| (f64::from(i) + 0.5) / f64::from(n);
    (0..nx).flat_map(move |i| {
        (0..ny).map(move |j| lo + Vec2::new(middle(i, nx) * size.x, middle(j, ny) * size.y))
    })
}
