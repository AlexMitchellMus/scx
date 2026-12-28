// Written for solidcorex. Apache-2.0.
//! The starts of the sampled foot ([`super::sampled_invert`], row PF3677): the pin's global
//! point solve's guesses (`SurfPtGlobalSolver`, `surface_point_solve::p1` and `p2`), in its
//! order, on scx's surface and its [`PatchTree`].
//!
//! - **Rough guess** (`FindRoughGuess`): the nearest point of the control net's triangles,
//!   two to each cell (`FindPolygonTriangleGuess`), placed in the parameters by the Greville
//!   abscissae of the cell's corners. Where the net may lie far from the surface (rational,
//!   or not [`well_behaved`] somewhere: [`NetShape`]), and the triangle and the surface are
//!   not both within a hundredth of the net's spacing of the query, the nearer on the
//!   surface of that guess and one from the nearest control point refined along its legs
//!   (`FindPolygonGuess`), then the nearer of that and a 7 x 7, 5 x 5, 3 x 3 grid search
//!   (`RefinePatchByGrid`, each grid point also stepped once or twice in the tangent plane,
//!   `CheckBadGuessStride`).
//! - **Refined** (`RefineGuess`): up to three tangent-plane steps, each at most a tenth of
//!   the domain.
//! - **Retry** (`SolvePointBody`): where Newton from it ends off a stationary point or on a
//!   local maximum (`IsLocalMax`), three grids about the rough guess's control point
//!   (`RefineGuessByGrid`) and Newton again.
//! - **Further starts** (`nearer_net_minimum`, #22991): where the foot lies off the
//!   surface by more than the tolerance, a start in each local minimum of the cells'
//!   distances, nearest first, at most [`MAX_NET_STARTS`], each refined and run by Newton.
//!   On a net of [`PRUNED_NET`] points or more only the cells of patches whose box lies
//!   nearer than the foot less the tolerance are measured (the pin's `cells_within` boxes
//!   blocks of 16 spans; the tree's patches are finer).
//!
//! The nearest cell is found over the tree, nearer box first, a box dropped when farther
//! than the best cell (the pin's `CellIndex`, the same answer as its scan: ties go to the
//! first cell in row-major order). Every constant is the pin's, named where it is used. Not
//! ported: the pin's seam choices (`CheckGuessForSeams`, `CheckSeams`), which pick the side
//! of a closed seam a guess starts on; the foot's place against the domain is
//! [`super::sampled_invert`]'s.
//!
//! One unit of the budget for each surface evaluation, each tree node tested and each patch
//! (or row of a small net) whose cells are measured; the stop flag is polled with each.

use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::line::segment_point_distance;
use scx_num::tol::is_zero;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::patch_tree::{NetShape, PatchTree};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{ABOVE, Halt, Search};

/// The most further starts (the pin's `MAX_NET_STARTS`, `surface_point_solve::p1`, #22991).
pub(super) const MAX_NET_STARTS: usize = 8;

/// The control points of a net from which its cells are found through the tree and its
/// further starts pruned (the pin's `PRUNED_NET` and its `CellIndex` threshold, 256).
const PRUNED_NET: usize = 256;

/// The pin's `EFF_ZERO`.
const EFF_ZERO: f64 = 1e-12;

/// The pin's `EFF_ZERO_SQRT`.
const EFF_ZERO_SQRT: f64 = 1e-6;

/// The pin's `BIG_DOUBLE`: a distance not computed.
const BIG_DOUBLE: f64 = 1e20;

/// The cell found nearest and where on it (the pin's `CellHit`).
#[derive(Debug, Clone, Copy)]
struct Hit {
    cell: (usize, usize),
    distance: f64,
    local: (f64, f64),
}

/// The surface's control net as the guesses read it.
pub(super) struct Net<'a> {
    n: &'a NurbsSurface<3>,
    tree: &'a PatchTree<3>,
    rows: usize,
    cols: usize,
    /// The first knot of each span of positive length, each direction.
    spans: [Vec<usize>; 2],
    degrees: [usize; 2],
}

fn p3(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

/// `(a, b)` with `a x + b y` nearest `c` (the pin's `vec_lin_comb_two_vectors`,
/// `geom_utility::p1`): `None` where the normal equations are singular to its `EFF_ZERO`.
fn lin_comb(x: Vec3, y: Vec3, c: Vec3) -> Option<Vec2> {
    let (a00, a01, a11) = (x.dot(x), x.dot(y), y.dot(y));
    let det = a00 * a11 - a01 * a01;
    let (b0, b1) = (x.dot(c), y.dot(c));
    let n0 = b0 * a11 - b1 * a01;
    let n1 = a00 * b1 - a01 * b0;
    if det == 0.0 || det.abs() < n0.abs() * EFF_ZERO || det.abs() < n1.abs() * EFF_ZERO {
        return None;
    }
    Some(Vec2::new(n0 / det, n1 / det))
}

/// The distance from `t` to the triangle `(p0, p1, p2)` and the place of the point taken,
/// `(u, v)` along the edges from `p0` (the pin's `triangle_point_distance`,
/// `geom_utility::p2`): a parameter below 0 clamps both into `[0, 1]`, a sum past 1 drops to
/// the far edge; a flat triangle answers its nearer edge from `p0`. The point is always on
/// the triangle, so no nearer than the triangle's box.
fn triangle(p0: Point3, p1: Point3, p2: Point3, t: Point3) -> (f64, f64, f64) {
    let (x, y) = (p1 - p0, p2 - p0);
    let Some(uv) = lin_comb(x, y, t - p0) else {
        let (d1, u) = segment_point_distance(p0, p1, t);
        let (d2, v) = segment_point_distance(p0, p2, t);
        return if d1 <= d2 { (d1, u, v) } else { (d2, u, v) };
    };
    let (mut u, mut v) = (uv.x, uv.y);
    if u <= 0.0 || v <= 0.0 {
        u = u.clamp(0.0, 1.0);
        v = v.clamp(0.0, 1.0);
    } else if u + v > 1.0 {
        let (_, s) = segment_point_distance(p1, p2, t);
        v = s;
        u = 1.0 - v;
    }
    let closest = p0 + x * u + y * v;
    (t.distance(closest), u, v)
}

impl<'a> Net<'a> {
    pub(super) fn new(n: &'a NurbsSurface<3>) -> Self {
        let (rows, cols) = (n.points().nrows(), n.points().ncols());
        let degrees = [n.degree(ParamAxis::U), n.degree(ParamAxis::V)];
        Self {
            n,
            tree: n.patch_tree(),
            rows,
            cols,
            spans: [
                n.knot_vector(ParamAxis::U).span_indices().collect(),
                n.knot_vector(ParamAxis::V).span_indices().collect(),
            ],
            degrees,
        }
    }

    fn point(&self, i: usize, j: usize) -> Point3 {
        self.n
            .points()
            .get(i, j)
            .map_or(Point3::new(f64::NAN, f64::NAN, f64::NAN), |&a| p3(a))
    }

    /// The Greville abscissa of point `index` along `axis` (the pin's
    /// `BSplineSurface::greville_abscissa`): the first knot for the first point, the last for
    /// the last, else the mean of the `degree` knots after `index`.
    fn greville(&self, axis: ParamAxis, index: usize) -> f64 {
        let (count, k) = match axis {
            ParamAxis::U => (self.rows, 0),
            ParamAxis::V => (self.cols, 1),
        };
        let knots = self.n.knots(axis);
        let nan = f64::NAN;
        if index < 1 {
            return knots.first().copied().unwrap_or(nan);
        }
        if index + 1 >= count {
            return knots.last().copied().unwrap_or(nan);
        }
        let deg = self.degrees.get(k).copied().unwrap_or(0);
        let window = knots.get(index + 1..=index + deg).unwrap_or_default();
        window.iter().sum::<f64>() / deg as f64
    }

    /// The pin's `triangles_dist`: the nearer of cell `(i, j)`'s two triangles,
    /// `[i j] [i+1 j] [i j+1]` and `[i+1 j+1] [i j+1] [i+1 j]`, and the place on the cell.
    fn cell(&self, q: Point3, i: usize, j: usize) -> (f64, f64, f64) {
        let (p00, p10) = (self.point(i, j), self.point(i + 1, j));
        let (p01, p11) = (self.point(i, j + 1), self.point(i + 1, j + 1));
        let d1 = triangle(p00, p10, p01, q);
        let d2 = triangle(p11, p01, p10, q);
        if d1.0 <= d2.0 {
            d1
        } else {
            (d2.0, 1.0 - d2.1, 1.0 - d2.2)
        }
    }

    /// The uv of `local` across cell `cell` (the pin's `cell_guess`).
    fn cell_guess(&self, (i, j): (usize, usize), local: (f64, f64)) -> Point2 {
        let mut uv = Point2::new(
            self.greville(ParamAxis::U, i),
            self.greville(ParamAxis::V, j),
        );
        if local.0 > EFF_ZERO_SQRT && i + 1 < self.rows {
            uv.x += local.0 * (self.greville(ParamAxis::U, i + 1) - uv.x);
        }
        if local.1 > EFF_ZERO_SQRT && j + 1 < self.cols {
            uv.y += local.1 * (self.greville(ParamAxis::V, j + 1) - uv.y);
        }
        uv
    }

    /// Whether every cell is in some patch: the spans start at the degree and end at the
    /// last point, so the patches' cells cover the net and the tree may find cells.
    fn tree_covers(&self) -> bool {
        let [us, vs] = &self.spans;
        us.first() == Some(&self.degrees[0])
            && vs.first() == Some(&self.degrees[1])
            && us.last() == Some(&(self.rows - 1))
            && vs.last() == Some(&(self.cols - 1))
            && !self.tree.nodes().is_empty()
    }

    /// The cells patch `[su, sv]` owns: each cell lies in the patches of the spans after it
    /// up to `degree` on, and goes to the first.
    fn owned(&self, [su, sv]: [usize; 2]) -> (core::ops::Range<usize>, core::ops::Range<usize>) {
        let own = |spans: &[usize], s: usize, p: usize| {
            let k = spans.partition_point(|&x| x < s);
            let from = match k.checked_sub(1).and_then(|k| spans.get(k)) {
                Some(&prev) => prev.max(s.saturating_sub(p)),
                None => s.saturating_sub(p),
            };
            from..s
        };
        (
            own(&self.spans[0], su, self.degrees[0]),
            own(&self.spans[1], sv, self.degrees[1]),
        )
    }

    /// The cells patch `[su, sv]` lies over: `[su - p, su - 1] x [sv - q, sv - 1]`.
    fn over(&self, [su, sv]: [usize; 2]) -> (core::ops::Range<usize>, core::ops::Range<usize>) {
        (
            su.saturating_sub(self.degrees[0])..su,
            sv.saturating_sub(self.degrees[1])..sv,
        )
    }

    fn shape(&self) -> NetShape {
        self.n.net_shape()
    }

    fn big(&self) -> bool {
        self.rows.saturating_mul(self.cols) >= PRUNED_NET
    }
}

/// The largest gap along one axis from `q` to the box, less the pin's `CellIndex` pad
/// (`128 eps` of the box's largest coordinate, for the rounding of a triangle's point): a
/// lower bound of the distance from `q` to anything in the box.
fn box_lower(lo: &[f64; 3], hi: &[f64; 3], q: Point3) -> f64 {
    let scale = lo.iter().chain(hi).fold(1.0_f64, |m, x| m.max(x.abs()));
    let pad = 128.0 * f64::EPSILON * scale;
    let mut gap = 0.0_f64;
    for ((&l, &h), x) in lo.iter().zip(hi).zip([q.x, q.y, q.z]) {
        gap = gap.max(l - pad - x).max(x - h - pad);
    }
    gap
}

/// Whether the query is in the range the pin's `CellIndex` takes (`indexable`).
fn indexable(q: Point3) -> bool {
    [q.x, q.y, q.z].iter().all(|x| x.abs() <= 1.0e12)
}

/// A better hit: nearer, or as near and earlier in row-major order (the pin's tie rule).
fn better(distance: f64, cell: (usize, usize), best: &Hit) -> bool {
    distance < best.distance
        || (distance == best.distance && distance < BIG_DOUBLE && cell < best.cell)
}

/// The cell nearest `q` (the pin's `scan_control_cells`, or its `CellIndex::nearest` on a
/// net of [`PRUNED_NET`] points: the same answer).
fn nearest_cell(net: &Net<'_>, search: &Search<'_>, budget: &mut Budget) -> Result<Hit, Halt> {
    let q = search.q;
    let mut best = Hit {
        cell: (0, 0),
        distance: BIG_DOUBLE,
        local: (-1.0, -1.0),
    };
    if net.big() && indexable(q) && net.tree_covers() {
        walk_cells(net, search, 0, &mut best, budget)?;
        return Ok(best);
    }
    for i in 0..net.rows.saturating_sub(1) {
        search.tick(budget)?;
        for j in 0..net.cols.saturating_sub(1) {
            let (d, lu, lv) = net.cell(q, i, j);
            if d < best.distance {
                best = Hit {
                    cell: (i, j),
                    distance: d,
                    local: (lu, lv),
                };
            }
        }
    }
    Ok(best)
}

/// [`nearest_cell`] below tree node `node`, nearer box first, a box dropped when farther
/// than the best cell (the pin's `CellIndex` margin, `16 eps` of it).
fn walk_cells(
    net: &Net<'_>,
    search: &Search<'_>,
    node: usize,
    best: &mut Hit,
    budget: &mut Budget,
) -> Result<(), Halt> {
    search.tick(budget)?;
    let q = search.q;
    let slack = 1.0 + 16.0 * f64::EPSILON;
    let Some(nd) = net.tree.nodes().get(node) else {
        return Ok(());
    };
    let bound = |b: &scx_nurbs::span_tree::SpanBox<3>| box_lower(&b.lo, &b.hi, q);
    if bound(&nd.bounds.bbox) > best.distance * slack {
        return Ok(());
    }
    if let Some([a, b]) = nd.halves {
        let la = net
            .tree
            .nodes()
            .get(a)
            .map_or(f64::INFINITY, |n| bound(&n.bounds.bbox));
        let lb = net
            .tree
            .nodes()
            .get(b)
            .map_or(f64::INFINITY, |n| bound(&n.bounds.bbox));
        let order = if lb < la { [b, a] } else { [a, b] };
        for half in order {
            walk_cells(net, search, half, best, budget)?;
        }
        return Ok(());
    }
    for at in nd.run.clone() {
        let (Some(&patch), Some(pb)) = (net.tree.patches().get(at), net.tree.patch_boxes().get(at))
        else {
            continue;
        };
        if bound(&pb.bbox) > best.distance * slack {
            continue;
        }
        search.tick(budget)?;
        let (iu, iv) = net.owned(patch);
        for i in iu {
            for j in iv.clone() {
                let (d, lu, lv) = net.cell(q, i, j);
                if better(d, (i, j), best) {
                    *best = Hit {
                        cell: (i, j),
                        distance: d,
                        local: (lu, lv),
                    };
                }
            }
        }
    }
    Ok(())
}

/// The distance from the query to the surface at `uv`, [`BIG_DOUBLE`] where it cannot be
/// evaluated (the pin's `calc_func_val` for a minimize). One unit.
fn func(search: &Search<'_>, uv: Point2, budget: &mut Budget) -> Result<f64, Halt> {
    search.tick(budget)?;
    Ok(search.eval_sq(uv).map_or(BIG_DOUBLE, f64::sqrt))
}

/// The point and first partials at `uv`. One unit.
fn first(search: &Search<'_>, uv: Point2, budget: &mut Budget) -> Result<Option<[Vec3; 3]>, Halt> {
    search.tick(budget)?;
    let Ok(j) = search.surface.jet::<1>(uv.to_array(), ABOVE) else {
        return Ok(None);
    };
    let v = |i, k| j.get(i, k).map(|a| Vec3::new(a[0], a[1], a[2]));
    Ok(match (v(0, 0), v(1, 0), v(0, 1)) {
        (Some(s), Some(su), Some(sv)) => Some([s, su, sv]),
        _ => None,
    })
}

/// The pin's `find_rough_guess` and its `find_polygon_guess`: the rough guess and the
/// control point it is of. `tol` is the pin's loose tolerance, at which a pole's legs stop.
pub(super) fn rough_guess(
    net: &Net<'_>,
    search: &Search<'_>,
    tol: f64,
    budget: &mut Budget,
) -> Result<(Point2, (usize, usize)), Halt> {
    let q = search.q;
    let domain = search.domain;
    let hit = nearest_cell(net, search, budget)?;
    let shape = net.shape();
    let mut best_idx = hit.cell;
    let tri_uv = net.cell_guess(hit.cell, hit.local);
    let mut suspicious = shape.suspicious;
    if suspicious && hit.distance < shape.average_spacing / 100.0 {
        let surf = func(search, tri_uv, budget)?;
        if surf < shape.average_spacing / 100.0 {
            suspicious = false;
        }
    }
    if !suspicious {
        return Ok((domain.clamp_point(tri_uv), best_idx));
    }
    let triangle = domain.clamp_point(tri_uv);

    // The nearest control point, a tie (within `EFF_ZERO`) going to the later one and
    // counted.
    let (mut tied, mut ties) = (None, 0_usize);
    let mut best = BIG_DOUBLE;
    for i in 0..net.rows {
        search.tick(budget)?;
        for j in 0..net.cols {
            let d = q.distance(net.point(i, j));
            if d < best - EFF_ZERO {
                best = d;
                best_idx = (i, j);
                tied = None;
                ties = 0;
            } else if d < best + EFF_ZERO {
                ties += 1;
                tied = Some(best_idx);
                best_idx = (i, j);
            }
        }
    }
    let mut leg = Some(leg_guess(net, q, best_idx));
    // A whole row or column of coincident points (a pole): the nearest of their legs on the
    // surface, the first within `tol`.
    let (bu, bv) = best_idx;
    let row = ties >= 2 && ties == net.rows.wrapping_sub(1) && tied.map(|t| t.1) == Some(bv);
    let col = ties >= 2 && ties == net.cols.wrapping_sub(1) && tied.map(|t| t.0) == Some(bu);
    if row || col {
        let count = if row { net.rows } else { net.cols };
        let mut nearest = BIG_DOUBLE;
        for k in 0..count {
            let at = if row { (k, bv) } else { (bu, k) };
            let guess = leg_guess(net, q, at);
            let d = func(search, guess, budget)?;
            if d < nearest {
                nearest = d;
                leg = Some(guess);
                best_idx = at;
                if d < tol {
                    break;
                }
            }
        }
        if nearest >= BIG_DOUBLE / 2.0 {
            leg = None;
        }
    }
    let point_uv = domain.clamp_point(leg.unwrap_or_else(|| {
        Point2::new(
            net.greville(ParamAxis::U, best_idx.0),
            net.greville(ParamAxis::V, best_idx.1),
        )
    }));
    let mut poly = (point_uv, best_idx);
    let (tri, cpt) = (
        func(search, triangle, budget)?,
        func(search, point_uv, budget)?,
    );
    if tri < cpt {
        poly = (triangle, hit.cell);
    }

    // The grid, 7 x 7 then 5 x 5 then 3 x 3 (fewer for fewer points), each about the best
    // point of the last.
    let mut size = [7_usize.min(net.rows.max(1)), 7_usize.min(net.cols.max(1))];
    let mut span = domain.size();
    let mut sub = domain;
    let mut grid_uv = Point2::new(f64::NAN, f64::NAN);
    let mut grid_val = BIG_DOUBLE;
    for _ in 0..3 {
        grid(search, &sub, size, &mut grid_uv, &mut grid_val, budget)?;
        if size[0] < 2 || size[1] < 2 {
            break;
        }
        span = Vec2::new(
            span.x * (1.0 / (size[0] - 1) as f64 + 0.01),
            span.y * (1.0 / (size[1] - 1) as f64 + 0.01),
        );
        let lo = domain.clamp_point(grid_uv - span);
        let hi = domain.clamp_point(grid_uv + span);
        if let Some(s) = Extent2d::spanning(lo, hi) {
            sub = s;
        }
        for s in &mut size {
            if *s > 4 {
                *s -= 1;
            }
            if *s > 2 {
                *s -= 1;
            }
        }
    }
    let poly_val = func(search, poly.0, budget)?;
    let grid_at = func(search, grid_uv, budget)?;
    if grid_at < poly_val {
        poly.0 = grid_uv;
    }
    Ok(poly)
}

/// The pin's `refine_guess_polygon_leg`: the Greville abscissae of control point `at`, moved
/// toward a neighbour by where the query drops onto the legs to it (at most half a leg).
fn leg_guess(net: &Net<'_>, q: Point3, (bu, bv): (usize, usize)) -> Point2 {
    let best = net.point(bu, bv);
    let mut uv = Point2::new(
        net.greville(ParamAxis::U, bu),
        net.greville(ParamAxis::V, bv),
    );
    let shift_to = |p: Point3| {
        scx_num::line::line_closest_point(best, p - best, q)
            .unwrap_or(f64::NAN)
            .clamp(0.0, 0.5)
    };
    let along = |down: Option<Point3>, up: Option<Point3>| {
        up.map_or(0.0, shift_to) - down.map_or(0.0, shift_to)
    };
    let su = along(
        bu.checked_sub(1).map(|i| net.point(i, bv)),
        (bu + 1 < net.rows).then(|| net.point(bu + 1, bv)),
    );
    if su.abs() > EFF_ZERO_SQRT {
        let other = if su > 0.0 { bu + 1 } else { bu.wrapping_sub(1) };
        let t = su.abs();
        uv.x = (1.0 - t) * uv.x + t * net.greville(ParamAxis::U, other);
    }
    let sv = along(
        bv.checked_sub(1).map(|j| net.point(bu, j)),
        (bv + 1 < net.cols).then(|| net.point(bu, bv + 1)),
    );
    if sv.abs() > EFF_ZERO_SQRT {
        let other = if sv > 0.0 { bv + 1 } else { bv.wrapping_sub(1) };
        let t = sv.abs();
        uv.y = (1.0 - t) * uv.y + t * net.greville(ParamAxis::V, other);
    }
    uv
}

/// The pin's `refine_patch_by_grid`: `size` points each way over `sub` (at least 2), each
/// also stepped in the tangent plane ([`stride`]); `guess` and `best` move only when a
/// point beats `best`.
fn grid(
    search: &Search<'_>,
    sub: &Extent2d,
    size: [usize; 2],
    guess: &mut Point2,
    best: &mut f64,
    budget: &mut Budget,
) -> Result<(), Halt> {
    let [nu, nv] = [size[0].max(2), size[1].max(2)];
    for i in 0..nu {
        let fu = i as f64 / (nu - 1) as f64;
        for j in 0..nv {
            let fv = j as f64 / (nv - 1) as f64;
            let uv = sub.evaluate(fu, fv);
            let mut val = func(search, uv, budget)?;
            let mut at = uv;
            if let Some((s_uv, s_val)) = stride(search, uv, budget)?
                && s_val < val
            {
                val = s_val;
                at = s_uv;
            }
            if val < *best {
                *guess = at;
                *best = val;
            }
        }
    }
    Ok(())
}

/// The pin's `check_bad_guess_stride`: a tangent-plane step from `uv` toward the query,
/// clamped to the domain, and a second where the first is longer than a tenth of the
/// domain and the second is nearer; `None` where the first cannot be taken.
fn stride(
    search: &Search<'_>,
    uv: Point2,
    budget: &mut Budget,
) -> Result<Option<(Point2, f64)>, Halt> {
    let domain = search.domain;
    let q = Vec3::new(search.q.x, search.q.y, search.q.z);
    let Some([s, su, sv]) = first(search, uv, budget)? else {
        return Ok(None);
    };
    let Some(step) = lin_comb(su, sv, q - s) else {
        return Ok(None);
    };
    let uv1 = domain.clamp_point(uv + step);
    let mut val = func(search, uv1, budget)?;
    let mut at = uv1;
    let max_step_sq = 0.10 * 0.10;
    if step.length_squared() > max_step_sq * domain.size().length_squared() {
        let Some([s, su, sv]) = first(search, uv1, budget)? else {
            return Ok(Some((at, val)));
        };
        let Some(step) = lin_comb(su, sv, q - s) else {
            return Ok(Some((at, val)));
        };
        let uv2 = domain.clamp_point(uv1 + step);
        let v2 = func(search, uv2, budget)?;
        if v2 < val {
            at = uv2;
            val = v2;
        }
    }
    Ok(Some((at, val)))
}

/// The pin's `refine_guess` for a point: up to three tangent-plane steps from `uv`, each
/// at most a tenth of the domain, stopping on a distance under `EFF_ZERO_SQRT`, on no
/// decrease or on a step under a thousandth of the domain; the nearer of the last two.
pub(super) fn refine_guess(
    search: &Search<'_>,
    uv: Point2,
    budget: &mut Budget,
) -> Result<Point2, Halt> {
    let domain = search.domain;
    let (ue, ve) = (domain.x_length(), domain.y_length());
    let (max_u, max_v) = (ue * 0.10, ve * 0.10);
    let q = Vec3::new(search.q.x, search.q.y, search.q.z);
    let (mut this_uv, mut next_uv) = (uv, uv);
    let mut next_val = BIG_DOUBLE;
    let mut this_val;
    for _ in 0..3 {
        this_val = next_val;
        next_val = func(search, next_uv, budget)?;
        if next_val.abs() < EFF_ZERO_SQRT {
            return Ok(next_uv);
        }
        if next_val >= this_val {
            break;
        }
        let Some([s, su, sv]) = first(search, next_uv, budget)? else {
            return Ok(uv);
        };
        let gap = s - q;
        let (f, g) = (gap.dot(su), gap.dot(sv));
        let (fu, fv, gv) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = fu * gv - fv * fv;
        let solve = |num: f64| {
            if is_zero(det) || is_zero(num) {
                0.0
            } else if det.abs() > num.abs() * EFF_ZERO_SQRT {
                num / det
            } else {
                0.0
            }
        };
        let us = solve(-(f * gv - fv * g));
        let vs = solve(-(fu * g - f * fv));
        if us.abs() < ue / 1000.0 && vs.abs() < ve / 1000.0 {
            return Ok(next_uv);
        }
        this_uv = next_uv;
        next_uv = domain.clamp_point(Point2::new(
            this_uv.x + us.clamp(-max_u, max_u),
            this_uv.y + vs.clamp(-max_v, max_v),
        ));
    }
    this_val = next_val;
    next_val = func(search, next_uv, budget)?;
    Ok(if next_val < this_val {
        next_uv
    } else {
        this_uv
    })
}

/// Whether the foot at `uv` calls for the pin's retry: off a stationary point (its local
/// solve not converged: the gap not square to a partial by more than `tol`, where that
/// parameter is not held at a bound pushing out) or on a local maximum of the distance (the
/// pin's `is_local_max` at `tol`, its noise limit `1000 EFF_ZERO`). One unit.
pub(super) fn retry(
    search: &Search<'_>,
    uv: Point2,
    tol: f64,
    budget: &mut Budget,
) -> Result<bool, Halt> {
    search.tick(budget)?;
    let Ok(j) = search.surface.jet::<2>(uv.to_array(), ABOVE) else {
        return Ok(true);
    };
    let v = |i, k| {
        j.get(i, k)
            .map_or(Vec3::splat(f64::NAN), |a| Vec3::new(a[0], a[1], a[2]))
    };
    let gap = v(0, 0) - Vec3::new(search.q.x, search.q.y, search.q.z);
    if gap.length() <= tol {
        return Ok(false);
    }
    let (su, sv) = (v(1, 0), v(0, 1));
    let (lo, hi) = (search.domain.min(), search.domain.max());
    let on = |t: f64, lo: f64, hi: f64| (t - lo).abs() <= EFF_ZERO || (hi - t).abs() <= EFF_ZERO;
    let held = |t: f64, g: f64, lo: f64, hi: f64| (t <= lo && g > 0.0) || (t >= hi && g < 0.0);
    let (gu, gv) = (gap.dot(su), gap.dot(sv));
    let moving_u = gu.abs() > tol && !held(uv.x, gu, lo.x, hi.x);
    let moving_v = gv.abs() > tol && !held(uv.y, gv, lo.y, hi.y);
    if moving_u || moving_v {
        return Ok(true);
    }
    if gu.abs() > tol || gv.abs() > tol {
        return Ok(false);
    }
    let noise = EFF_ZERO * 1000.0;
    let max_along = |s: Vec3, ss: Vec3| {
        let f1 = s.dot(s);
        f1.abs() > noise && f1 + gap.dot(ss) < -noise
    };
    Ok((!on(uv.x, lo.x, hi.x) && max_along(su, v(2, 0)))
        || (!on(uv.y, lo.y, hi.y) && max_along(sv, v(0, 2))))
}

/// The pin's `refine_guess_by_grid`: a 6 x 6 grid over the Greville box of control point
/// `idx`'s neighbours, then twice over a grid cell about the best point; `uv` where no grid
/// point is nearer.
pub(super) fn refine_by_grid(
    net: &Net<'_>,
    search: &Search<'_>,
    uv: Point2,
    (bu, bv): (usize, usize),
    budget: &mut Budget,
) -> Result<Point2, Halt> {
    let domain = search.domain;
    let mut guess = uv;
    let mut best_uv = uv;
    let mut best_val = func(search, uv, budget)?;
    let last = |n: usize| n.wrapping_sub(1);
    let (lo_u, hi_u) = (
        bu.saturating_sub(1),
        if bu < last(net.rows) {
            bu + 1
        } else {
            last(net.rows)
        },
    );
    let (lo_v, hi_v) = (
        bv.saturating_sub(1),
        if bv < last(net.cols) {
            bv + 1
        } else {
            last(net.cols)
        },
    );
    let mut lo = domain.clamp_point(Point2::new(
        net.greville(ParamAxis::U, lo_u),
        net.greville(ParamAxis::V, lo_v),
    ));
    let mut hi = domain.clamp_point(Point2::new(
        net.greville(ParamAxis::U, hi_u),
        net.greville(ParamAxis::V, hi_v),
    ));
    let size = 6_usize;
    let mut val = BIG_DOUBLE;
    let mut sub = Extent2d::spanning(lo, hi).unwrap_or(domain);
    grid(search, &sub, [size, size], &mut guess, &mut val, budget)?;
    if val < best_val {
        best_val = val;
        best_uv = guess;
    }
    for last_pass in [false, true] {
        let d = Vec2::new(
            (hi.x - lo.x) / (size - 1) as f64,
            (hi.y - lo.y) / (size - 1) as f64,
        );
        lo = domain.clamp_point(guess - d);
        hi = domain.clamp_point(guess + d);
        if let Some(s) = Extent2d::spanning(lo, hi) {
            sub = s;
        }
        grid(search, &sub, [size, size], &mut guess, &mut val, budget)?;
        if last_pass {
            if val > best_val {
                guess = best_uv;
            }
        } else if val < best_val {
            best_val = val;
            best_uv = guess;
        }
    }
    Ok(guess)
}

/// The pin's `net_minimum_guesses`: a start in each cell no farther from the query than
/// its eight neighbours (the first of equal neighbours), nearest first, placed as the
/// rough guess is and clamped to the domain. On a net of [`PRUNED_NET`] points or more only
/// the cells under a patch whose box lies nearer than `within` are measured (the others
/// count as infinitely far).
pub(super) fn net_minima(
    net: &Net<'_>,
    search: &Search<'_>,
    within: f64,
    budget: &mut Budget,
) -> Result<Vec<Point2>, Halt> {
    let q = search.q;
    let (cu, cv) = (net.rows.saturating_sub(1), net.cols.saturating_sub(1));
    let cells = cu.saturating_mul(cv);
    let mut dist = vec![(f64::INFINITY, 0.0, 0.0); cells];
    let index = |i: usize, j: usize| (i < cu && j < cv).then(|| i * cv + j);
    if net.big() && net.tree_covers() {
        // The cells of each patch whose box is nearer than `within`, by the patches' boxes
        // in the tree.
        let mut alive = vec![false; cells];
        let mut stack = vec![0_usize];
        while let Some(node) = stack.pop() {
            search.tick(budget)?;
            let Some(nd) = net.tree.nodes().get(node) else {
                continue;
            };
            let bound = |b: &scx_nurbs::span_tree::SpanBox<3>| box_lower(&b.lo, &b.hi, q);
            if bound(&nd.bounds.bbox) >= within {
                continue;
            }
            if let Some([a, b]) = nd.halves {
                stack.extend([b, a]);
                continue;
            }
            for at in nd.run.clone() {
                let (Some(&patch), Some(pb)) =
                    (net.tree.patches().get(at), net.tree.patch_boxes().get(at))
                else {
                    continue;
                };
                if bound(&pb.bbox) >= within {
                    continue;
                }
                let (iu, iv) = net.over(patch);
                for i in iu {
                    for j in iv.clone() {
                        if let Some(a) = index(i, j).and_then(|x| alive.get_mut(x)) {
                            *a = true;
                        }
                    }
                }
            }
        }
        for i in 0..cu {
            search.tick(budget)?;
            for j in 0..cv {
                if let Some(d) = index(i, j)
                    .filter(|&x| alive.get(x) == Some(&true))
                    .and_then(|x| dist.get_mut(x))
                {
                    *d = net.cell(q, i, j);
                }
            }
        }
    } else {
        for i in 0..cu {
            search.tick(budget)?;
            for j in 0..cv {
                if let Some(d) = index(i, j).and_then(|x| dist.get_mut(x)) {
                    *d = net.cell(q, i, j);
                }
            }
        }
    }
    let at = |i: usize, j: usize| index(i, j).and_then(|x| dist.get(x));
    let mut minima = Vec::new();
    for i in 0..cu {
        for j in 0..cv {
            let Some(&(d, lu, lv)) = at(i, j) else {
                continue;
            };
            if !d.is_finite() {
                continue;
            }
            let nearer = (i.saturating_sub(1)..=i + 1).any(|ni| {
                (j.saturating_sub(1)..=j + 1).any(|nj| {
                    (ni, nj) != (i, j)
                        && at(ni, nj).is_some_and(|n| n.0 < d || (n.0 == d && (ni, nj) < (i, j)))
                })
            });
            if !nearer {
                minima.push((d, (i, j), (lu, lv)));
            }
        }
    }
    minima.sort_by(|x, y| x.0.total_cmp(&y.0));
    Ok(minima
        .into_iter()
        .map(|(_, cell, local)| search.domain.clamp_point(net.cell_guess(cell, local)))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_flat_triangle_answers_its_nearer_edge() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let (d, u, _) = triangle(
            o,
            Point3::new(2.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
        );
        assert_eq!(d, 1.0);
        assert_eq!(u, 0.5);
    }

    #[test]
    fn a_point_over_a_triangle_drops_onto_it() {
        let o = Point3::new(0.0, 0.0, 0.0);
        let (d, u, v) = triangle(
            o,
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.25, 0.25, 2.0),
        );
        assert_eq!((d, u, v), (2.0, 0.25, 0.25));
    }
}
