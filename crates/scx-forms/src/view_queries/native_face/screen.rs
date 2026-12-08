// Written for solidcorex. Apache-2.0.
// Ported from solidcore `.../eval/forms_view_queries/native_face/screen.rs` (pin ba1011fe0d,
// #26471). Changes: the pin's `Interval` is `Ivl` with its one-ulp operations; the exact
// orientation fallback is `scx_num::predicates::orient2d_exact`.
//! Screen-space predicates for projected rational tensor hulls.

use core::cmp::Ordering;

use scx_num::budget::Budget;
use scx_num::interval::Ivl;
use scx_num::predicates::orient2d_exact;
use scx_num::vector2d::Point2;

use super::{Control, MAX_DEGREE, Result, bad, ivl, spend};
use crate::view_queries::Projection;

/// A screen selection: a rectangle, with an optional lasso inside it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Region {
    /// Left, top, right, bottom.
    pub bounds: [f64; 4],
    /// The lasso polygon in screen coordinates; empty for a rectangle.
    pub lasso: Vec<[f64; 2]>,
    /// Whether touching the rectangle is enough (a crossing selection).
    pub crossing: bool,
}

/// A screen boundary the native-face and curve region queries share.
pub trait RegionBoundary {
    /// Whether touching part of the rectangle is enough.
    fn crossing(&self) -> bool;
    /// The rectangle around the selection: left, top, right, bottom.
    fn rect_bounds(&self) -> [f64; 4];
    /// The polygon's vertices in order, none for a rectangle.
    fn vertices(&self) -> impl ExactSizeIterator<Item = [f64; 2]> + Clone;
}

impl RegionBoundary for Region {
    fn crossing(&self) -> bool {
        self.crossing
    }

    fn rect_bounds(&self) -> [f64; 4] {
        self.bounds
    }

    fn vertices(&self) -> impl ExactSizeIterator<Item = [f64; 2]> + Clone {
        self.lasso.iter().copied()
    }
}

/// Refuse malformed bounds or a malformed lasso, charging the lasso's size.
pub(super) fn validate(region: &impl RegionBoundary, budget: &mut Budget) -> Result<()> {
    let [left, top, right, bottom] = region.rect_bounds();
    let mut vertices = region.vertices();
    let n = vertices.len();
    if [left, top, right, bottom].iter().any(|v| !v.is_finite())
        || left > right
        || top > bottom
        || (n != 0 && !(3..=4096).contains(&n))
    {
        return Err(bad("invalid Form face selection region"));
    }
    spend(budget, n)?;
    if vertices.any(|p| p.into_iter().any(|v| !v.is_finite())) {
        return Err(bad("invalid Form face selection region"));
    }
    Ok(())
}

/// The screen hull `[x w, y w, w]` of an exact world-space homogeneous Bézier restriction;
/// `None` for one wholly behind the near plane.
///
/// # Errors
///
/// [`crate::FormsError::Invalid`] for a degree out of range, a projection or control that
/// is not finite, a weight under the least normal, a curve that crosses the near plane, or
/// an overflow.
pub fn project_hull(
    proj: &Projection,
    controls: impl ExactSizeIterator<Item = [f64; 4]>,
) -> Result<Option<Vec<[f64; 3]>>> {
    let count = controls.len();
    if !(2..=MAX_DEGREE + 1).contains(&count)
        || proj.origin.iter().chain(&proj.size).any(|x| !x.is_finite())
        || proj.size.iter().any(|x| *x <= 0.)
    {
        return Err(bad("invalid Form curve projection input"));
    }
    let mut result = Vec::with_capacity(count);
    let mut front = 0;
    for world in controls {
        if world.iter().any(|v| !v.is_finite()) || world[3] < f64::MIN_POSITIVE {
            return Err(bad("invalid Form curve projection input"));
        }
        let clip = proj.clip_homogeneous(world);
        if clip.iter().any(|v| !v.is_finite()) {
            return Err(bad("Form curve projection overflowed"));
        }
        front += usize::from(clip[3] > 1e-9 * world[3]);
        result.push([
            f64::from(proj.origin[0]) * clip[3]
                + (clip[0] + clip[3]) * f64::from(proj.size[0]) * 0.5,
            f64::from(proj.origin[1]) * clip[3]
                + (clip[3] - clip[1]) * f64::from(proj.size[1]) * 0.5,
            clip[3],
        ]);
    }
    if front == 0 {
        return Ok(None);
    }
    if front != count {
        return Err(bad(
            "the Form selection crosses the camera near plane; rotate or zoom out",
        ));
    }
    if result.iter().flatten().any(|v| !v.is_finite()) {
        return Err(bad("Form curve projection overflowed"));
    }
    Ok(Some(result))
}

/// One clip coordinate of `world`, enclosed: `row` picks the matrix row.
fn clip_coordinate(proj: &Projection, world: Control, row: impl Fn([f64; 4]) -> f64) -> Ivl {
    world
        .into_iter()
        .zip(proj.matrix)
        .fold(ivl::ZERO, |s, (v, column)| {
            s.add_ulp(ivl::scale(v, row(column)))
        })
}

/// The homogeneous numerator of `screen[axis] - coordinate`: a zero with a positive clip
/// weight is exactly on the user's line, whatever the perspective.
pub(super) fn line_level(
    proj: &Projection,
    vertical: bool,
    coordinate: f64,
    world: Control,
) -> Ivl {
    let (size, origin, clip) = if vertical {
        (
            proj.size[0],
            proj.origin[0],
            clip_coordinate(proj, world, |c| c[0]),
        )
    } else {
        (
            proj.size[1],
            proj.origin[1],
            clip_coordinate(proj, world, |c| c[1]),
        )
    };
    let half = f64::from(size) * 0.5;
    let centre = ivl::at(f64::from(origin)).sub_ulp(ivl::at(-half));
    centre
        .sub_ulp(ivl::at(coordinate))
        .mul_ulp(clip_coordinate(proj, world, |c| c[3]))
        .add_ulp(ivl::scale(clip, if vertical { half } else { -half }))
}

/// The screen box of a rational patch from its enclosed controls: positive clip weights make
/// the projected patch a convex combination of the projected controls. `None` when every
/// control is behind the near plane.
pub(super) fn project_bounds(
    proj: &Projection,
    controls: impl ExactSizeIterator<Item = Control>,
) -> Result<Option<[f64; 4]>> {
    if controls.len() == 0
        || controls.len() > (MAX_DEGREE + 1) * (MAX_DEGREE + 1)
        || proj.origin.iter().chain(&proj.size).any(|x| !x.is_finite())
        || proj.size.iter().any(|x| *x <= 0.0)
        || proj.matrix.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(bad("invalid Form face projection input"));
    }
    let mut bounds: Option<[Ivl; 2]> = None;
    let mut behind = false;
    for world in controls {
        if world.iter().any(|v| !v.is_finite()) || world[3].lo < f64::MIN_POSITIVE {
            return Err(bad("invalid Form surface projection coefficients"));
        }
        let cx = clip_coordinate(proj, world, |c| c[0]);
        let cy = clip_coordinate(proj, world, |c| c[1]);
        let cw = clip_coordinate(proj, world, |c| c[3]);
        let near = ivl::scale(world[3], 1e-9);
        if cw.hi <= near.lo {
            behind = true;
            continue;
        }
        if cw.lo <= near.hi {
            return Err(bad(
                "the Form face crosses the camera near plane; rotate or zoom out",
            ));
        }
        // The centre plus (clip / w) times half the size: a centre apart from the clip
        // coordinate keeps small offsets when an identity projection is centred at zero.
        let screen = |v: Ivl, origin: f32, size: f32, flip: f64| {
            let half = f64::from(size) * 0.5;
            let centre = ivl::at(f64::from(origin)).sub_ulp(ivl::at(-half));
            centre.add_ulp(ivl::scale(v.div_ulp(cw), flip * half))
        };
        let point = [
            screen(cx, proj.origin[0], proj.size[0], 1.0),
            screen(cy, proj.origin[1], proj.size[1], -1.0),
        ];
        if point.iter().any(|v| !v.is_finite()) {
            return Err(bad("Form surface projection overflowed"));
        }
        bounds = Some(match bounds {
            None => point,
            Some([x, y]) => [x.hull(point[0]), y.hull(point[1])],
        });
    }
    if behind && bounds.is_some() {
        return Err(bad(
            "the Form face crosses the camera near plane; rotate or zoom out",
        ));
    }
    Ok(bounds.map(|[x, y]| [x.lo, y.lo, x.hi, y.hi]))
}

/// Whether the projected image with screen box `bounds` misses the region: outside its
/// rectangle, or (for a lasso) one outside probe with no lasso side touching the box, which
/// proves the whole connected box misses even a concave or self-crossing lasso.
#[must_use]
pub fn visibility_outside(region: &impl RegionBoundary, bounds: [f64; 4]) -> bool {
    if bounds.iter().any(|value| !value.is_finite())
        || bounds[0] > bounds[2]
        || bounds[1] > bounds[3]
    {
        return false;
    }
    let rect = region.rect_bounds();
    if bounds[2] < rect[0] || bounds[3] < rect[1] || bounds[0] > rect[2] || bounds[1] > rect[3] {
        return true;
    }
    if region.vertices().len() == 0 {
        return false;
    }
    // Probe inside the rectangle too, so a caller's rectangle need not be the lasso's.
    let probe = [bounds[0].max(rect[0]), bounds[1].max(rect[1])];
    !contains(region, probe)
        && region
            .vertices()
            .zip(region.vertices().cycle().skip(1))
            .all(|(a, b)| !segment_touches_box(a, b, bounds))
}

/// Whether a screen point is inside the rectangle and its lasso (even-odd), when it has one.
#[must_use]
pub fn contains(region: &impl RegionBoundary, point: [f64; 2]) -> bool {
    let rect = region.rect_bounds();
    if point.iter().any(|value| !value.is_finite())
        || point[0] < rect[0]
        || point[1] < rect[1]
        || point[0] > rect[2]
        || point[1] > rect[3]
    {
        return false;
    }
    if region.vertices().len() == 0 {
        return true;
    }
    let mut inside = false;
    for (a, b) in region.vertices().zip(region.vertices().cycle().skip(1)) {
        if (a[1] > point[1]) != (b[1] > point[1]) && point[0] < a[0].max(b[0]) {
            // A half-open vertical range and a strictly rightward ray: a zero orientation
            // is no crossing, in either direction.
            if point[0] < a[0].min(b[0]) || orientation(a, b, point) == b[1].total_cmp(&a[1]) {
                inside = !inside;
            }
        }
    }
    inside
}

/// Whether the region holds the whole box `bounds`.
pub(super) fn region_contains_box(region: &impl RegionBoundary, bounds: [f64; 4]) -> bool {
    let rect = region.rect_bounds();
    if bounds[0] < rect[0] || bounds[1] < rect[1] || bounds[2] > rect[2] || bounds[3] > rect[3] {
        return false;
    }
    if region.vertices().len() == 0 {
        return true;
    }
    // With no side touching the connected box, one corner's membership is every point's.
    contains(region, [bounds[0], bounds[1]])
        && region
            .vertices()
            .zip(region.vertices().cycle().skip(1))
            .all(|(a, b)| !segment_touches_box(a, b, bounds))
}

/// The sign of `(b - a) x (c - a)`: an interval sign where it is clear, else exact.
fn orientation(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Ordering {
    let [ax, ay] = a.map(ivl::at);
    let [bx, by] = b.map(ivl::at);
    let [cx, cy] = c.map(ivl::at);
    let det = bx
        .sub_ulp(ax)
        .mul_ulp(cy.sub_ulp(ay))
        .sub_ulp(by.sub_ulp(ay).mul_ulp(cx.sub_ulp(ax)));
    if det.lo > 0.0 {
        return Ordering::Greater;
    }
    if det.hi < 0.0 {
        return Ordering::Less;
    }
    let p = |[x, y]: [f64; 2]| Point2::new(x, y);
    orient2d_exact(p(a), p(b), p(c))
}

/// Whether the segment touches the box: no strict separation along the two axes or the
/// segment's normal, so boundary contact counts, for a point segment or a thin box too.
#[must_use]
pub fn segment_touches_box(a: [f64; 2], b: [f64; 2], rect: [f64; 4]) -> bool {
    let [l, t, r, d] = rect;
    if a[0].max(b[0]) < l || a[0].min(b[0]) > r || a[1].max(b[1]) < t || a[1].min(b[1]) > d {
        return false;
    }
    // The orientation's extremes over the box are at the opposite corners its x and y
    // coefficients' signs pick.
    let (xmin, xmax) = if b[1] >= a[1] { (r, l) } else { (l, r) };
    let (ymin, ymax) = if b[0] >= a[0] { (t, d) } else { (d, t) };
    orientation(a, b, [xmin, ymin]) != Ordering::Greater
        && orientation(a, b, [xmax, ymax]) != Ordering::Less
}
