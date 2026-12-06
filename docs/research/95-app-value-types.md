# 95. SolidCraft's value types and maths on scx: the map

Status: map, 12-06 (row PF1590, pre-switch, tier S). Pin: 303f928276. Rules: docs/07 §11 (generic
value types stay generic, loose data takes any value, no serde, no `Display` on value types).
Follow-on rows: PF1589 (the `scx-profile` crate: loose profile, region and plane), PF1591 (the (b)
primitives below), PF1592 (§11 enforced), PF1593 (contract tests, loose to checked).

## 1. What was mapped

At the pin, SolidCraft's apps do their maths on two crates:

- **`cad-values`** (`solidcore/crates/cad-values`, 354 lines with tests): the plain values. `Vec2`,
  `Vec3` (one type for points and vectors), the sketch `Plane` (origin, x, y), and the profile
  data `Seg2`, `Loop2`, `Region2` with `MAX_BEZIER_DEGREE` / `MAX_BEZIER_CTRL`. All of them
  serde, and `Vec3` has a `Display`.
- **`solidcraft-math`** (`crates/math`, 3,113 lines with tests): the maths on those values, as
  extension traits (`Vec2Geom`, `Vec3Geom`, `PlaneGeom`, `Seg2Geom`, `Loop2Geom`, `Region2Geom`)
  plus `UnitVec3`, `Aabb2`, `Box2`, `Rigid2`, `Rigid3`, `Similarity2`, `ArcMap`, the `Chain` /
  `Ring` / `Path` containers, `interval` (rounded interval arithmetic) and a few free functions.
  It was assembled from the feature crates' private helpers in the pin's #25258 series (12-01 to
  12-03), so "no feature crate keeps a maths module of its own".

Every public item, trait method and constant of both is classified below:

- **(a) exists in scx**: the scx item, and any semantic difference.
- **(b) a geometric primitive scx lacks**: built in PF1591 (proposed home in §5).
- **(c) app logic**: stays in SolidCraft (or is a compatibility form the switch retires).

Totals, as rows of the tables in §3 (a row may group items that share an answer, such as one type's
operators): **(a) 74**, **(b) 33**, **(c) 20**. B numbers name the PF1591 items in §5 (B7, B8 and
B10 are unused). Several (b) items already exist in scx in a crate too high
or too narrow for them (`scx-algo`, `scx-sheetmetal`) or as private copies; for those PF1591 is a
move to one shared place, not new code (§5).

## 2. The types

| pin type | scx type | difference |
|---|---|---|
| `cad_values::Vec3` (points and vectors) | `scx_num::vector3d::Point3` and `Vec3` | scx keeps points and vectors apart: `Point3 - Point3 = Vec3`, `Point3 + Vec3 = Point3`, no `Point3 + Point3`. The app chooses per field (swap-time work). |
| `cad_values::Vec2` | `scx_num::vector2d::Point2` and `Vec2` | as above |
| `solidcraft_math::UnitVec3` | `scx_num::vector3d::UnitVec3` | same idea (made only by a check, reads as the vector it holds) |
| `cad_values::Plane` (origin, x, y: data, axes assumed unit) | loose: `scx_profile` plane (PF1589); checked: `scx_num::frame::Frame` (origin, x, z; y = z x x) | the checked frame stores x and z, not x and y (§4 D11) |
| `cad_values::{Seg2, Loop2, Region2}` | loose: `scx_planar::profile::{Seg2, Loop2}`, moving to `scx_profile` with a loose region (PF1589); checked: `scx_planar::{Segment, Loop, Region}` | §3.5 |
| `Aabb2`, `Box2` (empty until a point is added) | `scx_num::extent2d::Extent2d` (never empty: constructors give `Option`) and `Hull2d` (the accumulator, `finish() -> Option<Extent2d>`) | the empty box is `None`, not an inverted box |
| `interval::Ivl` | `scx_num::interval::Ivl` | the same code (both come from the pin's fillet section certificate); scx's has more (`mig`, `is_positive`, the `_ulp` forms, `times_point`) |
| `Rigid2`, `Rigid3` | `scx_sheetmetal::rigid::{Rigid2, Rigid3}` (ported with sheet development); `Rigid3` also = `Frame` + `scx_num::math::Affine` | in a feature crate high in the layers (§5 B13) |
| `Similarity2`, `ArcMap` | none | (b) B14 |
| `Chain<T, E>`, `Ring<T>`, `Path<T>` | none | (c): a container with a typestate; its polygon measures are (b) B16 |

## 3. Item by item

### 3.1 `cad-values`: `vec.rs`, `plane.rs`, `profile.rs`, `lib.rs`

| pin item | class | scx | difference |
|---|---|---|---|
| `Vec2 { x, y }`, `Vec3 { x, y, z }`, `Default`, `PartialEq`, `Copy` | a | `Vec2`/`Point2`, `Vec3`/`Point3` (generic `<T = f64>`) | point/vector split (§2) |
| `From<[f64; 2]>`, `From<[f64; 3]>` and back | a | `From<[T; N]>`, `from_array`, `to_array` | |
| `Vec2::new`, `Vec3::new` (`const fn`) | a | `new` (`const fn`) | |
| `Vec2::ZERO`, `Vec3::{ZERO, X, Y, Z}` | a | `Vec2::ZERO`, `Vec3::{ZERO, X, Y, Z}`, `Point{2,3}::ORIGIN` | |
| `Vec2::{X, Y}` | b | (only `UnitVec2::{X, Y}`) | B2 |
| `Vec3::is_finite` | a | `Vec3::is_finite`, `Point3::is_finite` | |
| `Vec2::is_finite` | b | none on `Vec2` / `Point2` | B2 |
| `Vec2::extend(z)` | a | `Vec3::new(v.x, v.y, z)`; `From<Vec2> for Vec3` for z = 0 | no method; not worth one |
| `Vec3::to_f32` | c | | render buffers are the app's |
| `impl Display for Vec3` (`[x, y, z]` to 0.001, `-0` as `0`) | c | none (§11.4) | the app's message format |
| `+ - * / neg += -=` | a | the same operators | scx `Vec2 / f64` skips the division when the divisor is tiny against a component (D7) |
| serde on every type (`Vec2` as `[x, y]`, `Plane` axes renamed `x_dir`/`y_dir`, `Seg2` tagged `type`) | c | none (§11.3) | the app's wire format |
| `Plane { origin, x, y }` | a | loose plane in `scx-profile` (PF1589) | |
| `Plane::{XY, XZ, YZ}` | c | `Frame::WORLD` only | SolidCraft's named sketch planes (`XZ` has y = -Z, normal +Y): an app convention |
| `Plane::named` (`XY`/`TOP`, `XZ`/`FRONT`, `YZ`/`RIGHT`) | c | | UI names |
| `Seg2::{Line, Arc, Cubic, Conic, Bezier}` | a | `scx_planar::profile::Seg2` (to `scx-profile`) | arc field `centre`; `Bezier(Bezier)` holds a checked degree 1..9 where the pin holds any `n` with an unused tail (§3.5) |
| `MAX_BEZIER_DEGREE`, `MAX_BEZIER_CTRL` | a | the same constants in `scx_planar::profile` | |
| `Loop2 { segs }` | a | `scx_planar::profile::Loop2 { segs }` | |
| `Loop2::circle`, `circle_from(center, radius, start)`, `polygon` | b | checked: `Segment::circle`, `Segment::circle_from`; loose: `Loop2::circle`, `circle_from`, `polygon` | B21 (built) |
| `Region2 { outer, holes }`, `Region2::loops` | b | loose region is PF1589's | PF1589 |

### 3.2 `vec.rs`: `Vec2Geom`, `Vec3Geom`, free functions

| pin item | class | scx | difference |
|---|---|---|---|
| `Vec2Geom::dot` | a | `Vec2::dot` | same bits |
| `Vec2Geom::cross` (z of the 3-D cross) | b | private copies in `scx-planar` (`recognition.rs`, `offset.rs`) | B1 |
| `Vec2Geom::len` (`hypot`) | a | `Vec2::length` | `fmath::hypot`, correctly rounded (D1) |
| `Vec2Geom::len2` | a | `Vec2::length_squared` | same bits |
| `Vec2Geom::dist` (`hypot`) | a | `Point2::distance` | D1 |
| `Vec2Geom::normalized` (len > 1e-9, `hypot`) | a | `Vec2::normalized -> Option<UnitVec2>` | threshold 1e-12; each component correctly rounded (D1, D3) |
| `Vec2Geom::perp` | b | `UnitVec2::perp` only | B1 |
| `Vec2Geom::angle` (`atan2`) | b | | B4 |
| `Vec2Geom::from_angle` | b | (`Vec2::rotate` turns a vector) | B4 |
| `Vec2Geom::lerp` | b | `Point3::lerp` only | B3 |
| `Vec2Geom::length` (sqrt of the sum) | a | `Vec2::length` | same bits |
| `Vec2Geom::distance` | a | `Point2::distance` | same bits |
| `Vec2Geom::unitized` | a | `Vec2::normalized` | same bits for finite vectors; NaN gives `None`, not `Some(NaN)` |
| `Vec2Geom::unit_above(min_len)` | c | `v.length() > min_len` then `normalized` | the app's threshold; `hypot` (D1) |
| `Vec2Geom::angle_between` (`atan2(cross, dot)`, unsigned) | a | `Vec2::angle_between -> Result<f64>` | another method (acos, asin near 0 and pi), and a zero vector is an error, not 0 (D6) |
| `UNIT_ZERO_SQ` (1e-24) | a | `scx_num::math::EFF_ZERO_SQ` | |
| `Vec3Geom::dot` (takes `impl Into<Vec3>`) | a | `Vec3::dot`; a `UnitVec3` derefs | same bits |
| `Vec3Geom::cross` | a | `Vec3::cross` | same bits |
| `Vec3Geom::len`, `length` | a | `Vec3::length` | same bits (D2) |
| `Vec3Geom::len2` | a | `Vec3::length_squared` | same bits |
| `Vec3Geom::dist`, `distance` | a | `Point3::distance` | same bits |
| `Vec3Geom::normalized` (len > 1e-9) | a | `Vec3::normalized -> Option<UnitVec3>` | same bits above 1e-9; also answers from 1e-12 and for vectors whose square overflows (D3) |
| `Vec3Geom::unit` | a | `Vec3::normalized` | as above |
| `Vec3Geom::unitized` | a | `Vec3::normalized` | same bits for finite vectors; an overflowing square gives the true direction, not `(0, 0, 0)`; NaN gives `None` (D3) |
| `Vec3Geom::unit_by_reciprocal` (`v * (1 / len)`) | c | `Vec3::normalized` (divides) | compatibility form for 3 callers; last bit (D4) |
| `Vec3Geom::lerp` | a | `Point3::lerp` | same bits; on points only |
| `Vec3Geom::min`, `max` (per component) | a | `Hull3d` / `Extent3d` | box building is the box's job |
| `Vec3Geom::any_perp` | a | `Vec3::make_unit_ortho_vectors(None)` | a different perpendicular (B5) |
| `Vec3Geom::dist_to_segment` | b | `scx_algo::geom::segment_point_distance`; private or array copies in `scx-curve`, `scx-nurbs`, `scx-planar` | B6 |
| `line_point_distance(point, dir, p)` | a | `scx_algo::geom::line_point_distance -> Option<(dist, param)>` | a zero direction is `None` (the pin measures from the line's point); in `scx-algo` (B6) |
| `span_along(min, max, origin, dir)` | a | `Extent3d::span_along(origin, dir)` | same code, same bits |

### 3.3 `unit_vec3.rs`

| pin item | class | scx | difference |
|---|---|---|---|
| `UnitVec3(Vec3)`, `X`, `Y`, `Z` | a | `UnitVec3`, `X`, `Y`, `Z` | |
| `UnitVec3::new(v)` | a | `v.normalized()` | D3 |
| `UnitVec3::from_unit(v)` (kept if `|v.v - 1| <= 8 eps`, else normalised) | a | `UnitVec3::checked(v)` (kept under the same rule, else `None`) | the fallback is `checked(v).or_else(|| v.normalized())` |
| `vec`, `Deref`, `From<UnitVec3> for Vec3`, `From<&UnitVec3>` | a | `as_vec`, `Deref`, `From` | |
| `TryFrom<Vec3>` | a | `Vec3::normalized` | |
| `Neg`, `Mul<f64>` | a | `Neg`, `Mul<f64>`, `f64 * UnitVec3` | |
| `Add`/`Sub` of `UnitVec3` and `Vec3` both ways | a | through `*d` / `as_vec`; `Point3 + UnitVec3` exists | |
| serde (as a `Vec3`, checked on read) | c | | |

### 3.4 `plane.rs` (`PlaneGeom` on `cad_values::Plane`), `rigid.rs`, `aabb2.rs`, `planar.rs`

| pin item | class | scx | difference |
|---|---|---|---|
| `PlaneGeom::new(origin, x, y)` | a | `Frame::new(origin, x.cross(y), x)`, or `scx_num::math::orthonormal_frame(x, y)` for the axes | `orthonormal_frame` picks a perpendicular where the pin refuses; the frame's y is `z x x` (D11) |
| `PlaneGeom::from_normal(origin, n)` (x = X near horizontal, else Z x n) | c | `Frame::new(origin, n, hint)` / `Frame::toward_first` | the axis rule is the app's sketch convention |
| `PlaneGeom::flipped(about_y)` | a | `Frame::half_turn_about_y` / `half_turn_about_x` | same axes |
| `PlaneGeom::normal` | a | `Frame::z` | stored, not `x x y` |
| `PlaneGeom::to_world`, `dir_to_world`, `to_local` | b | `frame.to_affine().apply(..)`; local through `Affine::inverse` or `Affine::into_plane_frame` | B9 |
| `PlaneGeom::height` | a | `p.distance_along(origin, z)` | same expression |
| `PlaneGeom::offset(d)` | b | (`Frame2::moved_to` in 2-D only) | B9 |
| `PlaneGeom::intersect_ray` (`|den| < 1e-12` is parallel) | a | `scx_algo::geom::line_plane_intersect` | scale-aware parallel test (`SM_EFF_ZERO` times the direction) |
| `Rigid2 { cos, sin, shift }`, `IDENTITY`, `turn`, `onto`, `angle`, `vector`, `point`, `then`, `inverse` | b | `scx_sheetmetal::rigid::Rigid2` (`new(angle, shift)`, `onto`, ...) | in a feature crate; B13 |
| `Rigid2::seg`, `loop2`, `region` | b | `Rigid2::seg` / `outline` on sheet metal's own `Seg` | B13, B14 |
| `Rigid3 { x, y, z, shift }`, `IDENTITY`, `frame`, `vector`, `point`, `then`, `inverse` | a | `Frame::from_axes` + `Affine` (`apply`, `apply_vec`, `*`, `inverse`) | `Frame::from_axes` checks within `AXIS_TOLERANCE` (8 eps), the pin within 1e-9 |
| `Rigid3::angle_to` | b | | B13 |
| `Aabb2 { min, max }`, `EMPTY`, `Default`, `is_empty`, `add`, `FromIterator`, `Extend` | a | `Hull2d` (`EMPTY`, `add`, `FromIterator`, `finish`) | `add` passes over NaN only; the pin skips infinities too (D9) |
| `Aabb2::union` | a | `Extent2d::union`, `Hull2d::union` | |
| `Aabb2::center`, `size` | a | `Extent2d::mid`, `size` | |
| `Aabb2::diagonal` | a | `extent.size().length()` | |
| `Aabb2::inflated` | a | `Extent2d::expanded -> Option` | |
| `Aabb2::contains` | a | `Extent2d::contains_point(p, 0.0)` | a NaN point counts as inside in scx, outside in the pin |
| `Aabb2::intersection` | a | `Extent2d::intersect -> Option` | |
| `Aabb2::meets` | a | `!a.are_disjoint(&b, 0.0)` | |
| `Aabb2::overlaps` (shared area, not an edge) | b | | B11 |
| `Aabb2::relative` (sides floored at 1e-9) | c | (`Extent2d::inversion` refuses a flat box) | UI normalisation |
| `Box2` and its 9 items | c | | a second copy of `Aabb2` in the pin; maps as `Aabb2` |

### 3.5 `profile.rs`: `Seg2Geom`, `Loop2Geom`, `Region2Geom`, helpers

scx evaluates a profile on its checked form. A loose `Seg2` (any values) becomes a `Segment` through
the kernel's check; then `Segment` answers. Two differences hold for every row of this section:

- **Parameter.** A conic of weight below 1 becomes `Segment::Ellipse`, whose `point_at(s)` runs the
  ellipse's angle evenly, not the rational Bézier's `t`; weight 1 becomes the raised
  `Segment::Cubic` (same parameter). So `point_at(t)` of such a conic is another point than the
  pin's, not a last-bit change (D14).
- **Two checked segment types.** `scx_sheetmetal::seg::Seg` is a second checked 2-D segment with
  `split_at`, `hull`, `area_term` and a bounded `length`, which `scx_planar::Segment` lacks. The
  (b) rows here move those to `Segment` (one implementation), not write new ones.

| pin item | class | scx | difference |
|---|---|---|---|
| `MAX_DERIVATIVE_ORDER` (4) | b | `scx_planar::MAX_DERIVATIVE_ORDER` | B12 (built) |
| `ArcMap { angle, mirrored, scale }`, `ArcMap::turn` | b | | B14 |
| `ArcMap::rigid(f)` (reads a turn off a closure) | c | | |
| `Similarity2::{new, scale, angle, apply}` | b | | B14 |
| `bezier(pts)` (2..10 points to `Line` / `Conic` w 1 / `Cubic` / `Bezier`) | a | `Segment::{line, conic, cubic, bezier}`; loose `profile::Bezier::new` | checked forms per degree; a quadratic is the raised cubic |
| `coordinates(values, max_abs)` | c | | app input limits (also used for its section planes) |
| `binom(n, k)` | a | `scx_algo::bernstein::binomial`, `scx_nurbs::bezier::binomial` | |
| `regions_apart(regions, gap)` | c | | tool batching (cut many extrusions as one) |
| `Seg2Geom::check(max_abs)` | a | the checked constructors (`Segment::*`, `Region::new`) refuse with typed errors | the pin's limits (radius 1e-12..max_abs, start within 1e6 rad, weight 1e-12..1e12) are app input policy (c); a whole loose-to-checked entry is PF1593's |
| `Seg2Geom::derivative(t)` | a | `Segment::derivative_at(s)` | D14 |
| `Seg2Geom::derivatives(t, order)` (exact, order <= 4) | b | `Segment::derivatives(s, order) -> Option<Vec<Vec2>>` | B12 (built); `s` is `point_at`'s parameter |
| `Seg2Geom::start`, `end` | a | `Segment::start`, `end`; loose `Seg2::start/end -> Option` | |
| `Seg2Geom::point_at`, `mid` | a | `Segment::point_at` | D5, D14 |
| `Seg2Geom::start_tangent`, `end_tangent` (fallback +X) | a | `derivative_at(0 / 1).normalized()` | the +X fallback is the app's |
| `Seg2Geom::reversed` | a | `Segment::reversed`, `profile::Seg2::reversed` | |
| `Seg2Geom::map_controls(f)`, `mapped(f, ArcMap)`, `similar(&Similarity2)` | b | `Segment::translated`, `Bezier::translated` only | B14 |
| `Seg2Geom::bounds` (exact line and arc; curves off a 1e-3 polyline) | b | `Segment::bounds() -> Option<Extent2d>`; sheet metal `Seg::hull` until PF1609 | B15 (built): a box proved to hold the curve |
| `Seg2Geom::length` (exact line and arc; Gauss-Legendre 16 x 5 for curves) | b | `Segment::length(tol) -> Option<Extent1d>` (an enclosure, sheet metal's bounds); `Segment::length_bound` | B22 (built) |
| `Seg2Geom::MIN_SPLIT`, `split_at`, `part`, `split_half` | b | `Segment::split_at(s)`, `Segment::part(s0, s1)` (`split_half` is `split_at(0.5)`) | B17 (built): refuses a cut outside (0, 1) or a conic sliver whose ends round together, where the pin clamps to 1e-9 |
| `Seg2Geom::closest_param`, `distance_to` | b | `Segment::closest_param(p)`, `Segment::distance_to(p)` (`Option`); `polyline_closest` (polylines), `loop_nearest` (loop to loop) | B18 (built): the curves' stationary places isolated by Bernstein subdivision, where the pin samples 64 places |
| `Seg2Geom::area_term` | a | inside `Loop::signed_area` / `Region::area` (exact, with a bound) | D15 |
| `Seg2Geom::chords(tol)`, `polyline(tol)` (Wang's bound, 2..4096 pieces) | b | `Segment::chord_count(tol)`, `Segment::polyline(tol)`, `MAX_POLYLINE_PIECES` | B19 (built); ellipse and hyperbola by proved second-derivative bounds |
| `Loop2Geom::signed_area` | a | `Loop::signed_area`, `signed_area_bounded` | D15 |
| `Loop2Geom::reversed` | a | `Loop2::reversed` | |
| `Loop2Geom::is_ccw`, `ccw` | a | `Region::new` orients the loops and records `outer_reversed` / `holes_reversed` | |
| `Loop2Geom::joints` | c | | an iteration helper |
| `Loop2Geom::polyline` | b | `Loop::polyline(tol)` | B19 (built) |
| `Loop2Geom::contains` (even-odd on a 1e-3 polyline) | a | `Region::classify -> Place` (exact, with an on-boundary answer) | D16 |
| `Loop2Geom::centroid` (off a 1e-3 polyline) | b | `Loop::centroid()` | B20 (built): exact area moments |
| `Loop2Geom::is_closed(tol)` | a | `Loop::new` (closure checked at the resolution), `Loop::closed` | |
| `Loop2Geom::inradius`, `Region2Geom::inradius` (grid search) | c | | a sizing heuristic of the app |
| `Region2Geom::area` | a | `Region::area` | D15 |
| `Region2Geom::interior_point` | b | `Region::interior_point() -> Option<Point2>` | B20 (built): each candidate proved `Inside` by `classify` |
| `Region2Geom::contains` | a | `Region::classify` | D16 |
| `Region2Geom::triangulate` (trapezoid strips of a polyline) | c | `scx_tess::cdt::triangulate` for kernel meshes | preview fill |
| `Region2Geom::centroid` | b | `Region::centroid() -> Option<Point2>` | B20 (built): exact area moments |

### 3.6 `chain.rs`, `interval.rs`, `lib.rs`

| pin item | class | scx | difference |
|---|---|---|---|
| `Ends`, `Closed`, `Open`, `Chain`, `Ring`, `Path`, `new`, `edges`, `into_vec`, `corners`, `close`, `bounds`, `Deref`, `IntoIterator`, `From`, `FromIterator`, `Planar` | c | | a container; scx passes slices |
| `Ring::<P: Planar>::signed_area` | b | `scx_interchange::geometry::signed_area` (arrays); private `shoelace` in `scx-planar` | B16 |
| `Ring::<P>::contains` (even-odd) | b | | B16 |
| `Ring::<Vec3>::area_vector` (Newell) | b | `scx_algo::geom::polygon_area(points, normal)` (its dot with a normal) | B16 |
| `interval::{UNIT, gamma, next_up}` | a | `scx_num::certified::{UNIT, gamma, next_up}` | |
| `interval::{cmin, cmax, round_down, round_up}` | a | `scx_num::interval::{..}` | same code |
| `Ivl { lo, hi }`, `From<f64>`, `new`, `whole`, `checked`, `sqrt`, `mag`, `mid`, `hull`, `is_finite`, `+ - * /` | a | `scx_num::interval::Ivl` | same code |
| `EPS` (1e-9) | c | | the app's tolerance; scx derives tolerances from the document's resolution |
| `prelude` | c | | scx uses inherent methods, no traits to import |

## 4. Last-bit drift: what one golden refresh absorbs

Where the app moves from the pin's maths to scx's, these results change. None is a tolerance; each
is the one rounding scx does instead of the pin's.

- **D1. 2-D lengths use `hypot` (PF1607, 12-06).** The pin's `Vec2Geom::len`, `dist`, `normalized`
  and `unit_above` use `f64::hypot`. scx's `Vec2::length` and `Point2::distance` use
  `scx_num::fmath::hypot`: correctly rounded, with no overflow past 1e154 or underflow below
  1e-154. `Vec2::normalized` rounds each component of `v / |v|` correctly (one rounding from
  hypot's double-double root, near-ties decided exactly; at any length, also past `f64::MAX`), so
  its unit is never farther from the true direction than `x / hypot` or the pin's `x / sqrt(x*x +
  y*y)` (which can each be up to about an ulp off). The platform `hypot` the pin calls is not always correctly rounded,
  so the two can still differ in the last bit; the pin's `Vec2Geom::length` / `distance` (`sqrt`
  of the summed squares) now differ from scx in the last bit for a share of inputs.
  `length_squared` is unchanged and is what comparisons use. Before PF1607 scx took `sqrt(x*x +
  y*y)`.
- **D2. 3-D lengths, dots and crosses: same bits.** `Vec3::length`, `length_squared`, `dot`,
  `cross` and `Point3::distance` add in the pin's order, and Rust does not fuse multiply-adds, so
  they agree to the bit (`scx_num::vector3d::sqrt` returns 0 at or below 0, the same for sums of
  squares).
- **D3. Unit vectors.** scx's `normalized` divides each component by the same sqrt as the pin's
  `normalized`, `unit` and `unitized`, so finite results agree to the bit where both answer. They
  differ at the edges: lengths from 1e-12 to 1e-9 get a direction in scx (the pin's `normalized`
  says none); a vector whose square overflows gets its true direction (the pin's `normalized`
  says none, its `unitized` returns `(0, 0, 0)`); a NaN component gives `None` (`unitized` gave
  `Some(NaN)`). The result is a `UnitVec3`, read through `Deref`.
- **D4. `unit_by_reciprocal`** multiplied by `1 / len`; scx divides by `len`. Last bit, its 3
  callers.
- **D5. Transcendentals.** The pin calls the platform's `sin`, `cos`, `atan2`, `acos`, `hypot`
  and `powi`; scx calls `scx_num::fmath`, correctly rounded on every platform. Where the
  platform's result is not correctly rounded (rare for `sin`/`cos`, more often for `atan2`,
  `acos` and `powi`), the last bit changes. Reached by `from_angle`, `angle`, every arc point,
  end and derivative (the arc's `sweep.powi(j)` too), `Rigid2::turn`/`angle`,
  `Similarity2::new`, `Rigid3::angle_to`, `ArcMap::rigid` and `angle_between`.
- **D6. `Vec2` angle between** is `atan2(cross, dot)` without its sign in the pin and acos (asin
  near 0 and pi) in scx, so the last bits differ; a zero vector is an error in scx, 0 in the pin.
- **D7. `Vec2 / f64`.** scx keeps SMLib's guard: dividing by a number smaller than a component
  times 1e-12 returns the vector unchanged. `cad_values::Vec2 / f64` always divides. `Vec3 / f64`
  is a plain division in both (scx's `Vec3 /=` has the guard).
- **D8. Points and vectors** split into two types; no arithmetic changes.
- **D9. Boxes.** `Aabb2::add` skips infinite points; `Hull2d::add` skips NaN only. An empty box is
  `None` in scx.
- **D10. Intervals.** Same code: no change.
- **D11. Plane axes.** The pin's `PlaneGeom::new` stores `y = normalized(n x x)`; scx's `Frame`
  stores x and z and computes `y = z x x` without normalising again, so y can differ in the last
  bit.
- **D12. Rigid frames** are accepted within 8 eps of unit and square in scx (`Frame::from_axes`)
  against 1e-9 in the pin's `Rigid3::frame`; frames between are refused (or must be made with
  `Frame::new`, which rounds again).
- **D13. Point to line.** `scx_num::line::line_point_distance` (re-exported by `scx_algo::geom`) answers `None` for a direction with
  no length; the pin's `line_point_distance` measures from the line's point. Not compared to the
  bit otherwise.
- **D14. Conic parameter.** An ellipse-arc conic (weight below 1) is evaluated by its angle in scx;
  `point_at(t)`, `derivative(t)` and splits at `t` land elsewhere on the same curve. Not a
  last-bit change: code that stores a parameter on such a segment must move to scx's parameter.
- **D15. Areas.** The pin integrates Bézier and conic area terms by 16 x 5 Gauss-Legendre (exact
  for a cubic up to rounding, approximate for conics and degrees past 4); scx's `Region::area` is
  exact with a stated bound. Last bits for cubics, more for conics and high degrees.
- **D16. Containment.** The pin tests even-odd against a 1e-3 polyline; scx's `Region::classify`
  is exact and answers "on" near the boundary. Points within 1e-3 of a curved side can change
  answer.

## 5. The (b) list for PF1591

Proposed homes, in scx idiom (no app logic, no `Display`, no serde). "Move" means the code exists
in scx and goes to one shared place, its old callers moved onto it.

**scx-num**

- **B1** `Vec2::cross(o) -> f64` (`(x * o.y) - (y * o.x)`) and `Vec2::perp() -> Vec2` (the quarter
  turn counter-clockwise). The private `f64` copies in `scx-planar` call it.
- **B2** `Vec2::{X, Y}`, `Vec2::is_finite`, `Point2::is_finite`.
- **B3** `Point2::lerp` (as `Point3::lerp`).
- **B4** `Vec2::angle() -> f64` (`fmath::atan2`) and `UnitVec2::from_angle(a)` (`fmath::sin_cos`).
- **B5** no new perpendicular: `Vec3::make_unit_ortho_vectors(None)` is scx's "any perpendicular".
  The pin's `any_perp` picks another one (cross with X, or Y when |x| >= 0.9); the app either takes
  scx's or keeps its own rule (c). A second rule in scx would be two implementations of one job.
- **B6** move the point-to-line and point-to-segment distances (`scx_algo::geom::
  line_point_distance`, `segment_point_distance`, their `param_along`) into scx-num as `Point3`
  methods and add the `Point2` forms; `scx-algo` re-exports, and the copies in `scx-curve`
  (`proximity.rs`), `scx-nurbs` (`lines.rs`, arrays) and `scx-planar` (`join.rs`, `cell_grid.rs`)
  call them. scx-num is where a non-scx backend can reach them (requirement 3 of the plan).
- **B9** `Frame` maps a local point and direction to the world and back (the plane's
  `to_world`, `dir_to_world`, `to_local`, with a local z for the height) and moves along its z
  (`offset`). Today this goes through `to_affine()` and an `Option` inverse.
- **B11** `Extent2d::overlaps(&o)`: shared area, edges and corners not counted.
- **B13** move `Rigid2` (turn and shift of the plane: `new`, `onto`, `angle`, `vector`, `point`,
  `then`, `inverse`) from `scx-sheetmetal` to scx-num beside `Frame2`. `Rigid3` folds onto `Frame` +
  `Affine`; its `angle_to` (the turn between two frames) becomes a `Frame` method.
- **B14** `Similarity2` (scale above 0, turn, optional mirror, shift) in scx-num, with the arc rule
  of `ArcMap` (start turned, sweep reversed under a mirror, radius scaled). Segment mapping under
  it: loose `Seg2::mapped` in scx-profile, `Segment::mapped` in scx-planar (`Rigid2::seg` in sheet
  metal becomes a call to it). No closure map (`map_controls`) for arcs.
- **B16** polygon measures on point slices: 2-D signed area (shoelace), even-odd containment, and
  the 3-D vector area (Newell; `polygon_area` becomes its dot with the normal).

**scx-planar** (on the checked `Segment`, `Loop`, `Region`)

- **B12** `Segment::derivatives(s, order)` exactly for order 1 to 4 (`MAX_DERIVATIVE_ORDER`): the
  pin's rules per kind (arc recurrence, forward differences, the rational quotient rule), `None`
  past order 4 or for a value not finite. SolidCraft's G4 blend curve needs it.
- **B15** `Segment::bounds()`: exact for line, arc, circle and ellipse (`ellipse_bounds`); for
  cubic, hyperbola and Bézier the box of the control polygon or the exact extremes, never a
  sampled polyline (the pin's 1e-3 polyline is a sampled answer). Sheet metal's `Seg::hull` moves
  onto it.
- **B16** see scx-num.
- **B17** `Segment::split_at(s)` and `part(s0, s1)`, exact and of the same kind (sheet metal's
  `Seg::split_at` moves here; the loose `Bezier` sub-range already exists).
- **B18** `Segment::closest_param(p)` and `distance_to(p)`: exact for line, arc and circle; for the
  curves the pin samples 64 points and refines each dip by Newton, which ports under an `Owed` tag
  as a sampled method unless a certified root isolation is cheap enough.
- **B19** `Segment::chord_count(tol)` and `polyline(tol)` by the pin's bounds (an arc's bulge,
  Wang's second-difference bound for the polynomial pieces, the conic's), and `Loop` polylines.
  These are proved bounds, not samples.
- **B20** `Region::centroid()` from exact area moments (as `Region::area`), and
  `Region::interior_point()`, a point strictly inside (classified, not guessed).
- **B22** `Segment::length(tol)`: an enclosure of the length (sheet metal's `Seg::length(tol) ->
  Measure` moves here); exact for line, arc and circle. The pin's 16 x 5 Gauss-Legendre gives a
  number with no bound.
- **B21** loose constructors `Loop2::{circle, circle_from, polygon}` in scx-profile, unless
  PF1589 brings them with the move.


## 6. Findings for other rows

- **Loose Bézier refuses at construction.** `scx_planar::profile::Bezier::new` returns an error for
  a degree outside 1..9, and `Seg2::Bezier` holds that checked type. §11 rule 2 says making loose
  data never fails; the pin's `Seg2::Bezier { n, p }` holds any `n`. PF1589/PF1593 should decide
  whether the loose Bézier keeps `n` as data and the check moves to the checked `Segment::bezier`.
- **Two checked 2-D segment types.** `scx_sheetmetal::seg::Seg` and `scx_planar::Segment` do the
  same job; B15/B16/B17 move sheet metal's measures onto `Segment`, after which `Seg` could become
  `Segment` (a sheet-metal row, not PF1591's).
- **Pin duplicates.** `Box2` is a second `Aabb2`, and `crates/math` keeps two sqrt forms of every
  length (`len` and `length`) only to keep goldens still; both collapse to one in scx.
- **No single loose-to-checked entry.** No scx function takes a loose `Loop2` / region to a
  checked `Region` in one call (the readers do it per reader). PF1593's contract tests need one;
  it belongs in scx-planar beside `Region::new`.
