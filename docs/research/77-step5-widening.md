# 77 - Step 5 widening: the fitter, the procedural kinds, surface construction, the volume maps and the ray against NURBS

Written for solidcorex, 2026-11-28. 75 Q1 asked for one note that gives task rows to the five
step-5 pieces about 20 step-7 rows wait on, and 74's SP5 and SP6 wait on two of them. This is that
note. It is a plan: nothing here was built.

The five pieces:

1. **The fitter**: certified approximation of curves (and of pcurves, as the writer's BR9 needs).
2. **The procedural kinds**: revolution, extrusion, offset, sweep and in-volume surfaces.
3. **Surface construction**: compatibility, iso-curves, interpolation, skinning.
4. **The volume maps**: bend, twist and unbend.
5. **The ray against NURBS**: curve against surface where one side is a NURBS.

For each piece the note gives what the pin does (sizes, hazards with file and line), where it goes
in solidcorex, the rules that make its answers certified, and its rows. §7 is the task table, §7.1
the order, §8 the truths, §9 the work counts against the pin, §10 the case against this plan, §11
the open questions and §12 the proposed 04 rows.

- **Labels** (as in 72, 74 and 75): READ (read from the pin's code or ours), MEASURED (counted
  here, method given), JUDGED (a design judgement).
- **Pin paths.** `K/` is the pin kernel's `src/` (the `solidcore` crate). Line numbers are at the
  pin checkout 75 used.
- **Nothing was built or run.** The pin and solidcorex were read with grep, sed and wc only. Every
  cost in §9 is a count of work read from the code, or a figure quoted from an earlier note; none
  is a new timing.

## 1. What exists, and the rulings this plan follows

### 1.1 What solidcorex has at main (READ)

| Crate | Has | Missing for step 5 |
|---|---|---|
| `scx-nurbs` | `KnotVector`, `NurbsCurve<D>` (rational, any dimension) with `point`, `derivs`, `insert_knot`, `split`, `elevate`; `CompatibleCurves` (curves already on one knot vector, edited together, NS3b); `eval_over` over `f64` and `Ivl` | making curves compatible; interpolation; least squares; any fit; a curve-to-curve certificate |
| `scx-nurbs-surface` | `NurbsSurface<D>`, `Net`; evaluation and grids; `insert_knot`, `elevate`, `split`, `reversed`, `swapped`, `transformed` (NS3); enclosures `partials_over_piece`, `partials_over` (NS4); IGES 128 (NS5) | compatibility of surfaces; iso-curve extraction; tensor interpolation; skinning |
| `scx-curve` | `Curve { Line, Circle, Ellipse, Parabola, Hyperbola, Nurbs }`, `Curve2` (with `OnChart`, `AngleLine2`, `AngleWave2`), both `#[non_exhaustive]` | none of its own; the curve side of the procedural kinds is §3.4's question |
| `scx-surface` | `Surface { Plane, Cylinder, Cone, Sphere, Torus, Nurbs }` (`#[non_exhaustive]`, at most 128 bytes); `AnyCurve`; exact `pcurve_of` (never fits); certified `gap` (SU6) on analytic surfaces; `hull` (certified Bézier hulls); `nurbs_invert` (certified branch and bound through `scx_algo::global_solve`); `intersect_curve` for analytic pairs | a `Procedural` arm; the gap on a NURBS surface (`GapError::Pending(NurbsSurface)`, `gap.rs:1027, :1459`); any intersection with a NURBS side (`SurfaceError::NurbsIntersection`, `intersect.rs:158, :161`); the volume maps |
| `scx-bodyq` | the ray cast (`rays.rs`): 13 fixed directions, the tube test of edges | NURBS faces and edges: `Unsupported(Nurbs)` at `rays.rs:274` |

Two things already done make two of the five pieces smaller than 75 assumed:

- **Knot insertion and degree elevation exist** on curves and surfaces (NS3, NS3b). MK11, MK15b and
  MK17 need only compatibility and iso-curves on top (§4).
- **The certified gap exists** for curves against analytic surfaces and for pcurves (SU6). The
  fitter's certificate is that gap at the same parameter; only its NURBS-surface arm is missing
  (§2.4, row FT4).

Two private copies of one second-order interval jet exist (`scx-surface/src/gap.rs:308`, in one
variable; `scx-ssi/src/general/patch.rs:230`, in two). The fitter needs the one-variable jet in
`scx-nurbs`, below both, so FT3 moves it to `scx-num` (READ; JUDGED).

### 1.2 Rulings this plan follows

From 75 §1.2: R2 (no retry), R3 (no tolerance ladders: coincidence is `max(res, acc1, acc2)`), R4
(build exactly, never build then recognise), R5 (choose before building, by a predicate on the
input), R6 (caps become a fixed per-operation budget, and an unproved part is recorded, not
refused), R7 (`Made<R>`/`Done<C>`, no out-params), R8 (no global modes), R10 (no sampled
acceptance). From 04: D10 (row 130: pcurves exact where a closed form exists, else fitted by the
writer before finish, to edge accuracy + face accuracy + G), row 128 (a non-similarity on an
analytic surface gives NURBS whose pcurves step 5 refits), rows 43 and 93 (offset and blend bounds
`Unproven` until certified; a span bound carries its uv region), row 225 (the certified SSI curve
is `Curve::Nurbs` with a `Certified` record; "change if a step-5 case needs C10's procedural arm").
From 01 §4.1: a surface's accuracy lives only in its procedural payload; a span bound may be used
only for a trim whose uv box lies inside the span's region; any edit to the net certifies again.

### 1.3 The certification rule for every row (JUDGED)

Every approximation this note plans returns, for each span it made, a `SpanBound`:

```rust
pub struct SpanBound { pub span: Extent1d /* or Extent2d */, pub bound: Length, pub basis: Basis }
```

- `basis` is `Basis::Certified(Cert)` when the bound is proved (rounding included), and
  `Basis::Unproven(Cert)` when the fixed per-operation cap was reached first: the bound is then the
  one the search reached, and the `Cert` is the one that would prove it. It is never `Measured`.
- No acceptance is decided by samples. A sample may seed a fit (choose where knots go); it never
  decides that a fit is good.
- The cap is a constant of the operation (a span count, a cell count), not the caller's remaining
  budget, so the answer is a function of the input (as 04's loft pairing row). `Budget` and `Stop`
  still bound the work and stop it: running out is `Exhausted`, never a partial answer.
- The caller decides what an `Unproven` span means: the writer records it (`Raise`, R6), a loft
  records it as the face's accuracy, a refusal is never the fitter's choice.

## 2. The fitter

### 2.1 What the pin does (READ)

The pin has three fitters, of very different quality.

- **The solidcore-native certified refit** (`K/nurbs/crv_fit/within.rs`, 956 lines,
  `refit_within`): a clamped spline of a given degree through the source's ends, optionally along
  given end directions, with the fewest spans a halving search finds whose certified distance from
  the source is within the tolerance. Each round fits samples by least squares at their parameters
  (`approx_end_directions`) and certifies the fit span by span
  (`K/nurbs/crv_deviation.rs`, 1,213 lines, `certified_distance_by_span`: both curves cut into
  Bézier pieces over their common breaks, raised to one degree, the bound the largest control-point
  difference, every rounding counted). The span with the largest bound is halved. Its knot choice
  does not depend on the tolerance, so a looser tolerance's knots are among a tighter one's. It
  stops at `most` control points with the last fit past the tolerance. Non-rational 3D B-spline
  sources only. This is the design to port.
- **The SMLib fitting library** (`K/nurbs/crv_fit/` p1-p4 and `end_directions.rs`, 5,185 lines;
  `K/nurbs/srf_fit.rs`, 938; `K/nurbs/crv_approx.rs`, 746; `K/nurbs/fit_arrays.rs`, 304):
  parameterisation (uniform, chord, centripetal), knot vectors (averaging, Piegl and Tiller's
  approximation knots), interpolation with given parameters, with end derivatives, with tangents,
  least squares, weighted least squares, the tensor versions. The algorithms are the NURBS Book's;
  the shapes are C's.
- **The pcurve fitter** (`K/intersect/surface_drop_lib/`, 12,764 lines, `drop_curve`; called by
  `create_uv_trim_curve_fitted`, `K/topology/edgeuse/p3.rs:518`, at `fit_tolerance`, :426): it
  drops the curve's start to the surface, walks each span of the curve's cache with
  `get_next_point`, tests each span with `test_span_accuracy`, subdivides until it passes, and joins
  the passing spans into uv B-splines. A plane section of a cylinder gets its exact rational uv
  curve first (WR-680).

### 2.2 Idiom hazards (READ)

| Where | Hazard | Kind |
|---|---|---|
| `K/intersect/surface_drop_lib/p1.rs:516` | `test_span_accuracy` accepts a span on **three interior samples** lying on surface normal lines through the curve | sampled acceptance (R10) |
| `p1.rs:499-503` | a span shorter than a thousandth of its interval **always passes** | failing default |
| `p1.rs:574-576` | a failed `is_point_on_normal` becomes `(false, 0.0, 0.0)` | swallowed error |
| `p1.rs:446` | `angle_between(..).unwrap_or(0.0)` | failing default |
| `p3.rs:3631-3822` | literal `1e-4` acceptance tolerances in the end-point re-drops | tolerance literal |
| `K/topology/edgeuse/p3.rs:426-470` | `fit_tolerance` reads the edge tolerance, then a cached or freshly computed gap, then caps; the fit's target depends on what set the tolerance before | order-dependent target (research 34) |
| `p3.rs:518` | `opt_drop_curve_fail: Option<&mut DropCurveFail>` | out-param |
| `K/nurbs/crv_approx.rs` (module docs) | upstream leaves a control point uninitialised on parallel end tangents; `MAX_APPROX_SAMPLES` | cap; undefined upstream |
| `K/nurbs/crv_fit/p1.rs:162, :183, :203`, `p2.rs:121`, `p3.rs:105, :126` | `flag() -> i32` on the option enums: integer modes kept for the C tables | integer modes |
| `K/nurbs/crv_fit/within.rs:134` | `most: usize` caps the search; the last fit past the tolerance is returned with no record of which spans are past it beyond the result's fields | cap without a recorded basis |

### 2.3 Where it goes (JUDGED)

| Pin | solidcorex | Row |
|---|---|---|
| `crv_deviation` (`certified_distance_by_span`, `certified_distance_floor`, `interpolation_bound`) | `scx_nurbs::deviation` | FT1 |
| `crv_fit` p1-p4, `end_directions` (interpolation, least squares, end conditions, knot vectors) | `scx_nurbs::fit` | FT2 |
| `refit_within`, generalised to any source curve | `scx_nurbs::fit::within`, with the source a `CurveFn<D>` | FT3 |
| (none: `gap.rs` returns `Pending`) | the NURBS arm of `scx_surface::gap` | FT4 |
| `drop_curve`, `create_uv_trim_curve_fitted` | `scx_surface::fit_pcurve` | FT5 |
| `fit_tolerance`, the writer's eager fit | `scx_brep` writer (BR9), the target D10 states | FT6 |
| `srf_fit` (tensor interpolation and least squares) | `scx_nurbs_surface::fit` | CN3 (§4) |
| (none) `SurfaceFn` approximation | `scx_surface::approximate` (01 §1.1, §7.3) | FT7 |

### 2.4 Proposed shape (JUDGED)

```rust
// scx-nurbs
pub trait CurveFn<const D: usize> {
    fn eval<T: Ranged>(&self, t: T) -> [T; D];      // generic over f64, Ivl and the jets
    fn domain(&self) -> Extent1d;
    fn breaks(&self) -> &[f64];                      // where the source may not be smooth
}
pub struct FitAim { pub within: Length, pub degree: usize, pub ends: Ends }
pub enum Ends { Free, Points, Directions { start: Option<UnitVec>, end: Option<UnitVec> } }
pub struct Fitted<const D: usize> { pub curve: NurbsCurve<D>, pub spans: Vec<SpanBound> }
pub fn fit_within<const D: usize>(source: &impl CurveFn<D>, aim: &FitAim,
    budget: &mut Budget, stop: &Stop) -> Result<Fitted<D>, FitError>;

// scx-surface
pub fn fit_pcurve(edge: &Curve, ce: &Extent1d, s: &Surface, se: &Extent2d, aim: Length,
    budget: &mut Budget, stop: &Stop) -> Result<Fitted<2>, FitError>;
```

- **The certificate** of a span is the same-parameter distance `sup_t |F(t) - C(t)|` over it,
  bracketed by SU6's branch and bound (the chord bound with the jet's second derivative), and, when
  the source is itself a non-rational B-spline, FT1's control-point bound, whichever is smaller.
  Same parameter is stronger than Hausdorff and cheaper (no foot points).
- **A pcurve's certificate** is `pcurve_edge_gap` (SU6): `sup_t |S(p(t)) - C(t)|` at the edge's own
  parameter, which bounds the edge's gap from the face too. The fit is made in uv, but accepted in
  3D, so the aim is a length (D10's sum), never a uv tolerance.
- **The uv source** is `t -> invert(S, C(t))`. On an analytic surface the inverse is the closed
  form (`chart_invert`, periodic unwrap as `pcurve_of` does it, poles through `OnChart`). On a NURBS
  surface it is `nurbs_invert`, seeded by the previous sample, and its certified foot makes the
  sampled source exact enough to seed; the certificate is still the 3D gap.
- **Exact first** (R4, R5): `fit_pcurve` is called only where `pcurve_of` has no closed form. The
  pin's exact cylinder section (WR-680) is already `OnChart`'s.
- **The cap** is a constant span count per call (the pin's `most`); a span past the aim at the cap
  is `Unproven` with its bound (§1.3).
- **`FitError`**: `Refused(BadAim | DirectionAgainstTangent | DomainEmpty)`, `Exhausted`,
  `Stopped`, `Defect(..)`. No `i32` flags; the option enums are plain Rust enums.

## 3. The procedural kinds

### 3.1 What the pin does (READ)

| Kind | Pin file | Lines | How it is stored |
|---|---|---|---|
| Revolution | `K/surface/surf_of_revolution.rs` + p1-p3 | 6,204 | its own kind, generator + axis frame; `make_nurb` builds the exact rational net |
| Extrusion | `K/surface/surf_of_extrusion.rs` + p1, p2, `plane_patch` | 9,733 | its own kind; `make_nurb` |
| Offset | `K/surface/offset_surface.rs` | 4,974 | its own kind, `Base(uv) + d N(uv)` from the base's derivatives to third order; step-off at poles; extension of a B-spline base |
| Screw sweep | `K/surface/procedural_sweep.rs` | 1,363 | **a B-spline face with the definition riding on it** (#2572); the net's bound in closed form (`lift_error_bound`, `offset_error_bound`, rounded intervals, never sampled) |
| Path sweep | `K/surface/procedural_sweep/path.rs` | 1,353 | the same, the profile carried in the path's rotation-minimising frame; the bound an enclosure over up to `MAX_CELLS = 400_000` cells |
| Blend | `K/surface/procedural_blend.rs` | 2,558 | a B-spline net with its definition (step 9's, not this note's) |
| In-volume | `K/surface/srf_in_volume.rs`, `K/curve/crv_in_volume.rs` | 3,348 | its own kind; never constructed outside tests (75 §5.1) |
| Offset curve | `K/curve/offset_curve.rs` | 1,174 | its own kind, base moved along `C' x N` |

The swept and blend surfaces choose between the net and the definition through `NetScope`
(`K/surface/procedural_blend.rs:158`): a scope on the kernel, with a thread-local depth in the fork,
that makes a query read the net when the scope's tolerance is at or above the net's bound and the
definition otherwise.

### 3.2 Idiom hazards (READ)

| Where | Hazard | Kind |
|---|---|---|
| `K/surface/procedural_blend.rs:158` (`NetScope`) | which geometry a query reads depends on a scope entered elsewhere on the kernel | global mode (R8) |
| `K/surface/procedural_sweep.rs` module docs | "an extension, a mirror, an offset and any other new surface keep none" of the definition: it is silently dropped | silent loss of exactness |
| `K/surface/surf_of_revolution/p1.rs:1152, :1155` | `unwrap_or(0.0)` on derived angles | failing default |
| `p1.rs:1458` | `pv_eval.get(i).copied().unwrap_or(Vec3::UNDEF)` | failing default |
| `p1.rs:1172`, `K/surface/surf_of_extrusion/p2.rs:1865` | `let _ = ..set_min_max(..)`: a failed domain set is dropped | dropped status |
| `K/surface/surf_of_extrusion/p2.rs:683, :1000` | `unwrap_or(f64::INFINITY)`, `unwrap_or(0.0)` | failing default |
| `K/surface/offset_surface.rs:2729-2739` | knot access `unwrap_or(f64::NAN)` | failing default |
| `offset_surface.rs:171` | `SS_UNKNOWN: u32 = 16` singularity flags as integers | integer modes |
| `K/surface/procedural_sweep/path.rs:74, :81` | `FITTED_GOAL = 1e-7`, `EXACT_GOAL = 1e-8` absolute goals for the enclosure, tied to `ZONE_TOL_3D = 1e-5` and "parts up to about a hundred mm" | tolerance literals |
| `K/surface/procedural_sweep.rs:98, :101` | `SUP_REL = 1e-3`, `SUP_STEPS = 4096` | caps |

### 3.3 Proposed shape (JUDGED)

```rust
// scx-surface
pub enum Surface { Plane(..), Cylinder(..), Cone(..), Sphere(..), Torus(..),
                   Nurbs(Arc<NurbsSurface<3>>), Procedural(Arc<Procedural>) }
pub struct Procedural { def: Definition, net: Arc<NurbsSurface<3>>, spans: Vec<SpanBound /* uv */> }
#[non_exhaustive]
pub enum Definition {
    Revolution { generator: Curve, axis: Frame },        // PK1
    Extrusion { generator: Curve, along: Vec3 },         // PK1
    Offset { base: Surface, distance: Length },          // PK2
    Sweep { profile: Curve, motion: Motion },            // PK3a (Screw), PK3b (Path)
    InVolume { base: Surface, map: VolumeMap },          // PK4
}
```

- **One arm, one mechanism** (01 C10). The definition is evaluated generically over the scalar
  (`f64`, `Ivl`, the jets), so a query that wants the exact surface gets it with interval
  enclosures for free. The net is a B-spline whose per-span bounds against the definition are
  certified, each with its uv region.
- **No `NetScope`** (R8). A query states its accuracy, as every query already does through
  `Resolution`. The rule: a query reads the net, with the span's bound folded into its coincidence
  (R3: `max(res, acc1, acc2, bound)`), when the bound is within the query's zone; otherwise it reads
  the definition. The choice is per call, from the call's own arguments.
- **The net is a cache that is part of the value.** It is built once when the kind is made and
  never edited; any edit makes a new `Procedural` with new bounds (01 §4.1, 04 row 93).
- **Revolution and extrusion nets are exact.** With the NURBS-compatible parameterisation (01 C10,
  63 D13), revolving or extruding a B-spline or conic generator is a rational tensor product, the
  definition point for point: the bound is the rounding of forming the net only. These two kinds
  exist for what the net loses: the axis or direction (coaxial and parallel tests, the STEP
  `SURFACE_OF_REVOLUTION` and `SURFACE_OF_LINEAR_EXTRUSION` round trip of SP6, the plane-snap and
  pole rules of MK4).
- **Analytic first** (R4, R5). A constructor builds the analytic kind wherever one exists (MK4
  builds the cone, sphere and torus from lines and arcs). `Procedural` holds only what has no
  analytic kind: a revolution of a NURBS generator, or of a line skew to the axis (a hyperboloid).
- **Edits keep exactness.** A rigid motion or a mirror moves the definition and the net together
  (both exactly). A non-similarity is the same rule as 04 row 105: the definition is dropped only
  where the map does not keep it, and the result is a new `Procedural` or a `Nurbs` with a
  certified record, never a silent loss.
- **Size.** The arm is one `Arc`, so `Surface` stays within its 128-byte limit.
- **Offset** (PK2) follows research 55: the interval Taylor model with adaptive bisection, centred
  second order within a C² patch of the base, through the offset formula; where 55's bound does not
  yet hold, the span is `Unproven` (04 rows 43, 93). An offset past the base's least radius of
  curvature on a span is refused with that span (`Refused(SelfIntersecting { at })`), decided by an
  enclosure of the principal curvatures, never by sampling.
- **Sweep** (PK3a, PK3b) ports the pin's two motions with their certificates: the screw's
  closed-form bound and the path's enclosure. The cell cap becomes a constant per operation; the
  absolute goals become the document's resolution.

### 3.4 Row 225 and the curve side (JUDGED)

Row 225 says no procedural arm is needed for the SSI curve in step 5, and asks to change that if a
step-5 case needs it. For **surfaces** three cases do: SP6 (revolution, extrusion and offset kinds
from STEP kept as themselves), MK4b (a revolution of a NURBS generator that must stay coaxial for
later Booleans), and DF2 (faces with no exact image under a map, whose pcurves stay the source's
only if the surface is the exact image). For **curves** none does yet: the SSI curve stays
`Curve::Nurbs` with its `Certified` record (225), and the in-volume and offset curve images are
fitted by FT3 with their record. Q1 and Q2 ask the coordinator to confirm both halves.

## 4. Surface construction

### 4.1 What the pin does (READ)

| Work | Pin | Lines |
|---|---|---|
| Curve compatibility | `K/nurbs/crv_tool/p2.rs:1437-1555` (`make_compatible`, `_knot_tol`, `_adj_knots`) | about 150 of 3,154 |
| Surface knot work, iso-curves, patches | `K/nurbs/srf_tool/p1.rs` (`insert_knot` :237, `extract_iso_crv` :918, `insert_knots` :1069, `extract_patch` :1275) | 1,613 |
| Surface compatibility, join | `K/nurbs/srf_tool/p3.rs:817` (`make_compatible`), `p4.rs:68` (`make_compatible_uv`) | 1,594 |
| Skinning | `K/nurbs/srf_adv/p3.rs:1294` (`create_skin_srf`), `p4.rs:377` (boundary derivatives), `p5.rs:315` (boundary continuity) | 4,881 |
| Coons, Gordon, n-sided | `K/nurbs/srf_adv/p4.rs:258` (`create_coons_srf`), `K/nurbs/gordon.rs` (1,294), `K/nurbs/n_sided.rs` (311) | |
| Swung, translational, scaled sweeps | `srf_adv/p3.rs:1208, :1246`, `p6.rs:260-334` | |
| Loft certificate | `K/nurbs/certificate.rs` | 2,021 |

### 4.2 Idiom hazards (READ)

| Where | Hazard | Kind |
|---|---|---|
| `K/nurbs/srf_tool/p3.rs:810-817` | `make_compatible(sur: &mut [Surface], ..)`: knots of different surfaces within a knot-merge tolerance are **moved to their average** (the geometry changes, unmeasured); on an error "the surfaces are left as far as upstream got" | in-place mutation; partial result; unmeasured edit |
| `K/nurbs/crv_tool/p2.rs:1437, :1555` | `make_compatible_knot_tol(curves: &mut [Curve], knot_tol)`, `make_compatible_adj_knots(.., tol)`: the same knot moves on curves | as above |
| `K/nurbs/srf_adv/p3.rs:1294-1300` | `create_skin_srf(cur: &mut [Curve], cmp: bool, cld: bool, deg, dir, knot_tol)`: two behaviour bools; the input curves are mutated | bool modes; in-place mutation |
| `srf_adv/p3.rs:1311-1326` | closure decided by `curves_are_coincident(.., MODEL_TOL)` on the first and last curves | tolerance test deciding topology |
| `srf_adv/p3.rs:1330` | `Direction::UV` is a run-time `CallFailed` | a type that admits a wrong value |
| `srf_adv/p3.rs:89` | `KNOT_TOL = 1e-6` absolute | tolerance literal |
| `K/primitive/primitive_creation/p2/skin.rs:98` (75 §4.2) | `tol * 1000` | tolerance ladder |
| `K/nurbs/gordon.rs:536, :538` | `REFIT_MOST = 64`, `REFIT_FIRST = 8` crossing refits, doubling | cap |
| `K/nurbs/srf_adv/p4.rs:258` | `create_coons_srf(cur_u: &mut [Curve; 2], cur_v: &mut [Curve; 2])`: corners averaged (`combine2_pts(0.5, ..)`, :268) when the boundaries do not meet | in-place mutation; unmeasured repair |

### 4.3 Proposed shape (JUDGED)

```rust
// scx-nurbs
impl<const D: usize> CompatibleCurves<D> {
    pub fn from_curves(curves: &[NurbsCurve<D>]) -> Result<Self, NurbsError>;   // CN1
}
// scx-nurbs-surface
impl<const D: usize> NurbsSurface<D> {
    pub fn iso(&self, axis: ParamAxis, t: f64) -> Result<NurbsCurve<D>, NurbsError>;   // CN2
    pub fn restrict(&self, uv: &Extent2d) -> Result<Self, NurbsError>;                // CN2
}
pub struct CompatibleSurfaces<const D: usize> { /* one axis's knots and degree shared */ } // CN2
pub fn interpolate(rows: &CompatibleCurves<D>, params: &[f64], degree: usize, ends: &[End])
    -> Result<NurbsSurface<D>, NurbsError>;                                            // CN3
pub fn skin(sections: &CompatibleCurves<3>, params: &[f64], degree: usize, how: Skin)
    -> Result<Skinned, NurbsError>;                                                    // CN4
pub enum Skin { Open { start: End, end: End }, Closed }
pub struct Skinned { pub surface: NurbsSurface<3>, pub through: Length /* certified */ }
```

- **Compatibility is exact.** Domains are mapped affinely to the first curve's (an exact relabelling
  of knots), degrees raised to the highest (`elevate`), the union of knots inserted, and
  non-rational curves given unit weights. No knot is moved: two knots a tolerance apart stay two
  knots. The inputs are borrowed and the result is new, so an error changes nothing.
- **Iso-curves are exact**: insertion to full multiplicity, then the row of the net (the pin's
  `extract_iso_crv` method, not its shape).
- **Skinning interpolates exactly** through the compatible sections at the given parameters, so the
  sections lie on the surface up to the rounding of the solve. `through` is that rounding, bounded
  by FT1's `interpolation_bound` on the net's columns; the surface is the definition (a loft's
  between-section shape is a choice, not an approximation of something else). MK10's span
  certificate bounds the rest.
- **Closure is input** (R5). `Skin::Closed` is chosen by the caller from what it knows (a loft's
  `closed` option, a revolve-like section ring). A `Closed` skin whose first and last sections are
  farther apart than the document's coincidence is `Refused(NotClosed { gap })`, measured by FT1's
  certified distance, never a silent open skin.
- **End conditions** are `End` values (free, tangent, curvature, the pin's boundary derivative and
  continuity skins), one type for curves and surfaces, so MK12's Hermite ends G0-G3 use the same
  solver.
- **Coons, Gordon and n-sided are MK11's** (75), built on CN1-CN3: corners that do not meet are
  refused with the gap, never averaged.

## 5. The volume maps

### 5.1 What the pin does, and its hazards (READ)

75 §5.1-§5.4 cover them: `K/surface/bend_volume.rs` (1,973), `twist_volume.rs` (1,208),
`unbend_volume.rs` (1,671), `srf_in_volume.rs` (1,370), `K/curve/crv_in_volume.rs` (1,978), the
generic `Volume` chain (`surface/volume/p1.rs`, 3,278; `p2.rs`, 2,057); `BSplineVolume` a stub. The
hazards: twelve `unwrap_or` in `volume/p2.rs`, mostly `Vec3::UNDEF`; `bend_volume.rs:178` and
`unbend_volume.rs:177` map an error to `(Vec3::Z, false)`; dropped statuses at
`bend_volume.rs:648, :741, :847`; `EvalOptions` with four behaviour bools (`p1.rs:202`); exactness
decided by a 6×6 sample; inversion by a guess and a point solve. Lessons WR-45, WR-46, WR-59, WR-60.

### 5.2 Proposed shape (JUDGED)

```rust
// scx-surface
pub enum VolumeMap { Bend(Bend), Twist(Twist), Unbend(Bend), Chain(Arc<[VolumeMap]>) }
impl VolumeMap {
    pub fn map<T: Ranged>(&self, p: Point3<T>) -> Point3<T>;            // closed form
    pub fn inverse(&self, q: Point3) -> Result<Point3, MapError>;       // closed form
    pub fn image(&self, s: &Surface) -> Image;                          // decided by kind and frame
}
pub enum Image { Exact(Surface), Procedural /* PK4 */, Refused(MapRefusal) }
```

- **The maps are closed forms and so are their inverses.** Bend sends `(u, v, w)` to
  `(u cos(v/d), u sin(v/d), w)`; its inverse is `(r, d atan2(y, x), w)` with `r = |(x, y)|`, valid
  off the axis and within the bent angle. Twist's inverse is the opposite rotation at the same
  height. No guess and no point solve (the pin's inversion) is needed.
- **The derivatives** are those of the closed form, evaluated over the jets, so WR-45 (third-order
  terms) and WR-46 (the sign of Duw) cannot recur: the chain rule is the scalar type's.
- **Exactness is a predicate** on the face's kind and its frame relative to the map (R4, R10): the
  pin's three bend cases and their unbend inverses, and the twist's (a plane normal to the axis; a
  cylinder or cone coaxial with the axis maps to itself, which the pin misses). Every other face is
  PK4's in-volume kind.
- **Curves** map exactly by the same kind of rule (a line along the bend axis stays a line; a
  radial line maps to a line; a circumferential line to an arc); any other curve image (a line
  parallel to a twist axis is a helix) is fitted by FT3 with its certificate (§3.4).
- **Boxes** are the closed form over intervals, so WR-59 and WR-60 (box bounds and trimming across
  the period) are the interval arithmetic's, not hand-written cases.
- A body meeting the bend axis is DF1's `Refused(MeetsAxis)`; `inverse` on the axis is
  `MapError::OnAxis`.

## 6. The ray against NURBS

### 6.1 What the pin does (READ)

- **The ray tracer** (`K/intersect/ray_tracer.rs`, 2,132 lines): a voxel grid of surface
  subdivision leaves, a 3D DDA walk along the ray, and a local Newton solver per leaf
  (`Lsi3LocalSolver::local_solve`), whose status `fire_ray` ignores while using its outputs
  (module docs, "Out-params"). `set_solver_tolerance` is a setter; tolerances `1e-4`, `1e-8` are
  the tests' constructor arguments.
- **Classification** (`K/topology/shell.rs:1205` `ray_fire`, `:1556` `ray_brep_solve`;
  `K/topology/brep/p9.rs`): rays from three sample points per face use along its normal, or random
  directions from the kernel's seed (ND-1), with a retry on any failed status ("infinite region
  shell retry exceeded its single retry", `p9.rs` near :405); a NURBS hit is the topology solver's
  curve solve against the B-rep.

### 6.2 Idiom hazards (READ)

| Where | Hazard | Kind |
|---|---|---|
| `K/intersect/ray_tracer.rs` (`fire_ray`) | the local solve's status is ignored, its outputs used | swallowed error |
| `ray_tracer.rs` (`set_solver_tolerance`) | a setter on the tracer | setter |
| `ray_tracer.rs:1611` | `point + 0.0001 * shadow_vec` | tolerance literal |
| `K/topology/shell.rs` (`is_inner_shell_of` docs) | random ray directions and dithers from the kernel's seed | non-determinism by seed |
| `K/topology/brep/p9.rs:380-405` | retry on any failed ray status | retry (R2) |

solidcorex's `rays.rs` already fixes the last three for analytic bodies: 13 fixed directions in
general position, no random draws, a ray that decides nothing is `Unclean` and the next direction is
tried. Only the NURBS arms are missing.

### 6.3 Proposed shape (JUDGED)

`intersect_curve` keeps its signature and its `CurveSurfaceHit` answer; its two `NurbsIntersection`
returns are replaced by two arms.

- **RY1, a NURBS curve against an analytic kind.** Each Bézier span of the curve, substituted into
  the kind's implicit form in its own frame, is a polynomial in the span's parameter: degree `2p`
  for a plane's square-free height (degree `p`), a sphere, cylinder or cone (`2p`), and `4p` for a
  torus; a rational curve gives the same degrees in homogeneous form (the weight's powers multiply
  through). Roots are isolated in Bernstein form with a certified bound (the same isolation the
  analytic arms use); a span whose polynomial is zero within its coefficients' bound is an
  `Overlap` piece. Contact (crossing or tangent) is the certified sign of the polynomial's
  derivative at the root's enclosure. This is what `rays.rs`' tube test needs for a NURBS edge
  (the tube is a cylinder).
- **RY2, a line (and any analytic curve) against a NURBS surface.** The surface's Bézier patches
  (`hull`, certified) are culled by the ray's slab, then each surviving patch is solved by Krawczyk
  on `(u, v, t)` through `scx_algo::global_solve` (as `nurbs_invert` is), with `Budget` charged per
  box. A box the solve cannot decide within its fixed depth is returned as undecided, which the
  caller reads as `Unclean` (the ray decides nothing; the next direction is tried). Tangency is the
  certified sign of `n . d`, the same `GRAZE` rule as the analytic hits.
- **RY3** lifts `Unsupported(Nurbs)` in `scx-bodyq`'s cast and classification. It is a small row,
  kept separate because ST3, BW5, HL2 and BO23 all go through it.
- **Deferred: a NURBS curve against a NURBS surface.** No step-6 or step-7 row reaches it outside
  the SSI (SM9 handles faces against faces), so it stays `NurbsIntersection` (Unsupported) by name
  (Q5).

## 7. Task table

Model: Opus where a certificate or a new kind is the work; Sonnet where the work is a port with
closed-form tests. "Unblocks" names the step-6 and step-7 rows (74 §8, 75 §7) each row lifts,
directly or through the rows after it. No row adds a Cargo edge that layers.txt forbids: every row
lives in a crate that already depends on what it calls.

| Id | Crate | Work | Needs | Unblocks | Model |
|---|---|---|---|---|---|
| FT1 | nurbs | `scx_nurbs::deviation`: the same-parameter certified distance of two B-spline curves, by span and whole, its floor, and `interpolation_bound` (port of the pin's native `crv_deviation`, its 20 tests); rational curves through homogeneous points | — | FT3, CN4 (closure gap, `through`), PK1 (net rounding) | Sonnet |
| FT2 | nurbs | `scx_nurbs::fit`: parameterisations, knot vectors (averaging, approximation), interpolation at given parameters with `End` conditions (point, tangent, curvature, G0-G3 Hermite), least squares and weighted least squares, banded solves; enums, not `i32` flags | — | FT3, CN3, MK12 (Hermite ends) | Sonnet |
| FT3 | nurbs, num | `fit_within` on a `CurveFn<D>` source: the pin's halving search, each span certified by SU6's same-parameter branch and bound (or FT1 on a B-spline source), constant span cap, `Unproven` past it; `Jet2` (one variable) moved from `scx-surface` to `scx-num` | FT1, FT2 | FT5, VM2, SF1 (the rest), and through FT5 all below | Opus |
| FT4 | surface | The NURBS arm of `gap`: `curve_surface_gap` and `pcurve_edge_gap` on a NURBS surface (lift `Pending::NurbsSurface`): pieces cut at the surface's knots and the curve's, the bound through `partials_over_piece` (NS4) by the chain rule | — | FT5 on NURBS faces, `cap.rs` NURBS targets (bodyq), CF4's gaps, BO23 | Opus |
| FT5 | surface | `fit_pcurve`: uv source by the closed-form inverse (analytic) or `nurbs_invert` (NURBS), periodic unwrap and poles as `pcurve_of`, fit by FT3 in uv, accepted by `pcurve_edge_gap` in 3D at the edge's parameter; exact pcurves first. Analytic faces with FT3 alone; NURBS faces after FT4 | FT3; FT4 for NURBS faces | BO24, BO13b, SF1, BO23 (stage 5), SP5, FT6 | Opus |
| FT6 | brep | The writer (BR9): fit each missing pcurve before finish to D10's aim (edge accuracy + face accuracy + G), record `Certified` or `Unproven` (`Raise`); the refit after a non-similarity (04 row 128) lifting `Unsupported` under that map | FT5 | SP5, BO23, 04 row 128's transforms, every step-7 constructor that writes a NURBS face | Opus |
| FT7 | surface | `SurfaceFn` and `approximate(f, aim)`: tensor interpolation (CN3) at chosen parameters, each span's bound by research 55's interval Taylor model with its uv region, halving per direction, constant cap; an `f64`-only evaluator gets `Unproven` (01 C10) | CN3, FT3 (the halving rule) | PK2, PK3b, PK4 | Opus |
| CN1 | nurbs | `CompatibleCurves::from_curves`: exact compatibility (affine domains, elevation, knot union, unit weights), borrowed inputs, no knot snapping | — | MK17, CN4, MK11 (Coons) | Sonnet |
| CN2 | nurbs-surface | `iso` (exact, by insertion to full multiplicity), `restrict` to a uv box, `CompatibleSurfaces` along one axis | — | MK15b, MK11 (Gordon) and through it RP6 | Sonnet |
| CN3 | nurbs-surface | Tensor interpolation and least squares at given parameters (rows by FT2 on `CompatibleCurves`, then columns); Bernstein restriction and products for MK10's certificate | FT2 | CN4, FT7, MK10 | Sonnet |
| CN4 | nurbs-surface | `skin(sections, params, degree, Skin)` exact through the sections, `through` certified, `Skin::{Open { start, end }, Closed}`, `Refused(NotClosed)` by FT1's distance; boundary derivative and continuity ends as `End` | CN1, CN3, FT1 | MK10 (and MK10b), MK12 (and MK12b), MK11 (Gordon's network) | Opus |
| PK1 | surface | `Surface::Procedural` with `Definition::{Revolution, Extrusion}`: exact rational nets (rounding bound only), definition over `Ranged`, the per-call net-or-definition rule (§3.3), every `Surface` query's arm (eval, jets, boxes, hulls, invert, gap, intersect, to_nurbs, edit, transform); no `NetScope` | — | MK4b, SP6 (revolution, extrusion), PK2-PK4 | Opus |
| PK2 | surface | `Definition::Offset`: research 55's certified bound, `Unproven` where 55 does not hold yet (04 rows 43, 93), `Refused(SelfIntersecting)` by a curvature enclosure | PK1, FT7 | SP6 (offset), step 10's offset | Opus |
| PK3a | surface | `Definition::Sweep` with `Motion::Screw`: the pin's closed-form bound (`lift_error_bound`, `offset_error_bound`) and radial law ported; its 5 tests | PK1 | MK6 | Opus |
| PK3b | surface | `Motion::Path`: the profile in the path's rotation-minimising frame (MK7a's `frames`), twist and end scale as motion data, the net's bound by enclosure with a constant cell cap and the resolution as goal | PK1, FT7 | MK7b, and through it MK8 | Opus |
| PK4 | surface | `Definition::InVolume { base, map }`: definition through VM1's closed form, net by FT7; the face's pcurves unchanged | PK1, VM1, FT7 | DF2 (and DF3's in-volume truths) | Sonnet |
| VM1 | surface | `VolumeMap::{Bend, Twist, Unbend, Chain}`: closed forms over `Ranged`, closed-form inverses, interval boxes, `image` by kind and frame (§5.2); the pin's map truths | — | DF1, and through it DF2, DF3 | Opus |
| VM2 | surface | Curve images: exact by rule (lines, arcs), else FT3's certified fit | VM1, FT3 | DF1's curved edges, DF2 | Sonnet |
| RY1 | surface | `intersect_curve` for a NURBS curve against the analytic kinds: Bernstein substitution per span, certified roots, contact and overlaps | — | `rays.rs`' tube test on NURBS edges (RY3), BW5, ST3, BO23 | Opus |
| RY2 | surface | `intersect_curve` for an analytic curve against a NURBS surface: hull culling, Krawczyk on `(u, v, t)` through `global_solve`, undecided as `Unclean` | — | RY3, BO23 (stage 6), BW5, ST3, HL2 | Opus |
| RY3 | bodyq | Lift `Unsupported(Nurbs)` in the cast and the classification (`rays.rs:274` and the face hits) on RY1 and RY2 | RY1, RY2 | BO23, ST3, BW5, HL2, `classify_point` on any NURBS body | Sonnet |

21 rows: 13 Opus, 8 Sonnet.

### 7.1 Order and what can start now

**Can start now** (no step-5 dependency): FT1, FT2, FT4, CN1, CN2, PK1, VM1, RY1, RY2.

Ordered by how much waits on them (step-6 and step-7 rows lifted, directly or through later rows):

| Row | Lifts | Count |
|---|---|---|
| FT2 → FT3 → FT5 → FT6 | BO13b, BO23, BO24, SF1, SP5, VM2, FT7 (and so PK2, PK3b, PK4), 04 row 128 | 8 rows + 3 kinds |
| FT1 | FT3's chain above, CN4 | (as FT3) |
| PK1 | MK4b, SP6, MK6 (via PK3a), MK7b and MK8 (via PK3b), DF2 (via PK4) | 6 |
| RY2, RY1 → RY3 | BO23, BW5, ST3, HL2 | 4 |
| CN1, FT2 → CN3 → CN4 | MK10, MK10b, MK12, MK12b, MK11 (Gordon), MK17 | 6 |
| CN2 | MK15b, MK11, RP6 | 3 |
| VM1 → VM2 | DF1, DF2, DF3 | 3 |
| FT4 | FT5 on NURBS faces, CF4, `cap.rs` | 2 + FT5 |

So the first wave, in this order of priority if builders are short: **FT2, FT1, PK1, RY2, CN1, CN2,
RY1, FT4, VM1**. The second wave is FT3, CN3, PK3a, RY3; the third FT5, CN4, FT7, VM2; then FT6,
PK2, PK3b, PK4.

```
FT1 ─┬──────────────┐
FT2 ─┼─> FT3 ─┬─> FT5 ─> FT6 ──> SP5, BO23, BO24, BO13b, SF1
     │        ├─> VM2 ───────────> DF1 (curved edges), DF2
     │        └─────┐
     └─> CN3 ─┬─────┴─> FT7 ─┬─> PK2 ──> SP6 (offset)
CN1 ──────────┼─> CN4 ──────│──> MK10, MK10b, MK12, MK12b, MK11 (Gordon)
              │              ├─> PK3b ─> MK7b ─> MK8
CN2 ──────────│──────────────│──> MK15b, MK11 ─> RP6
FT4 ──────────│──> FT5 (NURBS faces), CF4
PK1 ──────────│──────────────┼─> PK3a ─> MK6
              │              └─> PK4 ──> DF2      PK1 ──> MK4b, SP6
VM1 ──────────┴──────────────────> DF1 ─> DF2, DF3     (VM1 also ─> PK4)
RY1 ─┬─> RY3 ──> BO23 (stage 6), BW5, ST3, HL2
RY2 ─┘
```

The critical path to the most step-7 rows is FT2 → FT3 → FT5 → FT6 (four rows, two of them
Opus-sized certificates). MK17 needs only CN1 and can follow it within a day; MK15b needs only CN2.

### 7.2 Amendments to 01 this plan asks for (not made in this branch)

- §1.1 and §7.3: "`Procedural` lives in `scx-curve`" becomes "the surface `Procedural` arm lives in
  `scx-surface` (its definitions hold surfaces and volume maps); the curve side has no procedural arm
  in step 5" (§3.4, Q1, Q2).
- §7.3 C10's `JetScalar` is `scx_num::trig::Ranged` as built.

## 8. Truths

Every row is judged against closed forms, never against the pin's output alone.

| Row | Truths | Pin tests to port |
|---|---|---|
| FT1 | a curve is no distance from itself, its refinements and its elevations (bound at most the floor); a moved control point bounds the distance by its move; a circle's quadratic rational form against a cubic non-rational fit: the bound at least the closed-form radial error `max ||C(t)| - r|` and within a small factor of it | `crv_deviation.rs:562, :577, :598, :615, :637, :654` |
| FT2 | interpolation of samples of a polynomial of degree at most `p` gives it back exactly (to rounding); end tangents and curvatures met to rounding; least squares of exact data on its own knots gives the curve back | the SMLib fit tests that assert a reproduced curve |
| FT3 | a source of one cubic span is given back in one span; a circle, an ellipse, a helix (closed form) refitted at a ladder of aims: each certified bound holds against the closed-form distance and is within the aim; looser aims' knots are subsets of tighter ones'; two halves of an arc with a shared tangent meet G1 | `within.rs:554, :595, :639, :674, :689, :711` |
| FT4 | a bilinear NURBS patch that is a plane, against a line at height `h`: gap `h`; the rational NURBS sphere against a circle on it: 0 within rounding, against a circle moved out radially by `h`: `h`; a NURBS cylinder's pcurve gap equal to the analytic cylinder's | none (new) |
| FT5 | on a torus, the oblique-plane section (a spiric quartic) fitted to the aim and its gap below it, checked against the closed-form torus distance; a helix on a cylinder fits a degree-1 pcurve in one span (the helix is a line in uv); a circle on a NURBS-written cylinder; a curve through a pole of a sphere | `surface_drop_lib/p3.rs` tests that assert geometry (the straight line 1e-7 above a plane, :4130) |
| FT6 | after a non-similar scale of a body with a cylinder face, every pcurve's certified gap within D10's sum and the mass properties equal the scaled closed form | the pin's transform tests asserting volumes |
| FT7 | `approximate` of a plane, a sphere and a torus written as `SurfaceFn`s: each span's bound holds against the closed-form distance; an `f64`-only evaluator returns `Unproven` | none (new) |
| CN1 | compatible curves evaluate as their sources to rounding at 1,000 parameters each; knot vectors equal; degrees equal | `crv_tool/p2.rs` compatibility tests asserting geometry |
| CN2 | the iso-curve of a NURBS cylinder at constant height is its circle; of a bilinear patch a line; `restrict` agrees with the source on its box | `srf_tool/p1.rs:1550, :1561` |
| CN3 | tensor interpolation of a bilinear or biquadratic polynomial surface's samples gives it back | `srf_fit.rs` interpolation tests |
| CN4 | skin of equal circles at heights on degree 1 is the cylinder; of circles with radius linear in height a cone; of three circles with radii on a parabola law, degree 2, the closed-form surface of revolution; `Closed` with ends apart is refused with the gap | `srf_adv/p4.rs:1445` (Coons of the unit square) for MK11 |
| PK1 | revolution of a line is the cone point for point; of an off-axis circle the torus; of a skew line the hyperboloid `x² + y² - (z tan a)² = r²`; extrusion of an ellipse the elliptic cylinder; net against definition within its rounding bound | `surf_of_revolution/p1.rs:2349, :2398, :2427` |
| PK2 | offsets of a plane, sphere (radius `r + d`), cylinder and torus (minor radius `r + d`) against their closed forms; the bound holds; an offset past the least radius of curvature refused | `offset_surface.rs:3658, :3694` |
| PK3a | the screw of a point is the helix; of a line along the axis the cylinder; the pin's `lift_error_bound` maximum and `offset_error_bound` tightness | `procedural_sweep.rs:1237, :1251, :1272, :1290, :1328` |
| PK3b | a circle swept along a circle in its rotation-minimising frame is the torus; along a line the cylinder | `procedural_sweep/path.rs` tests asserting geometry |
| PK4, VM1, VM2 | the closed-form maps and their inverses round trip; derivatives against finite differences in exact arithmetic; bend ∘ unbend = identity; a plane normal to the axis bends to a plane; a cylinder coaxial with a twist axis maps to itself; a line parallel to a twist axis maps to the closed-form helix | `bend:1567, :1580, :1775`, `twist:1078, :1089`, `unbend:1488, :1500`, `p1:2660, :2918, :3053` (75 §5.3) |
| RY1 | a rational NURBS circle against a plane through its centre: two points at the closed-form angles; a NURBS line tangent to a cylinder: one `Tangent` hit; a NURBS-written circle lying on a sphere: one `Overlap` | none (new) |
| RY2 | a line through the rational NURBS sphere: hits at `|p| = r`; a line tangent to a NURBS cylinder: one `Tangent`; a line along a ruling of a bilinear patch: an `Overlap`; a line through a knot line and a seam: no doubled or lost hit | `ray_tracer.rs` tests asserting hits on surfaces |
| RY3 | `classify_point` on a NURBS-written box, cylinder and sphere body gives the analytic body's answers at the same points, including points within coincidence of faces | none (new) |

## 9. Work counts against the pin

Read from the code (READ) or quoted, with each row's measurement to make before it goes ready (the
rule of measuring added work before a change is ready).

| Row | Pin's work | Ours | Measure before ready |
|---|---|---|---|
| FT5, FT6 | per span: 3 curve evaluations and 3 normal-line tests (`p1.rs:516`), subdivision until pass; spans under 1/1000 skipped | per added span: one least-squares fit and one same-parameter certificate (branch and bound pieces × jet evaluations); research 47 measured a certified trim at 12.8 ms against 69 µs uncertified (185×), 1% of trims taking 73% of the time; SU6 measured its pcurve bound at 12 µs per planar edge and 0.3-32 ms per curved edge | the BO24 torus quartic and SP5's NURBS pcurves on the STEP corpus: fits per edge, certificate pieces per span, time against `drop_curve`; the tail's share |
| FT3 | `refit_within`: one fit and one certificate per added span (READ, module docs) | the same, plus the jet branch and bound on a non-B-spline source | spans and pieces per fit on the FT3 truth curves |
| CN1, CN4 | `make_compatible` plus interpolation; knot snapping can drop knots | the same insertions with no snapping (more knots when sections' knots nearly coincide), plus one `interpolation_bound` (linear in the net) | knots added on MK10's lofts against the pin's snapped count |
| PK1 | `make_nurb` once per surface | the same net once per value, kept with it; queries read it | none beyond the size check (one `Arc`) |
| PK2-PK4 | offset: evaluation from base jets to third order per point; no certificate | the net for every query within its bound (one NURBS evaluation); the definition only for tighter queries; FT7's Taylor model once per surface | FT7's time per span on the PK2 truths; how many queries fall through to the definition on SP6's corpus |
| VM1, VM2 | 36 samples per exactness test; a guess and a point solve per inversion; the domain test copies the volume and builds a curve in it (75 §5.4) | a predicate per face; a closed-form inverse per point | none (strictly less work) |
| RY2 | a voxel grid of subdivision leaves built once per tracer, a 3D DDA walk and a Newton solve per leaf crossed | per ray: a slab test per patch hull, Krawczyk on the survivors; no grid | rays per body and boxes per ray on HL2's and ST3's inputs; if many rays per body lose to the pin's grid, a per-body box tree over patch hulls (scx-algo's) built once per query batch |
| RY1 | a topology-solver curve solve per edge | one Bernstein isolation per curve span, degree at most `4p` | isolations per cast on the RY3 truths |

## 10. Against this plan

| Case against | Weight | Answer |
|---|---|---|
| A `Procedural` arm adds a case to every `match` on `Surface` in every crate | medium | One arm, not five; every query that does not know the definition delegates to the net with the bound folded into its coincidence, a one-line arm. The alternative (five arms, or the pin's attachment) costs more or loses exactness |
| Row 225 ruled no procedural arm in step 5; this reverses it | medium | Only for surfaces, and through 225's own "change if": SP6, MK4b and DF2 need the arm. Curves stay as 225 rules (§3.4) |
| Revolution and extrusion nets are exact, so the kind adds nothing a `Nurbs` with a record lacks | medium | The axis or direction is lost in the net: coaxial tests, STEP kinds and MK4's rules need it. The pin's way (a definition riding on a B-spline) drops it silently on edits (§3.2) |
| Certified fitting is about 185× the uncertified cost (research 47); FT6's eager fit could dominate a STEP import | high | Exact pcurves first, so the fitter runs only where none exists; the fixed cap bounds the tail and records `Unproven` instead of searching on; FT5 and FT6 are measured on SP5's corpus before ready (§9). If the tail stays, the cap is the knob, not the certificate |
| A constant span cap gives `Unproven` spans on hard inputs, which every caller must handle | medium | They already must (R6, 04 rows 43, 93); the answer stays a function of the input |
| FT4 (the NURBS gap) lengthens the path to FT5 on NURBS faces | low | FT5 lands analytic faces first (BO24 is a torus); FT4 starts now in parallel |
| RY2's Krawczyk cannot decide near tangency, so rays come back `Unclean` | low | `Unclean` already sends the cast to the next of 13 directions; all 13 tangent is a measure-zero input, and running out of directions is the existing typed answer |
| Exact compatibility without knot snapping makes near-duplicate knots and ill-conditioned skins | medium | A near-duplicate knot is a cost, not a wrong answer; snapping moves the geometry unmeasured (§4.2). §9 counts the knots added; Q4 asks whether a certified knot removal should follow |
| Closure as input lets a caller skin a ring as `Open` and leave a crack | low | MK10 decides `Closed` from the loft's own option before building (R5); an open skin whose ends meet is a correct open surface, and the Brep's topology (not the skin) closes the loft |
| 21 rows, 13 on Opus, is a lot of step-5 work while step 7 waits | medium | Nine start now; the order in §7.1 puts the four-row critical path first, and MK15b and MK17 follow single small rows |
| `fit_pcurve` in `scx-surface` duplicates `scx-ssi`'s per-span certification of uv curves | low | The SSI certifies curves it traced on two surfaces; the fitter certifies a curve against one. Both use the same gap (SU6); neither calls the other |

## 11. Open questions

**Q1. Does `Surface` gain one `Procedural` arm in step 5?**

- Recommend: yes, `Surface::Procedural(Arc<Procedural>)` with `Definition::{Revolution, Extrusion,
  Offset, Sweep, InVolume}` (blend in step 9), the net and its span bounds; no `NetScope` (the
  per-call rule of §3.3). This amends row 225 for surfaces only.
- Against: store certified `Nurbs` with the definition as an attachment, as the pin does, and add
  no arm: fewer match arms, but edits drop the definition silently and SP6 cannot round-trip the
  STEP kinds.

**Q2. Does `Curve` gain a procedural arm in step 5?**

- Recommend: no. In-volume and offset curve images, and projected curves, are FT3 fits with their
  certified records; the SSI curve stays as row 225 rules.
- Against: DF2's edges and STEP's `OFFSET_CURVE_3D` would then be approximations, not the exact
  images; if SP6's corpus has offset curves on edges that later operations must keep exact, the arm
  is needed. SP6 counts them.

**Q3. Where do `SurfaceFn` and `approximate` live?**

- Recommend: `scx-surface` (as 01 §1.1 and §7.3 say), with the tensor fit itself (CN3) in
  `scx-nurbs-surface`.
- Against: `scx-nurbs-surface` for both, so a NURBS-only user needs no surface kinds; but the
  definitions that implement the trait are all in `scx-surface`.

**Q4. Should a certified knot removal follow compatibility?**

- Recommend: not in step 5. CN1 adds knots exactly; a removal with a certified bound (the pin's
  `remove_knots` with `crv_deviation`) is a later row if §9's count shows ill-conditioned skins.
- Against: MK10's lofts of imported sections may carry many near-duplicate knots, and the pin's
  snapping kept those nets small.

**Q5. Is a NURBS curve against a NURBS surface needed in step 5?**

- Recommend: no; it stays `Unsupported` by name until a row needs it. No step-6 or step-7 row does
  outside the SSI, which SM9 covers.
- Against: `imprint_curves` (BO13b) of a NURBS curve onto a NURBS face may reach it; BO13b goes
  through `fit_pcurve` (FT5) instead, which needs only the inverse.

**Q6. What is the constant span cap?**

- Recommend: one constant per fitter, named and documented, equal to the pin's `most` default
  where it has one, so the corpus behaves as the pin's at the cap; the result records which spans
  are `Unproven`.
- Against: a cap tied to the document's resolution (more spans for finer resolutions) fits large
  parts better; but then two documents' fits of the same curve differ, which the run-twice and
  determinism tests would have to allow.

## 12. Proposed 04 rows (for the coordinator's ruling)

| date | status | decision | why/against | ref |
|---|---|---|---|---|
| 11-28 | Proposed | **Step 5 widening plan.** Rows FT1-FT7 (fitter), CN1-CN4 (construction), PK1-PK4 with PK3a/PK3b (procedural kinds), VM1-VM2 (volume maps), RY1-RY3 (ray against NURBS), 77 §7; first wave FT2, FT1, PK1, RY2, CN1, CN2, RY1, FT4, VM1 (no step-5 dependency); critical path FT2 → FT3 → FT5 → FT6 | Gives 75 Q1's five pieces their rows, ordered by the step-6 and step-7 rows they lift. Against: 21 rows, 13 Opus, while step 7 waits; nine start at once | 77 §7, §7.1 |
| 11-28 | Proposed | **One `Surface::Procedural` arm** holding a `Definition` (revolution, extrusion, offset, sweep, in-volume), its net and per-span certified bounds with uv regions; a query reads the net within its bound and the definition otherwise, decided per call (no `NetScope`, R8); edits make a new value with new bounds. Amends row 225 for surfaces; curves stay `Nurbs` with a record in step 5 | SP6, MK4b and DF2 need exact surfaces; the pin's attachment drops them silently. Against: one more arm in every surface match | 77 §3.3, §3.4, Q1, Q2 |
| 11-28 | Proposed | **Fits carry per-span certificates, never sampled acceptance.** Every fit (curves, pcurves, `approximate`) returns each span's `SpanBound` (`Certified`, or `Unproven` at a constant per-operation cap); the pin's three-sample `test_span_accuracy`, its always-pass short span and its `1e-4` literals are not ported; the pcurve fit is accepted in 3D at the edge's parameter to D10's aim | R10 and D10. Against: the certified path costs about 185× the sampled one on trims (research 47); FT5 and FT6 are measured on SP5's corpus before ready | 77 §2, §1.3, §9 |
| 11-28 | Proposed | **Compatibility and skinning are exact and pure.** No knot snapping or averaging, no in-place mutation, no partial result on error; skin closure is the caller's `Skin::Closed`, refused with the gap if the ends are apart; Coons corners that miss are refused, not averaged | The pin's snapping and averaging move geometry unmeasured. Against: more knots on imported sections (counted, Q4) | 77 §4.3 |
| 11-28 | Proposed | **Volume maps are closed forms with closed-form inverses**; exact images by a predicate on kind and frame (adds the twist's coaxial cylinder and cone); other faces the in-volume procedural kind, other curves certified fits | No point solve and no 6×6 sample. Against: none found beyond the narrow step-7 scope 04 already rules | 77 §5.2 |
| 11-28 | Proposed | **The ray against NURBS**: a NURBS curve against an analytic kind by Bernstein substitution per span; an analytic curve against a NURBS surface by hull culling and Krawczyk through `global_solve`, undecided read as `Unclean`; a NURBS curve against a NURBS surface stays `Unsupported` by name | Certified and deterministic like the analytic arms. Against: many rays per body may want the pin's voxel grid; RY2 measures it on HL2 and ST3 | 77 §6.3, Q5 |

## As built: RY3 (11-28)

`scx-bodyq` `rays.rs`. `cast` no longer refuses a NURBS face or edge.

- **Face hits.** `intersect_curve` answers a ray against a NURBS face (RY2). A
  `SurfaceError::Undecided` there (a ray through a pole, a root the search cannot certify to the
  resolution) makes `cast` return `Cast::Unclean`: the ray decides nothing and the next of the
  thirteen is tried, as for a graze. It is not `Unsupported`. `NurbsIntersection` cannot arise
  from a line, so the arm in `BodyqError::of_surface` stays for the other callers.
- **Tube test.** The tube is a cylinder, so a NURBS edge against it is RY1's answer. `Undecided`
  reads as "may be within coincidence": `meets` is true and the ray is unclean. The edge-id
  parameter and the `Nurbs` refusal are gone from `Tube::meets`.
- **Classification** needed no other change: `classify_point` reaches NURBS through `cast`,
  `on_entity` (`Surface::invert`, already NURBS-capable) and `nearest_region`.
- **Not touched.** `pick.rs` keeps its own refusal. Both of its arms (`NurbsIntersection` and
  `Undecided` to `Nurbs`) read the same errors `cast` now handles, so BW5 can lift it the same
  way (Undecided to a skipped sample or `Unclean`); it was left as asked. `contour.rs:171` is
  `scx-hlr`, torus rims (HL2), and not this task.
- **Truth test** (`tests/nurbs_cast.rs`): the block, cylinder and sphere of `common::primitives`
  with every face rewritten as `Surface::to_nurbs` of itself over its uv box, classified at box
  points and T10 probes (on faces, edges, vertices, seams, poles, and offsets of 1/2, 2 and 10
  coincidences) against the analytic body. Every answer is equal, except within 4 coincidences
  of a face, where `On` against `In` may differ.
- **Found, not fixed (surface crate, not the cast).** `Surface::invert` on a NURBS face does not
  finish for (a) points on a cylinder's axis or at a sphere's centre (every point of a ring is
  nearest; 100 to 200 s a point in debug with an unlimited budget) and (b) any point of a body
  1e4 from the origin (a NURBS plane at (12000, -8000, 5000) spends 300,000 units with no foot).
  `classify_point` therefore reaches `Exhausted` there on NURBS faces. The test budgets each
  NURBS classification at 100,000 units, counts those that run out, and leaves the far frame
  out.

## As built: RY3b (11-29)

`Surface::invert` on a NURBS face (`scx-surface` `nurbs_invert.rs`) finished in neither case RY3
found. Both causes were in the bound's refinement, not the surface.

- **Rings (cylinder axis, sphere centre).** The distance bound `N_k / W_k` is exact along a
  parameter where the distance is constant, so halving that parameter tightens nothing, yet the
  split quartered a piece whose control polygon was about as long in both: after `v` converged,
  the `u` halves multiplied (2^k pieces) while `v` went to the `h^2 <= eps` depth, about 1e5
  pieces. Now `lower_bound_sq` also reports, for each parameter, whether its bound
  coefficients are equal along it (within `1e-13` of the largest plus twice the error bound over
  the least weight), and `split` halves only the other parameter when exactly one is flat. A hint
  only: any split is sound, and when both or neither is flat the geometric rule is unchanged.
- **Far frames.** The gap was `1e-12 (diagonal + distance)`, but the bounds are built from
  `D = w P - q w` whose rounding is about an ulp of the largest coordinate, 1e-12 at 1e4, so no
  piece could certify and every one refined to the ulp. The gap is now at least
  `32 eps` of the largest coordinate in the patch boxes and the query (`NOISE`); it is the
  smaller term for anything within about 1e2 of the origin, so those answers and works are
  unchanged.
- **Measured** (units per point, release; before then after): ordinary points near the origin
  plane 65, cylinder 177 then 176, sphere 150 then 150; at (3.1, -2.7, 1.9) cylinder 187 then
  186, sphere 70 then 70; at (12000, -8000, 5000) plane 56 then 47, cylinder and sphere ordinary
  exhausted 300,000 units (0.4 s) then 133 and 140 (0.2 ms). Cylinder axis: exhausted 300,000
  (1.2 s) then 87 (0.15 ms) at the origin, 207 and 235 in the other frames; sphere centre 3 to
  235 as before. The far answers are within the noise floor (1.6e-12 at 1.2e4).
- **Tests:** two in `scx-surface/tests/nurbs_invert.rs` (axis and centre in three frames, work
  under 2,000 units; a far curved face against the analytic distance).
- **RY3's truth tests:** the far frame is no longer skipped and every NURBS classification
  finishes inside 100,000 units. The cylinder test is un-ignored and fast. The sphere test stays
  ignored (about 300 s debug, 20 s release): not `invert` now, but rays and probes through the
  sphere's poles, where the ray search runs to its fixed depth (RY2's `Undecided`). Open.
- **The tpipe and the `algebra.rs` skips are not lifted.** SM9's refusal "by name" is
  `Unsupported(Nurbs { at: Edge })` from `geom::edge_foot`: the nearest point of a NURBS
  *curve* (`Curve::invert`, `Unsupported::NurbsInversion` in `scx-curve`), asked by the
  on-boundary test for each edge near the point. RY3 and RY3b do not touch it. With RY3b's
  surface fix and the edge skips removed, `algebra` passes but `t_slice` still fails on 66 of
  1223 tpipe points with that error (203 calls), so the skips and the `ScxGap` stay. A certified
  nearest point on a NURBS curve is the next row (RY4).

## PK3b as built (11-29)

`Motion::Path(PathMotion)` in `scx-surface` (`procedural/path.rs`): a profile carried along a
path of lines, circular arcs and helices in the path's rotation-minimising frame, with the twist
and the end scale as motion data.

- **The definition.** `S(u, v) = place(P(a) + R(a) k(a) Rot(t0, twist a/L) (C(v) - P0))`, with
  `a = u` (or `-u` once reversed in `u`), `k(a) = 1 + (end_scale - 1) a / L`, `P`, `R` MK7a's
  point and frame, `t0`, `P0` the start tangent and point, `C` the profile drawn where it stands
  at the start. It is evaluated over any `Trig` scalar: a point in `f64`, a box in intervals
  (cut at the pieces' joints and joined), a jet in `Ser` through the same code. Per piece the
  closed forms are `from + dir s` (line) and `foot + Rot(n, phi) radial + n b phi`, frame
  `Rot(t, -b phi / c) Rot(n, phi)` after the piece's start frame, `phi = s / c`,
  `c = sqrt(r^2 + b^2)` (arc, `b = 0`, and helix).
- **The net and its bound.** FT7's `approximate` of the definition, cubic both ways, aimed at
  `res.approx()`, the joints and the profile's quarter-arc (or knot) breaks as breaks, with an
  unlimited budget: FT7's constant cap (`MAX_CONTROL_POINTS`) bounds the work. The certified
  bound is the net-to-definition gap that boxes, hulls and inversion read, as for PK1 and PK4.
- **Unproven, typed.** `Procedural::proof() -> NetProof::{Certified { bound },
  Unproven { bound, ended }}`. A path sweep whose fit stops past the aim (`Ended::Cap`,
  `Floor`, `NoRoom`) is still built, with the bound it reached, which is still certified and
  still read by every box; only the aim was missed. PK1's exact nets and PK4's in-volume
  surfaces are always `Certified` (PK4 still refuses `NotWithin` as before).
- **Edits.** `reversed(U)` toggles the motion's flip (`a = -u`), so the net reverses exactly
  and the bound is kept; `reversed(V)` reverses the profile. `transformed` takes any finite
  affine map, not only similarities: it composes `place`, maps the net's control points and
  grows the bound to `|A|_F b + rounding` (PK4's `mapped`, now shared). No refit.
- **Refusals.** `ProceduralError::Corner { fraction }` for a path with a tangent jump past
  `G1_TANGENTS` (`Refused`, `procedural_path_corner`): one smooth surface per smooth run,
  mitred by MK7b. `EndScale { scale }` for an end scale not finite and positive
  (`procedural_end_scale`). `NotFinite` for a twist not finite.
- **Joint gaps.** A `Path`'s pieces meet within the zone, not exactly. Each piece adds
  `g (1 - s / l)`, `g` the previous piece's end less its start, so the surface is continuous
  at the joints and every point is within its own joint gap of its piece.

### Decisions

1. **MK7a's `frames` moved down to `scx-surface`, not duplicated.** `scx-make` depends on
   `scx-surface`, so calling `frames` from the surface would point upward. `frames.rs` moved by
   `git mv` to `scx_surface::frames`, and `scx-make` re-exports it with `use scx_surface::frames`,
   so `scx_make::{Path, Piece, ...}` and every `crate::frames::` path in `scx-make` are unchanged.
   `Path::new` and `is_closed` take a `Resolution` instead of a `&Document`, the only tie to
   `scx-brep`.
   - For: one G1 rule, one validation and one set of closed forms. MK7b passes its `Path`
     straight into `PathMotion::new`, and a path refused by one is refused by both. The
     definition's per-piece forms read the moved `Screw` directly.
   - Against: it touches `scx-make` files (four test files and `walls.rs` for the
     `Resolution` argument) and adds merge risk for MK7b. A duplicate of the closed forms
     would have touched nothing in `scx-make`, but two copies of the G1 rule and of the
     corner fractions could drift, and MK7b would convert between two `Path` types.
   - `Piece` lost `#[non_exhaustive]`: `scx-make` matches it exhaustively and should fail to
     build when a piece kind is added.
2. **The definition rewrites MK7a's closed forms over `Trig`, rather than calling `frames()`.**
   `frames()` is `f64` only. The per-piece frame and point are a few lines over `Trig` (above),
   and the tests check every point against `frames()` stations to `1e-11` of the size.
   - Against: two places state the screw frame. The test against `frames()` on lines, arcs,
     helices and the wire keeps them equal.
3. **The net by FT7 with a constant cap and no budget.** Building the value runs the fit, so
   a budget would make construction fail by load. FT7's cap gives a constant upper bound on
   the work. Against: that bound is large (see the counts), and the call cannot be stopped.
4. **Unproven is a value, not an error.** The brief says "return `Unproven` where the bound
   does not close". Refusing would lose a surface whose certified bound is merely larger than
   asked; consumers that need the aim read `proof()`. Against: a caller that ignores `proof()`
   may treat a bound past the zone as within it. `bound()` stays the truth either way.
5. **Reversal by flip, not by reversing the path.** The rotation-minimising frame along the
   reversed path starts from the other end, so a reversed path would be a different surface.
   The flip keeps the same surface and reverses the net exactly.
6. **A transform composes, it does not refit.** As PK4: `place` is applied after the motion,
   the net's control points mapped and the bound grown. A non-similar map is accepted because
   nothing in the definition needs the map to keep angles.
7. **Corners refused, not carried.** A corner makes the frame jump: the surface would be two
   surfaces. MK7b already mitres corners and asks one kind per smooth run.
8. **Jets by `Ser` through the definition.** No hand-written derivatives; the cost is the
   jet's (below).

### Tests (`procedural/path/tests.rs`, 13)

Closed forms at sampled points, the net within its certified bound at a grid:
`a_circle_along_a_line_is_the_exact_cylinder` (`C(v) + d u`, radius exact),
`a_circle_along_an_arc_is_the_exact_torus` (the torus equation and `Rot(z, u / R) C(v)`),
`a_circle_sweeps_along_a_wire_of_straights_and_rounds` (the pin's `general_path_sweep.rs`
battery wire, judged by the tube property and MK7a's stations, not the pin's output),
`a_circle_along_a_line_then_a_helix_is_the_tube`, `the_twist_and_end_scale_are_the_laws`
(stations with twist and scale, a quarter-twisted ruling), continuity and right-sided jets at
joints (the tangent plane continuous; the `u` tangent's length changes where curvature starts,
which is the truth for a G1 path), jets against central differences, interval boxes holding
sampled points across joints, reversal in both directions and transforms (rigid with scale, and
a shear) mapping every point, inversion through the net and polish, `to_nurbs` refusing
`Inexact`, the `Unproven` case (an aim of `1e-300`: `Floor` after one fit), typed refusals. The
pin's other path tests assert its own lift and offset bounds, which this design does not have.

The tests' aim is `1e-2` (zone `2e-2`): FT7 recertifies every cell each round, so the debug
build's fits take seconds only there (a torus at `1e-3` is 11 s in debug).

### Counts (release, on a loaded build machine, one sample each)

Per call, independent of the aim: the definition's point 47 ns (torus) and 23 ns (cylinder),
30 ns (wire); the net's point 70 to 89 ns; `jet::<2>` 2.3 to 4.1 us (`Ser`); an interval box of
the definition 0.4 to 0.9 us; FT7's `partials_over` on a box (two `Jet2` over intervals) 8.8 to
15.9 us.

Per certified bound (the fit at construction), quarter torus `R = 10`, `r = 0.75`; cylinder
length 13, `r = 0.75`; the wire (seven pieces, 67 mm):

| surface | aim | net (u x v) | cells | fits | evaluations | ms |
|---|---|---|---|---|---|---|
| torus | 1e-3 | 19 x 35 | 512 | 7 | 49,554 | 554 |
| torus | 1e-4 | 35 x 111 | 3,456 | 10 | 304,749 | 3,379 |
| torus | 1e-5 | 67 x 143 | 8,960 | 12 | 1,425,847 | 16,082 |
| torus | 5e-6 (default) | 131 x 265 | 33,536 | 13 | 2,802,126 | 31,012 |
| cylinder | 1e-3 | 4 x 35 | 64 | 6 | 3,693 | 17 |
| cylinder | 5e-6 (default) | 4 x 265 | 524 | 11 | 28,410 | 140 |
| wire | 1e-3 | 160 x 131 | 19,072 | 19 | 785,270 | 9,791 |
| wire | 1e-4 | 251 x 137 | 23,182 | 21 | 2,379,772 | 113,279 |
| wire | 5e-6 (default) | 251 x 137 | at the cap | | | 149,147: `Unproven`, bound 6.8e-5 |

Nothing existing pays any of it: the screw and PK1 kinds build as before (`ended: Within`
stored), and `scx-make`'s sweep is unchanged.

### Open

- **The fit's cost at the default resolution.** The torus at the default zone is 31 s and
  34,715 control points; the wire at `1e-3` is 10 s, at `1e-4` 113 s, and at the default zone
  it reaches FT7's cap after 149 s and is `Unproven` with a bound of `6.8e-5`. Three causes, in order: FT7 re-proves every
  cell each round (75 §13.53, "time per span"); FT7's second-order bound needs `1/sqrt(aim)`
  spans each way (the cylinder needs 265 `v` spans for a circle at `5e-6`, where an exact
  rational quadratic needs 4 quarter arcs); and the default `partials_over` wraps the frame's
  interval rotations, so in the wire's tight bends `v` is split 131 times at `1e-3` against
  the torus's 35. Remedies, none built: FT7 recertifying only split cells; a `partials_over`
  for the path sweep in centred form (`R(u_mid) C'' + (R(u) - R(u_mid)) C''`, the second term
  bounded by the angle's width), which is exact in norm since `R` is a rotation; a net rational
  in `v` where the profile is a conic and the motion has no scale law. MK7b should measure its
  faces' aims before it builds on this.
- **A NURBS profile's `point_over` ignores the side,** so a box at a profile knot reads one
  side; boxes are hulls over the knot spans, so the enclosure still holds.
- **No exact net:** a twist or scale law, or a helix, makes the definition non-rational, so
  `to_nurbs` refuses `Inexact` for every path sweep (as for screws with a law).

## As built: RY4 (11-29)

`Curve::invert_within(p, domain, budget, stop)` in `scx-curve` (`nurbs_invert.rs`): the nearest
point of a NURBS curve, certified. `Curve::invert` keeps its signature (a NURBS curve there is
still `Unsupported::NurbsInversion`; the analytic kinds take neither budget nor stop), so
`invert_within` is a stepping-stone pair, not the final shape.

- **Pieces.** Each knot span, cut to the domain, is a rational Bezier piece. Its homogeneous
  points are enclosed in `Ivl` by `hull::controls` (the existing blossom, factored out of
  `hull::piece`), taken as `D = w (P - q)`, the difference before the weight, so the
  enclosure is as wide as `D` and not as the coordinates (the blossom is affine in its points).
- **Bound, search, gap.** As the surface's: `min_k N_k / W_k` of `N = D . D`, `W = w^2` with a
  running error (`Bounded`, exact where the distance is constant, so a circle queried at its
  centre closes at once), pieces taken best bound first (bound, then sequence number) and halved
  by de Casteljau until the least bound is not below the incumbent less `eps`, then Newton on
  `|C - q|^2 / 2`. `eps` is `1e-12 (size + distance)`, never under `32 eps` of the largest
  coordinate. The hull bound `(C - q) . n` is not built (the quotient alone sufficed).
- **Bounded.** Budget one unit per piece taken and per Newton evaluation, `Stop` at the same
  places, and a depth floor: a piece narrower than `2^-30` of the searched range is settled
  by its ends (its `h^2` is far under `eps`). With an unlimited budget the first version spun for
  38 minutes in the far frame: with `D` formed as `w P - q w` the enclosure was an ulp of
  1.2e4 wide, no piece could certify, and pieces halved to the ulp. Forming `w (P - q)` fixed
  it; the floor makes the failure a finite error, not a spin.
- **Domain.** With `domain` meeting the curve's own, the search runs over it and the foot is
  `Inside` (what `edge_foot` needs: the nearest point of the edge, not of the whole curve);
  otherwise the whole curve and `Outside`.
- **`scx-bodyq`.** `geom::edge_foot` takes the `Stop` and calls `invert_within`; `Exhausted`
  and `Stopped` map to their own errors, any other failure stays `Unsupported(Nurbs)` (a
  non-positive weight). `reads.rs` and `pick_at.rs` call it with a fresh `Stop` (their public
  signatures carry only a budget).
- **Work (units per query).** Analytic edges: unchanged (closed forms, one unit). NURBS edges,
  before: `Unsupported`. After: a circle of 9 points at its centre 2, off it 22 to 25 (origin,
  offset and (12000, -8000, 5000) frames alike), a cubic of two spans 2 to 35.
- **Tests.** `scx-curve` (4): circle in three frames against the analytic distance and at the
  centre, a cubic against 20,000 samples, domain `Inside`/`Outside`, budget exactness and
  stop. The SM9 skips are removed (`algebra.rs`: the NURBS-edge arm; `t_slice`: the tpipe
  `ScxGap`, so `scx_gaps()` is empty): `algebra` 15 passed (514 s on a loaded machine; it
  was 311 s with the points skipped) and `t_slice` 4 passed (it failed on 66 of 1223 tpipe
  points before).

## FT7c as built (11-29)

PK3b's open item: the certified fit of a path sweep was slow at the default zone (`5e-6`).
The quarter torus took 31 s, and the battery wire reached the cap after 149 s, `Unproven` with
a bound of `6.8e-5`. The change is all in `scx-surface` (`approximate.rs`, with the new private
`approximate/box_jet.rs`). Every user of `approximate` benefits: path sweeps and in-volume
images.

### What the time was

Before changing anything, each cell's bound was measured against the true error. The true
error was sampled on a 9 x 9 grid per cell, and the ratio is bound over sampled.

The median ratio grew as the aim fell:

| surface | 1e-3 | 1e-4 | 1e-5 | 5e-6 |
|---|---|---|---|---|
| torus | 12.5 | 169 | 142 | 1,126 |
| cylinder | 7.0 | 45 | 77 | 1,246 |

The cause is in the certificate. It encloses `g_uu` as `F_uu(B) - S_uu(B)` over the box `B`.
Each term varies by `O(h)` over a box of width `h`, so the difference is `O(h)` wide. But
`g_uu` itself is `O(h^2)` where the fit converges. The bound therefore fell as `h^3` while the
error fell as `h^4`, and each halving bought half of what it should have. The result was more
spans than the error needs: 262 `v` spans for a circle at `5e-6`.

The work had a second cost, separate from the first. Every round, every cell ran the branch and
bound to `CLOSE` or `MAX_PIECES`. That included rounds whose fit was still orders of magnitude
from the aim, which the aim could never accept. With the centred form alone, the torus's rounds
6 to 8 at the default zone were still about 145 evaluations per cell, every cell over.

### What changed

1. **The mean-value form.** `g_uu` over a box is also enclosed about the box's centre `m`:
   `g_uu(m) + g_uuu(B) (u - m_u) + g_uuv(B) (v - m_v)`.
   - The centre's partials are enclosed at the point, and the third partials over the box.
   - The two enclosures of `g_uu` are met.
   - `g_vv`, `g_u`, `g_v` and `g` are treated the same way. `g_u` and `g_v` use the met
     second partials, and `g` uses the met first.
   - This keeps the bound at `O(h^4)`.
   - It needs `F`'s third partials, so `SurfaceFn::partials_over` now returns total order 3.
     By default this is one evaluation over a bivariate interval Taylor series (`BoxJet`,
     coefficients `F^(i,j)/(i!j!)`, `i + j <= 3`), in place of two `Jet2`.
   - `breaks` now names where `F` may fail to be three times differentiable. Every provider
     already lists knots, conic breaks and joints, so no provider changed.
   - The budget is still 2 units per box: the box and its centre.
2. **A cell surely past the aim stops early.** The branch and bound stops once the lower end of
   `|g|` at one of the cell's points is above the aim and above `FLOOR_UNITS` point widths.
   - No certificate can bring such a cell within the aim, and its bound is not at the
     rounding.
   - The rank comes from the first boxes, so it is unchanged. The knots, and so every fit,
     are therefore the same as with the full branch and bound.
   - When the search stops past the aim (cap, floor or no room), the early cells of the last
     fit are measured again to the end. The bounds it reports are therefore the full branch
     and bound's.
   - This is `Effort::{Decide, Tighten}` on the private `Measure::cell`.
3. **The cut retreats at the cap.** Previously, where halving every span ranked at least
   `SPLIT` of the top would pass `MAX_CONTROL_POINTS`, the search stopped with `Cap`.
   - Now the fraction moves halfway to one (3/4, 7/8, and so on) until the knots fit.
   - It is `Cap` only when the top spans alone would pass the cap.
   - The cap is a constant, so the sequence of fits is still the same for every aim.
   - This is what lets the wire at the default zone finish: see the counts.
4. **`BoxJet`'s product skips exact zeros.** These are the variables' and constants' terms,
   and `compose`'s constant term. This is faster, and a sum no longer widens by adding exact
   zeros.

### Why not "recertify only split cells"

The brief's first remedy was not built, and it would not be sound as stated.
- The fit is a global interpolation. A knot anywhere moves every control point, so an unsplit
  cell's old bound does not hold for the new fit.
- A sound reuse is `old bound + sup |S_old - S_new|` over the cell. The second term would come
  from the difference of the two nets, after inserting the new knots into the old one.
- That costs a net difference per cell. It saves nothing for the rounds that dominated, where
  most spans split: the torus went 8 x 42 to 16 x 64, and the wire 169 x 76 to 206 x 118.
- Reusing only where the aim is met would make a cell's rank depend on the aim. That breaks
  "a looser aim's knots are among a tighter one's".

What the brief's remedy was after is round work the aim never uses. Item 2 removes that and
re-proves nothing. Before, the torus at `1e-5` spent 1.18M of its 1.43M evaluations in rounds 8
to 12, whose worst cells were 3x to 60x past the aim.

The other two remedies were not needed for the targets and are not built:
- a centre-form `partials_over` for path sweeps (the default `BoxJet`'s wrapping no longer
  dominates);
- a net rational in `v` for conic profiles.

### Counts (release, on a loaded build machine, one sample each)

The table compares ac0e83be with FT7c. Each cell of the table is cells / evaluations (budget
units) / ms:

| surface | aim | ac0e83be | FT7c |
|---|---|---|---|
| torus | 1e-3 | 512 / 50,024 / 746 | 240 / 8,737 / 211 |
| torus | 1e-4 | 3,456 / 305,219 / 3,558 | 1,120 / 54,457 / 1,264 |
| torus | 1e-5 | 8,960 / 1,426,317 / 60,497 (a load spike) | 3,008 / 123,456 / 2,914 |
| torus | 5e-6 (default) | 33,536 / 2,802,596 / 34,108 | 4,480 / 235,177 / 5,483 |
| cylinder | 1e-3 | 32 / 1,838 / 18 | 24 / 942 / 13 |
| cylinder | 1e-4 | 96 / 4,986 / 48 | 62 / 2,718 / 36 |
| cylinder | 1e-5 | 140 / 12,022 / 127 | 76 / 5,378 / 77 |
| cylinder | 5e-6 (default) | 262 / 15,242 / 142 | 124 / 6,726 / 92 |
| wire | 1e-3 | 20,096 / 948,385 / 9,593 | 8,960 / 255,307 / 5,553 |
| wire | 1e-4 | 33,232 / 3,022,290 / 31,536 | 11,552 / 561,809 / 10,697 |
| wire | 1e-5 | `Cap`, `Unproven` 6.8e-5: 33,232 / 7,974,072 / 83,333 | `Within` 9.6e-6: 36,450 / 2,086,475 / 44,123 |
| wire | 5e-6 (default) | `Cap`, `Unproven` 6.8e-5: 33,232 / 11,374,626 / 293,336 | `Within` 4.2e-6: 52,976 / 2,840,938 / 60,962 |
| torus patch (R 5, r 1.5, uv [0, 2]^2) | 1e-3 | 32 / 15,000 / 91 | 56 / 1,936 / 19 |
| torus patch | 1e-4 | 128 / 60,716 / 365 | 208 / 13,833 / 140 |
| torus patch | 1e-5 | 512 / 299,746 / 1,824 | 256 / 28,354 / 291 |
| torus patch | 5e-6 | 512 / 366,592 / 2,188 | 896 / 54,711 / 581 |
| in-volume bent plane | 1e-3 | 208 / 1.6 | 64 / 0.8 |
| bent plane | 1e-4 | 2,237 / 17.2 | 282 / 3.6 |
| bent plane | 1e-5 | 10,516 / 74.0 | 887 / 11.6 |
| bent plane | 5e-6 | 16,660 / 116.1 | 1,427 / 18.8 |
| in-volume twisted cylinder | 1e-3 | 16,174 / 129.7 | 3,367 / 52.9 |
| twisted cylinder | 1e-4 | 110,578 / 908.3 | 16,041 / 253.8 |
| twisted cylinder | 1e-5 | 430,201 / 3,488.8 | 44,591 / 758.4 |
| twisted cylinder | 5e-6 | 544,622 / 4,501.7 | 67,408 / 1,137.6 |

The in-volume rows give evaluations / ms only, because their cells are not exposed.

The wire's baseline at the default zone (293 s) ran beside other loads. PK3b measured the same
case at 149 s, ending at the same cap and bound. By stage, on the torus at the default zone:
- the centred form alone gives 4,480 / 409,645 / 19,296;
- adding the early stop gives 235,177 evaluations;
- a box costs about twice what it did, because the order-3 series is heavier than two `Jet2`.

On the wire at the default zone, the centred form with the early stop still ended at `Cap`.
That run took 52,212 ms at 243 x 150 spans, with a bound of 5.3e-6 and 68 cells over. The cap
retreat then made one more fit, 308 x 172 spans (54,425 control points), and every cell was
within the aim.

The spans and bounds:
- **Torus at the default zone:** 128 x 262 spans become 32 x 140, so 33,536 control points
  become 4,862.
- **Cylinder:** 262 `v` spans become 124.
- **Torus patch at `5e-6`:** this net grows, from 32 x 16 spans to 32 x 28. The ranks
  changed, so the sequence of fits is a different one. Its evaluations fall 6.7x.
- **Fits:** mostly fewer for each aim (8 to 6 for the torus at `1e-3`). The exceptions:
  - the wire at `1e-5` and below takes one or two more, where the old search stopped at the
    cap;
  - the cylinder at `1e-4` and below takes one more, with fewer spans: fewer spans are halved
    each round.
- **Truth tests:** every existing truth test of FT7, path sweeps and in-volume images passes
  unchanged.

### Tests

- `box_jet/tests.rs`: all ten partials of `u^2 v`, `sin(uv)`, `1/(1+u^2+v^2)`, `sqrt(2+uv)`,
  `cosh(u-v)` and `atan2(v, u)` at interior points of a box. Truth is the closed form or central
  differences. The pure partials are compared with the univariate `Jet2`'s width.
- `a_cell_surely_past_the_aim_is_measured_to_the_end_when_the_search_stops`: a cell of a
  capped search is early under `Decide` and not under `Tighten`. The ranks are bitwise equal,
  and the reported bound is the tightened one.
- Every existing FT7, path sweep and in-volume truth passes unchanged.

### Open

- **The wire's net is large.** At the default zone it has 54,425 control points, 83% of the
  cap, after 61 s. The torus at the default zone is 5.5 s and 4,862 points.
  - What remains is the second-order certificate: `1/sqrt(aim)` spans each way where the
    bound is `O(h^2)`.
  - It is also the median bound being 18x to 28x the sampled error at the default zone.
    Part of that is the `h^2/8 sup |g_uu|` chord term's own slack against a fourth-order
    error.
  - A higher-order certificate (cubic chord terms through the third partials `BoxJet`
    already gives), or the rational-in-`v` net for conic profiles, are the next remedies.
    Neither is built.
- **A box costs about twice what it did** (the order-3 series). Possible savings:
  - a cheaper centre jet (only the pure partials to order 2 are read there);
  - a `partials_over` for path sweeps in centred form.
- **Ranks changed, so nets changed.** Most cases need fewer spans. The torus patch at `5e-6`
  needs more (32 x 28 against 32 x 16), for 6.7x fewer evaluations.
- **The cap retreat can add rounds near the cap.** The wire needed one. Each retreat round
  halves at least the top spans, so the search still ends.

## FT6 as built (11-29)

FT6 adds two things in `scx_brep`. The first is the fitting writer (BR9), which fits a missing pcurve to D10's aim. The second is the refit that lifts 04 row 128's `Unsupported`, so `Draft::transform` now takes a map that is not a similarity on a face of revolution. Both build on FT5's `spline_pcurve`.

### What was built

- **The fitting writer.** It adds two functions:
  - `Draft::fitted_loops(surface, loops, doc, budget, stop) -> Result<(Vec<LoopRecord>, Vec<FittedUse>), PcurveWriteError>`
  - `Draft::write_pcurves_fitting(face, doc, budget, stop) -> Result<Vec<FittedUse>, PcurveWriteError>`

  They write each use as `exact_loops` does. A use that `exact_loops` would refuse as `NeedsFit` is fitted instead: no closed form, a closed form that misses, or a curve off the surface but within the edge's reach. The rules for such a use:
  - **Aim.** The approximation tolerance (half the zone) plus the edge's recorded accuracy.
  - **Off-surface gap (D10's G).** If FT5 refuses with `OffSurface` and the certified gap is within the edge's reach plus the zone, the writer fits once more at the aim plus that gap.
  - **Unproven bounds.** A search that FT5's cap ends first (`Missed`) still has certified span bounds. Their largest is recorded as `Unproven` (77 §1.3).
  - **Recorded bound.** The use's `bound` records the fit's certified gap whenever that gap is past the zone or unproven. The basis is `Cert { PcurveOnSurface, Interval }`, Certified or Unproven.
  - **Joint budget.** The writer's joint budget reads that bound as the use's own reach.
  - **Seams.** An edge used twice on a face, such as a seam, is fitted once.
  - **Report.** Each fitted edge comes back once as a `FittedUse { edge, bound, proved, fits, raise }`. `raise` is a `Raise` from the edge's reach to the bound. It is set where the bound is unproven or past D10's sum: the edge's reach, plus the zone, plus G.
  - **Refusals.** A fit that refuses outright is `PcurveWriteError::Fit { edge, cause: FitCause }`. A pole crossing stays `CrossesPole`.
  - **Unchanged callers.** `exact_loops`, `exact_loop`, `write_pcurves` and `write_pcurves_projecting` keep their signatures and their work. The internal `Option<f64>` projection flag became a `Mode` enum: `Exact`, `Project(f64)` or `Fit(Fitter)`.
- **The refit (04 row 128).** In `Draft::transform`, a face whose surface answers `NotSimilar` (cylinder, cone, sphere or torus under a stretch or shear) is refit:
  1. **The NURBS face.** It becomes `to_nurbs` over the face's uv box, mapped exactly by the NURBS surface's own transform. D13 keeps the kind's uv, so the identity `UvMap` applies.
  2. **The box.** It is the hull of every use's certified pcurve enclosure over 8 pieces. Where a periodic direction comes out wider than a turn, it is cut finer, at 64 and then 512 pieces. If it is still wider, the ends of the uses decide: a loop that winds a whole turn has exact ends one period apart. The box is then padded by 1/64 of its width where the domain has room, and clamped at a half turn's ends and at a cone's apex.
  3. **Each use, in order:**
     - It is kept where its edge's parameter did not shift.
     - Otherwise it is moved onto the shifted parameter exactly, where its kind allows: `Line`, `AngleLine`/`AngleWave` with stretch 1, and `Nurbs` by its knots.
     - Otherwise (an `OnChart` pcurve, for example) it is fitted. The fit is `spline_pcurve` of the old curve on the old analytic surface (the closed-form inverse, not the NURBS image's), aimed at the use's reach. It is moved by whole periods to the old pcurve's start, then reparametrized by its knots. Its bound is recorded under the same rules as the writer's.

     The second step relies on `crate::pcurve::shifted`, which is now `pub(crate)` and gained a `Nurbs` arm. With it, `aligned` in transform covers `AngleWave` and `Nurbs` pcurves, which it used to refuse.
  4. **New error.** `TransformError::Fit { face, edge, cause: PcurveFitError }`.

### Truth and tests

- **The truth test.** `scx-mass/tests/truth.rs` has `a_non_similar_map_keeps_the_closed_form`. It applies x -> A x + d to the cylinder, cone, sphere and torus, with A = [[2,0,0],[0.3,1,0],[0,0.1,0.5]] by columns, a stretch and two shears.
  - Every use's `pcurve_edge_gap` upper bound, at width zone/8, is within D10's sum: the edge's reach plus the zone.
  - Volume, first and second moments equal the closed form carried through the map: V' = |det| V, F' = |det| (A F + V d), S' = |det| (A S A^T + d (A F)^T + (A F) d^T + V d d^T). The tolerance is what the gap can move: the sum times the area, times a length per moment order.
  - The pin's transform tests that assert volumes were not used as the judge.
- **scx-brep, new tests:**
  - `a_surface_of_revolution_is_refitted_under_a_map_not_similar`: the four kinds under diag(2,1,1) finish. Every point moves as the map takes it, and each pcurve lies on its moved edge.
  - `a_stretch_refits_an_on_chart_pcurve`: an oblique spherical cap whose rim pcurve is `OnChart`, under a skew stretch. The rim's use is fitted and lies on its edge within its reach.
  - `the_fitting_writer_fits_a_circle_on_a_nurbs_disk`: the cap's disk as a NURBS plane. The circle is fitted, certified and within zone/2, with no raise. The body finishes and passes the dense judge.
  - `the_fitting_writer_fits_each_edge_once`: one edge in two loops is fitted once. A stopped search is `Fit`, `Cancelled`.
- **Removed test, on purpose.** `a_surface_of_revolution_refuses_a_map_not_similar` proved that the stretch was refused as `Unsupported` `map_not_similar` and left the draft unchanged. That refusal is what this row lifts. The test above replaces it.

### Costs

All measured with throwaway counters, none committed.

- **Existing work.** None added. Over `cargo nextest run -p scx-brep -p scx-mass` (214 tests), the writer fitted only in the new `fitted_loops` tests (5 calls), and the refit ran only in the new non-similar tests (23 faces, 3 of them fitted). The difftest groups `t_transform` and `t_pcurve_write` fitted nothing. The exact and projecting paths make the same `pcurve_of` calls as before. A similar map takes the same path as before.
- **The refit with nothing to fit.** On the generated bodies, every cylinder, cone, sphere and torus pcurve is kept or moved exactly: `AngleLine`, seam `Line`s and the caps' `Ellipse2`. One body's transform is 13 to 47 µs, release.
- **A fit in the refit.** The oblique cap's `OnChart` rim takes 77 to 142 ms for the transform, release, almost all of it in the fit at the zone. The writer's circle on a NURBS plane takes 35 to 39 ms: 32 fits and 98k to 113k budget units at an aim of 5e-6. That matches FT5's 78 spans and 718k units at 1e-6.
- **The truth test's gap check.** It costs 1.4 s (sphere) and 7.4 s (torus) in release. That cost is in the test only.

### Choices (for and against)

- **`transform` keeps its signature. The refit's fits run on an internal unlimited budget.**
  - For: no change for about 12 callers. The fit's span cap is constant, so it ends. The fit inverts the old analytic surface in closed form; inverting the NURBS image costs about 2.2 s per circle (FT4).
  - Against: an unbudgeted search inside a map. A body with many oblique sections pays about 0.1 s per rim.
  - Follow-up, not blocking: give `transform` a `Budget`/`Stop`, or reparametrize `OnChart` exactly. An `OnChart` reads the 3-D curve at its own parameter, so the shifted pcurve is that curve through the shift, which could be a new exact kind.
- **A pair of signatures, not one.** The writer adds `fitted_loops` and `write_pcurves_fitting` next to the exact writers rather than making every caller pass a budget.
  - For: exact callers (every constructor today) do no added work, and none needs a budget.
  - Against: two signatures per operation. Under the honest-signatures goal this is a stepping stone. SP5 (`scx-step` `build.rs`, today `Pending { Waits::PcurveFit }`) and BO23 should move to `fitted_loops`. Once all callers have, the exact writer can become its `Mode::Exact` case.
- **D10's "face accuracy" is zero.** A face records no accuracy (`FaceRecord` has none; its surface is exact), so the aim is approximation plus the edge's accuracy, plus G.
  - Against: a future face accuracy (an offset, a refit image) would need to join the aim. That is one field in `Fitter`.
- **`FitCause` is a Copy mirror of `PcurveFitError` without `Missed { fit }`.** `PcurveWriteError` is Copy and wrapped in about 100 places, and `Missed` carries a boxed fit.
  - For: no API ripple. A `Missed` with a finite bound is recorded rather than refused anyway.
  - Against: a second enum that must track FT5's variants. Its kinds and names are the same strings.
- **The writer does not keep an earlier fit.** `write_pcurves_fitting` refits each call.
  - For: simple and deterministic.
  - Against: a face written twice fits twice. The projecting writer's same-bits rule could be borrowed when a caller needs it.

### Open

- An `OnChart` pcurve with an exact move would make the refit fit-free on every analytic face.
- The writer's G retry runs once. A curve whose certified gap shrinks as the search refines could, rarely, need a second pass.

## PK2 as built (11-29)

`Definition::Offset` (`scx-surface` `procedural/offset.rs`, with `procedural/base.rs` for what
it shares with `InVolume`, and `procedural/dual.rs`): a base `B` of any kind moved by `d` along
its unit normal, `S(u, v) = place(B(±u, ±v) + d N(±u, ±v))`. Built on PK1's shape: the
definition is the surface, the net is FT7's certified fit over the caller's box, and the uv is
the base's, so pcurves carry over. Closed-form offsets of the analytic kinds (OF2a) are not
here; an analytic base still makes a procedural offset, and the tests judge it by the closed
form.

- **API.** `Offset::new(base, distance: Length, over: Extent2d, aim, &mut Budget, &Stop) ->
  Result<Offset, ProceduralError>`; accessors `base`, `distance`, `place`, `flip`, `over`,
  `aim`, `net`, `bound`, `proof`. `OffsetProof::{Certified, Unproven { ended, fold }}`,
  `Fold::{Clear, Undecided { at }}`, `MAX_FOLD_PIECES` (65,536). New errors
  `ProceduralError::SelfIntersecting { at, radius }` (`Refused`) and `Nested { depth }`
  (`Unsupported`).
- **Evaluation.** A point, a jet or an interval enclosure reads the base and its first
  partials in one evaluation of the base in a dual number `D1<T>` over the caller's scalar
  (`f64`, `Ivl`, `Jet2`, `Ser`), so an enclosure over a box is 55's interval Taylor form, cut at
  the base's breaks. A pole of the base (no normal) on the fit's grid is refused by the fit
  (`Fit(SourceNotFinite)`), as 55 §3 expects.
- **Fold check, by enclosure.** `Phi = W^4 (1 - k1 d)(1 - k2 d)` and `Psi = W^3 (1 - (k1 +
  k2) d / 2)` are both positive exactly where both factors are (module docs give the forms in
  the base's partials). The box is bisected breadth first; a piece is clear when, for each of
  `Phi` and `Psi`, the natural enclosure or the centred one (the value at the middle plus the
  gradient enclosure, from a `D1<Ivl>` read, times the half-widths) is above zero. A piece
  whose middle has `W^2 > 0` but cannot be proved clear even as a point is refused, with the
  least radius of curvature there. Nothing is sampled.
- **Unproven.** Where the fit stops past the aim (77 §1.3, 04 rows 43 and 93) or the fold check
  reaches `MAX_FOLD_PIECES` with a piece undecided (a near cusp), the offset is made and is
  `Unproven`; its bound is still certified.
- **Nesting.** A chain of bases may hold three offsets (through in-volume surfaces too); a
  fourth is `Nested { depth: 4 }`. The depth is a type-level count (`Depth`, `Top`), so an
  offset's read of its base is monomorphised a fixed number of times.
- **Breaks fix.** `breaks()` of a fitted procedural base (in-volume or offset) now adds the
  breaks of its own base, mapped through its flips, to its net's knots. A fitted base's
  definition fails to be smooth where its base does (the sphere's quarter arcs), not only
  at the knots. This was latent for an in-volume over an in-volume.

Open choices, each with the case for and against:

- **The centred form in the fold check.** For: the analytic kinds' interval forms in turn
  parameters are loose (a torus's `W^2` encloses as [10909, 24732] over a hundredth of a turn
  where the value is about 16642), and the natural form alone left a whole torus undecided
  past any reasonable cap. The centred form's excess shrinks with the square of the piece.
  Against: a second `D1<Ivl>` read per piece; measured cost is small (below).
- **Requiring `Psi > 0` as well as `Phi > 0`.** For: `Phi > 0` alone admits both factors
  negative, an everted offset (a sphere moved inward past its centre), which is regular but
  has turned inside out. `Psi` separates the two. Against: it rules out an everted offset
  that a caller might want as such; none is known.
- **Cap 65,536 pieces.** For: a quarter-turn square needs about 600 pieces and a whole torus
  about 16,000, so the cap holds every ordinary case with room; past it the answer is
  `Unproven`, not a refusal. Against: a near cusp spends the whole cap (seconds in release)
  before answering. A budget-proportional cap would let the caller choose.
- **Nesting to three, not flattened.** For: the pin refuses an offset nested twice
  (`offset_surface.rs:3694`); allowing it is more capable and still bounded. A nested offset of
  a non-planar base is not in general an offset of the base by the sum (it is for the sphere,
  plane, cylinder and torus, which the tests check), so flattening would be wrong in general.
  Against: each level re-reads its base in a dual of the level above, so cost grows with depth.
  Flattening the cases where it is exact (a single closed form) is OF2a's.
- **No offset override of the fit's enclosure.** FT7's `SurfaceFn::partials_over` invites a
  tighter enclosure for an offset. Before FT7c a centred second-order override (one `D1<Jet2>`
  read per direction and a `Jet2` read at the middle) cut the sphere's fit from 143,729 to
  97,597 budget units, but each unit cost about three times as much, so the build went from
  3.3 s to 7.6 s (release, aim 1e-3); it was not kept. FT7c now applies a centred certificate
  in the fitter itself over order-3 jets, and with it the sphere takes 92,087 units with no
  override. Against: each order-3 enclosure costs more than the old `Jet2` one, so the debug
  tests got slower (below); an offset-specific order-3 override is a possible follow-up. At
  aim 1e-6 the pre-FT7c sphere took 283 s and stopped at the cap (`Unproven`, bound 5.5e-6).
- **Flip and transform.** Reversing a direction negates that parameter of the base (the
  points are kept, the surface's normal turns), so the distance keeps its sign against the
  base's own normal. `transformed` keeps the definition in the base's frame and applies the map
  to the result (`place`). Under a map that is not a similarity the image is no longer an
  offset at the same distance, but the definition stays the image's exact definition and the
  net's bound grows with the map. `distance()` is then the distance in the base's frame, not
  in the image's.
- **Self-intersection that is not local.** Two far parts of the offset meeting (a narrow neck)
  are not decided; the fold check is a curvature test only. Open.

Measured (release, throwaway timer, not committed):

| case (box in turns, aim 1e-3) | build | budget units | knots | bound | fold check |
| --- | --- | --- | --- | --- | --- |
| sphere r 1, d 0.25, 0.05..0.45 x 0.15..0.85 | 8 to 15 s (noisy) | 92,087 | 31 x 43 | 9.99e-4, Certified | Clear, 292 units, 20 ms |
| torus 4/1, d 0.25, same box | 8.4 s | 118,676 | 39 x 43 | under 1e-3, Certified | Clear, 3,144 units, 0.25 s |
| plane, d 0.25 | 0.16 ms | 23 | | 4.6e-13, Certified | Clear, 1 unit |

Per call: an offset point costs 71 to 148 ns on the sphere (the base point 20 to 46 ns), 95 ns
on the torus and 48 ns on the plane; an interval enclosure over a box 2.0 to 3.1 µs (sphere),
2.5 µs (torus), 0.8 µs (plane). Existing kinds, main against this branch on the same main
(quietest pair): in-volume build 12.52 against 12.63 ms with 875 budget units on both, its point
72.0 against 66.7 ns, its `Jet2` 2,566 against 2,663 ns, a revolution's interval enclosure 425
against 410 ns; unchanged within noise. The offset tests take about 150 s in a debug build
(the biquadratic base the longest; the pole refusal spends the whole fold cap before the fit
refuses), against about 56 s before FT7c.

## FT6b as built (11-29)

FT6b gives `Draft::transform` an honest signature. FT6 left one search inside the map: an `OnChart` pcurve whose edge parameter shifts under a non-similarity was fitted by `spline_pcurve` on an internal unlimited budget. FT6b moves such a pcurve exactly instead, so `transform` does no budgeted work and keeps its `(map, doc)` signature truthfully.

### The choice: an exact shifted `OnChart`, not a budgeted transform

The two options were (a) give `transform` a `Budget`/`Stop` so a long refit can be stopped, or (b) carry a parameter shift in `OnChart` so no refit is needed.

- **Why (b) is exact.** An `OnChart` is the chart's inverse of the 3-D curve at the curve's own parameter. Under a non-similarity the refit face is `to_nurbs` of the old surface, which keeps the kind's uv (D13). The edge's new parameter is s = (t + by)/stretch (`ParamShift`). So the new pcurve is the old one at t = stretch·s − by. That is the old pcurve read through an affine map. No approximation is involved.
- **For (b):**
  - Exact. The moved use lies on its edge to 1e-12 in the test, against a fit to the use's reach before. No fitted bound is recorded; the use keeps its old bound carried by the map, as every kept use does.
  - Fast. Moving a pcurve is a few multiplies. The oblique-cap transform goes from 77–142 ms to 0.41–0.70 ms, the cost of the NURBS image and the box (measured below).
  - Honest signature without ripple. `transform` keeps `(map, doc)` because nothing in it searches. About 12 callers need no budget.
  - Smaller API. `TransformError::Fit` (added by FT6) is removed, and with it the transform's use of `spline_pcurve`, `PcurveAim`, `Budget` and `Stop`.
  - Deterministic and record-stable. The shift is two numbers stored with the pcurve.
- **Against (b):**
  - `OnChart`, a public type, grows two fields (`shift`, and the stored `domain` it implies).
  - A new record tag, `on_chart_shifted`. Old records read unchanged.
  - Each shifted evaluation pays one multiply-add on the parameter plus a factor k^i on the i-th derivative. Unshifted pcurves take the old path, bit for bit.
  - Only kinds with an exact move are covered. `AngleLine`/`AngleWave` under a stretch other than 1 are still refused as `PcurveKind`. That case is unreachable on a refit face: only a parabola's shift stretches, and a parabola's pcurve on a surface of revolution is `OnChart`. A future kind with no exact move would reopen the question.
- **For (a):** general. Any future kind could be fitted, and a caller could stop a long transform.
- **Against (a):**
  - It threads a budget through about 12 callers for work that (b) shows is removable.
  - The result stays approximate, with a recorded fitted bound.
  - It stays slow: about 0.1 s per oblique rim.
  - Under "fastest correct" and "one honest signature per op", a budget on an operation that need not search is the wrong shape.

Decision: (b).

### Why the shift lives in `OnChart`, not in an affine `Chart`

An `OnChart`'s curve and chart can be stale relative to the current edge after earlier similar maps (only uv-preserving maps are applied to them). A reparametrization of the existing use's pcurve is correct whatever those hold. Changing the chart instead would also change what every other reader of the chart sees.

### What was built

- **`scx_curve::ParamShift`** gains:
  - `try_affine(by, stretch) -> Option<Self>`: finite, stretch > 0.
  - `unapply(s)`: the inverse of `apply`.
  - `then(next) -> Option<Self>`: composition.
  - `domain(ParamDomain) -> Option<ParamDomain>`: a domain moved by the shift.
- **`scx_num::domain::ParamDomain::negated`**, total: the domain run backward.
- **`scx_curve::OnChart`:**
  - New fields `shift: ParamShift` (`NONE` from `new`) and `domain: ParamDomain`, the curve's domain moved by the shift.
  - `reparametrized(shift) -> Result<Self>`: composes, `NotFinite(Origin)` on overflow.
  - `shift()`.
  - `domain()` is now `const` and returns the stored domain.
  - `point`, `jet_over`, `enclose_over`, `enclose_jet_over`, `reversed`, `restrict`, `closest` and `invert` honour the shift.
  - `over` and `reference` stay on the 3-D curve's parameter.
  - Every unshifted path is guarded by `shift == NONE` and keeps its old arithmetic, so existing results are the same bits.
- **`scx-record`:**
  - Tag `on_chart_shifted` (9) writes the `on_chart` body plus `[by, stretch]`.
  - A stretch that is not positive and finite is refused as `BadInterval` at the shift's offset.
- **`scx-mass` `breaks`:** the 3-D curve's NURBS knots are moved through the shift.
- **`scx_brep` `transform`:**
  - `refit_use` keeps a pcurve with an unshifted parameter, and otherwise moves it with `reparametrized`, which now has an `OnChart` arm.
  - Removed: the `spline_pcurve` fallback, the `Refitted` record, `TransformError::Fit`.

### Tests

- **Renamed and rewritten, on purpose:** `a_stretch_refits_an_on_chart_pcurve` became `a_stretch_moves_an_on_chart_pcurve_exactly`.
  - The old test proved that the oblique cap's `OnChart` rim, under a skew stretch, was fitted as a NURBS pcurve and lay on its edge within its reach.
  - The new one proves:
    - no pcurve is a NURBS (nothing is fitted);
    - exactly one use per frame is a shifted `OnChart`;
    - that use lies on its edge to 1e-12;
    - every use is still within its reach at 400 samples.
- **New `scx-curve` unit tests (chart.rs):**
  - `a_shifted_pcurve_is_the_pcurve_at_the_moved_parameter`: jets to order 2, derivatives scaled by k^i, to 1e-12.
  - `a_shift_composes_and_reverses`.
  - `shifted_intervals_enclose_the_values`.
  - `a_shifted_pcurve_inverts_on_its_own_parameter`: domain and `closest` on s.
- **`scx-record` round trip:** every third generated `OnChart` is shifted, reversed on odd draws. `on_chart_shifted` therefore round-trips to the bit in both encodings.
- **Unchanged:** `a_non_similar_map_keeps_the_closed_form` (scx-mass truth) and FT6's other refit tests pass as before.

### Costs

Measured with a throwaway timer, none committed. Release build.

| | before (FT6, main) | after (FT6b) |
|---|---|---|
| fits inside `transform`, scx-brep + scx-mass suites | 3 (all on the oblique-cap rims) | 0 |
| oblique-cap transform (one `OnChart` rim moved; whole `transform` call, three frames, two runs) | 77–142 ms | 0.41–0.70 ms |
| refit with nothing to fit | 13–47 µs | unchanged path |
| unshifted `OnChart` evaluation | — | same code path (guarded), same bits |

The difftest groups `t_transform`, `t_pcurve_write`, `t_pcurve`, `t_curve` and `t_mass` pass unchanged.

### Choices (for and against)

- **The domain is stored, not derived.** `domain()` stays a `const` accessor rather than computing `shift.domain(curve.domain())` on each call.
  - For: no `Option` on a hot accessor; one computation per construction.
  - Against: the stored value must be built the same way on every path. `reversed` and the record reader both go through `shift.domain(curve.domain())`, so a periodic base matches to the bit. `reversed` uses `0.0 - by` so a zero shift stays +0.
- **The shift composes rather than replacing.** A pcurve shifted twice holds one composed shift.
  - For: one affine map per evaluation, whatever the history.
  - Against: composition rounds once per step. Each step is exact to an ulp of the shift's terms.
- **`AngleLine`/`AngleWave` with stretch other than 1 stay a typed refusal.**
  - For: unreachable today. Giving them a stretch field would be API with no caller.
  - Against: a new non-similar case that reaches them would be refused rather than moved.

### Open

- None blocking. If a kind with no exact move ever needs moving, the question of (a) reopens. It should then come with the same before/after counts.

## OF2 as built (11-29)

`Surface::offset` now routes the kinds with no closed form onto `PK2`'s `Definition::Offset`
(research 80 `OF2`, the surface half), and the two consumers that refused a NURBS or
procedural surface take the same path.

- **API.** One signature for every kind: `Surface::offset(&self, d: Length, over: Extent2d,
  aim: f64, &mut Budget, &Stop) -> Result<(Surface, UvMap), OffsetError>`. A plane,
  cylinder, cone, sphere or torus is `OF2a`'s closed form, and `over`, `aim`, the budget and the
  stop are not read (the tests assert zero budget units). A NURBS or procedural surface is
  `Surface::Procedural` of `Offset::new(base, d, over, aim, ..)` in the same uv, so the map is
  the identity. Zero is the surface itself at no cost. `OffsetError::Unsupported { surface }`
  is gone; `OffsetError::Definition(ProceduralError)` carries `PK2`'s refusal (a fold over the
  box, the fit, the nesting limit, the budget, the stop) with its kind and source, name
  `offset_definition`.
- **Folding.** An offset of an offset that is neither transformed nor reversed, whose fold
  check proved its box clear and whose box holds the new box, is the offset of its base by the
  sum. Why it is exact: for `O = B + d N`, `O_u x O_v = det(I - d S)(B_u x B_v)` with `S` the
  shape operator, and `det(I - d S) = (1 - k1 d)(1 - k2 d) = Phi / W^4`, which `PK2`'s fold check
  proves above zero over the box. So `O`'s unit normal is `B`'s wherever the check holds, and
  `O + e N_O = B + (d + e) N_B` there, for any base, not only the closed forms. This corrects
  `PK2`'s note above ("a nested offset of a non-planar base is not in general an offset of the
  base by the sum"): it is, wherever the inner offset is regular, and the pin folds nested
  offsets the same way (`procedural.rs` table). Back by the whole distance gives the base
  itself at no cost. Outside the proved box (or past `Unproven { fold: Undecided }`) the
  offset nests as `PK2` built it.
- **Blend.** `Blend::offset(d, aim, &mut Budget, &Stop)`: the identity `r' = r - s_0 d` holds
  on every support kind, so a NURBS or procedural support now offsets to its definition over
  its own box (`domain().working(Clamp::Sample, Clamp::Sample)`, the knots' domain or the
  procedural surface's) where it was `NoIdentity { cause: Support { .. } }`. That cause is
  removed. A blend on analytic supports reads none of the new arguments.
- **STEP.** `OFFSET_SURFACE` on a basis made exactly as an analytic kind (directly, or as an
  exact offset of one) is the closed-form offset (O(1), no budget), with the distance along
  the basis's normal as ISO 10303-42 states it; a collapse is `GeomCause::Offset` (a typed
  `Bad`). A basis made only within a deviation (a recognition, whose normal the deviation does
  not bound), a B-spline basis, and a NURBS or procedural basis still wait
  (`Waits::OffsetSurface`), before any fit is paid for: such a face would wait at
  `Waits::PcurveFit` anyway, so building the procedural offset first would spend `PK2`'s cost on
  a face the importer cannot use.

Measured (release, throwaway timer in the same binary, not committed; one machine, loaded):

| case (aim 1e-3 unless stated) | before | after |
| --- | --- | --- |
| plane / cylinder / cone / sphere / torus offset, ns per call (main's `Surface::offset` against this branch's, separate runs) | 18-18.5 / 8.4-9.4 / 56-60 / 7.9-8.6 / 13.8-15.0 | 18.3-20.5 / 10.6-11.5 / 57-64 / 11.5-13.3 / 15.5-16.2 |
| biquadratic NURBS, box 0.25..0.5 squared, d 0.125 | `Unsupported` | 118 ms, 1,710 units (aim 1e-2: 75 ms, 1,068) |
| same, its whole box 0..1 squared | `Unsupported` | 3.65 s, 51,639 units |
| offset of that offset by -0.04, folded (box held) | `Unsupported` | 84 ms, 1,256 units |
| same, nested (wider box, not folded) | `Unsupported` | 2.17 s, 6,214 units |
| back by the whole distance | `Unsupported` | 0.4 µs, 0 units |
| revolution of a leaning line, box 0.05..0.15 x 0.25..0.75, d 0.3 | `Unsupported` | 11.8 ms, 287 units |
| NURBS cylinder r 1 moved 1.5 inward (fold) | `Unsupported` | 0.13 ms, 1 unit, `SelfIntersecting` |
| blend support: NURBS plane over -10..10, whole box, d 0.5 | `NoIdentity` | 15 ms, 456 units |
| STEP `OFFSET_SURFACE` on a plane | `Waits` | O(1), 0 units |

No path that was cheap before pays `PK2`'s cost: the analytic arms and every blend on analytic
supports read no budget, and STEP builds only closed forms. The analytic dispatch is 1 to 4 ns
slower per call (cylinder and sphere the most, against 8-9 ns): the wider signature, with the
non-analytic path already out of line (keeping it inline was the same or worse; marking the
dispatcher `#[inline]` made the cylinder 17 ns). Budget units on these arms are zero before and
after. An offset is made once per face, so this is not on a per-point path. The 8-15 s sphere case of `PK2` is
not on any path here (a sphere offsets in closed form); the costly cases are new capability,
and folding keeps a second offset at the cost of one (84 ms against 2.17 s nested).

Choices (for and against):

- **One signature with a box, aim, budget and stop.** For: one honest signature per op; an
  analytic caller passes them and they cost nothing. Against: every analytic caller now names
  arguments it does not use; a separate analytic-only function would read cleaner there but
  would be a second signature for the same op.
- **The non-analytic path out of line.** For: keeps the analytic dispatch small. Against: the
  dispatch is still 1 to 4 ns slower than main's (above); passing `over` by reference or an
  analytic-only fast path are untried.
- **Folding only on a proved box.** For: exact by the derivation above. Against: a nested
  offset on a box wider than the first's check costs a second level (2.49 s against 126 ms);
  the caller can pass the same box to both.
- **Blend supports offset over their whole box.** For: the support's own domain is what the
  blend reads, and no caller passes a narrower one yet. Against: a large support fits more
  than the blend needs (the biquadratic's whole box is 3.65 s against 118 ms for a sixteenth of
  it); `OF6` should pass the box the blend's rails reach.
- **STEP non-analytic bases still wait.** For: the face could not be used until its edges'
  pcurves are fitted. Against: once `Waits::PcurveFit` is closed, this is a one-line change.

Open:

- **`offset_surface`, the `OF7` brep front** (the pin's 4 `offset_surface.rs` tests: box planes,
  cylinder side, a ball closing, bad arguments) needs edges on `Definition::Offset` faces:
  either a curve-on-surface kind or a certified curve fit for each edge's image. Not built.
- **`certified_offset_net`, the other `OF7` front**, would be `Procedural::net()` and `bound()` of
  the offset rebuilt at the caller's tolerance; not added as a separate function until a
  caller (an export with no offset kind) needs it.
- **`OF2`'s brep half** (`scx_offset::offset_faces` with a distance per face) is not built; this
  is the per-kind surface step it calls.

## PK2b as built (11-29)

PK2's offset net built at about half its cost, with no proof loosened: every case below is
still `Certified`, the fold check and the fit's certificate are unchanged, and a pole now
refuses before the fold check spends anything.

- **Where the cost was.** The budget units are FT7's certificate, not the offset: about
  11 to 18 boxes per cell, 1,589 cells for the sphere below over 7 rounds (28,296 box
  enclosures at 2 units, 33,065 point reads, 2,138 grid points). The fold check was 292 units
  (sphere) and 3,144 (torus). In time, 85% of a box enclosure (66 µs of the offset's) was the
  base read in a dual of a box jet, `D1<BoxJet>` (57 µs; the base in a plain box jet costs
  14 µs). The sphere's and torus's bases are the rational quarter arc, so their reads are
  divisions, and a dual division forms the reciprocal's work three times. Half the fit's
  source time was the box's centre, read as a zero-width box at the same order 3.
- **`BoxJet<W>`.** The private box jet is generic in its width (total order `W - 1`, default
  4, bit-identical to the old one at 4), with `to_order` and an exact `partial` (the
  coefficients past the order held are whole, never dropped).
- **`SurfaceFn::partials_at`.** A new trait method with a default: the enclosures at a point
  to order 2, which is all the certificate reads at a box's centre. The fitter's `over_box`
  calls it in place of `partials_over` on a zero-width box. Every source gets it.
- **The offset's enclosures.** `Source` overrides both: the base is read once in
  `BoxJet<5>` (`BoxJet<4>` at a point), `B_u` and `B_v` are its exact partials, the normal is
  built in `BoxJet<4>` (`BoxJet<3>`), with one reciprocal for the three quotients. A flip
  negates its axis's variable, so the jet's slopes are the base's times `±1`, and the cross
  product is negated where exactly one direction is flipped. `Def::eval` (points, jets,
  `Ivl`, `Ser`) is unchanged.
- **Early refusals.** `Offset::new` refuses an aim not finite and positive
  (`Fit(Aim)`) and a box not finite or of no width (`Fit(Domain)`) before the fold check,
  the fit's own errors moved ahead of it. The fold check first reads `W^2` in `f64` at each
  corner of the box and of its pieces between breaks (1 unit each), and refuses a zero or
  non-finite one, the new `ProceduralError::NoNormal { at }` (`Refused`,
  `procedural_no_normal`); a piece whose middle has `W^2` proved zero refuses the same way.
  The sphere's pole at a corner now refuses at the first corner read, where it spent the
  65,536-piece cap and then the fit refused it as `Fit(SourceNotFinite)`.

Choices, each with the case for and against:

- **Base one order up, partials by exact differentiation, against the order-3 dual.** For:
  one base read instead of the dual's three-fold work; the partials of a box jet are exact
  (a coefficient times its index), so `B_u`, `B_v` to order 3 are as sound as the dual's.
  Against: the enclosures are not the same intervals, and a few boxes come out wider: the
  sphere's units went from 92,087 to 92,870 (+0.9%) and the torus's from 118,676 to 121,533
  (+2.4%), with the sphere's knots 31 x 43 becoming 31 x 45. Taken: the time halves.
  `box_jets_meet_the_dual_reading` checks the new enclosures against the old reading at
  points of a box, over all four flips and a map, to order 3, and the order-2 point
  enclosures too.
- **An offset-specific centred override.** Tried: the order-3 centred form (value and
  gradient at the centre plus the dual's partials over the box, met with the natural form)
  cut the sphere from 92,087 to 68,977 units but took the build from 5.4 to 15.9 s (three
  jet reads per box). Not kept: the units are FT7's structural box count, and the time is
  the cost.
- **Reusing the base's enclosures between the fit and the fold check.** Not done: the fold
  check reads `D1<D1<Ivl>>` on its own bisection of the box (292 units on the sphere, about
  1% of the build), and the fit's boxes are its cells' branch and bound; they rarely share a
  box, and the fold check is not where the time goes.
- **An exact offset where the base has a closed form.** Not done here. OF2a's
  `Surface::offset` gives the analytic kinds' offsets exactly; routing an analytic base there
  belongs in OF2a's dispatch, as PK2's row leaves open. Inside `Offset::new` an exact net
  would have to be certified against the definition anyway, and taking OF2a's equality on
  trust would make `Definition::Offset` stop being what certifies its net.
- **The pole check at corners only.** For: the fit's grid holds the box's and the breaks'
  corners, so every pole the fit refused at a corner is now refused first; poles on an axis
  of the analytic kinds sit on box edges in practice. Against: a pole strictly inside a
  piece is still found by the fit (or its enclosures go whole, `NotWithin`), after the fold
  check. A typed cause, not `Fit(SourceNotFinite)`: the offset knows why (no normal) and
  where, and the old error named the fit's grid.
- **The fold cap scaled to the caller's budget: not done.** For: a near cusp would spend
  what the caller allows and leave the rest to the fit, and a test could use a small budget.
  Against: the answer would depend on the budget. With a cap of half the remaining budget,
  a box whose fold check needs 40,000 pieces under a 60,000 budget turns from `Certified` to
  `Unproven`; Clear or Undecided would stop being a property of the input. The fit keeps
  its caps fixed (`MAX_CONTROL_POINTS`, `Ended::Cap`) and makes budget exhaustion an error,
  as the fold check already does: budget decides whether an answer comes, not which. A
  caller who wants less time passes a smaller budget and gets `Exhausted`. The cap stays
  65,536.

Counts, release build, aim `1e-3`, one machine under heavy shared load (best of three
runs; throwaway timers, not committed). Every case is `Certified` on both.

| case | main b5a44f33 units | main time | main knots | PK2b units | PK2b time | PK2b knots |
| --- | ---: | ---: | --- | ---: | ---: | --- |
| sphere offset | 92,087 | 4.43 s | 31 x 43 | 92,870 | 2.04 s | 31 x 45 |
| torus offset | 118,676 | 5.42 s | 39 x 43 | 121,533 | 2.94 s | 39 x 43 |
| plane offset | 23 | 0.1 ms | | 27 | 0.1 ms | |
| in-volume (PK2's case) | 875 | 10.6 ms | 11 x 9 | 875 | 8.1 ms | 11 x 9 |

The plane's 4 extra units are the corner `W^2` reads. On the sphere, the fit's box reads
went from 2,414 ms to 1,164 ms and its centre reads from 2,390 ms to 442 ms. The in-volume
bound moved in its last digits (`9.106104479740323e-7` to `9.106104479739792e-7`).

Debug test time. Four tests shrank their boxes or caps, each keeping the truth it checks:
`a_near_cusp_is_unproven` builds through the private `Offset::capped` with a 1,024-piece cap
(the cusp is still `Unproven`, the cap is what it proves, not its size); the biquadratic
test's box is `(0.125, 0.125)..(0.625, 0.625)`; `nested_sphere_offsets_add` uses
`(0.1, 0.4)..(0.15, 0.5)`; the pole refusal now stops at the first corner, under 100
units, where it spent the 65,536-piece cap.

Debug, nextest, per test (before: main's tests on the loaded build machine; after: the
other build machine, lighter load, so the ratio overstates the gain):

| test | before | after |
| --- | ---: | ---: |
| `nested_sphere_offsets_add` | 114 s | 8.8 s |
| `biquadratic_offset_partials_match_closed_form` | 110 s | 5.7 s |
| `a_near_cusp_is_unproven` | 77 s | 3.2 s |
| `sphere_offsets_are_concentric_spheres` | 54 s | 8.1 s |
| `torus_offsets_keep_the_tube_circle` | 50 s | 7.3 s |
| `refusals_are_typed` | 42 s | 4.8 s |
| `reversed_and_transformed_map_every_point` | 32 s | 4.9 s |
| `offsets_past_the_least_radius_are_refused` | 12.6 s | 1.8 s |

The slowest offset test went from about 150 s (PK2's figure) to under 10 s.
