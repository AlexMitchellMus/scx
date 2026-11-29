# 79 - Layer 4: the idiom hunt ahead of `scx-sketch`, `scx-teeth` and `scx-dxf`

Written for solidcorex, 2026-11-29. Step 5 of 01 §10.2 (01:1354) widens the geometry of layers
1 to 4. It names three crates that nobody has started. All three sit on `scx-planar` (01:88-90):

- `scx-sketch`: constraint residuals over dual numbers and their solver, and sketch arc
  arithmetic (01 counts 363 lines);
- `scx-teeth`: gear and spline tooth profiles and involutes (11,826 lines);
- `scx-dxf`: DXF read and write of 2-D paths (no pin count; the pin's reader and writer are
  application code).

Step 5's gate for them is "difftest per function; certified bounds checked; … DXF corpus".

This note does for these three what 72, 74 and 75 did for steps 4, 6 and 7. Each task names the
step-5 rows of 77 it waits on, and a task that waits on nothing can start now. For each crate the
note gives:

1. what the pin does, its size, and who calls it (the application included);
2. the algorithms and the lessons the pin records;
3. the idiom hazards, with file and line (the classes of research 57);
4. which tests assert truth and which only assert the pin's output;
5. the performance traps;
6. what `scx-planar`, `scx-num`, `scx-algo` and `scx-nurbs` already provide;
7. the proposed Rust shape.

§1 gives the rulings shared by the three crates. §2 to §4 are the crate sections. §5 is the task
table and its graph. §6 gives the truth tests per task, §7 the open questions, §8 the case against
this plan, §9 the proposed 04 rows and §10 what this note did not do.

- **Labels** (as in 57, 63, 72, 74 and 75):
  - READ: read from the pin's code or docs, or from this repository's code and docs.
  - MEASURED: counted here; the method is given in §0.
  - JUDGED: a design judgement, or analysis done here.
- **Pin paths.**
  - `K/` is the pin kernel's `src/`, and `O/` is `solidcore-ops/src/`.
  - `A/` is the application's `crates/kernel/src/` in the pin's repository (the SolidCraft kernel
    crate that calls ops). `AS/` is the application's `crates/sketch/src/`, `AI/` its
    `crates/io/src/`, and `AD/` its `crates/doc/src/`.
  - The application crates are licensed MIT OR Apache-2.0 (the pin repository's workspace
    `Cargo.toml`, READ), so reading them is within 04's licence rule.
  - Line numbers are at the pin commit of 63.
- **Nothing here was built or run on the pin.** It was read with grep, sed and wc only.

## 0. How the counts were made (MEASURED)

- Lines are `wc -l` per file, tests included. "Non-test" means above the file's first
  `#[cfg(test)]`. `K/teeth/involute.rs` has inline test items at :673, :680 and :1047, so its
  non-test count is a lower bound.
- A **swallow** is a non-test `.ok()`, `unwrap_or*`, `Err(_) =>` or `let _ =`. Each was counted by
  grep, and the ones that matter are listed by line below.
- A **literal** is a float literal of the form `NeM` below 1e-2 in non-test code.
- Unit tests are `#[test]` counts per file or directory.
- "Truth test" means the assertion is a closed form, an algebraic property, an independent oracle
  or a stated invariant. "Pin-output test" means counts, kinds, goldens or layout compared with the
  pin itself.

| Area | Pin files | Lines | Non-test swallows | Literals | Unit tests |
|---|---|---|---|---|---|
| Sketch residuals | `K/eval/constraint.rs` (362), `O/constraint.rs` (53) | 415 | 0 (but see §2.2: one NaN default) | 13 | 2 in `K/eval/tests.rs:2063-2135`, none in the files |
| Sketch arcs | `O/sketch_arc.rs` (156), `K/math.rs:1140-1300` | ~316 | 0 | 12 in the math block | 6 in `O/sketch_arc.rs` |
| Teeth (all of `K/teeth*`) | `teeth.rs` (175) and 13 files under `K/teeth/` | 11,812 in files, 24,715 with `K/teeth/tests/` | 72 (fit 23, shaft_spline 20, outline 11, bspline 4, seat 3, five others 2 or fewer each) | 65 | 130 in `K/teeth/tests/` (~12,900 lines) |
| DXF (pin) | `O/dxf.rs` (8), `O/dxf/{import 20, export 182, export/bounds 129}`, `K/prism/{arc_conversion 1,305, bounds 111, transform 71}` | 1,826 | 0 | 6 | 10 of the 73 in `K/prism/tests.rs` touch conversion |
| DXF (application) | `AI/dxf.rs` (4,172) and `AI/dxf/*` (1,214), `AI/dxf_out.rs` (3,625) and `AI/dxf_out/*` (4,480), `AI/sketch2d.rs` (83) | 13,574 | 20 in `AI/dxf.rs` | — | 113 in `dxf.rs`, 70 in `dxf_out.rs`, 25 in `crates/io/tests/dxf_paths.rs` |
| Sketch solver (application) | `AS/` (`solver.rs` 4,546, `wire_solve.rs` 2,076, `linalg.rs`, `sparse.rs`, `redundancy.rs`, `decompose.rs`, …) | 51,908 | not counted | — | not counted |

The teeth files, non-test lines (to the first `#[cfg(test)]`) / swallows / literals:
`teeth.rs` 120/1/2, `bound.rs` 421/0/3, `bspline.rs` 206/1/0 (510 with tests), `fit.rs` 1,244/11/6
(2,240), `involute.rs` 672/0/5 (1,266), `master_spline.rs` 595/2/3, `mesh.rs` 723/2/3, `outline.rs`
1,561/11/12, `pair.rs` 221/0/0, `round_face.rs` 774/2/5, `seat.rs` 355/3/2, `section.rs` 700/0/6,
`shaft_spline.rs` 1,039/20/6, `straight.rs` 1,232/1/12. The whole-file swallow counts (72 above)
include a few test-gated helpers, such as `bspline.rs:209` (MEASURED).

## 1. Shapes common to the three crates, and the rulings

### 1.1 What the pin does on every path (READ)

- **Fixed epsilons decide geometry.** `1e-9` for a unit vector or a coincident point, `1e-12` for a
  circumcentre determinant or a solver denominator, `1e-6` for "square to a radius" and "same
  plane" (§2.2). In teeth, `1e-9 * (1 + r)` closes a join (§3.2). In DXF, `1e-9` mm is the least
  arc tolerance (`K/prism/arc_conversion.rs:184`).
- **Platform transcendental functions.** `f64::tan`, `sin_cos`, `atan2`, `acos` and `sqrt` appear
  in `K/eval/constraint.rs`, `K/teeth/involute.rs:43, :74, :186, :278, :1221` and
  `K/teeth/straight.rs:172`. Teeth makes up for this with its own interval series
  (`K/teeth/bound.rs`: "Nothing here trusts the platform's `sin`, `cos`, `atan` or `hypot`").
- **`Option` where a typed reason exists.** The arc helpers return `None` for four different
  causes. `K/prism/arc_conversion.rs:1152` `bulge_arc` returns `Option<Seg2>`.
- **String errors.** `PathRefusal { piece, reason: String }` (`K/prism/arc_conversion.rs:22`) and
  `IoError::Invalid(String)` (`AI/lib.rs:341`).
- **Samples standing in for proofs.** A 4,096-step scan finds where the teeth fillet meets the
  flank (`K/teeth/involute.rs:558`). The outline holds flanks as point chains (`Piece::Curve`).
  The application's sketch solver differentiates by central differences (`AS/solver.rs:7`).

### 1.2 Rulings for these crates (JUDGED)

- **R1. No fixed epsilon decides a branch.** A branch is decided either by an exact predicate
  (`scx-planar`'s orientation and in-circle tests, READ) or by a certified enclosure. The
  resolution (04) is the only length scale, and it is an input.
- **R2. Typed errors with the 04 kinds** (Refused, Unsupported, Exhausted, Cancelled, Defect),
  each with a cause enum. No `String` reasons, no `Option` for a refusal, and no NaN default.
- **R3. Budget and Stop** go on every loop that grows with the input or iterates to convergence:
  the solver, outline certification, the fit, INSERT expansion and the tokenizer over a file.
  Work units are deterministic (04).
- **R4. `scx_num::fmath` only.** No platform `sin`, `cos`, `tan`, `atan`, `acos` or `hypot`, and
  no FMA. Every evaluator is generic over `scx_num::Trig` (READ: `scx-num/src/trig.rs:133`), so
  one body serves `f64`, `Ivl` and the jets.
- **R5. Exact first.** The truth is the exact definition: a closed-form involute, a bulge arc, a
  DXF spline's own control points. A point chain or a fitted B-spline is a view derived on request
  and carries its certified bound. It is never the stored value.
- **R6. Truth over pin.** Where the pin's value is approximate and an exact or better-rounded one
  is correct, the result changes. The difftest records the difference as `better` and gives the
  closed form that decides it (04, 11-27).

## 2. `scx-sketch`

### 2.1 What the pin does (READ)

- **Residuals.** `K/eval/constraint.rs` is forward-mode automatic differentiation:
  - `Dual { v, d: [f64; N] }` with `N = 18` (:9), and a trait `Num` (num, val, sqrt, atan2;
    :21-29) implemented for `f64` and `Dual`;
  - a 3-vector `V<T>`;
  - residual functions generic over `Num`: `size`, `weight` (:235), `unit` (:240), `circumcenter`
    (:246), `circumradius`, `point_on_line` (:259), `point_on_circle` (:269), `plane_distance`
    (:278), `plane_angle` (:283), `plane_reversed` (:289), `plane_angle_residual` (:296), and the
    operand helpers `circle_points`, `arc_circle_points`, `same_plane`, `plane_normal` and
    `plane_point`.
- **Ops wrapper.** `O/constraint.rs` re-exports these and adds `point_on_curve`.
- **Sketch arcs.** `O/sketch_arc.rs` wraps the 2-D arc helpers in `K/math.rs:1140-1300`:
  `unit_2d`, `unit_between_2d`, `left_normal_between_2d`, `tangent_arc_centre_2d` (:1163),
  `bisector_centre_2d` (:1187), `is_square_to_radius_2d` (:1196), `circumcentre_2d` (:1203),
  `three_point_circle_2d` (:1224) and `arc_third_point_2d` (:1257).
- **The solver is not in the pin.** The 2-D sketch solver is application code:
  - `AS/solver.rs` (4,546 lines) is Levenberg-Marquardt on a dense or sparse Jacobian from
    **central differences** (`AS/solver.rs:7`). It uses `MAX_ITERS` 500 (:39),
    `MAX_COMPONENT_VARS` 4,000 (:48), `TOL` 1e-9 (:50), `ACCEPT` 1e-6 (:52), `SLIDE_WEIGHT` 0.01
    (:68) and `MIRROR_AXIS_WEIGHT` 1e8 (:71). It splits components by union-find, eliminates
    constructively, and returns `SolveStatus::Failed` with the geometry unchanged.
  - `AS/wire_solve.rs` (2,076) is the 3-D wire solve, the user of the duals. It uses `TOL` 1e-10
    (:32), `MAX_ITERS` 200 (:36), `MAX_WIRE_VARS` 1,500 (:38), `WORK_BUDGET` 4e9 multiply-adds
    (:45), `MAX_STEP` 0.05 (:49), `MEET` 1e-9 (:57) and `ARC_TOL` 1e-3 (:59).
- **Callers.** `A/services.rs:20, 21, 34, 35` re-export `solidcore_ops::{constraint, dxf,
  shaft_spline, sketch_arc}`. Then:
  - `sketch_arc` is called from the UI's inference, tools and sketch dimensions;
  - `constraint` from `AD/project.rs:2166` (`same_plane`), `AS/wire_dual.rs:3, 6` and
    `AS/wire_solve.rs:29`.
- **The lesson** (#10608, recorded at the pin's numeric-difference sites): central differences
  lose digits at large coordinates. Duals give the derivative to rounding at any offset.

### 2.2 Idiom hazards (READ)

| Where | What | Class |
|---|---|---|
| `K/eval/constraint.rs:58-60` | `Dual::var(v, i)` silently gives no derivative for `i >= N` | failing default |
| `:136` | `sqrt` derivative set to 0 below `1e-150` | tolerance fallback (a wrong derivative, not a refusal) |
| `:142` | `atan2` derivative dropped when `r2 <= 1e-300` | tolerance fallback |
| `:236` | `weight(l) = T::num(l.val().max(1e-9))` drops the derivative of the weight and floors it | silent approximation (JUDGED: a Gauss-Newton scaling, but undocumented as such) |
| `:242`, `:262` | `unit` and `point_on_line` floor the length at `1e-12` | tolerance fallback |
| `:291` | `plane_reversed` with `-1e-9 * max(len, 1)` | fixed epsilon decides a sign |
| `:310` | `plane_angle_residual` switches formula at `pi/2 - 1e-9` and returns a `Vec<T>` whose length depends on the branch | fixed epsilon; shape changes with value |
| `:341-350` | `same_plane` with a `1e-6` mm height | fixed epsilon |
| `O/constraint.rs:22` | `point_on_curve` returns `vec![T::num(f64::NAN)]` for malformed operands | failing default (NaN residual) |
| `K/math.rs:1143, :1170, :1177, :1233, :1269` | `1e-9` decides coincidence, a chord along the tangent, a radius and a sweep | fixed epsilon; `Option` for 4 causes |
| `K/math.rs:1197` | `is_square_to_radius_2d` with `1e-6` on a dot product | fixed epsilon |
| `K/math.rs:1209` | `circumcentre_2d` refuses `|d| < 1e-12` (scale-dependent: the determinant is an area) | fixed epsilon on a quantity with units |
| `K/math.rs:1237` | `asin` of a clamped ratio | silent clamp |
| `AS/solver.rs:68, :71` | `SLIDE_WEIGHT` 0.01, `MIRROR_AXIS_WEIGHT` 1e8: penalty weights in place of exact elimination | magic weights |
| `AS/solver.rs:7` | central differences | sample standing in for a derivative |

- **Already ported here.** `scx-num/src/math.rs:1089-1290` already holds `unit_2d` …
  `arc_third_point_2d`, transliterated with the pin's epsilons. They are checked by
  `scx-difftest/tests/diff/t_math.rs` (READ). The hazards above are therefore in this repository
  now, not only in the pin.

### 2.3 Truths and tests (READ)

- `K/eval/tests.rs:2063`, attachment residuals: values in closed form, and the derivative entries
  (`d[2] = 1`, `d[1] = -1`) exact. This is a truth test.
- `K/eval/tests.rs:2094`, plane measures: `atan2(3, 4)` and its derivative `4/25`, the
  circle-points identity `(x-1)² + (y-2)² = 25`. Truth.
- `O/sketch_arc.rs`, 6 tests: unit circle centre and radius, sweeps of `1.5 pi` and `pi/2`. These
  are closed forms, checked within a `1e-9` "near". Truth, with a loose bar.
- `same_plane`'s two asserts in `K/eval/tests.rs` test the `1e-6` threshold itself. Pin-output.

### 2.4 Perf traps (READ, JUDGED)

- Central differences cost `2n` residual evaluations per Jacobian. A forward dual of width `N`
  costs one evaluation of `N`-wide arithmetic per `N` columns (JUDGED). The pin's fixed `N = 18`
  is enough for one constraint's local variables. A whole sketch's Jacobian is assembled by
  seeding each constraint's own variables, which is what `AS/wire_dual.rs` does (READ).
- Dense LM is `O(n³)` up to 4,000 variables per component (`AS/solver.rs:48`). The sparse path
  exists in `AS/sparse.rs`. A port keeps both and chooses by fill (JUDGED).

### 2.5 What is already here (READ)

- `scx_num::Ring` (lift for `f64` and `Ivl`), `Point2<T>`/`Vec2<T>` generic, `Trig` over `f64`,
  `Ivl` and the jets, and `fmath`.
- `scx_num::jet`: fixed-order jets in one or two variables. There is **no `n`-variable gradient
  dual**.
- `scx_algo::LocalSolveNd<const N>` (closure solver with a `jacobian`), the global solve and
  Krawczyk.
- `scx_planar`: exact orientation, `Segment`, `Region`, tangents (`tangent_segment_circle`,
  `tangent_circles`).

### 2.6 Proposed shape (JUDGED)

```rust
// scx-sketch
/// Forward gradient over N seeded variables; Trig and Ring like f64 and Ivl.
pub struct Grad<const N: usize> { pub v: f64, pub d: [f64; N] }
impl<const N: usize> Trig for Grad<N> { /* fmath values, exact derivative rules */ }

/// Residuals written once over T: f64 for values, Grad for Jacobians, Ivl for certificates.
pub fn point_on_line<T: Trig>(p: Point3<T>, a: Point3<T>, b: Point3<T>) -> [T; 3];
pub fn plane_angle<T: Trig>(start: Point3<T>, end: Point3<T>, n: UnitVec3<T>) -> Angle<T>;

/// Arc arithmetic with typed causes decided by exact predicates.
pub fn tangent_arc(from: Point2, dir: UnitVec2, through: Point2) -> Result<Circle2, ArcRefusal>;
pub fn three_point_arc(a: Point2, b: Point2, c: Point2) -> Result<Arc2, ArcRefusal>;
pub enum ArcRefusal { Coincident, Collinear, ChordAlongTangent, SweepNotProper }

/// The solve (only if Q1 takes it): exact Jacobians, Budget and Stop, deterministic order.
pub fn solve(system: &System, start: &Values, budget: &mut Budget, stop: &Stop)
    -> Result<Solved, SolveError>;
pub struct Solved { pub values: Values, pub residual: f64, pub rank: Rank }
pub enum SolveError { Exhausted { best: Values, residual: f64 }, Cancelled,
                      Inconsistent { residual: f64, rows: Vec<RowId> } }
```

- **Residual degeneracy without floors.**
  - `point_on_line` uses the unnormalised cross product scaled by `|b-a|` once, so it stays
    defined, with exact derivatives, as `|b-a|` goes to 0 (the residual then measures distance to
    `a`; JUDGED).
  - `sqrt` and `atan2` at 0 take the one-sided limit only where it exists. Otherwise the residual
    reports `Degenerate`, and the solver drops the row for that step with a record (JUDGED).
- **`weight`** becomes an explicit per-iteration constant: frozen at the step's start, so it has
  no derivative by construction (the Jacobian is consistent), and documented as such (Q3).
- **Arc decisions.**
  - "Coincident" is `from == through` exactly, and "collinear" is `orient2d == 0` exactly.
  - Below that, a valid but ill-conditioned arc is returned with its conditioning recorded
    (04: valid input never refused, a lost accuracy recorded).
  - The `asin` clamp goes away: the half-sweep is `atan2(half-chord, sagitta-side)`, which is
    total.
- **The `_2d` helpers move out of `scx-num`** into `scx-sketch` with these signatures. The
  difftest keeps the pin comparison and records the refusal-band differences as `better`
  (§6, SK2).

## 3. `scx-teeth`

### 3.1 What the pin does (READ)

- **Scope** (module doc, `K/teeth.rs`): "Splined shafts and the hubs that fit them, from plain
  numbers."
  - Involute external teeth are generated by a rack with a round tip, which gives an involute
    flank, a trochoid root fillet and undercut. The internal (hub) space is broached.
  - Straight-sided splines and serrations are exact lines and arcs (`straight.rs`).
  - Master splines (`master_spline.rs`) make one tooth different so a hub goes on one way only.
  - **No spur or helical gear as such.** 01's "gear and spline" overstates the pin (Q4).
- **The flank and fillet are exact closed forms** in `K/teeth/involute.rs`:
  - `inv(a) = tan a - a` (:42).
  - `Flank::point(v)` (:184): parameterised by rack height `v`,
    `phi = (s/2 - v/(sin a cos a))/r`, `P = R(phi)·(r + v, v cot a)`.
  - `Fillet::point(phi)` (:274) is the trochoid traced by the rack tip's round,
    `P = R(phi)·(r + v_c·lam, -w·lam)` with `w = r·phi - u_c` and `lam = 1 + rho/len`.
  - `HubFlank::point(roll)` (:932) is the involute by unwound length,
    `rho = sqrt(rb² + L²)`, `psi = c - L/rb + atan(L/rb)`.
  - Each has `bend()`, interval enclosures of `P'` and `P''` over a parameter range (:201, :465,
    :948). `held()`/`off()` (:221, :229) bound how far a platform-computed point is from the true
    one, using `bound.rs`'s own rounded series.
- **The approximations are all in representation and search**, not in the curves (JUDGED from
  the above):
  1. **The output is samples.** `Piece::Curve { points }` (`outline.rs:32`) holds a flank as a
     point chain whose chords are certified within the tolerance (`outline::sampled`,
     `outline.rs:894`, starting from 8 pieces and halving). `MAX_CURVE_POINTS` is 50,000 and
     `MAX_OUTLINE_POINTS` 8e6.
  2. **B-splines are fitted.** `fit.rs` (2,240 lines) turns the point chains into B-splines,
     greedily by least squares, sampling the source at `tol/40`. `bspline.rs` (510) is its own
     B-spline evaluator.
  3. **The join is found by scanning.** Where the fillet meets the flank is found by 4,096 steps,
     then 200 bisections, then a `1e-9·(1 + r)` closure check (`involute.rs:558-588`).
  4. **The arc count is proved by a loop**: `ARC_ROUNDS` 64 rounds of sag bounds
     (`outline.rs:291, :324`).
- **Planning and bodies.**
  - `shaft_spline.rs` plans a spline from `SplineNumbers` into a `SplinePlan` and refuses with
    `PlanRefusal` naming the quantity.
  - `round_face.rs` (774) and `seat.rs` (355) read the **exact body** ("What a body has on and
    past a round face of it, read from the exact body"). They cannot live in a crate that depends
    only on `scx-planar` (JUDGED: they go to `scx-features`, Q5).
  - `section.rs` turns outlines into profile segments for sweeps, with Bézier pieces whose degree
    is lowered within the tolerance. `mesh::gap` measures how close two placed parts come (point
    to chord), and `Pair::through_a_cycle` checks the fit.
- **Errors.** `SolidError::Failed` carries `TeethFailure`, which is either
  `OutOfRange { what: &'static str, … }` or `Invalid(Why::…)` with named causes (`CurveTooFine`,
  `OutlineNotFinite`, `PiecesDoNotJoin`, `CrossingCheckTooIntricate`, …; `outline.rs:143, :700,
  :902, :1024`). The errors are typed, but `what` is a string.
- **Callers.**
  - Ops `O/shaft_spline.rs` (864 lines), `solidcore-convert/src/shaft_spline.rs` (737),
    `solidcore-record/src/shaft_spline.rs` (1,036).
  - The application, through `A/services.rs` (`shaft_spline`) and `A/round_face.rs`; then
    `AD/{shaft_spline, eval_shaft_spline, walk, document}.rs` and the engine's
    `schema/shaft_spline.rs` and `cmd/shaft_spline.rs`.
  - 01 sends `shaft_spline` to `scx-features` (01:128).

### 3.2 Idiom hazards (READ)

| Where | What | Class |
|---|---|---|
| `K/teeth/involute.rs:43` | `inv(a) = a.tan() - a`: cancellation for small `a` (`inv a ≈ a³/3`; at `a = 1e-3` about 6 of 16 digits lost, JUDGED) | precision loss near the base circle |
| `involute.rs:934` | `roll/rb - atan(roll/rb)`: the same cancellation near the cusp | precision loss |
| `involute.rs:43, :74, :186, :278, :1221`; `straight.rs:172` | platform `tan`, `sin_cos`, `acos` | not cross-platform (R4) |
| `involute.rs:558-588` | join by a 4,096-step scan: a double crossing inside one step is missed; then 200 bisections; then `1e-9·(1 + r)` | sample standing in for a proof; fixed epsilon |
| `fit.rs:555, :1150, :1183` | `unwrap_or(f64::NAN)` on knot and solution reads | failing default |
| `fit.rs:560, :1269` | `unwrap_or(0.0)` on values and matrix entries | failing default |
| `fit.rs:631`; `:2004, :2029` | `Err(_) => (NOTHING, NOTHING)`; `Err(_) => Err(f64::INFINITY)` | swallowed error |
| `fit.rs:1286-1299` | banded LU through the SMLib `RealMatrix` setters, every status swallowed by `.ok()?` | setters; out-params; swallows |
| `fit.rs:528` | `range_typed(…).unwrap_or((0.0, 1.0))` | failing default |
| `outline.rs:188, :799` | `unwrap_or([NAN, NAN])` for a point | failing default |
| `outline.rs:1321-1322` | knot ends `unwrap_or(0.0)`/`(1.0)` | failing default |
| `bspline.rs:361, :380` | `unwrap_or(INFINITY)`; `unwrap_or([Ivl::whole(); 2])` | failing default (the second is sound but hides a cause) |
| `seat.rs:123, :258`; `round_face.rs:389, :640` | frame and inverse statuses dropped by `.ok()` | swallow |
| `shaft_spline.rs:494-514, :569, :603-604, :639, :921` | standard values as `Option::unwrap_or` (30° pressure angle, addendum 0.5, dedendum 0.85, tip radius 0.4, flank 90°, …) | defaults hidden in a parser (JUDGED: standard values are right, but should be a named constructor) |
| `shaft_spline.rs:699-730` | the same defaults repeated as literals | duplicated default |
| `TeethFailure::OutOfRange { what: &'static str }` | quantity named by a string | stringly cause |
| `involute.rs:573`; `outline.rs:675` | `for _ in 0..200`, `for _ in 0..80` | fixed iteration caps outside any budget |

### 3.3 Involute closed forms against the pin (READ, JUDGED)

| Quantity | Closed form | Pin | Verdict |
|---|---|---|---|
| Involute of the base circle | `x = rb(cos t + t sin t)`, `y = rb(sin t - t cos t)`; polar `r = rb/cos a`, `theta = inv a` | exact, by rack height (`Flank`) or unwound length (`HubFlank`) | keep the parameterisations (they suit the rack and the hub); evaluate with `fmath` over `Trig` |
| `inv a = tan a - a` | `a³/3 + 2a⁵/15 + 17a⁷/315 + 62a⁹/2835 + …` for small `a` | `tan a - a` | **change**: series below a threshold chosen by a written rounding bound, `tan a - a` above (R6) |
| `L/rb - atan(L/rb)` | `u³/3 - u⁵/5 + u⁷/7 - …` with `u = L/rb` | direct | **change**, as for `inv` |
| Trochoid root fillet | the rack tip round's envelope (above) | exact | keep |
| Fillet-flank join, undercut | a root of `g(phi) = angle(F(phi)) - half(|F(phi)|)` | scan, bisect, `1e-9` check | **change**: Krawczyk on `g` over `Ivl` with `bend`'s enclosures; `NoJoin` only when proved absent |
| Base, pitch, tip, root radii; tooth thickness `s = m(pi/2 + 2x tan a)` | closed forms | closed forms (`involute.rs:686-781`) | keep; truths for TE1 |
| The flank as a curve | transcendental: no exact rational form exists | point chain, or a fitted B-spline | **change**: the exact `CurveFn<2>` is the piece; points and NURBS are views with bounds (R5) |

### 3.4 Truths and tests (READ, JUDGED)

- 130 `#[test]`s in `K/teeth/tests/` (MEASURED). Files: `basics` (1,757 lines), `fit` (2,717),
  `hostile` (2,698), `involute` (1,563) and others.
- **Truths available** (textbook gear geometry; JUDGED):
  - base radius `m z cos a / 2`;
  - tooth thickness at any radius from `inv`;
  - the undercut limit `z_min = 2(h - x)/sin²a` for a sharp rack of addendum coefficient `h`;
  - the flank's normal passes tangent to the base circle (the involute's defining property);
  - the trochoid is the rack tip's path;
  - the outline is invariant under rotation by `2pi/z`;
  - the hub and the shaft clear by the stated form clearance.
- **Pin-output tests to expect** (JUDGED, to be sorted in TE1 and TE6): point counts of
  `Piece::Curve`, B-spline knot counts from `fit`, and the work counters `FAILED_SOLVES` and
  `VISITED` (`fit.rs:1245-1257`, `bspline.rs:205-220`). These assert the representation, which
  R5 replaces.
- `hostile` asserts refusals of bad numbers. Its cases port as typed refusals, by cause.

### 3.5 Perf traps (READ, JUDGED)

- A tooth outline as point chains can reach 8e6 points (`MAX_OUTLINE_POINTS`). Exact pieces are
  about six per tooth flank side (flank, fillet, tip arc, root arc; JUDGED). Every downstream
  consumer (section, mesh gap, sweep) then works on pieces, not points.
- `fit.rs` samples at `tol/40` and refits greedily. FT3's `fit_within` certifies each span from
  the source's jets instead (READ: 05's FT3 row, "every span certified").
- The join costs 4,096 + 200 evaluations per tooth form. A Krawczyk solve on `g` is typically
  under 20 interval evaluations (JUDGED).
- `mesh::gap` on point chains is point-to-chord. On exact pieces it is a certified curve distance
  (Bézier-hull or Krawczyk), whose cost is set by the aim rather than by the chain length.

### 3.6 What is already here (READ)

- `scx_nurbs::fit::fit_within` on any `CurveFn<D>` (FT3, built 11-28): `eval<T: Trig>`,
  `domain`, `breaks`. A teeth piece implements `CurveFn<2>` and gets a certified NURBS at any aim
  for free. FT1's `deviation` and FT2's interpolation are built too.
- `scx_num::Trig` over `f64`, `Ivl` and the jets. This replaces `bound.rs` (421 lines) and the
  hand-written `bend`/`held`/`off` enclosures: the jet of the generic evaluator over `Ivl` is the
  enclosure.
- `scx_algo` Krawczyk, for the join. `scx_planar::Segment` (lines, arcs, circles) for the
  straight-sided teeth and the arcs of involute teeth.

### 3.7 Proposed shape (JUDGED)

```rust
// scx-teeth (depends on scx-planar, scx-nurbs, scx-algo, scx-num)
pub struct InvoluteRack { pub module: Length, pub teeth: u32, pub pressure_angle: Angle,
    pub addendum: f64, pub dedendum: f64, pub shift: f64, pub tip_round: f64, pub thinning: Length }
impl InvoluteRack { pub fn standard(module: Length, teeth: u32) -> Self; } // the named defaults

pub enum Piece { Segment(Segment), Flank(Flank), Fillet(Fillet), HubFlank(HubFlank) }
impl CurveFn<2> for Flank { /* exact, fmath, generic over Trig */ }   // and Fillet, HubFlank

pub struct Outline { pub tooth: Vec<Piece>, pub teeth: u32 }          // repeated by exact rotation
pub fn external(r: &InvoluteRack, budget: &mut Budget, stop: &Stop) -> Result<Outline, TeethError>;
pub fn hub(r: &InvoluteRack, fit: &HubFit, budget: &mut Budget, stop: &Stop)
    -> Result<Outline, TeethError>;

/// Views, each with its bound.
pub fn points(o: &Outline, aim: Length, budget: &mut Budget, stop: &Stop) -> Result<Chain, TeethError>;
pub fn nurbs(o: &Outline, aim: &FitAim, budget: &mut Budget, stop: &Stop)
    -> Result<Vec<Fitted<2>>, TeethError>;

pub enum TeethError { Refused(TeethRefusal), Exhausted, Cancelled, Defect(&'static str) }
pub enum TeethRefusal { OutOfRange { what: Quantity, value: f64, low: f64, high: f64 },
    NoJoin, FilletsCross, PiecesDoNotJoin }
```

- **Moved out** (Q5): `round_face.rs`, `seat.rs` and `shaft_spline.rs` (planning, defaults,
  body measures) go to `scx-features`. `bspline.rs` and `fit.rs` are not ported: `scx-nurbs`
  replaces them. `bound.rs` is not ported: `Trig` over `Ivl` replaces it.
- **What remains to port** is about 6,900 non-test lines: involute, outline, straight,
  master_spline, mesh, pair, section and teeth.rs (MEASURED from §0's table, JUDGED to shrink
  further once pieces are exact).

## 4. `scx-dxf`

### 4.1 What the pin does (READ)

- **The pin has no DXF parser.** `O/dxf.rs` and `O/dxf/` (339 lines) wrap
  `K/prism/arc_conversion.rs` (1,305). Its module doc: "Bounded conversion of borrowed planar paths
  to lines, circles, arcs in degrees, ellipses, splines and polylines with bulged edges, certified
  against a caller's scalar encoding … Moved from SolidCraft's DXF writer and reader without
  changing arithmetic."
  - `admit_path` (:182), `path_shapes` (:216), `recognized_path` (:256), `exact_piece` (:327),
    `bulge_arc` (:1152), `bulged_edge_points` (:1211), `arc_fields_finite` (:1250);
    `MAX_PATH_ITEMS` 200,000 (:152).
  - `arc_degrees_certified` (:441) and `gamma_lower` (:870) carry a rounding certificate for arcs
    written in degrees. `encoded_scalar` (:598) checks that a value survives the file's decimal
    encoding.
  - 01 assigns arc conversion to `scx-planar` (01, `prism` row).
- **The reader and writer are application code**, hand-written with no DXF crate.
  - Reader `AI/dxf.rs` (4,172) and `AI/dxf/{source_import, text_entity, text_value}`:
    - ASCII only; binary is refused (:32-33), and DWG is detected and refused (:35-37).
    - Entities: LINE, CIRCLE, ARC, LWPOLYLINE, POLYLINE/VERTEX, POINT, ELLIPSE, SPLINE, TEXT and
      MTEXT. INSERT is expanded, nesting included (`MAX_BLOCK_DEPTH` 16, :1436;
      `MAX_WORK = 4·MAX_ENTITIES`, :1442). Paper space is skipped.
    - The OCS: a non-default extrusion is "admitted as neutral … but projection refused"
      (test :2430).
    - Units: `$INSUNITS` read by `units_scale` (:69).
  - Writer `AI/dxf_out.rs` (3,625) and `AI/dxf_out/*`: R12-style lines, circles, arcs and points,
    with free-form curves as polylines. The flat pattern adds ELLIPSE and SPLINE. Profiles are
    documented in the pin's `docs/formats/dxf-profiles.md`.
  - `AI/sketch2d.rs`: `MAX_DRAWING_BYTES` 64 MiB (:61), `MAX_ENTITIES` 1e6 (:59), `bulge_arc`.
- **Callers.** `A/services.rs` re-exports `dxf`. The sheet-metal flat pattern export has 4 kernel
  cases (`cov-export-dxf-*.json`).

### 4.2 Idiom hazards (READ)

| Where | What | Class |
|---|---|---|
| `AI/dxf.rs:69-78` | `units_scale`: codes 1, 2, 5, 6 mapped; **0, 4, unknown and every other code (3 miles, 7 km, 8 µin, 9 mil, 10 yd, 13 µm, 14 dm, …) become 1.0 = mm** | failing default (silent unit change) |
| `AI/dxf.rs:72` | the parse failure of the units value dropped by `.ok()` into the default | swallow |
| `AI/dxf.rs:187, :197` | absent paper-space flag taken as 0; absent layer as `"0"` | DXF's own defaults (JUDGED: correct per the format, keep as named defaults) |
| `AI/dxf.rs:826` | group defaults `(230, 1.0)` etc. | format defaults (keep, named) |
| `AI/lib.rs:341` | `IoError::Invalid(String)`; 123 `Invalid(` sites in `AI/dxf.rs` (MEASURED) | String errors |
| `K/prism/arc_conversion.rs:22-27` | `PathRefusal { piece, reason: String }` | String error |
| `K/prism/arc_conversion.rs:184` | arc tolerance must be at least `1e-9` mm | fixed floor (JUDGED: should be the resolution) |
| `K/prism/arc_conversion.rs:1152` | `bulge_arc -> Option<Seg2>` | `Option` for a refusal |
| `AI/dxf.rs:32-37` | binary DXF refused | valid input refused (04: never refused) |
| `AI/dxf.rs` test :2430 | a non-default extrusion (OCS) refused for projection | valid input refused for `(0,0,-1)`, which is an exact mirror (JUDGED) |
| reader | each group pair held as `(i32, String)` | allocation per group (perf, §4.4) |

### 4.3 Truths and tests (READ, JUDGED)

- `K/prism/tests.rs:2666-3010`: about ten conversion tests (degree phase errors, quadrants and
  wraparound, encoding round trip, a translated conic keeping its rational form, a bulge's
  cardinal extremum). These are truths: properties and closed forms.
- `AI/dxf.rs` has 113 tests, `AI/dxf_out.rs` 70, and `crates/io/tests/dxf_paths.rs` 25
  (MEASURED). Most assert parse outcomes on hand-written snippets. They are mixed truth (a
  LWPOLYLINE bulge of 1 is a half circle) and pin-output (refusal messages, layout of the written
  file).
- The 4 sheet-metal DXF kernel cases compare written files: pin-output.
- **Truths for a DXF crate** (JUDGED): `read(write(p)) = p` on exact pieces whose scalars the
  encoding carries; a bulge `b` is a sweep of `4·atan(b)`; an INSERT of scale `s` and rotation `r`
  maps lengths by `s`; units convert by the spec's table; OCS `(0,0,-1)` mirrors x.

### 4.4 Perf traps (READ, JUDGED)

- A `(i32, String)` per group pair allocates once per line of a 64 MiB file. Zero-copy `&str`
  tokens over the input buffer avoid it (JUDGED).
- INSERT expansion grows with the product of the nesting (16 levels). The pin caps total work at
  `4·MAX_ENTITIES`. Here that work goes on the Budget, and a block is expanded lazily as a
  transform plus a reference where the caller allows (JUDGED).

### 4.5 What is already here (READ)

- `scx_planar::Segment` (line, arc, circle), `Curve2` (line and conic arcs as rational quadratic
  Béziers) and `Region::new` (validated, oriented loops).
- `scx_nurbs::NurbsCurve<2>` with checked constructors, and FT2 interpolation (for SPLINE fit
  points).
- `scx-p21`, a format reader with typed errors and a nightly fuzz rule (01:1288): the pattern to
  copy.

### 4.6 Proposed shape (JUDGED)

```rust
// scx-dxf (depends on scx-planar, scx-nurbs, scx-num)
pub fn read(bytes: &[u8], budget: &mut Budget, stop: &Stop) -> Result<Drawing, DxfError>;
pub struct Drawing { pub units: Units, pub entities: Vec<Entity>, pub blocks: Blocks,
                     pub skipped: Vec<Skipped> }       // TEXT, HATCH, … returned, not dropped
pub enum Units { Unitless, Known { code: u16, metres_per_unit: f64 } } // no silent mm
pub enum Geometry { Segment(Segment), Ellipse(EllipseArc2), Spline(NurbsCurve<2>),
                    Path(Vec<Segment>) }               // bulged polylines as exact arcs
pub struct DxfError { pub line: u64, pub cause: DxfCause }
pub enum DxfCause { Malformed(Malformed), Unsupported(Unsupported), Exhausted, Cancelled }

pub fn write(paths: &[Path2], style: &WriteStyle, budget: &mut Budget, stop: &Stop)
    -> Result<Vec<u8>, WriteError>;                    // certified encoding, from scx-planar
```

- **Reading.** ASCII and binary are both read (the binary format is documented and small; Q7).
  DWG is `Unsupported(Dwg)`.
- **The OCS.** Extrusion `(0,0,±1)` is exact. Any other extrusion is
  `Unsupported(OutOfPlane { normal })` naming the entity (Q8).
- **Units.** Returned as read. The caller decides how to place them (Q10).
- **Arc conversion and the encoding certificate** live in `scx-planar` (01), ported from
  `K/prism/arc_conversion.rs` with typed refusals. `scx-dxf` calls them.
- **Never panics** on any input. It is fuzzed nightly from the testkit generators (01:1288).

### 4.7 Corpus candidates (JUDGED; nothing downloaded; each licence to be confirmed from the source before any file is taken)

| Source | Licence as recalled | Use |
|---|---|---|
| Generated recipes in `scx-testkit` | ours | **primary**: every entity kind, units, OCS, nesting, bulges, hostile inputs, by generator, so fuzz and corpus share one source |
| ezdxf (Python library) test and example files | MIT (to confirm) | files the library writes and reads in its tests; only files whose provenance is the project itself |
| `dxf` Rust crate test files | MIT (to confirm) | small conformance snippets |
| Files written by FreeCAD or LibreCAD | the software is copyleft; files *we* write with it are ours (JUDGED; 04's rule covers code, not output) | interop round trips, generated locally; no code read |
| AutoCAD DXF Reference (Autodesk) | proprietary document, freely published | cited as the specification only; no files |
| NIST or other public-domain drawing sets | public domain where stated (to confirm per file) | real drawings, if any are DXF |

Everything without a permissive licence that we can confirm (NC, ND, SA or terms-of-service
bound) is out (04, 11-27). No candidate above is taken until its licence is read and recorded
next to the files.

## 5. Task table

Model: Opus where a correctness argument is the work, Sonnet where the work is porting, mapping or
plumbing. "Edges" names each new Cargo dependency; each must be legal under layers.txt.

| Id | Crate | Work | Needs | Edges | Model |
|---|---|---|---|---|---|
| SK1 | sketch | Create the crate (layers.txt after `scx-planar`). `Grad<const N>` implementing `Ring` and `Trig` with `fmath` values and exact derivative rules (no `1e-150`/`1e-300` cut-offs; a typed `Degenerate` where the limit does not exist). The residual library (§2.1's functions) written once over `T: Trig` for `f64`, `Ivl` and `Grad`; `point_on_curve` refuses malformed operands by type; `plane_angle_residual` has one shape | — | sketch → num, planar | Opus |
| SK2 | sketch | Arc arithmetic: move `scx-num/src/math.rs:1089-1290` into `scx-sketch` as `Result<_, ArcRefusal>`, decided by exact predicates; total `atan2` half-sweeps in place of the `asin` clamp; ill-conditioned arcs returned with their conditioning recorded; `t_math` difftest kept and its band differences recorded `better` | — | (SK1's) | Sonnet |
| SK3 | sketch | The 2-D solve (if Q1 says yes): LM over SK1's residuals with exact `Grad` Jacobians, dense and sparse paths by fill, components by union-find in a deterministic order, Budget and Stop, typed `SolveError`; penalty weights (`SLIDE_WEIGHT`, `MIRROR_AXIS_WEIGHT`) replaced by exact elimination where a constraint is linear | SK1, Q1 | sketch → algo | Opus |
| SK4 | sketch | Rank and redundancy: the Jacobian's numerical rank with its gap reported, redundant and conflicting rows named (`AS/redundancy.rs`'s job) | SK3 | — | Sonnet |
| TE1 | teeth | Create the crate (layers.txt after `scx-planar`). `Flank`, `Fillet` and `HubFlank` as exact `CurveFn<2>` over `T: Trig` (`fmath`); cancellation-free `inv` and `u - atan u` by series below a threshold set by a written bound; radii and thickness closed forms; `TeethRefusal` with a `Quantity` enum. `bound.rs` and the hand-written `bend`/`held`/`off` replaced by `Ivl` evaluation | — (FT3 built) | teeth → num, nurbs, planar | Opus |
| TE2 | teeth | The fillet-flank join and the undercut by Krawczyk on `g(phi)` over `Ivl` (replacing the scan at `involute.rs:558`); `NoJoin` only when proved; the fillet separation proof (`involute.rs:396`) ported over the generic evaluator | TE1 | teeth → algo | Opus |
| TE3 | teeth | `Outline` of exact `Piece`s, repeated by exact rotation; external and hub (broached) forms; all fixed loops (`0..200`, `0..80`, `ARC_ROUNDS`) on the Budget; port the `basics`, `involute` and `hostile` tests that assert truths, by cause | TE1, TE2 | — | Opus |
| TE4 | teeth | Straight-sided splines and serrations (`straight.rs`) on `scx_planar::Segment`, exact; `acos` through `fmath` | TE3 (the `Outline` type) | — | Sonnet |
| TE5 | teeth | Master splines, `Pair` and `mesh::gap` on exact pieces (a certified curve distance, not point to chord) | TE3, TE4 | — | Sonnet |
| TE6 | teeth | Views: `section` to `scx-planar` segments; `points` by certified chords (`outline::sampled` kept as a view); `nurbs` by FT3 `fit_within` with each span's bound. `fit.rs` and `bspline.rs` not ported; their pin-output tests listed as removed, with what each proved | TE3 | — | Sonnet |
| TE7 | docs | Amend 01: `round_face`, `seat` and `shaft_spline` planning to `scx-features`; `scx-teeth`'s row to "spline (and later gear) tooth outlines" and its line count to ~6,900; the `InvoluteRack::standard` defaults named there | — | — | Sonnet |
| DX1 | dxf | Create the crate (layers.txt after `scx-planar`). Zero-copy tokenizer for ASCII and binary DXF; sections, tables, blocks, entities; `DxfError { line, cause }`; size and work on the Budget; a fuzz target from testkit generators (01:1288) | — | dxf → num, planar, nurbs | Sonnet |
| DX2 | dxf | Entities to geometry: LINE, CIRCLE, ARC, LWPOLYLINE and POLYLINE bulges as exact arcs, ELLIPSE, SPLINE (control points as given; fit points by FT2 interpolation, flagged), INSERT with exact transforms and lazy expansion, OCS `(0,0,±1)`, full `$INSUNITS` table returned as `Units`, other entities in `skipped` | DX1 | — | Sonnet |
| DX3 | planar | Arc conversion and the scalar-encoding certificate in `scx-planar`, ported from `K/prism/arc_conversion.rs`, `bounds.rs` and `transform.rs`: typed `PathRefusal` causes, the resolution in place of the `1e-9` mm floor, `bulge_arc` as a `Result`; port the ten conversion tests | — | — | Opus |
| DX4 | dxf | Writer: paths to R12 and R2000 entities through DX3's certified encoding; free-form curves as SPLINE (or polylines within an aim when the profile asks); round-trip property tests | DX1, DX3 | — | Sonnet |
| DX5 | testkit | The DXF corpus: generators for every entity kind, units code, OCS, nesting depth, bulge and hostile case; `read ∘ write` identity; external files only after a recorded licence check (§4.7, Q11) | — (generators); Q11 (files) | — | Sonnet |

### 5.1 Graph

```
SK1 ──> SK3 ──> SK4          (SK3 also waits on Q1)
SK2
TE1 ──> TE2 ──> TE3 ──> TE4 ──> TE5
                  └───> TE6  (FT3 built)
TE7
DX1 ──> DX2
DX1 ─┬> DX4
DX3 ─┘
DX5 (generators now; files after Q11)
```

- **Can start now:** SK1, SK2, TE1, TE7, DX1, DX3, and DX5's generators. That is 7 of 16 rows.
- **Waits:** SK3 on SK1 and Q1; SK4 on SK3; TE2 on TE1; TE3 on TE1 and TE2; TE4 and TE6 on TE3;
  TE5 on TE3 and TE4; DX2 on DX1; DX4 on DX1 and DX3; DX5's external files on Q11.
- **Critical path:** TE1 → TE2 → TE3 → TE6 (the teeth views feed `scx-features`' gear and spline
  bodies).
- **Nothing here waits on an unbuilt step-5 row:** FT1, FT2 and FT3 are built (05, READ).

## 6. Truth tests per task

| Task | Truths | Pin tests to port |
|---|---|---|
| SK1 | `Grad` derivatives against the exact symbolic derivative at random points, and at offsets of 1e6 (the #10608 case) to rounding; residuals zero on constructed solutions; one residual body gives the same value for `f64`, `Grad.v` and inside the `Ivl` | `K/eval/tests.rs:2063, :2094` |
| SK2 | the circle through three points passes through each, checked exactly in rationals; a tangent arc's centre on the normal; sweeps of `pi/2`, `pi`, `3pi/2`; collinear points refused only when `orient2d == 0` | `O/sketch_arc.rs`'s 6 tests, tightened from `1e-9` to rounding bounds |
| SK3 | a triangle with three distances solves to the closed-form triangle; a rigid-motion invariance (moving every start point moves the solution identically); the same system solved twice gives the same bits; inconsistent distances report `Inconsistent` with the rows | none from the pin (application tests, sorted as truth or output) |
| SK4 | a square with one redundant distance reports that row; a free point reports two degrees of freedom | none |
| TE1 | base radius `m z cos a / 2`; tooth thickness at the pitch circle `m(pi/2 + 2x tan a)`; the flank normal tangent to the base circle at every sample; `inv` against a 50-digit reference at `a` from 1e-8 to 1.2 within a written ulp bound | `K/teeth/tests/involute.rs` truths |
| TE2 | the undercut appears exactly below `z_min = 2(h - x)/sin²a` (sharp rack, addendum coefficient `h`); the join lies on both curves inside its Krawczyk box | `involute` join tests |
| TE3 | `2pi/z` rotational symmetry exact; closed outline; hub minus shaft clearance equals the stated form clearance on the flanks | `basics`, `hostile` by cause |
| TE4 | straight flanks parallel to the stated offset; serration angle exact | `straight` tests asserting geometry |
| TE5 | the gap of a pair with stated clearance `c` is `c` within the aim; the master tooth fits one way only | `pair`, `mesh`, `master_spline` truths |
| TE6 | every `points` chord within the aim of the exact piece; every `nurbs` span's bound holds against the exact piece at dense parameters | `fit` tests that assert a bound (the rest listed as removed) |
| DX1 | random byte streams never panic; valid files from generators parse to their recipe | none (new) |
| DX2 | bulge `b` gives sweep `4 atan b`; INSERT scale and rotation compose exactly; units convert by the spec's table; OCS `(0,0,-1)` mirrors x | `crates/io/tests/dxf_paths.rs` truths |
| DX3 | the arc-degree certificate holds on quadrant edges and wraparound; an encoded scalar round-trips | `K/prism/tests.rs:2666-3010` |
| DX4 | `read(write(p)) = p` on exact pieces the encoding carries | the writer tests asserting geometry |
| DX5 | (the corpus is the truth source for DX1-DX4) | — |

## 7. Open questions

**Q1. Does the 2-D constraint solver come into `scx-sketch`?** The pin holds only residuals and
arc arithmetic. The solver (51,908 lines with the model) is application code.

- Recommend: yes for the numeric core (LM, exact Jacobians, components, rank: SK3 and SK4,
  roughly `solver.rs`, `linalg.rs`, `sparse.rs` and `redundancy.rs`). The model, dimensions and
  inference stay in the application. A library that exposes all CAD mechanisms (04) includes
  solving.
- Against: it widens the kernel past the pin, and the application's solver carries UI policy
  (slide and mirror weights, "small steps preferred").
- Mitigation: port only what is policy-free. Weights become exact elimination or caller-supplied
  priorities.

**Q2. The width of the gradient dual.**

- Recommend: `Grad<const N>` with per-constraint seeding (as `AS/wire_dual.rs`). The Jacobian is
  assembled sparse.
- Against: a const width wastes lanes for small constraints.
- Mitigation: `N` is chosen per residual family at compile time.

**Q3. `weight`'s dropped derivative.**

- Recommend: freeze the weight at each step's start and document it as Gauss-Newton scaling.
- Against: the full derivative converges faster near the solution.
- Mitigation: measure both on SK3's truths before choosing; the frozen form is the default.

**Q4. Gears.** The pin has splines only.

- Recommend: `scx-teeth`'s rack generator makes spur gears with a few more lines (same flank and
  fillet), so add external and internal spur gears after TE3 as a later row. Helical gears are a
  sweep in `scx-features`.
- Against: scope beyond the pin with no difftest oracle.
- Mitigation: the truths are textbook closed forms.

**Q5. `round_face`, `seat` and `shaft_spline` planning go to `scx-features`.**

- Recommend: yes. They read bodies, and `scx-teeth` depends only on `scx-planar` (01).
- Against: splits one pin module across two crates.
- Mitigation: TE7 records the split in 01.

**Q6. Where the standard spline defaults live.**

- Recommend: `InvoluteRack::standard(module, teeth)` in `scx-teeth` names them once (30°, 0.5,
  0.85, 0.4). `scx-features`' planner calls it.
- Against: a standard can change between editions.
- Mitigation: the constructor cites its standard edition in its doc.

**Q7. Binary DXF.**

- Recommend: read it. It is valid input (04: never refused) and the format is documented.
- Against: little real use.
- Mitigation: one tokenizer back end; the entities are shared.

**Q8. OCS extrusions other than `(0,0,±1)`.**

- Recommend: `Unsupported(OutOfPlane { normal })`. The crate's contract is 2-D paths.
- Against: a 3-D caller loses those entities.
- Mitigation: the raw entity is returned in `skipped` with its normal, and a later 3-D reader can
  take it.

**Q9. TEXT, MTEXT, HATCH, DIMENSION.**

- Recommend: not geometry here. They are returned as raw entities in `skipped`, never silently
  dropped. The application keeps text handling.
- Against: the application's `text_entity` code goes unported.
- Mitigation: it is application policy (fonts and layout).

**Q10. Unknown or zero `$INSUNITS`.**

- Recommend: `Units::Unitless`, returned. The caller chooses, and the application keeps its mm
  convention explicitly.
- Against: every caller must decide.
- Mitigation: a documented `Units::or_millimetres()` helper.

**Q11. External corpus files.**

- Recommend: generated recipes first (DX5). External files only after each licence is read and
  recorded (§4.7).
- Against: real-world quirks (odd group orders, vendor extensions) come from real files.
- Mitigation: the fuzz target covers malformed input. Interop files we write ourselves with other
  software are ours.

## 8. Against this plan

- **Exact pieces cost every consumer a curve kind.** Section, sweep and export must handle `Flank`
  and `Fillet` rather than points. Answer: they consume `CurveFn<2>` through FT3 or through
  chords, both views already built. The kernel's consumers in step 8 (`scx-features`) take a
  procedural 2-D curve once.
- **Changing `inv` changes bits.** The difftest will show differences near the base circle.
  Answer: R6. The closed-form series decides, and the change is recorded `better`.
- **Taking the solver (Q1) is the largest item and the least pinned.** If Q1 says no, `scx-sketch`
  is SK1 and SK2 only, and that is a complete crate.
- **`scx-dxf` has no pin oracle for parsing.** The difftest judges only DX3 (arc conversion).
  Answer: DX5's generators and the round-trip property are the truth, as for `scx-p21`.
- **Dropping `fit.rs` loses the pin's tuned knot placement for teeth.** Answer: FT3's certified
  fit replaces it. TE6 measures span counts against the pin's on the same outlines before ready
  (the perf rule).

## 9. Proposed 04 rows (for review)

| date | status | decision | why/against | ref |
|---|---|---|---|---|
| 11-29 | Proposed 11-29, for review | **Tooth flanks and fillets are exact.** `scx-teeth` holds involute flanks, hub flanks and trochoid fillets as exact `CurveFn<2>` pieces evaluated with `fmath` over `Trig`; `inv a` and `u - atan u` are evaluated without cancellation; point chains and B-splines are views carrying their bounds | The pin's curves are exact but stored as samples or fits; the involute has no rational form. Against: every consumer handles a procedural curve (§8) | 79 §3 |
| 11-29 | Proposed 11-29, for review | **`scx-teeth` is outlines only.** `round_face`, `seat` and spline planning go to `scx-features`; `fit.rs`, `bspline.rs` and `bound.rs` are replaced by `scx-nurbs` and `scx-num`, not ported | They read bodies, or duplicate built crates. Against: one pin module splits in two | 79 §3.7, TE7 |
| 11-29 | Proposed 11-29, for review | **Sketch residuals are written once over `Trig`.** `f64` for values, `Grad<N>` for exact Jacobians, `Ivl` for certificates; no derivative cut-offs, no NaN residuals, no central differences | #10608: numeric differences lose digits far from the origin. Against: dual arithmetic costs more per evaluation | 79 §2 |
| 11-29 | Proposed 11-29, for review | **Sketch arc arithmetic returns typed refusals decided exactly.** The `_2d` arc helpers move from `scx-num` to `scx-sketch`; coincidence and collinearity by exact predicates; ill-conditioned arcs returned with the accuracy recorded | Fixed `1e-9`/`1e-12`/`1e-6` epsilons decide unit-bearing quantities. Against: refusal bands differ from the pin's | 79 §2.6, SK2 |
| 11-29 | Proposed 11-29, for review | **The DXF reader refuses nothing valid and invents no units.** ASCII and binary read; DWG `Unsupported`; units returned as read (`Unitless` when absent); OCS `(0,0,±1)` exact, others `Unsupported` with the normal; unhandled entities returned, not dropped; typed errors with the line; never panics | The application maps unknown units to mm and refuses binary and mirrored entities. Against: callers must choose units | 79 §4 |
| 11-29 | Proposed 11-29, for review | **Arc conversion and the encoding certificate live in `scx-planar`** with typed causes and the resolution in place of the `1e-9` mm floor | 01 already assigns arc conversion there; DXF and others call it | 79 §4.1, DX3 |
| 11-29 | Proposed 11-29, for review | **The DXF corpus is generated recipes plus permissively licensed files** whose licence is read and recorded beside them; specifications are cited, not copied | 04's licence bar (11-27). Against: fewer real-world quirks | 79 §4.7, DX5 |

## 10. What this note did not do

- It did not build or run the pin or any scx code, and measured no work counts.
- It did not read copyleft code. The DXF corpus candidates were not visited or downloaded, and
  their licences are recalled, not confirmed.
- It did not sort the 130 teeth tests one by one into truth and pin-output. TE1, TE3 and TE6 will.
- It did not read the application's sketch solver beyond its constants, its module docs and its
  use of the duals.

## 11. DX1 as built (11-29)

`scx-dxf`, new crate on `scx-planar` in `layers.txt` (it depends only on `scx-num` so far; DX2 adds `scx-planar` and `scx-nurbs`). The tokenizer and the section structure; no entities.

Public API (all non-exhaustive where a variant may be added):
- `Tokens::new(&[u8]) -> Result<Tokens, DxfError>`, `Tokens::next_group(&mut Budget, &Stop) -> Result<Option<Group<'a>>, DxfError>`, `format()` (`Format::{Ascii, Binary { wide }}`) and `line()`.
- `Group { code: i32, value: Value<'a> }`; `Value::{Text(&'a [u8]), Int(i64), Real(f64)}`. Text is the raw bytes of the line (or of the binary string), never decoded: the file's code page (`$DWGCODEPAGE`) is a later reader step, and bytes that are not UTF-8 are not an error.
- `value_kind(code) -> Option<ValueKind>` (`Text, Real, Int16, Int32, Int64, Flag`): the reference's "group code value types" table.
- `Reader::new`, `Reader::next_item(&mut Budget, &Stop) -> Result<Option<Item<'a>>, DxfError>`, `Item::{Section(name), Group(g), EndSection}`: `SECTION`, its group 2 name, the groups, `ENDSEC` and `EOF`; comments (999) between sections are skipped.
- `DxfError { line: u64, cause: DxfCause }` with `kind()`; `DxfCause::{Malformed(Malformed), Unsupported(Unsupported), Exhausted, Cancelled}`; `Malformed::{BadCode, BadInteger, BadReal, MissingValue, Truncated, UnterminatedText, UnknownGroup { code }, SectionWithoutName, NestedSection, EndWithoutSection, UnclosedSection, GroupOutsideSection { code }}`; `Unsupported::Dwg`.

Behaviour.
- **ASCII.** Two lines per group, `\n` or `\r\n` (a lone `\r` is not a line end), a UTF-8 byte order mark skipped, spaces and tabs around a code or a number ignored, a final line without a line end read, trailing blank lines and a Ctrl-Z ignored. Numbers are read as files write them (`+5`, `-.5`, `5.`, `1E-3`); `nan`, `inf`, an overflowing integer and text are `BadReal` or `BadInteger`. A group code with no type in the reference is read as text in ASCII (its line is a line whatever it holds), and `UnknownGroup` in binary, where the type fixes the length.
- **Binary.** After the 22-byte sentinel, a code (2 bytes from R13, or 1 byte with 255 escaping a 2-byte code before it) and a value by its type: zero-terminated text, a little-endian double (finite only), 16, 32 or 64-bit integer, a one-byte flag. The width is not announced: the first two bytes read as one 2-byte code that the reference defines make the file wide, otherwise narrow. A file starts `0 SECTION` or a comment (999), so real files are never in doubt; a narrow file whose first group is code 2 with an empty text reads wide (documented, tested around).
- **`line`** is the code's line in ASCII (1-based) and the group's place (1-based) in binary.
- **Limits are the Budget, not refusals.** A group costs 1 unit and 1 more per 64 bytes it spans, so a 2 MB value costs 31,000 and a file's work is a function of its bytes. Nothing refuses by size, count or nesting; `Stop` is looked at every 1,024 groups. Elevation (38), thickness (39) and a bulge of any size (42, including `|b| > 1`) are ordinary reals here: nothing in the tokenizer judges a value.
- **Deterministic and total:** the same bytes give the same groups or the same error, and no input panics.

Decisions.
1. **Raw text, typed numbers** (review point 2). For: code pages are the reader's business, and the tokenizer stays allocation-free and total. Against: every consumer decodes; `Value::Text` offers no `as_str`. A later accessor can add one without changing the type.
2. **A reader layer in DX1** (`Reader`, `Item`), beyond bare tokens: the row asks for sections, and section errors (`NestedSection`, `UnclosedSection`, `GroupOutsideSection`) are typed and placed. Tables, blocks and entities are DX2's, over `Item`. Against: the pair of types may change with DX2; both are small.
3. **Unknown ASCII codes are text, unknown binary codes an error.** For: ASCII lines are self-delimiting, so a file with a code the reference lacks (a vendor's) still reads; binary has no way to find the value's end. Against: a typo reads as text, to be judged by the reader that wants the group.
4. **No `Iterator`**: `next_group` takes the budget and stop, so it is a method, not `Iterator::next`.
5. **The test generators live in the test file**, not in `scx-testkit` (01:1288's "same generators"): the recipe is a list of groups written as ASCII and as both binary widths. A move into testkit is for DX2's entity recipes, when `scx-testkit` may depend on `scx-dxf`.
6. **No-panic coverage is `proptest`**, as the review asked, not a `cargo-fuzz` crate (none exists in the repo): 512 cases each of arbitrary bytes, DXF-alphabet text, binary behind the sentinel, and mutated valid files, plus a deterministic xorshift version of the same over 4,000 files, plus hand-made malformed cases. `proptest` is added to `layers.txt` `[external]` (dev-dependencies only; the list was empty): **this loosens a rule and is for the coordinator to accept or revert** (reverting means deleting the `proptest!` block and the dev-dependency; the xorshift test and the hand-made cases stay).

Tests (`scx-dxf/tests/tokens.rs`, 15, one an `#[ignore]` measurement):
- A drawing in the reference's layout (`$ACADVER`, `$INSUNITS`, a LINE, an LWPOLYLINE-ish mix of every value type, xdata, a comment) reads back as written from ASCII (LF and CRLF) and from binary in both widths, and the three give the same section items.
- The type table at 32 codes (10 real, 70 16-bit, 90 32-bit, 160 64-bit, 290 flag, 1071 32-bit, ...) and 6 codes with no type.
- Real-world quirks: a BOM, CRLF and LF mixed, padded codes and values, no final line end, a Ctrl-Z; numbers as files write them.
- Every cause with its line: bad code (and 7 odd code lines), bad real (`abc`, `nan`), bad integer (`1.5`, overflow), a missing value, section structure (5), a DWG, binary truncation by group, unterminated text, an unknown group, a non-finite double, a binary sentinel cut short.
- The budget: each of 4 limits below the work ends the read `Exhausted`, a set stop `Cancelled`; a 2 MB non-UTF-8 value is read whole and costs more than its bytes / 64.
- Any recipe of groups round-trips in ASCII and both binary widths (proptest); arbitrary, DXF-alphabet, binary-tail and mutated inputs never panic, read the same twice, and spend at most the budget plus the bytes / 64 (proptest, and the xorshift version).

Measured (release, server build machine, a generated 10 MB file of LINE entities, groups read through `Reader` and the reals summed): ASCII 10,000,056 bytes, 850,169 items, 15.2 ms, 659 MB/s; binary 10,000,051 bytes, 1,147,205 items, 7.3 ms, 1,372 MB/s (best of 5). The pin's reader allocates a `(i32, String)` per group; this one allocates nothing.

Open questions:
- Whether `scx-testkit` should hold the group generators now (it would have to depend on `scx-dxf`).
- A `Value::as_str` or a code-page decoder, in the reader that learns `$DWGCODEPAGE`.
- Whether the width guess should look further than the first group before settling.
- Whether `proptest` belongs in `[external]` (decision 6).
