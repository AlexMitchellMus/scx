# 94. Display tessellation plans (`TessPlan`) in scx-tess: design

Status: design, 12-06, for adversarial review before any build. Row WG-J (tier S, Brett 12-06: "structure it
into our crates plan where it belongs (with an adversarial review) and do it pre-switch"). Rulings: rulings.md
"12-06 Brett: WG-J TESS PLAN PRE-SWITCH". The interim of wrapping a mesh as `surface: None` faces is rejected.
Pin: 303f928276.

## 1. What the pin has

solidcore-tess's display path (SolidCraft #802, moved into solidcore by RFC 0003 item 1.1, #14003) returns a
`TessPlan` rather than a mesh:

```text
TessPlan  { surfaces: Vec<EvalSurface>, faces: Vec<FacePlan>, edges: Vec<Vec<Vec3>>, edge_faces: Vec<Vec<u32>> }
FacePlan  { face: u32, surface: Option<u32>, uv: Vec<[f64;2]>, fixed: Vec<Vec3>, normals: Vec<Vec3>,
            flip: bool, triangles: Vec<[u32;3]>, poles: Vec<PoleNode> }
EvalSurface = Plane { origin, du, dv }
            | Nurbs { degree:[usize;2], knots:[Vec<f64>;2], count:[usize;2], ctrl: Vec<[f64;4]>, closed:[bool;2] }
            | Revolved { profile: EvalCurve, origin, axis, transform: [[f64;4];3], swap: bool }
PoleNode  { node: u32, rule: PoleRule::Limit { along, reach } | PoleRule::Averaged }
```

- Each face is triangulated in the evaluator's (u, v). The first `fixed.len()` nodes are shared edge nodes
  with fixed 3D points, so neighbouring faces get bit-identical seams.
- `surface: None` faces carry positions and normals.
- At a first-order pole whose normal turns (a cone apex, a sphere pole), `split_turning` gives each incident
  triangle its own copy of the pole node. Each copy has the same fixed point, at the triangle's own foot
  (u, v), so the evaluator gives that triangle its limit normal.
- At a higher-order pole, a `PoleNode` names the node. `Limit` means one copy per triangle with the exact
  limit normal. `Averaged` is used where the kernel refuses the limit, and is named in
  `PlanStats::averaged_poles`.
- `eval_surface` (kernel `eval/surface_plan.rs`) maps record surfaces as follows. Cylinder and cone become
  `Revolved` of a degree-1 generator, with `Params::Height` (uv to (-v, u)). Sphere and torus become `Revolved`
  of a rational arc, with `Params::Meridian(Arc)` (a tan-half-angle map of the meridian angle to the arc's
  parameter). Splines become `Nurbs`, `PlacedRevolution` becomes `Revolved`, and planes become `Plane`. The
  planner meshes in the evaluator's parameters.
- `TessPlan::evaluate` is the CPU fallback. It evaluates every node on its form, takes the fixed points as
  given, applies the pole rules and refuses a face at its first node the kernel cannot evaluate.
  `TessPlan::transformed` moves the forms for a placed copy.

Consumers (SolidCraft, which keeps them):

- `ui-egui` `drawn_plan`. It uploads plans to `viewport-gpu`, whose `tess.wgsl` (f32) evaluates points and
  normals of `Plane`, `Nurbs` and `Revolved`.
- `validate_plan` rejects any plan with a `surface: None` face or with `PoleNode`s. That body is then drawn
  from the CPU mesh.
- `display_lod` (#1320) replans a body at a chord halved per step, off the UI thread.
- Also `open_meshing` warm-up, `doc` `placed_mesh` / `eval` / `gpu_plan` (a clone), and the render library.

## 2. What scx has today

scx-tess (PT5, 12-02) has no uv stage in its result. `plan(body, spec, budget, stop) -> (Mesh, PlanStats)`
evaluates while it meshes:

- `Mesh.positions` is shared across faces: body vertices, then edge samples, then face interior points.
- `normals` are per triangle corner (`[Vec3; 3]`), so poles already carry per-triangle limit normals.
- The chord bound is proved per face (`chord_bound`).

The mesher already works in each face's own (u, v) (`curved.rs`, `grid.rs`). Every interior point is
`surface.point(uv)` exactly. `plan_run(.., uv: true, ..)` already returns `Written { face, at: [Point3;3],
uv: [Point2;3], pole: [bool;3] }` per triangle, which `isoparms` uses. So the uv stage exists inside one
mesher run. The run discards it unless asked for.

## 3. Where the plan stage lives: scx-tess

The plan is built **inside scx-tess**, in two new modules:

- `plan.rs`: `TessPlan`, `FacePlan`, `PoleNode`, `PoleRule`, and `display_plan`. Emission reads the
  mesher's per-corner records.
- `form.rs`: `PlanSurface`, `PlanCurve`, the map from scx `Surface` to a form, and a CPU evaluator of the
  forms.

Why here:

1. The plan must come from the mesher's own run, using its private per-corner data: corner uv, pole flags,
   the collapse axis and the face zone. A separate crate would need those internals made public, or a second
   mesher. Both are rejected (one implementation per behaviour).
2. scx-tess already depends on scx-surface, scx-nurbs and scx-nurbs-surface, which is everything the forms
   read. No new dependency edge is needed.

Rejected placements:

- **scx-surface** (`Surface::display_form`). The shader's limits are a display contract (degree 16, 2^18
  knots or points, f32), not a surface property. They would leak into the geometry crate.
- **A new `scx-tess-plan` crate.** It has the same need for mesher internals, and it adds a crate for about
  1k lines.
- **SolidCraft's adapter building plans from scx `Mesh` plus `Brep`.** Corner uv and pole data are gone by
  then, so the adapter would have to re-project every point (`Surface::invert`). That is a second, lossy path.

## 4. One path: plan and Mesh from the same run

```rust
pub fn display_plan(body: &Brep, spec: &TessSpec, budget: &mut Budget, stop: &Stop)
    -> Result<(TessPlan, PlanStats), TessError>;
```

- It calls `plan_run(.., capture = true, ..)`, exactly as `isoparms` does, then `plan::emit(body, &mesh,
  &written, spec)`.
- The `Mesh` inside the plan is `plan()`'s mesh **bit for bit**: the same run and the same bytes. A test
  asserts this on the tess corpus.
- `tessellate` and `plan` do not change. With `capture = false` they pay nothing.
- `Written` gains `index: [u32; 3]`, the corners' mesh indices. Today it carries only positions.
  - Emission keys nodes by mesh index plus uv bits, not by position. Two corners at one point (a seam) stay
    distinct by uv.
  - `isoparms` keeps its position key, so it is unchanged.
- The CPU fallback is not a second evaluation. `TessPlan` holds the mesh as `Arc<Mesh>`, and
  `TessPlan::evaluate(&self) -> &Mesh` returns it.
  - The pin's `evaluate` can refuse a face at evaluation time. scx refuses during meshing, so those faces are
    already in `PlanStats.unmeshed`, and `evaluate` has no refusal list.
  - Clients that read `(Mesh, Vec<RefusedFace>)` read `stats.unmeshed` instead.

Emission, per face, over its triangles (they are contiguous in `Mesh.triangles`, by face id):

1. Collect corners as nodes, keyed by `(index, uv bits)`. A node is **fixed** when its mesh index is a body
   vertex, appears in any `EdgePolyline.points`, or is a pole corner (`Written.pole`).
   - The rule is membership, not index order. Edge samples added by later mend or cut rounds may sit after
     face interiors in `positions`.
   - Fixed nodes go first (the pin's `fixed` prefix). The rest are interior nodes, and their uv alone defines
     them.
2. Map each node's face uv to the form's uv with the face's `UvMap` (§6), on the CPU in f64.
3. Split first-order pole corners per triangle (§8), and name higher-order ones as `PoleNode`s.
4. Write `triangles` in local indices. The winding is the Mesh's: counterclockwise from outside, orientation
   already applied.

## 5. Types

```rust
pub struct TessPlan {
    mesh: Arc<Mesh>,                 // plan()'s mesh: the CPU fallback, the edges, the chord bounds
    pub surfaces: Vec<PlanSurface>,  // one per planned face with a form (pin: one per face)
    pub faces: Vec<FacePlan>,        // by face id order, faces in mesh only
}
pub struct FacePlan {
    pub face: FaceId,
    pub surface: Option<u32>,        // None: every node fixed, normals given (see NoForm)
    pub uv: Vec<Point2>,             // every node, in the form's parameters
    pub fixed: Vec<Point3>,          // positions of the first fixed.len() nodes (copied from mesh.positions)
    pub normals: Vec<Vec3>,          // only for surface: None faces, one per node
    pub flip: bool,                  // the form's natural normal points into the solid
    pub triangles: Vec<[u32; 3]>,
    pub poles: Vec<PoleNode>,
    pub gap: Length,                 // 0 for an exact form; an approximant's certified gap (§6)
}
pub struct PoleNode { pub node: u32, pub rule: PoleRule }
pub enum PoleRule { Limit { along: ParamAxis, reach: f64 }, Averaged }
pub enum PlanSurface {
    Plane { origin: Point3, du: Vec3, dv: Vec3 },
    Nurbs { degree: [usize; 2], knots: [Vec<f64>; 2], count: [usize; 2], ctrl: Vec<[f64; 4]>, closed: [bool; 2] },
    Revolved { profile: PlanCurve, origin: Point3, axis: UnitVec3, transform: [[f64; 4]; 3], swap: bool },
}
pub struct PlanCurve { pub degree: usize, pub knots: Vec<f64>, pub ctrl: Vec<[f64; 4]> }
```

- The field meanings match the pin's exactly: homogeneous `[x·w, y·w, z·w, w]`, `ctrl[j·count[0] + i]`,
  a row-major 3×4 transform, and `swap` evaluating at (v, u). SolidCraft's packer can then read them one to
  one (§13).
- Methods:
  - `evaluate() -> &Mesh`;
  - `faces_with_triangles(slots)` (from the mesh);
  - `vertex_count()`;
  - `transformed(&Affine) -> Result<TessPlan, TessError>`, rigid only, refused otherwise as
    `Mesh::transformed` is;
  - `PlanSurface::point_normal(uv) -> Option<(Point3, Vec3)>` and `derivs(uv)`, the CPU twin of the shader
    for tests and clients.
- Display limits are the pin's constants, ported with a comment naming them: `MAX_PLAN_DEGREE = 16` (the
  shader's `W = 17` basis slots), `MAX_PLAN_KNOTS = 1 << 18`, `MAX_PLAN_POINTS = 1 << 18`.
  scx-nurbs allows degree 31, so the plan's own limit is needed.
- `PlanStats` gains `unformed: Vec<NoForm>`, a face with `surface: None` and its typed cause, and
  `approximated: Vec<(FaceId, Length)>`.
- `NoForm` causes: `Degree`, `TooLarge`, `NoClosedForm { kind }`, `Unproven`, `OverChord`.

The form evaluator reuses scx-nurbs' span and basis (`KnotVector::span`, `basis`). It does not port the pin's
`span_of`, `basis_funs` or `basis_ders`. For `Revolved`, it evaluates the profile as a `NurbsCurve` and then
rotates by Rodrigues' formula. About 150 lines.

## 6. Surface kinds to forms

A form is exact (gap 0) or a recorded approximant. Nothing loses exactness silently.

| scx surface | Form | uv map | Exact? |
|---|---|---|---|
| `Plane` | `Plane { origin, du = x, dv = y }` | Same | yes |
| `Cylinder`, `Cone` (u angle, v height) | `Revolved`, degree-1 generator over the face's heights, `swap: true` | Same (the angle is the turn) | yes |
| `Sphere` (u angle, v latitude) | `Revolved` of the rational meridian arc, `swap: true` | v to the arc parameter (the pin's `Arc::param`) | yes, to rounding of the map |
| `Torus` (u, v angles) | `Revolved` of the rational tube circle (periodic) | as Sphere | yes, to rounding |
| `Nurbs`, degree 16 or less, within the knot and point limits | `Nurbs` (closed flags from the net, the pin's `uv::closed`) | Same | yes |
| `Procedural` `Blend` | `Nurbs` of `exact_net()` | Same | yes |
| `Procedural` `Revolution`, NURBS generator | `Revolved { profile = generator_nurbs }`, `swap: true` | Same | yes |
| `Procedural` `Revolution`, line or conic generator | `Revolved` of the rational conic | v to the arc parameter (an ellipse is an affine circle, so the same map applies) | yes, to rounding |
| `Procedural` `Extrusion`, NURBS generator | `Nurbs` of degree (p, 1): rows `G_i` and `G_i + along·(v1 - v0)` at the face's `v` extent | Same | yes (linear in v, also past the extent) |
| `Procedural` `Extrusion`, conic generator | `Nurbs` of the rational arc times degree 1 | u to the arc parameter | yes, to rounding |
| `Procedural` `Sweep`, `Offset`, `InVolume`, `DraftWall` | `Nurbs` of `net_over(face box)` when `proof()` is `Certified` and its bound is at most the face's chord; else `None` | Same (the net shares the definition's uv) | **approximant**, gap recorded |
| anything over the display limits | `None` | none | n/a |

- **Exact forms.** A form is exact when it is the surface's own formula, with only the uv map applied
  (rounding of a tan-half-angle). Builders confirm each row with a test: form at the mapped uv equals
  `Surface::point(uv)` within the evaluation's rounding, and the normals agree, at every node of the corpus
  faces of that kind.
- **Approximants.** Faces on `Sweep`, `Offset`, `InVolume` and `DraftWall` have no closed GPU form. The mesh
  keeps the exact definition, unchanged.
  - The plan draws such a face on its certified net only when the bound is finite and at most the face's own
    chord bound. That ties the bound to the spec, so no new constant is needed.
  - The face then records `gap`, and the plan's display bound for it is `chord + gap`. It is listed in
    `PlanStats.approximated`.
  - Otherwise the face is `surface: None` with all nodes fixed, its normals from the mesh corners, and
    `NoForm::Unproven` or `NoForm::OverChord`.
  - In the pin these surfaces are NURBS in the record, so its GPU draws them. Here, an unproven net costs the
    body the GPU path in SolidCraft (`validate_plan`). That is correct, and it is counted.
- **`surface: None` faces.** Every node is fixed. Nodes are keyed by index, uv and normal bits, so a node
  whose corners carry different normals stays split.

## 7. Seam identity

- Shared edge nodes and body vertices are fixed nodes. Their `fixed` value is the same `f64`, copied from
  `mesh.positions[index]` into both faces, so the f32 casts on upload are equal. The shader takes `p`
  unchanged for a fixed node (flag bit 1).
- Seams are bit-identical because scx's mesh already shares one index per edge sample across faces: it is
  welded by construction (research 72 §6.2).
- On a closed face's seam (one edge used twice), the two corners at one mesh index differ in uv. They become
  two fixed nodes with the same point, as in the pin.
- Pole points are always fixed (§4 step 1). Otherwise a split pole's copies, evaluated at different foot uv
  in f32, would crack inside one face.

## 8. Poles

- **First order** covers an analytic apex or sphere pole, and a net pole whose `pole_normal` order is 1. Each
  incident triangle gets its own fixed copy of the pole node at its foot: the collapsed parameter moved to
  the mean of the triangle's non-pole corners. This is the pin's `split_turning` and `foot`. scx's `off_pole`
  and `net_limit` already compute the same foot.
  - The shader then steps inside from that uv (`revolved_end` / `collapsed_boundary`).
  - No `PoleNode` is made, so the face stays GPU-drawable, as in the pin.
- **Order 2 or 3 on a net** gets `PoleNode { Limit { along, reach } }`, with one copy per triangle at its
  foot. `along` is the collapse axis and `reach` is the face's zone (both already known to `pole_normal`).
- **Refused** (order above 3, or the enclosure cannot decide) gets `PoleNode { Averaged }`, one node. It is
  already named in `PlanStats.averaged_poles`.
- To classify, `curved::AtPole::Limit` carries `PoleNormal.order`, which is already returned by
  `NurbsSurface::pole_normal`.
- The mesh's corner normals do not change. As in the pin, SolidCraft rejects faces with `PoleNode`s on the
  GPU and draws that body from the mesh, which already holds the exact per-triangle normals.

## 9. Orientation

- The shader's normal is the form's `S_u × S_v`. It is reversed for a mirroring transform (its own `mirror`
  bit) and again by `flip`.
- `flip` is set at emission from two things: the face's sense (`face::flipped`, the face's use of its
  surface), and the form's construction sense. The construction sense comes from the swap flag and the
  generator direction.
- A test asserts that the form's oriented normal agrees with `mesh.normals` at every regular node of the
  corpus.

## 10. Placed copies

- `TessPlan::transformed(&Affine)` moves the mesh (`Mesh::transformed`), the fixed points and the forms. For
  the forms it moves the plane origin and axes, each homogeneous control point's xyz, and composes the
  `Revolved` transform.
- It is rigid only (the pin's contract), and refused otherwise.
- SolidCraft mostly draws repeated parts as instances now (`repeated_copy`). This exists for parity with the
  pin's `transformed` and its test.

## 11. LOD refinement

- `display_lod` asks for a plan at a chord halved per step (`MeshTolerance` with a finer chord), so it is
  the same `display_plan` call. Nothing extra is needed in scx.
- The approximant rule (§6) is re-decided per call. At a finer chord, a net whose bound exceeds the new
  chord drops to `surface: None` instead of drawing past its bound.
- Cost per step is one mesher run plus emission (§12). This is the same as the pin's replan.

## 12. Cost against today's Mesh path

What emission adds, measured on the corpus by the builder (op-only `instructions:u`, `display_plan` vs
`plan`):

- `Written` capture, which already exists for isoparms;
- a hash map keyed by `(index, uv)` per face, at O(triangles);
- per-node uv maps (one `tan` per node, on sphere, torus and conic-generator faces only);
- forms: a copy of each net, O(control points) per face. Faces on one surface each get a copy (pin parity).
  Sharing by `Arc` identity is a later saving, recorded as such.

Memory:

- the plan adds about 16 B per node (uv) plus 24 B per fixed node, plus the forms;
- the mesh is shared (`Arc`), not copied.

The pin keeps a plan and, once drawn on the CPU, its mesh, so the totals are comparable.

Bars:

- `plan` and `tessellate` stay at main's cost, within noise, because capture is off.
- `display_plan` overhead is declared in the slice report and in `// perf:` comments if it is noticeable.
- The pin's op (plan only; its `evaluate` is separate) is compared with scx's `display_plan`. A built case
  stays at or under 1.5x the pin, or is declared.

Expectation: emission is a few percent of meshing, because the mesher's proved chord refinement dominates.

## 13. SolidCraft's adapter at the boundary

SolidCraft keeps `tess.wgsl` and `viewport-gpu`'s packer.

- At the swap, `kernel::services::tess` converts `scx_tess::TessPlan` into SolidCraft's existing local
  `TessPlan` / `EvalSurface` shape, field for field:
  - `PlanSurface` to `EvalSurface`;
  - `Point3` to `Vec3`;
  - `FaceId` to the face index in body order, through the swap's face numbering;
  - `PoleRule::Limit { along: ParamAxis }` to `along: usize`.
- `edges` and `edge_faces` come from `plan.evaluate().edges` (`EdgePolyline` indices resolved to points) and
  from the body's edge-to-face uses.
- `evaluate()` callers take the mesh directly, with no re-evaluation. `PlanStats.unmeshed` replaces the
  `evaluate` refusal list.
- `validate_plan` stays as it is: bodies with a `surface: None` face or with `PoleNode`s go to the CPU mesh,
  as today. The adapter counts `stats.unformed` so SolidCraft can see how many bodies lose the GPU path.
- Later, SolidCraft's packer can read `scx_tess::PlanSurface` directly and drop the copy. That is optional and
  SolidCraft's call.
- `ShapeLimit` (DC-567) is not part of the plan. It is the mesh path's shaping stop reasons. scx's `Unshaped`
  gains `limits: Vec<ShapeLimit>` for the variants scx's `shape.rs` can stop on. A variant scx cannot reach is
  left out, with a line saying why. This is a small slice of this row (§16, slice 0).

## 14. Pin tests to port

| Pin test | Plan |
|---|---|
| tess `plan.rs::a_transformed_plan_evaluates_to_the_moved_points` | port: transformed plan's forms at nodes = moved mesh |
| tess `plan.rs::evaluate_uses_fixed_points_and_drops_bad_indices` | port the fixed part (fixed nodes equal mesh positions bit for bit); bad indices are not portable (emission never makes them): an index-validity assertion instead |
| tess `plan.rs::parallel_evaluate_matches_serial_bit_for_bit` | not portable as such (no second evaluation); a determinism test instead (two plans of one body are equal) |
| tess `lib.rs::a_plans_surfaces_are_built_and_read_through_this_crate` | port: the types are public through `scx_tess` |
| tess `mesher/surface.rs::primitives_evaluate_like_the_record` | port: every kind's form at mapped uv = `Surface::point` and normal |
| tess `mesher/surface.rs::transformed_and_mirrored_bodies_evaluate_like_the_record` | port: mirrored body `flip` and oriented normal |
| tess `tests/pole.rs` (6): `a_pole_of_order_two_or_three_has_the_exact_limit_normal_per_triangle`, `a_pole_of_order_four_is_meshed_with_its_triangles_mean_normal_and_named`, `the_cone_apex_of_third_order_is_meshed_on_its_560_triangles`, `a_pole_across_a_closed_spline_s_end_has_the_limit_normal_between_its_corners`, `a_cone_apex_has_the_limit_normal_of_each_of_its_triangles`, `tight_corner_display_mesh_near_apex_has_no_slivers_or_flipped_normals` | port the plan side (PoleNode rules, split copies at feet, `Averaged` named); the mesh side is mapped in 81 already |
| kernel `eval/plan.rs`: `plane_point_and_normal`, `revolved_line_is_a_cylinder`, `swapped_parameters_reverse_the_normal`, `mirror_transform_keeps_the_normal_outward`, `rational_quarter_circle_profile_is_exact`, `bilinear_nurbs_patch_and_derivatives`, `hostile_surfaces_do_not_panic` | port to `form.rs` (the form evaluator) |
| kernel `eval/plan/uv.rs`: `a_spline_closed_on_itself_is_periodic_over_its_knot_interval`, `a_revolution_of_a_closed_profile_is_periodic_along_it`, `unwraps_across_the_period` | port: the forms' `closed` flags and wrap |
| kernel `eval/plan.rs`: `span_of_and_nurbs_derivs_match_on_dense_knot_vectors`, `nurbs_derivs_extreme_homogeneous_controls_stay_finite` | already covered by scx-nurbs (builder names the tests) |
| tess `mesher/tests.rs`: `a_curved_face_crossing_itself_is_filled_on_its_surface`, `dense_trimmed_periodic_bspline_face_plans_at_display_tolerance` | port their plan-field assertions; mesh assertions already mapped in 81 |
| SolidCraft `kernel/display_plan_tests.rs` (29), `viewport-gpu/src/tests.rs` (11) | not ours: SolidCraft's adapter tests, rerun on the swap |

New tests:

- plan mesh = `plan()` mesh bit for bit (corpus);
- every node's form point is within rounding (exact) or within `gap` (approximant) of `mesh.positions` for
  interior nodes;
- seam nodes are bit-equal across faces;
- `capture = false` leaves `plan` unchanged;
- LOD: chord halved gives a finer plan, and the approximant drops to `None` past its bound.

Thin spots go to `coord/test-gaps.md`.

## 15. Pin functions mapped (ledger keys), to update when built

- **solidcore-tess `plan.rs`.** Keys: `FacePlan::pole`, `FacePlan::has_nodes`, `TessPlan::nodes`,
  `TessPlan::evaluate`, `TessPlan::evaluate_face`, `TessPlan::evaluate_with_parallel`,
  `TessPlan::parallel_eval`, `TessPlan::faces_with_triangles`, `TessPlan::vertex_count`,
  `TessPlan::transformed`.
  - They map to `scx_tess::plan::*`.
  - `evaluate*` and `nodes` become "replaced by the plan's shared mesh".
- **solidcore-tess `pole.rs`.** Keys: `foot`, `limit_normal`, `pole_dir`, `plan_poles`, `averaged_normal`,
  `apply`, `turning`, `split_turning`, plus the types `PoleNode` and `PoleRule` (DC-492, DC-493).
  - `split_turning`, `plan_poles` and the types map to `scx_tess::plan` emission.
  - The normals stay `curved::pole_normal` / `average_poles`.
- **solidcore-tess `mesher/surface.rs`.** Keys: `v3`, `Params::to_eval`, `Arc::param`, `eval_surface`,
  `arc`, `<EvalCurve as Reversed>::reversed`, `evaluator_form`. Currently not-needed; they map to
  `scx_tess::form`.
- **solidcore-tess `mesher/poles.rs`.** Keys: `Face::into_eval` (to `form::of`) and `kernel_form`.
- **solidcore-kernel `eval/surface_plan.rs`.** Keys: `v3`, `Params::to_eval`, `Arc::param`, `eval_surface`,
  `arc`, `reversed`, `evaluator_form`. Currently "replaced by `Surface::point`"; they map to `scx_tess::form`.
- **solidcore-kernel `eval/plan.rs`.** Keys: `EvalCurve::{eval, sides, eval_on}`,
  `EvalSurface::{nurbs, eval, regular, regular_normal, interval, oriented, wrap, derivs, second}`,
  `onto_knots`, `affine`, `linear`, `rational`, `nurbs_derivs`, `span_of`, `basis_funs`, `basis_ders`,
  `basis_ders_into`, `basis_second`, `nurbs_second`.
  - The current "replaced by `scx_tess::edge::sample_edge`" is wrong for these.
  - Re-map: the form evaluator `scx_tess::form::PlanSurface::{point_normal, derivs}` and `PlanCurve`.
  - span and basis: "replaced by scx-nurbs `KnotVector::span` and basis".
  - `second` and `nurbs_second`: "replaced by `curved::pole_normal`" (scx's pole normals come from the
    mesher).
- **solidcore-kernel `eval/plan/uv.rs`.** Keys: `closed`, `closed_curve`, `domain`, `wrap_into`,
  `Domain::clamp`, `unwrap`, `collapsed`. They map to the form's closed flags and wrap. Projection (`project`,
  `newton`, `starts_*`) stays replaced, because the plan needs no projection.
- **solidcore-tess `eval.rs` and the `lib.rs` re-exports** (`EvalSurface`, `EvalCurve`, `nurbs_derivs`,
  `SurfaceJet`). They have no ledger rows. Re-exports of `scx_tess::{PlanSurface, PlanCurve}` and scx-nurbs
  basis.
- **solidcore-tess `stats.rs`.** `ShapeLimit` and `Unshaped::limits` (DC-567) map to
  `scx_tess::stats::ShapeLimit`.

## 16. Build slices (after review)

0. **`ShapeLimit` on `Unshaped`.** Small. Tests from the pin's shaping stats.
1. **`form.rs`.** `PlanSurface`, `PlanCurve`, the map from every scx kind in §6 with its `UvMap`, the CPU
   form evaluator, `transformed`, and the display limits. Tests: §14 kernel rows and the form-vs-surface
   test on every kind.
2. **`plan.rs`.** `Written.index`, `display_plan`, emission, fixed nodes, `flip`, pole split and `PoleNode`s,
   `PlanStats.unformed` and `approximated`. Tests: §14 tess rows plus the new tests, with corpus checks and
   costs.
3. **SolidCraft adapter notes** for the swap team (docs only), and the ledger updates.

Each slice: the costs, `sampled: none` expected (the approximant bound is certified, not sampled),
`retries: none`, and `pin-shape:` lines. The pin-shape candidates are the per-face surface copies and the
f32 shader's three forms, kept for SolidCraft's shader.

## 17. Open questions for the adversarial review

1. **Approximant bar.** Should faces drawn on a net be meshed to `chord - gap`, so that the stated display
   bound holds exactly, rather than recording `chord + gap`? The first changes the mesh only for
   `display_plan`, which breaks "plan mesh = `plan()` mesh". The second, proposed here, records the excess.
2. **Mesh inside the plan.** `Arc<Mesh>` doubles the memory against a GPU-only consumer that never reads the
   mesh. The alternative, re-evaluating `Surface::point` at the face uv, needs both uv sets stored, and it is
   a second evaluation that has to stay bit-identical.
3. **One form per face, or per surface.** Pin parity is per face. Sharing saves upload on patterns of faces
   cut from one surface.
4. **Unproven nets.** They make a whole body CPU-drawn in SolidCraft. Is that acceptable at the swap, or is a
   certified refit for display (a later row) wanted first?
5. **f32 uv on large heights or long extrusions.** This is parity with the pin, which uses the same f32. It is
   noted, not fixed here.
