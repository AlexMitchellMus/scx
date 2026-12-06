# 94. Display tessellation plans (`TessPlan`) in scx-tess: design

Status: design, revised 12-06 after the adversarial review (coord review of 94, findings B1-B2, M1-M4, m1-m9)
and the coordinator's ruling on it ("WG-J TESS PLAN: REVIEW RULING"). Row WG-J (tier S, Brett 12-06: "structure it
into our crates plan where it belongs (with an adversarial review) and do it pre-switch"). Rulings: rulings.md
"12-06 Brett: WG-J TESS PLAN PRE-SWITCH". The interim of wrapping a mesh as `surface: None` faces is rejected.
Pin: 303f928276.

What the revision changed: every face is drawn as `Nurbs` (or `Plane`) from `Surface::to_nurbs` over the face's box,
in the face's own uv, so there are no uv maps and no `Revolved` forms (B1, §6). Corner uv and pole flags are a
per-triangle array kept beside `mesh.normals` and changed at the same sites, never reconciled afterwards (B2, §4).
Approximant nets are drawn on a proved bound against the spec's chord, or as a named sampled site (M2, §6). The plan
keeps each node's mesh index and offers `node_mesh()` (M3, §5). Pole sides are not padded, and a CPU twin of the
shader's normal logic is tested against the mesh's pole normals (M4, §8). SolidCraft's packer reads
`scx_tess::TessPlan` directly (M1, §13).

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

`Written` does not describe the final mesh, though (review B2): a failed face's rollback (`face.rs` `back`), the
lenient refill, the removal of flat planar faces and `replace` (which re-meshes a face in place and renumbers every
later face's interior points) all leave stale records. isoparms copes by matching final triangles to records by
corner positions and skipping a miss; for the plan a skip would be a hole in the GPU draw. So the plan does not
read `Written` (§4).

## 3. Where the plan stage lives: scx-tess

The plan is built **inside scx-tess**, in two new modules:

- `plan.rs`: `TessPlan`, `FacePlan`, `PoleNode`, `PoleRule`, and `display_plan`. Emission reads the
  mesher's per-triangle corner array (§4).
- `form.rs`: `PlanSurface`, the map from scx `Surface` to a form (`to_nurbs` over the face box, §6), and the CPU
  evaluator of the forms with the shader's pole logic (§8).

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

- It runs the mesher once with corner capture on, then `plan::emit(body, mesh, corners, spec)`.
- The `Mesh` inside the plan is `plan()`'s mesh **bit for bit**: the same run and the same bytes. A test
  asserts this on the tess corpus.
- `tessellate` and `plan` do not change. With capture off they pay nothing (the array is `None`).

**Corner capture (review B2, ruled).** Each triangle's corner uv and pole flags live in a per-triangle array
`TriCorners { uv: [Point2; 3], pole: [bool; 3] }` beside `mesh.normals`, inside the run:

- It is crate-private run state (`Points::corners: Option<Vec<TriCorners>>`), not a `Mesh` field: `Mesh` keeps
  its public fields, and other crates build `Mesh` literals.
- It is index-aligned with `mesh.triangles` at all times. It is pushed, truncated, `split_off` and re-extended at
  exactly the sites that touch `mesh.normals`, and in the same order:
  - the curved emission (`curved.rs`, where `mesh.normals.push`), with the corners written in the mesh's own
    corner order (after the `flip` swap of corners b and c);
  - the planar emission (`face.rs`, `mesh.normals.push([n; 3])`);
  - `back` (a failed face's rollback, also before the lenient refill);
  - `replace` (its `split_off`, `truncate` and `extend`), which re-meshes a face in place; the flat planar faces'
    removal goes through `replace` too;
  - the run's reset of the mesh between cut rounds (`rounds`, where `written` is cleared today).
- A debug assertion after each face, and a hard check in `emit`, hold `corners.len() == mesh.triangles.len()`.
  A missing corner is a hard failure of the plan (`TessError::Defect(TessDefect::Triangulation)`), never a
  skipped triangle.
- `replace`'s renumbering of later faces' points changes indices, not uv, so the array needs no renumbering: the
  uv is per corner, and the index is read from the final `mesh.triangles`.
- isoparms keeps `Written` and its position matching in this row (unchanged output). Moving it to the array, so
  `Written` goes, is filed as a follow-up.

**The CPU fallback is not a second evaluation.** `TessPlan` holds the mesh as `Arc<Mesh>`:

- `TessPlan::mesh(&self) -> &Mesh` gives it whole (shared positions, per-corner normals).
- `TessPlan::node_mesh(&self) -> NodeMesh` gives the pin-shaped CPU mesh in plan node order (review M3): per face,
  vertices in node order, positions read from `mesh.positions[index]` and normals from the corner normals. It is a
  copy, never an evaluation. Vertices are shared within a face, not across faces, so creases keep their normals
  (the pin's `evaluate`).
- The pin's `evaluate` can refuse a face at evaluation time. scx refuses during meshing, so those faces are
  already in `PlanStats.unmeshed`; `node_mesh` has no refusal list.

**Emission**, per face, over its triangles (contiguous in `Mesh.triangles`, by face id):

1. Collect corners as nodes, keyed by `(mesh index, uv bits)` from `mesh.triangles[t][c]` and
   `corners[t].uv[c]`, numbered in order of first appearance in triangle order (m5: no hash-map iteration
   order). A node is **fixed** when its mesh index is a body vertex, appears in any `EdgePolyline.points`, or is
   a pole corner.
   - The rule is membership, not index order. Edge samples added by later mend or cut rounds may sit after
     face interiors in `positions`.
   - Fixed nodes go first (the pin's `fixed` prefix). The rest are interior nodes, and their uv alone defines
     them.
   - Each node keeps its mesh index (`FacePlan::index`), so `node_mesh()` is a copy.
2. The node uv is the face's own uv, unchanged: the form is in the same uv (§6). No map.
3. Split first-order pole corners per triangle (§8), and name higher-order ones as `PoleNode`s.
4. Write `triangles` in local indices. The winding is the Mesh's: counterclockwise from outside, orientation
   already applied.

## 5. Types

```rust
pub struct TessPlan {
    mesh: Arc<Mesh>,                 // plan()'s mesh: the CPU fallback, the edges, the chord bounds
    pub surfaces: Vec<PlanSurface>,  // one per face with a form (pin parity: per face)
    pub faces: Vec<FacePlan>,        // by face id order, faces in mesh only
}
pub struct FacePlan {
    pub face: FaceId,                // FaceId::index() is the body's face index (M1: GpuMesh.vertex_face, picking)
    pub surface: Option<u32>,        // None: every node fixed, normals given (see NoForm)
    pub uv: Vec<Point2>,             // every node, in the face's own uv (= the form's)
    pub index: Vec<u32>,             // every node's mesh index (M3)
    pub fixed: Vec<Point3>,          // positions of the first fixed.len() nodes (copied from mesh.positions)
    pub normals: Vec<Vec3>,          // only for surface: None faces, one per node
    pub flip: bool,                  // the form's natural normal points into the solid
    pub triangles: Vec<[u32; 3]>,
    pub poles: Vec<PoleNode>,
    pub gap: Length,                 // 0 for an exact form; an approximant's bound (§6)
}
pub struct PoleNode { pub node: u32, pub rule: PoleRule }
pub enum PoleRule { Limit { along: ParamAxis, reach: f64 }, Averaged }
pub enum PlanSurface {
    Plane { origin: Point3, du: Vec3, dv: Vec3 },
    Nurbs { degree: [usize; 2], knots: [Vec<f64>; 2], count: [usize; 2], ctrl: Vec<[f64; 4]>, closed: [bool; 2] },
}
```

- The field meanings match the pin's exactly: homogeneous `[x·w, y·w, z·w, w]`, `ctrl[j·count[0] + i]`, so
  SolidCraft's packer reads them one to one (§13).
- There is no `Revolved` arm and no `PlanCurve` (B1): no scx surface is drawn as a revolution, because scx's uv is
  not radians. SolidCraft's packer keeps its own `Revolved` arm, unused (pin-shape line: the pin's three forms were
  for its radian record uv).
- Methods:
  - `mesh() -> &Mesh` and `node_mesh() -> NodeMesh` (§4);
  - `edges()` and `edge_faces()` (M1, m6): each edge's polyline points and its faces, indexed by **body edge
    index**, placed by `EdgePolyline.edge` (scx leaves refused edges out of `mesh.edges`, so never by position);
    an edge with no polyline is empty;
  - `faces_with_triangles(slots)` (from the mesh) and `vertex_count()` (nodes summed over faces, the pin's);
  - `transformed(&Affine) -> Result<TessPlan, TessError>`, rigid only, refused otherwise as
    `Mesh::transformed` is;
  - `PlanSurface::point_normal(uv) -> Option<(Point3, Vec3)>` and `derivs(uv)`, the CPU twin of the shader for
    tests and clients, including the shader's pole stepping (§8).
- Display limits are the pin's constants, ported with a comment naming them: `MAX_PLAN_DEGREE = 16` (the
  shader's `W = 17` basis slots), `MAX_PLAN_KNOTS = 1 << 18`, `MAX_PLAN_POINTS = 1 << 18`.
  scx-nurbs allows degree 31, so the plan's own limit is needed.
- `PlanStats` gains `unformed: Vec<(FaceId, NoForm)>` (a face with `surface: None` and its typed cause),
  `approximated: Vec<(FaceId, Length)>` (proved nets) and `sampled_forms: Vec<(FaceId, f64)>` (unproven nets
  drawn under the Owed tag, §6).
- `NoForm` causes: `Degree`, `TooLarge`, `NoNet { kind }`, `OverChord { bound }`, `PoleNormal` (M4's twin
  check failed and the face had no `PoleNode` route).

The form evaluator reuses scx-nurbs' span and basis (`KnotVector::span`, `basis`). It does not port the pin's
`span_of`, `basis_funs` or `basis_ders`. About 150 lines with the pole stepping.

## 6. Surface kinds to forms (review B1 and M2, ruled)

One rule, one exact path. scx's uv is the NURBS uv (research 63 D13): cylinder u is arc length over quarter arcs,
cone, sphere and torus are quarter-arc parameters over [0, 1], procedural revolutions turn by `TURN.cos_sin`.
`Surface::to_nurbs(over)` is documented as "the exact NURBS image over `over`, in the same uv (63 §4.8)" for every
kind, so the plan uses it and maps nothing:

| scx surface | Form | uv | Gap |
|---|---|---|---|
| `Plane` | `Plane { origin, du = X, dv = Y }` (`O + u X + v Y`) | same | 0 |
| `Nurbs`, within the display limits | `Nurbs` of the surface's **whole** net (m1: scx nets may run past their knots, which the shader extrapolates as scx does; `restrict` would refuse) | same | 0 |
| `Procedural::Blend` | `Nurbs` of `exact_net()` (whole net) | same | 0 |
| `Cylinder`, `Cone`, `Sphere`, `Torus`, procedural `Revolution` and `Extrusion` of any generator | `Nurbs` of `Surface::to_nurbs(&face_box)` | same | 0 (rounding of the control data, like the pin's arcs) |
| procedural `Sweep`, `Offset`, `InVolume`, `DraftWall` (`to_nurbs` refuses exactly these) | `Nurbs` of `net_over(face_box)`, see below | same (the net shares the definition's uv) | the net's bound |
| anything over the display limits | `None` (`NoForm::Degree` / `TooLarge`) | | |

- This deletes every uv map, every tan, the hand-built extrusion nets and conic arcs. It reuses the one existing
  implementation, and the GPU's `Nurbs` arm already handles poles (`collapsed_boundary`) and periodic faces.
- **The face box** (M4) is the exact min/max of the face's node uv, with no padding along a direction that has a
  pole, so a collapsed side's uv equals the net's end knot exactly. A periodic direction is not padded either:
  `Arcs::bezier` absorbs a few ulps there (`scx-curve/src/arcs.rs`).
- **Closed flags** (m1) come from scx's proved period (`NurbsSurface::period(axis)` / the surface's `UvDomain`
  period) on the face's own surface, true only when the face spans the whole period. The pin's `uv::closed` is not
  ported as a second detector.
- **Exactness test**: on every corpus face of each kind, the form at the node uv equals `Surface::point(uv)` within
  the evaluation's rounding, and the oriented normals agree.

**Approximants (M2, ruled).** Faces on `Sweep`, `Offset`, `InVolume` and `DraftWall` have no exact NURBS image. The
mesh keeps the exact definition, unchanged.

- `net_over(face_box)` with a **Certified** bound at most the spec's chord tolerance (never the face's own proved
  chord bound, which depends on how it happened to mesh): drawn, `gap` recorded, display bound `chord + gap`,
  listed in `PlanStats.approximated`. The bound is sound: fixed nodes are exact and interior nodes move at most
  `gap`.
- An **Unproven** bound (finite, at most the spec's chord): the pin draws these faces (they are NURBS in its
  record), so the plan draws them too, as a **sampled site** under an Owed tag (code from the coordinator), in the
  ledger, counted in `PlanStats.sampled_forms`.
- Otherwise `surface: None` with all nodes fixed, normals from the mesh corners, `NoForm::NoNet` or
  `NoForm::OverChord`.
- The f32 GPU error is outside every bound, for every form (pin parity).
- **`surface: None` faces.** Every node is fixed. Nodes are keyed by index, uv and normal bits, so a node whose
  corners carry different normals stays split.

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
  - The shader then steps inside from that uv (`collapsed_boundary` and its stepping loop).
  - No `PoleNode` is made, so the face stays GPU-drawable, as in the pin.
  - scx splits every first-order pole, where the pin splits only those whose normal turns (m2). It costs a few
    nodes and gives the same picture.
- **Order 2 or 3 on a net** gets `PoleNode { Limit { along, reach } }`, with one copy per triangle at its
  foot. `along` is the collapse axis and `reach` is the face's zone.
- **Refused** (order above 3, or the enclosure cannot decide) gets `PoleNode { Averaged }`, one node. It is
  already named in `PlanStats.averaged_poles`.
- **Plumbing (m2).** `curved::AtPole::Limit(Vec3)` carries no order today, and `net_limit` computes
  `collapse.along` but returns only the normal. Slice 2 widens both so emission reads the order and the axis
  from the mesher's own answer; nothing is asked of the surface again.
- The pin's own criterion is evaluator-based (split where the normal turns and the evaluator gives one; a
  `PoleNode` where it reports `Degenerate`). The order-based rule agrees with the pin's fixtures (`tests/pole.rs`);
  the twin check below covers the rest.
- **The CPU twin of the shader's normal logic (M4, ruled).** `form.rs` ports the shader's pole handling:
  `collapsed_boundary` (a node on a collapsed side only when its parameter equals the end knot exactly and the
  boundary is clamped) and the stepping loop that takes the normal a little inside. A test runs it on every
  corpus face drawn on the GPU: at each split pole copy, the twin's normal is within `SHADER_AGREEMENT` (1e-3,
  the shader's own agreement bound between two steps) of that triangle's mesh corner normal. Amended 12-06 (ruling
  "TESS PLAN POLE TWIN BOUND"): the pin's `TURN` (1e-6) compares two exact normals, but the shader steps
  `h = 1e-4 (1 + max(|u|, |v|))` inside, so even a sphere pole's drawn normal is about 1e-4 off the exact limit,
  and 1e-6 would send every pole face to the CPU. The stepping loop is the GPU's rule emulated as written, not a
  retry (no Owed tag). In emission the same check decides: a copy outside it makes the face's pole a
  `PoleNode` (the face goes to the CPU), never a wrong normal on screen. The face box is not padded along a pole
  direction (§6), so the exact-equality test holds by construction.
- The mesh's corner normals do not change. As in the pin, SolidCraft rejects faces with `PoleNode`s on the
  GPU and draws that body from the mesh, which already holds the exact per-triangle normals.

## 9. Orientation

- The shader's normal is the form's `S_u × S_v`. It is reversed for a mirroring transform (its own `mirror`
  bit) and again by `flip`.
- With same-uv forms (§6), `flip` is `face::flipped(face)` XOR (the surface's own normal opposes `S_u × S_v`)
  (m3). scx's analytic kinds carry a `Sense` (`cylinder.rs` and the others), and `to_nurbs` keeps the uv, so the
  second term is read from the surface (its `Sense`, or one regular node's `normal` against the form's cross
  product), never assumed.
- A test asserts that the form's oriented normal agrees with `mesh.normals` at every regular node of the
  corpus.

## 10. Placed copies

- `TessPlan::transformed(&Affine)` moves the mesh (`Mesh::transformed`), the fixed points and the forms: the
  plane origin and axes, and each homogeneous control point's xyz.
- It is rigid only (the pin's contract), and refused otherwise.
- SolidCraft mostly draws repeated parts as instances now (`repeated_copy`). This exists for parity with the
  pin's `transformed` and its test.

## 11. LOD refinement

- `display_lod` asks for a plan at a chord halved per step (`MeshTolerance` with a finer chord), so it is
  the same `display_plan` call. Nothing extra is needed in scx.
- The approximant rule (§6) is re-decided per call against the new spec chord. At a finer chord, a net whose
  bound exceeds it drops to `surface: None` instead of drawing past its bound.
- Cost per step is one mesher run plus emission (§12). This is the same as the pin's replan.

## 12. Cost against today's Mesh path

What emission adds, measured on the tess bench cases by the builder (op-only `instructions:u`, `display_plan` vs
`plan`, and against the pin's plan):

- corner capture: one `TriCorners` (52 B) pushed per triangle;
- per face, a sort or map keyed by `(index, uv bits)`, O(triangles);
- forms: `to_nurbs(face_box)` per analytic face (small nets), a copy of each NURBS net (O(control points)) per
  face. Faces on one surface each get a copy (pin parity); sharing by `Arc` is a later saving.
- the M4 twin check: one shader-twin evaluation per split pole copy.

Memory (m4), declared from measurements per body, not estimated: the plan's per-node uv (16 B), index (4 B),
fixed points (24 B per fixed node, boundary nodes duplicated in every face), per-face `triangles` (12 B per
triangle, a second copy of the topology) and forms, plus the `Arc<Mesh>` (shared positions and about 72 B of
corner normals per triangle). For a body drawn only on the GPU the mesh is a real addition (the pin fills its
CPU mesh lazily); the measured plan-to-mesh ratio is reported.

Bars:

- `plan` and `tessellate` stay at main's cost, within noise, because capture is off.
- `display_plan` overhead is declared in the slice report and in `// perf:` comments if it is noticeable.
- The pin's op (plan only) is compared with scx's `display_plan`. A built case stays at or under 1.5x the pin, or
  is declared.
- Node counts per body against the pin's (m7): SolidCraft's `prepare_many` refuses scenes over `MAX_BATCH = 1 << 20`
  vertices, so a denser proved-chord mesh pushes more bodies to the CPU; the counts are reported.

## 13. SolidCraft's adapter at the boundary (M1, ruled)

SolidCraft keeps `tess.wgsl` and `viewport-gpu`'s packer. At the swap the packer **reads `scx_tess::TessPlan`
directly** (adapter note): a field-name change in `pack()`, much smaller than vendoring the pin's `TessPlan`,
`EvalSurface` and its CPU evaluator.

- `FacePlan.face.index()` is the body face index (`GpuMesh.vertex_face`, picking).
- `GpuTess::evaluate` reads `plan.edges()` and `plan.edge_faces()` (§5), by body edge index.
- `Point3`/`Vec3`/`Point2` convert at the boundary; `PoleRule::Limit { along: ParamAxis }` reads as the axis index.
- Which SolidCraft caller gets what: the GPU upload and `display_lod` read the plan; `Body::mesh_of`,
  `export_mesh` and the CPU fallback read `node_mesh()` (the pin's evaluate shape, per-face vertices in node order);
  edges and highlights (#1064) read the plan's own mesh (`mesh()`), so a highlight lies on the drawn triangles.
- `validate_plan` stays as it is: bodies with a `surface: None` face or with `PoleNode`s go to the CPU mesh,
  as today. The adapter counts `stats.unformed` so SolidCraft can see how many bodies lose the GPU path.
- `EvalSurface`'s non-display uses (`eval_geometry`, `surface_replace`, forms, subdivision, `bspline`) are not this
  row: they have their own swap row (PF1531; scx `Surface` plus `to_nurbs` serves them).
- Creases inside a face (grid creases) get one GPU normal per node where the mesh has one per side (m8): parity
  with the pin, recorded as a known GPU difference.
- `ShapeLimit` (DC-567) is not part of the plan. It is the mesh path's shaping stop reasons, run as its own row
  (m9). scx's `Unshaped` gains `limits: Vec<ShapeLimit>` for the variants scx's `shape.rs` can stop on. A variant
  scx cannot reach is left out, with a line saying why.

**As built (WGJ-2/3, 12-06), for the adapter:**

- `PlanSurface::Nurbs` holds the net (`Arc<NurbsSurface<3>>`) and `closed`; the packer reads `degree()`,
  `knots()` (whole vectors, `count + degree + 1`), `count()` and `homogeneous()` (`[x w, y w, z w, w]`, `u`
  fastest) where it read the pin's fields. A test checks those arrays against an f64 port of the shader's
  `nurbs`. `PlanSurface::Plane { origin, du, dv }` is the pin's.
- `FacePlan` adds `index` (each node's mesh index) and `gap`; `surface: None` faces carry `normals` and every
  node fixed, as the pin's.
- `PoleRule` adds `Middle` (no limit points: the mesh's normal at the triangle's middle). The adapter treats it as
  `Averaged`: the body goes to the CPU. `Limit { along }` is a `ParamAxis` (`U` reads 0, `V` 1).
- A split first-order pole copy is drawn on the GPU only where the shader's twin agrees with the mesh within
  `SHADER_AGREEMENT` (1e-3); otherwise it is a `PoleNode` and `validate_plan` sends the body to the CPU, as
  today.
- `TessPlan::transformed` takes a reflection as `Mesh::transformed` does (triangles turned round, `flip`
  toggled); the pin refused it, and SolidCraft's caller checks before calling, so nothing changes there.
- `node_mesh()` returns `NodeMesh { positions, normals, triangles, face_of }` in scx types: the adapter converts
  to the app's `Mesh` (positions and normals per vertex, `tri_face` from `face_of.index()`), and its edges from
  `edges()`/`edge_faces()`.
- `PlanStats.unformed`, `approximated`, `sampled_forms`: the adapter counts `unformed` (bodies losing the GPU
  path) and may log `sampled_forms` (drawn under `Owed::DisplayNet`).

## 14. Pin tests to port

| Pin test | Plan |
|---|---|
| tess `plan.rs::a_transformed_plan_evaluates_to_the_moved_points` | port: transformed plan's forms at nodes = moved mesh |
| tess `plan.rs::evaluate_uses_fixed_points_and_drops_bad_indices` | port the fixed part (fixed nodes equal mesh positions bit for bit); bad indices are not portable (emission never makes them): an index-validity assertion instead |
| tess `plan.rs::parallel_evaluate_matches_serial_bit_for_bit` | not portable as such (no second evaluation); a determinism test instead (two plans of one body are equal) |
| tess `lib.rs::a_plans_surfaces_are_built_and_read_through_this_crate` | port: the types are public through `scx_tess` |
| tess `mesher/surface.rs::primitives_evaluate_like_the_record` | port: every kind's form at the node uv = `Surface::point` and normal |
| tess `mesher/surface.rs::transformed_and_mirrored_bodies_evaluate_like_the_record` | port: mirrored body `flip` and oriented normal |
| tess `tests/pole.rs` (6): `a_pole_of_order_two_or_three_has_the_exact_limit_normal_per_triangle`, `a_pole_of_order_four_is_meshed_with_its_triangles_mean_normal_and_named`, `the_cone_apex_of_third_order_is_meshed_on_its_560_triangles`, `a_pole_across_a_closed_spline_s_end_has_the_limit_normal_between_its_corners`, `a_cone_apex_has_the_limit_normal_of_each_of_its_triangles`, `tight_corner_display_mesh_near_apex_has_no_slivers_or_flipped_normals` | port the plan side (PoleNode rules, split copies at feet, `Averaged` named, the twin check); the mesh side is mapped in 81 already |
| kernel `eval/plan.rs`: `plane_point_and_normal`, `bilinear_nurbs_patch_and_derivatives`, `hostile_surfaces_do_not_panic`, `rational_quarter_circle_profile_is_exact` | port to `form.rs` (the quarter circle as a rational NURBS form) |
| kernel `eval/plan.rs`: `revolved_line_is_a_cylinder`, `swapped_parameters_reverse_the_normal`, `mirror_transform_keeps_the_normal_outward` | `Revolved` is not built (B1): not portable as such; their intent (a cylinder face's form is the cylinder, a mirrored copy's normal stays outward) is covered by the form-vs-surface test on cylinders and by the mirrored-body test |
| kernel `eval/plan/uv.rs`: `a_spline_closed_on_itself_is_periodic_over_its_knot_interval`, `a_revolution_of_a_closed_profile_is_periodic_along_it`, `unwraps_across_the_period` | port: the forms' `closed` flags from scx's period (m1) |
| kernel `eval/plan.rs`: `span_of_and_nurbs_derivs_match_on_dense_knot_vectors`, `nurbs_derivs_extreme_homogeneous_controls_stay_finite` | already covered by scx-nurbs (builder names the tests) |
| tess `mesher/tests.rs`: `a_curved_face_crossing_itself_is_filled_on_its_surface`, `dense_trimmed_periodic_bspline_face_plans_at_display_tolerance` | port their plan-field assertions; mesh assertions already mapped in 81 |
| SolidCraft `kernel/display_plan_tests.rs` (29), `viewport-gpu/src/tests.rs` (11) | not ours: SolidCraft's adapter tests, rerun on the swap |

New tests:

- plan mesh = `plan()` mesh bit for bit (corpus);
- **B2's capture test**, on the corpus cases that take the mend, the lenient fill (PF1475's crossing case), the
  flat-face removal and `replace`: the plan's triangle count per face equals the mesh's, and every corner's form
  point is at its mesh position within rounding (exact) or within `gap`;
- every interior node's form point is within rounding (exact) or within `gap` (approximant) of `mesh.positions`;
- seam nodes are bit-equal across faces;
- capture off leaves `plan` unchanged;
- the M4 twin check at every split pole copy;
- `node_mesh()` positions equal `mesh.positions[index]` bit for bit;
- `edges()` places each polyline at its body edge index on a body with a refused edge (m6);
- determinism: node numbering follows triangle order (m5);
- LOD: chord halved gives a finer plan, and the approximant drops to `None` past its bound.

Thin spots go to `coord/test-gaps.md`.

## 15. Pin functions mapped (ledger keys), to update when built

- **solidcore-tess `plan.rs`.** Keys: `FacePlan::pole`, `FacePlan::has_nodes`, `TessPlan::nodes`,
  `TessPlan::evaluate`, `TessPlan::evaluate_face`, `TessPlan::evaluate_with_parallel`,
  `TessPlan::parallel_eval`, `TessPlan::faces_with_triangles`, `TessPlan::vertex_count`,
  `TessPlan::transformed`.
  - They map to `scx_tess::plan::*`.
  - `evaluate*` and `nodes` become "replaced by `TessPlan::node_mesh` (a copy of the plan's shared mesh in node
    order)".
- **solidcore-tess `pole.rs`.** Keys: `foot`, `limit_normal`, `pole_dir`, `plan_poles`, `averaged_normal`,
  `apply`, `turning`, `split_turning`, plus the types `PoleNode` and `PoleRule` (DC-492, DC-493).
  - `split_turning`, `plan_poles` and the types map to `scx_tess::plan` emission.
  - The normals stay `curved::pole_normal` / `average_poles`.
- **solidcore-tess `mesher/surface.rs`** and **solidcore-kernel `eval/surface_plan.rs`.** Keys: `v3`,
  `Params::to_eval`, `Arc::param`, `eval_surface`, `arc`, `<EvalCurve as Reversed>::reversed`, `evaluator_form`.
  All "replaced by `Surface::to_nurbs` (scx uv is the NURBS uv)" (B1).
- **solidcore-tess `mesher/poles.rs`.** Keys: `Face::into_eval` (to `form::of`) and `kernel_form`.
- **solidcore-kernel `eval/plan.rs`.** Keys: `EvalCurve::{eval, sides, eval_on}`,
  `EvalSurface::{nurbs, eval, regular, regular_normal, interval, oriented, wrap, derivs, second}`,
  `onto_knots`, `affine`, `linear`, `rational`, `nurbs_derivs`, `span_of`, `basis_funs`, `basis_ders`,
  `basis_ders_into`, `basis_second`, `nurbs_second`.
  - The current "replaced by `scx_tess::edge::sample_edge`" is wrong for these.
  - `EvalSurface::{nurbs, eval, regular, regular_normal, interval, oriented, wrap, derivs}`, `onto_knots`,
    `affine`, `rational`: the form evaluator `scx_tess::form::PlanSurface::{point_normal, derivs}`.
  - `EvalCurve::*` and `linear`: "not needed: no scx surface is drawn as a revolution" (the `Revolved`
    evaluation keys, B1).
  - span and basis: "replaced by scx-nurbs `KnotVector::span` and basis".
  - `second` and `nurbs_second`: "replaced by `curved::pole_normal`" (scx's pole normals come from the
    mesher).
- **solidcore-kernel `eval/plan/uv.rs`.** Keys: `closed`, `closed_curve`, `domain`, `wrap_into`,
  `Domain::clamp`, `unwrap`, `collapsed`. `closed`, `closed_curve`: "replaced by scx's proved period" (m1);
  `domain`, `wrap_into`, `Domain::clamp`, `unwrap`, `collapsed` map to the form's wrap and the twin's
  `collapsed_boundary`. Projection (`project`, `newton`, `starts_*`) stays replaced, because the plan needs no
  projection.
- **solidcore-tess `eval.rs` and the `lib.rs` re-exports** (`EvalSurface`, `EvalCurve`, `nurbs_derivs`,
  `SurfaceJet`). They have no ledger rows. Re-export `scx_tess::PlanSurface`.
- **solidcore-tess `stats.rs`.** `ShapeLimit` and `Unshaped::limits` (DC-567) map to
  `scx_tess::stats::ShapeLimit`.

## 16. Build slices

0. **This revision** (docs only).
1. **`ShapeLimit` on `Unshaped`** (m9: its own row, DC-567). Small. Tests from the pin's shaping stats.
2. **`form.rs`.** `PlanSurface`, the map from every scx kind by §6's one rule (`to_nurbs(face_box)`, whole nets,
   approximant nets), closed flags from scx's period, the CPU form evaluator with the shader's pole stepping (the
   twin), `transformed`, and the display limits. Tests: §14 kernel rows and the form-vs-surface test on every kind.
3. **`plan.rs`.** Corner capture beside `mesh.normals`, `display_plan`, emission, fixed nodes, `index`,
   `node_mesh()`, `edges()`/`edge_faces()`, `flip`, pole split, `PoleNode`s and the twin check, the `AtPole`
   order plumbing, `PlanStats.unformed`, `approximated` and `sampled_forms`. Tests: §14 tess rows plus the new
   tests, with corpus checks and costs.
4. **SolidCraft adapter notes** for the swap team (docs only, §13), and the ledger updates (§15).

Each slice: the costs, `sampled:` (the unproven-net site under its Owed tag, §6), `retries: none`, and `pin-shape:`
lines. The pin-shape candidates are the per-face surface copies (pin parity; share by `Arc` later).

## 17. Review answers (the review's §17, adopted)

1. **Approximant bar.** Keep `chord + gap` recorded. Meshing to `chord - gap` would break "plan mesh = `plan()`
   mesh" for a gap that is tiny under §6's rule anyway.
2. **Mesh inside the plan.** Keep `Arc<Mesh>`. SolidCraft needs the exact mesh for edges, highlights (#1064),
   picking and the CPU fallback; re-evaluating would be a second path. The memory is declared (§12), and
   `node_mesh()` means nothing else has to be stored.
3. **One form per face, or per surface.** Per face. The analytic forms are `to_nurbs(face_box)`, per face by
   nature and small. Share whole NURBS nets by `Arc` later if the counts show it matters.
4. **Unproven nets.** Drawn as a sampled site when the pin draws them (§6), so they almost never cost the GPU
   path. The CPU-drawn bodies are counted on the corpus at the swap; a refit row is needed only if that count is
   material.
5. **f32 uv.** Parity. A cheap optional improvement, filed, not built here: rebase each face's uv and knots by the
   face box's low corner in f64 before the f32 cast (an exact shift that fixes long extrusions and large heights).
