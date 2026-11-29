# 78 - Step 8: the idiom hunt ahead of local operations, mesh, sheet metal and taper

Written for solidcorex, 2026-11-29. Step 8 of 01 §10.2 is layer 9, four crates:

- `scx-local`;
- `scx-mesh`;
- `scx-sheetmetal`;
- `scx-taper`.

It is done when each family is judged by outcome, with kept-face counts, and meshes survive a
round trip (01 §10.2, row 8). The four families do not depend on each other, except for one edge
this note proposes (taper's face draft calls local's face replacement, Q2). They can run in
parallel.

This note does for step 8 what 74 did for step 6 and 75 did for step 7. Every task below names the
step-5, step-6 and step-7 rows it waits on. A task that waits on nothing can start now. For each
crate the note gives:

1. what the pin does, its size, and who calls it;
2. the algorithms and the lessons the pin records;
3. the idiom hazards, with file and line;
4. which tests assert truth and which only assert the pin's output;
5. the performance traps;
6. the geometry it needs, and what can start now;
7. the proposed Rust shape.

The rest of the note is laid out as follows:

- §1.3 is the capability ledger.
- §6 is the task table and §6.1 the graph.
- §7 gives the truth tests per task and the work counts each change must report.
- §8 holds the open questions.
- §9 is the case against this plan.
- §10 has the proposed 04 rows.
- §11 says what this note did not do.

- **Labels** (as in 57, 63, 72, 74 and 75):
  - READ: read from the pin's code or docs.
  - MEASURED: counted here; the method is given.
  - JUDGED: a design judgement.
- **Pin paths.**
  - `K/` is the pin kernel's `src/` and `O/` is `solidcore-ops/src/`.
  - `PC/` is `K/primitive/primitive_creation/`.
  - `D/` is `K/develop/`.
  - `MR/` is `K/mesh_reconstruction/`.
  - `A/` is the app's `crates/kernel/src/` in the pin's repository.
  - `IO/` is the app's `crates/io/src/`.
  - `SL/` is the app's `crates/smlib/src/`.
  - `T/` is the pin kernel's integration `tests/`.

  Line numbers are at the pin commit of 63 (`03e16c9ee7`).
- **Nothing here was built or run on the pin.** It was read with grep, sed and wc only. Four
  read-only surveys (one per crate) gathered the file and line facts. A sample of each survey's
  citations was checked by hand against the pin before use: `D/layout.rs:2618-2626`,
  `D/chart.rs:29-35`, `D/bead.rs:680-695`, `K/mesh_reduce.rs:1-7`, `MR/native.rs:289-300`,
  `PC/p2/taper.rs:365`, `PC/p3/ruled.rs:230`, `K/offset/draft.rs:1087`,
  `PC/p2/taper_walls.rs:1577-1580`, `K/blend/feature_executive.rs:180-191, :2972-2978`,
  `K/blend/fillet_removal.rs:1173`, `K/blend/identify_fillet.rs:508`, `O/trim.rs:862` and
  `K/topology/brep/dome.rs:1-12, :154`. Each checked citation said what the survey said.

## 0. How the counts were made (MEASURED)

- Lines are `wc -l` per file, tests included. "Non-test" means above the file's first
  `#[cfg(test)]`. Three files break that rule; they were split by hand:
  - `MR/mod.rs:26` is a `mod tests;` declaration;
  - `K/mesh_reduce/collision.rs:94` and `K/mesh_reduce/topology.rs:33` are test-only functions
    above the real test module.
- A **swallow** has the same meaning as in 75 §0: a non-test `.ok()`, `unwrap_or*`, `Err(_) =>` or
  `let _ =`, plus the pin's status-ignoring helpers (`ignored`, `ignore_status`, `keep_unported`).
- A **literal** is a float literal below 1e-2 in non-test code.
- A **truth test** asserts a closed form, an algebraic property, an independent oracle or a stated
  invariant. A **pin-output test** compares counts, kinds, goldens or layout with the pin itself.

| Area | Pin files | Lines | Non-test swallows | Unit tests | Integration tests |
|---|---|---|---|---|---|
| Local | `K/blend/{fillet_removal, identify_fillet, feature_executive}` with submodules, `K/topology/brep/{local_operation, side_extend, trim_extend, dome}.rs`, `K/offset/offset_faces.rs` (18,286); `O/{untrim, extend, dome, trim}.rs` with tests (2,789); `A/{delete_face, surface_extend, surface_untrim, dome}.rs` (2,334) | 23,409 | ~150 (`feature_executive.rs` 50, `fillet_removal.rs` 24 by the grep above; the rest per file in §2.2) | 154 | `extend_*` 16, `offset_history` 4, `kernel_cases` entries; none for defeature, fillet removal, dome or delete face |
| Mesh | `MR/` (4,562), `K/mesh_reduce*` (2,738), `O/{mesh, faceted}.rs` (362); app `A/meshbody.rs` (426), `IO/threemf.rs` (2,098), the STL code in `IO/lib.rs` (~120) | 7,662 kernel and ops, ~2,650 app | ~13 kernel and ops, ~50 app I/O | 61 | engine `mesh_convert` 41, `mesh_export_regressions` 1 |
| Sheet metal | `D/` and `K/develop.rs` (10,457), `O/develop.rs` (649) | 11,106 | 45 | 63 | none in ops; app `sheet_*` tests |
| Taper | `K/offset/draft.rs` (1,910), `PC/p2/{taper, taper_walls}.rs` (3,414), `PC/p3/ruled.rs` (402) | 5,726 | ~12 (including `Err(_) => {}` at `taper.rs:573, :790`) | 32 | `T/` taper and draft files 43 tests, ops `offset/tests.rs` draft cases 11 |

The survey also found three files that 01's crate table does not name. All three are in step 8's
scope (READ):

- `K/topology/brep/dome.rs` (845) holds the dome geometry.
- `K/topology/brep/trim_extend.rs` (973) grows a plane's trim for extend.
- `K/offset/offset_faces.rs` (2,086) is "move faces".

01's line counts for the four crates (9,374, 5,565, 7,358 and 773) were made before these files
were found; the table above replaces them for planning.

## 1. Shapes common to step 8, and the rulings

### 1.1 What the pin does on every path (READ)

- **Edit a copy, check, roll back.** Each family of edits recovers from failure in its own way:
  - `local_operation` uses `catch_unwind` with `with_rollback_untouched`
    (`K/topology/brep/local_operation.rs:590, :611-631`).
  - The fillet chain uses `with_rollback_untouched` (`K/blend/fillet_removal/chain.rs:36-91`).
  - The defeature takes a whole-body `Brep::snapshot` on every call (`feature_executive.rs:706`).
  - Untrim works on a mapped copy (`O/untrim.rs:270-281`).

  After the edit, every path compares a `validation::standing` taken before and after
  (`local_operation.rs:644, :879-912`).
- **The editing flag.** A process-visible flag is saved and restored around edits:
  - `set_editing_enabled` at `local_operation.rs:828-831`, `feature_executive.rs:1146-1150` and
    `O/untrim.rs:198-201, :433-444`;
  - `k.fixes` switches that tests set first (`rig_fixes()`, `all_fixes()`, e.g.
    `O/untrim/tests.rs:125`, `O/dome_tests.rs:146`);
  - `linear_sweep_arc_is_cylinder`, which the mesh tests toggle (`MR/tests.rs:801-810`).
- **Cascades of strategies.**
  - `A/delete_face.rs:394-726` tries five strategies in turn:
    1. ring groove;
    2. round junction;
    3. sphere and plane neighbours;
    4. an app-side planar rebuild;
    5. the fillet chain, run when the planar rebuild fails with `Invalid`.
  - Mesh reconstruction tries straight extrusion on 16 axes, then shoulder parts, then a faceted
    body (`MR/mod.rs:166-183`).
  - The tapered extrude falls back from the offset method to `surface_intersection_method`
    (`PC/p2/taper.rs:603-620`).
  - The defeature's xor Boolean falls back to the primary face (`feature_executive.rs:2976`).
- **Acceptance by sample or by volume.**
  - "Moved no face" is decided by 9 points (WR-615, `offset_faces.rs` header).
  - Extend samples 9 points (`O/extend.rs:61`). Patch classification uses one point per face
    (`feature_executive.rs:2547` on).
  - A drafted wall breaking through a hole is found from 17 points per edge
    (`K/offset/draft.rs:1087`).
  - A wall's closing height is found by 64 steps and 100 halvings
    (`PC/p2/taper_walls.rs:1577-1580`).
  - Develop's torn ends are found from 64 samples and checked at 65 samples
    (`D/layout.rs:2011-2082, :2618-2651`). Bead creases are checked at 3 samples per piece
    (`D/bead.rs:680-695`).
  - Every mesh reconstruction is accepted by a volume difference, not a distance
    (`MR/mod.rs:619`, `curves.rs:545`, `parts.rs:283`, `faceted.rs:225`).
  - Mesh reduction claims no bound (`K/mesh_reduce.rs:1-7`).
- **Caps that downgrade.**
  - Mesh work caps (8M, 32M, 16M and 4M comparisons, `MR/mod.rs:241, :549, :641, :863`) fall back
    to a polygon or to no circle hints.
  - Develop's crossing caps return midpoints (`D/layout.rs:1557-1559, :1629`).

  In both, the answer depends on the size of the cap.
- **Errors classified by their text.** `MR/native.rs:289-326` (`certificate`) turns specific
  `SolidError` reasons, matched as strings, into `Ok(None)`. `O/sweep.rs` (~:853) maps errors by
  comparing the operation string.
- **Good shapes worth keeping.**
  - Develop's refusals are `Copy` enums with typed payloads (`D/refusal.rs:10-104`). It has no
    String errors, no globals and no `HashMap`. Its Hermite following of a curve through a map is
    proved with an h⁴ remainder bound (`D/hermite.rs`).
  - The dome is an exact rational cap with a star-shaped proof (`K/topology/brep/dome.rs:1-33`).
  - The face draft returns `Result<Result<T, DraftRefusal>>` and proves its hinge with rounded
    intervals (`K/offset/draft.rs:83-98, :317-373`).

### 1.2 Rulings for step 8 (JUDGED)

75's R1-R10 apply unchanged:

- R1: one pipeline;
- R2: no retry;
- R3: no tolerance ladders;
- R4: build exactly;
- R5: choose before building;
- R6: caps become budget;
- R7: `Made`/`Done`;
- R8: no global modes;
- R9: reads are `&Brep`;
- R10: proof or `Unproven`.

Step 8 adds five:

- **R11. The input is the rollback.** Every operation takes `&Brep` and builds one Draft, so there is
  nothing to roll back and no `catch_unwind`, snapshot or copy-for-safety. The pin's before/after
  `standing` comparison becomes the result contract on the output (04 row 135 style). A
  construction that cannot meet it is a typed `Defect` naming the stage, never a silent restore.
- **R12. One local rebuild.** The following are one core: replacing a face's surface, moving a face,
  deleting a face with the gap healed, and removing a fillet. The core takes the affected faces,
  extends the surfaces around them exactly (LO1), intersects them again with their neighbours, and
  builds the new edges and vertices in one Draft (LO3).
  - The pin's per-strategy paths are not ported: the defeature's patch-and-xor, the fillet
    removal's own SSI, and the app's planar rebuild and its cascade.
  - Which faces close the gap is decided by a predicate on the input (R5). The answer is never
    "whichever strategy did not fail".
- **R13. A fit deviation is a request, not a tolerance.** Mesh reconstruction asks how far the body
  may lie from the triangles. That is a stated `Fit { deviation: Length }` spec on the call, like
  tessellation's chord spec. It must be at least the document's resolution. It never widens a
  coincidence test.
  - Acceptance is a two-sided distance proof: every mesh vertex lies within the deviation of the
    body, and every face lies within it of the mesh. It is not a volume difference.
  - Coincidence inside the operation is still `max(res, acc₁, acc₂)` (09 §4).
- **R14. Recognition is an ordered list of proven forms, not a fallback chain.** Where an
  operation picks the most specific exact form (mesh: extrusion, then parts, then faceted), each
  form is tried by a decidable predicate. "Not this form" is a typed outcome
  (`NotRecognised { why }`) that moves to the next. Any error stops the operation. The order is
  stated on the operation, and the result names the form it took.
- **R15. Sheet metal keeps the pin's typed core and certifies its samples.** Develop's refusals,
  closed-form charts and Hermite proofs are the house style already. The sampled spots are
  replaced by the Hermite bound or by `Unproven`: the torn-end spline, bead creases, the uncertified
  `curve_through` and the chords on cones. Bare `usize` panel and joint indices become newtypes.

### 1.3 Capability ledger (READ the pin's pub items and ops entries; JUDGED homes)

"Row" is the task in §6 or an existing row. "Not ported" means the capability is a workaround that
the rulings remove, with the reason.

| Pin capability | Called from ops or app | scx home | Row or replacement |
|---|---|---|---|
| `remove_faces` (gap left open; `O/trim.rs:767` over `p5::remove_faces_notified`) | `O/dome.rs:43`, `O/blend_surface.rs:416-575`, `O/stop.rs:361`, `A/surfaces.rs:614` | `scx_local::remove_faces` over `Draft::remove_face` | LO2 |
| `local_operation`, `local_operation_simple` (`local_operation.rs:590`; `K/offset/offset_executive/p2.rs:2300`) | draft (`O/offset.rs:773`), move faces (`offset_faces.rs:991`) | `scx_local::replace_faces` | LO3 |
| `contract_complete_cone` (`local_operation.rs:87`, a radial sweep subtracted) | through `local_operation_simple` | not ported: a complete cone's replacement is a closed-form surface change in LO3 | LO3 |
| `offset_faces` move (`OffsetFacesExecutive::offset_faces`, `offset_faces.rs:1488`; `O/offset.rs:516`) | `A/route/modelling.rs:108`, `A/offset_backend.rs:222`, `A/surfaces.rs:802` | `scx_local::move_faces` without reblend; reblend is step 10/11 (Q1) | LO4 |
| `FeatureExecutive` defeature (`feature_executive.rs:447-929`), `remove_feature_with_crossing_patches`, `remove_round_junction` (`O/trim.rs:656, :670`) | `A/delete_face.rs:36-45` | `scx_local::delete_faces` (R12) | LO5 |
| `remove_ring_groove` (`O/trim.rs:821`) | `A/delete_face.rs:380` | an instance of `delete_faces` (the ring's neighbours close the gap) | LO5 |
| the app's planar rebuild (`A/delete_face.rs:500-615`, three-plane meets, `fill_on_planes`) | app | an instance of `delete_faces` on planar neighbours; geometry in the app is not ported | LO5 |
| `delete_fillet_face`, `delete_fillet_faces` (`fillet_removal.rs:2156`; `chain.rs:36`) | `O/blend.rs:124` (`delete_fillet_chain`), `A/delete_face.rs:733` | `scx_local::remove_fillets` over LO5 | LO6 |
| `identify_fillet` and its helpers (`identify_fillet.rs:247-959`) | none (kernel only) | `scx_local::fillets(&Brep)`, a read on exact kinds; the iso-curve circle fit is not ported | LO6, Q4 |
| `RingFilletRemoval` (`ring.rs:427`, 8 samples) | through `delete_fillet_face` | a ring is a chain whose ends meet; no separate class | LO6 |
| `untrim_face` (`O/untrim.rs:232`; `SL/core/trim.rs:49, :100`) | `A/surface_untrim.rs:82` | `scx_local::untrim` | LO7 |
| `extend_sheet` (`O/extend.rs:296`) with `extend_trim` (`trim_extend.rs:283`) and `extended_side` (`side_extend.rs:207`) | `SL/core/trim.rs:114`, `A/surface_extend.rs:350` | `scx_local::extend_sheet` | LO8 |
| the app's picked edges by 32 samples (`A/surface_extend.rs`, `PICK_SAMPLES`) | app | not ported: picks are ids or a `bodyq` pick (BW rows), never sampled | — |
| surface extension (`extended_sides`, `extended_by_distance`) | inside defeature, extend, side extend | `scx_surface::extend` | LO1 |
| `dome` (`O/dome.rs:26`, `dome_cap` at `dome.rs:154`) | `A/dome.rs:16, :20` | `scx_local::dome` | LO9 |
| `reconstruct` (`MR/mod.rs:115`; `O/mesh.rs:28`) | `crates/doc/src/eval.rs:15957` | `scx_mesh::reconstruct` (R13, R14) | ME4-ME6 |
| the faceted build (`MR/faceted.rs:46`) | through `reconstruct` | `scx_mesh::faceted` | ME2 |
| `faceted_volume` (`O/faceted.rs:32`, `Ok(None)` for curved faces) | `A/body.rs:1716` (an `Err` swallowed at :1718) | `scx_mesh::faceted_volume`, `Refused(NotFaceted { face })` | ME3 |
| `reduce_mesh`, `reduce_mesh_with_cancel` (`K/mesh_reduce.rs:601, :613`) | `O/lib.rs:218`, `A/meshbody.rs:116` | `scx_mesh::reduce` with Budget and Stop and a measured deviation | ME7 |
| `read_stl`, `stl_binary`, `stl_ascii` (`IO/lib.rs:2017, :1194, :1217`) | app import and export | `scx_mesh::stl` | ME8 |
| `read_3mf`, `write_3mf*`, `weld` (`IO/threemf.rs:1022, :502-513, :134`) | app | `scx_mesh::three_mf`, subject to Q7 | ME9 |
| `develop`, `fold` (`D/layout.rs:124`, `D/fold.rs`; `O/develop.rs:35-52`) | `crates/doc/src/sheet_surface_*.rs` | `scx_sheetmetal::{develop, fold}` | SH3, SH5 |
| `crossings`, `curve_through`, `offset_contour`, `tear_slit` (`O/develop.rs:67-103`) | app | `scx_sheetmetal` 2-D tools; `curve_through` gets the Hermite bound | SH4, SH6 |
| bead functions (`D/bead.rs:944-1167`) | app (`sheet_surface_bead.rs`, `eval_more.rs:1729`) | `scx_sheetmetal::bead` | SH6 |
| `hermite` (`D/hermite.rs`, `O/develop.rs:384-470`) | app | `scx_sheetmetal::hermite`, used for every carried curve | SH2 |
| `same_circle`, `note_beside` (`D/holes.rs:19, :27`; `O/prism.rs:433-446`) | app | `scx_sheetmetal` holes; `note_beside` is layout for the app and is not ported | SH6 |
| face draft `draft` (`O/offset.rs:723`; `K/offset/draft.rs`) | `A/offset_backend.rs:276`, `SL/core/offset.rs:398` | `scx_taper::draft_faces` over LO3 | TA4 |
| `DraftDefinition` procedural surface (`draft.rs:678`) | through draft; record round trip (`procedural_blend/convert.rs:1471`) | not ported: a drafted plane is a plane and a drafted cone a cone (R4) | TA4 |
| `create_taper_extrude*` (`PC/p2/taper.rs:201, :239`), `curvature_keeping_walls` (`taper_walls.rs:2218`), `circle_closing_at_apex` (:2265) | `O/sweep.rs:817` (`extrude(.., draft, corner, cap)`), `A/build.rs:869-912` | `scx_taper::extrude` for line and arc profiles | TA1, TA2 |
| `ruled_surface_from_offset` (`PC/p3/ruled.rs:69`) | taper only | the procedural drafted wall for general curves | TA3 |
| `surface_intersection_method` (`taper.rs:741`) | fallback inside taper | not ported (R2, R5) | — |
| the app's corner preview (`A/draft_corners.rs`) and the smlib plane tilt with the old hinge (`SL/core/offset.rs:398-480`) | app | not ported: one layer per job; the app calls TA1's corner rule | TA1 |
| `faces_under` picks faces from mesh triangles (`A/offset_backend.rs:302`) | app | not ported: a mesh never decides a model operation | — |

## 2. `scx-local`

### 2.1 What the pin does (READ)

- **Size.** 23,409 lines (§0). More than half of `local_operation.rs` is tests (2,113 of 4,183
  lines are non-test). The defeature is the largest piece: `feature_executive.rs` is 3,297 lines
  and `annular.rs` 542.
- **Replace a face** (`local_operation_on`, `local_operation.rs:635-912`):
  1. Measure the input's standing (:644).
  2. Build the new surfaces, or carry the given ones with `copy_and_add_analytics`. Orient their
     normals by dropping the old face's middle (WR-777, :707-723). When the drop fails, it falls
     back to the domain middle (:722).
  3. Refuse a cone moved past its apex (#21188, :729), an opened seam (:741) or a closing band
     (#19904, :752).
  4. Run the extended offset through `OffsetExecutive(LocalOperation)` at half the radius and half
     the tolerance, with `set_extend_convex_edges(true)` (:771-806; WR-666 at :777).
  5. Copy every face back (:830).
  6. Set alternating void flags (#18570, :838).
  7. Gate on `refuse_unsound` (:879-912).

  A complete cone takes another route: a radial sweep subtracted (:77-87).
- **Move faces** (`offset_faces.rs:1488`), in order:
  1. collect (:509);
  2. keep and mark (:685);
  3. take the features off through the defeature (:1188);
  4. move (:943, through `local_operation_simple`);
  5. reblend (:1079);
  6. restore (:743).
- **Defeature** (`FeatureExecutive::take_off`, `feature_executive.rs:726-873`):
  1. Partition the feature into its own body (:1135).
  2. Build patches with a `RebuildBrepType` integer mode (0-3, :180-191). The default extends
     every surface along the loop by twice the loop's box (:2379).
  3. Make a face per surface and xor it against a copy (:2960-2980).
  4. Merge the pieces with `piecewise_merge` and trim them by one point per face (:2547).
  5. Stitch and orient, with the status ignored (:2538).
  6. Validate the patch (WR-640, :2172), join, apply and restore.
- **Fillet removal.**
  - One face (`FilletRemoval::remove_face`, `fillet_removal.rs:461-521`): intersect the two
    tangent neighbours on surfaces widened by `expand_relative(2.0)`, seeded by the corner uvs
    (:1111). Then move the end edges, delete the fillet, grow the faces and glue the edges.
  - Chains (`chain.rs:36-91`): classify the spine exactly (cylinder, cone, torus), collapse the
    transverse edges and sew the rails.
  - A ring takes its own class with 8 samples (`ring.rs:127`). A ring is tested on a scratch clone
    before every removal (:2177).
- **Identify fillet** (`identify_fillet.rs`): circle fits through iso curves and cross-sections.
  It has no caller in ops or the app.
- **Untrim** (`O/untrim.rs:232-452`):
  - It takes `outer: bool` and `in_place: bool`, and `Holes` is an enum. It works on a mapped copy.
  - The new box is the B-spline's natural domain, or the loop's uv span for analytic surfaces. Kept
    holes are rebuilt by making edges in the face and deleting the split-off disc.
- **Extend** (`O/extend.rs:296`) chooses a route by kind:
  - one face;
  - trim grown in its plane (`trim_extend.rs:283`: neighbours carried along their end tangents;
    `REACH=100` refuses meetings shallower than about 0.01 rad; spline offsets are approximated
    within tol/10);
  - surface grown;
  - pieces;
  - merged;
  - side extended (`side_extend.rs:207`, at `10 * tol.max(1e-9)`, :58).
- **Dome** (`dome.rs`, #19532):
  - The cap is exact and rational, `S(t,s) = C + x(s)(B(t)-C) + y(s)n`, with one face per smooth run
    of the outline.
  - Star shape is proved by closed-form extremes on conics and the Bernstein sign hull on B-splines
    (`MAX_SUBDIVISIONS=8`, :72). The volume is (2/3)Ah.
  - Then the old face is removed and the cap sewn (`O/dome.rs:26-49`).
- **Delete face in the app** (`A/delete_face.rs:394-726`) is the five-strategy cascade of §1.1.
  Step 4 computes geometry in the app (three-plane intersections, snapping to the nearest corner,
  straight closing edges). That breaks the pin's own rule that kernel maths lives in the kernel
  (AGENTS.md:16).
- **Lessons recorded.**
  - WR-777, WR-666, WR-615, WR-605, WR-606, WR-640, WR-656;
  - #21188, #19904, #18570, #17414, #3218, #19532;
  - UB-277.

### 2.2 Idiom hazards (READ)

- **Swallows that change the result.**
  - `feature_executive.rs:2976`: a failed xor Boolean silently becomes the primary face.
  - `feature_executive.rs:2538, :2541`: the stitch status and `shrink_geometry` are ignored. The
    same stitch ignore is at :1753, :1781 and :1891.
  - `feature_executive.rs:2587, :2608`: a `points_in_face` error deletes a patch face or continues.
    A classification failure decides topology.
  - `feature_executive.rs:2824, :2834`: a failed box becomes an empty box.
  - `fillet_removal.rs:835, :1035, :1723-1725`: failed evaluations become `Point3::UNDEF` and
    `Vec3::UNDEF` sentinels that flow into geometry.
  - `fillet_removal.rs:1173`: `deviation.unwrap_or(0.0)` reports a perfect fit when the fit is
    unknown.
  - `identify_fillet.rs:508`: `cross_section.unwrap_or(9999)`, a magic sentinel.
  - `O/trim.rs:862`: `Ok(None) | Err(_) => Ok(false)` hides real failures behind "not mine".
  - `fillet_removal.rs:1415-1798`: an `ignore_status` cluster inside `do_removal`.
- **Out-params.**
  - `fix_edge_chain_list(b, &mut Vec<EdgeId>, &mut Vec<usize>)` (`feature_executive.rs:2655`);
  - `manifold_boolean` writing `&mut manifold: bool` (:2963-2969);
  - `rebuild_hole(.., face: &mut FaceId, ..)`, which returns `Result<Result<()>>` (`O/untrim.rs:113-119`).
- **Positional bools.**
  - `crossing_pair` (`O/trim.rs:682`);
  - `round_junction` (`A/delete_face.rs:36`);
  - `outer`, `in_place` (`O/untrim.rs:232`);
  - `reverse` (`O/dome.rs:26`), where reversed is refused as "not yet" (`O/dome_tests.rs:397`);
  - `set_tolerance(.., true, true)` (`fillet_removal.rs:2140`).

  `FeatureExecutive` keeps ten bool fields as a state machine (`base_was_applied`, `feat_rebuilt`,
  `can_restore`, ...).
- **Integer modes.** `RebuildBrepType` 0-3 (:180-191). Refusal classes 130 and 131. `defect(why,
  status: i32)` (`offset_faces.rs:126`).
- **`&mut` taken for reads.**
  - `identify_fillet` takes `&mut Brep` (its header, :38-39);
  - `is_ring` needs a scratch clone (`fillet_removal.rs:2177`);
  - `point_in_face(&mut Brep)`;
  - `validation::standing(&mut copy)`;
  - `loop_uv_span(k, &mut w, ..)` (`O/untrim.rs:390`);
  - `outward_normal(k, &mut Brep, f)` (`dome.rs:499`).
- **Tolerance factors.**
  - Half the radius and half the tolerance for the extended offset (`local_operation.rs:771-806`);
  - `expand_relative(2.0)` (`fillet_removal.rs`);
  - twice the loop box (`feature_executive.rs:2379`);
  - `10 * tol` (`side_extend.rs:58`);
  - `REACH=100` and tol/10 (`trim_extend.rs:49`);
  - in the app, `size*1e-6`, `size*1e-7`, `q*10`, `size*0.05+1e-6` and points rounded into
    `HashMap` keys (`A/delete_face.rs:137`).
- **Sampled decisions.** WR-615's 9 points, `O/extend.rs:61`'s 9 samples, the ring's 8, one point
  per patch face, and the app's 32-sample picks.
- **String errors.** The app's `fail` builds `format!` strings (`A/delete_face.rs:31-33`).
  `O/untrim` overloads `Exception` for "hole refused" (:50) and `Empty` for a copy mismatch (:370).

### 2.3 Truths and tests (READ)

- **Truth.**
  - `O/dome_tests.rs`, nearly all 14 tests:
    - a box top gives 6000 + 4000 to 1e-9 relative, with the apex exact (:145);
    - the pentagon, slot and teardrop match (2/3)Ah (:169, :189, :311);
    - a half ellipsoid (:208) and a spherical cap (:227);
    - the refusals (:281-397).
  - `local_operation.rs:4017, :4042`: closed-form volumes. `:3955`: a quarter-disc area.
    `:2789-2827`: a face's own surface is unchanged. `:3297`: a refusal leaves the input untouched.
  - `trim_extend.rs:847-848`: exact meets (`2 + 5/3`, `4.5`).
  - `O/untrim/tests.rs:42-178`: areas 400, 400 and 100π (true values).
- **Pin output only.**
  - The 6 `fillet_removal.rs` tests (:2199-2364) and the 12 `feature_executive.rs` tests
    (:2989-3279) check error naming, attributes and helpers. No test checks that removing a fillet
    restores the box corner, or that a healed solid has the right volume. This is the family's
    largest gap.
  - The goldens unit `blend_feature_executive.rs` and the `kernel_cases` counts.
- **Not classified by the survey:** `A/delete_face.rs` (16), `A/surface_extend.rs` (9),
  `A/surface_untrim.rs` (8), `offset_faces.rs` (14), `O/extend.rs` (6), `side_extend.rs` (3),
  `ring.rs` (3), `chain.rs` (2). LO10 classifies them before porting.

### 2.4 Perf traps (READ)

- A whole-body snapshot per defeature (`feature_executive.rs:706`). Move faces runs it too.
- `local_operation` clones the notification records, runs `catch_unwind`, and takes a full
  standing before and after, on a whole copy (:611-631, :644, :879-912).
- Defeature surfaces are extended to twice the loop box, then every patch face runs a full xor
  Boolean (:2960-2980), then every patch-face pair is classified both ways (:2547).
- A whole-body clone before every fillet removal for the ring test (:2177).
- Untrim always copies the whole body (`O/untrim.rs:270-281`), and copies again when the face
  comes out.
- The app's cascade can run five strategies in series, each copying or rebuilding.

### 2.5 Geometry it needs

- **Surface extension** (LO1, new):
  - An analytic surface is unbounded, so extending it only widens its face's domain (exact).
  - A procedural kind carries its definition.
  - A B-spline surface continues its end spans' polynomial pieces past the knot range, which is
    exact: it is the same polynomial, not a fit.

  Neither `scx-surface` nor `scx-nurbs-surface` has extension on main (READ: no `extend` in
  either).
- **Intersections of the new surfaces with their neighbours.** The SSI slice is built: analytic
  pairs, and NURBS through SM9. Tangent meets wait on SM6b.
- **Pcurves of new edges.** Exact on analytic surfaces (`OnChart`). On NURBS they wait on FT5 and
  FT6.
- **Faces from surfaces (MK15, built), the Draft (`Draft::remove_face`, BR11's heal, built), and
  the cellular merge and select** (BO12, built) for a heal that crosses other faces (Q3).
- **Offsets of moved faces.** Closed form for planes, cylinders, cones, spheres and tori. NURBS
  waits on PK2.
- **For the dome:** rational B-spline surfaces (`scx-nurbs-surface`) and the Bernstein hull
  (`scx-algo/src/bernstein.rs`). Both exist.

### 2.6 Proposed shape (JUDGED)

```rust
pub fn remove_faces(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Done<Removed>, LocalError>;
pub fn replace_faces(body: &Brep, with: &[(FaceId, Surface)], cx: &mut Cx<'_>) -> Result<Done<Replaced>, LocalError>;
pub fn move_faces(body: &Brep, faces: &[FaceId], by: Motion, cx: &mut Cx<'_>) -> Result<Done<Moved>, LocalError>;
pub fn delete_faces(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Done<Healed>, LocalError>;
pub fn fillets(body: &Brep, cx: &mut Cx<'_>) -> Result<Vec<FilletChain>, LocalError>;   // a read
pub fn remove_fillets(body: &Brep, chains: &[FilletChain], cx: &mut Cx<'_>) -> Result<Done<Healed>, LocalError>;
pub fn untrim(body: &Brep, face: FaceId, keep: Untrim, cx: &mut Cx<'_>) -> Result<Done<Untrimmed>, LocalError>;
pub fn extend_sheet(sheet: &Brep, edges: &[EdgeId], by: Length, how: Continuation, cx: &mut Cx<'_>) -> Result<Done<Extended>, LocalError>;
pub fn dome(body: &Brep, face: FaceId, height: Length, shape: DomeShape, cx: &mut Cx<'_>) -> Result<Done<Domed>, LocalError>;

pub enum Motion { Translate(Vec3), Rotate { axis: Line3, by: Angle }, Offset(Length) }
pub enum Untrim { Outer { holes: Holes }, Holes(Holes) }      // replaces outer: bool
pub enum Holes { All, Kept(Vec<LoopId>) }                      // ids, not places among inner loops
pub enum LocalError {
    Refused(LocalRefusal),     // GapDoesNotClose { faces }, ConePastApex { face }, SeamOpens { face },
                               // ClosesBand { faces }, NotAFillet { face }, NotStarShaped { face },
                               // NotPlanar { face }, TouchesBlend { faces }, HoleShared { face }
    Unsupported(LocalCause),   // NurbsOffset (until PK2), TangentMeet (until SM6b), ...
    Defect(LocalDefect),       // the result contract failed at a named stage
}
```

- **One core (R12).** `replace_faces` is the core. The other entries are thin instances of it:
  - `move_faces` computes the moved surfaces (offset in closed form; NURBS waits on PK2) and calls
    it;
  - `delete_faces` asks it to close the gap with the neighbours' extensions;
  - `remove_fillets` is `delete_faces` over a chain.
- **Neighbours.** The core extends each neighbour (LO1) and intersects it with the others in the
  gap. It orders the new edges about each new vertex by the geometry, and builds one Draft. It
  then runs BR11's heal on the touched faces.
- **Closing the gap.** Whether the gap closes is decided by a predicate before building: the
  extended neighbours' meets bound a region. If they do not, the answer is
  `Refused(GapDoesNotClose { faces })` with the faces named. A heal whose surfaces cross faces
  outside the neighbours is built through BO12's merge and select in the same pipeline, decided
  by the predicate (Q3).
- **No reblend.** Moving faces next to a blend is `Refused(TouchesBlend)` until scx-offset carries
  reblend (Q1). The pin's take-off, move and restore of features is step 10/11's job.
- **Results.** `Done<C>` carries lineage: each kept face's id, each new edge's parents, and each
  removed face. Kept-face counts, which the step's "done when" judges, read from `changes`.
- **The dome** is ported nearly verbatim. Its star proof's subdivision limit becomes a fixed
  per-operation amount that yields `Unproven` with its bound (R6). The cap is joined by known
  topology (the outline's edges are shared), not sewn. `reverse` becomes
  `DomeShape::{Outward, Inward}`, with `Inward` `Unsupported` until built.
- **Untrim** takes `&Brep` and builds one Draft with no copy (R11). The holes are named by loop id.
  The nested `Result<Result<()>>` becomes one typed error.

## 3. `scx-mesh`

### 3.1 What the pin does (READ)

- **Size.** 7,662 kernel and ops lines (§0): reconstruction 4,562, reduction 2,738, ops 362. STL
  (~120 lines in `IO/lib.rs`) and 3MF (`IO/threemf.rs`, 2,098) live in the app.
- **Reconstruction** (`reconstruct`, `MR/mod.rs:115`):
  1. Take a tolerance in 1e-6..=1 (:121).
  2. Weld on a cell grid with `epsilon = (size.max(1)*1e-7).min(tolerance*0.01).max(1e-9)` (:208).
     The formula is repeated at `mod.rs:394`, `curves.rs:445` and `parts.rs:131`.
  3. Require each edge to be used twice with balanced direction (:156-163).
  4. Rank normal axes by area. The keys are normals ×1e7, rounded (:145-152).
  5. Try a straight extrusion on each of the top 16 (:166-173). The loops are fitted by lines and
     arcs: a Kåsa fit for partial arcs (:776-809); a full circle through 3 sampled points, then
     every point checked against `epsilon*3` (:699-720). The extrusion is built by
     `native::extrude` (:602).
  6. Otherwise decompose at shoulders (`parts.rs`): cut planes, halves capped by spade's CDT
     (`cap.rs:13`), recursion to depth 8 with up to 24 attempts, and pieces unioned by the 3-D
     Boolean (:270-275).
  7. Otherwise build a faceted body (`faceted.rs:46`): coplanar flood fill at `COPLANAR=1e-7`
     (:25), shells and cavities by winding number, and the exact polygonal volume.

  Only planes and circular cylinders are ever fitted (`native.rs:173-184`).
- **Acceptance.**
  - Straight extrusion: `|rebuilt - original| <= perimeter*height*tolerance + epsilon*size²`
    (`mod.rs:619`).
  - Parts: `size²*tolerance*4` (`parts.rs:283`).
  - Faceted: `original*1e-6 + COPLANAR*size²` (`faceted.rs:225`).
- **Reduction** (`K/mesh_reduce.rs`):
  - Garland-Heckbert area-weighted quadrics (`quadric.rs:4-5`), half-edge collapses ordered by
    `BinaryHeap` on the cost's f64 bits (:538-559).
  - Guards: protected boundaries, 30° creases, normal seams, a flip guard at 0.95 (:331), a star
    limit of 128 (:173), and a BVH with exact expansion predicates against new self-intersections
    (`collision.rs`).
  - "No sampled or certified geometric error bound is claimed" (:1-7).
- **Faceted volume** (`O/faceted.rs:32`): an exact polygonal sum. A curved face gives `Ok(None)`.
  The app swallows its `Err` and integrates instead (`A/body.rs:1718`, #18458).
- **STL** (`IO/lib.rs:2017-2090`) and **3MF** (`IO/threemf.rs`): readers, writers and a welder.
  The welder uses an eps grid, fold cancelling and up to 8 T-junction passes (:134-269).
- **Lessons recorded.** #18458; #17446 and #14548 (`IO/lib.rs:823`); 3MF #8139, #3858, #9449,
  #2089, #2127, #2999. No WR numbers appear.
- **Lineage.** The app hashes `FACE_ORDER_VERSION` and the kind as 0/1 into lineage
  (`crates/doc/src/lineage.rs:621-629`). scx's own lineage is `Changes`, so this is not ported.

### 3.2 Idiom hazards (READ)

- **Errors classified by text.**
  - `MR/native.rs:289-326` turns string-matched `SolidError` reasons into `None`, so the next
    method runs.
  - `native.rs:243-256` turns a `TopologyFailure` chain into `Ok(None)`.
  - `native.rs:45` turns an invalid profile into "not an extrusion".
- **Silent downgrades.**
  - `curves.rs:233-325`: `fitted` returns `original` in six branches, including at the 4M cap
    (:265).
  - `mod.rs:863-864`: the 4M cap gives a polygon.
  - `curves.rs:111, :128`: the caps give no hints.

  The result depends on the cap.
- **I/O swallows (app).**
  - `IO/threemf.rs:1049`: an XML error ends reading and returns a partial model as success.
  - `IO/lib.rs:2036-2042, :2072-2074`: bad STL facets are dropped.
  - `IO/lib.rs:2051-2052`: a wrong header count is replaced.
  - `IO/lib.rs:1199`: `u32::try_from(n).unwrap_or(u32::MAX)` writes a wrong count.
  - `IO/lib.rs:1203`: `unwrap_or_default` normals.
  - About 37 swallows in `threemf.rs`.
- **Mode switch.** `k.fixes.linear_sweep_arc_is_cylinder` is toggled in `MR/tests.rs:801-810`.
  `healer_enabled:false` (`topology.rs:299`).
- **Out-params.**
  - `recover(.., attempts: &mut usize, models: &mut BTreeMap)` (`parts.rs:124-125`), called with
    `&mut 0` (:29-30);
  - `propose(.., &mut Vec<Replacement>)` (`K/mesh_reduce.rs:367`).
- **Bools and integer modes.**
  - `half(.., positive: bool)` (`parts.rs:351`);
  - `Cone::new_cylinder_bounded(.., false, false, false)` (`native.rs:173-184`);
  - `star(.., require_interior: bool)` (`K/mesh_reduce.rs:212`);
  - `Line::create_line_segment(3, ..)` (`faceted.rs:135`);
  - i32 `shell_type`, `loop_type` and `eu_type` (`topology.rs:175-272`).
- **Literals.**
  - `COPLANAR=1e-7`, `COINCIDENT=1e-9` and `ZONE=5e-7` in mm;
  - `epsilon*3`, `*5`, `*8`, `*10` and `size²*tolerance*4`;
  - `PI/6+1e-8`;
  - a sweep in `[0.04, TAU-0.01]`;
  - a determinant guard of 1e-10;
  - 0.95 and `0.8660254037844386`;
  - the magic `2^54`.
- **Sampled.** The full circle through 3 samples. Every acceptance by volume. Reduction with no
  bound.
- **Order.** The kernel uses `BTreeMap` throughout and no random numbers. `cap.rs`'s `HashMap` is
  for membership only. `threemf.rs`'s open-side list comes from `half.keys()` (~:187) before a
  sort, which a port must check.

### 3.3 Truths and tests (READ)

- **Truth.** In `MR/tests.rs` (29 tests, 110 asserts), the closed-form volumes:
  - `(1000-16π)·15` (:151, :238);
  - 6000 (:247) and 1000 (:304);
  - `(82²-1600)·3` (:366) and `(900-196)·3` (:371);
  - `(240-8π)·5` (:422, :810);
  - 896π (:511, :521);
  - 4000/3 (:636), 4000 (:681), 800 (:717), 1000/6 (:766), 44 (:856), 1000 (:939);
  - 1068π (:1026).

  Elsewhere:
  - Reduction's invariants: a planar grid keeps its area and boundary (:1002), an interior fan
    keeps its boundary (:1022), a tilted grid keeps its plane (:1063), and normal seams are kept
    (:1079, :1092).
  - `O/faceted.rs:173` checks an exact volume.
  - The STL round trip checks a true volume (`IO/lib.rs:2296`).
- **Pin output only.**
  - Face counts: 9, 6, 1606, 8, 7, 18, `33·8` (:236-855);
  - ring sizes (:191);
  - fit segment counts (:249, :251);
  - `face_list().len() < N` bounds;
  - the gently curved scan's count (`K/mesh_reduce.rs:1116`).

  A face count follows from the fit's choices, so scx re-derives each one from the recipe (a
  slotted plate has 9 faces by construction) or drops it.

### 3.4 Perf traps (READ)

- Every side vertex is tested against every boundary segment, O(V·S), capped at 32M
  (`mod.rs:549-564`).
- `certify_nesting` runs pairwise planar Booleans, O(L²) (:627-690).
- Refits on growing runs are O(n²) (`mod.rs:850-864`, `curves.rs:233-265`). `straight_corners`
  copies and retains, which is O(n²) (:752-771).
- `parts.rs` recomputes the axes and epsilon at every recursion level and unions B-reps at each.
- Reduction runs `Vec::position` on incident lists and recomputes the star for each candidate.
- The 3MF welder runs up to 8 passes, each rebuilding its half-edge map.

### 3.5 Geometry it needs

- **Planar regions, the prism over several regions (MK14, built) and planar Booleans (BO17,
  built).**
- **The n-ary union (BO11, built)** for shoulder parts.
- **A constrained Delaunay triangulation.** `scx-tess/src/cdt.rs` exists but exposes no `pub fn`
  (READ). ME5 makes one entry public or uses MK14's planar faces for caps.
- **Exact 3-D orientation.** `scx-num/src/predicates.rs` has `orient2d`, `orient2d_exact` and
  `incircle` but no `orient3d` (READ). ME1 adds it (Shewchuk's adaptive predicate, a published
  method).
- **The box tree** (`scx-algo/src/box_tree.rs`) for reduction's guard and for the distance proof.
- **Mass** (`scx-mass`) for the exact faceted volume. **No external crates:** layers.txt allows
  only the standard library in libraries (READ: its `[external]` list is empty). This rules out
  spade, a zip reader and an XML parser (Q7).

### 3.6 Proposed shape (JUDGED)

```rust
pub struct TriMesh { positions: Vec<Point3>, triangles: Vec<[VertexId; 3]> }   // checked on build
pub fn weld(soup: &[[Point3; 3]], doc: &Document) -> Result<TriMesh, MeshError>;  // grid at the resolution
pub fn reconstruct(mesh: &TriMesh, fit: Fit, cx: &mut Cx<'_>) -> Result<Made<Reconstructed>, MeshError>;
pub fn faceted(mesh: &TriMesh, cx: &mut Cx<'_>) -> Result<Made<FacetedFaces>, MeshError>;
pub fn faceted_volume(body: &Brep) -> Result<f64, MeshError>;     // Refused(NotFaceted { face })
pub fn reduce(mesh: &TriMesh, target: Target, cx: &mut Cx<'_>) -> Result<Reduced, MeshError>;
pub mod stl { pub fn read(bytes: &[u8]) -> Result<Vec<[Point3; 3]>, StlError>; pub fn write(..) -> Vec<u8>; }

pub struct Fit { pub deviation: Length }        // R13: a request, at least the resolution
pub enum Form { Extrusion { axis: Vec3 }, Parts { pieces: usize }, Faceted }  // R14: which form won
pub struct Reconstructed { pub form: Form, pub faces: Vec<FaceSource> }      // each face's triangles
pub struct Reduced { pub mesh: TriMesh, pub deviation: Length, pub reached: usize }  // measured, two-sided
pub enum MeshError {
    Refused(MeshRefusal),     // NonManifoldEdge { a, b }, OpenEdge { a, b }, Winding { triangle },
                              // DeviationBelowResolution, NotFaceted { face }, BadFacet { index }
    Unsupported(MeshCause),
    Defect(MeshDefect),
}
```

- **Recognition (R14).** `reconstruct` tries the forms in a stated order: extrusion, then parts,
  then faceted. Each form is a decidable predicate with a proof. "Not this form" is a typed
  `NotRecognised { why }` that moves on. Any error stops the operation; no string is matched.
- **Acceptance (R13).** Every form is accepted by a two-sided distance bound in closed form: from
  each vertex to the nearest face, and from each face to the mesh. For lines, arcs, planes and
  cylinders against a polyline or a triangle, each distance has a closed form. The volume test is
  dropped. The face count follows from the form, so a slotted plate is 9 faces by construction.
- **Caps (R6).** Every cap becomes budget: work counts charge `Budget` and poll `Stop`.
  - The pin's caps that downgrade are not ported.
  - When the budget runs out, the operation stops with `Stop::Exhausted`; it never takes a cheaper
    form.
  - The fixed per-operation limits are ported as fixed (01 §5.2): parts depth and attempts, and
    `MAX_TRIANGLES` as a stated refusal size.
- **Faceted.** Built exactly from the mesh's own vertices. A triangle joins a face when its
  vertices are coplanar within coincidence. Cavities are assigned by exact winding (`orient3d`).
- **Reduction.** It keeps the pin's quadrics and guards, and moves the cancel closure to `Stop`.
  It reports its measured deviation, a two-sided distance from the removed vertices to the result
  over the box tree. That is new work; §7.2 counts it and Q11 rules on it.
- **STL** reads and writes with typed refusals for each bad facet and for a wrong count. Widening
  from f32 to f64 is exact. The binary writer refuses more than `u32::MAX` triangles.

## 4. `scx-sheetmetal`

### 4.1 What the pin does (READ)

- **Size.** `D/` and `K/develop.rs` are 10,457 lines. About 7,170 are non-test, and `layout.rs`
  alone is 2,940 of those. `O/develop.rs` (649) wraps the kernel thinly. Around it sit the record
  twin (520), the record converter (622), the kernel-api trait (382) and the app routes (830).
- **What a sheet is.**
  - The kernel does not recognise a body as sheet metal. The app builds a `Sheet { thickness,
    k_factor, panels, joints, corners, cuts }`, in `crates/doc/src/sheet_surface_convert.rs`
    (4,968) and `midsurface.rs` (2,641).
  - Each panel has a surface (`Plane`, `Cylinder { radius, material_inward }` or `Cone {
    half_angle, material_inward }`) and a region in that surface's parameters. Free-form panels
    cannot be expressed.
  - Joints are `Bend`, `Seam` or `Rip`.
- **Develop** (`D/layout.rs:124`):
  1. Lay the panels out by a BFS over bends and seams (`lay_out`, :407-456). The root is the panel
     with the most material (:393-402). Pieces with anchors go first and the others left to right.
  2. Bend allowance is `θ(R + K·T)` and setback per datum (`sheet.rs:346-366`). The anchor offset
     is the allowance less twice the setback (`layout.rs:101-109`).
  3. Charts (`chart.rs:39-131`):
     - a plane is unchanged;
     - a cylinder rolls affinely, and its arcs become exact conics;
     - a cone goes polar. Its rulings and circles map exactly; any other line becomes an
       Archimedean spiral, followed by Hermite cubics within `CHORD_TOL=1e-4` with the bound
       `h⁴/384·|c⁗|`. Any other curve on a cone becomes chords.
  4. Bend zones are carried by a `BendMap` with proved derivative bounds (:2096-2180). Outline zone
     ends are followed by proved Hermite pieces.
  5. Torn ends: breaks by 64 samples and 60 bisections, then a spline tried on 1..=16 spans and
     accepted at 65 samples (:2011-2082, :2618-2651).
  6. Rips: an exact offset on a plane with an even cut. Otherwise points are offset in the surface
     metric and passed through `curve_through`, a clamped cubic spline with no check (:718-804,
     :1676).
  7. Crossings: line/line in closed form, line/curve by Bernstein roots, curve/curve by hull
     subdivision, each with 20 Newton steps (:1323-1644).
  8. A closed ring of bends is reported in `Development.loops` as a mismatch, not refused
     (`flat.rs:91-102`).
- **Fold** (`D/fold.rs`): a BFS from the roots. `Bent::point`, `wrapped` and `unwrapped` are
  inverses (:104-158). The metric and tangent are in closed form (:477-511).
- **Hermite** (`D/hermite.rs`, SolidCraft #9245):
  - It proves cubic following of a curve carried by a map. The curve's derivatives are bounded to
    the fourth and combined with the map's by Faà di Bruno.
  - The remainder is `h⁴/384·f⁗·(1+64ε)`. Steps are halved on an explicit stack, up to `1<<14`
    pieces.
- **Beads** (`D/bead.rs`): a trapezoid with fillets on one planar panel, described as 26 faces of
  extruded and planar surfaces for the app to build. Creases are traced by cubic chains checked at
  3 samples per piece, up to 512 pieces (:644-704).
- **Contour** (`D/contour.rs`, #6790) offsets lines and arcs exactly, with closed-form corner meets
  and typed refusals.
- **Rule limits.** `MAX_PANELS=10,000` and `MAX_JOINTS=20,000` refuse ("never a truncation",
  `refusal.rs:27-28`).

### 4.2 Idiom hazards (READ)

- **Fixed roll K.** `ROLL_K = 0.5` (`D/chart.rs:35`) develops every roll and cone at mid-thickness,
  not at the sheet's `k_factor`. The rationale is DIN 6935, at :29-34. It is a design decision
  hidden in a constant (Q9).
- **Sampled acceptance.**
  - The torn-end spline (65 samples, in a span retry 1..=16, `layout.rs:2623`) and the torn-end
    breaks (64 samples).
  - Bead creases (3 samples per piece) with a loosened band: accepted silently anywhere between
    `CREASE_TOL=1e-7` and `CREASE_REFUSED=1e-4` (`bead.rs:680-695`).
  - `closest_param` (64 samples plus Newton, `seg.rs:340-401`).
  - `curve_through` (no check).
  - Chords on cones.
- **Wrong answers in place of refusals.**
  - `panel_across` returns 0.0 for curved panels, "not measured yet" (`layout.rs:2907-2911`).
  - `outline_end` returns a straight line when there is no `BendMap` or the carry is off
    (:2206-2217). `torn` returns straight when `normal.x ≈ 0` (:2026-2028).
  - `corner_cut` returning `None` drops a relief silently (:2715-2716, `filter_map` at :365-369).
- **Caps that truncate.** The roots and span crossings return midpoints at `ROOT_HALVINGS=60`,
  `ROOT_PIECES=4096` and `CROSSING_PAIRS=4096` (:1557-1559, :1629).
- **Fallback chain.** `join` tries a crossing, then carrying a forward, then carrying b back, then
  both, then a step line (:1195-1287).
- **Swallows.** 45 in non-test code:
  - `followed.get(j).copied().unwrap_or(false)` (:310);
  - `checked_rem(..).unwrap_or(0)` (:1063, :1075);
  - `unwrap_or(Vec2::ZERO)` in `clamped_rates` (:2668-2692);
  - `fold.rs:205, :229`, `unwrap_or(0.0)`.
- **Out-params.** `lay_out(&mut placements, &mut followed)` (:407); `add_zone(out: &mut
  Development)` (:1714); `seg(.., out: &mut Vec<Seg2>)` (`chart.rs:177`).
- **Bools.**
  - `join(.., twice: bool)` (:1195);
  - `carried(.., on_b: bool, ..)` (:2302);
  - `offset_contour(.., flip: bool, ..)`;
  - `mirror: bool` (`bead.rs:491`);
  - the fields `toward_material` and `material_inward`.
- **Bare indices.** Panels and joints are `usize`. `unrelieved` is an unnamed `(usize, usize,
  f64)` (`flat.rs:38`). `crossings` returns `(usize, f64, usize, f64, Vec2)` (`O/develop.rs:70`).
- **Literals.** 83 below 1e-2 in non-test code. Some are named (`layout.rs:27-43, :952-979`). Some
  are unnamed: `1e-12`, `1e-15`, `1e-13`, `1e-300` (:1333), a probe of `1e-4` (:2376), and factors
  such as `RIP_TOL·10` (:1092).
- **No String errors in the kernel and no globals** (READ). The String errors are at the app edge
  (`sheet_surface_convert.rs:2419`, `e.to_string()`). `develop(..).ok()?` and `fold(..).ok()?` are
  swallowed in the app (`sheet_surface_features.rs:3229-3230`).

### 4.3 Truths and tests (READ)

- **Truth.** `D/tests.rs` (36 tests) is headed "graded against closed forms: bend deductions,
  neutral lengths, sectors, folds and their inverses" (:1-2). By name these grade against truth:
  - an L bracket's bend deduction (:184) and its fold square (:788);
  - a hem's tangent anchors (:266);
  - a roll through its neutral surface (:570);
  - a cone to a sector at neutral radii (:617);
  - a hole in a roll as an exact ellipse (:712);
  - a ring of bends closing in space (:971);
  - a corner relief centred at the bends' crossing (:1110);
  - a rip along a known arc (:1371);
  - the folded-to-flat round trip (:1454).

  In the module files:
  - `fold.rs:533` (the metric's closed form);
  - `hermite.rs:475, :554`;
  - `chart.rs:355` (a line across a cone to its spiral);
  - `layout.rs:3087, :3122` (crossings);
  - refusal tests (`tests.rs:397-1824`, `chart.rs:387`, `bead_tests.rs:246`);
  - beads: footprint (`bead_tests.rs:73`) and flank angle (:383).
- **Property or pin output.**
  - `slit.rs:121` ("as the application cut it");
  - `O/develop.rs:574` (the ops slit equals the kernel's, a self-comparison);
  - by name, the torn-end, rip and free-end layout tests (:293-1765);
  - the bead's 26 faces (:104).
- **No truth test for the sampled paths:** `curve_through`'s accuracy, the crease band and the
  midpoint caps (READ, by absence). SH4 and SH6 add them.

### 4.4 Perf traps (READ)

- `crossings` is all pairs, O(n·m), plus a duplicate scan per hit (:1325-1343).
- `cut_by_rips` runs `closest_param` (64 samples plus Newton) for every segment.
- The torn-end spline evaluates up to 16 × 65 points, after 64 × 60.
- `most_material` recomputes areas in its loops, O(P²) (:220, :237). `corner_cut` scans the zones
  linearly (:2704).

### 4.5 Geometry it needs

- **Planes, cylinders and cones** with closed-form charts, metric and tangent (in the crate). Rigid
  motions in 2-D and 3-D (`scx-num`).
- **2-D curves.** Lines, arcs, conics, cubics and Béziers, with lengths, splits, closest points,
  areas and orientation. `scx-planar`'s `Segment` has `Line`, `Arc` and `Circle` only (READ,
  `segment.rs:14-39`). The other kinds are the crate's own until a second caller needs them in
  `scx-planar` (Q10).
- **Bernstein roots** (`scx-algo/src/bernstein.rs`) and Krawczyk (`krawczyk.rs`) for crossings and
  torn-end breaks. Both exist.
- **No Booleans, SSI, stitching or NURBS surfaces.** The caller joins the flat pieces with planar
  Booleans (`K/develop.rs:19-20`), which is BO17, built. Everything can start now.

### 4.6 Proposed shape (JUDGED)

```rust
pub struct Sheet { thickness: Length, rule: BendRule, roll: RollNeutral, panels: Vec<Panel>, joints: Vec<Joint>, .. }
pub struct PanelId(u32); pub struct JointId(u32);                   // no bare usize
pub enum Material { Inside, Outside }                                // replaces material_inward: bool
pub struct RollNeutral { pub k: f64 }                                // Q9: default 0.5, stated, not hidden
pub fn develop(sheet: &Sheet, anchors: &[(PanelId, Rigid2)], cx: &mut Cx<'_>) -> Result<Development, SheetError>;
pub fn fold(sheet: &Sheet, dev: &Development, roots: &[Rigid3]) -> Result<Fold, SheetError>;
pub fn crossings(a: &[Seg2], b: &[Seg2], cx: &mut Cx<'_>) -> Result<Vec<Crossing>, SheetError>;  // named fields
pub fn offset_contour(segs: &[Seg2], by: Offset, side: Side, ..) -> Result<Vec<Seg2>, ContourRefusal>;
pub enum SheetError { Refused(Refusal), Unsupported(SheetCause), Defect(SheetDefect) }   // the pin's Refusal, kept
```

- **Refusals.** The pin's typed refusals are kept as they are (R15). `Refusal` stays `Copy`, and
  the user-facing words stay in the app.
- **Proofs instead of samples.** Every carried or followed curve goes through the Hermite proof:
  the torn-end ends, rips off planes (`curve_through`), bead creases, and any curve on a cone. Each
  is `Proven` with its bound, or `Unproven` with the bound reached within the fixed per-operation
  piece limit (R6, R10).
  - The span retry and the crease band are not ported.
  - Torn-end breaks are found by Krawczyk on the zone-end function, not by 64 samples.
- **Choice before building.** `join` picks its case by a predicate on the two ends: they cross;
  one reaches the other; neither reaches. Each case is built exactly, and none is a fallback for
  another (R5).
- **Caps (R6).** Crossing caps charge `Budget`. At the fixed limit the answer is `Unproven` with
  the interval that remains, never a midpoint.
- **No wrong answers.** `panel_across` on a curved panel is `Unsupported(CurvedAcross)` until
  measured. A relief that cannot be cut is a refusal naming the corner, never a dropped relief.
- **Out-params.** They become return values: `Development` is built by value, and `chart` returns
  its segments.
- **Fold.** `fold` keeps its placements answer. Building the folded solid from a development is a
  `scx-make` composition (planar panels as prisms, bends as cylinder walls). It is outside step 8's
  scope until the app asks for it in the kernel (Q8).

## 5. `scx-taper`

### 5.1 What the pin does (READ)

- **Size.** 5,726 lines in four files, 4,664 of them non-test. `local_operation.rs` is a dependency
  (§2), not taper code. 01's 773-line figure counted only part of `draft.rs`.
- **Two capabilities share the name:**
  - **Face draft** moves existing faces of a body by an angle about a neutral plane
    (`O/offset.rs:723`, `draft(body, order, faces, neutral_origin, neutral_normal, pull, angle)`).
  - **Tapered extrusion** builds a new body with drafted walls (`O/sweep.rs:817`, `extrude(..,
    draft, corner, cap: bool)`).
- **Face draft on planes** (`K/offset/draft.rs:317-373`; #2485, #2488):
  - The face turns about the hinge where its plane meets the neutral plane, with direction `n×N`.
  - The angle comes from Rodrigues with `sin φ = sin θ / sin α`.
  - The hinge's conditioning and its lean side are proved in rounded intervals (`HINGE_CONDITION =
    1/1048576`, :98).
  - The header says the old hinge (the face's internal point, axis `n×pull`) is wrong for an
    oblique pull (:1-56). smlib still uses the old hinge (`SL/core/offset.rs:458-480`).
- **Face draft on cones and cylinders** (:380-670): NURBS control points are moved radially, with
  `R(h) = R0 + h·tan(atan t − sθ)`. The pin or hole sense comes from `net_sense` (:416). The result
  is certified again with `lies_on`. A pin narrows and a hole widens (test :1441).
- **The face rebuild goes through `local_operation`** (§2.1). `drafted_through` checks 17 points per
  edge for holes broken out by the new wall (#19686, :1087-1125). `largest_clear_angle` names the
  largest angle that would work, computed in plain doubles (#20767, :928, doc :920).
- **Tapered extrusion** (`PC/p2/taper.rs:494-625`; WR-662, UB-112, #2756, WR-521, #22149):
  1. Offset the planar composite by `height·tan(angle)`.
  2. Make a ruled surface from each offset curve to its generator (`PC/p3/ruled.rs:69`).
  3. Stitch the faces and add caps.
  4. Refuse corners whose walls cross before the full height (`walls_meet`, #18452, 100 halvings).
- **Exact walls** (`curvature_keeping_walls`, `taper_walls.rs:2218`; WR-722, #16639, #17265,
  WR-571): plane and cone walls, conic seams and rational quartic pcurves. Closing events (apex or
  ridge) are found by 64 section steps and 100 halvings (:1577-1580). A circle past its centre
  builds the cone to its apex (:2265, #22149).
- **Fallback** (`surface_intersection_method`, :741): untrimmed offsets, `piecewise_merge`, delete
  the extraneous faces, union. The face count grows quadratically (#2756).

### 5.2 Idiom hazards (READ)

- **The sign of the angle is dropped.** `PC/p2/taper.rs:365` takes `draft_angle_deg.abs()`. The
  angle crosses three unit changes: radians in ops, degrees at `O/sweep.rs:148`, and radians again
  in the kernel.
- **Swallows.**
  - `draft.rs:946`, `Err(_) => return Ok(None)`;
  - `draft.rs:555`, any status error becomes `ConeCloses`;
  - `taper.rs:573, :790`, `Err(_) => {}`;
  - `taper.rs:634, :656`, cap failures `_ => {}`;
  - `taper_walls.rs:877-881`, `.ok()`;
  - `taper_walls.rs:980`, "GetEnds' status is ignored";
  - `O/offset.rs:771`, `drafted_through(..).ok().flatten()`;
  - `local_operation.rs:1550, :1736, :1756, :1858`.
- **Out-params.**
  - `create_taper_extrude(.., normal: &mut Vec3)` (`taper.rs:201`);
  - `ruled_surface_from_offset(.., generators: &mut [BSplineCurve], unmarried: &mut [bool],
    missing_faces: &mut bool, offset_curve: &mut BSplineCurve)` (`ruled.rs:69`).
- **Integer modes and bools.**
  - `end_caps: i32` with modes 0-3 (`taper.rs:186-201`);
  - `cap_ends: i32`, `corner_type: bool`, `fillet_corner: bool` (`K/sweep/api_brep.rs`);
  - `cap: bool` (`O/sweep.rs:817`);
  - `outward: bool` (`draft.rs:580, :678`);
  - `sense` and `lean` as f64 holding ±1 (:380).
- **A unit bug.** `ruled.rs:230` compares a squared distance with a linear tolerance:
  `(*p-*q).length_squared() < tol`.
- **Literals.**
  - `approx_tol = 0.001·tol` and `same_point_tol = 10·approx` (`taper.rs:300-301`);
  - a Z snap at 0.98 (:321);
  - `0.05*(hi-lo)+1e-3` (`taper_walls.rs:2020`);
  - ops' `DRAFT_LIMIT = PI/2 − 1e-6` against the app's `FRAC_PI_2 − 1e-3` (two limits for one
    rule).
- **Sampled.** 17 points per edge (`draft.rs:1087`) and 64 section steps (`taper_walls.rs:1577`). A
  wall that closes and reopens between two steps is missed.
- **Duplicated layers.** The smlib plane tilt, the app's corner preview (`A/draft_corners.rs`),
  smlib's sweep bypassing ops (`SL/core/sweep.rs:286`), and the app building the foot itself
  (`A/smlib_sweeps.rs:761-809`).
- **A mesh deciding a model operation.** `faces_under` picks faces from mesh triangles
  (`A/offset_backend.rs:302`).
- **A panic boundary.** `catch_unwind` in `local_operation` (:590).

### 5.3 Truths and tests (READ)

- **Truth.**
  - All 19 `draft.rs` tests (:1299-1882) compare against closed-form planes and cones and check
    that certifying again gives 0.
  - `T/taper_profile_line_keeps_its_nurb.rs` checks the frustum's closed form (:80, :85).
  - `T/fork_3ae7bfa_drafted_cone_wall.rs` checks closed-form volumes (:125-529).
  - `T/issue_1449_taper_corner_rules.rs` checks a triangle's apex at the incentre with volume 2
    (:215-216), a ridge volume (:240), a quarter disc (:322) and a rectangle (:340).
- **Pin output.** `assert_rel(v, 6555.9139, 1e-7)` (`issue_1449:396`, `issue_479:42`), face counts
  14 and 5, and the goldens units. TA2 derives 6555.9139 from the profile's closed form, or drops
  it.
- **Mixed.** `hang_taper_extrude_past_centre.rs` (11, one ignored at ~100 s), `wr_571`, `issue_1776`,
  `wr_645`, `issue_968`, `issue_2878` and ops `sweep.rs`.

### 5.4 Perf traps (READ)

- `walls_meet` bisects 100 times and recomputes the whole composite offset at each step
  (`taper.rs:701-714`).
- 64 section steps × 100 halvings per wall per event (`taper_walls.rs:1523-1766`).
- The fallback's face deletions grow quadratically (#2756).
- The face draft rebuilds every face through the extended offset on a clone and checks standing
  twice. `largest_clear_angle` loops over every face and vertex. `drafted_through` classifies 17
  points per edge.

### 5.5 Geometry it needs

- **An exact planar offset of line and arc regions with events** (TA1, new). `scx-planar` has no
  offset (READ). Events have closed forms:
  - a line's offset moves linearly with height;
  - an arc's radius reaches zero at `h = r / tan θ`;
  - line-line, line-arc and arc-arc events are linear or quadratic in `h`.

  The closing heights are therefore roots of known polynomials, not samples.
- **Mitre conics between walls.** MK5's mitre conics exist. **Caps:** MK14, built.
- **For general curves**, the drafted wall `S(t, z) = C(t) + z·(k + tan θ · n(t))` needs the
  planar offset of a curve as a procedural kind. That waits on PK2 (or its curve twin), and the
  pcurves on FT5.
- **For the face draft:** LO3's face replacement, rounded intervals (`scx-num`), and BO14's section
  (built) for "the new wall breaks through a hole".

### 5.6 Proposed shape (JUDGED)

```rust
pub fn extrude(region: &Region, frame: &Frame, span: Span, taper: Taper, doc: &Document) -> Result<Made<TaperFaces>, TaperError>;
pub fn draft_faces(body: &Brep, faces: &[FaceId], neutral: Plane, pull: Dir3, angle: Angle, cx: &mut Cx<'_>) -> Result<Done<Drafted>, TaperError>;

pub struct Taper { pub angle: Angle, pub corner: Corner }   // signed: positive opens outward
pub enum Corner { Extend, Round }                            // replaces corner_type/fillet_corner bools
pub enum TaperError {
    Refused(TaperRefusal),   // WallsMeet { at: Length, between: (EdgeId, EdgeId) }, AngleTooSteep,
                             // BreaksThrough { face, hole }, ClosesWall { face }, ConeCloses { face }
    Unsupported(TaperCause), // GeneralCurve (until PK2/FT5)
    Defect(TaperDefect),
}
```

- **Angle and ends.** The angle is a signed `num::Angle` end to end, with degrees only at the ops
  edge. The ends are the existing `Span` (MK3). There is no `end_caps` mode and no `cap` bool:
  a sheet of walls is a separate `walls` entry when a caller asks for one.
- **Tapered extrusion of line and arc profiles.**
  - The walls are planes and cones built directly (R4).
  - The seams are MK5's mitre conics.
  - The closing events come from TA1's closed-form roots, isolated by Krawczyk where they are
    quadratic (no section steps).
  - A wall closing past its apex is a cone to its apex, as #22149 does.
  - Walls that meet before the full height are `Refused(WallsMeet { at })`, with the exact height.
  - There is no fallback method (R2).
- **Face draft.**
  - The pin's hinge proof is ported.
  - A drafted plane is a plane and a drafted cone a cone, built in closed form; the control-point
    moves and `DraftDefinition` are not ported.
  - The face rebuild is LO3's `replace_faces`.
  - "Breaks through a hole" is decided by BO14's exact section of the new wall with the hole's
    faces, not by 17 points.
  - `largest_clear_angle` becomes a remedy payload with a certified lower bound, or is dropped
    (Q12).
- **Corner rule.** TA1's corner rule is the single source. The app's preview calls it rather than
  copying it.

## 6. Task table

Model: Opus where a correctness argument is the work (a proof, a certificate, an exact event solve,
a core others build on). Sonnet where the work is porting tests, mapping or plumbing. "Edges" names
each new Cargo dependency; each must be legal under layers.txt after LY3.

| Id | Crate | Work | Needs | Edges | Model |
|---|---|---|---|---|---|
| LY3 | layers | layers.txt: `scx-local`, `scx-taper`, `scx-mesh`, `scx-sheetmetal` after `scx-repair` (taper after local, Q2). 01's rows are amended in the same branch: local (adds surface, ssi; drops nothing), taper (adds local; 5,726 pin lines), mesh (adds planar, boolean through make), sheetmetal (adds planar, algo); line counts from §0 | — | — | Sonnet |
| LO1 | surface | `extend`: an analytic surface's face domain widened (exact); a procedural kind carries its definition; a B-spline surface continued by its end spans' own polynomial pieces (exact, no fit); `Continuity` is reported, not requested | — | — | Sonnet |
| LO2 | local | `remove_faces`: faces removed with the gap left open, over `Draft::remove_face`; a solid becomes a sheet; `Done` names the open edges; port `A/surfaces.rs:2355` | LY3 | local → brep | Sonnet |
| LO3 | local | `replace_faces`, the core (R11, R12): neighbours extended (LO1), new edges and vertices from the SSI, ordered by geometry, one Draft, BR11's heal on touched faces, the result contract; refusals `ConePastApex`, `SeamOpens`, `ClosesBand`, `GapDoesNotClose`; no rollback, no `catch_unwind`, no editing flag; analytic now | LO1; tangent meets SM6b; NURBS pcurves FT5, FT6 | local → ssi, surface | Opus |
| LO4 | local | `move_faces` by `Motion` over LO3; offsets in closed form; faces next to a blend refused (`TouchesBlend`, Q1); port `local_operation.rs:4017, :4042` volumes | LO3; NURBS offsets PK2 | — | Sonnet |
| LO5 | local | `delete_faces` with heal over LO3: the gap closed by the neighbours' extensions, decided by predicate; ring grooves, round junctions and planar neighbours are instances; a heal crossing other faces built through BO12's merge and select (Q3) | LO3, BO12 (built) | local → boolean (through make) | Opus |
| LO6 | local | `fillets(&Brep)`: chains of cylinder, cone and torus faces tangent to both neighbours by exact predicates and recorded blend sections; `remove_fillets` = LO5 over a chain, rings as chains whose ends meet; the first truth tests of fillet removal (the box corner restored) | LO5 | local → bodyq (continuity) | Opus |
| LO7 | local | `untrim` with `Untrim` and `Holes` by loop id; one Draft, no copy; kept holes rebuilt with exact pcurves on analytic surfaces; port `O/untrim/tests.rs` truths | LY3; NURBS holes FT5 | local → make (MK15) | Sonnet |
| LO8 | local | `extend_sheet` with `Continuation`: plane trims grown exactly for line and arc edges, neighbours along their end tangents, surfaces through LO1, sides through the same core; picks by id; port `trim_extend.rs:847-848` and the `extend_*` tests asserting geometry | LO1; spline edges PK2, FT5 | — | Opus |
| LO9 | local | `dome`: `dome.rs` ported nearly verbatim (exact rational cap, star proof with a fixed limit and `Unproven`), joined by known topology; `DomeShape`; port `O/dome_tests.rs` | LY3 | local → nurbs-surface | Sonnet |
| LO10 | local, difftest | Classify the unclassified local tests (§2.3); the local family in difftest by outcome: volumes, kept-face counts from `changes`, the contract; run twice and compared by bits | LO2 (grows with each row) | — | Sonnet |
| ME1 | mesh, num | `TriMesh`, `weld` at the resolution (sorted grid, deterministic), the manifold check with typed refusals; `orient3d` and `orient3d_exact` in `scx-num` (Shewchuk's adaptive method) | LY3 | mesh → tess, mass | Sonnet |
| ME2 | mesh | `faceted`: the faceted body from the mesh's own vertices, coplanar by coincidence, cavities by exact winding; a two-sided distance check | ME1 | — | Opus |
| ME3 | mesh | `faceted_volume(&Brep)`: the exact polygonal sum; `Refused(NotFaceted { face })`, not `Ok(None)`; port `O/faceted.rs:173, :189` | LY3 | mesh → mass | Sonnet |
| ME4 | mesh | Extrusion recognition: axes by area, the straight-extrusion predicate, loops fitted by lines and arcs with a per-point closed-form distance proof (R13), the prism by MK14; `NotRecognised` typed; budgets in place of the 8M/32M/16M/4M caps | ME1, MK14 (built) | mesh → make | Opus |
| ME5 | mesh | Shoulder parts: cut planes, halves capped (a public CDT entry in `scx-tess` or MK14 faces), recursion with fixed depth and attempts, pieces joined by BO11; each part's distance proof | ME4, BO11 (built) | — | Opus |
| ME6 | mesh | `reconstruct`: the stated recognition order (R14), `Form` and per-face triangle sources in the result, the `Fit` request checked against the resolution; port `MR/tests.rs` volumes and re-derive or drop the face counts | ME2, ME5 | — | Sonnet |
| ME7 | mesh | `reduce`: quadrics and guards ported, `orient3d` and the box tree, `Budget`/`Stop` in place of the cancel closure, the measured two-sided deviation in `Reduced` (Q11); port the invariant tests | ME1 | mesh → algo | Opus |
| ME8 | mesh | `stl::read`, `stl::write`: binary and ASCII, typed refusal per bad facet and for a wrong count, exact widening, refuse more than `u32::MAX`; port `IO/lib.rs:2296`'s round-trip volume | ME1 | — | Sonnet |
| ME9 | mesh | 3MF read and write within std-only libraries (Q7): the core model subset, a stored zip and an RFC 1951 inflate if ruled in; typed errors, no partial model on a parse error | ME1, Q7 | — | Sonnet |
| ME10 | mesh, difftest | The mesh family by outcome: round trips (body → tess → reconstruct → volume within the fit; STL write → read bit-equal), the pin's closed forms, run twice by bits | ME6, ME8 | — | Sonnet |
| SH1 | sheetmetal | `Sheet` with `PanelId`, `JointId`, `Material`, `BendRule`, `RollNeutral` (Q9); the pin's typed refusals; rule checks | LY3 | sheetmetal → planar, algo | Sonnet |
| SH2 | sheetmetal | Charts (plane, roll, cone) and the Hermite proof ported; every curve on a cone through the proof (no chords); 2-D segment kinds and measures (Q10) | SH1 | — | Opus |
| SH3 | sheetmetal | `develop` core: layout BFS, allowance and setback, anchors, bend zones by `BendMap`, ring mismatches; `Development` by value (no out-params); port the closed-form tests | SH2 | — | Opus |
| SH4 | sheetmetal | Rips, reliefs, torn ends and crossings: torn-end breaks by Krawczyk, ends by the Hermite proof, `curve_through` certified or `Unproven`, `join` by predicate, crossing caps as budget; refusals in place of dropped reliefs and `panel_across`'s zero | SH3 | — | Opus |
| SH5 | sheetmetal | `fold`: placements, the inverse pair, typed roots; port `tests.rs:788, :854, :919, :971, :1454` | SH3 | — | Sonnet |
| SH6 | sheetmetal | `offset_contour` (exact, `Side` not `flip`), beads (creases by the Hermite proof; no crease band), `tear_slit`, `same_circle`; port `bead_tests.rs:73, :383` | SH2 | — | Sonnet |
| SH7 | sheetmetal, difftest | The sheet-metal family by outcome: flat lengths and areas against closed forms, fold ∘ develop round trips, run twice by bits | SH4, SH5 | — | Sonnet |
| TA1 | planar | `offset` of line and arc regions with exact events (closed-form roots, Krawczyk for quadratics), the corner rule (`Corner`) as the single source | LY3 | — | Opus |
| TA2 | taper | `extrude` with `Taper` for line and arc profiles: plane and cone walls, MK5's mitre conics, events from TA1, cones to their apex, `WallsMeet` at the exact height; port the closed-form taper tests, derive 6555.9139 | TA1, MK5 (built), MK14 (built) | taper → make | Opus |
| TA3 | taper | General profile curves on the drafted-wall procedural kind | TA2; PK2, FT5 | — | Opus |
| TA4 | taper | `draft_faces`: the hinge proof ported, planes and cones in closed form, rebuilt through LO3, break-through by BO14's section; refusal remedy per Q12; port the 19 `draft.rs` tests | LO3, BO14 (built) | taper → local | Opus |
| TA5 | taper, difftest | The taper family by outcome: volumes, kept-face counts, the contract; the ops draft cases (`O/offset/tests.rs:2606-3181`) as outcome checks | TA2, TA4 | — | Sonnet |

33 rows.

### 6.1 Graph and critical path

```
LY3 (first: before any step-8 crate is created)
LO1 ──┬─> LO3 ──┬─> LO4 (PK2 for NURBS)
      │         ├─> LO5 ──> LO6
      │         └─> TA4 (BO14)
      └─> LO8 (PK2, FT5 for splines)
LO2, LO7 (FT5 for NURBS holes), LO9 alone;  LO10 grows with LO2..LO9
ME1 ──┬─> ME2 ──────────┐
      ├─> ME4 ──> ME5 ──┴─> ME6 ──┐
      ├─> ME7                     ├─> ME10
      ├─> ME8 ────────────────────┘
      └─> ME9 (Q7)
ME3 alone
SH1 ──> SH2 ──┬─> SH3 ──┬─> SH4 ──┐
              │         └─> SH5 ──┴─> SH7
              └─> SH6
TA1 ──> TA2 ──┬─> TA3 (PK2, FT5)
              └─> TA5 <── TA4
```

- **Can start now (9 rows):** LY3 (first), then LO1, LO2, LO7 (analytic), LO9, ME1, ME3, SH1 and
  TA1. Checked against main:
  - `Draft::remove_face` exists (`scx-brep/src/draft.rs:407`);
  - BR11's heal exists (`draft/heal.rs:419-875`);
  - MK14 and MK5 are built;
  - `scx-algo` has the Bernstein hull and Krawczyk;
  - `scx-nurbs-surface` has rational surfaces.
- **Startable once a step-8 row lands:** LO3, LO4 (analytic), LO5, LO6, LO8 (lines and arcs),
  LO10, ME2, ME4-ME8, ME10, SH2-SH7, TA2, TA4 and TA5.
- **Waits on built step-7 rows only:** LO5 on BO12; ME4 on MK14; ME5 on BO11; TA2 on MK5 and MK14;
  TA4 on BO14. All of these are built.
- **Waits on step 5:**
  - LO3's NURBS pcurves on FT5 and FT6;
  - LO4's NURBS offsets on PK2;
  - LO7's NURBS holes on FT5;
  - LO8's spline edges on PK2 and FT5;
  - TA3 on PK2 and FT5.
- **Waits on the SSI:** LO3's tangent meets (a fillet's neighbours meeting tangentially at a
  degenerate end) on SM6b.
- **Waits on a ruling:** ME9 on Q7.
- **The critical path to "done when"** is LO1 → LO3 → LO5 → LO6, with TA4 hanging off LO3. Mesh,
  sheet metal and the tapered extrusion are each shorter and run beside it.

### 6.2 Amendments to 01 in LY3's branch (proposed)

LY3 changes four rows of 01's crate table (`docs/01-architecture.md:105-108`):

- `scx-local`: adds move faces' boundary (no reblend, Q1). Depends on make and mass; surface, ssi
  and boolean are legal through the layer order and are stated.
- `scx-mesh`: adds "reconstruction accepted by a distance proof; STL; 3MF per Q7". Depends on make,
  tess and mass.
- `scx-sheetmetal`: depends on make, planar and algo.
- `scx-taper`: "tapered extrusion and face draft". Depends on make and local (Q2). Its line count
  becomes 5,726.

## 7. Truth tests per task, and the work each change must count

### 7.1 Per task

| Task | Truth tests (closed form, property, oracle or invariant) | Pin tests to port as specs |
|---|---|---|
| LO1 | an extended plane, cylinder, cone, sphere and torus evaluate on their closed forms past the old domain; a B-spline's continuation equals the end span's polynomial at sampled checks and by coefficient identity | — |
| LO2 | the sheet's area is the solid's area less the removed faces'; the open edges are exactly the removed faces' boundary | `A/surfaces.rs:2355` |
| LO3 | a box face replaced by a parallel plane at distance d: volume `A·(h+d)`; a cylinder face replaced by a larger radius: the closed-form volume; the refusals leave the input unchanged (by construction: `&Brep`) | `local_operation.rs:3955, :4017, :4042, :2789-2827` |
| LO4 | a box face translated by d, a face rotated by θ about an edge (the wedge's closed form), an offset of a cylinder face | `offset_history.rs` tests asserting geometry |
| LO5 | a boss deleted restores the plate's volume and area; a pocket deleted likewise; a ring groove deleted restores the cylinder; a gap that cannot close is refused naming its faces | `A/delete_face.rs` tests that assert outcome (after LO10's classification) |
| LO6 | a box with one edge filleted at r: removing the fillet restores the box (volume, 6 faces, 12 edges); a chain around a top face; a torus corner between three fillets; `fillets` finds exactly the recipe's fillets | none: the pin has no truth test here (§2.3) |
| LO7 | untrimmed areas 400, 400 and 100π; a hole kept and a hole removed; the body unchanged elsewhere | `O/untrim/tests.rs:42-178` |
| LO8 | a plane's edge extended by d gives area `A + L·d`; the exact meets `2 + 5/3` and `4.5` | `trim_extend.rs:847-848`, `extend_plane.rs` |
| LO9 | (2/3)Ah on the box, pentagon, slot and teardrop; the half ellipsoid and the spherical cap; the refusals | `O/dome_tests.rs` (14) |
| ME1 | `orient3d` against exact rational arithmetic on random and degenerate inputs; a weld is idempotent and order-independent | — |
| ME2 | a cube's faceted body has 6 faces and volume 1000; a cube with a cavity has the difference; every vertex lies on the body | `MR/tests.rs:939` |
| ME3 | an exact polyhedral volume; a curved face refused by name | `O/faceted.rs:173, :189` |
| ME4 | a tessellated slotted plate gives `(1000-16π)·15` within the fit and 9 faces by construction; every vertex within the deviation (the proof checked independently) | `MR/tests.rs:151, :238, :247, :304, :366, :371` |
| ME5 | the stepped parts' volumes (4000/3, 4000, 800, 896π, 1068π) | `MR/tests.rs:511-1026` |
| ME6 | body → tess → reconstruct gives the body's volume within the fit, for every MK14 prism recipe; the form named | — |
| ME7 | a planar grid keeps its area, boundary and plane; seams kept; the reported deviation bounds an independent brute-force distance | `K/mesh_reduce.rs:1002-1092` |
| ME8 | write then read is bit-equal; a bad facet refused by index; the round-trip volume | `IO/lib.rs:2296` |
| ME9 | write then read gives the same mesh; a truncated file refused, never a partial model | `IO/threemf.rs` round trip (:3020) |
| SH1 | rule refusals (thickness, K) | `tests.rs` refusal cases |
| SH2 | a line across a cone flattens to its spiral within the proved bound; the quarter circle within its bound | `chart.rs:355`, `hermite.rs:475, :554` |
| SH3 | the L bracket's bend deduction, the hem's anchors, the roll at its neutral radius, the cone's sector, the ring of bends' mismatch | `tests.rs:184-971` |
| SH4 | a rip along a known arc cuts the arc; a torn end's break at its closed-form root; `curve_through` on a circle within its proved bound | `tests.rs:1110, :1371` |
| SH5 | the L bracket folds square; the roll folds onto its cylinder; folded → flat → folded is the identity within the proved bound | `tests.rs:788, :854, :919, :1454`, `fold.rs:533` |
| SH6 | a contour offset's corners at their closed-form meets; the bead's footprint and flank angle | `contour.rs` tests, `bead_tests.rs:73, :383` |
| TA1 | a square's offset at height h is the square `(a - 2h·tan θ)²`; a disc's radius reaches 0 at `r / tan θ`; a triangle's apex at its incentre | `issue_1449:215-216, :322, :340` |
| TA2 | frustum volumes (square and circular profiles), the triangle's apex volume 2, the ridge volume; a signed angle opens or closes; walls that meet refused at the exact height | `taper_profile_line_keeps_its_nurb.rs:80, :85`, `fork_3ae7bfa…:125-529`, `issue_1449` |
| TA3 | a drafted ellipse wall against the procedural kind's closed form | — |
| TA4 | a box side drafted about its bottom edge: the wedge's closed form; a cylinder drafted to the frustum's closed form; a pin narrows and a hole widens | `draft.rs:1299-1882` (19) |

### 7.2 Work counts each change reports (MEASURED by the builder, side-channel)

These follow the rule that every change carries before and after counts of the work it adds:

- LO3 and LO5: SSI calls and faces touched per operation, against the pin's whole-body
  standing and patch Booleans, on the local corpus entries.
- ME4-ME6: distance evaluations in the proof against the pin's volume integrations. ME7: box-tree
  queries for the reported deviation, as a share of the reduction's own work (Q11).
- SH4: Hermite pieces and Krawczyk steps against the pin's samples (16 × 65 and 64 × 60).
- TA2: root solves per wall against the pin's 64 × 100. TA4: section calls against 17 points per
  edge.

## 8. Open questions

**Q1. Moving faces next to a blend: where does reblend live?**

- What the pin does (READ): `offset_faces` takes the features off, moves, reblends and restores
  (`offset_faces.rs:509-1079`). Reblend needs the blend machinery (`scx-blend`, layer 10).
- Recommend: `scx-local::move_faces` does not reblend. Faces next to a blend are
  `Refused(TouchesBlend { faces })`, with the remedy to remove the fillets first (LO6) or to use
  `scx-offset`'s move. `scx-offset` (layer 11, above blend) composes remove, move and reblend.
- Against: users expect one "move face" that keeps fillets. Mitigation: the ops entry calls
  `scx-offset`'s composition once it exists. Until then the refusal names the blend faces.

**Q2. Where does the face draft live?**

- Recommend: in `scx-taper`, with a new edge `scx-taper → scx-local` (LY3 orders taper after local
  in layer 9). 01's row is amended. The face draft is a draft feature, and its rebuild is local's
  core.
- Against: two layer-9 crates depending on each other blurs the layer. Mitigation: the alternative
  is to put the face draft in `scx-local`, leaving `scx-taper` with only the tapered extrusion
  (2,316 + 2,307 lines). That is equally legal, and the coordinator may prefer it.

**Q3. A heal whose extended surfaces cross faces outside the gap's neighbours.**

- What the pin does (READ): `remove_feature_with_crossing_patches` builds patches, xors them and
  trims by point classification (`O/trim.rs:656-756`).
- Recommend: LO5 decides by predicate before building. Either the extended neighbours' meets close
  the gap without touching other faces, or they cross faces outside the gap. In the second case the
  same pipeline builds the healed region through BO12's merge and select. Both branches are exact,
  and neither is a fallback.
- Against: the Boolean branch is slower. Mitigation: §7.2 counts how often the local corpus takes
  it.

**Q4. Fillet identification has no ops caller. Port it?**

- Recommend: do not port the iso-curve circle fits (`identify_fillet.rs`). `fillets(&Brep)` reads
  exact kinds instead: cylinder, cone and torus faces tangent to both neighbours, proved by
  `bodyq`'s continuity. Faces built by scx's own blends carry their section record. LO6 and step
  10 use it.
- Against: imported B-spline fillets are not found. Mitigation: SU7's recognition turns a B-spline
  that is a cylinder or torus into that kind first. True free-form rounds are out of scope until a
  caller asks.

**Q5. Is the mesh fit deviation a tolerance argument?**

- Recommend: no. It is the operation's request (R13), the same as the tessellation chord, and is
  stated as `Fit { deviation }`. It is refused below the resolution. Coincidence inside the
  operation stays `max(res, acc₁, acc₂)`.
- Against: 04 forbids per-operation tolerances. Mitigation: the deviation never widens a
  coincidence test. It bounds the distance between two different objects, the mesh and the body.

**Q6. Reconstruction fits only planes and cylinders. Widen?**

- Recommend: step 8 matches the pin's forms. Cones, spheres and tori are a later row, outside the
  "done when", and are allowed by truth over pin because they make the body more exact.
- Against: scanned parts often have cones. Mitigation: the faceted form still bounds them within
  the fit.

**Q7. 3MF needs a zip reader, deflate and XML, and libraries may use only the standard library.**

- Recommend: implement the subset in `scx-mesh`:
  - an RFC 1951 inflate (about 400 lines, a published specification);
  - the zip central directory;
  - stored zip entries for writing;
  - an XML reader limited to the 3MF core model.

  Every part is refused by a typed error on anything outside the subset.
- Against: hand-written decompression is a security surface. Mitigation: fixed caps as typed
  refusals (the pin's `MAX_3MF_BYTES`, `MAX_ELEMENTS`, depth limits) and fuzzing in the testkit.
  The alternative is for the app to unpack and pass `TriMesh`, keeping 3MF out of the kernel.

**Q8. Building a `Sheet` from a body, and the folded solid.**

- What the pin does (READ): the app does both (`sheet_surface_convert.rs`, `midsurface.rs`, 7,609
  lines).
- Recommend: step 8's `scx-sheetmetal` takes a `Sheet` and returns a development and placements,
  as the pin's kernel does. Recognising a sheet from a body (thickness pairs) is a later row after
  BW7's thin places.
- Against: 01's row says "of sheet metal parts". Mitigation: amend 01's wording in LY3 if this is
  ruled.

**Q9. Rolls and cones develop at a fixed K of 0.5, not the sheet's K.**

- Recommend: make it a stated `RollNeutral { k }` on the `Sheet`, defaulting to 0.5 with the DIN
  6935 rationale (`D/chart.rs:29-34`). Results are unchanged by default.
- Against: a second K is one more input. Mitigation: it is already a second K, hidden in a constant.

**Q10. Develop's 2-D curves (conics, cubics, Béziers) are not in `scx-planar`.**

- Recommend: keep them in `scx-sheetmetal` until a second caller needs them (TA3 may). Then move
  them into `scx-planar` with their measures.
- Against: two homes for 2-D curve code. Mitigation: one move when the second caller lands.

**Q11. Reduction reports a measured deviation, which the pin does not.**

- Recommend: yes. An output must state its accuracy. The distance from removed vertices to the
  result is a box-tree query per vertex. §7.2 counts it as a share of the reduction.
- Against: it may double the reduction's cost. Mitigation: if it does, it is a typed option
  (`Report::Deviation`) on the call (R8), off by default for display meshes.

**Q12. `largest_clear_angle` is computed in plain doubles.**

- Recommend: a refusal's remedy carries a certified lower bound on the angle that works, computed in
  intervals over the faces' vertices. Drop it if it costs more than the draft.
- Against: the app's dialog relies on the hint. Mitigation: a lower bound is safe to suggest.

## 9. Against this plan

- **One local core is a large first task.** LO3 carries replace, move, delete and fillet removal. If
  it is slow to land, the critical path stalls. Mitigation: LO2, LO7 and LO9 land first and do not
  need it, and LO3 starts on planar neighbours, where every meet is a line.
- **No fallback cascade may refuse what the pin heals.** The app's five strategies heal some gaps
  by luck of the order. LO5 refuses them with the faces named. LO10's corpus count shows how many,
  and each is an issue, never a hidden retry.
- **The distance proof costs more than a volume compare.** Mitigation: §7.2's counts. The proof is
  linear in vertices with the box tree.
- **3MF without crates is real work** (Q7). The ruling may move it out of the kernel.
- **Truth over pin moves outcomes.** Examples: a signed taper angle where the pin drops the sign;
  refused reliefs where the pin drops them; `Unproven` where the pin accepted a sample. Each is
  recorded in the difftest as a by-design difference with its reason.
- **Sheet metal is mostly 2-D and app-shaped.** Its kernel is thin over a large app conversion.
  Porting only the kernel leaves 01's "sheet metal parts" half met (Q8).

## 10. Proposed 04 rows (for the coordinator's ruling)

| date | status | decision | why/against | ref |
|---|---|---|---|---|
| 11-29 | Proposed 11-29, for the coordinator's ruling | **Local operations are one rebuild (R11, R12).** `replace_faces` is the core. `move_faces`, `delete_faces` and `remove_fillets` are instances of it, over exact surface extension (LO1) and the SSI, in one Draft from `&Brep`. There is no rollback, `catch_unwind`, snapshot or editing flag; the result contract replaces the standing compare. None of the pin's xor-patch defeature, the app's five-strategy cascade or the fillet removal's own SSI is ported. A heal crossing other faces goes through BO12's merge and select, decided by predicate (Q3). `move_faces` does not reblend: `Refused(TouchesBlend)` until `scx-offset` composes it (Q1). Fillet identification reads exact kinds (Q4). Tasks: 78 §6 | One core means one proof and no strategy order deciding results. Against: some gaps the pin heals by luck are refused; LO10 counts them | 78 §1.2, §2.6, Q1, Q3, Q4 |
| 11-29 | Proposed 11-29, for the coordinator's ruling | **Mesh reconstruction is accepted by a distance proof (R13, R14).** `Fit { deviation }` is a request at least the resolution, never a coincidence tolerance. Forms are tried in a stated order (extrusion, parts, faceted) by decidable predicates. "Not this form" is a typed outcome, and errors stop the operation; no error is matched by text. Every form is accepted by a two-sided closed-form distance bound, not a volume difference. Caps that downgrade become budget. Reduction reports its measured deviation (Q11). `faceted_volume` refuses non-faceted bodies by face | The pin's volume test passes bodies that are wrong locally, and its caps make answers depend on budget size. Against: the proof costs more; §7.2 counts it | 78 §3.6, Q5, Q11 |
| 11-29 | Proposed 11-29, for the coordinator's ruling | **Sheet metal keeps the pin's typed core and certifies its samples (R15).** Refusals are kept. Panel and joint ids are newtypes. The torn-end spline, bead creases, `curve_through` and curves on cones go through the Hermite proof, or are `Unproven` at a fixed piece limit. Crossing caps are budget, never midpoints. `join` chooses by predicate. A curved `panel_across` and an uncuttable relief are refusals, not 0.0 or a dropped relief. The roll K is a stated `RollNeutral` defaulting to 0.5 (Q9). Step 8 takes a `Sheet`; building one from a body is a later row (Q8) | The pin's develop is already close to house style; its samples are the gap. Against: the app conversion stays in the app for now | 78 §4.6, Q8, Q9 |
| 11-29 | Proposed 11-29, for the coordinator's ruling | **Taper builds exactly.** Line and arc profiles get plane and cone walls built directly, with closing events solved in closed form over an exact planar offset (TA1), not sampled. The angle is signed (the pin's `abs` is not ported). There is no `end_caps` mode, `cap` bool or fallback method. The face draft ports the pin's interval hinge proof, builds planes and cones in closed form, rebuilds through LO3, and decides break-through by BO14's section, not 17 points. `DraftDefinition` is not ported. General curves wait on PK2 and FT5 | Removes the 64-step event sweep that can miss a closing, and the sign loss. Against: the exact event solve is new code; TA1's closed-form truths cover it | 78 §5.6, Q12 |
| 11-29 | Proposed 11-29, for the coordinator's ruling | **Layers (LY3).** `scx-local`, `scx-taper`, `scx-mesh` and `scx-sheetmetal` go after `scx-repair`, with taper after local and a new edge `scx-taper → scx-local` for the face draft (Q2). Edges: local → make, mass, surface, ssi, boolean, bodyq; mesh → make, tess, mass, algo; sheetmetal → make, planar, algo; taper → make, local. 01's rows (01:105-108) are amended in the same branch, with §0's line counts | Matches where each capability's geometry lives. Against: a layer-9 edge between siblings; the alternative (face draft in local) is equally legal | 78 §6, §6.2, Q2 |
| 11-29 | Proposed 11-29, for the coordinator's ruling | **3MF stays in `scx-mesh` within std-only libraries.** A typed RFC 1951 inflate, a stored-zip writer and a 3MF-core XML subset are added, with the pin's caps as typed refusals and testkit fuzzing. There is never a partial model on a parse error. The alternative, to be ruled: the app unpacks 3MF and passes a `TriMesh` | Keeps the libraries free of external crates (layers.txt). Against: a hand-written decompressor is a security surface | 78 §3.6, Q7 |

6 rows.

## 11. What this note did not do

- It did not build or run the pin, measure any work count, or run any scx code.
- It did not read copyleft kernels. Every algorithm named comes from the pin (Apache-2.0 here) or a
  published source: Garland-Heckbert quadrics, Shewchuk's predicates, RFC 1951, DIN 6935.
- It did not classify the app's local tests or the engine's mesh tests (LO10, ME10 do).
- It did not plan the app's sheet conversion (Q8), reblend (Q1), or reconstruction beyond planes
  and cylinders (Q6).
- It did not check the testkit's recipes for step-8 coverage. LO10, ME10, SH7 and TA5 add what is
  missing.
