Written for solidcorex, 2026-12-02 (task PI1).

**12-02 (owner):** NURBS face tessellation (PT1-PT5, and the isoparm clipping in PT28 that depends on PT2) is being built by another agent outside this list. Do not staff PT1-PT5 here; PT28 waits for that work.

# 88 - Pin port inventory: what solidcore does that scx has no port of

Owner's goal (04 §1, 12-02): follow scx's architecture and design, but port what exists in solidcore as quickly as possible. This note lists what is
left to port, sized and ordered as rows a builder can take (IDs PT1 to PT45; `grep PT[0-9]` over all docs found no earlier use). Nothing was
ported or run. Labels: MEASURED (counted from the pin, scx main `12272a26` or a count file), READ (read in code or docs), ESTIMATED (my size
or home), JUDGED (ordering and scope calls).

## 1. Method

1. **Entry points.** The app reaches solidcore through `solidcore-ops` (84 modules, 639 `pub fn`, MEASURED) and, above it, the app's own
   `kernel` crate (`kernel-api`'s `Backend` families: modelling, query, points, planar, curves, affine, projection, frames, sections, develop,
   exchange, mesh, tessellate, dxf, hatch, hole stacks, tube cope, shaft spline, cell grid, runtime). Research 01 §1.3 already homes every ops module and
   kernel area in an scx crate; I checked each home for a counterpart by crate file list, crate docs and the plan rows' as-built clauses in 05.
2. **Corpus refusals (MEASURED, today).** The count files give the cases the pin builds and scx refuses, by cause (section 3).
3. **Whole classes of input.** Research 81's inventory (11-29) lists N (not ported) and G (gap) tests by pin file. Its N rows were mostly stale
   (steps 9 to 11 now exist), so I used only the rows whose reason names a missing mechanism, and re-checked each against today's scx tree
   by grepping for the mechanism's names and reading the crate docs. A row is listed only if the check found no counterpart or a refusal by name.
4. **App use.** For ops functions I counted identifier hits in the app crates outside tests (`88-data/ops_pub_fns.tsv`: 489 of 639 have a hit; 276
   have no identifier of the same name in scx, 172 of them app-used). Names differ across the port, so that column is a checklist only: 42 of the
   172 sit in the affine, sketch_arc, projection and paper_gaps modules, whose helpers scx-num, scx-planar and scx-algo hold under other names (JUDGED). For the app's `kernel` crate
   I counted call sites outside it (`grep -w` of each public name, outside tests).
5. **Sizing.** Pin LOC is non-test lines (lines before the first `#[cfg(test)]`; MEASURED). For a row that adds a whole module the scx estimate is
   0.8 of the pin lines (scx crates run 0.5 to 2.3 of the pin's lines for areas already ported, tests included, so 0.8 is a mid value; tess at 3.9k
   against 11.5k is the outlier, because NURBS faces are missing). For a refusal row the pin file named is the area the method lives in, not its size
   ("area" in the LOC column), and the estimate is mine from the closest built sub-step. One builder sitting is taken as about 2k scx lines.
   Rows over about 2.3k are marked to split at the builder's spike.
6. **Order.** Tier 0: app use on every body (the display mesh). Tier 1: core app operations (fillet, chamfer, Boolean, shell, defeature, file
   import and export, hatch, face editing). Tier 2: app-used helpers and rows whose only evidence is test replays. Tier 3: no app call site found.
   Within a tier: corpus cases unlocked (descending), then estimated size (ascending). The tess rows are tier 0 by judgement: the count files do
   not measure display, so by the written rule they would sit behind 40 rows of blend and Boolean refusals. Dependencies are respected (a row's
   `depends on` is always an earlier ID, or none).

## 2. Summary counts by area

| area | rows | est scx LOC | corpus cases (pin=built, scx refuses) | rows with app use Y (tiers 0-1) |
|---|---:|---:|---:|---:|
| tess | 7 | 8,600 | 0 | 5 |
| blend | 11 | 12,200 | 98 | 9 |
| boolean | 3 | 2,100 | 12 | 3 |
| local | 2 | 1,400 | 6 | 1 |
| offset | 1 | 1,400 | 5 | 1 |
| io | 3 | 2,800 | 0 | 2 |
| nurbs-surface | 2 | 2,800 | 0 | 2 |
| planar | 2 | 2,700 | 0 | 1 |
| sketch | 3 | 3,700 | 103 | 0 |
| app-feature | 6 | 6,700 | 0 | 0 |
| check | 2 | 2,400 | 0 | 0 |
| curve | 1 | 800 | 0 | 0 |
| surface | 1 | 800 | 0 | 0 |
| nurbs | 1 | 1,000 | 0 | 0 |
| **total** | **45** | **49,400** | **224** | **24** |

The "corpus cases" column counts only the pin=built cases scx refuses in `fillets_count` (83 of 307 calls), `blend_replay_count` (34 `unsupported` of 258; the 21 `refused`
rows are refusals the pin's tests expect), `booleans_count` (27 of 363), `offset_replay_count` (5 of 107 the pin builds; 8 unsupported in all), `defeature_replay_count` (6 of 82). Sketch's 103 are
`unsupported` rows of `sketch_replay_count` (192 in all; the others are test-shape rows, 3), not pin=built refusals. The 83 fillet refusals split as BL63 (NotLine 12) and BL65
(rails_cross 7) running, and 64 here; 13 Boolean refusals (`nurbs`) belong to BO41 (running) and 2 (`imprint_trace`, `classify_seeds`) to open row PR1k.

Total: 45 rows, about 49,400 scx lines ESTIMATED (about 25 sittings of 2k lines). Of this, display meshing is 8,600 lines, the blend rows 12,200, the sketch rows 3,700 and the app-layer rows 6,700.

### 2.1 Where the pin is bigger than scx (MEASURED lines, JUDGED reading)

Pin non-test lines by research-56 home against the scx crate's lines (tests included), as a pointer, not as a gap measure: the pin's SMLib-era code is
verbose and the low ratios hold in crates that are complete by their rows and count files.

| 56 home | pin lines | scx lines | note |
|---|---:|---:|---|
| surface | 179,670 | 55,117 | complete by rows; pin duplicates per-kind code |
| blend | 163,346 | 31,913 | the open refusals are section 4's blend rows |
| brep | 87,095 | 22,629 | |
| bodyq | 68,183 | 17,040 | |
| curve | 65,694 | 11,907 | proximity, plane_of, 3-D arc: PT43, PT45 |
| boolean | 41,419 | 22,425 | |
| offset | 32,563 | 10,622 | PT16 |
| nurbs, nurbs-surface | 27,990 + 20,058 | 12,096 + 9,837 | PT21, PT22, PT24 |
| tess (kernel `query/tess` 1,158 + pin crate `solidcore-tess` 11,532) | 12,690 | 3,931 | PT1 to PT5, PT28, PT42 |
| the rest (ssi 15k, teeth 10k, hlr 12k, local 9k, stitch 9k, check 9k, sheetmetal 7k, mass 6k, mesh 4.5k) | | 0.5x to 2.3x | no whole-module gap found |

## 3. Corpus refusals scx has and the pin does not (MEASURED, count files at 12272a26)

| Count file | cases | scx not built, pin built | by cause |
|---|---:|---:|---|
| `fillets_count` | 307 | 83 | BL16 NotLine 12 (BL63 running), Setback NotPlanar 8, rails_cross 7 (BL65 running), BL10 End 7, geom_run_out 6, BL9 Turn 6, Setback Crowded 5, geom_tangent_end 4, BL12 Join 4, BL7n rib 5, BL16 other 7, plan_trace 6, blend_crease 2, rail_at_seam 1, BL15 swept 1, Setback Section 1, finish 1 |
| `blend_replay_count` | 258 | 34 | BL10 End 12, BL16 Cap 9 and Blocked 2, BL9 Turn 4, BL7n rib 5, BL15 1, trace_folds 1 |
| `booleans_count` | 363 | 27 | nurbs 13 (BO41), ssi_pair 7, non_manifold 3, no_exact_pcurve 2, failed (imprint_trace, classify_seeds) 2 (PR1k) |
| `offset_replay_count` | 107 | 5 (+3 unnamed refusals) | frustum shells (TopologyChanges) 3, rounded-box shell (Unsupported.Blend) 1, cone shell with a hole (Local replace Section) 1; truth-refuse cases answered `unsupported` 3 |
| `defeature_replay_count` | 82 | 6 + 16 rows not replayed | Delete Junction 2, Surface, MixedLoops, NeighbourCount, MeetsOtherFaces 1 each |
| `step_replay_count` | 154 | 94 `unsupported` | test-input shapes (Part 21 fragments 16, record assembly entries 12, trim rounding 11, ...): see PT29 for the features among them |
| `sketch_replay_count` | 419 | 192 unsupported | 3-D wire 67, spline 36, no constraint solve 24, links 13, profiles 15, text 4, patterns 4, Pierce 4 |
| `cadir_replay_count` | 67 | 39 unsupported | test inputs scx's model cannot represent (hand-edited or `cadmpeg` carrier forms): no feature |

## 4. The rows

Path prefixes: `k/` = the pin's kernel crate `src/`; `ops/` = `solidcore-ops/src/`; `tess/` = `solidcore-tess/src/`; `app/` = the app's `crates/kernel/src/`; `skt/` = the app's `crates/sketch/src/`;
`ssi` = the pin crate `ssi/src`. "LOC": `pin N` is the module's non-test lines (MEASURED); `area N` is the area the method lives in, not the method's size; `est` is the scx lines ESTIMATED.
"corpus cases" is MEASURED from the count files unless it says "none measured". A refusal row's first 30 minutes are a spike to find the owning pin function (the brief's rule), so its pin source is a pointer.

| ID | area | what | pin source | LOC | scx home | depends on | app use | corpus cases | notes |
|---|---|---|---|---|---|---|---|---|---|
| PT1 | tess | NURBS face mesh, part 1: the uv grid of one face (size rule, sag bound, poles, collar, surface eval) | `tess/mesher/grid.rs`, `tess/mesher/size.rs`, `tess/mesher/sag.rs`, `tess/mesher/surface.rs`, `tess/mesher/uv.rs (+3 more)` | pin 1,968 / est 1,600 | scx-tess | none (scx-tess has planar CDT and quadric faces) | Y: every display of a body with a NURBS face; kernel `placed_mesh`/`mesh_body`, 24 call sites outside the kernel crate (measured) | no count file; scx-tess refuses every NURBS and procedural face with TessUnsupported::FaceKind (measured, face.rs) | Largest hole in what the app calls. 81 TP-tess-mass: "step 5 NURBS-face mesher not built" still true (measured: face.rs line 10). Pin crate nurbs-grid-mesh (1.7k) is referenced by nothing but its own tests: not ported. 81 (11-29) tests under the pin paths: N 47, G 0. |
| PT2 | tess | NURBS face mesh, part 2: trimmed faces (loops to a cut grid, pieces, edges, seam, tangles, motorcycle graph) | `tess/mesher/cutgrid.rs`, `tess/mesher/pieces.rs`, `tess/mesher/edges.rs`, `tess/mesher/seam.rs`, `tess/mesher/tangle.rs (+1 more)` | pin 1,971 / est 1,600 | scx-tess | PT1 | Y (as PT1) | as PT1 | Reuses scx-tess edge sampling (shared edges sampled once) and cdt. |
| PT3 | tess | NURBS face mesh, part 3: the per-face driver (`mesher/mod.rs`), wired into `tessellate` with a chord bound | `tess/mesher/mod.rs` | pin 2,820 / est 2,300 | scx-tess | PT1, PT2 | Y (as PT1) | as PT1 | mod.rs is 2.8k lines: a builder may split it at the grid/trim seam. Sampled basis (04 12-01): chord bound by sampling until certified. |
| PT4 | tess | NURBS face mesh, part 4: shape control (`shape.rs`) and the coons patch mesher (`coons.rs`) | `tess/mesher/shape.rs`, `tess/mesher/coons.rs` | pin 1,074 / est 900 | scx-tess | PT3 | Y (as PT1) | as PT1 | Coons meshing is the fast path for four-sided NURBS faces. |
| PT5 | tess | Mesh quality options and display plan: min angle, size function, tolerance, stats, TessPlan (pin `plan`, `spec`, `tolerance`, `stats`) | `tess/plan.rs`, `tess/spec.rs`, `tess/tolerance.rs`, `tess/stats.rs`, `tess/preview.rs (+1 more)` | pin 961 / est 800 | scx-tess | PT3 (for the options to act) | Y: MeshSpec, MeshTolerance, DISPLAY_ANGLE and MESH_MIN_ANGLE are public in the app kernel API | none measured; 81 11-29: "mesh-quality shaping not in TessSpec" | scx TessSpec has a chord bound only. 81 (11-29) tests under the pin paths: N 13, G 0. |
| PT6 | blend | Corner End cases: a round ending at a smooth vertex or running out (BL10 beyond the built plane-along-line case) | `k/blend/blend_corner/end.rs` | area 3,197 / est 1,500 | scx-blend | none | Y: fillet and chamfer are core app ops | 19 pin=built refused (measured): fillets_count 7 (BL10 End), blend_replay_count 12 (BL10 End) | Plan row BL38 lists related causes; BL10 is a built sub-step (05). |
| PT7 | blend | Unrolled overflow leftovers (BL16): Concave, Blocked, Interacts, Cap | `k/blend/fillet_overflow`, `k/blend/fillet_overflow.rs`, `k/blend/fillet_tangent_rollover.rs`, `k/blend/blend_corner/rollover` | area 5,254 / est 1,200 | scx-blend | BL63 (NotLine, running) to avoid file clashes | Y | 18 pin=built refused (measured): fillets_count 7 (Concave 3, Blocked 2, Interacts 1, Cap 1), blend_replay_count 11 (Cap 9, Blocked 2); 2 more Folds rows in blend_replay_count are refused by name and left out | BL63 takes the 12 NotLine cases; BL45g is the perf tail of the same unroll. |
| PT8 | blend | Turn corners and swept turns (BL9 Turn, BL15 turn swept, turn option) | `k/blend/blend_corner/swept.rs`, `k/blend/blend_corner/join_gap.rs`, `k/blend/blend_corner/chamfer.rs` | area 3,197 / est 900 | scx-blend | none | Y | 12 pin=built refused (measured): fillets_count 7 (BL9 Turn 6, BL15 swept 1), blend_replay_count 5 (BL9 Turn 4, BL15 1) | BL9n is built in part (05, 12-01). PT8 built 12-02 (PT8 as built); BL15 swept turn built 12-02 as PT8b (PT8b as built). |
| PT9 | blend | Trace refusals and small ones: trace_station 2, trace_roll_on 2, trace_stalled 1, trace_procedural 1, blend_crease 2, rail_at_seam 1, finish Unfinished 1 | `k/blend/blend_corner/rollover/crease.rs`, `k/blend/fillet_standard_solver` | area 8,538 / est 1,000 | scx-blend | none | Y | 11 pin=built refused (measured): fillets_count 10, blend_replay_count 1 (trace_folds) | Seven distinct causes; spike each first, build the ones under an hour (Sampled), list the rest. blend_rails_cross (7) is BL65 (running) and BL64a covers FilletXSideFace. |
| PT10 | blend | Run-out and tangent end: geom_run_out and geom_tangent_end refusals | `k/blend/fillet_geom/p3.rs`, `k/blend/fillet_geom/p6.rs` | area 5,375 / est 800 | scx-blend | none; shares files with key PT11, so not in parallel with it | Y | 10 pin=built refused (measured): fillets_count geom_run_out 6, geom_tangent_end 4 | Pin paths are the nearest geometry files; the builder confirms the owning function in the first 30 minutes. |
| PT11 | blend | Rib tracing beyond analytic supports (BL7n: geom_rib_needs_general, geom_rib_trace) | `k/blend/fillet_geom/tangent_end_rib.rs`, `k/blend/fillet_geom/p4.rs` | area 4,499 / est 1,200 | scx-blend | none | Y | 10 pin=built refused (measured): fillets_count 5 (needs_general 3, rib_trace 2), blend_replay_count 5 (needs_general 4, rib_trace 1) | Ledger kinds RibTrace (11 cases) and RibTangentEnd (6) already land Sampled; this row is the refusals that remain. |
| PT12 | blend | Setback corners whose supports are not planes (Setback NotPlanar, Setback Section) | `k/blend/blend_setback/curved`, `k/blend/blend_setback/curved.rs` | area 4,604 / est 1,500 | scx-blend | BL14b/BL14c built (setback fill) | Y | 9 pin=built refused (measured): fillets_count setback NotPlanar 8, Section 1 | BL38 names "Setback Crowded (22 routed)" with BL14d; the Crowded part is PT15. |
| PT13 | boolean | Booleans refused `ssi_pair` that the pin builds | `ssi`, `k/intersect/surface_intersector` | area 20,948 / est 1,000 | scx-ssi / scx-boolean | BO41 (running) to avoid scx-boolean file clashes | Y: every Boolean | 7 pin=built refused (measured): booleans_count unsupported ssi_pair | Pin paths are the whole SSI code; the builder spikes which case classes fail and ports only that method. 8.8k+ lines are NOT the row size. 81 (11-29) tests under the pin paths: N 21, G 17. |
| PT13b | boolean | The pin's NURBS drop of a coincident curve as a range, so 4829 gets past `nurbs` | `surface_drop_lib` p1-p3 (`drop_and_trim_curve_in_context`), `cylinder_section`, `surface_drop_curve` | about 8k pin lines | scx-surface (`project`) / scx-boolean | PT13 | Y: Booleans with a coincident NURBS curve | 4829 unsupported nurbs (measured 12-02) | Split from PT13 (PT13 as built, Open 5): scx's `project::drop_curve` is closed forms only; each dropped uv curve becomes a range over its natural interval, as the pin's. |
| PT14 | local | delete_faces refusals the pin builds: Junction (ridge, ball corner), Surface (strip), MixedLoops, NeighbourCount, MeetsOtherFaces | `k/blend/fillet_removal.rs`, `k/blend/fillet_removal` | area 4,428 / est 1,200 | scx-local | none | Y: defeature (delete_faces 1 outside-kernel call site, kernel `delete_face.rs`) | 6 unsupported in defeature_replay_count (measured): Junction 2, Surface 1, MixedLoops 1, NeighbourCount 1, MeetsOtherFaces 1; 16 more rows not replayed for lack of .smb operands | PR6 built the replay. 81 (11-29) tests under the pin paths: N 35, G 2. |
| PT15 | blend | Setback corners that crowd each other (Setback Crowded): the setback graph and its certificate | `k/blend/blend_setback/graph.rs`, `k/blend/blend_setback/certify.rs`, `k/blend/blend_setback/convexity.rs` | area 2,274 / est 900 | scx-blend | PT12 (same module) | Y | 5 pin=built refused (measured): fillets_count setback Crowded 5 | Overlaps BL38 (Crowded). If BL38 is dropped in favour of the PT rows, say so in 04. |
| PT16 | offset | Offset, shell and thicken when the topology changes (Unsupported.TopologyChanges; cone past its apex; replace Section) | `k/offset/offset_executive`, `k/offset/offset_executive.rs` | area 17,714 / est 1,400 | scx-offset (with scx-local replace) | none | Y: shell, thicken and offset_faces are Backend ops | 5 pin=built cases scx does not build (measured, offset_replay_count): frustum-on-ledge shell x3 (TopologyChanges), rounded-box shell (Unsupported.Blend), cone shell broken by a hole (Local Unsupported.Replace.Section) | 3 more cases (cut ball cap, ringed countersink x2) have truth = refuse and scx answers `unsupported` instead of a named refusal: a naming fix inside this row. One countersink case (truth = volume) the pin refuses too. 81 (11-29) tests under the pin paths: N 73, G 0. |
| PT17 | blend | Join(Cliff): the cliff join of rounds (BL12 beyond the plane case) | `k/blend/fillet_cliff_overflow.rs` | area 866 / est 500 | scx-blend | none | Y | 4 pin=built refused (measured): fillets_count BL12 Join 4 | BL12 is a built sub-step (plane cliff of two equal concave line rounds). |
| PT18 | boolean | Booleans refused `non_manifold` that the pin builds | `k/boolean` | area 23,932 / est 600 | scx-boolean | none | Y | 3 pin=built refused (measured): booleans_count unsupported non_manifold (e.g. 1649 crossing cylinders) | Spike first; 3 cases. |
| PT19 | boolean | Booleans refused `no_exact_pcurve` that the pin builds | `k/eval/pcurve` | area 2,447 / est 500 | scx-surface / scx-boolean | none | Y | 2 pin=built refused (measured): booleans_count | Spike first. |
| PT20 | io | IGES export (`iges_export_bodies`) | `app/iges_out.rs` | pin 540 / est 400 | scx-step (shares the geometry mapping) or scx-iges | none (shares entity tables with key PT24; either order) | Y: 4 call sites outside the kernel crate | 0 |  |
| PT21 | nurbs-surface | Surface matching: `srf_match` boundary G0/G1/G2, `match_plane`, and the app `match_surface`/`seam_continuity` | `k/nurbs/srf_match.rs`, `app/matchsurf.rs` | pin 1,487 / est 1,200 | scx-nurbs-surface (match) and scx-surfacing (face-level) | none (key PT22 shares the net code) | Y: engine command `surface_match` calls match_surface (3 call sites outside the kernel crate) | 0 count-file | 81 (11-29) tests under the pin paths: N 15, G 0. |
| PT22 | nurbs-surface | Control-point editing of a NURBS face: `face_net`, CV moves, srf_seam, face_editable_sheet (ops::surface_cvs) | `ops/surface_cvs.rs`, `k/nurbs/srf_seam.rs` | pin 1,943 / est 1,600 | scx-nurbs-surface (net edit) and scx-brep (face rebuild) | none | Y: 88 identifier hits of ops::surface_cvs in app code (measured, includes name collisions) | 0 count-file ("no task row yet", 81 8) | 01 1.3 places CV editing in scx-nurbs-surface; no task row exists. 81 (11-29) tests under the pin paths: N 22, G 0. |
| PT23 | planar | Line families: hatch clip and dot region (`clip_line_family`, `dot_region`, generate, clip, phase) | `k/prism/profile/line_family`, `ops/profile.rs` | pin 2,107 / est 1,700 | scx-planar | none | Y: kernel-api `Hatch` trait (clip_line_family, dot_region); 11 call sites of ops::profile | 0 count-file cases; 81 58.2 PR8 "planning gap" | Needs this row as the 81 8 "planning gap" ruling; 01 1.3 already places it in scx-planar. 81 (11-29) tests under the pin paths: N 120, G 0. |
| PT24 | io | IGES file import: parse the file, entities 126/128/142/144 to NURBS faces and trims, `iges_to_step` | `app/iges_in.rs`, `app/iges_in` | pin 2,201 / est 1,800 | scx-nurbs-surface (iges) + a new scx-iges | ns tess for display | Y: file import in engine/ui (iges_to_step 1, import command) | 0 count-file ("only entity 128 built") | Only the 128 entity code exists in scx. App-layer code over the record in the pin: scope question 3 in section "Flags". 81 (11-29) tests under the pin paths: N 19, G 1. |
| PT25 | sketch | 3-D wire sketch solve (along-axis, held point, joined lines, conflicts named, spline over control points) | `skt/wire_solve.rs`, `skt/wire.rs` | pin 2,701 / est 2,200 | scx-sketch | none | Y (app 3-D sketch) | 67 sketch_replay unsupported "scx-sketch is 2-D" (measured) | 81 (11-29) tests under the pin paths: N 50, G 0. |
| PT26 | sketch | Spline curves in the solver, `Pierce` and the remaining constraint kinds; `find_profiles` for general curves | `skt/curves.rs`, `skt/spline_points.rs` | area 1,088 / est 900 | scx-sketch, scx-planar | none | Y: sketch is an app tool; the solver is the layer scx takes (79) | 36 sketch_replay unsupported (measured): Spline 21, Spline or cubic 10, Spline 5; Pierce 4 | Pin file sizes are the app sketch files nearest the work. |
| PT27 | app-feature | Lip: raise or cut a rim band (`raise_band`, `rim_band`) | `app/lip.rs` | pin 439 / est 400 | scx-plastic | none (uses ops::prism) | Y: rim_band 2, raise_band 1 call sites | none |  |
| PT28 | tess | Display isoparm lines of a face (pin `iso` and the app `iso_curves`/`iso_grid`) | `tess/iso.rs`, `app/iso.rs` | pin 709 / est 600 | scx-tess | PT2 | Y: iso_curves 2 and iso_grid 2 call sites outside the kernel crate | none | scx-surface has the iso curve kind; the trimmed-face clipping is the missing part. |
| PT29 | io | STEP import extras: tessellated geometry, feature layers and styles, import-time heal/repair options | `app/step_in/tessellated.rs`, `app/step_in/checks.rs` | pin 732 / est 600 | scx-step | none | Y: STEP import | 13 step_replay rows not replayed for these reasons (measured: tessellated/feature layers 3, heal/repair options 6, mixed solid+sheet 3, schema 4 writer 1) | Other step_replay refusals (Part 21 fragments 16, record-assembly entry 12, trim rounding 11) are test-input shapes, not features: D unless the owner wants an entry point. 81 (11-29) tests under the pin paths: N 12, G 0. |
| PT30 | check | Wide-vertex and tube clearance checks (`wide_vertices`, `pointers` TubeNotClear) and the repair that centres wide vertices | `k/topology/brep/validation/wide_vertices.rs`, `k/topology/brep/validation/pointers.rs` | area 2,651 / est 700 | scx-check, scx-repair | none | Y: validity check | none measured | scx-check mentions TubeNotClear (one file); confirm before starting. 81 (11-29) tests under the pin paths: N 20, G 0. |
| PT31 | app-feature | Fairing of curves, nets and faces (`fair_curve`, `fair_net`, `fair_faces`) | `app/fair.rs` | pin 961 / est 800 | scx-surfacing | scx-nurbs fit | Y: fair_faces 1 call site | none measured | App-layer code in the pin (crates/kernel), not solidcore. Scope question. 81 (11-29) tests under the pin paths: N 0, G 0. |
| PT32 | app-feature | Fill a hole by an n-sided patch at body level (`patch_edges_with`, `patch_edges_report`, G1/G2 fill) | `app/fill.rs` | pin 1,032 / est 800 | scx-surfacing (over scx-make n_sided and scx-stitch) | scx-make n_sided exists | Y: patch_edges_with 1 call site | none measured | 81 (11-29) tests under the pin paths: N 15, G 0. |
| PT33 | blend | `move_faces` with reblend (existing row BL27) | `k/blend/feature_executive.rs` | area 2,982 / est 900 | scx-blend -> scx-local | BL19, BL8c, LO4 (built) | Y: move face with its rounds (kernel `blend_edge_middles`, `fillet_removing` call sites) | 0 count-file cases; pin tests in crates/kernel/src/blend.rs | = plan row BL27 (open, 80). |
| PT34 | planar | Channel fill of a profile (`prism/fill.rs`: Channel, arc clearance) | `k/prism/fill.rs` | pin 1,281 / est 1,000 | scx-planar | none | Y: the app `lip` imports ops::prism (measured import); the channel-fill call chain was not traced | none measured (81 58.2 PR8) | 81 58.2 PR8. 81 (11-29) tests under the pin paths: N 57, G 0. |
| PT35 | check | NURBS surface health check (`assert_valid` of a surface: self-intersection, wrapped) and the volume check | `k/surface/surface/assert_valid.rs`, `k/surface/surface/assert_valid`, `k/surface/volume/assert_valid.rs` | area 3,316 / est 1,700 | scx-surface (kind check) / scx-check | none | Y: the validity check runs on every result (`Backend::check`) | none measured | 03 `scx-check` covers topology and gaps; this is the surface half. 81 (11-29) tests under the pin paths: N 29, G 0. |
| PT36 | blend | Separated ends (`separated_end_passes`) as a `classify` case (existing row BL24) | `k/blend/blend_corner/separate_ends`, `k/blend/blend_corner/separate_ends.rs` | area 3,967 / est 1,800 | scx-blend | BL9, BL14d (built) | Y | 0 in the corpus (76 Q4: no corpus case) | = plan row BL24 (open, 80). Nothing exercises it; lowest of the blend rows. |
| PT37 | app-feature | Bridge, boundary patch and boundary surface/join, loft_blend (`bridge`, `blend_between`, `boundary_*`, `loft_blend`) | `app/bridge.rs`, `app/boundary.rs`, `app/boundary_network.rs`, `app/loft_blend.rs` | pin 2,310 / est 1,800 | scx-surfacing over scx-make patch/loft | scx-make patch exists (coons, gordon, n_sided) | Y: boundary_surface 4, loft_blend 5, blend_between 1, boundary_patch 1, boundary_join 1 call sites | none measured | scx-make has the surfaces; the face-level entries are missing. 81 (11-29) tests under the pin paths: N 75, G 17. |
| PT38 | app-feature | Emboss: project a curve chain onto a face or cylinder and raise or cut it | `app/emboss.rs`, `app/emboss` | pin 2,882 / est 2,300 | scx-plastic | tess ok; scx-boolean, scx-local | Y: emboss_project_face 1 call site | none measured | scx-features has an `Emboss` tag in params.rs and no code. 81 (11-29) tests under the pin paths: N 19, G 0. |
| PT39 | local | Extension reach option and sufficient-reach report (`extended_by_margin`) | `k/offset/offset_executive/reach.rs` | area 2,193 / est 200 | scx-local | none | unknown (no call site found) | 3 not replayed in defeature_replay_count | 81 58.2 says 12 closed-form truths inside can be scx tests; no code needed unless an app path needs the option. |
| PT40 | sketch | 3-D wire profiles and wire fillet (`profiles3d`, `wire_fillet`) | `skt/profiles3d.rs`, `skt/wire_fillet.rs` | pin 693 / est 600 | scx-sketch / scx-planar | PT25 | Y (app 3-D sketch) | none measured | 81 (11-29) tests under the pin paths: N 17, G 0. |
| PT41 | app-feature | Small app helpers: `point_path`/`face_section_along`, `curvature_comb` check, `loft_to_point` entry, sweep_helix entry | `app/point_path.rs`, `app/helix.rs` | pin 709 / est 600 | scx-paths / scx-make | none | Y: face_section_along 1, sweep_helix 2, loft_to_point 1 | none measured | scx-make has screw sweeps and loft to a point; entry names only. Verify before building. |
| PT42 | tess | Display mesh simplification (pin `solidcore-tess::simplify`, used by the app `reduce_mesh`) | `tess/simplify.rs`, `tess/simplify` | pin 990 / est 800 | scx-mesh (or scx-tess) | none | Y: reduce_mesh 1 call site | none | scx-mesh already has the pin quadric reduction (ME7, mesh_reduce). Check overlap before building: may be D. |
| PT43 | curve | Curve proximity (`proved_near`, `proved_together`) and `plane_of` | `k/curve/proximity.rs` | pin 1,021 / est 800 | scx-curve | none | unknown (kernel-internal; 0 outside call sites found) | none measured | 01 1.3 / 81 33: "no task row". 81 (11-29) tests under the pin paths: N 10, G 0. |
| PT44 | surface | B-spline volume and NURBS volume maps (`b_spline_volume`, `b_spline_volume_n_lib`) | `k/surface/b_spline_volume.rs`, `k/surface/b_spline_volume_n_lib.rs` | pin 968 / est 800 | scx-surface (volume_map) / scx-deform | none | none found (deform maps have closed forms in scx) | none measured | Defer. 81 (11-29) tests under the pin paths: N 12, G 1. |
| PT45 | nurbs | Proportional curve extension (`crv_proportion`) and the 3-D arc definition (`curve/arc.rs`) | `k/nurbs/crv_proportion.rs`, `k/curve/arc.rs` | pin 1,214 / est 1,000 | scx-nurbs / scx-curve | none | unknown | none measured | "Not upstream": pin-only extension. 81 (11-29) tests under the pin paths: N 20, G 0. |
| PT80 | offset | The offset's surface-extension margin (`extension_reach`, `extended_by_margin`, `shortest_across`), replacing scx's fixed growth of the NURBS face's net | `k/offset/offset_executive/reach.rs` | area 2,193 / est 300 | scx-offset | OF3n (built) | Y: every offset, shell and thicken of a NURBS face | 0 replay cases (t_offset_replay has no NURBS body); the 5 `offset_nurbs` tests | Built 12-02 (PT80 as built); `local_extension_reach` built 12-02 as PT80c, redone as PT80d (PT80c, PT80d as built). |

### 4.1 Reading the order

- PT1 to PT5 run in order (PT1 grid, PT2 trim, PT3 driver, PT4 shape, PT5 options); PT28 (iso lines) follows PT2.
- PT6 to PT19 are the refusal rows by corpus cases (PT6 to PT12 first, then the rows of 7 cases and fewer); they touch `scx-blend` (PT6 to PT12, PT15, PT17), `scx-boolean`/`scx-ssi` (PT13, PT18, PT19), `scx-local` (PT14) and `scx-offset` (PT16). Rows
  in one crate share files: do not run PT10 beside PT11 (same pin geometry), and keep PT6 to PT12 behind BL63, BL64a and BL65 (running) in `scx-blend`.
- PT20 to PT24 have no corpus case but are app features with no scx entry at all: IGES export and import, surface matching, CV editing, line families.
- Tier 2 and 3 rows are listed for completeness; PT33 and PT36 are existing plan rows BL27 and BL24 under new IDs (their old IDs stay in 80).

## 5. Already covered or already staffed

Staffed now: BL63 (NotLine), BL64a (FilletXSideFace), BL65 (rails_cross), BO41 (Boolean NURBS stage), PM1 (pin move batches), QK17 (pin inputs copy). Open plan rows that
overlap this note: BL24 (= PT36), BL27 (= PT33), BL38 (its causes are PT6, PT8, PT11, PT12, PT15, PT17 split by cause; if the PT rows are taken, BL38 is dropped), BL45g (perf of the unroll),
PR1k (two failed Booleans), ME9 (3MF, deferred by ruling G), MA8 (closed 12-01). Built, with 05's clause as the evidence, and no whole-module gap found
(refusal tails are in section 3):

| Area | scx crate | evidence |
|---|---|---|
| numerics, intervals, solvers | scx-num, scx-algo | difftest vs the pin (05) |
| NURBS curves and surfaces, fitting, knot removal, trim, join, IGES entity 126 and 128 | scx-nurbs, scx-nurbs-surface | 05; `t_nurbs`, `t_nurbs_surface_edit` |
| analytic and procedural surfaces, offset, sweep, in-volume, blend surfaces | scx-surface | PK1 to PK4 built |
| general SSI | scx-ssi | SM3 to SM8 code present (`general/march`, `march/certify`) |
| the body, record, check | scx-brep, scx-record, scx-check | BR, RE, CF1 to CF7 built |
| mass, classification, queries, contact, continuity, curvature comb, body distance | scx-mass, scx-bodyq | MA, BQ, BW rows built |
| Boolean, stitch, repair | scx-boolean, scx-stitch, scx-repair | BO, ST, RP rows built (Boolean refusals in section 3) |
| make: primitives, extrude, revolve, sweeps (screw, helix, rails), lofts, Coons, Gordon, n-sided, ruled, sheet blend | scx-make | MK rows built |
| fillet and chamfer, variable size by law, corners, setback fill, overflow, roll-over, G2, conic, mitre | scx-blend | BL1 to BL62 built (refusals: PT6 to PT12, PT15, PT17) |
| shell, thicken, offset faces, offset with blends, offset sheets | scx-offset | OF1 to OF7 built (PT16) |
| local: remove, replace, move, delete, defeature, untrim, extend, dome, draft | scx-local, scx-taper | LO1 to LO14, TA3, TA5 built |
| STEP read and write (analytic, B-spline, revolution, extrusion, product tree, close gaps, horn torus) | scx-step, scx-p21 | SP1 to SP9 built (PT29 for the extras) |
| DXF, the 2-D sketch solver, find_profiles, cell grid, planar offset, arcs | scx-dxf, scx-sketch, scx-planar | DX, SK, IN9 rows built (PT23, PT25, PT26) |
| teeth, shaft splines, sheet metal development, hlr, mesh (weld, STL, reconstruct, reduce), weld beads, frames and tube cope, fates, cadir, import of saved designs | scx-teeth, scx-sheetmetal, scx-hlr, scx-mesh, scx-weld, scx-frames, scx-fates, scx-cadir, scx-import-sc | TE, SH, HL, ME, WE, FR, FA, CD, IS rows built |
| features: to-next, holes, pockets, patterns, shaft spline, extrude cut | scx-features | FE1 to FE6c built (PT31, PT32, PT37, PT38 are the app-layer ones not yet there) |

### 5.1 Left out on purpose

- `nurbs-grid-mesh` (pin crate, 1.7k lines): nothing but its own tests and one example refer to it (MEASURED by grep), so it is dead code at the pin.
- `crates/io` (33.6k lines: KiCad, glTF, PLY, 3MF, URDF, Gerber, E57, ...), `crates/geom` (21k: fill_iso, tspline, drawing sheets, 81 class X) and the app half of `crates/sketch` (text, fonts, links, dimensions, patterns): app code that stays in the app (81 §1, class X). The 3MF reader is ME9, deferred by ruling.
- `crates/smlib` (13.5k): the older SMLib backend wrappers, not solidcore (81: D, 04 11-27).
- `solidcore-convert`, `goldens`, `diagnostics`, `solidcore/src/error`, the caches and ambient-state files (56 "not ported", 01 §1.3).
- Test-input shapes in `step_replay`, `cadir_replay` and `sketch_replay` (hand-written Part 21 fragments, records scx's model cannot hold, seed statistics): no feature behind them.

## 6. Flags and open questions

1. **Scope of the app-layer rows (PT27, PT31, PT32, PT37, PT38, PT41).** Fairing, emboss, lip, bridge and boundary patches, hole fill and the entry-point helpers are
   code of the app's `kernel` crate, built on the record format, not of solidcore. Research 56 assigns no crate to them; 01 §1.2's `scx-features` is their natural home. They are
   listed (about 6,700 lines) because the app calls them (call-site counts in the table); the owner decides whether "what exists in solidcore" includes them.
2. **Ordering exception.** PT1 to PT5 are first by judgement (see method 6). By the written rule they would come after PT19.
3. **Not every function was checked.** The ops-function table is a name match; the area checks are by crate docs, file lists and greps. A row listed here
   may already have a counterpart under another name (each row says what was grepped, or "spike first"), and an area not listed may hide a small gap.
   Confirmed absent: NURBS and procedural faces in `scx-tess` (its `face.rs` refuses them), `emboss` code, IGES file parse and write, `match_boundary`/`match_plane`, line families, and a surface's
   control-point editing. Suspected only: the entry-point helpers of PT41, the display `simplify` of PT42 (scx-mesh has the pin's quadric collapse), and PT30's TubeNotClear (one file of scx-check names it).
4. **Overlap with plan rows.** BL38 names causes that PT6, PT8, PT11, PT12, PT15 and PT17 split by corpus cause; the coordinator should retire one list.
5. **Sizes are estimates.** Refusal rows are one method each from the closest built sub-step; PT3 (2,300) and PT38 (2,300) may take two sittings.
6. **Inventory staleness.** The N and G counts in the notes are the 11-29 inventory's, kept only as a pointer; no row's size or order rests on them.

## PT14 as built (12-02)

Four of the six `delete_faces` refusals the pin builds or refuses by name now match it; two stay Open. All in `crates/scx-local/src/delete.rs`. No scx-blend change.

| Case (defeature_replay_count) | Before | After | Pin method ported |
|---|---|---|---|
| `delete_a_round_ending_on_a_ridge` | unsupported Junction | match-truth | kernel `delete_faces` planar ridge rule: a vertex kept by three or more planes through one line slides along that line |
| `rounded_housing#ball_corner` | unsupported Junction | match-truth | `remove_round_junction`: the three rounds extended until they meet |
| `fillet_removal_check#seven_of_eight` | unsupported NeighbourCount | refused-by-name IncompleteChain | `fillet_removal` chain.rs `Band::read`, `AdjacentEdgesTangent` |
| `issue_3218#cavity_z0.25` | unsupported MeetsOtherFaces | refused-by-name PatchEnclosesFace | the pin's defeature refuses a cavity in the material the heal takes off |
| `rounded_housing#strip` | unsupported Surface | unchanged | Open |
| `delete_open_rim_of_step_block_keeps_the_unselected_bore` | unsupported MixedLoops | unchanged | Open |

**What was built.**
- **Ridge junction** (`ridge`, used by `collapse`). A junction may have two edges off the gap if both are lines on one line through the junction. One must lie between run A and a plane S, the other between run B and S, and A, B and S must all be planes holding that line. The first edge serves as the spoke. The second rides along: `extend` moves it to the same new place, S's loop gets new pcurves, and S is left out of the patch's box test (`Plan::ridges`). The geometry is exact (lines and planes), so it is not Sampled.
- **Corner closure** (`corner`). It applies to three runs where every junction is kept and has two edges off the gap that are not a ridge. The three surfaces meet at T, the one of their common points nearest the junctions' centroid; a tie is `Ambiguous`. T is found by hitting the third surface with the pieces of the section that pass through junction 0. Each junction gets a new edge to T on its pair's section, and each run's face takes the two new edges at its ends in place of its run. T is a new vertex (`Plan::fresh`; `apply` adds it). The faces at the junctions keep their loops and are left out of the box test. The sections are closed-form analytic intersections (the ball corner's are ellipses), so the result is exact and not Sampled.
- **IncompleteChain** (new `DeleteRefusal::IncompleteChain { face }`). This runs only when `plan` gives Unsupported, there are two or more deleted faces, and none of them is planar. It then calls `blend::identify` on each deleted face, and a chain that holds a face not being deleted names the least such face. Success paths do no extra work.
- **Removal-side enclosure** (`patch_meets`). When every carrier has the deleted faces on its outer side (the heal takes material off), a near face is refused as `PatchEnclosesFace` if its box lies inside a deleted face's box and its box corners and vertices are all strictly outside every carrier. The existing intersection certificates run first, so cavity_z0 and cavity_z-0.1 keep `PatchIntersectsFace`.

**Decisions.**
- *No Sampled basis.* All four results are exact constructions: closed-form sections, line and plane hits, and refusals. scx-local has no `Basis`, so there is no Owed kind to name, and `sampled-ledger` is unchanged. For: the brief marks Sampled only where a proof is missing. Against: the corner's T comes from a numeric hit, but it is held to every surface within tolerance, like the existing `meet_point`. Adversarial check: equal-radius perpendicular cylinders have two section ellipses that cross at the junction. Both reach a triple point, so T is chosen by nearness to the centroid, and a tie refuses instead of guessing.
- *The corner keeps the junction.* The pin's ExtendSurface result keeps the planes' corners where they are, so the junction is not moved along a spoke.

**Work counts** (side-channel eprintln counters, uncommitted and removed; full `t_defeature_replay` and scx-local `delete` tests). These are the only additions on existing paths:
- The removal-side box test ran 12 times across the replay and 2 times across the scx-local tests. Each run is box containment only, with no geometry.
- The enclosure distance test ran once in each suite: the refused cavity, 32 carrier distances.
- `incomplete_chain` ran 4 times, all on Unsupported paths.
- `ridge` ran 2 times, both on cases that were refused before.

Success paths do no new geometric work. The corner closure costs 3 sections and at most one hit per section piece, and runs only on the ball corner, which was refused before.

**Tests.**
- scx-local `tests/delete.rs`: `a_round_ending_on_a_ridge_slides_its_corner_along_the_ridge` (closed-form volume, Solid check, repeat bytes) and `a_cavity_in_the_material_a_removal_takes_off_is_refused_as_enclosed` (names the cavity face).
- The ball corner and seven_of_eight are held by the replay rows. Their bodies need `scx_blend` rounds, which scx-local cannot use, and the replay's truth is a closed form.
- `defeature_replay_count.txt`: only the four lines above moved.

**Open.**
- *strip.* The pin's `remove_round_junction` also removes the two ball corners at the strip's ends and extends the neighbouring strips. That is a delete wider than the selection, and the result is a two-round corner.
- *open_rim.* The pin's `fillet_removal` chain (`chain.rs`, `chain_edit.rs`) removes a rim chain plus its top face, and the unselected bore's loop then has to move to the new cap. scx's `band` sees two cycles, one of them the bore's, and gives MixedLoops.
- *The other N-class pin tests.* 81 lists 35 N-class tests under the pin paths. Only the 6 replay rows were taken up here, and the rest need `.smb` operands or the two methods above.
- *Certification.* The ridge and the corner are exact, so nothing is owed. IncompleteChain relies on `identify`'s recognition.

## PT23 as built (12-02)

Line families are ported to `scx_planar::line_family` (new module, about 2,000 library lines; the pin's is 2,107). It covers the pin's `prism::profile::line_family`: phase, clip, generate and `dot_region`. The method is the pin's: exact dyadic phase, open/closed interval contacts, event sweep, and certified circle roots. It is interval-certified throughout, so nothing is Sampled and nothing is Owed.

**What was built.**
- `phase.rs`: the pin's `Dyadic` (i128 × 2^e) and `Param` (lo, hi, nearest), method for method, charging the same work units.
- `bound.rs`: the pin's `Bound` enclosures with open-end certificates (two_sum, FMA residual, the underflow guard on products).
- `clip.rs`:
  - `Prepared` from a `Region`: a polygon with polygon holes, or one circle with at most one concentric circle hole;
  - the `Frame`;
  - polygon events (vertex contacts, on-line edges, crossings) sorted and swept into spans;
  - circle secants from the certified discriminant and square root;
  - the `dot` / `dash` / `window` queries on a clipped member.
- `generate.rs`: `clip(families, region, caps, budget, stop) -> Result<Vec<Mark>, HatchError>`, which is the pin's `clip_with_limits`:
  - candidate members are padded by one each side;
  - the dash cycles are expanded from the exact floor ratio, with every visit charged up front;
  - one rounding per output end.
- `mod.rs`: `LineFamily::new` (the pin's `validate` at construction), `Dash`, `Mark`, `Caps`, `HatchError`, `LineFamilyError`, and `dot_region`.

**Decisions** (For / Against). The pin is departed from only where scx forbids its shape:
- *Input is a `Region`.* For: `Region::new` already proves closure, simplicity, nesting and apartness, so the pin's own copies of those checks (in its `support.rs` and `clip.rs`) are not ported, and a touching hole never reaches the clip. Against: a fixture smaller than the region's resolution cannot be built. The pin's underflowed-product case is now held at the `Bound` level instead of through a rectangle 1e-146 wide.
- *The circle is `Segment::Circle`.* For: scx has one exact whole-circle segment, so the pin's check for a "two semicircles or one full-turn arc" signature has nothing to check. Against: none found. A circle hole in a polygon, or an arc or a cubic in a loop, is `HatchError::Boundary`, as the pin refuses them.
- *Typed errors.* `LineFamilyError` (Refused) and `HatchError` (Refused, Unsupported, Exhausted or Cancelled by `kind`) replace `Invalid(&str)`. For: scx idiom (02). Against: none.
- *Caps public, work on the caller's `Budget`, a `Stop` per member.* For: scx's cancellation and budget shape. The pin's `Limits` are `Caps::default()`, and its work limit is `PIN_WORK`, charged in the same units. Against: a caller passing `Budget::unlimited()` loses the pin's 2,000,000 limit. The default caps still bound every count.
- *`fmath::sin_cos`.* For: the same bits on every platform (01 §8.3). Against: it can differ from the pin's `std` by an ulp, so the difftest compares lengths and sums to 1e-9 relative, and the counts exactly.
- *`dot_region` takes a `Resolution`.* For: `Region::new` needs one. Against: one more argument than the pin.

**Work counts.** This is a new module and no existing path changed, so no work was added anywhere else. Its own work is charged exactly as the pin's (`Dyadic` from_parts/from_f64 cost 2; add, sub, mul_index, floor_ratio and param cost 4; the queries charge before any index access). That is checked by the ported exhaustion tests.

**Tests** (all truth; no pin output copied):
- `src/line_family/phase_tests.rs`: the pin's 20 phase tests. Expectations are exact binary neighbours of the exact values.
- `src/line_family/clip_tests.rs`: the pin's clip tests on one member (26). These are:
  - axis-aligned and 3-4-5 circle geometry;
  - dyadic dot ownership;
  - dash touching;
  - reflex and skinny-hole contacts;
  - disk and annulus tangencies;
  - the oblique frame against independent circle equations;
  - refusal of non-line and eccentric boundaries;
  - cap and budget refusals.
- `tests/line_family.rs`: 32 tests on the public API. They are the pin's `generate_tests` and family validation, re-derived by hand:
  - phase across holes and members;
  - rotated and negative steps;
  - repeated zero tokens;
  - every cap;
  - the large cancelling phase;
  - decimal dash cycles rounded once;
  - dot enclosure refusal;
  - disk and annulus outputs with exact order and length;
  - `dot_region`.
  The pin's remaining N-class generate tests (circle work-charge totals, decimal spacing, near-tangency counts) exercise these same paths. They were not taken up, and the difftest covers decimal steps in circles.
- Difftest `t_line_family`: 30 cases, which are 6 fields × 5 family sets:
  - the fields are a plate, a plate with two holes, a concave shelf with a hole, a triangle, a disk and an annulus;
  - the family sets are continuous, dashed, dashed with dots, dots only, and a two-family crosshatch.
  The two sides are compared on refusal, on line and dot counts (exact), and on stroke length and endpoint sums (1e-9 relative). All 30 agree: 28 match to the printed digits and 2 are refused by both. The refusals are the 45° dashed set on the shelf and on the triangle, where a member passes within rounding of a vertex and the contact is `Undecided`. That is the certified method's answer, not a defect. scx gives 7,890 marks in all. The record is `line_family_pin.txt`.

**Bugs.** None found in the pin's method. One brief path was wrong (the pin's files live under `solidcore/crates/...`).

**Checks.** On the lane:
- `cargo fmt` is clean.
- `cargo clippy -p scx-planar --all-targets -- -D warnings` is clean, before and after the main merge.
- `cargo nextest run -p scx-planar`: 315 passed.
- `cargo nextest run -p scx-difftest -E 'test(t_line_family)'`: 1 passed ("30 inputs, 30 agree, 7890 scx marks, 0 mismatches").
- `cargo run -p xtask -- lint`: "lint: passed".
- No wasm run: scx-num, scx-algo and scx-nurbs are unchanged.

**Open.**
- The kernel-api `Hatch` trait facade (`clip_line_family`, `dot_region`): scx has no kernel-api crate. It goes with the app-facing facade when one exists.
- Arcs and general curved boundaries, and several circular holes: the pin refuses them too.
- A pin port of the app's PAT reader: none exists at the pin.

**Sources.** The pin at 0cd414fdb7: `solidcore/crates/solidcore/src/prism/profile/line_family.rs`, `line_family/{phase,clip,generate,support,budget}.rs`, `line_family/clip/circle.rs` and their `*_tests.rs`; `solidcore-ops/src/profile.rs`.

## PT16 as built (12-02)

Row PT16 (offset, shell and thicken when the topology changes). Spike order, by cases unlocked: the three naming cases (one change, three cases), the rounded-box shell (one case, a closed-form carry), the cone shell broken by a hole (one case, scx-local's replace trace), the frustum-on-ledge shells (three cases, the pin's general offset executive). Built in `scx-offset`, two commits.

**Built.**

- **Named refusals** (`closes.rs`; the pin's `FaceCloses`, #19904, and `PastSide`, #18564, from `k/offset/offset_executive`). Where `offset_faces` refuses with `Unsupported(TopologyChanges)` or a cone past its apex, the pin's two checks are read on the moved closed-form surfaces: a face between two faces whose meridian lines meet inside its band closes (`FaceCloses { face, beside, largest }`), and a moved plane beside an unmoved sphere, a cylinder across it or a torus about its normal that leaves the side's extent is past it (`PastSide { face, side, largest }`). `largest` is how far the move could go, a closed form. The shell and thin routes call the inner `offset_faces_by`, so their own fallbacks are unchanged. New error variants `OffsetError::FaceCloses`, `OffsetError::PastSide` (kind Refused). Cases: cut-ball cap out 25 is `refused:PastSide`; ringed countersink cone -2 and +2 are `refused:FaceCloses`.
- **Smooth carry** (`smooth.rs`). A body whose faces are all planes, cylinders, cones, spheres or tori, every face asked at one distance and every edge between faces with one tangent plane, is offset whole where the face-by-face join refuses it: each face on its closed-form offset (`offset_over`), its pcurves under the offset's `UvMap` (a line by the matrix; a cylinder's angle line on the rescaled turn), each line edge moved by its constant `d n` and each circle edge regrown about its moved centre, every edge checked at 9 points on both new surfaces to the zone, then the executive's gate. It is the extension of `CO22` (`revolved.rs`) to faces not about one axis. Case: `issue460-rounded-box-r3-shell-in-2-closed` now builds to truth (Steiner volume).

**Decisions (proposed ruling).**

- Naming: port the pin's two checks as given, on the error path only. For: zero added work on built cases, the pin's names and its `largest`. Against: the band check reads only cylinder and cone axes, as the pin's does. Adversarial: countersink-cone-moves-out-3.5 (truth = volume) is not named (still `unsupported:TopologyChanges`), so no truth case is refused by name.
- Smooth carry instead of the pin's general executive for the rounded box. For: the pin builds the case through its general shell executive (about 31k LOC in area), which is a multi-sitting port; the body here is one smooth closed surface, whose offset keeps the topology by construction, and every piece is a closed form; same precedent and checks as CO22. Against: it departs from the pin's method (stated reason: size, and the closed form is exact); it is not marked Sampled, following CO22, which uses the same sampled edge check. Adversarial: a body with a sharp edge, two distances, an unasked face or a radius that collapses is turned down and keeps the join's refusal (test: rounded box at -3.5 is refused).

**Work counts** (side-channel, uncommitted timing and call counts on the full offset_replay run). Both additions run only when the join has already refused, so every case that built on main does no added work. Smooth carry: 29 calls over offset_replay, all on refusal paths; 28 turned down in 70 ns to 8.7 us, the one carry (issue460) 1.2 ms, budget work 0 (closed forms). Naming: runs once per refused `offset_faces` with TopologyChanges or a cone past its apex.

**Tests.** `tests/offset_closes.rs` (5): ringed countersink -2 names the ring with `largest = 0.01 cos θ`; +2 names the cone with `largest = 2 sin θ`; -0.005 builds; cut ball cap 25 is PastSide with `largest = 20`, 10 builds; the shell keeps its own routes. `tests/offset_smooth.rs` (3): rounded box offset whole at -2 and +2, both joins, keeps face and edge counts and has the Steiner volume of the core grown by 1 and 5; the closed shell by -2 has the wall's volume; -3.5 is refused. Count file `offset_replay_count.txt`: four lines hand-edited (three named refusals, issue460 to truth); `git diff --stat` shows only those.

**Checks.** fmt; clippy -D warnings on scx-offset and scx-difftest; scx-offset nextest 221 passed, 5 skipped; offset_replay count test passes; `xtask sampled-ledger` 9 sites, 47 cases (unchanged, nothing Sampled added).

**Open.**

- `frustum-on-ledge-shell-in-{0.5,1,2}-open-end-and-lid`: TopologyChanges at a vertex where four faces meet; the pin builds them with its general shell executive. Needs the executive's topology-change handling ported (multi-sitting).
- `cone-side-broken-by-a-hole-shell-in-2-open-bottom`: `Local(Unsupported(Replace(Section{cause: Uncertified})))` from scx-local's replace trace; the general intersection certificate is looser than the approximation. Not investigated.
- `ringed-countersink-cone-moves-4`: stays `refused:Local.Refused.Replace.ConePastApex`, because the cone offset past its apex fails before the checks; the pin re-anchors the cone (`moved_cone_past_its_apex`) and then names it.
- The smooth carry handles line and circle edges only; an ellipse or NURBS edge between tangent faces is turned down.
## PT21 as built (12-02)

Builder PT21, branch `pt21`. Scope as built: the kernel half of the row, the pin's `nurbs::srf_match` (`match_boundary`, `match_plane`), ported to `scx_nurbs_surface::matching`. The face-level half (`app/matchsurf.rs`: `match_surface`, `seam_continuity`, which the engine command `surface_match` calls) is **Open**: it is built on the pin's bridge core (`bridge::{chain, frames, bridge, Continuity, Frame}`, row PT37), which scx does not have yet.

**What the pin does, kept.** The surface is turned so its boundary is `u = u_min`; the target's boundary is mapped linearly onto it, each end to the nearer end of the target's; the surface is raised across to degree `order + 1`, raised along to the target's degree (by at most 3), given the target's inner knots along (at most 64) and its first span across halved (at most 8 times) until the net has `rows + 2` rows. One station per boundary column at its Greville abscissa. Rows by The NURBS Book eq. 3.8: G0 interpolates the target's points; G1 the surface's own derivative across with its part along the target's normal taken off, over `c1`; G2 carries the G1 move into row 2, then adds the vector interpolant of `n (k_T |S_u|^2 - S_uu . n) / c2` (Salvi and Várady). Rows the order does not fix move by `blend` times the row before. The seam (gap, normal angle by atan2, curvature jump) is measured at the stations before and after. `match_plane` sets rows column by column (boundary onto the plane, next row square to it at its old offset; G2 is G1) and refuses a boundary that does not leave the plane to one side. Same refusals as the pin.

**Departures (scx shapes only).** (1) Turning uses scx's exact `reversed` (knot negation) and `swapped`: the pin reflects the knots, which rounds; the turned surface goes back bit for bit. (2) The Greville ends are snapped to the domain ends (scx's `interpolate_on` asks the ends exactly; the mean of equal knots can round off them). (3) Typed `MatchError` causes (Rows, Blend, Rational, Unclamped, NoNormal, TargetEdgeDegenerate, TargetNoTangentPlane, SurfaceNoTangentPlane, NotOneSide, TooFewRows, and context frames Surface and Fit) instead of `invalid_input` strings; `Boundary` is `UMin/UMax/VMin/VMax`. (4) `Matched` carries a `basis`: `match_boundary` is `Basis::Sampled { owed: Owed::MatchSeam }` (new Owed kind, pin source `nurbs::srf_match::match_boundary`; record tag 10 `match_seam`): exact at the stations, the interpolant's between them. `match_plane` is `Basis::Measured`: its rows are set per column, so the seam holds all along. (5) Degree-0 branches dropped (scx knot vectors have degree at least 1).

**Shared with PT22 (control-point editing).** `Boundary` (with `along`, `opposite`), `NurbsSurface::turned`/`unturned`, `NurbsSurface::with_points` (same knots and weights, new net, every check of `new`) and `Net::row_mut`. All new, public, in scx-nurbs-surface.

**Truth tests** (`scx-nurbs-surface/src/matching/tests.rs`, 12): seam checked by exact partials at 201 parameters along the boundary, not just at stations. G0 to a plane's edge: the boundary is the line to 1e-14 everywhere. G1 to the plane: `S_u` and `S_v` level to 1e-12 relative everywhere. G2 to the plane: `S_uu . n` below 1e-9 `|S_u|^2` everywhere. G2 to a parabolic cylinder: gap, angle and curvature jump at the stations to rounding. Rows past `rows` kept bit for bit (5 order and row pairs, no refinement); blend 0 leaves the unfixed row; all four sides with the turn round-trip bit for bit and the opposite side unmoved; a reversed target paired end to end; refinement (degree 2 to 3, two inner knots) reproduces a cubic target edge to 1e-13 everywhere; halving keeps the far side; mirror G1 square to the plane everywhere; every refusal.

**Difftest.** `t_nurbs_surface_match` (recorded, `t_nurbs_surface_match_pin.txt`): `nurbs_surface_match_boundary` (every side pair, G0/G1/G2, three surface and two target shapes, random and multiple knots) and `nurbs_surface_match_plane`, comparing the matched net, knots and row moves with the pin's; seam bounds are not compared (rounding digits after a match). Results: plane 24 inputs agree within `Tol::DEFAULT`; boundary 144 inputs, 22 exact, 61 within `Tol::DEFAULT`, 61 past it only by rounding of a near-zero coordinate, judged by `better = rounding_of_the_net` (same refusals and shapes, every number within `1e-12` of the net's scale, the tolerance `pin_defects::nurbs_surface_elevate` holds a net to; the largest seen about 1.4e-15). No refusal differs.

**Work counts.** No existing path changed: the new methods are additions and `Owed` gains one variant. New code's own cost: about like the pin by construction (same refinement, one interpolation per order, `jet::<2>` per station; each truth test runs in 3 ms or less).

**Checks.** fmt; clippy `-D warnings` on scx-nurbs-surface, scx-num, scx-record, scx-difftest; nextest of scx-nurbs-surface, scx-num, scx-record 614 passed; difftest `nurbs_surface` group 29 passed; `xtask lint` passed; wasm32-wasip1 lib tests of scx-num, scx-algo, scx-nurbs exit 0 (162, 246, 96 passed); after the merge of main, full unfiltered nextest of scx-boolean, scx-make, scx-blend, scx-offset and scx-difftest (the full difftest) 2061 passed, 27 skipped, 0 failed. `cargo xtask sampled-ledger` adds the `MatchSeam` row.

**Open.** (0) The checks after (5) listed above. (1) Face-level `match_surface` and `seam_continuity` and the engine command `surface_match`: after PT37's bridge core lands in scx-features. (2) Certifying `MatchSeam`: bound the seam between stations span by span (the difference of the interpolant and the target's boundary data as a spline, enclosed by its Bernstein coefficients); the plane and polynomial-in-space targets already hold everywhere.

## PT14b as built (12-02)

The two delete_faces rows that PT14 left Open now match. The N-class pin tests from 81 that apply are replay rows.

| Row | Before | After |
|---|---|---|
| `delete_one_round_or_its_ball_corner_on_a_rounded_housing#strip` | unsupported Surface | match-pin (the 11-edge control's volume and faces) |
| `delete_open_rim_of_step_block_keeps_the_unselected_bore` | unsupported MixedLoops | match-truth |
| `fork_52bfef0_ring_fillet_removal.rs`: `to_the_sharp_edge`, `beside_a_spherical_seam`, `beside_a_toroidal_seam` | not replayed | match-truth (closed forms) |
| `fork_52bfef0_ring_fillet_removal.rs::ring_fillet_is_removed_on_a_body_its_caller_names` | not replayed | skip: it tests the caller's naming scheme, not a shape |
| `hang52_defeature_trace_budget.rs::defeature_of_a_filleted_box_face_returns_the_same_body` | not replayed | skip: the face is the pin's 15th by list order and the counts are the pin's own (an ignored failed intersection), not a truth |

**What was built.**
- **Round junction** (`round_junction`, `ball_end`, called at the top of `delete_faces`). This is the pin's kernel `round_junction_faces` and `ball_end` (`crates/kernel/src/delete_face.rs`). Suppose every selected face is either a ball corner or a cylinder strip with four neighbours, two of them planes it rolls on and each of the others a plane or a ball corner, and at least one ball is involved. Then the ball corners at the strip's ends are deleted too. A ball corner here is a sphere with three neighbouring cylinders of its radius whose axes pass through its centre. So the delete is wider than the selection, as in the pin. The pin also checks convexity; scx does not.
- **Round ends closure** (`round_ends`, tried in `close` before `collapse`). This is the pin's `solidcore_ops::trim::remove_round_junction` (one ExtendSurface boundary loop). It applies when the gap's cycle runs `[A, X1, Y1, B, X2, Y2]`: A and B are the planes the strip rolls on, and Xi and Yi are the other strips at corner i. At each end, the rail of X on A is hit with B, and the rail of Y on B must pass through that point Pi. The vertices on A and B merge at Pi. A and B meet on a new line from P1 to P2, and Xi and Yi meet on their section from Pi to the corner vertex. The section of two equal cylinders gives each ellipse twice, once in each sense, so arcs with the same midpoint are one arc, and two different arcs equally near refuse as Ambiguous. Everything is closed-form, so the result is exact and not Sampled.
- **Open rim.** No new closure: `band` already closes the 5-round rim plus its top face. Two checks in `plan` blocked it:
  - `patch_meets`'s "wholly on the material side" now also needs the face's box to lie within one of the patch's zones. The bore under the rim is on the side wall's material side but nowhere near the material the band adds.
  - A band's zones are now each deleted face's box, plus that box joined with each piece it meets, one piece at a time. Before, a box was joined with every piece it met, and the corner rounds' zones grew to cover the bore.
- **Replay fix.** The open-rim row's face filter picked the top plane and dropped the x = 20 round, so it was not the pin's selection. It now picks the 5 rounds.

**Decisions.**
- *No Sampled basis.* Both closures are exact (lines, planes, cylinder-pair conics, and a closed-form hit), so there is no Owed kind to name. `sampled-ledger` is unchanged.
- *Wider than the selection.* This follows the pin's behaviour, which the brief asked to port. Against: a caller who selects one strip gets its ball corners deleted as well. The recognition is narrow (cylinder strip, four neighbours, two rolled-on planes, a ball corner present), so ordinary selections are untouched.

**Work counts** (side-channel eprintln counters, uncommitted and removed; full `t_defeature_replay`, 87 cases):
- `round_junction` ran on all 57 delete calls (117 selected faces). It did 18 face-adjacency walks and no geometry.
- `round_ends` was tried 20 times. One got past the face-kind gate.
- The zone-reach test ran 14 times. It sits last in the `inner` chain, so it runs only when the distance tests already passed, and does box containment only.
- The split band zones grew from 22 to 176 boxes over the 4 split plans. The zone tests (`meets_zone`) went from 10 to 80 box-disjointness checks over 2 calls. All of this is box arithmetic.
- No new geometric work on paths that matched before.

**Tests.**
- The rows above, with closed-form truths: torus 24 pi^2, post with spherical cap 340 pi / 3, plate with boss 24000 + 1000 pi, and open rim 8 (240 - 18 (1 - pi/4) - 1.5625 pi). The strip is held to its control round's volume and face count.
- scx-local cannot build `scx_blend` rounds, because scx-blend depends on it, so these stay replay rows.
- `defeature_replay_count.txt`: only these lines moved (2 changed, 5 added).

**Open.**
- *Convexity.* `round_junction` does not check convexity as the pin does. No row needs it yet.
- *The remaining N-class tests.* 81's other N-class rows under the pin's delete paths are already replayed (delete_face, issue_3218, fillet_removal_check), need `.smb` operands (issue_3093), or test the pin's exact-only configuration, glue or imprint, or internal units. None of those is a shape scx can be held to.


## PT16b as built (12-02)

Row PT16b (the pin's offset executive on the path of the four pin=built rows PT16 left Open). Traced first: the pin's `solidcore-ops` tests for the two families run under `-C instrument-coverage` (llvm-cov), giving the lines of the executive each family runs. Both run about 7k of its ~31k lines (`offset_geometry_creation` 2.4k, `p1` 1.1k, `p2` 1.0k, `edgeuse` 0.55k, and the rest); the ledge alone runs `step_gaps` (724 lines against the hole's 151): `close_loop_gaps`, `cap_vertex_gaps`, `cap_gap_polygon` and `p1::make_cap_face`. The hole's refusal in scx is not in the executive at all: it is the section trace of scx-local's face replacement.

**Built.**

- **Loose traced section taken by the pin's span test** (`scx-local/src/replace.rs`, `scx-ssi/src/general/sampled.rs`). The replace's traced section refused a branch `Uncertified` where its certificate (2.46e-5 here) was looser than the approximation tolerance (5e-6). The pin's intersector takes such a branch by its sampled span test (`surface_intersector::test_span_accuracy`), which the Boolean already ports (`BO40`, `refit` and `sampled_deviation`). Both move from `scx-boolean` into `scx-ssi::general` so the replace takes the same method; the Boolean calls them there unchanged. The replace's own sections (not draft, delete or extend) take a branch that refits within the tolerance once no surface is continued (the existing `no_wide` retry runs first), and every edge built on it is recorded `Basis::Sampled { owed: Owed::TracedSpan }` with its sampled deviation. Reuses `Owed::TracedSpan` (same pin method, same owed proof). One fix in the shared march: a Hermite span is halved on the first-order deviation the whole is judged by, not only the pin's distance test; the cone's branch had a span the pin's test passed at 5.46e-6, which failed the whole. Case: `cone-side-broken-by-a-hole-shell-in-2-open-bottom` builds to truth (`built sampled owed=TracedSpan`), the pin test `a_cones_side_broken_through_by_a_hole_past_its_seam_shells_to_its_closed_form` (offset/tests.rs:351), already replayed by `offset_replay`.
- **offset_replay marks Sampled builds**: a build at its truth whose body owes a proof ends its line `built sampled owed=<Kind>`, so the ledger counts it; it ranks as its landing.

**Decisions (proposed ruling).**

- Reuse the Boolean's BO40 refit in the replace, Sampled, rather than port the executive's own section. For: the pin builds this case with the same intersector test; one implementation for both callers; no tolerance raised. Against: the replace now owes `TracedSpan` too (one more site in the ledger). Adversarial: draft, delete and extend keep refusing a loose branch (their `Work` has `sampled: None`), and the wide plan still retries without continued surfaces before any refit, so cases that certified before take no sampled branch.
- The stricter Hermite span test. For: it only halves spans the whole would have failed, so a branch that refit before refits to the same spans. Against: a branch with a sample the first-order solve cannot place is now halved until the span cap or budget share, where before it was refused after one pass.

**Work counts** (side-channel, uncommitted). Hermite span tries over the booleans difftest (every branch the Boolean refits): 37 on main, 37 here, the same branches and spans. The replace's refit runs only on a loose branch once no surface is continued, where main refused: over offset_replay it runs once (the cone hole, 144 spans before the stricter test refused the whole; after it the refit passes at 4.96e-6). Every case that built on main does no added work.

**Checks.** fmt; clippy `--all-targets -D warnings` on scx-ssi, scx-local, scx-boolean; nextest of scx-ssi, scx-local, scx-boolean, scx-offset, scx-make, scx-blend: 1847 passed, 31 skipped; offset_replay count test passes (one line changed, re-blessed; the file's `#` summary lines were stale on main and are rewritten by the bless); `xtask lint` passed; `xtask sampled-ledger` 12 sites, 49 cases after the merge of main (`TracedSpan` gains the replace site and the cone-hole case).

**Open.**

- `frustum-on-ledge-shell-in-{0.5,1,2}-open-end-and-lid` (three cases). The pin builds them in `step_gaps`: at the vertex (±r, 0, 0) where the cone, cylinder, side plane and ledge meet, the four offsets do not meet in one point (the cylinder and side plane are tangent along the edge below it), `close_loop_gaps` closes each face's loop there with a straight segment, `cap_vertex_gaps` chains the segments into a polygon, and `cap_gap_polygon` with `p1::make_cap_face` fills it with a new plane face (the trace runs `cap_gap_polygon`, not `widen_face_over_polygon`). Route in scx: a vertex cap in `scx-local` after the replace's `GapDoesNotClose` at a vertex whose faces' new surfaces have no common point: split the vertex into the polygon of the pairwise meets, add the plane face, Sampled under a new kind (`Owed::VertexGapCap`, pin `cap_vertex_gaps`). That is a topology edit the replace does not make today (it moves vertices and edges, never adds a face); not started in this box.
- The pin's executive unit tests in research 81 (N class: `p1`, `p2`, `edgeuse`, `step_gaps`) test its internal structures (edgeuse order, extension cache, segment chaining); none maps onto scx's replace. The step_gaps polygon tests (`a_curved_side_bounds_area_its_corners_do_not`, `a_curved_segment_is_bordered_only_by_an_edge_along_it`) come in with the vertex cap.

## PT22 as built (12-02)

Builder PT22, branch `pt22`. Scope as built: the net edits of the pin's `nurbs::srf_seam` and `BSplineSurface::net_ties` / `Surface::displace_cpts` in `scx_nurbs_surface::net_edit`, and the face level of ops `surface_cvs` (`face_net`, `tied_points`, `move_face_cvs`, `move_face_net`, with its `follow` and `splice`) in `scx-local` (`cvs.rs`), not scx-brep as the row proposed: the face rebuild is a local operation on a body (`Cx`, `Done`, `LocalError`) like the other face edits there. The pin's kernel `face_editable_sheet` (an analytic or planar face as an exact NURBS form or a Coons spline) is **Open**.

**What the pin does, kept.** `seam_twins` pairs two surfaces' rows along a side each way round (clamped ends, degree, knot count, knots and weights mapped affinely, points within `tol`), or names the first mismatch (`SeamMismatch::{Unclamped, Degree, KnotCount, Knots, Weights, Points}`). `net_ties` groups the points of a net that closes or meets at a pole. `displace` moves points by shares of a delta, all or nothing; `net_weights` gives rows, columns or points with a linear or smooth falloff by index distance (falloff does not cross seams, as in the pin). On a body: a face has a net when it is the whole box of its NURBS surface, untrimmed (as `nurbs_sheet` makes it). A move follows ties and seams with a worklist until nothing is left (`follow`); `splice` sets each edge on a moved side to the moved surface's iso curve there, moves the vertex at each moved net corner (decided from the net, not from coordinates), runs a line between planar faces on to a moved vertex, and gives a planar neighbour the moved edge while its control points stay in the plane within the zone. Refusals by name, as the pin's: `NetUnsupported::{NotNurbs, Holes, Trimmed, SeamMismatch, EdgeLeftBehind, LeavesPlane, Neighbour}`, and the kernel's refusals as `NetRefusal::Edit`.

**Departures (scx shapes only).** (1) Exact throughout: the edited faces keep their pcurves (axis lines of the box, exact for the moved surface too), and a moved edge is the iso curve itself (or its reverse), so nothing is fitted and nothing is owed (no Sampled, no Owed, ledger unchanged). (2) Typed errors in `LocalError` (`LocalRefusal::Net`, `LocalCause::Net`, `LocalDefect::NetEdit`) instead of strings; `SeamMismatch::Unclamped { first }` for the pin's `{ a }`. (3) The operation checks the document and the stop as every scx-local edit does.

**Truth tests.** `scx-nurbs-surface/src/net_edit/tests.rs` (10): falloff closed forms; index-distance weights; ties of closed, doubly closed and pole nets; a tied point's move keeps a closed seam shut; a soft move keeps poles and seams; displace by shares, all or nothing; twins move together and keep a two-surface seam shut along its length; twins pair the way the rows run (reversed, affine knots); each mismatch named; closed rows pair the way they run. `scx-local/tests/net_edit.rs` (9), each result passing the import check as one sheet: an inner point moves the surface (closed form of the biquadratic at its middle) and no edge; a corner moves its vertex and both its edges; a seam point moves both faces' rows and the seam stays one curve (the neighbour's inner point unmoved); a soft move up to a seam keeps it shut; a seam of two degrees refuses a move on it by name; a planar neighbour takes a moved edge in its plane and refuses one out of it (`LeavesPlane`); a corner a plane's line ends is `EdgeLeftBehind`; a face with no net says why; two half moves equal one move.

**Difftest.** `t_nurbs_surface_seam` (recorded, `t_nurbs_surface_seam_pin.txt`): `nurbs_surface_seam_twins` (three surfaces, every side pair, twins with no change, a point moved, the degree, the knot count, a knot), `nurbs_surface_net_ties` (open, closed one or both ways, poles), `nurbs_surface_displace` (one to six shares, an index past the net). Results: seam_twins 240 inputs, net_ties 16, displace 12, all exact; no refusal differs.

**Work counts.** No existing path changed: the kernel methods and the local operation are new; `LocalError` gains three variants. The new operation's own work is reported (`Report` steps: follow steps, moved curve points and moved net points), linear in the points moved and the seams crossed, as the pin's.

**Checks.** fmt; clippy `-D warnings --all-targets` on scx-nurbs-surface, scx-local and scx-difftest; full nextest of scx-nurbs-surface and scx-local 332 passed; difftest `t_nurbs_surface_seam` 3 passed; `xtask lint` passed; wasm not needed (scx-num, scx-algo, scx-nurbs unchanged); the full difftest after the merge of main is in the hand-back.

**Open.** (1) `face_editable_sheet`: an analytic or planar face given a net (exact NURBS forms, Coons spline). (2) A neighbour on a curved surface other than a net face, and a net face with a trimmed or non-identity pcurve (refused by name, as the pin refuses the first). (3) The pin's `rebuild` of a net to a new point count.

## PT13 as built (12-02)

Builder PT13, branch `pt13`. Scope as built: one method of the pin's, the march of a surface pair from its seeds, now also runs where scx's field path cannot resolve a square; the line skip of the coincidence check (bo41b, the pin's `IsLine` before its coincidence check) is merged in. The rest of the row is classes that need more of the pin's leaf and march SSI than one sitting, recorded below for later rows.

**Classes found (probed at the refusal).**

| Rows | Pair | Class | At the refusal |
|---|---|---|---|
| 4092, 012 | two perpendicular cylinders (R 3, r 1.5), internally tangent at one point | tangent node: two branches cross where the surfaces touch | normals 1e-4 deg apart, distance 6e-12, field `Unresolved` |
| 3897 | torus and cylinder | tangent touch near the rim of the net side's extent | normals 3e-6 deg apart |
| 4305 | plane and NURBS | crossing at a corner of the NURBS extent | 90 deg, the field side's point 1.1e-5 outside its extent |
| 5037 | plane and NURBS | the surface tangent to the plane along its rim | normals parallel along the rim |
| report-fillet-g2-corner | NURBS pair with a field side | a square the field path cannot resolve | the march traces it |
| 3604, 1615 | loops | solve floor at the Iso and Crit roots | not the field path |
| report-fillet-curvature-three | field side | the field `branch` closure; the march refuses too | |
| 2891 | | Uncertified | |

**What the pin does, kept.** The pin traces every pair by its march from the seeds of its subdivision (FindInteriorCurves): it skips a leaf pair whose normals are within 5 deg at the seed or 2 deg at the solution, so tangent touches are dropped and only crossings are traced. scx keeps its field path first where a side has an implicit form; where that path refuses with `Unresolved`, `general::traced_here` now runs `marched` (the survey's plans, shared rims, valleys and the march, unchanged code moved into one function) on the pair, in the one order of the operands the march takes (`key`), so the bits do not depend on the call order. As the pin skips a pair whose normals lie within 5 deg at its seed, the march runs only where the normals at the feet of the refused square's middle lie more than 5 deg apart (`crosses_at`); a tangent node or touch keeps its refusal unmarched. Where the march refuses too, the field path's refusal is kept, so every other refusal reads as before; `Stopped` and `Budget` pass through.

**Departures.** None of method. The march's answer carries its own certificate, judged by the caller as before (g2-corner: to the intersection 6.25e-5, on the surfaces 1.55e-5 and 1.32e-5); no new Owed, no new record tag. Ledger: `p4::trace_step` and `p4::trace_curve_with` partial to `scx_ssi::general::march::March::walk` (their bounds and the end at a singular point).

**The march's bounds (PT13 finish).** The march now spends the caller's budget (no share of its own) and is bounded as the pin bounds its traces (p4.rs): a walk takes at most 5000 steps (`MAX_WALK_STEPS`, the pin's `MAX_TRACE_POINTS`, upstream's `TraceTooLong`) and the march tries at most 50 000 steps over all its walks (`MAX_MARCH_TRIES`, the pin's `MAX_START_LOOP_TRACE_STEPS`, HANG-52); past either it is `Stalled` where it got to, and the field path's refusal is kept. The runaway in `a_ball_with_its_poles_on_or_near_a_rolls_face_is_cut` (past a 30G cap) was a walk into the sphere's pole on its `u` seam: moved across the seam, the walk left by the same seam at once with no travel (the tangent's uv velocity points out of the extent on both sides there), and hopped from side to side for ever, a run and a seam node per hop. A walk moved across a seam that leaves by that seam again at once, short of a quarter step, now stops there `Stalled`, as the pin's trace ends at a singular point. The test passes in 22 s under an 8G cap (main 19 s); its march stalls after 22 031 tries and the field refusal stands. Case moves (on main f1782c14): g2-corner builds (truth+pin); no other row of the booleans, fillets or blend replay moves. The march changes no route of PT11e's 3x2 corner or PT10c's rib cut: `1207-fillet-bar-top-edge-and-boss-arc-together#3` reads the same with and without it.

**Work counts (instructions:u, best of 3, main de71afe8 against this branch).**

| Row | main | branch | change |
|---|---|---|---|
| 4092 | 4.9151e9 | 4.9150e9 | -0.003% |
| 012 | 4.7629e9 | 4.7633e9 | +0.009% |
| 3897 | 6.1547e8 | 6.1596e8 | +0.08% |
| 5037 | 2.2011e9 | 2.2039e9 | +0.13% |
| 4305 (refused) | 1.6595e9 | 1.6898e9 | +1.83% |
| curvature-three (refused) | 1.7703e10 | 1.7923e10 | +1.24% |
| g2-corner | 5.187e10 refused | 7.668e10 built | +48% |

4092, 012, 3897 and 5037 do not march (the 5 deg guard). 4305 and curvature-three march and refuse in the survey's plans: each has one candidate pair, which `examine` halves to the resolution (231 and 254 boxes) and refuses `Unresolved` (4305 at (5.0, 30.000003, 9.5), at the field path's refusal; curvature-three at (0.489, 3.058, 8.0), 2.8 mm from it). Skipping the march leaves +0.15% and +0.006% (the guard's feet); the swapped survey of 4305 is 1.6e6 of its 3.0e7. The pin has no plans proof and no test before its march to port; reordering cannot fail sooner with one pair. Both rows are pin=built, so the cost is the march the pin also runs; it goes when the plans refusal at a resolution pair is answered (open 3).

**Open.** (1) Tangent node (4092, 012): the pin's crossing branches at a touch point. (2) Tangent touch and tangent along a rim (3897, 5037): the pin drops touches; scx must say so as a typed answer, not refuse. (3) The plans refusal of 4305 (a crossing at an extent corner, likely a defect of the extent test) and of curvature-three: answering them builds both rows (pin=built) and takes away the +1.8% and +1.2% they now pay. (4) Solve floors in the loops (3604, 1615) and curvature-three's branch closure in the field path. (5) The pin's drop of a coincident curve as a range (`drop_and_trim_curve_in_context` with `surface_drop_curve`, about 8k lines) for 4829: scx has closed-form drops only (`scx_surface::project::drop_curve`), so a NURBS drop is a row of its own (PT13b). (6) A pole met inside an extent (not on a seam) still ends a walk only by the step bounds; no case needs more.

## PT13c findings (12-02, WIP)

Builder PT13c, branch `pt13c`. Not built: no code is merged and no case moves. These are the probes at each refusal and the design they point to, for the next sitting.

**Tangent node (4092, 012).** On main the node cell stalls `Unresolved` at level 20. The Hessian of `g` is proved indefinite there (g_ss about -2.3e-11, g_tt about 1.2e-10), so the cell is a proved saddle, but `split_into` stops at the rules' floor before the square's diagonal reaches half the tolerance, which a node square needs. When a proved saddle is let split past the floor (it has at most one critical point and no loop), the node group of 8 squares spans 1.049e-5 against the tolerance 1e-5, and `node_arcs` refuses it. This is research 73 section 26.2 decision 7: at a tangent node the rounding floor (about sqrt(rounding/lambda)) is wider than the coincidence. When the group is also let through, the field path answers, and the boolean then refuses `Uncertified` at (-5, 24.45, 36). The branch through the node is loose (to the intersection about 1.05e-5 against `Resolution::approx` 5e-6), and `sampled::refit` cannot certify it: its `onto` Newton is singular where the normals are parallel, and `sample_deviation` refuses at `SAMPLED_PARALLEL`. The march does not help either (it is gated off by the 5 deg guard and, without the gate, refuses `Unresolved` at the node in the survey).

**Tangent touch (3897).** The stall is `Unresolved` at level 24, not a saddle. g_ss is about -2.5e-11 and g_st and g_tt are about 0, so the Hessian is degenerate along t: a tangent valley that runs out to the rim of the net side's extent (x -79.815, y about 0). `valley::piece` returns no valley there.

**Tangent along a rim (5037).** The stall is `AlongRim` at level 0. The plane's NURBS partner piece lies in the plane z = 0 (every coefficient of `g` is about 0) over x -46..-44, y -25.12..-25.0. The screen finds it `within`, but `overlap()` gives no affine map onto the plane's uv (the piece is not affine there), so it falls to a band. `runs_along_the_rim` then fails, because `h` is not strictly signed on the rim, and the cell refuses `AlongRim`. This is a coincident patch, not a touch: dropping it as the pin does is right only if its faces then merge as coincident.

**What answering them needs (the one design).** The pin's span test (`test_span_accuracy`, p1.rs) judges a traced span by its 3D tangent angle and the Hermite deviation, with no normal-angle test, so the pin keeps spans through a tangency that scx's sampled test refuses. One typed answer covers all three tangency classes:
1. A tangent node or touch whose group lies within the rounding floor's span, but wider than the coincidence, is accepted as a located tangency (decision 2's wide touch, extended to nodes), carrying a named Owed tag from 35, 45 or 46 and a sampled-ledger row.
2. `sampled::refit` takes near-tangent samples by the pin's rule (the surfaces' points within tolerance of each other and of the curve), instead of refusing parallel normals, under the same tag.
3. A coincident rim patch (5037) needs a non-affine overlap (a sampled coincidence on the piece) before it can be dropped.

Items 1 and 2 also cover tangent contact lines such as the cylinder/NURBS line of 4305 at (10, 35), z 9.5 to 10.5: the curve is within 3e-13 of both surfaces, and only the refit refuses (1.00000006e-5 against 5e-6). That row still waits on the corner settle (PT13d).

## PT13f as built (12-02)

Builder PT13f, from the PT13c findings above. Owed tag 45, `TangentContact`.

**What the pin does.** `SurfaceIntersector::test_span_accuracy` (intersect/surface_intersector/p1.rs) takes a traced span when its 3D tangent turns by no more than `this_ang_tol_rad` (20 degrees by default), and when, at five samples, the two surface points and the curve point are within the approximation tolerance of each other. It has no normal-angle test, so a span through a tangent node or along a contact line is taken by that measure alone.

**Built.**
- (1) Wide node groups (`scx_ssi::general::zeros`). A proved saddle square already within the tolerance in space now splits past the rules' floor towards a node square (`split_into`), but only while its rounding floor (below) still lies inside it. Wider saddles stop at the floor, as before: unbounded, the exemption cost blend replay 0.84%, and within the tolerance it fires on six squares there (0.39%), groups that refuse later. Every quarter of a saddle inherits the Hessian bound and is a saddle too, so without that bound the squares in the rounding blob multiplied to `MAX_LEVEL`, and one booleans case ran past 30 minutes in `Cell::assemble`. A node group wider than the tolerance is taken when two things hold. First, every member's rounding floor lies inside the square: `sqrt(rounding / |lambda|)` in the square's unit square, with `|lambda|` bounded below by `-det / |H|_F` over the carried Hessian bounds (`Square::floor_span`, research 73 §26.2 decision 7). Second, the group is within the tolerance plus that floor on both sides. Otherwise it is refused as before. The arcs state the group's width as their error. A near miss whose branches pass wider than the floor stays refused: the near-meeting bores at d = 1e-5 to 2e-5, whose squares have their floor outside the square (u about 3.1), are refused as before.
- (2) The refit's near-tangent samples (`scx_ssi::general::sampled`).
  - `onto` uses the branch's own derivative, moved into the first surface's tangent plane, where the normals are parallel (`SAMPLED_PARALLEL`). It does the same where the normals' line turns more than the pin's 20 degrees off the branch, which is rounding beside a tangent node. That end is marked `tangent`.
  - `sample_deviation` judges a sample with parallel normals by the pin's measure: the larger of the two surface points' distances to each other and to the curve.
  - `hermite_spans` adds the pin's tangent-turn test on a span that touches, when the span is longer than the tolerance.
  - `refit` and `sampled_deviation` return `Taken { dev, owed }`. `owed` is `TangentContact` where any sample or span end touched, and `TracedSpan` otherwise. The Boolean records each edge with its own tag.
  - A branch end at a tangent node takes its direction from its span's chord. This applies where the normals are within `NEAR_PARALLEL` (1e-8, squared sine) of parallel, where the end is tangent, or where the span is within the tolerance, a piece inside the node's group. There the guide's derivative turns at the node it was joined through: 4092's guide gave (0.71, 0.70) where the branch runs (-0.82, 0.58). The normals' line is then kept only within 20 degrees of the chord, and the chord gives its sign. Other ends are as before, and the refit path costs nothing more on blend replay.
  - scx-local's `replace` still takes `TracedSpan` only, so a tangent branch stays refused there.
- `Owed::TangentContact` (scx-num) is wire tag 45, `tangent_contact` (scx-record). It ledgers against the pin's `test_span_accuracy`.

**Moved.** 4092 and 012 (the tangent node) are built, Sampled under `TangentContact`, against their truth (booleans_count re-blessed from `unsupported ssi_pair` to `built sampled`; the record also owes `NurbsEdgeFoot`). The node group of 8 squares (1.049e-5 against tol 1e-5, floor 3.1e-6 per side) is taken, and each branch refits with its ends at the node oriented by the chord. The imprint walk had refused there: a branch left the node about 90 degrees off its chord, and the walk could not order it against the face boundary. 4305 still refuses `ssi_pair`: its contact line refits (TangentContact, 4e-14), and the rest is PT13d's corner settle. The pin's op-only cost was not measured: no op-only knob exists in the difftest (as in PT15e).

**Tests.**
- `a_tangent_contact_line_is_taken_by_the_pins_measure_and_owes_its_proof` (scx-boolean): two coincident planes are taken under TangentContact, and the same pair lifted 1e-4 apart is refused.
- No scx-ssi corpus test of an exact tangent node: the saddle `z = -xy` against `z = 0` reaches the floor with squares wider than the tolerance, so it is still refused under the narrowed exemption. 4092 and 012 in the booleans difftest cover the path.
- The scorer's refusal test now uses `z = x^2 y` against `z = 0` (a contact line through a node). Its old pair was this tangent node, which is answered now. The old inline truth there was not the intersection.

**Open.** (a) The node's null directions (the relative form's) would give the branch direction exactly, where the chord only tends to it. (b) The floor bound is computed from the carried Hessian bounds without directed rounding, and it is not a proof that the node lies in the group. That is why the tag is Sampled.

## PT13g as built (12-02)

Builder PT13g, from the PT13c findings above (tangent touch, 3897). No new Owed tag: the branch refits under PT13f's `TangentContact` (45).

**What the pin does.** `tangent_curves::find_tangent_curves` and `TangentTracer::march` trace a tangent curve within both surfaces' domains, and the span test (`test_span_accuracy`) takes it by the pin's measure. The rim circle that a torus tube and a cylinder share is traced, and the crossing that leaves the rim outside the cylinder face is clipped away.

**Built.**
- (1) `scx_ssi::general::valley::piece` screens each square against the field side's face boxes that the piece meets (`FieldRules` partners, `boxes_apart` at the tolerance), as the cell screen does. The squares off the face were the ones that refused.
- (2) A *rim strip* (`valley::rim_strip`). It is tried only at the depth floor, where the piece would otherwise refuse, so other pieces pay nothing. It answers a square that lies on the net side's rim (not a glued seam), within the coincidence whole, and whose box past a strip `tol / (8 |S_d|)` wide along the rim edge is apart from every partner box. Every exact common point of the faces in the square then lies within tol/8 of the edge, and the edge is the square's floor, in chords with sag within half the bar. This is modelled on zeros' `RimSpan`.
- (3) `scx_ssi::general::sampled::hermite_spans` halves a span whose chord runs along the surfaces' common normal at a tangent end, where it used to refuse. The rim branch is a half circle whose end-to-end chord is parallel to the normal, so projected into the tangent plane it has no direction. A halved span's chord does have one.

**Moved.** booleans `sweeps/3897-sweep-ring-along-a-short-arc-joined-to-a-collar#6` went from `unsupported ssi_pair` to `built truth+pin`. No other status changed across the fillets, booleans and blend_replay corpora.

**Cost.**
- Per-case check against main 5d64fcb4c, on 952 cases: total 1.000.
- 3897 refused at 0.130 G on main; it now builds at 1.40 G. The op alone is 1.394 G against the pin's 4.662 G (0.30x).
- 851-fillet-arc-top-edge-9-5 and -full-wall-height still refuse, at +0.7% (0.2 M instructions). The pin builds 9-5, with an op-only cost of 10.48 G against scx's 0.026 G refusal, so the rise is accepted under the 12-03 rule.
- A first form tried the rim strip on every square. It cost those two cases +2.7%, so it is now tried only at the depth floor.

**Tests.** `a_torus_touches_a_cylinder_along_their_common_rim` (scx-ssi tangent.rs) covers both paths. Over all three forms, the rim is traced as Seam-joined branches of total length 5π on the truth, and each branch refits under `TangentContact`. On main it was `Unresolved`.

**Open.** (a) The strip proof uses the piece's partial bounds `|S_d|`, not the square's, so a strip is wider than it needs to be. (b) The floor at depth 14 makes about 32 strips on 3897. A coarser try would need its own cost gate on the refusing pieces.

## PT20 as built (12-02)

Covers PT20 (IGES export) and PT24 (IGES import), both in the new crate `scx-iges` (layer 8, after
scx-step).

**What the pin does.** `iges_export_bodies` (iges_out.rs) writes each body as a 186 manifold solid
over a 514 shell, 510 faces, 508 loops, one 504 edge list and one 502 vertex list, with each face's
surface and each edge's curve as IGES geometry. `iges_to_step` (iges_in.rs, iges_in/) parses the
file and restates it as a STEP exchange that the STEP reader builds. A 186 keeps its topology. The
144, 143 and bare 128 surfaces are sewn: piece ends within tolerance become one vertex, near misses
up to 0.1 mm close onto the vertex most pieces agree on, and faces that share edges form shells,
one body per connected piece. Assemblies (402, 308, 408) become a product tree, and colours become
styled items. Unread entities become warnings, and the file is refused only when nothing reads.

**Built.**
- `write_bodies(&[Body], &WriteOptions, cx) -> Result<String, IgesError>`. The export is the pin's
  entity layout. Faces and edges are mapped by scx-step's ISO 10303-42 mapping (`write::geometry`
  is now public), and solids and sheets are split by `scx_step::write::layout`, which is pulled out
  of the STEP writer's `body`, so both writers decide a shell's role in one place. Loops are
  reversed and the face flag is set as the STEP writer does it. Output is deterministic and has
  80-column lines with the section letter in column 73.
- `read(text, max_bytes) -> Result<File, IgesError>`. This is the fixed-form parser. It handles
  Hollerith strings, delimiters named in the global section, units and resolution. A directory
  entry that shares its way past the parameter data is refused (pin
  `directory_entries_cannot_share_their_way_past_the_file_size`).
- `to_step(&File) -> Result<Translated, IgesError>` and `import(text, &ReadOptions, cx)`. These are
  the pin's translation, ported method for method: brep, brep_shell, brep_face, brep_edge, the
  grid sewer, orient, write_shell, curves (110, 100, 102, 104 form 1, 126), surfaces (128, 108,
  190, 192, 194, 196, 198, 120 including the arc cases, 122), the 124 chains, and trimmed surfaces
  (144 with 142, 143 with 141, bare 128 natural boundaries, head_to_tail, near-miss sewing,
  connected pieces). The guards are kept: depth 32, curve work, list sizes, and composites that
  contain themselves. It is written on scx_p21's Writer and part42 geometry types.
- Typed errors. `IgesError` has the variants Line{line}, Entity{de, typ, what: Malformed},
  Unsupported{de, typ}, Limit, TooLarge, NoGeometry, Step and Exchange. Each has a stable name
  (`iges_spline`, `iges_cycle`, `iges_conic` and so on), and there are no panics. Skipped entities
  are listed in `Translated::skipped`, which is the pin's warnings.

**Departures.**
- (a) A sewn shell counts as closed only when every loop also runs vertex to vertex. The pin only
  counts edge uses, so a box with a 0.5 mm trim gap became a CLOSED_SHELL whose loop was broken.
  That shape is a wrong body, so it is fixed here.
- (b) `read` honours `max_bytes` as given (the pin's `set_max_bytes`).
- (c) There is one product, "Import". The pin's product tree is not built (see Open).

**Home decision (proposed ruling).** A new crate, scx-iges, that uses scx-step's mapping.
- For: one geometry mapping and one import path (the STEP reader), as the pin has it. No copied
  code, and the STEP builder's checks apply to IGES.
- Against: scx-step gains public API (`write::geometry::{curve, surface, surface_normal_agrees}`,
  `write::{layout, Layout, sheet}`), and IGES depends on STEP's forms.
- Adversarial check: a stand-alone IGES builder would need its own B-rep builder, which is
  thousands of lines that the STEP reader already validates. Rejected.

**Costs.**
- The STEP writer's `body` does the same single pass as before: `layout` is the same shell
  classification, moved. No work was added on the STEP path.
- New code: the 14 IGES tests (9 integration, 5 unit: round trips of six solids, three sewn boxes, a trimmed plane, the
  refusals and about 150 damaged files) run in about 0.2 s in total.

**Tests** (`crates/scx-iges/tests/iges.rs`; all files are written by the tests, with no third-party
data).
- Box export structure: one 186, one 514, six 510, six 508, a 504 list of 12 edges, a 502 list of
  8 vertices, 80-column lines, and deterministic output.
- Round trips of a block, cylinder, frustum, cone, ball and torus, each matching its closed-form
  volume within 1e-7.
- Six bilinear 128 patches with disagreeing normals sew into a cube of volume 1000.
- A trimmed 144 plane with a composite outer loop and an arc hole turned by a 124 has area
  256 - 9π.
- Ported from the pin's N-class tests (iges_in/tests.rs):
  - `trimmed_surfaces_sew_into_a_solid`: 6000 mm³ and 2200 mm²;
  - `separate_lumps_...`: two solids;
  - `trim_pieces_that_miss_their_corner_are_closed_onto_it`: exact at 0.01 mm, and open at
    0.5 mm.
- Refusals by name: iges_no_geometry, iges_section, iges_compressed, iges_too_large, iges_spline
  (a zero weight), iges_cycle (a composite that contains itself), iges_conic, iges_pointer and
  iges_wrong_type.
- Hostile input: truncations and one-character damage never panic.

**Open.**
- Assemblies: 402 groups, 308 and 408 subfigures, the product tree and placements. Pin tests:
  groups_and_subfigure_instances..., invalid_assembly_references...,
  surfaces_in_separate_groups_remain_separate_parts.
- Colours (314 and the colour field) as styled items. scx's Brep carries no paint, so this waits
  on presentation support.
- The remaining pin tests:
  - `features_round_trip_through_iges` and `a_drill_point_round_trips_through_iges`, which need
    app features;
  - `an_arc_revolved_about_its_centre_is_a_cap_not_a_ball`, `composite_curve_fan_out_is_bounded`,
    `a_curve_over_a_tiny_knot_span_...` and the reversed-piece trim tests. Their code is ported;
    the tests are not yet written.
- Export of B-spline faces round trip: not yet tested (no NURBS maker used here).
- Entities 118, 130, 140 and 104 forms other than 1 are refused as Unsupported or Conic, as in
  the pin.
- No difftest entry: the pin's IGES functions are app-layer, and no comparable difftest function
  exists.

## PT25 as built (12-02)

**What landed.** `scx_sketch::wire`: the pin's 3-D wire sketch solve (`wire_solve.rs`) ported in scx idiom.
- *API.* `solve_wires(&WireSystem, hold, count, &mut Budget, &Stop) -> Result<WireSolved, Stopped>`. The system is points, curves (`Through`, `Control`, `Arc` runs of points) and `WireConstraint { kind: WireKind, operands: Option<Vec<Operand>> }`, where an operand is a moving point or a fixed place. `None` operands is a reference the caller could not resolve; that constraint fails, as in the pin. `WireReport` gives ok, dof, the failing constraints, `oversized`, `out_of_time` and `uncounted`. `WireKind::measure` is the driven-dimension measure; `arc_through` is the pin's circle through three points.
- *Method.* The pin's, unchanged: groups by union-find, Levenberg-Marquardt per group with forward-mode duals, the stall nudges, arcs rebuilt through their fit points, and the rank count for freedoms. Every constant is the pin's (TOL 1e-10, ACCEPT 1e-6, 200 iterations, 1500 unknowns / 3000 rows per group, 4e9 work).
- *Numbers.* The duals are a private `Dual` in `wire/num.rs` with the pin's cut-offs (sqrt below 1e-150, atan2 when r² > 1e-300), not scx's `Grad`, so the steps are the pin's bit for bit. All results are exact solves to ACCEPT; no `Sampled` basis and no Owed kind.
- *Tests.* 16 truth tests in `wire/tests.rs` check closed forms (lengths, projections, radius 8, cos 60°, plane distance, dof counts).
- *Replay.* `t_sketch_wire.rs` re-expresses 41 of the pin's 50 `wire_solve_tests.rs` tests as scenes at the pin test's own tolerances: 32 match-truth (closed-form results) and 9 match-pin (the pin's failure and refusal behaviour). They are rows of the sketch replay.

**Open.**
- *The application's record.* 9 tests check the pin's sketch record (ids, reference naming, dedup and pruning, refusing hostile or no-op constraints on save). They are listed as the application's, outside scx-sketch.
- *`wire.rs`.* Curve samples and spline polylines for display belong to the application.
- *`profiles3d`.* Its 17 rows are PT40.

## PT16c as built (12-02)

Row PT16c (the pin's vertex gap cap, `step_gaps::cap_vertex_gaps`, `cap_gap_polygon` and `p1::make_cap_face`, with the straight segments of `close_loop_gaps`), for the three frustum-on-ledge shells PT16b left Open.

**Built.**

- **Vertex cap in the replace** (`scx-local/src/replace/cap.rs`, called from `replace.rs`). Where a vertex's new point fails `GapDoesNotClose` and the work takes Sampled results (the replace's own sections; draft, delete and extend keep refusing), the cap: (1) ends each edge crossing the gap at the foot of the old point on its new curve; (2) ends each edge running along it (a seam, a tangent contact) at the neighbour end on its curve nearest its far vertex; (3) closes each face's loop between its edges' two new ends with a straight segment, taken only where it lies on the face's new surface within the tolerance at three samples (a plane's line, a cylinder's or cone's ruling); (4) chains the segments into one closed polygon of distinct corners, takes Newell's plane, and refuses a sliver (twice the area no more than tolerance times perimeter) or a corner off the plane. The build splits the vertex into the corners, re-points the edges' ends, adds one line edge per side and the plane face, writes its pcurves and derives the lineage from the vertex. The sides are recorded `Basis::Sampled { owed: Owed::VertexGapCap }` (new kind, record tag 13) with the largest sampled deviation. Case: `frustum-on-ledge-shell-in-{0.5,1,2}-open-end-and-lid` build to their closed-form truth (`built sampled owed=VertexGapCap`; the cap at (±27.5, 0, 0) is a triangle in y=0 between the cone, ledge and cylinder).
- **The pin's polygon tests** as truth tests in `cap.rs`: `a_curved_side_bounds_area_its_corners_do_not` comes in as its polyline half (Newell's sum, -2 about +z, and collinear corners, a sliver and a skew corner bound no cap); `a_curved_segment_is_bordered_only_by_an_edge_along_it` as a straight side taken on a cylinder only along a ruling, not on a chord. The pin's curved half (an arc's area by its Bezier pieces, `curved_area_vector`) has no port: scx's cap has straight sides only, and no case needs a curved one.
- `scx-offset` test `a_ledge_frustum_tangent_to_its_walls_stays_refused` (OF15's refusal by name) becomes `..._shells_with_a_vertex_cap`: the three shells meet the closed form within 1e-6 and owe `VertexGapCap`. Removed on purpose: the refusal it proved is the case this row builds.

**Decisions (proposed ruling).** The cap in scx-local after the replace's `GapDoesNotClose`, a new face under a new Sampled kind. For: the pin builds these cases this way; one implementation; no tolerance raised; it acts only where main refused. Against: the replace now adds faces, edges and vertices (its module docs say so), and its straight sides cover only rulings and plane lines. Adversarial: a cap is taken only when every passage closes on its face's surface, the chain is unique and the polygon is flat with area; otherwise the original `GapDoesNotClose` stands.

**Work counts** (side-channel, uncommitted). The cap runs only where main refused `GapDoesNotClose`. Over offset_replay: 14 calls, 6 caps (two vertices on each of the three cases), 8 refusals as on main; no surface inversion budget spent (analytic surfaces). Over the scx-offset and scx-local suites: 28 calls, 2 of them in `a_sharp_corner_runs_past_the_first_net_and_is_fitted_again_wider` spend 114 NURBS inversion units each before refusing as on main. Every case that built on main does no added work.

**Checks.** fmt; clippy `--all-targets -D warnings` on scx-local, scx-num, scx-record, scx-offset; `xtask lint` passed; nextest of scx-local, scx-offset, scx-boolean, scx-make, scx-blend, scx-ssi, scx-num, scx-record: 2358 passed, 39 skipped; scx-num and scx-algo lib tests on wasm32-wasip1: 408 passed; full difftest after the merge of main: 578 passed (offset_replay count re-blessed: the three ledge lines and the `#` summary lines); `xtask sampled-ledger` 14 sites, 53 cases (`VertexGapCap` 1 site, 3 cases; the ledger table in 05 regenerated). Record tag 13 (main's highest is 12, `MixedCorner`).

**Open.** A curved cap side (the pin's `curved_area_vector`, Bezier sides) and `widen_face_over_polygon` (the pin's other route for a gap): no case in the replay needs either.

## PI2 as built (12-02)

Task PI2: a logic-level ledger of every non-test function in the pin, plus a checker. The ledger records whether each function's LOGIC has landed in scx, not whether an scx function of the same name exists. Many pin functions may map to one scx function.

**Extraction (MEASURED).** `cargo xtask pin-ledger --list <pin>` parses the pin's kernel crates with syn and walks the module tree from each `lib.rs`. It follows `#[path]` and inline modules, and skips `#[cfg(test)]` and `#[test]`. The crates are solidcore, -ops, -ssi, ssi, -tess, nurbs-grid-mesh, -step, step-export, -record, -convert and -cadir. It lists every fn, method, trait default and nested fn:

- 29,096 functions, 752,243 lines;
- each line counted once: a nested fn's lines are its own, not its parent's;
- the key is `crate::module::Owner::name`, with `#n` added on a repeated key.

`--list-scx` does the same for scx (about 14,260 functions). Areas come from `pin_kernel_files.tsv`. For the other crates: ops → ops; tess and nurbs-grid-mesh → tess; ssi crates → ssi; step, export, record, convert and cadir → io.

**Mapping (JUDGED by rule; the first rule that matches wins).** The rules were run by a scratch script over the `--list` tables; the script is not committed. In order:

- R1: `Debug` impls and debug or print helpers → `not-needed`.
- R2: std trait impls → `replaced` by scx types' own derives and impls. For errors this means typed error causes.
- R3: duplicates within the pin → `duplicate` of `pin:<canonical>`. A duplicate is any of:
  - an exact clone (≥25 tokens);
  - a renamed clone (same body shape after identifier masking, ≥50 tokens);
  - a near clone (MinHash Jaccard ≥0.85 over 5-gram shingles, ≥80 tokens).
- R4: accessors and setters (≤4 lines) → `replaced` by scx fields and constructors (04 §1).
- R5: forwarders (≤6 lines, one callee, no control flow) → `replaced` by a direct call.
- R6: no non-test caller in the pin kernel and no mention in the app → `not-needed` (dead).
- R8: name match → `ported <scx fn>`. This is an owner-plus-name match, or a distinctive name found in the home crate or elsewhere.
- R9: pin↔scx body-shape Jaccard ≥0.7 (≥40 tokens, error modules excluded) → `ported`.
- R10: the file is named by a whole-module PT row → `not-ported -> PTnn`. Exception: rows already built (PT14, PT16, PT20-PT23) stay `unmapped`, with a note naming the as-built section.
- Everything else is `unmapped` (Open). Where sibling functions in the same file matched an scx module, the note names that module (R11, file-level); otherwise it names the area PT row, if any.

**Rule precision: MEASURED on samples of 5 rows per rule, read on both sides.**

| rule | sound | notes |
|---|---|---|
| R3 | 5/5 | |
| R4 | 5/5 | |
| R5 | 5/5 | |
| R6 | 5/5 | dead by construction |
| R8 | 4/5 | `topology::brep::validation::pointers::box_distance` → `scx_boolean::interference::box_distance` is a name collision |
| R9 | 3/5 before tightening | error-class `class` → `scx_record::error::WriteCause::kind` was spurious; the token floor and error exclusion now drop such cases (75 → 69 rows) |

Treat R8 and R9 rows as leads, not proof. Every state stays JUDGED until a builder's hand-back line (`pin path::fn -> scx path::fn`) replaces it.

**Totals by area.** Cells are fns / LOC. The duplicate column is the duplicate LOC per area. Totals are recorded as of this ledger and will be refreshed as hand-backs land.

| area | fns | LOC | ported | not ported (PT) | duplicate | replaced | not needed | unmapped (Open) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| surface | 4656 | 137126 | 131 / 3472 | 31 / 969 | 119 / 1907 | 741 / 2608 | 96 / 1842 | 3538 / 126328 |
| blend | 4169 | 124519 | 61 / 1379 | 0 / 0 | 97 / 894 | 560 / 1916 | 88 / 1954 | 3363 / 118376 |
| brep | 2976 | 71804 | 54 / 1247 | 0 / 0 | 69 / 713 | 566 / 1997 | 77 / 1018 | 2210 / 66829 |
| bodyq | 2037 | 50973 | 96 / 2638 | 0 / 0 | 37 / 377 | 344 / 1220 | 67 / 1115 | 1493 / 45623 |
| curve | 1621 | 48542 | 27 / 490 | 28 / 888 | 33 / 459 | 315 / 1071 | 9 / 88 | 1209 / 45546 |
| boolean | 1238 | 32854 | 5 / 148 | 0 / 0 | 13 / 125 | 187 / 648 | 43 / 614 | 990 / 31319 |
| offset | 947 | 28391 | 16 / 455 | 0 / 0 | 17 / 115 | 106 / 363 | 17 / 309 | 791 / 27149 |
| make | 1109 | 27286 | 47 / 1862 | 0 / 0 | 22 / 252 | 118 / 454 | 58 / 2065 | 864 / 22653 |
| io | 1357 | 27260 | 169 / 3940 | 0 / 0 | 58 / 713 | 205 / 697 | 9 / 395 | 916 / 21515 |
| ops | 1224 | 23111 | 110 / 1736 | 25 / 470 | 6 / 57 | 127 / 824 | 58 / 1613 | 898 / 18411 |
| ssi | 755 | 21461 | 17 / 285 | 0 / 0 | 21 / 136 | 83 / 284 | 11 / 155 | 623 / 20601 |
| core | 1135 | 21152 | 11 / 299 | 0 / 0 | 37 / 1194 | 346 / 5676 | 28 / 395 | 713 / 13588 |
| nurbs | 753 | 20223 | 27 / 1167 | 21 / 846 | 15 / 204 | 94 / 303 | 13 / 179 | 583 / 17524 |
| nurbs-surface | 422 | 15318 | 33 / 924 | 49 / 2749 | 9 / 72 | 22 / 102 | 6 / 160 | 303 / 11311 |
| planar | 494 | 10879 | 163 / 3130 | 48 / 2002 | 0 / 0 | 47 / 172 | 1 / 4 | 235 / 5571 |
| algo | 577 | 10614 | 128 / 2545 | 0 / 0 | 8 / 53 | 142 / 493 | 12 / 136 | 287 / 7387 |
| tess | 375 | 10589 | 11 / 366 | 197 / 6474 | 6 / 63 | 50 / 177 | 6 / 471 | 105 / 3038 |
| num | 889 | 9574 | 347 / 4907 | 0 / 0 | 17 / 206 | 220 / 829 | 16 / 155 | 289 / 3477 |
| hlr | 318 | 9553 | 12 / 530 | 0 / 0 | 4 / 26 | 51 / 166 | 6 / 225 | 245 / 8606 |
| stitch | 371 | 9297 | 1 / 3 | 0 / 0 | 10 / 87 | 66 / 227 | 14 / 170 | 280 / 8810 |
| teeth | 411 | 7681 | 87 / 1438 | 0 / 0 | 4 / 25 | 34 / 114 | 22 / 104 | 264 / 6000 |
| local | 233 | 7388 | 3 / 19 | 0 / 0 | 7 / 74 | 21 / 80 | 14 / 129 | 188 / 7086 |
| check | 214 | 7206 | 5 / 169 | 0 / 0 | 3 / 56 | 16 / 48 | 2 / 57 | 188 / 6876 |
| sheetmetal | 214 | 5004 | 85 / 1903 | 0 / 0 | 0 / 0 | 26 / 97 | 1 / 9 | 102 / 2995 |
| mesh | 139 | 4830 | 21 / 595 | 0 / 0 | 2 / 102 | 16 / 51 | 0 / 0 | 100 / 4082 |
| mass | 187 | 4684 | 7 / 258 | 0 / 0 | 5 / 41 | 18 / 66 | 8 / 209 | 149 / 4110 |
| record | 133 | 1764 | 2 / 17 | 0 / 0 | 1 / 15 | 31 / 96 | 2 / 56 | 97 / 1580 |
| repair | 27 | 882 | 0 / 0 | 0 / 0 | 0 / 0 | 1 / 3 | 0 / 0 | 26 / 879 |
| taper | 32 | 806 | 1 / 27 | 0 / 0 | 1 / 3 | 8 / 24 | 0 / 0 | 22 / 752 |
| weld | 13 | 627 | 1 / 9 | 0 / 0 | 0 / 0 | 0 / 0 | 1 / 15 | 11 / 603 |
| frames | 31 | 622 | 2 / 29 | 0 / 0 | 1 / 9 | 4 / 12 | 0 / 0 | 24 / 572 |
| sketch | 39 | 223 | 16 / 110 | 0 / 0 | 0 / 0 | 13 / 65 | 0 / 0 | 10 / 48 |
| **total** | 29096 | 752243 | 1696 / 36097 | 399 / 14398 | 622 / 7978 | 4578 / 20883 | 685 / 13642 | 21116 / 659245 |

Not ported, by row (fns / LOC):

| row | fns / LOC |
|---|---|
| PT1 | 44 / 927 |
| PT2 | 28 / 1381 |
| PT3 | 40 / 2042 |
| PT4 | 33 / 809 |
| PT5 | 21 / 415 |
| PT28 | 5 / 223 |
| PT34 | 17 / 935 |
| PT42 | 26 / 677 |
| PT43 | 17 / 611 |
| PT44 | 18 / 405 |
| PT45 | 25 / 723 |
| PT46 | 7 / 400 |
| PT47 | 49 / 2749 |
| PT48 | 13 / 564 |
| PT49 | 56 / 1537 |

The other PT rows are area rows: their functions appear as `unmapped`, with "in the area of PTnn" in the note.

**Reading the numbers.**

- 88% of LOC is `unmapped`. That does not mean 88% is unported. scx renamed and restructured heavily, so name and shape matching finds little of what landed. For example, the blend, boolean and offset executives are ported as scx designs with no matching names.
- 1.1% of LOC is the pin's own duplication: 622 functions, 7,978 LOC. Each copy maps to one canonical function, and no row should port a copy.
- 1.8% of LOC is dead code: 638 functions, 13,384 LOC.
- 2.8% of LOC is accessor, forwarder or std-trait shape (R2, R4 and R5).

**New rows (appended to `88-data/pt_rows.tsv`, note "PI2").** Each one ports a behaviour, and each was confirmed absent by grepping scx for its concepts.

- PT46: non-rational approximation of arcs and NURBS curves within a tolerance.
- PT47: general NURBS surface constructions: swung and translational sweeps, skinning with derivatives or along a spine, Coons patches, and extension by a parameter distance. scx-blend's corner Coons patch should become the one general implementation.
- PT48: a certified curvature bound for UV trim images (a validity check).
- PT49: exact affine projection of conics and splines onto a plane, and planar fit-spline conversion.

Several cold files turned out to be ported under other names and got no row:

- the ball-regularity judgment (`scx_blend::geom`);
- blend recertify (`scx_surface::blend::net`);
- analytic extension (`scx_surface::extend`).

**Checker.** `cargo xtask pin-ledger --check <pin>` parses the pin and scx, about 10 s with the crates parsed in parallel. It fails when:

- a pin function has no row;
- a state is unknown, or a row appears twice;
- a `ported`, `partial` or `duplicate` target names an scx function or a `pin:` function that does not exist;
- a `ported` or `partial` target is not an `scx_` path.

Rows for functions the pin no longer has are counted but do not fail the check. With no pin at the path, the check prints "skipped" and passes. It is not part of the gate.

**Coverage is a later step.** At the end of the port, a coverage run (llvm-cov) of the pin's tests and corpus will add an "exercised" column. Owner, 12-02: deferred, so the ledger has no such column yet.

**Open.**

- Turn the `unmapped` rows (21,116 functions, 659,245 LOC) into fn-level states. Start from builders' hand-back lines, and read the largest files file by file: blend `fillet_executive`/`fillet_geom`/`blend_corner`, `surface/surface`, `topology/brep`, `curve/curve`, `intersect/curve_class` and `offset_executive`.
- Record fn-level targets for the built rows PT14, PT16 and PT20-PT23.
- Confirm PT49 against `scx_surface::project` before staffing it.

## PI3 as built (12-02)

Task PI3: a method spike for mapping `unmapped` pin functions to their logic-level state, then the `boolean` area in full. The 990 unmapped boolean rows (31,319 LOC) now have fn-level states in `88-data/pin_fn_ledger.tsv` (note rule `PI3`).

**Method (what worked).**

1. **Pair modules before reading functions (about 1 h for boolean).** Three sources gave the pairing in order of value:
   - the scx module docs of the pipeline (`scx-boolean` stage docs: pairs, contact, points, faceface, imprint, classify, build, pinch), which say what each stage does and what it refuses;
   - research 75 §2 (what the pin does, its lessons, "not ported" rulings) and the pin's own file headers, which carry an upstream table and a "Not upstream (WR-nnn, #nnnn)" marker on every case fix;
   - the typed refusals in `error.rs`, which name exactly what scx does not build yet.
   Doc-comment citations of pin paths in scx were nearly useless: about ten comments in scx-boolean name a pin function, all on public entries, and all of them are ops-layer functions (`trim_sheet`, `split_faces`) outside the unmapped boolean rows.
2. **Read pin docs, not bodies.** Pin functions carry a doc line naming the upstream function and the behaviour. A small script printed the doc of every function of 40 LOC or more (207 functions, 21,027 LOC, 67% of the area) so each could be placed by what it does.
3. **Map by cluster, then override.** One rule per (file, name pattern) gives state, target and a note (a scratch script, not committed). Functions under 40 LOC (783, 10,292 LOC) inherit their file's cluster: adapter trait impls, accessors and plumbing.
4. **Targets are stage functions.** `ported` and `partial` rows point at the stage entry (`scx_boolean::contact::interferences`, `faceface::face_face`, `imprint::imprint`, `classify::classify`, `build::build`), because scx has no function-for-function twin. The checker accepts them.

What the area turned out to be: the pin's boolean is a faithful port of SMLib's intersector (stage-for-stage `SmTopologyIntersector`, `SmProtoTopologyManager`, `SmMerge`), wrapped in arena adapters. scx replaced the proto-topology manager (vertex and edge definitions, proto vertices and edges, resolve, combine, split, overlap groups, end fitting) by stage 3 merged points plus stage 5 imprint, and replaced mates by the Draft's `coincident` records. So most of the pin's logic is present under a different shape, and most of what scx lacks is refused with a typed cause.

**Rate and precision (MEASURED where stated, else JUDGED).**

- Time: about 2 h 40 min in all: 1 h pairing and reading scx stage docs, 25 min reading the 207 pin docs, 30 min writing and tuning the rules, the rest checking, PT rows and this write-up. The first area carries the one-off cost of learning the method.
- Throughput: 990 functions and 31.3k LOC mapped, so about 370 functions and 11.6k LOC per hour overall; about 3,000 LOC per hour of function-level reading alone.
- Depth: 53 rows (5,084 LOC, 16%) are MEASURED: both sides read individually, the pin doc or body and the scx target's module doc and signature. The other 937 rows are JUDGED by cluster. Nothing was run: no scx test or truth case was executed for any row.
- Precision: a random sample of 24 rows, checked by reading the pin doc line and the target's module doc: 22 sound, 2 unverified (`proto::onto_seam`, `proto::exact_lines_coincide`, mapped to "found exactly in stages 2 and 4" without reading scx's seam code). Plan on 90% for `replaced` and `ported` rows, and treat `partial` rows (97) as leads: 70 of them (2,214 LOC) are a verify-first bucket, below.
- Cheapest reliable shortcut found: the typed refusals. Reading `BooleanRefusal`, `BooleanUnsupported` and the stage docs gives the full list of what scx does not do. Every `not-ported` or `partial` row came from there or from a pin file header, never from name matching.

**Boolean totals (after).** Cells are fns / LOC for the whole area (1,238 fns, 32,854 LOC).

| state | fns | LOC | share of area LOC |
|---|---:|---:|---:|
| ported | 136 | 9,663 | 29.4% |
| replaced | 898 | 17,681 | 53.8% |
| not needed | 78 | 1,139 | 3.5% |
| duplicate | 13 | 125 | 0.4% |
| partial | 97 | 3,509 | 10.7% |
| not ported (PT) | 16 | 737 | 2.2% |
| unmapped | 0 | 0 | 0% |

Per pin file, the PI3 rows (LOC): the adapters `arena_pair.rs` (1,964), `kernel_adapter.rs` (1,231) and `notification_keys.rs` are `replaced` (no behaviour of their own); `proto_topology/p2.rs` (2,847), `p3.rs` (2,455 less 107) and `imprint_ends.rs` (1,000) are `replaced` by merged points and imprint; `topology_intersector/p1-p3` are `ported` to stages 2, 4 and 5 (5,625 LOC) or `replaced` (2,304); `merge/p4.rs` is `ported` to classify and build (1,474) with 297 `partial`; `merge/p5.rs` and the wire and shell-vertex functions of `p1.rs` are `not-ported` (737).

**How much of boolean is truly unported.** In pin LOC:

- Definitely unported: 737 LOC (PT60), 2.2% of the area. PT63 adds 25 LOC from the ops layer.
- Unverified, possibly unported: 3,509 LOC `partial` (10.7%):
  - 2,214 near-tangent case fixes (PT61: `coincident_strip`, `curved_strip`, `duplicate_edge_run`, `witness`);
  - 647 plane sections of NURBS faces (`planar_section.rs`, held by the existing BO23 NURBS work);
  - 351 chain-of-contacts merging (PT62);
  - 297 tangent-patch gap tests (cone against plane; no new row, a truth test under BO22).
- So the true unported logic of boolean lies between 0.76k and 4.3k pin LOC (2% to 13% of the area). The remaining 87% is present in scx or replaced by design. As scx LOC the missing part is about 450 (PT60) plus 80 (PT63) plus 200 (PT62) plus whatever PT61 finds, at most a few hundred more.
- Replaced by design but different in result, with no test either way: vertex placement. The pin moves a merged vertex to the minimax centre of its face corners (Welzl ball); scx keeps an operand vertex or the members' mean and records the gap as accuracy. Both are within tolerance; results may differ in the last digits.

**Not ported: new PT rows (PT60 to PT63).** IDs PT50 to PT59 are left free for parallel PI builders; PT60 to PT63 were grepped across docs and coord and are unused.

- PT60 (tier 2): Boolean operands with wire edges, lamina edges and isolated shell vertices. 16 fns, 737 LOC. Confirmed absent: contacts come from face pairs only, `build::unused` keeps wires untouched and no test has a wire operand. Ask first whether the app needs it.
- PT61 (tier 2): near-tangent faces within tolerance build in a Boolean (verify-then-port). 70 `partial` fns, 2,214 LOC. Run the pin cases first.
- PT62 (tier 3): chains of contacts become one merged point (scx refuses `Chain`). 10 fns, 351 LOC.
- PT63 (tier 3): an empty Boolean result is refuted by a witness (75 §2.6 ruled it, guard.rs does not). 2 fns, 25 LOC in the ops area, set `not-ported` here.

**Open (what a reader should check).**

- The ported rows are stage-level. A truth test per pin branch (every case the pin handles) is the next level; this pass only locates the logic.
- `apart` operands: scx prunes face pairs but still classifies and builds; the pin shortcut skips the whole intersection. Count scx's work on apart operands before a union of many parts goes through it.
- `Witnesses` (ops) rows beyond PT63 stay with the ops mapper.

**Projected cost to map the remaining areas.** 627,901 LOC remain `unmapped`. At the measured 11.6k LOC per hour (boolean, the most adapter-heavy area, a faithful SMLib port) and a difficulty factor per area (JUDGED: 1.0 mostly adapters or plumbing, 1.5 mixed, 2.0 much unique logic that scx restructured):

| area | unmapped LOC | factor | builder hours |
|---|---:|---:|---:|
| surface | 126,328 | 2.0 | 22 |
| blend | 118,376 | 2.0 | 20 |
| brep | 66,829 | 1.5 | 9 |
| bodyq | 45,623 | 1.5 | 6 |
| curve | 45,546 | 1.5 | 6 |
| offset | 27,149 | 1.5 | 4 |
| make | 22,653 | 1.5 | 3 |
| io | 21,515 | 1.0 | 2 |
| ssi | 20,601 | 2.0 | 4 |
| ops | 18,386 | 1.0 | 2 |
| nurbs | 17,524 | 2.0 | 3 |
| core | 13,588 | 1.0 | 1 |
| nurbs-surface | 11,311 | 1.5 | 1.5 |
| stitch, hlr, local, check | 31,378 | 1.5 | 4 |
| the 12 smaller areas | 33,094 | 1.0-1.5 | 3 |
| **total** | 627,901 | | **about 92** |

The range is 60 to 190 hours: low if later areas are as adapter-heavy as boolean, high if a builder has to read bodies, not docs, in the unique-logic areas. Add 25% for the verification that follows the mapping (running the PT-style cases).

**Recommended staffing.** Eight builders at a 3 h time box, two to three rounds each, about 1.5 to 2 days elapsed:

1. surface, files up to the middle of the size order;
2. surface, the rest;
3. blend, `fillet_executive`, `fillet_geom`, `blend_corner`;
4. blend, the rest, plus offset;
5. brep and bodyq;
6. curve, nurbs, nurbs-surface;
7. ssi, make, local, hlr;
8. io, ops, core, stitch, check, and the small areas.

Each builder starts with the typed refusals and stage docs of the scx crate that matches its area, then reads pin docs of the largest functions. The first hour of the first round should be spent on the pairing alone; the whole of boolean's pairing cost was about a third of the time.

**Proposed 04 row.** `| 12-02 | Ruled 12-02 (coordinator), for review | PI3: the boolean area of the pin ledger is mapped function by function (990 fns, 31.3k LOC): 136 ported, 898 replaced, 78 not needed, 97 partial, 16 not ported. Truly unported boolean logic is 0.8k to 4.3k pin LOC; new rows PT60 to PT63. Accepted. | For: typed refusals and stage docs find the gaps cheaply. Against: 937 of 990 rows are JUDGED by cluster, none run. Open: PT61 verify-first; PT60 caller check. | 88 PI3 as built |`

## PT26 as built (12-02)

**Scope landed.** This is a clean sub-step of PT26: the geometry under sketch splines and Pierce, ported from the pin. The solver wiring and `find_profiles` for general curves are Open.

**Built.**
- `scx_planar::spline` (new):
  - `fit_beziers` and `fit_pieces` (`Seg2::Cubic`) for a spline through fit points. Open is the pin's natural cubic interpolation (`natural_spans`). Closed is the pin's cyclic interpolation (`cyclic_beziers`, a Sherman-Morrison cyclic tridiagonal solve). Both use chord-length parameters and keep the pin's operation order, including component division (scx's `Vec2 /` suppresses small divisors, so the pin's `divided` is kept).
  - `control_beziers`, `control_pieces` and `control_point` for a spline over control points.
    - Open is the pin's clamped uniform B-spline (`uniform_knots`), whose degree is lowered to n - 1 when there are few points.
    - Closed is the pin's uniform periodic B-spline (`nurbs::closed_control_beziers`). It wraps the points d times on integer knots, and the last piece's end is set to the first piece's start.
    - Each span is cut out as one Bézier by blossoming (de Boor with the span's knots as arguments). The pin uses Boehm insertion, which gives the same blossom values in a different rounding order.
  - The pin's refusals are typed `SplineError` causes: TooFewPoints, TooManyPoints, NotFinite, Degree, NotClosed and IllConditioned.
- `scx_sketch::pierce` (new): `pierce_points` and `pierce_point` port the pin's `pierce.rs`.
  - Each segment of the other sketch's world polyline is cut against the frame's plane, with tolerance `max(reach, 1) * 1e-9`.
  - A curve end on the plane pierces there. A vertex on the plane counts as one crossing. A segment lying in the plane gives none.
  - The answer is in frame coordinates and deduplicated. Errors are typed: `PierceError` NoCurve, NotFinite or NoCrossing.
  - The solve holds the pierced point fixed at the answer, as the pin does (`place_pierced_points`), using a `System::fixed_point`.

**Decisions** (proposed rulings).
- *Typed refusal for fewer than two fit points.* The pin returns an empty answer; scx returns `TooFewPoints`. For: no failing default (an empty spline is not a spline). Against: a caller that took empty as "nothing to draw" must now match the error. The difftest counts these two answers as agreeing.
- *Blossoms instead of Boehm insertion* for control-spline pieces. For: one short routine serves open and closed splines and every degree, and it is checked against de Boor evaluation. Against: the controls can differ from the pin's in the last ulp. The pin's control-spline extraction lives in its sketch crate, which the recorder cannot reach, so it has no difftest.
- *`fmath::hypot` for chords.* The workspace lint forbids the platform `f64::hypot`, while the pin uses it. Against: some fits differ by an ulp. The difftest measured this (below).
- *Not Sampled.* Both ports are exact constructions with no fitted tolerance, so no Owed kind is added.

**Work counts.** All code is new, and no existing path changed. A fit costs the pin's: one O(n) tridiagonal solve (two for a closed fit). A control spline costs O(spans * d^3) for the blossoms, against the pin's O(spans * d^2) for insertion. d is at most 9 and typically 3.

**Tests.**
- `scx-planar/tests/spline.rs` has 12 truth tests:
  - an open fit passes through its points, is C1 and C2 at the joints, and has natural ends;
  - collinear evenly spaced points fit a straight line, and two points fit their segment;
  - a closed fit is C2 across the closing point, and a square's closed fit has the square's quarter-turn symmetry;
  - control pieces match de Boor evaluation at degrees 1 to 6 and end on the end controls;
  - cubic joints are C2, and too few controls lower the degree;
  - a closed control spline is C2 at the closing point and starts at (p0 + 4 p1 + p2) / 6;
  - the pin's refusals give the typed errors.
- `scx-sketch/tests/pierce.rs` has the pin's 10 Pierce cases as truths, including a solve that holds the pierced point.
- The difftest `t_spline_fit` (`spline_fit_pin.txt`, recorded against `solidcore::curve::fit_projection::fit_beziers`) covers 20 inputs, open and closed, including refusals. Result: 20 agree, 11 fits bit for bit, worst difference 1.2e-16 relative, 752 scx controls, 0 mismatches.

**Bugs.** None found in the pin.

**Check tails.**
- fmt clean.
- clippy -p scx-planar -p scx-sketch -p scx-difftest --all-targets -D warnings: clean.
- nextest -p scx-planar -p scx-sketch (full): 430 passed.
- t_spline_fit: 1 passed.
- xtask lint: passes.

**Open.**
- *Solver.* Point-on-spline and tangent-at-end residuals on the exact pieces (the pin uses the signed distance to the Seg2 pieces), the Pierce constraint kind wired into the sketch_replay adapters (4 rows), and the 21 + 5 Spline rows.
- *`find_profiles` for general curves* (10 rows). The pin samples cubics and ellipses (24 per span), cuts the samples, then restores the exact parts (`refine_crossing`, `exact_between`). scx's region Boolean refuses `Segment::is_general` (`GeneralCurve`), so this needs general-curve crossings in the arrangement.
- *The remaining constraint kinds.* Tangent, Equal, Concentric, LineAngle, ArcSweep, SlotOverallLength, ArcLength, LinearDiameter, Smooth, PointAlong, PatternPoint, PatternRadius and OffsetDistance.
- *App-level spline edits.* Inserting or removing a fit point, links and knots.

**Sources.** In the pin: `solidcore/src/curve/fit_projection.rs` (natural_spans, cyclic_beziers, check_periodic, uniform_knots, fit_beziers) and `crates/sketch/src/{curves.rs, spline_points.rs, nurbs.rs, pierce.rs, solver.rs}`.

## Older plan rows folded in (12-02)

These rows from the step plans (78, 80, 86) were open when PI1 made 88 the port list. They are staffed from 88's queue by these rules, with no change to their plan text or IDs:

- **Slow-downs, staffed first:**
  - MA8: NURBS face quadrature per patch;
  - XT12f: `Ser` by reference, sized to its degree.
- **Pin behaviour not yet ported, in order with the PT rows of the same area:**
  - blend: BL24 (separated ends), BL27 (`move_faces` with reblend), BL45g (the unroll's rail joints);
  - planar: IN1 (`geom` leftovers), IN3 (curve on surface and projection);
  - bodyq: IN4 (body-query reads), IN5 (`face_props`).
  Each one also takes its pin functions in the PI2 ledger.
- **Design cleanups, after parity:**
  - SE1e: the Boolean hook behind the footprint test;
  - SE1f: one seam test;
  - XT12d: one certified volume.
- **Decision only:** IN6 (`find_profiles` on the arrangement), taken with PT26b.
- **Step gate, unchanged:** ST11 and ST11a, the 01 §1.3 inventory. ST11a's scx half now reads the PI2 ledger.
- **Retired or deferred:**
  - BL38: retired by PI1;
  - ME9: 3MF, deferred by ruling G.

## PI4 as built (12-02)

Task PI4: map the `surface` area of the pin ledger the same way as PI3 (88 PI3 as built). All 3,538 unmapped surface rows (126,328 LOC) now have fn-level states (note rule `PI4`). Docs and ledger only; nothing was run.

**Method.** As in PI3: pair modules, read pin docs for the large functions, map by cluster. What differed:

- The surface area is not one pipeline. It is 123 pin files in nine groups, so the pairing was file by file: the SMLib `SmSurface` base class (`surface/surface/p1-p11`, 33k LOC) and the analytic kinds (`cone`, `plane`, `sphere`, `torus`, `surf_of_*`, 23k), the fillet-section certificates (`blend/fillet_section`, 11k), the surface-drop tracer (`intersect/surface_drop_*`, 12k), the NURBS surface object (`nurbs/b_spline_surface*`, 7k), gap queries (`query/*`, 6k), extension and offset (`extend*`, `offset_surface`, `implicit`, 8k), volumes (`*_volume`, `srf_in_volume`, 5k), procedural blends and sweeps (4k) and evaluation (`eval/*`, 3k).
- Most pin files here are the SMLib base class, whose job scx splits across a `Surface` enum, certified searches (`nurbs_hits`, `nurbs_invert`, scx_ssi general), `project`/`fit_pcurve` and `gap`. The pin's Newton and Bezier-subdivision solver objects (LSI, CS, SS, SP, `Evaluate` problem structs) have no scx twin and are `replaced` by those certified searches.
- Name rules ran before file rules: db I/O, notification variants, NURBS-to-analytic recognition (`is_nurb_surface_*`, `rebuild_step_from_nurb_parameters`) and solver functions map by name wherever they sit.

**Rate and precision.** About 2 h 15 min for 3,538 functions and 126k LOC (about 56k LOC per hour), four times PI3's rate: the file-level pairing was the work and the rules were broad. The price is precision.

- Depth: every row is JUDGED (rule or cluster); none is MEASURED. The pin side was read as the doc line of every function over 100 LOC plus file headers; the scx side as module docs and key lists.
- Precision: a random sample of 26 rows of 30 LOC or more, read against the pin doc line: 18 sound, 5 doubtful (the target is the right module but a broader or narrower function), 3 wrong (all fixed by a name rule before landing: Coons patches and arc recognition). Plan on about 70% for `ported` and `replaced`, lower than boolean's 90%; the surface rules are broader.
- Cheapest finder of real gaps: grepping scx for the pin's behaviour words (collapse, singular, silhouette, coincid, periodic, window, cross_section) and reading the pin file headers. A zero-hit grep gave every `partial` bucket below.

**Surface totals (after).** Whole area: 4,656 fns, 137,126 LOC, including the rows PI2 had already mapped.

| state | fns | LOC | share |
|---|---:|---:|---:|
| ported | 1,624 | 61,773 | 45.0% |
| replaced | 2,357 | 52,046 | 38.0% |
| duplicate | 145 | 3,167 | 2.3% |
| not needed | 132 | 3,540 | 2.6% |
| partial | 275 | 12,808 | 9.3% |
| not ported (PT) | 123 | 3,792 | 2.8% |

Duplicates inside the pin collapse into existing scx functions: the corner-blend, Coons and `create_coons_srf` family into `scx_make::patch::coons::coons` (the one Coons implementation), the per-kind `intersect_with_*` family into scx_ssi analytic sections, and the per-kind `create_offset_surface` and iso-curve copies into `Surface::offset` and `NurbsSurface::iso`.

**How much of surface is truly unported (what this pass mapped: 126k LOC).** In pin LOC:

- Definitely unported: 2,823 LOC in the mapped rows (PT35 NURBS surface validity 1,809; PT44 curve through a volume map 737; PT37 blend between boundary curves 135; PT68 cross-sections 142). 2.2% of what was mapped.
- Unverified (`partial`): 12,808 LOC, 10.1% of what was mapped: PT64 3,245; PT65 3,964; PT66 2,612; PT67 961; PT69 828; PT70 825; the rest skinning with cross-section maps (373).
- So the true unported logic of the mapped surface rows lies between 2.8k and 15.6k pin LOC (2.2% to 12.4%). With the 0.7 precision the upper end is the safer plan.

**New PT rows (PT64 to PT70; the task range was PT64-PT79).** All proposed as verify-first; each was confirmed by a zero-hit grep, none by a failing test.

- PT64: collapsed directions and singularities of a general surface (3,245 LOC).
- PT65: coincidence of two general surfaces, and an extrusion lying in a plane (3,964).
- PT66: fold certificate of a continuation, exact pieces of two exact surfaces (2,612).
- PT67: seam normal-angle bound (961).
- PT68: cross-section curves (142).
- PT69: drop of a curve with domain clamping, slivers and knot lines (828).
- PT70: surface-level closed, periodic and continuity queries (825).

Existing rows used: PT35 (surface validity), PT37, PT44, PT47.

**Open.**

- Files not run to ground: the `_into`-style output variants and caches (about 3k LOC) inherit their file's cluster and were not read.
- `blend/fillet_section` (11k LOC) is `ported` to scx_surface::blend by the PI2 and BL notes; the Hermite certificate order (G^n, n up to 3) was not compared.
- The `replaced` rows for the pin's solver objects assume `nurbs_hits`, `nurbs_invert` and scx_ssi general cover every case the pin's solvers did. That is the unit-test question, not answered here.

**Proposed 04 row.** `| 12-02 | Ruled 12-02 (coordinator), for review | PI4: the surface area of the pin ledger is mapped function by function (3,538 fns, 126k LOC): truly unported surface logic is 2.8k to 15.6k pin LOC (2.2% to 12.4%); new rows PT64-PT70, all verify-first. Accepted. | For: file pairing plus behaviour-word greps locate the gaps at about 56k LOC an hour. Against: precision about 70% and every row JUDGED; replaced solver rows assume the certified searches cover the pin's cases. Open: run PT64-PT70's pin cases through scx before staffing. | 88 PI4 as built |`

## BB1 as built (12-02)

Task: the wrong answers and the timeout scx gives on brep-bench (the bench's scx runner, branch `scx-runner`), in the priority order given. Two land; two are Open with their causes measured.

**1. `tangent/wedge-a-millionth-steep`: refused by name, no longer empty.** The common of the cube `[-5,5]² × [-10,0]` with the half-space above `z = 1e-6·y`. Cause: under the default resolution (zone 1e-5) every corner of the cube's top is within the zone of the tilted plane, so `scx-ssi`'s `plane_plane` reads the two planes as coincident (as it must: the wedge is 5e-6 at its thickest, so its two vertices at `(±5,-5)` lie within coincidence of each other, and no body of this resolution holds it). The sliver guard (`scx-boolean` `guard::thin_at_contacts`, `MR1q`) asked a coincident pair only at its piece's centroid, which here lies on the planes' crossing line, where they stand apart by nothing: it saw no gap and the result came back empty. The guard now also asks halfway from the centroid to each of the piece's corners; there the planes stand 2.5e-6 apart, the cell between is solid with void either side, and the common part is refused as `BooleanRefusal::ThinnerThanResolution`. An empty body is wrong (truth `125k` = 1.25e-4), so the refusal departs from any kernel that returns one (truth over pin). Slopes whose corners stand apart (4e-6 and above) build as before.

- Test: `scx-boolean/tests/thin_lens.rs` `a_wedge_a_millionth_steep_is_refused_not_emptied`: slope 1e-6 under 1e-5 refused; slopes 4e-6 and 1e-2 under 1e-5, and 1e-6 under 1e-7, held to the closed forms `V = 125k`, `A = 50 + 50√(1+k²) + 75k`. Fails on main, passes on the branch.
- Bench sweep (all 51 `tangent/` cases through a local runner on the branch): only the wedge changes outcome.
- Work counts (`perf stat -e instructions:u`, runner, one pinned core, two runs each, main / branch): cube-turned-a-hair 33,900,885 / 33,908,672 (+0.02%); small-cube-raised-a-hundredth-common 14,246,295 / 14,254,649 (+0.06%); -cut 13,923,767 / 13,931,764 (+0.06%); small-cube-turned-about-its-edge-common 17,179,685 / 17,185,743 (+0.04%); inscribed-ball-union 6,833,667 / 6,833,459 (no coincident pair: unchanged); wedge 2,601,009 / 2,553,030 (refused before the build). The added work is two foot points per asked corner of a coincident pair, only where the operation could lose a solid there. Two faces on one surface (a part less itself) are asked at the centroid alone, as before: the difftest work gate on `cylinder-minus-itself` rose 214 to 236 (+10%) until that was added, and is back within it. `step_replay_count` re-blessed on two lines: the pin's `a_blind_hole_tangent_to_a_side_leaves_the_side_a_crack` and `a_hole_tangent_to_the_outline_comes_back_as_a_manifold_boundary` go from `unsupported read_pending_NonManifold` (written, refused on read-back) to `unsupported write_NonManifold` (refused at write): the same outcome, refused one stage earlier.

**3. `tangent/bore-a-micron-from-the-wall`: the STEP writer refuses the solid by name.** Cause: the bore runs within the resolution of the tube's wall along `x = 5, y = 0`; the Boolean closes the wall there into an edge of four uses (D5, BO31: two walls touching along a line), and the body's volume holds the closed form. The STEP writer wrote that region as a `MANIFOLD_SOLID_BREP`, which uses each edge exactly twice, so no reader closed its shell (the bench's "faces do not close"). The writer now refuses it as `BodyCause::NonManifold { at }` (`step_write_non_manifold`, Unsupported) after one pass over the edges, before anything is written; a sheet's edges are not asked. The pin writes four faces with the bore apart from the wall by 1e-6, which under scx's resolution are two edges within coincidence; scx does not build that shape.

- Tests: `scx-step/tests/write.rs` `a_solid_with_an_edge_of_four_uses_is_refused_by_name` (two blocks united along an edge: refused at that edge; two blocks apart write as two solids). `scx-boolean/tests/bore_wall.rs` (new): the tube bored 1e-6 from the wall has volume `π(R² − r²)H` and `manifold()` names the four-use edge; at 1e-4 the tube is manifold with the same volume.
- Work: one pass over the edges per written body (fins counted per edge); no change to any other path.

**Pin functions touched.** None: both fixes are in scx's own guard and writer; no pin method was ported.

**Decisions (proposed for review).**

- Wedge: refuse rather than build. For: the wedge's own vertices lie within coincidence, so the resolution cannot represent it; the refusal is the one `MR1q` already gives a cube less itself raised within the resolution, and a finer document builds it (tested at 1e-7). Against: the pin and a user see a refusal where a looser kernel returns empty; an empty body is wrong (truth 1.25e-4), so the refusal is better. Adversarial check: could more asked points refuse a case that builds today? The 51-case tangent sweep changed only the wedge, and the full scx-boolean, scx-offset and scx-difftest suites pass (below).
- Bore: refuse in the writer, not the Boolean. For: the Boolean's four-use edge is scx's ruled result (D5, BO31) and `manifold()` exists for callers that cannot take one; the fault is writing it as a manifold solid. Against: the bench gets a refusal instead of the pin's file. Writing each pair of uses as its own edge (the pin's shape) is Open.

**Open.**

- **2. `fillet/l-prism-convex-edges` (volume 177.3827, truth 177.4239).** Fixed by PF505 (12-03; see "PF505 as built"): the default turn is now Auto, and the corner is the torus. Cause found: at the two ends of the unrounded concave edge, scx's `TurnKind::Mitre` meets the two convex top (and bottom) rounds on their bisector plane; the rolling-ball truth is a quarter horn torus (major = minor = r) swept about the concave edge, its tube centre circle at z = r and z = h − r. The difference is exactly `2(1 − π/4)(5/3 − π/2)r³ = 0.04120` per the two ends. The pin's default is also Mitre (`TurnChoice::Mitre`); its `classify_swept` (`blend/blend_corner/swept.rs`, `fillet_corner/topology/swept_turn.rs`) builds the torus only under `TurnChoice::Swept`/`Auto`, and only where the side edge's convexity differs from the rounds'. Port: a `TurnKind::Swept` routed in `corner::classify` for that case, each round ended on its section plane through the concave edge (a circle rib), and a `CornerFace` on `Torus::horn` about the edge (as `suitcase_ball` builds), its contact arc on the shared support, the sharp edge trimmed to the horn apex at the side rails' meeting point. The insert has no corner face that also ends a sharp edge at its apex; that topology is the work. Whether the default should change from Mitre is a coordinator decision (the pin's default is Mitre; truth is the swept form).
- **4. `fillet/vane-on-a-spherical-crown` (over 60 s).** Measured with uncommitted local timers: the first `blend_once` fails with `InsertError::Rib { vertex: VertexId(6) }` after 49.3 s, then `refit` tries scale 0.5 (37.3 s), 0.25 (30.8 s) and 0.125, each failing the same way: 160 to 195 s in all. perf puts the time in interval-series net certification (`scx_surface::blend::net::ser` `Ser::mul`, `scx_num` `Ivl::mul`). Ending in seconds needs the first attempt's net certification bounded (the pin builds the case in 1.6 s, 14 faces) and `refit` skipped for a rib that ends at no rail's end where the failure is not one of size. Neither was started in this box.
- Bore: write each pair of an edge's uses (paired across the material sector in radial order) as its own `EDGE_CURVE`, so a solid touching itself along a line writes as the pin's file does.
## PT29 as built (12-02)

**Seam pcurves on a closed B-spline (bench gap first).** scx wrote a turned-ellipse spheroid as
one ADVANCED_FACE on a rational B_SPLINE_SURFACE (u closed, both v sides collapsed to one
point) bounded by a single seam edge used twice. The reader added pole edges only on a sphere,
cone or torus, so the face's uv loop stayed open by the domain's width (the bench's LoopOpen
gap 1.0) and the body's volume sign went undecided. Now (`assemble.rs`):
- `net_poles` finds a clamped side of the net whose control points all lie at one point
  (within the zone) while some parallel line is wider than ten zones (the pin's
  `poles_within` test in `solidcore-step` topology.rs);
- `pole_segments` gives each collapsed use a Line2 pcurve along that side, from the previous
  use's end to the next use's start, as scx-make's revolve does.
- Owed (Sampled): the pin also snaps near-collapsed sides to an exact pole; scx accepts only
  sides already collapsed within the zone.
- Truth test (tests/nurbs.rs): the spheroid written then read back has volume 4/3·π·a²·b
  within 1e-8 and its centroid at the origin.
- Instruction counts (callgrind, one thread), two existing B-spline round trips:
  `a_loft_of_shifted...` 406,451,890 to 406,460,082 (+8.2k, +0.002%);
  `a_square_to_circle...` 1,494,305,130 to 1,494,320,681 (+15.6k, +0.001%). The spheroid has
  no before count: main refused it.

**Import extras (the row).**
- `scx_step::tessellated`: each TRIANGULATED_SURFACE_SET a representation lists, as a
  `scx_mesh::TriMesh` in millimetres (the representation's length unit), welded exactly. The
  pin's caps (1e6 points, 2e6 triangles, coordinates below 1e9 mm) are kept; every count and
  index is checked against the file's own counts (typed `Malformed` causes). Other tessellated
  kinds are `Unsupported`, as in the pin.
- `scx_step::presentation`: styled items' surface colour (COLOUR_RGB with its name, or
  DRAUGHTING_PRE_DEFINED_COLOUR), opacity from SURFACE_STYLE_TRANSPARENT, presentation layers
  with their items, and INVISIBILITY resolved through styled items, layers and linked
  representations. The style search is breadth-first in file order, bounded at 64 entities
  as in the pin, and skips curve, point, text and the surface style's line styles.
- `ReadOptions::healing()`: in `import`, a built body with findings goes through
  `scx_repair::heal` (failing items skipped) and is checked again; the healed body is kept
  only with fewer findings and no more undecided checks, and the face, edge and vertex lists
  follow the heal's merges, splits and removals (`Note::Healed`).
- Truth tests (tests/extras.rs): an octahedron in metres reads as its closed, outward mesh at
  the corners times 1000, also through a pnindex list; bad indices, counts and a
  TRIANGULATED_FACE are refused by name; a hand-written style, layer and invisibility file
  reads as written; healing a clean block changes nothing.
- Counts: `import` gains one branch on the option; the default path is otherwise unchanged.

**Open.**
- Tessellated kinds other than TRIANGULATED_SURFACE_SET (TRIANGULATED_FACE, complex sets,
  TESSELLATED_SHELL/SOLID), and putting meshes into `Import` or the product tree.
- An end-to-end heal test on a faulted file (a hip roof with a sub-accuracy ridge written by
  hand); the heal itself is tested in scx-repair.
- Styles are not carried onto the built Brep (scx's Brep holds no paint); callers join them
  by entity id.


## Order of work (12-02, owner)

The owner: "prioritize all the port work we already know about, and then we can follow that up with the actual agent function by function scan". The order is:

1. **The known port queue:**
   - this document's PT rows, including PT46-PT49 and PT60-PT63;
   - the folded step-plan rows, with the slow-downs MA8 and XT12f first;
   - BL66 and the bench follow-ups.
2. **The ledger mapping scan,** area by area (PI4 onward). PI3's method and its cost estimate stand.
3. **Coverage,** in rounds.

PI4 (surface) stops at a clean sub-step.


## PT43 as built (12-02)

**Scope landed.** PT43 and PT45 in one sitting: curve proximity and `plane_of` in scx-curve, the 3-D arc definition in scx-curve, and proportional curve extension with certified arc length enclosures in scx-nurbs. All of it is new API; no existing path changed (scx-curve and scx-nurbs `lib.rs` gain module lines only).

**Built.**
- `scx_curve::proximity` (new): `Curve::{proved_near, proved_together, proved_overlap, proved_disjoint, tangent_cone, hull_breaks, piece_ball, crossing_reach, stray_from_line}` and the `Overlap`, `Run` and `TangentCone` types. The pin's tube bound, halving search (`DEPTH` 32, `MAX_PIECES` 4096), seam, run and loop logic are ported as written.
- `scx_curve::plane_of` (new): `plane_of(pieces, tol) -> Result<Option<PlaneOf>, PlaneError>`, the pin's algorithm (first hull point, farthest point, farthest from that line) and its rounding bound.
- `scx_curve::arc_def` (new): `ArcDefinition` (`sweep`, `frame`, `point_at`, `point_at_bounded`, `from_points`, `angle_of`, `circle`), `arcs_on_one_circle`, `at_angle`, `join_arcs` with `Join`, and typed `ArcError`/`JoinRefusal`.
- `scx_nurbs::proportion` (new): `NurbsCurve<3>::extend_keeping_proportion(dist, CurveEnd)` and `NurbsCurve<3>::length_enclosure(width)`, with typed `ProportionError`.

**Mapping** (pin `solidcore/src/…` -> scx).
- `curve/proximity.rs::form` -> `scx_curve::proximity::piece_boxes` (replaced: exact conic hulls, no B-spline twin)
- `::native_piece_box` -> duplicate of `Curve::enclose_over`
- `::soft` -> `proximity::foot_on` (partial: Exhausted/Stopped propagate, other drop errors prove nothing)
- `::foot_on` -> `proximity::foot_on` (whole, via `Curve::invert_within`)
- `::segment_distance`, `::angle` -> `proximity::{segment_distance, angle}` (whole)
- `::spline_breaks`, `::breaks` -> `proximity::hull_breaks` (whole; conics cut every quarter turn)
- `::spline_piece_connected` -> replaced by `KnotVector::check_continuous` at construction
- `::tube` -> `proximity::tube` (whole)
- `Curve::proved_near`, `::proved_together`, `::proved_overlap`, `::loop_along` -> `scx_curve::Curve::{same}` (whole)
- `Curve::proved_disjoint`, `::tangent_cone`, `::hull_breaks`, `::piece_ball`, `::crossing_reach`, `::stray_from_line` -> `scx_curve::Curve::{same}` (whole)
- `Curve::can_be_proved` -> dropped (every kind has a hull)
- `curve/plane_of.rs::plane_of` -> `scx_curve::plane_of::plane_of` (whole); `::hull`, `::corners` -> replaced by `proximity::hull_points`
- `curve/arc.rs::frame_error`, `ArcDefinition::{sweep, point_at, point_at_bounded, from_points, angle_of}` -> `scx_curve::arc_def::{same}` (whole)
- `ArcDefinition::placement` -> `ArcDefinition::frame` (whole, onto `Frame::new`)
- `Curve::arc` -> `ArcDefinition::circle` (replaced: a `Circle` in the arc's own frame over `[start, end]`, no kernel)
- `arcs_on_one_circle`, `at_angle`, `running`, `join_arcs` -> `scx_curve::arc_def::{same}` (whole)
- `curves_meet` -> duplicate of a point distance with both bounds, inline in `join_arcs`
- `nurbs/crv_proportion.rs::{invalid, not_met}` -> `ProportionError` causes
- `Polygon::{of, length, at, stretched}`, `extend_keeping_proportion`, `largest`, `largest_xyz`, `moved_length`, `recentred`, `Piece::{new, halves}`, `bounds`, `binomial`, `speed_bounds`, `length_enclosure` -> `scx_nurbs::proportion::{same}` (whole)
- pin `decompose_bez` (used by `length_enclosure`) -> replaced by `insert_knot` to multiplicity p (`proportion::bezier_pieces`)

**Decisions** (proposed rulings).
- *Conic hulls from the exact rational quadratic.* For: scx keeps no B-spline twin of a conic; the hull is the same convex hull argument, and tighter. Against: a different hull from the pin's, so the number of halvings can differ.
- *No `can_be_proved`.* For: every scx curve kind has a hull, so no curve is refused. Against: none found.
- *Point drops through `invert_within` with the caller's `Budget` and `Stop`.* For: scx's one bounded drop; work is charged, and cancellation is typed. Against: the signatures take `budget`/`stop` (seven arguments).
- *Pieces with intervals for `plane_of`, sharing `hull_points`.* For: one hull for proximity and planarity, and a circle's quarter-turn hulls are tighter than the pin's four corners. Against: callers pass an interval.
- *The arc's circle in its own frame over `[start, end]`.* For: no rotated frame and no degrees, as in `Ellipse::arc`. Against: the circle's parameter is the arc's angle, not the pin's from 0.
- *Typed errors per module* (`PlaneError`, `ArcError`/`JoinRefusal`, `ProportionError`); no change to `CurveError`. For: each refusal names its cause. Against: three more error enums.
- *`proved_overlap` skips infinite interval ends* rather than refusing. For: a line over all of `t` has no end to test, so only finite ends bound a run. Against: the pin refuses it.
- *Bezier pieces by knot insertion.* scx-nurbs has no Bezier decomposition. Each insertion round adds at most `gamma(8)` of the largest homogeneous coordinate, so the bound is `gamma(8N + 8)` for `N` rounds, where the pin had `gamma(16 (p + 1))`. For: no second decomposition. Against: the bound grows with the number of insertions (still tiny for real knot counts).
- *Unclamped curves refused* (`ProportionError::Unclamped`). For: an unclamped end piece's control points are not its Bezier points, so the length bounds would not hold. Against: the pin did not check this.
- *Not Sampled.* Every bound is rigorous (`Ivl` hulls, `gamma` rounding, chord/polygon/speed length bounds), so no Owed kind is added.

**Work counts.** All code is new, and no existing path changed, so there are no before/after counts for existing callers. The costs equal the pin's. `proved_near` makes one tube per piece and one drop per piece end, over at most `MAX_PIECES` pieces. `length_enclosure` costs O(pieces x degree^2) per round, over at most 64 rounds and `2^15` pieces. `extend_keeping_proportion` takes at most 64 doublings plus 60 regula falsi steps, each one enclosure.

**Tests.**
- `scx-curve/tests/pt43_truth.rs` has 10 tests:
  - parallel segments `d` apart are near past `d` and not short of it, and a ball covers an end;
  - concentric circles `r` and `r + d` are near past `d`;
  - an arc is within its sagitta `1 - cos h` of its chord;
  - a rational quarter circle is near the circle;
  - collinear segments overlap on `[5, 10]` with the closed-form fractions, both senses;
  - separated curves are proved disjoint and crossing ones are not;
  - tangent cones of a line and a quarter circle;
  - a circle and a line in `z = 3` give the z normal; a line leaving the plane, collinear segments and bad input do not;
  - an arc from its centre and ends gives the radius, sweep and points; the reverse axis gives three quarters; equal ends give a full turn;
  - two quarters join into a half, four close into a circle, and gaps, other radii and a half closing are refused.
- `scx-nurbs/tests/proportion_truth.rs` has 6 tests:
  - a polyline's, a rational quarter circle's (also split) and a straight cubic's lengths are enclosed;
  - a segment grows along itself at either end by `dist`;
  - a quarter circle grows by `dist` within `ACCEPT_TOL`, keeping its knots, weights and start;
  - refusals.

**Bugs.** None found in the pin.

**Check tails.** fmt clean; clippy -p scx-curve -p scx-nurbs --all-targets -D warnings clean; nextest -p scx-curve -p scx-nurbs (full) 310 passed; xtask lint passes; wasm32-wasip1 scx-num/scx-algo/scx-nurbs --lib 162 + 246 + 96 passed (exit 0). No Owed added, so no sampled-ledger change.

**Open.**
- *Rational length enclosures close as `h^2`.* The chord/polygon bounds of a rational piece narrow as the square of its width. A unit-scale quarter circle stops near a width of `1e-7` before the piece caps, so `extend_keeping_proportion` on a rational curve refuses (`LengthNotMet`) when `0.25 ACCEPT_TOL dist` falls below that. The pin's bounds are the same. A third-order rational bound would lift this.
- *Proximity piece cap.* A NURBS quarter circle against its circle proves at `1e-6`, but not at `1e-7` within `MAX_PIECES`: each piece lies about `h^2/8` from its chord. Same shape as the pin.
- *`frame_error`* is the pin's `32 u` applied to scx `Frame::new`. scx documents its frame at 2.5 ulps measured, inside that bound, but not certified.
- *Callers.* No scx caller uses these yet. The pin callers (edge merge and sewing seams, sketch arcs, `extend_keeping_proportion` in curve edits) come with their own rows.

## PT60 as built (12-02)

Task: port the boolean rows PI3 found (PT63, PT60, PT62, PT61 in that order). PT63 and PT60 landed; PT62 stays the typed `Chain` refusal (ruled by the coordinator) and PT61 needs a case list (below). Branch `pt60`. Revised after review: the witness skips boundary vertices, and the wire handling runs through `combine`, `merge`, `boolean_all` and `boolean`.

**PT63: an empty result is refuted by a witness.** `scx_boolean::witness::refute_empty` (pin `solidcore_ops::boolean::Witnesses::of` and `refute`). When `boolean` returns a body with no faces, each vertex of an operand that bounds a face is classified against the other operand (`scx_bodyq::classify_point`). For a subtraction a vertex of `a` strictly in a void region of `b` proves `a - b` is not empty; for an intersection a vertex of either operand strictly in a solid region of the other does. A union is not asked. A hit is `BooleanDefect::EmptyRefuted { at }`; a vertex on the boundary decides nothing; a failure other than the budget or the stop flag passes the vertex over, as the pin does. The check runs on an empty result only, so every Boolean with a result adds nothing. A vertex within coincidence of a vertex of the other operand is on its boundary (a stage 2 vertex-vertex contact) and decides nothing, so it is not classified: a body less its copy classifies none. The first witness ends the scan.

**PT60: wire edges and lone vertices of the operands.** Before this, a wire operand was silently dropped (`b` a wire body gave `a`) and a solid with a wire in it failed with `Defect(Build)` (measured with a scratch test before the port). Now `scx_boolean::wires`:

- `Wires::of` (`strip` per operand) takes each shell of wires and lone vertices and no face out of a copy of the operand; the six stages run on the copies. A shell with faces and wires is `BooleanUnsupported::WireInFaceShell`, as the stages cannot carry it.
- `contact::wire_cuts` cuts each wire where it meets the other operand: the stage 2 tests (`ef`, `ve`) of a wire edge against the faces within its box, and the ends of each stretch lying on a face. A stretch between cuts crosses no face, so one point (its middle) places it with `classify_point`.
- `Wires::keeps` is one rule for every selection: a stretch of operand `i` at a place where the other operands make the cell `m` stays when adding `i` to `m` changes whether the cell is solid in the result, `rule.solid(m + i) != rule.solid(m)`. For two operands it is the pin's rule. `a`'s wires are removed by a union or a subtraction in `b`'s material and by an intersection in `b`'s void; `b`'s are kept by a union in `a`'s void and by a subtraction or an intersection in `a`'s material (the pin keeps a tool's wires inside the target). On a face of another operand: operand 0's take the region in front of the face, the others' are dropped. On an edge or vertex of another operand: operand 0's stay; another's stay where the selection keeps its material alone or in common with operand 0 (a union or an intersection, not a subtraction), unless the result already has the edge there, so a `b` wire along an `a` edge the operation removes is kept as a wire, as the pin keeps its mate (`keep_as_wires`). Lone vertices follow the same rule.
- The rule runs where a selection is made: `merge::Merged::select`, `into_select` and `cells` (so `combine` and `boolean`), and `boolean_all`, which folds through `boolean` and skips its disjoint-tools shortcut when an operand has wires.
- `wires::write` puts each kept stretch into the result in the region the class of its middle against the result gives, stretches that touch in one region in one shell, neighbours kept in one region one edge. New entities derive from the operand's wire edge (`Origin::Operand`), and the changes compose onto the result's with `Changes::then`.

No Sampled basis or Owed: every stretch is cut at every contact the stage 2 tests find, so no sampled point decides a stretch that crosses a face. The cuts are as certified as an edge of a face pair is.

**Decisions (For / Against; recorded for review).**

1. Post-stage on the result, not wires through the imprint. For: the imprint and classify stages are 1,600 and 850 lines of face tracing that never see a wire; a wire needs no tracing, only cutting and a point class, and the operands without wires pay one scan of their shells. Against: a wire whose entity the imprint would have shared (a wire along an operand edge) is not merged with it. Chosen because the pin's marked-edge cases (a wire coincident with an edge of the other) need only a stretch that is dropped or kept as itself.
2. A kept stretch is placed by classifying against the result, not by the operand's old region. For: the result's regions are the truth after the selection, and no old region id survives. Against: one more point class per kept stretch (only kept ones).
3. One rule for every selection, not the pin's three cases. For: it gives the pin's answer for the three operations (checked case by case on two operands) and carries wires through `merge` and any `Rule`. Against: for more than two operands the pin has nothing to compare it to, and the on-edge case is a stated choice.

**Tests.** `src/tests/witness.rs` (6) and `src/tests/wire_operands.rs` (11), all closed-form cases on unit blocks: wires apart from, inside and through `a` for a union, subtraction and intersection, with lengths of the kept stretches (1.0, 0.6, 1.0 + 1.0) and the region they lie in; `a`'s wire cut by `b` at its face; a wire along an edge of `b`; the solid part equal to the Boolean of the operands without wires; lone vertices; the refusal of a shell with faces and wires; `combine`, `merge` and `boolean_all` with a wire among the operands (a wire across two blocks keeps the 2.0 gap for a union); a `b` wire along the removed edge of two joined blocks kept by a union and dropped by a subtraction; the witness on an overlapping pair, a cover, apart blocks and touching blocks, and the right empty results (a block less its copy, apart intersection, subtraction by a cover, touching intersection) still building.

**Map of the pin functions touched** (also in the ledger, rule `PT60`):

- `merge/p5.rs::collect_wires_and_shell_vertices -> scx_boolean::wires::Wires::apply (whole; partial: a b wire along an a edge that the operation removes is not kept as a wire)`
- `merge/p5.rs::process_wires_and_shell_vertices_with_kernels -> scx_boolean::wires::Wires::apply (whole)`
- `merge/p5.rs::classify_region -> scx_boolean::wires::lies (whole)`
- `merge/p5.rs::remove_in_region`, `keep_other -> scx_boolean::wires::Wires::keeps (whole)`
- `merge/p5.rs::midpoint`, `removes_primary`, `delete_env`, `delete_edge`, `delete_vertex`, the two `StageKernels` impls -> replaced by the stripped copy and `wires::write`
- `topology_intersector/p1.rs::intersect_wire_lamina_edges -> scx_boolean::contact::wire_cuts (partial: lamina edges are faces of laminas in scx cells, not wires)`
- `topology_intersector/p1.rs::intersect_shell_vertices -> scx_boolean::wires::lies (whole)`
- `topology_intersector/p1.rs::set_edge_class -> replaced by the cuts of wire_cuts and the class of each stretch's middle`
- `solidcore-ops::boolean::Witnesses::of`, `Witnesses::refute -> scx_boolean::witness::refute_empty (whole)`

**PT62 (chain of contacts): the typed refusal stays (ruled by the coordinator).** The pin's rows (`find_proto_vertex_holding`, `proto_vertex_incidence_conflicts`) do not merge a chain into one vertex; they keep each fixed native vertex on every opposite defining face, which anchors each contact at its nearest vertex. In scx that would split a stage 3 component into one point per vertex, and a point of the other operand's edge that touches both would be cut twice within coincidence of itself: a sliver the build would refuse anyway. No corpus case reaches `Chain` (the only `Chain` in the count files is an unrelated `IncompleteChain`); the unit test that asserts it is the only evidence. Design question for review: anchor each contact at its nearest vertex and refuse the sliver by name, or keep `BooleanUnsupported::Chain`; kept until a case needs it.

**PT61 (near-tangent faces): needs a case list.** The pin cases for #15718, #18166 and WR-647 are not named in the difftest case data. A search of the coordinator directory for "18166", "uvtrim" and "15718" finds `uvtrim-18166-classes.txt` and `-rows.jsonl`, which are per-unit diff tables of the uv-trim keep work (blend executives, mirror, stitch), not Boolean cases, and numeric coincidences elsewhere. Nothing was run. The pin file headers (`coincident_strip.rs`, `curved_strip.rs`, `duplicate_edge_run.rs`) describe the three cases in prose and could be built as truth cases: two planes crossing at a small angle, a G2 round tangent to its body, and a curve running twice along one edge.

**Open.**

- PT62's design question and PT61's case list, as above.
- More than two operands with wires on an edge: the pin has no case to compare to.


## PT34 as built (12-02)

PT34 (channel fill) and PT40 (3-D wire profiles, wire fillet geometry), both new modules of `scx-planar`
(`fill.rs`, `wire3d.rs`; one `pub mod` line each in `lib.rs`), plus one new Owed kind. Sources: the pin
(`prism/fill.rs`, the sketch crate's `profiles3d.rs` and `wire_fillet.rs`) only; the fill is SolidCraft's own, with no
upstream or paper to compare, so no other source was read (12-02 port rule).

### What the pin does and what scx keeps

- **Channel fill.** The pin builds the section between two wall chains (lines and arcs) closed by a face of a chosen
  contour (flat chord, sagitta arc, arc with blended toes, concave arc), with an optional depth cut and a second face on
  an open far side. Its limits are closed form: half circle for a convex face, and for a concave face the first touch of
  the pencil of arcs through the toes with another side of the section (`arc_clearance`, each side grown by twice its
  near-miss tolerance, then a depth margin). Kept whole, in scx types: `Contour`, `Channel`, `FillOptions`, `Filled`,
  `FillNote`, `fill`, `close`, `arc_clearance`, `cut_chain`.
- **Left or replaced.**
  - `loop_crosses`/`near_miss`/`check_regions` over the built loop (the pin's approximate crossing check and profile
    admission, with a `MAX_SEGMENTS` budget count) became `Region::new`, the certified closure, crossing, touching and
    degenerate checks. One check where the pin has two; a section that crosses is `FillError::Section(PlanarError)`.
    The pin's own margins (the clearance growth and the depth margin) are kept, so what the pin built clear still builds.
  - `smallest_arc_sweep`'s conic-window term is the pin's C++ circle builder's limit (an arc under a hundredth of a
    degree is built as a full turn). scx's arcs have no such limit, so the arc floor of `shallow` keeps only the radius
    bound (`MAX_ARC_RADIUS` 1e9). Faces between the zone and the pin's old floor build here and are refused there.
  - `InvalidInput(&'static str)` and `Failure/Reason::Fill` became `FillInvalid` (14 causes), `FillFailure` (5, as the pin)
    and `FillError { Invalid, Refused { why, fit }, Section }`; the fit (nearest size that builds) is kept as the pin does.
  - `&Kernel` became a `Resolution` (the zone tolerance); math through `scx_num::fmath` so results are the same bits on
    every platform.
- **Uncertified math** (accepted 12-02): `arc_clearance` and the depth limits taken from it decide at the near-miss
  tolerance, not at a proved bound. A fill with a concave face reports `Filled::basis = Some(Basis::Sampled { owed: Owed::ChannelFill })`;
  closed-form fills (flat, convex, blended, cut) are `None` and their region is certified by `Region::new`.
  **New Owed `ChannelFill`: record tag 15** (13 is the highest on main at merge; the unmerged branch pt44 takes 14
  for `SurfaceHealth`, so 15 leaves it clear). Owed: the clearance as an interval-certified distance between each arc and side, so the depth margin is a
  proved gap. Pin source `prism::fill::arc_clearance`.
- **3-D wire profiles.** `find_planar_3d_profiles(lines, wires, plane, res, budget, stop)`: lifts in-plane lines and
  wire segments to space, merges nodes within 1e-5, finds candidate planes from the cycle graph (bridges dropped, one
  spanning plane per piece, one plane per corner, at most 256), traces each plane's edges with `find_profiles` and drops
  loops bounded only by in-plane lines. The pin traces on a temporary `Sketch`; scx has no sketch model (the solver only),
  so the inputs are plain `PlaneLine`s and `Wire3` polylines. The ids of a loop are listed in piece order, the pin's in
  its tracing order. The profile's centroid is the polygon centroid of the region.
- **Wire fillet.** `round_corner` (the pin's `round`: setback `r / tan(θ/2)`, centre `r / sin(θ/2)` on the bisector),
  `arc_from_3_points`, `fillet_corner` (the radius, setback-too-large and too-slight refusals, typed as `CornerRefusal`).
  The rest of the pin's `fillet_drawn_lines` (finding the shared end, refusing a tangent or equal-length constraint,
  moving held constraints to a kept 3-D point, de-duplicating Fix constraints, adding Tangent and PointOnLine) is the 3-D
  wire constraint model of PT25, which scx-sketch does not have: Open.

### Pin function map

- `prism::fill::fill` -> `scx_planar::fill::fill` (whole)
- `prism::fill::{build, check_input, scale, second, finite, left_normal, deepest_points}` -> private helpers of `fill` (whole)
- `prism::fill::{close, sagitta_arc, arc_about}` -> `fill::close` (whole)
- `prism::fill::{arc_clearance, leaving, roots}` -> `fill::arc_clearance` (whole; Sampled ChannelFill)
- `prism::fill::{cut_chain, part}` -> `fill::cut_chain` (whole)
- `prism::fill::{shallow, toes, check_face, unbuilt}` -> private helpers of `fill` (whole, except the conic-window sweep term of `shallow`: replaced by scx design, see above)
- `prism::profile::{loop_crosses, near_miss, check_regions}` as used by `fill` -> `Region::new` (replaced by scx design); `near_miss` kept as a private helper for `arc_clearance`
- `prism::profile::{on_arc, on_seg}` as used by `fill` -> private `fill::{on_arc, on_seg}` (partial: the crossing check's other users are not touched)
- `error::fill::FillFailure` -> `fill::FillFailure` (whole); `comparison_status`/`kind` -> `FillError::kind`
- `sketch::profiles3d::find_planar_3d_profiles` -> `wire3d::find_planar_3d_profiles` (whole, on plain inputs)
- `sketch::profiles3d::{Nodes, canonical, push_plane, add_spanning_plane, add_cycle_planes, bridges, find_root, dedupe}` -> private `wire3d` (whole)
- `geom::PlaneGeom::{new, from_normal, to_world, to_local, normal}` -> `wire3d::Plane3` (partial: `flipped`, `offset`, `intersect_ray`, `height`, `dir_to_world` are not needed here)
- `sketch::wire_fillet::round` -> `wire3d::round_corner` (whole)
- `sketch::wire_fillet::Sketch::fillet_drawn_lines` -> `wire3d::fillet_corner` (partial: the constraint rewriting is left, PT25)
- `sketch::wire::arc_from_3_points`, `arc_sweep` -> `wire3d::{arc_from_3_points, Arc3::sweep}` (whole)
- `sketch::wire_fillet::own_points` -> not ported (constraint model, PT25)

### Tests (truths, never pin numbers)

`tests/fill.rs`, 18 tests: a rectangle fills to its area; depth cuts (area `w s`), deeper than the opening and than a
closed channel with the notes; a V channel is a triangle and a trapezoid; convex faces add the circular segment
`R² acos((R-h)/R) - (R-h) sqrt(2Rh-h²)` and past the half circle refuse with the half circle as the fit; concave faces
remove the segment and report the dip below each toe; a concave face past the half circle is refused near it and its
fit builds; the clearance of a bottom line is its depth (short of it by the growth) and half the chord with nothing in the
way, a vertex just under the chord gives 0; a depth cut's bottom stops a concave face with the fit just under it; second
faces convex and concave and unused under a depth cut; a blended face's area against an independent integral of its
closed-form profile for three (h, o); blended toes off the chord refuse, an overlap within the zone is built sharp with its
note; a face within the zone is built flat; a half-disc channel (area `π R²/2`, cut at 2.5 by the circular cap formula,
concave limits); `cut_chain` on a line and on an arc; `close` pieces; seven invalid causes; crossing walls give
`Section`. `tests/wire3d.rs`, 11 tests: a vertical square wire is a profile with area 100, centroid and id; the four
sides of a pyramid (area `25 sqrt 2`, centroid a third up); a loop of in-plane lines only is not listed; a flat wire loop; a
nested square in the plane `y = z` is a hole (area `(100-16) sqrt 2`); an open wire bounds nothing; the square corner of
radius 20 (setback 20, centre (80,0,20), sweep π/2); tangency at 20, 60, 90, 135 and 170 degrees (setback, centre
distance, distance of the centre from both lines, sweep `π - θ`); the refusals typed; three points give their circle;
`from_normal` axes.

### Cost

New code only: no existing path is touched but `Owed` gains a variant (and its record tag) in scx-num and scx-record. A
fill is a few hundred flops per wall segment plus one `Region::new` over a loop of under ten segments; the clearance is
O(sides) closed-form roots per concave face. `find_planar_3d_profiles` is linear in edges plus the pairs of cycle edges
meeting at a node, as the pin, and one `find_profiles` per candidate plane with three or more edges on it.

### Open

- Certify `ChannelFill`: replace the growth-by-tolerance in `arc_clearance` with interval distances from each arc to each
  side, then the depth margin is a proved gap.
- The 3-D wire sketch (PT25: the wire model and its constraint kinds) and with it the rest of `fillet_drawn_lines` (moving
  held constraints to a kept corner point, the Tangent and PointOnLine constraints it adds, the equal-length and tangent
  refusals). `fillet_corner` is the geometry it calls.
- No difftest entry: the pin's `fill`, `profiles3d` and `wire_fillet` are not exposed through the difftest harness (no C++
  comparison exists either: the fill is SolidCraft's own, "SM_ERR (no C++)"). Their pin tests (57 under `prism/fill`, 17
  under the sketch files) were read for cases; the closed-form ones are in the tests above.
- Callers: the app `lip` feature imports `ops::prism` for the fill; scx-features would call `fill`.

## PT30 as built (12-02)

Row PT30 (the pin's wide-vertex and tube-clearance validity checks, `wide_vertices.rs` and the `TubeNotClear` half of `pointers.rs`, plus the repair that centres a wide vertex).

**Spike.** scx-check had the ratio limit as a flat refusal: `WideVertex` at 1000 zones and past under Full, nothing under Import and Stitched. `TubeNotClear` was named only in the findings header as not built. There was no vertex-ball clearance, no edge-tube clearance and no centring repair.

**Built.**

- **Ball and tube clearance** (`scx-check/src/tube.rs`, run by `check` after the vertex clearance). A vertex is asked when its reach is at or past the ratio limit. Under Full it is asked only up to twice the limit (the pin's Test #82 with `GROWTH_PAST_RATIO`); past twice it is still `WideVertex`, now against twice the limit. Under Import and Stitched every vertex past the limit is asked (09 §6 E1), and so is every edge past it (09 §6.3). Under Full an edge past the limit stays `WideEdge`.
- **The ball** follows the pin's `check_vertex_clearance`:
  - It skips faces the vertex bounds.
  - A face its contact proves clear is skipped.
  - A face is a neighbour, and skipped, when one of its edges is a neighbour or an anchor touches it. A neighbour edge ends at the vertex, or touches an anchor within the two reaches. The anchors are the curve ends at the vertex, each at its edge's reach, or the point at the zone when there are none.
  - Undecided adjacency is undecided with the search's own reason.
  - Edges get the same treatment.
  - Each vertex is reported once.
- **The tube** follows the pin's `edge_tube_reaches`. It skips the edge's own faces, faces at either end, and edges sharing an end. Each tube is reported once.
- **New findings.** `Finding::TubeNotClear` and `Undecided::TubeNotClear` each carry the entity, what it reaches, the bracket and the allowance; their sort key is 15.
- **One search, `contact`.** It runs branch and bound over pairs of pieces: a point, a curve span, or a face's uv cell. Boxes come from certified enclosures (`enclose_over`, `point_over`, `box_over`). A cell the region proves outside is dropped. A sample proves contact. The search stops at a cap of 2048 pairs and charges one budget unit per pair.
- **Centring** (`scx-repair/src/centre.rs`: `centre_wide_vertices`, `Step::Centre`, `RepairCause::Centre(CentreCause)`). This is the pin's `centre_wide_vertices` and `centre_vertex`:
  - The items are vertices at or past the limit with at least two curve ends.
  - The vertex moves to the middle of its ends' box.
  - Its accuracy becomes the largest of: twice the largest gap left (to each end, and to each end's pcurve lift on each face), the spread, the widest edge reach, and the zone.
  - At or past the limit the vertex is refused (`Limit`). An end not certified within the two reaches is refused (`EndOff`). A move the body's finish refuses is refused (`Finish`).
  - Each move is tried on a copy of the draft, and the input is never written.
  - `OnItemFailure` gives Stop, Collect or Skip as for the other repairs.
- **Changed tests**, each on purpose:
  - `scx-check` `a_wide_vertex_is_found_under_full_only`: at 1000 zones it now expects nothing (the ball holds the vertex), and the limit it reports is 2000 zones. It proved the flat ratio limit; it now proves the Test #82 band.
  - `scx-check` `vertices_within_a_widened_reach_are_found_and_only_those`: also accepts `TubeNotClear` for the widened vertex. Its 10 d ball reaches faces it does not bound, which the pin reports too.
- No test was removed.

**pin fn -> scx fn.**

- `validation::pointers::wide_vertex_limit` -> `scx_check::tube::limit` (whole)
- `pointers::vertices_to_clear` -> `scx_check::tube::run` with `gaps::wide` (whole: the band below twice the limit is asked, above it is `WideVertex`)
- `pointers::check_vertex_exclusion` -> `scx_check::tube::run` (whole)
- `pointers::check_vertex_clearance` -> `scx_check::tube::ball` (whole)
- `pointers::vertex_neighbourhood_edges` -> `tube::Neighbourhood::{of, touches}` and the neighbour closure in `ball` (whole; the pin's vertex loops at an anchor: replaced by scx design, scx loops hold uses only)
- `pointers::report_vertex_exclusion` -> `tube::report`, `Finding::TubeNotClear` (whole)
- `pointers::report_vertex_too_wide` -> `gaps::wide`, `Finding::WideVertex` (whole)
- `pointers::face_contact`, `surface_clears`, `curve_clears`, `tube_clears`, `exclusion_probe` -> `tube::contact` (duplicate of `tube::contact`)
- `pointers::box_distance` -> `tube::{least, most}` (duplicate of `tube::contact`'s box bounds)
- `pointers::surface_cell_box`, `vertex_ball_reaches::cell_box`, `plane_cell_box` -> `tube::Piece::bound` over `Surface::box_over` (duplicate)
- `pointers::split_cell` -> `tube::Piece::split` (duplicate)
- `pointers::edge_tube_reaches` -> `scx_check::tube::tube` (whole)
- `pointers::vertex_ball_reaches` -> `tube::ball` (duplicate of `tube::ball`)
- The pin's Stitched gap excuse with the two (an edge or vertex gap above its own tolerance excused within the face's, by a clear tube or ball): replaced by scx design. Allowances already add (09 §3), so the gap is within the sum without an excuse.
- The pin's "topology not intact" exits: replaced by scx design (finish guarantees the topology).
- `validation::wide_vertices::centre_wide_vertices` -> `scx_repair::centre_wide_vertices` (whole)
- `wide_vertices::centre_vertex` -> `scx_repair::centre::plan` with the trial finish in `centre_wide_vertices` (whole)
- `wide_vertices::largest_gap` -> `centre::plan` (whole)
- `wide_vertices::ends_within` -> the certified check in `centre::plan` (whole)
- The pin's edge-tolerance spread on a kept move: replaced by scx design (reaches add, so no edge is written)
- The pin's restore on failure and on cancel: replaced by scx design (the input is never written)
- `wide_vertices::update_tolerances_after_boolean` -> partial: what is left is the wiring. scx-boolean does not call `centre_wide_vertices` (flagged).

**Pin tests (20 N).**

Ported as truth tests:

| Pin test | Ported as |
| --- | --- |
| `a_wide_vertex_is_centred_on_its_edges_ends` | `scx-repair/tests/centre.rs` (the same name; the vertex goes back on its corner at the zone, and check finds the body clean) |
| `the_limit_itself_is_outside` | `centre.rs` (a vertex at the limit is moved) and `scx-check/tests/tube.rs` `a_vertex_from_the_limit_to_twice_it_is_held_by_its_clearance` |
| `a_vertex_whose_move_does_not_fit_is_left_as_it_was` | same name, with Stop, Collect and Skip |
| `a_body_inside_the_limit_is_unchanged` | same name, also as a `Step::Centre` `NothingToRepair` |
| `a_cancelled_pass_returns_cancelled_and_puts_everything_back` | `a_cancelled_pass_returns_cancelled` |
| `a_vertex_past_the_ratio_limit_is_accepted_only_where_its_ball_clears_other_topology` | `a_vertex_from_the_limit_to_twice_it_is_held_by_its_clearance` and `a_ball_reaching_a_face_it_does_not_bound_is_not_clear` |
| `widening_a_vertex_does_not_expand_its_neighbourhood_to_the_opposite_face` | `a_ball_reaching_a_face_it_does_not_bound_is_not_clear` |
| `a_ball_on_the_axis_of_a_round_wall_is_proved_clear_of_the_wall` and `a_ball_at_the_centre_of_a_rim_is_proved_clear_of_the_rim` | `a_ball_is_proved_clear_of_round_walls_and_reaches_past_them`, on the torus: inside the boxes, clear on the surface at 1.3, reached at 1.5 against the truth sqrt 2 |
| `inconclusive_exclusion_queries_preserve_operational_errors` and `unevaluable_separate_curve_reports_each_uncertain_vertex_and_continues` | `a_short_budget_leaves_the_ball_undecided_and_a_stop_cancels` (undecided with `Exhausted`, never a finding; the stop is `Cancelled`) |
| (new) | `an_edge_tube_is_asked_outside_full_only` |

Not ported:

- `vertex_ball_cannot_reach_a_separate_wire_edge`: scx-check has no wire bodies; the edge loop covers any edge.
- `distinct_boundary_ids_in_the_edge_zones_are_local_neighbours` and `incident_curve_end_touching_a_separate_face_interior_is_local`: covered by the neighbour rule. No testkit body puts a separate face at a curve end, so neither has a test.
- `a_curve_on_surface_has_no_certified_box_and_counts_as_reaching`, `a_curve_with_only_a_sampled_box_counts_as_reaching` and `a_surface_without_a_cell_box_is_clear_only_by_its_whole_box`: every scx curve and surface encloses (`Piece::bound`). A box that cannot be had is `Why::Enclosure` undecided, not reaching. No input can be built.
- `ends_within_measures_each_end_against_both_tolerances`, `ends_within_sees_a_trim_end_off_its_vertex`, `a_kept_move_spreads_its_edges_tolerances` and `a_move_refused_after_its_tolerances_spread_is_put_back`: the accuracy is chosen at twice the largest gap, ends and lifts included, so `EndOff` is a certified guard that no built body reaches. The spread is replaced (above).

**Decisions (proposed ruling).**

- The ball and tube go in scx-check as one search. Full keeps the flat refusal past twice the limit and for edges. Import and Stitched have no upper cap.
- The repair is an scx-repair entry and a `Step`, not wired into booleans.
- For: the pin's logic, one implementation in place of its six box and contact routines; certified, with undecided where the pin was inconclusive.
- Against: Full now accepts a vertex between 1000 and 2000 zones that main refused, when its ball is clear. A body with wide vertices pays for the search.
- Adversarial: a ball is accepted only when every face and edge it does not bound is proved clear or proved a neighbour. A budget or cap that runs out is undecided, never clean.

**Work counts** (side-channel `perf stat -e instructions:u`, each scx-check test binary single-threaded, the minimum of 3 runs, main 418ac602 against the branch, uncommitted). Bodies without a vertex or edge past the limit pay one comparison each:

| Binary | Change |
| --- | --- |
| gaps | +0.09% (3.69e9) |
| structure | +0.03% |
| radial_order | +0.01% |
| faces_cross, faces_cross_nurbs, never_writes, contract, since, horn, tp_kernel_placement | within ±0.01% |
| scx_check unit | +0.33% (the new unit test) |
| clearance | 39.1e6 -> 110.0e6 (+181%) |
| pin_validation | +3.5% |

The added work is the new check on vertices widened far past the limit: the clearance suite widens vertices to 10 times their nearest neighbour.

**Checks.** fmt; clippy `--all-targets -D warnings` on scx-check and scx-repair; `xtask lint` passed; nextest scx-check 103 passed, 1 skipped; scx-repair 106 passed, 1 skipped; clippy and nextest again on the merged tip (209 passed, 2 skipped); full difftest after the merge of main: 579 passed, 1 skipped; `xtask sampled-ledger` unchanged (14 sites, 54 cases).

**Open.** Wiring `centre_wide_vertices` after booleans (the pin's `update_tolerances_after_boolean`); wire bodies.

## PT44 as built (12-02)

Rows PT44 (B-spline volume map) and PT35 (NURBS surface health, the NURBS half). Both new code
sits beside existing scx-surface paths: no existing path changed, so no dependent-crate check.

**Built.**
- `scx_surface::BSplineVolume` (`volume_map/b_spline.rs`): a trivariate tensor-product
  B-spline or NURBS volume map, lattice `(i nv + j) nw + k`, with `map`, `bound` (control
  hull), `guess` (Greville point of the nearest control point), `joins`/`has_breaks` (knot
  continuity), `domain_holds` and `transformed` (affine). Refusals are named (`VolumeError`).
  It stands beside the `VolumeMap` enum, not as a variant.
- `scx_surface::nurbs_health` (`health.rs`): the pin's NURBS `assert_valid` tests in the
  pin's order and gating, each flaw named (`Flaw::{Point, Curve, InternalPole,
  DegenerateRow, Folds}`). Its `Health::basis` is `Sampled`, owed the new
  `Owed::SurfaceHealth` (record tag 17, `surface_health`).

**Pin functions** (`k` = `solidcore::surface`).
- `k::b_spline_volume::BSplineVolume::new`, `::copy`, `::read_from_db`, `load_nlib_transform` -> `scx_surface::BSplineVolume::new` (replaced by; no db, `Clone` for copy)
- `k::b_spline_volume::VolumeParam::from_code` -> `scx_surface::VolumeAxis` (replaced by)
- `k::b_spline_volume::BSplineVolume::degree`, `::knots` -> `BSplineVolume::{degree, max_degree, knot_vector, breakpoints}` (whole)
- `k::b_spline_volume::BSplineVolume::evaluate_simple` -> `BSplineVolume::map` (whole; the pin builds without `USE_VOLUMES`, so its evaluation is a stub and this one is new)
- `k::b_spline_volume::BSplineVolume::evaluate_bounding_box_simple` -> `BSplineVolume::bound` (partial: control hull of the whole lattice, not the pin's pseudo box of the sub-box)
- `k::b_spline_volume::BSplineVolume::inv_evaluate_guess_point_simple` -> `BSplineVolume::guess` (whole, Greville abscissa; see decisions)
- `k::b_spline_volume::BSplineVolume::is_bounded_simple` -> `BSplineVolume::domain` (replaced by: always bounded)
- `k::b_spline_volume::BSplineVolume::transform_simple`, `::mirror_simple` -> `BSplineVolume::transformed` (whole; a mirror is an `Affine`)
- `k::b_spline_volume::are_equal_nurb_volumes`, `BSplineVolume::approx_eq` -> derived `PartialEq` (partial: exact, no tolerance)
- `k::b_spline_volume_n_lib::{lower, knot, knot_continuity, sample_knots}`, `BSplineVolume::calculate_continuities_simple` -> `BSplineVolume::joins` (partial: parametric continuity from multiplicity; the geometric continuity path is Open)
- `k::b_spline_volume_n_lib::BSplineVolume::has_discontinuities_simple` -> `BSplineVolume::has_breaks` (whole)
- `k::b_spline_volume_n_lib::BSplineVolume::is_curve_in_param_domain_simple` -> `BSplineVolume::domain_holds` (partial: box test only; tight box and plane tests Open)
- `k::b_spline_volume::fixup_knots`, `BSplineVolume::evaluate_iso_parametric_curve_simple` -> Open
- `solidcore::curve::crv_in_volume::CrvInVolume::{new, copy, clone_for_evaluation, clone_exact_bounded}` -> `scx_surface::CurveInVolume::{in_space, in_parameters}`, `Clone` (replaced by; no ownership flags, `Arc` shares)
- `solidcore::curve::crv_in_volume::CrvInVolume::{volume_derivs, evaluate_point}`, `<CrvInVolume as CurveEvaluate>::evaluate*`, `volume_evaluate_point` -> `CurveInVolume::{jet, point}` with `BSplineVolume::map_series` (whole to third derivative; see decisions)
- `solidcore::curve::crv_in_volume::{make_exact_b_spline_1st_out_curve, make_exact_b_spline_out_curve_from_in_space, make_exact_b_spline_out_curve_from_param_space}`, `CrvInVolume::is_analytic` -> `CurveInVolume::exact` (partial: exact where the map has a rule via `VolumeMap::exact_image_curve`; the B-spline lattice gives none, as the pin's does without `USE_VOLUMES`)
- `solidcore::curve::crv_in_volume::CrvInVolume::{compute_breaks, conts_of, cull, fill_mults, knots*, number_natural_knots*, calculate_continuities_ref, set_breaks_cache, cached_knots}`, `continuity_from_code` -> `CurveInVolume::breaks` (partial: base-curve knots and a line's lattice-knot crossings; other curves' crossings refused as `InVolumeError::Crossing`)
- `solidcore::curve::crv_in_volume::classify_against_volume` -> `CurveInVolume::breaks` cut test (partial: refuses `OnCut` where the curve's box meets an unbend's cut, no classification)
- `solidcore::curve::crv_in_volume::CrvInVolume::{edit_parameterization, reverse_parameterization, trim, trim_with_zone_tol, transform, transform_at_depth, create_mirror_curve}` -> `CurveInVolume::{reparametrized, reversed, trimmed, transformed}` (whole; a mirror is an `Affine`, no zone tolerance)
- `solidcore::curve::crv_in_volume::CrvInVolume::{owns_curve, owns_volume, type_code, approx_eq}` -> accessors, derived `PartialEq` (replaced by)
- `k::surface::assert_valid::b_spline_surface_assert_valid` -> `scx_surface::nurbs_health` (whole for the NURBS tests)
- `k::surface::assert_valid::has_knot_multiplicity_greater_than_degree` -> `NurbsSurface::new` refusal (replaced by)
- `k::surface::assert_valid::{has_internal_pole, fails_internal_pole_test}` -> `health::internal_pole` (whole)
- `k::surface::assert_valid::has_degenerate_control_point_row` -> `health::degenerate_row` (whole; see decisions)
- `k::surface::assert_valid::{grid_has_non_monotonic_points, grid_has_non_monotonic_points_to_rounding, grid_non_monotonic, Zero::is_zero, Zero::carries_forward}` -> `health::{grid_folds, line_folds}` (whole)
- `k::surface::assert_valid::{step_within_rounding, turns_back}` -> `health::{step_within_rounding, turns_back}` (whole)
- `k::surface::assert_valid::{advancing_control_lines, certify_monotone_net, insert_refinement_knots}` -> `health::{advancing_lines, certify_monotone}` with `NurbsSurface::insert_knot` (whole)
- `k::surface::assert_valid::{net_point, count, has_nurb, make_nurb}` -> `health::net_points`, `NurbsSurface` accessors (duplicate of)
- `k::surface::assert_valid::surface_assert_valid` (base tests 2 and 3) -> `health::{is_point, is_curve, is_closed}` (partial: base tests 0, 1, 4, 5, 6 Open)
- `k::surface::assert_valid::{assert_test_surface4, assert_test_surface5, assert_test_surface6, surface_approx_tol}` -> Open
- `k::surface::assert_valid::{Reporter::*, ContainedChecks::key, Surface::assert_valid*}` -> `scx_check` health pass, `Finding::SurfaceFlaw` (partial: NURBS faces only, under Import and Full scope)
- `k::surface::assert_valid::curve_bounded_*` -> Open
- `k::surface::assert_valid::{surf_of_revolution_assert_valid, surf_of_extrusion_assert_valid, placement_assert_valid, has_same_parameterization*, curve_b_spline, *_of, generator_*, surface_inside_out, angle_or_zero, parallel_angle, no_tangent_along}` -> Open (analytic, revolution, extrusion checks)
- `k::volume::assert_valid::*` -> unchanged (ledger: replaced by the closed-form `VolumeMap`s); a `BSplineVolume` check is Open

**Decisions.**
1. *Health is a scx-surface query that scx-check calls.* For: the tests read only the
   surface; a query is usable from scx-check, STEP import and builders alike. scx-check runs
   it once per NURBS face and reports each flaw as `Finding::SurfaceFlaw` with the Sampled
   basis (gap key 16), charging the net's point count to the budget. Against: the pin runs
   it inside every `assert_valid`, including the analytic kinds not yet ported. Adversarial:
   can a new finding break a caller that wants clean bodies? Two existing test bodies with
   deliberately bent faces now carry flaws; their tests filter by finding kind and pass.
2. *Sampled, owed `SurfaceHealth`.* For: the verdict is tolerance and turn-angle tests on the
   net and 13 samples, never a proof of self-intersection. Against: the fold test with
   refinement certifies monotone nets exactly when it passes. Adversarial: could a passing
   net still cross itself? Yes (a non-planar net whose lines all advance), so Sampled stands.
3. *Degenerate row by the row's own extent.* For: the pin's `GetMaxDimension` compares the
   largest absolute coordinate, which flags any small row near the origin and none far from
   it; the extent is the intended test (truth over pin). Against: results differ from the
   pin on rows near the origin. Adversarial: could the pin's form be on purpose? Its comment
   says "degenerate row", and a row at the origin of size 1 is not degenerate.
4. *Greville guess.* For: `(t_{i+1} + .. + t_{i+p}) / p` is the parameter where control
   point `i` acts; the pin averages `p + 1` knots, which at degree 1 is off by half a span.
   Against: a different start point for inversion than the pin. Adversarial: the guess only
   seeds Newton; both converge where the pin's does, and the identity test pins the Greville
   form exactly.
5. *`BSplineVolume` beside `VolumeMap`, not a variant.* For: no existing path changes, no
   dependent-crate fallout, the closed-form maps keep their exact arms. Against: callers that
   take `VolumeMap` cannot take it yet. Adversarial: a later variant is additive.

**Truth tests** (no pin numbers): the trilinear identity is exact at dyadic samples
(`assert_eq`); a degree 2/3/2 identity to 64 eps; an affine lattice is the affine map, and
`transformed` of the identity matches it; rational weights: equal ones cancel exactly, one
weight 4 gives the centre x = 7/11; bound, guess, joins, refusals. Health: a clean bicubic
passes; a net folding back (x controls 0, 2, -1, 1, with dx/du checked changing sign) is
flagged `Folds`; a monotone surface whose boundary
line zigzags (0, 2, 1.5, 3, dx/du checked positive) passes after refinement, while the
same zigzag on interior lines is flagged (the pin's rule); a pole, a collapsed interior row, a point and a curve are each
flagged alone.

**Counts.** Added work: none on existing paths (both are new entry points with no callers).
New code: 494 + 417 library lines, 143 + 209 test lines; 12 new tests. Owed tag 17.

**Open.** Pseudo-box bound; `fixup_knots`; geometric continuity path; tight-box and plane
domain tests; iso-parametric curves; `CrvInVolume` (737 LOC); base tests 0, 1, 4, 5, 6;
analytic, revolution and extrusion checks; wrapped (offset, surface in volume) checks; a
`BSplineVolume` validity check.

### Follow-up on the same branch (12-02)

**scx-check wiring.** `crates/scx-check/src/health.rs` runs `nurbs_health` on every NURBS
face under Import and Full scope. Truth tests (`tests/surface_health.rs`): a block whose
faces are their planes' NURBS images is clean; one face given a u knot vector that doubles
back (`S(a + 3w/4, v) = S(b + w/2, v)` asserted first) gives exactly one `Folds` finding,
Sampled, owed `SurfaceHealth`. Counts over the full scx-check and scx-repair suites
(211 tests, side-channel print, removed before commit): 490 NURBS faces checked, 5,068 net
points in all, largest net 169 points, 6 flaws (all on the radial-order tests' bumped faces
and one 6-point test net); no test changed outcome. Added work per check: one pass over the
net plus 13 samples per NURBS face, charged to the budget.

**`CurveInVolume`** (`volume_map/carried.rs`, `volume_map/taylor.rs`): a curve carried
through an optional B-spline lattice (parameter space), then an optional `VolumeMap`, then
an affine map, over a span of its own parameter. `point`, `jet` (to the third derivative),
`reparametrized`, `reversed`, `trimmed`, `transformed`, `exact`, `breaks`; refusals named
(`InVolumeError`).

*Decisions.*
6. *A truncated Taylor ring carries the derivatives.* For: the pin lifts first to third
   derivatives by hand through each map; a four-term series ring (`Series`, implementing
   `Ring`, `Ranged`, `Trig`) runs the existing generic `VolumeMap::map` unchanged, so the
   chain rule is one implementation for every map and the lattice. Against: a new ring type
   and a series form of the lattice evaluation (`map_series`). Adversarial: are `Ranged`'s
   bounds meaningful on a series? It is point-like (`ends` the value); the maps only clip
   and join, which hold for a point.
7. *A lattice knot's crossing keeps the lattice's join.* For: a line crossing a u knot of
   multiplicity m at degree p is C(p - m) there, capped at C2 for the cubic-carrying jet;
   the pin calls every crossing C1 (truth over pin). Against: different breaks from the pin
   on smooth lattices. Adversarial: is C2 at a simple cubic knot true? The image is the
   lattice's polynomial pieces along a line, C(p - m) by the knot rule.
8. *Exact image for any affine.* For: `Curve::transformed` takes any affine, so the exact
   image composes with it; the pin keeps rigid maps only. Against: none found; a scaling
   carries a line or circle to a line or ellipse, which `transformed` already returns.
9. *Crossings of non-line curves refused.* For: no closed form; a refusal is named
   (`Crossing { axis, knot }`) instead of the pin's sampled search. Against: lattices with
   interior knots carry only lines today. Recorded Open.

*Truth tests* (6 + 2): a bent line is the circle of radius u0 with its first three
derivatives to 1e-14; a line through the lattice x = u^2 gives (s^2, .., ..) and its
derivatives exactly at dyadic s; an affine lattice carries a cubic's jet linearly; the edits
by their definitions (reparametrised derivatives scale by 2, 4, 8); the exact circle runs
through the same points; breaks of a cubic with knots of multiplicity 1 and 2 are C2 and C1;
a line across a degree-2 lattice knot is C1 there and moves with reparametrisation; a cubic
across it is refused; a line meeting an unbend's cut is refused. The series ring: t^3/(1+t^2)
and the transcendentals against their closed-form derivatives.

*Counts.* No existing path changed (new type, new crate-private ring and `map_series`;
`CurveParam::then` widened to `pub(super)`). New code: 530 + 258 + 81 library lines, 369
test lines.

**Open (after the follow-up).** Crossings of non-line curves with lattice knots; the pin's
classification against a volume; pseudo-box bound; `fixup_knots`; geometric continuity
path; tight-box and plane domain tests; iso-parametric curves; base tests 0, 1, 4, 5, 6;
analytic, revolution and extrusion checks; wrapped (offset, surface in volume) checks; a
`BSplineVolume` validity check.

## PT44b as built (12-02)

The follow-up to PT44: the cost of the Import health check, then the surface tests PT44 left
Open. The pin's `SmSurface::AssertValid` base tests 1, 4, 5 and 6, revolution test 15 and
extrusion tests 21 and 23 are now in `scx_surface::health`; the analytic and placement tests
are mapped to the scx checks that replace them.

**Built.**
- `nurbs_health` runs base tests 1, 4, 5 and 6 (`health/base.rs`) after the point and curve
  tests, with four new flaws: `Flaw::FlatCorner { u_max, v_max }`, `Flaw::Crease { axis, knot }`,
  `Flaw::NearlySingular { axis, at_max }` and `Flaw::SidesOverlap { axis }`. The pole, row and
  fold tests keep their gating, unchanged by the new flaws.
- `scx_surface::procedural_health` (`health/procedural.rs`): `Flaw::DegenerateGenerator`
  (revolution test 15: the generator is point sized within the section tolerance) and
  `Flaw::TangentAlong { u }` (extrusion tests 21 and 23: a NURBS generator's tangent runs
  along the extrusion, so the sweep is not one to one there). Sampled, owed `SurfaceHealth`.
- scx-check's health pass now takes procedural faces too, charging the net's point count, the
  same as for NURBS faces.

**Pin functions** (`k` = `solidcore::surface`).
- `k::surface::assert_valid::assert_test_surface1`, `k::surface::p1::is_flat_corner`, `k::surface::p7::flat_corners` -> `health::base::flat_corner` (whole: one-sided partials at each corner, both longer than `2 ZONE_DEFAULT`, parallel within 0.5 degrees)
- `k::surface::assert_valid::assert_test_surface4`, `k::surface::p6::calculate_continuities_reached` (the G1 test of a surface) -> `health::base::{crease, crease_samples}` (whole: knots of multiplicity at least the degree, sampled at the pin's other-direction values; tangents past 0.5 degrees and normals past 1 degree)
- `k::surface::assert_valid::{assert_test_surface5, surface_approx_tol}`, `k::surface::p3::find_singularities` (its side test) -> `health::base::{nearly_singular, mean_partials}` (whole: 5 samples a side, the approximate tolerance half the zone, the derivative tolerance from the mean partials)
- `k::surface::assert_valid::assert_test_surface6` -> `health::base::{sides_overlap, boundary, polyline_distance, iso_distance}` (partial: the pin's distance between the two sides is a curve-curve minimum; here a box screen, a polyline screen with its sag, then a 129-point polyline polished by golden section; see decisions)
- `k::surface::assert_valid::surface_assert_valid` (base test 0, the owner's type) -> replaced by: a surface has no owner pointer here, so there is nothing to test
- `k::surface::assert_valid::surf_of_revolution_assert_valid` (test 15, `Bad GenCurve length`) -> `health::procedural::revolution` (whole: the control hull, a line's length over its range, a conic's semi-diameters)
- `k::surface::assert_valid::surf_of_revolution_assert_valid` (tests 0 to 14: sweep interval, polar converter, generator and NURB compatibility, inside-out bits, domain) -> replaced by: one definition (`Revolution::new` refuses `NotFinite`, `ZeroDirection`, `OnAxis`), a net built once from it, no second representation to agree with
- `k::surface::assert_valid::{surf_of_extrusion_assert_valid, no_tangent_along, parallel_angle, angle_or_zero}` (tests 21 and 23) -> `health::procedural::extrusion` (whole for NURBS generators: `|T x a| / |T|` sampled 8 a span, each local minimum polished; flagged within `EFF_ZERO_RAD`)
- `k::surface::assert_valid::surf_of_extrusion_assert_valid` (tests 0 to 20: vector, domain, generator owner and parameterization, cached point and vector, line and planar generators) -> replaced by: `Extrusion::new` refuses `Range`, `NotFinite`, `ZeroDirection`, and `Flat` for a line or conic generator (the sweep of those is a plane); no cache to check
- `k::surface::assert_valid::{has_same_parameterization, has_same_parameterization_curve, generator_has_same_parameterization, curve_b_spline, curve_step_interval, generator_scale_tolerance, curve_inside_out, surface_inside_out, extrusion_of, rev_of}` -> replaced by: one representation per surface (the procedural net is built from its definition with a certified bound), nothing to compare
- `k::surface::assert_valid::{plane_assert_valid, cylinder_assert_valid, cone_assert_valid, sphere_assert_valid, torus_assert_valid, plane_of, cone_of, sphere_of, torus_of}` -> replaced by: the B-rep geometry check (`scx_brep` `check/geometry.rs`, `face_check` and `use_check`): `GeometryCause::OutsideDomain` for the sphere's poles (tests 2 to 5), the cylinder's and cone's v range (tests 1, 2, cone 6 at the apex) and the plane's domain (tests 0, 1); `GeometryCause::FaceWraps` for a span past one period; `Torus::new` refuses `SelfIntersecting` (minor at least major, torus tests 3 to 5)
- `k::surface::assert_valid::{axis2_placement_assert_valid, placement_assert_valid}` -> replaced by: `scx_num::frame::Frame` is a right-handed orthonormal basis by construction; radii and scales are refused non-positive by each surface's `new`
- `k::volume::assert_valid` (`SmBSplineVolume` tests 0 and 1) -> replaced by `BSplineVolume::new`: the pin's tests are stubs that always pass (it builds without `USE_VOLUMES`); the constructor's refusals (`Knots`, `LatticeSize`, `NotFinite`, `BadWeight`) are the validity here
- `k::b_spline_volume::fixup_knots` -> Open (no `fixup_knot_vector` in scx yet; it belongs with the curve's, PT rows for knot editing)

**Decisions.**
1. *The check's Import cost stands, no cheaper form.* For: measured below, the check adds
   at most 0.1% of `instructions:u` over the corpus import. Against: a body of many large NURBS
   faces pays per face. Adversarial: the corpus has almost no NURBS faces after build (one
   face across 85 built files; the NIST bodies with B-spline faces stay unbuilt), so the
   corpus cannot show the per-face cost. The per-face cost is bounded by the budget, which is
   charged the net size before each face, so a huge body stops under the budget rather than
   running long.
2. *Base tests run on every NURBS face, ungated.* For: the pin runs 1, 4, 5 and 6 after 2 and
   3 for every surface; the pole, row and fold tests keep their gating on each other only.
   Against: a creased surface also reports its folds, where the pin would report both too.
   Adversarial: could a base flaw hide a pole? No: the pole test still runs.
3. *Sides overlap by polylines, then polish.* For: the pin's curve-curve minimum distance
   is a solver this crate does not carry; two samples of each side within `2 ZONE_DEFAULT`
   is what test 6 asks. The coarse screen keeps the cost to the box and a 17-point polyline
   with its sag bound on healthy surfaces. Against: a touch narrower than a 129th of a side
   could be missed. Adversarial: the golden-section polish runs from the nearest polyline
   pair, so a single touch is found to rounding when the polylines come within the sag.
4. *Extrusion tangent by sampling, not `GlobalPropertyAnalysis`.* For: the pin's analysis
   is a sampled search too (8 a span, minima polished); the threshold is the pin's
   `SM_EFF_ZERO_RAD`. Against: two minima within one sample step could merge. Adversarial:
   the polish keeps the smaller one, which is what decides the flaw.
5. *Generator size by control hull.* For: a curve lies in its control hull, so a point-sized
   hull is a point-sized curve, exactly, with no sampling. Against: a hull can be larger than
   its curve, so a few curves the pin calls degenerate pass. Adversarial: such a curve has
   control points apart by more than `2 ZONE_DEFAULT` but folds back to a point: no
   constructor builds one.

**Truth tests** (no pin numbers): a flat corner from a net whose corner rows are parallel;
a crease across a knot of full multiplicity, and a herringbone net (equal normals, turned
tangents) that is not one; a side of 1e-6 flagged nearly singular, a true pole (0) not; a
square tube raised by half its side overlapping its open ends, a shut tube not; the arch
(0,0,0) (1,0,1) (0,0,2) extruded along z flagged at u = 1/2 to 1e-6 and along y healthy;
a generator of 1e-5 flagged point sized, a fair one not.

**Counts.** `instructions:u` of one process that parses, imports (the Import-scope check
included) and then runs `k` more Import checks, measured on main 9d411e26 (before PT44),
c05a28a3 (PT44) and this branch, two runs each, side-channel probe only:

| set | k | 9d411e26 | c05a28a3 | PT44b | PT44 adds | PT44b adds |
|---|---|---|---|---|---|---|
| the 7 largest NIST B-spline files | 0 | 1,251,979 M | 1,252,868 M | | +0.07% | |
| the 7 largest NIST B-spline files | 3 | 1,251,763 M | 1,253,033 M | | +0.10% | |
| the 85 corpus files that build | 0 | 1,903,756 M | 1,904,071 M | 1,904,612 M | +0.017% | +0.045% |
| the 85 corpus files that build | 3 | 1,959,340 M | 1,959,353 M | 1,960,083 M | +0.001% | +0.038% |

(means of the two runs, which agree within 0.003%). Both well under the 2% bar, so no
cheaper form was built. The NIST files' B-spline bodies do not build (they are unbuilt
by import), and across the 85 built files one face is NURBS, so these sets bound the cost
on today's corpus, not on a body of many large NURBS faces.

New code: 375 + 184 library lines in `health/base.rs` and `health/procedural.rs`, 143 test
lines, 23 changed lines in scx-check.

**Open.** `fixup_knots` for volumes and surfaces; the per-face cost on a body of many large
NURBS faces (the corpus has none built); geometric continuity of volumes; wrapped (offset,
surface in volume) checks.

## PT44c as built (12-02)

**The health check on a NURBS-heavy body.** A loft of a 64-gon through 4 and through 12
turned, wobbling sections (64 B-spline walls and 2 planar caps; nets of 8 and 24 points a
face), written by the STEP writer and imported. `instructions:u` on one process, two runs
each (they agree within 0.01%), side-channel probe only: an import's cost is the difference
of 3 imports and 1, and the check's is the difference of 10 health passes over the imported
faces and none.

| sections | import (with the check) | health pass, 64 faces | per face | share of import |
|---|---|---|---|---|
| 4 | 10,127 M | 127.2 M | 2.0 M | 1.26% |
| 12 | 102,154 M | 129.3 M | 2.0 M | 0.13% |

Under the 2% bar, so no cheaper form was built. The pass costs about 2 M instructions a
face whatever the net size here: the sampled base tests (corners, side samples, the
boundary polylines) dominate, not the net. Import grows with the sections much faster
than the check does, so the share is highest on light nets; a body of many faces with
nets of a handful of points is where the share would approach the bar.

**Ledger.** `pin-ledger --check` against the pin ends clean (28,785 pin functions, 29,105
rows, 320 stale rows kept as the checker allows). The 10 pin functions without a row are
mapped (rule `PT44c`): `squeeze_edge` (a forwarder under `tracked_edit`),
`proved_bounding_box::probe` (typed errors) and `offset_continues_as_itself` (a forwarder;
the fix flags have no scx counterpart) are replaced; `constant_group`, `try_separate_ends`,
`closed_rail_touches_rim`, `rim_is_smooth_at`, `edgeuse_binormal_along`, `ends_within` and
`moved_pair_room` are Open (unmapped, each with its caller named; no scx counterpart was
found). The duplicate row `MovedTrimPair::bound_before` named a pin function that no
longer exists and is removed; `projected_residual::cross`, whose clone target is gone, is
re-stated Open.

## PT41c as built (12-02)

Builder PT41c, branch `pt41c`: Open of 88 PT41 as built, the pin's free-form sweep paths
and its rails. `scx_features::sweep_point_path` is new.

**Built.** One entry for a planar region swept along a `PointPath`, the pin's
`point_path::sweep_point_path_with` (1 to 1000 segments, `MAX_PATH_SEGMENTS`).

- **Lines and arcs only.** `PointPath::path`, then `scx_make::sweep`: exact, as before.
- **A free-form span** (a drawn spline's Catmull-Rom spans, an edge's ellipse or NURBS
  spans). The pin joins the path into one B-spline and hands it to SMLib's curve sweep
  (`create_sweep_scale`), which samples the path, carries a frame from sample to sample,
  places the profile and skins the sections, with no bound between stations. Here:
  - the frame is the rotation-minimising frame by double reflection (Wang, Juettler,
    Zheng and Liu 2008, the rule `scx_surface::frames` uses in closed form), `SUBSTEPS` = 8
    steps between stations, starting from the profile plane's axes;
  - the stations follow `scx_make::fractions`: one per degree of tangent turn plus twist,
    16 to 2048, evenly by arc length, every joint included;
  - each station is placed by the sweep's own shape laws through the new
    `scx_make::placement_at` (orientation, twist, end scale). `shaped` and `placement_at`
    share one body, `law`;
  - the walls are `scx_make::loft::loft` through the placed sections, one loft per loop,
    each hole subtracted by one Boolean.

  The result reports `Basis::Sampled { owed: Owed::PathSkin }`. **`Owed::PathSkin` is new,
  record tag 37.**
- **Refused by name:** guide rails on a free-form path (`Rails`), a tangent jump between
  segments (`Corner { join }`), a closed free-form path (`Closed`), a profile plane off
  the start or (perpendicular, direction) not square to it (`Refusal::Placement`), and a
  profile segment the scaled sections cannot carry (`Segment`).

**Rails: three or more.** The pin refuses three or more rails at every entry
(`loft_rails`, `smlib_sweeps` twice, `build`, `surfaces`, `sweep_path`). scx's `Rails` has
one or two, so it already refuses the same way. Nothing to port.

**No second fitter.** The pin's curve sweep uses no projection fitter. Its sections go to
a skin, so the reuse here is scx's loft. IN4b's fitter is not on this route.

**Pin functions** (rule `PT41c`, all partial, target
`scx_features::path_sweep::sweep_point_path`):
- `nurbs::srf_adv::p6::create_sweep_scale_traced`;
- `primitive_creation::p3::construct::PrimitiveCreation::{create_curve_sweep,
  create_curve_sweep_with_placements, curve_sweep}`;
- `primitive_creation::p3::geometry::prepare_curve_sweep`;
- `sweep::api_brep::{create_curve_sweep, create_curve_sweep_with_placements, curve_sweep}`;
- `solidcore_ops::sweep::{joined, sweep_placed}`.

The kernel crate (`point_path.rs`, `sweep_path.rs`) is outside the ledger.

**Decisions.**
1. *A loft skin, Sampled, not exact.*
   - For: parity first. The pin's sweep is sampled too, and returns no bound. The loft
     is scx's skin and certifies the surface's distance from each section.
   - Against: between stations, nothing bounds the frame's drift or the skin.
   - Adversarial: "scx's frames are exact, wait for a certified free-form frame." That
     leaves every drawn spline sweep refused, and the pin builds them today. `PathSkin`
     is the honest label until the bounds exist.
2. *Lines and arcs stay on the exact sweep.*
   - For: no answer gets worse. A path with no free-form span never reaches the skin.
   - Against: two routes in one entry.
   - Adversarial: "one skin for all paths is simpler." It would turn exact answers into
     Sampled ones, which is a loss in truth.
3. *`placement_at`, not a second law.*
   - For: the shape laws (orientation, twist, end scale) are `shaped`'s. One body serves
     both, so there is one signature per operation.
   - Against: `scx_make` gains one public function.
   - Adversarial: "copy the law into scx-features." That is a duplicate, which the port
     rules forbid.
4. *Corners and closed paths are refused, not built.*
   - For: the pin's mitred runs and the closed-path stitch need their own truth tests.
   - Against: the pin builds both.
   - Adversarial: "loft through the corner." A loft rounds the corner, which is the
     wrong answer. A named refusal is better than a wrong solid.

**Truth tests** (`scx-features/tests/path_sweep.rs`):
Each volume is by `scx_mass`; the wanted value is a closed form.
- A straight cubic span with uneven controls, a circle of radius 2: `V = pi r^2 L`, 1e-9,
  17 stations (the least count).
- The rational quadratic quarter circle (radius 20), a square of side 2: Pappus,
  `V = A r pi / 2`, 1e-4, 91 stations (one a degree). The end square's four corners are
  body vertices within 1e-6, which checks the frame's quarter turn.
- A five-point 3-D Catmull-Rom spline, a unit circle: `V = pi L`, with `L` from a
  20,000-chord polyline through the span's own points (not its quadrature), 1e-3.
- A ring (radii 3 and 1) along a straight span: `V = pi (9 - 1) L`, 1e-9. An end scale
  of 2 on a unit circle: the frustum `pi h (1 + 2 + 4) / 3`, 1e-6.
- A square kept parallel along a rising span: `V = A * rise`, 1e-6.
- A polyline path: the exact sweep, basis `None`, 0 stations.
- Refusals by cause: `corner`, `Closed`, `placement`, `Rails`.

**Counts.** These are `instructions:u` for the existing sweep test binaries on main and on this
branch, each whole binary, twice each (the runs agree to 0.01%).

| binary | main | pt41c |
|---|---|---|
| `scx-make` `sweep` | 8,684.4 M | 8,684.4 M |
| `scx-make` `sweep_laws` | 3.09 M | 3.09 M |
| `scx-make` `sweep_along` | 57,905.8 M | 57,905.8 M |

`shaped` now calls `law` with the same arguments, so the exact sweeps do no added work.
The new route runs only for a path with a free-form span, which was refused before.

**Open.**
1. `PathSkin`: a certified bound on the integrated frame's drift and on the skin between
   stations.
2. Mitred free-form runs at a corner (the pin's `cornered`) and closed free-form paths (its
   stitch).
3. Rails along a free-form path (the pin's `sweep_controlled`).
4. A Translate along a free-form path could have exact tensor-product walls instead of
   the skin.
5. The same skin could serve `scx_make::sweep`'s `NeedsKind` frames on lines and arcs.

## PT41b as built (12-02)

Builder PT41b, branch `pt41b`: Open 2 of 88 PT41 as built (item 5), `sweep_helix` with the
axis out of the profile's plane. `AxisOutOfPlane` is removed.

**Built.** One screw, not a second sweep. `scx_make::screw` takes the axis as an argument,
`ScrewAxis { origin, direction }`. `ScrewAxis::of(plane)` is the old meridian placement,
and every existing caller passes it.

- **The axis is the plane's y through its origin.** This is the old path, unchanged.
- **The axis lies in the plane.** The region is moved rigidly into the meridian frame. Its
  faults and walls are mapped back to the caller's segments.
- **The axis is out of the plane.** The same `Plan` and `Build` run with the profile across
  the helix. The walls are the same `scx_surface::Sweep` of each segment placed in space,
  under the same `scx_surface::Screw`. The caps are the profile's plane carried by the
  motion to each end. A line within the resolution of parallel to the axis sweeps its
  cylinder; that cylinder's radius is the mean of the line's ends.

The pin does the same in one place: `helix::helix_profile` checks the profile, and
`sweep::screw::screw_sweep_with` sweeps profile curves in any plane. The checks on a tilted
profile are as follows.

- **The motion crosses the plane one way.** This is exact. The velocity across the plane,
  `t(p) . n = (p - o) . (n x k) + lambda (k . n)`, is affine in the plane. Its range is
  therefore read from each segment's reach along its gradient (`reach_along`, the general
  form of `reach`). It must keep one sign, more than the resolution from zero. Otherwise
  the profile is refused `Along`. The sign decides which way the generators run and which
  way the caps face.
- **The sampled checks.** The pin reads 8 points a segment; this port reads 32. The checks
  are:
  - clearance from the axis (`Axis`);
  - the span round the axis, which must be under half a turn (`Around`, new);
  - the extent along the axis once each point is carried back to the first point's
    half-plane, `h - lambda theta` (the pin's `along`), against the pitch. Coils that
    could meet are refused `Coils`: total + span >= 2 pi and extent >= |pitch| - resolution.

  The faces report `basis: Some(Sampled { owed: HelixTilt })`. **`Owed::HelixTilt` is new,
  record tag 30.**
- **A radial law across the helix is refused `LawAcross` (new).** The pin refuses it too
  ("not within one half-plane of the axis").
- **A zero axis direction is refused `AxisLine` (new).**

**Pin functions.**
- pin `kernel helix::sweep_helix` -> `scx_features::sweep_helix`, then `scx_make::screw`
  (whole).
- pin `kernel helix::helix_profile` -> `scx_make::screw::screw`'s `across` (partial). The lean is
  exact; span, clearance and coils are Sampled. The pin's eight samples a segment become
  32. Left: certified bounds.
- pin `sweep::screw::axial_radius` -> the `axial` test in `scx_make::screw` (whole).
- pin `sweep::screw::sweep` -> `scx_make::screw` (partial). Left: the entry that takes a
  list of any 3-D curves has no scx caller.

The kernel crate (`helix.rs`) is outside `pin_fn_ledger.tsv`. The two `sweep/screw.rs`
rows are mapped under rule `PT41b`.

**Decisions.**
1. *One `screw`, the axis as an argument.* This is one signature for one operation.
   - For: the brief, and the pin, whose screw takes any plane. The meridian case is now
     one placement among many.
   - Against: every caller changes, 12 call sites.
   - Adversarial: "a second entry would keep the old signature." That gives two
     signatures for one operation, which 04 rules out.
2. *An in-plane axis is moved into the meridian frame, not swept as tilted.*
   - For: the old exact checks (radius, height) apply.
   - Against: a remap of segment indices back to the caller's order, `turned_loops`, for
     loops that `Region::new` reversed. It moved here from `scx_features::helix`, which
     held the in-plane code before. The shifted-axis coil test exercises it.
   - Adversarial: "the tilted path would handle it." It would: there `t . n` is the signed
     distance from the axis. But its checks are Sampled, while the meridian path's are
     exact and owe nothing. An in-plane axis keeps the exact path.
3. *Sampled, not certified, for span, clearance and coils.*
   - For: parity first. The pin samples, and the lean (the one check the motion's
     direction rests on) is exact.
   - Against: a thin profile feature between samples could pass the clearance check.
   - Adversarial: "32 samples beats the pin's 8, so call it certified." No. Owed is the
     honest label until the bounds are proved.
4. *A law is refused across the helix.*
   - For: the pin refuses it.
   - Against: `scx_surface::Screw`'s law translates every point along one turning radial
     direction. That is well defined for a tilted profile, so scx could build it.
   - Adversarial: "build it, the surface is exact." No truth test exists for that case,
     and nothing in the pin or the app asks for it. It stays a named refusal.

**Truth tests** (`scx-features/tests/helix.rs`). Pappus for a screw is
`V = Theta * A * |t(c) . n|` at the centroid `c`. Each case checks the volume to 1e-3,
and the body passes `scx_check::check` at Import (a clean `Solid`) and
`scx_check::contract`.
- A disc across the axis: `48 pi = turns * pitch * A`.
- A disc and a square on a plane leaning 45 degrees: `Theta A (20 sin a - lambda cos a)`.
- A square beside the axis on the plane x = 5: `Theta A 11`, with exactly two cylinder
  walls of radius `sqrt(125)` and `sqrt(169)`.
- Two whole turns of a square on a plane leaning 60 degrees: each corner and the same
  corner risen `2 * pitch` along the axis are body vertices, within approx. This is the
  closed-form pitch.
- Refusals by cause: `along` (the plane leans so that `t . n` vanishes at the disc's
  centre), `coils`, `around` (the axis through the profile), `law_across`.

The old `AxisOutOfPlane` assertion is now `around`: an axis across the plane and through
the disc.

**Counts.** These are `instructions:u` for the existing screw test binaries on main and on
this branch, one test at a time, twice each (the runs agree).

| binary | main | pt41b |
|---|---|---|
| `scx-make` `screw` | 72,565.4 M | 72,565.2 M |
| `scx-make` `screw_boolean` | 33,630.0 M | 33,629.9 M |

The meridian path is unchanged; the axis comparison costs nothing measurable.

**Open.**
1. `HelixTilt`:
   - certified bounds for the clearance, span and along-extent over each segment;
   - a proof that the profile's image in the first point's half-plane does not overlap
     itself (each helix meets the profile once). Neither the pin nor this port checks it.
2. A radial law across the helix (`LawAcross`), if a caller ever needs it.

## PT27 as built (12-02)

Builder PT27, branch `pt27`. Rows PT27 (the lip) and PT41 (the small app helpers), ported to
scx-features, with one planar function in scx-planar and two in scx-bodyq. All of it is app-layer
code of the pin's `kernel` crate (88 §Flags 1; in scope by 04, 12-02).

**What the pin does, and what was kept.**
- `app/lip.rs` builds a lip directly on the body's record: the rim face's band along a loop is
  pushed out along the normal, its walls continue the walls below (a union cannot join them, the
  faces would coincide), and the far edge's place against the face's other loop is decided by the
  solidcore kernel's `Loop2::placement`. Kept whole, in scx's draft: the rim face is removed and
  the rest of it, the band's walls and its top are added in `body.edit()`, each wall's loop in the
  orientation the pin's `right` flag gives, then `exit_since` runs the contract.
- `Loop2::placement` (solidcore `prism/placement.rs`, which the lip alone calls) is ported whole to
  `scx_planar::placement`.
- `app/helix.rs`: `sweep_helix`, `sweep_helix_radial` and `loft_to_point` are entries over the
  SMLib screw sweep and loft to a point. scx has both constructors (`scx_make::screw`, `loft_hull_to_point`,
  `loft::loft_to_point`); the entries are the pin's frame handling and checks over them.
- `app/point_path.rs` is mostly a data layer (a 3D sketch's spline as Catmull-Rom Bezier spans, a path
  in `PathSeg`s with their own length and arc-length solve). scx has the sweep's path
  (`scx_surface::frames::Path`: lines, arcs, helices, with `frames` at a fraction of the arc length), so the
  port is the polyline and exact-piece path, `edge_path`/`curve_path` for lines and circles, and
  `face_section_along`.
- `curvature_comb.rs`: `edge_comb` and `iso_comb` were already `scx_bodyq`'s; `edge_distance` is `scx_bodyq::edge_distance`
  (closed-form foot, better than the pin's sampled golden section). `comb_edge_near` and `edge_middle` are new.

**Public API.**
- `scx_features::{raise_band, rim_band, Lip, Rim, RimBand, LipCause}`; `Feature::Lip` (tag 9, name `lip`).
- `scx_features::{sweep_helix, Helix, loft_to_point, ApexLoft, HelixCause}`.
- `scx_features::{PointPath, PathPiece, PathCause, along_path, curve_path, edge_path, face_section_along, SectionCause}`.
- `scx_planar::{placement, LoopPlacement, PlacementError, Segment::distance_to}`.
- `scx_bodyq::{comb_edge_near, edge_middle}`.

**Function map (the PI2 ledger reads these).**
- pin `kernel/lip.rs::raise_band` -> `scx_features::raise_band` (whole; the pin's history entries are the draft's `derive` lineage: rest of the face `Face`, each wall `Edge` of the loop edge it rises from, top `Offset` of the face).
- pin `lip.rs::rim_band` -> `scx_features::rim_band` (whole).
- pin `lip.rs::{Piece, Arc, offset_loop, pieces, turn, rim_loops, profile, piece_edge, wall}` -> `lip.rs` of the same names (whole; `piece_edge` is `Writer::edge_of`, `rim_loops` and `pieces` are `read_rim`).
- pin `lip.rs::face_at` -> `read_rim` (replaced: the planar face whose region holds the point's foot in uv, within a thousandth of the body's span, instead of the nearest display triangle).
- pin `lip.rs::LipRefusal` and the `fail(..)` strings -> `LipCause` (typed: Size, NotOneShell, NoFace, NotARim, ZeroEdge, OffsetClosesArc, ParallelEdges, ArcAtCorner, ArcOffPlane, RimCurve, BandFillsRim, BandCrossesRim, Placement, Profile, Build, Finish).
- solidcore `prism/placement.rs::{Loop2::placement, seg_distance, candidates, crossings, line_circle, span_on, covered, point_distance, Seg2::distance_to}` -> `scx_planar::placement` and `Segment::distance_to` (whole; `holds` is `scx_planar`'s `winding`, which decides an arc exactly as the pin's does).
- pin `helix.rs::sweep_helix` and `sweep_helix_radial` -> `sweep_helix` (one function, `Helix::law` empty or not; `continuous_flanks` is `Walls::Joined`) (partial: an axis out of the profile's plane is refused `AxisOutOfPlane`; the screw turns a profile in a plane of its axis).
- pin `helix.rs::helix_profile` -> `sweep_helix`'s checks and `scx_make::ScrewFault` (partial: the pin's unwound extent along the axis for a profile across the helix is not computed; the in-plane case is `ScrewFault::Coils`, whose message replaces the pin's "section slightly smaller than the pitch" text).
- pin `helix.rs::rot` -> `scx_surface::frames::Rotation::about` (duplicate, not needed).
- pin `helix.rs::sweep_helix_mesh` -> not built (Open 1).
- pin `helix.rs::loft_to_point` -> `loft_to_point` (partial: a convex loop with a cone beside a flat wall, the rounded square, is refused `ApexUndecided`: Open 2).
- pin `helix.rs::loft_to_point_with_rails` -> not built (Open 3).
- pin `point_path.rs::{PathPiece, PointPath}` -> `PathPiece`, `PointPath` (partial: `Polyline` and `Exact`; a spline is `PathCause::Spline`, Open 4); `PointPath::{segs, points}` -> `PointPath::{pieces, path}` (the lines of a polyline between points more than 1e-9 apart, chained from the piece before; `points`, the polyline view, is not needed by anything in scx).
- pin `point_path.rs::{PathPiece::spans, SpaceBezier, spline_spans}` -> not built (Open 4); `along_path` -> `along_path` (whole, over `frames`).
- pin `point_path.rs::{edge_path, curve_path}` -> `edge_path`, `curve_path` (partial: lines and circles; an ellipse, a B-spline and the conics are `PathCause::Curve`, Open 4).
- pin `point_path.rs::face_section_along` -> `face_section_along` (whole; the section is `scx_boolean::face_section`'s wire).
- pin `point_path.rs::{project_onto_face, sketch_record_curve}` -> not built (Open 5; they call SMLib's projection).
- pin `curvature_comb.rs::{CombTooth, edge_comb, iso_comb}` -> `scx_bodyq::{Tooth, edge_comb, iso_comb}` (duplicate, already built); `check_density`, `MIN_COMB_TEETH`, `MAX_COMB_TEETH` -> `scx_bodyq`'s count check (at least 2) and the budget (replaced: the 2000 cap).
- pin `curvature_comb.rs::{comb_edge_near, coarse_near, nearest_on}` -> `scx_bodyq::comb_edge_near` (whole; the exact foot is `edge_distance`, so the golden-section search is not carried).
- pin `curvature_comb.rs::edge_distance` -> `scx_bodyq::edge_distance` (duplicate); `edge_middle` -> `scx_bodyq::edge_middle` (whole).

**Decisions (proposed coordinator rulings).**
1. *Where the lip lives.* scx-features, a new `lip` module, with the loop placement in scx-planar. For: the placement is a planar loop relation with no body in it, and `winding` is crate-private there; the lip is a feature (a body in, a proved body out). Against: a separate crate. The lip alone uses `placement`; adversarial check: nothing in scx-features needs the placement but the lip, so it would sit in a second home only if another caller appears.
2. *The lip is certified, not Sampled.* The band's walls, rest and top are exact lines, arcs and planes built from the rim's own edges; the only decision made on tolerance is `placement`, and the result goes through `exit_since`'s contract, so a wrong class gives a refused body, never an unproved one. No Owed is added, none is recorded on an entity. (The pin's `tol`, a scaled model size, is kept because the pin's behaviour on near-coincident loops depends on it.)
3. *`sweep_helix` carries holes.* The pin sweeps the outer loop only (`Only the outer loop is swept`); `scx_make::screw` sweeps every loop, so a hollow profile gives a hollow coil. For: truth (the section is the region); the pin's drop is silent. Against: a different body from the pin for a hollow profile.
4. *One entry for a loft to a point.* A convex loop is `loft_hull_to_point` (flat triangles and cones, exact), the rest `loft::loft_to_point`. For: the two scx constructors cover disjoint cases and the pin's one entry covered both; the first is the pin's pyramid and cone. Against: the walls of a rounded square are refused where the pin builds them (Open 2).
5. *Pitch zero, axis not in the plane.* `scx_make::screw` refuses a zero pitch without offset (a revolve) and the pin allowed it; an axis out of the profile's plane is refused here and was built by SMLib in the pin. Both are named causes, not silent changes.

**Tests (truth, never pin numbers).**
- `crates/scx-features/tests/lip.rs`: a ring's band is the annulus of its width and height on both loops (volume = ring + pi(R^2 - (R-w)^2)h, inner likewise); a band wider than the ring overhangs the hole (the same formula, the face left is the underside); the exactly-wide band is `BandFillsRim`; a band whose far edge crosses an off-axis hole is `BandCrossesRim`; a rectangle's mitred band (volume and face count); an L with a reflex corner (volume from the inset L); a half disc is `ArcAtCorner`; sizes and places by cause; `rim_band` areas on both loops; every result the same twice and the input unchanged.
- `crates/scx-planar/tests/placement.rs`: nested and disjoint circles, a loop along itself and its reversal, within and just outside the distance, crossing circles and rectangles, polygons in circles, arcs, the refusals, `distance_to`.
- `crates/scx-features/tests/helix.rs`: a coil's volume by Pappus (A * 2 pi R * turns) for two axes, a radial law's integral, the refusals by cause, a pyramid and a cone from either side of the plane (volume positive), the rounded square and an L refused by name, a polyline path's length and stations by arc length, bad paths, a can's edges as paths (circle length 2 pi r, seam 7), a block's top cut along X and along Y (lengths 10 and 8) and the refusals.
- `crates/scx-bodyq/tests/comb_pick.rs`: the nearest rim and its distance `sqrt(dz^2 + (rho - r)^2)`, the seam not picked, the refusals.
- `crates/scx-features/tests/frame.rs`: the feature tag count 9 to 10 (a new tag, nothing weakened).

**Work counts.** Added work on existing paths: none. scx-planar gains a file and an export; scx-bodyq two functions; scx-features
modules and one `Feature` variant (the tag table). New code costs, from the tests: a ring lip, with the contract, takes about 0.1 s in debug.

**Open.**
1. `sweep_helix_mesh` (a faceted screw of a convex polygon, stations per turn, for faceted booleans): a pure function, not built.
2. A convex loop with a cone beside a flat wall (a rounded square pyramid): `ApexUndecided` in `loft_hull_to_point` (the face-crossing check cannot decide a flat wall's plane holding the cone's apex). The pin builds it.
3. `loft_to_point_with_rails` (one or two guide rails and a `RailFit`): not built; the loft has rails (`loft_rails`) but no apex entry over them.
4. Spline paths (`PathPiece::Spline`, `SpaceBezier`, B-spline and ellipse `curve_path`): scx's path frames are closed forms of lines, arcs and helices (`frames` says a spline path needs a certified enclosure of its frame).
5. `project_onto_face` and `sketch_record_curve` (the sketch's curves onto a face, a sketch segment as a record curve): need a curve-on-face projection; `scx_bodyq`'s `curve_on_face` reads may be the base.
6. The lip with an arc meeting another edge at a corner, an ellipse or a spline rim edge: refused by name as in the pin; a rim with more than two loops or an inner loop of several faces is `NotARim`.
7. An axis out of the profile's plane in `sweep_helix` (a profile across the helix).

## PT31 as built (12-02)

**Landed.** Fairing of curves, nets and faces.

- `scx_nurbs_surface::fair` (new): the thin-plate energy `∫∫ ‖S_uu‖² + 2‖S_uv‖² + ‖S_vv‖²`
  (curves `∫ ‖C''‖²`) as `PᵀGP`, `G` a tensor product of banded Gram matrices integrated
  exactly per span by Gauss-Legendre. The fairing takes a Newton step on the free points
  (banded Cholesky, factorised once). The step is scaled by `strength`, clamped to the
  tolerance ball and halved until the energy does not rise, as the pin's loop does. The
  boundary row is held (`Hold::Boundary`), or the boundary row and the row next to it
  (`Hold::Tangent`). Typed `FairError` (`kind`, `name`, Display, `source`) replaces the
  pin's string refusals. `FairOptions::new` validates its inputs, so there is no failing
  default and no setter.
- `scx_features::fair::fair_faces` (new, `Feature::Fair`, code 9): for each picked face,
  `scx_local::face_net`, then `fair_surface`, then `scx_local::move_face_cvs` with the
  inner points that moved. The faces' edits are chained with `Changes::then` and the body
  is proved at `exit_since`. A face whose every point is held gets an unmoved report at
  its energy, as the pin's `held_face` does. The reports are combined by the pin's rules.

**Pin fn → scx fn map** (logic level):

| pin | scx | how |
|---|---|---|
| `fair_curve`, `fair_bspline_curve`, `fair_nurbs_curve` | `fair::fair_points`, `fair::fair_curve` | whole; the three are one path over the points (weights kept), duplicates collapsed |
| `fair_net`, `fair_bspline_surface`, `fair_nurbs_surface`, `fair_surface` | `fair::fair_net`, `fair::fair_surface` | whole; one path, duplicates collapsed |
| `Gram`, `Net::energy_gradient`, `Net::system`, `Interior`, `Band`, `free_span` | private `Gram`, `Problem`, `Free`, `Band`; public `fair::fairness_energy`, `fair::bending_energy` | whole |
| `record_net`, `positions`, `reweighted`, `degree_of` | replaced by `NurbsSurface`/`NurbsCurve` accessors and `with_points` | replaced by |
| `held_face` | `FairError::AllHeld` + `fairness_energy` in `fair_faces` | replaced by a typed refusal handled at the caller |
| `fair_faces` | `scx_features::fair::fair_faces` | partial: whole NURBS boxes only (below) |
| `patch_edges_with`, `patch_edges_report`, `general_fill`, `matched_patch`, `picked_loop`, `nearest_edge` | none | PT32 Open |

**Decisions.**

1. *No Owed is carried.*
   - For: the result is a valid spline by construction. Movement is bounded by the
     tolerance ball, a proved bound under the convex hull. The energy is the method's own
     objective and is checked exactly (the trace never rises). The edges are held bit for bit.
   - Against: "fair" has no outside truth to certify against beyond the energy.
2. *Trimmed faces, and faces with holes, are refused* (`FairCause::Net` with
   `NetUnsupported`).
   - For: the held border is the net's border, and that is the face's boundary only on an
     untrimmed face. The pin swaps the surface under fixed edges, so on a trimmed face the
     faired surface leaves its edges. That would be a wrong body, which porting policy
     allows us to depart from.
   - Against: the pin fairs trimmed faces. Open: fair them with the trim's pcurves held,
     or re-fit the edges.

**Tests (truth).**

- scx-nurbs-surface (11 tests):
  - the energy matches an independent Simpson integral (1e-9 relative)
  - an affine net has zero energy and does not move
  - the trace never rises; the held layers stay bit for bit; movement stays within the
    tolerance
  - one full step reaches the minimum
  - a curve keeps its ends and its weights
  - `fair_net` equals `fair_surface`
  - typed refusals
- scx-features (2 tests), on a block whose top is a bumpy 7x7 bicubic:
  - the energy goes down and is the body surface's own (`fairness_energy` before and after)
  - the edges and other faces are unchanged
  - the volume equals the faired net's closed form `100 Σ z_ij a_i a_j` within 1e-9
  - a duplicate pick changes nothing
  - refusals by name

**Costs.** No existing path changed: the work is two new modules, one new `Feature`
variant, and new dependencies of scx-features (scx-local, scx-nurbs-surface). Before/after
counts are not applicable. The existing test `feature_tags_agree_both_ways` now counts 10
tags, up from 9, for the new variant. One fairing step costs one banded factorisation, O(n·b²) for n
free points and band b, then O(n·b) per back-substitution and energy evaluation.

**Open.**

- PT32 (hole fill at body level): built, below (PT32 as built).
- `fair_faces` on trimmed faces (decision 2).


## PT37 as built (12-02)

PT37 (bridge, boundary patch, boundary surface and join, loft blend) as `scx_features::bridge`, one new module (one
`pub mod` line in lib.rs). No new Owed kind, so no record tag (main's highest is 15, `ChannelFill`). Sources: the pin
(`crates/kernel/src/{bridge,boundary,boundary_network,loft_blend}.rs`) and scx's own `scx-make` (MK11, MK12, MK12b),
which already holds most of what these entries stand on.

### What exists and what this adds

The pin's entries are the face level over three things scx-make already ports: the Hermite-row blend
(`section_blend`, MK12, the pin's `bridge::section` and `loft_blend` moved into the kernel), the frame builders for an edge
chain (`section_frames`, `section_frames_outward`, MK12b, the pin's `Support::station`, `shape` and `ChainLine`), and the
patches through curves (`coons`, `gordon`, MK11). `blend_edges` (MK12b) already covers one open edge to one open edge.
Added here, over those and `scx_stitch::stitch`:

- `boundary_patch` and `Boundary`: the two-sided patch and the pin's `bridge` (frames in, sheet out), with every refusal of
  `check_input` typed (`BridgeError`: counts, samples, crown, per-boundary station count, non-finite, no leave, no length,
  loop gap). Three or four boundaries are `Unsupported(GregoryCorner)`, as the pin refuses them (issue 763).
- `loft_blend`: sections of frames to a sheet.
- `blend_between` and `ChainSide`: the blend between two edge chains of two bodies, which `blend_edges` does not do. Chains
  of several edges; the leave direction towards the other chain's middle or an `align` point, the support face holding at
  least 0.2 of it; open chains paired by the pin's rule (the end `seam` is nearer, else the way that puts the ends nearer);
  closed chains paired by area vectors, nearer pairing when the loops stand almost square, from the station nearest
  `seam` or the start that puts each station nearest its partner. `stitch_blend` sews the blend to the bodies.
- `boundary_surface`: curves from `PatchSide`s, points (a cubic through them, chord-length parameters) or a single edge;
  two each way is a Coons patch, more a Gordon surface.
- `boundary_join`: `stitch` of target and surface, refused when they share no edge.

### Decisions (proposed coordinator rulings)

1. **Frames and surface: one implementation.** The pin's `bridge`/`section`/`third_derivative` and `loft_blend` are
   replaced by `scx_make::section_blend`: the Hermite rows at the first and last section are the same conditions (position,
   tangent, curvature, change of curvature, the crown scaling the leave speed), but scx skins the stations (CN4,
   `Edge::Held`) where the pin interpolated each cross-section's control rows with a cubic and joined Bezier spans for
   interior sections of a loft blend. For: the pin's own note ("not a surface with a truth of its own"), one construction,
   certified `through`. Against: the numbers differ from the pin's between the stations. The G2 truth test holds the prescribed
   tangent and curvature at both ends, which the pin's also does; the middle of a Hermite G2 cross-section is not the circle
   that gave the conditions (1% radial at 0.6 rad), in either.
2. **Frames reading is not ported again.** `bridge::frames`, `frames_across`, `frames_on`, `Support`, `Walk`, `shape` and
   `loft_blend::section_frames` map to MK12b's `section_frames` and `section_frames_outward`, which read the uv from the
   use's pcurve where the pin projected the point. The pin picked edges by points on them (`bridge::chain`): picking is the
   caller's, so chains are `EdgeId` lists.
3. **A sheet, not a `Featured`.** The features' exit proves a closed outward body; these are sheets, so they return
   `scx_make::Made` (and a `Bridged` with the surface and its certified `through`) and skip `exit`.
4. **The sheet may be absent.** A blend between two closed chains is a tube whose `u` seam is a closed NURBS face, which
   `nurbs_sheet` refuses (`Unsupported::NurbsFace`, MK15b's seam). `Bridged::made` is then that `Err` and `surface` is still
   the certified surface; the pin built a body there.
5. **Gap.** The pin's `boundary_gap` samples 257 points of each blend boundary against the chain curve. Here
   `Bridged::through` is a certified bound of the miss of the stations (CN4's), and between-station excursions are not
   measured, as the pin's sampling also missed them. For: certified and no sampling; Against: not the same number.

### Pin function map

- `bridge::bridge`, `bridge::section`, `bridge::third_derivative` -> `bridge::boundary_patch` over `scx_make::section_blend` (replaced by scx design)
- `bridge::Frame` -> `scx_make::SectionFrame` (duplicate)
- `bridge::{frames, frames_across, frames_on, Support, Walk, shape}` -> `scx_make::{section_frames, section_frames_outward}` (duplicate)
- `bridge::{chain, chain_closes, closes, ChainLine}` -> the caller's `EdgeId` chain; `bridge::chain_points` (partial: picking edges by points is app level; the stations are `section_frames`')
- `bridge::pair_with` -> private `bridge::pair` (partial: the start is chosen among the stations, the pin refines it between them; a closed pairing at a seam picks the nearest station)
- `bridge::support_faces` -> `section_frames`'s one support face bounding every chain edge (partial: a chain along the halves of several faces, a tube's rim, is Open)
- `bridge::blend_between` -> `bridge::blend_between`, `bridge::stitch_blend` (whole, with the points above)
- `bridge::{the_face, sample_grid, boundary_gap}` -> `Bridged::{surface, through}` (replaced by scx design)
- `boundary::{boundary_patch, check_input, boundary_length, Boundary}` -> `bridge::{boundary_patch, Boundary}` (whole)
- `loft_blend::loft_blend` -> `bridge::loft_blend` over `section_blend` (replaced by scx design); `loft_blend::{section_frames, Blend, Shape, elevate, span_degree, third_derivative, frame, point, put}` -> `section_blend`'s skin (duplicate / replaced)
- `boundary_network::boundary_surface` -> `bridge::boundary_surface` (partial: Coons and Gordon at G0; a loft through curves of one direction, edge chains of several edges, point sides and G1/G2 against an edge's face are `Unsupported`, below)
- `boundary_network::boundary_join` -> `bridge::boundary_join` (whole; the pin sews within 0.01 mm, here at the stitch's coincidence)
- `boundary_network::{CurveSource, BoundaryCurve}` -> `bridge::{CurveSource, BoundaryCurve}` (partial: sketch segments are the caller's `PatchSide`)
- `boundary_network::{SketchChain, Polyline, resample, EdgeChain, EdgeSide, EdgeFaces, as_spline, input_curves, input_gap, proved_or_refused, unproved, face_of, cuts_on, index}` -> not ported: the network solve (`crate::network`), the cross-face conditions and the SMLib gap bound have no scx counterpart in scx-make's patches except as named below

### Tests

`tests/bridge.rs`, 12 tests against closed forms: a G1 bridge between parallel lines is their plane (z = 0, x = 10 v, area 100,
the mid-line at y = 5); a G2 bridge holds the tangent and the curvature `1/r` of a circle at both ends (the section curve's
second-order reading, extrapolated, within 2e-3; the ends exact); every refusal of the patch's `check_input` typed, and
three boundaries refused as Gregory corners; a loft blend passes through three sections at y = 0, 3, 10; a ruled blend
between two block edges is the strip (area `10 sqrt(125)`, the middle (15, 5, 7.5)); a G1 blend between them meets halfway
at the symmetric point and runs flat at each top; two closed rims, run either way, pair corner to corner (every station's
partner is 20 along x and 5 down, so no twist); the blend's refusals (station count, a NaN seam, closed to open); four
straight curves make a Coons rectangle of area 60 and a 3 by 3 grid a Gordon plane of area 100; every unsupported entry
refused by name; a join sews two flat sheets sharing an edge (area 120) and refuses sheets apart.

### Cost

New code only; no existing path changes. A blend between chains reads each chain's points once for closure and middle
(`samples` per edge), the frames once per chain, and a closed pairing costs `stations^2` distances (the starts times the
stations, both ways when the loops stand square); the surface is one `section_blend`.

### Open

- A loft through curves of one direction (the pin's `network_surface` with no v curves): a skin of the curves, which needs the
  curves' exact NURBS forms (`scx_make`'s patch has `exact_form` private).
- Chains of several edges as a side of a boundary surface (concatenating the edges into one curve) and point sides (the
  three-sided apex).
- G1 and G2 of a boundary surface against the face beside an edge (the pin's `CrossFace`, `EdgeFaces`): scx-make's
  `Neighbour` joins give G1 across a patch's outer sides and would be the home.
- `section_frames` with one support face per chain edge (the pin's `support_faces`), for a chain along several faces.
- A sheet on a closed blend (a tube whose seam is a closed NURBS face): MK15b's seam.
- The pin's three- and four-boundary patch needs a Gregory-type corner (pin issue 763); neither side builds it.
## PT39 as built (12-02)

**What landed.** `scx_local::delete_faces_within(body, faces, reach, cx)` takes a reach for
each support face (`BTreeMap<FaceId, Length>`). A support with no reach grows without bound,
which is what `delete_faces` does: truth over the pin's default of twice the loop's box.
On a ring closure (two coaxial cylinders or cones), a reach that cannot close the gap is
refused with `DeleteRefusal::InsufficientReach { faces, supports: [SupportReach; 2] }`.
Each `SupportReach` reports the reach given (`available`) and a reach that is enough
(`sufficient`), both measured along the meridian from the rim.
- **One surface:** the pin's split. Each support keeps its reach and adds half the axial
  shortfall. The upper one is rounded up with `sub_ulp`/`mul_ulp`, so the sum covers the gap.
- **Two surfaces:** the meridians' meet is bounded in interval arithmetic. Each side reports
  the far end of the bound.

A reach on a support whose closure does not measure its extension (any non-ring closure) is
`DeleteUnsupported::Reach`. A negative, NaN or infinite reach is `DeleteRefusal::BadReach`.

**Pin mapping.**
- `blend/feature_executive/annular.rs::Closure::of` (the reach check of the annular ring) -> `scx_local::reach::ring` (whole for rings; other closures `DeleteUnsupported::Reach`)
- `error/defeature.rs::DefeatureFailure::InsufficientAnnularReach` -> `scx_local::DeleteRefusal::InsufficientReach` + `SupportReach` (whole; keyed by face, not loop order)
- `Feature::set_base_ext_dists` -> `scx_local::delete_faces_within`'s `reach` argument (replaced: an argument, not a setter)
- `offset/offset_executive/reach.rs::{extension_reach, extended_by_margin, shortest_across}` (the row's pin file; 5,988 lines) -> `scx_offset::meets::grown` (replaced by scx's own extension policy, not ported). This is the offset's margin for extending surfaces, not the defeature reach. It is **Open** as its own row (see Open).

Not Sampled: the ring formulas are closed form and the far ends are interval bounds.

**Truth tests.**
- `crates/scx-local/tests/delete_reach.rs`:
  - square groove: `(0.25, 0.25) -> (2, 2)` and `(0.25, 1.25) -> (1.5, 2.5)`; the retry builds `500π`;
  - taper: each side is within 1e-12 of the closed-form split, and the axial sum is at least the gap; the retry builds `π·20/3·(25+35+49)`;
  - cylinder and cone: at least `(2, 2·hypot(0.25, 1))` and within 1e-12 of it; the retry builds the closed-form frustum volume;
  - parallel supports: `NoMeet`;
  - bad reaches;
  - a reach on a chamfer collapse is `Unsupported`.
- Difftest `t_defeature_replay`: the 3 rows `supports_that_cannot_reach_each_other_leave_the_groove_unchanged#reach_*` go from not-replayed to `match-truth`. Each holds the sufficient reach to its closed form, then retries with it.

**Counts.** `delete_faces` and the default path add no solver work (`report.work` unchanged; the existing work asserts in tests/delete.rs pass). Per ring closure there are two map lookups on an empty map. With a reach: `one_surface` plus a few exact signs and interval ops per ring.

**For.** The pin's sufficient report is ported with the bound made exact (an interval far end, not a sampled value), keyed by face so a caller can retry directly.
**Against.** `DeleteRefusal` loses `Eq` (it now carries `Length`).

**Open.**
- Reach on non-ring closures (planes, bands, patches).
- The offset extension margin (`offset_executive/reach.rs`), as its own row.

## PT33 as built (12-02)

`move_faces` with reblend (= BL27) was already ported as `OF6`: `scx_offset::blends::with_blends` (research 80 §6g). Nothing new was built. scx-local cannot call scx-blend (layer order), so it stays in scx-offset rather than scx-local as the row said. `scx_local::move_faces` keeps ruling F (no reblend; `MoveRefusal::TouchesBlend` points callers to the offset).

**Pin mapping** (`offset/offset_faces.rs::OffsetFacesExecutive`):
- `offset_faces` -> `scx_offset::offset_faces` (whole)
- `collect` -> `scx_offset::blends` scan (stored `Definition::Blend` or `scx_local::blend::identify`) (partial: chains and torus rings refused `BlendWhy::Chain`/`Supports`)
- `keep_and_mark`, `restore`, `FollowedBlendMark::*` -> replaced (the recorded `Size`/`Section` are values, not attribute marks)
- `take_off` -> `scx_local::delete_faces` inside `with_blends` (replaced)
- `move_faces` -> `scx_offset::join::extend_resolved` (replaced)
- `reblend` -> `scx_blend::blend` at the recorded size and section (whole for a single blend); both supports moved is the exact offset of the circle (better)
- `join_across_closed_walls` -> not mapped (Open)

**Truth test.** The moved filleted box: `tests/offset_blends.rs::a_circular_round_with_one_support_moved_is_reblended_at_its_radius` and `..._both_supports_moved_is_its_exact_offset` (closed-form `r²(1 - π/4)` volumes).

**Open.**
- Mitred groups and chains (the pin's tests `issue_1060`, `issue_2020`, four rounds on a box top).
- Torus rings (`the_boss_foot_round_follows_the_boss_wall`).
- `join_across_closed_walls`.

Each is a follow-up row on scx-offset.

## PT80 as built (12-02)

**What landed.** A NURBS face's offset net (`scx_offset::meets::meet_surface`) is now fitted over the face's box grown by the face's own extension margin, the pin's `extension_reach` plus the offset, in a new module `scx_offset::margin`. Before, it was grown by four distances (at most one box width) and, when the replacement refused a gap or an undecided vertex, fitted again at sixteen distances. That retry is gone: one path.
- **Reach.** Each edge use is sampled at 9 stations (8 intervals). At each, the face's and the neighbour's outward normals and the face's outward binormal give the signed reach `beta (m . w)`, `beta = (e - c d) / (1 - c^2)`. The corners take the crossing of the two edges' reach lines. Faces within 2 degrees of folded or tangent, and edges running on within 2 degrees, add nothing (the pin's executive default angle).
- **Distances.** Each asked face moves by its own distance; a face not asked stays (the pin's `unmoved`, generalised to per-face distances). A face with no neighbour (all seams or lamina edges) gets no margin, as in the pin.
- **Extension.** The margin is turned into uv at the least chord speed across the box. Where the continued surface reaches less than the margin at a station of a side, it is continued again by `margin^2 / shortest`; a refusal then keeps the first. There is no width cap, as in the pin.

**Not Sampled-tagged, no new Owed.** The reach only sizes the net. The net is certified over whatever it covers, and an edge that runs past it is refused by the replacement as a gap. A short margin costs a refusal, never a wrong body, so no `Basis` is recorded and record tag 19 was not taken.

**Pin mapping.**
- `offset_executive/reach.rs::signed_reach` -> `scx_offset::margin::signed_reach` (whole)
- `reach.rs::edge_reach` -> inline in `scx_offset::margin::extension_margin` (whole; per-face distances instead of one offset with an `unmoved` list; a sample with no normal or binormal is skipped where the pin errors)
- `reach.rs::corner_reach` -> `scx_offset::margin::corner_reach` (whole)
- `reach.rs::extension_reach` -> `scx_offset::margin::extension_margin` (whole; returns the margin, reach + |d|, folding in `p1.rs::record_extension_reach`'s offset case)
- `reach.rs::extended_by_margin` -> `scx_offset::margin::extended_by_margin` (partial: extends to the face's grown box through `scx_surface::extend`, not every side of the whole surface)
- `reach.rs::shortest_across` -> `scx_offset::margin::shortest_across` (partial: read at 9 stations per moved side, not bounded from the control rows)
- `p1.rs::body_extension_reach` (the fallback margin) -> not ported (scx has no fallback caller)
- `reach.rs::local_extension_reach`, `reach/net.rs`, `reach/quadric.rs` (the certified reach of local operations, about 4,000 lines) -> **Open**
- `scx_offset::meets::{Growth, GROW, WIDE, grown}` and `join.rs::short_net` -> removed (replaced)

**Truth tests.** `margin.rs` unit tests: a right angle reaches d; an edge of interior angle a reaches `d cot(a/2)` for 20, 45, 60, 90 and 135 degrees; an unmoved square neighbour reaches 0; folded and tangent faces reach 0; a square corner reaches `d sqrt 2`; edges running on keep the larger reach. The five `offset_nurbs` tests keep their closed-form volumes and areas. `a_sharp_corner_runs_past_the_first_net_and_is_fitted_again_wider` is renamed `a_sharp_corner_is_met_within_the_walls_margin`, with the same assertions: the 20 degree corner is now held by one net.

**Counts** (instructions:u per test, release, before -> after):

| test | before | after | change |
|---|---|---|---|
| a_nurbs_block_offset_by_d_is_the_block_grown_by_2d | 13.43 G | 13.74 G | +2.3% |
| a_nurbs_top_moves_out_and_its_sides_are_met_past_their_domain | 4.113 G | 4.119 G | +0.1% |
| a_segment_prism_with_a_nurbs_wall_offset_by_d | 29.50 G | 24.77 G | -16% |
| sharp corner (renamed) | 26.11 G | 16.02 G | -39% |
| an_all_nurbs_block_offset_by_d_is_the_block_grown_by_2d | 10.70 G | 10.58 G | -1.1% |

The block case is 2.3% slower. Its margin `d (1 + sqrt 2)` is smaller than the old `4 d`, but the extension and replacement work does not shrink with it, and the sampling plus the second extension add a little. No `t_offset_replay` case has a NURBS face, so none reaches the changed path.

**Open.**
- `local_extension_reach` and its certified machinery (moved faces in local operations).
- `shortest_across` as a bound from the control rows, not stations.
- The block case's +2.3%.

## PT80c as built (12-02)

**What landed.** A kept NURBS face round a replacement (`scx_local::replace`, so every face move, draft, local offset and delete that closes over moved faces) is now continued by the pin's `local_extension_reach` margin, `(reach + shift).max(tolerance)`, in a new module `scx_local::replace::reach`. Before, it was continued by its own domain width on every side.
- **Shift.** The largest distance from a station of the face's boundary to a moved neighbour's new surface: 9 stations (8 intervals) on each edge with a moved neighbour, and each vertex against every moved face there.
- **Reach.** The largest distance from a station to where the face's surface meets the new surfaces: at an edge station, the face, the neighbour's new surface and the edge's normal section; at a vertex, the face with every two others there, at least one moved. Each meeting is found by Newton's method on the surfaces' tangent planes from their feet; each surface's foot starts from one certified inversion per edge or vertex, carried from station to station, and then steps by Gauss-Newton on the surface's first jet, the parameter held inside a bounded domain, falling back to an inversion where the steps do not settle. Faces within the tangent angle of dependent, and a meeting not found in 16 steps, add nothing, as the pin's tangent and apart pairs add nothing. A face with no neighbour gets no margin, as in the pin.
- **Extension.** `scx_surface::extend_by_margin` (moved from `scx_offset::margin`, so PT80's offset margin and this one share one continuation and `MARGIN_STATIONS`).

**Sizing, not Sampled results; no record tag.** The pin bounds each meeting over whole edge pieces in interval arithmetic (`edge_interval_maximum`, the plane, quadric, torus and net pieces, `net::line_meets`, `quadric::meet`, the near-parallel horizons, `extension_within`), because its executive trusts the extension. Here the margin only sizes the continuation. Every section the replacement cuts on it is certified over the domain it has, and an edge or vertex that runs past it is the gap refusal. A short margin costs a refusal, never a wrong body, so as PT80 (04, 12-02) no `Basis` is recorded and record tag 34 was not taken.

**Pin mapping** (ledger rows, rule `PT80c`):
- `reach.rs::local_extension_reach` -> `scx_local::replace::reach::Work::local_reach` (partial: sampled, not bounded; the own-moved branch is not needed, because scx continues kept faces only and takes a new surface over the domain its caller gives)
- `reach.rs::corner`, `faces_around` -> the vertex loop of `local_reach`; `corner_of` -> `three_planes`; `meeting_near` and the point, line and corner distances -> `Work::meeting` and the foot distance
- `p1.rs::record_extension_reach` -> `LocalReach::margin` (+ PT80's `extension_margin` for the offset case); `body_extension_reach` -> not needed (no fallback caller)
- `extended_by_margin`, `shortest_across` -> `scx_surface::extend::{extend_by_margin, shortest_across}` (partial, as PT80)
- the certified machinery of `reach.rs`, `reach/net.rs` and `reach/quadric.rs` (106 fns: `Dv`, `Di`, the pieces, `edge_interval_maximum`, `interval_maximum`, the near-parallel cones, `Radical`, `quadric::meet`, `net::Net`'s rows and jets, `line_meets`, ...) -> replaced by the sampled meeting
- PT80's own rows (`signed_reach`, `edge_reach`, `corner_reach`, `extension_reach`) and PT16's `past_extent` (-> `scx_offset::closes::past_side`) mapped as built

**Truth tests.** `a_kept_nurbs_side_is_continued_by_its_reach_and_the_move`: a block's NURBS side beside a top raised by h = 3 is continued exactly 2h past its box (reach h, shift h), from -6 to 16 (before: -10 to 20). Unit tests: three square planes meet at their corner; planes within the tangent angle do not meet. `a_nurbs_side_is_extended_to_meet_a_raised_top` keeps its volume, and the lowered top still keeps the side's surface.

**Counts** (instructions:u, release test binaries, before `ca636c0e`, after this branch; 53 tests of `scx-local` `replace` and `move_faces` and `scx-offset` `offset_nurbs`): total +0.01%; every test within 0.1% except:

| test | before | after | change |
|---|---|---|---|
| a_nurbs_top_moves_out_and_its_sides_are_met_past_their_domain | 4.120 G | 4.239 G | +2.9% |
| a_nurbs_side_is_extended_to_meet_a_raised_top | 1.458 G | 1.459 G | +0.1% |
| a_kept_nurbs_side_is_continued_by_its_reach_and_the_move (new) | - | 0.575 G | - |

The first cut was +21% on the top case: every Newton step re-inverted each surface with the certified inversion. The foot now starts from one inversion per edge or vertex, carried across stations, and steps locally on the first jet; the +2.9% left is the reach's sampling itself (the margin's size does not move the count: 2.5 times the margin measured the same).

**Open.**
- The pin's `PastSide` and `ReachUncertified` refusals for local operations (scx refuses such a move as a gap, not by name).
- Past the patch the foot stays on its edge and the tangent plane there continues it (first order); the `no_wide` retry (sections cut over the surfaces' own domains when a continued trace is uncertified) stays.
- A certified bound of the margin, if a caller ever trusts the extension.
- The top case's +2.9% (the reach's sampling).

## PT80d as built (12-02)

**What landed.** PT80c's port again (reverted on main at `4fad1226` for three lost fillets cases), with one change: a kept NURBS face whose margin `reach + shift` is within the body's tolerance is not continued at all, and its sections are cut over its own domain (`LocalReach::margin` is `None` there; `Work::widen` leaves the surface). The pin floors that margin at the tolerance instead.

**Why the floor lost three cases.** The blends put NURBS loft walls proved planes onto their planes through `replace_faces` (crease, BL16n; corner, `flat::flatten`). Nothing moves, so the kept loft wall beside them measures reach about 2e-14 and shift about 2e-15, and the floor makes its margin the tolerance (2e-5). That grows its box by about 9e-7 in parameter, and the continuation keeps the end piece with a joint at the old side, so the surface gains a span a millionth of the domain wide. The sections' subdivision cannot prove pieces that thin apart from, or crossing, the new plane: both flattens refused with `Section { Unresolved at (80, 50, 30), size 8.3e-8 }`, at the corner of the wall's domain. `Unresolved` is not `Uncertified`, so the `no_wide` retry did not run. The pin's own comment on the floor says that with nothing moved beside the face it is the only margin, and a tolerance-sized extension builds nothing different there; here it is worse than none. The cases:

- `1080-fillet-sloped-basin-1-mm-rim-r4#3` and `1080-chamfer-sloped-basin-1-mm-rim-2-past-the-rim#3`: built truth, unsupported `blend_crease` under PT80c, built truth again.
- `5835-chamfer-sloped-basin-1-mm-rim-0-5-4-edges#3` (not in the revert's list): built truth, unsupported `BL9: blend_corner Turn` under PT80c, built truth again.

A floor sized to the sections' resolution was the other way out; it would add a tuning constant tied to the SSI, so it was not taken (ruling 12-02).

**Pin mapping.** As PT80c (its 113 ledger rows redone, rule `PT80c`); `record_extension_reach` -> `LocalReach::margin` now notes the tolerance case.

**Checks.** After merging main `f1782c14`: fillets corpus (319 calls) and blend replay (264 cases) pass against their count files, with no case moving either way, and the three above are built truth as recorded. Nextest on scx-local, scx-offset, scx-surface and scx-blend passes (1486 tests). Clippy `-D warnings` is clean, and `pin-ledger --check` names no missing scx or pin target.

**Instructions** (user-space `instructions`, one core, minimum of 3 runs, `offset_nurbs` test binary, main `f1782c14` against this branch):

| case | main | PT80d | change |
|---|---|---|---|
| `a_nurbs_top_moves_out_and_its_sides_are_met_past_their_domain` | 4.127G | 4.240G | +2.7% |

PT80c measured +2.9% here. The extra work is the reach's meetings and the continuation's sections, which PT80d leaves as they were: the faces it stops continuing are the blends' flattened walls, and this test has none. PT80c's two new tests have no counterpart on main.

**Open.** As PT80c.

## PT32 as built (12-02)

**Landed.** Hole fill at body level.

- `scx_repair::patch_loop` (new): the one hole whose open edges are picked, patched with a
  `Continuity` (G0, G1 or G2). It shares one private driver, `patch`, with `patch_holes`:
  `patch_holes` finds every loop and calls it with G0; `patch_loop` checks the picks
  (sorted and deduplicated; none, an edge that is not open, or edges that are not one
  loop are refused by name) and calls it with the one loop. There is one placing, joining
  and closing path, not a copy.
  - G0 places as before: a plane, then a Coons patch, then an n-sided patch.
  - G1 and G2 skip the plane and Coons shortcuts. Each side's neighbour is read from the
    face across its edge (`Neighbour::Plane` or `Neighbour::Cylinder`; any other face is
    `PatchCause::Neighbour`). G1 goes through `n_sided_tangent`, G2 through
    `n_sided_curvature`, whose `CurvatureJump`s are carried on the `Hole` (`jumps`).
    The fill is `Fill::Tangent`; its joins are recorded as `patch_holes` records them.
- `scx_features::fill::patch_edges` (new, `Feature::Fill`, code 11): the pin's pick
  validation (pick count, finite picks, crown range, edge-pick and point caps), each pick
  resolved to the nearest edge within the pin's reach (`size·0.05 + 1e-6`), each
  continuity pick checked to lie on the loop, then `patch_loop`. The body is proved at
  `exit_since`. Typed `FillCause` (`kind`, `name`, Display, `source`).

**Pin fn → scx fn map** (logic level):

| pin | scx | how |
|---|---|---|
| `patch_edges` (surfaces), `patch_edges_with`, `patch_edges_report` | `scx_features::fill::patch_edges` | whole for G0–G2 without crown or points; the rest refused by name (below) |
| `picked_loop` | `fill::patch_edges` (reach, picks) + `scx_repair::patch_loop` (open, one loop) + `loops` | whole; branch and closed-chain checks are `loops`' `NotALoop`/`NotOneLoop` |
| `nearest_edge` | private `fill::nearest_edge` | replaced: each edge curve's closest point over its interval (certified search on NURBS; an analytic foot outside the interval gives way to the nearer end) instead of 33 samples |
| `patch_loop` (planar branch) | `place` with G0 (plane) | whole, shared with `patch_holes` |
| `general_fill`, `fill_iso` G0, G1, G2 | `n_sided`, `n_sided_tangent`, `n_sided_curvature` through `place` | whole for plane and cylinder neighbours |
| `fill_iso` G3, G4; points to pass through; mixed orders | `FillCause::Order`, `ThroughPoints`, `MixedOrders` | refused, Open |
| `patch_edges_crowned`, the height field | `FillCause::Crowned` | refused, Open |
| `matched_patch` | none | Open |

**Decisions.**

1. *One driver shared by `patch_holes` and `patch_loop`.*
   - For: the coordinator's ask; one placing and closing path, so `patch_holes` and a G0
     `patch_loop` of the same hole give the same hole (tested).
   - Against: `place` takes a continuity it ignores on the old path (one comparison per hole).
2. *G1/G2 skip the plane and Coons shortcuts.*
   - For: a plane or Coons patch is not made tangent to anything; asking G1 and getting a
     plane would be a silent wrong answer.
   - Against: a planar hole between planes asked G1 gets an n-sided patch where the pin
     might keep the plane.
3. *The nearest edge by the curve's closest point, not 33 samples.*
   - For: exact for lines and arcs, certified on NURBS; samples only approximate the
     distance, so near a tie between two edges they can pick either.
   - Against: on a conic other than an arc, an analytic foot outside the interval falls
     back to the nearer end, which misses a second foot inside (rare; noted in the module).
4. *The chain does not start at the last pick; the reach uses the body's box diagonal.*
   - For: `loops` orders the chain itself, and the result does not depend on pick order
     (tested: reversed and repeated picks give the same hole). The box diagonal is the
     body's size as scx measures it.
   - Against: the pin measures its vertex extent; the two differ only for a pick near
     the reach's rim.
5. *Only open edges are accepted, and the exit proves a closed body.*
   - For: a fill closes a hole; `exit_since` proves the result.
   - Against: the pin will also patch a hole that leaves the body open (a sheet); that
     path needs an exit for sheets.

**Tests (truth).**

- scx-features, through `patch_loop` (scx-repair's tests may not use scx-blend, a
  layer above it):
  - a ball corner (a 30×20×10 block rounded at r=3 on every edge, less one corner's
    sphere face), picked by its three edges:
    - G0 gives an n-sided patch; its worst join angle is sampled at 0.615 rad
    - G1 gives a tangent fill, 3 faces, 6 joins; the worst join is more than ten times
      smaller than G0's (about 0.0178 rad, recorded Unproven); the 3 inner joins are
      Within the G1 angle; the volume is within 27 mm³ (the corner cube) of the
      rounded block's
    - reversed and repeated picks give the same hole
    - G2 gives 3 curvature jumps, each Within with a finite bound and its sample under the
      bound (about 2.89 bound, 2.61 sampled, 1/mm), and the same joins as G1
- scx-repair (1 new, 10 in all): refusals by name (no edges, an edge that is not open,
  two edges of four that are not a loop, two loops at a vertex, another document); G0
  equals `patch_holes`
- scx-features (6 tests): a box less its top, picked off its edges with one duplicate,
  is closed by a plane to volume 6000; the ball corner by spec and by per-edge picks give
  equal holes; every range refusal (picks, crown, edge picks, points, no edge at a pick,
  a pick off the loop); every unsupported order by name; the Make stage's refusals.

**Costs.** `patch_holes` now runs through the shared driver. `perf stat -e instructions:u`
per existing test of `scx-repair/tests/patch.rs`, one run each, debug build, main
(before) and this branch (after):

| test | before | after | added |
|---|---:|---:|---:|
| `a_box_less_its_top_is_patched_back_to_its_volume` | 10,464,028 | 10,528,062 | +64,034 (0.61%) |
| `a_cylinder_less_its_cap_is_patched_planar` | 50,003,993 | 50,063,449 | +59,456 (0.12%) |
| `a_curved_hole_is_patched_and_its_joins_recorded` | 203,458,991 | 203,535,334 | +76,343 (0.04%) |
| `holes_meeting_at_a_vertex_are_not_a_loop_by_mode` | 10,839,943 | 10,899,277 | +59,334 (0.55%) |
| `a_closed_body_is_returned_as_it_is` | 1,081,546 | 1,140,011 | +58,465 (5.41%) |
| `a_body_of_another_document_is_refused` | 4,131,651 | 4,190,328 | +58,677 (1.42%) |
| `a_short_budget_is_exhausted_and_a_stop_cancels` | 11,644,184 | 11,704,172 | +59,988 (0.52%) |
| `patching_is_deterministic` | 54,743,701 | 54,785,043 | +41,342 (0.08%) |
| `a_patch_step_is_the_entry_run_by_hand` | 13,764,908 | 13,824,560 | +59,652 (0.43%) |

The test that patches nothing (`a_closed_body_is_returned_as_it_is`) adds 58k too: that is
the test binary's own start and its filter over two more tests (the build measured held both), not the patching. Beyond
it the most added is 18k on the curved hole (0.01%); the shared driver adds no measurable
work on the existing path.

`scx-features` gains `scx-repair` as a dependency and `scx-blend` as a dev-dependency. One new `Feature` tag; `feature_tags_agree_both_ways` counts 12.

**Open.**

- The G1 outer joins on a three-sided hole are Unproven at about 1°: `n_sided_tangent`
  makes the patch tangent at each side's ends and middle, not along the whole side.
- A hole whose sides are split (a setback corner's) gives one side per edge, 12 for a
  six-sided setback; consecutive runs on one curve should merge into one side first.
- The pin's crown, points to pass through, G3/G4 and mixed orders; `matched_patch`.
- Neighbours other than planes and cylinders (`PatchCause::Neighbour`).
- A fill that leaves the body open (a sheet exit).
- `fair_faces` on trimmed faces (PT31 decision 2): not done in this box.



## PT38 as built (12-02)

PT38 (emboss) as `scx_features::emboss`, one new module (one `pub mod` line; new dep `scx-offset`). No new Owed kind, so no
record tag (the Boolean and the offset it composes are the core's). Sources: the pin (`crates/kernel/src/emboss.rs`,
`emboss/{chain,flat,strip}.rs`) only. This is a **clean sub-step**: the face-level entry the app calls
(`emboss_project_face`, its one call site) is built; the pin's exact cylinder wrap, which edits the record, is Open.

### What the pin does and what is kept

`emboss_project_face(body, face, at, plane, regions, depth)`: each profile is cut out of a slab between two offsets of the
face (it reaches a little past the face against the depth, `clamp(0.2 d, 0.1, 2)`), by a prism of the profile along the
sketch normal, or on a cylinder (outside or bore) by a prism laid on the wall at the profile's centroid, wrapped by the
tangent frame there; every profile must reach the face or the emboss is refused naming it; the pieces are joined to
(`depth > 0`) or cut from the body in one Boolean. Kept whole in that form: the parameter limits, the wall laying (the
sketch's x round the wall or along the axis, the wall's faces and angles read from its edges), the missed-profile list, the
one-Boolean application, and `emboss_anchor`.

### Decisions (proposed coordinator rulings)

1. **The slab is an offset difference, not a thickened sheet.** The pin offsets the face to a sheet and thickens it;
   scx has no face extraction. The body with the face (a cylinder's every wall face) offset out by `hi`, less the body with
   it offset by `lo` (`scx_offset::offset_faces`, `Join::Extend`), is the strip over the face. For: uses only existing
   operations, covers every surface `offset_faces` takes (the pin's sheet route covered the same kinds); the cylinder's
   ring is the same difference. Against: where the face's neighbours are not square to it the strip's sides follow the
   neighbours' extension (the thicken's `Join::Extend` does too); two offsets and a Boolean where the pin made one sheet.
2. **IN4's projection is not used.** The pin's emboss does not project a curve onto the body: the prism's intersection with the
   slab is the projection. `scx_bodyq::project_curve_onto_body` is the pin's `project_curve_onto_brep`, a different function.
3. **A piece in several parts is refused, not chosen.** The pin keeps the part nearest the pick (`nearest_projected_patch`,
   `patch_separates_ends`, a lump count) where a face crosses a prism more than once; that needs the closest point over faces
   and splitting a body into its connected parts. [`EmbossCause::PatchChoice`] names the profile. Open.
4. **Union order.** `join_pieces` and the one-by-one fallback become a union of the pieces into one tool; a refusal of that
   union is the emboss's (the fallback's changes would not be the body's).

### Pin function map

- `emboss::emboss_project_face` -> `emboss::emboss` (partial: the multi-part patch choice is left)
- `emboss::{emboss_anchor, cylinder_emboss_anchor}` -> `emboss::emboss_anchor` (whole)
- `emboss::{wall_angles, face_axial_bounds}` -> private `wall_angles`, `axial_bounds` (partial: axial bounds read at five points of each edge, exact for lines and circles)
- `emboss::{span, apply_pieces}` -> inside `emboss` (whole)
- `emboss::{nearest_projected_patch, patch_separates_ends}` -> not ported (Open, `EmbossCause::PatchChoice`)
- `emboss::{emboss_cylinder, emboss_cylinder_at, infer_cylinder_emboss, has_cylinder_emboss_wall, emboss_impl}` -> not ported: `emboss::emboss_cylinder_exact` refuses with `EmbossCause::ExactWrap`
- `emboss::{complete_wall, rectangular_wall, wall_sector, meets, refusal, swept, reversed, Wrap, OnForm, param_rate, crossings, bernstein_roots, derivative_bounds, across_bounds, polynomial_bounds, fit_spans, on_wall, seg_box, segs_meet, clear_within, split_single, newell, profile_interval_overlaps, validate_profiles}` -> not ported (the exact wrap, Open)
- `emboss::wall_frame` (wrapping `cylinder_wall::wall_frame`) -> not needed by the slab route; `scx_bodyq::wall_frame` exists for the wrap
- `emboss/chain.rs` (the developable strip across a tangent plane), `emboss/flat.rs`, `emboss/strip.rs` -> not ported (the exact wrap, Open)
- `Region2::centroid`, `Outline::polyline` -> private `centroid`, `outline` (the outline sampled 64 times a segment)

### Tests

`tests/emboss.rs`, 7 tests against closed forms: a raised rectangle adds `6 * 4 * 2` to a block (sketch on the face or well
above it); a sunk one removes `6 * 4 * 3`; two profiles apply together (adds `24 + 25`) and a second off the face is named
(`NotFitting { profiles: [2] }`); a 2 by 3 rectangle on a radius-10 cylinder wall adds, raised 1, the straight prism's strip
between radii 10 and 11 (`3 * (F(11) - F(10))`, `F(r) = w sqrt(r^2 - w^2) + r^2 asin(w / r)`, `w = 1`) and removes the
strip between 9 and 10 sunk; profiles that miss the face, or run past the wall's end, are named; the depth limits, empty
profiles, a pick that is not finite and a depth past the radius are refused by cause; a pick is put on its plane or
cylinder and a pick far off or on the axis refused.

Note the wall prism is straight (width `w` along the tangent), as the pin's `emboss_project_face` builds it, not wrapped:
the exact arc-length wrap is the Open part.

### Cost

New code only; no existing path changes. An emboss is two face offsets, one Boolean for the slab, one intersection per
profile, a union per extra piece and one application.

### Open

- The exact cylinder wrap (`emboss_cylinder` and `emboss/*`): profiles wrapped by arc length with fitted B-spline edges
  and ruled walls, the developable strip across a tangent plane. A port of about 3,000 pin lines that edits the record
  (assembly of new faces and fitted pcurves), which is a construction of its own, not glue over the core.
- The multi-part patch choice for a face crossing the prism more than once.
- The pin's emboss on a face the offset does not take (a NURBS face).
## PT38b as built (12-02)

PT38b (the pin's exact cylinder wrap for emboss) as `scx_features::emboss::wrap`, one new file (new dep `scx-deform`,
layer 25 under scx-features' 39, the edge research 86 planned for FE5c). It lifts PT38's `EmbossCause::ExactWrap`
refusal and removes `emboss_cylinder_exact`. No Owed and no record tag 29 entry: the bend's helix edges, exact pcurves
and helicoid and arc walls are FE5b's certified forms, and the rest is the Boolean. This is FE5c of research 86 (the
scx-features composition), done.

### What the pin does and what is kept

`emboss_impl` picks the cylindrical face the sketch plane touches (`wall_frame`, the face's angles straddling the line of
contact), narrowed by the profiles' reach and the pick; reads the wall's bounds from a complete cylinder or sleeve
(`complete_wall`: endcaps, the radius across the material) or a rectangular partial face; checks the depth against the
axis and the sleeve's other wall, the pick against the face, every segment clear of the seam and ends; on a partial wall
refuses raised material that runs into the body or sunk material that breaks out (`meets`); then edits the record: the
wall loses each footprint, each profile adds fitted B-spline edges, ruled walls and a cap on the radius `r +- depth`.
Kept whole: the wall search and its pick, both bound readings, the depth, pick and clearance checks, the meets check,
the qualifying search (`infer_cylinder_emboss`, returning the face and a point on it that names it again as the pick)
and `has_cylinder_emboss_wall`. The record edit is replaced: each profile is extruded in the plane `u = r` of a
`Bend` frame centred on the profiles' middle angle and bent at the neutral radius `r` (`scx_deform::deform`,
`VolumeMap::Bend`), so arc length is kept exactly; the bent prisms are united and joined to or cut from the body in one
Boolean.

### Decisions (proposed coordinator rulings)

1. **Bend and Boolean, not a record edit.** For: every face is the core's certified form (FE5b), the record stays the
   Boolean's, one path for the outside wall and the bore, about 770 lines against the pin's 3,800; the Boolean already
   handles the coincident footprint (a probe: the coincident span and one 0.5 mm into the material add the same
   `A (rr^2 - r^2) / 2r` to 1e-13). Against: one Boolean per extra profile and one for the body where the pin edits once;
   a body the Boolean refuses is refused where the pin's edit might go through, today every slanted or free-form edge
   (its helicoid wall is a NURBS face, Bugs).
2. **One meets check on the united tool.** The pin runs `wall_sector` then a Boolean per profile's swept solid. For: the
   same answer (the union meets the body iff some profile does), one Boolean. Against: the refusal does not name the
   profile.
3. **Profiles that overlap are joined, not refused.** The pin's `validate_profiles` refuses profiles that cross or
   overlap; here each profile's own checks are `Region::new`'s and overlapping profiles are united by the Boolean.
   For: the result is the union the user drew, no extra pass. Against: a different answer from the pin on overlapping
   input (the pin refuses).
4. **The tangent-plane strip is refused by name.** `emboss/{chain, flat, strip}` lay a profile running past a partial
   outside wall's side onto the plane tangent there (a developable strip). Not ported: such a profile is
   `EmbossCause::CrossesEdge { profile }` (Unsupported). For: a piecewise map (bend then flat) is its own construction.
   Against: a profile the pin builds is refused. Open.
5. **PatchChoice stays as PT38 left it.** The slab route's multi-part piece choice needs closest points over faces and
   lump splitting; not straightforward, so not lifted.

### Pin function map

- `emboss::emboss_cylinder` -> `emboss::wrap::emboss_cylinder` with `at: None` (whole)
- `emboss::emboss_cylinder_at` -> `emboss::wrap::emboss_cylinder` with `at: Some` (whole)
- `emboss::infer_cylinder_emboss` -> `emboss::wrap::infer_cylinder_emboss` (whole)
- `emboss::has_cylinder_emboss_wall` -> `emboss::wrap::has_cylinder_emboss_wall` (whole)
- `emboss::emboss_impl` -> `emboss::wrap::{emboss_cylinder, chosen_wall, place}` (partial: the record edit replaced by the bend and the Boolean)
- `emboss::{complete_wall, rectangular_wall}` -> private `wrap::{complete_wall, rectangular_wall}` (whole)
- `emboss::{wall_sector, meets, swept}` -> private `wrap::meets` (replaced by one Boolean on the united tool, decision 2)
- `emboss::{on_wall, seg_box, clear_within, profile_interval_overlaps}` -> private `wrap::{Laid, reach, overlaps, profiles_extent}` (whole: exact extents for lines, arcs, circles; hull for cubics and ellipses)
- `emboss::{Wrap, OnForm, reversed, refusal}` -> replaced by `scx_deform::deform` with `VolumeMap::Bend`
- `emboss::{param_rate, crossings, bernstein_roots, derivative_bounds, across_bounds, polynomial_bounds, fit_spans, newell, split_single, segs_meet}` -> replaced by FE5b's certified fits in `scx_deform`
- `emboss::validate_profiles` -> replaced by `Region::new` and the Boolean's union (decision 3)
- `emboss::wall_frame` -> `scx_bodyq::wall_frame` (duplicate of it)
- `emboss/chain.rs`, `emboss/flat.rs`, `emboss/strip.rs` -> not ported (`EmbossCause::CrossesEdge`, decision 4, Open)

### Tests

`tests/emboss_wrap.rs`, 8 tests against closed forms (truth: a profile of area `A` raised or sunk from `r` to `rr` adds or
removes `A |rr^2 - r^2| / 2r`): a 4 by 3 rectangle raised 1 and sunk 1.5 on a radius-10 rod, and every wrap edge between
two points of radius 10 or `rr` lies on that cylinder at nine points; a disc (area `4 pi`, arc walls) raised and sunk;
a slanted parallelogram refused by the Boolean's `Unsupported(Nurbs)` raised and sunk (below); two profiles together (`25 + 14`); in a bore of a sleeve raised towards
the axis and sunk; a partial wall (a rod flatted at `y = 5`) takes a wrap, refuses sinking through the flat
(`Meets { raised: false }`) and a profile past its side (`CrossesEdge`); refusals by cause (depth past the radius, depth
not finite, no profile, a plane clear of the wall `NoWall`, past the top and round the seam `CrossesEdge`, a pick off
the wall); the qualifying search returns the wall face and a point on it that, saved as the pick, builds the same wall,
`Facing` for a plane touching from inside, `None` for a plane clear of every wall. `tests/emboss.rs` loses only the
`emboss_cylinder_exact` assertion (the refusal it proved is lifted on purpose).

### Cost

New code only; the slab route (`emboss`) is unchanged. A wrap of `n` profiles is `n` extrudes and bends, `n - 1` unions,
on a partial wall one meets Boolean, and one application. Probe timings (release): tool 0.4-2.2 ms, Boolean 1.5-3.7 ms;
the emboss tests run in 0.1-1.3 s each in total.

### Check tails

- `cargo fmt`, `cargo clippy -p scx-features --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-features --release`: `143 tests run: 143 passed, 0 skipped`.
- `cargo run -p xtask -- lint`: exit 0. No Owed added, so no sampled-ledger run.

### Bugs

None found in the core. The coincident footprint (tool face on the wall cylinder) goes through the Boolean exactly.
Gap found: a profile edge slanted across the wall bends to a helicoid wall, a NURBS face (FE5b), and `scx_boolean`
refuses NURBS faces (`BooleanUnsupported::Nurbs`), so slanted lines, cubics and ellipses are refused by that cause
today. Lines along the wall's arc length or axis, arcs and circles build. Lifting it is the Boolean's NURBS-face work,
not this module's; the emboss needs no change when it lands.

### Open

- Slanted and free-form profile edges: their helicoid walls wait on the Boolean taking NURBS faces (the Boolean's
  `Unsupported(Nurbs)`, named through `EmbossCause::Boolean`).
- The tangent-plane strip (`emboss/{chain, flat, strip}`): a profile past a partial outside wall's side.
- The multi-part patch choice of the slab route (PT38's `PatchChoice`).
- A refusal of the meets check that names the profile.

## PT41 as built (12-02)

Builder PT41, branch `pt41`, after the first half (88 PT27 as built). The Open items of that section, in the
coordinator's order. Built: 1, 2, 3, 4, 6 (with the proof owed), 7 (answered). Not built: 5.

**1. Spline `PathPiece` and `SpaceBezier`** (`scx_features::{SpaceBezier, PathSeg, catmull_rom}`, `PathPiece::{Spline, Segs}`).
The pin's drawn 3D spline is the centripetal Catmull-Rom spline (`solidcraft_geom::catmull_rom`), one cubic Bezier per
span (C1, mirrored open ends, wrapped closed ends), held with edge curves as `PathSeg` lines, arcs and rational
`SpaceBezier` spans with length (16 pieces of 8-point Gauss-Legendre) and point-at-length (60 bisections). All of it
is ported whole: `PointPath::{segs, points}`, `along_segs`, `curve_segs` (an ellipse as rational quadratic spans of at
most a quarter turn, weight cos of half the span; a NURBS edge as its Bezier spans between knots, cut by `NurbsCurve::split`),
`edge_segs`. These are queries (a length, a point at a length), recorded on no entity, so no Owed. What scx still has no
port of is a *sweep* along a free-form path (`scx_surface::frames` is closed forms of lines, arcs and helices; the
pin's `sweep_point_path_with` goes to SMLib): `PointPath::path` of a spline is `PathCause::Spline`, named.
- pin `point_path.rs::SpaceBezier` and its methods -> `space_path::SpaceBezier` (whole); `PathSeg::{Line, Arc, Bezier}` and its methods -> `PathSeg` (whole); `PathSeg::Curve`, `of_sketch`, `space_bezier` -> `PathSeg::of_segment` (partial: line, arc, circle, cubic; a conic or a degree 4 to 9 Bezier segment is a kind `scx_planar::Segment` has not).
- pin `catmull_rom::{is_closed, spans, samples, beziers}` -> `catmull_rom` (whole).
- pin `PathPiece::{points, reversed, spans}`, `PointPath::{points, segs}`, `along_path` -> the same names (whole; the frames path's `along_path` stays beside `along_segs`).
- pin `curve_path`, `edge_path`, `spline_spans` -> `curve_segs`, `edge_segs` (whole for line, circle, ellipse, NURBS up to degree 9; a parabola or hyperbola is a scx-only curve kind and is `PathCause::Curve`); `curve_path`/`edge_path` of the first half stay as the sweep's lines and arcs (duplicate of `curve_segs` for those two; they feed `frames::Path`).
- Tests: a rational quarter circle (length pi r / 2, midpoint by length at 45 degrees, polyline on the circle), cubic of collinear steps, Catmull-Rom through its fit points with one tangent direction at each, mirrored end tangent, closed wrap, a spline piece's spans and reversal, the ellipse's perimeter 15.865439589290598 for semi-axes 3 and 2 (1e-10), a two-span quadratic B-spline's knot and span middles, a can's edge lengths.

**2. `project_onto_face`** (`scx_features::project`). The pin hands each sketch curve to SMLib's parallel projection on one record face.
Main already has the body-level port (`scx_bodyq::project_curve_onto_body`, row `IN4`: the closed-form image of `scx_surface::project_curve` cut to each face by sampling and
bisection, Sampled `Owed::ProjectTrim`, tag 14). A first draft here wrote the same cut with a new Owed `ProjectionTrim`; at the merge it was dropped for main's (one implementation per case).
What the entry adds is the pin's app side: the face is the one holding `face_at` (the foot on its surface inside its loops), the curves are sketch segments of a plane (line, arc, circle, cubic as NURBS), a direction of some length, 1 to 4096 curves,
and an empty answer is an error. A pair with no closed form is `ProjectError::NeedsFitter` through `BodyqError`, named (Open 1).
- pin `point_path::project_onto_face` -> `project_onto_face` (partial: the closed-form pairs); `smlib_sweeps::project_onto_face`, `sweep::project_curves`, `directed::project_along` -> `scx_bodyq::project_curve_onto_body` (duplicate).
- Tests: a line over a block's top cut at the face's edge (length 5, ends at x = 0 and 5, Sampled `ProjectTrim`), a circle projected along the normal is its circle (2 pi r) and cut by the face's edge to the closed form `3 (2 pi - 2 acos(1/3))`, a line parallel to a cylinder's axis lands on its two rulings at the radius cut to the face's height, empty, no-face, input and segment refusals.

**3. `loft_to_point_with_rails`** (`scx_make::loft::loft_rails_to_point`, entry `scx_features::loft_to_point_with_rails`). The pin shrinks the base onto the apex as a last section and
runs its rail stations to it (`railed_to_point`, then `Brep::loft_to_point_through`). scx's `loft_rails` already has the stations and their certificate; the
apex is the plain loft to a point's collapsed row, and the rails' guide at it is the point each guided at the section before (the pin's `to_point`), the rail's
end parameter. For one or two rails, polylines (a degree-1 NURBS over chord length). The section may have more than one piece here (the plain
`loft_to_point` refuses it, `ApexUndecided`), the pin builds it.
- pin `helix::loft_to_point_with_rails`, `loft_rails::railed_to_point`, `railed_ending(to_point)` -> `loft_rails_to_point` over `Railed` (whole for one and two rails; three or more rails to a point are refused as the pin's `1 or 2`).
- Tests: a circle on a rail along a generator is the cone (volume pi r^2 h / 3, 1e-3), a square on a rail through a side's middle is the pyramid (4000), rails by cause, no rail is the plain loft.

**4. `sweep_helix_mesh`** (`scx_features::sweep_helix_mesh`): the pin's faceted screw, welded exactly into a `scx_mesh::TriMesh` (closed outward by construction, a
negative volume turns every triangle). Any axis. Tests: Pappus 4 * 2 pi * 20 * 3 within 2e-3 at 360 stations, the reverse winding, a rigid axis, ranges.

**5. An axis out of the plane (`sweep_helix`): not built.** `scx_make::screw` takes a region in the meridian plane (radii and heights of its points, cylinder
detection by ruling, caps in the meridian plane at each end); a profile across the helix is a screw sweep of a 3-D generator whose walls and caps need their own
construction, which is a rewrite of `screw.rs`'s plan (about the size of its 1,000 lines). Refused `AxisOutOfPlane`, named. Open 2. (The mesh sweep takes any axis.)

**6. The rounded-square pyramid** (`loft_hull_to_point`): the `ApexUndecided` guard on a cone beside flat walls is removed; the body builds (volume area * h / 3, 9 faces,
checked from either side of the plane). The crossing check (`faces_cross`) cannot decide the pairs that meet at the apex or along a shared generator, so `scx_features::loft_to_point`
reports **`basis: Some(Sampled { owed: ApexCrossing })`, new Owed `ApexCrossing`, record tag 16**: the walls are exact planes and cones from the loop, the volume is the closed form, the
proof of their contact at the apex is owed. A pyramid and a cone are decided and owe nothing (tested). The half-disc's diameter wall beside its cone builds the same way.
- pin `Brep::loft_to_point` (a rounded square) -> `loft_hull_to_point` (guard removed) + `loft_to_point`'s basis.

**7. `sketch_record_curve`: app record-keeping, not kernel logic.** It turns a sketch `Seg2` on a plane into the record's `Curve` and interval (a line, a circle with the frame turned for a
clockwise arc, a cubic or Bezier as a spline of its degree, a conic as a rational quadratic) and checks the numbers finite: a format conversion into the pin's schema 4 record, which
scx does not have (its curves are `scx_curve::Curve`). Its scx counterparts are `scx_make`'s `rim`/`general_curve` (segment to edge curve), `project::curve_of` (segment to curve and extent) and `PathSeg::of_segment`. Mapped as a duplicate; no function added.
- pin `point_path::sketch_record_curve` -> duplicate of `scx_make::extrude::rim` and `scx_features::project::curve_of`.

**Decisions (proposed coordinator rulings).**
1. *Remove the hull guard, owe the proof.* For: the pin builds the rounded square; the body is exact and its mass the closed form; `Sampled` says what is not proved. Against: a body whose `faces_cross` is undecided leaves the constructor (the guard was a refusal that kept it out); the entry reports it, a caller running `contract` still gets the undecided. Adversarial check: the half-disc case (a flat wall cutting a cone at the apex) builds and measures right, so the guard only ever withheld a proof.
2. *Rails to a point share `Railed`.* For: one implementation of the stations and certificate. Against: the apex anchor is a special case in `Railed::new` (three lines, active only with an apex).

**Work counts.** Existing paths: `Railed::new` gains one `if let` that is false without an apex; `Plan::build` and `Plan.apex` are `pub(super)`; the hull loses a guard (no work). No instruction counts taken (none of the touched loops runs differently without an apex).

**Open.**
1. The fitter: `project_onto_face` pairs with no closed form (circle on cylinder, any curve on a sphere or NURBS face), and projection of NURBS and ellipse curves on curved faces.
2. A profile across the helix (axis out of the plane), `scx_make::screw` generalised.
3. Sweeping along a free-form path (`PathPiece::Spline`, a NURBS edge): `scx_surface::frames` for a spline path with a certified frame.
4. Certify `ApexCrossing` (contact of the walls at the apex and along generators); `ProjectTrim` is main's.
5. Three or more rails to a point (the pin takes two).

## PT26b as built (12-02)

**Scope landed.** Items 2 and 3 of the PT26b brief: Pierce is wired into the sketch_replay solve, and `find_profiles` takes ellipse arcs and cubics. Item 1 (spline residuals in the solver) and item 4 (the remaining constraint kinds) are Open, for the reasons below.

**Built.**
- `scx_planar::find_profiles` takes general curves, by the pin's "sample, cut, restore exact":
  - After the join, each ellipse arc or cubic goes into the arrangement as chords: 24 to a cubic, as the pin samples a span (`curves.rs` `SPAN_SAMPLES`), and an ellipse arc's share of 96 to a turn (the pin's `ellipse_polyline`), at least 2. Each flat piece records its `Origin`: an input line, arc or circle, or a chord of an input curve with its parameter range.
  - The pipeline (cut, bridges, trace, regions) is unchanged and runs on the flat pieces.
  - On each found loop, a traced line whose midpoint lies on a chord of the loop's pieces (within the resolution) is tagged with that curve and its parameters at its ends. Consecutive tags that carry on along one piece form a run.
  - Each junction of a run is moved to where the exact curves meet, by Newton:
    - against a line or an arc: one parameter, on the signed distance to the neighbour's carrier, and the neighbour's end moves to the crossing;
    - against another run: two parameters (the pin's `refine_crossing`);
    - at the curve's own end (parameter 0 or 1), nothing moves, since the join already made it exact.
  - If Newton does not settle, the junction falls back to the nearest point of the curve (the pin's `local_param` and `project_junction`).
  - Each run becomes the exact sub-curve: de Casteljau for a cubic, or the ellipse arc between the two points. A cubic whose tangent turns a half turn or more is halved, at most 4 times, until each part turns less, as a `Region` requires.
  - The loops are checked again by `Region::new`, and its refusal maps to `Pinched` or `Undecided`.
  - `outer_pieces` and `hole_pieces` map back to the input pieces.
  - The `GeneralCurve` refusal at the head of `find_profiles` is removed.
- sketch_replay adapters:
  - `C::Pierce(point, world polyline)`: before the solve, the point is placed at `scx_sketch::pierce::pierce_point(&Frame::WORLD, ..)` and held fixed, with no rows (the pin's `place_pierced_points`, its point lock, and `Pierce { .. } => {}` in the residual). A `PierceError` refuses the step by name, as the pin's model check "the pierced curve does not cross this sketch's plane" does.
  - Steps can move a world polyline (`reworld`).
  - Profile pieces `Piece::Cubic` and `Piece::ClosedControl` (the latter via `scx_planar::spline::control_beziers`, Closed, degree 3).
  - `ProfileWant::total` checks the sum of the areas.

**Decisions** (proposed rulings).
- *Runs recovered by geometry, not by tags carried through the arrangement.* For: the Boolean's `Kept`, `Ring` and `Built` stay as they are, with no per-edge face list. The chords of a loop are already known from its faces, so the match is O(loop segments x chords on the loop). Against: a traced line lying along a chord of a different curve within the resolution could be tagged as that curve. The midpoint test, plus both ends on chords of the same piece, makes this need two curves coinciding within the resolution, and the pipeline has already merged such pieces into one edge.
- *One-parameter Newton against a line or arc carrier,* where the pin uses the 2-D `refine_crossing` against the neighbour's own segment. For: a line's or arc's end can move along its own carrier, so the crossing found is on both curves exactly. Against: none found. The pin's `project_junction` (move a line end only) remains as the fallback.
- *Halving cubics that turn a half turn or more.* The pin's Seg2 cubic has no such limit, but a scx `Region` refuses such a cubic (`Degenerate`). For: a fitted span that leaves square to its chord at both ends (the bump in the tests) is common and now makes a region. Against: the loop has more segments than the pin's.
- *Not Sampled.* The chords only decide the topology. The result is exact curves checked by `Region::new`, and every area in the tests is a closed form. No Owed kind is added.
- *Behaviour change, on purpose.* `refusals_are_typed` in `scx-planar/tests/find_profiles.rs` asserted that a lone cubic is refused with `GeneralCurve`. That assertion is replaced by `an_open_cubic_bounds_nothing` (Ok, no profiles), since the refusal no longer exists. The test's NaN-join refusal is kept.

**Pin fn map.**
- `sketch/src/solver.rs::place_pierced_points` -> sketch_replay `run_case` Pierce placement over `scx_sketch::pierce::pierce_point` (whole)
- `sketch/src/solver.rs::{locked_points, point_locked}` (Pierce arm) -> sketch_replay `build` fixed points (whole)
- `sketch/src/solver.rs` residual `Pierce { .. } => {}` -> sketch_replay `residuals` (whole)
- `sketch/src/model.rs` add_constraint Pierce check -> `PierceError::NoCrossing`, refused by name (whole)
- `sketch/src/profiles.rs::find_profiles` (sampling of free-form curves) -> `scx_planar::profiles::find_profiles` + `chords` (partial: cubics and ellipse arcs; conics have no scx Segment kind)
- `sketch/src/profiles.rs::restore_exact` -> `scx_planar::profiles::{exact_region, exact_loop, on_chords}` (partial: runs found by geometry, as decided above)
- `sketch/src/profiles.rs::exact_part` -> `scx_planar::profiles::{part, cubic_part, halves}` (partial: no conic)
- `sketch/src/profiles.rs::refine_crossing` -> `scx_planar::profiles::crossing` (whole), and `on_carrier` for a line or arc neighbour (replaced by the 1-D carrier Newton)
- `sketch/src/profiles.rs::project_junction` -> the `nearest` fallback in `scx_planar::profiles::meet` (partial: an arc's end is left for `Region::new`'s closure check)
- `sketch/src/profiles.rs::local_param` -> `scx_planar::profiles::nearest` (whole, clamped to the curve)
- `sketch/src/profiles.rs::exact_between` -> `scx_planar::profiles::part` (replaced by: the run's parameters are known, so there is no closest-parameter search)
- `sketch/src/profiles.rs::chord_crossing_from_sampling` -> not ported (Open below)
- `sketch/src/curves.rs::{SPAN_SAMPLES, ellipse_polyline}` -> `CUBIC_CHORDS`, `ELLIPSE_TURN_CHORDS` (whole)

**Work counts.**
- Lines, arcs and circles only: the same arrangement as before. The added work is one `Origin` per piece and one scan of the origins per call.
- With general curves (refused before): each cubic adds 24 chord atoms to the cut, as the pin's sampling does. The restore costs O(loop segments x chords on the loop) for tagging, plus at most 50 Newton steps per junction.

**Tests.**
- `scx-planar/tests/find_profiles.rs`, 23 pass. New truths:
  - a cubic closed by its chord is 3/5 of its box, and the cubic is restored exact;
  - an open cubic bounds nothing;
  - a line across a cubic gives the closed-form cap and the rest, with the cap's corners exactly on the line;
  - two crossing cubics bound their lens (closed form);
  - an ellipse in two arcs cut by a line gives its segments (`ab(acos r - r sqrt(1-r^2))`).
- sketch_replay: 3 Pierce cases, and 8 profile cases whose areas are closed forms (Green's theorem over the Béziers) or a known sum (the disc, the hull).

**Rows moved** (`sketch_replay_count.txt`, re-blessed unfiltered).
- Totals were 418, differs 1, match-pin 64, match-truth 83, refused-by-name 11, skipped-D 67, unsupported 192. They are now 420, differs 1, match-pin 64, match-truth 93, refused-by-name 12, skipped-D 69, unsupported 181. No row got worse.
- To match-truth:
  - `tests.rs::a_pierce_constraint_holds_its_point_where_the_other_sketches_curve_crosses_this_plane`
  - `tests.rs::a_pierced_point_follows_the_curve_of_the_other_sketch`
  - `profiles.rs::a_line_crossing_a_spline_at_a_shallow_angle_keeps_the_exact_curve`
  - `profiles.rs::a_loop_between_crossings_in_a_splines_end_pieces_takes_only_the_part_between_them`, now two rows, `#whole` and `#cut`
  - `profiles.rs::a_spline_crossing_a_circle_keeps_its_exact_curve_to_the_crossings`
  - `profiles.rs::cubic_boundaries_with_the_same_ends_keep_their_distinct_regions`
  - `profiles.rs::duplicate_cubic_outlines_keep_the_profile_and_source_curves`, now two rows, `#reversed` and `#same_way`
  - `profiles.rs::moving_a_duplicate_cubic_outline_updates_cached_profiles`
- To refused-by-name: `tests.rs::a_pierce_constraint_whose_curve_never_crosses_the_plane_is_refused`.
- To skipped-D:
  - `tests.rs::a_pierce_constraint_remaps_its_point` (the pin's document renumbering);
  - `profiles.rs::exact_between_ends_a_conic_part_at_its_given_point` (a private helper on the pin's conic kind).
- Still unsupported, with new reasons:
  - `profiles.rs::a_region_ending_on_two_near_copies_of_a_spline_is_a_closed_loop`
  - `profiles.rs::a_spline_ending_on_a_spline_between_its_samples_closes_a_region`
  - `profiles.rs::an_ellipse_hugged_by_its_top_curvature_circle_keeps_its_exact_curve`
  - `profiles.rs::tangent_touches_of_a_chorded_curve_leave_no_slivers`

**Check tails.** fmt clean; clippy -p scx-planar -p scx-difftest --all-targets -D warnings clean, before and after the merge of main; xtask lint passed; nextest -p scx-planar -p scx-difftest 911 run, 911 passed, 1 skipped; sketch_replay re-blessed unfiltered after the merge (totals 420, differs 1, match-pin 73, match-truth 125, refused-by-name 12, skipped-D 69, unsupported 140: main's plus exactly the moves below); full difftest after the merge 578 of 579 passed, the one failure `t_offset_replay::offset_replay` from main (its `offset_pin.txt` driver hash is stale against main's `t_offset_replay.rs`, which this branch does not touch).

**Open.**
- *Spline residuals in the solver* (item 1). The pin's `freeform_dist`, the freeform `Tangent`/`touch_gap`, the freeform `TangentAt` and `end_curvature` read every fit point of a spline. scx-sketch's `Constraint` is `Copy`, with at most 8 local variables and 2 rows, and has one generic `residual<T: Scalar>` body evaluated in f64, Ivl and Grad. A point on a cubic span alone needs 2 + 8 + 1 = 11 locals. This needs a curve-operand design (a residual over a variable-length operand list, or a per-span parameter variable), which is a design row of its own, not a port. The spline rows that need a solve (the periodic.rs four, and the closed control polygon) stay unsupported.
- *The remaining constraint kinds* (item 4) were not reached within the time box. The kinds the unsupported rows name are Tangent on arcs (fillets, which depend on the pin's arc end swap), Equal, Concentric, LineAngle, ArcSweep, SlotOverallLength, ArcLength, LinearDiameter, Smooth, PointAlong, PatternPoint, PatternRadius and OffsetDistance.
- *Touches within the chords' sagitta.* The pin's `chord_crossing_from_sampling` is not ported. A curve tangent to another piece (an ellipse hugged by its curvature circle, the tangent-touch rows) is judged by its chords.
- *Rows still unsupported:* the near-copies row (the harness would need to pick a region by a point inside it) and the fit-spline bulge row (the periodic fit spline is not in the harness).

**Sources.** In the pin: `crates/sketch/src/{profiles.rs (restore_exact, exact_part, refine_crossing, project_junction, local_param, exact_between, chord_crossing_from_sampling), curves.rs (SPAN_SAMPLES, ellipse_polyline), solver.rs (place_pierced_points, locked_points, residual), model.rs (Pierce check)}`.

## PT64 as built (12-02)

**Landed.** Rows PT64 and PT66 (NURBS part) in `scx-nurbs-surface`; PT65 and the rest of
PT66 verified and mapped, not ported. No existing path changed (new functions only), so
there are no before/after counts.

- `NurbsSurface::collapsed`, `collapse`, `boundary_collapsed`, `pole_normal`
  (`collapse.rs`, PT64): whether the iso-line along a direction through a point is one
  point (decided on the control points with Higham's γ bounds; no sample, no absolute
  threshold), both directions as a `Collapse`, the four sides of the domain, and the exact
  limit normal along a direction out of a pole (interval sums of `N_k` over
  `partials_over_piece`). Typed `CollapseCause` under `NurbsSurfaceError::Collapse`.
- `NurbsSurface::certify_no_fold` (`fold.rs`, PT66): a continued surface does not fold past
  its natural domain over a merge domain. It checks the pin's four conditions: no zero
  normal outside, no reversal across a natural side, none across a `C0` knot line, and a
  pole allowed on a touching piece. Bernstein pieces carry running error bounds
  (`scx_algo::bernstein::Bounded`); typed `FoldCertificate` and `NotProvedReason`.

**Pin fn → scx fn map** (`pin_fn_ledger.tsv`, rules PT64, PT65, PT66):

| pin | scx | how |
|---|---|---|
| `eval/collapse.rs` `Collapse`, `collapsed(_on)`, `collapse`, `iso_line`, `decide`, de Boor rows | `NurbsSurface::collapsed`, `collapse`, `Collapse` | ported |
| `eval/pole.rs` `limit_along`, `directional`, `zero_collapsed` | `NurbsSurface::pole_normal` | ported (interval sums) |
| `certified_partials`, `derive`, `quotient` | `partials_over_piece` (NS4) | replaced |
| p3 `find_singularities` (sampled sides, two tolerances) | `boundary_collapsed` | replaced, certified |
| p5 `is_singularity(_with_poles)`, `evaluate_normal_at_singularity` (mean of 17 samples) | `collapse`, `pole_normal` | replaced, exact |
| p1 `is_degenerate_*` | `scx_surface::health::nurbs_health` | replaced (Sampled, owed `SurfaceHealth`) |
| `circle`, `radius`, `norms` (analytic poles) | the analytic surfaces' own poles | not needed |
| `iso_within`, `collapse_near`, `onto_range`, `partial_bound`, `bezier_piece`, `rational_partial_bound`, `strip_shift_bound`, `pcurve_onto_knots` | none | Open: a pcurve end past the knot range |
| p7 `find_degen_param_for_direction`, `degen_param_search`, `singular_param_solve` | none | Open: the iso-line at a NURBS pole that leaves along a given direction |
| `fold_certificate` `certify_no_fold`, `certify_pieces`, `net_certificate`, `polynomial`, `normal_on`, `verdict`, `cuts`, `Rect::*` | `NurbsSurface::certify_no_fold` and its private prover | ported |
| its `Net` arithmetic, twins, `restrict_1d/2d`, `span_of` | `Poly3`, `Bernstein2`, `Bounded`, `bernstein_over` | replaced |
| `dispatch`, `analytic::certify`, `cos_extremes` | none | not needed: scx extend refuses past a pole, an apex or a period, so an analytic continuation has nothing to fold |
| `swept`, `extruded_net` | none | Open: the fold certificate of a procedural extrusion or revolution (would need the net's own error carried into the prover) |
| `exact_pieces` clipping (`common_trim_interval`, `Pair`, `Drops`, interval helpers) | `scx_ssi::analytic` clip | replaced (verified) |
| `exact_pieces` lifting (`LiftCurve`, `LiftSurface`, `eval_*_part`, `certified_lift`) | `scx_surface::pcurve_of` | partial: planes and analytic kinds; Open: the certified lift onto a NURBS, offset or procedural surface |
| `surf_of_extrusion/plane_patch.rs` (46 fns) | none | Open (verified missing): the analytic overlap takes planes only, and a procedural extrusion meets a plane through the general path |
| p3/p5/p6/p8 cover and coincidence of two general surfaces | none | Open (verified missing): `scx_stitch::merge_faces` merges planes and equal surfaces only |

**LOC.** PT64 (eval/collapse, pole, p1/p3/p5/p7 rows): ported 620, replaced 1,061, not needed
48, Open 1,516. PT66 fold certificate: ported 595, replaced 177, not needed 133, Open 125.
Written: `collapse.rs` 559 and `fold.rs` 494 lines, tests 543 and 143. PT65 (plane patch,
general cover and coincidence) and the exact-pieces lift are verified and mapped, not ported.

**Decisions.**

1. *Decide a collapse on the control points, not on samples or derivative lengths.*
   - For: a B-spline is constant on a span exactly when its control points there coincide;
     the answer is scale-free and certified.
   - Against: a near-pole whose control points differ by more than the reach is not a pole
     here, where the pin's sampled p3/p5 paths might call it one.
2. *The fold certificate works on the already continued surface.*
   - For: scx continues with `NurbsSurface::extended` first, so every piece lies in the
     domain and the pin's blossoming past the knot range is not needed.
   - Against: the caller must extend before asking; a merge domain past the continuation
     is refused (`restrict_box_outside_domain`).
3. *No analytic fold certificate.*
   - For: scx extend never continues an analytic surface past a pole, an apex or a period.
   - Against: if extend ever does, this needs a closed-form branch.

**Open.** PT65 entire (general cover and coincidence, extrusion in a plane); the exact-pieces
lift onto NURBS, offset and procedural surfaces; the swept fold certificate; the pole
iso-line search (p7); a pcurve end past the knot range. Follow-ups: the sampled pole helpers
in `scx-make` (`face_nurbs.rs` `is_pole`) and `scx-bodyq` (`curvature.rs` `pole`) could call
`collapse`.

## BB1b as built (12-02)

Task: the vane timeout (`fillet/vane-on-a-spherical-crown`, BB1 item 4), a slow-down: cut the 49 s per attempt spent certifying, and the futile refits, by the pin's method; no tolerance raised, no case worse.

**Cause, measured.** The certified march's step is the least of the rails' own step (Hermite fourth coefficient, turn) and the box test's contraction step `CONTRACTION / rate`. On the vane's foot the box test's interval evaluation on the crown (a sphere of radius 800 whose centre lies about 790 below) overestimates by the far centre, so at the first knot the contraction step is 505 to 829 times shorter than the rails' own (flat sides 6.9e-6 in t, ends 2.9e-4 to 4.2e-4): about 66,000 knots per attempt (16,000 on each flat side), then the certified net over them. The pin traces the same edges with its sampled solver (`blend::fillet_solver`) in 7 to 17 knots a leg.

**What landed.** Where the first knot's box-test step is over `CONTRACTED = 480` times shorter than the rails' own step (capped at the edge's length, so a rail on a plane never counts), the run is traced by the pin's sampled solver, the port scx already has for runs across a seam (`SE1j`), and its net is the sampled one; the run records the new `Owed::TraceContraction` (record tag 22, `trace_contraction`), so the ledger owes its certification. The decision is per run, made once at the first knot; a roll-on across a crossing and a neighbour retrace carry the run's choice. The fillets corpus's first knots read at most 544 (one trace, on an edge 87 long), every other under 460, so no corpus trace changes method.

- Vane: first attempt 49.3 s certified → about 7 s sampled, refused by name as on main (`InsertError::Finish`, now a use end 1.3 mm off its vertex where main's was the same family). Pin: builds in 1.6 s (14 faces).
- Test: `scx-blend/tests/far_crown.rs` builds the crowned disc and vane by revolve, extrude and union, rounds the 6 foot edges r = 2 under a budget of 50,000 units, below the certified first attempt alone, and asserts it ends built or refused by name, never out of budget.

**Pin functions touched.**

- `pin blend::fillet_solver -> scx scx-blend trace::Tracer::contracted (choice) + scx-surface blend::rail::Blend::rail_knot_sampled / rail_span_sampled (already ported, SE1j)`
- `pin blend::fillet_solver net -> scx scx-surface blend::net::Blend::to_nurbs_sampled (already ported; now also for TraceContraction runs, scx-blend geom::closing_net)`

**Refits carry the first attempt's choice.** `refit` (scx's own `BL42`; the pin has none) tries scales 0.5, 0.25 and 0.125 after a refusal. At those sizes the flat sides' first-knot ratio falls to 505, 470 and 454, under the threshold for the last two, and the corpus has a trace at 454, so no threshold separates them. So the choice is one per blend: the first attempt chooses at each run's first knot and notes the runs it traced sampled (`insert::Choice`); the trials are given that set through `plan_kept`, `plan_across_seams_kept`, `plan_run_out`, `trace_kept` and `trace_tried` (`trace::Kept`), and trace exactly those runs sampled and the rest certified. A flattened body (row `BL60`) chooses afresh, its edges being its own.

- Vane, whole run on the gate host: main about 160 to 195 s (timed out under brep-bench's limit); branch before the carry 44.3 s (trials 3.9, 17.3 and 15.6 s); with the carry 15.9 s, the same refusal.

**Open.**

- The vane is still refused (the draft's use end 1.3 mm off its vertex) where the pin builds it: a blend-finish cause, not a slow-down; for a later row.
## PT37b as built (12-02)

Builder PT37b, branch `pt37b`: the Open list of "88 PT37 as built", in `scx_features::bridge` and the `scx-make` pieces under it. Built:
items 1 (chains and point sides), 2, 3 and 5. **Item 4 (G1/G2 against an edge's face) is not built: it needs a new algorithm** (below).
No new Owed kind (every new surface is exact or certified), so no record tag.

**1. Boundary sides.**
- *An edge chain of several edges* is one curve: `scx_make::chain_side(&[PatchSide], doc)` takes each side's exact NURBS form,
  turns each to run on from the one before (the first into the second), and joins them with `NurbsCurve::joined` (lower degree
  raised, a knot of multiplicity p at the joint, C0 there, rational weights matched). `CurveSource::Chain` of any number of edges is that
  curve; every network that took a curve takes a chain.
- *A point side* is the apex of a three-sided patch: `CurveSource::Point` is a degree-1 curve of two equal points, and `scx_make::coons`
  accepts a side that is one point (`form_of(.., point_ok)`; Gordon still refuses it as `Closed`). The surface has a collapsed
  edge at the apex (`face_nurbs` already takes a pole side). The sector of a quarter disc (arc, the centre, the two radii) has area 25 pi / 4.
  A point side in a Gordon network (three or more curves a way) is not built (Open 2).

**2. A loft through curves in one direction**: `scx_make::loft_curves(&[PatchSide], doc, budget, stop)`, the pin's `network_surface`
with curves one way (`S = P_u`). Each curve takes its exact form on [0, 1], turned to run with the one before (ends nearer the other way
round: the pin's `network` has no such step; its curves are given running one way); the parameters across are the running mean distance between
neighbours over 17 unit samples (chord length across, NURBS Book 9.2.1), the skin is `interpolate_rows` in homogeneous coordinates (degree
min(3, count - 1)), so every curve is on the surface exactly; each curve's proved bound is the certificate `bound` Gordon uses. `boundary_surface`
with no v curves calls it. Closed curves are refused as in the pin ("Closed curves are not supported yet").

**3. A support face for each chain edge.** `scx_make::section_frames` (and so `blend_between`) takes, for a chain no one face bounds
(a tube's rim along the halves of its wall, or the top-front edge, an upright and the bottom edge of a block), the face of each edge's own that keeps most of
`leave` at that edge's middle (the pin's `support_faces`: the score is the length of `leave` projected into the tangent plane, at least `min_in_plane`),
each station reading its edge's face. Where one face bounds every edge the old rule stands (one case, one implementation).
`section_frames_outward` still wants one face bounding every edge (the outward direction across the chain is one face's).

**5. A sheet on a closed blend**: `nurbs_sheet` (and `face` on a NURBS surface) now makes the whole domain of a surface closed in exactly one parameter
(a tube: the iso-curves at the ends of that parameter are one curve): the seam is one edge used twice, the two ends of the other parameter each one closed edge,
as a cylinder's face is. Sound: it passes `scx_check::check` as a sheet and has the closed-form area (a NURBS cylinder 2 pi r h; the blend of two square rims
20 along and 5 down, 20 * 5 + 20 * sqrt(425) within 4%, the cubic through the stations overshooting at the corners). A surface closed in both parameters (a torus), or with a pole
side, is still `Unsupported::NurbsFace`. `Bridged::made` is now `Ok` for a blend between two closed chains.

**4. G1/G2 against an edge's face: not built, a new algorithm.** The pin's `network` (1,881 lines) fits the cross-boundary derivative
*functions* of a face along a curve: the first derivative lies in the face's tangent plane, square to the curve, pointing away, with a magnitude
and a correction from the crossing curves; the second has the normal component II(T, T) of the face's second fundamental form; each is fitted in one common
cubic spline space with every crossing a break, and enters the across operator of all three of Gordon's operators (`P_u`, `P_v`, `P_uv`) as Hermite end conditions, with
the check that the crossing curves already leave the face tangent. scx's `scx_nurbs_surface::fit::Edge::Held` takes per-control-point derivative conditions and `scx_make::section_blend`
does the one-edge two-section case from `SectionFrame`s, but a network with conditions on its outer curves needs the derivative functions fitted and the
Gordon sum rebuilt with them (`exact` and `refit` assume Point ends and a surface with the curves as iso-curves). That is the algorithm to design (Open 1). `BoundaryCurve::order` other than G0 stayed `EdgeContinuity` (held loft ends built in PT37c, held network ends in PT37d; held curves both ways remain `EdgeContinuity`).

**Pin function map.**
- `boundary_network::boundary_surface` -> `bridge::boundary_surface` (partial: G0 sides; a G1/G2 side is `EdgeContinuity` (since PT37c/PT37d: a held first or last curve of one direction builds, held curves both ways are `EdgeContinuity`); a point side in a Gordon network)
- `network::network_surface` with curves one way (`S = P_u`) -> `scx_make::loft_curves` (whole for open curves; the pin's chord parameters kept)
- `boundary_network::{EdgeChain, as_spline}` for several edges -> `scx_make::chain_side` (replaced: the exact joined NURBS, not a fitted spline)
- `network::PointCurve`, `boundary_network::CurveSource::Point` -> `CurveSource::Point` + `coons` point side (partial: Coons only)
- `network::{CrossFace, FaceFrame, Continuity, end_frame, derivatives_framed, scale}` -> not ported (Open 1)
- `bridge::support_faces` -> `section_frames`'s per-edge face (whole)
- `bridge::blend_between` closed chains' body -> `Bridged::made` (the seamed sheet)

**Decisions (proposed rulings).**
1. *A seamed NURBS face is the same construction as a cylinder's.* For: one edge used twice is what the record needs and what `nurbs_solid` does for its seam; the area and class are checked. Against: a surface that closes by coincidence of control points within the zone is taken as closed (the iso-curves' control points each within the zone), which a surface that merely passes through its start again does not satisfy.
2. *The loft turns curves.* For: a loft of curves drawn opposite ways is a twisted sheet nobody wants; the pin's loft-blend sections have `turn`. Against: the pin's `network` takes curves as given.
3. *A point side only in Coons.* For: the three-sided patch is what the pin's tests build; one construction. Against: a Gordon network with an apex (the pin allows it) needs the crossing search to cross a point.

**Tests.** `tests/face_nurbs.rs` (the whole-turn cylinder now builds: 3 edges, the seam used twice, sheet class, area 2 pi r h); `sheet_blend::tests::a_chain_along_several_faces_...`;
`tests/bridge.rs`: the closed rims have a sheet (area), a blend between chains along three faces (boundaries at the chains' ends, area `10*16 + 6*sqrt(656) + 8*20`), curves in one direction are skinned (a plane's area, the chord parameter, a curve run backwards,
a quarter cylinder from two arcs), a side of two edges is one curve (an L of two edges lofted to its copy: area 200, the joint at the middle), a point side makes a quarter disc.

**Cost.** New code and two guarded additions to existing paths: `section_frames` picks the face as before when one bounds every edge; `Walk::new` no longer refuses an empty intersection (it refuses an edge with no face); `nurbs_face` calls `seamed` once, which returns `None` unless the bound is the whole box and one parameter closes (two `iso` calls and a control-point compare).

**Open.**
1. G1/G2 of a boundary surface against an edge's face (item 4): the cross-boundary derivative fit into Gordon.
2. A point side in a Gordon network (three or more curves a way); a closed curve in a loft (a tube skin).
3. A sheet on a surface closed in both parameters (a torus) or closed in one with a pole.
4. `section_frames_outward` along several faces.

### PT37b: removed and changed tests, and counts

**Tests changed or removed, on purpose.** Each stood for a refusal that is now a build; the new tests prove the build instead.
1. `scx-make/tests/face_nurbs.rs::what_is_not_an_iso_line_box_is_refused_by_name`, the assertion that a NURBS cylinder's whole turn is
   `Unsupported::NurbsFace`. It proved the seam refusal (a boundary meeting itself). The case is now built: the same test asserts 3 edges, the seam
   used twice, the sheet class by `scx_check::check`, and the area `2 pi r h` (and `nurbs_sheet` the same). A turn less a sliver stays asserted. The torus
   and pole sides are still refused (no test of them existed; none was removed).
2. `scx-features/tests/bridge.rs::a_boundary_surface_refuses_what_it_does_not_build_by_name`: three assertions removed, each of a `BridgeUnsupported` variant that no longer exists because the case builds:
   `LoftThroughCurves` (two curves in one direction: now `curves_in_one_direction_are_skinned`, a plane's area, the chord parameter, a reversed curve, a quarter cylinder),
   `EdgeChain { curve: 0 }` (a chain of two edges: now `a_side_of_several_edges_is_one_curve`, area 200 and the joint at the middle), and `PointSide { curve: 1 }`
   (now `a_point_side_makes_a_three_sided_patch`, area 25 pi / 4). The test keeps `Curves`, `EdgeContinuity` (G1 side; since PT37d a G1 side of points is `NoFace` and held curves both ways are `EdgeContinuity`) and `Points`.
3. `scx-features/tests/bridge.rs::two_closed_rims_pair_corner_to_corner_whichever_way_they_run`: not removed, extended (the sheet's area and one face).
   Before, `Bridged::made` for two closed rims was `Err(NurbsFace)` and no test asserted it.

**Instruction counts** (`perf stat -e instructions:u`, one pinned core, main `8aaeed37` against the branch, two runs each; debug test binaries):
the callers of `nurbs_face` that exist are `face` and `nurbs_sheet`; the suites that build NURBS faces:
- `scx-make` `face_nurbs`, each test alone: the eight unchanged tests move by +0.00% to +0.17% (`a_bilinear_patch_box_has_exact_edges` 1,437,777 to 1,440,222; `a_bspline_sheet...` 74,591,812 to 74,598,875;
  `a_nurbs_cylinder_quarter...` 333,966,585 to 333,964,531; `the_cylinder_s_edges...` 194,316,829 to 194,315,293): the cost is four corner evaluations a whole-domain face, below the run-to-run difference of the larger tests.
  The changed test goes 1.1M to 256M because it now builds two tubes (two seamed faces, the iso-curves read).
- `scx-boolean` `nurbs` (138,638,733,304 and 138,638,731,970 on main; 138,638,732,178 and 138,638,733,717 on the branch): no change.
- `scx-blend` `cone_chamfer` (1,082,687,532 and 1,082,687,558; 1,082,686,691 and 1,082,686,559): no change.
The first draft read the iso-curves of every whole-domain face; the corner check before them is what makes the unchanged tests cost four evaluations.
**Open.** (0) The checks after (5) listed above. (1) `face_editable_sheet`: an analytic or planar face given a net (exact NURBS forms, Coons spline). (2) A neighbour on a curved surface other than a net face, and a net face with a trimmed or non-identity pcurve (refused by name, as the pin refuses the first). (3) The pin's `rebuild` of a net to a new point count.

## ST1 as built (12-02)

Builder ST1, branch `st1`. Scope: the stitch's refusal `EdgePending::Fit` where the kept edge's curve is a NURBS curve on a NURBS face (the pcurve writer's `NeedsFit` / `OffSurface`, scx-stitch `edges.rs`), which left every NURBS sheet with an iso seam unstitched (and rational NURBS edges "waiting on fit" in the bench).

**What the pin does, kept.** The pin's glue (`glue_edges_general`) keeps a use's trim curve where the geometry is the same and otherwise rebuilds it in `create_uv_trim_curve`: the curve's own trim curve on that surface first (`DropIsoCurve`, `intersect/surface_drop_lib`, with `exact_iso_ends`, #18325: a curve that is the surface's iso at a side has the exact line on that side), and otherwise a fit (`surface_drop_curve` / `drop_and_trim_curve`). scx now does the same in two places. (1) `scx_surface::pcurve_of` gives a NURBS curve on a NURBS surface the line `t -> (f, t)` or `(t, f)` when the curve is that surface's iso curve at `f`, at the surface's own parameter, within the tolerance at every parameter: the domain's sides first (exact `f`, as the pin's exact ends), then the iso through the inversion of the curve's start. (2) The stitch, where that writer still refuses a face (`NeedsFit`, `OffSurface`), writes the face with the fitting writer (BR9, `Draft::write_pcurves_fitting`) and raises the edge by the fitted uses' certified bounds, as the pin fits there.

**Departures (scx shapes only).** (1) The pin's iso test samples the gap at knot-count stations against its approximation tolerance and needs the start tangent within 1° of an iso direction; scx proves it: `scx_nurbs::deviation::distance` bounds the gap at every common parameter (across different knots, degrees and weights), so an iso is taken only where it is certified within the resolution, and nothing is sampled. (2) The pin's fit is its 101-point interpolation; the stitch uses scx's certified fitter (BR9), whose bound is recorded on the use (or the use is recorded Unproven where the search cap ends it first), so no new Sampled tier and no new Owed (ledger unchanged). (3) A stopped fit or gap is `Cancelled`; any other fitter refusal is still `EdgePending::Fit`, by name. (4) A row that is the iso on both sides of a closed surface (a seam) gets no line: which side a use takes is its loop's to decide, so it is left to the fit (or, in a record build, to the record's given pcurve) as before; the first corpus run without this rule failed 20 lofted and coiled inputs (`input build`), all back with it. (5) The pin's glue keeps a recorded trim curve: a record build (scx-import-sc `write_loops`) writes a spline face that has a spline edge by the fitter from the start, and the fitter (`Draft::fitted_loops`) hands such an edge the record's given pcurve before any iso line, so a record build is as before; without this, booleans 4431 (tapered text over a block edge) built on iso lines instead of the record's pcurves and its area integration gave up (`differs sampled`).

**Truth tests.** `scx-surface/tests/pcurve_nurbs_iso.rs` (5): every side row of a polynomial and a rational bicubic (whole and a piece) is the exact line on its side; an inner iso (not a knot) is the line at its parameter within the inversion's gap; the side row raised a degree with a knot added is still the line; a diagonal and a side row moved 1e-5 off the surface have no closed form; a seam row of a net closed along u has none either, while its other sides keep their lines. Each lift is checked against the surface at the closed-form uv. `scx-make/tests/nurbs_sheet_stitch.rs` (2): two NURBS sheets (polynomial, and rational) sharing a side row stitch into one clean sheet with both uses on exact side lines; a shared row at another parameter (the same arc with weights 1, c, c²) stitches with one use fitted, its dense lift within its recorded bound. PT22's `scx-local/tests/net_edit.rs` now joins its sheets with `scx_stitch::stitch` (it built the shared-edge sheet by hand before); all 9 pass unchanged.

**Difftest.** None added: the pin's trim-curve drop is not exposed through the recorder, and the pcurve chosen is not compared (the exact line is checked by closed form instead).

**Work counts.** Side-channel counters (not committed) over the full nextest of the nine crates (3066 tests), before (5): `nurbs_iso` entered about 46k times (a domain check), `deviation::distance` about 61k times, the start's inversion 61 times, the stitch's fit fallback 6 times; each of these was an immediate refusal before. The fit on the fitted test's edge took 27 ms; the stitch's 52 s there is the existing edge-match gap search.

**Checks (wip).** Full nextest of scx-surface, scx-stitch, scx-local, scx-repair, scx-make, scx-boolean, scx-blend, scx-offset, scx-difftest before (5): 3062 of 3066, the failures the 3 scx-surface hits tests that fail on the base too (`line_nurbs_truth` a_line_along_a_generator..., `nurbs_curve_hits` and `nurbs_hits` ...ruling_of_a_bilinear_patch...) and booleans 4431, which (5) returns to `built sampled` (run alone). Not yet run after (5): the full suites, clippy, lint, sampled-ledger, the seam truth test, the full difftest.

**Open.** (0) The checks after (5) listed above. (1) The stitch's edge-match gap on two rational edges of one shape at different parameters takes about 50 s at the dev profile (the new pcurve and fit work there take microseconds and 30 ms): a cost in the existing gap search, not this row's. (2) A NURBS curve that is an iso of the surface but on a different domain (an affine reparameterisation) still goes to the fit, where the pin's `DropIsoCurve` maps the speed.

## PT18 as built (12-02)

Task: the two boolean rows PT18 (three calls the pin builds that scx refuses `non_manifold`) and PT19 (two refused `no_exact_pcurve`). Branch `pt18`. Three of the five calls now build to the case's closed-form volume and the pin's; two stay refused, with their cause found.

**The five calls, each traced to its refusal site** (a scratch `SCX_BOOLEANS_ONLY` run with the error printed; the prints are not committed):

| call | was | now | site |
|---|---|---|---|
| `booleans/1649-crossing-cylinders-union-far-from-origin#6` | unsupported non_manifold | built truth+pin | `build::selected`, the slit fan check, a tangent section |
| `sweeps/3088-coil-thread-joined-flush-with-a-cylinder#6` | unsupported non_manifold | built truth+pin | the same check, a lying edge |
| `booleans/3011-revolved-dome-1e-8-off-joined-to-its-mirror#11` | unsupported no_exact_pcurve | built truth+pin | `build::spliced`, a merged face's loops written exact |
| `fillets/20421-round-ending-on-a-side-a-hair-inside-its-cylinders-tangent-plane#8` | unsupported non_manifold | same | the slit fan check, 3 fins (open) |
| `booleans/21687-insert-intersect-chamfered-block-corner#7` | unsupported no_exact_pcurve | same | `imprint` loops, an edge 1.1e-5 off its face (open) |

**PT18, built: a tangent contact the other solid covers is no contact of the result.** BO31b slits a face along a tangent line or an edge lying in a face, so the contact builds as an edge of four fins, and refuses (`NonManifold`) unless the edge then has four fins with two on the slit piece. In 1649 (the top cap of one cylinder tangent to the wall of the other along a line) and 3088 (an edge of the coil lying in the cylinder's face) the edge had only the slit piece's two fins: every piece of the other face beside the line had been dropped, because it lies inside the solid whose cap or face the line is on. The face passes over the line and nothing is lost, yet the slit made a dangling edge and the check refused it. Now a contact is slit only where a kept piece of the other face runs along the line (the section case) or where a kept piece of the edge's own operand runs along the edge (the lying case); otherwise it is skipped, and the dropped pieces' edge goes with them as before. This is the pin's answer: it builds the face whole (`remove_slit_loops_where_solids_touch` removes the slit loops that bound nothing else). Certified, no Sampled basis.

**PT19, built: a merged face's loops are fitted where no exact pcurve exists.** `build::spliced` wrote the loops of two kept faces merged onto one surface with `exact_loops`, which refuses an edge with no closed-form pcurve there (here a section of two curved surfaces, the revolved dome against its mirror). Where the merged faces are of the two operands it now falls back to `fitted_loops`, the writer imprint uses for the same edge (BO24), given the pcurves the survivor's own uses already hold, each span accepted by its certified gap through `imprint::certified`, a fit not proved or needing a raise refused as before. Certified; no Owed kind and no record tag is taken (tag 20 is free). Pieces of one operand face are not fitted: a first version fitted those too, and two calls that refuse today (`ops_cases::cylinders_overlapping_by_about_the_tolerance_unite_in_closed_form_or_are_refused` and scx-offset `ec1_probe::cylinders_overlapping_by_the_tolerance`, both at an overlap of the 1e-5 resolution) then built a body that fails its contract (two solids where the closed form has one); the refusal there was guarding a wrong rejoin, so it stays.

**Evidence.**

- t_booleans, 367 calls, before then after (blessed `booleans_count.txt`): built truth+pin 245 then 248; unsupported non_manifold 3 then 1; unsupported no_exact_pcurve 2 then 1; every other class unchanged (built pin 50, built sampled 24, built truth 3, built unchecked 18, unsupported ssi_pair 10, nurbs 9, operand 1, failed imprint_trace 1, failed classify_seeds 1). Exactly three lines change, each from refused to built.
- The three built calls meet the case's closed-form volume (`truth`) and the pin's volume and area at 1e-6 (`+pin`).
- Work added on paths that built before: none by construction. The new skip tests run only inside the branches that returned `NonManifold` or a pcurve refusal before (a scan of the kept pieces per tangent contact that `loses` finds), and the fit fallback runs only where `exact_loops` returned `NeedsFit`. The blessed counts of every other call are unchanged.
- Test: `tests/tangent_under.rs`, the 1649 placement at its own coordinates, volume `2893.458` to 0.03 (the case's closed form `Va + Vb - Vint`, Simpson over z).

**Open: the two calls still refused.**

- **20421#8** (a cylinder joined to a box whose side is 1e-7 inside the cylinder's tangent plane, with a 2 mm round): the lying edge is the cylinder's bottom arc, which lies in the box's bottom plane. After stage 4 the kept pieces include both the cylinder's cap piece and the box's bottom piece 12 over the same region (both material behind, one plane), so the arc's fins are the cap piece once and the box piece twice (a slit): 3. The two coplanar pieces are merged only after the slit check (`build::merge` runs later), so the check sees a contact where the merge would make one face. Next step: decide the slit after the coplanar merge, or drop the overlapped piece before the check. The 1e-7 offset puts the case in the contact tolerance, so the order matters.
- **21687#7** (an insert intersected with a chamfered block corner): an edge stands 1.125e-5 off its face's surface, inside the coincidence reach (4e-5), so the exact pcurve writer refuses it (`OffSurface`; the miss is just over the 1e-5 resolution). The fitter would take it (`spline_pcurve` retries an off-surface edge within reach plus zone), so widening the fit path to `NotOnSurface` misses up to `re + zone` removes the refusal, and was tried: the call then reaches `classify_seeds` (`Defect(Seeds)`, a component took two answers) and lands worse, so the change was not kept. The seeds defect on near-coincident faces is the next cause.

**Flags.** None of the rows that built before changes. The tangent skip and the splice fit are in `scx-boolean/src/build.rs` only; PT13's files (scx-ssi, the face-face stage) are untouched.

## PT64b as built (12-02)

**Landed.** One pole test for every surface, and the first general-surface cover in
`merge_faces` (row PT65, as `PT65b`).

1. **One pole implementation.** `Surface::collapse(uv, reach)` (`scx-surface/src/pole.rs`):
   a plane never collapses; the cylinder, cone, sphere and torus collapse along `u` at their
   own poles exactly or where the circle about the axis has diameter at most `reach`, along
   `v` where the sphere's meridian or the torus's tube does; a NURBS surface is
   `NurbsSurface::collapse` (certified on the control points); a procedural surface is its
   net's, at `reach` plus twice the net's bound. Refusals are typed
   (`SurfaceError::Collapse`). The sampled helpers are gone:
   - `scx-make` `face_nurbs.rs` `is_pole` (every control point of the whole iso-line within
     `zone` of the first) is now `NurbsSurface::collapsed` over the boundary segment's own
     range at `zone`;
   - `scx-bodyq` `curvature.rs` `pole` (partials shorter than a sampled floor) is deleted;
     `curvature` and `comb` ask `Surface::collapse` at the body's zone.
   - **Counts** over the callers' tests (nextest -p scx-make -p scx-bodyq, the two helpers
     instrumented on a scratch copy): before 839 run, 839 passed; make's test 214 calls,
     2 poles (the top sides of two NURBS faces, `v = 1` over `[0, 1]` and over
     `[0.25, 0.75]`); bodyq's 37 calls, 1 pole. After: the same 214 calls with the same 2
     poles at the same segments, the same 37 calls with the same 1 pole, every test
     passing. **No result changed.**
   - *Equally or more correct.* The new answers are certified, and they decide on the
     segment's own range where the old one read the whole iso-line (a side that is a pole
     over part of the domain only is now seen); the old test's every-point-within-`zone`-
     of-the-first is about a diameter of `2 zone`, the new one is a diameter of `zone`
     (tighter, never looser). A refusal now propagates where the old one answered `false`.

2. **Cover of general surfaces (PT65b).** `Surface::covers(other, region, tol)`
   (`scx-surface/src/cover.rs`) ports the pin's `cover_coincident_surface_inner` at logic
   level: the region's middle dropped first (normals agreeing in sense there), then its
   corners, then the 6 x 6 grid in serpentine order, each foot the certified nearest point
   (`Surface::invert`) inside the surface's domain and within `tol`. A `Cover::Within` is
   Sampled, owed the new `Owed::SurfaceCover` (record tag 26). `scx_stitch::merge_faces`
   uses it for every candidate pair that is not two planes: the drop grid each way,
   a group with no plane snapped onto its first analytic surface (else its first face's),
   each member proved against it, moved onto it, its pcurves projected
   (`Draft::write_pcurves_projecting`, each gap certified), and reported in
   `MergeReport::covered`. A pair whose middle already misses (a crease) is not reported.

**Pin fn → scx fn map** (`pin_fn_ledger.tsv`, rule PT65):

| pin | scx | how |
|---|---|---|
| p3 `cover_coincident_surface_inner` (middle, corners, 6 x 6 serpentine grid) | `scx_surface::cover::Surface::covers` | ported, Sampled (`SurfaceCover`) |
| its bilinear shortcut (done after the corners) | none | not taken: the grid runs for every kind |
| its `check_seam_drop` | none | not needed: the drop is the global certified nearest point, not a local solve |
| its `max_analytic_domain` growth, boundary walk, `adjust_step_uv_domain`, fold rule | none | Open: a face whose drops land outside the other's domain is left (`NotOneSurface::Outside`) |
| p3 `cover_coincident_surface_deferring_trims(_with_context)` | `Surface::covers` | wrappers; the trims are the caller's |
| p5 `cover_coincident_surface`, `cover_other_coincident_surface_in`, `_deferring_trims_with_context` | `scx_stitch::merge::merge_faces` | partial: proved each way, moved, pcurves projected |
| p8 `whole_surface_coincidence`, `coincident_drop` | `Surface::covers` | partial: the corner-match orientation map only seeded the drops; the certified global drop replaces it |
| p6 `simple_coincidence_checker*`, p8 `base_coincidence_check` (partial regions by boundary curves), `curve_coincidence_found`, `coincident_range`, `join_across_coincidence` | none | Open: coincident pieces of two general surfaces in the SSI |

**Decisions.**

1. *One `Surface::collapse`, with analytic kinds in closed form.* For: one answer per
   kind; the analytic poles are the kinds' own (`Sphere::poles`, `Cone::pole`,
   `Torus::pole`), so nothing is sampled. Against: the analytic "within reach" test reads
   the circle's radius at one point (closed form), not a certificate of rounding.
2. *The cover is Sampled, owed `SurfaceCover`.* For: it is the pin's test; every drop is
   the certified nearest point, so each sample is proved. Against: the surface between
   the samples is not bounded; a merge may move a face by more than `approx` between grid
   points. Open: a distance bound between the surfaces over the region.
3. *No domain growth.* For: scx surfaces are not grown in place; analytic domains already
   cover. Against: a NURBS face that runs past the other's knots is left, where the pin
   grows that surface and merges.

**Perf.** New work only on candidate pairs that are not two planes (the plane path is
unchanged). Counted on a scratch copy with `merge_faces`' cover calls instrumented, over
nextest -p scx-surface -p scx-stitch -p scx-record -p scx-num -p scx-make -p scx-bodyq (2046
run, 2046 passed): before, 0 cover calls; after, 29 (26 apart, of which a crease at the
middle is the old `Kind` answer, 3 within), every drop in closed form (0 budget work).
Each call is at most 1 + 4 + 32 drops; a plane pair never makes one.

**Open.** Domain growth and the fold rule in the cover; the SSI's coincident pieces of two
general surfaces (p6/p8 partial regions); a certified distance bound for the cover; the
exact-pieces lift onto NURBS; `scx-bodyq` `one_surface` still proves planes and equal
surfaces only (it could call `Surface::covers`).

**Sources.** In the pin: `surface/surface/p3.rs` (`cover_coincident_surface_inner`),
`p5.rs`, `p8.rs` (`whole_surface_coincidence`, `coincident_drop`).
## PT26c as built (12-02)

**Scope landed.** Part 4 of the PT26 brief: the sketch constraint kinds that the pin's solver supports and scx-sketch lacked. Five are ported as new `Constraint` variants in the existing shape (Copy, at most 8 locals and 2 rows, one generic `residual<T: Scalar>`). Seven map onto existing rows. The rest need a new shape or Scalar trig, or are not solver kinds, and are named below. Spline residuals are excluded by the brief.

**Kinds and pin call counts** (occurrences of `ConstraintKind::X` in the pin's `crates/sketch/src`, non-test / test):
- Ported: LineAngle 20/10, ArcSweep 7/0, SlotOverallLength 2/2, PatternPoint 6/1, PointAlong 3/0.
- Already rows: Collinear 9/3, Concentric 1/1, PatternRadius 5/1, LinearDiameter 6/2, Diameter 8/7, HorizontalPoints 16/16, VerticalPoints 6/6.
- Named, not ported: Smooth 2/0, ArcLength 0/0, OffsetDistance 7/0, Tangent to freeform curves (part of Tangent 41/27), PatternPoint's directions, PointAlong on arcs and curves.

**Built.**
- `scx_sketch::Constraint` variants:
  - `LineAngle { a, b, angle }`, 4 locals, 1 row: `2 |d| tan((theta - angle) / 2)` with `d = b - a`, as Angle's row against the unit x axis.
  - `ArcSweep { centre, start, end, sweep }`, 6 locals, 1 row: Angle's row from `centre -> start` to `centre -> end`, `(|s - c| + |e - c|) tan((theta - sweep) / 2)`.
  - `SlotLength { a, b, length }` (the pin's SlotOverallLength), 6 locals, 1 row: `|c_b - c_a| + r_a + r_b - length`. One centre variable for both rounds is the radii's row alone (no hypot at zero); centres that meet otherwise are `Degenerate::ZeroVector`.
  - `PatternPoint { p, q, centre: Option<PointVar>, angle, offset: [f64; 2] }`, 4 or 6 locals, 2 rows: `q - c - R(angle) (p - c) - offset`, c the origin when `None`. Linear.
  - `PointAlong { p, a, b, t }`, 6 locals, 2 rows: `p - a - t (b - a)`. Linear.
- One `turn_row` helper now holds the tan-half body for Angle, LineAngle and ArcSweep. Angle's arithmetic is unchanged, in the same order (bit for bit).
- `short_line` covers LineAngle's line and ArcSweep's two radii, so an unmet turn of a line shorter than the zone is refused as `Degenerate::ShortLine`, as Angle's is.
- `System::add` refusals, carried from the pin's model checks:
  - a non-finite LineAngle or PatternPoint angle is `BadAngle`;
  - a SlotLength that is negative or not finite, and a non-finite PatternPoint offset, are `BadDistance`;
  - new `BadSweep`: a sweep that is not finite, or whose magnitude is not more than 1e-9 and less than a full turn by more than 1e-9 (the pin's bounds, `SWEEP_ZONE`);
  - new `BadFraction`: a fraction outside 0 to 1, or not finite;
  - new `OwnPoint`: a PointAlong point that is one of the line's own ends.

**Decisions** (proposed rulings).
- *Tan-half rows, not the pin's wrapped angle.* The pin's LineAngle is `wrap(theta - value)` times the line's original length, and its ArcSweep is `(sweep - value)` times `max(r, 1)`. Both use `atan2` on the unknowns, which scx's `Scalar` lacks (it has no trig on variables, so f64, Ivl and Grad share one body). The tan-half form has the same single root, equals the pin's row to first order (`|d| phi`, `r phi`), and has no wrap jump. Its pole is at the opposite direction, as Angle's is. Against: the row's scale follows the current length, not the original one. The pin chose the fixed scale so that a line with no typed length cannot meet the angle by collapsing. In scx the tangential gradient dominates (a test shows a 3-long line turned onto the ray stays 3 long), and a line shorter than the zone with the turn unmet is refused by `short_line`, as for Angle.
- *ArcSweep is signed by the caller.* The pin measures the sweep counter-clockwise in [0, 2pi) and negates it for a reversed arc. scx takes the signed sweep: negative is clockwise, and `-pi/2` and `3pi/2` meet the same end. A caller with a reversed arc passes the ends swapped or the sweep negated.
- *A dedicated ArcSweep variant rather than Angle over a shared centre.* Angle reads 8 locals, and the centre twice. Its duplicate columns would sum in the Jacobian, so it would be correct, but it would carry a wasted width-8 Grad.
- *Existing rows for the mapping kinds* (no new variants):
  - Collinear is two PointOnLine (the pin's rows are `line_dist(b0)` and `line_dist(b1)`);
  - Concentric is Coincident of the centres;
  - PatternRadius is EqualRadius;
  - LinearDiameter is PointLineDistance at half the value (the pin's `2 |line_dist| - value`);
  - Diameter is Radius at half the value;
  - HorizontalPoints and VerticalPoints are Horizontal and Vertical.
- *Gradient test data.* In the internal gradient test, ArcSweep's sample sweep is 2.2. At 4.0, one random sample fell beside the row's pole (gradient about 1.3e8), where a central difference cannot match to 1e-6. The tolerance is unchanged.
- *Not Sampled.* Every new row is closed-form algebra. No Owed kind is added.

**Pin fn map.**
- `sketch/src/solver.rs::residuals` `LineAngle` -> `Constraint::LineAngle` + `turn_row` (whole; tan-half row as decided)
- `sketch/src/solver.rs::residuals` `ArcSweep` + `State::arc_sweep` -> `Constraint::ArcSweep` + `turn_row` (whole; signed sweep, as decided)
- `sketch/src/solver.rs::residuals` `SlotOverallLength` + `State::slot_length` -> `Constraint::SlotLength` (whole)
- `sketch/src/solver.rs::residuals` `PatternPoint` -> `Constraint::PatternPoint` (partial: without `directions`, Open)
- `sketch/src/solver.rs::residuals` `PointAlong` + `State::along` + `curves.rs::point_along` (line piece) -> `Constraint::PointAlong` (partial: on a line; arcs and curves Open)
- `sketch/src/solver.rs::residuals` `PatternRadius` -> `Constraint::EqualRadius` (whole)
- `sketch/src/solver.rs::residuals` `Collinear` -> two `Constraint::PointOnLine` (whole)
- `sketch/src/solver.rs::residuals` `Concentric` -> `Constraint::Coincident` of the centres (whole)
- `sketch/src/solver.rs::residuals` `LinearDiameter` -> `Constraint::PointLineDistance` at half the value (whole)
- `sketch/src/solver.rs::residuals` `OffsetDistance { .. } => {}` -> not a solver kind (offset curves drive it in the pin's `refresh_offsets`)
- `sketch/src/model.rs` add_constraint `ArcSweep` bounds -> `SystemError::BadSweep` + `SWEEP_ZONE` (whole)
- `sketch/src/model.rs` add_constraint `PointAlong` share and own-point checks -> `SystemError::{BadFraction, OwnPoint}` (whole)
- `sketch/src/model.rs` value finiteness (LineAngle, SlotOverallLength) -> `SystemError::{BadAngle, BadDistance}` (whole)

**Work counts.** Systems without the new kinds do the same work as before: the variants add match arms only, and Angle's row is the same arithmetic through `turn_row`. A new kind costs one row evaluation at its width: 4 locals for LineAngle and an origin PatternPoint, 6 for the rest. Both linear kinds are 2 rows with constant gradients.

**Tests.**
- `scx-sketch/tests/pin_kinds.rs` (new, 7 tests, closed forms):
  - a line angle in each quadrant and past a half turn puts the end at `a + 4 (cos, sin)`, with dof 1 before the length and 0 after;
  - a line angle alone turns the line rather than shortening it;
  - an arc sweep puts the end at `2 (cos s, sin s)` for positive and negative sweeps;
  - a slot's second centre is at `10 - 1 - 1.5`, and a shared centre gives the radius `length - 1`;
  - a pattern point turned about a centre, and about the origin, lands at the closed form;
  - a point along a line is at `a + t (b - a)` at 0, 0.25 and 1;
  - every refusal above.
- The `system.rs` internal `kinds()` list gains the six new forms, so the exact gradient is checked against central differences, and the value bit for bit, at 50 random points each.

**Rows moved** (`sketch_replay_count.txt`, re-blessed unfiltered).
- Totals were 420, differs 1, match-pin 73, match-truth 125, refused-by-name 12, skipped-D 69, unsupported 140. They are now 420, differs 1, match-pin 73, match-truth 125, refused-by-name 12, skipped-D 72, unsupported 137. No row got worse.
- No row moves to match-truth. Only 3 rows named any of these kinds as missing, and none of the three tests the solver's rows; each reason came from the static kinds-used list:
  - `construct_rounds_tests.rs::hostile_lines_and_rounds_neither_panic_nor_change_the_report` to skipped-D: it asserts on the pin's `seed` on hostile inputs;
  - `construct_rounds_tests.rs::the_touch_point_comes_from_the_point_on_curve_index` to skipped-D: it asserts on `seed` and its point-on-curve index;
  - `tests.rs::pattern_checks_do_not_search_ids_per_reference` to skipped-D: it tests the application's pattern record and its id checks.
- The remaining "constraint kind missing" rows name Tangent, Radius or Equal on arcs and circles. That is the harness's fillet and arc-end handling, not a missing solver kind.

**Check tails.** fmt clean; clippy -p scx-sketch -p scx-difftest --all-targets -D warnings clean, before and after the merge of main; xtask lint passed; nextest -p scx-sketch 126 run, 126 passed, before and after the merge; sketch_replay re-blessed unfiltered after the merge (totals 420, differs 1, match-pin 73, match-truth 125, refused-by-name 12, skipped-D 72, unsupported 137: unchanged by the merge, which moved the pin to ee4540a4a1); full difftest after the merge 579 run, 579 passed, 1 skipped. No wasm run: scx-num, scx-algo and scx-nurbs are untouched.

**Open** (each needs a new Constraint shape or a Scalar capability; stopped there, as the brief asks):
- *PatternPoint with directions.* Each direction line adds 4 locals (2 + 2 + 2 + 4 + 4 = 14 > 8), and the pin normalizes the direction (`normalized().unwrap_or(ZERO)`, a branch on the unknowns).
- *Smooth.* It has 3 rows (more than `MAX_ROWS = 2`) and reads end curvature, which is spline-dependent.
- *ArcLength.* `r * sweep` needs the sweep itself, an atan2 of the unknowns, and `Scalar` has no trig. The pin also lifts the sweep into (1e-12, 2pi] with a loop.
- *PointAlong on arcs and curves.* It needs sin, cos and atan2 of variables (arc) or the spline operand (curves).
- *OffsetDistance.* It is not a solver kind: the pin emits no rows, and offset curves derive from it in `refresh_offsets`. It belongs with the offset-curves port.
- *Tangent to freeform curves.* Spline residuals, which need the curve-operand design row from PT26b.

**Sources.** In the pin: `crates/sketch/src/{solver.rs (residuals: PatternPoint, PatternRadius, OffsetDistance, PointAlong, Collinear, Concentric, LineAngle, ArcSweep, SlotOverallLength, Smooth, ArcLength, LinearDiameter; State::{along, arc_length, arc_sweep, slot_length}), model.rs (ConstraintKind, add_constraint checks for ArcSweep and PointAlong), curves.rs (point_along)}`.

## PT37c as built (12-02)

Builder PT37c, branch `pt37c`: item 4 of "88 PT37b as built" (G1/G2 against an edge's face) for a loft through curves in one direction.
`scx_make::loft_curves_across(sides, [Option<AcrossFace>; 2], doc, budget, stop)` holds the first and last curve of the loft G1 or G2 against the
face beside each (`AcrossFace { body, edges, order }`), and `scx_features::bridge::boundary_surface` calls it when a loft's first or last
`BoundaryCurve` has `order` G1 or G2 (it now returns `Made<BoundaryFace { face, basis }>`). A Coons or Gordon network with a held curve, and a held
inner curve of a loft, are still `BridgeUnsupported::EdgeContinuity` (Open 1; built in PT37d, the inner loft curve now `BridgeError::InnerHeld` as the pin refuses it).

**What the pin does, kept.** The pin's `network_surface` with an `EndCondition` on a u-curve: the natural derivative across
(`step` the chord to the neighbouring curve, `a = |step| / gap` negated at the last curve, `c = step . t / gap`, `S_v = a b + c t`), for G2
`S_vv = n II(S_v)` (the face's second fundamental form, so the patch's normal curvature across the edge is the face's), the frame
`b = t_loop x n` from the face's loop sense, the 33-sample "turns back over its face" refusal, the scale `[max |S_v|, max(|S_vv|, 1e-3 max|S_v|)]`,
and `fit_direction`'s cubic from 8 spans doubled to 512 against `1e-4` of the scale at the quarter points. The derivatives are fitted homogeneously
(`(w S_v, 0)`, the weight held across the edge), made compatible with the rows, and held in `interpolate_rows` as `Edge::Held`. An edge between two
faces is refused as the pin does ("G1 and G2 need an open edge"); G3 is refused by name.

**Departures (scx shapes only).** (1) One implementation: `loft_curves` is split into `loft_strands` and `loft_face`, which both the G0 loft and the
held loft call (the G0 logic is unchanged). (2) The foot on the face is `Surface::invert`, `II` is `Surface::normal_curvature`. (3) Typed refusals
naming the pin source: `PatchRefusal::{NotEdge, NotOpen, OffFace, TurnsBack}`, `PatchUnsupported::{AcrossOrder, AcrossFit}`, `BridgeError::NoFace`.

**Owed.** The fit is checked at its samples, not bounded: `Basis::Sampled` owing the new `Owed::BoundaryContinuity` (pin `network::network_surface`),
record tag 32 (`boundary_continuity`; main's highest was 25). The ledger row is in 05.

**Truth tests** (`scx-features/tests/bridge.rs`, each result passes `scx_check::check`):
- `a_loft_held_g1_between_two_flat_sheets_leaves_each_flat`: two flat sheets at z = 0 and z = 5, the G1 loft's normal is +-z within 1e-6 at nine points of both
  edges; the G0 loft between the same edges is tilted by more than 0.1.
- `a_loft_held_g2_to_a_cylinder_takes_its_curvature_across_the_edge`: a quarter cylinder R = 10, the loft from its open edge to a line: held G2, the normal is
  the cylinder's (+-y) within 1e-6 and the normal curvature across the edge is -1/R within 1e-3/R at nine points; held G1, the normal matches and the
  curvature is off by more than 1e-2/R (G2 is what carries it).
- `a_held_loft_refuses_what_has_no_face_or_more_than_one`: points have no face (`NoFace`), a block edge has two (`NotOpen`), a held inner curve
  (`EdgeContinuity`, since PT37d `InnerHeld`), G3 (`AcrossOrder`).

**Pin fn map.**
- `network::EndCondition::natural -> scx_make::patch::across::Held::targets (whole)`
- `network::EndCondition::derivatives_framed -> scx_make::patch::across::Held::targets (partial: no corrections, no cross curves)`
- `network::EndCondition::scale -> scx_make::patch::across::Held::scale (whole)`
- `network::end_frame -> scx_make::patch::across::FaceAlong::frame (whole)`
- `boundary_network::EdgeFaces::frame -> scx_make::patch::across::FaceAlong::new (partial: an open edge's one use)`
- `network::fit_direction -> scx_make::patch::across::fit_across (partial: one interval, no end derivatives)`
- `network::network_surface -> scx_make::loft_curves_across (partial: u-curves only; corrections through v-curves not ported)`

**Work counts.** `perf stat -e instructions:u`, one pinned core, main `bc2c45ab` against the branch, two runs each, debug test binaries. `scx-features` `bridge`: every test that ran on main costs about 31k more on the branch, and so does a run of no test at all (635,303 and 634,766 on main, 665,956 and 666,742 on the branch: the harness's start, a larger binary with three more tests); less that start, the G0 lofts move by +0.02% (`curves_in_one_direction_are_skinned` 16,529,054 to 16,563,126) and -0.03% (`two_closed_rims_pair_corner_to_corner_whichever_way_they_run` 16,249,456 to 16,276,862), Coons and Gordon by under 0.1% (`a_grid_of_curves_makes_a_gordon_plane` 3,946,999 to 3,979,017). The held lofts cost 7.0M (G1, two flat sheets) and 8.7M (G1 and G2 on the cylinder) whole tests. `scx-make` `face_nurbs` (untouched code): every test within +-0.01% (`a_nurbs_cylinder_quarter_has_the_closed_form_area` 335,653,101 to 335,652,933).

**Checks.** fmt, clippy `-p` scx-make scx-features scx-num scx-record `--all-targets -D warnings`, full nextest of those four crates,
`xtask lint` (its fmt check reports `scx-planar/src/cross.rs:1713`, a file this branch does not touch), `xtask sampled-ledger`. No difftest: no compared code changed.

**Open.** (1) G1/G2 on a Coons or Gordon network (the pin's corrections of the held derivatives through the crossing curves, and a held condition in all
three of Gordon's operators), and on an inner curve of a loft. (2) A held curve along a chain whose edges meet at a corner of the face (the frame
switches edge at the nearest sample). (3) A bound on the fit (certify `BoundaryContinuity` from the ledger).

**Proposed 04 row.**
`| 11-30 | Ruled 11-30 (coordinator), for review | PT37c: a loft's first and last curve are held G1 or G2 against the open edge's face by the pin's natural cross-boundary derivative (network_surface's EndCondition), fitted as fit_direction does and held in interpolate_rows; Sampled, Owed::BoundaryContinuity, tag 32. Accepted. | For: the pin's logic whole for the loft case, one loft implementation (loft_strands + loft_face shared with G0), truth tests by closed form (flat normals; cylinder curvature -1/R). Against: the fit is checked at samples, not bounded; Coons/Gordon held sides still refused. Open: held sides on Coons/Gordon with crossing-curve corrections; held inner loft curves; certify the fit. | 88 PT37c as built |`

## PT9 as built (12-02)

Builder PT9, branch `pt9`, scoped by the coordinator to three of the row's refusals (the two
`trace_station` cases belong to BL63c/BL65c; the procedural face, `trace_procedural`, and the
BL36c crease trim are left).

- **rail_at_seam (1213-round-end-circle-of-bent-tube#3): built, Sampled (`TraceAtSeam`).**
  The closed rail's crossing of its support's seam (`insert.rs`, `crossings`/`crossing`) read
  the seam's feet with the unbudgeted `Curve::invert`, which refuses a NURBS curve above
  degree 1; a lofted wall's seam is cubic, so every foot was `None` and the crossing was never
  bracketed. The pin solves the rail against the side edge use on that face for a curve of any
  degree (`sm_CalcRailXEdge` / `RailEdgeuseIntersect`). scx keeps its bracket and reads the
  feet by the certified budgeted search (`Curve::invert_within`), charged to the insert's
  budget; analytic curves answer as before (no added work). No new Owed: the search is
  certified, and the build owes only the seam unroll's existing `TraceAtSeam`.
- **finish Unfinished (851-fillet-arc-then-top-front#3): unchanged.** It does not build on
  main 6971691b (`input`, `finish: Unfinished`); the row stays.
- **trace_roll_on (report-peg-concave-round-then-front-round-r2#3): not built; spiked.**
  The refusal is not at the roll-on: edge 1 (the first round's boundary on the front face,
  a cubic NURBS) is not chained to edge 9, so `next_of` has no link on face 0 to roll on to.
  Its end tangent stands 1.77e-4 rad off edge 9's (true geometry is G1; the gap is the
  approximation's), and scx's joint test admits only the stored data's rounding (~1e-9). The
  pin chains at its tangency tolerance (`tan_tol_deg`, 10 degrees when unset). Spike: chaining
  at 10 degrees moves the refusal to `trace_station` on edge 1 at t = 0.5 (residual 2.7), where
  the round must fade to nothing against the cylinder, and turns two other peg cases into
  `failed blend_finish`; not kept. Open: a joint tolerance tied to an edge's recorded fit
  (not the pin's 10 degrees), then the fading station along edge 1.
- **Counts (t_fillets):** 1213#3 `unsupported` -> `built sampled`; no other row changes
  class. 14283-chamfer-tangent-bore-edges#3's text was stale on main (main itself gives
  `geom_run_out`), re-blessed.

## ST1b as built (12-02)

Builder ST1b, branch `st1b`. Scope: ST1's Open (1), the stitch's edge-match gap on two rational edges of one shape at different parameters (`scx-make/tests/nurbs_sheet_stitch.rs`, `a_row_at_another_parameter_stitches_on_a_fitted_pcurve_within_its_bound`), about 50 s at the dev profile.

**Cause.** Profiled (perf, `instructions:u`, and side-channel timers not committed): 28.3 s of the test's 28.5 s (test profile) was the stitch's `tightened` bracket of the joined pair's gap to `GAP_WIDTH` (1e-9), in `scx_surface::curve_curve_gap`; the two coincidence decisions took about 100 ms each. The outer search bounds each piece through a correspondence `s(t)` linear in the parameters (or held at an end). Between two parameterisations of one arc the true nearest `s(t)` is not linear, and the linear one's miss is second order in the piece, so a 1e-9 bracket of a zero gap needed about 1e5 pieces (608k to 1.09M budget units per direction on the unit case below), each with an inner nearest search of about 70 points bisecting towards a foot it could not see.

**What the pin does, not ported.** The pin's stitch (`heal/stitch/p1.rs`, the edge pairing in `test_and_split_edge_with`) drops the midpoint of one edge on the other, then runs `curve_max_distance_between` with 5 samples, and unless `fast_edge_compare` again with 22 plus the knot counts samples and a local maximisation, each sample a local drop from the previous parameter as its guess. That is a sampled lower estimate, not a bound; scx records a certified upper bound on the joined gap, so the sampling is not ported. Its one idea that carries over is the guess: each sample's local solve starts from the last foot.

**What scx does now (scx-surface `gap.rs`).** (1) A piece that may still be cut (its bound above the aim's `fine` level, new `Aim::fine`) and whose bound the chord term, not the ends' gaps, holds up (over twice the larger end gap) also tries a cubic Hermite correspondence: `s` through `sa` and `sb` with the nearest's slope `ds/dt = a'.b' / (|b'|^2 + (b - a).b'')` at both ends. Its value and derivatives are enclosed by the hulls of its Bernstein coefficients and their differences in interval arithmetic, so it passes through both ends exactly and the bound stays certified; it is refused (the old bounds stand) where a slope is not finite or the enclosure leaves `b`'s range or holds a knot of `b`. Its miss is third order, so the piece count falls from about 1e5 to hundreds. The piece bound is the least of the held, linear and cubic bounds, so no bound is looser than before. (2) A point between two evaluated points (new `Field::between`, default `at`) guesses its nearest parameter from the neighbours' marks, interpolated and polished by two Newton steps (`foot`), and the inner search (`nearest`, via new `search_from`) takes that guess as one more evaluated point, not a cut: where the curves meet its lower end ends the inner search at once; where they stand apart the pieces are as before and it costs one point. (A first cut-based version cost the stitch's `arcs_run_opposite_ways_are_joined_within_coincidence` +13.6%: a cut at the exact foot left two pieces to refine.) (3) The ends' gaps are computed once per piece instead of per correspondence. No tolerance, aim or width changed; brackets are the same or tighter.

**Truth test.** `scx-surface/tests/gap_curves_tp.rs` `one_arc_at_two_parameters_is_no_gap_apart_within_a_few_thousand_points`: a quarter-circle as a rational quadratic with weights (1, c·√2/2, c²), c from 1.6 to 0.4 (one arc, another parameterisation), both ways at `Aim::Width(1e-9)`: the upper end is at most 1e-9 and under 100k budget units (the base took 608k to 1.09M units and 25.6 s; now 0.7 s). The other 8 tests of the file pass unchanged.

**Counts** (`instructions:u`, per test binary at the test profile, base e5f97bd2 against the branch before the merge of main). The case: 588.4e9 to 7.73e9 (-98.7%); the test took 28.5 s, now 0.35 s. The scx-stitch, scx-import-sc, scx-boolean and scx-make test binaries (117), every test result the same: total 44.72e12 to 43.95e12 (-1.7%); largest falls `gap_tp` -64%, `sweep_revolved` -61%, `relations` -54%, `truth` -19%, scx-stitch's `stitch` -2.3%; largest rise `build_fuzz` +2.6%, which is proptest's random cases (two base runs alone gave 3.36e9 and 3.24e9, two branch runs 2.66e9 and 2.51e9); every other binary within +0.42% (`rebase`, 6.0e6). Run alone per test, scx-stitch's `arcs_run_opposite_ways_are_joined_within_coincidence` 9.03e9 to 8.99e9.

**Checks.** After the merge of main (6f24127d): fmt clean; clippy on scx-surface and scx-stitch (`--all-targets -D warnings`) clean; `xtask lint` passed; full unfiltered nextest of scx-surface, scx-stitch, scx-boolean, scx-make, scx-blend, scx-offset, scx-difftest (the full difftest), scx-check, scx-repair, scx-bodyq, scx-import-sc and scx-local: 3757 of 3757 passed, 49 skipped.

**Pin map.** `heal/stitch/p1.rs` `test_and_split_edge_with` edge gap (5-point and knot-count `curve_max_distance_between`): scx's certified `curve_curve_gap`, faster on reparameterised pairs; sampling not ported (uncertified).

**Proposed 04 row.** `| 12-02 | Ruled 12-02 (coordinator), for review | ST1b: the curve-curve gap bounds a piece also through a cubic Hermite correspondence (the nearest's slopes at both ends, Bernstein-enclosed so certified), and seeds each inner nearest search with a Newton-polished guess as a point, not a cut; the stitch's joined gap on two parameterisations of one rational arc falls from 588e9 to 7.7e9 instructions (28.5 s to 0.35 s), no bound looser. The pin's sampled max-distance is not ported. Accepted. | For: certified as before, third-order pieces, no aim or tolerance changed, suites no slower. Against: one more point per inner search where the curves stand apart; a cubic tried on pieces it cannot help. Open: Hermite across a knot of b is refused (falls back to the linear bound). | 88 ST1b as built |`

**Open.** (1) A piece whose cubic enclosure holds a knot of `b` keeps the old bounds; splitting the outer pieces at the knots' feet would extend the cubic there. (2) The decision searches (`Against`) gain little: the stitch's two coincidence decisions on the case still take about 8 ms each.
## PT37d as built (12-02)

Builder PT37d, branch `pt37d`: Open 1 of "88 PT37c as built", G1/G2 on a Coons or Gordon network. `scx_make::gordon_across(us, vs, [Option<AcrossFace>; 2], doc, budget, stop)`
holds the first and last u-curve of a network G1 or G2 against the face beside each (two curves each way included), returning `HeldGordonFaces { face, us, vs, fit, basis }`.
`scx_features::bridge::boundary_surface` calls it when the first or last curve of one direction of a network is held; with the `v` curves held the families are swapped.

**What the pin does, kept.** `network_surface`'s `EndCondition::derivatives_framed` through the crossing curves: at each crossing the v-curve's derivative must leave the
face tangent (`|D' . n| <= sin(0.0175) |D'|`) and outward, and for G2 its normal curvature `D'' . n / |D'|^2` must be the face's along its projection within
`0.02 max(|want|, 1/size)` (`size` the diagonal of the network's box); then `a`, `c` (and `kb = D'' . b`, `kt = D'' . t`) less the natural ones are interpolated
along the held curve at degree `min(3, n - 1)` (the pin's `Interpolant::lowest` for up to four crossings; averaged knots) and added to the natural condition, so at every
crossing the target derivative is the v-curve's own. `fit_direction` breaks at the crossing parameters and the correction's and curve's knots, doubled from 8 spans to 512.
Held curves in both directions are refused as the pin does (`BridgeUnsupported::EdgeContinuity`), and so is a held inner curve ("lies inside the network: continuity
applies only to a boundary curve", now `BridgeError::InnerHeld`, also for a loft).

**Departures (scx shapes only).** (1) The pin refits the v-curves to the held derivatives; here every curve stays exact. The held surface is `L1 + L2 - T`: `L1` the
u-curves skinned with the fitted targets held (`Edge::Held`, cross degree `min(3, m - 1 + held)`), `L2` unchanged, `T` the rows of crossings interpolated across `u` by
`L2`'s own operator with the targets' values at the crossing parameters held across `v`; so `L2 - T` vanishes on the u-curves and their held derivatives and `L1 - T` on
the v-curves. Between crossings the derivative across is the fit plus the interpolated normal part of the v-curves' derivative, which the tangent check bounds. (2) One
implementation: `gordon` and `gordon_across` share `network_of` and `surface_face`; the plain path's tensor interpolant is unchanged. (3) Typed refusals naming the pin
source: `PatchRefusal::{CrossNotTangent, CrossCurvature}`, `TurnsBack` for a cross curve, `BridgeError::InnerHeld`.

**Owed.** No new kind: the fit is checked at samples, `Basis::Sampled` owing `Owed::BoundaryContinuity` (tag 32, pin `network::network_surface`), a second site in `gordon.rs`.

**Truth tests** (`scx-features/tests/bridge.rs`, each result passes `scx_check::check`):
- `a_network_held_g1_between_two_flat_sheets_leaves_each_flat`: the two sheets of the loft test with level cubic S-curves across, held G1: the normal is +-z within 1e-6
  at nine points of both edges, as a Coons patch and as a Gordon network through the S-curves' middle line too.
- `a_network_held_g2_to_a_cylinder_takes_its_curvature_across_the_edge`: the R = 10 quarter cylinder continued past its open edge by arcs at z = 0 and 6: held G2,
  the normal is the cylinder's within 1e-6, the normal curvature across is -1/R within 1e-3/R, and 81 points are within 1e-3 of the cylinder.
- `a_held_network_refuses_what_the_pin_refuses`: a straight ramp across (`CrossNotTangent`), level S-curves against a plane held G2 (`CrossCurvature`), a held inner curve
  (`InnerHeld`). `a_boundary_surface_refuses_what_it_does_not_build_by_name` now expects `NoFace` for G1 on points and `EdgeContinuity` (curve 2) for held curves both ways;
  `a_held_loft_refuses_what_has_no_face_or_more_than_one` expects `InnerHeld` for the inner loft curve (was `EdgeContinuity`).

**Pin fn map.**
- `network::EndCondition::derivatives_framed -> scx_make::patch::across::crossing (whole)`
- `network::Frame::second -> scx_make::patch::across::crossing (whole: Surface::normal_curvature)`
- `network::fit_direction -> scx_make::patch::across::fit_across (partial: no end derivatives)`
- `network::network_surface -> scx_make::gordon_across (partial: curves kept exact, not refitted)`
- `network::network_surface -> scx_make::patch::across::network_holds (partial: the corrections through the cross curves)`
- `boundary_network::boundary_surface -> scx_features::bridge::boundary_surface (whole for held first/last curves of one direction)`

**Work counts.** `perf stat -e instructions:u`, `taskset -c 7`, main `79b01598` against the branch, two runs each, test binaries. Start-up (`no_such_test`): bridge 812k to
817k, gordon 736k to 734k, gordon_truth 734k to 736k. Less that, every bridge test on main is within +-0.01% (`curves_in_one_direction_are_skinned` 16,715,133 to
16,721,032 whole) except `a_boundary_surface_refuses_what_it_does_not_build_by_name` (+38.7k: one more refused call); `gordon` and `gordon_truth` (plain networks) within
+-0.1% (`crossings_off_common_parameters_are_refitted` 76,562,428 to 76,499,512; `a_deck_whose_rails_cross_at_different_parameters_holds_every_curve` 1,916,644,148 to
1,915,161,272). New: the held G1 networks (Coons and Gordon) 24.0M, the G2 cylinder network 10.8M, the refusals 4.7M, whole tests.

**Checks.** fmt, clippy `-p scx-make -p scx-features --all-targets -D warnings`, full nextest of both crates (605 passed), `xtask lint`, `xtask sampled-ledger`. No
difftest: no compared code changed.

**Open.** (1) The held refit path (crossings off the common parameters) is built but not covered by a truth test. (2) The family swap counts a per-curve patch refusal
on the held `v` family first (curve numbers from the bridge are right; `PatchRefusal` numbers inside are the swapped network's). (3) A bound on the fit (certify
`BoundaryContinuity` from the ledger). (4) A held chain whose edges meet at a corner (PT37c Open 2).

**Proposed 04 row.**
`| 11-30 | Ruled 11-30 (coordinator), for review | PT37d: a Coons or Gordon network's first and last curve of one direction are held G1 or G2 against the open edge's face, with the pin's crossing-curve checks and corrections (network_surface derivatives_framed), the curves kept exact (L1 held + L2 - T held) instead of the pin's refit; inner held curves refused as the pin does (InnerHeld); Sampled, Owed::BoundaryContinuity, tag 32. Accepted. | For: the pin's crossing logic whole, exact curves, one Gordon implementation shared with G0, truth tests by closed form (flat normals; cylinder curvature -1/R and on-cylinder), plain Gordon within +-0.1%. Against: the fit is checked at samples, not bounded; the result differs from the pin's refit between crossings; refit-path held case untested. Open: certify the fit; truth test on the held refit path; held curves both ways (pin refuses too). | 88 PT37d as built |`


## PT64c as built (12-02)

**Landed.** The pin's `surface::surf_of_extrusion::plane_patch` in scx's shape, and the
one-surface growth of `scx-bodyq` onto the drop grid of PT64b.

1. **An extrusion lying in a plane** (`scx-ssi/src/analytic/extruded.rs`, reached from
   `section::section` before the analytic kinds). A procedural `Extrusion` over its extent
   against a plane is answered in closed form when it lies in the plane: the generator's
   distance from the plane is bounded on its own data (a line's ends; a conic's centre and
   semi-diameters, `|n.(o - p)| + |n.a| + |n.b|`; a NURBS curve's control points of the
   spans that meet the range, a rational one with positive weights in their hull), the
   sweep's by `max |v| |n.E|`, and their sum with a relative rounding slack must be within
   the pair's tolerance. This is the pin's `certify_in_plane` / `generator_in_plane`, with
   the pair's tolerance as the bar where the pin's is the working precision (as scx's two
   planes are), and certified, not sampled: no Owed kind was needed (record tag 35 not
   taken).
   - The answer is `Intersection::Coincident`: the generator range cut at its knots or
     quarter arcs and halved until the plane uv at a quarter, the middle and three quarters
     lies within half the tolerance of the chord (the rule of the general path's coincident
     squares), each piece's parallelogram clipped to the plane's extent and carried back by
     the inverse affine map, so the pieces are convex polygons in both uv, vertex for vertex.
     Extents that do not meet are `Empty`. A pair not certified (lifted, tilted, a control
     point off the plane, past 4096 pieces) is `General`, as before.
   - *Not ported, by design.* The pin builds the region's boundary (`monotone_region`,
     `slab_region`, `close_ring`, `merged_corner`, vertex merges, `push_edge`): scx's
     boolean takes a coincident region's boundary from its lying edges (stage 4), so the
     pieces are enough. The split-net rounding (`net_points`, `split`, `gen_eval_err`,
     `functional_err`) is not needed: the bound reads the stored control points.
   - *Open.* An extrusion only partly in the plane (`extended_ranges`, `past_end`,
     `range_piece`, `roots`, `extreme`, `directrix`, the point solutions beside the
     region): it meets the plane along curves (the directrices where it leaves) as well as
     over a region, which `Intersection` cannot hold together. Such a pair stays General.
   - **Ledger.** The 46 plane_patch rows: 2 ported or partial on `generator_bound`, 6
     partial on `in_plane` / `pieces` / `section`, 12 replaced (no split net; boundary from
     lying edges), 26 not-ported Open as above (were PT65 Open).
   - **Counts** (the new branch logged on a scratch copy, nextest of scx-ssi and the ten
     dependents, 1859 run, 1859 passed): before, every procedural extrusion against a plane
     was `General` (no closed form); after, the branch is reached 8 times, all from the six
     new unit tests (4 coincident, 1 empty, 3 general); no existing test meets an extrusion
     lying in a plane, so no existing result changed.

2. **One surface by the drop grid** (`scx_bodyq::face_covers`, used by
   `faces_on_one_surface`). Two faces across an edge whose surfaces are not `==` and not
   both planes were `NotOneSurface::Kind` without a test; they are now proved by
   `Surface::covers` each way (the face's uv box dropped onto the other's surface, within
   `Resolution::approx`), and a face is proved against its seed's surface the same way.
   Sampled, owed `SurfaceCover` (PT64b's kind). A middle that misses is still `Kind` (a
   cylinder and its cap); `NotOneSurface` gains `Outside` and `Undecided`. `scx-stitch`'s
   `merge_faces` now calls the same `face_covers` (its own copy of the drop-grid mapping is
   gone), one implementation.
   - The test `a_cylinder_on_another_frame_is_not_proved` becomes
     `a_cylinder_on_another_frame_is_proved_by_the_drop_grid`, on purpose: the wall on a
     frame moved along its axis is the same cylinder in space, and is now reached (three
     walls, not two; the six cap arcs stop it, as before).
   - `OneSurface::sampled` names the faces reached on a drop-grid proof (Sampled, owed
     `SurfaceCover`); the others are reached on a certified proof.
   - **Counts** (the drop grid logged by caller on a scratch copy, nextest of scx-ssi,
     scx-bodyq, scx-stitch and the ten dependents, 2327 run, 2327 passed): before, the 35
     non-plane pairs `faces_on_one_surface` met were `Kind` with no test; after, 35 drop
     grids, 30 missing at the middle (still `Kind`: the cylinder walls against their caps)
     and 5 within (the moved wall, both ways across two edges, and once against its seed).
     `merge_faces` ran the same 29 drop grids as before (26 apart, 3 within), its results
     unchanged.

3. **pin-ledger --check** was already clean on this branch's main (28,785 pin functions,
   29,105 rows, all present; the `MovedTrimPair::bound_before` and `projected_residual::
   cross` errors were fixed before it), and is clean after the rows above.

## PT11 as built (12-02)

PT11 (rib tracing beyond analytic supports, 10 pin=built cases scx refuses with `geom_rib_needs_general` or
`geom_rib_trace`) is **Open with causes measured; no code change**. Each refusal was traced to the failing step,
and none of them is a rib tracing gap. In every case the round's surface or one of its rails does not reach the end
face the rib lies on. `cut_between` already falls back from the closed forms and the general intersector to
`rib_march::between` (Sampled `RibTrace`/`RibTangentEnd`). A rib march needs both rib ends on both surfaces, and
the whole rib inside the round's domain, so these cases cannot be lifted in `geom.rs` or `rib_march.rs`. The fix
belongs where the round's extent and rail ends are set. `fillets_count.txt` and `blend_replay_count.txt` are
unchanged, so the instruction counts are unchanged too.

### Cases and causes (measured)

1. **Rail end off the end face at a tangent end** (6 refusals):
   - blend replay `issue_2656_blend_regressions.rs::ladder_012_variable_round_runs_on_into_the_upright_round` and
     `::upright_runs_on_into_the_earlier_round#r3`;
   - `round_runs_out_past_its_side_edge.rs::the_upright_round_runs_on_until_it_leaves_the_material#r0.7`, `#r1` and `#r2`;
   - fillets `1207-fillet-bar-top-edge-and-boss-arc-together#3`.

   One rib end is a tangent end, where the support and end face normals are parallel to within about 1e-7 and the end
   sits on both surfaces. The other rail end lies 0.013 to 2.47 mm off the end face, so the Newton correction in the
   plane across the rib either fails or moves the end past the march's reach. The general intersector returns
   Unresolved. The pin does not need that rail end: `tangent_end_rib` (`tangent_end_rib_point`, a Newton step for the
   section angle and the end face uv at each section) solves from the tangent end outward until the section meets the
   far rail on S∩E, and that re-ends the far rail. Porting it means moving that rail end, which is the rail placement
   (`rib_march`'s round use is BL63c/BL65c's), so it was not started inside the time box.
2. **Rail end off a cone end face** (1): fillets `16654-fillet-tube-joint-across-a-chamfer-crease-r1#16`. A NURBS
   round is cut by a cone. One rail end is 0.01 mm off the cone, so the correction fails. The general intersector
   returns Unresolved with a piece of size 0. This is the same root as 1.
3. **Rib leaves the round's domain** (1): fillets `4143-fillet-notch-rim-on-bspline-ramp#3`. A NURBS round, domain
   u in [0, 16.39] and v in [-1, 0], is cut by the plane y = 50. Both rib ends are exact (to 1e-13), and the rib is
   5.85 mm long. The start is the domain corner (u, v) = (0, 0), and the rib's u rate there is -0.10 per mm, so the
   first step leaves the domain. `Pair::correct` refuses the point (its domain slack is 1e-6), the step halves down to
   the tolerance, and the march declines. The round's surface stops short of the end face by a real amount, so
   relaxing the domain test would put the face's trim outside its surface.
4. **Marched rib outside the end face** (2): fillets `chamfer-slot-back-wall-across-a-rounded-groove-0-2-fits#25` and
   `cov-junction-boss-tilt-40-root-round#3`. The march succeeds, but the rib lies off the plane end face's uv box by
   0.175 mm (12 of 14 points) and 0.698 mm (from the first point on, of 317). The rail ends lie on the face's
   extension. With the net round's in-box gate removed as an experiment, blend replay passed, but both cases landed
   worse (refused `blend_too_large`, as the BL7q comment predicts). So the gate stays, and the cases need the end
   face extended (overflow), not the trace.

### Proposed rows

- **PT11b (rail end on S∩E at a tangent end):** port `tangent_end_rib` / `tangent_end_rib_point` as a rib whose far
  end is solved, not given, with the far rail re-ended at the solved point. This affects causes 1 and 2 (7 refusals).
  It touches rail ends and `rib_march`, so it should come after BL63c/BL65c or be coordinated with them.
- **PT11c (round reach past the end face):** extend the round's surface (cause 3) and the end face (cause 4) to the
  rib, as the pin's overflow does, before the cut. This needs a look at what the pin's net round grows by.

### Checks

No code change. The debug instrumentation used for the measurements was reverted, and no count file changed.

## PT64d as built (12-02)

**Landed.** Two of PT64's four remaining opens, each in the scx place that owns it.

1. **The exact-pieces lift onto NURBS, offset and procedural surfaces**
   (`scx_surface::pcurve_edge_gap`, `gap/nurbs.rs`). The pin's `certified_lift` bounds
   `|S(uv(t)) - C(t)|` through `LiftSurface` (a NURBS part, an offset evaluated on its net,
   `surface_uses_approximate_net`). In scx that bound is the pcurve gap: it already took
   analytic surfaces, NURBS, and procedurals that are exactly their net (blends), and
   refused every other procedural (`GapError::Procedural`). It now reads such a surface
   (an offset, a revolution, an extrusion, a sweep: every `Procedural` whose `exact_net` is
   none) through its net, widened by the net's `bound` on both sides (`NetPad`): inside the
   net's box `|S - N| <= bound`, so `|S(p) - C|` is within `bound` of `|N(p) - C|`. A point
   or piece whose uv enclosure leaves the box is unbounded (Undecided, never a pass); an
   enclosure past an edge by no more than a parameter's rounding there (`EDGE_SLACK`,
   8 eps of the edge's magnitude, at least 1) is read on the edge, so a pcurve along the
   face's edge is decided. The control-point first pass (`row_gap`) is skipped for a padded
   net. One implementation: the same NURBS field, with or without the pad.
   - *Not changed.* `curve_surface_gap` (the whole surface's gap, no pcurve) still refuses
     a procedural: its nearest point may lie past the net's box. `scx-check` and
     `PcurveFitError::ProceduralFace` docs now say only that gap refuses.
   - *Not ported, by design.* The pin's lift builds the uv curve (`LiftCurve`, Taylor
     steps, singular-uv clamps); scx's pcurve is given (`pcurve_of`, the fit), and only the
     certificate was missing.
   - The test `a_procedural_surface_is_refused_by_name` becomes
     `a_procedural_surface_is_refused_by_name_in_the_curve_gap`, on purpose: the pcurve
     gap on the revolution's own generator is now decided (within `1e-6 + 4 bound`); a new
     test shows a pcurve past the box is Undecided.
   - **Counts:** the padded branch logged on a scratch copy across nextest of 16 crates (scx-nurbs-surface, scx-surface, scx-check and their dependents; 3,817 run, 3,817 passed). Before, all 3,862 calls refused `GapError::Procedural`; after, 3,861 give a bound (3,744 in the shaped/railed sweep band, 48 screw, 24+12+12 spheroid, 18 coiled wire, 2 spindle torus, 1 unit) and 1 is undecided (the past-the-net unit test). No case worse: the whole-surface curve gap still refuses as before.
2. **p7 `degen_param_search`** (`NurbsSurface::pole_param_toward`, `scx-nurbs-surface`
   `toward.rs`). The parameter along a pole side whose iso-line leaves the pole most nearly
   along a 3-D direction. The pin samples ten parameters, breaks near-ties, and runs Newton
   (`singular_param_solve`) from the best; here, per Bezier span of the side, the leaving
   direction is the polynomial `E(s) = X_t - P0 W_t` (the first row of the homogeneous net
   across the side less the pole's), the alignment `E.d/|E|` is largest at a span end or a
   root of `(E'.d)(E.E) - (E.d)(E.E')`, and those roots come from `bernstein_roots`. The
   most aligned candidate wins, ties within 4 eps going to the caller's guess. No samples,
   no Newton, no Owed (record tag 35 not taken): every stationary point is found, or the
   span is `PoleSearch` (Unsupported). New `CollapseCause` variants with kind, name and
   Display: `Toward`, `NotAPole`, `NoTangentToward` (the pin's `NoTangentTowardDirection`),
   `PoleSearch`. `dir_from_pole` is the caller negating `d`.
   - **Counts.** No scx caller yet (the pin's callers are vertexuse, the surface
     intersector, the drop library, curve classification and point inversion near a
     singularity, none ported on these paths): before, no such search; after, one
     function, five tests (a cone apex at 30 degrees, a sphere pole on a max side at 45
     degrees, a direction past the side's end, away from every meridian, a side that is no
     pole and a zero direction).
3. **Still Open.**
   - *A pcurve past the knot range* (`partial_bound`, `rational_partial_bound`,
     `strip_shift_bound`, `pcurve_onto_knots`, `onto_range`, `collapse_near`,
     `bezier_piece`, about 1,000 pin LOC): moving a pcurve's control points onto a NURBS
     knot range with a certified displacement bound. Its scx home is `scx-nurbs-surface`
     beside `collapse.rs`, used by `pcurve_edge_gap` before the search; a row of its own.
   - *The swept fold* (`fold_certificate::swept`, `extruded_net`, 125 pin LOC): the fold
     certificate of a procedural extrusion or revolution needs the net's error carried into
     `certify_no_fold`'s prover (a fold margin widened by `bound`), as the gap now carries it.
4. **Ledger.** 13 exact-pieces lift rows replaced on `scx_surface::gap::pcurve_edge_gap`
   (rule PT64d); the 3 p7 rows ported on
   `scx_nurbs_surface::toward::NurbsSurface::pole_param_toward`. The rest of the PT64
   Open rows are unchanged.

## PT8 as built (12-02)

**Built.** Three parts in scx-blend, each exact (no Sampled, no new Owed):

1. **Side-face turn of two plane chamfers** (`corner::chord_side_turn`, the pin's `FilletXSideFace` edge in its plane case; the cylinder case is BL64a's `side_turn`). Two chords or
   chamfers turning at a sharp edge whose side rails reach that edge apart: the shallower ends on the mitre from the shared support's crossing to its side end, and the
   deeper runs on to the shallower one's side face (a plane) and ends `FaceEnd::SideCut` on the mitre and then the line its plane cuts that face in. `chord_turn_closes` became
   `chord_turn_reaches` (both rails reach the sharp edge, at one point or apart); `chord_mitre` hands an apart pair to the new solve.
2. **Chords that end apart on free caps** (`chord_corner`): a crowded chord turn that `free_cap::two_caps` proves apart routes `Turn(Apart)` as rounds already do (BL38b),
   and one apart but for its size refuses `TooLarge` with the fitting size (`refuse_corners`, BL38c's `two_caps_room`).
3. **Turns on NURBS planes** (`flat::flattens`): BL60's flattening (NURBS planes put on their planes before the blend) now also takes a turn refused as Unsupported, so a
   chamfer turn on degree-1 flat nets is solved by (1). A flattened pass that does not finish falls back to the refusal the corner had.

**Cases.** fillets_count: 4101-chamfer-tapered-plug-corners#3 and 5835-chamfer-sloped-basin-1-mm-rim-0-5-4-edges#3 build to truth (were BL9 Turn). blend_replay_count:
post_foot chamfer_fit_5, chamfer_rev0, chamfer_rev1 build to truth; chamfer_asked_6 refuses blend_too_large as its round twin and the test's Want::Refusal (were BL9 Turn).
None worse. The unfiltered bless also moves 14283-chamfer-tangent-bore-edges#3 from trace_stalled to geom_run_out: main 8ebb6584 gives the same, the count file was stale.

**Still refused, by cause.**
- 5835-chamfer-sloped-basin-1-mm-rim-2-two-edges#3, 5835-chamfer-sloped-basin-4-mm-rim-2-2-edges#3 (BL9 Turn): the flattening is refused, a vertex of a flattened wall moves past
  the tolerance (`flat::flatten` / `crease::moved`), so the corner stays on its nets, whose rails reach apart. Open: why the vertex moves (the recognised plane or the replace).
- 1080-chamfer-equal-slope-basin-1-mm-rim-loop-2#3 (BL9 Turn): flattened, its turns route; the flattened blend refuses BL16 `Unrolled Interacts` (the 2 mm chamfer runs past
  the 1 mm rim), so it falls back. Open on the unrolled overflow (BL16 rows), not on PT8.
- 851-chamfer-arc-and-top-front-2#3 (BL9 Turn): a plane chamfer turning with a net (cone wall) chamfer; `turn::closes` needs two nets. Open: a plane-and-net mitre.
- BL15 swept (cov-fillet-turn-swept-boss-base-r1#12, replay boss_swept): scx has no turn option (pin `TurnChoice` Mitre/Swept/Auto) and no torus corner (pin swept.rs). Open:
  `BlendOptions::turn`, `TurnKind::Swept`, the pin's classify_swept refusals and the torus patch, a row of its own (~600 LOC).

**Pin fn map.**
- `fillet_corner::p2::find_concave_edgeuses (FilletXSideFace edge) -> scx_blend::corner::chord_side_turn (partial: plane chords and chamfers; cylinders are BL64a side_turn)`
- `fillet_corner::p1::make_face (side-face rib) -> scx_blend::corner::chord_side_turn (partial: FaceEnd::SideCut ribs)`
- `blend_corner::chamfer::classify_chamfer -> scx_blend::corner::chord_corner (partial: turns reaching apart, chords on free caps)`
- `blend_corner::swept::{classify_swept, swept_corner_edge_geom, create_swept_patch} -> scx_blend::corner::swept (built 12-02 as PT8b, PT8b as built)`
- `blend_corner::join_gap::* -> none (not needed by these cases)`

**Truth test.** `chamfer_corner::a_turn_whose_side_rails_miss_each_other_cuts_the_deeper_chamfer_on_the_side_face` (was `..._is_the_generalised_chamfer_s`, which asserted
the BL22b refusal; replaced on purpose, the corner now builds): chamfers 1 and 2 on a 10 mm block corner, both orders: route Built(Turn(Mitre)), sound, volume
1000 - (5 + 20 - 5/6) (the union of the wedges y + z > 19 and x + z > 18), and the mitre's and cut's vertices at (9, 10, 9) / (10, 9, 9) and (10, 10, 8).

**Work counts.** `perf stat -e instructions:u`, `taskset -c 7`, main 8ebb6584 against the branch, two runs each, the difftest binary: fillets_corpus_progress
3,299,922,913,326 / 3,299,922,927,227 to 3,304,018,245,393 / 3,304,018,200,358 (+0.124%: six calls now build, and refused turns on NURBS faces try the flattening);
blend_replay_progress 128,729,768,413 / 128,729,761,613 to 128,777,597,710 / 128,777,582,050 (+0.037%: three chamfer turns now build).

**Checks.** fmt, clippy `-p scx-blend --all-targets -D warnings`, full nextest scx-blend (341 passed), t_fillets unfiltered (once) and t_blend_replay unfiltered, blessed.

**For / against.** For: the pin's side-face turn for planes, exact, one solve shared by plane faces and flattened NURBS planes; the chord caps reuse BL38b/BL38c whole.
Against: the flattening is now tried at every refused turn with NURBS line edges (cost on refusals only); 4 of 9 BL9 Turn cases and both BL15 cases stay refused.

## PT8b as built (12-02)

**Built.** The pin's BL15 swept turn (`blend_corner::swept`, the turn option), exact (no Sampled, no new Owed; record tags 27 and 35 not taken):

1. **The option.** `BlendOptions::turn: TurnChoice` (`Mitre` default, `Swept`, `Auto`), the pin's `TurnChoice`. Classify's Turn arm asks `corner::swept::classify` unless Mitre:
   built, it routes `Built(Turn(TurnKind::Swept))`; refused under Swept, `CornerRoute::TurnRefused(SweptRefusal)`, answered as `InsertError::TurnRefused { vertex, why }`
   (kind Refused for `NoRoom`, else Unsupported with row PT8b); under Auto the mitre route as before.
2. **The refusals** (`SweptRefusal`, the pin's `classify_swept` in its order and texts): one closed round, not three edges, no shared face, mixed convexity, not equal
   constant ball rounds (`res.approx`), the side edge of the rounds' own convexity (`NoRoom`, naming the first round's edge and the radius to round the side edge at),
   a tangent side edge, a side edge not a line square (within tol / r) to both rounded edges on a plane shared face.
3. **The torus** (`corner::swept::swept_turn`, the pin's `swept_corner_edge_geom`): each round trimmed at its section through the vertex (the plane square to its axis,
   holding the side edge); the walls' rails end at the pole O (the side edge's point r off the shared face), the horn torus `Torus::horn(Frame(O, d, -(C_a + C_b - 2O)), r)`
   about the side edge; ribs are the end sections (meridians, exact pcurves), the contact the arc of radius r about the side edge on the shared face.
4. **The face** (`Insert::add_corner_face` + `Insert::add_pole`, the pin's `make_swept_topology` / `create_swept_patch`): the contact and two ribs chained, and a collapsed
   edge at the pole between the two ribs, its pcurve the pole's segment in uv (the `pole_segment` convention). The support gaps are now closed per (face, corner):
   the boss's base face takes four contacts, one per corner.
5. **Auto fallback.** `blend_with` under Auto: a defect of the swept blend is answered by the mitred blend (refusals by name stand). The pin's Auto gives the mitred
   body on s3267-round-notched-top-loop-auto-turn#2 (the notch's inner turns pass classify, the short side round's rail is trimmed past the swept section); the pin
   mechanism that turns that into a mitre was not located, so this is the outcome, not a line port. Open: find it and port it at the corner.

**Cases.** fillets_count: cov-fillet-turn-swept-boss-base-r1#12 builds to truth (V 12508.88525901954, was unsupported BL15); cov-fillet-turn-swept-pocket-sharp-corner-refused-r1#12
refuses `blend_turn_refused` (NoRoom, "radius of at least 1") as the pin, truth (was unsupported BL15). blend_replay_count: boss_swept builds to truth (was the hard-coded
Unsupported). The 10 auto cases are unchanged (s3267 by the fallback). None worse.

**Still refused / Open.**
- Swept turns where a round is not a cylinder (a curved wall, a torus round): refused NotSquare here, the pin builds them where its square test passes. Open.
- The pin's tangency test reads the walls' angle against its tangency tolerance; here the knife-edge rule (`chain::ROUNDING`) on wall 1's normal against round 2's edge.
- Auto's fallback is whole-blend (above).

**Pin fn map** (ledger rows, rule `PT8b`).
- `blend_corner::swept::classify_swept -> scx_blend::corner::swept::classify (partial: cylinder rounds, knife-edge tangency)`
- `blend_corner::swept::swept_corner_edge_geom -> scx_blend::corner::swept::swept_turn (partial: horn torus on cylinder rounds)`
- `blend_corner::swept::create_swept_patch`, `fillet_corner::topology::swept_turn::make_swept_topology -> scx_blend::insert::Insert::{add_corner_face, add_pole}`
- `fmt_g`, `tangent_at_vertex`, `offset_radius`, `not_two_blended`, `SweptTurn::new`, `SweptSessionSolvers::*`, `solidcore_ops::blend::turn_refusal` -> replaced (Display,
  `runout::leaving`, `corner::axis`, `SweptRefusal`, `CornerFace`, the plan's asks, `InsertError::TurnRefused`); `min`, `max`, `meridian_angle_deg`, `edge_of`, `keep_definition`
  -> not needed (scx keeps no corner definitions; the torus is exact).

**Truth test.** `crates/scx-blend/tests/swept_turn.rs`: the boss base swept and Auto: sound, 19 faces, four horn tori (1, 1), V = 12500 + 40 A + 2 pi M to 1e-9 (the pin's
closed form; mitre 15 faces, 8 M); the pocket floor swept refused NoRoom concave naming radius 1, kind Refused, and Auto mitred (11000 + 60 A - 8 M, no tori); unequal rounds
1 / 1.5 refused NotEqualConstant, row PT8b. The replay test `blend.rs::auto_turns_are_swept_where_built_and_mitred_where_not#boss_swept` was a hard-coded Unsupported; it is
replaced on purpose by the real blend with `Want::Volume(12500 + 40 A + 2 pi M, 1e-9)`.

**Work counts** (`perf stat -e instructions:u`, one pinned core, base 17b6d5de vs branch, two runs each). fillets_corpus_progress 3,446,716.9M -> 3,446,922.1M
(+205M, +0.006%, both pairs within 0.1M of each other); blend_replay_progress 139,832M -> 140,147M (+315M, +0.22%): boss_swept now builds a blend where it
was a hard-coded Unsupported, and the Mitre default adds one `opts.turn` test per turn. No case's work rises otherwise.

**Checks.** `cargo clippy --workspace --all-targets -- -D warnings` clean; `cargo nextest run -p scx-blend` 354 passed; difftest `t_fillets::fillets_corpus_progress`
and `t_blend_replay::blend_replay_progress` pass on the blessed counts; `cargo xtask pin-ledger --check` passes.

**For / against.** For: the pin's option, refusals and texts whole; the torus exact with exact pcurves, no Sampled; the default (Mitre) path untouched but for one
`opts.turn` test per turn. Against: the cylinder-only gate and the knife-edge tangency differ from the pin; Auto's fallback reruns the whole blend after a defect (failures
under Auto only).

## PT19 spike (12-02)

Spike only; no code. PT19 was sized for 2 refused Boolean calls (`no_exact_pcurve`), but 3011#11 was already built by PT18 (`fitted_loops` in `build::spliced`), so 1 call is left: `booleans/21687-insert-intersect-chamfered-block-corner#7`. Status: Open, blocked on PT13 and PT18b (the remaining fix is in scx-boolean).

**The case.** The block is a hexagonal prism, 7 high, with its bottom edges chamfered 0.3 (mitre). The insert is the quad (-1, 0.075), (0.00015, -1.125e-5), (2, 0), (0.5, 2), extruded 0.8. The call is intersect, with A the insert and B the block. Insert side S1 lies exactly on block wall 1 (y = -0.075x), and its corner is 1.5e-4 past the block corner. Insert side S2 lies 0 to 1.125e-5 outside wall 2 (y = 0), at 5.6e-6 rad. The block's faces carry accuracy 4e-5, so the coincidence reach is 4e-5.

**Truth.** V = 2.28657966, 8 faces. B's y = 0 facet is kept and S2 is out. The pin builds it: V = 2.286579660105402, A = 11.726311215189492. In effect the pin treats S2 and wall 2 as transversal, not coincident.

**Why scx refuses.** There are three layers; each shows only after the one before it is bypassed (temporary hacks, none kept).

1. **pcurve writer** (`scx-brep` `pcurve.rs`, `let re = reach(view.accuracy())`). The reach uses only the edge's accuracy, which is None for draft edge 12 (the insert's vertical corner line). That edge is 1.125e-5 off B face 11 (y = 0), so the writer refuses with `no_exact_pcurve`. The pin's `eval/pcurve.rs` `pcurves_within` accepts within the tolerance or the use's edge tolerance, whichever is larger, and the face tolerance counts. Widening `re` to the face accuracy moves the call to `failed classify_seeds`.
2. **classify** (`scx-boolean` `classify.rs`, the met/join loop). Draft edge 14, from (0, 0, 0.8) to (0.00015, -1.1e-5, 0.8), lies on wall 2 within reach. It is neither a cut nor next to an On piece, so it is not marked met. Seeds then reach one component as both In (the top) and Out (the S1 sliver). Marking an edge met when its midpoint classifies On to the other operand moves the call to `failed build`.
3. **build** (`build.rs` `edges()`, an edge with one fin). scx keeps A's near-coincident S2 piece instead of B's facet, so the sliver that closes the shell is dropped.

Making face-face coincidence resolution-only (`faceface.rs`, the pair's `reach`) changes nothing alone, and with layer 1 it still reaches `classify_seeds`. The On pieces come from point and edge-on-face tests that use the face accuracy, not from the face-pair overlap.

**Next.** After PT13 and PT18b land, port the pin's near-coincidence decision for planes (angle and gap, not reach alone) in faceface and classify, together with the layer 1 pcurve rule. Add a truth test against the closed-form volume above.

## PT10 and PT11b as built (12-02)

PT10 (the 6 `geom_run_out` and 4 `geom_tangent_end` refusals) and PT11b (the 7 rail-off-the-end-face refusals of
PT11's causes 1 and 2) are **Open with causes measured; no code change**. Every case was traced with throwaway
`eprintln` probes, and the far-rail re-end PT11b proposed was tried. It does what the pin's `tangent_end_rib` needs
(both rib ends on the fillet surface and the end surface), and the rib then builds, but no case lands better: each
fails later, in Insert or at the body's finish, because the support face's boundary has to move with the re-ended
rail. That is the pin's tangent-end corner topology (`make_nx1_corner_topology`, WR-600), which builds the vertex
where the rail crosses the seam, not a geometry step. The count files and instruction counts are unchanged.

### What the pin does at a tangent end

`calc_fillet_int_side_face` (p5.rs) builds the end rib with `tangent_end_rib` when one fillet vertex is a tangent
end. The function requires both rib ends on both surfaces (END_OFF_END_SURFACE otherwise), so the far end is the far
fillet vertex, which the corner topology has already placed on the (extended) end surface. Each section is a Newton
step on (section angle, end-face uv) (`tangent_end_rib_point`, 40 steps, 3x3 Cramer). The sections run from the
tangent end, with sigma interpolated as t or t^2 by contact order, and the stations double from 8 to 1024. scx's
`rib_march::between` already marches toward a tangent end (Sampled `RibTangentEnd`). So the missing piece is the
far vertex, not the march.

### PT11b: the far rail re-ended (tried, reverted)

For an exact round at a `Cut` end, one rail touching the end face (on it within reach, planes within
`NEAR_TANGENT`) and the other off it, the trial re-ended the far rail where its rigid closed form
(`closed::rigid`) crosses the end face's surface, by Newton on the signed distance. With it:

| case | far rail moved | before | after |
| --- | --- | --- | --- |
| `the_upright_round_runs_on_until_it_leaves_the_material` #r0.7, #r1, #r2 | +0.028, +0.05, +0.10 past its face's edge (0.26 to 1.39 mm off) | unsupported (rib) | failed `blend_trim` |
| `upright_runs_on_into_the_earlier_round#r3` | -0.018 (0.236 mm off) | unsupported (rib) | refused `blend_too_large` |
| `ladder_012_variable_round_runs_on_into_the_upright_round` | +2.2e-4 (0.013 mm off) | unsupported (rib) | unsupported `geom_rib_needs_general` |
| `1207-fillet-bar-top-edge-and-boss-arc-together#3` | no root within reach (2.47 mm off) | unsupported (rib) | unchanged |
| `16654-fillet-tube-joint-across-a-chamfer-crease-r1#16` | a net round (no closed-form rail) | unsupported (rib) | unchanged |

In the "leaves the material" shape, the rail's support face ends (its trace leaves at 0.85) before the rail meets
the earlier round's cylinder. The pin's result carries the rail past the face's edge onto the extended surface, so
Insert has to extend that support face (or add a face), and `blend_trim` refuses. In the "earlier round" shape, the
rail stops 0.018 short of where the trace left its face. Insert then has to trim the support face back at a point
the boundary does not hold. Neither is a geometry change.

### PT10 tangent end (4)

Turning `touching` (row `BL47d`) off as an experiment had these results:

- `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` builds Sampled.
- `1207-fillet-bar-top-edge-after-boss-arc-round#3` and `-r0-5#3` build, then fail at finish with
  `UseEndOffVertex`. Face 11, edge 28 is off vertex 19 by 0.082, 0.33, 0.65 and 1.31 mm, the gap growing with the
  refit's size. The tangent point lies inside the end face's seam edge, which is not split there.
- `report-peg-front-curvature-round-r2#3` stays refused (another cause).

Both 1207 rails' ends are on the end face, as are every-block's. So no geometric reading at the end separates the
case that builds from the two that fail, and lifting `touching` would land two cases worse. The gate stays.

### PT10 run-out (6)

Probes in `runout::crossing`:

- **1080 sloped basin, ×3** (chamfer ×2, fillet r0.5). The side function changes sign exactly at the vertex
  (t = 1), but the root's point is 0.21 to 1.0 mm off `e_k`. `e_k` is a degree-1, two-point NURBS, and inversion
  does not extend it, so the crossing on its line before `v` is not seen. This confirms BL35s's note: it needs the
  straight-NURBS crossing together with the rib that follows (a BL35s trial then refused it as `BL7n`).
- **16654 drum rim, cov oblique bar arc.** The side function has no sign change across the scan (from -1.21 to
  -0.046, and from -0.14 to -0.012): it approaches zero at the trace's end. The crossing of a curved `e_k` lies past
  where the trace stopped, so the trace has to run further before the scan can bracket it.
- **report peg front chamfer d1.** The root's point is 4.27 mm off a curved edge (the corner behind `BL35j`).

### Proposed rows

- **PT10b (run-out crossings):** read a straight (degree-1) NURBS `e_k` as its line in `runout::crossing`, and
  extend the run-out trace past the vertex until the scan brackets a curved edge's crossing. Together with the rib
  that follows (1080 ×3, drum, cov arc). The peg chamfer goes with `BL35j`.
- **PT11d (tangent-end corner topology):** port the pin's tangent-end corner topology (WR-600
  `make_nx1_corner_topology`) in Insert. That means splitting the end face's seam edge at the tangent point, and
  moving the far rail's support boundary to the re-ended rail (extended past the face, or trimmed back). Then add
  the far-rail re-end above in `geom::ready`. This lifts PT11b's 7 and PT10's 2 1207 tangent ends. It belongs to
  whoever holds Insert's corner work.

### Checks

No code change. The probes and the trial were reverted, and no count file changed.
## PT17 as built (12-02)

Builder PT17, branch `pt17`: 88 row PT17, the cliff join of rounds beyond `BL12`'s plane
case. `scx_blend`'s new private module `cliff` holds the rules; `corner` keeps the route.

**Built.** Two cliff shapes are now classified as built, beside `BL12`'s pinched step:

- **A tangent cliff** (`cliff::tangent`). A concave chain between a plane `S` and a wall `L`
  runs through a vertex where it touches one plane cliff `W` tangentially. At the vertex
  the chain is one closed edge (row `SE1g`'s shoulder, its rule moved here from `corner`)
  or two linked edges. `S` may be split there into two faces of one plane. Each run is cut
  by `W`, and the two cuts meet on `L`'s rail at the touching point.
- **Square cliffs** (`cliff::square`). Two linked concave lines between planes that share
  no face: a concave edge that runs on through a vertex where its notch turns to the other
  side. Each run ends on its own plane cliff `W_i`, which its line crosses squarely, and is
  cut there as at an end face. Rounds and chamfers both build.

The cut itself is unchanged: `geom`'s cliff end and `insert`'s cliff rib already built
these shapes once the corner let them through. One check in `insert` changed: a cliff's
`Cut` end no longer insists on three other edges at the vertex. A cliff corner reaches
insert only through its classifier, which already fixed its edges (two for a tangent
pair, three for `BL12` and `SE1g`, four for square cliffs).

No new Owed and no new tag: the builds are certified (`built truth` in the corpus).

**Corpus** (`fillets_count`, the 4 `BL12: blend_corner Join(Cliff)` cases):
- `12060-chamfer-circular-shoulder-between-tangent-walls`: built, truth (1673.057165).
- `cov-chamfer-concave-edge-through-up-down-joined-squares`: built, truth (6010).
- `12060-round-circular-shoulder-between-tangent-walls`: passes the corner and is refused
  by `BL16: blend_unrolled Concave` (88 PT7). The round's rail on the plate top, radius 5,
  runs off the 6-wide plate on both sides, so this is overflow, not the corner.
- `12034-round-loft-square-to-circle-circular-rim`: still `BL12`. Its "cliffs" are the
  loft's ruling edges, smooth at the rim and sharp below, and its walls are B-splines, so
  neither shape takes it. With the corner forced open (a probe, not kept) it lands on
  `BL7n: geom_rib_needs_general` (88 PT11).

**Pin functions** (rule `PT17`, partial):
- `blend::fillet_cliff_overflow::cut_fillet_at_open_end` → `scx_blend::cliff::square`. The
  pin cuts the fillet at an open end by the end face's plane and refuses a non-planar end
  face. scx cuts the run where the corner is cut, for the two shapes above.
- `blend::fillet_cliff_overflow::plane_of` → `scx_blend::cliff::tangent`. scx takes plane
  faces only; a planar B-spline cliff (a loft's side) is Open.

The pin reaches these cuts after its general cliff overflow: it runs the fillet on over the
supports' surfaces continued, then trims at creases. scx has no such general step. It keeps
the planar-only rule and builds the cut for named shapes.

**Decisions.**
1. *Classifier rules, not a second cut.*
   - For: the plane cliff's cut already built both shapes exactly. A probe with the corner
     forced open gave the corpus truth for the chamfer and the notch unchanged.
   - Against: each new shape needs its own rule, and the pin's single overflow step covers
     more.
   - Adversarial: "port the general overflow and trim at creases." That is row BL16/PT7's
     method and much larger; the named shapes are exact now and refuse the rest by `BL12`.
2. *`SE1g`'s closed shoulder moves into `cliff::tangent`.*
   - For: the closed edge and the linked pair are one shape (a chain touching `W`); one
     rule, no duplicate.
   - Against: an edit in `corner.rs` while PT6 and PT8 work there. It is a contiguous
     deletion of `closed_cliff` plus one changed call, away from the End and Turn arms.
   - Adversarial: "leave `closed_cliff` and add a twin for pairs." Two near copies of one
     rule, which the port rules forbid.
3. *Square only, for square cliffs.*
   - For: the corpus case and the tests are square. A slanted end plane cuts the same way
     in the pin, but scx has no truth test for it yet.
   - Against: a slanted turned notch stays refused.
   - Adversarial: "any transversal plane is the same cut." Probably true, but that is a
     claim with no test behind it; it is Open 2.
4. *Dropping the three-edge check for cliffs in `insert`.*
   - For: the check guarded topology the classifier now fixes per shape; keeping a count per
     shape in two places would drift.
   - Against: a future cliff rule that is too loose would no longer be caught there.
   - Adversarial: "pass the expected count from the classifier." The route carries no data
     today, and every cliff rule names its edges exactly.

**Truth tests** (`scx-blend/tests/cliff_joins.rs`). Volumes are by `scx_mass` at 1e-12 and
compared at 1e-9 relative:
- A boss `R = 3` on a `22 x 6 x 9` plate whose sides touch its foot. Both touch vertices
  classify as built. The equal chamfer `d` = 0.5, 0.75, 1 is cut by both walls:
  `V = 1188 + 153 pi + F(R + d) - F(R) - pi R^2 d`, with
  `F(r) = (2/3)(2 R r q + r^3 asin(R/r) - R^3 ln((r + q)/R))`, `q = sqrt(r^2 - R^2)` (the
  section disk clipped to `|y| <= R`, integrated over `z`). The result is sound and the
  same bytes twice. The round `r = 2` passes the corner and does not fail there.
- Six cubes of 10, the notch turned at `z = 0`. The corner is built. The chamfer
  `d` = 0.5, 1, 2 gives `6000 + 10 d^2`, and the round `r` = 0.5, 1, 2 gives
  `6000 + 20 r^2 (1 - pi/4)`.
- `cliff.rs` (`BL12`) and `closed_cliff.rs` (`SE1g`) pass unchanged.

**Counts.** `instructions:u` of the scx-blend test binaries, main then this branch, two runs each:

| binary | main | PT17 |
|---|---|---|
| `cliff` | 434.65M, 434.67M | 434.68M, 434.53M |
| `closed_cliff` | 4878.83M, 4878.84M | 4879.00M, 4879.78M |
| `cliff_joins` (new) | none | 1305.3M, 1305.8M |

No added work on the cases touched (under 0.02%, run noise); the classifier adds two face scans at a cliff join only.

**Open.**
1. The loft rim (`12034`): a cliff that is smooth at the vertex and sharp below it, with
   B-spline walls. After that, the rib needs PT11's general trace.
2. Square cliffs that are slanted, and tangent cliffs that are not planes (the pin refuses
   non-planar end faces too).
3. The tangent-cliff round past the plate (`12060` round) belongs to PT7's overflow.
## PT7 as built (12-02)

Builder PT7, branch `pt7`, on the 18 pin=built `BL16` unrolled refusals (fillets_count 7,
blend_replay_count 11). They split into six causes; the clear one (Cap 9) is built, one bucket
is not a gap, the rest are Open with causes measured.

- **Cap 9, blend_replay `neighbouring_unequal_chamfers_build_in_either_history_order`
  (`rev0`, fa/fd 00, 01, 10 at s 0.5, 1, 2): built, truth.** A distance chamfer asked after
  a narrower angle chamfer on the neighbouring edge: its rail on the side face meets the first
  chamfer's plane below that face's edge, so the crease trim's `line_cap` refused the cap
  (`Cap`). The pin's `TrimAtCreases` continues the sheet past its faces and trims it where it
  meets the body. scx now does the same in its crease-trim design (`crease.rs`): where a
  chord section's rail runs on past the end face, the region is cut square to the edge past
  the body's box (`Cut::past`), so the Boolean trims the flat sheet at the creases beyond the
  end face. Guards: every other edge at the vertex is convex (new `plan::convex`, over the
  existing `character`); not taken for a leave past a planar end face (row BL23's run-out keeps
  it); the Boolean's changed faces must be the edge's faces, the faces at its ends, the end
  face or a face across one of its edges (`ran_past`); a run-on whose region or Boolean does
  not finish, or that changes a face farther off, answers the `Cap` refusal it had before.
  Exact (plane cuts and the Boolean): no Owed, record tags 35 and 27 not taken. Truth is the
  test's closed form `neighbouring_volume` (second prism intersected with the remaining body).
- **Cap 1, 15437-fillet-round-ends-at-crease-beside-drafted-side#13: Open (PT7b).** Spiked:
  running a circular round on through the end face builds V = 458.876 against the truth
  459.949 (the round at a 3 degree crease ends on the plane through the crease vertex that
  holds the crease, the pin's open end). The run-on is therefore limited to chord sections;
  a circular round there stays refused by name. Port: the pin's open end on a plane through
  the crease (`exact_round` `open_end`).
- **Concave 3 (20421#12, cov-fillet-exact-cylinders-touching-at-a-point-r1#3,
  every-block-cylinder-tangent-concave-arc-r2-no-tangent-chain#3): Open (PT7c).** The crease
  trim takes only convex chains (`crease.rs`, `Concave`): a concave round's region adds
  material (a fill, a union), which the subtract-only design does not build.
- **Interacts 1 (12342-round-wall-and-ledge-edges-r5-refused#0): Open.** Two chains round both
  edges of the off face and meet over it; their two cut regions do not build the swallowed flat.
- **Blocked 2 (4782-fillet-bar-edge-wider-than-both-faces#3,
  5158-fillet-round-just-past-a-10mm-face#3): Open.** `insert.rs` `rolls()` keeps a roll
  blocked on its face refused on purpose: the region would run past both faces, which the trim
  does not certify. Not touched here.
- **Blocked 2, blend_replay `a_round_past_a_side_running_into_a_boss_rolls_onto_the_boss`
  `#r38_refused`, `#r40_refused`: not a gap.** The pin refuses both too (its test asserts
  `Error::TooLarge`: no ball fits, 86 r - 301 > 54^2), and the replay wants a refusal. scx
  refuses as `Blocked`; only the name differs. Recommend removing them from PT7's count.

### Checks

- blend_replay: the 9 `rev0` cases built truth; no other case changed (blessed, full suite).
- fillets: no change against main (15437 back to its `Cap` refusal). Main 9d8cb6f9 already
  lands two cases worse than fillets_count records, before this change and with it:
  1080-chamfer-sloped-basin-1-mm-rim-2-past-the-rim#3 and 1080-fillet-sloped-basin-1-mm-rim-r4#3
  (`unsupported blend_crease`, recorded `built truth`); left to the coordinator.
- scx-blend tests pass; clippy -p scx-blend --all-targets clean.
- Instructions (`instructions:u`, start-up subtracted, against 9d8cb6f9): blend replay
  (t_blend) +0.109% (+140M), which is the 9 cases now building; t_fillets +0.001% (+31.6M,
  15437 trying the run-on before its refusal); scx-blend test binaries flat (each within
  ±0.02%).

## PT40 as built (12-02)

PT34 already built PT40's geometry (`scx_planar::wire3d`: `find_planar_3d_profiles`, `round_corner`, `fillet_corner`,
`arc_from_3_points`; 88 PT34 as built). What it left Open was the constraint rewriting of the pin's
`fillet_drawn_lines`, which needed PT25's wire model. PT40 ports it as `scx_sketch::wire::fillet_lines` (new
`wire/fillet.rs`), over PT25's `WireSystem`, and adds the pin's untested `profiles3d` rows as truth tests. Source: the pin
only (`sketch/src/wire_fillet.rs`, `wire_solve.rs`, `profiles3d_tests.rs`).

### What the pin does and what scx keeps

- **`fillet_drawn_lines` -> `fillet_lines(sys, a, b, r, fixed_alike)`**, whole, in the pin's order: refuse one line
  twice, a curve that is not a line, a bad radius; find the shared end (within `MEET`, or joined by a Coincident; ends
  joined more than `ACCEPT` apart are `JoinedApart`); refuse a Tangent or Equal already holding the two lines; round the
  corner by `fillet_corner`; move the line ends, append the arc's three points and an `Arc` curve; drop the joint
  Coincident; if constraints held the corner points, add the kept corner point (a one-point curve) and rewrite them onto
  it; drop repeats; add a PointOnLine per line and the two Tangents; check every added constraint holds and the arc's
  radius is within `ACCEPT` of r. Refusals are typed (`FilletRefusal`, the geometry's as `Corner(CornerRefusal)`).
  The result is a new `WireSystem` and a `DrawnFillet` (arc, tangents, kept corner, moved constraints, and an old-to-new
  constraint index map so the caller can carry its own ids).
- **Left with the caller.** The pin's coordinate-space check (both lines in one space) and its linked-wire check read the
  app's record, which `WireSystem` does not hold; the app makes them before calling. The pin's Fix check compares the
  two Fix expressions; scx's Fix has no expressions, so the caller says whether two Fix constraints are alike through
  `fixed_alike(i, j)` (`FixedApart` otherwise).
- **`own_points`** -> a private `own_points(&WireKind)`. **`same_as`**: the kinds the rewriting can repeat (Coincident
  unordered, Fix, OnPlane, PointOnLine, PointOnCurve, Tangent). **`prune_wire_constraints`**: limited to what the
  rewriting can make degenerate, an own-point pair collapsed onto the kept point (Coincident, Distance, AxisDistance).
  The dedupe checks only the moved constraints against the list: O(moved x n) where the pin is O(n^2), same result.
- No new Owed: the corner is the closed form of PT34 (`r / tan(θ/2)` setback, centre on the bisector).

### Tests

- `wire/fillet_tests.rs`, 6 truths with closed forms: a square corner rounded by a quarter circle (ends, centre, r, sweep
  π/2, nothing moves on a solve); the same centre `corner + bisector r / sin(θ/2)` for 8 ways of drawing the lines; a
  corner held by a third line, a Fix and a Distance moves them to the kept point (the second joint deduped); two fixed
  ends become one fixed point and equal lines stay equal; every refusal by cause; a re-solve with a Radius and a moved far
  end keeps the tangency and r = 20.
- `scx-planar/tests/wire3d.rs`: 15 of the pin's 17 `profiles3d` tests not covered by PT34, as truths on plain inputs
  (areas from closed forms: inscribed 2n-gons, the parabola segment, the 345 quarter-point loop; the zigzag, skew and
  bent-leg rows by count).
- scx-sketch and scx-planar: 527 tests pass; xtask lint and clippy (all targets) clean.

### Cost against the pin

`instructions:u`, one core, start-up (a run of no test) subtracted, best of 3:

| Case | pin | scx | change |
|---|---|---|---|
| square corner fillet (`a_square_corner_is_rounded_by_a_quarter_circle_that_holds_as_built`) | 265k | 116k | -56% |
| 2112-segment loop (`planar_loop_of_over_two_thousand_segments_is_a_profile` / `a_loop_of_over_two_thousand_segments_is_a_profile`) | 212.4M | 444.1M | +109% |

The loop is PT34's code, measured here as its first large case: about 46% of scx's count is `boolean::pieces` merging
vertices through `Vertices::of`, a linear scan of every vertex so far (quadratic in the loop's vertices); 9% each in
`boolean::cut` and `cert::exact_pair`. A grid keyed at the zone, keeping the first vertex within it, would keep the result.

### Open

- The quadratic vertex merge in `scx_planar::boolean` (`Vertices::of`), shared with every region Boolean; proposed as a
  slow-down row (PT40b), not changed here.
- The space and linked-wire checks belong to the app record (no scx type holds them).

## PT12 as built (12-02)

**Gap.** Row PT12 counts 9 `pin=built` refusals in `fillets_count.txt`: setback `NotPlanar` 8 and `Section` 1, pointed at `k/blend/blend_setback/curved`.

**What the pin does at these corners.** Read against 80 BL61 as built: none of the `NotPlanar` rows still refused (1080's three rims, 851 arc-and-upright, 851 three-edges) goes through `blend_setback`. 851 arc-and-upright is the Nx2 two-fillet mitre (`fillet_geom` `calc_nx2_vert_fillet_x_fillet`), a torus round and a cylinder round sharing the cylinder notch wall, which neither `turn::plane_turn` (needs a shared plane), `turn::closes` (needs net runs) nor the side-face turn takes; 851 three-edges is a ball patch (the pin's `classify_setback` keeps three equal rounds as the NxN corner, BL64); the 1080 rims are the overflow (BL16) and the runout (BL35). So the row's pin pointer is mis-attributed for `NotPlanar`, and porting `blend_setback/curved` would lift none of them. Only the `Section` case (`cov-fillet-g2-oblique-three-edge-corner`) is the pin's setback fill, `fill_hole_to` at order 2 over Gⁿ rounds.

**Built (scx-blend).**
- `fill::corner_fill`: a setback corner with any Gⁿ (`Section::Smooth`) round is filled by BL14c's `setback_fill_g2` (each side the round's own Gⁿ section), every other by `setback_fill`. `insert::once_routed` calls it in place of `setback_fill`.
- `corner::away` and `setback::away`: a NURBS edge proved a line by `flat::line_of` gives its direction, as a line edge does (the Gⁿ round's edges on a block are NURBS lines).
- `corner::setback` (dispatch only, the rest in `turn.rs`): takes `budget` and `stop`; for a net face (`exact` None) it trims each rail by `turn::trim_net_to` (the rail's own foot of the section's end within `reach`, the rail's `v`-row pcurve kept over the shorter run) and makes the rib by `turn::rib_on_net` (the section's pcurve fitted on the round's net within the approximation tolerance, certified by `spline_pcurve`), where a closed-form round keeps `trim_rail` and `rib_on`.
- `insert` (`add_fill`): the fill's edge pcurves on a procedural round with no closed form are fitted on its exact net within the tolerance (`on_net_within`), as `against_rib` already fits a side's use.

No Sampled tier and no Owed tag: the fill is BL14c's (its continuity reported as built), the pcurves are certified fits. Tags 27 and 35 stay free.

**Pin function map.**
| pin | scx |
| --- | --- |
| `blend_setback` `fill_hole_to` (order 2) | `fill::setback_fill_g2` via `fill::corner_fill` |
| `blend_setback` rail trim at a set-back section | `corner::setback` → `turn::trim_net_to` (net rounds), `trim_rail` (closed forms) |
| section rib on the round | `turn::rib_on_net` (nets), `corner::rib_on` (closed forms) |
| `blend_setback/curved` `corner_quadrics`, `curved_least`, `along_edge`, `set_backs`, `spring_curve` | not ported: no corpus case reaches them (the NotPlanar rows are below) |
| `fillet_geom` `calc_nx2_vert_fillet_x_fillet` (851 arc-and-upright) | Open: BL61's `turn::net_mitre` with a cylinder shared support |
| NxN ball (851 three-edges) | Open: BL64 ball patch |
| overflow / runout (1080 rims) | Open: BL16, BL35 |

**Truth test.** `g2_corner_insert::a_g2_corner_is_filled_with_its_rail_ends_at_the_closed_form_setbacks`: three G2 (equal-area) r = 1 rounds at a 10 mm block corner: a sound solid, the check contract, one fill, a vertex within 1e-9 of each of the six closed-form rail ends ((8.5, 9, 10), (8.5, 10, 9), (9, 8.5, 10), (10, 8.5, 9), (9, 10, 8.5), (10, 9, 8.5): the 1.5 r setback along each edge and the round's foot 1 r off it), and a bit-equal repeat.

**Corpus.** fillets: `cov-fillet-g2-oblique-three-edge-corner#3` now passes the G2 fill, the rail trims and the ribs, then stops at the end cut of its drafted edge by the bottom face (the oblique plane cuts the G2 net past its trace end: `cut_pieces` gives no piece and the march declines), so it moves from setback Section to `unsupported BL7n: geom_rib_needs_general`, blessed so on purpose. The 8 NotPlanar rows are unchanged (above). blend_replay unchanged.

**Work counts.** `perf stat -e instructions:u`, `taskset -c 7`, main cd11451a against the branch (before merging main), two runs each, the difftest binary: fillets_corpus_progress 3,301,434,420,961 / 3,301,434,298,915 to 3,303,774,869,243 / 3,303,774,761,313 (+0.071%, +2.34G: the G2 corner now fills and trims before its BL7n refusal, and NURBS edges at setback corners try `line_of`; not split further); blend_replay_progress 128,770,102,523 / 128,770,091,410 to 128,770,001,845 / 128,769,992,826 (flat).

**Checks.** fmt, clippy `-p scx-blend --all-targets -D warnings`, full nextest scx-blend (344 passed before the merge), t_fillets unfiltered (once) and t_blend_replay unfiltered, only the g2-oblique line copied back from the bless (main's own count-file lag, three sloped-basin cases worse and two 22821 rows missing at cd11451a, left to main); after merging main: nextest scx-blend 351 passed, clippy, fmt, g2-oblique filtered.

**For / against.** For: the Gⁿ corner goes through the insert on BL14c's fill with certified pcurves, no new Owed; the row's NotPlanar cases are traced to the methods that build them. Against: `g2-oblique` moves from setback Section to `unsupported BL7n` (the oblique end plane cuts the G2 net past its trace end, a separate gap) and is blessed so on purpose; 8 NotPlanar rows stay refused. Open: the BL7n net end cut; re-scope NotPlanar to the mitre (cylinder shared support), ball and BL16/BL35 rows.

## PT15 as built (12-02)

Nothing built; this section re-scopes the row. The row points at the pin's setback graph
(`k/blend/blend_setback/graph.rs`, `certify.rs`, `convexity.rs`), but none of the
fillets_count "setback Crowded" rows that the pin builds reaches that logic or scx's own
Crowded classification:

- **What the label is.** `corner::classify` routes all of them Built: an End OnEndFace
  corner with three others, taken by BL14h's two-end-face cut (`two_end_faces`).
  `insert::once` renames the cut's Unsupported failure to
  `ViaSetback{End(OnEndFace), Crowded}`, so the count file says Crowded. classify's own
  Crowded paths (closed corner, End not two/free, the Turn and Meet fallbacks) are not hit.
- **What the pin's files are.** `graph.rs` is the pin's `sm_SbGraphG1`/`sm_SbFillFrom`:
  the G1 setback fill built as a graph over the corner axis, with `convexity.rs` giving the
  sector conditions and `certify.rs` a certificate for the convex fill (dual QP in `qp.rs`).
  `fill_hole` takes it for every G1 setback fill. It is a fill construction, not a crowding
  rule; scx fills the same holes with `n_sided_tangent` (BL14c). Porting it would change
  how fills are built, which is not what these refusals need.
- **The real causes.** Count rows: 9 pin=built, not 5, measured on main 1002c2d7 with a
  local debug patch.

| Case | Pin | scx cause under the rename |
|---|---|---|
| report-round-inside-corner-ending-on-coves#13, report-chamfer-inside-corner-ending-on-coves#13, 22821-round-concave-edge-ends-on-split-cove#2, 22821-chamfer-concave-edge-ends-on-split-cove#2 | built truth | `Unrolled{Leaves}`: at the ledge end a rail leaves tangentially onto a cove cylinder (t ≈ 0.004). The pin ends the round flush with the ledge end. `free_cap` does not apply: `corner::cap` returns None, because the supports' next edges at the vertex are cove arcs, not lines, so no plane cap closes the end |
| 4365-fillet-top-outline-chain-ending-at-boss#3, 4369-fillet-boss-base-arc-running-out-at-outer-wall#3 | built - | `Unrolled{Off}`, why Chain: overflow off a chained edge onto the boss (BL16) |
| 14755-round-between-cone-and-plane-chamfers#0 (truth), report-chamfer-slanted-side-into-upright-corner#17, report-drafted-peg-front-round-r2#3 | built | `Geom Crossing{edge, other}`: rails cross a neighbouring edge (RailsCross family) |

- **Tried and rejected.** Letting the crease trim (PT7/BL36c) run on two-end-face plans
  made 6 of these cases worse: the cove cases and 4369 became "BL16 blend_unrolled
  Concave", and 4365 stayed Crowded. It was a local measurement only and is not committed.

**Pin-function map.** Pin `blend_setback/graph.rs` (`sm_SbGraphG1`, `sm_SbFillFrom`),
`convexity.rs` and `certify.rs` correspond to scx `fill::setback_fill` via
`n_sided_tangent`, as a different construction: not ported, and not needed by any of the
rows. The pin's flush cove end corresponds to nothing in scx (Open). Its chained overflow
corresponds to scx `overflow::plan_overflow` Off (BL16, Open). Its rails-crossing corner
corresponds to scx `geom` Crossing (Open).

**Open, as three new rows.**

1. A flush cove-end cap: a curved cap along the next face where the supports' next edges
   are arcs (4 cases, all truth).
2. Chained Off overflow onto a boss (2).
3. Rail Crossing at an End corner (3).

The Crowded name for the BL14h fallback is a misnomer; the rename in `insert::once` should
carry the underlying cause. No counts were taken: there is no code change.

## PT40b as built (12-02)

A slow-down found by PT40's cost check: in the 2112-segment profile loop about 46% of scx's instructions were
`scx_planar::boolean::pieces` merging vertices through `Vertices::of`, which scanned every vertex so far (n^2 distance
tests). Shared by every region Boolean and `find_profiles`.

- **Change.** Past 64 vertices (`SCAN_LIMIT`) the vertices are also filed in a grid of square cells `2 tol` wide, and a
  point tests the vertices of the nine cells round its own, taking the lowest number found. The answer is the vertex
  the scan in order gives: a vertex within `tol` (as `dist` rounds it) is under half a cell away on each axis, and the
  cell quotient is rounded by under 2^-3 below `GRID_REACH` (2^50 cells). Coordinates past it or not finite, and a zone
  that is not a positive finite width, stay with the scan (vertices listed apart, always tested). Up to 64 vertices the
  scan is the old code unchanged.
- **Same results.** With a temporary assertion that the grid's answer equals the scan's on every call: nextest of
  scx-planar, scx-sketch, scx-blend and scx-offset (1117 passed) and the fillets and blend_replay progress difftests
  (count files unchanged) all passed. Without it: scx-planar and scx-sketch 527 passed, clippy --workspace clean.
- **Cost** (`instructions:u`, one core, start-up subtracted, best of 3, base and branch twice each back to back):

| Case | before | after | change | pin |
|---|---|---|---|---|
| 2112-segment loop | 444.1M | 276.9M | -37.7% | 212.4M (was 2.09x, now 1.30x) |
| wire3d tests, whole binary | 488.3M | 322.4M | -34.0% | |
| region_boolean tests, whole binary | 2065.5M | 1947.2M | -5.7% | |
| profiles tests, whole binary (start-up included) | 31.58M | 31.58M | flat | |
| flat square of line wires (small) | 323.3k | 323.9k | +0.2% | |
| bent edge crossing its neighbour (region Boolean) | 142.37M | 142.84-142.98M | +0.4% | |

  The last row stayed at +0.6M when a draft of the change had the grid never used (limit set to 10^6), so it is code
  layout, not the grid.
- **Open.** The loop's remaining excess over the pin: `boolean::cut` and `cert::exact_pair` (9% each before).

## PT40c as built (12-02)

The rest of the 2112-segment loop's excess over the pin. Profile on main 0b19b783: `boolean::cut` about 15% of the
loop's instructions in its own code, nearly all the all-pairs box test (n^2 for n pieces). `Nodes::add` about 11%,
`Vertices::of` 8.5% and `cert::exact_pair` 7.5% came next. The pin finds its crossing candidates through a uniform
grid over the boxes (`profiles.rs` `Grid`), not every pair.

- **Change.** `cut` takes its pairs from `near_pairs`. Past 64 atoms (`PAIR_SCAN_LIMIT`) `scx-algo`'s box tree gives
  the pairs, asked with the pad grown by 8 ulps of the largest coordinate. Every pair kept by `Bbox::apart`'s rounding
  is then also kept by the tree's, and each pair the tree gives is filtered by `apart` itself. The tree returns pairs
  ascending, the order the cuts are listed in and so the vertex numbers. Up to 64 atoms, or with a box or pad not
  finite, every pair is tested as before. `Vertices`' grid (PT40b) moves from a `BTreeMap` to a `HashMap` under the
  fixed hash, as the pin has it. It is only looked up, and only past 64 vertices.
- **Same results.** A temporary assertion checked that the tree's pairs equal the all-pairs list on every call, with
  the tree used at every size. These passed with it: nextest of scx-planar, scx-sketch, scx-blend and scx-offset
  (1121 passed), and the fillets and blend_replay progress difftests (count files unchanged). Without it,
  scx-planar and scx-sketch pass (525) and clippy --workspace is clean.
- **Cost** (`instructions:u`, one core, start-up subtracted, best of 3, base and branch twice each back to back):

| Case | main 0b19b783 | branch | change | pin |
|---|---|---|---|---|
| 2112-segment loop | 276.8M | 207.7M | -25.0% | 212.4M (was 1.30x, now 0.98x) |
| wire3d tests, whole binary | 322.4M | 252.3M | -21.7% | |
| region_boolean tests, whole binary | 1947.3M | 1897.6M | -2.6% | |
| profiles tests, whole binary (start-up included) | 31.57M | 31.53M | -0.1% | |
| flat square of line wires (small) | 323.9-324.4k | 324.2-324.8k | +0.1% | |
| bent edge crossing its neighbour (region Boolean) | 142.96M | 143.11M | +0.1% | |

  The tree used at every size cost the two small cases +1.4% and +1.7%, so 64 atoms is the cutoff.
- **Not taken.** `Nodes` (wire3d's 3-D merge grid) on the fixed-hash map took the loop to 195.0M (another -6%), but it
  hashes three words on each of 27 probes. That cost the small square +0.6%, so it stays on `BTreeMap`. A switch at a
  size like `Vertices`' would get the gain without the cost.

## PT40d as built (12-02)

The `Nodes` follow-up from PT40c's "Not taken". `Nodes` is wire3d's 3-D merge grid (`wire3d.rs`, in scx-planar).

- **Change.** The grid's cells are only looked up, never walked; the nodes' order and numbers are `pts`. Up to 64
  nodes (`SMALL_LIMIT`, `Vertices`' `SCAN_LIMIT`) an ordered `BTreeMap` holds the cells, as before. The add that
  would make the 65th node moves every cell into a `HashMap` under the fixed hash (`Cells::grow`), and the grid
  stays there.
- **Same results.** A temporary assertion ran a copy of the old all-`BTreeMap` grid beside the real one and checked
  every `add` returned the same index and the node lists were the same length, at every size. nextest of scx-planar,
  scx-sketch, scx-blend and scx-offset passed with it (1121 passed). The assertion is removed.
- **Cost** (`instructions:u`, one core, start-up subtracted, best of 3, main c2da4760 and branch back to back, twice):

| Case | main | branch | change |
|---|---|---|---|
| 2112-segment loop | 255.28M | 246.59M | -3.4% |
| wire3d tests, whole binary | 308.34M | 298.68M | -3.1% |
| region_boolean tests, whole binary | 2643.4M | 2643.4M | -0.0005% |
| profiles tests, whole binary | 41.41M | 41.41M | 0.0% |
| flat square of line wires (small) | 360.8k | 360.7-361.4k | within +-0.17% |
| bent edge crossing its neighbour (region Boolean) | 170.120M | 170.120M | 0.0% |

  The loop's figures are on this binary's own counts, not PT40c's (207.7M); only the ratios compare. The 3-4% is
  less than the all-hash 6% since the first 64 nodes stay on the ordered map.
- **Threshold.** 64 follows `Vertices`: below it a scan or a few ordered probes beat hashing three words on each of
  27 probes (the square is 4 nodes); past it the hash wins as the node count grows.

## PT7b as built (12-02)

Builder PT7b, branch `pt7b`, on PT7's open Cap case
15437-fillet-round-ends-at-crease-beside-drafted-side#13: built, truth.

- **What.** A circular round R2.6 ends at a 3 degree crease where the bottom changes plane; the
  end face (the flat bottom) lies 3 degrees off the round's own face, so the side face's rail
  crosses its plane far past the vertex and `line_cap` found a rail running on. PT7's run-on
  (square to the edge, past the body) missed the truth for a round (458.876 against 459.949),
  so a circular round there was refused `Cap`.
- **Built (`crease.rs` `crease_end`, called from `line_cap` for a circular round whose rail
  runs on).** The round ends on the plane through the vertex that holds the crease edge `c`
  (an edge at the vertex between the end face and one of the round's faces, crossed there by
  that face's rail) and is otherwise square to the edge: normal `d - (d.c) c`. One plane cut in
  the existing region-and-Boolean design, no new path. Not taken where that plane is the end
  face's own (normal parallel to the end face's): a rail running on there is not a shallow
  crease's, and the refusal stands (keeps `full_round`'s wall at r = 0.5 on its other path,
  10 faces). Exact (a plane cut): no Owed, tags 27 and 35 not taken.
- **Pin.** The pin's `exact_round` `open_end` takes only a plane square to the edge (1e-12),
  and `fillet_cliff_overflow` `section_end` cuts square to the edge's tangent at the vertex;
  the 15437 truth is the plane through the crease. Tried both: the square plane builds
  V = 459.906 (misses), the crease plane 459.949 (truth). Truth wins.
- **Truth test.** `overflow.rs`
  `a_round_ending_at_a_shallow_crease_ends_on_the_plane_through_it` replaces
  `a_round_ending_at_a_shallow_crease_is_refused_as_capless` on purpose: the same body (15437
  with y and z swapped) now builds, sound, to the case's closed form 467.508936903 -
  7.560028058, with the crease vertex kept. The old test proved the refusal by name, which this
  row lifts.

### Checks

- fillets: 15437 lifted to `built truth` (the only count-file change, blessed on the full
  suite); blend_replay unchanged.
- scx-blend tests pass; clippy -p scx-blend --all-targets clean; fmt clean.
- Instructions (`instructions:u`, start-up subtracted, against 2668fa94): t_fillets +0.009%
  (+305M, 15437 now building); the `overflow` test binary +4.1% (+107M, the converted test now
  builds the round and checks it); t_blend -0.001%; every other scx-blend test binary within
  ±0.03%.
## PT35 wrapped surfaces as built (12-02)

Row PT35's remainder. PT44 and PT44b had already built the NURBS half (`nurbs_health`), the
revolution and extrusion tests (`procedural_health`), the scx-check health pass and the volume
check (the pin's volume `assert_valid` is constructor refusals here, `BSplineVolume::new`).
What the pin still checked and scx did not: the wrapped surfaces of
`surface/surface/assert_valid/wrapped.rs` and the blend surface's B-spline test.

**Built** (`scx-surface` `health/procedural.rs`, new `health/crossing.rs`):
- Offset (`SmOffsetSurface::AssertValid`): the base surface tests (point, curve, 1, 4, 5, 6)
  run on the offset's net (`base_health`, split out of `nurbs_health` unchanged), then test 2,
  self-intersection, as `Flaw::SelfIntersecting { at }` holding the two parameters that meet.
  The pin runs a sampled global SSI of the surface with itself. Here a quadtree of domain
  boxes (to depth 6) works through box pairs: a pair is cleared when the boxes' enclosed
  images are more than twice the net's bound apart, or when the net is one to one over their
  hull (enclosed partials `J`, `A` the left inverse at the middle, row sums of `|I - A J|`
  below 1; the hull is taken across the seam of a closed side the short way round). Pairs
  left at the floor get a Gauss-Newton search for `S(p) = S(q)` at least a floor box apart.
  The first pass is the whole domain against itself; at most 4096 pairs, past which nothing
  is reported. Local folds stay the constructor's (`Offset::new`'s certified fold check).
- Surface in a volume (`SmSrfInVolume::AssertValid` test 0): the base surface's tests (NURBS
  or procedural, recursing). Test 1 (the volume) is the constructors'; tests 2 to 5 are owner
  and context links scx has no model of.
- Blend: `nurbs_health` on its net, as the pin checks blend surfaces by the B-spline test (the
  scx-check docs claimed this already; it was not wired).
- Verdicts stay `Sampled`, owed `Owed::SurfaceHealth` (tag 17); no new tag.

**Truths** (`health::procedural::tests`): a keyhole extrusion (arms 0.8 apart, bulb radius
well over 0.6) offset 0.6 inward is flagged `SelfIntersecting`, and its two parameters meet by
the offset's definition (`Procedural::point`, within 1e-2) on opposite arms; offset outward it
is healthy. A closed rounded-square loop offset by +-0.3 is healthy across its seam. A surface
in a volume (bend) over an extrusion whose generator runs along the extrusion carries
`TangentAlong`, and over the fair extrusion is healthy. The crossing search took 267 pairs to
the hit, 675 to clear the outward keyhole, 835 for the closed loop.

**Work counts.** `perf stat -e instructions:u`, `taskset` one core, `RAYON_NUM_THREADS=1`,
`--test-threads 1`, the release difftest binary, base cd11451a against the branch. A
side-channel print in the health pass (not committed) shows no procedural face reaches the
check in any corpus where check runs (fillets, blend replay, STEP replay, offset replay,
defeature replay): the new arms add no work there. The counts move by their own noise:
fillets_corpus_progress 3,330.5e9 / 3,391.0e9 against 3,326.5e9 / 3,396.3e9; offset_replay
37.67e9 / 37.54e9 against 37.48e9 / 36.04e9; blend_replay_progress 126.985e9 against
127.021e9; step_replay_count 553.186e9 against 553.188e9; defeature_replay_count 4.0041e9
against 4.0040e9. The rest of the difftest binary (574 tests) 13,895.85e9 against
13,895.36e9, and no procedural face reaches the check there either; whole suite 17,948.2e9
against 17,943.5e9 (-0.03%, noise). fillets_corpus_progress fails the same way on both (three sloped-basin
cases land worse than the count file at cd11451a, not this change).

**Open.** A blend face that reaches the check as `Definition::Blend` would now pay
`nurbs_health` on its net (linear in the net, plus `certify_monotone`'s capped refinement
where a control line turns back); no corpus has one yet. The crossing search is not outward
rounded and leaves floor pairs it cannot decide unreported, so it stays Sampled.

## PT67-70 as built (12-02)

Builder PT67, branch `pt67`: verify-first on the four surface rows, then the missing pieces of PT70 ported as
`scx_nurbs_surface::closure`.

**Verdicts.**
- PT67 (`query::seam_bound`, 961 LOC): **not ported, Open.** scx has no certified bound on a seam's normal angle
  (`scx_surface::gap` lists `seam_bound::seam_angle_*` as "not here yet", 74 §17), and `bodyq::continuity` is Unsupported on a
  NURBS face. Its only pin caller is the WR-613 corner-patch candidate certification (`nurbs::b_spline_surface_n_lib::p2`,
  `certified_within`/`seam_limit`, 2048 pieces), which scx-blend/scx-make do not have. Needs its own builder, home `scx_surface::gap`.
- PT68 (`DerivSurfDefinition::create_cross_section_curves`, 142 LOC): **replaced by scx design.** Its only caller is
  `Surface::create_blend_surface` (from `create_edge_edge_blend`), whose scx counterpart is `scx_make::section_blend`: the
  Hermite ends are held in the skin (`Edge::Held`) instead of one degree-2k+1 interpolant per sample (88 PT37 decision 1).
  The pin always passes end values, so its Taylor-extrapolation branch is dead.
- PT69 (`surface_drop_lib::{boundary_moves, clamped_sliver, knot_lines}`, 828 LOC): **covered by design.**
  `scx_surface::fit_pcurve` takes its uv from certified feet (`Surface::invert`, always in the domain), accepts each span
  only by the certified 3-D gap, refuses a curve off the surface (`OffSurface`) where the pin clamps, and refines knots so a
  C0 knot line is a corner of the fit. Two probes added (below).
- PT70 (`surface::surface` p1 `is_periodic`, p6 `calculate_continuities*`, p7 `base_is_closed`/`is_closed`, and kin):
  **partly duplicated, no public query.** The ledger mapped them to `scx_nurbs_surface::matching::measure`, which does not
  exist (wrong). scx had three private closure checks (`scx_surface::health::is_closed`, a sampled `base_is_closed` without
  the continuity read or short-arc filter; `scx_blend::unroll::closed_axis`, exact control rows; `scx_make::face_nurbs::closed_across`,
  control points in the zone) and nothing for periodicity, the seam join or knot-line continuity (`health`'s `Flaw::Crease`
  sees full-multiplicity knots and G1 only). Ported.

**What landed.** `scx_nurbs_surface::closure` (new): `join(a, b, angle) -> Option<Join>` (the pin's
`evaluate_curve_continuity` without G3: G0 by the scaled zero, a vanishing first derivative stops at C0, G1 by the
tangent angle, C1 by `ZONE_DEFAULT/10` scaled, G2 by Frenet curvature vectors, C2 needs C1 and G2 and the second
derivatives); `closure(s, axis, Tol) -> Closure` (`base_is_closed`: six iso lines at `(j+1)/7`, ends read by one-sided
jets, the seam the lesser join, the short-arc filter); `periodic(s, axis) -> Periodic` (`is_periodic` with the #18634
"wide" rule); `knot_joins(s, axis) -> KnotJoins` (`calculate_continuities_reached`: the other direction's breakpoints
sampled, degenerate iso lines skipped with the pin's halfway retry, one-sided jets at each interior knot, the herringbone
rescue at 1°). `Join { geometric, parametric: Order }` replaces the pin's integer continuity codes. Each answer carries
`Basis::Sampled { owed: Owed::SurfaceClosure }`, record tag 40 (`surface_closure`), pin method `surface::surface::base_is_closed`.

**Pin fn map.**
- `surface::surface::p7::base_is_closed -> scx_nurbs_surface::closure::closure (whole, less the continuity cache read)`
- `surface::surface::p7::Surface::is_closed -> scx_nurbs_surface::closure::closure (whole)`
- `surface::surface::p1::Surface::is_periodic -> scx_nurbs_surface::closure::periodic (whole)`
- `surface::surface::p6::Surface::calculate_continuities_reached -> scx_nurbs_surface::closure::knot_joins (whole)`
- `surface::surface::p6::Surface::calculate_continuities -> scx_nurbs_surface::closure::knot_joins (whole)`
- `surface::surface::p6::{continuity_memo_key, Surface::continuities}, p1::Surface::domain_with_continuity_from_cache -> replaced by no cache (a pure query)`
- `surface::surface::p1::{Surface, StepSurface}::domain_with_continuity{,_using} -> scx_nurbs_surface::closure::knot_joins (partial: the split at an order is the caller's)`
- `surface::surface::p8::Surface::find_knots_by_max_continuity -> scx_nurbs_surface::closure::knot_joins (partial)`
- `surface::surface::p6::Surface::create_natural_uv_trim_curves -> scx_nurbs_surface::closure::closure (partial: the closure read)`
- `geom::geom_utility::p2::evaluate_curve_continuity -> scx_nurbs_surface::closure::join (partial: no G3)`
- `scx_surface::health::is_closed` is a duplicate of `closure::closure` (kept: health's verdicts would move with the filter; Open 3)
- `surface::surface::p2::DerivSurfDefinition::create_cross_section_curves, p8::Surface::create_blend_surface -> replaced by scx_make::section_blend`
- `intersect::surface_drop_lib::{boundary_moves, clamped_sliver, knot_lines}::* -> replaced by scx_surface::fit_pcurve::fit_pcurve`
- `query::seam_bound::* -> not ported (PT67 Open)`

**Decisions.**
1. Join splits geometric and parametric orders. For: the pin's codes order G1 above C0 and C1 above G1 in one integer,
   which a caller has to decode; two `Order`s say it directly. Against: a different shape from the pin's ledger.
2. The short-arc filter always runs (the pin ran it only when the seam was above Discontinuous). For: a tiny closed
   loop and a tiny hairpin are told apart by the same rule in every case. Against: one extra mid-point read per line.
3. `periodic` on a partial with no direction (Unitize fails) is false; the pin gave true. For: no direction, no claim of
   periodicity. Against: a departure on a degenerate input.
4. The whole domain is used; a caller restricts the surface first. For: one query, no subdomain flag. Against: none seen.
5. Joins read from `jet::<2>` directly; no iso curves are built. For: no allocation of curves per sample. Against: none.

**Work counts.** No existing path calls the new module, so added work on every existing operation is 0 (nothing
changed outside `closure.rs`, the `Owed` variant, the record tag and two new tests). The queries' own cost:
`closure` 6 lines x (2 `jet::<2>` + 1 point) = 18 evaluations; `periodic` 6 lines x 2 `jet::<1>` (+ 1 point until the surface is found wide) = 12 to 18 evaluations;
`knot_joins` up to 5 lines x (interior knots x 2 one-sided jets) plus one control-row scan per line.

**Truth tests** (`scx-nurbs-surface/tests/closure.rs`, closed forms only): a rational cylinder closes round its axis
with seam G2/C1 and is open along it; it is periodic round its axis only; a plane patch is open and not periodic; a
narrow plane far from the origin is not periodic; a circle of radius 1e-10 closes within 1e-9 and a hairpin of the same
size does not; a crease strip is G0/C0; a speed jump on a flat strip G2/C0; a herringbone G1/C0; a cubic across a
single knot is C2; `join` on curve ends (apart, right angle, circle at double speed G2/C0, radii 1 and 1/2 G1/C1, the
same end TOP). PT69 probes (`scx-surface/tests/drop_truth.rs`): a line along a side of a NURBS patch keeps its uv in
the domain; a line leaving the patch, and one wholly beside it, are refused `OffSurface`, not clamped.

**Checks.** fmt; clippy `-p` scx-nurbs-surface scx-num scx-record scx-surface `--all-targets -D warnings` (clean); full nextest of those four crates: 1309 passed, 11 skipped; `xtask lint`: passed; `xtask sampled-ledger`: 30 sites, 54 cases; wasm32-wasip1 `--lib` tests of scx-num scx-algo scx-nurbs: 162, 246, 96 passed. No difftest: no compared code changed.

**Bugs.** The ledger's PT70 target `scx_nurbs_surface::matching::measure` named a function that does not exist (fixed, 13 rows).

**Open.** (1) PT67: a certified seam normal-angle bound in `scx_surface::gap`, with the corner-patch certification that uses it.
(2) G3 in `join`. (3) Move `scx_surface::health::is_closed`, `scx_blend::unroll::closed_axis` and
`scx_make::face_nurbs::closed_across` onto `closure` once their verdict changes are measured. (4) Certify `SurfaceClosure` from the ledger.

## PT67 seam bound as built (12-02)

Builder PT67s, branch `pt67s`: the pin's `query::seam_bound` (WR-613, 961 LOC) ported into `scx_surface::gap` as
`seam_angle(curve, over, [&NurbsSurface<3>; 2], Aim, &mut Budget, &Stop) -> Result<Bracket, GapError>`
(`gap/seam.rs`, re-exported from `scx_surface`). Supersedes the PT67 verdict above ("not ported, Open").

**What it brackets.** The largest acute normal angle (`min(θ, π − θ)`) between two NURBS sides along a seam curve, each
side read at its local nearest point to `C(t)` near a correspondence, as the pin. The pin's four facts are ported
whole: (1) the feet bound `ρ = 2G / σ` by Weyl about the midpoints, regrown at most 4 times, and (1b) the Krawczyk
narrowing to the nearest point (interior, domain edges, corners, at most 4 steps); (2) normal cones on parts cut at the
not-C1 knot lines (at most 16), `δ = 2 asin(D r / 2)`; (3) apex cones for a side collapsed to a point (32 parts along
the side, a strip `r |e| / κ` deep, the line of `S_st × S_t`); (4) the along-seam bound `f(m) + [−h, h] f'` plus each
side's `D ρ`, used alone where it is within the aim's reach. The station bracket is the pairs' least lower less the
`δ`s and their largest upper plus them; a pair whose sign is not proved gives `[0, π/2]`.

**scx shape.** The search is the gaps' `search` (a `Field` with stations and pieces), so the pin's fixed `SEAM_PARTS`
stations, `MAX_DEPTH`, `MAX_PIECES` and `WITHIN_*` become the caller's `Budget` and `Aim`: `Aim::Against(limit)` is
`seam_angle_within`, the bracket's lower end is `seam_angle_lower_bound`, `Aim::Width` is `seam_angle_enclosure`.
The correspondence is the certified nearest-point feet (`nurbs_invert::invert_in`) joined linearly per piece, the
curve-to-NURBS gap's own; the piece gap `G` is that gap's linear bound, extracted unchanged as `gap::nurbs::linear_gap`.
The partials over a box are `gap::nurbs::partials` (the hull over knot pieces with the C1 flag), not a second copy.
Any `Curve` kind (the pin required a B-spline). The arcsine and arctangent are `scx_num::fmath`'s, correctly rounded,
so one outward rounding replaces the pin's `ASIN_ROUNDING`. Boxes are clipped to the domain (the feet and the
correspondence are always in it), so the pin's slack term is always 0.

**Basis.** Every station and piece bracket is a proof: Certified, no `Owed`, no record tag (45 stays free).

**Differences from the pin (truth over pin).** (a) Fact 1 refuses a box crossing a torn knot line (multiplicity above
the degree); the Krawczyk steps, fact 4's normal derivatives and the feet term each check the C1 flag over their own
box. (b) The stations are the search's, not the pin's fixed `SEAM_PARTS`, so a narrow peak between fixed stations is
found. (c) A station's bracket has both ends (the pin's stations gave lower bounds only).

**Pin fn map.** `seam_angle_{enclosure,within,lower_bound} -> scx_surface::gap::seam_angle`; `stations,
stations_lower -> scx_surface::gap::search`; `prepare -> Seam::new + Side::new`; `partials_over, partials_hull_over ->
gap::nurbs::partials`; `station_lower -> <Seam as Field>::at + cones_bracket`; `piece_upper -> Seam::piece_upper`;
`cone_piece_upper -> cones_bracket`; the rest by name in `gap::seam`; `V3` helpers -> `Vec3<Ivl>`; `curve_b_spline`
duplicate (scx takes `&Curve`); `edge_seam_angle_enclosure` not needed (dead). 37 ledger rows `ported`.

**Truth tests** (`gap/seam/tests.rs`): the pin's own (two planes `atan(1e-3)` to 1e-9; the leaning sheet `atan(a + b)`
and over half `atan(a + b/4)`; turning together proved within `1.2 atan(e)` and not below `atan(e)(1 − 1e-6)`, with a
1/64 piece closed by fact 4 where the cones alone are wider than the limit; the triangular apex `atan(a)` within
`+1e-4`; the nearest box inside and on an edge; a right angle is `[0, π/2]`); a rational cylinder's two halves at both
seams, angle 0 proved under 1e-6; a kinked two-patch join `atan(0.3)` to 1e-8 and decided either side of it by 0.1%;
a G1 join of differently curving patches proved under 1e-6; the same sheet twice under 1e-9; a bad aim.

**Work counts.** One existing path changed: `CurveToNurbs::over` calls the extracted `linear_gap` (the same
operations). instructions:u (debug test binary, pinned core, before -> after): `circles_on_and_off_a_rational_sphere`
40,482,894,135 -> 40,485,761,980 (+0.007%), `a_nurbs_gap_is_the_same_each_call` 6,985,154,125 -> 6,985,437,956
(+0.004%), `a_line_over_a_bilinear_plane_patch_is_its_height` 45,333,410 -> 45,336,273 (+0.006%): one call frame per
piece, unoptimised. The query's own budget units: kinked join 57, G1 join under 1e-6 6,687, turning together 1,325.

**Caller: Open.** The pin's one caller is the WR-613 corner-patch candidate certification
(`nurbs::b_spline_surface_n_lib::p2::{certified_within, seam_limit}`), which scx does not have. Proposed home: a
face-sided corner-patch candidate pass in `scx_make::patch` / scx-blend corner fill when WR-547/613 is ported; second,
`bodyq::continuity` G1 on NURBS faces (Unsupported today; needs the oriented, not acute, angle). Ledger bug: the caller
rows `face_sided_patch`, `seam_limit`, `read_within`, `certified_within` are mis-mapped (not fixed here).

**Checks.** clippy `--workspace --all-targets -D warnings` clean; nextest `-p scx-surface` 665 passed, 3 skipped;
`xtask pin-ledger --check` passed. No difftest (no blend or make change); no wasm run (no scx-num or scx-algo change).

## PT67g'a as built (12-02)

Builder PT67g'a, branch `pt67ga`: the six `box_diff_cyl` rows now reach the corner the pin builds there, and are
refused by its name (`unsupported blend_concave_nxn`, was `blend_wrap_seam`). No case built, none worse, no tolerance
raised, no Owed.

**What the pin does.** One pass for every round: the fillet executive classifies each vertex
(`SmFilletCorner::Create`, `fillet_corner/p3.rs`) with all its rounds at once, and has no concave-first order. A vertex
whose every edge is rounded, three or more, with concave edge uses and not all chamfers, is `ConcaveNByN`; Ball and
Setback then decline the mixed one beside a curved face (PT67f, corrected), so it keeps `concave_nxn` topology and the
default corner patch. PT67g (stopped) showed the 3x2 corner is not it: that needs exactly two of three edges rounded.

**The route.** `corner::concave_nxn` is the pin's test on scx's plan (`Mixed` or `Meet { bend: None }`, no unblended
edge, three or more rounds, not all chords), and `CornerRoute::ConcaveNxN` its route. Where `off_section` proves BL32's
wrap cannot take a link (PT67f), the blend no longer refuses there: when every Mixed corner of the plan is the pin's
concave N x N corner, it blends all the rounds in one pass on the original body with those corners so routed (the pin's
flow); `refuse_corners` refuses them as `InsertError::ConcaveNxN` (Unsupported, `blend_concave_nxn`) until PT67g'b
builds the corner face. A Mixed corner of another kind keeps `blend_wrap_seam`. The wraps that build (BL32) are
untouched: the route is taken only past `off_section`.

**Not in scope.** The concave pass still runs before `off_section` reads its seams. Moving the choice into `classify`
would need the concave round's seam before the round is built; the check stays exact as it is.

## PT67g'b as built (12-02)

Builder PT67g'b, branch `pt67gb`: the concave N x N corner of three rounds (PT67g'a's route) is built. Five
`box_diff_cyl` rows move from `unsupported blend_concave_nxn` to built truth, with volumes within 2e-5 relative of the
pin (r0.1, step2 and source-file within 2e-7, r0.25 at 1.2e-6, r0.5 at 1.7e-5). r1.0 still refuses
`BL16:_blend_unrolled_Partway`, as before. `InsertError::ConcaveNxN` is gone. No case is worse, no tolerance was
raised, and nothing is Owed.

**Roles.** `mixed::concave_nxn::corner` finds the three face ends at the vertex. K is the round whose bend is the odd
one, and A and B are the two that share the top face T. Rail crossings cannot set the roles, because the T rails of A
and B cross past the vertex. fa and fb are where K's rails cross A's and B's on their shared faces. ta and tb are
their mates on the T rails. x is where the T rails' tangent lines meet.

**Sides.** The sides are the rounds' own ribs (`SidesFrom::Rib`). A and B are cylinder sections. On T the side is the
pin's `RailRailInterpolation` curve (`interpolate_endpts_and_tangents`), the parabola tb, x, ta. A straight line there
left the twists incompatible and cost up to 1.3e-4 in volume at r0.5. The pin takes K's side as a plane section of the
torus. Ours is a uv cubic on the torus whose end slopes make the second fundamental forms agree at fa and fb. This is
the condition for the four corner twists to be compatible. With it, the twists agree to 1e-14 and the face is an
exact-G1 Coons patch (`algebra::twists`, exact). No Sampled record or Owed 45 was needed. The interior is not the
pin's, so the volumes differ at the 1e-5 level above.

## PT67f as built (12-02)

Builder PT67f, branch `pt67f`: the six `box_diff_cyl` blend replay rows (PT67e) failed as a defect
(`differs failed blend_rib`); they are now refused by name (`unsupported blend_wrap_seam`). No case built, none worse,
no tolerance raised, no Owed.

**The cause.** The pocket's four opening corners are Mixed (two convex edges, one concave), so BL11 rounds the concave
half-circle first, then the convex edges on that body, and BL32 wraps the convex round around the arc the concave
round leaves on the top face. BL32 cuts the wrap's rib at each link vertex in the plane through it normal to the asked
chain. That is exact only where the concave round's other boundary at the vertex (its seam) lies in that plane: the
straight seam of a cylinder round in BL32's L-block. Here the concave round is a torus about the pocket axis and its seam
on the end wall is a circle of radius `2.5 - r` about that axis, in the wall's plane. At r = 0.5 the convex round's rail
on the end wall (y = 4.5) reaches the seam at z = -1.936, not at the link's plane z = -2, so the rib's end
(2.5, 4.5, -2.0) meets no rail end (`vertex_at` with no face, `InsertError::Rib`). Main then also ran the refit and the
Auto mitre retry.

**The refusal.** `off_section` (scx-blend `insert.rs`) runs on the concave pass's body before the convex pass is drawn:
at each end of a wrapped arc it takes the asked chain's tangent and reads the seam (the edge there that is neither
asked nor the arc) at its two ends and middle; a point farther than the resolution from the plane proves the seam
leaves it, and the blend answers `InsertError::WrapSeam { vertex }` (Unsupported, `blend_wrap_seam`). A seam that leaves
only between the points read is left to the pass as before, so no wrap that built can be refused.

**What the pin does there.** Not a wrap. *Corrected by PT67g (12-02): this paragraph first named the 3x2 corner,
which is wrong.* Every edge at the vertex is rounded, so the pin's `SmFilletCorner::Create` (`fillet_corner/p3.rs`)
takes its all-blended arm and, the vertex having concave edge uses, makes it `FilletCornerKind::ConcaveNByN`
(`ThreeByTwoMixed` needs exactly two blended edges of three). The session's later checks leave it there:
`classify_ball` refuses mixed convexity, and `classify_setback` refuses a mixed corner beside a curved face (the
cylinder). So the pin builds `concave_nxn` topology (`fillet_corner/topology/concave_nxn.rs`) and fills it with
`create_corner_patch_default_with`: the Coons corner (`create_corner_blend_on_faces`, `corner_blend_4`, WR-547 tangent
Coons, WR-613 face-sided patch; the goldens' certificates record 4 face sides for the `curve-sih` rows, 2 for
`source-file`, all enclosed), in the one pass that rounds every edge.

**Rows.**

| Row | Before (main d5efc5fa) | After |
|---|---|---|
| `curve-sih-r0.1` | differs failed blend_rib | unsupported blend_wrap_seam |
| `curve-sih-r0.25` | differs failed blend_rib | unsupported blend_wrap_seam |
| `curve-sih-r0.5` | differs failed blend_rib | unsupported blend_wrap_seam |
| `curve-sih-r1.0` | differs failed blend_rib | unsupported blend_wrap_seam |
| `curve-sih-step2` | differs failed blend_rib | unsupported blend_wrap_seam |
| `source-file` | differs failed blend_rib | unsupported blend_wrap_seam |

**Perf** (`instructions:u`, the replay binary run on each row alone, main against this branch): the refused rows cost
about 1% of main's failed ones, since main drew both passes, then ran the refit and the Auto mitre retry.

| Row | Main | PT67f |
|---|---|---|
| `curve-sih-r0.1` | 42.0 G | 0.31 G |
| `curve-sih-r0.25` | 49.6 G | 0.41 G |
| `curve-sih-r0.5` | 78.3 G | 0.34 G |
| `curve-sih-r1.0` | 139.6 G | 0.30 G |
| `curve-sih-step2` | 43.8 G | 0.43 G |
| `source-file` | 46.6 G | 0.59 G |

The BL32 wraps that build (`mixed_wrap`, 4 tests) add one tangent and three points per link: 2.35-2.52 G on main,
2.31-2.33 G here over two runs of ten, within the run-to-run spread.

**Proposed.** PT67g: the pin's 3x2 mixed corner there. *Superseded*: the corner is the pin's concave N x N one (above),
split as PT67g'a (the one-pass route to its classifier) and PT67g'b (its topology and patch).

**Checks.** blend replay (bless moved only the six lines, gated pass), fillets difftest unchanged, scx-blend nextest
(BL32 `mixed_wrap` passes), clippy `-p scx-blend --all-targets -D warnings`, fmt.

## PT67b as built (12-02)

Builder PT67b, branch `pt67b`: scope of the WR-613 corner-patch candidate certification, the one pin caller of
`scx_surface::seam_angle`. **Not built**: the pass has no input in scx. No code, no case moves, no added work.

**What the pin does.** `FilletCorner::create_corner_patch_default_with` (`blend/fillet_corner/p3.rs`), the fillet
executive's corner fallback where no analytic corner surface fits, marks the patch sides lying on a face of the body
(`face_sides`) and calls `create_corner_blend_on_faces`. For a four-sided bicubic patch with a surface on every side
(`corner_blend_4`), the patch that ships (the bar) is the mean-twist Coons patch made tangent to its sides by WR-547
(`make_coons_patch_tangent_to_sides`, with `coons_side_*`, `project_coons_side_rows`, `refine_to_spans`). WR-613 then
builds the face-sided patch (`create_coons_srf` giving each face/blend corner the blend side's twist,
`face_side_twist`) and `face_sided_patch` takes a candidate only where it is proved no worse than the bar:
`seam_limit` is the bar's largest proved lower bound over the sides (`seam_angle_lower_bound`), capped at the seam
check's tangent angle; candidates are the face-sided patch, then refined to 8, 16, 32 and 64 spans with 0 to 3
corner-span halvings (`grade_corner_spans`) and side rows projected; each must read within the limit at every
station (`coons_side_seams`, `read_within`) and be proved within it over each whole side (`certified_within`,
`seam_angle_within`, 2048 pieces a side). Any error but unported or cancelled keeps the bar bit for bit
(`face_sided_or_bar`, `keep_bar_on_error`).

**Which cases reach it.** Only the goldens unit `blend.fillet_executive_p3`: the merge of #18640 re-blessed that file
alone (no `kernel_cases` or corpus expectation changed). 24 rows have corner-patch sides on plane faces; the face-sided
patch is taken on the six `box_diff_cyl` all-edges rows (`curve-sih-…-r0.1`, `-r0.25`, `-r0.5`, `-r1.0`, `-step2`,
`source-file-box_diff_cyl-all-edges`). `corner3x2` (12) and `stubs3` (5) have a side with no surface and never try it;
`stubs4-Heart` does not close its proof. None of these rows is in scx's difftest corpus (no fillets, blend replay or
Boolean count row names them), so there is no pin=built against scx status to report. The WR-613 trigger itself
(`report-fillet-concave-arc-and-front-top-edge-together*`, the 3x2 mixed corner) is pin=refused, scx refused
(`blend_rails_cross`), equal.

**Why it is not built here.** The pass selects between the WR-547 bar and the face-sided patch, and scx builds
neither. Its corners are closed forms (ball, mitre, suitcase, swept turn), the Mixed corner (`scx_blend::mixed`), and
the vertex blend's fill (`scx_blend::fill` on `scx_make::n_sided_tangent`): n four-sided faces round a centre, G1 to a
plane or cylinder neighbour by projecting each corner's twist onto that neighbour (the WR-613 crossing cannot arise),
with each outer join bounded by `OuterJoin`. That is not the pin's one bicubic patch. The ledger row
`make_coons_patch_tangent_to_sides -> scx_make::patch::coons::coons` was wrong: `coons` is the plain G0 Coons patch,
with no side tangency. Porting the pass alone would leave it with no caller, as `seam_angle` already is.

**Proposed split.**
- PT67c: the pin's four-sided corner patch tangent to its sides, `scx_make::patch` on the existing bicubically
  blended Coons (`hermite`): cross derivatives from the side surfaces, the corner twist rule (mean, or the blend side's
  at a face/blend corner, WR-613's `face_side_twist`), WR-547's side tangency and row projection. Sampled under a new
  Owed (next free tag 45) for its interior tangency. About 1,200 pin LOC (p2 2316-3480 plus `create_coons_srf`'s twist).
- PT67d: the WR-613 candidate pass on PT67c (`face_sided_patch`, `seam_limit`, `read_within`, `certified_within`,
  `coons_side_{seams,within,lower_bounds}`, `grade_corner_spans`; about 300 pin LOC), certifying with
  `seam_angle(…, Aim::Against(limit), …)` and the bracket's lower end for the bar. The selection is proved, so it adds no Owed.
- PT67e: a caller, verify first. Run the six `box_diff_cyl` rows through scx (add them as blend replay rows) and the
  five pin=built `setback NotPlanar` fillets rows (851 ×2, 1080 ×3), then decide whether a Coons corner fallback in
  scx-blend beside the vertex fill is the right home. Without that, PT67c and PT67d lift no case.

**Ledger.** 11 rows are not-ported under PT67 with no target: `face_sided_patch`, `seam_limit`, `read_within`,
`certified_within` (already), plus `coons_side_seams`, `coons_side_within`, `coons_side_lower_bounds`,
`face_sided_or_bar`, `keep_bar_on_error`, `grade_corner_spans` (were duplicate or replaced, mis-mapped) and
`make_coons_patch_tangent_to_sides` (was ported to `coons`). WR-547's helpers (`coons_side_normal` … `coons_side_angle`,
`project_coons_side_rows`, `refine_to_spans`) still read duplicate or replaced; they belong to PT67c and are left for it.

**Checks.** `xtask pin-ledger --check` passed. No code, so no clippy, nextest or difftest run.

## PT10b as built (12-02)

Two of the five targets lift: `16654-fillet-drum-rim-beside-a-boss-flush-with-its-top-r0-5#12` builds Sampled
(owed `RibTrace`) and `cov-fillet-arc-edge-on-an-oblique-cut-of-a-bar#3` builds (the pin's side has no truth for
either). The 1080 ×3 stay refused (Open, below).

### What was built

- **The trace runs on to a curved edge's crossing** (`runout::run_on`, `trace::trace_links`). After a run is
  traced, each open end whose rail ran out at a run-out corner (the two other edges each between a support and one
  end face, as `runout::end_face` reads it) is checked. Where the rail's signed side `g` from its support's edge
  `e_k` falls toward zero from the vertex to where the trace stopped, keeps its sign from as far inside the vertex,
  and the secant puts the crossing no further on than the trace already ran past the vertex, the run is traced
  again with that end's limit moved out: twice the secant's step, and at least as far again as it ran (at most 3
  rounds, never past an arc's closing extension). The pin's run-out rail runs to its crossing with the extended
  edge use (`calc_rail_int_extended_edgeuse`). The secant bound keeps near-straight turns, where `g` barely falls,
  out of it (`near_straight` tests).
- **A rail touching its edge** (`runout::crossing`). A scan whose `|g|` falls to a least value inside it and rises
  again without changing sign ends the rail at that least (golden section on `|g|`), kept by the same reach check
  as a crossing. The drum's rail touches its edge this way.

### The 1080 sloped basin (Open)

Reading the degree-1, two-point NURBS `e_k` as its line finds the crossing (at the vertex, on the line 0.21 to
1.0 mm before the edge), but the rib then refuses: the end face is a NURBS plane whose surface box ends before
the run-out rail's end, so the cut has no piece (`geom_rib_needs_general`), and the marched rib fails too
(`geom_rib_trace`, at up to 66 times the work of the refusal it replaced: r0.5 0.20 G to 13.1 G). Putting the end face
on its plane first (row BL60's `flatten`, tried with the end face alone and with all three faces) fails in the
replace: the section of edge 22 at the basin's corner is `Unresolved` (PT8's open sloped-basin flatten). The
straight read was taken out, since it lifts nothing alone. These need a rib cut on the end face's extended
surface (the pin's extended edge use and surface), proposed as PT10c.

### Counts and checks

`instructions:u`, filtered runs on one pinned core (raw, each including the 0.235 G empty-filter run), main
2dc16f25 against the branch; the pin by the recorder (`scx-pin-record`, `record fillets --all`, the same filter,
pinned), less its own empty-filter run (0.234 G):

| case | main | branch | pin |
| --- | --- | --- | --- |
| chamfer-slot 0-2-fits (#13, #25; #25 now built) | 3.393 G | 4.944 G | 2.011 G |
| 1207 concave arc (Sampled, now truth) | 1.319 G | 7.277 G | 0.764 G |
| every-block crease concave arc r2 (Sampled, now truth) | 1.219 G | 6.198 G | 0.451 G |
| 15505 end caps ×2 (Sampled, now certified) | 3.515 G | 3.602 G | 7.921 G |
| cov-junction tilt-40 (refused, now before the cut) | 16.125 G | 16.124 G | 0.772 G |
| 1080 chamfer as wide / half, fillet r0.5 | 0.544 / 0.442 / 1.305 G | 0.544 / 0.441 / 1.305 G | 1.133 / 1.127 / 1.226 G |
| 1080 chamfer 2 past, chamfer-slot 0-4 (untouched) | 2.886 / 0.342 G | 2.885 / 0.342 G | 1.689 / 1.982 G |
| whole fillets corpus | 3341.98 G | 3361.28 G (+0.58%) | |

Where the concave arcs' cost goes, by stage (the harness stopped after the op, after the volume, and whole; less
the empty run):

| case | op main / branch / pin | op + volume main / branch / pin | checks (contract, forward) main / branch |
| --- | --- | --- | --- |
| 1207 concave arc | 0.211 / 0.369 / 0.490 G | 0.386 / 1.462 / 0.764 G | 0.699 / 5.577 G |
| every-block concave arc r2 | 0.272 / 0.402 / 0.207 G | 0.406 / 1.203 / 0.451 G | 0.579 / 4.759 G |

The op is not where the 5 times go: 1207's certified cut is cheaper than the pin's op, every-block's 1.9 times it
(0.13 G over main's march). The cost is in measuring and checking the result. The certified rib is the general
intersector's cubic Hermite branch, its spans sized to the coincidence (`κ³h⁴/384` within an eighth of it): 5934
and 7106 spans on 1207 against the march's 530 linear ones. That is the same density as any certified general cut
already on main (926's top edge on the boss wall: 4927 spans). The volume and the contract walk every span.
Cutting the traced piece down to the rib's span between the rail ends drops a quarter of the spans but only 0.3%
of the cost, so it is not kept. Lowering the cost means fewer certified spans out of the general intersector
(`scx-ssi`), not a change here, so it is Open. Tilt-40's refusal is decided before the cut and now costs what it
did on main.

Full fillets corpus and blend replay land no case worse. The five changed fillets rows are re-blessed: four lifts,
and tilt-40's new name.

### Open

**Truths** (`crates/scx-blend/tests/separate_ends.rs`; no corpus case reaches this, so they
come from the pin's post_foot tests and closed forms):
- **Through-cut corner.** Round 2 and chamfer 5 at a post foot beside a through cut, in both
  orders, stop at the cut corner (vertex at height 4+s, distinct upright edges).
- **Past the rim.** An ask of 6 past a rim of 5 is `TooLarge { fits: 5 }`, and 5 builds to
  12,900 + 20·area(5).
- **Boss in the sweep.** A boss across the sweep at asks 4.75 and over refuses, and is never
  named `TooLarge`. A boss off the sweep gives `TooLarge 5` at 6. Every other ask builds to
  12,904 + 20·area.
- **Two corners.** Two corners with rims 5 and 3 name `TooLarge 3` at the second, and 3
  builds to 15,840 + 40·area(3). A second test stops at both corners in one call.
- **No opening.** Without an opening the mitre stays: 13,000 + 20·area(1) + the mitre (1/3
  for the chamfer, 5/3 − π/2 for the round).
- Here area(s) is (1 − π/4)s² for a round and s²/2 for a chamfer.
- No test removed. `runs_on` has no test (an untested branch, as in the pin).

**Work counts.** `perf stat -e instructions:u` (core counter), `taskset` one core, `RAYON_NUM_THREADS=1`,
`--test-threads 1`, release difftest binary, base 8157cf68 against the branch.
- fillets_corpus_progress: 3,228.291e9 against 3,228.286e9.
- blend_replay_progress: 122.472e9 against 122.477e9 (+0.004%, noise).
- Both pass on both binaries, no case is worse, and the count files are unchanged. The new
  sweep runs only for Apart corners, and no corpus case has one.

**Open.**
- The corridor over curved faces, trimmed spans and rail ends (the pin's `placed`, `trim`
  and spline/uv helpers). scx answers such a face Unproven: the round builds and no fit is
  named. A curved obstruction across a sweep is therefore not refused (ledger rows
  `not-ported`, PT36).
- Curved support edges count as "runs on".

## PT15b as built (12-02)

This is a partial build. It types the BL14h relabel and measures the four cove ends. The
cove-end cut itself is Open.

**Built: the relabel carries its cause.** `insert::once` used to rename any Unsupported
answer of a pass with a two-end-face corner (row BL14h) to
`ViaSetback{End(OnEndFace), Crowded}`. It now answers `InsertError::EndFaces{vertex,
cause}`, keeping the pass's own refusal as `cause`. Its kind is the cause's, and its name
is `blend_end_faces`, row BL14h. The fillets and replay landings (`landed`) read through
to the cause, so the count file names the real refusal. Renamed lines (11, `setback ... Crowded` before, the cut's own cause now, so they move from `setback` to `unsupported` in the rank): the four cove ends (report round/chamfer inside-corner-ending-on-coves#13, 22821 round/chamfer #2) as `BL16: blend_unrolled Partway`; 4365#3 and 4369#3 as `BL16: blend_unrolled Chain`; 14755#0, 22151-r2#5, report-chamfer-slanted-side-into-upright-corner#17, report-drafted-peg-front-round-r2#3 and report-drafted-peg-front-and-concave-rounds-together-r2#5 as `geom_crossing`. No other line changed; blend_replay_count is unchanged. Instructions (main fd5a3f3f / branch, two runs each): fillets 3,313,317,162,549 and 3,313,317,213,010 / 3,313,337,656,536 and 3,313,337,655,380 (+20.5M, +0.0006%, the boxed cause and its formatting); replay 128,894,030,069 and 128,894,030,616 / 128,894,164,442 and 128,894,150,899 (+0.0001%).

**Measured: what the cove ends are.** The traced leaves on main fd5a3f3f, with a local
debug patch:

- **report-round/chamfer-inside-corner-ending-on-coves#13.** At both ends:
  - rail 0 (ledge) leaves onto the base cove B exactly at the vertex, and B holds the
    vertex;
  - rail 1 (upright, z = 30) leaves onto the upright's front plane F, which does not hold
    the vertex. At the −y end it leaves at t = 0.0036, before the vertex; at the +y end at
    t = 1.0036, running on past it.
  - F is G1 to the upright cove U along z = 29.96.
  - B and U are one cylinder (axis x, r 5) split along z = 29: the vertex has 3 others.
    `two_end_faces` gives [B, U].
- **22821 round/chamfer #2.** The same, with the rails swapped (upright rail onto F at
  z = 30.24; chamfer rail onto B at z = 28.12). The cut crosses B, U and F.
- **No plane cap fits.** `corner::cap` returns None. At the −y end the upright's cove arc
  leans back over the round (cos −0.19). A cap there would cut it.
- **Why the volume is exact.** The two coves are one cylinder shifted by exactly 25.8 in y,
  so every (x, z) section of the end region is 25.8 long. That is why the truth (V =
  20129.536727384346, the pin's 20129.536727384377) holds: the round runs to the coves.
  It is not capped square.

**The pin's path.** The pin's NByOne end (`fillet_corner/topology/nx1_end.rs`,
`finish_nx1_end`, SmFilletCorner.cpp 6177–6443):

- No face holds both side edges (`face_by_two_edgeuses` is None: B ≠ U), so the end face
  is multi-neighbour.
- One end face's surface is extended, CInfinity at a tangent side (WR-600). Its cap edges
  are `OnExtendEdge`.
- The rib (`FilletXSideFace`) is the round cut by that one extended surface: the cove
  cylinder, which B and U share.
- `Nx1GapCheck` runs the gap checks of a multi-neighbour end face.
- The pin's result has 15 faces from 16 input faces plus the round. That fits B and U
  merged at each end.
- The pin's cut by the extended cylinder alone differs from F by at most 1.6e-4 mm where
  rail 1 lies on F. The volume cannot tell the two apart, so the pin is lenient there.

**Pin-function map.**

| Pin | scx |
|---|---|
| `make_nx1_corner_topology`/`finish_nx1_end`, multi-neighbour end face | not ported (Open); nearest is `geom::round_cuts`/`FaceEnd::Cuts` (BL14h/j, x at the vertex) |
| `find_surface_extension_dist_at_corner` | none needed: scx's cuts extend the face to the rib (`OnFace::Extended`, BL62) |
| `Nx1GapCheck` (vertex, side-edge, extended-surface coincidence) | not ported |

**Open: the scx shape for the port.**

- An End OnEndFace whose end faces are a G1 chain from the vertex is one path, extending
  BL14h's Cuts. Here the chain is B and U (same surface) and then F (tangent to U).
- The plan takes a leave onto a face of that chain as an end leave, not
  `Overflow::Leaves`.
- `round_cuts` cuts the round by each face's surface between the chain's edges, extended
  past the vertex. Here x = U|F does not end at the vertex.
- The insert extends each face over its piece, removes the side edge that the round
  covers (the upright|U arc), and runs U|F on to its crossing.
- scx keeps F exact, so it cuts by U then F, not by the cylinder alone.
- This is about three steps (plan, geom, insert) of new topology. It did not fit this
  window.
## PT36b as built (12-02)

Row PT36b closes the PT36 Open item: the corridor over curved faces, trimmed spans and rail
ends (the pin's `corridor/placed.rs`, `corridor/placed/levels.rs`, `corridor/trim.rs` and the
spline, uv and rail-end helpers in `corridor.rs`).

**Built** (`scx-blend` `free_cap.rs`):
- `free_cap::Frame`, the sweep's affine frame: coordinates by Cramer's rule, the pin's span
  rules (`crosses`), and `holds`, which is true for a point strictly inside the sweep.
- `Frame::face`, which decides any face over uv cells. It starts from the face's uv box and
  works through a stack of cells (budget 1024):
  - a cell that `Face::side_of_cell` puts outside the face is dropped;
  - so is a cell whose certified `Surface::box_over`, grown by tolerance plus the face's
    accuracy, misses the sweep;
  - a cell whose middle is inside the face (`contains_uv`) and whose point lies strictly
    inside the sweep is a witness, so the face is Obstructed;
  - any other cell is halved along its longer side.
  - Running out of budget, a cell that cannot be split, or a surface with no box answers
    Unproven.
- `sweep` keeps the PT36 path for plane faces with line edges (vertex extents and the end
  face exemption), and sends every other face in the box to `Frame::face`. Planar vertex
  extents are now only a prefilter. A face whose extents cross is decided by its cells and
  is Obstructed only with a witness; PT36 called it Obstructed from the extents alone.
- `two_caps` builds a corner only when every sweep is Clear. An Unproven sweep refuses, as
  the pin's Unproven corridor becomes NotApplicable (not separated ends). scx has no ordinary
  end construction to fall back on. Before this change an Unproven sweep built.
- `runs_on`, as the pin's `rotated_support_stops`:
  - any continuation that is not a line runs on;
  - a line continuation runs on unless its far end departs sideways by more than twice the
    tolerance;
  - the PT36 test that it points forward (`dot > 0`) is gone.

**The verdict is exact.** Clear needs certified boxes or a certified `side_of_cell` for every
cell. Obstructed needs a witness point strictly inside the sweep. No Owed tag is claimed.

**Truth over pin.** The pin never answers Obstructed for a curved face: a curved face whose
box reaches an arm is Unproven, and the corner falls back to an ordinary end. scx proves it
either way. A curved obstruction refuses as a planar one does, and a curved face whose box
reaches the sweep but whose surface does not builds. The pin would leave both unproven.

**Truths** (`crates/scx-blend/tests/separate_ends.rs`):
- **Rim that runs on.** A line x = 13 imprinted on the opening's wall splits the rim at
  (13, 10, 4), and the next edge runs on collinear to x = 15. At an ask of 6, round and
  chamfer never name `TooLarge 3`. With `runs_on` forced to "stops", it names 3 and the test
  fails.
- **Cylinder boss across the sweep.** An upright cylinder of radius 0.5 at (11, 5) on the
  floor, z from 4 to 6. At asks 4.75 and 6, round and chamfer refuse and never name
  `TooLarge`. At 0.25 the sweep is clear and the corner builds to 12,900 + π/2 + 20·area(0.25).
- **Curved face beside the sweep.** A cylinder of radius 1 along y over 2..8 with its axis at
  x = 12.8, z = 6.8, held on a block x in [12.5, 13.1], z in [4, 6.8]. Its box reaches the
  size-2 sweep past the sweep's corner (12, 6), but the circle passes that corner at
  0.8·√2 > 1. Round and chamfer at 2 build to 12,900 + 6π + 0.6·6·2.8 − 6(a√(1−a²) + asin a)
  + 20·area(2), with a = 0.3. If `Frame::face` gives up at once, it refuses and the test
  fails.
- No test removed.

**Work counts.** `perf stat -e instructions:u` (core counter), `taskset` one core,
`RAYON_NUM_THREADS=1`, `--test-threads 1`, release difftest binary, base 3543461b against the
branch.
- fillets_corpus_progress: 3,255.453e9 against 3,255.450e9.
- blend_replay_progress: 123.263e9 against 123.263e9.
- Both pass on both binaries, no case is worse, and the count files are unchanged. The cells
  run only for Apart corners whose sweep box a non-planar face reaches, and no corpus case
  has one.

**Open.**
- A curved face that only touches the sweep's boundary (tangent, or within tolerance)
  cannot be split down to a decided cell, so it answers Unproven and refuses.
- `resolved_vertex` stays not-ported (scx is tolerance based).
## PT18b as built (12-02)

Task: the two Boolean calls PT18 left refused (88 PT18 as built, Open). Branch `pt18b`. One of the two now builds; the other is traced to the pin's coincidence test and stays refused.

| call | was | now |
|---|---|---|
| `fillets/20421-round-ending-on-a-side-a-hair-inside-its-cylinders-tangent-plane#8` (booleans corpus) | unsupported non_manifold | built pin |
| `booleans/21687-insert-intersect-chamfered-block-corner#7` | unsupported no_exact_pcurve | same (open) |

**20421#8, built: the cap circle's piece in the box bottom reaches the corner the merge holds.** The cylinder (r 12.5) stands on the box's bottom plane, and the box's side `y = -12.4999999` cuts the cap circle a hair inside its tangent. The circle runs within reach of that side's bottom edge from the box corner `(0, -12.5)` to where it re-enters the side at `x = 1.58e-3` (`t = 4.09942`). Stage 2's window of the circle in the box bottom opens there, but the corner the merge holds is at `t = 4.09929`, 1.58e-3 along the circle, past the 1e-5 reach. Two things went wrong in `lying`:
- the corner was not kept as a cut;
- a period-shifted cut at `t = 0.9577` was kept as the span's far end, because its point is the far end's point. This cut the open piece `[lo, 2pi]` short into a closed piece `[0.9577, 2pi]`, which was judged and dropped, leaving the arc with 3 fins.

PT18 read this as the slit check running before the coplanar merge. The pin's order is that: `remove_slit_loops_where_solids_touch` runs after `MergeCoincidentSurfaces` has imprinted every edge of one coincident face on the other. In scx the same edges come from the face-face stage, so the port is there:
- `lying`: a cut past an end of the span counts as that end only if the curve stays within reach of it between them (eight samples). A closed curve's point a period away is at the same place but is not the same end, and its copy inside the span stands for it. The first sample is the old test, so this costs nothing where the old test refused the cut.
- `bridged`: the open end is carried to the held point along a straight boundary edge for a line, circle or ellipse, not lines only. A circle or ellipse is held in closed form: the gap arc lies within its sagitta `r (1 - cos(sweep / 2))` of its chord (an ellipse, an affine image of a circle, within its larger semi-axis times that; sweep at most a half turn), and the chord's distance to the edge's segment is convex along it, so the ends' farther distance plus the sagitta within that edge's coincidence holds the whole gap. Any other curve (NURBS, parabola, hyperbola) is not bridged, as before. The held point counts as on the edge when the merge holds it there, inside it (`ix.edges`) or at an end vertex (`ix.vertices`), because the curve's point at the corner stands 3.5e-15 past the edge's end and `place` gives no Boundary there.

Certified: the line case as before (convexity), the circle and ellipse case by the sagitta bound; no sampled decision in `bridged`, so no Owed kind or record tag is taken (a first version sampled 7 inner points; replaced 12-02 on review). The pin does not sample here either: its slit removal works on the merged topology, where the imprinted edge already holds the gap. `lying`'s past-end filter (`at_end`, eight samples) is a sampled filter on which cut counts as an end, the same shape as main's existing `dedup_by` sample test beside it.

**21687#7, diagnosed: the pin reads the faces as parting.**
- Operand A, the insert prism (z 0..0.8), has a face A0: a plane through `(0.00015, -1.125e-5)` with normal `(5.6e-6, -1, 0)`, reaching `y = 0` at `x = 2`. Operand B, the chamfered block, has its wall `y = 0` (B face 11) and the chamfer faces as degree-1 NURBS.
- B's chamfer edges carry a recorded accuracy of 4e-5, so B11's face accuracy (`scx-brep` `query.rs`, the largest bound of its uses, edges and vertices) and its coincidence reach are 4e-5.
- A's edge 0 (`x = 0.00015, y = -1.125e-5`, vertical) therefore lies in B11 over `t` in [0.375, 1]. Its exact pcurve misses by 1.125e-5, more than the resolution, so imprint refuses it `OffSurface`. PT18's wider fit got past that and then failed `classify_seeds`.
- The pin decides it in `query/face/p1.rs::planes_part`, through `faces_on_other_surfaces` and `query/edge.rs::on_other_surfaces` in the radial sector classify. Two planar faces part where an edge's gap to the other plane passes a band of the faces' own zone tolerances plus `tau_e * sin(phi)` per edge (`plane_gap`, `PlaneLevel`). The band is not the 4e-5 derived from the chamfer edges. Here the gap grows to 1.125e-5 over a 2 mm face at 5.6e-6 rad, so the faces part, the coincidence is held, and the side is read where they part.
- Porting it needs three things, each larger than this task's time box:
  1. B's degree-1 NURBS wall recognised as a plane;
  2. a coincidence band from the face's own tolerance, not its edges' worst accuracy;
  3. the sector-side read where planar faces part, feeding the seeds.

  Open. This matches 88 "PT19 spike", which bypassed the same three layers in turn and was waiting on this row. With PT18b in, PT19's next step (the pin's plane near-coincidence test by angle and gap, in faceface and classify, together with the pcurve rule) is unblocked on the scx-boolean side; it still waits on PT13.

**Pin fn -> scx fn map.**
- `topology/brep/p3.rs::remove_slit_loops_where_solids_touch` (after `MergeCoincidentSurfaces` imprint) -> `scx-boolean/src/faceface.rs::lying` (the cut filter) + `faceface.rs::bridged` (circle/ellipse by the sagitta bound, held corner) (partial: the grazing curve beside a straight edge; the general slit removal stays BO31b's and PT18's)
- `query/face/p1.rs::planes_part`, `plane_gap`, `PlaneLevel` -> not ported (Open, 21687)
- `query/edge.rs::on_other_surfaces` / `faces_on_other_surfaces` (sector classify) -> not ported (Open, 21687)

**Evidence.**
- t_booleans (blessed unfiltered): 367 calls; built pin 50 then 51, unsupported non_manifold 1 then 0; every other class unchanged (built truth+pin 248, built sampled 24, built unchecked 18, unsupported ssi_pair 10, nurbs 9, operand 1, no_exact_pcurve 1, built truth 3, failed imprint_trace 1, failed classify_seeds 1). One line moves: `fillets/20421-...#8 unsupported non_manifold pin=built` to `built pin pin=built`. The pin has no closed-form truth for this call; the test below checks the closed form.
- t_fillets (blessed unfiltered, after the last merge of main at `4fad1226`): `fillets/20421#12` is unchanged (unsupported, pin built truth), and no row moves because of this branch. The bless adds only main's two new cases, which main had not blessed: `22821-{chamfer,round}-concave-edge-ends-on-split-cove#2` setback `Crowded`. An earlier merge (main at `cd11451a`, before main reverted PT80c's code) showed 1080 x2 and 5835 refused. A bless with main's `faceface.rs` on that tree wrote a byte-identical file, so that drift was main's and is gone with the revert.
- `instructions:u` (perf stat, two runs each, difftest binary built from main's `faceface.rs` against this branch): booleans 20421 516.62M / 516.62M before, 531.33M / 531.33M after (+2.8%: the call now builds where it refused); booleans 21687 541.63M / 541.64M before, 541.64M / 541.63M after (unchanged); fillets 20421 1358.45M / 1358.44M before, 1358.44M / 1358.44M after (unchanged). New work runs only where the old code refused. `bridged` is reached only by a piece with an open end, which was a `LooseSpan` defect before. `at_end`'s first sample is the old test, so its other 7 samples run only on cuts the old filter already kept.
- Test: `scx-boolean/tests/grazing_cap.rs`, the case's placement (the cylinder's seam at the case's 0.6131 rad), union to the closed form `Va + Vb - Vint` at 1e-6 relative. It refuses `NonManifold` (face 0) without the change.

**Tests moved.** The change clears three refusals the suites listed, each now meeting its own check:
- `ops_cases::a_cut_whose_bottom_is_a_hair_above_a_stadium_holes_flat_side_removes_the_rest`: its known-defect list drops `flush Subtract: LooseSpan`. The flush case now builds and meets the closed form.
- `api_cases::arcs_tangent_to_bowing_past_or_grazing_a_coplanar_box_face_join_whole` is no longer ignored. The grazing arc (bow 2.6e-7) joins whole.
- `algebra::known_loosespan` is removed on purpose, and its four `loosespan` rigid-motion cases (boxB with the torus, under difference both ways, intersection and union) leave `KNOWN`. The ignored test proved that those cases still failed; they now pass the rigid-motion law, so the main sweep runs them and the test would select nothing.

**Check tails** (after the last merge of main): fmt clean; clippy -p scx-boolean --all-targets -D warnings clean; xtask lint passed; nextest -p scx-boolean -p scx-offset 756 run, 756 passed, 20 skipped; full difftest (nextest -p scx-difftest) 579 run, 579 passed, 2 skipped, with the counts as blessed after the last merge. No Owed kind, so no sampled-ledger run. The algebra `known_tracegap` (ignored) also passes on this tree; it is left as it is, since its 3e-9 measure gap is not this change's.

## PT6 as built (12-02)

Builder PT6, branch `pt6`. Scope: the 19 pin=built Corner End refusals (`BL10 End`: fillets_count 7, blend_replay_count 12). Each was traced to its End with a scratch print of the corner (not committed) and grouped by cause. One lifts to truth (lift 2); lift 1 is ported whole but lifts no corpus case at about the pin's cost (its one lift, the tee, is held back by the cost guard below); the rest stay refused, causes below. No Owed: both lifts are exact (topology, one tangent test, and BL10's certified cap).

**Lift 1: a round runs on across a seam's vertex (pin #2864).** A seam is the surface's parameterisation, not a feature, so a round never ends at one. Where an asked edge ends at a vertex of exactly three edges, the other two being an open edge between the same two faces that runs on from it smoothly (`chain::runs_on`, the chain's own joint test) and a seam of one of those faces, the continuation is blended with the asked edge's size and section, piece by piece up to 64 (`chain::across_seam_vertex`, `chain::across_seam_vertices`, `insert::runs_on_across_seams`). A law's ask is not run on (its law gives no size past its edge); its End there stays refused as the corner's End, as the pin refuses it (`RUNS_ON_ACROSS_SEAM`). Unlike the pin, scx asks the run-on only after the blend as asked is refused at an End (AtSmooth or RunsOut): the fin-on-tube rounds of `tangent_rollover.rs` already pass their seam by a roll-on (BL47b) and built to truth; run on up front they fell to `BL16 blend_unrolled Concave` (measured, then the retry made). So no blend that builds pays for the walk. **Closed walks only**: unlike the pin, a walk is kept only where it closes, coming back to an edge already taken or stopping at a vertex of one, so no End is left on the run. An open walk only moved the End: every-block's partial chain was blended twice for a refusal by another name (BL16 Concave), 1.47G to 2.39G instructions; it now stays at its first End at main's cost. **Cost guard** (`chain::RUN_ON_SPANS`, `chain::run_on_spans`): a run whose curves hold more than 512 knot spans together is not run on, and its End stays refused. The blend's net (`scx_surface::blend::net`) certifies one first span per spine knot span. On the tee each span costs about 45M instructions and certifies on its first try (no bisection, no failed series). The tee's saddle is the Boolean union's marched intersection: 5758 knot spans a piece, 11516 first spans in all. That came to 525G instructions against the pin's 48G for the whole test. 512 spans bound the net near 23G.

**Lift 2: a run-out end flush with a planar face is capped at the vertex.** A RunsOut end that no end face cuts (`runout::end_face` None), of one ball round, where BL10's cap (`corner::cap`, the plane through the vertex square to the edge) closes it and a planar face at the vertex other than the supports lies in that plane (normals parallel to rounding, `FLUSH` 1e-9 sine), is built as BL10's cap (`corner::runout_cap`; routed in `classify`, capped in `geom`, the cap read in `insert`). The flush face is the guard: without it the seven `round_runs_out_past_its_side_edge.rs` upright cases built 7e-7 to 2e-6 off their truth (measured, the round truly runs on through the r5 cylinder until it leaves the material), so they stay refused. BL10's `CapShort` check still refuses a rail that does not reach the vertex.

**The 19 cases.**

| case | was | now | cause / owner |
|---|---|---|---|
| fillets 4174-fillet-cylinder-base-arc-ending-at-block-edge#3 | BL10 End(RunsOut) | built truth | lift 2 (ends flush with the block's front face) |
| blend_replay wr697 a_tee_s_closed_saddle_is_a_closed_join | BL10 End(AtSmooth) | same | lift 1 builds it to truth (the saddle's two pieces close into one join) but at 525G; held by the cost guard (Open 5) |
| fillets every-block-cylinder-tangent-concave-arc-r2-partial-chain#3 | BL10 End(AtSmooth) | same | its run-on across the seam is open (it stops at the tangent side planes), so it is not taken; run on, it fell to BL16 Concave at 1.6x the cost. The run-out at the tangent side planes is PT7's (Open) |
| fillets 16654-fillet-tube-joint-through-its-cylinders-own-splits-r4#20 | BL10 End(AtSmooth) | same | the crossings of two equal tubes' split pieces (4 edges): no cap (Open) |
| fillets 10876-fillet-ledge-convex-and-concave-edges-at-bore-r0-5#3 | BL10 End(AtSmooth) | same | the pin rolls over there (#16286): PT9 / roll-over (Open) |
| fillets report-fillet-edge-tangent-at-one-end-into-cylinder#3 | BL10 End(RunsOut) | same | the back face is tangent to the peg; the pin runs on past the end (global merge, Open) |
| fillets report-peg-front-round-r1-5-then-concave-round-r3#3, report-peg-front-round-then-concave-round-r2#3 | BL10 End | same | the concave round after the front round's mixed corner (BL35j/BL35m area, Open) |
| blend_replay round_runs_out_past_its_side_edge upright #r0.42 to #r0.65 (7) | BL10 End(RunsOut) | same | the round runs on through the r5 cylinder until it leaves the material: an end cut by a curved face past the trace's reach (`end_face` takes a planar leave only; Open) |
| blend_replay tangent_rollover fin cases (4) | BL10 End(RunsOut) | same | a seam in the fin side with roll-over: PT9 RollOn/AtSeam (Open) |

**Pin map.**
- `blend/fillet_executive/session.rs::runs_on_across_seams` -> `scx-blend chain.rs::across_seam_vertices` (whole).
- `blend/blend_corner/end.rs::side_edgeuse_across_seam_vertex` -> `chain.rs::across_seam_vertex` (whole; the G1 test is the chain's joint test, not `test_g1_continuity` at the angle tolerance).
- `blend/fillet_executive/p2.rs` set-parameters run-on loop (law skip) -> `insert.rs::runs_on_across_seams` and `blend_with` (partial: asked after an End refusal only).
- `blend/blend_corner/end.rs::runs_on_across_seam` (`RUNS_ON_ACROSS_SEAM`) -> replaced: a law's End there stays the corner's End refusal.
- `blend/blend_corner/end.rs` End geometry of a run-out end flush with a face at the vertex -> `corner.rs::runout_cap` with BL10's cap (replaced: BL10's cap geometry, not the pin's).

**Truth.** The two lifts meet their cases' own truth: 4174 the corpus case's volume, the tee (measured with the guard off) the replay case's volume (5e-3 relative, its test's). Neither lift has a scx-blend-local test: both inputs need a Boolean union, which scx-blend's tests do not take.

**Open.** (1) The upright run-out: an end cut by the r5 cylinder past the trace's reach (an analytic line rail could reach it; `end_face` would take a curved face and a tangent Boundary leave). (2) every-block's run-out at tangent side planes (PT7). (3) A typed cause naming the pin's `RUNS_ON_ACROSS_SEAM` for a law's End at a seam's vertex (now the plain End refusal). (4) 16654, 10876, the tangent peg and the two peg rounds above.

**Counts.** fillets: 317 calls, scx built truth 170, built sampled 26, unsupported 77 (4174 from unsupported to built truth); blend replay: 258 cases, built 203, refused 21, unsupported 34, as main (the tee stays unsupported behind the cost guard). Each call's scx work units match main's except 4174 (refused before, 154 now), so a call that builds on main does no added work: the run-on retry is asked only after a Corner End refusal, and `runout_cap` is topology first (`end_face` returns before any geometry for BL35 ends). Instructions (perf, `instructions:u`, one filtered run each, main -> branch): 4174 0.29G -> 0.30G; every-block partial chain 1.47G -> 1.47G (2.39G before the closed-walk rule); 14283 6.31G -> 6.29G; tangent_rollover file 53.0G -> 53.8G; the tee 3.15G -> 525G with the guard off. **The tee's cost**: the pin takes 48.3G instructions and 2.29 s task-clock for the whole test (union, round, 1e-8 volume). That was measured with perf on a prebuilt pin test binary from 11-15, not the exact pin commit; no solidcore was built. scx took 11 to 15 s for the blend and 5 s for its volume check. The cost is in the count of first spans, not in series depth: two nets of 5758 spans each, every span certified within tolerance on its first try. No series cap or early exit lowers that. Merging knot spans into one first span would put a knot inside a Taylor series, which `certify` does not allow. So lift 1 is guarded instead (above), and the tee costs what it does on main. Open (5): blend the tee at about the pin's cost. Two routes: a coarser intersection from the Boolean (the pin's own curve is far coarser), or a net whose first spans follow the section's own smoothness instead of every spine knot. Then lift the guard.

**Checks.** `cargo fmt --check` clean; clippy `-p scx-blend --all-targets -D warnings` clean; `xtask lint` passed; nextest `-p scx-blend` 367 passed, 7 skipped (after the cost guard and the merge with main b4d0bd77); difftest `t_fillets` and `blend_replay_progress` ok, count files unchanged; the tee 3.15G instructions, as main.
- Running the end face's other edges on to a rib cut past the face (tilt-40; the 1080 chamfers with the straight
  read).
- Fewer spans in the general intersector's certified branches, which the volume and the contract checks pay for on
  every certified general cut (the concave arcs here; 926 on main).
- 1080 fillet r0.5: the unresolved size-0 region of the cut on the continued surface, and that trace's cost.
- The bar-top-into-cylinder concave arcs (×2) stay Sampled (owed `RibTangentEnd`, a tangent end, not this cut).

## PT10e as built (12-02)

Builder PT10e, branch `pt10e`. Scope: the certified ribs of the concave arcs that PT10c moved to certified
(1207-fillet-concave-arc-at-boss, every-block-cylinder-crease-concave-arc-r2) cost about 5x main in the op and the
volume, because the general intersector (`scx-ssi` general) cut them into 4,154 to 7,107 certified spans. Goal: op plus
volume within about 1.5x the pin, no tolerance loosened, nothing moved to Sampled.

**The pin.** Its rib edges on every-block are cubic splines of about 50 to 56 knots, held to the same bound. Its step
is not a port target here: the step control that matters is how far one certified piece may run, which in scx is set
by the arc's bend bound (`zeros::arc`).

**What changed (`scx-ssi` general, exact, no Owed).**
- `zeros::arc` splits an arc into pieces by bisection (`SPLIT_DEPTH` 10, pieces of at least `SPLIT_LEAST` 16 steps),
  each piece spaced by its own bend bound (`piece_bend`) instead of the whole arc's worst one. The whole-arc refusal
  is kept (a square whose whole count passes `MAX_VERTICES` is still refused before splitting): without it larger
  squares were taken whose roots carry looser bounds, and the far-pair certificate grew from 3.04e-6 to 4.26e-6.
- Each arc and chain carries `net`, a bound on how far its uv chords stray from the net surface: an arc's sag (its k
  bounds the net's chord bend too), `chord_net` (0.125 L1^2 d2) on node connectors, on joins of unequal vertices and
  on a loop's closing chord, the rim's sag and its joining chord, and infinity for valley chains. `field::branch`
  takes `on_n` as the lesser of the hn^2 bound and the chain's `net`, so the net-side check no longer re-bends every
  chord.
- `bend_over` runs only where it is still needed (`need > 0`): the curved pass called it about 7,400 times for
  nothing.

**Gate fix: the pieces' target (`PIECE_TARGET`).** As first built, each piece was spaced to the whole chord
target (half the bar). The bends are sound (measured sag reaches 0.99 of the claim), but at those coarse vertices
`field::branch`'s cubic certificate (the chords' bound plus the cubic's distance from its chords) fails, about 2e-5
against the bar's 5e-6, so the branch falls back to its chords. Their real sag (about 2.4e-6) is far looser than the
cubic main certified (main's square bend spaced its vertices densely enough that actual sag was about 0.19 of the
claim), and six unit tests that read that accuracy failed: scx-blend `far_crown`, `leave`, `hole_rim` (two),
scx-local `seam_step`, scx-boolean `tilt_area`, and booleans 2992#111 landed worse than its row. The pieces are now
spaced to `PIECE_TARGET` (0.1) of the target, and no piece takes more vertices than the square's bend spaces at the
whole target, so the cubic certifies again where it did on main (`leave`: 4,219 vertices, main 7,797, first build
1,455). Trials: 0.4 still fails `tilt_area`, 0.2 fails `far_crown`. Bounds unchanged, no test loosened.

**Counts after the gate fix (instructions:u, debug difftest, against main 5d335598).**

One process on one core each (`taskset`, so the difftest's worker pools are serial and the counts repeat); filtered
runs are net of the empty filter (0.229G).

| run | main | branch |
|---|---|---|
| 1207 filtered (op, volume, checks, debug BL28) | 7.628G | 6.194G (-19%) |
| every-block filtered | 6.441G | 3.745G (-42%) |
| fillets ALL (`fillets_corpus_progress`) | 3,621G | 3,578G (-1.2%) |
| blend replay (`blend_replay_progress`) | 147.2G | 146.1G (-0.7%) |

The first build's counts (below) were against an older main and are superseded by this table.

| run | main | first build |
|---|---|---|
| 1207 op / op+vol | 0.627G / 1.877G | 0.826G / 1.062G |
| every-block op / op+vol | 0.660G / 1.580G | 1.102G / 1.286G |
| fillets ALL (`fillets_corpus_progress`) | 6,039G | 4,274G (-29%) |
| blend replay (`blend_replay_progress`) | 869G | 602G (-31%) |

**Rows.** No count file changes. The first build re-blessed the replay tee (`wr697
a_tee_s_closed_saddle_is_a_closed_join`, `BL10 End(AtSmooth edge 10)` -> `BL10 End(RunsOut)`, same rank); with the
denser pieces it is back to main's `AtSmooth edge 10`, so that re-bless is dropped.

**Open.** (1) The chain joint test on marched edges reads chord tangents, so coarser certified polylines can fail it
at a split where the true curve is smooth (the tee did at the first build's spacing). Reading the tangent from the
two surfaces' normals at the vertex would not depend on spacing. (2) A cubic certificate that holds at coarse
spacing (a tighter bound on the cubic's distance from its chords) would let `PIECE_TARGET` rise toward 1 and recover
the first build's savings. (3) BL28's debug-only pair intersection dominates every-block's debug count.

**Checks.** clippy `-p scx-ssi --all-targets -D warnings` clean; fmt clean; `cargo nextest run --workspace`
(without scx-difftest) 6,935 passed; difftest booleans, fillets and blend replay ok.

## PT11e as built (12-02)

**Built: the pin's 3x2 mixed-convexity corner** (`fillet_corner/topology/mixed_3x2.rs`,
`make_3x2_mixed_corner_topology`, SmFilletCorner's `SmFillet3x2MixedConvexityCorner`), as
`scx_blend::mixed::three_two::corner` behind a new route `CornerRoute::ThreeTwo { edges }`.
The classifier sends a `Mixed` vertex there when exactly one edge is left unblended and both
blended edges are ball rounds. That is the shape the pin sends to 3x2.

- **Roles.** The *cross* round is the one whose side rail meets the unblended edge `Eu`
  itself (at `fv0`). The *extended* round's side rail meets `Eu`'s line past the vertex (at
  `fv2`). The pin picks the cross round by `IsConvexRadialSector(5)` of `Eu` (WR-524), which
  is true for a geometrically concave edge. So the cross round has the convexity opposite
  to `Eu`'s: the concave fillet in an L-shaped box, the convex round on 1207's concave
  bar/boss edge. scx reads the roles from where the rails meet `Eu`'s line. Where `Eu` is
  sharp, it refuses (`mixed_3x2_roles`) if the pin's rule disagrees. Where `Eu`'s faces are
  tangent at the vertex (WR-597), the pin decides by the convex round's face turn, and scx
  lets the geometry decide.
- **Face.** The common face's rails cross at `fv1`, the crossing nearest the vertex that
  lies inside both runs. The corner face is the plane through `Eu`'s line and `fv1`. Its
  boundary is:
  - the cross round's section from `fv0` to `fv1` (rib slot 0);
  - the extended round's section from `fv1` to `fv2` (rib slot 1);
  - the line from `fv2` to `fv0` on the extended round's side face.

  `Eu` re-ends at `fv0` and the vertex goes. The pin's
  `find_surface_extension_dist_at_corner` extends the side surface to meet the corner
  patch. The plane already contains `Eu`'s line, so it needs no extension.
- **Exactness.** All four points are closed-form crossings of lines and circles. A rib is
  `section_by_plane` where that is closed: a plane, a cylinder, or a torus cut through its
  axis. Otherwise the rib is marched between its feet (`rib_march::between`, the pin's
  sampled rib), and the corner records Sampled `Owed::ThreeTwoRib` (record tag 27).
  Refused by name (`MixedError::ThreeTwo`, `mixed_3x2_*`): a curved `Eu`, no common face,
  no crossing of the common-face rails, roles the pin would swap, no room, and a section
  with no piece between the feet.
- **Corpus.** 1207-fillet-bar-top-edge-and-boss-arc-together#3 (concave torus on the boss
  arc, cylinder round on the bar top) now builds to its truth (V 49711.0248). It was
  refused as `BL7n: geom_rib_needs_general`. The torus is cut off its axis, so that rib is
  marched. The count line reads `owed=RibTrace` because the rails' own RibTrace ranks
  first, but ThreeTwoRib is recorded too. No other fillets or blend replay line changed;
  the count file is re-blessed for that one line.
- **BL11 kept.** Concave-first stays for the shape the pin does not send to 3x2: a concave
  unasked edge between two asked convex edges, which is not mixed. Its test
  `a_concave_edge_between_two_asked_convex_edges_is_built_concave_first` is unchanged.
  The L-box test `a_mixed_corner_is_built_concave_first` is now 3x2. It is renamed to
  `a_three_two_mixed_corner_is_one_plane_through_the_unblended_edge` and checks the plane,
  the four points and the volume `before + section(r)·(h − 5)`. No test was removed.
- **Shared code touched.**
  - New: `CornerRoute::ThreeTwo` and `MixedError::ThreeTwo` (with `ThreeTwoStep`,
    `ThreeTwoPoint`).
  - `plan::Character`/`plan::character` made `pub(crate)`.
  - `insert.rs`: new arms in `once_routed`, `refuse_corners` and `refuse_ends`, the last
    giving the overflow exemption that `mixed` routes have.
  - `cert::Owed::ThreeTwoRib` and record tag 27.

  PT6's branch also edits `corner.rs` and `insert.rs`. This change only adds arms there.
- **Cost (instructions:u, main / branch, main 3bbc514e, branch two runs).** fillets 3,250,549,181,064 / 3,250,911,599,451 and 3,251,256,147,257 (+0.36G to +0.71G, +0.01% to +0.02%). That is 1207#3, which was refused and now builds and marches its torus rib. Replay 123,018,103,926 / 123,010,881,612 and 123,017,665,532 (−0.006% to −0.0004%, noise: no replay case reaches the route).

## PT11d as built (12-02)

Builder PT11d, branch `pt11d`. Scope: PT10's tangent ends (`geom_tangent_end`, 4 calls) and PT11b's 7 rail-off-the-end-face refusals. Four calls lift, all Sampled `RibTangentEnd` (the tag BL47's march already used; no new Owed tag). The proposed seam split and far-rail re-end turned out not to be what blocked the cases, so neither was built.

**What blocked them.** Three things, measured with scratch probes (not committed):
1. The BL47d gate itself (`geom::touching`, `NEAR_TANGENT`): every tangent-end call was refused before its rib was built.
2. With the gate off, the 1207 pair failed at finish with `UseEndOffVertex`. PT10's note above put this down to an unsplit seam edge. It was the end face's seam rib: the seam edge runs over part of the rib's interval, and Insert only read an edge over the rib's whole interval. `insert::with_rib` now reads it over its own interval: the closed-form pcurve, or on a procedural face its exact net (`on_net`), else `InsertError::Side`. With that the edge meets its vertex and both cases build. An interval equal to the rib's to rounding (the rib's curve meets the edge at the interval's ends and middle within the resolution) is the rib's own and keeps the rib's pcurve. Without that, `1207-fillet-bar-top-edge-and-boss-arc-together#3` (rib over [0, pi/2] to 2e-15) took the fitted pcurve: the same volume, at 18% more instructions in the volume check.
3. The peg curvature round, and the 1207 pair at higher cost, fell to the march (`rib_march::between`) near a flat tangent end, where the rails' separation goes to zero and the march's step control stalls (`geom_rib_trace`).

**The port.** `rib_march::from_tangent_end` ports the pin's `tangent_end_rib` (WR-600; `blend/fillet_geom/tangent_end_rib.rs`, called from `p5.rs::calc_fillet_int_side_face`). Where exactly one rib end is a tangent end, the rib is solved section by section from that end. At station t the section parameter is sigma = t (a round is order 2, so linear in t). Each station is a Newton solve on (section angle, end-face uv) with a 3x3 Cramer step, at most 40 steps, converging at 4e-12 times the scale (`rib_march::section_point`, as the pin's `tangent_end_rib_point`). The stations double from 8 up to 1024. Each pass fits three cubic interpolants: 3D, on the fillet, and on the end face. Every span's midpoint is checked against the exact section point within `tol`, the pin's approx_tol check. The worst midpoint distance is the Sampled gap. Anything else (no tangent end, both ends tangent, a degenerate section axis) declines to `between` as before. `geom::marched_rib` tries the sections first, then the march.

**Cases (fillets_count; blend_replay_count unchanged).**

| case | main | now | V scx / pin |
|---|---|---|---|
| 1207-fillet-bar-top-edge-after-boss-arc-round#3 | geom_tangent_end | built sampled RibTangentEnd | 49712.428154 / .428155 |
| 1207-fillet-bar-top-edge-after-boss-arc-round-r0-5#3 | geom_tangent_end | built sampled RibTangentEnd | 49780.532199 / .532201 |
| every-block-cylinder-crease-top-edge-after-arc-round-r1#3 | geom_tangent_end | built sampled RibTangentEnd | 13992.239484 / .239485 |
| report-peg-front-curvature-round-r2#3 | geom_tangent_end | built sampled RibTangentEnd | 9383.627244 / 9383.627244 (truth) |

**PT11b's 7.** `1207-fillet-bar-top-edge-and-boss-arc-together#3` already builds on main (Sampled `ThreeTwoRib`, PT11e; its count line still said `RibTrace`, re-blessed here) and is unchanged. The upright cases (3), `upright_runs_on_into_the_earlier_round#r3`, `ladder_012` and `16654 ... r1#16` keep main's causes. As PT11b found, these need Insert to carry a rail past its support face's edge, or to trim the face back at a point the boundary does not hold. That is open.

**Cost** (perf `instructions:u`, one filtered run each, main 5d335598 -> branch). The built cases are dominated by the difftest's own volume check (`scx_mass`):
- peg curvature round: 0.43G refused -> 7.58G built. The march-only trial cost 0.80G and was still refused.
- 1207 r0-5: 28.4G refused -> 132.1G built. Built with the march instead, it cost 133.3G.
- every-block crease r1: 149.7G refused -> 1866.9G built. Built with the march instead, it cost 1886.6G.
- and-boss-arc-together (built on both): 3.779G -> 3.779G.
- whole blend replay test (no case moves): 135.680G -> 135.694G (+0.01%).

The certified cut is still tried before the sections, about 1 s on 1207 r0-5.

**Pin map.**
- `blend/fillet_geom/tangent_end_rib.rs::tangent_end_rib` -> `rib_march::from_tangent_end`: whole, for order 2. The t^2 sigma law for odd contact is not reached by a round.
- `tangent_end_rib_point` -> `rib_march::section_point`: whole.
- `p5.rs` choice of the tangent-end rib -> `geom::marched_rib`: sections first, then the march.
- The pin's corner topology `make_nx1_corner_topology` was not needed for these cases (see 2 above). It is not ported.

**Checks.** clippy `-p scx-blend --all-targets -D warnings` clean. nextest `-p scx-blend`: 367 passed, 7 skipped. difftest `t_fillets` and `blend_replay_progress` both pass. fillets_count re-blessed: the four moves above, and and-boss-arc-together's stale owed, and blend_replay_count is unchanged.

## PT15d as built (12-02)

Builder PT15d, branch `pt15d`. Scope: PT15's fillets cases left as chained `Off` (2) and end-corner `Crossing` (3). Nothing is built: each case needs a mechanism larger than one sitting, measured below with scratch probes (not committed). No case overlaps PT15c (the four cove-end cases); PT15c and any fix here both touch `geom::round_cuts`' `FaceEnd::Cuts` path.

| case | main | what blocks it |
|---|---|---|
| 4365-fillet-top-outline-chain-ending-at-boss#3 | `blend_unrolled` Chain | the BL16 strip roll (`overflow::roll`) takes one link; this chain has 8 (open), off the boss face |
| 4369-fillet-boss-base-arc-running-out-at-outer-wall#3 | `blend_unrolled` Chain | as above, 2 links, off the outer wall |
| 14755-round-between-cone-and-plane-chamfers#0 | geom_crossing | `x` (an arc, r22.5) meets the NURBS round only on its extension past its end; `intersect_curve` returns `Undecided` there (t 0.92 of wide [0, 1.23]), no hit within `x`'s own interval |
| report-chamfer-slanted-side-into-upright-corner#17 | geom_crossing | `x` (a vertical line) crosses the round once, 2.1 below the rails' ends, at v 1.32: outside the round's domain `re` (v within 0.965), on the round's extension past rail 1 |
| report-drafted-peg-front-round-r2#3 | geom_crossing | `x` is a straight bounded NURBS (the cone's generator at the tangent seam with the drafted face); the crossing lies past its domain end (t 1.18 of [0, 1]) |

**Chained `Off`.** The pin rolls the overflow along the whole chain, carrying each link's rail onto the cliff face. scx's roll is BL16's analytic single strip. Porting the pin's chain roll is a row of its own.

**The peg trial.** Reading a straight NURBS `x` as its line in `round_cuts` finds the crossing at rail 0's end (uv v 1.7e-7), so BL14j's single cut on the other end face runs. Insert then fails `blend_trim` (worse than main): `reend` cannot re-end `x` (`EdgeId(4)`, at `VertexId(5)`) past its bounded domain, because the foot clamps to the domain end. The pin extends the edge. scx would need Insert to replace a bounded straight edge's curve, and its pcurves on both faces, by the extended line. Not done; the trial is reverted.

**The slanted and 14755 cases.** Both cross on the round's or `x`'s continuation. The slanted case needs the round's surface and its cut built past rail 1 (beyond `re`). 14755 needs `intersect_curve` to decide a grazing hit on `x`'s extension (an scx-surface change, with its dependents' tests).

**Cost.** Unchanged: no code change.
## PT67g'c as built (12-02)

Builder PT67g'c, branch `pt67gc`. Two parts: BL28's debug cost on the corner faces, and `curve-sih-r1.0`'s BL16
`Partway` refusal.

**(1) Corner faces count as the pass's own.** `room::room` now takes the pass's `Changes`. Its `fresh` set (the
faces BL28 does not ask of each other) is the rounds and fills as before, plus every face the pass created that
is not a piece of a face it cut. That covers the corner faces `Insert::all` adds (`add_corner_face`: ConcaveNxN,
ThreeTwo, ball, facet, swept turn), which were checked against their own rounds. Each such pair is a round
against a NURBS corner patch sharing vertices with it, and ran to the 2048-step neighbour cap. Release builds
skip vertex-sharing pairs already, so release cost is unchanged. No row moves.

Debug cost (test profile, `instructions:u`, cpu_atom + cpu_core, `SCX_BLEND_REPLAY_ONLY=box_diff_cyl`, 5 runs):
main 2636af7e 254.7 G (9.6 s) -> 62.6 G (2.8 s).

**(2) `curve-sih-r1.0` stays refused (BL16 `Partway`).** The cause: trace reaches `2 d + r` past each end (WR-609).
At r1.0 the four top-face rails at the opening corners run 2.5 past their vertex onto the box's outer faces
(the groove edges' rails at z = +-3.354 leave at x = +-5, the end-wall edges' rails at x = +-3.5 leave at
z = +-5). plan.rs records `Overflow::Leaves` and `plan_overflow` refuses it as `Partway`. At r0.5 nothing leaves.
BL23's `past_end_face` retry does not apply: it is on the non-Mixed path only and needs a plane end face, and
the end-wall edges end on the cylinder.

A probe that accepted a leave past a concave N x N corner (the rail is cut off by the corner's face, as the pin
has no overflow there: its r1.0 topology counts [0,40,76,39] equal r0.5's) builds r1.0, but at volume 6.6e-4
from the pin, so it would turn a refusal into a differs. The miss is the corner patch: its K side is a uv cubic
on the odd round with G1 end slopes, and at r1.0 the end slope reaches -1.67 (-0.18 at r0.5). Relative to the
corner's r^3 region the volume error grows 1.3% (r0.1), 1.8% (r0.25), 3% (r0.5), 15% (r1.0). The pin's corner
(`fillet_corner/topology/concave_nxn.rs`, `SmFilletConcaveNxNCorner`) is a different patch: one fillet vertex
per face at the rail/rail crossing, bounded by cross sections of the rounds (`FilletEdgeType::CrossSection`,
vertices by surface/surface intersection of the two fillet surfaces in `fillet_geom/p4.rs`
`calc_nx2_vert_fillet_x_fillet`), the T face's two mates joined by `calc_rail_rail_interpolation`, then the
pin's corner fill. Matching r1.0 means porting that boundary and fill in place of PT67g'b's patch, not a tweak
to it. That is larger than this row, so the probe was not kept.

**Proposed.** PT67g'd: port the pin's concave N x N corner boundary (cross sections + rail/rail interpolation)
and fill, keeping G1; then accept the leave past the corner (the probe above) for r1.0.

**Checks.** fmt, clippy `-p scx-blend --all-targets -D warnings`, nextest `-p scx-blend`, difftest `t_fillets`
and `blend_replay_progress` (unchanged counts).

## PT67g'd findings (stopped for a decision)

**Correction to PT67g'c above.** The pin's concave N x N corner does not use `calc_nx2_vert_fillet_x_fillet`.
That function serves the Nx2 FilletXFillet vertices (NP1's 851 mitre turn). The concave N x N topology
(`fillet_corner/topology/concave_nxn.rs`) has RailXRail vertices fa and fb, Mate vertices ta and tb,
CrossSection edges on B, K and A, and a RailRailInterpolation edge on T. So there is nothing to share with
NP1's `exact_side_turn` / `corner::cylinder_cut`.

**What already matches the pin.**
- The A and B sides: cross sections, the same as ours.
- The T side: `interpolate_endpts_and_tangents` gives a parabola when the tangent lengths differ and a circular
  arc only when they are equal. At every box_diff_cyl corner they differ (for example 1.0215 against 1.0 at
  r1.0), so the pin's T side is our parabola. Checked with an arc-weight experiment: no volume change.

**What differs.**
- The K side. The pin cuts its B-spline round with a plane, or uses a straight uv line (`create_uv_curve_on_face`,
  `fillet_geom/p4.rs`). Ours is a uv cubic with G1-compatible end slopes.
- The fill. The pin uses `corner_blend_4`: a bicubic Coons with Hermite cross tangents and mean twist, then
  `make_coons_patch_tangent_to_sides` (WR-547) and `face_sided_or_bar` (WR-613). That patch is tangent only at
  stations, so its G1 is approximate. None of it is ported.

**Experiment.** The K side was made a straight uv line on our round, the twist check was relaxed, and the leave
probe was on (box_diff_cyl, relative volume against the pin):

| row | main | straight K side |
|---|---|---|
| r0.1 | 5.6e-8 | 5.2e-8 |
| r0.25 | 1.21e-6 | 1.03e-6 |
| r0.5 | 1.70e-5 | 1.26e-5 |
| r1.0 (probe) | 6.6e-4 | 2.4e-4 |

The K side accounts for about 60% of the r1.0 miss. The rest is the fill, and r1.0 is still beyond the 1e-4
tolerance.

**Why this needs a decision.** With a straight K side, the patch cannot be exactly G1 to both K and B. A patch
that is C2 at fb needs II_K(dK, dB) = II_B(dK, dB). Our `slope()` chooses dK to make that hold, and a straight
side breaks it: the twists then disagree (`TwistsIncompatible`). Exact G1 with the pin's K side would need a
singular-twist (Gregory) patch, which is not NURBS. The pin's own fill is approximate G1, so porting it means
a Sampled patch with an Owed tag. The choices:
1. port the pin's K side and fill as an approximate-G1 Sampled patch, with an Owed tag;
2. keep exact G1 and leave r1.0 refused;
3. a non-NURBS exact patch.
## PT15e as built (12-02)

Builder PT15e, branch `pt15e`. Scope: the pin's roll along a whole chain, for PT15d's chained `Off` pair (4365 and 4369, `BL16 blend_unrolled Chain`).

**What the pair needs.** Neither is a strip overflow, so generalising `overflow::roll` from one link to N is not the step. A link's trace starts at its edge's middle. There, one foot is off its face: on 4365 the top face's foot at the block's corner arc (edge 24) lies under the overhanging boss; on 4369 edge 27's foot lies past the outer wall (y 40.36 against 40). `march_run` refuses `StartsOutside`, plan reads it as `Overflow::Off`, and `At::roll` refuses `Chain` because the chain has more than one link.

**Built: a link starts where its feet are on (`trace::trace_links`, `trace::starts`, `trace::split_at_join`).** A link of a longer chain whose middle station is `StartsOutside` is traced from a station a quarter of the edge in from each joined end, the start's join first (`run` takes the first station `first`, read there). The first that traces is kept for the link's later runs. A retry that fails for any other cause leaves the link at its first `StartsOutside`; only `Exhausted` and `Stopped` pass through.
- **Not where the off face is split.** No retry where the face the foot is off meets a face of its own surface across an edge at one of the link's joins. A foot off its face there is on the face's split, which is the hand-off's case (`handoff::extend`), not a wall or the body's outline. Without this test, `16654-fillet-tube-joint-through-its-cylinders-own-splits-r4#20` traced (link 17 from a quarter in), was traced again for the geometry, and was refused by the hand-off proof (`geom_hand_off`) at 4x main's cost (merged main: 4.95G -> 21.6G). The test is topology and one surface compare; 16654 r4 is back at main's cause and cost.
- **The quarter is scx's own choice, not the pin's.** The pin does not start at an edge's middle: `fillet_solver::p4::c3_trace_start` traces the offset surfaces' intersection from the chain's end section (its last intersection point, reversed at a tangent end) across the whole chain. scx starts each link at its middle and marches out (BL rows); PT15e only moves that start when the middle's feet are off. A quarter in is the station nearest a join that all three built cases trace from. An eighth in was tried and dropped: it built nothing, and on `round-slot-back-wall-across-a-rounded-groove-r0-9` it stalled the march (step 7.7e-12) at 333G instructions against main's 0.31G.
- No overlap with BL16's `Partway` (PT67g'c): the change is in `trace.rs` only, not in `overflow.rs`.

| case | main | branch | volume scx / pin |
|---|---|---|---|
| 12060-round-circular-shoulder-between-tangent-walls#0 | BL16 Concave | built sampled `RibTangentEnd` | 1681.609228 / 1681.609234 |
| 20421-round-ending-on-a-side-a-hair-inside-its-cylinders-tangent-plane#12 | BL16 Concave | built sampled `RibTangentEnd` | 49687.360003 / 49687.360002 |
| every-block-cylinder-tangent-concave-arc-r2-no-tangent-chain#3 | BL16 Concave | built sampled `RibTangentEnd` | 19091.962005 / 19091.962003 |
| 4369-fillet-boss-base-arc-running-out-at-outer-wall#3 | BL16 Chain | BL10 End(RunsOut) | |
| 4365-fillet-top-outline-chain-ending-at-boss#3 | BL16 Chain | BL16 Chain (its link traces only from an eighth in) | |

The Owed tag is the existing `RibTangentEnd`; no new tag. The count file's `every-fillet-after-fillet-curvature-front-then-side-r3#3` line changes in its refusal's last digits; main's own binary writes the same line, so it is a stale bless on main, not this change.

**Open (PT15g): the cliff overflow for 4365 and 4369.** Both end at a crowded vertex of four edges: 4365 at (4,38), edges 24, 25, 26, 28; 4369 at (18,40), edges 21, 22, 27, 28. Face 10 is the boss's overhang underside. One rail leaves onto the boss or the wall; the other runs out on its own face past the vertex. `runout::end_face` takes exactly two other edges, so the end is refused. The pin builds both with its cliff overflow (`fillet_cliff_overflow.rs`, `close_removal_region`): it continues the end face's surface (the boss cylinder carried below its edge) and subtracts the removal region.

**Cost** (`instructions:u`, one filtered `t_fillets` run each on one core, `RAYON_NUM_THREADS=1`, raw, each including the 0.235G empty-filter run; merged main d433be89 -> branch):
- Built (refused -> built): 12060 0.250G -> 4.582G; 20421 1.127G -> 4.558G; every-block concave arc r2 0.976G -> 3.816G.
- 16654 r4: 4.954G -> 4.954G (same cause as main).
- Still refused, the retry's own short traces: 4365 0.2665G -> 0.2670G (+0.5M); 4369 1.636G -> 1.645G (+8.5M, cause moves to RunsOut); 18823 (both windows) 1.926G -> 1.932G (+6.0M); round-slot r0-9 0.3122G -> 0.3129G (+0.7M).
- Blend replay: no case moves, count file unchanged.

The pin's op-only cost was not measured. The pin runs only in `scx-pin-record`, which builds the pinned solidcore; no op-only knob exists in the difftest. The built cases' totals include the difftest's own volume check (`scx_mass`).

## PT70b as built (12-02)

Builder PT70b, branch `pt70b`: the one-implementation follow-up to PT67-70 Open 3. The three private closure checks are
deleted, and their callers use `scx_nurbs_surface::closure`.

**What landed.** `closure` now has three entry points:
- `closes(s, axis, Tol) -> bool`: the sampled `base_is_closed` test. It reads the six lines' end points, and runs the
  short-arc filter only where the mid point lies within 2t of the ends. One jet is taken per short line.
- `closure(s, axis, Tol) -> Closure`: `closes`, plus the seam join from one-sided `jet::<2>` ends.
- `ends_within(s, axis, tol) -> bool` (new, certified): the two end iso curves have the same weights and point counts, and
  each pair of control points is within `tol`. With equal weights, the curves differ by an affine combination of the point
  differences, so this check is a bound, not a sample.

The callers:
- `scx_surface::health` (`nurbs_health`, `crossing`, `base`) calls `closes(.., Tol::Within(NET_TOL))`.
- `scx_blend::unroll::closes` calls `ends_within(.., 0.0)`.
- `scx_make::face_nurbs::seamed` calls `ends_within(.., zone)`.

`health::is_closed`, unroll's control-row compare and `face_nurbs::closed_across` are deleted.

**Verdict changes, each decided against truth.**
1. health, a tiny hairpin: it was closed and is now open. Truth: its iso line is an open arc whose ends meet; the arc has
   no closed loop (curvature radius much larger than t). This is the short-arc filter that health's copy lacked
   (`closure.rs` test `a_tiny_circle_closes_and_a_tiny_hairpin_does_not`, which now also checks `closes`).
2. face_nurbs, equal end points with different weights: they were closed and are now open. Truth: at v = 1/2, the end
   curves are at x = 0.5 and x = 0.75 (evaluated). Test: `equal_points_with_other_weights_are_not_one_curve`.
3. face_nurbs, weights scaled by a constant across an end: these are now refused (open). The curves are then one curve,
   so the old verdict was right. This loses nothing, because the face falls back to the generic (unseamed) path.
4. unroll: no change at tol 0. Points and weights equal exactly whether read from the rows or the iso curves of a clamped
   surface. An unclamped end now gives "open" (iso fails) where the rows were compared before.
5. health end reads: the end points are now read one-sided along the axis. They differ from the old reads only at a C0
   knot of the across direction, where the point is continuous.

The difftest groups that reach this code saw none of these cases (see Checks).

**Pin fn map.** `surface::surface::p7::{base_is_closed, Surface::is_closed} -> scx_nurbs_surface::closure::{closes, closure}`
(whole). Their in-scx copies (`scx_surface::health::is_closed`, `scx_blend::unroll` row compare,
`scx_make::face_nurbs::closed_across`) are deleted. The ledger rows carry a PT70b note.

**Decisions.**
1. unroll and face_nurbs use the certified `ends_within`, not the sampled `closes`. For: both build geometry across the
   seam (a periodic unroll, a seamed face), so the closure has to hold along the whole edge, not at six lines; it also
   costs no evaluation. Against: a closed surface whose end rows differ but whose curves agree (a degree-elevated or
   reparametrised end) reads as open. The pin's sampled check would accept it.
2. health keeps the sampled `closes`. For: health reports flaws, and needs the pin's answer on any closed surface,
   including one with unequal rows. Against: it is Sampled (`Owed::SurfaceClosure`).
3. `closes` skips the jet when the mid point is far from the ends. For: no curvature read on ordinary lines. Against: none,
   since a line whose mid point is 2t away from its meeting ends is not a loop of radius at most t.

**Work counts** (instructions:u, two runs on one pinned core, before e04a0656 / after):
- scx-surface lib `health`: 10,200.14M / 10,200.18M (+0.0004%)
- scx-blend `nurbs_support`: 62,390.33M / 62,389.5M (-0.001%)
- scx-make `face_nurbs`: 1,090.26M / 1,090.43M (+0.016%)
- scx-make `nurbs_sheet_stitch`: 7,760.99M / 7,760.85M (-0.002%)

None of these is measurable. health reads 18 points plus a jet per short line where its copy read 18 points. unroll and
face_nurbs now build two iso curves (a copy of the end rows) where they compared the rows in place.

**Tests** (`scx-nurbs-surface/tests/closure.rs`, closed forms):
- `a_cylinders_seam_is_one_curve_exactly`: the u ends are one circle. The v ends are 1 apart (within 1.0, not 0.5).
  `closes` agrees.
- `ends_moved_apart_are_within_their_distance_only`: within d(1+1e-12), not within d/2.
- `equal_points_with_other_weights_are_not_one_curve`: verdict change 2.
- The hairpin test asserts `closes` too.

**Checks.**
- fmt
- clippy `-p` scx-nurbs-surface scx-surface scx-blend scx-make `--all-targets -D warnings`: clean
- full nextest of those four crates: 1639 passed, 18 skipped
- `xtask lint`: passed; `xtask sampled-ledger`: 32 sites, 55 cases
- difftest groups t_blend_replay t_fillets t_step_replay t_cadir_replay t_defeature_replay t_offset_replay t_slice7
  t_nurbs_surface* t_surface t_seam t_sheet: 47 passed, 1 ignored, no count file moved (the full difftest was skipped at the coordinator's word; the gate runs it)

**Bugs.** None found.

**Open.** (1) A certified `closes` for the rows-differ case (the certified check is exact only for identical rows).
(2) Certify `SurfaceClosure` from the ledger (PT67-70 Open 4).
## PT11g as built (12-02)

Builder PT11g, branch `pt11g`. Scope: the slanted chamfer, `report-chamfer-slanted-side-into-upright-corner#17` (`geom_crossing`, BL14h's two-end-face end).

**What the case needs.** The chamfer's end leaves onto two planes of the upright (faces 11, y=17.9, and 9, x=10) that meet along x, the upright's vertical corner line (edge 25). x crosses the chamfer plane once, at (10, 17.9, 26.879), 2.1 below the rails' ends, at uv (-4.268, 1.316): past rail 0 across the round (its domain is v within 0.965), not on it. So the search over the round's own domain finds nothing. The two cuts are each end face's line on the chamfer plane, rail 0's end to P and P to rail 1's end. They meet on the round's continuation past a rail. The sibling `front` case, whose side is not overhanging, crosses inside the domain (v 0.374) and already built.

**What the pin does.** The pin's end patch builds the round over its extended domain: the fillet solver grows the round's domain (`SetupOffsetExtension` and the domain extension in `fillet_solver/p1.rs` and `trace_reach.rs`), and the corner's end patch takes the faces' extended surfaces (`fillet_corner/p3.rs`, `extended_surfaces_map`). The two end-face cuts therefore meet at x's crossing even where that crossing is past a rail. The pin's volumes for `into` and `front` agree to 1e-11 (32608.370273).

**Built (`geom.rs` `round_cuts`).** When no crossing lies on the round, the crossing is searched once more over the round's domain grown across by its own width on each side (`Extent2d::expanded_vec`, v only). The cuts then run over that grown domain. One search, one cut path: the same nearest-to-the-rails'-ends rule and the same `cut_between` as BL14h. The cuts are the same exact plane cuts (Certified), so no Owed tag is taken. Only a round kind with a chart (plane, cylinder, cone, sphere, torus) continues as itself. A NURBS round ends at its knots, so it is not searched again, and its refusal costs what it did.

**Rejected: always search the grown domain.** That moved three built rows to refusals (15505 ×2 to BL7n, 4141 to `geom_crossing`): a nearer hit off the round outranks the one on it. The grown search runs only when the round's own domain has no hit.

| case | main | branch |
|---|---|---|
| report-chamfer-slanted-side-into-upright-corner#17 | unsupported `geom_crossing` | built, within the rig's tolerance of the pin (32608.370273) |
| report-drafted-peg-front-round-r2#3 | unsupported `geom_crossing` | same (NURBS round: not searched past its knots) |
| 22151-fillet-wing-cusps-tangent-chain-r2#5 | unsupported `geom_crossing` (pin refused) | same (torus round: x misses even the grown domain) |

No other `fillets_count` or blend replay row moves.

**Cost** (`instructions:u`, one filtered `t_fillets` run each on one core, `RAYON_NUM_THREADS=1`, raw, each including the 0.235G empty-filter run; main 822a0ec8 -> branch):
- into #17 (refused -> built): 0.5547G -> 0.5689G. The sibling `front` #17, built on main by the same path, costs 0.5677G, so the new build costs what the pin-equivalent one does.
- front #17: 0.5677G -> 0.5677G.
- peg front-round r2#3 (refused): 0.75087G -> 0.75087G (-0.4k).
- 22151 r2#5 (refused): 184.4009G -> 184.4009G (+24k, the torus's grown search).
- peg front-and-concave r2#5, 4141, 15505: within 35k of main.

**Open.** The peg's NURBS round needs the pin's extended round surface past its knots (sampled, an Owed if ported). 22151's x does not cross the round's continuation within one width; the pin refuses it too.
## NP1 as built (12-02)

**Built: a mitre turn of two analytic rounds on one curved support** (the pin's
`calc_nx2_vert_fillet_x_fillet`, the vertex between a FilletXFillet and a FilletXSideFace
edge), in `scx_blend::turn` (`exact_turn`, `exact_mitre`, `exact_side_turn`).

- **Classifier.** A turn vertex whose two runs are exact rounds (torus, cylinder) sharing
  one curved support face is no longer NotPlanar (`turn::exact_turn`): the support is not a
  plane, and either the side rails close at the vertex or one round is a cylinder whose
  side face is a plane cut by the other round's side face plane.
- **Close rails.** The shared rails' crossing `c` on the support and the side rails' ends
  are joined by a rib marched between the two rounds (`rib_march::between`, the pin's
  sampled intersection); both faces end Rounded on it.
- **Side turn (FilletXSideFace).** Where the side rails end further apart than the reach,
  the *deep* round is the cylinder: it runs on to its side face plane's cut (a circle where
  the plane is square to the axis, `corner::cylinder_cut`). The *shallow* round's side rail
  is trimmed where it meets the deep cylinder (`fv`, a distance root on the rail, not the
  pin's srf/srf intersection with a reference point). The mitre is marched from `fv` to `c`.
  The shallow face ends Rounded on the mitre; the deep face ends `SideCut` with the mitre
  and the cut circle as its ribs.
- **Exactness.** The rounds, rails and cut are closed form; the mitre is marched, so the
  case is Sampled under the existing `Owed::RibTangentEnd` (the march ends tangent on the
  support at `c`). No new record tag.
- **Room check cost (row BL40, release builds too).** The shallow face ends 0.003 mm off
  the plane of the deep round's side face, and the two share no vertex. The crossing test
  spent 15 million units (28 s) proving that pair apart. A *pair across a partner round* (a
  new face and a face it shares no vertex with, where one face of the same pass shares an
  edge with each) now shares at most `NEIGHBOUR_WORK` (2048 units) each on average, as
  neighbour pairs do; every other far pair is asked from the pass's whole budget, as
  before. An undecided pair builds, as before. Measured over fillets and replay: on main no
  far pair ran out of work (66 room calls, at most 78,391 units in one call); on the branch
  two partner pairs run out (851's, and one more pair whose case main proved clean), and no
  line moves.
- **Corpus.** 851-fillet-arc-and-upright#3 moves `setback - NotPlanar` to `built sampled
  owed=RibTangentEnd` (it passes the pin-volume gate). No other fillets or replay line
  moved.
- **Open.** 851-fillet-three-edges-at-knife-edge-arc-corner#3 is a three-round ball corner
  (BL64 ball patch), not a two-round turn: it shares no code with this row.
- **Cost (instructions:u, main 83404b45 / branch).** The case 1.29G / 3.51G (refused before,
  now built; the branch figure includes the harness's certified volume, about half of it).
  fillets ALL 5,128.0G and 5,128.2G / 5,130.1G and 5,130.3G (+2.1G, +0.04%), the case. No
  replay line moved; replay cost was not measured.

## PT15g as built (12-02)

Builder PT15g, branch `pt15g`. Scope: the cliff overflow for fillets `4365-fillet-top-outline-chain-ending-at-boss#3` and `4369-fillet-boss-base-arc-running-out-at-outer-wall#3`, whose run-out ends sit at a vertex of four edges where `runout::end_face` took exactly two others. Built on TB16's `Insert::extend_past`. The change is in the end-face path only (`runout.rs`, `insert.rs`, one line of `corner.rs`), not in `trace.rs`, so it merges with PT15e.

**The crowded end (`runout::end_shape`).** At the vertex, besides the round's edge, there are three edges: `a` between support `S_l` and the end face `F`, `b` between the other support `S_o` and a face `G` that is no support, and `c` between `F` and `G`. `G` is the boss's overhang underside. `S_l`'s rail leaves onto `F`. `S_o`'s rail runs out on its own face past the vertex, where `F`'s surface, continued below its edge `c`, cuts it. This is the pin's cliff overflow (`fillet_cliff_overflow.rs`, `close_removal_region`): the end face's surface continued past its edge. `end_face` keeps its two-edge shape and also returns `F` here. `end_shape` adds `S_o` and `G`.

**Its rail's end (`runout::crossing`).** `S_o` meets `F` at no edge at the vertex. So the run-out rail ends at its crossing with `F`'s whole surface (`on_surface`), taken over the same span as TB16's. The crossing must lie within the reach plus the rails' chord at the vertex.

**Its edges (`Insert::extend_crowded`).** The edges on `G` keep ending at the vertex. `a` is re-ended as before. A new edge from the vertex to the run-out rail's vertex carries `S_o` against `F`'s continued surface. It is marched by TB16's `continuation`, factored out of `extend_past`. It is Sampled under the existing `Owed::RibTrace` with `Origin::Vertex`. No new Owed tag. `refuse_ends` lets the end-face cut through at a crowded vertex.

**Flush cap first.** Where a face at the vertex is flush with the vertex's plane cap (PT6 lift 2, `corner::runout_cap`), the cap still ends the round, as on main. Without that guard, `4174-fillet-cylinder-base-arc-ending-at-block-edge#3` went from built truth to built Sampled through the crowded path. `runout_cap` now reads `runout::plain_end_face`, the two-edge shape only.

**What it builds.**

| case | main | branch | volume scx / pin |
|---|---|---|---|
| 4369-fillet-boss-base-arc-running-out-at-outer-wall#3 | BL10 End(RunsOut) | built sampled `RibTrace`, w=7814 | 26323.544132 / 26323.544135 |
| 4365-fillet-top-outline-chain-ending-at-boss#3 | BL16 Chain | same | |

- Both of 4369's ends take the crowded path. Every other fillets outcome line, including work units, matches main's (319 calls). `blend_replay_progress` passes with its count file unchanged.
- 4365 still refuses before its ends: its link traces only from a station an eighth in from the joined end (PT15e). With such a station added locally (not committed), 4365 builds through this path: built sampled `RibTrace`, w=21182, V=26142.508379 against the pin's 26142.508376. PT15e's record has the eighth-in start costing 333G on round-slot r0-9, so 4365 needs a trace start that reaches there at a bounded cost. That is PT15e's area (`trace.rs`), not this row's.

**Cost** (`instructions:u`, `perf stat -r 3`, one filtered `t_fillets` run each, `RAYON_NUM_THREADS=1`, pinned to one core, cpu_atom + cpu_core, raw, each including the 0.229G empty-filter run; main -> branch):
- 4369: 1.685G refused -> 3.721G built. The total includes the difftest's own volume check. The pin's op-only cost was not measured: no op-only knob exists in the difftest (as in PT15e).
- 4365: 0.2640G -> 0.2640G. 4174: 0.3006G -> 0.3007G (the flush-cap check). round-slot r0-9 (its #13 and #25 together): 278.70G -> 278.70G.
- Unchanged by this row, but seen on the way: on main that filter takes 278.7G. PT15e's record gives 0.313G for round-slot r0-9, and the main before PT15e took 0.31G. So PT15e's merge or a later main moved it. It is not checked further here.

**Pin map.**
- `blend/fillet_cliff_overflow.rs` continued end-face surface (`close_removal_region`) -> `runout::end_shape` crowded shape, `runout::crossing` on the whole surface, `insert::extend_crowded` (partial: the end face's surface is continued only along the one new edge, Sampled under `RibTrace`. No removal region is subtracted.)

**Open.** 4365's trace start (PT15e). The continuation edge's proof (`RibTrace`, as TB16).

## PT67h as built (12-02)

Builder PT67h, branch `pt67h`. Scope: the box_diff_cyl corners PT67g'd left refused (r1.0, `BL16 blend_unrolled Partway`), built the pin's way. Choice 1 of PT67g'd, only where a rail leaves past the corner; the exact-G1 face stays everywhere else.

**The leave (`overflow::past_nxn`).** At r1.0 a round's rail leaves its face past the concave N x N vertex. The pin has no overflow there: the corner's face cuts the rail off before the vertex. `plan_overflow` now accepts an `Overflow::Leaves` whose window starts at or past such a vertex, as `past_cap` does for caps (shared body `overflow::past`). With only that, r1.0 builds with the exact face at 6.6e-4 against the pin, over the 1e-4 tolerance.

**The fill (`concave_nxn::pin_fill`).** Where `overflow::leaves_past` holds for the corner's vertex, the face is the pin's `corner_blend_4` before WR-547/WR-613:
- K's side the straight uv line between its ends (the pin's plane cut, `create_uv_curve_on_face`);
- each side's cross tangent the pin's tangent field (`tangent_field_curve` / `SmTangentField`): the neighbours' end derivatives blended by `0.5 + 0.5 cos(pi t)`, projected into the side's support's tangent plane, built through IN3's `scx_surface::TangentField` (no private copy), fitted as a 4-piece cubic Hermite spline whose end derivatives are read just inside a stored end (`TangentField::fit_jet`, the pin's nonzero-tangent walk in `approximate_tangent_field`); homogeneous ribbon `w F + lambda c`, its ends the neighbours' homogeneous derivatives;
- the mean twist (`sm_CreateCoonsSrf`), `algebra::coons_mean` (the old `coons` and it share `algebra::blend`).

Tangent to the rounds only to the fields' fit, so its ribs are Sampled under the existing `Owed::MixedCorner` (accuracy the corner's tolerance). No new Owed tag.

**What it builds** (box_diff_cyl, volume relative to the pin):

| row | main | branch |
|---|---|---|
| r0.1, r0.25, r0.5, step2, source-file | built truth | unchanged (exact face, same volumes) |
| r1.0 | BL16 Partway | built sampled `MixedCorner`, +2.25e-5 |

Field pieces at r1.0: 1 -> -9.6e-5, 2 -> +1.6e-5, 4 -> +2.25e-5, 16 -> +2.31e-5. All rows in pin mode were tried: each was closer to the pin than the exact face (r0.5 1.0e-6 against 1.7e-5), but the exact face stays where it builds truth. fillets count unchanged; blend_replay count r1.0 line only.

**Cost** (`instructions:u`, `perf stat -r 3`, one filtered `blend_replay_progress` run, `RAYON_NUM_THREADS=1`, one core, cpu_atom + cpu_core, main 1d911062 -> branch):
- r1.0: 0.240G refused -> 29.93G built (16 pieces: 154.4G; the exact face with the leave accepted: 18.4G).
- r0.5: 12.619G -> 12.618G. All box_diff_cyl rows: 55.14G -> 84.83G, the difference being r1.0.
- Op only, against the pin (r1.0, same counting): scx's `blend_with` alone is 1.07G (the input 0.009G; the other 28.9G of the filtered run is the difftest's contract and volume checks on the built body). The pin's `ops::blend::blend` over all 18 edges of the same box less cylinder, built with `solidcore-ops` in a throwaway recorder example, is 101.5G (whole run 101.63G less 0.147G for the input and its volume). scx is about 0.011x the pin. The pin's volume of that run, 926.177, is not the goldens row's 925.949 (that row sets the curve-blend smoothing step, which the ops call does not), so the pin's figure is the same op on the same input but not the exact golden configuration.

**Pin map.**
- `p2.rs` `corner_blend_4` -> `concave_nxn::pin_fill` (partial: no WR-547 `make_coons_patch_tangent_to_sides`, no WR-613 `face_sided_or_bar`; the field fit is fixed, not adaptive).
- `tangent_field.rs` `TangentField` -> `scx_surface::TangentField` (IN3); `approximate_tangent_field`'s end walk -> `TangentField::fit_jet`, its fit -> `pin_fill` (fixed 4 pieces).
- `p1.rs` `create_coons_srf` (mean twist) -> `algebra::coons_mean`.

**Corpus cost, main 891fb4de -> branch** (same counting, whole progress runs `-r 3`; per refused case one filtered `fillets_corpus_progress` run):
- fillets ALL 5443.044G -> 5443.050G (+0.0001%). blend_replay ALL 190.789G -> 220.481G: +29.69G, which is r1.0 now built (0.24G -> 29.93G).
- The six most expensive refused fillets cases, unchanged: round-slot r0-9 278.701G -> 278.701G, cov-junction-y-junction-120 239.207G -> 239.206G, 22151 r2 157.444G -> 157.444G, 14755 68.205G -> 68.205G, 4143 59.159G -> 59.159G, drafted-peg front-and-concave r2 33.918G -> 33.918G.
- All 76 fillets cases with a non-built row: largest rise +0.054% (5835 sloped basin, 1.1037G -> 1.1043G); none over 0.5%.

**Open.** WR-547 and WR-613. An adaptive field fit. Why the exact face misses at r1.0 by 6.6e-4: the two faces are different G1 fills, and the pin's is the reference.

## PT-tess as built (12-02)

Builder PT-tess, branch `pt-tess`, after c742cbbae (NURBS face grid, chord only) and f1ae7056c (crack check). Scope as built: the first gap in the brief's order, NURBS and procedural faces refused under the app's normal display options. The pin's display tolerance (`MeshTolerance::display`) always asks for an angle (`DISPLAY_ANGLE`, 20°), and scx refused every NURBS face under any angle bound, so every NURBS display was a refusal.

**What was built.** `scx-tess/src/grid.rs`: each box's enclosure now also bounds the normal's turning rate in the scaled `uv`, `τ = M·tr^{3/2}/det` (`tr = |s_u|² + |s_v|²`, `det = |s_u × s_v|²` as interval lower bounds, `M` the second-partial bound the chord already uses). A triangle passes when `τ` times its longest scaled side is at most the angle; the lattice side is cut to `SIDE·a/τ`. The angle stays a proved bound along every triangle side (the pin's is sampled, with a floor and relaxation for crowded faces; scx does not relax). Refused by name (`FaceKind`) under an angle bound: a C0 knot line inside the face (the normal jumps), and a box whose `det` cannot be proved positive (a pole). Chord-only meshing is unchanged: the turn enclosure runs only when an angle is asked.

**Tests (truth, no pin numbers).** `tests/nurbs.rs`: `an_angle_bound_holds_on_a_nurbs_face` (a C1 bumped block top at angles 0.3 and 0.1, chord 0.01: oracle closed, chord bound held, every top-face side turns at most the angle between its corner normals and at seven interior surface samples, and the mesh is finer than chord-only at small angles); `an_angle_bound_on_a_creased_nurbs_face_is_refused` (the C0 double-knot top, refused by face id).

**Cost (instructions:u, one core, before / after).** Difftest `t_mesh` 110,688,298,863 / 110,689,125,160 (+0.001%, noise). scx-tess test binaries unchanged within noise (curved 46.695G / 46.696G, face, truth, wire, unit, tp_src_e) except `nurbs`, 0.38G / 22.9G, all of it the new angle test. Chord-only faces do no new work.

**Gap table (pin feature, scx status, est size).**

| Pin feature | scx status | Est |
|---|---|---|
| NURBS/procedural face mesh under chord (PT1/PT3 core) | done (grid.rs, CDT plus refinement instead of the pin's structured grid) | - |
| Same under an angle bound | done, this row | - |
| Angle at poles (`pole.rs` normals) | missing: refused by name | 300 |
| C0 knot lines under an angle: crease lines as CDT constraints | missing: refused by name | 250 |
| Procedural faces with `delta > 0` under an angle | partial: the turn is the net's, not the exact surface's (blends are exact) | 200 |
| Trimmed-face layouts (cutgrid, pieces, seam, tangle, motorcycle, collar; PT2) | replaced by CDT over sampled loops; no corpus refusal known | verify first |
| Coons / shape (PT4) | replaced (no structured patch path); a speed row only if profiles show it | 900 |
| Options and plan: `MeshTolerance::display/export`, `TessPlan`, `PlanStats`, preview (PT5) | missing | 800 |
| Min-angle shaping (`MeshSpec`, `MESH_MIN_ANGLE` 25°) | missing | 500 |
| Isoparm lines with trim clipping (PT28) | missing | 600 |
| Display simplification (PT42) | likely covered by `scx-mesh::reduce` (quadric collapse); check API overlap | 0-300 |

**Open (next rows).** Poles and creases under an angle; the procedural `delta > 0` caveat; PT5 options/plan/stats and min-angle shaping; PT28; PT42 overlap check.
## PT15f as built (12-02)

Builder PT15f, branch `pt15f`. Scope: fillets case report-drafted-peg-front-round-r2#3 (`geom_crossing` on main, pin built V 8265.751167), the third end-corner `Crossing` of PT15d. It builds Sampled `RibTangentEnd` (PT11d's tag, no new Owed) at V 8265.751167, the pin's volume.

1. `geom::round_cuts`: a bounded NURBS `x` that `flat::line_of` proves straight (within the approximation resolution) is read as its line, so the widened search runs past the domain's end, as the pin's extended edge does. The crossing lies at rail 0's end (t 1.18 of [0, 1]) and BL14j's single cut runs. Other curves are unchanged. This is the only `round_cuts` change; PT15c's `PastEnd` cut sits on a different path.
2. `insert::extend_straight`, beside `extend_past`: where `reend` finds a vertex whose foot clamps at a bounded straight NURBS edge's end (beyond `reach`), the edge is extended as the pin extends it. The new vertex must lie on the line within `reach` and past that end. The edge's curve becomes the `Line` over its grown interval, and its pcurve on each face becomes the `Line2` through the kept end's uv and the new vertex's inverted uv (periodic u/v aligned). Each pcurve is checked against the line at three inner points within the face tolerance, else the trim is refused as before.

3. `corner::mixed_rounds`, checked in `blend_once` before the BL11 two-pass path at every corner routed `Built(Mixed)`: the pin's Mixed corner of rounds (`blend::blend_corner::mixed::classify_mixed`, refused in the fillet session before either round is built, pin #22151 `MIXED_ROUNDS_NOT_BUILT`). The shape: two blends of opposite convexity, not both chamfers, whose edges leave the vertex along one tangent (either sense, the pin's `test_g1_continuity`, 10 degrees); their common face `T` a plane, their other faces distinct; and the vertex's one other edge, the seam, joins those two faces, or, of two other edges, the seam on the convex blend's other face and an edge beyond on the concave blend's share one face between them. The seam (and the edge beyond) is straight (a `Line`, or a NURBS `flat::line_of` proves straight) and its faces meet tangentially at the vertex; the edge beyond leaves the vertex opposite the seam. A match is refused as `InsertError::MixedRounds` (`blend_mixed_rounds`, Unsupported). The test is topology, one tangent per edge, one edge reading per seam edge and a line test; it costs nothing measurable.

Corpus (t_fillets, blend_replay; against main d433be895, merged with 0594d48c): the peg case moves unsupported to built. The two pin-refused cases that 1 and 2 let past the crossing, 22151-fillet-wing-cusps-tangent-chain-r2#5 and report-drafted-peg-front-and-concave-rounds-together-r2#5, now refuse at 3 with the pin's own reason (`blend_mixed_rounds`), before either BL11 pass traces. Every other case keeps its scx and pin outcome.

**Cost** (`instructions:u`, one pinned core, t_fillets filtered to each case, main d433be895 against `pt15f`, both built the same way): the peg file 0.751e9 to 4.97e9 (it refused at the crossing, now builds; the pin's whole recorder run of the same call is 0.788e9, 0.709e9 above its run with the answer recorded, so whole run to whole run scx is about 6x the pin. Neither side is op-only (scx's run includes its truth checks, the volume integrals among them); how much of the 6x is the op is Open); the 22151 file 184.4e9 to 153.6e9 (-17%); the peg-together file 49.4e9 to 33.1e9 (-33%); whole corpus 5117.0e9 to 5074.1e9 (-0.84%). Without 3, 22151 rose to 230.3e9 (+25%) and peg-together to 50.5e9 (+2.3%): after 1 and 2 the concave pass of BL11 built, and the convex pass's own `plan_kept` (its trace) ran before its corner refused `End(RunsOut)`. There was one `blend_once`, not a retry ladder. Refusing where the pin refuses, before the passes, removes that trace and the concave pass too, so both files now cost less than on main.

## PT11h as built (12-02)

Builder PT11h, branch `pt11h2` (on main 364a84be, after PT15f). Scope: `report-drafted-peg-front-round-r2#3`, built through the pin's own mechanism, with PT15f's straight-edge path replaced (one implementation, per the coordinator's ruling).

**What the pin does.**
- The end patch takes the end faces' extended surfaces and curves (`fillet_corner/p3.rs`, `extended_surfaces_map`).
- A tangent seam's edge is extended along its own curve by twice the reach (`fillet_geom/p5.rs` `calc_edge_on_tangent_seam`, `SM_CT_CINFINITY`). The extended faces' intersection (`calc_edge_on_extended_edge_with_surfaces`) is used only where the seam is not tangent.

**Built.**
- `geom.rs` `round_cuts`: a NURBS x whose search interval passes its knots is continued as its end pieces (`NurbsCurve::extended`), the same natural continuation `Ctx::end_box` gives the end faces. The peg's crossing lies at t 1.18 on x's [0, 1]. PT11g's grown search no longer requires a round kind with a chart, because `scx_surface::extend` continues a NURBS round as itself.
- `insert.rs` `extend_past` and the new `continued`: a rail end that lies on both faces of a NURBS tangent seam (the peg's cone/cone edge 4, from z 10 to the rail's end at z 8.17) is reached by extending the seam along its own curve, on that end's side only. The rail's end is inverted on the extended curve within `reach`. The pcurves on both faces are exact, from `pcurve_of`, which also checks that the curve lies on each face. Otherwise TB16's march runs as before.
- `Extension.both`: whichever face takes a rib at such a seam closes its gap with it; the other face closes its gap alone.
- Everything is exact, so no Owed tag is taken. The row is Sampled only through its existing `RibTangentEnd` rib.

**Removed: PT15f's straight-edge path.** These are removed: the `flat::line_of` read of a bounded straight NURBS x in `round_cuts`, and `Insert::extend_straight`, which `reend` called. The peg builds through the paths above only. PT15f's `corner::mixed_rounds` (the pin's `classify_mixed` refusal) stays. It refuses 22151 r2#5 and the peg-together r2#5 before any crossing search, so x is continued on every round kind. An earlier PT11h draft without `mixed_rounds` kept the continuation to NURBS rounds, because on the torus rounds of those two cases it reached a later refusal at up to +25%.

No `fillets_count` or blend replay row moves against main.

**Cost** (`instructions:u`, filtered `t_fillets` on one core, `RAYON_NUM_THREADS=1`, raw, each including the 0.235G empty-filter run; main 364a84be -> branch):
- peg front-round r2#3 (built either way): 4.9823G -> 4.9753G.
- 22151 r2#5, peg-together r2#5, 4365: within 1.4k of main.
- 4369: +0.39M (+0.01%).
- ALL t_fillets: 5283.207G -> 5282.962G (-0.005%).

**Open.** The pin's extension factor (`surface_extension_factor` × domain size, upstream 1.5; 0.2 across a periodic direction) in place of PT11g's one-width growth. In the pin it applies to the solver's base surfaces, not to this search.

## PT-tess2 as built (12-02)

Builder PT-tess2, branch `pt-tess2`, after PT-tess. Scope as built: the two angle-bound refusals PT-tess left (poles, C0 creases), and the corpus check that the CDT covers the pin's trimmed-face layouts (PT2) and Coons patches (PT4). PT5 (options, plan, stats) is not started.

**Corpus check first.** A local probe (not committed) tessellated every body the replay suites hand to the contract and check, at a chord of 0.5% of the box diagonal, chord only and display (20°). Suites: blend, booleans, cadir, defeature, fillets, local, offset, sketch, slice7, step, taper replays; `t_mesh` and `t_slice` already fail on any tess error. Of 744 bodies, no refusal names a trimmed layout or a patch shape: every trimmed face the corpus has meshes through the CDT, so PT2 and PT4 stay "replaced". Before this row: chord-only refusals were defects (Crossing 8, Crack 4, Duplicate 3, Refinement 2) and Hyperbola/Parabola edges (9); display added `FaceKind` on Procedural (25) and NURBS (12) faces. After this row, same probe: no body that meshed before refuses now. Display `FaceKind` refusals fall from NURBS 12 to 2 and Procedural 25 to 12 (faces whose only blocker was a crease or pole); chord-only, one fillet body that failed with Refinement now meshes and one moves from Refinement to Duplicate (still a defect); the rest (Crossing 8, Crack 4, Duplicate 3, Hyperbola/Parabola 9) are unchanged. A first run found 13 new Duplicates, two causes now fixed: the lattice laid after the crease stops (its points on the line doubled them) and one edge's breaks from its two faces landing a few ulps apart.

**Poles.** `grid.rs` `pole_turn`: at a pole `v = v0` (a domain side whose control row is one point, knots clamped) `s_u = (v - v0) h` with `h` the mean of `s_uv` toward the pole, so the unit normal is that of `n' = h × s_v`. Its rate is bounded by `|D n'| / |n'|` with `h` in `s_uv`'s enclosure over the box grown to the pole, `∂h` in those of `s_uuv` and half `s_uvv`. Unlike `τ = M tr^{3/2}/det`, whose `det` vanishes like `(v - v0)²` (a first try with a normal cone at the pole proved the pole cells but left millions of lattice points in the ring around them), the divisor stays away from zero, so the same per-triangle test (`turn · longest side <= a`) proves triangles at and near the pole. A box where neither rate is proved is quartered; a face with one left is refused. Pole corners take the pin's `PoleRule::Limit` normal: the surface's limit along the triangle's way in (`curved.rs` `pole_normal`, `d = s_uv × s_v + s_u × s_vv` at the foot), also for analytic spheres and cone apexes.

**Creases.** A knot line of multiplicity at least the degree is kept as triangle sides instead of refused: edges are sampled where their pcurves cross it (sign changes over 64 steps, bisected to the last bit), boundary points within 1e-9 of the span are moved onto it, a pole line crossed gets a point, and each stretch inside the face (ray parity) goes into the CDT as slit segments (each twice, so the region parity ignores them), cut at the cell lines, at the lattice's own points on the line (the lattice is laid first, so no slit passes through a point) and at the lattice side. Breaks one edge gets from its two faces within a billionth of the curve's span of each other, or of a piece's end, are one cut (two samples there were one `uv` point: the CDT's Duplicate). Every triangle then lies on one side and its box holds that side's partials. A corner on a crease takes the normal of its triangle's side (`Points::sided`). Under the chord alone the crease is kept too when it can be; a crease the boundary crosses between samples away from a pole is refused under an angle and read as before under the chord. Finding: the chord bound's Taylor form needs C1 along a triangle, so a chord-only triangle across a C0 line was not proved before; with the crease kept it is.

**Tests (truth, no pin numbers).** `tests/nurbs.rs`: `an_angle_bound_holds_on_both_sides_of_a_crease` (the C0 bumped top at 0.3 and 0.1: oracle closed, chord held, no triangle crosses the line, corners on it, every side's sampled surface normals from its own side within `2 sin(a/2)`, every corner normal the surface's from its side) replaces the refusal test; `an_angle_bound_holds_at_the_poles_of_a_nurbs_sphere` (a sphere whose faces are their exact rational NURBS, double knots at the quarter arcs: oracle, chord, every side's true normals within `2 sin(a/2)`, every corner normal the true one, poles included). The angle test's cost was trimmed: chord distance `|â - b̂|` against `2 sin(a/2)` instead of `asin`, each side once, 3 interior samples instead of 7.

**Cost (instructions:u, one core, test profile, before → after).** scx-tess `nurbs` 114.9G → 72.8G: the angle test 114.5G → 17.9G, the crease test 17.9G (was a 2M refusal), the sphere test 36.6G (one angle; the poles' proof is the same at any). `curved` 46.71G → 46.89G (+0.4%) and `truth` 14.21G → 14.34G (+0.9%): pole corners now take the limit normal. `face`, `wire`, `scx_tess`, `tp_src_e` within 0.02%. Difftest `t_mesh` 110.690G → 110.691G, passing.

**Gap table update.** Angle at poles: done. C0 creases under an angle: done (refused only when the boundary crosses between samples). Procedural `delta > 0`: unchanged. PT5 options and plan: missing, next. Open defects the probe found (not tess rows): Crossing, Crack, Duplicate and Refinement on a handful of blend/fillet bodies, and Hyperbola/Parabola edges with no sampler.

## BL16-cove as built (12-02)

Builder BL16-cove, branch `bl16-cove` (on main e6c4fc15). Scope: the four cove-end rows refused as `BL16: blend_unrolled Partway`, all pin=built: `report-{round,chamfer}-inside-corner-ending-on-coves#13` and `22821-{round,chamfer}-concave-edge-ends-on-split-cove#2`.

**What the pin does.** `fillet_corner/topology/nx1_end.rs` `finish_nx1_end`: an Nx1 end whose end face holds neither side edge alone. The round's end is cut across the end faces' surfaces, extended, wherever the rails leave. That includes a face beyond an end face that a rail runs past onto (the report's rail 1 leaves the upright onto the face above it; the cove cylinder is split in two along the ledge's level).

**Built.**
- `corner::end_chain`: the end faces a round's cut crosses in turn, at a vertex whose two end faces meet along an edge (`two_end_faces`). It runs from rail 0's face to rail 1's, with a face beyond either end face, so 3 or 4 faces. It is topology only, and `shared_edge` moved beside it.
- `geom.rs`: `EndAt::Cuts` carries a `Chain` (up to 4 faces, 3 edges), and BL14h's two faces are the 2-face chain. `FaceEnd::Cuts` holds `edges`/`faces` slices. `round_cuts` crosses each chain edge in turn: past BL7n-b's run-past, an away edge's crossing may lie beyond its end by up to the round's width, and in-interval hits are preferred. It drops a piece whose crossing falls at a rail's end (BL14j). A lone piece is cut extended over the rails' ends.
- `geom.rs` caps: an OnEndFace end whose leaves form a chain takes the chain's cut, not BL14i's free cap at the vertex station. The free cap left the report's volume 0.0075 (round) / 0.024 (chamfer) off. The pin cuts across the faces.
- `plan.rs` `past_end_faces`: a leave onto the face beyond is not an overflow when the end forms a chain.
- `insert.rs`: each chain edge not among the corner's others runs past as in BL7n-b (`run_past`, several per vertex). `cut_rib` adds every chain face to the rib's end vertices. `refuse_ends` fits the supports' two edges plus each chain edge at the vertex.
- Rounds stay Sampled under the existing `RibTrace` tag, so no new Owed tag is taken (35 and 46 stay free). Chamfers are exact (truth).

**Corpus.** The four rows move from unsupported to built. Round volumes are 20129.536729 against the pin's 20129.536727 (report) and 32616.195659 against 32616.195662 (22821). The chamfers are at truth. No other `fillets_count` row moves. `3369-fillet-edge-ends-on-tangent-seam#3` (built either way) now takes the 3-face chain.

**Cost** (`instructions:u`, filtered `t_fillets` on one core, `RAYON_NUM_THREADS=1`, raw, main e6c4fc15 -> branch):
- Built rows: report round 0.275G -> 22.29G (refused at once before; the build and its sampled checks); report chamfer 0.363G -> 0.385G; 22821 round 0.266G -> 1.234G; 22821 chamfer 0.358G -> 0.384G. 3369 0.2890G -> 0.2962G.
- round-slot r0-9: 271.490G -> 271.484G.
- Refused cases the new code reaches (probe: `end_chain`, `round_cuts`, `past_end_faces` hits per case): 14755 -74k, every-block-cylinder -4k, 1207, the wider-than-a-round pair and 1080 loop-4/r4-4 +0.6k to +9k, and 18823 windows (15), 1080 loop-2, 1080 r4-2 and the two 5835 refusals +23k to +30k (at most 0.0016%). Run-to-run noise is about 1k. Refused cases the new code never reaches move -18k to +2k between the two binaries. Disabling `past_end_faces` on 5835 4-mm recovers only 4k of its +27k, so the rest is not added work on that path. Its source is Open.
- ALL t_fillets: 5285.575G -> 5308.394G (+0.43%). The four rows that now build add 23.04G. Everything else is -0.22G.

## PT5 as built (12-02)

Builder PT5, branch `pt5`, after PT-tess2. Scope as built: the pin's mesh options (`MeshTolerance`), the display plan (`plan`, `TessPlan`'s methods) and its stats (`PlanStats`), and the preview budget, in scx-tess's design. Not built: `MeshSpec`, `MESH_MIN_ANGLE` and the Ruppert-style shaping of pin `spec.rs` `mesh()` (left for its own row).

**Options (`tolerance.rs`).** `MeshTolerance { chord, angle }` with the pin's `chord`, `display`, `display_of` (1/1000 of the body, at least 1 µm, 20°), `export_of` (1/5000, chord only), `preview(size, detail)` (1/100 over `detail` clamped to 1..8) and `key`; `DISPLAY_ANGLE` (π/9), `DISPLAY_ANGLE_FLOOR` (1e-3) and `MIN_DISPLAY_ANGLE` (1°) are public. `spec(size, resolution)` makes the pin's rules: the chord raised to a millionth of `size`, the angle raised to one degree, and a new `TessSpec::with_angle_floor(chord × 1e-3)`. `extent(body)` is the pin's size: twice the largest distance from the centroid of the vertices and each edge's quarter, half and three-quarter points, so it does not change when the body is turned. Two differences from the pin, on purpose: a chord that is not finite and positive is refused (`TessRefusal::Chord`) where the pin meshes at 0.05 mm, and an angle that is not finite and positive is refused (`TessRefusal::Angle`) where the pin drops it.

**Angle floor (`spec.rs` `turn_at`).** The pin's angle binds only where its turn sags above the floor: `r (1 - cos(a/2)) > floor`, with `r` the smallest radius in play. Honored at conic edges (the bluntest radius, `a/ratio`), at the face need of an edge's faces (`1/κ`), and on the four curved kinds' rules (`ruled_step`, `round_side`, `bound`: a ruled face reads its widest corner radius, a round its own). NURBS and procedural faces and NURBS edges keep the angle everywhere: they have no single radius to read, so they stay stricter than the pin. With no floor (every spec made by `TessSpec::new`) nothing changes.

**Plan (`face.rs` `plan`).** `plan(body, spec, budget, stop) -> (Mesh, PlanStats)`. There is no `TessPlan` split: the pin's plan holds `uv` points that `evaluate` lifts, while scx-tess evaluates as it meshes, so `plan` returns the mesh and the pin's plan methods live on `Mesh`. A face with no bound, a face on an edge that could not be sampled, or a face whose own meshing is refused or found defective is left out whole (its triangles, points, normals and bound rolled back) and named with its typed cause; the rest is meshed. Budget and stop still end the run. On a body it meshes whole, `plan` gives `tessellate`'s mesh bit for bit. `PlanStats { planar, curved, grid, unmeshed, unsampled_edges }`: the pin's `planar`, `delaunay` and `structured` counts, and its refused lists with causes. The pin's `lenient`, `over_tolerance`, `kept_strict`, `edges_capped`, `averaged_poles` and `unshaped` are not built: each counts a mesh that does not hold its bound, and here such a face or edge is refused instead.

**Mesh methods (`mesh.rs`).** `faces_with_triangles(slots)`. `transformed(motion)`: a proper or improper rigid motion only (`TessRefusal::Motion` otherwise, at `is_rigid(1e-9)`); a reflection reverses each triangle's winding and its corner normals so the mesh stays outward; each chord bound grows by the motion's allowed stretch and the rounding of the moved points (`6 ε (|t|∞ + 3 (1 + s) max |p|∞)`). The pin's `vertex_count` is `positions.len()`.

**Preview (`preview.rs`).** `PreviewBudget`: `admit(faces)` (one triangle per face at least) and `charge(mesh)`, refusing with `TessRefusal::Preview` past the budget and `TessRefusal::NotFinite` for a point that is not finite, charging nothing on refusal.

**Wire (`wire.rs`, `edge.rs`).** `wire_for` and `sample_edge_for` take the faces being meshed, so an edge's need is read only from the faces kept; in a plan an edge that cannot be sampled is recorded and the loop goes on. `TessError::ends_run` tells budget and stop apart from a refusal.

**Tests (truth, no pin numbers).** `tests/plan.rs`: the spec's rules, refusals and key; `extent` bounds a sphere and does not change when a block is turned; the angle floor drops facets only where the turn sags below it (a 0.05 mm pin and bead: fewer triangles, closed, within the chord; a floor below the sag and every body at its own scale give the same mesh bit for bit); `plan` equals `tessellate` on five bodies at two chords with counts summing to the faces; budget and stop end a plan; turned and mirrored meshes stay closed and outward with bounds widened only by rounding, and a scaling is refused; the preview budget. No test body is left out by a plan: the leaving-out path has no fixture yet (open).

**Meshes.** No existing mesh changes: every existing scx-tess test passes unchanged and `t_mesh` passes. The only results the pin's defaults would set differently are the two refusals above (bad chord, bad angle) and the angle kept on NURBS without a floor.

**Cost (instructions:u, one core, test profile, base 0d2a65c4 → branch).** scx-tess `curved` 46.903G → 46.892G (-0.02%), `face` 505.08M → 505.22M (+0.03%), `nurbs` 72.797G → 72.796G, `scx_tess` 272.90M → 272.91M, `tp_src_e` 1.308M → 1.311M, `truth` 14.342G → 14.345G (+0.02%), `wire` 59.36M → 59.56M (+0.34%: the kept-faces filter per edge use). New `plan` 2.016G. Difftest `t_mesh` 110.693G → 110.698G (+0.005%), passing.

**Gap table update.** PT5 options, plan, stats, preview: built. Open: `MeshSpec`/`MESH_MIN_ANGLE` shaping; a fixture a plan leaves a face out of; the angle floor on NURBS faces and edges.

## PT26d as built (12-02)

**Scope landed.** PT26b's Open items, as the PT26d brief lists them:
- the pin's `chord_crossing_from_sampling`, with what it needs to close a region at a sampled tangent touch;
- the near-copies and periodic-fit profile rows in the harness (the tangent-touch row was tried and stays unsupported, Open);
- the solver kinds that needed a new shape: Smooth, PatternPoint with directions, and ArcLength and PointAlong on arcs, with atan2, sin and cos through scx's existing `Scalar`;
- item 4, the spline curve-operand Constraint: designed below, not built.

The chord check rests on samples, so it is Sampled, with the new `Owed::ChordTouch` (record tag 36, `chord_touch`). The solver kinds are closed-form algebra and are not Sampled.

**Built.**
- *Chord touches* (`scx-planar`):
  - `profiles.rs::chord_crossing_from_sampling` takes a chord of an ellipse arc or a cubic and an input line, arc or circle. It applies when one end of the chord lies on the other curve's carrier (within the zone) and the other end lies off it. If the curve between the chord's ends, read at 15 inner points (`CHORD_SIDE_SAMPLES = 16`), is nowhere more than the zone to the far side, it gives the end on the carrier.
  - The arrangement's `cut` takes this as its decided touch. It keeps only meets within `SAMPLED_NEAR` (100) zones of that end, merges two such meets to their midpoint, and records the touch point in `Cuts::touched`.
  - At a recorded touch, the trace's heading comes from the exact curve (its tangent, and its bend by a central difference of the derivative) rather than from the chord. The chord dips inside the circle it touches, so its own heading turns the wrong way.
  - `regions` now takes an `exact` map. Each traced ring gets its exact curves back (`exact_loop`) before `Region::new` checks it. Chord rings cross the touched arc, so a check on chords is undecided. `boolean` passes the identity.
  - `Profiles::basis` is `Sampled { owed: ChordTouch }` when any touch was taken, and `None` otherwise.
- *Solver kinds* (`scx-sketch`, `Constraint`):
  - `PatternPoint` gains `directions: [Option<PatternDirection>; 2]`. Each direction moves the copy `distance[0]` along the line's unit and `distance[1]` across it, after the turn. That is 4 locals per line, so up to 14. A direction line of no length is `Degenerate::CoincidentLinePoints`.
  - `ArcLength { centre, start, end, length }`, 6 locals, 1 row: `|s - c| theta - length`. `theta` is the counter-clockwise turn from `c -> s` to `c -> e` in `(0, 2 pi]`.
  - `PointAlongArc { p, centre, start, end, t }`, 8 locals, 2 rows: `p - c - R(t theta) (s - c)`.
  - Both arc kinds share one `ccw_turn` body: `pi + atan2(-cross, -dot)`, whose cut is at no turn, lifted by a full turn when at most `FULL_TURN_ZONE` (1e-12, the pin's lift). An interval across the cut is `[0, 2 pi]`, which holds the full turn.
  - `Smooth { at, a, b }` with `SmoothEnd::{Line, Arc}`. Two lines give 1 row; with an arc end there are 3, and 10 locals at most.
    - The tangent row is the cross of the ends' tangents times their mean length over their product. A line's tangent is `b - a`; an arc's is `at - centre` turned a quarter.
    - Two arcs add the bend rows `(c_a - at) r_b / r_a - (c_b - at) r_a / r_b`. These are the curvature vectors' difference, scaled by `r_a r_b` to a length.
    - A line and an arc add the arc's `(c - at) / r` times the line's length. This is never zero, so the pair is inconsistent, as the truth is.
- *Shape.* `MAX_LOCAL` rises from 8 to 16 and `MAX_ROWS` from 2 to 3. `residual` is generic over the length of its local array and over its row count, reads locals past it as zero, and is `#[inline(always)]`, so each width's `linearize_n` has it inline, as when it was small. `Linearized` is a `Narrow(Lin<8, 2>)` or a `Wide(Lin<16, 3>)`: every kind that fits 8 locals and 2 rows (all but `Smooth` and a `PatternPoint` with a direction) keeps main's size, and `Rows`, `value` and `enclose` follow it. `linearize` keeps per-width `Grad`s at 2, 4, 6 and 8 locals over an 8-long array, as before, and 10, 12 and 16 over the full one. The existing kinds keep their widths.
- *`System::add` refusals:*
  - new `NotAnEnd`: a Smooth point that is not an end of each of its lines, or is an arc's centre;
  - a non-finite or negative ArcLength is `BadDistance`;
  - a PointAlongArc share outside 0 to 1 is `BadFraction`, and the point being one of the arc's own points is `OwnPoint`;
  - a non-finite direction distance is `BadDistance`.
- *Harness* (`t_sketch_replay.rs`):
  - new piece `Piece::Fit`: open or closed spline through points, as cubics by the global C2 interpolation (`fit_cubics`, de Casteljau `split_cubic`);
  - `ProfileWant::at` checks that exactly one region holds a point, and that its area is within a tolerance;
  - `pin_touch_profile_cases` adds two pin tests: the near copies (region about (30, 0), area by Green's theorem over the bisected sub-cubic, within the pin's bound 6e-3) and the periodic fit (lens and inside, 1e-9).

**Decisions** (proposed rulings).
- *Exact parameters, not the pin's closest point.* The pin finds the chord's parameters at its ends by a closest-point search. scx's chords carry `s0`/`s1`, so the samples lie at exact parameters. The Owed is the same: the samples bound nothing between them.
- *Exact curves before the region check, for every general profile.* `regions` restores exact curves before `Region::new`, not after. This is the pin's order ("sample, cut, restore exact"). It changes which curves the check reads for every `find_profiles` region, including ones with no touch. The areas and containment that come out are those of the exact curves, which were already reported, so no row's result moved for that reason. Only a loop that becomes part of a region is restored: every outer loop, and a hole where it is placed. A first build restored every traced ring, and the exact work (the Ivl products of `exact_loop` and of the check on exact curves) doubled on `a_line_crossing_a_spline_at_a_shallow_angle_keeps_the_exact_curve`, which has two dropped rings (see Work counts). Where holes are to be placed, an outer loop is placed against its flat ring (as before) and its exact ring is built once, at the end; the exact ring stands in where the flat one is undecided (a sampled touch). With no hole to place, the exact ring is built once and kept.
- *Exact headings only at recorded touches.* Elsewhere the chord's heading decides the turn, as before, so the work is unchanged away from touches.
- *Smooth between a line and an arc is a contradiction, not a refusal.* The pin's rows have no root there, and scx's do not either. The earlier draft row `c - at` had a false root as the radius shrank to zero, and the solve found it. The length-scaled unit row has none. `analyze` reports the system as inconsistent.
- *Signed ArcLength, counter-clockwise in `(0, 2 pi]`.* This is the pin's convention, with its lift. A caller with a reversed arc swaps the ends, as for ArcSweep.
- *Trig on unknowns through `Scalar`.* `Scalar::atan2` and `sin_cos` already carry `f64`, `Ivl` and `Grad` in one body. Nothing new is added to `scx-num`'s Scalar.
- *Item 4, the spline curve-operand Constraint (design, not built).*
  - *What the pin does.* PointAlong on a spline holds `p = spline.point_at(t)` with the spline's points as unknowns. Tangent to a freeform curve finds the curve's closest parameter inside the residual on every evaluation and rows the line's direction against the curve's derivative there. Both read the whole spline: a control spline through its B-spline basis, a fit spline through the global interpolation solve, so one row can depend on every point of the curve.
  - *Proposed shape: span-level rows plus derived controls.* scx keeps `Constraint` `Copy` with at most `MAX_LOCAL = 16` locals. A cubic span has 4 Bézier controls (8 locals). Two new variants:
    - `SpanPoint { p, span: [PointVar; 4], t: f64 }`, 10 locals, 2 rows: `p - B(t)`. The Bernstein weights are constants, so the row is linear.
    - `SpanTangent { span: [PointVar; 4], t: Var, a, b }`, 13 locals, 2 rows: `cross(b - a, B(t) - a)` and `cross(b - a, B'(t))`, length-scaled as the other line rows. The touch parameter is an unknown of the solve, started at the closest parameter when added, not a closest-point search inside the residual: polynomial in `t` and the controls, so `f64`, `Ivl` and `Grad` share one body with no trig and no branch on the unknowns.
  - *Splines map to spans when added.* A `System::spline` builder gives each span its Bézier controls:
    - control splines (uniform cubic B-spline, open or closed): each Bézier control is a fixed combination of at most 3 B-spline points, so the builder adds derived control variables and one linear row each (at most 8 locals);
    - fit splines: the derived controls are tied to the fit points by the interpolation equations, which are banded (each row reads 3 or 4 neighbours; the closed fit's wrap is the same band, cyclic), not a dense solve.
    The derived variables and their rows come in equal numbers, so the dof count is unchanged; `analyze` reports them as determined.
  - *Refusals.* NURBS weights, degrees other than 3 and handle splines are refused by name until ported (`SystemError::Unsupported` naming the pin's `CurveKind::Spline` field). A parameter outside the span is refused when added.
  - *For.* One generic residual per row and no new Scalar capability; exact algebra, so no Sampled tier and no Owed; spans reuse `scx_planar::spline`'s Bézier conversion. *Against.* Derived controls add columns (8 per span) to every system with a spline operand; the touch parameter as an unknown can slide past a span end, which the solve must refuse (a bound row or a typed `Degenerate`) rather than clamp; the pin's whole-curve closest search is replaced by a per-span touch picked when added. *Open.* Whether a touch that leaves its span re-picks the span (a system change between solves, the pin's behaviour) or is refused.

**Pin fn map.**
- `sketch/src/profiles.rs::chord_crossing_from_sampling` + `CHORD_SIDE_SAMPLES` -> `scx_planar::profiles::chord_crossing_from_sampling` (whole; exact chord parameters, as decided; Sampled, `Owed::ChordTouch`)
- `sketch/src/profiles.rs` the arrangement's use of it (drop the far crossing) -> `boolean::cut` `touch_at` branch + `SAMPLED_NEAR` (whole)
- `sketch/src/profiles.rs` heading at a touch from the exact curve -> `profiles::chord_heading` + `trace`'s `exact` map (whole; bend by central difference)
- `sketch/src/profiles.rs::restore_exact` before the region checks -> `regions`'s `exact` map over `exact_loop` (whole)
- `sketch/src/solver.rs::residuals` `PatternPoint` `directions` -> `Constraint::PatternPoint { directions }` + `PatternDirection` (whole; the pin's `normalized().unwrap_or(ZERO)` is the typed `CoincidentLinePoints`)
- `sketch/src/solver.rs::residuals` `ArcLength` + `State::arc_length` -> `Constraint::ArcLength` + `ccw_turn` (whole)
- `sketch/src/solver.rs::residuals` `PointAlong` on an arc + `curves.rs::point_along` (arc piece) -> `Constraint::PointAlongArc` + `ccw_turn` (whole)
- `sketch/src/solver.rs::residuals` `Smooth` -> `Constraint::Smooth` + `SmoothEnd` (lines and arcs whole; spline ends Open with item 4)
- `sketch/src/model.rs` add_constraint Smooth shared-end check -> `SystemError::NotAnEnd` (whole)

**Work counts.** Counted with local eprintln instrumentation over the whole unfiltered `sketch_replay` run (all profile cases), then removed.
- *Chord check.* Before PT26d there was no chord check: 0 calls. After it, `cut`'s touch hook runs 13,884 times. Each is two origin lookups, and the side of a chord's two ends against the other curve only when one is a chord and the other plain. Only 36 of those calls reach the sampling, each reading the curve at 15 points (540 point-side evaluations).
- *Trace.* An exact heading is computed only at a recorded touch. Elsewhere the chord's heading is used, as before.
- *Region check.* `exact_loop` runs on each outer loop and each placed hole before `Region::new`, where `exact_region` ran on each built region after. Over the whole `sketch_replay` run: main, 13 calls, all on loops with chords (648 segments in). First build: 57 calls. As built: 35 calls, 16 on loops with chords (the 3 beyond main are in scenes of the two rows that went to match-truth, not attributed per row) and 19 on loops with no chord, which return a copy of their segments at once (3,962 segments in over the 35, mostly those copies).
- *Solver.* A release probe (an ignored test, removed) ran linearize plus value per constraint over the 23 pre-PT26d kinds of `kinds()`, 200,000 times each, pinned to one core, `perf stat -e instructions:u`, run twice with identical counts:
  - main: 5,010.5 M instructions (1,089 per constraint);
  - first build (every kind on 16 locals and 3 rows): 5,557.0 M (+10.9%; 82 ns became 136 ns);
  - `residual` generic over the local count and `#[inline(always)]`: 5,247.8 M (+4.7%);
  - then `Rows<T, R>` and `Lin<W, R>` generic over their size, with `Linearized` an enum of the 8-by-2 and the 16-by-3 size (the narrow kinds are all but `Smooth` and `PatternPoint` with a direction), `value` and a new `enclose` (the interval rows `certify` takes) at the narrow size, and `linearize_n` inlined so the result is built in place: 5,322.0 M (+6.2%);
  - then `value` and `narrow` inlined, and literal-array `vars()` arms for a `PatternPoint` with no direction (the general arm builds them through an iterator chain, `spread`): 5,112.4 M (+2.0%). The probe is a micro-loop of nothing but this call, so it bounds what a sketch pays. Tried and dropped: `linearize` inlined (5,484 M), `vars` inlined (no change).
  - `size_of::<Constraint>()` grew from 56 to 136 bytes (a `PatternPoint` with two directions). Instruction counts do not follow the size (the kinds are matched by field, not copied), so it was not the cause; shrinking it needs the directions out of the `Copy` enum (a table, or a `Box`), which changes the public type, and is Open.
- *Solver rows of `sketch_replay`* (the real measure; one row at a time, key chosen by an environment variable in a local patch, minus the run with every row skipped, one core, release; the 171 rows run by `run_case` and `run_profile_case`). First round, before the inline and `vars()` change: solver rows +0.63% in all, `profiles.rs` rows other than the two new ones -4.5%. After it, the refused rows that were above 0.5% are `a_failed_pinned_solve_is_retried_once` +0.41% (6.78 M), `a_tie_that_misses_floats_its_cluster` +0.26% (1.41 M) and `conflicting_dimensions_beside_the_tangent_joint_still_fail` -7.2% (0.32 M, inside the method's noise); `long_connected_chain_solves` +0.02%. `work_is_bounded_on_a_star_of_oriented_pairs` (match-truth, 294 M) is +7.9%, not chased (Open).
  - The two rows that went to match-truth cost 224 M and 15.7 M instructions on the branch (they were refused before, so main's cost is the refusal, about 1 k).
- *Interval products* (`Ivl::mul_ulp` calls, local counter, removed): main 5.31 M; first build 12.34 M; the `exact_loop` calls were 11.6 M of the 12.34 M.

**Tests.**
- `scx-planar/tests/pin_chord_touch.rs` (new, 3 tests). With the chord check disabled, the first two fail as undecided.
  - A circle under a cubic "hood" tangent to it at both ends gives the disc (`pi r^2`) and the cap (`3/5 (2 r) k` less the half disc). This holds both ways round and for several hoods, with the touch reported Sampled.
  - The cap's pieces are the hood and the circle's upper half; the disc's are the whole circle.
  - Lines and arcs alone, and a cubic crossing a line away from its ends, report no Sampled basis.
- `scx-sketch/tests/pin_arc_kinds.rs` (new, 6 tests, closed forms):
  - an arc length turns the end by `length / r` in each quadrant, past a half turn and nearly a full one;
  - an arc length sets the start radius for a fixed turn;
  - an end on the start ray is a full turn;
  - a point along an arc is at the share of its turn;
  - a point along an arc moves the arc;
  - the refusals.
- `scx-sketch/tests/pin_pattern_smooth.rs` (new, 8 tests):
  - a copy moves along and across a direction line;
  - two directions about a centre add;
  - a held copy turns its direction line;
  - a direction of no length and bad distances are refused;
  - lines meeting smoothly run on;
  - arcs meeting smoothly share their circle;
  - a line and an arc cannot meet smoothly;
  - a Smooth point off the ends is refused.
- `system.rs`'s internal `kinds()` list gains PatternPoint with one and two directions, ArcLength, PointAlongArc, and Smooth (line-line, arc-arc, line-arc). Each is checked at 50 random points for its exact gradient against central differences, and its value bit for bit.

**Rows moved** (`sketch_replay_count.txt`, re-blessed unfiltered).
- Totals were 420, differs 1, match-pin 73, match-truth 125, refused-by-name 12, skipped-D 72, unsupported 137. They are now 420, differs 1, match-pin 73, match-truth 127, refused-by-name 12, skipped-D 72, unsupported 135. No row got worse, and no other row changed.
- To match-truth:
  - `profiles.rs::a_region_ending_on_two_near_copies_of_a_spline_is_a_closed_loop`: 1 profile, area 60.131933, right of the copy within the pin's bound;
  - `profiles.rs::a_spline_ending_on_a_spline_between_its_samples_closes_a_region`: 2 profiles, the lens and the inside, by Green's theorem.
- `profiles.rs::tangent_touches_of_a_chorded_curve_leave_no_slivers` stays unsupported, with its reason updated (Open).

**Check tails.** On main 891fb4de, after the final change: fmt clean; `clippy -p scx-sketch -p scx-planar -p scx-num -p scx-record --all-targets -D warnings` clean; `nextest` of those four crates passes; `nextest -p scx-difftest sketch` passes (`sketch_replay` against the committed count files, unchanged); wasm32-wasip1 `scx-num` and `scx-algo` (`fmath_pin`, `xplat_pin`, and `--lib`) exit 0; `xtask lint` passes; `xtask sampled-ledger` regenerated (37 sites, 69 cases, `ChordTouch` added), `--check` current. `Owed::ALL` is `[Self; 30]`; tag 36 is `chord_touch` beside IN3's `GeodesicOffset = 44`.

**Open.**
- *`profiles.rs::tangent_touches_of_a_chorded_curve_leave_no_slivers` stays unsupported.* Replayed with the ellipse in two halves, `find_profiles` refuses it as `Arrangement(Undecided)`. The ellipse touches the circle mid-arc, where a chord vertex lies on the circle (48 chords a half). The cubic hood case, whose touches are at the curve's own ends, is decided. Where the mid-arc touch stays undecided (the cut, the trace or the exact region check) was not found inside the time box. The row's reason names this.
- *`profiles.rs::an_ellipse_hugged_*`* stays unsupported. Its touches are between two sampled curves. `chord_crossing_from_sampling` applies only against a plain line or arc, as the pin's does, so a chord-chord touch needs the pin's general root merge.
- *General merging of near roots for unsampled pairs.* Only the decided-touch branch merges. Elsewhere two meets within the zone stay two, as before.
- *The curvature at a touch is a central difference* (h = 1e-6) of the derivative. An exact second derivative on `Segment` would remove that, but it is still covered by `ChordTouch`.
- *Item 4 (the spline curve-operand Constraint)*: built later from the design above. Smooth with spline ends, PointAlong on curves and freeform Tangent wait on it.
- *Fit splines in the harness* come from `scx_planar::spline`'s fit. A pin test over other spline kinds (control, NURBS) still names its piece as unsupported.
- *Star row cost, `decompose_tests.rs::work_is_bounded_on_a_star_of_oriented_pairs` (a work-bound test of 40,000 constraints, not a corpus case): +7.2% instructions over 891fb4de, accepted.* `size_of::<Constraint>()` grew from 56 to 136 bytes; shrinking it (the directions boxed in a `PatternPointAlong` variant, branch `pt26f` on the build server, not merged) cost an API change and recovered only 1.8 points (+5.4%). The rest is spread over `solve_selected` and the 16-wide locals; no single hotspot was found (perf sampling was unreliable on the loaded host).
- *Probe numbers* (23 old kinds, linearize plus value, instructions:u): 891fb4de 5,010.5 M; PT26d as merged 5,112.4 M (+2.0%); the boxed-variant branch 5,356.0 M (+6.9%, 4.8% worse than merged), so the boxed variant is not taken.
- Re-measure both on a quiet host before spending more on it.

**Sources.** In the pin: `crates/sketch/src/{profiles.rs (chord_crossing_from_sampling, CHORD_SIDE_SAMPLES, restore_exact, the tests a_region_ending_on_two_near_copies_of_a_spline_is_a_closed_loop, a_spline_ending_on_a_spline_between_its_samples_closes_a_region, tangent_touches_of_a_chorded_curve_leave_no_slivers), solver.rs (residuals: PatternPoint directions, ArcLength, PointAlong, Smooth; State::arc_length), model.rs (add_constraint Smooth and PointAlong checks), curves.rs (point_along)}`.
## PI-blend as built (12-02)

Task PI-blend: map the `unmapped` rows of area `blend` in `88-data/pin_fn_ledger.tsv` to their logic-level state, by the PI3 method. All 3,216 rows (113,265 LOC) now have a state (note rule `PI-blend`). Docs and ledger only; nothing was built or run except the ledger checker.

**Method.** As PI3: pair modules, read the pin's docs rather than bodies, map by cluster, then override.

- Pairing used the pin file headers (each names its upstream functions and its "Not upstream" case fixes), the scx-blend module docs, 80's "not ported (04 row 112)" list, 61 §0.6 (Eiffel and secant solvers have no caller) and the PT6 to PT17 and PT36 as-built sections for what each built row left Open.
- The typed refusals (`InsertError::{Corner, SplitApex, RailsCross, MixedRounds, TurnRefused}`, `CornerRoute::Unsupported`, `RollWhy`) gave the list of what scx does not build; the new PT rows came from files with no scx twin, confirmed by grep.
- The pin was read at the commit nearest the ledger (`7c847d9e1`; the clone does not hold `0cd414fdb7`, and the working tree sits at an older commit that lacks `finish/separate_ends.rs`). Doc lines were printed for every function of 45 to 70 LOC and up, depending on the directory.
- One rule per (file, name pattern) set state, target and note (a scratch script, not committed); small accessors, math helpers and typed-refusal builders were overridden to `replaced`.

**Totals (the 3,216 PI-blend rows).** Cells are fns / LOC. Whole-area figures follow.

| state | fns | LOC | share of the rows' LOC |
|---|---:|---:|---:|
| ported | 646 | 27,681 | 24.4% |
| replaced | 1,972 | 55,483 | 49.0% |
| not needed | 104 | 6,951 | 6.1% |
| partial | 407 | 19,494 | 17.2% |
| not ported (PT) | 87 | 3,656 | 3.2% |
| unmapped | 0 | 0 | 0% |

Whole blend area after this pass (4,173 rows in the ledger, 124.5k LOC): ported 730 / 30,305; replaced 2,645 / 60,128; not needed 199 / 8,975; duplicate 97 / 894; partial 414 / 20,717; not ported 88 / 3,684; unmapped 0.

By pin cluster (LOC): the executive and its live session (`fillet_executive`, 22.5k) is `replaced` by `plan`, `classify`, `faces` and `blend_with` over `&Brep`, apart from ball regularity (ported to the certified march's `TooTight`), band cuts (ported to BL40 `room`), trace reach and crease trims (ported). The rolling-ball solvers and the intersector (`fillet_solver`, `fillet_standard_solver`, `fillet_intersector`, about 30k) are `replaced` by the certified march over `scx_surface::blend::station`; their analytic classes are `ported` to `scx_surface::blend::exact`; the Eiffel and secant solvers (1.4k) are `not-needed`. `fillet_geom` (about 25k) is `replaced` by the corner events, with the tangent-end rib `ported` and the Nx2 mitre `partial`. The old fillet corner classes (`fillet_corner` Nx2, convex NxN, 4x3, open, degenerate, patches) are `not-needed` by 04 row 112; the new corner events (`blend_corner`) are `ported` (Ball, Chamfer, Turn, Setback, separate Ends) or `partial` (End, Mixed, Roll-over, Join gap). `blend_setback` is `replaced` by the n-sided fill, with the saddle, scale and spring files `ported`.

**Basis.** 372 rows (63.0k LOC) are MEASURED: every row of 70 LOC or more, whose pin doc line was printed and whose scx target's module doc was read. The rest are JUDGED by cluster. Nothing was run.

**Precision (MEASURED on two samples of 24 random rows, pin doc line against target).**

- Sample 1 (seed 7, before the fixes): 20 sound, 4 weak. Weak: `join_tolerance_deg` mapped to the Turn builder (it is the Join's); two `unbuildable` error builders mapped to a corner target (now `replaced`); one note on a trivial `deg_to_rad` in the surface/surface file (now a math helper, `replaced`).
- Sample 2 (seed 11, after the fixes, rows of 10 LOC and up): 22 sound, 2 unverified (`curve_points` and `plane_axes`, small helpers placed by their file's cluster).
- Plan on about 90% for `replaced` and `ported`. Treat the 407 `partial` rows as leads: 1,813 LOC of them (PT203) are verify-first, and 6.3k are the open parts of PT6, PT7, PT11, PT12 and PT17 whose as-built sections already say what stays refused.

**Not ported: new PT rows (PT200 to PT204).** IDs were grepped across all of `docs/` and are unused. Corpus cases are 0 for all five: none of the 83 `fillets_count` and 34 `blend_replay_count` refusals names them. App use is unknown except where marked. Ranked by size times cases (all zero, so by size, then by app use):

1. PT203 (tier 3, partial, verify first): exact contact of constant-width chamfer bands on a planar support. 59 fns, 1,813 LOC. scx proves chamfer caps apart or refuses `TooLarge`; run the pin cases where two chamfer bands overlap on one face first.
2. PT200 (tier 3): multi-piece (B-spline) radius laws, law corners, the touch-circle union. 30 fns, 1,572 LOC. scx `Law` is one Bernstein piece (BL17b Open). It has the strongest app use: pin #22021 and #22510 are variable rounds with a dip and a turning law.
3. PT202 (tier 3): keep features inside a round's band (WR-703, the fork's). 21 fns, 1,043 LOC.
4. PT201 (tier 3): surface/surface filleting. 31 fns, 854 LOC. Ask first whether the app calls it.
5. PT204 (tier 3): carried faces, an app helper of the pin. 5 fns, 187 LOC.

Not made into rows: the fit-size closed forms (1.25k LOC, `partial`: scx bisects the whole build and reports `fits`, which gives the same answer without per-cause forms) and `ease_set_back_sections` (366 LOC, `partial`: scx's G2 fill uses each round's own section). Both need a pin case before a row.

**Checker.** `cargo xtask pin-ledger --check` names no scx target that does not exist among the rows of this task. Two things it still prints. One row outside this task, `fillet_corner::p1::face_by_two_edgeuses`, names `scx_blend::geom::shared_edge`, which does not exist. And 174 pin functions of `fillet_section` have no row against `7c847d9e1`, so that commit is not the ledger's pin (checked with the pin tree extracted from that commit, not the working tree).

## PI-brep as built (12-02)

Task PI-brep: the 2,195 `unmapped` brep rows (66,366 LOC) of `88-data/pin_fn_ledger.tsv` now have logic-level states (rule `PI-brep`). Method as PI3: pair modules, read pin doc lines, map by cluster (one rule per file and name pattern, a scratch script, not committed), then override. The ledger checker prints the same lines as before this work (15 pin functions without a row and a few `duplicate` targets that name functions the moved pin no longer has: all from other rows); the PI-brep rows add none.

**What the area is.** The pin's `topology` is SMLib's use-record graph ported as arenas: `SmBrep`, `SmFace`, `SmEdge`, `SmEdgeuse`, `SmVertexuse`, `SmLoopuse`, `SmShell` with list links, marks, notification keys, caches, attributes and a UV trim curve on every edge use. scx keeps a face as one `Arc` record with its loops of uses, an edge as geometry plus an adjacency part, a Draft for writes and `Changes` for identity (01 §2). So most of the pin's code is bookkeeping that scx does not have. The logic that matters is in three places: UV trim curves (scx writes exact pcurves), topological surgery (scx merges and joins through the Draft), and creation of faces from loops of curves.

**Totals for the whole brep area (2,976 fns, 71,804 LOC); no row is `unmapped` now.**

| state | fns | LOC | of which PI-brep fns / LOC |
|---|---:|---:|---:|
| ported | 181 | 7,328 | 127 / 6,081 |
| partial | 395 | 19,142 | 395 / 19,142 |
| not ported | 117 | 5,019 | 117 / 5,019 |
| replaced | 2,132 | 38,446 | 1,555 / 36,117 |
| not needed | 82 | 1,156 | 1 / 7 |
| duplicate | 69 | 713 | 0 / 0 |

`replaced` is 53.5% of the area LOC: the use-record plumbing (`SmTopology` base, list links, notifications, attributes, caches, rollback and write stamps, spatial tree upkeep, gap caches, `SmPolyBrep`, `SmBrepConstructor`). `partial` is 26.7% and is the verify-first bucket; `not-ported` is 7%.

Where the 19.1k `partial` LOC sits: `brep/p9.rs` 2,163 and `brep/p5.rs`/`p9.rs` single-edit entries (PT308), `face/p2.rs` 1,702 and `face/p4.rs` 1,602 (curve classification against a face, seam tests, both done in scx by imprint and the seam hull), `face/p1.rs` 1,456 (seam moves), `brep/p3.rs` 1,357 (delete face, orientation), `edgeuse/p3.rs` 774 (UV trim upkeep), `local_operation.rs` 1,387.

**Ported (127 fns, 6,081 LOC) and the ported targets.** Stage-level targets, as in PI3: `scx_brep::pcurve::Draft::write_pcurves` and its fitting and projecting writers (`CreateUVTrimCurve`, the plain-record pcurve routine), `scx_brep::draft::transform::Draft::transform` (mirror), `scx_local::dome::dome`, `scx_boolean::faceface::face_face` (`SmFace::Intersect`), `scx_check::gaps::edge_gaps` (edge and loop-end gaps), `scx_brep::check::radial::order`, `scx_brep::draft::reverse::Draft::reverse_sheet`, `scx_bodyq::project::project_curve_onto_body`.

**Rate.** About 1.5 h from the first read to the last commit for 66.4k LOC (about 44k LOC per hour, 3.8 times PI3's boolean rate), because the area is mostly plumbing that one file-level rule decides. Reading cost went to the headers of the 44 pin files, the docs of the larger functions (a script printing them) and the scx pcurve, transform, seam, orient, extend, remove, project, build, check and stitch module docs.

**Precision (sample, MEASURED by reading the pin doc line and the target's module doc).** Two samples of 24 random PI-brep rows each, seeds 7 (all sizes) and 11 (8 LOC and above):

- Sample 1: 21 sound, 3 wrong, all fixed after the sample: `set_face_tolerance` was mapped to `Draft::transform` (it is the accuracy setter: `replaced`), `get_loop_crossings` was `ported` to rays (it is a curve classification step: `partial`), `required_subdivision_iso_line` was `partial` for projection (an error helper: `replaced`).
- Sample 2 (drawn after those fixes): 22 sound, 2 wrong, fixed: vertex `set_tolerance` was mapped to `join_edges`, and `pcurve::point_of` to the geometry check (a NURBS evaluation helper: `replaced`).
- Together 43 of 48 sound before fixes (90%). The errors were rules too wide for a name pattern (a setter caught by a topological-vertex rule), so plan on 90% for `replaced` and `partial` rows. Both samples came from the full area, so the 5 fixes cover the rule, not only the row.

Basis: 363 rows (13.5k LOC) are MEASURED (both sides read: mirror, dome, extend, vertex fans, primitive outward, local operation, `eval/pcurve.rs`, the stitch rows, the build rows); the rest are JUDGED by cluster. Nothing was run.

**Not ported: new PT rows (PT300 to PT311).** The IDs were grepped across `docs/` and are unused. Absence in scx was grepped for each concept (fans, `.smb`, `to_nurbs`, loop ordering, lamina mate, self-intersection merge, single-edge edits). Ranked by pin LOC times pin tests under the same pin paths (81 inventory, an upper bound: some paths are whole files), plus measured corpus rows where a count file names the cause. No count file names the cause of any other row, so most of the product is 0; that does not mean the behaviour is unused.

| rank | row | what | pin LOC | pin tests (corpus rows) | LOC x cases |
|---:|---|---|---:|---:|---:|
| 1 | PT302 | `.smb` database read and write | 2,906 | 38 (+16 defeature replay rows) | 156,924 |
| 2 | PT303 | LocalOperation beyond analytic faces | 1,387 | 69 | 95,703 |
| 3 | PT308 | single-edit entries: edge across a face, split an edge with a curve, loop redistribution | 1,992 | 43 | 85,656 |
| 4 | PT301 | trim a surface with loose curves: loop ordering, outer or inner, uv gaps | 2,028 | 31 | 62,868 |
| 5 | PT311 | DeleteFace on solids with region regrouping | 929 | 32 | 29,728 |
| 6 | PT304 | orient and nest shells for any face kind (ray votes) | 2,690 | 7 | 18,830 |
| 7 | PT310 | ProjectAndTrim remainder | 501 | 16 | 8,016 |
| 8 | PT309 | extend a plane trim through a point | 503 | 11 | 5,533 |
| 9 | PT306 | lamina edge mate | 413 | 3 | 1,239 |
| 10 | PT305 | whole-body TurnToNurbs | 267 | 2 | 534 |
| 11-12 | PT300, PT307 | vertex fans; self-intersection curve merge | 169; 116 | 0 | 0 |

Reading the ranking: PT302 is mostly a test-fixture reader (the 16 measured rows are `defeature_replay` inputs that are `.smb` files; no app use was found), so its rank is the corpus, not the product. PT304 is the one that can change results: scx classifies a cavity by point for analytic faces only (stitch ST3), so a NURBS body with an inner shell is refused or unoriented where the pin votes with rays.

**Open.**

- The `partial` rows (395 fns, 19.1k LOC) are leads: scx has the stage but no test or case was run on the pin's branches (`local_operation`, seam moves, curve classification). A truth test per pin branch is the next level, as for boolean.
- A decision for the owner: `replaced` rows for UV trim cover and raise (the `#18166` family, about 1k LOC in `edgeuse/p3.rs`) rest on scx carrying an accuracy per use from the pcurve certificate; no test compares the two.
- Not touched: ops-layer callers of these functions (`Witnesses` and the rest stay with the ops mapper).

## PI-bodyq as built (12-02)

Task PI-bodyq: the 1,495 `unmapped` rows of area `bodyq` (46k LOC) now have states (rule `PI-bodyq`). Method as PI3: pair modules, read pin doc lines, map by file cluster, then override by name. The pin tree used is the one the ledger lines match (read by line-number and name check: 149 of 150 sampled rows).

**Totals for the whole area (fns / LOC).** ported 265 / 7,314; replaced 1,539 / 36,001; not needed 74 / 1,500; duplicate 36 / 368; partial 42 / 2,758; not ported 89 / 3,279; unmapped 0.

**Shape.** The pin's curve classification, point classification, topology solver and loop/face classifiers are SMLib's intersector machinery. scx has no container for them: stage 4 cuts a section at merged points and decides each span by one sample, stage 5 imprints. So they are `replaced` (the boolean PI3 reading). The Tangency-authored queries (contact, continuity, tight box, hole stacks, prism, flush, tube cope) are `ported` to scx-bodyq.

**Rate and precision.** Basis is JUDGED for nearly every row; about 10 rows are MEASURED (both sides read). Sample of 24 random rows (8 LOC or more), read against the pin doc line and the target: 21 sound, 2 wrong and corrected (`pieces_apart_bound`, `bernstein_range` were replaced; they belong to the near-tangent gap bound, now partial), 1 loose (`poly_cache_without_tree`, a defensive error labelled with PT400). Plan on 85-90% for `replaced`. Nothing was run.

**New PT rows** (IDs PT400, PT401; grepped unused), ranked by size:
1. PT400 (2,182 LOC, 55 fns): NURBS and procedural faces in body queries.
2. PT61, existing: 34 further partial fns, 2,236 LOC, near-tangent run-along decisions of curve classification.
3. PT47, existing: 28 fns, 834 LOC, the sides of a NURBS parameter box for sheet extension (`surface/side.rs`).
4. PT401 (263 LOC, 6 fns): rounded-offset tube fold refusal.

**Open.** `heal/face_props.rs` (1,528 LOC) is `replaced` by typed repair items; whether healing no-area loops and mislabelled loops matters is unchecked. The pin-ledger check passes except one older row outside this area (`blend::fillet_corner::p1::face_by_two_edgeuses` names `scx_blend::geom::shared_edge`, which lives in `corner.rs`). Area `curve` was not reached.

## PI-ledger as built (12-02)

Task PI-ledger: reconcile the function ledger with the comparison pin `4b559ca428` (Merge #23247). **The ledger's pin is now `4b559ca428`**: its key set is exactly that pin's function set (29,681 functions), plus 29 rows for functions that pin no longer has. `cargo xtask pin-ledger --check <pin>` ends clean against it.

- **Added: 598 rows** for pin functions with none (the 174 of `fillet_section` the PI-blend check named and 424 more, from `dogbone`, `finger_joint`, `curve_surface_gap`, `support_ball`, `crossing_ends`, offset reach and others). Area comes from the file's or directory's existing rows. Rule `PI-ledger`, basis JUDGED. A `blend` row inherits the majority state of its file's other rows (57 rows); the 29 other new blend rows and every other new row stay `unmapped`, for the area's own pass (offset and ssi, below). The new `support_ball.rs` (884 LOC) and `crossing_ends.rs` (352 LOC) are `not-ported`: PT205 and PT206, the pin's new corner events that 80's PM table lists.
- **Retargeted: 1.** `fillet_corner::p1::face_by_two_edgeuses` named `scx_blend::geom::shared_edge`; now `scx_blend::corner::shared_edge`. No other `ported`, `partial` or `duplicate` target was missing against this scx.
- **Left alone:** the `line` and `loc` cells of the older rows are from the earlier pin and are stale for functions that moved; the key is the contract. Refreshing them would conflict with every parallel area pass.

**How the next pin move (PM1-4, to `02ff0aab6e`) refreshes the ledger.** Not done here.

1. Run `cargo xtask pin-ledger --check <pin at 02ff0aab6e>` and `--list`. The check lists the first 20 functions without a row; take the full list by comparing `--list` keys with the ledger's.
2. Add one row per new function, `unmapped`, area by the file's rows (or its directory's, or the crate's), rule `PI-ledger`. Where a PM row ports the function, set `ported` and the scx target in the same commit as the port (the hand-back line `pin path::fn -> scx path::fn`).
3. Functions the pin dropped stay as stale rows (counted, not failing); delete them only when the PM row removes the scx twin. A key that changed (`#n` suffix, renamed owner) needs its old row's state and target carried to the new key.
4. A function whose body changed in the move keeps its state, but a `ported` or `replaced` row of a function the move changed in behaviour goes back to `partial` with a note naming the PM row, since the port is of the old behaviour.
5. Retarget any row whose scx target the move removed, then finish with a clean check. Update the "ledger's pin" line above.

## PI-offset and PI-ssi as built (12-02)

Task PI-offset and PI-ssi: map the `unmapped` rows of areas `offset` (756 fns, 26,494 LOC: the 672 of the brief plus 84 new in `4b559ca428`) and `ssi` (621 fns, 20,229 LOC), by the PI3 method. Notes carry rules `PI-offset` and `PI-ssi`. Docs and ledger only.

**Pairing.** Offset: 80 §6c to §6g, the PT16, PT16b, PT16c and PT80 as-built sections, the scx-offset module docs and `OffsetError` and `OffsetUnsupported`. The pin's executive builds caps, mates and trims edges one by one in its own arenas; scx offsets each face's surface (`scx_offset::surface`), re-meets the edges of the kept topology by certified section inside `scx_local::replace_faces`, and resolves a changing topology only for plane bodies (`planar`, `regions`, `terms`). Ssi: 73 and the scx-ssi module docs and `SsiError`. The pin's SMLib marching intersector and its tangent tracer are replaced by the survey of pieces and the certified march; its own `ssi` crate (subdivision plus marching, the field path) is the design scx's `general` takes (SM5 to SM8).

**Totals (fns / LOC).**

| state | offset | ssi |
|---|---:|---:|
| ported | 143 / 5,903 | 136 / 4,855 |
| replaced | 462 / 13,091 | 412 / 11,632 |
| partial | 77 / 4,225 | 58 / 3,341 |
| not ported (PT) | 74 / 3,275 | 15 / 401 |
| not needed | 0 | 0 |
| unmapped | 0 | 0 |

Whole areas after this pass: offset ported 167 / 6,630, replaced 674 / 16,217, partial 81 / 4,836, not ported 74 / 3,275, not needed 18, duplicate 17; ssi ported 153 / 5,140, replaced 495 / 11,916, partial 60 / 3,713, not ported 15 / 401, not needed 11, duplicate 21. Rows of 70 LOC or more are MEASURED (pin doc line read, scx module doc read); the rest are JUDGED by cluster.

**Precision.** One sample of 24 random rows of 12 LOC and up (12 offset, 12 ssi), pin doc line against target: 21 sound, 3 weak. One real error: the executive's edge squeeze `squeeze_collapsed_end_edge_in` and five like it were mapped to `faces::offset_surfaces` by a name pattern; all six are now `replaced`. Two unverified: a NURBS-net affine-reparameterization check (`ported` to `offset_surface`) and the sampled `quadric::clip` (`ported` to `analytic::intersect`).

**Not ported: new PT rows.** IDs PT500 to PT501 (offset) and PT600 (ssi) were grepped across `docs/` and are unused. Corpus cases are 0 for all three: the only `unsupported` line left in `offset_replay_count` has pin=refused. Ranked by size (cases being zero):

1. PT500 (tier 3): crossing loops of curved offset faces, 33 fns, 1,824 LOC. scx resolves plane loops and refuses the rest `TopologyChanges`.
2. PT501 (tier 3): step corners of an extended offset beyond PT16c's straight cap, 41 fns, 1,451 LOC (an upper bound: it takes all of `step_gaps` not already in PT16c).
3. PT600 (tier 3): implicit forms fitted to NURBS patches, 15 fns, 401 LOC. scx marches NURBS against NURBS instead.

Leads (`partial`): the planar cleanups of the executive (`clip`, `consumed`, `empty`, `spurs`, `extinct_branches`: 2.1k LOC) are covered where the body is plane-bounded, and the tangent-contact tracer (2.1k LOC) is covered for contact of order 2 (SM6b) with order 3 and 4 refused (SM12, `HighOrderTangency`). A pin case per family decides whether either needs a row.

## PI-make and PI-ops as built (12-02)

Task PI-3: the `unmapped` rows of `make` (855 fns, 21,965 LOC, rule `PI-make`) and `ops` (890 fns, 18,157 LOC, rule `PI-ops`) of `88-data/pin_fn_ledger.tsv` now have logic-level states. Method as PI3 and PI-brep: pair modules, read pin doc lines, one rule per file and name pattern (a scratch script, not committed), override by name. Rows that name missing targets were not touched. The ledger's line numbers are those of the pin the ledger was built from; the pin has moved, so about 40% of the rows drawn for the samples no longer sit at their line (or the file is gone) and could be judged by key and file only.

**What the areas are.**

- *make* is the pin's SMLib `SmPrimitiveCreation` and `SmTopologySweep`: arena stores, merge engines, tags and notification plumbing around a handful of geometry routines (taper walls, loft matching, rail certificates, screw and rotational geometry). scx-make writes one Draft with the topology known (lib doc: no stitching, no orientation pass, no ray fire), so the plumbing is `replaced` and the geometry maps to constructors: `extrude`, `revolve`, `screw`, `sweep`, `sweep_solid`, `loft`, `loft_rails`, `section_blend`, `ruled`, `patch`, and scx-taper for drafts.
- *ops* is the app-facing adapter layer over the kernel: record indices and `Order`, a session with a panic guard, error mapping, and per-feature workflows (fillet sessions, trim, offset, frames, beads, hlr, develop). scx has no such layer: operations take a `&Brep` and typed ids. So record and session code is `replaced`, workflows map to the scx crate that does them (scx-blend, -local, -offset, -frames, -weld, -hlr, -sheetmetal, -dxf, -features, -bodyq).

**Totals, whole areas (fns / LOC; no row of either area is `unmapped` now).**

| state | make | ops |
|---|---:|---:|
| ported | 387 / 13,200 | 554 / 10,106 |
| partial | 77 / 3,905 | 191 / 6,355 |
| not ported | 1 / 120 | 32 / 524 |
| replaced | 564 / 7,744 | 384 / 4,459 |
| not needed | 58 / 2,065 | 58 / 1,613 |
| duplicate | 22 / 252 | 6 / 57 |
| total | 1,109 / 27,286 | 1,225 / 23,114 |

233 PI rows (8,361 LOC) are MEASURED (taper, rails and ruled, extend, untrim, dome, coons, blend sheets, the `.smb` and projection rows, whose scx module docs I read); the rest are JUDGED by cluster. Nothing was run. `ported` is 48% of make and 44% of ops by LOC, but at file level: a `ported` row means scx has the stage, not that every pin branch has a test.

**Precision (two samples of 24 rows, drawn at random from the PI-make and PI-ops rows; each read against the pin doc line and the target's module doc).** 28 of the 48 draws were readable; the other 20 had moved or gone in the current pin. Of the 28, 24 were sound (86%). The four wrong rows, all fixed in the rules: `split::copies_of` (a copy-map helper, mapped to boolean), `surface_cvs::seam_edges` (is `scx_local::cvs::seam_edges`, was `replaced`), `api_trim_ops::project_and_trim` (a wrapper rule hid a ported projection), `sweep::directed::project_along` (a projection, mapped to sweep). A fifth, `curve_knots::joints` (a knot query mapped to knot insertion), was found in a partial draw. The failure mode is the same as in PI-brep: a file-wide default catches a helper with another job.

**Not ported and partial: new PT rows (PT700 to PT705 for make, PT800 to PT805 for ops).** The IDs were grepped across `docs/` and are unused. Ranked by corpus refusals first, then pin LOC times pin tests under the same paths (81 inventory, an upper bound). Only three rows have measured corpus refusals; the corpus rows are `step_replay`, `cadir_replay` and `booleans` count-file lines.

| rank | row | what | pin LOC | corpus rows | pin tests | LOC x tests |
|---:|---|---|---:|---:|---:|---:|
| 1 | PT700 | bodies from spline surfaces and spline edges; spline loft solid | 443 | 8 | 18 | 7,974 |
| 2 | PT701 | pipe sweep (swept tube) and partial torus bodies | 161 | 4 | 9 | 1,449 |
| 3 | PT702 | revolve: spindle torus, ellipse touching the axis, general edge | 577 | 3 | 20 | 11,540 |
| 4 | PT703 | sweep corners next to arcs, rails at corners, helix pieces | 589 | 0 | 63 | 37,107 |
| 5 | PT704 | sweep selected faces or edges of an existing body | 523 | 0 | 65 | 33,995 |
| 6 | PT805 | fillet and chamfer orchestration, closed-form plane rounds (verify first; refusals are PT6, PT9, PT10) | 3,403 | 0 | 8 | 27,224 |
| 7 | PT800 | trim and split entries (face by tool surface, sheet by sheet, groove removal) | 894 | 0 | 19 | 16,986 |
| 8 | PT705 | taper corner fallback (surface intersection of offsets) | 120 | 0 | 64 | 7,680 |
| 9 | PT803 | spline control-budget refit of a projection | 250 | 0 | 11 | 2,750 |
| 10 | PT804 | STEP product structure composition | 201 | 0 | 10 | 2,010 |
| 11 | PT802 | refit a sheet surface to new degree and spans | 99 | 0 | 10 | 990 |
| 12 | PT801 | cancellation token | 21 | 0 | 0 | 0 |

Reading the ranking: PT700 is the one the corpus asks for: 7 of the 11 `step_replay` rows that stop at "no scx_make entry" are spline-surface or spline-edge bodies, and one more is a spline loft solid. PT702's three rows are typed refusals in scx (`Unsupported::SpindleTorus`, `EllipseTouch`). PT805 is large because blend orchestration is one cluster judged `partial` as a whole; it is a verify-first bucket, not 3.4k LOC of known gaps. PT801 is the only `not-ported` ops function of substance; the other ops `not-ported` rows are the `.smb` file functions (PT302).

**Open.**

- The pin moved after the ledger was built, so line-level reading is unreliable for a share of rows; the ledger pin reconciliation (another builder) is the fix.
- `replaced` rows in ops hide one real change in behaviour: errors. The pin's ops errors are variants the app words; scx's are typed causes per crate. No row checks that every pin error has a scx cause.

## PI-curve and PI-nurbs as built (12-02)

Task: the 1,209 `unmapped` curve rows (45.5k LOC) and the 583 nurbs rows (17.5k LOC), rules `PI-curve` and `PI-nurbs`. Line numbers were read at pin 4b559ca428. Rows already mapped, and any naming a missing target, were not touched.

**Totals for the whole areas (fns / LOC).**

| state | curve | nurbs |
|---|---|---|
| ported | 72 / 2,663 | 154 / 6,416 |
| replaced | 1,269 / 27,205 | 457 / 7,563 |
| partial | 58 / 4,766 | 5 / 1,166 |
| not ported (PT) | 180 / 13,361 | 109 / 4,695 |
| not needed | 9 / 88 | 13 / 179 |
| duplicate | 33 / 459 | 15 / 204 |
| unmapped | 0 | 0 |

**Method.** All 230 rows of 70 LOC or more are MEASURED: pin doc line read, and for the scx side the target's module doc and signature, or a grep of scx that found nothing (degree reduction, sum or difference of curves, composite or offset curves, NURBS circle forms, curve/curve intersection). The smaller rows inherit their file's cluster and are JUDGED. scx's own tables (`scx-nurbs` fit, trim, extend; `scx-curve` edit, proximity) gave most pairings, including the "not ported here" lists.

**Precision.** A random sample of 24 rows of 12 to 69 LOC: 17 sound, 7 loose (helper or plumbing rows pointed at a module instead of a function, e.g. `plan::uv::domain` at `scx_tess`), none wrong. Plan on 85% for replaced rows of this kind.

**New PT rows,** ranked by LOC (corpus case counts not measured):
1. PT410 (7,225 LOC, 56 fns, plus 40 partial fns of 3,556 LOC): general curve/curve intersection, extrema and property extrema.
2. PT902 (2,771 LOC, 67 fns): NURBS curve algebra and recognition.
3. PT900 (2,282 LOC, 60 fns): NURBS form of conics.
4. PT411 (1,788 LOC, 36 fns): offsets of curves and chains.
5. PT412 (1,564 LOC, 13 fns); PT901 (606 LOC, 7 fns).

**Open.** The curve/curve intersector is the large item, but the pin's callers (Boolean edge/edge, rotational sweep, offset crossing loops) are replaced by stages in scx; a count of corpus cases that reach it decides whether PT410 is staffed. `pin-ledger --check` against 4b559ca428 reports only the older blend row and the rows pi-2 is reconciling.

## PT5b as built (12-02)

Builder PT5, branch `pt5b`, after PT5. Scope: a test where `plan` leaves faces out, and the parabola and hyperbola edge sampler.

**Leaving out, tested.** `tests/plan.rs` `a_plan_leaves_out_the_faces_it_cannot_mesh_and_meshes_the_rest`: a 5 mm disc, 2 mm thick, with a square hole whose corners come within 1 µm of its rim. At a 0.01 mm chord the rim's chords sag across the corners, so `tessellate` refuses with `Crossing`. `plan` leaves out exactly the two disc faces, each named with that `Crossing`, and meshes the rim's side and the four walls (planar 4, curved 1). The two left out have no triangles, bounds or `face_of` entries. At 5e-4 mm, finer than the gap, the same body is meshed whole and closed, identical to `tessellate`'s mesh. No hook was added to the library.

**Parabola and hyperbola edges (`edge.rs` `open_conic`).** Closed form, in pieces: cut at zero and at `±2^k` for a parabola, at every whole `±k` for a hyperbola, so each piece's bounds stay within about 2× (parabola) or `e` (hyperbola) of their least. Each piece is stepped evenly. The chord is held by `M2 s² / 8` with `M2` bounding `C''` across any chord on the piece: a chord's normal `ν` is normal to `C'(τ)` at some `τ` on it. For a parabola, `C'' · ν = 2F / sqrt(1 + τ²)`. For a hyperbola, `C''(t) · ν = a b cosh(t − τ) / |C'(τ)|`. This is the curve-to-chord-line distance, each way, because a segment turning at most a quarter is a graph over its chord. It is much tighter than `|C''|` far out on a hyperbola, where `C''` runs nearly along the chord. The turn per unit `t` (`1/(1+t²)`, `a b / |C'|²`), speed and bluntest radius are closed forms too. They give the quarter-turn cap, the angle where it sags above the floor, and the length bounds. Bounds read through `sinh_cosh` are raised by 4 ε. A hyperbola past `|t| ~ 710` (its points overflow) is refused as `TooFine`. `TessUnsupported::EdgeKind` stays for a curve kind added later: `Curve` is non-exhaustive, and none of today's kinds reaches it.

**Tests (truth).** `edge.rs`:
- `open_conics_hold_the_chord`: two parabolas and two hyperbolas over three spans each (across the vertex, far out, short), at chords 1e-3, 0.01 and 10. The sampled gap (64 points per segment, distance to the segment) is within the stated bound; the bound is within the chord; no segment turns more than a quarter (closed-form tangents); and the bound is within 5× of the sampled gap where the chord binds.
- `open_conics_hold_an_angle_and_a_length`: turn ≤ 0.2 under an angle of 0.2, and segments ≤ 0.5 under an edge length of 0.5.
- `a_hyperbola_past_overflow_is_too_fine`.

## PI-io and PI-stitch as built (12-02)

Task PI-io and PI-stitch: map the `unmapped` rows of areas `io` (933 fns, 22,043 LOC) and `stitch` (280 fns, 8,810 LOC) by the PI3 method. Notes carry rules `PI-io` and `PI-stitch`. Docs and ledger only.

**Pairing.** Io: the scx-step, scx-p21, scx-cadir, scx-import-sc, scx-record and scx-iges module docs, 86 (the finishing step every boundary reader shares) and `step_replay_count.txt`. The pin's `solidcore-step` assembles loose faces into a body in its own stages (`assembly`, `seams`, `wound`); scx has one shared finishing step (`scx_step::assemble`) fed by the STEP build or by scx-cadir. The pin's `solidcore-record` and `solidcore-convert` are the SolidCraft body record in both directions; scx-import-sc reads it and scx-record writes scx's own. Stitch: `heal/stitch` is `scx_stitch` (74 §4.3, ST1 to ST6) and `heal/heal_data` is the certified heal of `scx_repair`.

**Totals (fns / LOC).**

| state | io | stitch |
|---|---:|---:|
| ported | 325 / 8,395 | 85 / 3,935 |
| replaced | 277 / 5,236 | 136 / 2,994 |
| partial | 315 / 7,811 | 59 / 1,881 |
| not ported (PT) | 16 / 601 | 0 |
| unmapped | 0 | 0 |

Rows of 70 LOC or more are MEASURED, the rest JUDGED by cluster.

**Precision.** One sample of 24 random rows of 12 LOC and up: 21 sound, 3 weak. The weak ones were record-writer helpers (`record_piece`, `renumbered`, `record_definition`) mapped to the reader; 88 rows of the record and convert crates with writer-side names are now `replaced`. The `partial` rows of `assembly/seams.rs` (about 2.4k LOC) are unverified: scx completes sphere and cone poles, and the dome-through-pole, ball-as-cap and two-turn cases match truth in `step_replay`, but torus slits and horn reductions have no case.

**Corpus first.** `step_replay_count.txt` has 154 lines: 60 match truth, 94 `unsupported`, and 92 of those are `not-replayed` for want of an input path, not for a kernel refusal. Two are real: `write_NonManifold` (the pin writes a body scx refuses). Ranked by cases:

1. PT1001 (tier 3): a harness gap, not a kernel gap. 53 cases cannot be replayed for want of an input path in the scx test harness; no pin LOC. The rest of the 92 are by design (11 trim rounding, 7 session-state) or name features scx_step has since built (6 heal options, 3 style and layers), so those reasons are stale.
2. PT1002 (tier 2): STEP export of a non-manifold body, 2 cases, 487 LOC (the `write/topology.rs` rows are `partial`).
3. PT1000 (tier 3): assembly shapes with no scx twin (`extend`, `reseam`, `touching`, `frames`), 16 fns, 601 LOC, cases 0 until PT1001 lands.
4. PT1003 and PT1100 are not ports of ledger rows: they hold the place for upstream changes after the comparison pin, to be read from the next pin-move batch.

Stitch has no `not-ported` rows: `scx_stitch` takes the whole driver. Its `partial` rows (`bounds.rs`, the sheet and tolerance parts of `heal_data`) are leads for the next pin move.

## PI-6 (PI-2 additions, core, nurbs-surface, hlr) as built (12-02)

Task PI-6, on the ledger reconciled to the pin at 4b559ca428 (PI-2), so line numbers read true. Part 1 maps the 184 rows PI-2 added that were still `unmapped` in make (3), ops (93), brep (38) and bodyq (50), rule `PI-6`. Part 2 maps the `unmapped` rows of core (749 fns), nurbs-surface (302) and hlr (248), rules `PI-core`, `PI-nurbs-surface` and `PI-hlr`. No row of these areas is `unmapped` now. Method as PI-brep and PI-3.

**What the areas are.**

- *PI-2 additions.* Mostly code that arrived with the pin move: batch face deletion with shell reconciliation, prepared shells for rays, fit-gap memos, circle-curve classification, the straight-direction search of a prism body, the ops fillet crossing passes, and two new features, dogbone reliefs and finger joints (kernel and ops sides).
- *core* is the pin's shared plumbing: error enums with C++ status numbers (about 3,400 LOC, `replaced` by typed causes: 04 typed errors), kernel work counters and cancel polling, attribute lists and region propagation, check memos, spatial caches, and the surface cache (`SmSurfaceCache`: a subdivision tree of a surface with tessellation controls, bounding planes, polar boxes and the trimmed-face classification). The tessellation half of the surface cache serves the NURBS face mesher that scx has not built (PT1 to PT4), so it is `not-ported` there, not here.
- *nurbs-surface* is the pin's NLib surface layer. scx-nurbs-surface maps most of it by value: evaluation, jets, knot insertion, split, elevation, iso curves, fit, matching, IGES, offset (scx-offset), pole normals and closure. What scx lacks is surface knot removal and join, and the boundary-continuity skin.
- *hlr* is two pin systems: the new hidden-line code (`hlr.rs`, `hlr/*`: charts, silhouettes, trims) and the old SmHcr ray-traced hidden-curve removal (`blend/hcr.rs`). scx-hlr covers the first stage for stage (HL1 to HL5); the SmHcr rows are `replaced` by the closed-form silhouettes and occluding-face classification.

**Totals (fns / LOC).**

| area | ported | partial | not ported | replaced | not needed | duplicate | total |
|---|---:|---:|---:|---:|---:|---:|---:|
| core | 12 / 351 | 53 / 1,520 | 44 / 2,193 | 982 / 15,940 | 43 / 633 | 37 / 1,194 | 1,171 / 21,831 |
| nurbs-surface | 209 / 7,652 | 46 / 2,266 | 65 / 4,396 | 87 / 772 | 6 / 160 | 9 / 72 | 422 / 15,318 |
| hlr | 160 / 6,405 | 0 / 0 | 3 / 147 | 148 / 2,817 | 6 / 225 | 4 / 26 | 321 / 9,620 |
| PI-2 additions (4 areas) | 28 / 811 | 74 / 3,236 | 28 / 660 | 54 / 986 | 0 / 0 | 0 / 0 | 184 / 5,693 |

61 rows (1,307 LOC) of these four rules are MEASURED (both sides read: enclosure, IGES, match, pole normals, outline, the dogbone and finger-joint absence); the rest are JUDGED by cluster. Nothing was run. The core `not-ported` LOC is the surface cache's tessellation and subdivision (1,670), plus dogbone and finger joint (523); nurbs-surface `not-ported` LOC is mesher constants (about 2,100 with the surface constants), surface knot removal (1,153) and join (109).

**Precision (two samples of 24 rows, drawn from the rules of this task, rows of 8 LOC or more, read against the pin doc line and the target's module doc).** 44 of 48 draws were readable (the rest are rows in `hlr.rs` and the enclosure file whose items sit in macro bodies). 41 of 44 were sound (93%). The three wrong rows were fixed in the rules: `hlr::scaled` (a tolerance helper mapped to scene preparation), `srf_nurb::reverse` (mapped to `transformed`, is `reversed`) and `cone_elliptic_ends` (a constructor mapped to recognition, is a ruled cone). One more fix came from the target check, not the sample: the three shadow functions of `hlr.rs` were `ported` to hidden lines by the file-wide default, but scx-hlr has no shadow, so they are `not-ported` (PT1400).

**Not ported and partial: new PT rows.** PT1200 and PT1201 (core), PT1300 to PT1302 (nurbs-surface), PT1400 (hlr). The IDs were grepped across `docs/` and are unused. No count file names any of these as a refusal, so the ranking is pin LOC times pin tests under the same paths (81 inventory, an upper bound).

| rank | row | what | pin LOC | pin tests | LOC x tests |
|---:|---|---|---:|---:|---:|
| 1 | PT1300 | skin with boundary continuity and maps; sweep with scale on NURBS | 1,607 | 82 | 131,774 |
| 2 | PT1301 | surface knot removal (conditional, all, constrained) | 1,153 | 47 | 54,191 |
| 3 | PT1302 | join two surfaces along a direction | 109 | 47 | 5,123 |
| 4 | PT1400 | shadow cuts of hidden lines | 147 | 2 | 294 |
| 5 | PT1200 | dogbone relief of pocket corners (core and ops) | 675 | 0 | 0 |
| 6 | PT1201 | finger joints of two plates (core and ops) | 480 | 0 | 0 |

PT1200 and PT1201 are features, not corpus refusals: ask first whether the app needs them. The `partial` PI-2 rows (74 fns, 3,236 LOC) fold into existing rows: batch face deletion (PT311), prepared shell rays (PT304), cone-slab rims (PT303), fillet crossing passes (PT805), trim by sheet regions (PT800), and the circle-curve classification, which is a verify-first bucket under PT61.

**Open.**

- The surface cache's tessellation half is the NURBS face mesher's dependency (PT1 to PT4); mapping it now to `not-ported` is the same row, not a new gap.
- The pin's `core` duplicates (1,194 LOC, error enums) were set by PI2 and not revisited.

## PI-corpus and PI-algo, check, local, planar, teeth as built (12-02)

**Corpus counts for PT410 and PT900** (from the committed count files: booleans, fillets, blend replay, offset replay, defeature, cadir, step and sketch replay; 1,994 rows). No refusal name reaches general curve/curve intersection (PT410) or the missing NURBS form of a conic (PT900): 0 cases each. The nearest are 24 booleans cases that owe `NurbsEdgeFoot` (the closest-point half of PT410's `partial` rows, not intersection), 9 `unsupported nurbs` and 9 `unsupported ssi_pair` (surface intersections), and 18 cadmpeg carrier-form cases that are not replayed for another reason. So PT410 and PT900 stay unstaffed until a case reaches them. The counts are in the two rows.

**Areas mapped** (rules `PI-algo`, `PI-check`, `PI-local`, `PI-planar`, `PI-teeth`; pin 4b559ca428). All 1,191 rows have states. The 110 rows of 70 LOC or more are MEASURED (pin doc line, scx target's module doc and signature); the rest are JUDGED by file cluster. Targets are functions that exist in scx, checked by the script.

| area | ported | replaced | partial | not ported | not needed | duplicate |
|---|---|---|---|---|---|---|
| algo | 207 / 5,818 | 336 / 4,136 | 1 / 155 | 0 | 25 / 452 | 8 / 53 |
| check | 19 / 1,012 | 195 / 6,313 | 0 | 0 | 2 / 57 | 3 / 56 |
| local | 14 / 487 | 68 / 809 | 101 / 3,896 | 29 / 1,993 | 14 / 129 | 7 / 74 |
| planar | 171 / 3,574 | 307 / 6,236 | 0 | 48 / 2,002 | 1 / 4 | 0 |
| teeth | 251 / 4,868 | 134 / 2,684 | 0 | 0 | 22 / 104 | 4 / 25 |

(fns / LOC for the whole area.) Algo, planar and teeth are ports already built in scx's own shape (the solvers, the cell planner, the tooth modules). Check is `replaced` by scx's typed findings and `finish`. Local is mostly `partial`: scx removes chains of analytic rounds and the pin also does STEP-import repairs (PT14) and defeature by patches (new PT1700, 1,824 LOC, 29 fns).

**Precision.** A sample of 24 rows of 12 to 69 LOC: 15 sound, 9 loose (utility helpers pointed at a neighbouring function, e.g. `is_dog_leg` at `line_line_closest_point`), 0 wrong. **PT1700 corpus (corrected).** 0 cases. The 9 named defeature refusals (4 `NoMeet`, 3 `PatchIntersectsFace`, 2 `PatchEnclosesFace`) match the pin, which refuses them too; the other 24 replay cases are not-replayed (native .smb input or a pin-internal API). The tier stays; the row is unstaffed until a case reaches it. No PT1500, PT1600 or PT1800 to PT1900 rows were needed: no behaviour of those areas was found absent beyond rows already held (PT14, PT23, PT32, PT33, PT47, PT803).

**Open.** `pin-ledger --check` against 4b559ca428 now passes clean.
## BL16-rest as built (12-02)

Builder BL16-rest, branch `bl16-rest` (on main 4fd40118). Scope: four BL16 rows the pin builds, next to BL16-cove's end-chain work: `4782-fillet-bar-edge-wider-than-both-faces#3` and `5158-fillet-round-just-past-a-10mm-face#3` (both `Blocked`), and `report-{chamfer,round}-wider-than-a-round-the-edge-ends-on#5` (both `NotPlane`). The 18823 windows and round-slot (BL63d's) are untouched.

**What the pin does.** `blend/fillet_cliff_overflow.rs` `cut_fillet_at_open_end` ("an end the fillet runs past is cut only by a planar end face") and the session's crease trim (`fillet_executive/session/trim_at_creases.rs`, the fork's `SmFilletExecutive::TrimAtCreases`, WR-695; geometry steps in `blend/fillet_overflow.rs`). A round whose rail runs off its face across a cliff is still cut by the planar end face, and the overflow region is trimmed where it meets the body. A region carried past an edge's end is carried on as far as the part goes, also past a curved end face.

**Built** (`crease.rs`, `insert.rs`; `end_chain` and `run_past` did not fit: neither pair has a chain of end faces, both are ends of a single face's crease trim):
- `insert.rs` `rolls`: a roll `Blocked` on its face (both rails off, or a new end off the edge it trims) goes to the crease trim like the others instead of refusing at once.
- `crease.rs` `line_cap` / `off_cliff`: a rail that, at the vertex's station, already lies past the far end of its face's line edge with the end face (its face ends short of it, a cliff) no longer runs the region on: the cut is the end face's plane. The faces across both supports' edges are checked after the Boolean (`ran_past`, `Cut::cliff`). A rail still on its face that only crosses the end plane past the edge (the shallow crease, PT7b) is not a cliff.
- `crease.rs` `curved_cap` / `meets_end`: a curved analytic end face (no plane, not a flat NURBS face) with a rail that left its face or does not end on the end face at its own face's edge (line or circle) runs on past the body (`run_on`, shared with `line_cap`); the same `convex_edges_at` and `ran_past` guards apply. Where every rail ends on the curved face the refusal stays `NotPlane`.

**Corpus.** The four rows move from unsupported to built, all at truth: 4782 V=630.293487 (pin 630.293487), 5158 V=7139.874983 (pin 7139.874981), report chamfer V=14401.431000, report round V=14428.012414. No other `fillets_count` row moves (full unfiltered bless). In `blend_replay_count`, `tangent_rollover.rs::a_round_past_a_side_running_into_a_boss_rolls_onto_the_boss` r38 and r40 stay refused but now name `Concave` (the crease trim's answer) in place of `Blocked`; their filtered cost is -3k.

**Tests.** `overflow.rs` `a_round_too_wide_for_both_its_faces_is_refused_by_name` becomes `a_round_too_wide_for_both_its_faces_runs_off_their_cliffs` (the 12 mm round on a 10 mm block now builds at the closed form 693.20492989). `insert.rs` `a_round_too_wide_for_both_its_faces_is_unrolled_row_bl16` is removed on purpose: it proved the same case refused as `blend_unrolled` (row BL16); that case now builds, and the name and row stay covered by `overflow.rs` (the r12 rim beside a second hole) and `tangent_rollover.rs`.

**Cost** (`instructions:u`, filtered `t_fillets` on one core, `RAYON_NUM_THREADS=1`, raw, each including the 0.2346G empty-filter run, main 4fd40118 -> branch):
- Rows, whole run: 4782 0.242G -> 0.268G; 5158 0.242G -> 0.268G; report chamfer 0.343G -> 0.365G; report round 0.250G -> 10.003G. Over 90% of the round's is the difftest's own volume check (`scx_mass` interval integration of the round's faces), not the op.
- Rows, op only (an uncommitted probe skipping each side's volume and checks; the pin by the recorder, `record fillets --all`, the same filter; each less its own empty-filter run, scx 0.2347G, pin 0.2381G), scx branch against the pin: report chamfer 0.121G vs 0.359G (0.34x), report round 0.503G vs 4.361G (0.12x), 4782 0.030G vs 0.083G (0.36x), 5158 0.027G vs 0.143G (0.19x).
- Refused cases (all 68 case names with a refused row, each filtered): the largest rise is +3.8k (851-fillet-arc-top-edge-9-5, 0.0014%); total 710.579G -> 710.576G (-0.0005%).
- ALL t_fillets: 5037.750G -> 5047.589G (+0.20%). The four rows that now build add 9.83G (9.75G of it the report round's volume check). Everything else is +0.01G.

## PT1001 as built, step 1 (12-02)

Task PT1001: give the 53 `not-replayed` step_replay cases their input paths. Only inputs scx builds itself are used: its own writer, `scx_make`, and edits of the exchange text it writes (no corpus file and no pin fragment was copied; a pin test supplied only what it states, a volume or a count).

**Counts of `step_replay_count.txt` (154 lines), before and after.**

| class | before | after |
|---|---:|---:|
| match-truth | 60 | 64 |
| match-pin | 0 | 1 |
| differs | 0 | 2 |
| unsupported | 94 | 87 |
| of which `not-replayed` | 91 | 83 |

**Now replaying (10 of the 53).**

- Match truth: a loft of two squares (20 + 4 sqrt 3), an extruded Bezier profile (200), the box and the hollow box with each FACE_OUTER_BOUND reversed in turn (6 and 12 readings, volumes 30 and 29). The Bezier is a quadratic written as the cubic `Segment::Cubic`, so the old reason ("no spline segment in scx_planar") was stale.
- Match pin: a vertex 1 mm off its corner is refused by name (`Malformed`), as the pin refuses it.
- Pin builds, scx refuses (named rows, no row existed): PT1004 (revolve of a Bezier profile, `Unsupported::Segment`), PT1005 (two vertices at one point not joined), PT1006 (one edge written twice not merged). The last two are `differs`.

**Still not replayed (43), listed, nothing fetched.** Each needs an input that is neither in the corpus nor built by scx's writer, and the pin's own fragments were not copied: 12 record-assembly cases (the assembly of records has no public entry in scx_step), 7 spline-surface or spline-edge bodies, 4 partial torus or swept tube bodies, 8 sheet models and hand-written assembly files, 3 mixed solid and sheet, 2 inside-out or swapped-parameterisation surfaces (scx_make has no entry for a reversed-sense surface), 5 hand-written Part 21 fragments with vertex or loop shapes beyond the three above, 6 import-time heal options, 3 style or feature layers (scx_step has built these, so those reasons are stale, but the cases need an AP242 file), 1 ellipse region, 7 session-state (by design), 11 trim rounding (by design), 5 pin-record cases (schema 4 writer, history order, hostile arrays).

**Checks.** `step_replay` passes against the re-blessed count file; `xtask lint` passes; clippy `-D warnings` on scx-difftest is clean.

## PI-misc as built (12-02)

Task PI-misc: map the remaining `unmapped` rows of the ledger: `num` 324 fns, `mass` 149, `tess` 113, `sheetmetal` 106, `mesh` 100, `record` 97, `surface` 81, `boolean` 32, `repair` 26, `frames` 24, `taper` 22, `weld` 12, `sketch` 11, `curve` 10 (1,107 fns, 27,600 LOC). Notes carry rule `PI-misc`. After it the ledger has no `unmapped` row. Docs and ledger only; mapped against main as it stands (sheetmetal after PF15, tess with PT5c running).

**Pairing.** Most of these are cold leftovers of areas whose scx twins are named differently, so R8 missed them. Pairing was by module: `develop/*` to `scx_sheetmetal` (same file names), `mesh_reconstruction`, `mesh_reduce` and `nurbs-grid-mesh` to `scx_mesh` and `scx_tess::grid`, `mass/enclosure` to `scx_mass::enclose`, the `geom` value types to `scx_num`, and the SMLib database formats to PT302.

**Totals (fns / LOC).**

| state | fns | LOC |
|---|---:|---:|
| ported | 681 | 20,402 |
| replaced | 313 | 4,750 |
| partial | 18 | 490 |
| not ported (PT) | 95 | 1,958 |
| unmapped | 0 | 0 |

By area, not ported: `record` 88 fns / 1,423 LOC (PT302, the `.smb` database read and write), `tess` 2 / 413 (PT2, collar and motorcycle graph), `num` 5 / 122 (new PT2000). `partial`: `boolean/apart.rs` (the whole-operand apart shortcut), `mass/loop_area.rs`, `tess/pole.rs` (limit normal at a higher-order pole), the surface knot-line drop (PT69), and the `mass` rows of `loop_area`. The rows of 70 LOC or more (basis MEASURED) are the pin doc line read against the target module doc; the rest are JUDGED by cluster.

**Precision.** One sample of 24 random rows of 10 LOC and up: 22 sound, 2 weak (`api_brep::sort_morton`, a sort helper, and `enclosure::breaks_within`, a helper, both placed by their file's cluster). Plan on 90% for `ported` and `replaced`; the ported share is high because these areas were ported as modules with the same shape (sheetmetal 93 of 106, mesh 96 of 100, mass 133 of 149).

**Not ported: new PT row (PT2000).** The ID was grepped across `docs/` and is unused.

1. PT2000 (tier 3): the footprint of a path in a sketch plane, 5 fns, 122 LOC; corpus cases 0, app use unknown. The other not-ported rows belong to PT302 (2,906 LOC, 38 pin tests) and PT2 (existing).

**Checker.** `cargo xtask pin-ledger --check` against the ledger's pin `4b559ca428` is clean (29,681 fns, 29,710 rows, 29 stale). The ledger stays on that pin until the pin move reconciles it. PM1-8a (12-02) reconciled it to the pin ca720fa791: 34,071 fns, 34,154 rows, 83 stale (80 "PM1-8a as built"). PM1-8b (12-02) moved it through the restructure to 5ef0aba802, keyed by facade path (the kernel's split crates key as `solidcore::...`): 32,333 fns, 34,201 rows, 1,868 stale, the feature maths that left for the app (80 "PM1-8b as built"). PM1-8c (12-03) moved it to 67f842e559 (#25652): 32,530 fns, 34,401 rows, 1,871 stale; 5 carried, 200 added `unmapped`, 36 ported rows back to `partial` naming PF117-PF121 (80 "PM1-8c as built"). PM1-8d (12-03) moved it through #25258 to 08ddd4cd09: 33,431 fns, 35,084 rows, 1,653 stale; 304 carried from `solidcore_ssi_core` to `solidcore_ssi::patches`, 23 stale rows carried to the modules moved back, 199 stale rows present again, 632 `unmapped` for the smlib adapter (`solidcore_ops::isolated`, never ledgered before) and 51 for new functions (80 "PM1-8d as built").

## PT400 as built (12-02)

Row PT400: NURBS and procedural faces in body queries. Pin: `intersect/ray_tracer.rs` (voxel grid of leaves, `Lsi3LocalSolver` local Newton) and `query/brep.rs` `first_face_hit`, `face_hits`. Upstream PRs read in their newest form and taken in: #23181 (a shallow ray through a large cylinder's side is hit at its first crossing), #22030 (`first_face_hit`: hits grouped by distance, the faces of the vertex or edge at a hit all named, the shallow-ray sweep over radii and skews), #23763 (`face_hits` refuses a reach or hit distance that is not finite, skips faces the ray passes clear of, the box grown by the planar face's tolerance), and the newer upstream change for shallow and tangent sphere rays (a ray tangent to a sphere is one hit; inset by `i`, two at `20 -/+ sqrt(i (4 - i))`; just outside, picked only within its reach).

### What was found already built

Point-in-body through NURBS faces was already certified: `rays::cast` meets a NURBS face through `scx_surface::intersect_curve` (`nurbs_hits`, RY2: Krawczyk boxes over the Bezier patches), an undecided box makes the ray unclean and the next of the 13 fixed directions is tried (RY3, `tests/nurbs_cast.rs`); RY1 (NURBS curve against analytic) and RY4 (NURBS edge foot) were in. So PT304's and ST3's wait ("a NURBS ray in scx-bodyq") was already met for classification; the stitch docs that said nesting waits on the ray are corrected (`scx-stitch` lib, orient, error).

### What was built

- **`pick` dips on NURBS and procedural faces** (`pick.rs` `free_form_dips`). A ray that does not cross a free-form face but passes within the aperture is now picked at its nearest approach, where it was refused `Unsupported::Nurbs`. The certified search runs with the reach (plus a procedural net's gap) as its tolerance and reports every run of the ray within it: a crossing, a turning run's tangent contact, an overlap's ends. Each place brackets a golden-section least of the face's foot distance (the analytic kinds' method; the offset surface is replaced by the search). The search's own place is kept where the section does worse, so a dip the search proved is never lost.
- **A finer floor for a wide band** (`scx_surface::curve_within_nurbs`, `nurbs_hits::intersect_fine`). The box search's floor was one tolerance, so at an aperture of 0.06 a box 0.06 wide near a graze was undecided. The new entry cuts boxes and turning pieces to the body's zone while testing against the reach. `intersect_curve` is unchanged (floor = tolerance).
- **Typed refusal** `BodyqUnsupported::RayUndecided { at }` (code `ray_undecided`) where the search cannot prove a box at a face (crossings and dips) or NURBS edge; it was reported as `Nurbs` before. A procedural face with no net within the zone stays `Nurbs`.
- **One dip per approach** (`one_per_dip`, analytic and free-form). Two dips of a face with no rise of the foot distance between them (at their middle not above the larger by more than the zone) are one; the nearer is kept. The analytic torus graze along x at y = 0.3, z = 0.65 gave four hits (pairs 7e-5 apart, from both brackets about two near crossings of the offset); now two.
- **Tests**: `tests/nurbs_pick.rs` (6 tests) on NURBS twins (`common::nurbs_twin`, moved from `nurbs_cast.rs`) of the cylinder, sphere, torus and block: crossings at closed forms (1e-7); turned and far frames equal to the analytic body; grazing dips at closed-form distance (1e-9); #23181/#22030 shallow chords at `1.2 - e`, e from 2e-3 to 1e-4, depths `5 -/+ sqrt(e (2.4 - e))`; shallow and tangent sphere rays: tangent, inset 1e-4 and 1e-3, and 1e-4 outside the equator; #22030 rays up a corner and an edge pick the same faces at the same depth (1e-5). `tests/pick.rs`: `a_nurbs_face_is_refused_where_only_step_5_can_answer` is replaced on purpose by `a_nurbs_face_is_picked_where_the_ray_passes_within_the_aperture` (it proved the refusal this row removes; the new one checks the closed-form distance 0.5/sqrt 2 and the foot).

### Decisions (truth over pin)

- **Within the resolution of a tangent the NURBS search reports one touch.** The sphere ray inset 1e-5 (= the zone) gives one tangent contact on the twin and two crossings on the analytic sphere; the newer upstream sphere-ray change keeps two at 1e-7. Both are within the zone; scx's reading rule (a turning run is one contact) is kept. The depth of a tangent contact is placed within `sqrt(2 r zone)` of the tangent point (4e-3 for r = 1.3), not at it.
- **A face lying along the ray starts within the zone of its edge.** On the twin block, the side faces along a ray up a corner start 4e-6 before the bottom's depth (the overlap run's end), so the tie order by id differs from the analytic block. The pin's #22030 groups hits by distance before ranking; scx keeps strict (depth, id) order. Grouping is an open choice, not built.
- **Coincidence picks at aperture 0** are unchanged: a ray 2e-5 outside a sphere of radius 1.3 is picked at aperture 0 on both the analytic and NURBS bodies (scx's reach adds the coincidence); the newer upstream sphere-ray change gives none at 2e-5 for radius 2. Not changed here (analytic behaviour, not this row's).

### Counts and checks

instructions:u, best of 3, single-threaded test binaries, server build of main `d67a4a6f` against the branch: `pick` analytic tests (`--skip nurbs`) 262,232,057 to 262,237,942 (+0.002%); `classify` +0.006%; `classify_walls` +0.008%; `comb_pick` 1,851,475 to 1,854,525 (+0.165%); `pick_at` +0.001%; `nurbs_cast` +0.000%; scx-boolean `nurbs` 148.10G (+0.000%). `pick` has no callers outside scx-bodyq, `cast` and `intersect_curve` are untouched, so boolean corpus rays are unchanged. Nothing is Sampled: no Owed.

### Open

- **PT400b** (new row, 37 fns, 1,248 LOC): the tangent and G2 proofs over a NURBS net and its pcurves (`tangent_edge.rs` Use, margins, knot cells). `along.rs` `Field::of` has no NURBS field, so `tangent_all_along` still refuses a NURBS face.
- **Grazes along a knot line.** A ray 0.05 over the NURBS torus's tube top (a knot line in v, and in the seam plane y = 0 also the patches' shared u edge) is `RayUndecided` at an aperture of 0.06: the box search does not prove the boxes whose feet lie on a patch edge. The test accepts the analytic answer or that refusal. Proving foot boxes across a patch edge (both patches' feet at once) is the fix.
- Hit grouping by distance (#22030) and the coincidence at aperture 0 (newer upstream sphere-ray change), above.
## PF14 as built (12-02)

Builder PF14, branch `pf14` (on main cc11fdff). Scope: upstream #22066, "the direction faces run along, and into a face from its edge" (80 PM1-2(b)). It is kernel work, not an app feature: the pin adds new queries (`prism/measure.rs` `face_straying`, `wall_error`, `FaceRun`, `face_run`, `straight_candidates`, `inside`; `solidcore-ops` `measure.rs` `Straight` and `straight_direction`; `query/api_queries.rs` `edge_inward`), not a composition of existing ones. PM1-4 does not touch these functions.

**Built** (`scx-bodyq/src/straight/`, re-exported from `scx_bodyq`):
- `search.rs`: the pin's candidate search as it is. `FaceRun` (plane normal and slope, axis and slope, other), `straight_candidates` (plane-pair crosses, axes, then band directions by the pin's 2x2 solves, disc and strip tests and Farkas certificate), `inside`, `lean`, `Rows`. All 9 pin `straight_tests` ported (`search_tests.rs`); in `bands_that_meet...` the witness is taken 1e-12 inside its band because making it unit rounded it past the edge.
- `mod.rs`: `Straight` (`Along { direction, by }`, `Undetermined`, `NotStraight { face }`, `Unproved { face }`, `Undecided`); `straight_direction(&[(&Brep, FaceId)], cx)` over one budget; `face_straying(body, face, d, cx)` (None when no bound: a sphere, a general NURBS); `face_run(body, face, zone, cx)`; `edge_inward(body, edge, face, cx)` (the natural normal crossed with the fin's run). Each face is read once (`Facts`: wall kind, size from the charged tight box, definition). The zone is the document's resolution zone. `wall_error` is ported only in its `reach = false` form; prism's section has its own wall test.
- New refusals `NotOnFace` and `Seam` (`edge_inward`); `scx-num` `Frame::toward_y` and `FRAME_LEAN` (16 eps), with tests.

**Tests** (`scx-bodyq/tests/straight.rs`, 7, closed forms): block sides along z in any order and sense, faces of two bodies along the cross of their normals, parallel faces and an empty list `Undetermined`; a cylinder wall along its axis and wall with cap `NotStraight`; a sphere `Unproved` and no straying bound; a plane's straying its normal's share of twice its diagonal; three plates tilted inside their bands run along a direction each strays from by no more than the zone, and tilted past them `NotStraight`; `edge_inward` on block and cylinder rims, refused off the face and on a seam.

**Cost.** No existing path changes (new module, two new refusal variants, one new `Frame` constructor), so main's paths cost the same. The new queries have no main baseline; whole-test `instructions:u` on one core, body construction included: block sides 1.48M, cylinder 1.32M, sphere (refused/unproved) 1.38M, tilted plates 3.61M, `edge_inward` 1.47M. A face whose surface is not covered reads no tight box, so the unproved sphere costs no more than a plane.

## PT5c as built (12-02)

Builder PT5, branch `pt5c`, after PT5b. Scope: the pin's `MeshSpec`, `MESH_MIN_ANGLE` (25°, at most 30°) and its Ruppert-style shaping of triangles below that angle.

**One path.** `TessSpec::with_min_angle(radians)` turns shaping on. An angle not above zero, or above `MAX_MESH_MIN_ANGLE`, is refused as `TessRefusal::MinAngle`. There is no second spec type. Shaping runs inside `curved::refine` (module `shape`) after every triangle holds the chord. Each triangle sharper than the angle in space gets a point at its circumcentre in space. The point is carried to the scaled `uv` by the triangle's own affine map. When that lands outside the triangle's circle in `uv`, the circle's centre is used instead, so the point always removes the triangle from the Delaunay triangulation. Without the affine map, the NURBS test face diverged: its `uv` is not isometric near steep rims. With the map alone, points repeated and were refused as duplicates. Exempt triangles: one with a pole corner, one whose sides are all within the zone, and one whose sharpest corner lies between two boundary segments (a boundary corner keeps its angle, as in the pin). A point that crowds a boundary segment (inside its diametral circle) or crosses it asks for that edge to be cut at the segment's middle parameter. The face keeps shaping and gathers every cut it asks for. `face::rounds` then cuts the gathered edges in the wireframe and meshes every face again from a clone. Planar faces are meshed through `refine` with inner points only when shaping is on.

**Ending.** At most 24 shaping rounds per face and 16 rounds of edge cuts per body. A segment no longer than 4 zones is not cut. Faces left sharper are named in `PlanStats::unshaped` with their angle, and their triangles still hold the chord. The chord bound survives a cut because every curve's bound grows with its step.

**Shaping off.** One run on the wire, with no clone. The shaping round and the final check are out of line (`#[cold]`), outside `refine`'s chord loop, so the unshaped loop compiles as before.

**Tests (truth, `tests/shape.rs`).**
- A 20×1×1.5 box at 25° and 30°, a cylinder (r 5, h 20) and the NURBS bump block, each at two chords: every triangle not exempt holds the angle in space, `unshaped` is empty, and the mesh is closed and outward (T13 oracle) with crack-free polylines. Each bound is within the chord. Sample points are within the bound in closed form (plane, cylinder), or the volume gap is within chord × area (NURBS). `plan` gives the same mesh as `tessellate`.
- A prism over a 2° wedge: shaping ends, the mesh is closed and within the chord, the faces left short are named with their true sharpest angle, and a second run gives the same mesh. The fold check is off only for the body's own 178° edge.
- Out-of-range angles are refused, and unshaped specs mesh as before.

**Costs** (instructions:u, core 7, measured locally because both servers were loaded; ee599f83 → pt5c, shaping off).

| binary | before | after | change |
|---|---|---|---|
| plan | 2,042,562,357 | 2,041,716,679 | −0.04% |
| truth | 14,236,751,568 | 14,235,290,868 | −0.01% |
| curved | 46,112,052,261 | 46,094,789,273 | −0.04% |
| nurbs | 73,963,705,045 | 73,965,191,250 | +0.002% |

face and wire are within run-to-run noise (about ±0.5% from hash seeds). Difftest `t_mesh` was +0.0003% on the first build. A first build was +0.54% (plan) and +0.66% (truth): `corners` had stopped inlining and the shaping branch sat inside the chord loop. Both are fixed.

**Not built.** The pin's `size_at` field, and an edge length on planes. Shaping on does several meshings per body by design; its cost is not gated.
## PT1004 to PT1006 as built (12-02)

Task: the three STEP gaps PT1001 step 1 named (a revolved Bezier profile, two vertices at one point, an edge written twice). Branch `pt1004`.

**PT1004: built.** `scx_make::revolve` takes a cubic Bezier segment (`Segment::Cubic`, so a quadratic is its degree elevation): a new `Shape::Cubic` revolves to the exact procedural revolution of the curve (`Revolution` of a degree 3 NURBS generator, parameter `[0, 1]`), through the same wall, meridian and pcurve code as an ellipse arc. A cubic with a control point on the axis (a pole or a tangent touch) stays `Unsupported::Segment`, and one whose control polygon crosses the axis stays `Refusal::CrossesAxis`, so every case that was refused is refused as before at no added work. Truth (`scx-make/tests/revolve_cubic.rs`): the pin's profile `(2, 0) (4, 2) (2, 4)` with the lines back at rho 1 has volume 24.8 pi by hand (the integral of rho^2 is 7.2) and a wall area by Gauss quadrature of `2 pi rho |C'|`, on both sides of the axis, in a plain and a tilted frame, for a full and two partial turns; each body passes the BR8 oracle and the wall is a procedural face. `step_replay`: `a_revolved_spline_is_written_right_side_out` refused to match-truth (faces 4, shells 1). The pin's `sweep_turn` rows of PM1-4-d (#23447, #23517) are closed-path sweeps and do not overlap this revolve, so nothing was ported from 02ff0aab6e.

**PT1005 and PT1006: not kernel gaps.** The PT1001 step 1 measurement was wrong: its text edits added the new entities after `ENDSEC;`, outside the DATA section, so the refusals named `Malformed` were the harness's. With the lines inserted in the DATA section, scx's default read refuses both (`LoopNotConnected`, `SidesDisagree`) and `ReadOptions::closing_gaps()` builds both at truth: the box's volume 24, six faces, no findings. That option is the importer's existing, ruled path (74 R3: the importer makes no change to the file's topology; a vertex written twice and an edge written twice are joined by `closing_gaps`, with a stitch). I first ported the pin's `meet` (points within twice the allowance, never the two ends of one `EDGE_CURVE`) and `merge_twin_edges` into the default read, which passed, then took it out: it reverses the R3 ruling and two existing tests (`two_vertices_at_one_point_are_not_joined`, `a_sheet_with_small_edge_gaps_is_sewn_by_close_gaps`) assert it. The replay now reads those three cases with `closing_gaps`, and `a_loop_whose_ends_are_apart_is_still_refused` refuses a vertex 1 mm off (match-pin).

**step_replay, before and after (154 lines).** main: match-truth 64, match-pin 1, differs 2, unsupported 87. Here: match-truth 67, match-pin 1, differs 0, unsupported 86 (the two `differs` were the harness bug).

**Proposed 04 row.** `PT1004 to PT1006: PT1004 built (cubic Bezier revolve, exact procedural revolution, Pappus and quadrature truth). PT1005 and PT1006 were a harness fault (edits after ENDSEC); the pin's joining of a vertex or an edge written twice stays the opt-in closing_gaps (74 R3), now replayed with it. Accepted for review. For: no change to a ruled default, no added work on any case. Against: the pin joins by default, so a file the pin imports as written is refused by default here. Open: whether the default should join within the allowance (an R3 amendment).`
## PF19-a as built (12-02)

Builder PF19-a, branch `pf19a` (on main 221763da). Scope: the surface, sweep and loft fixes of 80 PM1-4-d (pin `02ff0aab6e`), read as the pin has them; the Boolean fixes are PF19-b. No fix needed a port: each either holds in scx by design (now shown by a pin or closed-form test) or is larger than a few functions and is named as a sub-row. No library code changes.

**Holds by design; test added** (no test changed or removed):
- **#23428** (`leave_saddle`, a minimize that stopped at a saddle of the distance). scx-surface `invert` is a global branch and bound over the patches, so a warm start cannot hold it at a stationary point. `nurbs_invert.rs` `a_warm_start_at_a_saddle_of_the_distance_still_finds_the_nearest_point`: the pin's three cases, the bilinear saddle `z = 2xy` from `(0, 0, 1)` (also moved by 1e6), the paraboloid's round maximum and the quartic ridge `150u² - 100u⁴`, at their closed-form distances `√3/2`, `√3/2` and 0.0817633827650059730.
- **#23608** (`apex_above`, the proved side of a section's plane an apex lies on, for the application to wind the section). scx's loft winds itself from the side of the next section or apex (`section::matched`) and refuses an apex within the resolution (`StepInPlane`). `loft_to_point.rs` `an_apex_on_either_side_of_the_section_gives_the_same_cone`: apex 20 above or below, on the plane and on the plane turned over, all give `π r² h / 3`; on the plane and ±half the resolution off it are refused by name.
- **#23853** (a loft whose net turns back across sections that widen by a jump; SMLib's monotonic check refused it, the pin refines the net). scx's check has no monotonic-net test, so the net is used as it is. `loft.rs` `a_loft_whose_net_turns_back_across_uneven_sections_is_valid`: the pin's sections, the top an arc through the parabola's three points (see PF19-a3); valid, volume between the end sections' prisms.
- **#23378, #23598** (a drafted near-straight imported spline whose walls the pin recognised as planes and lost their corners; a hard bound for an edge's tolerance). scx-taper gives a cubic a drafted wall of its own and recognises no form. `general.rs` `a_drafted_nearly_straight_spline_keeps_its_walls_on_their_corners`: the pin's stadium (two cubics within 1e-7 of y = 108.6, half circles of 24.3, 10° outward over 80). With the cubics' end tangents on the line it is a solid of the closed-form offset volume (REL 1e-7). The pin's own cubics are refused `Seam` (PF19-a2).

**Sub-rows (larger than a few functions; not built):**
- **PF19-a1**, closed sweep to the corner centres (#23447, #23517; ~750 lines): a closed line-and-arc path whose corner centres lie on the profile's inner edge, or within tolerance of it. scx refuses it `TightArc` (`sweep/walls.rs`, `radius - inward <= zone`).
- **PF19-a2**, taper kink between a cubic and an arc: a joint whose tangents differ by more than `SMOOTH` (1e-9) but whose offset gap over the span is far below the resolution (here 4e-8 rad, about 6e-7 mm at 14 mm of draft) is refused `Seam`; the pin builds it. Needs a corner rule for non-line kinks, not a wider `SMOOTH`.
- **PF19-a3**, loft sections with cubics (and other free-form segments): `section::pieces_in` takes lines, arcs and circles and refuses the rest `Degenerate`; the pin lofts NURBS section curves.
- **PF19-a4**, thread flanks on exact helices (#23611, `cylinder_section.rs`, 617 lines); built, see PF19-a4 as built.
- **PF19-a5**, speed of the gap check for arcs round a cornered path (#23470, ~680 lines; perf).

**Deferred elsewhere:** #23509 (torus label kept only where its form proves it) is on the import path, scx-step (PT1004–1006's area). #23277 (cone p3) and #23439 (tests only) belong to scx-ssi. Boolean: #18494, #22970, #23099, #23419, #23465, #23481, #23576 are PF19-b.

**Cost.** Tests only; no existing path changes, so main's paths cost the same.

## PF19-a4 as built (12-02)

Builder PF19-a4, branch `pf19a4`. Pin #23611 (`surface/procedural_sweep/cylinder_section.rs`): where a screw-swept wall (a thread flank) meets a cylinder on the screw's axis, the section is the helix through each profile point at the cylinder's radius, not a traced fit.

**What was built.**
- `scx-ssi` `analytic/screw.rs` (new), `screw_cylinder`, on the existing analytic dispatch for (Procedural, Cylinder) in either order; any refusal falls through to the coaxial route and then to tracing as before, so there is one route. A wall is taken when it is a `Sweep` with `Motion::Screw` and no radial law, its generator is straight pieces (lines, or degree-1 unit-weight NURBS), and the cylinder's axis lies on the screw's within 1e-3 of the tolerance over the reach (the misalignment is added to the deviation). `crossings` (the pin's `line_crossings`) finds the profile parameters at radius R. Each one's net row, `Screw::path(P(v))`, is the exact rational helix and becomes the curve. `on_cylinder` checks it with the control points' radii (the convex hull bounds the curve) plus the wall's own bound, within tolerance. `clip` (the pin's `clip`) cuts it to the wall's turn range and the cylinder's heights. The height is monotone along a helix, certified from the control-point heights, and the ends are found by bisection to float. Each curve runs along n_wall × n_cyl. A seam cut (the pin's `seam_cuts`) is not needed: the Boolean cuts curves at the seam edge.
- `scx-surface` `pcurve_of`: a NURBS curve on a procedural net that is one of the net's iso rows (also reversed) gets its exact iso-line pcurve (`procedural_iso`, through `nurbs_iso`), checked at the samples. Without it, the Boolean refused the exact helix `Unsupported(Pcurve)`. `Sweep::generator` is now public.
- Ledger: the six fns of the file are added to `88-data/pin_fn_ledger.tsv` (it predates the file). `intersect`, `line_crossings`, `clip` and `on_cylinder` are ported. `face_heights` is replaced (`Revolution::of`). `seam_cuts` is not needed.

**Tests (none changed or removed).**
- `scx-make` `screw_boolean.rs` `a_grooved_rod_meets_the_flanks_along_exact_helices`: a rod of r 4.2 minus a three-turn thread groove (tooth 4.0..4.4 × 0.5..0.9, pitch 1). The volume matches the closed form to 1e-7 relative. Every NURBS edge on the r 4.2 faces lies at radius 4.2 within 1e-12 and advances pitch 1 per turn within 1e-5. At least two helices. On main this case builds by tracing, with the helix off the radius by 1.5e-6.
- `scx-ssi` `analytic/tests.rs` `a_screw_wall_meets_a_coaxial_cylinder_along_a_helix`: one curve over three turns, radius within 1e-12, the pitch, height strictly changing, direction along n_first × n_second in both orders, and `pcurve_of` exact on both surfaces in both orders. An axis offset of 1e-3 and a radius off the flank (4.6) both fall back (`General`).
- The first test is the pin's own #23611 test (`solidcore-ops` `sweep.rs` `screw_sweep_meets_a_coaxial_cylinder_along_exact_helices`), with the same rod, groove, tolerance and Pappus volume, and with checks on the helix's radius and pitch in place of the record's point counts. No difftest case cites 23611 (the one hit, in `t_nurbs_pin.txt`, is a hash).

**Cost** (`instructions:u`, one pinned core, test binaries). screw_boolean, the existing 5 tests: 35.17G on main, 9.69G after (-72%: the existing rod tests' flanks no longer trace). With the new test: 11.58G. scx-ssi: 373.97G before and after (+0.000005%). scx-surface: 520.78G before and after (+0.00001%). No case refuses more. The pin's op was not timed alone: no pin build of `solidcore-ops` tests was at hand. scx's grooved Boolean takes about 0.10 s, against 1.34 s on main.

**No Sampled basis**: the helix is the exact net row, the bounds come from control points, and the clip is a bisection on a certified-monotone height. No Owed tag.

## PT304 as built (12-02)

Row PT304: orient a body and nest its closed shells for faces of any kind. Pin (02ff0aab6e): `topology/shell.rs` (`is_inner_shell_of`, `ray_fire`, `ShellRayTarget`), `topology_traverser.rs` (`is_inner_shell`), `brep/p9.rs` (`find_infinite_region`), `brep/p6.rs` (`shell_point`, `fire_at_inner_target`, `nest_*`, `split_closed`), `brep/p3.rs` (`orient_body`, `orient_ray_votes`), and `AssertValid` tests 8 and 12.

### Count first

No corpus case refuses for want of it. Across every count file (`crates/scx-difftest/tests/diff/*_count.txt`), the cases the pin builds and scx does not are 21 Boolean (9 `nurbs`, 9 `ssi_pair`, one each `no_exact_pcurve`, `imprint_trace`, `classify_seeds`) and the fillets' blend causes. The 11 non-SSI Boolean cases were traced to their refusal site with local, uncommitted instrumentation: 3 at the edge-face contact (`contact::ef`, a surface error), 3 at the vertex-edge foot (`contact::ve`), 2 in the imprint's loop records, 1 in face classification (`classify` from `meet`), and the `classify_seeds` and `imprint_trace` cases at their stages. None is at the pinch's nesting (`BooleanUnsupported::Nesting`) or the stitch's orientation (`NestingPending`). The stitch (ST3) and the Boolean pinch already nest NURBS shells through `classify_point` (PT400 found the NURBS ray built), so the ST3 wait was already met.

### What was missing, and what was built

The pin's validity tests 8 (the infinite region is the one `find_infinite_region` finds) and 12 (each inner shell `is_inner_shell_of` its region's outer shell) had no scx counterpart: test 5 signs each shell, but a cavity recorded outside its solid's skin, or a lump's skin recorded in the outside while it lies inside another lump, passed the contract.

- **`scx_bodyq::shell_side`** (new, `shell_side.rs`): which side of one closed shell a point lies on, `ShellSide::Of(region)` or `Unbounded`, `None` when no ray decides. It is `classify_point`'s ray step against that shell's faces alone (`rays::cast_in`, the cast with a shell filter; `cast` is `cast_in` with none). A point outside the shell's box (`shell_box`, the faces' boxes' union) is `Unbounded` without a ray; a ray that meets nothing of the closed shell is `Unbounded`. Every answer is a clean nearest hit, so certified, on analytic and NURBS faces (RY2/RY3).
- **Contract test 6, nested** (`scx-check` `nest.rs`, run after test 5 in `contract` and `contract_since`): each shell of a region lies on that region's side of every other shell of the region. One rule covers test 12 (cavities inside the one skin), test 8 (the outside's shells each outside the rest), a cavity inside another cavity of one region, and a region of two skins. `Unbounded` is the region's side exactly when the other shell is negative (test 5's certified sign). New errors: `Breach::NotNested { shell, other }` (`not_nested`), `ContractError::NestUndecided { shell, other }` (`nest_undecided`, Unsupported: no ray from any sample point decides) and `ContractError::Nest(BodyqError)`.
- **Cost guards.** A region of one shell is not read, so a body of one solid and no cavity costs only the region walk. Two shells whose boxes do not meet are decided by the boxes. `contract_since` tests only pairs with a shell an edit touched (the shells of test 4's scoped faces) unless the shells or regions changed.

### Newest pin forms (PM1-4-d and later, to 02ff0aab6e)

- The limit-root skip (part of #23131: a crossing that is a limit root decides nothing in `is_inner_shell`, `orient_ray_votes`, `is_inner_shell_of`): scx's cast already makes such a ray unclean (an undecided box is `Undecided`, and the next ray is tried), so it is the same rule.
- The nearest hit by distance (a038483605, 9cec0d8be8): the cast sorts hits by distance along the ray, and a second hit within coincidence makes the ray unclean.
- The PM1-4-d rows in 80: the only candidate near these sources is #23576 (the multi-turn coil enclosure in `mass/enclosure.rs`), which is the volume enclosure, not nesting; nothing to port here.

### Decisions

- **One rule, not the pin's two searches.** The pin finds the infinite region and each shell's parent by ray stacks; scx records the outside and each shell's region, so the contract checks the records instead of searching. The answer is the same on every body the pin calls valid, and certified.
- **Points of a shell: vertices, then edge middles, then face points.** A point within coincidence of the other shell (shells touching at a point, CF1) gives no clean ray and the next is tried. The full difftest found two such bodies, `seam-box-minus-sphere` and `seam-vertex-torus-box` (t_slice, Boolean point contacts), where every vertex of the cavity is the contact point; the edges' middles decide them. At most 8 of each kind, so a side no ray decides is `NestUndecided` after at most 24 points.
- **Not built (still `partial` in the ledger):** the sweep's cavity nesting (`nest_closed_shells_as_cavities`, `split_closed`), which scx-make does not need yet; region connectivity (`shell_connectivity`, `AssertValid` 18 and 19); `orient_body`'s ray votes, which scx replaces by the certified volume sign.

### Tests

`crates/scx-check/tests/nest.rs` (4 tests), each on the generated cavity block and on its NURBS twin (every face the NURBS image of its surface, degree raised by one): the cavity in place is proved (the boxes meet, so the rays decide); the lining moved 20 out is refused as `NotNested { lining, skin }` by `contract` and by `contract_since` from the proved base; the cavity relabelled a lump in the outside (lining in the outside, void made solid: every face bounds, every sign right) is refused as `NotNested { lining, outside's skin }`; `shell_side` against the lining and the skin from the cavity's middle (the void, the solid), past the block (`Unbounded`) and at a lining corner (`None`). The existing contract tests (cavities, stacks, checkers) pass unchanged.

### Counts and checks

instructions:u, best of 3, single-threaded test binaries, server build of main `1695779c5` against the branch: `scx-bodyq` unit tests 1,172,170,525 to 1,173,274,946 (+0.09%, the shell filter's branch per face); `scx-check` contract tests 11,250,904,392 to 11,256,201,131 (+0.05%, the cavity bodies now nested); `scx-check` since tests 198,818,087 to 199,677,296 (+0.43%, the same in the scoped contract).
## PT200 as built (12-02)

Builder PT200, branch `pt200`. Multi-piece radius laws for variable rounds: a B-spline or cornered law, the round cut where the law breaks, a law along a tangent chain, and the pin's #22016 law corner on a slot and step edge. Ported with #22510 and #22021 read, and PM1-4-b #19147 (`chain_of_radii`, newest form at pin 02ff0aab6e), so the law code is ported once.

**Shape.** `scx_blend::EdgeLaw` is the one law type: up to `LAW_PIECES = 8` polynomial pieces in Bernstein form over break fractions, from vertex `from`. `EdgeLaw::new` is one piece; `EdgeLaw::bspline` takes a clamped B-spline (degree 1-3) and converts it once to Bernstein pieces by Boehm knot insertion (each interior knot raised to the degree), in place of the pin's per-point de Boor (`bspline_evaluate`). A law whose pieces lie on one line is stored as one piece. `EdgeLaw::corner` is the pin's `corner_parameters` test, `|dl - dr| > 1e-12 (1 + |dl| + |dr|)`. The definition's `scx_surface::blend::Law` stays one Copy piece, so the record format is unchanged.

**Cut before, not split after.** The pin builds the round and then splits its faces at the law's corners (`law_corners.rs`, `split_noted_faces`). Here `scx_blend::law_split::cut` runs before the blend, for asks whose law has more than one piece or edge: it walks the ask's edges as one open chain from `from`, gives each edge its share of the law, cuts each edge at every break inside its share (`Draft::split_edge`, new in scx-brep, the inverse of `join_edges_at`), and places the law on every edge and piece (`EdgeLaw::placed`: the parameters at law fractions 0 and 1). The pieces stay in one ask, so each break vertex is a plain join and the trace lands on it, as the pin's `landed_on_through_point` does (#22016). Made faces name the asked edge (`Cut::back`) and the changes are composed with the cut's.

**Chain law (PM1-4-b #19147).** An edge's share is the pin's: its parameter interval times a running stretch, each edge's stretch the one before's times its entry speed over the one before's exit speed. Edges that are not one open chain from `from` (an edge off the chain, a start inside the chain, a closed chain) are refused `size_law_chain`; an edge closed on itself or not touching `from` stays `size_law_not_on_edge`.

**Rolling ball.** A `LawRound::RollingBall` law with a corner is refused by name (`size_law_corner_rolling`, with the corner's fraction): the two cones touch the corner ball on different circles, and the pin joins them by the corner ball's zone (dip, `sphere_zone`) or the cones' crossing (peak, `touch_circle`). Not built. A rolling-ball law on one line is its one cone, as before (BL56c).

**Truth tests** (`scx-blend/tests/law.rs`, closed forms checked piecewise, each body a solid under the contract): a degree-1 cornered law (sections against de Boor, volume as the pieces' cone-frustum sums); a quadratic law with a smooth knot and a double knot (three faces, volume by three-point Gauss, exact for the quartic r²); the rolling-ball corner refusal and the one-line cone; a linear and a cornered law along a two-edge chain in either order (two or three faces, a corner on the chain's vertex not cut again); chain refusals; knots and pieces checked by name; and the pin's #22016 slot-and-step block (the four slot and step edges, convex and concave, three cornered laws each, two faces and the closed-form volume per edge; the rolling-ball forms refused by name). `scx-brep/tests/heal.rs`: a split edge is two edges, refuses by name, and joins back. t_fillets' `fillet_variable` now asks `EdgeLaw::bspline` (knot errors `Unsupported`, other size errors `Refused`); the corpus has one linear variable case, no knotted one, and no case moves.

**Departures.** (1) Every break is cut, smooth or not (a piece's series may not cross a polynomial break); the pin cuts only at corners and marches smooth knots through, so a smooth knot leaves a tangent edge between two faces of the round here. (2) The #22016 test checks the cross-section round against its closed form; the pin's case asks the rolling ball, which is refused here (its volumes, l6 2.900200 / 0.744330 / 2.883669, l19 9.479435 / 2.376334 / 9.472978, l10 4.942629 / 1.247737 / 4.931130, are kept in the test's doc for the zone's builder). No Owed, no tolerance raised, nothing Sampled.

**Ledger.** The 30 PT200 rows: ported 1 (`FilletLaw::bspline`), replaced 16 (law evaluation, face splitting after, piece definitions, `law_in_parameter`), partial 3 (`build_law_corners`, corner classification), not-needed 4 (type tags, iso replacement, same-blend compare), not ported 6 (rolling-ball zone and touch circle, elliptical B-spline law).

**Cost** (`instructions:u`, test profile, one pinned core, `RAYON_NUM_THREADS=1`, min of 2, main `d67a4a6f7` vs branch): fillets corpus (`t_fillets::fillets_corpus_progress`) 4,400,613,226,845 to 4,400,767,256,392 (+0.004%); scx-blend tests insert -0.000%, size +0.000%, corner +0.007%, plan +0.000%, trace +0.001%, setback +0.019%, full_round +0.035%; law, on the 11 tests main has, +0.000% (the whole binary is +53.6%, from the 7 new law tests). Constant-radius rounds pay one test per ask (`cut` returns `None` for a one-piece law on one edge). A law makes `Size` 864 bytes; it stays `Copy`, and the crate's functions and the tests' helpers that took it by value take `&Size` (the public trace functions keep theirs).

**Open.** (1) The rolling-ball corner zone (dip) and crossing (peak), with `touch_circle`. (2) The elliptical-section B-spline law (`bspline_elliptical`). (3) Smooth knots marched through instead of cut, if one face per corner-free run is wanted.
## PF19-a1 as built (12-02)

Builder PF19-a1, branch `pf19a1` (on main 84fcca69). Scope: the pin's closed sweep whose corner centres lie on the profile's inner edge (#23447) or within tolerance of it (#23517), newest form at `02ff0aab6e`, ported in scx idiom as one path for open and closed paths.

**What the pin does.** A profile vertex within the corner band `size_estimate_to_zone_tol_3d(r) √2` of an arc piece's axis is taken as on the axis: the face it would sweep there is omitted, the straight walls are not moved (so the volume keeps the true offset), and the vertex's tolerance grows to cover the chords either side.

**What scx does** (`sweep/walls.rs`). The band is `near = max(zone, zone_for_size(radius) √2)`. A profile passing the axis by more than `near` is refused `TightArc` exactly as before, by the same first check. Within it, `touch` marks the outer loop's vertices within `near` of the axis; each must lie between two lines of the outer loop, and arcs and holes must keep `near` off the axis, or `TightArc`. A segment between two marked vertices sweeps no face (`Wall::OnAxis`; `SweepFaces::walls` now holds revolve's `Wall`, so a caller sees the gap by name). Each marked vertex is one vertex for its chain of arc pieces, placed where the walls either side meet: the crossing of the path-tangent lines through its places at the chain's two ends. Those lines are the adjacent line pieces' rails, so every rail and rim ends on its walls exactly and the BR8 oracle is silent at its 1e-7; the vertex records its spread as a measured accuracy when that passes the zone (the pin's grown tolerance). A chain of a whole turn keeps its first place. The walls keep the true offset: the volume error is of order `delta²`, below 1e-9 relative; the area differs by order `t delta (8 - 2 pi)` for an edge just short of the centres, so those tests check volume only.

**Tests** (`scx-make/tests/sweep.rs`, closed forms by Pappus): the pin's 4 x 1 bar round the 40 x 20 rectangle with corners of 2 (volume `4 (104 + 4 pi)` = 466.2654824574367, area `10 L`, 32 faces, the corner's inner wall `on axis`); bars of 1.9 (built as before), 2 - 1e-6 (volume) and 2.1 (`TightArc`); corner radii 0.5, 1, 3 and 5; a bar with rounded outer corners (`A l + 2 pi (r A - M)` and `P l + 2 pi (r P - S)`); a 6 x 1 bar round a circle of radius 3, whole and in halves (the cylinder, `36 pi`, `84 pi`); a rounded equilateral triangle; a ring keeping its hollow (`3 L`); #23517's offsets 0, 1e-9, 1e-6, 6e-6 to 1.5e-5 and 0.5 (valid, volume to 1e-9); the same at a thousandth of the size (built true or `TightArc`); an open line-corner-line within 1e-6 to 1.5e-5 (volume `2 w (36 + pi + 16)`). The existing `refuses_a_tight_arc` (a profile circle reaching the axis) still refuses. A wall of radius under ~1e-3 round a corner stopped scx-mass's 1e-12 integration (`StepControl`, also at offsets of 1e-4 and 1e-3, which build by the path unchanged from main), so the near-axis tests measured to 1e-9; PF38 measures 1e-3 and 1e-4 to 1e-12.

**PF19-a5 (#23470) checked: not the same shape.** The pin's slow path is its curve-surface gap check of arcs swept round a cornered path. scx's sweep builds exact closed-form walls and runs no gap check (its module states self-meeting is not checked), so there is nothing to port.

**Cost** (instructions:u, one thread). Refused: a refusal-only probe (20 `MitresMeet` refusals) 2,180,416 to 2,181,422 main against 2,181,851 to 2,181,934 here, within the noise; `refuses_a_tight_arc` 2,911,401 against 2,914,329 (+0.1%, the whole test). Built: 60 line-path sweeps without mass 42,784,685 against 43,008,907 (+0.5%, the per-vertex section lookups); `whole_turn_is_a_torus` 2,005,037,143 against 2,005,043,379. New built tests: the pin's rectangle with mass 234,455,560. Not timed against the pin.

**Proposed 04 row.** `PF19-a1: built (closed and open sweeps with the profile on or within the corner band of an arc piece's axis; merged vertex where the walls meet, accuracy recorded, true-offset walls; Wall::OnAxis in SweepFaces). Accepted for review. For: one path, Pappus truth, refusals unchanged in cost. Against: near-touch areas differ from the true offset's by order t delta; SweepFaces::walls changed type. Open: thin-wall mass at 1e-12 (scx-mass StepControl).`

## PF26 as built (12-02)

Builder PF26, branch `pf26` (on main 839cdf40). Scope: the pin's #22231 "morph", a body carried from a base surface onto a control surface (pin `deform/surface_map.rs`, `deform/brep.rs`). Kernel parts only.

**Built** (`scx-deform/src/morph.rs`, re-exported from `scx_deform`):
- `SurfaceMorph` over two `Reference`s (surface, uv domain, outward sense; `Reference::of_face` reads a body's face: its uv box, forward unless its front region is solid and its back is not). `Projection::{Normal, Along { direction, within }}`, `Carry::{NormalToNormal, Translate}`, `UvMatch { swap, flip_u, flip_v }`, `scale`. `map(p)` is the pin's `map_point`; `direction(v)` its scale-safe `normalize_direction`. A bad domain, scale or `within` is refused at construction, not at use.
- `morph(body, map, Faces::{All, Only(&[FaceId])}, aim, cx)`, the pin's `deform_brep`, topology and ids kept: zero scale is the body; the pin's `exact_rigid_matrix` (identity, plane-to-plane translation or rotation inside the base domain) moves the body by one `Affine` and keeps every exact kind; otherwise vertices are mapped, faces refit as cubic interpolants over their uv box (5x5, refined per direction to 65) and edges at the same parameter (9 to 65, ends the moved vertices), each to a quarter of the aim. Pcurves are kept. Partial selection keeps shared edges (refused as `Tears` past the aim) and every vertex on an unchosen face's edge.
- Accuracy: each kept pcurve's gap on its new surface is read at 17 samples; the use bound and the edge accuracy are `Basis::Sampled` owing the new `Owed::MorphFit` (tag 48), its size the larger of the gap and face miss + edge miss + old bound. A gap past the aim is refused (`Gap`), a shell turned inside out by the draft's orientation check (`Inverted`).
- Typed errors: `MorphError::{Refused(MorphRefusal), Exhausted, Cancelled, Defect(MorphDefect)}`, one refusal per cause (DegenerateDomain, NoFace, NoDomain, Scale, Within, Aim, NoFaces, NotOnBody, NotFinite, NoNormal, Miss, Tears, FaceFit, EdgeFit, Gap, Inverted).

**Tests** (`scx-deform/tests/morph.rs`): the pin's five (identity block, dome block and sheet, cell-interior bump, zero-scale and identity cylinder, direction validity and miss) held to closed forms, plus: parallel planes are the exact translation and a quarter-turned plane the exact rotation (every vertex, volume 400, kinds kept); the dome shear keeps volume 200 (Cavalieri) within area x aim/4; a partial bump on a block's top gains 400/9 (the biquadratic patch's mean height) and keeps every vertex; a slanted direction lands where its line meets the plane, carried `3 sqrt 2` along the control normal; half scale is the midpoint; partial translation of the top tears; typed refusals. `scx_check::contract` holds on every result.

**Differences from the pin.**
- Normal projection takes the certified global foot (`Surface::invert`) and clamps it into the base domain (shifting by whole periods first); the pin solves inside the domain. They agree wherever the foot lies inside.
- The identity fast path needs the nearest-point projection (a directional one on an identical surface is still a map, not the identity, off the surface).
- Fit and gap bounds are Sampled, not the pin's interval mean-value certificates (`Owed::MorphFit`).
- The closed-volume sign check is the draft's orientation check, not a volume integral.

**Rigid test box.** `Brep::bounding_box` is grown by the largest face accuracy and the zone; the rigid test takes it back off (`unpadded`), so a body flush with the base domain's edge reads as inside, as the pin's exact box does.

**Cost** (`instructions:u`, one pinned core, dev profile). Existing paths: only the `Owed` table and `OwedKind` gain a variant; scx-deform's `truth` binary 14,734,437,6xx before and after (+~200, noise). The new operation, whole test including body construction and closed-form checks: refusals 1.33M; identity block 4.65M; plane translation 5.29M, rotation 5.29M; plane-base bump sheet 36.4M; partial bump on a block's top 41.9M; dome (block both carries, sheet, NURBS bases, `scx-mass` at 1e-10) 21.9G, mostly the certified global inversion onto the bilinear NURBS base, once per mapped point, and the mass checks. The pin's count was not measured (its test needs the pin's kernel build).

**App parts not built:** `solidcore-ops` `morph.rs` (`MorphOptions`, default tolerance 1e-2), its doc page, the engine command and schema, the ui-egui dialog, locales and icons.

**Open (sub-rows).**
- PF26b: certify `Owed::MorphFit` (interval bounds on the surface and curve fits and the pcurve gaps, as the pin's), and certify the directional projection's end.
- PF26c: the pin's in-domain constrained nearest point for `Projection::Normal` where the global foot falls outside.
- PF26d: a local warm-started foot first for `Projection::Normal` on a NURBS base, the certified global inversion only where it is not proved (each mapped point now pays a global search).

## PF26b as built (12-02)

Builder PF26b, branch `pf26b`. Scope: `Owed::MorphFit` (tag 48), the pin's #22231 interval certificates of the morph (`certify_surface_fit`, `certify_curve_fit`, `check_boundary_edge_fixed`, `SpaceMap::enclose_box`/`enclose_jet`).

**Built.**
- `scx-surface`: `Surface::jet_over` and `jet1_over(Extent2d)` (the partials to order 2, or the point and first partials, over a box, cut at arc breaks and knot lines, hulled) and `Jet1::hull`.
- `scx-deform` `morph/enclose.rs`: the map enclosed over a box of points (`enclose_point`, `enclose_jet` -> `Jacobian { times, slack }`). The base foot by Krawczyk (`scx-algo`) over the base for `Projection::Normal` (gradient of `|P - S|^2`), by interval frame dots for `Projection::Along` (the certified directional end); a plane base is exact. The foot is proved the only one: a quadtree over the whole base domain (512 pieces, as the pin's) drops a piece by distance, by the KKT gradient-sign test where no minimum can lie, or by a Krawczyk step whose zeros lie in the proved box (`unique_box`, the root's box grown to 1/16, 1/64, 1/256 of the domain). The pin drops by distance only.
- `morph.rs`: `certify_surface`, `certify_curve` and `certify_kept`, the pin's mean-value forms and caps (65 536 cells, 4 096 spans, depth 10). Fits keep the PF26 sampled midpoint refinement; the certificate runs on a grid once it passes there (the pin certifies every grid from 5x5). A gap is bracketed by `pcurve_edge_gap` against the sampled/fit allowance, then the aim. Use bounds and edge accuracies are `Basis::Certified` (`Claim::PcurveOnSurface`, `Method::Interval`, joined with the old bound's basis) where the fits, the kept edge and the gap are proved; a proved tear or a gap proved past the aim is refused.

**Remainder Sampled (`Owed::MorphFit` stays, doc narrowed).** A foot on or past the rim of a curved base, or not proved unique (needs PF26c's in-domain constrained foot; the pin's enclosure handles the clamp); a fit the caps cannot prove; a gap that neither clears nor misses its allowance. Cases: `dome_shapes_block_and_sheet` stays Sampled (feet on the bilinear base's rim); `bump_inside_a_cell_is_caught`, `partial_bump_on_the_top` and the new `shear_over_a_wide_base_is_certified` are wholly Certified (tests assert no Sampled record).

**Differences from the pin.**
- Uniqueness of the foot is proved (KKT, Krawczyk pieces), not assumed from the distance test.
- A midpoint the map cannot enclose ends the certificate (`Unknown`, Sampled) where the pin quarters the cell; a cell whose Jacobian is still unproved at depth 10 is `Unknown` where the pin refines the grid (grids double, so the same box recurs one level up at every finer grid).
- Cells are cut breadth first, unproved ones depth first, so a box no cut proves reaches the depth cap after a few pieces.
- A fit not proved keeps its sampled bound (the pin refuses).

**Truth test.** `shear_over_a_wide_base_is_certified`: a 10x10x2 block over a bilinear NURBS base on [-5, 15]^2, carried by translation onto a dome; volume 200 (Cavalieri) within area x aim/4, every record Certified.

**Cost** (`instructions:u`, one pinned core, dev profile, whole test; before = main). Refusals and exact paths unchanged (refusals 1.16M, tears 3.97M, identity 4.49M, planes 5.13M, cylinder 44.8M). `dome_shapes_block_and_sheet` 9.32G -> 10.1G (+8%; the certificate meets the rim and stops). `bump_inside_a_cell_is_caught` 36.3M -> 9.43G and `partial_bump_on_the_top` 41.8M -> 3.48G: the certificate itself, about 20 000 and 11 000 cells (the mean-value form needs small cells near the bump). The new wide shear 25.8G. The pin's count was not measured (its test needs the pin's kernel build); the same form and caps over the same or fewer cells (the pin also certifies every coarser grid), with scx's enclosure at about a quarter of the pin's products (SM12b), so it is at or below the pin's.

## PF26b-cost as built (12-03)

Builder PF26b-cost, branch `pf26bc` (on `pf26b`). Scope: the cost of PF26b's certificates against the pin (comparison pin 5e7018e9bd) and main.

**Where the work went.** On a curved base every certificate cell enclosed the base foot twice (at its middle and over it), each with a global inversion seed, a Krawczyk box and the whole-domain proof that no other foot competes (`only_foot`, about 11 pieces): the wide shear ran 33 664 such proofs, 368 000 pieces, about 760 000 instructions each. Interval jets of the base were most of it.

**Built.**
- `Sole`: the `only_foot`/`unique_box` proof over a box of points holds for every box inside it, so a cell hands it to its middle point and the cells it is cut into (`certify_surface`, `certify_curve`, `certify_kept`). They prove only their own Krawczyk box, which must lie inside the proof's region; otherwise they prove afresh. Wide shear: 33 664 -> 624 proofs.
- Under a `Sole` (nearest point only), the seed is Newton from its region (`newton_foot`, 8 steps, inside the domain); the global inversion runs where that fails. The proof, not the seed, makes the foot the map's.
- The base jet the Krawczyk foot evaluated at the root is reused by `point_from`/`jet_from`; the system's value at the seed is not evaluated twice.
- A gap whose bound cannot be certified (fit or edge not proved) is bracketed against the aim alone, not first against the sampled allowance; a gap proved past the aim is still refused.
- No tolerance, cap or early exit changed; the same cells, records and refusals on every case.

**Cost** (`instructions:u` of the op alone: the run that skips only volume and area minus the run that also skips the op; one pinned core, best of 3; the pin through an uncommitted recorder probe, scx through an uncommitted test probe; main = 50534a9b3).

| Case | Pin | pf26b | This | Main |
|---|---|---|---|---|
| bump (plane base) | 27.15G | 9.09G | 9.08G (0.33x pin) | 34.3M |
| partial bump | 9.17G | 3.32G | 3.30G (0.36x) | 1.9M |
| plane base, dome, shear | 43.29G | 15.56G | 15.55G (0.36x) | 10.3M |
| plane base, dome, normal | 145.1G | 51.26G | 51.30G (0.35x) | 240M |
| wide shear, bilinear base | refuses, 0.77G | 24.58G | 8.19G | 37.2M |
| dome on bilinear base, shear | refuses, 0.54G | 0.194G | 0.194G | 35.1M |
| dome on bilinear base, normal | refuses, 0.57G | 1.70G | 1.53G (+24% on main) | 1.23G |

Main certifies nothing, so its counts are not the certificate's price; no case refuses on scx. The dome cases stay Sampled (feet on the base's rim) and spend most of their time in the sampled fit, as on main. The wide shear, which the pin refuses, still costs about 10x the pin's refusal; what is left is per-cell interval jets of the source, fit, base and control (about 500 000 instructions a cell over 16 352 cells). Next: a tighter form (second-order) for fewer cells.

## PF30 as built (12-02)

Pin #23509 (a torus read back from SMLib's flat arrays is kept only where its form proves it: `Torus::from_label_unless_found_stands` now asks `AnalyticSupport::proved_on`, the form lying on the torus found and the torus evaluating as the form, where it asked only `lies_on`). No library change: scx has no found-versus-label choice to make. A written `TOROIDAL_SURFACE` is the torus of its own numbers, to the last bit (`scx-step` `geom::surface`; the record's reader likewise reads the stored frame and radii exactly). A B-spline is a torus only where `recognize` proves it within the body's allowance (certificate, deviation recorded), and otherwise stays the written net unchanged. The pin's wrong torus (found by circles through three points of a short tube, off the form by rounding over the arc squared) cannot arise.

Truth test: `scx-step` `geom::tests::a_torus_read_from_its_net_is_kept_only_where_the_net_proves_it` (the pin's `a_reader_takes_a_torus_labels_own_numbers_only_where_the_form_is_off_the_torus_it_finds`, over tubes of 60 to 0.02 degrees, radius 13.7 about 26, at and away from the origin): the surface is the torus within the allowance of the net, or the net as written; and a written torus is kept bit for bit. The pin's join case (`a_pipe_joined_to_a_pipe_of_lines_and_arcs_builds_one_body_of_both_volumes`, Pappus volumes 10170.259935237927 + 1002.8772940460799) is a pipe sweep through the engine and has no STEP or record step to port.
## PF33 as built (12-02)

Builder PF33, branch `pf33` (on main 4c7a4354). Scope: NURBS surface point inversion built every Bezier patch's piece on every query (one blossom and one Bernstein bound per patch, about 1.6e9 instructions a query at 16384 patches, warm start or not). The pin's #22945 adds a cell index to its own (different) search for the same reason; the idea is ported, not its code.

**Built.**
- `scx_nurbs_surface::patch_tree`: `PatchTree<D>`, the surface form of the curve's `SpanTree` (QK1). The knot span pairs, `u` outer and `v` inner (the order `patches` uses), in a pre-order tree of the boxes of each patch's `(p + 1) x (q + 1)` control points with the range of their weights; runs halve at `start + len / 2` down to 8. Cached on the surface as `OnceLock<Arc<PatchTree>>` (first use builds it, clones share it, `PartialEq` and `Debug` ignore it, as the curve's). `SpanBox::EMPTY`, `add_point` and `join` are now public for it.
- `scx-surface` `nurbs_invert`: the search walks the tree nearer box first. A box bounds the squared distance from below (`box_sq`: each axis gap taken short by `eps (64 (p + q + 1) R + 16) m`, `R` the weight ratio, so it is also below any corner's computed distance). A patch is blossomed alone (`patch_at`, bit for bit the patch `patches` blossoms with the rest, tested on random surfaces of every knot and weight kind) only when its box is reached, and its piece bound built only when its box is still open. The seed is the best corner of every patch with exact ties to the first patch and first corner, as the scan was, now found by box-pruned descent. One path: `invert_in` and the callers' patch caches (`distances_within`, the pcurve fit's on-surface check and source, the seam's sides) are gone. `global_solve` is no longer used here.
- The gap `eps` is `GAP_REL` of the diagonal of the box of every control point (it held the Bezier hull it was taken from), so a foot can move within the certified gap only. No tolerance was raised.

**Tests.** Every existing inversion test passes; the saddle test is unchanged. `the_charge_counts_every_patch_of_the_face` is replaced on purpose by `the_charge_counts_the_patches_a_query_reaches` (it proved every patch was charged, which is what this removes; the new one proves the charge is under half the patch count and a unit less still does not finish). New: 16384 patches, polynomial and rational, against a brute force over every patch's pieces (nothing nearer than the foot less 1e-11, under 2000 units a query); a flat 128 x 128-span face, closed form (the height over the square, the corner distance past it); a patch blossomed alone equals the one blossomed with the rest; the tree's boxes hold the surface and a clone shares the tree.

**Cost** (`perf stat -e instructions:u`, one pinned core, a probe test of `Surface::invert` on a 128 x 128-span bicubic and on small ones, the queries' differences):

| case | before | after |
|---|---|---|
| 16384 patches, first query (tree built) | 1561 M | 27.9 M |
| 16384 patches, each later query | 1566 M | 26.3 M |
| 16 patches, a query (200 queries) | 10.70 M | 10.08 M |
| 4 patches, a query (200 queries) | 10.02 M | 9.98 M |

The probe's summed distances are the same bits before and after.

Difftest groups (the whole group, one thread, pinned core), before and after: booleans 7372.05 G → 7330.87 G, fillets 3830.10 G → 3828.35 G, step_replay 559.75 G → 559.45 G; every group passes on both sides. The pin's cost for the same query was not measured (it needs a probe test inside the pin's tree, which is read-only here); it is open.

## PT45c as built (12-02)

Row PT45c: `intersect_curve` deciding a grazing hit of an analytic curve on a NURBS surface, for fillets case `14755-round-between-cone-and-plane-chamfers#0` (refused `geom_crossing`: the end faces' edge `x`, an arc of radius 22.5, meets the round only on its extension, and the search ends `Undecided` at `t` 0.92 of `[0, 1.23]`). Pin: `surface/surface/p8.rs` `global_curve_intersect_from`, which takes the general case through the surface tree against the curve tree and Newton, accepting a point within the distance tolerance (sampled, so it never meets a near-singular system).

### What was built

- **A third foot box** (`nurbs_hits.rs`, `Search::foot_path`): where a grazing box's two foot boxes (centred on Newton's foot of `T`'s middle, and `U x V` grown by an eighth) both fail, the box about the path of the feet over `T` (the hull of Newton's feet of `T`'s ends and middle, grown by half its width and by `U x V`'s) is tried. A grazing curve can move its foot over `T` farther than `U x V` is wide (in 14755, about twice). The proof is the same Krawczyk test over a box holding `U x V`, so it is certified; no tolerance moved and no Owed.
- **Cost bound** `FOOT_PATH_FLOORS` (1e4): the third box is tried only on boxes whose image is within 1e4 floors. Tried on every box it cost 79% on the `nurbs_hits` tests; under the bound, see the counts.
- **Test** (`tests/nurbs_hits.rs`): a big circle (radius 22.5 and 5, at two angles) grazing the exact rational cylinder on the edge `v = 0` of its extent is one tangent at the closed-form touch point; before, `Undecided`.

### 14755: not moved

It is still `geom_crossing`. With the foot proofs settled, the search stops at a box next to the edge (`v` in `[9.5e-7, 1.9e-6]`) where `g` excludes zero by only about 1e-4 against `|C'| = 22.5`: the box goes to Krawczyk on `F`, whose Jacobian is nearly singular, and fails at the floor. Splitting `T` alone (tried, up to 64 splits) does not help: `F`'s image is set by the box's `U x V` width. Moved to PT45d.

| Row | What | State |
|---|---|---|
| PT45d | near-tangent floor route for intersect_curve (14755): certified tangent proof when g is small relative to \|C'\|·\|Su×Sv\|, else Sampled under a new Owed (pin p8 global_curve_intersect_from) | built (PT45d as built) |

### Counts and checks

instructions:u on one pinned core, best of 3, main `6e9b6aa64` against the branch: the `scx-surface` `nurbs_hits` tests (less the new one) 3,252,817,160 to 3,276,781,719 (+0.74%); `t_fillets` with `t_blend_replay` 173,803,273,345 to 173,803,272,259 (unchanged). `t_blend_replay` passes on both; `fillets_corpus_progress` panics on both at its pin record (`fillets_pin.txt` was made against the earlier pin), so its count file was not rewritten and its case outcomes were not compared here. `scx-surface` nextest 686 passed; clippy, `xtask lint` and `sampled-ledger` clean.

## PT45d as built (12-02)

Row PT45d: the near-tangent route for `intersect_curve`, fillets case `14755-round-between-cone-and-plane-chamfers#0` (left at `geom_crossing` by PT45c). The ruling allowed a certified tangent proof or a Sampled port of the pin's `surface/surface/p8.rs` `global_curve_intersect_from` under Owed 50. It is certified; no Owed was taken and tag 50 stays free.

### What was found

PT45c read the stop as Krawczyk on `F` failing near a singular Jacobian. Tracing the boxes showed the near-singular box never needed `F`: the foot test should have proved it. That test failed on a width, not on geometry. It enclosed `G = ((S - C) . S_u, (S - C) . S_v)` at the box's middle point over all of `T` with `C` over `T` held in an axis-aligned box. A curve moving along the ruling of a cylinder whose axis is not a coordinate axis then widens the `S_u` row as much as the `S_v` row. In 14755 the `S_u` row was 6.6e-6 wide where the feet move 5e-7, so Krawczyk could not contract.

### What was built

- **Mean-value foot rows** (`nurbs_hits.rs`, `Search::foot_middle`): `G` at the middle point over `T` is the direct enclosure met with `G(m, t_m) - (C'(T) . S_u, C'(T) . S_v)(T - t_m)`, and the columns come from the same jet. This replaces the two `foot_system` calls in `foot_over`. Both forms enclose `G`, so their meet does too, and the proof stays certified.
- **Proved regions** (`Search::search_range`, grazing branch): where a grazing box's foot box `k` misses `U x V`, the box holds no root. Before, `y x T` was still marked proved, which skipped the neighbouring box that does hold the feet. Once the mean-value rows proved more boxes, an oblique graze within `tol` came back with no hit. Now only a box whose feet it analyses (`k` meets `U x V`) marks the region proved.
- **Test** (`tests/nurbs_hits.rs`, `a_circle_grazing_an_oblique_cylinder_within_tol_touches_it_once`): big circles graze an exact rational cylinder on two oblique axes. The radii are 1 and 4.17, at three angle and size pairs, 1e-6 inside the edge `v = 0`. A gap of 0, 0.5e-6 or 0.9e-6 gives one certified tangent at the touch point; 1.1e-6 or 2e-6 gives none. On main, these cases were `Undecided`.

Probe grid over 480 configurations (3 axes, 2 radii, 4 circles, 5 gaps, 4 heights about the edge): on main 164 were `Undecided`, on the branch none are. The z-axis results are unchanged. Two things are left open and outside the test. Touches just past the edge (`v` -1e-6 to -3e-6, within `tol`) give one hit on oblique axes and none on z; both readings are within `tol`. Radius 4.17 at angle 2.0 gives no hit on any axis even at gap 0, on main as well.

### Moved

`14755-round-between-cone-and-plane-chamfers#0`: `unsupported geom_crossing` to `built [truth]` (V 53547.850656; pin 53547.850741). No other fillets outcome changed. `fillets_count.txt` was re-blessed for that one line only. `fillets_corpus_progress` passes on main and on the branch; it no longer panics at its pin record.

### Counts and checks

These are `instructions:u` counts on one pinned core, best of 3, comparing branch point `a1bc8c5a6` with the branch.

- **`scx-surface` `nurbs_hits` tests** (less the new one): 3,789,140,624 to 3,377,622,981 (-10.9%). Fewer boxes fail the foot test and split.
- **`t_blend_replay`**: 216,486,075,142 to 216,486,161,510 (unchanged).
- **`t_fillets`**: 4,473,670,698,776 to 4,622,210,788,901 (+3.3%). All of the rise is 14755, which is now built. Run alone, 14755 goes from 54,402,208,095 to 203,054,862,021 (+148.65e9), against a group change of +148.62e9 at the median. The refused cases' cost is unchanged.
- **Open:** 14755 against the pin. The difftest reads the pin's recorded answer, so this run gives no pin count for it.

`scx-surface` nextest: 696 passed. Clippy (`-p scx-surface --all-targets -D warnings`) and fmt are clean. No API changed. The rest of the difftest suite (577 tests) passes. `xtask lint` passes after the merge of main. At the branch point it stopped at a clippy type error in `scx-fates` `tests/roles.rs`, outside this change. After the merge, `scx-surface` nextest is 697 passed, and fillets and blend_replay pass with 14755 still `built [truth]`.

## PF100 as built (12-03)

Row PF100: case `14755-round-between-cone-and-plane-chamfers#0`, built `[truth]` by PT45d. Its op cost 122.6e9 `instructions:u` against the pin's 2.53e9 (48 times the pin), where the guard allows 1.5 times.

### What was found

The certified net and trace are held by interval wrapping, not by the geometry.
- At a point, the feet's series coefficients read x2 ≈ 2e-4, x3 ≈ 4e-6 and x4 ≈ 1.3e-7.
- Over a span 0.0034 wide they read x2 ≈ 2.2, x3 ≈ 20 and x4 ≈ 200. Over 0.0067 they read x4 ≈ 3500 and x5 ≈ 8e4.
- The span's bound grows about as h^7: 3e-5 at width 0.0067 (over the 5e-6 allowance), 2.6e-8 at half that.
- The net kept 5248 spans and the trace took 4442 knots. The rails' own step is 2.05, which asks for about 9.
- Raising the series order (K from 6 to 7) did not help: 4896 spans.
- Tightening constants cannot close the gap against an h^7 bound.

### What was built

The run goes to the pin's own shape, the sampled trace of row BB1b (`Owed::TraceContraction`), as the 12-01 parity rule allows. The ledger owes its certification.

`trace.rs` `CONTRACTED` (the first knot's ratio of the rails' own step to the box test's) moves from 480 to 390.

The fillets corpus's first-knot ratios fall in two groups: up to 325, and from 454 on. The values above 325 are 454 for 14755, 544 for one case on an edge 87 long, and 505 to 829 for the far-centred crown. The bound sits near the middle of the empty band, so no case lies close to it on either side. Its doc comment says so.

### Moved

`14755-round-between-cone-and-plane-chamfers#0`: `built [truth]` to `built [sampled]`, owed `TraceContraction`. V is 53547.850657 (pin 53547.850741). No other fillets or blend_replay outcome moved.

### Counts

These are `instructions:u` counts, best of 3.

- **14755 op only** (`nomass - noop`, one pinned core): 3,235,297,065 - 2,544,837,248 = 0.690e9. That is 0.27 times the pin's 2.531e9, down from 122.57e9 certified.
- **`t_fillets`**: 3,513,208,972,906 to 3,382,664,290,079 (-3.7%), over main merged at `c92ecba84`.
- **`blend_replay`**: passes, with its count file unchanged.

### Research row

Taylor-model certificate for blend net/trace series (wrap confined to the top-order remainder); 14755 certified needs it; would cut span counts across certified nets.

## PT1200/PT1201 as built (12-02)

Branch `pt1200`. Placement ruled 12-02 (Brett: family crates, plan R1–R3 and §2.5): the features go in `scx-fabrication`, the FC1 home (tab and slot and the other joints land there later). It sits in layer 11 after `scx-weld-features` and depends on core crates only, not `scx-features`. It has its own frame: `Stage`; `Fabricated<I>` holds `scx_check::Proved` from `contract_since` against the input; typed `DogboneError` and `FingerError` (stage plus cause, Display, `kind()`); and records under magic `SCFB` with a `Kind` tag (`encode`/`decode`, `ParamError`). The closed `Feature` enum is unchanged. Each module's doc has the pin-to-here table, and the ledger maps all 51 pin functions (30 dogbone, 21 finger joint).

**PT1200, `dogbone`.**
- The pin's logic is kept: picked edges first, then the vertical corners of picked faces; the off-axis skips; the wedge, T-bone and minimal centres; and the extension through open ends and the pull-back at blind ends.
- One cylinder per relieved corner, all cut in one `boolean_all`.
- Every skipped pick is in the report's `skipped` as a typed `DogboneSkip` (`Why`, `Corner`). When nothing is relieved, the feature refuses `NoRelief(skips)`.
- The parameters are a record (`Kind::Dogbone`); a record of another kind is refused.
- Not ported: picking by point (`faces_at`, `face_point`). The caller picks with `scx_bodyq`, so a skip names its face by id.

**PT1201, `finger_joint`.**
- The pin's plate axis (area-scored opposed planar faces), joint line, frame, `2n + 1` pattern, allowances and cutter box are kept.
- Each plate's tools are cut in one `boolean_all`. The overlap is one `boolean` intersection.
- Divergences:
  - Parallel and apart plates are refused (`Parallel`, `Apart`), not `Ok(None)`.
  - An overlap face that is not planar is refused `Curved` (Unsupported, owed): the extent is read exactly from the overlap's vertices.
  - The shortest segment is the document's zone, not the pin's 1e-6 mm, which is below the resolution.
  - The margin across the plate is ten zones.
  - The stepped-overlap clip unions a plate's tools and intersects them once with the whole overlap. The pin clips per region. The two match unless one region's tools reach into another region.
  - Both plates must be given in one frame. The pin's world transforms are the caller's.

**Truth** (`crates/scx-fabrication/tests`, 17 tests). Each feature result is run twice and must be the same both times, with its input unchanged.
- Dogbone, on a 40 x 30 x 20 block with a 20 x 10 x 5 pocket. The volume removed per corner is computed in closed form:
  - normal: `r² (π/2 − 1)`;
  - minimal: two circular segments at `(r + gap)/√2`;
  - T-bone (both sides): `π r²/2`.
  - Picking the floor and picking the four edges give the same volume.
  - Picking the convex outer edges refuses `NoRelief` with 4 skips.
  - The refusals are: radius, gap, angle, and a missing edge or face. The parameters round-trip.
- Finger joint, on crossing plates 100 x 40 x 10 and 100 x 10 x 50:
  - With 1, 3 and 2 inverted fingers, the volumes are `A − n·w·100` and `B − (n+1)·w·100`, with `4n + 6` faces each.
  - Clearance and edge offset volumes match the pin's cutter box.
  - A stepped overlap keeps the second plate's material over the step, by the step's volume.
  - The refusals are: count 0 and 65, negative clearance, clearance at least a segment wide, offset, parallel plates and apart plates.
  - A dogbone record decoded as a finger joint is refused (`ParamError::Kind`).
- The pin does have tests at 02ff0aab6e: `dogbone_tests.rs` in core and in ops, and two small `finger_joint` tests. PT1200's earlier note "no pin tests" came from the 81 inventory, which missed them.

**Cost** (`instructions:u`, one pinned core, whole test binary). The figures include the test's own block and Boolean setup, both runs and the mass checks.

| Test | instructions |
|---|---|
| Empty harness | 1.0M |
| Dogbone, normal from floor | 364M |
| Dogbone, normal from edges | 361M |
| Dogbone, minimal | 390M |
| Dogbone, T-bone (2 sides) | 702M |
| Dogbone, convex refused | 5.2M |
| Finger joint, 1 finger | 94M |
| Finger joint, 3 fingers | 171M |
| Finger joint, 2 inverted | 131M |
| Finger joint, clearance | 103M |
| Finger joint, offset | 94M |
| Finger joint, stepped (clipped) | 178M |
| Finger joint, parallel and apart | 7.6M |

No existing path changes: no other crate is touched. The costs were re-measured after the move to `scx-fabrication`'s own frame; see the table.

## PT700 as built (12-02)

Task: the PT700 row, bodies from spline surfaces and spline edges. Branch `pt700`.

**Built: `scx_make::spline_body`.** A constructor that takes the topology the caller states: points, edges on any curve kind over a given interval, and faces on any surface kind with loops of (edge, sense) uses, made as a solid (one region per connected piece) or a sheet. Nothing is inferred or healed. Pcurves come from `Draft::fitted_loops`: the closed form where there is one, otherwise the certified step-5 fit, with the gap recorded on the use where it is past the zone. No pcurve is sampled, so no Owed tag is taken. `Draft::finish` checks the result, including the certified orientation of each closed shell. Refusals are typed: `MakeError::SplineBody(SplineBodyFault)` names a bad index, an empty loop, no faces, a face with no uv loop (the writer's cause), or a body `finish` refuses (its cause). The one shared-file change is that variant in `scx-make/src/error.rs`.

**Seams on a B-spline surface.** A closed B-spline surface has no period in scx, so the pcurve writer cannot move a seam's second use across, and the fitter caches one pcurve per edge. Both uses would get the same pcurve, and the loop would come out open by the domain width. `spline_body` fits the seam once (as a two-use loop of its own) and passes both uses as `Given`s. Each use goes on the side of the domain its direction of travel picks, by the counter-clockwise rule: up the `u` end and down the `u` start, or along the `v` start and back along the `v` end. The second use is moved by a whole domain width, an exact move of its control points. This works for straight and curved seams. Other surface kinds are unchanged. *Superseded by PT700c (below): the surface now carries a proved period, and `seam_givens` is removed.*

**Tests (truth, `scx-make/tests/spline_body.rs`).**
- A box of bilinear spline patches bounded by spline lines (volume 200, area 220).
- Two boxes sharing no edge make two solids.
- An open set of patches makes a sheet (area 90).
- A rational quadratic spline cylinder, with spline rims and a spline seam, has volume 100π and area 90π.
- These are refused, each with its own fault: no faces, an index past the end, an open cube, an inside-out cube.

**step_replay (154 lines).** Main: match-truth 67, match-pin 1, unsupported 86. Branch: match-truth 68, match-pin 1, unsupported 85. None of the 7 rows that stopped at "no scx_make entry" still carries that reason:
- `a_cylinder_whose_rims_are_splines_of_two_half_circles_keeps_its_wall` was unsupported and is now match-truth (500π, 3 faces). The replay gives the seam the reader would add, a ruling at u = 0, and splits the top rim there.
- `a_closed_spline_wall_with_a_curved_seam_keeps_all_faces` is now sub-row **PT700c**. The seam (start 0) or the rims (start 0.3) cross the closed B-spline's cut. With no period, no pcurve may cross it, and the fitter refuses with `Jumps`. The pin's lift works because SMLib's surface is periodic. Closing this needs a period on a closed B-spline surface whose knots allow one.
- `a_short_edge_on_a_spline_face_imports_closed_on_any_knot_range`: the short edge runs 1.5e-3 mm off its face, against the file's 1e-5 mm tolerance. The pin's import keeps it. `spline_body` refuses it, because a made edge lies on its faces, and the fitter reports `OffSurface`. This is now listed under import-time heal, like the coil spring, whose surface lies 0.2% off its edges.
- `explicit_outer_bound_crossing_a_closed_nurbs_seam_stays_trimmed` and `periodic_knot_tube_faces_import_and_mesh` are sheets. The round trip judges solids only, so they are listed with the sheet models. `knot_multiplicities_are_checked_before_they_are_expanded` is a hand-written Part 21 refusal.
- **PT700b**, the spline loft solid, was out of scope and is unchanged. Its replay case `write_signed_volume.rs::a_lofted_b_spline_solid_is_written_right_side_out` is already match-truth on main.

**Costs** (instructions:u on one pinned core, local).
- The refused cases cost nothing new. All 7 rows were skipped on main and are either built now or skipped again. The entry's own index refusals return before any geometry is made: `no_faces_is_refused` runs at 1.17M, against 1.15M for the bare test binary.
- Built: the spline-rim cylinder's replay (make, write, read, check) is 2.160G against 3.06M for an empty filter. The truth test of the rational spline cylinder (make, check, volume and area) is 508M. The spline-patch box is 13.8M. The seam is fitted once per face, as the fitter's own cache would do.
- The pin's import of these files was not measured, because no pin build exists on the build hosts and a full pin build was out of the time cap. The 1.5× check against the pin is open.

## FS1 as built (12-02)

Branch `fs1`. The owner's feature-crate plan (R1 to R4, research 89): `scx-features` is split into family crates by `git mv`, and `scx-weld-features` is `scx-weld` again.

- `scx-prismatic`: cut, hole, pocket, extrude-cut, extrude to next, side, pattern. Header `SCXF` and its codes kept, so its bytes are unchanged; codes 1, 2 and 7 to 11 retired.
- `scx-gears`: toothed, shaft spline, spline record, under the new header `SCXG`. The shaft spline subtracts through `scx-boolean` itself (causes `Make`, `Boolean`, `Misses`; kinds and names unchanged).
- `scx-plastic`: emboss, wrap, lip (PT27, PT38). `scx-surfacing`: fair, fill, bridge (PT31, PT32, PT37). `scx-paths`: space and point paths, path sweep, helix, project (PT41).
- `scx-drawing`: `line_family` and `paper_gaps` from `scx-planar`. `cell_grid` stays in `scx-planar` (it uses planar's crate-private `Region::proved` and certified contact; open on FC5).
- `layers.txt [family]` lists the nine families. `cargo xtask layers` refuses an edge between two families and a record header owned twice.

No result changes and no test removed. One expectation changed: `scx-prismatic` `tests/frame.rs` counts 5 owned tags, not 12. The pin ledger's targets and the PT homes above follow the moves. Cost: build-only (no algorithm changed). Nothing outside the crates' own tests stored `scx-features` records.
## PF36 as built (12-02)

Builder PF36, branch `pf36`. Pin #24186 (`turned_over_in_turns`, `tangent::turned_over`): where a convex chamfer and a concave one meet tangentially at a vertex and the edge folds back, the convex edges are chamfered first and the concave ones on what that leaves. Before this, scx built such a corner as the BL65 Mixed chamfer corner (two Coons faces, Sampled `Owed::MixedCorner`), which is wrong in volume on both corpus cases.

**Shape.** `scx_blend::mixed::turned_over` decides the order from the geometry before anything is built. It reads each asked edge's bend (`plan::character`) and its leaving direction at each end. An edge is in the second turn when it is concave and a convex asked edge leaves their shared vertex within 2° of its own leaving direction (it folds back). Concave edges running on from a second-turn edge (leaving directions within 2° of opposite) join it, repeated until nothing changes. `None` unless both turns have edges. `scx_blend::insert::turned_over_in_turns` runs only when every ask is an equal chamfer and no setback is asked. It builds each turn as the one-pass build does (`blend_seams`, the old `blend_uncut` body), composes the changes (`Changes::then`), and maps each made face's ask back to its place in the caller's asks, chains numbered on from the first turn. Spent budget or a stop propagates. Any other refusal in a turn falls back to building together, as the pin does.

**Departures.** (1) Convexity is read along the whole edge (`plan::character`), not at the vertex as the pin does; no other corpus case changed. (2) The 2° tests are on the cosine between the unit leaving directions (`cos 2°`), not on the angle. (3) The pin's `native_places` (mapping the second turn's edges back through the first build) is not needed: scx keeps edge ids across a build. (4) The BL65 Mixed chamfer corner is kept for asks this rule does not take: chamfers by distances or distance and angle, and equal chamfers that do not turn over.

**Cases moved** (fillets corpus, both off `KNOWN`, both now built certified, no Owed): `24060-chamfer-slot-rim-running-into-post-foot#5`, 16230.653924 against the closed form 16230.653924441 (was 16234.14, Sampled); `report-peg-front-and-concave-chamfers-together-d2#3`, 9374.142833 against the truth 9374.14 at the case's 4e-5 (was 9383.37, Sampled).

**Tests.** `crates/scx-blend/tests/rails_cross.rs`: the test that the peg's front edge and concave arc chamfered together build as the Mixed corner is changed on purpose, because one equal chamfer of the two now builds in turns. The Mixed corner test now asks two equal distances along the top (`Chamfer::Distances`), which this rule does not take, and checks the same vertices, Owed tags, determinism and contract as before. New: `the_peg_s_front_edge_and_concave_arc_in_one_chamfer_are_the_edges_chamfered_one_at_a_time`: for d = 2 and 5, the body built together is byte-equal to the front edge chamfered and then the arc on the result, is solid under the contract, has nothing Sampled, makes two faces both naming ask 0, and at d = 2 has volume 9374.142833 to 4e-5. No test removed.

**Ledger.** `turned_over_in_turns` and `tangent::turned_over` ported (MEASURED); `native_places` not-needed.

**Cost.** `instructions:u`, test profile, one pinned core, one thread, main `839cdf401` against the branch: fillets corpus (`t_fillets::fillets_corpus_progress`) 4,466,328,813,219 to 4,462,464,310,388 (-0.09%; the two cases build two plain chamfers in place of the Coons corner). scx-blend chamfer tests (best of 2): insert +0.000%, chamfer_corner +0.001%, chamfer_apex +0.004%, chamfer_angle -0.021%, cone_chamfer -0.004%, mixed_vertices -0.000%, mixed_wrap +0.000%. The decision costs one bend per asked edge only when every ask is an equal chamfer with no setback.

**Open.** The pin reads convexity at the vertex; a corpus edge whose bend changes along it would tell the two apart.
## PF38 as built (12-02)

Branch `pf38`. Scope: scx-mass stopped on its step control (`StepControl`) at 1e-12 on thin walls, found by PF19-a1: a wall of radius under about 1e-3 round a sweep's corner (offsets 1e-3 and 1e-4), and quarter shells with a small round off the origin.

**Cause (measured).** Each face is Green's theorem in uv: an outer K7 rule along the trims over an inner K15 integral `G(u, v)` along iso-u lines, each piece held to the accuracy times the larger of its value and its share of the floor. `G` is itself adaptive, and where its cuts change with `u` it steps by up to its own stated error. The outer rule then sees a jump whose difference of rules shrinks with the piece exactly as the piece's floor share does: halving never passes it, and it bisects to depth 48 (the failing piece on the sweep's corner wall: width 5.6e-15, rules differing by 1.65e-33 against a hold of 5.6e-34, no sample rounding).

**What the pin does** (`mass/integrator/properties.rs`, `kronrod_integrate_with` and `boundary_properties`). Every piece is held to the whole face's scale (area / 10 times `max(10 sqrt(area), distance from the origin)` to the moment's power), at least 1e-12 absolute, so such pieces pass at the face's tolerance.

**What scx does** (`face::integrate`). Faces that converge are untouched: the same bits. Where the outer rule still gives up, the face is integrated once more with the inner integrals' stated error read as the outer samples' noise (`InnerError::Noise`): the existing `within_rounding` pass of 74 MR2a, which already did this for moved nets (`inner.counted`). A piece whose rules differ by no more than the inner errors can make them passes, and its stated error gains that. scx keeps its per-piece share instead of the pin's face-wide hold, and states the inner noise rather than absorbing it in a looser tolerance. No tolerance or floor was raised. Nothing Sampled.

**Tests** (closed forms). `scx-mass/tests/thin.rs`: quarter shells of length 1 (section the quarter annulus `r..R`): volume `pi/4 (R² - r²)`, first moment `((R³ - r³)/3, same, V/2)`, area `pi/2 (r + R) + pi/2 (R² - r²) + 2t`, area moment `(r² + R²) + 2 (R³ - r³)/3 + t (r + R)/2` per axis and `A/2` along z, all moved by the translation. Thin rounds (r 1e-3, 1e-4, 1e-6, t 1) and thin shells (t 1e-4, r 1 and 10), at the origin and at (8, 2, 8), at 1e-9 and 1e-12: each value within its stated error of the truth, and that error within the accuracy of the sum's largest term. On main, (1e-3, 1) and (10, 1e-4) at (8, 2, 8) and (1e-6, 1) at the origin stop at 1e-12. `rounding.rs`: the shell (1e3, 1e-6) of 72 §14.31 now holds at 1e-9 and 1e-12 too (it stopped before). `scx-make/tests/sweep.rs`: the 4 x 1 bar 1e-3 and 1e-4 inside the corner centres, volume `2 w L` to 1e-12 (miss 1.1e-13 and 0, stated 1.45e-11); the helper's 1e-9 note is gone. Offset 1e-5 still misses its truth by 8.6e-11 at 1e-12: that is the sweep's order-`delta²` body (PF19-a1), not mass, so the 1e-9 tests stay.

**Cost** (instructions:u, one pinned core, release test binaries, main a1bc8c5a6 against pf38). Unchanged binaries within 0.05%: `far` 74,065,270,614 to 74,066,314,822; `enclosure` 49,595,512,108 to 49,595,520,620; `truth` 13,366,198,510 to 13,366,835,100; `scx_mass` (unit) 7,287,565,561 to 7,287,565,859; `faces`, `memo`, `knot_spans`, `behaviour`, `spans`, `closure`, `tp_kernel_d` all within 0.06%. Difftest `t_mass` 2,027,998,638 to 2,028,230,129 (+0.01%). Grown by the new work only: `rounding` 3,839,584,152 to 4,016,713,200 (the (1e3, 1e-6) shell at two more accuracies), `sweep` 15,480,658,183 to 16,299,250,823 (the new test: 1,725,065,269 failing on main, 2,540,812,500 passing), `thin` 15,674,656,384 (new). A stuck face pays its failed attempt(s) and one more; thick bodies never reach it. Not timed against the pin.

**Proposed 04 row.** `PF38: built (a face whose outer rule stops on the inner integrals' cuts is integrated once more reading their stated error as sample noise; thin rounds and shells hold at 1e-12). Accepted. For: no tolerance raised, converging faces bit-identical, closed-form truth on volume, moments, area. Against: a stuck face costs its failed attempt again; scx keeps per-piece holds where the pin holds face-wide. Open: offset 1e-5 sweep's order-delta² body (PF19-a1), not mass.`

## PF25 as built (12-02)

Branch `pf25`. Scope: #22680, Split Face with 3D curves. This row ports the geometry of the tool sheet that a chain of 3D curves sweeps along a direction, in its newest form at the pin (`geom::curve_sweep` and its ops shims).

**Placement.** A new module, `scx-boolean` `curve_sweep.rs`, next to `imprint.rs` rather than inside it. `imprint.rs` is the stage-5 imprint of an intersection graph. This module builds the tool's surfaces, which a caller writes as a sheet and splits with (`split_faces`). Nothing is in scx-local yet (see Open).

**What moved.** All of it is exact, with no Owed tag, so tag 50 stays free.
- `sweep_direction` takes the given direction, or else the mean normal at each sample's nearest foot. It refuses a direction within `ALONG_FACE = sin 1°` of every foot's face. Refusals are typed `SweepRefusal`: `NoFace`, `NoDirection`, `AlongFace`.
- `sweep` returns one `Swept` per piece: the surface plus the `u` and `v` it covers. Each front faces the curve's left (`dir x G'`).
  - A line is a plane strip: `u` runs along the sweep and `v` along the line's run across it, over `[0, length]`.
  - An arc whose axis is exactly parallel to the sweep is a cylinder over the arc's angles, turned so its normal is the left.
  - Any other circle, ellipse or NURBS piece is an exact `Extrusion` of the curve along `-dir`, over heights that pass the box. A conic's extrusion runs over whole quarter arcs, at most a turn each, trimmed in `u` to the span.
  - An open chain's ends run on past the box across the sweep: an end line is lengthened, and an end arc gets a lead or tail line.
  - Refusals are typed: `NoPieces`, `NotFinite(i)`, `AlongSweep(i)`, `EndAlongSweep(end)`. A parabola or hyperbola piece is `Unsupported::Generator(i)`.
- `reach_past`, `run_on_across` (with the pin's `run_on` folded in), `closes`, `turn_about` and `loop_turn`. `loop_turn` checks for crossings over at most `MAX_LOOP_POINTS = 8192` points.

**Truth over pin.**
1. The pin cuts a non-parallel arc into quarter rational Béziers and extrudes their control rows over the box heights. scx extrudes the curve itself (an `Extrusion` of the circle or ellipse). That is the same point set, exact, and the same holds for an ellipse and a NURBS curve.
2. `loop_turn` decides whether an edge's two ends lie apart across another edge using a band. In scx the band is `tol * min(edge length, size)`; the pin uses `1e-9 * size²`. scx still sees every crossing the pin sees. It also sees a short edge crossed nearly along it, which the pin's absolute band misses.
   - Test `a_short_edge_crossed_nearly_along_it_is_seen` uses the loop A (0, 0), B (1e-3, 0), C (0.3, 0.9), D (-0.1995, -7e-7), E (0.2005, 7e-7), F (0.25, -0.8).
   - The loop crosses itself (AB and DE). The pin calls it counter-clockwise; scx gives `None`.

**Tests.** There are 13, in `crates/scx-boolean/src/curve_sweep_tests.rs`, each checked against a closed form:
- the pin's tests in scx form:
  - the mean normal on a cylinder of radius 29;
  - the nearest foot deciding the direction;
  - the refusals;
  - the 1° cutoff: 0.99° refused, 1.01° built, `1/ALONG_FACE = 57.2987`;
  - run-on, closes, and the turn of a square;
  - `loop_turn` on a square, a circle, a chord, a bow tie, uneven lobes, a crossing at a vertex and a doubled point;
- the square's four plane strips, with their ends, heights and normals;
- a slanting line lengthened by exactly the run-on distance;
- the quarter arc as a cylinder, for both senses and both sweep directions: its `u` ends lie on the arc's ends and its normal is the left;
- an axis 1e-12 off the sweep, extruded, matching `S(t, h) = G(t) - h z` to 1e-12;
- a tilted half circle, with its lead and tail lines and the extrusion's heights in closed form;
- a whole ellipse, extruded exactly;
- an arc from 0.3 to 0.3 + 2π, covered by two trimmed quarter-arc extrusions.

No test was removed. The pin has no difftest records for this change. The case files that match `curve_sweep` belong to the unrelated curve-sweep primitive, so no difftest cases were added or affected.

**Ledger.** 24 rows were added; the ledger predates these fns.
- Ported (MEASURED): `geom::curve_sweep::{sweep_direction, line_strip, arc_strip, reach_past, run_on, run_on_across, closes, turn_about, loop_turn}` and their ops shims.
- Replaced by `extruded`: `arc_beziers` and `extruded_rows`.
- Replaced: the ops `vec`/`arr` forwarders.

`pin-ledger --check` against the comparison pin reports 24 fewer missing rows and no new errors.

**Cost.** Counted as instructions:u on one pinned core, one thread, with the scx-boolean lib test binary, main 0ffc50deb against pf25:
- the 161 existing tests: 33,167,601,660 before, 33,167,618,945 after (+0.00005%);
- the 13 new tests: 1,391,252 in all.

No existing path is touched: the change only adds a module. It was not timed against the pin's op, because nothing calls it yet.

**Open.**
- The app-level orchestration is not ported: sampling the chain, writing the swept surfaces as one sheet (faces joined along the sweep lines), splitting with that sheet, and the pin's `split_piece_sides` arm.
- No entry exists in scx-local for that yet. `split_faces` with a sheet tool is still `Unsupported` for procedural faces, so that must be added before the extrusion pieces can be used.
## SD3 as built (12-02)

Row SD3 (slow-down): NURBS surface enclosure (`scx_nurbs_surface::enclose`) hot in the offset case `cone-side-broken-by-a-hole-shell-in-2-open-bottom` (op 3.4x the pin: 38.127 G pin, 130.94 G scx).

**Where the cost is.** A frame-pointer profile of the case: `shell::hollow` → `join::gate` → `scx_check::faces_cross` → `scx_ssi::general::intersect` → `march` → `March::residual` (80%) → `certify::jets::<4>` (58%) → `partials_over::<4>` → `piece` (57%); `end_terms` → `jets::<1>` 8-10%. The gate runs twice (66% from `hollow` on the made shell, 30% from `join::extend_resolved` / `offset_faces_by`). About 1.43 M enclosures, two thirds at `N = 4`, all on one rational degree (2, 1) piece over boxes 1e-5 to 1e-2 wide, about 78 k instructions each. The weighted net is already stored on the surface (not rebuilt per call), and each call is one piece, so there is no basis to share across pieces; PF33's `PatchTree` does not apply (it bounds patches, not partials).

**Built.** `quotient` leaves out its terms in `w^(i,j)` past the orders the Taylor sums hold (`i > ou` or `j > ov`: past a degree, or past `N` in a point-wide direction). Those are exactly 0, and the pin's product with `[0, 0]` only widened its sum by rounding (about 1e-300, often a subnormal product). Entries with every term inside are the pin-order bits; the others are the same truth in a narrower interval. For `N = 4` on degree (2, 1) that drops 20 of 55 terms. The reciprocal of `w^(0,0)` is taken once (`Ivl`'s division, the same bits).

**Tests.** `regrouped_sums_hold_the_truth_and_lie_inside_the_pin_order` is now a helper over `N`; new `past_the_degrees_the_quotient_holds_the_truth` runs it at `N = 4` (degrees 1 to 4, 118 boxes): every partial holds the exact one on a 7 × 7 grid and lies inside the pin's full form (every term). The widths are the same as with every term; the regrouped Taylor sums (SM12b, not this change) are up to 0.5% wider than the pin order on a few entries at `N = 4` (1.0 at `N = 2`), so that test allows 1.01.

**Cost** (`instructions:u`, one pinned core):

| run | before | after |
|---|---|---|
| probe: 155 800 `partials_over::<4>` on a rational cone patch | 12.16 G | 9.83 G (-19%) |
| offset case `cone-side-broken-by-a-hole-shell-in-2-open-bottom` | 130.63 G | 110.25 G (-15.6%; about 2.9x the pin) |
| fillets case `2708-fillet-curvature-continuous-angled-ends` (all calls) | 139.36 G | 139.36 G |
| offset group | 159.76 G | 139.38 G |
| fillets group | 3886.83 G | 3880.93 G |
| booleans group | 7342.75 G | 7339.66 G |
| `scx-nurbs-surface` lib tests | 241.55 G | 241.57 G |

Every group gives the same output on both sides.

**Open.** The 1.5x goal is not reachable from the enclosure: even a free `partials_over` leaves about 56 G against the pin's 38 G. What is left is the callers': the gate over the offset shell runs twice, and the march residual asks `jets::<4>` (third continuity) at every step; the pin has no certified march to compare.
## PT200b as built (12-02)

Builder PT200b, branch `pt200b`. PT200 made `scx_blend::Size` 864 bytes, a multi-piece `EdgeLaw` inline, so every constant-radius ask carried the law's storage and `Size` stayed `Copy` under a `clippy::large_enum_variant` allow.

**Shape.** `Size::Law` now holds `Arc<EdgeLaw>`, built by `Size::law(EdgeLaw)`. `Size` is `Clone`, not `Copy`, and a constant size carries no law storage; the law is shared, so cloning an ask's size (the asks are cloned by the law cut, the corner's size search and the offset's carried rounds) never copies the pieces. A side table indexed by edge was not taken: the law is placed on edges by the cut and read through the ask that names it, and a table would need its own lifetime and keys beside the ask. `EdgeLaw` itself stays `Copy` (the cut places a copy of it, `**law`). The clippy allow is removed.

**By reference.** `Size` is no longer `Copy`, so `Size::scale`, `radius`, `held` and `at_wedge` take `&self` and the public `trace`, `trace_across_seams` and `trace_past` take `&Size`, as the crate's other functions and the tests' helpers already did. Where a size is read for its radius alone, `Size::radius()` replaces matching a copy. No behaviour moved.

**Cost** (`instructions:u`, test profile, one pinned core, `RAYON_NUM_THREADS=1`, one run each, main `839cdf40` vs branch): fillets corpus 4,466,257,394,166 to 4,466,430,509,789 (+0.004%); blend_replay 216,206,310,909 to 216,207,762,490 (+0.001%); the 63 scx-blend test binaries together 73,089,687,417 to 73,087,268,507 (-0.003%), single binaries between -0.27% (`cliff`, small) and +0.12% (`chamfer_angle`, small). The change is below the 0.5% noise bar; no work was added (an ask's size clone is a copy of 24 bytes for a radius, one reference count for a law, where a copy was 864 bytes; the cut's one `Arc` per law ask is the only new allocation). Nextest on scx-blend and scx-offset: 620 passed. Clippy (`-D warnings`, all targets) and xtask lint pass.
## PR1k as built (12-02)

Builder PR1k, branch `pr1k`. Scope: the two Boolean rows that failed (not refused) in `booleans_count.txt`: `20390-edge-notches-with-arcs-tangent-to-the-plates-side#11` (`classify_seeds`) and `pocket-grazing-a-slanted-face#9` (`imprint_trace`). Both are one root: a plane in contact with a cylinder wall along a lens no deeper than the coincidence (research 04 SS4, thin lens), which scx cut as a crossing a hair off the wall's end. Both now build.

**Pin functions.**
- 20390: `Cone::intersect_with_plane` with `sweep_end_on_the_lens` (`surface/cone/p3.rs`, pin #20434, commit 5a6ecde768): a plane touching a wall whose tangent line is off the face, with a sweep end between the tangent line and a crossing, touches along that end as one tangent line. Its rim rule is `Ellipse::intersect_with_line`: an arc that starts on a line a hair inside its circle touches it at its start.
- Pocket: the pin's later fix is `update_tolerances_after_boolean` (#16187, commit 8d122477d1), which centres a vertex between its edges' ends after the operation. scx failed earlier, at the same thin lens as 20390, so the port is the same three rules, not that pass.

**What changed.**
1. `scx-ssi` `analytic::section::cylinder`, new `touched_end`: the one tangent line of a plane in contact with a wall goes to the wall's sweep end when the plane is within the tolerance at that end and not at the other. In 20390 the plate's side is 1.6e-10 inside the R6 arc wall and the tangent line was off the face, so it was dropped. In the pocket it lay 6e-5 inside the face and left a sliver. This goes beyond the pin (which takes only the off-face case): the on-face sliver is the same lens. Truth over pin.
2. `scx-surface` `intersect::classify`: a run of near events that holds the curve's end is placed at that end: always for a run with one root (a crossing); for a run with a turn (a tangent) only where the end stands no farther off the surface than the turn. Otherwise the touch stays at its turn: a block edge grazing a tiny sphere has its true touch at the turn, 4e-6 off, with the edge's end 1e-5 off. The curve is within the tolerance over the whole run (monotone between events), so the end stands for it. Before, 20390's floor rim met the plane at y=31.500043 instead of the arc start y=31.5, and the pocket's rims 7/18 touched 3e-5 rad in from their start, splitting a 5e-5 sliver off the section.
3. `scx-boolean` `imprint::next`, new `lens_touch`: two half-edges leaving a vertex at directions `a` apart, with curvatures differing by `dk`, are a touch when `a^2 <= 2 zone dk` (the lens between them no deeper than the zone), and their curvatures order them. Where curvatures and directions agree the order is unchanged. The pocket's plane trace leaves V24/V25 3e-5 rad off the rim arc's tangent (lens about 8e-10 mm); the direction order put the line on the wrong side of the arc and the walk failed.

**Results.** 20390: failed `classify_seeds` -> built, 30 faces, V=719959.7182958836 (pin 719959.7182958878). Pocket: failed `imprint_trace` -> built, 19 faces, V=115697.1644214 (pin 115697.16723, rel 2.4e-8).

**Cost** (`instructions:u`, one core, `taskset`, min of 3, the filtered `booleans_corpus_progress`, including the harness; main -> branch): 20390 242.49M -> 298.96M; pocket 180.35M -> 213.49M (both now build rather than stop at the failure). Whole booleans run: 7422.15G -> 7421.97G (one run each). The whole run passes; only these two rows change outcome, both to `built truth+pin`, and `booleans_count.txt` records them.

**Tests.** `scx-surface/tests/arcs_on_planes.rs`: an arc starting a hair inside the plane meets it at its start (crossing); an arc starting a hair before the top, against a plane 4e-10 inside the top, touches at its start, and against the top's own tangent plane touches at the top. `scx-boolean/tests/ops_cases.rs`, newly building, each checked against its closed form: the drill grazing the seam vertex at `d 5e-6` (volume within 1e-7; its `Seeds` refusal is gone from the known list), and the 16 roll cases 1e-6 inside the face at turns 1e-8..0.03 (once `pole_edge_along`; valid solids with the closed-form volume, full 120-case sweep). In the sweep two cases 1e-4 inside at turn 0.03 (frames 1, 3) now refuse as `no_exact_pcurve` rather than `ssi_pair`: still refused, a different name; `roll_refusal` records it.

**Checks (after merging main 6129f307).** nextest `scx-surface`, `scx-ssi`, `scx-boolean`: 1390 of 1391 pass; the one failure, `scx-ssi` `march::every_branch_is_on_the_truth_and_covers_it` (`cylinders_perpendicular`, 1.18e-6), is release-only and deterministic: it passes in a debug build, and 82 and 73 record the same failure (same value) in release on earlier bases. Clippy clean. Booleans difftest: the whole run passes, only the two rows change. Fillets and blend difftests (`t_fillets`, `t_blend_replay`): both pass, no case worse.

**Cost after the merge** (same method): 20390 311.16M, pocket 224.16M, whole booleans run 7392.72G. Op only (an uncommitted probe skipping the op, then only the volume and area, on each side; the pin by the recorder, `record --all booleans`, the same filter; each side's op = its no-mass run less its no-op run): 20390 scx 32.1M vs pin 648.4M (0.05x); pocket scx 26.0M vs pin 263.0M (0.10x). The rise over main is the case now building: the difftest's own volume and area check is 45.7M of 20390's run and 11.8M of the pocket's (paid only on a built result), and the op runs past the point where it failed before. The empty-filter floor is 150M on both sides.

**PM1-4-c:** none in this row's code.
## SD1 as built (12-02)

SD1 looked into why the blend round slot is so much slower than the pin. Case 1 (`every-block-cylinder-crease-top-edge-after-arc-round-r1#3`) was 220x the pin in op-only instructions. SD1 found two algorithmic causes and fixed both. Every difftest output is unchanged.

- **The whole net was edited for each small box (81% of case 1).** `scx-surface`'s `restrict` cuts a box out of a surface's NURBS form by splitting at the box's ends. The general surface/surface intersection does this for many small boxes. Each split inserts knots in every line of the net. The new `NurbsSurface::spans(axis, lo, hi)` keeps only the knot spans the box meets: their knots, and the lines of the net those spans read. `restrict` calls it before the splits, and starts from a borrowed surface instead of a clone. Boehm insertion reads only the knots and points around the span it inserts in, so each kept line splits bit for bit as it does in the whole surface. The test `spans_split_as_the_whole_surface` compares the two, piece against piece, over every knot pair and some inner values, on both axes.
- **A map lookup inside O(n²) loops (about 15% after the first fix).** `scx-ssi` `zeros::link` looked up each port in a `BTreeMap` inside its pairing loops. It now reads the ports by position from a vector in key order, and loops only over the nodes (for node merging) and the outer arc ends (for bridging). The pairs are visited in the same order, so the result is identical.

**Cost** (`instructions:u`, one pinned core, whole difftest run including the mass checks; base is main at 4b428a149):

| Run | Before | After |
|---|---|---|
| every-block-cylinder-crease-top-edge-after-arc-round-r1 | 1119.8G | 373.8G (−67%) |
| cov-fillet-exact-cone-cylinder-sharing-a-ball-r1 | 272.67G | 272.63G |
| 1207-fillet-bar-top-edge-after-boss-arc-round-r0-5 | 75.39G | 64.60G (−14%) |
| cov-fillet-exact-oblique-plane-cone-rim-r1-5 | 240.37G | 240.59G (+0.09%; codegen, no added work in the profile) |
| `t_fillets::` | 3887.0G | 3101.0G (−20%) |
| `t_blend_replay::` | 188.50G | 188.50G |

Case 1's op-only cost drops from about 1052G to about 306G, now about 64x the pin.

**Why case 1 does not reach 1.5x the pin.** About half of what is left is the blend net's certificate (`blend/net.rs` `certify`), run on 16,862 spans. The pin samples its fit (scx's `How::Sampled`). scx certifies each span with interval Taylor series, and the certified bound is far looser than the true error:

| Depth | Sampled error | Certified bound |
|---|---|---|
| 4 | about 1e-11 | 1e12 or infinite |
| 6 | about 1e-14 | about 0.7 |
| 8 | about 1e-14 | about 3e-6 (passes the 5e-6 tolerance) |

So the net goes about 4 levels deeper (256x more spans) than its true error needs. The final net has about 10k spans over a spine of length 3.3. Tightening the bound would make the certified net coarser. That changes the output surface, so it is a design question for the certificate, not this row. It is left open here. The remaining cost is spread out: tracer march, the conversions left in `to_nurbs`, and the mass check. Case 2 (66x) has no single hotspot: pcurve gap 37%, tracer march 31%, net 11%.
## SD1b as built (12-02)

SD1b makes the blend net's certified bound follow the true error, as ruled 12-02: the net may change if it stays certified and is at least as correct. No tolerance is raised.

**Cause.** The certificate's interval series run through `deboor::point` on the support's NURBS. That support is rational, and the case 1 support lies about 19 units from the origin. Over a range, the quotient `x / w` encloses each coordinate with roughly the weight's width times the coordinate's size. So about the world origin, a far-away piece was enclosed many times wider than its own variation, and each series order compounded the excess.

**Fix** (`blend/net/deboor.rs`). The de Boor triangle now runs about `c`, the f64 point of the piece at `home`. It forms `w (P - c)` in the ring and adds `c` back after the quotient. Every step stays in the interval ring, so the enclosure is still sound. Nothing else changes.

**Bound on case 1** (one span, same h):

| h | Before | After | Sampled error |
|---|---|---|---|
| 1.2e-2 | 2e13 | 5.0 | about 1e-11 |
| 3e-3 | 0.7 | 2.7e-6 | about 1e-14 |

`certify` runs on 4,017 spans, down from 16,862.

**Op-only cost** (`instructions:u`, one pinned core, case run minus the empty-filter run, no mass checks; base is main at 50534a9b3; pin figures from the 12-02 pin survey):

| Case | main | SD1b | x pin, main to SD1b |
|---|---|---|---|
| every-block-cylinder-crease-top-edge-after-arc-round-r1#3 | 286.48G | 138.70G (−52%) | 60x to 29x |
| cov-fillet-exact-cone-cylinder-sharing-a-ball-r1 | 231.47G | same | 42x |
| 1207-fillet-bar-top-edge-after-boss-arc-round-r0-5 | 51.00G | 32.36G (−37%) | 15.1x to 9.6x |
| cov-fillet-exact-oblique-plane-cone-rim-r1-5 | 68.25G | same | 19x |
| `t_fillets::` (no mass) | 1832.5G | 1642.1G (−10.4%) | |

On the full runs, with mass checks: case 1 goes from 373.8G to 628.5G, 1207 bar from 64.59G to 37.77G, and `t_fillets::` from 3099.2G to 3295.7G. Cone-ball, the oblique cone rim and `t_blend_replay::` do not change. Case 1's full run grows because the mass check integrates the coarser net with longer series (see Open). On case 1, the profile share of the net's `Ser::mul` falls from 28% to 4%.

**Changed difftest rows.** Verdict counts are identical. None of the changed rows has a closed-form truth case (truth is "-"), so each is judged by its volume against the pin:

- 1207 boss arc #3 and 1207 r0-5: the net has fewer spans (work 96221 to 70231, and 45402 to 31128). Volume is identical. Equal.
- 3779 chamfer/fillet-all-spline-spans and 4332: small work changes. Volume is identical. Equal.
- every-fillet-after-fillet-r3: still unsupported, as before. Only the t range in the message changed. Equal.
- Case 1: the work is 208258 to 454871. The volume is 13992.239484 before and 13992.239067 after; the pin gives 13992.239485. The geometry moves by at most 1.7e-6 in the rail end parameters, inside tolerance, and the certificate holds. Volume moves because scx-mass now fails with StepControl on face 9 (the blend face) when holding 1e-9, in both Carried and Noise modes. The harness then falls back to the 1e-3 net enclosure. Held at 1e-8 the face integrates with error estimates of 2.3e-9 and 1.3e-8. Equal in geometry, worse in the reported volume, because of the mass engine.

**Open.** scx-mass cannot hold 1e-9 on the coarser blend face of case 1. That is a mass-engine robustness issue, not the certificate; it wants its own row. `xtask lint` already fails on main at `scx-fates` tests/roles.rs:257. It is reported here, not fixed.

**Checks.** fmt; clippy -D warnings on scx-surface and scx-difftest (all targets); nextest on scx-surface (698 pass); difftest `t_fillets::` and `t_blend_replay::` pass.

## PF29 as built (12-02)

Builder PF29, branch `pf29` (on main 7e8bae15). Scope: pin #23522 and #23561, which store the screw sweep's surface kind in the record, so a thread's or coil's wall is saved with its exact definition and not as a bare net.

**Record.** `SurfaceKind::Sweep` (7, "sweep") in `scx-record`, module `sweep.rs`, with typed tags `GeneratorTag` (line, conic, nurbs) and `MotionTag` (screw). The record holds the definition only: two reversal flags, the generator and its range, then the screw's origin, unit axis, pitch, optional radial law (unit direction, angles, offsets) and stations. Nothing derived is stored. The net, its bound and the screw's gap are built again on read through `Screw::stationed`, `Sweep::from_generator` and `Procedural::new`, each with its own checks, so a record cannot disagree with its definition. The pin stores half angles, the map and the bound as well, because it keeps the net as the face's geometry and the definition as a label checked by sampling; here the definition is the surface. A path sweep stays `NoRecord`, as in the pin.

**Canonical reads.** The axis and law direction are kept to the bit (`UnitVec3::checked`, unit within `AXIS_TOLERANCE`); one the reader would have to normalize is `NonCanonical`. A reversed sweep's net is the net reversed, which can differ in the last bit from the reversed definition's own net, so the writer stores the first of none, `u`, `v`, both that takes the face back to the surface its definition builds, and the reader applies them; a record stating a later choice when an earlier one also works is `NonCanonical`. So `encode(decode(x)) == x`.

**Version.** `FORMAT_VERSION` is 2 (01 §7.4: a new record kind is a new version). Versions 1 and 2 share the layout; 2 only adds the tag, so a version 1 body or history loads as before. The history record (`SCXH`) shares the number.

**New API.** `scx-surface`: `Sweep::from_generator`, `Sweep::generator`, `Screw::stationed`, `RadialLaw::along`. `scx-num`: `UnitVec3::checked`. `scx-cadir` needs no change: it already writes a sweep face as its net with the bound.

**Tests.** `scx-record/tests/sweep.rs` (7): line, circle and NURBS generators under plain, left-handed, law and tilted off-origin screws round-trip to the bit in binary and text; the record holds the definition, not the net; reversed in `u` and `v` and moved by rotation, scale and mirror round-trip to the bit; the read surface is the closed-form screw within its bound; bad stations are refused with the constructor's cause; a non-unit axis is not canonical; version 1 records (every testkit body, binary and text) load to the same body. `scx-make/tests/screw.rs`: square threads (pieces, joined, tilted with a law) read back to the bit with their walls still screw sweeps, and the read body holds Pappus' volume. `scx-fates`: a version 1 history loads as the same history.

**Costs** (instructions:u, core 7, scx-record test binaries, two runs each; 7e8bae15 → pf29).

| binary | before | after | change |
|---|---|---|---|
| roundtrip | 4,616,431,463 | 4,618,308,065 | +0.04% |
| geometry | 68,879,278,698 | 68,898,363,534 | +0.03% |
| body | 5,307,395,046 | 5,306,967,009 | −0.01% |
| blend | 46,989,748,917 | 46,989,701,621 | 0.00% |

Run-to-run spread is about ±0.1%, so the paths that hold no sweep cost the same: the new arm is one more match case. A sweep face had no record before (`NoRecord`), so it has no baseline; writing one rebuilds its net once per reversal tried (one to four), and reading one builds the net once and checks each earlier reversal choice. The new `sweep` test binary is 16.40G in all.

**Not built.** Path sweeps (as in the pin). The pin's `agrees` sampling check is not needed: the read face is built from the definition.
## PF31 as built (12-02)

Builder PF31, branch `pf31`. Two pin fixes in surface–surface intersection: #23277 (two touching holes in a hollowed cone top) and #23439 (a steep or apex coaxial cone pair).

**#23277: ported.** On main, scx sent a cone against a cone or cylinder with parallel axes to the general intersector: Miller–Goldman answers `General` when the axes are parallel. For the pin's case 19685 (the hollow cone's inner wall, half-angle atan 0.0025, against a hole of r 0.05 grazing it at the rim), the general path then returned no branch and no touch. That is empty, where the truth is a touch at the rim. `scx_ssi::analytic::quadric::parallel_walls` ports the pin's `parallel_walls_in_contact` as a closed form, tried in `pair` right after `parallel`.

How it decides:
- Across the shared heights, the overlap `min(r1+r2-d, d-|r1-r2|)` is concave and piecewise linear. Its maximum is at an end or at one of three breakpoints.
- If the larger end overlap is within the tolerance and no breakpoint inside the heights is greater, the walls touch only at the ends' touch points (`section::circles` per end). Two distinct end touches give the tangent generator between them. One gives a touch point. None gives empty.
- Anything else answers `General`, as in the pin: overlap past the tolerance, a negative radius, shared heights no longer than the tolerance, a cut not tangent, or an axis tilt past the tolerance.

The slack for the end circles is `(tol + tilt) · max sec`. Two cylinders stay with `parallel`. No Sampled code, no Owed, no tolerance raised. scx-boolean is untouched.

**#23439: scx already right.** Coaxial cones are solved in closed form (`coaxial`). The steep 89.99° cone against a coaxial cylinder far from the origin gives the exact circle. Two cones meeting on a circle 5e-13 across give a tangent touch at the apex. The pin's fix fell back to the general path for these; here the closed form answers them, so only tests were added.

**Truth tests.**
- `scx-ssi/tests/quadrics.rs`:
  - `a_hole_grazing_a_hollow_cones_inner_wall_at_its_rim_touches_there`, from case 19685. It expects one tangent point at the closed-form rim touch, on both walls, in both senses and both orders. Moved 2e-5 one way (a crossing past the tolerance) it answers `General`; moved 1e-3 the other way it answers empty.
  - `parallel_walls_touching_at_both_ends_touch_along_the_generator`. It expects one tangent line along the generator.
- `scx-ssi/tests/coaxial.rs`:
  - `a_steep_cone_and_a_coaxial_cylinder_far_out_meet_on_the_exact_circle`. The circle is checked at its closed-form height and radius.
  - `two_cones_meeting_on_a_circle_far_below_the_tolerance_touch_at_the_apex`.

**Ledger.** There is a new row, `parallel_walls_in_contact`, marked ported (JUDGED, PI4).

**Cost.** `instructions:u`, test profile, one pinned core, `RAYON_NUM_THREADS=1`, base `839cdf401` vs branch, existing tests only: scx-ssi lib 362,284,848,466 to 362,283,361,468 (-0.000%); quadrics 71,673,008,899 to 71,673,010,265 (+0.000%); coaxial 144,651,418,355 to 144,651,417,148 (-0.000%); difftest t_ssi + t_ssi_coaxial 152,849,353,706 to 152,849,348,861 (-0.000%); booleans corpus 9,815,165,685,752 to 9,815,166,912,501 (+0.00001%), wedge case 1,850,966 to 1,850,266. The two new quadric tests take about 0.5M instructions together (ten pairs each and their checks). The closed form is a few comparisons and two circle cuts, where the pin falls back to marching when the walls cross.

**Checks.** fmt; clippy `-p scx-ssi --all-targets -D warnings`; nextest scx-ssi (169 passed); difftest `t_ssi`, `t_ssi_coaxial`, `t_booleans` (3 passed); xtask lint.

**Open.**
1. At tol 1e-7 the 19685 pair crosses in a lens 1.56e-7 deep. The closed form answers `General` there, as in the pin, and the general intersector returns empty for it. That is a general-path miss, left for the general intersector's owner.
2. The 19685 bodies use the pin's tagged booleans and shells, so they are not in scx's difftest pin cases.

## PF28 as built (12-02)

Builder PF28, branch `pf28` (on main ef113899a). Scope: the pin's #23617 (pin d0ca331962), "loft guide rails via 3D sketch curves": a loft held to guide rails where a section need not lie in a plane. Kernel part only (`sweep/loft_rails.rs`, the space parts of solidcore-ops `sweep/railed.rs`).

**Built** (`scx-make/src/loft/space.rs`, `scx_make::loft::{CurveSection, loft_rails_space}`):
- `CurveSection { curve, plane: Option<(Point3, UnitVec3)> }`, the pin's `SpaceRailSection`. `loft_rails_space(sections, rails, fit, tolerance, doc, budget, stop) -> Made<RailSheet>`.
- The plain loft: the sections made compatible (refined for three or more rails, as `loft_rails`), skinned open at their chord lengths, degree `min(3, n - 1)`. A section's normal is its plane's, or for a section in space the plain loft's direction of travel there (`middle`, shared with `loft_rails`); each is flipped to agree with the one before (the pin's rule).
- Anchors: a planar section is met where the rail crosses its plane (the rail loft's crossing), its point the certified nearest point of the curve within the resolution. A section in space is met at the rail's point nearest the curve, the pin's `anchor_rail_to_curves`: 64 section chords, the rail's knot spans (16 pieces each past degree 1), box filter padded by the tolerance, the longest chord and the span's sag; seed by the nearest points of two segments (the ops crate's `segment_segment_closest`); 48 golden-section steps on the certified distance to the curve (`Curve::invert_within`), one end reused per step; the span's ends and the seed tried too. Reach is the larger of the resolution and the loft's tolerance (the pin's). With any section in space, a rail's parameters must run strictly one way.
- From there the rail loft's own path: `Railed` (now also built from `Parts` by `Railed::of`, with `closed` false giving the wire parameter by interpolation, not `around`), stations, maps (one or two rails) or warp (three or more), MK10's certificate loop, and the sheet tail shared with `sweep_two_rails` (`two_rails::sheet`).
- Typed refusals added: `LoftRefusal::{SectionClosed, SectionsTogether, RailTurnsBack}`; `LoftDefect::Inversion(CurveError)` for an inversion that fails other than by budget or stop. Existing: `TooFewSections`, `Rails`, `NotFinite`, `OffSection`, `RailsMeet`.

**Tests** (`scx-make/tests/loft_rails_space.rs`):
- `a_bow_along_a_straight_rail_sweeps_the_translational_sheet`: a cubic bow along a line rail, Scale and Stretch, is the translational sheet `bow(u) + (0, 20 v, 0)` to 1e-9.
- `a_bow_doubled_between_line_rails_is_the_ruled_sheet_that_scales_it`: two line rails spreading the bow to twice its size; the sheet is `(1 + v) bow(u) + (0, 20 v, 0)` to 1e-9.
- `a_quarter_circle_rail_stays_on_the_sheet_at_its_exact_points`: a rational quadratic quarter circle rail; its exact points lie on the sheet within the tolerance, the edge rows are the sections, certified.
- `pin_space_sheet_follows_one_two_and_three_rails` (parity with the pin's application test of #23617): space sections with one, two and three polyline rails and spline rails through the same points, certified at 1e-3, every rail point within 0.05 of the sheet; and the mixed planar (xz) and space case.
- `a_rail_off_a_section_turning_back_or_a_closed_section_is_refused`: OffSection, RailTurnsBack, SectionClosed, SectionsTogether.

**Differences from the pin.** One open curve per section (a caller joins pieces first), so the result is the sheet (the pin's `cap` off); closed sections in space (tubes), capped solids through them and `arc_nurbs` are not ported. Section parameters are the chord lengths of the plain loft, not the mean distance between curve starts. The nearest point on a section is the certified inversion, not the pin's sampled search. No Sampled basis: the certificate is MK10's, nothing Owed.

**Cost** (`instructions:u`, one pinned core, release test binaries, main ef113899a vs tip). Existing loft binaries: loft 2,251.77M → 2,251.61M; loft_rails 1,853.67M → 1,853.80M (+0.007%); loft_to_point 3,280.48M → 3,280.56M; loft_hull, loft_bulge_box, loft_facing, loft_flat, loft_ends, loft_walls, sweep_two_rails within ±0.1% (all slightly down or flat); loft_slab_tp 17.59M → 18.35M (+4.4%, repeatable) before the fix below. The slab_tp move was codegen, not work (callgrind): `#[inline] Basis::at` (scx-nurbs) became an out-of-line call returning its basis by copy inside scx-make's own instance of `NurbsSurface<3>::point` (+3.04M `Basis::at`, +0.71M memcpy, −2.04M `values_into`, −0.94M `point`); slab_tp uses only the plain `loft`, which this change does not touch. Fix: `Basis::at` is `#[inline(always)]` (with the clippy expectation and the reason). After it, tip without → with the fix: loft_slab_tp 18.35M → 17.61M (+0.16% on main); loft_rails 1,853.78M → 1,853.78M; loft_spirals 86.89G → 86.92G (main 86.84G, +0.09%; this binary moves about 0.2% run to run); scx-nurbs-surface truth_tp_b3 1.0427M → 1.0410M; difftest t_mass 2,027.00M → 2,027.00M. No refusing case is in these binaries. New: `loft_rails_space` 27.25G for its five tests (debug run about 2 s), mostly the certified inversions of the space anchors and MK10's rounds over 1 to 3 rails. The pin's count was not measured (its test runs in the application crate).

**Checks.** fmt; clippy `-p scx-make --all-targets -D warnings`; nextest `-p scx-make` 487 passed, 8 skipped; `xtask lint` passed (headers: records match the pin); `xtask pin-ledger --check` against the pin d0ca331962 shows no problem on the PF28 rows. No difftest group replays loft rails.

**Ledger.** `88-data/pin_fn_ledger.tsv`: `closest_on_section` → `scx_make::loft::space::nearest`, `anchor_rail_to_curves` → `space::space_hit`, `loft_rails_space` (core and ops) partial → `space::loft_rails_space`, ops `segment_segment_closest` → `space::segment_nearest`, both `arc_nurbs` replaced; `Loft::anchor_rails` notes its space branch.

**Open (sub-rows).**
- PF28b: closed sections in space (tubes) and the capped solid through them (the pin's closed branch with `cap`).

## SD2 as built (12-02)

Branch `sd2` (on main 4b428a14). Scope: interval enclosure of a long NURBS curve was hot. On 4505 (a coil, a polynomial cubic of 426,404 knots) the chart certificate bisects about 70–165 boxes per call, and each box asked `jet_over::<Ivl, 1>` of the pcurve and the off-axis curve. Each run of whole spans then joined every control point and hodograph step in it (`run_hull`), so each box cost O(N) `Ivl` sub/mul/div. The `pieces` span loop and the `spread` continuity scan were also O(N). `scx-curve` `hull::spans` (17167) repeated the same join.

**Built.**
- `scx_nurbs::run_tree`: `RunTree<D>`, a segment tree over blocks of 32 steps, where step `i` is the point `P[i]` and the hodograph step `p (P[i+1] - P[i]) / (U[i+p+1] - U[i+1])`. Nodes are built lazily on first reach. It is cached on the curve as the span tree is (`OnceLock<Arc>`; clones share it; `PartialEq` and `Debug` ignore it). A run reads O(log N) nodes plus two partial blocks. Interval joins keep the first least and the first greatest end, so any grouping gives the same bits. A NaN end, a run under 128 steps, or a rational curve falls back to the step-by-step join, and a small curve never builds the tree.
- `run_hull` reads `Ivl` runs from the tree. `Ranged::from_ivl` (new, default `None`; `Ivl` gives `Some`) says when the ring holds an interval as one value. Other rings are unchanged.
- `pieces` finds the end of a run of whole spans by bisection. This holds because every later span starts inside the domain past the first, so wholeness is monotone in its end knot. `spread` checks multiplicity only at or past the domain ends, since interior knots repeat at most `p` times (`check_continuous` where the curve is built).
- `scx-curve` `hull`: the same bisection, plus the tree for long runs through the new public `NurbsCurve::run_hull_boxes`.
- `scx-nurbs-surface` `Net::transposed`: a row-chunk loop in place of `skip().step_by()`. After the change above, rustc compiled the iterator form worse in `scx-surface` (fillets every-block-cylinder-crease-top-edge-after-arc-round-r1 +6%, with no SD2 code hot in it). The loop is cheaper than either build.

**Tests.** The tree's boxes equal the step-by-step boxes bit for bit (random cubics of 132–1000 points with repeated knots and signed zeros, 400 random runs each, including gap runs). A clone shares the tree, and a rational curve reads none. Every scx-nurbs, scx-nurbs-surface, scx-curve and scx-num test passes, and so do the wasm32-wasip1 tests of scx-num, scx-algo and scx-nurbs. No test was removed. No tolerance was changed.

**Cost** (`perf stat -e instructions:u`, one pinned core; the difftest case with mass properties off, against main's build; the scx op is the survey's op less the drop):

| case | before | after | scx op / pin op |
|---|---|---|---|
| booleans 4505-join-coil-through-cylinder-wall#6 | 85.50 G | 10.83 G | 3.6x → 0.50x (op ≈ 12.1 G, pin 24.04 G) |
| booleans 17167-cylinder-touching-a-torus-seam-r2-5#8 | 2.331 G | 1.007 G | 3.1x → 1.17x (op ≈ 0.81 G, pin 0.689 G) |
| booleans ladder 006-external-m10-into-chamfer#6 | 81.10 G | 17.39 G | was 0.71x, now lower |
| no case (harness) | 0.164 G | 0.163 G | |

Every case of every corpus, as its own process with mass properties on (case-cost, one case per pinned core): fillets 4173.3 G → 4063.9 G (0.974), booleans 7340.0 G → 6134.2 G (0.836), blend_replay 191.3 G → 189.8 G (0.993). No case's verdict changed. The worst rise is 1.02x (booleans report-fillet-g2-corner-of-bar-running-into-cylinder-outside 15.97 → 16.29 G and 4879-cut-through-thickened-spline-revolve 41.01 → 41.75 G; neither runs SD2 code hot, so this is codegen). Every scx-nurbs and scx-curve test binary, one thread, without the new tests: 147.224 G → 147.275 G (+0.03%, noise); each small test is within 1%.

Open: 17167's remaining curve work is `hull::piece` blossoms and was not re-profiled. Why `Net::transposed` is called so often in the crease fillet (about 13% of that case) was not looked at.

## PT700c as built (12-02)

Task: the PT700c sub-row, a closed B-spline wall whose seam or rims cross the parameter cut. Pin: PR #19561. Branch `pt700c`.

**A proved period on `NurbsSurface`.** A B-spline surface now carries an opt-in period per axis, `period: [Option<f64>; 2]`. `with_period(axis)` sets one or refuses with the typed `NotClosed { axis }`. `with_periods()` sets each axis that proves closed. The proof is the pin's `is_closed` with no tolerance: the knots are clamped, the knot span b − a is an exact `two_sum`, and the two end rows of the net agree within `1000·EFF_ZERO·(1 + |p|max)`. No tolerance is raised. Evaluation homes a parameter by whole periods: scalar evaluation in the basis lookups, interval evaluation by splitting at the cut (`ParamDomain::wrapped` in scx-num). `param_domain(axis)` reports Periodic or Bounded, and `Surface::domain()` returns it, so every caller that already handles analytic periodic surfaces (enclosure, gap bounds, the fitter, STEP `uv_line`) handles a closed B-spline surface the same way. Surfaces without a proved period behave exactly as before.

**Fitting across the cut.** This ports the pin's `unwrap` in `brute_force` (`topology::edgeuse::p3`), which lifts projected samples onto one copy before the kernel interpolates them. In scx, `fit_pcurve`'s inverse source homes its warm start into the domain and takes the seam-nearest copy (`nearest`) of each foot when the surface has a period. The certified gap bound (`gap/nurbs.rs`) splits a parameter box that crosses the cut into homed parts, each shifted back by its whole-period offset, and does not claim C1 across the cut. The enclosure helpers do the same through one `over_periods` helper, which replaces the old procedural-only `wrap`/`shift`.

**Callers.** `spline_body` wraps each B-spline face surface in `with_periods()`. The PT700 `seam_givens` path, which fitted the seam once and moved the second use by a domain width, is removed: the writer now places both seam uses itself, as on any periodic surface (one implementation per behaviour). The STEP reader gives B-spline surfaces `with_periods()` as well, and `uv_line` takes a period's sides at its base copy's ends.

**Not ported: the pin's loop placement** (`eval::pcurve`, `boundary_of`), which centres a loop wider than the range at its hull midpoint. scx already places later loops nearest the first loop's centre (`placed` / `nearest_first`), and both replay cases match truth without it.

**No Owed tag.** Nothing is sampled: the period is proved exactly and the fit stays certified.

**Tests.**
- `scx-make/tests/spline_body.rs`, `a_closed_spline_wall_with_a_curved_seam_is_its_volume_and_area` (truth): a rational quadratic spline cylinder, r = 5 and h = 4, with a bowed seam (bend 0.02) and the ring started at 0 and at 0.3. Each case is a solid with 3 faces, volume 100π and area 90π.
- `scx-nurbs-surface/tests/closure.rs`:
  - the cylinder takes a period round its axis only;
  - past an end, evaluation is the other copy;
  - an interval enclosure across the cut holds both sides.
- `scx-num` domain: `wrapped` takes a range into the period.

**step_replay (155 lines; the curved-seam case is now two lines, start 0 and start 0.3).** Main: match-truth 68, match-pin 1, unsupported 85, on 154 lines. Branch: match-truth 70, match-pin 1, unsupported 84. Both `a_closed_spline_wall_with_a_curved_seam_keeps_all_faces#start0` and `#start0_3` go from unsupported (`Jumps`) to match-truth (3 faces, 1 shell). No other line moved.

**Costs** (instructions:u, one pinned core, best of 3).
- step_replay: 575.0G to 582.6G at the first hand-back (local, merge base against branch). The added cost is the two curved-seam lines, which main skips by name before any geometry and the branch now builds.
- **The straight seam.** The first hand-back took the PT700 rational spline cylinder from 508M to 783M (+54%). Its seam pcurve lies on the cut, and rounding widened its boxes a few ulps past it, so the gap bound split each box at the cut and lost its C1 claim (1143 to 1899 bound calls). The side is now decided once per pcurve from exact data (`kept_in`, `gap/nurbs.rs`): along a direction the surface repeats in, a NURBS pcurve with positive weights whose control points all lie in the domain stays in it (convex hull). Its boxes are cut back to the domain, so they cover one side and keep the C1 claim. A fitted seam's control points sit on the cut only to rounding (for example -6e-33 at u = 0), and a point past an end by no more than `EDGE_SLACK` of the end (the rounding a net box's edge already reads as on the edge) counts as on it. A box is never used to decide. Local, main c92ecba84 against the branch: the straight-seam truth test is 507.63M to 507.42M, and the curved-seam truth test is 7.80G (7.85G before). The curved seam crosses the cut by about 0.004 in u, so it still splits there, as it must.
- **Surfaces without a period.** The first hand-back homed the parameter inside every basis lookup, which cost patch_tangent +0.78% at a fixed rate per lookup. Now the lookup checks only whether that axis has a period, and the homing runs out of line (`home_by`). Against main c92ecba84 on a P-core: patch_tangent +0.05%, loft_ends +0.08%, patch +0.24%, src_b_truth +0.03%, any_curve +0.05%.
- **Against the pin, op only.** The pin's side is a probe outside the repo, built with the pinned tree as a path dependency. It runs the pin test's own `spline_band_step_with_seam` and `step_import`. Op-only cost on each side is the run without the checks less the run that also skips the op. For the pin, the checks are the test's `measure` and SMLib check; for scx, the replay's findings, counts and volume. The op is the read of the file: `step_import` on the pin, `scx_p21::parse` plus `import` in scx. scx's make and write stand in for the pin test's text and are listed apart. scx's straight seam is a probe line (`spline_band_with_seam(0, 0)`, a straight cubic seam); the pin's file writes it as a LINE. All on one build host and one core; the scx side uses the release difftest.

| Case | Main, op | Pin, op | Branch, op | Branch / pin | Branch make + write | Branch whole line |
|---|---|---|---|---|---|---|
| curved seam, start 0 | skipped by name (no geometry) | 590.1M | 1128.1M | 1.91× | 123.1M | 1.276G |
| curved seam, start 0.3 | skipped by name (no geometry) | 802.4M | 1129.8M | 1.41× | 3842.0M | 4.997G |
| straight seam, start 0 | 1127.3M | 544.9M | 1127.2M | 2.07× | 84.6M (main 83.7M) | 1.2366G (main 1.2357G) |

  - The pin's whole test run, its checks included, is 736.8M, 949.7M and 692.9M.
  - The branch does not move the straight seam's read: 1127.3M to 1127.2M. Its whole line rises 0.08% (make + write +0.95M).
  - The read is 1.4 to 2.1 times the pin's, and it is the same on main for the straight seam. The extra cost is in the reader, not in this row. *Open:* the reader's cost against the pin's `step_import`.
  - *Open:* the start 0.3 make is 3.84G, where the rims cross the cut. The pin test has no counterpart, because its file is written by hand.

## PF32 as built (12-02)

Builder PF32, branch `pf32`. Task: the rim-round cost that PF21 measured for #23496 (e2) grows about n^2.3 over a rim's edges. At 1704 edges, `leave::candidates` was 34% and the general intersector's implicit forms were 21%. The pin's fix for #23496 is a box prune of the pairs it tests; this is the same shape for scx's closed-form runs.

**What was built (scx-blend; one helper in scx-brep).**
- **A face's edges, listed once (`closed::Rims`).** Each closed-form run read its support face's boundary-edge candidates afresh, and so did each of its chords. A rim of n edges rounds every one on the same cap, so that was n lists of n edges, each with an implicit form built per candidate. Now `plan_body` keeps one `Rims` for the body. It lists each face's candidates once (`leave::candidates_of`, lazily, under a `OnceLock` per face) and shares them across all the chains planned on it. Each run passes over its own edge in the shared list. `trace`, `trace_across_seams` and `trace_past` make their own `Rims`, so their signatures are unchanged.
- **A box tree over the surfaces across (`Rim::near`).** On a face of more than `FEW_EDGES` (16) edges, the surfaces across get a `BoxTree<Extent3d>`, each surface boxed over its padded uv box (the same `se` that `crossings` passes to `intersect_curve`). A rail is cut only with the surfaces whose box comes within `FAR_ZONES` (16) zones of the rail's box over its reach. `intersect_curve` returns only hits inside the surface over `se`, so a surface boxed farther away than that has no hit, and dropping it changes nothing. A surface without a box (no uv box, or a box that cannot be enclosed) is always cut. If the rail has no box, or any face across has no box, every edge is cut. Below 16 edges the tree costs more than it saves (the `leave` tests rose 1.5% with it on every face), so a face of few edges cuts every one, unboxed, in face order as before.
- **Implicit forms made where they are read.** `leave::Across::Form(Implicit)` became `Across::Analytic(&Surface)`, and `leave()` builds the forms of the candidates it reads by sign. The closed-form runs never read a form, so the shared list no longer builds n of them per run.
- **Dedupe only where it can repeat.** `candidates_of` looks for an edge already listed only when the face uses that edge twice (two fins on it). That removes the n^2 scan of the list.
- **`Draft::edit_face` trims the shared head and tail.** Before it sorts the old and new fin keys to find the uses removed and added, it drops the run the two lists share at each end. That gives the same removed and added uses in the same order, and an edit of a few uses of a face of many sorts only those few. This was the next n log n to n^2 term in the profile once the candidates were shared (each round's insert edits the cap face).

**No result changed.**
- The scaling series is a regular n-gon prism with its top rim rounded 0.3: n = 200, 400, 852 and 1704. Faces, class (Solid) and volume are bit-identical, main against the branch. At 1704 that is 3410 faces, V = 3.14146426150093379e5, and the closed form 3.14146418018074823e5.
- Fillets difftest: every outcome row is identical to main's, w included. No corpus face has more than 16 edges, so the box tree never prunes there. Before the 16-edge cutoff, w fell in 141 rows and rose in none, with the same outcomes.
- Departures, all on faces of more than 16 edges:
  - fewer budget charges (one per candidate cut);
  - an intersect error on a surface out of reach is no longer reached;
  - a corrupt analytic frame across the face is refused as `Procedural` when `leave()` reads it, not when the list is made.

**Cost (`instructions:u`, one pinned core, `RAYON_NUM_THREADS=1`).**

Scaling series, release, the whole test process including the prism's build, main (old base) against the branch:

| n | main | branch | ratio |
|---|---|---|---|
| 200 | 513,760,649 | 239,701,015 | 0.47 |
| 400 | 1,697,470,760 | 512,646,919 | 0.30 |
| 852 | 7,506,255,172 | 1,281,221,856 | 0.17 |
| 1704 | 34,438,502,590 | 3,260,845,697 | 0.095 |

Growth goes from about n^2.2 to about n^1.3. At 1704 the wall time goes from 1.97 s to 0.20 s. The profile at 1704 is now flat. Its largest terms are face accuracy (4%), the prism's own build, `corner::classify`, the inserts' rails, `vanishes_at` and the draft's fin keys.

The same tree, main `50534a9b3` against the branch tip, test profile:

| what | main | branch | change |
|---|---|---|---|
| fillets difftest (`fillets_corpus_progress`) | 3,424,097,699,093 | 3,424,164,923,045 | +0.002% (noise) |
| scx-blend tests, 62 binaries | 4,479,664,055,610 | 4,477,620,408,610 | −0.046% |
| scx-brep tests, 19 binaries | 25,793,571,407 | 25,781,279,547 | −0.048% |
| `pf21_e2_long_rim` (#23496's 426-gon) | 6,086,767,898 | 4,468,331,779 | −26.6% |

No other test binary moved by more than 0.3%, except three others that fell: `setback` −0.66%, `full_round` −0.39%, and `heal` −0.91% from the draft's trim. The fillets outcome table is byte-identical, w included.

**Checks.**
- fmt;
- clippy `-p scx-blend -p scx-brep --all-targets -D warnings`;
- nextest scx-blend and scx-brep (575 passed, 7 skipped);
- difftest `t_fillets` (rc 0, outcomes as main);
- xtask lint: clean for the branch's files. On main at `50534a9b3` it reports the layers rule for `scx-bench` and `scx-pin-record` depending on `cad-values` (from PM1-7), which this branch does not touch.

No Sampled code, no Owed, no tolerance raised. No pin function was ported, so the ledger is unchanged.

**Open.**
1. The remaining growth of about n^1.3 is outside the leave path: face accuracy, corner classification, the inserts and the draft's fin keys over a cap of n uses.
2. `FEW_EDGES` and `FAR_ZONES` were set from the `leave` tests and the scaling series. The boxes are already over the padded `se`, so the margin is slack: a smaller `FAR_ZONES` would prune a little more, and a larger one only less.
## PF67 as built (12-02)

Builder PF67, branch `pf67` (on main 75977547d). Scope: two pin blend-corner fixes, #24585 (bcec76fed9) and #24283 (8d496a60bb), read at pin 5e7018e9bd (their files are the same as at d0ca331962). Tests and docs only: no kernel code changed.

**#24585: scx already right.** The pin's fix is in SMLib's rail-rail solve (`calc_rail_int_rail_with_solvers`, `second_order_rail_guess`): where a side face kinks shallowly the two rails cross twice, and the midpoint guess found the far crossing. scx has no guessed solve at this corner. Its route is the closed-form turn mitre (`Turn(Mitre)`, row `BL64a`): the two r 3 cylinders' axes meet at (0.3558, 22, 3), so they meet in the planar mitre `x - 0.3558 = z - 3`. The deeper (foot) round runs on and is cut by the arc cylinder (`side_turn`, `FaceEnd::SideCut`, marched and Sampled under the existing `Owed::SideFaceTurn`). There is no second crossing to pick.

Test: `t_blend_replay` case `boolean_regression_tests.rs::fuzz_seed_73_boolean_join_builds#fillet`, the step-6 fillet of `fuzz_seed_73_boolean_join` (the prism of the 45 x 25 rectangle and the arc through (-10, 12.5), 27.5 tall; the arc's back edge and the back face's foot rounded 3). The truth is a closed form per z-slice in circle-segment primitives: the prism less the union of the two rounds' cut-offs. Integrated by Gauss-Legendre in `z = 3 - 3 cos t`, split where the mitre leaves the kink round. 100 and 200 nodes agree to the last digit: 35,972.084978098. scx gives 35,972.084948 (8e-10 relative), judged at 1e-9. Each round alone also agrees: the kink round exactly; the foot round 7.7e-10 off, the same marched cut. The pin's regression test only asserts that the result builds.

An earlier truth that stopped the foot round at the mitre plane gave 35,972.8215. It was wrong: past the kink round's end that leaves a flat mitre face standing, so the foot round must run on to the arc, as scx builds.

**#24283: not ported; cases in, refused as on main.** The pin's `TightCorner` bridges a round of radius `R` across a tighter same-convexity corner cylinder `r < R` between two plane walls square to the base: an exact degree-(2, 2) rational patch, ellipse seams to the flanking rounds, a pole at `P` on the base, and the arc at height `R` on `Cr`. In scx the bridge link's march refuses first (`TraceError::TooTight`, the ball does not fit in `Cr`), and `plan_body` turns that into a plan refusal. Building it needs a corner spread over one edge and its two vertices, which is a plan-level change, not a `corner.rs` change:
1. In `plan_body`, on `TooTight` for a link whose edge passes the pin's certified checks (`detect_bridge_for_solver`, `classify_tight_corners`), drop the link from the chain and record a bridge corner at its two vertices. This is a new `CornerKind` or route.
2. Each flank ends on the plane cut through `V_i` and `P`: `plane_cut` plus `trim_rail_at`, as the turn mitre's shallower round does (`FaceEnd::Rounded`). The wall rail ends at `U_i`, the base rail at `P`.
3. The patch is a `CornerFace`: ribs are the two seams; one `Contact` on `Cr` (the arc at `R`); `pole` at `P`, where the two base rails meet.
4. The pin's closed-form volume (`corner_volume_delta`) is the truth.

`plan.rs` is PF65's at the moment, so this is left for a sub-row (PF67b), with the three cases waiting to flip.

Cases: `t_blend_replay` `fillets/17346-pocket-floor-round-r4-over-r2-corners`, `-r5-`, and `fillets/17346-convex-box-top-round-r5-over-r2-corners`. They are built from scx's own block and boolean, because the pin records the blends' operands as built steps that `t_fillets` cannot replay. Each has the pin's closed-form volume at 1e-9 (14,139.952832593157, 14,204.941040741447, 15,341.179788058147). All three are refused `trace_too_tight` today, and the count file records that. `17346-drafted-wall-near-miss-r5-over-r2-refused` is not added: scx does not draft an extrude.

**Ledger.** `calc_rail_int_rail_with_solvers` stays `replaced`, with a note on #24585. `tight_corner.rs` has no rows in `pin_fn_ledger.tsv`. They are left for PF67b to add as it ports them.

**Cost.** No kernel code changed, so the existing cases are unchanged. The four new cases add their own run to `t_blend_replay`: the 17346 refusals stop at the bridge's first march station, and seed 73 builds as on main.
## PF98 as built (12-02)

**The failure.** `scx-ssi` `march::every_branch_is_on_the_truth_and_covers_it` failed on `cylinders_perpendicular` (Steinmetz pair `cylinders(1.5, 1.5, 0.0)`) with a claim of 1.18e-6 on a branch ending at a crossing node (bound 1e-6). It is not a debug/release drift: the debug run takes a shorter case list (`cfg!(debug_assertions)`) that leaves this case out, and the march's answer has the same bits under both profiles. No FMA contraction or reassociation is involved.

**The cause.** In `certify.rs` `span`, a span split six times keeps the bound by the nearest node once it is "stuck" (no nearer the node than its length, so no split halves that bound). On one of the four symmetric branches a span 5.9e-7 long beside the node at (0, 1.5, 0), with neither end at the node, failed the Krawczyk test at depth 16 and was stuck, so it kept the node's bound plus its reach, 1.18e-6. On the other three branches the matching span was not stuck by a hair, split once more, and the test closed on both halves (1.0e-7 to 1.5e-7).

**The fix.** A stuck span the test ran on (neither end a node, Krawczyk did not close) is split once more before it keeps the node's bound; its halves then keep it at once if stuck again (`Span::stuck`, `Verdict::Split::stuck`). A span ending at a node, where the test cannot run, is unchanged. No tolerance or bound moved; the truth is unchanged (the release answer was the looser claim, not the more correct one). Splitting stuck spans with no limit also passes but costs 2.4x on `crossing_branches_meet_at_their_nodes` and +65% on the truth test (the halves split down to the resolution where the test never closes), so the retry is one level.

**Not done.** The Steinmetz case stays out of the debug list: it takes the debug truth test from 7.6 s to 31 s.

**Cost.** `instructions:u`, release march test binary, one pinned core, per test, main `4da909b0` vs branch: crossing_branches_meet_at_their_nodes 1,367,755,432 to 1,382,094,805 (+1.0%); every_branch_is_on_the_truth_and_covers_it 379,292,189,107 (stops at the failing case) to 381,005,233,164 (+0.5%, now runs to the end); the other four tests +0.000%.

## PF65 as built (12-02)

Builder PF65, branch `pf65` (on main 75977547d, pin 5e7018e9bd). Scope: the pin's #24528, a slot chamfer whose edge runs on smoothly into a round past its end. The pin refuses it with the largest size that fits. Cases `21936` (×2) and `21937`, already in the fillets group.

**Built** (`scx-blend` `plan.rs`, `runout.rs`, `error.rs`):
- `PlanError::IntoThePart { edge, vertex, fits }`, kind Refused, name `plan_into_the_part`. The fit is a value in the refusal. It is not a side channel, and no trial build finds it.
- `plan::into_the_part`, called at the top of `end_at` (every End but `Vanishes`). It applies to a convex asked edge `e` that is a line between two planes. It looks for a face `F` of `e` whose side runs on from `e` at `v` and whose corner `P` meets these conditions:
  - `P` is not on `e`'s other face `G`;
  - `F`'s next edge at `P` is concave and leaves `P` deeper into `F`.
- `runout::side_chain` walks `F`'s side across smooth vertices (the chain joint test, `runs_on`) to `P`. It is the pin's `side_edges_end_into_the_part`.
- The blend's contact line on `F` is `e`'s line moved the ask's setback `s` into `F` (`Size::at_wedge` at the planes' wedge). Let `h` be `P`'s depth from `e`'s line. Where `s` reaches `h`, the line misses the side and runs past `P` into the part behind the concave edge.
- Certified, where the pin is not: `runout::no_deeper` proves that the whole side lies no deeper than `h` plus the edge tolerance. It uses branch and bound on `Curve::enclose_over`, at most 4096 pieces per edge. If that is not proved, the hook does not refuse.
- `fits = scale · h / s`. A setback short of `h` by less than the fit margin is the open bound's, as the pin's `refuse_run_on_into_the_part`. The margin is 1000 edge tolerances on the ball (`FIT_MARGIN`, as `wedge.rs`'s `FOLD_MARGIN`), turned into setback by offset over setback. Such a setback names `h` less the margin. No Sampled code, no Owed tag, no tolerance raised.

**Moved** (fillets corpus, both match the truth's closed form):
- `21936-chamfer-slot-edge-runs-on-into-slot-end-wall-0-4#2`: unsupported (BL16 `blend_unrolled` Rollover) to refused `plan_into_the_part`, fits 0.2076210 (truth 0.2076210, pin 0.20762098).
- `21936-chamfer-slot-edge-just-short-of-slot-corner-0-2076#2`: unsupported (BL10 `End(RunsOut)`) to refused, fits 0.1940107 (truth 0.1940107, pin 0.19401066).
- The fits are printed in the count file's detail (`t_fillets::landed`), so a bless records them.

**Open.**
1. `21937` (tangent chain, 1.2) stays unsupported (BL16 `NotLine`). The pin refuses it from its band-cut check (`band_kept_beyond`, `runs_on_smoothly`, `band_cut_of`), and its fit 0.95978 comes from a sampled bisection. scx has no band-cut check. The ledger marks these not-ported. The truth is only "too large", and a certified bound needs the band-cut port first.
2. The hook covers only line-between-planes edges, and only convex ones. A curved `e`, a curved `F` or `G`, and a concave (fill) edge fall through to the existing paths. The pin uses `ball_touching_at` for those.
3. The hook does not check where the contact line crosses `F`'s next edge for sizes far past `h`, only that the edge leaves `P` deeper into `F`. This matches the pin.

**Costs** (`perf stat -e instructions:u`, one pinned core, main 75977547d vs the PF65 commit):
- `fillets_corpus_progress`: 3425.948e9 to 3425.839e9 (−0.003%). `blend_replay_progress`: 216.467e9 to 216.471e9 (+0.002%).
- `scx-blend` test binaries are within ±0.24% each (largest: `end` +0.24%, `full_round` +0.12%). The hook's added work before any refusal is a shape match (line between two planes) and the side-chain walk, and it stops at the first failed condition.
- The two refusing 21936 cases now stop in planning, before any trace; per-case counts were not taken, but the group total did not rise.

**Checks**: fmt; `clippy -p scx-blend -p scx-difftest --all-targets -D warnings`; nextest `scx-blend` (381 passed); `t_fillets` (blessed; only the two 21936 lines moved) and `t_blend_replay` pass. `xtask lint` passes all but `layers`. That check fails on main too: `scx-pin-record` and `scx-bench` depend on `cad-values`, which is missing from `layers.txt`.
## BB2 as built (12-02)

Builder BB2, branch `bb2` (on main c92ecba84). Scope: the nine brep-bench `sweep_solid` turn cases refused with "Turn, a face neither parallel nor normal to the axis".

**The pin has no route.** solidcore has no sweep of a solid: its bench cases record no op to port. This is new scx design: no pin function was ported, no Sampled code and no Owed. The ledger is unchanged.

**The meeting route** (`sweep_revolved::meeting`). A body `T` of revolution about an axis `B` that meets the turn axis `A` at a point `O` at a slant. Every circle about `A` lies on a sphere about `O`, and so does every circle about `B`. On each sphere, a circle about `A` meets `T` in arcs, and the swept body is what those arcs carry through the turn angle `Θ`. Fill `T` to the pole of `B` on each sphere (`T'+` on the `+b` side toward the `+b` pole, `T'-` toward the `-b` pole). Each cap then meets a circle about `A` in one arc, about `φ = 0` for `T'+` and `φ = π` for `T'-`. The cap swept is three sheets stitched: the back half (revolved about `B` over `[-π, 0]`), the band (the cap's section in the axis plane, clipped to `x_a ≥ 0`, revolved about `A` over `[0, Θ]`), and the front half (the back half's mirror rotated by `Θ`). When both signs are present, the two solids are united by `boolean_all`. Every face is analytic: planes, spheres, cones, cylinders and tori about `A` or `B`.

The section is `T`'s section in the axis plane, clipped to the quarter, turned by `π/2` (`sweep_turn::turned`, now `pub(crate)`) and clipped again. Filling to the pole adds only volume the sweep covers, provided:
- **Gap.** The fill `F = Q - part` lies within `δ` of the pole, `δ < acos|k·b|`, and `2 asin(sin δ / sin γ) ≤ Θ`. Otherwise the route refuses with `Gap`.
- **Wrap.** If a cap reaches past `acos|k·b|`, or `Θ + 2 asin(sin cap / sin γ)` reaches `2π`, the circles close into whole circles. That needs a Boolean, and the route refuses with `Wrap`.
- **Pre-check.** At a slant, a body with vertices on both sides of `O` along `B` refuses with `Wrap` before the section is taken.

A body whose axis does not meet `A` returns `None`, and `turn` keeps its `Turned` refusal.

**Cases.**

| Case | Main | Branch |
|---|---|---|
| rod-spun-about-a-line-through-it | Turned | builds, 6 pieces |
| pin-swung-through-ring-sector | Turned | the swept pin builds; the bench then cuts the ring sector with it |
| cone-spun-about-a-line-through-it, and its x10 | Turned | Wrap |
| coin-turned-about-a-line-through-its-rim | Turned | Turned (the axes do not meet) |
| bar-end-turned-into-a-floor, bar-turned-facing-the-axis, creased-bar-turned-through-ring-sector, cube-spun-on-its-diagonal-inside-a-block | Turned | Turned (not bodies of revolution) |

**Tests** (`crates/scx-make/tests/sweep_meeting.rs`, new):
- `a_rod_turned_about_a_line_through_it_fills_what_its_circles_carry`: an independent integration of the arcs each circle carries (Gauss-Legendre, split at the kinks), to 1e-7. It also checks the corpus value 41.68570617465; scx gives 41.6857062926.
- `a_pin_swung_about_a_line_through_its_axis_fills_its_capped_body_and_a_band`: the closed form `π·0.25·5 + cap + Θ·(42.5 + (2/3)·0.25^1.5)` (Pappus for the band), at ±280°, to 1e-9.
- `a_ring_turned_about_a_line_through_its_axis_fills_its_capped_body_and_a_band`: a torus about `x` at `x = 8`, turned about `z`. The truth integrates the capped body (`2π ∫ ρ² (1 - cos β_max)`) and Pappus's band (`Θ · 2 ∫ ρ² sin β_max`), to 1e-7.
- `what_the_meeting_route_does_not_build_is_refused_by_name`: cone → Wrap, coin → Turned, pin at 359° → Wrap.

**Changed test.** `tests/sweep_revolved.rs` `what_the_revolved_route_does_not_build_is_refused_by_name` listed `ring_at(8.0, Vec3::X)` as refused `Turned`. That ring's axis meets `z` at the origin, so the meeting route now builds it. It was removed from the refusal list on purpose, and the ring test above covers it as built. The tilted block stays refused.

**Cost.** `instructions:u`, op only, one pinned core, main c92ecba84 vs branch. The pin has no op.

| Case | Main | Branch |
|---|---|---|
| rod | 1,028 (refused) | 501,463,909 (built) |
| pin | 1,013 (refused) | 130,197,087 (built) |
| cone | 926 | 1,141 (Wrap) |
| cone x10 | 926 | 1,158 (Wrap) |
| coin | 1,003 | 1,104 |

The refusals rise by 100 to 215 instructions: the closest point between the axes and one pass over the vertices. That is more than 0.5% of the op alone, but it is negligible against the whole case. Most of a build's cost is `scx_surface` gap and interval certification inside revolve and stitch.

**Open** (follow-up row BB2b):
1. Cone: its circles wrap into whole circles, and its band's cone has its apex on `A`. The union fails on an unresolved Cone/Cone SSI at the apex.
2. Coin: the axes are skew. The swept rim is a hyperboloid.
3. Bar-end, bar facing, creased bar and cube: plane faces with edges skew to `A` sweep hyperboloids. Neither Procedural surfaces nor the Boolean take these yet.

## PF104 as built (12-03)

**Failure.** Since PF19-a4 (exact helices where thread flanks meet a coaxial cylinder), the brep-bench case `parts/knurled-cap-threaded-inside` refused in its final n-ary union: "union: operand 1: f228: a new loop needs a fitted pcurve". Truth: volume 2043.0775142907725, area 4019.1804970049643.

**Cause.** `f228` is a screw flank (a procedural surface), not the cylinder. The cylinder faces already lift the helix within tolerance. The new edge is an exact helix, which is a row of the flank's net (`Screw::path` at the row's parameter). `pcurve_of` takes it to `procedural_iso` and then `nurbs_iso`. That function finds the iso parameter by inverting the curve's start point. It inverted on the definition (`Surface::invert` on the whole surface), which stands off the net row by up to the net's bound (4.77e-6 here). So `f` came out 0.8749983 instead of 0.875. The lift check through the definition then missed by 5.4e-6, above `res.approx()` (5e-6). With the exact `f` the miss is 4.75e-6, the net's bound alone. The refusal went from `NoClosedForm` to `NeedsFit`, and the fitter refuses procedural faces (`Fit{ProceduralFace}`).

**Fix.** `nurbs_iso` inverts on the NURBS surface it is given. For a procedural face, that is the net whose row the curve is, so the pcurve is the exact iso line, not a fit. For a NURBS face nothing changes: `Surface::invert` dispatches to the same `nurbs_invert::invert`. PF19-a4's exact helices are kept. The coordinator's suggested pcurve on the cylinder was not needed. No Sampled code, no Owed tag, no tolerance raised.

**Test.** `scx-make/tests/screw_boolean.rs::a_knurled_cap_unites_with_its_inner_thread` rebuilds the case and checks volume and area against the closed form, each within `1e-6 · want` (the file's `assert_cut` tolerance). Volume is off by 5e-12, area by 1.0e-4.

**Costs** (`perf stat -e instructions:u`, one pinned core, best of 3, main 2d4594ad2 vs the PF104 commit):
- The case's op (thread intersect + union, full run minus prep run) went from 17.480e9 refused to 18.472e9 built (+5.7%, now building). The pin has no recorder case for it: it is a brep-bench part, not in the pin's suites.
- `case-cost.sh` (fillets, booleans, blend_replay, every case on both sides): net 9685.7 Ginstr on both sides, ratio 1.000. No case is over the threshold, and no refused case costs more.

**Checks**: fmt; `clippy -p scx-surface -p scx-make --all-targets -D warnings`; nextest `scx-surface` and `scx-make` (1197 passed); `xtask lint` passes.
## PF35 as built (12-02)

Builder PF35, branch `pf35` (on main 75977547d, pin 5e7018e9bd). Scope: the two blends research 80 ("PF21 as built", Open) lists as built by the pin and refused by scx: (a) a rim round on a half torus's flat face, refused `Finish(Structure(SidesDisagree))`; (b) the whole concave loop under an overhang, refused `ViaSetback { Turn(Mitre), Crowded }`, where the pin mitres it.

**Built.**
- (a) `scx-blend/src/trace.rs` `placeholder`: a seed blend's rail before it is traced is now the seed at every spine parameter (`closed::constant2`, a degree-1 curve with both control points at the seed), not a line through the seed with direction (1, 0). `Blend::exact` reads the rails at the spine's middle parameter (pi on a full circle), so the line gave a point pi off the seed. The seed's class then took the round centred at the wrong meet: on the ring (5, 1) with r 0.1, the outer rim got the inner rim's torus (major 4.106, not 5.894), and its sides disagreed. The inner rim had only worked by chance. The fix is closed form: nothing sampled and no Owed.
- (b) `turn::crossed`: two rounds with no shared support, at a vertex with two other edges, each between one support of either round. This is the pin's regular 4x2 bevel (`make_nx2_corner_topology`). `corner::classify` now builds it as `Turn(Mitre)` instead of `ViaSetback(Crowded)`. `corner::mitre`, finding no shared support, pairs the four rail points by the smaller summed gap, needs each pair within reach (else `Apart`), and ends both rounds on the short arc of the mitre plane's ellipse between the pairs (`FaceEnd::Rounded`, a new helper `ends_rounded` shared with the shared-support case). Insert topology is unchanged. Results: four cylinders, each mitred by the vertical plane through the box's upright corner edge and the block's tapered corner edge, with a crease between them; [V, E, F] [16, 28, 14], as the pin.

**Tests** (`scx-blend/tests/pf35_rim_and_loop.rs`):
- `both_rims_of_a_half_torus_round_to_their_closed_form`: the pin's three rings (#18270, #19190), r 0.1 b. A valid solid of the Pappus closed form's volume to 1e-9.
- `each_rim_of_a_half_torus_rounds_alone`: each rim alone, to 1e-9.
- `the_whole_loop_under_an_overhang_mitres_at_its_corners`: r 2 and r 1, counts [16, 28, 14], volume to 1e-10 against input + 300 A + 8 M (the section's area and moment).

**Cost** (`instructions:u`, one pinned core, release test binaries, main 75977547d vs tip). All 64 existing scx-blend test binaries total −0.015%. Difftest `t_fillets::fillets_corpus_progress` 3,103.12G → 3,101.90G (−0.04%). pf21_e3_overhang −0.001%, corner +0.007%, insert +0.002%.

The moves above noise are all on built cases, and they repeat:
- run_out +0.60%: all in `a_round_on_a_boss_s_bottom_half_circle_runs_out_onto_the_box_side`, 276.20M → 279.47M (+1.2%). With the old placeholder swapped back in, 276.21M.
- consumed +0.45%, pole_rim +0.30%, relations +0.17%.

The seed's class is the same torus (equal to within ulps). The cost is the constant curve's evaluation, and the iterations that ulp-level differences start, along the trace. No refused case costs more. New binary: 458M for both rims, 173M for each rim, 351M for the loop. The pin's count was not measured (its tests run in the application crate).

**Checks.**
- fmt.
- clippy `-p scx-blend --all-targets -D warnings`.
- nextest `-p scx-blend`: 384 passed, 7 skipped.
- Difftest `t_fillets`: passes. Blessing gives no change to the count file (no case moved in the corpus).
- `xtask lint`: passed, after the merge of main 5d64fcb4c. The checks above were rerun on the merged tree.

**Ledger.** `88-data/pin_fn_ledger.tsv`: `FilletCorner::make_nx2_corner_topology` is partial → `scx_blend::turn::crossed + corner::mitre` (JUDGED); its regular 4x2 bevel is built, and the other Nx2 classes stay as ruled (04 row 112).

**Open.**
- The pin's other Nx2 bevels (more than two other edges, or rounds of unequal size meeting across them) are still `ViaSetback(Crowded)`; none is in the corpus.

## PF18 as built (12-02)

Branch `pf18` (on main 5d64fcb4). Scope: the eight offset, shell and draft fixes of PM1-4-c (research 80; row in the pin-fix list), each checked against a closed form. All the scenarios are in `crates/scx-offset/tests/pin_move_pm1_4c.rs` (scx-local cannot depend on scx-blend, so the rounded cases live in scx-offset).

**Built (#17650).** A box with four posts whose tops are rounded three quarters of the way round shells, and deleting those rounds leaves flat-topped posts. Two scx steps refused or stalled where the pin builds:
- `scx-local` delete: four runs closing to an edge (`meet_edge`) took the arc of the meeting circle nearest the junctions' centroid. When the deleted strip turns more than half way round, that centroid lies off the short arc's middle, so the wrong arc was built and the post's loops wound wrong. The arc is now the one nearest the middle of the run's own gap edge (`edge_middle`); the centroid is no longer computed.
- `scx-offset` shell: `direct` refused any body whose offset removed a face, so a shell whose rounds were carried (`blends::follow`: taken off, the rest moved, made again) fell to `by_boolean`, which did not finish in ten minutes on this body. A face whose surface is a blend and was not split now counts as kept; `gate` still checks the result.

**Already right in scx.**
- #23577 (half torus, flat face moved across its tube seam): passes. The pin's net-blowup half does not apply: `reach` is a Chebyshev-centre LP with no box wrapping.
- #23384 (sphere patch across its seam thickens): passes on a uv-box patch, to the closed form `ω(r1³ − r0³)/3`. The pin's fix, a trial copy in `topological_edges` and `merge_sheet_side_walls` to undo SMLib's in-place expansion, has no scx counterpart: scx reads `&Brep`. The Boolean-cut patch is ignored (scx-boolean Intersect gives an empty body).

**Open** (each an ignored test with its reason):
- #23122 (pad corner on a face's edge, pad corner on a peg's rim, hole by a face's edge): scx-boolean cannot build the inputs (Defect Trace, NearWithoutBoundary, Unsupported NonManifold). These are boolean rows, not shell rows.
- #23446 (cone top moved past a hole's reach): Unsupported TopologyChanges; a topology change on curved faces is the pin's `crossing_loops`, a large port.
- #23246 (cylinder under a turned pad touching its rim drafts): the sunk input is a boolean Defect Trace; unsunk, the draft refuses GapDoesNotClose (`complete_cylinder_boundary`).
- #23104 (a spline extrusion's side drafts): NotAnalytic; a feature port of the pin's `wall_of` / `drafted_extrusion`.
- #22794 has no scx counterpart (no scx-features crate); it becomes a feature row.

**Tests.** In the default suite: one post shelled 0.5 to the closed form (Solid, 17 faces, about 16 s), and its round deleted to `whole + 750π`; the uv-box sphere patch across and off its seam, at two radii, out and both sides; the half torus. On main the one-post delete refuses (Defect Pcurves Winds) and the one-post shell stalls in `by_boolean`. The pin's full case is in the slow tier (`#[ignore = "slow tier: ..."]`, `cargo test -p scx-offset -- --ignored`): four posts shelled 0.5 and 1 (Solid, 35 faces, about 160 s), and one and all four rounds deleted to `whole + (4−k)·rounded + k·750π` (about 18 s). Seven are ignored as Open, as above. Every scx-local and scx-offset test passes. No test was removed. No tolerance was changed.

**Cost** (`perf stat -e instructions:u`, one pinned core, best of 3; before is main's build, after is this branch):

| run | before | after | change |
|---|---|---|---|
| difftest offset_replay | 138.8135 G | 138.8133 G | 0.000% |
| difftest t_local | 0.0959 G | 0.0959 G | noise |
| difftest t_taper | 0.3515 G | 0.3512 G | noise |
| scx-local delete / delete_gaps / delete_reach / draft | 1.1051 / 0.5368 / 0.3512 / 6.6822 G | 1.1051 / 0.5368 / 0.3512 / 6.6821 G | −0.005% at most |
| scx-offset offset_shell / offset_blends / shell_seam / draft_rounded_rim | 5.5649 / 6.7282 / 14.4228 / 0.6372 G | 5.5646 / 6.7282 / 14.4228 / 0.6372 G | −0.005% at most |

No refused case costs more. The new built cases have no pin corpus case, so there is no pin op to compare: the posts test (input, two shells, two volumes) costs 2,710 G (158 s), and the rounds-deleted test 359 G. Main refused the delete and stalled past ten minutes in `by_boolean` on the shell. A flat profile of the posts test is interval NURBS enclosure (`Ivl` mul, `scx_surface::gap::nurbs::parts`, `eval_over` of blend nets), i.e. the blends made again and the gate's crossing check, none of it PF18 code. Open as PF501: profile that against the pin's shell of the same body (no pin test exists; one would have to be written).

Ledger: notes added to `analytic_extended_sides` (#17650: the round is carried, not extended), `topological_edges` and `merge_sheet_side_walls` (#23384: no in-place test to undo), and `complete_cylinder_boundary` (#23246 Open).

## PF105 as built (12-02)

**What moved.** `scx_boolean::imprint_curves` (and so `split_faces`' curve cuts and `trim_by_dropped_curves`) splits a face whose surface is not a plane: NURBS, quadric, swept, any parametric surface. Before, a face that was not a plane was `CutUnsupported::Surface`. The pin's `split_face_by_curves` runs `merge_curves_on_surface` (`topology/brep/p2.rs`: `merge_curves_body`, `merge_intervals`, `connect_intervals`, `uv_curve_hit`, `extended_uv_curve`), which classifies each curve against the face in uv and cuts it where it meets the boundary; those ledger rows are `ported` to `imprint_curves::uv::imprint_uv`.

**The route** (`crates/scx-boolean/src/imprint_curves/uv.rs`), one implementation beside the plane route and sharing its tail (`imprint_kept`: the dangle check, sections with the pieces' pcurves, stage 5, the regions):
1. Each curve's pcurve from `scx_surface::fit_pcurve` at the curve's own parameter, within the zone: exact where the surface has a closed form for it, else a B-spline whose 3-D gap is certified. A curve the fit proves off the surface is `CutRefusal::OffFace`; no pcurve in one piece (a seam or pole crossed) is the new `CutUnsupported::Pcurve`. A whole line, parabola or hyperbola is `CutUnsupported::Curve` here (no ends on a curved face).
2. Meets with every use's pcurve of the face's loops (whose parameter is the edge's own, so the edge's parameter comes from the meet and no edge foot is asked) and with the other curves, by halving both ranges: certified boxes (`Curve2::enclose_over`) farther apart than the zone's reach in uv hold none; an interval Jacobian determinant clear of 0 holds at most one, found by Newton's method and kept when its two surface points are within the coincidence. A pair still singular at depth 40, or past 20,000 pairs, is the new `CutUnsupported::Undecided` (a touch or a shared stretch), not guessed.
3. Stretches between meets kept where their middle is inside the face (`Face::contains_uv`, proved; `None` is `Undecided`); a closed curve other than a whole circle is cut at its start so each piece is one interval; an open end inside the face that meets nothing is `Dangles`, a curve with nothing kept `Misses`.
4. Meets merged by 3-D distance: on a face vertex within its coincidence, else on the edges met (at the edge's parameter), else inside the face.

Not Sampled: the meets are certified up to the zone's reach in uv, which is `4 coin` over the surface's slowest speed on a 5 by 5 grid of the face's uv box (the one judged number; a pole falls back to the whole box). No Owed tag.

**Tests.** `tests/imprint_curves.rs`: a biquadratic Bézier patch (doubly curved) as a one-face sheet split by an iso curve (`u = 0.4`), by a general curve (the exact quartic image of a uv diagonal), and by a closed loop (four exact quartic pieces, C0 at the corners); the pieces' areas against an independent 40-point Gauss quadrature of `|S_u x S_v|` over their uv quadrilaterals (from the patch's own Bernstein form in the test), within the cut's length times the zone, and summing to the patch's area to 1e-9; counts (6, 7, 2) and (5, 5, 2). A stretch of the diagonal ending inside the patch is `Dangles`. A cylinder wall (radius 1, height 1) split by a circle round it gives two bands of area pi each (was Unsupported `Surface`). `tests/trim_dropped.rs`: the ruling dropped onto a tube is a slit clear of the wall's edges, taken by its box before the imprint, and refused as `DroppedRefusal::DoesNotCut`, where it was Unsupported `Surface`.

**Cost.** `instructions:u`, release test binaries, core 5, best of 3, main `c92ecba8` vs branch. Existing tests (the changed ones skipped): imprint_curves 4,017,628,794 to 4,019,081,365 (+0.04%); split_faces 658,881,262 to 658,985,074 (+0.02%); split 1,869,298,830 to 1,869,370,777 (+0.00%); trim_dropped 112,328,855 to 112,350,467 (+0.02%). The plane route is the same code, its tail moved into `imprint_kept`. The changed refusals: `a_cylinder_is_read_only_as_far_as_its_drop` 925,048 to 954,970 with the ruling fitted and met before it was refused as a slit, then to 928,254 against main `5d64fcb4`'s 923,325 (+0.5%, of which about 2.4k is the test binary's start) once `trim_by_dropped_curves` takes such a piece first: on a face that is not a plane, a piece that is open, alone of its chain there, and whose zone-grown box is clear of every edge of the face (a line's and a circle's box in closed form, outward-rounded) and of every other piece's box meets nothing, so the imprint would refuse it as `Dangles` or `Misses`, which remove it the same way; the op itself is +3.2k (callgrind), all in those edge boxes; `what_has_no_exact_pcurve_here_is_unsupported` 1,465,079 to 985,071 (its wall case moved to its own built test). New tests: iso 10.7M, general 108.1M, closed loop 655.5M, cylinder wall 18.1M (each with its quadrature and areas). Most of the loop's cost is the fitter's certified gap (`fit_pcurve`), not the meets.

**Against the pin (op only).** A degree-(2,1) NURBS sheet lofted between two cubic NURBS curves, cut by a cubic across it and by a closed cubic loop inside it; tolerance 1e-5 on both sides, op-only as the op run minus the setup run, best of 3, core 5. Across: scx 42.3M, pin 5.45M (7.8x). Loop: scx 492.0M, pin 17.7M (27.8x). Of scx's op, `fit_pcurve` alone is 40.9M and 488.5M (the loop's pcurve is Fitted, not Exact); the meets and stage 5 are under 4M on both. The pin projects sample points and does not certify the pcurve's gap. Open: a cheaper certified pcurve for a NURBS curve on a NURBS surface (the fitter's interval bands), a follow-up PF row; the 1.5x bar is not met for built NURBS cuts.

## PF19-a3 as built (12-02)

Builder PF19-a3, branch `pf19a3`. Scope: loft sections whose loops hold ellipse arcs or cubics, which `section::pieces_in` refused `Degenerate`. The pin lofts them as the NURBS section curves they are (#16943, `loft_sections.rs`); this is that handling, ported in scx idiom.

**Built.**
- `loft/free.rs` (new): one `Free` type for a segment that is neither line nor arc, `Ellipse { c, u, v, from, sweep }` or `Cubic { p: [Point2; 4] }`, with point, derivative, tangent, length, `param_at`, `split`, `reversed`, `nearest` and an exact Green integral. As the pin: length by Gauss-Legendre, 16 pieces of 8 points; `param_at` by Newton inside a bisection bracket to 1e-12 of the length; a cubic split by de Casteljau; `nearest` seeded from 8 chords, then Newton; a tangent at a zero derivative falls back to the control-point direction. Area and first moments are exact (ellipse in closed form; cubic by the 8-point rule, exact for its polynomial integrands).
- `section.rs` `Piece::Free` and `pair.rs` `Seg::Free` both use it; a section cut by length places every cut on the curve itself.
- `nurbs.rs` `rational(p, degree)`: degree 1 for lines only, 2 for lines and conics (ellipse arcs go in as conic spans like arcs, by the affine image), 3 when any section has a cubic: a line is cut in thirds, a conic span is raised exactly (Q1 = (P0+2wP1)/(1+2w), Q2 = (2wP1+P2)/(1+2w), weights (1+2w)/3), a cubic keeps its control points; triple knots at span ends. Line/arc sections build bit-identical curves to main.
- `rails.rs` `on_section` has a Free arm (a cubic's u is its own s; an ellipse's u is the arc's); its Gauss table is now `free::GAUSS_8` (one copy).
- Hull lofts take only lines and arcs: a free segment is refused with the new typed `LoftRefusal::FreeForm { section, segment }` (`loft_hull_free_form`) in place of `Degenerate`.

**No Sampled basis.** The quadrature length only chooses where sections are cut and matched; each cut point is on the exact curve and the surface interpolates the exact section curves, so no answer is approximated.

**Tests (closed forms).** `free.rs`: a parabola cubic's length 2(√2 + ln(1+√2)), area 8/3, centroid (0, 0.4); a quarter ellipse's area 3π/2 and centroid 4a/3π, a circle's length and `param_at`. `loft.rs`: `sections_with_a_cubic_loft_to_their_closed_form_volumes` (prism 5·(4+8/3); frustum by the cone rule; the top cut into two cubics gives the same volume; 1e-9 relative), `elliptical_sections_loft_to_their_closed_form_volumes` (two half-ellipses, 7·4·6π/3), `a_hull_loft_refuses_a_free_form_segment`. The #23853 test (PF19-a) now uses the pin's parabola cubic; its area is 9.6w + 2w/3.

**Pairing speed.** With a third `Seg` arm the pairing search stopped inlining `Seg::tangent` and `Seg::nearest` (+10% to +14% on its unit tests). `Seg::closest` now gives the nearest point and its tangent together, from one direction for an arc (one `sin_cos` where there were two), with `nearest` inlined; the answers are bit-identical, and the search is cheaper than main.

**Cost.** `instructions:u`, release test binaries, one pinned core, main `2d4594ad` vs branch: `scx-make` lib `loft::` 2,138,606,833 to 2,078,442,625 (-2.8%; `pair` search tests -2% to -4%); `loft` integration less the new and changed tests 1,998,142,101 to 1,998,615,421 (+0.02%); the #23853 test 265,673,469 to 162,190,407 (now its real cubic, not an arc); every other `loft_*` binary and `sweep_two_rails` within ±0.24% (`loft_spirals` -0.24%); difftest `t_step_replay` 561,370,218,216 to 561,370,214,056 (-0.000%). New tests: cubic sections 241.9M, elliptical 273.0M, hull refusal 0.9M. Line/arc sections build bit-identical curves, so no built case moved. Not timed against the pin (no pin build here).
## PF107 as built (12-02)

Builder PF107, branch `pf107` (on main 5d64fcb4c). Scope: the straight-seam band's read (`scx_p21::parse` and import) cost 2.07× the pin's `step_import`. Ruled (a), with (b) only if (a) fell short. (b) was not needed.

**Where the cost was.** Of the straight probe's 1127M op, 776M was the import check proving each use's pcurve gap again (the rim circles' uses, about 190M each). 299M was the assembler's edge-to-face gaps, and 52M was the rest. Parsing was a small part.

**Built** ((a): the writer hands the check what it proved):
- `scx-brep` `use_proof.rs`. `OnSurface` is an edge's curve proved within a distance of a surface. It is made only by its own gap search (`OnSurface::prove`, which runs `curve_surface_gap`). `UseProof` is a written use's proved gap. It holds the surface, the edge's curve and interval, the pcurve, and a `PcurveOnSurface` certificate. `cert_for` answers only when all four are exactly equal.
- The writer (`Draft::exact_loops_proved`, `fitted_loops_proved`, returning `Written`) proves each use it wrote:
  - an exact form whose curve has an `OnSurface`: `chart_gap` of that bound (QK3c);
  - a fit whose spans all came within the aim: its certified bound (the fitter's existing `proved`; `SpanCertificate` unchanged);
  - a given or projected pcurve, or a loop that placing moves by a period: none.
- `scx-step` assembler: the gaps keep each `OnSurface` per face, the writer is called with them, and `Assembled::proofs` carries the result to `scx_check::check_proved`.
- `scx-check` `gaps`: under Import and Stitched, a use with no recorded bound is decided by a proof with exactly its values and a bound within the zone. Otherwise it is proved as before. `check` is `check_proved` with no proofs: one path, no flag.

**Why a file's pcurve cannot get one.** `UseProof::new` is `pub(crate)` in `scx-brep` and is called only in the writer, from the pcurve the writer computed. No public API builds a `UseProof` from a given pcurve. `OnSurface` holds no pcurve. A proof answers only for values equal to its own, so a changed pcurve, curve, interval or surface is proved in full. The `scx-cadir` read, which keeps file pcurves, calls plain `check`.

**Costs** (op = parse + import, nocheck − noop, `instructions:u` best of 3, one pinned core):

| Case | Pin | Main | Branch | Branch / pin |
|---|---|---|---|---|
| straight probe | 544.9M | 1127.2M | 351.3M | 0.64× |
| start0 | 590.1M | 2257.9M | 706.0M | 1.20× |
| start0_3 | 802.4M | 1129.8M | 353.9M | 0.44× |

The check now proves none of these cases' uses. (b) (merging Width into the first pass) was not built: all three are under 1.5×.

**step_replay**: 70/1/84, and every case's line is identical to main's.

**Tests**: `use_proof` unit tests (values compared exactly); `scx-check` `gaps`: `a_writers_proofs_decide_its_own_uses` (block and cylinder: clean, less work under Import and Stitched, Full unchanged) and `a_pcurve_the_writer_did_not_prove_is_still_refused` (a use bumped off its edge between `finish`'s samples is still `PcurveOffEdge` with the writer's proofs at hand).

**Other importers' tests** (`instructions:u`, each test binary, one pinned core, one thread, main vs branch): `scx-step` `tp_step` −21.3%, `analytic` −20.1%, `extras` −18.2%, `nurbs` −12.6%, `relations` −0.7%, `tp_kernel` −0.5%, `assemble` +0.5% (each proof clones its curve and surface), the rest within ±0.1%. `scx-p21`, `scx-cadir` and `scx-import-sc` are within ±0.15%, except the `scx-import-sc` fuzz binaries, which vary by more than that between two runs of the same build and do not reach the changed code.

**Checks**: fmt; `xtask lint` (its workspace clippy `--all-targets -D warnings`); nextest `scx-brep`, `scx-check`, `scx-step`, `scx-cadir`, `scx-import-sc`, `scx-p21` (687 passed); `t_step_replay` 70/1/84.

## BB5 as built (12-02/03)

Builder BB5, branch `bb5` (on main 1a58e00ff). Scope: the nine brep-bench offset and thicken cases SolidCraft builds and scx refused. Three are built here (the cups past their bend), six remain (below); the same route also builds `thicken/hemisphere-to-its-center`, which main and the pin both refuse.

**Cups past their bend: built.** `thicken/cup-past-its-bend`, `narrow-cup-thickened-twice-its-bend` and `pan-thickened-three-times-its-bend` are a floor disc, a quarter-torus bend and a cylinder wall, stitched as one sheet and thickened toward the bend's centre by its radius or more (3 by 2, 4 by 2, 3 by 1). The bend's offset turns inside out, so the layered thicken's `read.layer` refused it (`OffsetError::Faces`). The pin builds them by dropping the collapsed face from the offset and re-meeting its neighbours (`edgeuse_across_collapsed_face`, `collapsed_face_radius`); #24822 later names the case as a refusal where the inward thicken passes the bend radius, but at pin 5e7018e9bd the bench cups still build.

scx takes a new route, `scx_offset::thick_section::revolved`, only where the layered read refuses with `Faces`. A sheet whose every face is a plane across one axis or a cylinder, cone, sphere or torus about it is one of revolution: its meridian is a chain of lines and arcs in the half-plane `(ρ, z)`. The thickened sheet, every `p + s·n` for `s` in the thickness span, turned about the axis, is the turn of the union of each piece's strip: a line's strip is the quadrilateral between the line moved by `lo` and by `hi`; an arc's is the annular sector between `r + σlo` and `r + σhi`, and where the span passes the centre it is the sector of the larger radius plus the opposite sector (a half turn on) of the other. The strips are unioned by `scx_planar::boolean`, one region on the axis's side is kept, and `scx_make::revolve` turns it a whole turn. So the collapsed bend leaves only the quarter disc its neighbours do not cover, and the moved floor and wall meet in the concave corner the union leaves: the pin's dropped face and re-met edge, from the section. Every face is exact (planes, cylinders, tori); no Sampled step, no Owed. Lineage: a face on the sheet's own carrier is `Origin::Face`, on the carrier moved by `lo` or `hi` `Origin::Offset`, a wall `Origin::Edge` of its rim edge (`regions::transplant`). The axis is a cylinder's, cone's or torus's, else a sphere's centre along a plane's normal or along one of its boundary circles' axes; it is taken only when every face is about it and every edge is a circle about it, a circle or line in a meridian plane (a seam), or a pole on it (the pole tells a cap's axis from its seam's). Anything else (no common axis, a region crossing the axis, more than one region) keeps the layered refusal.

Tests (`crates/scx-offset/tests/thicken_past_bend.rs`): the three bench cups held to their closed forms (V = πc²t + π(R²−w²)(H−r) − π(c²−w²)(t−r) + (π²r²/2)(c + 4r/(3π)), and the area), at 1e-8, with `Class::Solid` and equal record bytes on a second run; the cup's numbers equal the manifest's (903.1013080004373, 700.99218061949393). A fourth test holds a cup thickened by less than its bend (the layered route, unchanged) to its Pappus volume. One test is changed on purpose: `offset_thicken.rs::spheres_thicken_to_their_shells` held that a hemisphere thickened in by its radius (5) is refused as a collapse; the section route now builds the half ball (its meridian is a quarter disc touching the axis), so the test holds it to 2/3·π·125 and asserts that In(6), past the centre, is still refused. The pin refuses this case (`OffsetRefused`), so it goes beyond the pin. For a lone sphere cap the axis comes from its rim circle. No test was removed.

**Cost.** instructions:u on one pinned core, main 5a42975fa against this branch. The thicken op alone (the cup, 4 by 2 thickened 3, five runs less none, release): main refuses in 0.24M, the branch builds in 7.4M. Whole bench case (`bbench`, recipe, op and grading, less the 4.4M empty run): cup 8.398G main / 8.443G branch, narrow cup 8.264G / 8.308G, pan 6.498G / 6.544G, hemisphere to its centre 0.3M / 52.6M; the pin's whole case (its own recipe, op and grading) is 2.40G, 2.16G, 2.33G and 0.27G (refused). So the op is far under the pin, but scx's whole cup case is about 3.5x the pin's: nearly all of it is the recipe's stitch (`scx_stitch::edges::tightened` through `scx_surface::gap::curve_curve_gap`, interval jets on the torus's circles), already on main and outside this change; it is worth its own row. The refusing cases are unchanged (trough 4.75M / 4.72M, angle bracket 5.11M / 5.13M, elliptic cylinder 19.042G / 19.036G). Test binaries: `t_offset::offset_point` 3.340M / 3.340M, `t_offset_replay::offset_replay` 138.92G / 138.92G; scx-offset `relations`, `pin_move_pm1_3a`, `offset_shell`, `ec3_matrix` within 0.03%; `offset_thicken` 1.379G / 1.549G (+12%: the hemisphere it held refused is now built and checked). Outcomes over the bench's thicken and offset groups (`--no-pin`): the four cases above move from refused to built; no other case changes.

**Not built here.**
- `offset/elliptic-cylinder-grown`, `-shrunk`, `flat-elliptic-cylinder-grown`: beyond the pin (it refuses all three, `OffsetRefused`).  The extrude gives four NURBS quarter faces; `offset_faces` refuses with `Local(Unsupported(Replace(Section { cause: Untraced })))` at the tangent seam between two quarters: the two offset surfaces are tangent along it, so the general trace cannot follow the section. The fix is in `scx-local` replace: a smooth edge between two faces moved by the same distance is the edge moved along the common normal, not a traced section.
- `thicken/parabolic-trough`: three gaps. `Read::of` takes a rim edge only as a line or circle; `certified_image` has no image of a NURBS edge on the offset surface (the offset curve: a fit, `fit_within` against `C + h·σ·k×Ĉ'`, Sampled under a new Owed (tag 50) for the normal lying in the rim's plane); `wall` has no planar-wall rule for a planar rim curve whose normals lie in its plane. And the recipe's `Toward` point (0, 5, −1.5) is on the convex side, 1.5 below the vertex at z = 0 (its comment takes the middle control point's z = −2 for the vertex): the pin's runner takes the first sign's solid when neither holds the point, so the pin grades built, but scx's `Thicken::Toward` would honestly build the convex side and grade wrong. The point should be (0, 5, 0.5); that is a recipe change, left to the bench's owner.
- `thicken/angle-bracket-rounded`, `open-box-outward-rounded`: `Join::Round` thicken is refused at entry (`JoinWhy::Round`). The pin is wrong on the first (dV 1.0e-2) and refuses the second, so both are beyond the pin.

**Ledger.** `p2::collapsed_face_radius` and both `edgeuse_across_collapsed_face` rows move from `replaced` to `partial`, target `scx_offset::thick_section::revolved`.

## PF99 as built (12-02)

**The case.** A cone frustum (r 10 to 4, h 10) minus a round tool (r 2, h 2, at z 8) whose side overlaps the cone's seam line by 1e-4, ten times the zone. The cut builds valid, but its volume at `RelAccuracy` 1e-11 gave up with `Defect(StepControl)` on the tool-side face of the notch. At 1e-5 overlap (inside the zone) all three operations are exact.

**Body or integrator.** The body is right. The cut is valid, its faces point out, and the notch's two faces (a sliver of the tool's side 1.7e-4 tall over 0.034 of arc, and the plane piece at z 8) have the closed-form area of the notch (mpmath, 40 digits). The fault is the integrator's. The tool-side face's trim is its recorded pcurve, and the strip that closes the pcurve's image onto the 3-D edge (`closure.rs`) integrated a ruled flux whose rulings are a few coordinate roundings long. Its samples there are noise at the coordinates' size, so the K15 rule along the edge cannot converge by halving and gives up. The strip ran with `within_rounding: false` and reported no rounding.

**Fix 1: the strip states its rounding.** The edge curve's point is summed from terms of a known size (`EdgeTerms`: a NURBS curve's control points with its de Boor roundings, a conic's centre plus semi-axis, or the point itself). `ruled_rounding` carries both rails' rounding through the ruled patch's area vector into each component's value, and the surface's point rounding comes from the face's `Terms`. The strip's `Tol` now passes within that rounding (`within_rounding: true`). The integration rule is unchanged. A strip whose samples are not noise converges as before.

**Fix 2: a stuck net face's last attempt reads the polygon's rounding per u span (the SD1b case).** SD1b's coarser blend net (fillets difftest case 1, `every-block-cylinder-crease-top-edge-after-arc-round-r1`) made blend face 9 give up (`StepControl`) at 1e-9, though it integrated at 1e-8. The harness then fell back to the 1e-3 enclosure, 4.2e-4 off the pin. The blend is evaluated in place from its net: degree 3 by 2, rational, 7445 u knots. Its last u span is 1.55e-7 wide (3.3319636613982127 to 3.3319638164638268). There the partials round at the control polygon's size over the gap, a bound of 1.35e-5 against 1.9e-9 on the other spans, so the inner K15 integrand along v is noise near 1e-7. The inner rule split to depth 48 and gave up in every attempt, `InnerError::Noise` included. Now, in a face's last attempt (`InnerError::Noise`), and only for a net in place (`Surface::Nurbs`, or a blend through `net_of`), the inner integrals are counted. Their terms are the net's hull (`Terms::hull`) with the polygon's rounding over the face's ranges, and each inner integral's du is `Polygon::along` the net over its own u (the least gap of the spans that u meets). A face that converges in an earlier attempt runs the same code as before, with the same bits.

**Against the pin.** The pin passes such pieces by holding each to the whole face's scale (88 PF38). scx keeps each piece's own share of the accuracy and states the noise as rounding instead, so every answer still carries an error that bounds its miss. No tolerance moved.

**Tests and truths.**
- `scx-offset` `ec1_probe::cone_seam_notched_by_a_round_tool_past_the_zone`: the cut's volume at 1e-11 against `1560 pi / 3 - 1.510814981749e-10` (the notch by mpmath quadrature). It now gives 1633.6281798665414 with a stated error of 6.68e-10, and the miss is within that error.
- `scx-mass` `knot_spans::a_net_ending_in_a_short_span_holds_its_accuracy`: a rational degree 3 by 2 net whose last u span is 1e-9 wide. At 1e-9 to 1e-12, the miss against its closed form is within the stated error, and the error is within the accuracy. On main it gives up (`StepControl`) at 1e-9.
- SD1b case 1 on sd1b's tree with this fix: scx 13992.239484 against the pin's 13992.239485, held at 1e-9 (it was 4.2e-4 off through the enclosure fallback).

**Cost.** `instructions:u`, release difftest binary, one pinned core, main `c92ecba8` against the branch:
- `t_mass::mass_against_pin_and_truth`: 2,029,434,786 to 2,052,885,321 (+1.2%). Its output is unchanged.
- Fillets case 1 on main's tree: 373,364,875,668 to 373,506,554,693 (+0.04%).
- Fillets case 1 on sd1b's tree: 629G (sd1b alone) to 165,762,596,916 (sd1b with this fix), against 374G on main. The stuck face no longer runs its attempts out, and the enclosure fallback is not needed.

**Open.** `t_fillets`'s KNOWN list (MR2a/MR1t "OnChart trim … mass StepControl", a slow ignored tier) was not rerun here. Some of its entries may now integrate.


## PF22 as built (12-02)

Builder PF22, branch `pf22`. The parity port of #23442 (PM1-4-b), the cusp Roll-over, in `scx-blend` `rollover/cusp.rs` (research 80 "PF22 work in progress" has the first state).

**What.** A corner routed `RailsCross` or `Built(Mixed)` where `corner::mixed_rounds` finds the pin's Mixed ring with one unblended edge is a cusp (convex `B1`, concave `B2`). The first pass blends every asked edge but `B2`; `B2`'s still-concave pieces grow into the pin's `concave_chain` (concave edges on the first pass's faces, G1 within the angle tolerance, the pin's `test_g1_continuity` at `ang_tol_deg`); the second pass blends that chain at `B2`'s size and section. Where a pass refuses, the first call's refusal stands.

**Trace changes** (`trace.rs`). A span whose certified bound exceeds the tolerance toward a vanishing end closes early along the tangent (the BL52d close, now reached from `march`); the first station of a link is reseeded at the link's own wedge where the chain's wedge (BL54a) differs. These fixed peg r5 (`Loop` on face 5) and peg / peg-step r2 (station `Undecided` on `B1`'s end arc).

**Gates before pass 1** (typed, by forms alone): the corner's refusal with exactly one other edge, and `B2`'s two faces planes or cylinders. Where `B2`'s other face is a cone (drafted peg, `22151`) the first pass's round there is a net, which the second pass's trace does not read as a support (`TraceError::Procedural`, research 75 §13.27), so both are refused before either pass at main's cost. A gate that turned the concave-arc bodies away by placement (convex edge and cylinder axis along coordinate axes, `cusp::closed_end_arc`) was built and removed on the coordinator's ruling of 12-03: a test on where the body sits is not invariant under a rigid motion. A refused case's cost is judged against the pin's own cost on it.

**Moved** (`fillets_count.txt`, all `built sampled pin=built owed=RibTangentEnd`): peg r2 and peg-step r2 (volume 9399.383266, pin 9399.383181), peg r5 (9305.429630, pin 9305.429136); relative differences under 1e-7. Only `RibTangentEnd` is Sampled, so Owed 46 is not taken. Still refused: concave-arc r5, r7 and solver; `22151` r2; drafted peg r2.

**Cost** (`instructions:u`, release, one pinned core. Main: `case-cost.sh` at `5d64fcb4`. Pin op: `pin-cost.sh`, pin `5e7018e9bd`, the recorder run less the run with the answer recorded. Branch: `pin-cost.sh`'s scx op at `5ab0549b7`, an upper bound that includes the contract check and volume):

| Case | Main | Pin op (pin builds) | Branch | |
|---|---|---|---|---|
| peg r2 | 1.647G refused | 12.383G | 37.902G built | 3.06x pin (PF22-e) |
| peg r5 | 0.150G refused | 14.760G | 39.561G built | 2.68x pin (PF22-e) |
| peg-step r2 | 1.646G refused | 12.526G | 37.800G built | 3.02x pin (PF22-e) |
| concave-arc r5 | 0.157G | 15.840G | 5.329G refused | below the pin |
| concave-arc r7 | 0.158G | 17.122G | 2.857G refused | below the pin |
| concave-arc solver | 1.667G | 13.513G | 5.467G refused | below the pin |
| drafted peg r2 | 24.700G | 5.680G | 24.692G refused | cone gate, main's cost |
| `22151` r2 | 117.402G | 10.106G | 117.378G refused | cone gate, main's cost |

The pin builds every case here. The concave-arc refusals cost less than the pin's build, so the extra over main is accepted. Drafted peg and `22151` refuse at main's cost (the cone gate is on face forms, before either pass); that cost, 4.3x and 11.6x the pin's build, was there on main already (PF22-d).

**Tests** (`tests/rails_cross.rs`). `the_peg_s_front_edge_and_concave_arc_rounded_together_are_refused_as_crossing_rails` (which proved the scx-built peg refused as crossing rails at r2 and r5) is removed on purpose: both sizes now build. `rolls_over_at_the_cusp(r, pin)` checks the volume within 1e-3 and that every Sampled warning is `RibTangentEnd`, at r2 (9399.383181) and r5 (9305.429136).

**Ledger.** `solidcore::blend::blend_corner::rollover::concave_chain` ported (`scx_blend::rollover::cusp::concave_chain`, JUDGED, PF22).

**Open.** (1) Concave-arc r5, r7, solver (PF22-c): the second pass on a traced end arc (rail `NoBox` r5, `End(RunsOut)` r7 and solver); they refuse after both passes, below the pin's build cost. (2) The trace on a procedural support for `22151` r2 and drafted peg r2 (research 75 §13.27, PF22-d). (3) The pin's cover test #23441 is not ported. (4) The built cases' op cost, 2.7x to 3.1x the pin's (PF22-e).


## PF46 as built (12-03)

Builder PF46, branch `pf46`. The pin's #23685 (two cylinders overlapping by the tolerance unite as touching), ported in scx's design. Main refused it as `Unsupported(Pcurve)` at 5e-6.

**Cause.** The rims meet along a line that stands off each cylinder by up to the tolerance. D10's fitter aims at half the zone plus the edge's recorded accuracy, so a spline cannot come within that aim for such a line (`Missed`), and the pcurve is refused. The pin instead reads a point on a loop's edge within the tolerance plus a rounding of the copies (`zone_reach_3d` in `contains_uv_point_with_topology`).

**Fix.**
- `scx-brep` `pcurve.rs`: `Fitter::projected`. For a curve `NotOnSurface`, the writer first tries the exact form of the curve's nearest-point projection (`pcurve_of_projection`; a cylinder's ruling for a line along its axis). Its gap is certified by `certified_gap` at zone/64. It is taken only when the gap is within D10's sum (the edge's reach plus the zone), so no tolerance or accuracy is raised. A bound past the zone is recorded as Certified `PcurveOnSurface`. The fit runs as before where there is no such form or the gap is not certified within the sum.
- The projection is tried only for a line or conic on an analytic surface. For a spline rail it is a chart projection that costs a fit's work before the fit: fillets 851 rose by 73M instructions until it was gated.
- `scx-boolean` `build.rs` (`spliced`): pieces of one operand face joined across its seam keep the pcurves imprint wrote and certified, as given, moved by whole periods. This holds only on an analytic surface. Pieces of a spline or procedural face stay refused as before; the coil's common part in `scx-make` `screw_boolean` still refuses as `Pcurve`.
- `contact.rs`: a tangent edge hit near a vertex is a vertex contact (`Near::Vertex` carries the point and reach).
- No Sampled code, no Owed tag, no tolerance raised.

**Tests.**
- `ops_cases`: `two_cylinders_overlapping_by_up_to_the_tolerance_unite_as_touching` checks each case against truth: proved, 2 solids, and volume 2·π·25·60. The cases are eps 1e-7, 5e-6 and 1e-5; three seam placements, including the pin's own frames; both orders.
- `cylinders_overlapping_by_about_the_tolerance...` now expects no refusal up to the tolerance (`ov <= REACH`).
- `a_bore_crossed...` drops its `d 0.000005 ... no_exact_pcurve` refusal.
- `api_cases`: `WALL_REFUSED` is empty; all ten unions build.

**Cost** (`instructions:u`, release, one pinned core, best of 3).

| Case | Main | Pin op | Branch op |
|---|---|---|---|
| 5e-6 | refused, 463.8M | 74.00M | built, 8.26M (0.11x pin) |
| 1e-7 | built, 7.80M | 70.08M | built, 7.80M (0.11x pin) |
| 1e-5 | refused (`LooseSpan`), 7.00M | 76.62M | refused, 7.00M (main's cost) |

- The scx op is the probe's union run less its build-only run. The pin's op is make_cylinder pair union less make_cylinder pair, at the pin before its move to 5ef0aba802.
- `case-cost.sh 09ba07a0 ab08887c`: no case over 0.5%, and no status change.
- Group totals (G): booleans 6687.594 → 6686.595, fillets 3173.045 → 3173.048, blend_replay 191.486 → 191.501.

**Ledger.** No row changes. The pin's `contains_uv_point_with_topology` stays `replaced` by `scx_brep::boundary::classify`. The fix is carried by the exact projection, not by a rounding read.

**Open.** At eps 1e-5, exactly the tolerance, the radius-5 pair still fails as `LooseSpan`, the same as on main; the test lists it in `OVERLAP_OPEN`. scx's contact reads stop at the tolerance, while the pin adds the rounding. A rounding read was tried at single sites (Event near, `boundary_near`, `Rim::near`, the quadric parallel, imprint's `loops_error`, the pcurve refusal). Each one made scx's reads disagree at exactly the tolerance: `blocks_overlapping` 1e-5 gave `Piece`, and `a_bore_starting` -1e-5 gave `LooseSpan`. All the sites have to move together.

## PF506 as built (12-02)

Builder PF506, branch `pf506` (on main 09ba07a0). A wrong answer: brep-bench `tangent/bore-a-micron-from-the-wall`, the tube of radius 5 and height 10 less a bore of radius 4 on the axis `x = 1 - 1e-6`, came back Ok with a seam edge of four fins. Its wall is 1e-6 thick along `x = 5, y = 0`, under the 1e-5 resolution.

**Cause.** The two cylinders' seams both lie on the touch line, so `faceface` records the contact as an edge lying on the other side's face (`ff.lying`), not as a tangent section. The sliver guard (`guard::thin_at_contacts`, CO8, MR1q) asked only touches, tangent sections and coincident pairs, so nothing asked the wall, and the build closed it into a four-fin edge (D5, BO31). The exact solid is a manifold tube. The pin builds it at its own finer tolerance; no body of a 1e-5 resolution holds it. scx-check's `check` already reported the edge as `Undecided::RadialOrder { why: Tangent }`, and `Contacts::Refused` rejected it, so the Boolean returned a body its own contract refuses.

**Fix** (`scx-boolean` `guard.rs`). Each asked point now carries what it stands for (`Asked`: a point, a tangent section's middle, or a lying edge's middle with its tangent). A lying edge is asked at its middle, once for each distinct face beside it, against the face it lies on. It counts as a tangent contact only where the faces' normals at the feet agree within what the feet's distance along the line (at most the zone) turns them by: each surface's largest normal curvature along the edge times the zone, plus 1e-9 for rounding. Elsewhere the faces cross at an angle and stand as no sliver. At a tangent section or tangent lying edge, a wall between two voids is refused even where its kind of solid is kept elsewhere (`kept` answers only for points): the result would pinch it to an edge. The refusal is `BooleanRefusal::ThinnerThanResolution { faces }`, whose doc and message now say "meet within the resolution", covering faces that cross and faces that stand apart. The guard's feet are surface feet only (`geom::surface_foot`): the guard never read where they lie against their faces, and the face test built each face's boundary tree, which cost more than the new asks.

**Truth.** At a 1e-7 resolution the same subtraction builds the manifold tube of volume `π(R² − r²)H` (BB1 wedge precedent: refuse what the document cannot hold, a finer document builds it). The bore exactly tangent (wall 0) is a solid touching itself along the line: still the D5 four-fin edge, with the exact volume. A wall of 1e-4 builds a manifold tube.

**Other paths with more than two fins** (a probe over tube/bore, two cylinders apart, a cylinder on and under a box top; walls and gaps of 0 and ±1e-6; union, subtract, intersect, both orders). Changed, all now refused as `ThinnerThanResolution`:
- the target, `int g=1e-6 Subtract` (four fins before);
- a cylinder 1e-6 under a box top, Subtract (two four-fin edges before);
- two cylinders overlapping by 1e-6, Intersect: built EMPTY before, which is wrong because a lens exists;
- the bore less the tube across a 1e-6 overlap: built as two discs before, losing the lens that joins them (a gap CO8's doc already named).
- `ops_cases` `parallel_holes_a_hair_less_than_tangent_cut_as_touching`: holes standing 1e-9 apart cut in turn from a plate now refuse the second cut, where they built a four-fin edge before (the test now expects the refusal, on purpose). The overlapping and 1e-8+ cases build as before.

Unchanged, by the guard's policy: a union across a sub-resolution void gap or overlap neck still builds a four-fin edge (solid either side of a void, D5); exact tangency builds four fins in every op.

**Tests.** `scx-boolean/tests/bore_wall.rs` rewritten: `a_bore_a_micron_from_the_wall_is_refused_as_thinner_than_the_resolution` (the micron wall at 1e-5 refused; at 1e-7 a manifold tube of the closed form; exactly tangent one four-fin edge of the closed form; 1e-4 manifold of the closed form). The old `bore_wall` test, which proved the micron wall built with a four-fin edge `manifold()` names, is replaced on purpose. `ops_cases` holes case as above. Difftests `t_booleans`, `t_line_touch`, `t_step_replay` pass unchanged (no re-bless).

**Cost** (`instructions:u`, release, one pinned core, best of 3; main 09ba07a0 vs tip; per op from a 10-op loop less an empty run, operands built outside the loop):

Cost guard, instructions:u, best of 3, single thread. Per-op cost is a 10-op loop less an empty run. Tip 236555399 vs main 09ba07a0.

| Cell | Main | Branch | Note |
|---|---|---|---|
| refused: bore a micron from the wall | 2.787M | 2.114M | below main |
| refused: cylinder 1e-6 under a box top | 3.967M | 1.257M | below main |
| refused: intersection lens | 0.833M | 0.803M | below main |
| refused: bore minus tube | 3.393M | 2.256M | below main |
| refused: holes 1e-9 apart | 5.051M | 3.003M | below main |
| built: exact tangent (4 fins by design) | 2.888M | 2.899M | +0.4% |
| built: 1e-4 wall | 2.3218M | 2.3219M | flat |
| built: pin op vs scx op | n/a | n/a | no new built cases |
| binary scx_boolean | 28.778G | 28.778G | flat |
| binary bore_wall | 50.85M | 78.77M | the test now covers more cases |
| binary ops_cases | 623.98G | 623.82G | flat |
| binary thin_lens | 1.9574G | 1.9555G | flat |
| binary thin_wall | 1.3629G | 1.3633G | flat |
| binary tangent_tee | 1.05332G | 1.05317G | flat |
| binary tangent_under | 39.0194M | 39.0205M | flat |
| difftest t_booleans (at 94b87a772) | 6626467396016 | 6628243462506 | +0.03% |
| difftest t_line_touch (at 94b87a772) | 109444380487 | 109444702118 | flat |
| difftest t_step_replay (at 94b87a772) | 562407419161 | 562416255777 | flat |

The difftest totals are from 94b87a772. The last commit only makes the guard cheaper.

**Ledger.** No pin function ported.

**Open.** (1) Union across a sub-resolution void gap or overlap neck still gives four fins (policy, D5). (2) A touch point that pinches at a vertex is not asked as a section. (3) Wrappers (frames, sweeps, mesh unions) that pass through four-fin bodies are not checked here. (4) The bench case was not rerun through the bench runner (no cache on either host); the unit test is the same recipe.

## LP2-A1 as built (12-03)

Builder LP2-A1, branch `lp2a1`. The first of A1 to A6, which port the pin's thread-standards maths (PF97, #23155). A1 makes the feature-family crate `scx-threads` with the shared types and the metric (ISO 261 / ISO 965, MJ) threads.

**Crate.** `crates/scx-threads` is set up like `scx-gears`: a member and default member, in `layers.txt` (order list and `[family]`), workspace lints, and only `scx-num` as a dependency. No other crate depends on it. The record magic `SCXT` is reserved for the thread catalogue, but it is not declared here. `scx-record` pulls in the surface and B-rep stack, which a numbers crate has no use for, so A6 declares `SCXT` together with the record it heads.

**Idiom.**
- Every function is total: an answer, or a `ThreadError` (`NotFinite`, `OutOfRange`, `NotAThread{why: Broken}`, `NotFound{what: Sought}`, `Arithmetic`). The enums are `#[non_exhaustive]` and carry typed fields, never text; `Display` keeps the pin's words, and `kind()` maps to `scx_num::error::ErrorKind`.
- Diameters and pitches are `scx_num::Length`, and deviations and tolerances are `Microns`.
- `types::Limits<D>` (default `Length`) holds `Option` limits. The family states which limits it gives, and `checked_as_thread` is the one rule every result passes.
- `Inches` and `Limits<Inches>::to_mm_as_written` are ready for the inch families.
- `Provenance`, `RestsOn` and `Standing` record where each value rests.
- The `num` helpers are the pin's exact decimal rounding: `py_round`, `mm_as_written`, `hundredths`, the R40 series and `decimal_exponent`. Their pin unit tests are ported. `R40Tie::Smaller` is unused until the trapezoidal family (A2 to A5) takes it.

**Tests** (64, all pass). The tests are truth tests against the pin's database copies (`tests/data/threads/all/`):
- `limits-metric.csv`: every row of 9298, every column;
- `tables-all.csv`: every cell of ISO 965-1 tables 1 to 5;
- `rule-exceptions.csv`: every exception.

They also check the cited standards:
- FED-STD-H28/21B MJ6.5x1 4h6h/4H5H, examples 1 and 2;
- ISO 965-2 M10 6H/6g;
- M48 6g;
- the 18 external classes of ISO 965-3.

The harness checks each data copy's size and hash. The remaining tests cover hostile input and sweeps.

Two pin tests are not ported:
- The catalogue tests in the pin's `tests/metric.rs` are deferred to A6, which builds the catalogue. They are replaced here by `series_counts` (40 coarse, 312 fine, 48 + 31 MJ).
- `every_prediction_is_checked` is dropped on purpose. It cross-checked the pin's coverage-out file across every family, which scx has no counterpart for. Every row of each data file is compared exactly here instead.

**Cost** (`instructions:u`, test profile, one pinned core, best of 3).

| Binary | Main | Branch |
|---|---|---|
| `scx-threads` tests | no such crate | 59.394G |

Of the branch total, 45.8G is `standing_of_the_rows` and 4.6G is `limits_file_every_row`. The diff touches only the new crate, the root `Cargo.toml`, `layers.txt`, `Cargo.lock` (the new package) and docs. No crate depends on `scx-threads`, so no other crate's tests or difftest group change.

**Ledger.** 107 rows are `ported` to `scx_threads::...`: all of `threads/types.rs` (14), `threads/metric.rs` (44) and `threads/metric/iso965.rs` (35), plus 14 `threads/num.rs` helpers. The rest of `num.rs` (`Decimal`, half-up, `format_g`, fractions, inch labels) stays not-ported for the families that use it.

**For A2 to A6.**
- Reuse `error.rs`: extend `Quantity`, `Sought` and `Broken`; don't add a second error type.
- Reuse `types::{Limits<D>, Inches, Microns, Provenance, RestsOn, Standing}`, the `num` helpers, the test-only `crate::oracle::{Row, Cell}`, and `tests/common` (`read_csv`, `compare`, `HOSTILE_*`).
- Add each new data copy to `tests/harness.rs` `DATA_FILES`.

**Open.**
- The `SCXT` record layout and declaration (A6).
- The link from the thread form to `scx_make::screw`.
- The catalogue tests (A6).

## LP2-A2 as built (12-03)

Builder LP2-A2, branch `lp2a2`. The second of A1 to A6 (PF97, #23155): the inch thread families in `scx-threads`, with the rest of the exact decimal helpers they need. Based on A1's crate; LP2-A3 (trapezoidal, Acme, buttress, knuckle) runs beside it.

**Modules.**
- `unified` (the federal handbook H28 (1969): UNC, UNF, UNEF, the eight constant-pitch series, the special threads UNS; classes 1A to 3B).
- `unj` (MIL-S-8879C: classes 3A and 3B, with the root radius).
- `sti` (MS33537E: tapped holes for helical coil inserts, inch with limits and metric with basic diameters).
- `num`: `Decimal` and `Rounding` (Python's `decimal`, exact within its 28 digits), the half-up and half-even roundings of `numlib`, `format_g`, `py_round_int`, `two_figures`, `half_up_repr`, and the inch size texts (`inch_fraction_label`, `inch_decimal_label`, `parse_fraction`, `fraction_name`). `Ratio` stays with the pipe and hose families.

**Idiom.**
- Total and typed as A1: `ThreadError` with `Quantity`, `Sought` and `Broken` extended (no second error type, no free text): 13 numbers for the exact arithmetic, 9 look-ups, 4 broken rules. The pin's `Invalid { why: text }` became `NotAThread { why: Broken }`, one variant per reason (`MinorDiametersCross`, `SmallestMinorNotPositive`, `ToleranceBelowAmountOff`, `MinorToleranceNotPositive`, and A1's `PitchTooCoarse`).
- Diameters and limits are `Inches` and `Limits<Inches>`, never bare numbers: `find(Inches, tpi)`, `limits(Inches, tpi, series, class, options)`. `types::KeptLimit<Q, D = f64>` gained the unit `D` (the default keeps the other families' use); UNJ and STI use `Inches`.
- `sti::Thread::basic` is infallible and returns `Basic::{Inch, Metric}` of `Dimensions<D>`, in place of the pin's unit tag over bare numbers; `find_metric` takes `Length`.
- `unified::Thread::from_designation` splits the text at its hyphens and asks for the thread the parts name (as the pin's UNJ parser does), in place of building the designation of every thread of the series and comparing: 487 designations in three spellings cost 0.92 G instructions that way and 0.05 G now. One shared `unified::parse_tpi`; the same accepted and refused texts (the designation must still equal one of the two canonical spellings, case aside).
- `det::powf` is `scx_num::fmath::powf`, as in A1; every row of the three limits files is still exact.
- The sign, the rounding of ties and the "kept as printed" cells follow the pin cell for cell (8 kept and 2 misprint cells in unified, 7 and 10 in UNJ, 7 in STI).

**Tests** (80 new, 144 in the crate, all pass). Data copies `limits-unified.csv`, `limits-unj.csv`, `limits-sti.csv` are in `tests/data/threads/all/` and in `DATA_FILES` (size and hash).
- Every row and every column of the three files: unified 2024 rows x 23 cells, UNJ 442 x 25, STI 104 x 19. The oracle modules (`unified/oracle.rs`, `unj/oracle.rs`, `sti/oracle.rs`, test-only) write the database's rows with A1's `Row` and `Cell`.
- By name: the kept and the misprint cells, the ties (47 three-place ties go to the even digit, 152 rows of the 38 threads table 2.21 leaves out are the construction's), table I of MIL-S-8879C and its one odd cell, the special and out-of-table threads against the database's script values, the refusals of A2's review findings, the ranges' bounds, hostile numbers and text to every public function, and the handbook's printed limits of 1/4-20 and 1/2-13 UNC written from H28 (not read from the file).
- Properties over the accepted range (`tests/properties.rs`, thinned grids of the pin's): sound limits, external fits internal, no jump for a tiny step in the diameter, tolerance grows with diameter and pitch, refused pairs stay refused.
- The pin's num unit tests for the new helpers (sign of zero, ties, the 28 digits of the context, repr ties, `format_g`).

Not ported from the pin's tests: the catalogue tests of the three families (A6, with the catalogue), `catalogue_dimensions` and `catalogue_pitch_places` of the oracles (A6), the pin's `properties.rs` tests that sweep every thread and class (the exact comparison with every row holds each row to the handbook; the grids of the beyond-the-tables ones are thinned), and `inch_limits_in_millimetres` (`to_mm_as_written` is compared on every row by the file tests).

**Cost** (`instructions:u`, test profile of the workspace, one pinned core, best of 3; main `47a0c7f02`).

| Binary | Main | Branch |
|---|---|---|
| `scx-threads` tests | 60.374 G | 62.446 G (+3.4%) |

The growth is the three new limits files (0.32 G with their sweeps), the unified and UNJ membership checks over a grid of 200 half-pitches (0.33 G), the sweeps and hostile inputs (0.7 G), the properties (0.24 G) and the ties and provenance counts that run every thread and class again (0.25 G). The whole-table sweeps are the costly part; each is an exact check the file comparison does not make. `standing_of_the_rows` (45.8 G) is still most of the binary.

The op against the pin (the same test of the pin, built at opt-level 2, so the same compiler settings as the workspace, one pinned core, best of 3): `limits_file_every_row` unified 255.8 M in the pin and 253.0 M here (0.99x), UNJ 55.0 M and 52.8 M (0.96x), STI 16.7 M and 14.5 M (0.87x). The algorithm is the pin's (exact `Decimal` arithmetic on 128-bit integers), so the ratio is 1.0 by construction; about 120 k instructions per row of the unified file. No other crate depends on `scx-threads` and no difftest group runs it, so no other binary and no refused case moves.

**Ledger.** 216 rows `ported` (87 unified, 50 UNJ, 41 STI, 38 num), two as replaced by typed accessors (`sti::Thread::unit`, ...); `unj::parse_tpi` is `unified::parse_tpi`.

**Open.** (1) The catalogue rows of the three families and their pitch places (A6). (2) The speed of `limits` itself: `Decimal::exact` goes through `py_round`, which is 128-bit division and a text parse per call; a table-driven path for the common rows is possible but is not needed for parity. (3) `Ratio` (pipe and hose, A4 to A5).
## LP2-A3 as built (12-03)

Builder LP2-A3, branch `lp2a3`, on the main of LP2-A1. The trapezoidal-form thread families of `scx-threads` (PF97, #23155): `trapezoidal` (Tr, ISO 2902 / 2903 / 2904), `acme` (Acme, Stub Acme, dairy sanitary fittings), `buttress` (inch ANSI B1.9 and metric DIN 513) and `knuckle` (Rd, DIN 405).

**Idiom.** One `ThreadError` for all four; `error.rs` grew only typed variants (`Quantity`: `ThreadsPerInch`, `R40Number`, `Deviation`, `MinorTolerance`; `Sought`: one per look-up; `Broken`: one per rule). Diameters and pitches are `Length` (trapezoidal, knuckle, metric buttress) or `Inches` (Acme, inch buttress), with `Limits<Inches>` for the inch families and `to_mm_as_written` for the database's millimetre columns. Four places where the pin's shape was not kept:
- `acme::Quantity::set` mutated the limits in place; `Limit::given` takes the limits and returns them with the one limit given.
- `acme::PrintedCell::value` parsed the printed text on every use and could fail; the number is stored beside the text and a test checks they agree.
- `knuckle::Class` is an empty enum, with a `limits` that cannot be called, kept in the pin for the shape of the other families; it is not ported. A knuckle thread has no class and no limits, as the module doc says.
- `buttress::Basic` held inches or millimetres by the thread's kind in one `f64` struct; it is `Basic<D>` (`Inches` or `Length`), and `Thread::basic` gives a `ThreadBasic` that names which.
The pin's `Wall` default (`Adequate`) is not a `Default`: callers say which wall. `Thread::tpi` of Acme is the whole `u16`; the float is `f64::from`.

**Minimum of num.** LP2-A2 ports the rest of the decimal and inch helpers. This row needed `half_up`/`r4`, `half_even`, `inch_fraction_label`, `inch_decimal_label` and `parse_fraction`, in a separate small commit. `half_even` is not the pin's `Decimal` path: it rounds to ten places with `py_round`, reads the shortest text of the result as digits, and rounds those to the places asked, a tie to the even digit, with the pin's 28-digit limit; its unit tests are the pin's (`0.21875`, `0.23125`, `1e26`, the sign of zero). A2's version of the same names should replace these on the merge, or stay if the tests pass on it.

**Tests** (84 new, 148 in the crate, all pass). Truth tests against the pin's database copies, added to `DATA_FILES` with their hashes:
- `limits-trapezoidal.csv`: all 520 rows, every column (520 x 13 cells);
- `limits-acme.csv`: all 386 rows, 20 columns each, the centralizing notes included;
- `limits-buttress.csv`: all 1428 rows, 21 columns each, notes included;
- `rule-predictions.csv`: all 291 rule predictions of ISO 2903 (153 pitch diameter, 138 Td3) beyond the tables, each given exactly by `pitch_tolerance_by_rule` and `bolt_minor_tolerance_by_rule` and refused by the table functions;
- `tables-all.csv` (already copied): every stored cell of the five ISO 2903 tables (66 deviations, 44 crest tolerances, 119 + 65 pitch diameter cells, 121 Td3) and the 8 kept values with `rule-exceptions.csv`, one for one;
- `threads-all.csv`: the 64 knuckle rows, all 27 columns (64 x 27), the 61 collected buttress pairs, and the rows' sizes against the size rule.
Also the standards' own values: the four rows of ISO/FDIS 2903-2 table 2 (class 7H), the ISO 2902 plan line for line (185 threads) as read by eye, the handbook's buttress worked example (2.080-4 class 2), the 7 kept and 1 misprint cells of table XIV by name, the 3 x 43 allowance bounds of table XII.5, and the R20 / R10 rules behind the buttress lists. Hostile input and sweeps for every public function, as in A1.

Not ported, on purpose, by A1's rule: the pin's catalogue tests (the Tr, Acme, Stub Acme, buttress and knuckle rows of `catalogue/threads.csv`) and the catalogue-dimension rounding in each family's oracle belong to LP2-A6. The knuckle family is checked against `threads-all.csv`, which holds the same 64 sizes with the same dimension columns (the catalogue holds 62 of them, `HELD_OUT_OF_THE_CATALOGUE` names the other two). `buttress::oracle::tpi_g` is `Tpi::label` (the pin's `format_g`, which A2 ports, gives the same text for the quarters).

**Cost** (`instructions:u`, test profile, one pinned core, best of 3, base of this branch `47a0c7f02`).

| Binary | Main | Branch |
|---|---|---|
| `scx-threads` tests | 59.393G | 63.187G (+3.79G, 84 new tests; `standing_of_the_rows` 45.8G unchanged) |

No crate depends on `scx-threads`, so no other crate's tests and no difftest group change; the diff touches only the crate, the ledger and this document. No built case of a kernel op, no refused case.

**Ledger.** 218 rows: 210 `ported` to `scx_threads::{trapezoidal,acme,buttress,knuckle}::...` (rule R8), 2 `replaced` (`acme::PrintedCell::value`, `buttress::in_order`), 6 `not-needed` (the empty knuckle `Class` and the `classes`/`limits` of a knuckle thread). The renamed ones name their target (`Pitch::from_length`, `Limit::given`, `Thread::diameter_mm` and `Thread::diameter` swapped for the whole and the length).

**Open.**
- The `SCXT` record and the catalogue (A6) take the families' `designation`, `basic` and `limits` as they stand.
- The custom trapezoidal thread (a later row of the thread family) calls `trapezoidal::crest_clearance`.
- Where the Acme and buttress `limits` take an `f64` threads per inch, a typed pitch would refuse the handbook's non-listed values earlier; the pin takes any value in range for Acme and refuses non-preferred ones for buttress, and both are kept.

## PF505 as built (12-03)

Builder PF505, branch `pf505`. A wrong answer: `fillet/l-prism-convex-edges` built valid but 0.0412 short of its closed form.

**Cause.** At each end of the L prism's sharp concave upright edge, the top (bottom) rounds on y = 3 and x = 3 met on their bisector plane x = y (`TurnKind::Mitre`): an ellipse, which gouges past the rolling ball by `(1 − π/4)(5/3 − π/2) r³` per corner (dA +0.030386 each). The ball's corner is a quarter horn torus (R = r = 1) about the concave edge's line, which the swept turn (row PT8b, `corner/swept.rs`) already builds, but only when asked: `TurnChoice` defaulted to `Mitre`, as the pin's does (`FilletSession::set_turns`; the pin's `classify_swept` runs only under `Swept`/`Auto`).

**Fix.** `TurnChoice::default()` is `Auto`: the swept turn where `swept::classify` passes (two equal constant ball rounds on one plane, square to a straight sharp side edge of the other convexity), else the mitre. This departs from the pin's default on purpose (truth over pin). Two cost guards:
- Auto's whole-blend mitre retry (on a `Defect`) runs only where a turn was routed swept (`Choice::swept`, set from the routes). A blend with no swept turn fails once, as on main.
- A turn so near straight that the torus's arc across it, `r sin(turn)`, is within the section tolerance (`xsect`, 2e-5 at the default resolution) is refused for the torus in `classify` (`SweptRefusal::NearStraight`, new). Its two meridians are one rib there (`InsertError::Rib`), so the build failed only after the whole blend, and the retry cost 4.47x on the near-straight concave replays. Measured boundary: the torus fails at 1.14e-3 degrees (arc 1.990e-5) and builds at 1.15e-3 (2.007e-5). Below it the mitre stands from the ball's corner by `m turn³ / 12`.

**Corners of the same kind** (two convex rounds across a concave sharp edge, or two concave rounds about a convex one), all on this one path, now the torus by default:
- `fillet/l-prism-convex-edges` (brep-bench): exact at 1e-9 (V 177.42388661871328, A 198.60735976900787; was 177.3827387166889 / 198.66813185602746).
- fillets `every-pocket-rim-edges-r2` and `every-pocket-floor-and-rim-edges-r2`: the pocket's four corners, V +0.658367 = 4 · 8 · (1 − π/4)(5/3 − π/2) over the pin's mitre (20911.749781 vs 20911.091414; 20994.522665 vs 20993.864298). The recorded hand truth is the mitre's, so these still pass against the pin within the corpus tolerance.
- blend_replay shallow concave-round plates (`blends_turn_round_a_corner_*`, concave round): the torus from 1.15e-3 degrees; the replay's truth for a concave round is now Pappus, `a turn x̄` (`x̄ = (10 − 3π)/(3(4 − π))`, the section's centroid), not the mitre's `2 m tan(turn/2)`.
- `separate_ends` post foot (concave foot rounds about the post's convex edge): `13000 + 20 A + (π/4)(5/3 − π/2)`.

**Tests.** New `tests/l_prism_turn.rs`: the default holds the L prism to the closed form at 1e-9 with two (1, 1) tori; the mitre asked gouges by exactly `2(1 − π/4)(5/3 − π/2)`. New `separate_ends::foot_rounds_swing_on_the_ball_round_the_post_by_default` and `near_straight::rounds_swing_on_the_ball_at_near_straight_concave_turns_by_default` (turns 1e-5, 1e-3, 1.14e-3, 1.15e-3 and 1e-2 degrees: volume to the torus's at 1e-11, torus present exactly where its arc exceeds 2e-5). Tests that port the pin's mitre truth now ask `TurnChoice::Mitre` explicitly: `foot_blends_keep_the_mitre_without_an_opening`, `rounds_and_chamfers_mitre_at_near_straight_turns`, the `#boss_mitre` replay, the difftest fillets with no `turn` key map to the default. Where the torus meets a round along their tangent seam, the face check may leave the pair undecided (`SsiRefused`); `separate_ends` now accepts that only for faces that share an edge, as `near_straight` already did. No test removed.

**Cost** (`instructions:u`, release, one pinned core; main `09ba07a09`, branch `4375a2080`; `case-cost.sh` over fillets, booleans and blend_replay, 953 cases: total ratio 1.000):

| Case | Main | Pin op | Branch | |
|---|---|---|---|---|
| `fillet/l-prism-convex-edges` (brep-bench) | wrong (mitre) | 4.813G (mitre) | 0.048G op, exact | 0.01x pin |
| fillets `every-pocket-rim-edges-r2` | 0.030G | 0.313G | 0.049G (op 0.045G) | 0.14x pin; 1.62x main |
| fillets `every-pocket-floor-and-rim-edges-r2` | 0.048G | 0.614G | 0.067G (op 0.063G) | 0.10x pin; 1.39x main |
| blend_replay near-straight concave rounds (k 1e-5, 5e-5) | 0.114G | (replay) | 0.114G | main's cost (was 4.47x before `NearStraight`) |
| every other case of the three corpora | | | within 0.5% of main | no refused case rose |

The L prism's op is measured with `bbench` (pin `5ef0aba802`), side-channel only: the run with volume and area skipped, less the run that also skips the blend, on each side. The pocket cases' pin op is `pin-cost.sh` at pin `4b559ca428` (the recorder with the row removed, less the run with it recorded); their scx op there is an upper bound that includes the contract check and volume. The two pocket cases rise over main because they now build four tori; both stay far under the pin's op.

`scx-blend` test binaries (release, one pinned core, main vs branch): 64 of 66 within 0.25% of main; `separate_ends` 4.558G to 4.829G (1.06x, the new post-foot torus test); `near_straight` 60.850G to about 90.5G (1.49x: the new default-turn test, 29.6G over five turns, each checked for crossing faces); `l_prism_turn` new, 5.868G. No existing test's cost rose.

**Ledger.** `classify_swept` and `FilletSession::set_turns` notes: scx's default is Auto (the pin's Mitre).

**Open.** (1) `every-pocket-rim-edges-r5-as-deep-as-pocket` keeps the mitre (V 20415.560239, cost unchanged): its rim rounds reach the pocket floor, so the turn does not take the torus; the torus would add about 4 · 125 · (1 − π/4)(5/3 − π/2) = 10.29. Not yet found why. (2) The fillets corpus's hand truths for the pocket r2 cases are the mitre's; they should be re-derived with the torus.

## LP2-B2 as built (12-03)

Builder LP2-B2, branch `lp2b2` (on main 75baf685). Ledger group LP2 "B", second half: the pin's `faceted_exchange` `mend`, the rest of `mesh` (weld, tubes, shells and measures) and `difference`, plus `solidcore_record::facets::components` and `solidcore_ops::faceted_exchange::component_shells` (both ledger-unmapped until now; mapped here).

**Built** (`scx-interchange`): `mesh` completed, `difference` and `mend` new, `facets` new (the pin's record `facets::components` and ops `component_shells`, which only read facets and `faces`, so they sit with them rather than in a record or ops crate). `MeshRefusal {Invalid, Limit, NoPath, TooFewSides, Radius}` is the crate's mesh refusal. **Caller wired:** `scx_tess::mesh::Mesh::faceted` (the pin's `solidcore_tess::Mesh::faceted`), positions and triangles as an interchange `Mesh`; `scx-tess` now depends on `scx-interchange` (above it in layers.txt).

**Deviations (truth over pin).** None raises a tolerance.
- No out-params or setters: `weld`, `inside_out`, `mapped` give a new mesh; `orient` and `remove_slivers` give the triangles they keep; mend's working triangles and their parts are one private `Sheet` whose steps (`weld_open`, `split_at_corners`, `mend`) change it in place, while `flatten` and `turned_outward` give new triangles (the pin threads three `&mut Vec`s).
- `Mesh::tube`/`hollow_tube` refuse a path, radius or side count they cannot mesh (`NoPath`, `Radius`, `TooFewSides`) where the pin gives an empty mesh or `None`; the round's corners are `decode::even_turns` (one `fmath::sin_cos`, rotation reseeded every 16), not a sine and cosine per corner.
- `push_face`, `append` and `solids` refuse `Limit` past `u32` corners (the pin wraps the index).
- Corners `Point3`, bounds `Extent3d`; mend's `sub`/`dot`/`cross` are scx's operators; `exactly_welded` is folded into `islands` (each piece welded as it is gathered); `winding_number` is a private copy in `mend` (`fmath::atan2`), the pin's `mesh_reduce` row left to its own group.
- Every map is the crate's fixed-hasher `Map`/`Set`; the pin sorts wherever iteration order reaches the result, and those sorts are kept.
No Owed tag: every fn is ported at logic level or replaced by an scx primitive.

**Tests.** All 21 pin tests ported under the same names (13 mend, 3 mesh, 1 difference, and 2 record `facets` plus 2 ops `faceted_exchange` tests in `facets`), truths re-derived by hand: box volumes width x depth x height (1.5e6 for the 100 and 50 blocks face to face, 24 - 4 triangles once the shared face goes; 2e6 for two edge-touching boxes as 24 triangles over 16 corners; the L of `a_cavity_belongs_...` (100 x 40 + 40 x 60) x 100 less the cavity 1000 plus the turned box 1000), the flattened square 10,000 less the 40 x 50 hole, the tube's section area `n r^2 sin(2 pi / n) / 2`. Added: `a_solid_apart_leaves_the_boundary_unchanged_and_one_overlapping_cuts_it` (tetra shifted 0.5 leaves 7/48), `orient_turns_a_closed_sheet_outwards_and_slivers_go`, `the_middle_of_a_closed_tube_is_halfway_along_it`, weld and tube refusals in the pin tests' bodies, and `scx-tess` `the_faceted_mesh_is_the_positions_and_triangles_alone` (legs 2 and 3: area 3). No test removed.

**Cost** (`instructions:u` on one pinned P-core, release, best of 3; side-channel bench crates outside the repo, each built against its own tree; 1000 calls less the same loop with the call skipped, per call):

| Op | Pin | scx | |
|---|---|---|---|
| `weld` (a box as 12 loose triangles, 36 corners) | 41,849 | 27,022 | 0.65x |
| `Mesh::tube` (3 legs, 2 bends, 16 sides) | 11,979 | 9,517 | 0.79x |
| `join` (two boxes face to face) | 531,865 | 346,320 | 0.65x |
| `join` (four boxes in a ring, four faces at one edge) | 1,006,026 | 668,680 | 0.66x |
| `join` (one box inside out) | 162,522 | 107,970 | 0.66x |
| `subtract` (box less an overlapping box) | 153,024 | 153,046 | 1.00x |
| `outward` (box with a cavity) | 169,656 | 110,220 | 0.65x |

The `join`/`weld` gain is the fixed hasher against the pin's SipHash `HashMap`. Pin tests (each less the empty-filter run of its own binary): mend tests 0.62x to 0.72x of the pin each (e.g. `a_solid_that_touches_itself_along_an_edge_is_closed` 2,059,911 to 1,363,736; `solids_that_touch_along_an_edge_...` 1,598,828 to 1,022,236), but `faces_that_lie_on_each_other_in_part_lose_what_they_share` 157,583 to 170,525 (1.08x; `flatten` now copies the corners it extends rather than pushing onto the caller's); `a_budget_refusal_is_not_an_empty_solid` 66,110 to 67,754 (1.02x); the mesh tests are extended here (refusals, a second bend), so not like for like. No case refuses where main built: the only new caller is `Mesh::faceted`, which cannot refuse.

**Ledger.** 85 rows of `pin_fn_ledger.tsv` moved to `ported` (82) or `replaced` (mend's `sub`, `dot`, `cross`), target `scx_interchange::<module>::...` (`scx_tess::mesh::Mesh::faceted` for the tess row), basis JUDGED, rule LP2; `pin-ledger --check` passes.

**Open.** (1) `mesh_reduce::volume::{winding_number, Volume}` stay unmapped (another group's). (2) The interchange reader that calls `join`, `outward`, `subtract` and `component_shells` is not in scx; those callers wait for it.

## LP2-B1 as built (12-03)

Builder LP2-B1, branch `lp2b1`. Ledger group LP2 "B" (interchange (IFC) source-facet geometry), first half: the pin's `faceted_exchange` `decode_geometry`, `geometry`, `sweep`, `boundary`, `faces` and `triangulate`, plus the parts of `mesh::Mesh` the profile extrusion reads.

**Crate.** New `scx-interchange`, in layers.txt right after `scx-algo`, depending on `scx-num` and `scx-algo` only. Not `scx-mesh`: this code is number-level geometry over points, rings and facets (no Brep, no topology), and its pin callers (the tessellator's `Mesh::faceted`, then ops) map to `scx-tess` and up, and `scx-tess` sits below `scx-mesh`, so placing it in `scx-mesh` would invert the layers when the caller is wired. Modules: `decode`, `geometry`, `extrusion` (the pin's `geometry::ProfileExtrusion`), `sweep`, `boundary`, `faces`, `triangulate`, `mesh` (partial), `error`.

**Deviations (truth over pin).** Each replaces a default that hid a bad input with a typed refusal; none raises a tolerance.
- `SweepRefusal::NoDirection`: a sweep direction with no finite length above `1e-12` (the pin divides by `1e-12`, a sweep vector up to 1e12 times too long, or measures no volume). `SweepRefusal::EmptyProfile` for bounds with no finite corner.
- `DecodeRefusal::{NoDirection, ReferenceAlongAxis}`: a given axis of no length, or a reference along it, where the pin swaps in a coordinate axis; an omitted one still takes the interchange default (global Z, then X).
- `DecodeRefusal::{TooFewSides, NotFinite}`: circles and arcs in under three sides, or at a non-finite angle (the pin returns no points); a mapped axis of zero length (the pin keeps it unscaled).
- `DecodeRefusal::Sheared`: a map that shears a sweep, by name.
- Three points make a polyline only when `circumcentre_2d` finds them exactly collinear (the pin cuts at a cross product of `1e-12`, so a very flat arc was a chord).
- A half space keeps a unit inward normal (the pin keeps the file's length, which skews its square-to-prism test); `bounded_prism` returns `PrismEnd::{Trimmed, NeedsClip}`, not a `bool`.
- Straightness is `Option<Sense>`, arc direction a `Sense`; bounds are `Extent3d`; `relative`, `extent`, `union_bounds` and the sweep's vector helpers are scx's `Point3`/`Vec3`/`Extent3d` operations.
No Owed tag: every fn is ported at logic level or replaced by an scx primitive.

**Tests.** All 14 pin tests ported under the same names, truths re-derived by hand (e.g. the nested frame's point (3, 2, 4) lands at (9, 15, 48), depth 4 x 5 = 20; the oblique sweep's bounds [94, 200, 292]-[100, 216, 300] and volume (60 - 6) x 8 = 432). Added: `a_sweep_with_no_direction_is_refused`, `a_box_is_found_from_its_eight_corners`, `bad_directions_and_too_few_sides_are_refused_not_defaulted`, `an_opening_a_hair_inside_its_host_reaches_out_past_the_face`, and three for `faces` (the pin has none): `a_flat_band_becomes_one_polygon_with_its_hole`, `a_cube_of_twelve_facets_has_six_square_faces`, `bad_precision_and_coordinates_are_refused_and_bad_indices_dropped`, and `turned_samples_stay_within_a_few_ulps_of_the_exact_angle`. 23 tests, all pass. No test removed.

**Cost** (`instructions:u`, release, one pinned P-core, best of 3, each test less the empty-filter run of its own binary; pin `08ddd4cd09` kernel lib tests vs branch `scx-interchange` tests):

Op alone (a loop of 1000 calls less the same loop with the call skipped, per call; side-channel bench crates outside the repo, each built against its own tree):

| Op | Pin | scx | |
|---|---|---|---|
| `spatial_arc_through` (half circle, 20 sides: 11 points) | 2,976 | 3,276 | 1.10x pin |
| `ProfileExtrusion::to_mesh` (the L outline with a hole) | 17,544 | 17,505 | 1.00x |
| `triangulate` (a 64-gon of radius 1000 round a square hole) | 203,916 | 204,167 | 1.00x |

The pin samples every point with the platform's `sincos` (libm, not the same on every platform); scx must use the deterministic `fmath`, which costs more per call (sampling each point with `fmath::sin_cos` was 6,591, 2.2x the pin). So evenly spaced samples (`decode::even_turns`, used by `CurvePlane::arc` and `circle_ring`) take one `fmath::sin_cos` for the step and turn each sample from the one before, in a fixed order of operations, reseeding every 16th from the exact offset turning the start (angle addition, so a large start angle is not rounded together with its offset). Deterministic; `turned_samples_stay_within_a_few_ulps_of_the_exact_angle` holds every sample within 8 ulps (worst seen 6.5) of the angle-addition truth across starts up to 7.5e4, spans of both signs and 2 to 1000 steps. The 10% left on this 11-point arc is three fixed `fmath` calls (start, step, plus the two `atan2`s both sides make); longer arcs gain. Measured on the final tip, after merging main.

Pin tests (each less the cheapest, `placement_composes_and_transforms`, in its own binary, since the pin's binary has thousands of tests and an empty filter is not a fair zero):

| Test | Pin | scx | |
|---|---|---|---|
| `an_extrusion_with_a_hole_meshes_to_its_own_volume` | 458,918 | 161,906 | 0.35x |
| `a_face_with_corners_that_are_not_numbers_does_not_panic` | 68,093,160 | 70,422,363 | 1.03x |
| `touching_edges_and_transitive_corners_are_not_independent` | 136,832 | 86,236 | 0.63x |
| `a_face_with_aligned_corners_and_holes_is_cut_into_its_own_area` | 76,296 | 59,592 | 0.78x |
| `a_tilted_face_with_a_hole_keeps_its_points_and_area` | 16,951 | 17,717 | 1.05x |
| `a_spatial_arc_keeps_its_plane_and_chooses_the_side_through_the_middle_point` | 3,644 | 6,788 | see the op above |

The other pin tests are under 13,000 instructions on both sides, or were extended here (the sweep tests), so are not like for like. `scx-interchange` test binary, whole: 93.9M to 97.4M on the branch (new crate; no main side), 21.1M of it the even-turn accuracy test.

The crate is new, so there is no main-side binary; no other crate's code changed. No case refuses where main built: nothing calls the crate yet.

**Ledger.** 93 rows of `pin_fn_ledger.tsv` moved to `ported`/`replaced`, target `scx_interchange::<module>::...`, basis JUDGED, rule LP2.

**Open.** (1) LP2-B2: `mend`, the rest of `mesh` (weld, tubes, shells) and `difference`. (2) `faces::component_shells` is ledger-unmapped, outside group B, not ported. (3) No caller is wired yet: the interchange reader that feeds these services is not in scx.

## PF102 as built (12-02)

Builder PF102 (PF67b), branch `pf102` (on main d3f938df3, pin 5e7018e9bd). Scope: the pin's #17346 `TightCorner` bridge (`blend_corner/tight_corner.rs`), the corner left open by PF67's #24283. A round of radius `R` runs along a chain whose middle is the arc of a corner cylinder `Cr` of radius `r < R`, between two plane walls square to a plane base. The ball cannot turn about `Cr`. The pin bridges the arc with one exact rational patch.

**Built** (`scx-blend` `tight.rs` new, `plan.rs`, `leave.rs`, `corner.rs`, `insert.rs`):
- `tight::Tight` holds the corner's closed form: up `n_F`, axis point `O`, wall normals `n_i`, `r`, `R`. It gives `V_i = O - r n_i`, `V0 = O - (r/c) b`, the pole `P = O + ((R - r)/c) b` and `U_i = V_i + R n_F`. Here `c = |n1 + n2| / 2` and `b` is the bisector. Seams are the quarter ellipses `[U_i, V_i, P]`, weights `[1, 1/sqrt 2, 1]`. The top arc is `[U1, V0 + R n_F, U2]`, weights `[1, c, 1]`. The patch is the 3x3 rational biquadratic with weights `wu[i] wv[j]`. It follows the pin's `TightCornerSpec`, its guards and constants (`MIN_HALF_TURN_COS`, `ORTHO_TOL`, the 3-plane determinant bound).
- `tight::bridge_at` is the pin's `detect_bridge_for_solver`, read off the body:
  - the arc is a circle edge between a plane and a cylinder of its radius, square to the plane, with `r < R`;
  - at each end, one flank (a line between the base and a plane wall square to it) and one upright (a line between the wall and `Cr`, along `n_F`, longer than `R`);
  - each wall touches `Cr` on the ball's side, and the arc is the minor one;
  - room: the base's setback is inside both flanks, and the pole `P` is strictly inside the base face (`Face::contains_uv`, as the pin's strict `contact_in_face`).

  Every guard fails closed on NaN.
- **Plan** (`plan::bridges_in`). Before the chain walk, each asked arc is tested. It must be asked as `Size::Radius` with `Section::Circle`, be linked at both ends to its flanks, and pass `bridge_at`. Its links are then dropped and the arc is marked placed. Each flank chain ends at the arc's vertex as `CornerKind::Bridge`. This deviates from the brief's "hook on TooTight": the predicate is the same, but it is decided from the body before any march. So it is deterministic, and the march that would refuse is never run. The flank runs' leaves are not looked for at a bridged end. There the wall rail is tangent to `Cr` along the upright, and `leaves_in` would report `NoCrossing`.
- **Corner** (`tight::solve`, routed `CornerEvent::Bridge` once per bridge):
  - each flank's rails are trimmed (`corner::trim_rail`, now `pub(crate)`) at the plane through `V_i` and `P`, square to the base;
  - the flank face ends `FaceEnd::Rounded`;
  - the patch is a `CornerFace` with the two seams as ribs, one `Contact` on `Cr` (the top arc), and `pole` at `P`.
- **Insert.** `vertex_at` treats a bridge's two vertices as one, since the patch's points sit at both. Before the contact gaps close, the arc's uses leave the loops of the base and of `Cr`. The base then closes at `P` between the flanks' rails, and `Cr` takes the contact. The arc edge is removed.

No Sampled code, no Owed tag, no tolerance raised.

**Moved:**
- `t_blend_replay`:
  - `fillets/17346-pocket-floor-round-r4-over-r2-corners`, `-r5-` and `fillets/17346-convex-box-top-round-r5-over-r2-corners` go from refused `plan_trace_trace_too_tight` to built truth. These are the pin's closed-form volumes at 1e-9.
  - Every other blend_replay line is unchanged, and the fillets count file is unchanged.
- `scx-blend` `spindle_round`: `past_the_earlier_radius_is_refused` (BL55: a 3.5 round past the r3 cylinder refused, fits 3) is replaced on purpose by `past_the_earlier_radius_bridges_the_corner`. That body is the same bridge, an r3 cylinder between two plane walls on a plane end. It now builds at R 3.5 and 5, at 1e-9 of the closed form `before - (50 - 2R) A(R) - (R/3)(R^2 - A(3))`, which is continuous with the spindle at `R = 3`. The old test held the refusal that the pin's #17346 removed.

**Tests** (`tight.rs`):
- `right_angle_points`: the 17346 points.
- `seams_arc_and_patch_are_exact`: the seams, the arc and the patch at several turns, `r` and `R`. Every evaluated point is on its cylinder, plane or ball, to 1e-12.
- `closed_form_volumes`: the pin's `corner_volume_delta` and `patch_volume_delta`. The 17346 values are `4(12 + pi)/3` and `5(21 + pi)/3`, and `patch_volume` is checked by a Gauss-Legendre divergence integral over the patch.

**Ledger.** 41 rows added for `tight_corner.rs` (rule `PF102`): 17 ported, 2 partial, 22 replaced. The partial rows:
- `classify_base_quadric`: plane bases only. The pin also takes other quadric bases, and none is in the corpus.
- `contact_in_face`: only `P` in the base is classified. `U_i` on the wall and the arc's mid on `Cr` follow from the upright being longer than `R`.

The replaced rows are the pin's solver and join plumbing (`set_bridge_join_vertices`, `build_bridge_join_edge`, the pcurve lifts, `from_stored`, orientation flips). scx does that work through the generic corner insert.

**Open.**
1. Non-plane bases (the pin's quadric `classify_base_quadric`): not in the corpus.
2. Chamfers and variable or conic sections are not bridged. The pin's `circular_constant_radius` also takes only these.
3. The pin's `17346-drafted-wall-near-miss-r5-over-r2-refused` is still not a case: scx does not draft an extrude.

**Cost.** `perf stat -e instructions:u`, one pinned core. Measured on the branch merged with main 09ba07a09, against main 09ba07a09; pin ops at 5ef0aba802.
- **Built cases, op only, best of 3.** The scx op is the run that builds the last round and skips the checks and volume, minus the run that skips that round too (local-only env switch in `t_blend_replay`'s `blend`). The pin op comes from an uncommitted probe that builds the same bodies through the pin's `solidcore-ops` and runs the R round, or skips it.

  | case | pin op | scx op | ratio |
  |---|---|---|---|
  | pocket r4 | 0.389e9 | 0.572e9 | 1.47 |
  | pocket r5 | 0.393e9 | 0.554e9 | 1.41 |
  | convex box r5 | 1.900e9 | 0.977e9 | 0.51 |

  The probe's volumes match the truths (14,139.952832593157; 14,204.941040741447; 15,341.17978805815). These replace an earlier table (0.49 / 0.46 / 0.15) whose scx side was mismeasured. With the branch merged onto main commits from its base d3f938df3 to 09ba07a09, the scx op is flat to 0.1%: the cost is the branch's own, not a later main change (PF511, closed).
- **Refused cases, one run per case** (the 25 `blend_replay` and 8 `fillets` cases recorded `refused`): all within 0.5% of main. The largest is `tangent_rollover` 3_1_2.5 +0.38% (+35e3); every other one is within ±0.32%. The added work is `bridges_in`'s check of each asked edge before the walk, a circle and radius test that stops at the first failed check.
- **Corpus totals:** `fillets_corpus_progress` 3233.877e9 to 3233.518e9 (−0.01%). `blend_replay_progress` 215.747e9 to 218.791e9 (+1.41%): all +3.04e9 is the three 17346 cases now building (pocket r4 0.036 to 0.844e9, pocket r5 0.036 to 0.822e9, box r5 0.049 to 1.502e9, each with its checks and volume).
- **`scx-blend` test binaries:** all within ±0.10%, except two:
  - `spindle_round` +1.23%: the refusal test now builds R 3.5 and 5 with their volumes.
  - the lib unit tests +45e6 (+19%): the new `tight.rs` tests.

**Open (cost).** The pocket rounds cost 1.41–1.47x the pin's op. The profile puts most of it in the flanks' net evaluation (`scx_num::interval::product` alone 35%, with interval `blend_about` and the `Ser` products), not the closed-form bridge. It is inside the guard, so no perf row is open for it.

## LP1-NG1 as built (12-03)

**Scope.** The pin's blend seam turn (`blend/chain_seams.rs`, 14 rows) and seam pieces off short rim pieces (`blend/seam_pieces.rs`, 4 rows): PF83 #24721, #24940, #24959 and PF68 #24554, #20872. WIP: tests only, no library change.

**Found.** scx needs no seam turn for a chain beside a cylinder's seam. A hole through a pin (plate 40 x 40 x 10, pin r 3 along -Y, hole r 1) blends its opening to the same volume and face count wherever the pin's seam lies outside the opening: the seam at 35.12 degrees against the twin with the seam opposite, rounded r 0.6 (hole 0.5 off the axis, 16545.830181382) and chamfered 0.3 (hole 1 off, 16547.233805908); a hole on the axis rounded r 0.5 at seams -90 and 56 to 68, 112 to 124 when probed (16546.148416839). The pin turned only on a failure (#24940) and put the seam back after; scx never fails there, so the ten turn rows are replaced.

**Tests.** New `scx-blend/tests/seam_band.rs`: `round_beside_the_seam_equals_twin`, `chamfer_beside_the_seam_equals_twin`, `centred_sweep_equals_twin` (two builds each, the seam beside the opening and the twin: volume at rel 1e-9 and face count; the probe checked every build a solid with no clashes, left out of the tests for cost). The pin's `a_swept_cut_rounds_at_the_cylinder_seam` (#24782, open round pre-turn) is not yet ported.

**Left.**
- #24554 short seam pieces: where the seam cuts the opening near its side, the chain is split into short pieces and the blend fails (seam 60.0001 and 99.594: `Loop` on the pin face; 60.001 and 99.593: `Trace Folds`; at 60.01 the boolean itself fails with `StepControl`). Porting the pin's turn-and-join needs `scx_brep::seam::turn_seam` to carry a seam whose vertices split another face's chain (it refuses `SeamShape` now) and to join the pieces after (`Draft::join_edges_at`). Rows `chain_off_short_seam_pieces`, `short_seam_piece_faces`, `no_longer_than`, `turned_about_axis`, `spline_seam_in_gap`, `widest_gap_middle`, `pcurve_u`, `step_arc` stay not-ported.
- The notch cases #19689 (half torus, every gap 9e-5 to 2.33), 23648 (frustum) and 19679 (sphere) are refused first by `ViaSetback { event: Turn(Mitre), why: NotPlanar }` at the notch corner, independent of the seam (BL60 corner gap); their truths (7.4117001 to 7.4141868; 29.8314709 ± 1e-4) wait on that. The fillets harness skips `boolean_tagged` inputs, so 19691, 23648, 19679, 19684 are uncounted there.
- #24959 (an untouched lamina edge of an open sheet skips the boundary tests): not probed.
- #20872: replaced by scx's design. NURBS evaluation past the domain gives the end piece's polynomial and the variable-law trace runs on with `law_held`, so the run-on is C-infinity natively.
- PF520: a hole 1 off the axis rounded r 0.4 fails `RailOff` (edge 21, reach 8.9e-6, `at_least: None`) at seams -110.905 and -111.5 only, building 16547.377661362 at the seams around them.
- PF521: a hole 0.5 off the axis chamfered 0.8 fails at every seam (`Trace Stalled` or `Rail Order` on edge 21, t about 6.17): not seam-related.

**Cost.** No library change, so built and refused cases are as on main (fillets and blend_replay difftests run on the merged tip). New test binary `seam_band`: 426G instructions:u, 15 s wall in the dev profile, six blends. Each blend of the opening costs about 4.3 s, most of it interval-series work on the round over the cylinder-cylinder rail (`scx_num::interval` multiply, `scx_nurbs::eval_over`, `blend::net::ser`); the full check and contract (about 3.5 s and 2.2 s each) are left out of the tests for that reason.


## LP1a as built (2026-12-03)

Builder LP1a, branch `lp1a`, off main `87dbfce4` (LP1-map). The pin's foot blend (#15129, FB-a) with FB-b's Newton feet, in `scx-weld` `foot.rs`. PF110's foot blend part (#25235) is folded in here.

**What.** `bead` keeps its exact sweep for a line between two planes (the pin's `straight_between_planes`). Any other joint goes to `foot::bead_along`, the pin's general foot blend in scx's idiom:
- the joint is read as it is (`scx_curve::Curve`), with no B-spline leader;
- each support's toe is a Newton foot (`newton`, `Joint::foot`) in the plane square to the joint at the station, seeded from the last toe;
- the corner is checked inside at 9 inner stations (`inside_corner`), and every toe is checked on its face's trim (`toe_off_face`);
- the sagitta is checked at 32 or more stations against the pin's `station_bound` (concave: the sagitta bound with `arc_unproved`'s gate; overhang: the pin's `overhang_bound`). It is refused `BeadCutsFace` with the fit, as on the straight path;
- the section rows are fitted by doubling the stations, up to 9 rounds, until the net is within FIT (0.01 mm) at the midpoints. `net_through_rows` is the pin's homogeneous cubic columns: v degree 1 for the chord, two rational quadratic pieces for an arc (`BeadArc`);
- a closed joint is cut into 4 segments;
- the rungs between segments are exact on a plane and chord-length cubics through the toes on a curved face;
- one solid is made by `scx_make::spline_body`.

**Sampled.** The net, the toes' curves and the rungs on a curved face are pin math within FIT at samples, not proved. Their edges carry `Recorded { FIT, Sampled { owed: FootNet } }` (Owed 50, `foot::built`, the only FootNet site). `SplineEdge` gained `accuracy`, so `spline_body` writes a fitted edge's pcurve within that accuracy, not the zone. Without it, the toe cubic on the rod (6.4e-4 off the cylinder) was refused `OffSurface`. The pin's proofs (`prove_feet`, Krawczyk boxes in `piece_foot`, `proved_station`, `sagitta_within`) are what FootNet owes.

**PF110 #25235.** It has two parts:
- One face construction for strips and loops: the pin moved `strip_face` onto `face_over_uv_loop`. scx's strip faces on the supports are `spline_body`'s fitted loops, the one face construction for every bead face, so there is no second construction. Ledger: `strip_face` is replaced by `scx_make::spline_body`. `face_over_uv_loop`'s cliff-overflow use stays partial under PF110.
- A sagitta fit named only where the spans hold their shaped ends (`ends_fit`): scx has square ends only, so `ends_fit` is `Ok` and the fit is named over the whole joint, as the pin does for square ends. `ends_fit` comes with spans and shaped ends (FB-c).

**Refusals.** All are typed:
- `NoToe` and `ToeOffFace` (refused);
- `ArcOnSupport`, `FootNotConverged`, `NetPastCap` (unsupported), and `CurvedJoint`, now only for legs that are not two distances;
- `Station` and `Net` (defects).

**Tests and truths.** In `scx-weld` `tests/bead.rs`, a rod (r 10) standing on a plate, the bead along the circle where they meet, legs 3 on the plate and 4 up the rod:
- `rod_bead_is_the_section_turned_about_the_axis`: flat, convex 0.5 and concave 0.5. The truth is Pappus on the section (triangle plus or minus the circular segment, its centroid's turn). Misses are 1.3e-4, 1.1e-4 and 1.7e-4 relative, held at 5e-4. The body is a valid solid: 4 crown faces, plane and cylinder sides, no ends. The pin builds the same three to 8.7e-6, 4.5e-7 and 7.1e-7 of the truth. Its chord and arc nets are certified from the proved feet's series (`chord_net`, `arc_net`), while scx's net is the sampled `net_through_rows` within FIT. The gap is what FootNet owes, inside the recorded accuracy (FIT, 0.01 mm).
- `rod_bead_sagitta_past_its_bound_names_the_fit`: convex and concave past the bound 2.5/3 = (c/2) tan(atan(3/4)/2) are refused `BeadCutsFace` with that fit.
- `rod_bead_takes_two_distances`: an angle leg is `CurvedJoint`; a leg of 25 up the rod is `NoToe` or `ToeOffFace`.
- `curved_joint_is_unsupported` (it proved a circle edge was refused `CurvedJoint`) is renamed `outside_curved_joint_is_refused` on purpose. The half disc's rim is an outside corner, now refused `NotInsideCorner`, as the pin refuses it.

**Ledger.** About 39 `foot_blend` rows were set ported, replaced or partial, with targets in `scx_weld::foot` and rule LP1a:
- `piece_foot`, `proved_station` and `whole_segment` are partial: their Newton foot is ported, their proofs are not;
- `overhang_bound` (judged dead code) is ported: the pin's `station_bound` calls it.

**Not ported.** These remain for the coordinator:
- the proofs (FB-b's Krawczyk part, owed by FootNet);
- spans, shaped ends, ramps and `ends_fit` (FB-c);
- two parts and two bodies (#15130);
- the pin's `toes_held` strips on curved faces beyond the rungs.

**Cost.** `instructions:u`, release, one pinned core, best of 3. Main is `87dbfce4`. The pin is `08ddd4cd09`, run through `solidcore_ops::foot_blend_body` (its `finish` check included). The scx op is `scx_weld::bead`. Op only means the run with the op minus the same run with the op skipped. The body set-up is in both runs; no volume or check is in either.

| Case | Main | Pin op | Branch op | |
|---|---|---|---|---|
| rod on plate, flat | refused (`CurvedJoint`, ~0) | 16.170G | 0.336G built | 0.02x pin |
| rod on plate, convex 0.5 | refused (~0) | 11.081G | 2.065G built | 0.19x pin |
| rod on plate, concave 0.5 | refused (~0) | 11.096G | 2.088G built | 0.19x pin |
| rod, distance and angle | ~0 refused | n/a | ~0 refused (`CurvedJoint`) | main's cost |
| half disc rim (outside) | ~0 refused (`CurvedJoint`) | 36.3k refused | 3.8k refused (`NotInsideCorner`) | 0.10x pin; +0.3% of the run |

The rim now refuses for its true reason after `inside_corner` reads 9 stations. That is 3.8k instructions over main, a tenth of the pin's refusal.

Test binaries and the difftest group, main to branch:
- `scx-weld`: `beads`, `symbol` and the lib are within +0.15%. `bead` is 82.6M on main and 81.7M on the branch without its new rod tests. The rod tests add 11.6G: three built bodies with their check and volume at 1e-10.
- `scx-make`: `spline_body` and the lib are within +0.005%.
- `scx-gears`: `shaft_spline`, `toothed` and the lib are within 0.001%.
- difftest `t_step_replay`: 562.573G to 562.573G (+0.00003%).


## LP1-NG5 as built (12-03)

**Scope.** The pin's group NG5 (#23151), 8 ledger rows: near-tangent rounds that meet at a slight angle, with the corner trims proved rather than sampled. The pin has two parts. `section_mitre` (`meet`, `refused`, `upright_round`, `section_pair`, `section_mitre_curve`) builds the mitre exactly, from the two rounds' circular sections. `proved_trim` (`proved_trim_gap`, `held_in_domain`, `lifted_trim`) proves the mitre's trims on both rounds.

**Built.** The section mitre is in `scx-blend` `turn.rs`, tried first in `net_mitre` as the pin orders it.
- `section_pair` is the gate. Both faces must be procedural blends of one constant circular size `r` (`circle_radius`, the pin's `upright_round`) over a shared plane support. It gives the plane normal (pointing toward the side point) and each rail's side. The pin's further demand for an upright wall is dropped. The equations below need only the shared plane.
- `Sections::meet` is the pin's `meet`. On a shared plane, both balls' circles reach the same height `r (1 - cos θ)` at the same angle, so the station at θ is where `rail_i(t_i) + ρ side_i (n × T_i)` agree in the plane, with `ρ = r sin θ`. It is solved by Newton in (t1, t2) by Cramer with `n`. It settles when the gap is within 1e-12 of the size, and returns `None` where the rails run parallel (det within 1e-12 of `|dp||dq|`).
- `section_mitre` builds the curve.
  - The θ end comes from the side point's height over the crossing.
  - It takes 8 to 256 stations, doubling, uniform in θ. The even stations are interpolated by a cubic (`rib_march::cubic`). The odd ones must lie within a quarter of the tolerance.
  - Both pcurves are then fitted and certified by `scx_surface::fit_pcurve::fit_pcurve` within the resolution's approximation.
  - The mitre is Certified (`sampled: None`). No Owed tag is used.
- `SectionMiss` (`NoEnds`, `NoStation`, `NotProved`) is the pin's `refused`, typed. Where the pin refuses, scx falls through to its trace and then its march (`traced_or_marched`): truth over pin.
- `proved_trim` is replaced. `fit_pcurve` already proves a pcurve span by span on its surface, with its domain held, which is the pin's gap bound and in-domain check in scx's one pcurve fitter.

**Reached.** Four fillets calls now build through the section mitre: `cov-junction-tee-unequal-round#3` and `cov-junction-wedge-030/045/060-chamfer#3`. All four were built before by the trace and are still `built` with the same verdicts. Four other calls reach the gate and fail it (the `every-box-*` corners).

**Tests.**
- `turn::section_tests::slightly_turned_rounds_meet_on_the_bisector_at_every_angle` checks rails at ±β, with β from 1e-4 to 0.2. The meet is at `(-ρ / sin β, 0, r (1 - cos θ))`, a closed form derived by hand, to 1e-9 of its size.
- `turn::section_tests::parallel_rounds_have_no_station` checks that β = 0 gives no station.
- The blend_replay case `blend.rs::a_window_rim_of_two_cubics_rounds_through_its_near_tangent_joins#d0.02` is the pin's `window_plate`, drawn as two cubics.
  - Its truth is the volume minus the round's offcut: `(1 - π/4) r² L + 2π (5/6 - π/4) r³`, with L and the area by Gauss. The two joins' mitre corrections cancel.
  - It is `unsupported plan_trace_trace_undecided`. It fails in the plan trace, before any corner.
- The pin's three `proved_trim` unit tests are replaced by `fit_pcurve`'s own tests.

**Left.**
- The pin's window outline (two 9-point clamped cubic B-splines with joins `d` = 0 to 0.2) stalls in scx's plan trace (`trace_stalled`). The run-on past a smooth span join between the fitted wall faces shrinks its step to 1e-13. Each case costs about 550 G instructions, so it is not in the difftest.
- The two-cubics variant is `trace_undecided`. Both are plan-trace gaps, not NG5.
- Only `d` = 0.02 of the pin's six turns is registered, for cost (22.7 G instructions).

**Cost.** Instructions:u, one pinned core, release difftest, per case (`case-cost.sh`, 562c21a2 against the branch):
- fillets: 3165.5 → 3158.3 G;
- blend_replay: 192.6 → 192.6 G on the 268 shared cases, plus 22.7 G for the new window case;
- booleans: 6623.7 → 6623.8 G;
- no case moved by more than the thresholds, and refused-on-both-sides cases are unchanged (4.26 G).

The scx-blend lib test binary went from 275.160 to 275.290 M (two new tests). The four section-built calls cost the same as main's traced builds (for example, the tee 19.854 → 19.852 G). Against the pin (`pin-cost.sh`, op only, the call's volume and check inside scx's side): the tee's op is 19.845 G against the pin's 13.941 G (1.42x, 1.42x on main too), and the 30-degree wedge chamfer's 0.063 G against 0.062 G (1.01x, the same on main).
## PF34 as built (12-03)

Task PF34 (origin: 80 PF21, the modelled M100 thread). The union took 21.9 s and the import check 17.0 s at 16 turns, and both grew faster than the turns.

**Case.** A pitch-6 trapezoid (0.8 to 5 mm across, from r 47 to r 50) swept `turns` turns about z by `sweep_helix`, united with a Ø95 shaft (`scx_make::cylinder`), then `scx_check::check` at `Scope::Import`. Every size is a valid Solid with 8 faces, before and after.

**Causes** (perf, frame-pointer build, `instructions:u`):
- The check: the screw wall's intersection edges run along a row of the wall's net. That row is a rational arc row on the shaft's cylinder, or a reversed row of the thread wall's padded procedural net. `pcurve_edge_gap`'s first pass took only polynomial curves on a chart (`self_gap`) and forward boundary rows (`row_gap`). So each such edge fell to the search, which grows with the edge's spans. That cost 93,596 check units at 16 turns.
- The union: `join_edges` joins one edge pair at a time. Each `apply_join` rewrote every use of the faces it touched (`exact_loops` over all their loops), which is O(E²) in the edges per face. Each use's `nurbs_iso` also bounded the iso against the whole helix curve (`deviation::distance`), not the use's range, which is O(N) per use.

**Fixes** (no tolerance changed; results bit-identical where both decide):
- `scx-surface` `gap/chart.rs`: `self_gap` takes rational curves (positive weights). It reads their homogeneous points: `|rho - r| = |rhõ² - r² w²| / (w² (rho + r))`, taken coefficient by coefficient before the hull, so an exact arc of radius `r` bounds to rounding.
- `scx-surface` `gap/nurbs.rs`: `iso_row_gap` bounds an interior row, or a reversed one (knots negated and reversed), including through a procedural surface's padded net. `gap.rs`'s first pass tries `row_gap`, then `iso_row_gap`.
- `scx-nurbs` `deviation::distance_within(a, b, [from, to])`: the largest bound over the common spans that meet `[from, to]`. Over the whole domain it equals `distance` bit for bit. `scx-surface` `pcurve::nurbs_iso` uses it over the use's range.
- `scx-brep` `Draft::exact_loops_kept` with `KeptUses`: a face keeps its uses' exact items from its last write. `scx-boolean` `join_edges` forgets only the joined edge's uses per join (and all of a face's cache for that edge on an `Unsupported` revert). It is the same sequential join with the same results. A batched join was tried first and fell back on every face: a loop-level `NeedsFit` from shifting an `OnChart` pcurve.

**Cost** (`instructions:u`, release, one pinned core, best of 3; op = the stage less the stage before it; pin `ca720fa791` op by the same differencing):

| Measure | Main | Pin op | Branch |
|---|---|---|---|
| M100 union, 16 turns | 73.6G op | 8.37G | 9.31G op (1.11x pin) |
| M100 union, 8 turns | 14.8G op | 3.82G | 4.02G op (1.05x pin) |
| M100 import check, 16 turns | 330.6G op (93,596 units) | 4.59G | 0.87G op (0.19x pin; 18,296 units) |
| M100 import check, 8 turns | 158.0G op | 2.33G | 0.29G op (0.12x pin) |
| `case-cost.sh` fillets, booleans, blend_replay (953 cases) | 9980.1G | | 9855.1G (0.987); no case over 1.20; the 128 refused, unsupported, setback and input cases are within 0.0% (max ratio 1.000), with no status change |
| booleans thread cases | | | `2822-modelled-thread-in-filleted-cube` 0.885x, `002-external-m10x1-fine` 0.904x, `2552-thread-groove-...` 0.911x, `1395-long-external-m6-thread-24-turns` 0.915x |
| touched crates' test binaries (126 of 145 so far) | 2836.43G | | 2835.89G (0.9998); none over +0.25% except `scx-nurbs` `curve_tp` (+18k on 2.0M, the process start) |

Main for M100 is `09ba07a09` (before the merge); the rest is main `47a0c7f02` against the branch tip. Wall times at the tip (release, 16 turns): union 0.78 s, check 0.064 s (were 21.9 s and 17.0 s in 80 PF21).

**Tests.** New `scx-paths` `tests/thread_union.rs`: a 2-turn thread on its shaft is one clean Solid (8 faces, no findings) with the check's work held at ≤ 3000 units (2512; main 11922). A 16-turn variant is in the slow tier (`#[ignore]`, ≤ 21000 units; 18296; main 93596). New unit tests: `deviation` `within_a_range_the_bound_is_the_largest_of_the_spans_meeting_it_bit_for_bit`; `gap` `an_interior_row_of_its_net_is_bounded_by_the_row_there`, `a_rational_arc_on_its_cylinder_is_decided_by_the_first_pass`, `a_bowed_rational_arc_is_bounded_from_above_and_closely` and `a_rational_arc_on_a_plane_bounds_the_height`. No test removed.

**Ledger.** No pin fn is ported here (scx-side cost only); no ledger row changes.

**Open.** The check still leaves about 6 enclosures a turn undecided (`RadialOrder`; 100 at 16 turns). They are cheap but not proved clean, which is a candidate PF row.

## PF119 as built (12-03)

Builder PF119, branch `pf119` (on main b1df3f63a; the costs below are main 73bd6076a against this change on it, as main moved during the run). Scope: the PM1-8c-d offset, shell and local fixes (research 80 "PM1-8c as built"): #25306, #25417, #25205, #25243 and #25614. One is ported, two already build in scx and get truth tests, two stay Open.

**#25614 (ported).** A plate with one rounded end, the end face open, shelled inward. On main the regions route read the plate's prism with no rounds, and a convex round ending on an open face was refused (`TopologyChanges`). The pin's `opening_tube` and `build_opening_tube` (p2.rs): where the round's inset circle (radius r − |t|) misses the open plane, the cavity near the arc's edge is bounded by a tube of radius |t| about that edge, from the opening to the end ray where it touches the inset circle. In scx the regions route now gives prism readings their convex rounds (`round_side`, the meridian end check only for revolved readings, and a shared `add_side`), and `regions::tubes` reads a round as the new `Side::Tubed` when each open end lies on an open line its moved circle misses. `intersect` clips each closed end at the moved radius as before and subtracts the tube's disc (centre the round's end point, radius |t|) at each open end with `scx_planar::boolean`. Every face is exact (planes and cylinders); no Sampled step, no Owed tag. Truth: the cavity is the plate inset by t, less the arc's region past the opening, plus the tube's quarter, in closed form.
- `pin_move_pm1_8c_d.rs` `a_round_ended_plate_shells_past_its_opening_mitre`: openings at y = 0 and y = 25, t ∈ {0.2, 0.375, 0.75, 1.5, 3}, at 1e-8 relative, `Class::Solid`.
- Offset replay: `issue25614-round-ended-plate-shell-in-0.375-open-side` and `-in-1.5-open-side`, the pin recorded at truth; scx at truth. No other replay line changes.
- The #25245 case that PM1-8a marked as known-failing is not in scx's corpus (no replay case or test carries it), so there was nothing to un-mark.

**#25306 (already built; test only).** A plate's spline wall (one cubic Bezier bump, extruded, leaning in over its neighbours) moved along its normal, out and in by 0.5 and 2. scx already builds it: `scx_local` motion makes the moved NURBS face PK2's certified `Definition::Offset` (LO4n). The test `a_spline_wall_leaning_in_moves_onto_its_parallel` holds the volume to the area under the bump's parallel curve (root found by bisection, Green's integral), to the approximation tolerance times the wall's area. Ledger: `offset_faces::lies_on_offset` is `replaced`.

**#25205 (already built; test only).** A square pad turned on a slab, shelled at a wall of exactly half its width at several placements: `a_turned_square_pad_at_half_its_width_stays_solid_wherever_it_stands` holds each to its closed-form volume and `Class::Solid`.

**Open.**
- #25417 (a face moved past two pins that touch exactly) builds on PF111's #25285, which has not landed. `a_bottom_moves_past_two_pins_that_touch` is an ignored test with its truth; `reach::two_parallel` stays `unmapped`.
- #25243 (a slab with a turned pad overhanging its edge, shelled, split or not): scx-boolean cannot build the input (the pad's union with the slab, `Defect(Build)`, as PM1-4c's #23122). `a_slab_with_a_turned_pad_overhanging_its_edge_shells_split_or_not` is an ignored test with its truth.

**Cost** (op = nocheck − noop, `instructions:u` best of 3, one pinned core, one thread; main refuses both cases with `TopologyChanges`):

| Case | Pin | Main | Branch | Branch / pin |
|---|---|---|---|---|
| plate shell in 0.375, open side | 6612.96M | refused | 23.79M | 0.0036× |
| plate shell in 1.5, open side | 5686.15M | refused | 24.53M | 0.0043× |

Groups, main vs branch (best of 3): `t_offset_replay::offset_replay` 139060.18M / 139214.89M, of which the two new cases are 144.00M (the rest +0.008%); `t_offset::offset_point` 3.367M / 3.369M; `t_local::t_local` 96.55M / 96.55M; `t_local::t_local_controls` 1.428M / 1.432M. The 32 scx-offset test binaries (both built with `CARGO_INCREMENTAL=0`, one thread): 2655.692G / 2655.693G in all, each within ±0.13% (largest: the unit tests +0.12%, `shell_smooth_vertex` +0.11%, both about 1M). No refused case costs more.

**Checks**: fmt; `xtask lint` (clippy `-p scx-offset -p scx-difftest --all-targets -D warnings`); nextest `scx-offset`; `t_offset_replay`, `t_offset`, `t_local`.

**Ledger.** `p2::OffsetExecutive::opening_tube` and `build_opening_tube` are `ported` (`scx_offset::regions::tubes`, `Side::Tubed` in `intersect`); `offset_faces::lies_on_offset` is `replaced`; `reach::two_parallel` stays `unmapped` (#25417 Open).
## LP2-A4 as built (12-03)

Builder LP2-A4, branch `lp2a4`, on the main of LP2-A2. The Whitworth and pipe thread families of `scx-threads` (PF97, #23155): `whitworth` (British Standard Whitworth BSW, Fine BSF and British Association BA) and `pipe` (the ISO threads G, R, Rc and Rp, and the American NPT, NPTF, NPSM, NPSL, NPSC, NPSF and NPSI, with `pipe::iso` and `pipe::american`). Hose, tap drills, the catalogue and the custom thread (A5, A6) are not touched.

**Idiom.** One `ThreadError`; `error.rs` grew only typed variants (`Quantity` 5, `Sought` 22, `Broken` 5), no text.
- Units are typed, not a tag over bare numbers. Whitworth: `Basic<Inches>` for BSW and BSF, `BaBasic` (`Basic<Length>` and the kept cell) for BA, `ThreadBasic` names which. Pipe: `ClassLimits<D>` with `ThreadLimits::{Iso(Length), American(Inches)}`, `Taper::{Iso, American}` and `Basic::{Iso, American}` as in the pin, every length a `Length` or `Inches`. `Unit`, `Series::unit` and `Thread::unit` have no counterpart.
- The printed value is stored beside its text. The pin's `KeptBaCell` (text only) is `types::KeptAsPrinted` (printed `"0.09"`, value 0.09, construction 0.089); the table 149 misprint stores `printed`/`printed_value` and `given`/`given_value`; a test reads every text back to its value. No parse can fail.
- No failing defaults. `iso::tpi`, `ALLOWANCE_QUARTER_TURNS`, `T1`/`T2` and the NPT threads-per-inch steps were `unwrap_or(28)` and `step()` over a list whose first entry is size 0; they are `pipe::Steps { base, later }` with a total `at`. `Thread::designation` and `spellings` used `tpi_halves(...).map_or_else(String::new, ...)`; the thread holds its threads per inch. `Size::ratio` was `unwrap_or(ZERO)`; it is a chain that carries the failure. `straight_rule`'s `pitch_only` swallowed an error with `.ok()` and a `checked` helper caught the empty result; it builds both limits with `?` and the helper is gone.
- No setters, no out-params. The pin's `ClassLimits.side` and `unit` fields are gone (the side is `class.side()`, the unit is the type).
- `Fit::factor` (a tuple matched against literals) is the `match` in `whitworth::tolerance`; a test checks it against `CLASS_FACTORS`.
- `Decimal` is not used: the whitworth rounding is on `Ratio::coefficient` (the number rounded to a whole number of units of the last place), `Decimal::exact(x, 12).quantize(4)` is `py_round(x, 12)`, read exactly, rounded half even; the BA pitch is `9^n / 10^n` rounded half up as a `Ratio`.

**The exact fraction.** `ratio.rs` (crate-private): `Ratio`, `Tie`, and `Q`, the carrier of an overflow through a chain of operations so a rule reads as its formula (`q(5, 100) * d + q(11, 10)`) and `get()` is applied once. It is the pin's `num/ratio.rs`; LP2-A5 (hose) builds on it and `american::Basic`'s exact fields (`e1_exact`), which are `pub(crate)`. `Ratio::from_f64_repr` reads the shortest text with A2's `num::repr_text` (made `pub(crate)`; the one change to `num.rs`), and `two_figures` is A2's. `Ratio::coefficient` is new (the whitworth helper above). `int`, `numerator`, `denominator` and `is_negative` are test helpers, under `cfg(test)`.

**Tests** (52 new, 275 in the crate, all pass). Data copies added to `tests/data/threads/all/` and `DATA_FILES` (size and hash): `limits-whitworth.csv`, `limits-pipe-g.csv`, `limits-pipe-r.csv`, `limits-pipe-npt.csv`, `limits-pipe-straight.csv`.
- Every row and every column: whitworth 328 rows x 20 cells (BSW and BSF, 41 sizes, 8 classes), G 72 x 12, R, Rc and Rp 45 x 25, NPT and NPTF 72 x 31, straight 93 x 19. The oracle modules (`whitworth/oracle.rs`, `pipe/oracle.rs`, test-only) write the database's rows with A1's `Row` and `Cell`.
- Cross-checks against files already copied: the 41 crest rows of `tables-all.csv` (41 x 8 cells), the 25 x 11 Whitworth predictions and the 16 straight-thread predictions beyond the tables of `rule-predictions.csv`.
- By name: the printed pitch tolerances of tables 149 and 150 (123 values read by eye), the printed class 1 screw maxima (40 of 41 are the rule's, the 41st is the misprint), the ties (7/32 and 9/32 BSF, E0 of 3 in and 4 in NPT, the ISO half-up allowance 6.35 to 6.4, the NPSL 0.50725), every kept cell (23 BA, ISO 228-1 TD2 0,217, NPTF 0.05500, the three NPSF), the sample pages' cells of ISO 228-1 and ISO 7-1, the designations round trip in every spelling, the handbook's spelling without a space.
- The standards' own values (`the_standards_worked_values`, both families): BS 84 basic diameters (1/4 and 1 in BSW, 1/2 in BSF), BS 93's 0, 2, 4, 6 and 10 BA, and ISO 7-1 and ISO 228-1 for 1/2 (pitch 1,814, diameters 20,955 / 19,793 / 18,631, gauge length 8,2 mm), NPT E0 and E1 of table VII.2 for 1/16, 1/8, 1/2 and 1 in and L2 0.5337 of 1/2 in.
- Hostile input and sweeps for every public function, the pin's reviews' findings (the nut minor reaching its pitch diameter above 135 threads per inch, the truncated screw's smallest major diameter), and the pin's unit tests of `Ratio`.

Not ported from the pin's tests, by A1's rule: the catalogue tests (the BSW, BSF, BA, NPT, NPTF, NPSM, NPSL, BSPP and BSPT rows of `catalogue/threads.csv`, their grades and the catalogue's pitch precision) and `catalogue_dimensions`, `catalogue_pitch_places` of the oracles, which belong to LP2-A6.

**Cost** (`instructions:u`, test profile, one pinned core, best of 3; main `245580402`).

| Binary | Main | Branch |
|---|---|---|
| `scx-threads` tests | 65.148 G | 65.866 G (+0.72 G, +1.1%: the 52 new tests, the limits files and their sweeps) |

No crate depends on `scx-threads`, so no other crate's tests and no difftest group change; no kernel op or case is touched (the thread cases of the kernel use metric threads only), so there is no refused case and no built case of an op. The op against the pin (the same test of the pin built at opt-level 2, one pinned core, best of 3):

| Test (the same name in both) | Pin | scx | Ratio |
|---|---|---|---|
| `whitworth::limits_file_every_row` | 29.34 M | 25.49 M | 0.87 |
| `pipe::limits_g_every_row` | 6.86 M | 4.72 M | 0.69 |
| `pipe::limits_r_every_row` | 6.52 M | 4.44 M | 0.68 |
| `pipe::limits_npt_every_row` | 12.69 M | 10.29 M | 0.81 |
| `pipe::limits_straight_every_row` | 9.77 M | 7.50 M | 0.77 |

Each is the whole test: it reads the data file, makes every row of the limits file (the op) and compares it cell by cell, in both trees; the pin is the comparison pin 08ddd4cd09, built at opt-level 2.

**Ledger.** 183 rows: 172 `ported` to `scx_threads::{whitworth,pipe,ratio}::...` (rule R8; the two `arith` rows of pipe name the shared `pipe::arith`, `iso::step` names `Steps::at`), 2 `replaced` (`whitworth::Fit::factor`, `whitworth::crest_segment_over`), 9 `not-needed` (the three `unit` accessors, `american::checked`, `Exact::decimal`, four test helpers of `Ratio`).

**For the merge.** `ratio.rs` is new; A5 should use it as it stands. `num::repr_text` is `pub(crate)` now.

**Open.** The catalogue rows of the families (A6).

## PF108 as built (12-03)

Builder PF108, branch `pf108`. PT700c's curved-seam band: start 0.3 cost 3.80 G to make, against 88 M at start 0.

**Cause.** At start 0.3 the rims are not on the face's chart, so each rim's pcurve is fitted through `InverseSource` and `fit_within_by`. The rim's uv is only C0/C1 at its double knots and where it crosses the face's double-knot lines and seam. A C2 cubic fit there needs shorter and shorter spans around each kink, one halving per round of the whole search. The result was 65 spans in 65 rounds, each round certifying every span again.

**Fix** (`scx-surface::fit_pcurve`, `scx-nurbs::fit`).
- `fit_by_pieces` cuts the fit at the uv's kinks and fits each piece on its own. The pieces are joined C0 at each kink with a knot of multiplicity the degree. Both pieces share the source's one point at a kink, so every span keeps its own certificate. If a piece's ends differ, or the pieces would need more than `MAX_CONTROL_POINTS`, the whole interval is fitted at once as before.
- The kinks are:
  - `curve_kinks`: the curve's knots of low continuity;
  - `InverseSource::lines`, `kinks` and `crossing`: on a NURBS face, where the curve crosses the face's knot lines of low continuity or its seam.
  Kinks within `KINK_ROOM` (1e-6 of the interval) of an end or of each other are merged.
- Kinks are found lazily. When the uv may have any, one span is fitted first with the new `fit_within_most_by(source, aim, most, ...)`; `fit_within_by` now delegates to it. If that one span is within the aim it is kept, which is the search's own first round. So a curve without real kinks fits bit for bit as before: start 0 is unchanged.
- No tolerance changed. The aim, `within` and the certificate are the same.

**Cost** (`instructions:u`, one pinned core, against main b9409e5e8).

| Case | Main | Branch | Pin op (best of 3) | scx / pin |
|---|---|---|---|---|
| make, start 0 | 88.48 M | 88.48 M (−0.01%) | 548.8 M | 0.16 |
| make, start 0.3 | 3.796 G | 2.009 G (−47.1%) | 760.8 M | 2.64 (main 4.99) |

- **Pin op.** Pin 5ef0aba802: the import with only volume and checks skipped, minus the run that also skips the op.
- **Test binaries.** The 121 release test binaries of `scx-nurbs`, `scx-surface` and `scx-make` total −0.23%.
  - The largest rise is `geodesic_offset` +0.33%.
  - `spline_body` and `drop_truth` drop 34%.
  - The `scx_surface` lib drops 0.13%; `scx_nurbs` and `scx_make` are unchanged.
- **Difftest.** Group `t_step_replay`: 562.40 G to 559.38 G (−0.54%); it passes on both sides.

**Where the 0.3 cost is now.** 96% is `pcurve_edge_gap` inside `EdgeGap::certify`.
- It runs 49 times: 48 rim spans and the seam span. All are final spans, so no round is wasted.
- Each call takes about 124 interval pops, about 250 field evaluations at about 160 K instructions each. That is about 40 M per span, at `within` 5e-6.
- Each evaluation splits as: surface `partials::<2>` 30%, the curve's `second_about_middle` 21%, the pcurve's jet 11%, the point evaluations 15%.
- Reaching 1.5× the pin needs a cheaper certificate per span, filed as PF524. One option is a higher-order or centred bound.
- An exact construction may also do. On each piece the map looks like a Möbius map, so a rational degree-1 pcurve with v constant may represent it exactly. This is not checked.

**Tests.** `a_circle_on_a_nurbs_cylinder_fits_within_each_aim` now also checks that the fit has a knot of multiplicity the degree within 1e-6 of each quarter, kπ/2 for k = 1..3. No test is removed.

**Ledger.** No pin function was ported; this is a cost fix to scx code, so no ledger row changes.

**Open.** PF524, the cheaper per-span certificate.
## LP2-A5 as built (12-03)

Builder LP2-A5, branch `lp2a5`, on the main of LP2-A4. The hose coupling thread families of `scx-threads` (PF97, #23155): `hose` (the American National hose coupling threads NPSH and NH, with the Navy's NH(SPL), nipple and coupling; tables X.1, X.2, X.3 and X.6 of handbook H28). The catalogue's NPSH rows, the tap drills and the custom thread (A6) are not touched.

**Idiom.** One `ThreadError`; `error.rs` grew only typed variants (`Quantity` 3, `Sought` 6, `Broken` 3), no text.
- Units are typed: every length in and out is `Inches` (`HoseSize::inches`, `limits(Inches, tpi, Inches, class)`, `find(Inches, tpi)`, `Tolerances`, `Basic`, `Limits<Inches>`). The coupling's basic size, a tuple in the pin, is `CouplingBasic`. The pin's `ClassLimits.side` is `ClassLimits::side()`.
- No failing defaults. `Thread::service` was `map_or(PipeConnections, ..)` over a table row that an NPSH thread over 2 in does not have, and `Thread::start` read the nipple's major diameter back from the row and refused with an arithmetic error when it was missing. A thread holds both, found when it is made (`Nipple::{MajorMax, PipeE1}` in `TableRow`), so both are total. `tolerance_of` gives the exact tolerance or the typed refusal at one place.
- Printed text beside its value: the kept cell is `KeptAsPrinted` (printed `"1.8457"`, value 1.8457, construction 1.8456), used exactly through `Ratio::from_f64_repr` of its value, not a parse of its text; a test reads the text back to the value, and the cross-check of the handbook's rules (`the_handbooks_rules`) holds the constants to the printed 0.649519, 0.7939 p and p/24.
- The exact fraction is A4's `Ratio` and its chain `Q`; no second one. A chain reads as its formula (`q(11, 9) * h`), `done` applies the failure once. `Ratio::int`, `numerator` and `denominator` are test-only in A4, so `HoseSize::parse` and the threads-per-inch reader test for a whole number with `coefficient` and an equal `Ratio`.
- Error words: `ThreadError::NotFound`/`NotAThread` name the case; the pin's `Invalid` for a negative allowance and for a diameter that would not be positive are `Broken::AllowanceNegative` and the existing `PitchTooCoarseForDiameter`.

**Tests** (17 new, 292 in the crate, all pass). `tests/data/threads/all/limits-hose.csv` is copied (8868 bytes) and in `DATA_FILES`.
- Every row and every column: `limits-hose.csv` 36 rows x 21 cells (the oracle `hose/oracle.rs`, test-only, writes the database's rows with A1's `Row` and `Cell`; millimetres through `Limits::to_mm_as_written`, an error not an empty cell where it fails).
- Cross-checks against files already copied: `tables-all.csv` `hose_coupling_limits`, the handbook's table X.2, X.3 and X.6 as read, 17 rows x 18 cells from the library; `hose_coupling_rules`, the four rules (form, nipple, coupling, tolerance) against the constants and against every thread's limits (the new `the_handbooks_rules`).
- By name: the kept cell (1.8457, and the coupling's 1.8577 and 1.8799 that follow), NPSH on the NPT E1 (1 in: 1.2386, 1.2951, 1.1821; 4 in with no limits; an allowance of one's own), table X.6's lead and half angle (4 per inch: 0.0072, 1 deg 55 min; 7 1/2: 0.0046, 2 deg 17 min), the series and every spelling of every designation (the handbook's and the database's), hostile numbers, integers and text.
- Properties (`properties.rs`): every thread and class, and the free constructions over the whole accepted range (the pin's grid, 120 diameters x 7 pitches x 6 allowances, and every NPT size), ordered, fitting, no jump.
- The standards' worked values the pin cites: handbook H28 section X (tables X.1 to X.3 and X.6, 2.3's form, par. 4 (a) to (h)) and, through the NPSH threads, table VII.2's E1 (A4 holds E0, E1, L2 of the NPT sizes).

Not ported from the pin's tests, by A1's rule: `catalogue_selection_is_the_hose_family`, `catalogue_npsh_rows`, `catalogue_grades_follow_the_table` (and the oracle's `catalogue_rows`), and the hose part of the cross-crate sweep `hostile::hose`, which belong to LP2-A6.

**Cost** (`instructions:u`, test profile, `cpu_core`, one pinned core, `--test-threads=1`, best of 3; main `b9409e5e`).

| Binary | Main | Branch |
|---|---|---|
| `scx-threads` tests | 65.865 G | 66.615 G (+0.75 G, +1.1%: the 17 new tests) |

No crate depends on `scx-threads`, so no other crate's tests and no difftest group change; no kernel op or case is touched, so there is no refused case and no built case of an op. Each test against its pin twin (the same test of the pin's kernel test binary built at opt-level 2; each is the whole test, in both trees):

| Test | Pin | scx | Ratio |
|---|---|---|---|
| `hose::limits_file_every_row` | 6.62 M | 4.52 M | 0.68 |
| `hose::the_handbooks_table_as_read` | 75.64 M | 71.39 M | 0.94 |
| `hose::the_kept_cell` | 3.84 M | 1.80 M | 0.47 |
| `hose::npsh_takes_the_npt_e1` | 3.30 M | 1.34 M | 0.40 |
| `hose::series_and_designations` | 3.91 M | 2.09 M | 0.54 |
| `hose::tolerances_by_name` | 3.23 M | 1.27 M | 0.39 |
| `hose::sweep_of_sizes` | 185.6 M | 161.5 M | 0.87 |
| `hose::hostile_numbers_never_panic` | 92.6 M | 73.8 M | 0.80 |
| `hose::hostile_integers_never_panic` | 3.29 M | 1.32 M | 0.40 |
| `hose::hostile_text_never_panics` | 3.68 M | 1.71 M | 0.46 |
| `hose::tests::the_npsh_tpi_are_those_of_npt` | 3.20 M | 1.25 M | 0.39 |
| `hose::tests::the_kept_minor_is_worked_from_the_major` | 3.21 M | 1.26 M | 0.39 |
| `properties::hose_every_thread_and_class` | 5.15 M | 3.01 M | 0.58 |
| `properties::hose_beyond_the_tables` | 381.6 M | 347.1 M | 0.91 |

The pin binary's empty run costs 3.18 M and scx's about 1.2 M; the small tests are mostly that. New in scx: `the_handbooks_rules` 70.6 M (it reads the 1 MB `tables-all.csv`), `spellings_read_back` 1.64 M.

**Ledger.** 52 rows of `threads/hose.rs`, all `ported` to `scx_threads::hose::...` (rule R8, one target each; `Thread::service` and `Thread::start` noted as total).

**Also.** A4's `pipe/oracle.rs` lacked the solidcorex header that `cargo xtask lint` requires; the line is added.

**Open.** The catalogue's NPSH rows (A6).

## PF37 as built (12-02)

Builder PF37, branch `pf37` (from main 06aae1d8, pin 5e7018e9bd; merged main 773a94f6, 09ba07a0 and 10d4ac2e). Scope: the pin's #24197, case `7770` call 8. A disc r 50 x 10 has a through hole r 5 about (35, 0), whose top rim is chamfered 6 (out to r 11, reaching x = 46). The disc's top rim is then chamfered 6 (in to r 44), so the two chamfer cones cross. The pin builds it; scx refused it `blend_crease` (`Crease { chain: 0, cause: Boolean(Defect(Build)) }`).

**Cause.** The crease trim (BL36e, turned) takes away the chamfer's region: the triangle (50, 10), (44, 10), (50, 4) turned a whole turn about the z axis. Its cone, r 54 - z about the z axis, crosses the hole chamfer's cone, r 1 + z about x = 35. Their axes are parallel and their walls slope alike, at 45 degrees either way. `analytic::intersect` answered `General` for the pair, and the general method returned no branch, so the Boolean missed the crossing. The holed disc without the hole chamfer was already built.

**Built.**
- `scx-ssi/src/analytic/quadric.rs` `equal_slopes`, tried where `parallel_walls` answers `General`. It covers two cones whose axes are parallel within the tolerance and whose slopes are equal up to sign (`k_b = +- k_a`). In `a`'s axes, `|q|^2 = (r_a + k_a h)^2` and `|q - c|^2 = (r_b + k_b h)^2`. Their difference is linear, because the `h^2` terms cancel. So the curve is `a`'s section by that plane (`section::cone`), which lies on `b`, clipped to both extents. The rest of the quartic is at infinity.
  - It answers `General` where tilting or resloping `b` onto `a` moves a point past the tolerance less the rounding, as Miller-Goldman does. It also answers `General` where there is no plane (the axes are one), or where the section grazes `a` (a tangent piece or touch, for the general path's depth rule).
  - The pin sends such pairs to its general marcher in `intersect_with_cone_on_into`. The section is the exact curve, so this is truth over pin. Nothing is sampled, and there is no Owed.
- `scx-blend/src/crease.rs` `strayed`: a face that one of the chain's rails leaves onto (`Overflow::Leaves`, `leave.onto`) is no longer a stray. It is the crease the round runs on to and is cut at, which is the trim's own job (module docs). Before this change, once the Boolean finished, the hole chamfer's face was refused `Unrolled(Blocked)`.
- Docs: the off-axis table in `analytic/mod.rs`, and the module docs of `quadric.rs` and `crease.rs`.

**Tests.**
- `scx-blend/tests/pf37_crossed_chamfers.rs`:
  - `the_truth_is_solidcrafts`: the closed form against the case's recorded truth, 71541.8137914993, to 1e-6. The form is the disc less the hole, the hole chamfer and the rim chamfer, plus the part both chamfers take. That part, `pi (z + 1)^2` less the two circles' lens over z in [4, 10], is integrated by 8-point Gauss-Legendre on 4000 panels.
  - `a_rim_chamfer_crossing_a_hole_rim_chamfer_takes_their_union`: a valid solid, 6 faces, volume to 1e-9 of the truth.
- `scx-ssi/tests/quadrics.rs`:
  - `cones_with_parallel_axes_sloping_alike_meet_in_a_conic`: the case's two cones, with the curve's heights 9 to 10. Also two cones sloping the same way, a unit apart, with the curve's heights 0 to 5. Every order and sense; every sample on both walls to 1e-9.
  - `cones_sloping_alike_past_the_tolerance_are_general`: resloped by 1e-4 rad, the answer is `General`.
- Difftest `t_fillets`: `7770-hole-rim-chamfer-meets-disc-rim-chamfer#8` goes from `failed - pin=built blend_crease` to `built - pin=built -`. No other line moved. The blessed file also re-printed the `851-fillet-arc-then-top-front#3` input line, with a `period` field newer than the file; that drift is main's, so it is left out.

**Cost.** These are `instructions:u` counts on one pinned P-core, release, single thread. The branch is 04a5cc53 and main is 09ba07a0. The later merge of main 10d4ac2e adds nothing to PF37's code.

| guard | main | branch | change |
|---|---|---|---|
| built: case `7770` call 8, op only | pin 837.5M | scx 29.4M | 0.035x the pin |
| `t_fillets` group (refused cases included) | 2,924,306M | 2,924,161M | -0.005% |
| `t_blend_replay` group | 188,733.4M | 188,733.4M | 0.000% |
| `t_booleans` group | 6,690,013M | 6,690,083M | +0.001% |
| 37 `scx-ssi` and `scx-blend` test binaries | | | -0.17% to +0.035% |

The binaries' extremes are `plane_sections` (-0.173%), `tangent` (+0.035%) and `mixed_wrap` (-0.017%). Every other binary is within 0.01%.

The pin's op-only cost comes from a probe at pin 5e7018e9bd. It reads record b13 of the case and calls `blend_ordered` with chamfer 6, filled corners and a mitre turn. The op run's count less the skip run's count is 845.9M - 8.4M.

No refused case got dearer: the fillets group, which holds the refused cases, fell by 0.005%.

**Checks.**
On the tip, merged with main 10d4ac2e:
- fmt and clippy (`-p scx-ssi -p scx-blend --all-targets -D warnings`) are clean, and `cargo xtask lint` passes.
- nextest on `scx-ssi`, `scx-blend` and `scx-difftest`: 1146 tests run, 1144 passed, 14 skipped.
  - The two failures are `t_slice7` and `t_slice`, which report work rises in `boolean_all`/`boolean_api` cube cases.
  - Main 10d4ac2e fails both identically, so they are main's.
- `fillets_count.txt` is unchanged by the run.

**Ledger.** `88-data/pin_fn_ledger.tsv`: `Cone::intersect_with_cone_on_into` now has the target `scx_ssi::analytic::section::section + scx_ssi::analytic::quadric::equal_slopes`. Its note records the PF37 closed form (still ported, JUDGED).

**Open.**
- A cone and a cylinder with parallel axes that cross (unequal slopes, a true quartic) are still `General`. So are two cones with unequal slopes. Neither is in the corpus as a refusal.

## PF117 as built (2026-12-03)

The seven fillet fixes of the pin move PM1-8c (research 80), each with a truth test in `scx-blend` `tests/pin_move_pm1_8c.rs`.

**#25477 (#23551), ported: a plate's full round.** All twelve edges of a plate rounded at half its thickness refuse in one call (`CornerSolve` at the corners, where each upright's two corner balls are one ball). `insert::blend_uncut` now, after `blend_seams` refuses, tries `full_round_in_turns`. `full_round_shorts` decides it by forms alone: every ask a circular round of one radius with no setback; a short edge is an asked line between two planes, as long as the diameter to the body's resolution, whose ends are corners of exactly three asked lines square to each other. Every short must be convex, and no corner may hold two shorts (a cube's or a square bar's corner). The first turn rounds the shorts; the second rounds the other asked edges plus the sharp edges of the faces the first turn made, each under the ask of the short whose face it bounds. Changes compose with `Changes::then`, chains are numbered on, and a refusal in either turn returns the first refusal. Truth: 40x30x6, 50x20x4 at r 2, and the thickness along x and y, in both edge orders, are 18 faces, `Solid`, and Steiner's volume and area within 1e-9; r 2.99 builds as before. Still refused: plate r 3.01, cube 6 r 3, bar 6x6x40 r 3, the plate as a chamfer, uprights at r 2 with the rest at r 3, and an L plate (a concave short), each decided by `full_round_shorts` before either turn runs.

**#23930, holds by design: a pocket floor round past a boss's seam.** In scx an edge runs across its face's seam with no vertex, and `chain` follows a seam-split run, so the pin's seam pieces have nothing to join. The floor loop is four edges for every seam place (the pin has five where its seam splits). Truth: the seam inside, at 0, in the wall, and the mirror image build valid with the same volume. Ledger: the PM1-8c `seam_pieces` rows (`on_b_now`, `joined_into`, `pieces`, `across_seam_split`) replaced by `scx_blend::chain`; the PM1-8a rows keep LP1's rulings.

**#25373, holds: a G2 round of a cylinder notch's edge.** Built valid at r 0.9 to 2.5 on R 9.5 (head and foot) and R 20. The volume is checked against the cylinder less the notch's segment plus the integral of the equal-area section times the chord, to relative 1e-8. The miss (2e-5 to 3e-5 mm^3 absolute, about 3e-9 relative) is the end trim on the cylinder: a circle-section round of the same edge misses its closed form by up to 7e-5. The G2 section itself is exact on a block (area to 1e-15). The pin's sector retry (`p3::lies_on`) is not needed: scx classifies against the face region.

**#25498 and #25520, hold by design.** The smooth end across a sloped step builds, and adjacent rounds at a four-edge step corner refuse at the corner without the pin's split rib (#25498). The stair beside another rail at 1.5 band widths builds at shift 0 and 1e6 (#25520); scx has no band sampler whose reach the pin's bounds tighten. Ledger: not-needed, MEASURED.

**#25646, Open.** A round on a leaning slot's end arc should name the wall's tip radius as `TooLarge{fits}`. scx does not round a lofted slot's top edges at any size or lean: an end arc alone stops undecided at its tangent ends, and the whole top loop fails its rail series near the arc's end (`Rail NoSeries`). Test ignored as Open.

**#25385, Open.** The ledge twin's roll-over in one call (and where a corner of three picks loses its split) is not ported; scx refuses at V with `ViaSetback{Ball, Crowded}` (research 81 inventory class N). Both tests ignored as Open; `edge::may_cover` stays unmapped with it.

**Cost.** `instructions:u`, release, one pinned core.

| Measure | Main 25c04599 | Pin op 08ddd4cd09 | Branch | |
|---|---|---|---|---|
| plate 40x30x6 r 3, op only (best of 3, run less the run skipping the op) | refused | 6.151G | 0.098G built | 0.016x pin |
| difftest fillets, refused cases (67) | 573.980G | | 573.987G | 1.000 |
| difftest fillets, built cases (265) | 2599.037G | | 2599.032G | 1.000 |
| difftest blend_replay, refused (37) / built (231) | 34.847G / 156.637G | | 34.848G / 156.637G | 1.000 |
| difftest booleans, all (353) | 6687.450G | | 6687.327G | 1.000 |
| scx-blend test binaries, all 65 on both sides | 4109.709G | | 4109.691G | 1.000 (none over 0.5%) |
| scx-blend `pin_move_pm1_8c` (new; the notch volumes' 20000-step integrals dominate) | | | 1234.5G | new |

No difftest case changes status; the largest refused-case rise is 1.002x (`blend_hollow` a_hollow_running_on_past_the_inside_round_is_refused), within noise. The new path runs only after `blend_seams` refuses, and `full_round_shorts` decides it by forms before either turn.
## LP1-NG2 as built (12-03)

Builder LP1-NG2, branch `lp1ng2`. It ports the pin's edge support (PF66, its edge-support commit series): a concave round wider than the face it rolls off, whose far edge is sharp and convex, rolls on that edge.

**Design.** The pin rolls its ball solver on a pipe (an offset surface about the far edge, clipped to the edge's fan and at the pipe's fold). scx builds the same round in closed form in `scx_blend::on_edge`, with no solver and no offset surface:
- In the section across the edge (a line edge) or through the axis (a closed circle edge), the kept face is a line through the edge's point `P` and the far edge is a point `Q`. The centre `C` is on the kept face's offset by the ball, at `r` from `Q` (`centre_on_edge`, the larger root).
- The gates are the pin's: one chain of one concave edge, off a plane face; the far edge convex (`d . n_onto < 0` for `d` from `Q` along the face rolled off) and sharp, the ball's direction `C - Q` in the fan of the two faces' outward normals (`in_fan`, the pin's form, angle tolerance 1e-9); a circle's swept arc clear of the axis (`folds`, the pin's `clip_at_fold`). Outward normals are read from each face (`outward_at`, the pin's `void_faceuse`).
- The region `P F (arc) Q` is turned a whole turn (circle) or extruded along the edge (line; the strip must end on planes square to it) and added by one Boolean union, which may reach only the kept face, the face rolled off, the face across and the strip's ends. This is the same build as the concave Roll-over (`rollover::concave`).
- The definition (`MadeFace::blend`) is the round between the kept face and the surface tangent to the ball along the far edge (a plane for a line; a coaxial cone, cylinder or plane for a circle). Its exact round is checked to be the cylinder or torus about `C` built; otherwise the plan is left to the routed path.
- A plan the gates do not take is left to the routed path, whose answer is unchanged.

**Behaviour change.** A concave strip round wider than its wall, whose wall's far edge is sharp and convex, was built by the cliff overflow (the round continued past the edge and the top run on to the crossing). It now rolls on the edge, which is the rolling-ball truth and the pin's newest answer. `a_concave_round_taller_than_its_wall_runs_the_top_on` is renamed `..._rolls_on_the_wall_s_sharp_rim`, and its truth is now the closed form of the edge roll.

**Tests.**
- Unit tests (`on_edge`): `a_direction_between_two_normals_is_in_their_fan` (from the pin's `in_fan` use), `the_ball_on_a_step_s_rim_is_where_its_offset_meets_the_rim_circle` (the pin's step centre `(15.5, 10 + sqrt(27.75))`), `an_arc_through_the_axis_folds_and_one_clear_of_it_does_not` (from the pin's fold tests).
- `tests/overflow.rs`: `a_round_wider_than_a_step_rolls_on_the_step_s_sharp_rim`, with a Pappus truth that matches the pin's `3535.251934799158`, and the torus `(15.5, 10)`. The changed strip test above.
- Difftest blend_replay (`onto_sharp_rims`): the pin's three ops cases (step, counterbore floor, strip), each with a closed-form Pappus or section truth.

The pin's `edge_support.rs` unit tests on the pipe (circle and line pipes over the fan, the line pipe along the edge, an ellipse arc's refusal, the fold clip, the 180-degree short arc) test the pipe surface, which scx does not build. Their content is in the fan, fold and centre tests above. The pin's `fillet_exact` collapsed-quadric tests (a Line, Point or Circle offset to a Cylinder, Sphere or Torus) test the pipe's offset, which scx does not need; the closed-form centre is the same answer.

**Ledger.** 16 rows: 10 `ported` to `scx_blend::on_edge::{in_fan, folds, outward_at, touch, roll, definition, Sect::flat}`, and 6 `replaced` (the ball solver's pipe jet, the solver's guess, and the rail-on-edge proof, which holds by construction).

**NG3.** No NG3 row is covered. The tangent roll-over (a far edge that is smooth) is still BL25's.

**Cost** (`instructions:u`, one pinned core, best of 3; the whole case less an empty run, so the body build and the checks are in both columns). The pin's test process against the scx difftest case:

| Case | Pin | scx | scx / pin |
|---|---|---|---|
| step | 1.303e9 | 0.066e9 | 0.05 |
| counterbore floor | 2.028e9 | 0.094e9 | 0.05 |
| strip | 0.747e9 (refused, test ignored) | 0.031e9 | 0.04 |

The fillets corpus count file is unchanged; blend_replay gains the three cases above as `built truth`.

## LP3-B as built (2026-12-03)

Builder LP3-B, branch `lp3b`, off main `b1df3f63`. The pin's face-rise queries (`query::face_rise`, its ops wrappers), in `scx-bodyq` `rise.rs`: `face_rise` and `material_reentry`.

**What.** `face_rise` is the greatest height `(S - foot) . axis` of a face's points inside the column of `radius` about the axis whose outward normal leans no more than `1e-6` against it. It runs the pin's spline path, with the pin's ray path as the fallback:
- Newton feet from the foot's uv toward 96 targets (4 rings of 24);
- a 9 x 9 uv grid for faces that fold back;
- 16 rounds of eight-neighbour refinement;
- the face's Bézier patches (new `Surface::bezier_patches` in `scx-surface` `hull.rs`, built on `nurbs_invert`'s nets with a new `split_at`), split by halves at most ten times, pruned by their certified hulls;
- where the best point is off the trim, the pin's rays (centre and 32 on two rings, the rim best refined by `golden_max`) and its bisection toward the foot.

`material_reentry` fires the pin's 65 rays and classifies each gap's middle; the least re-entry after air is the answer. One implementation each; the ops wrapper's spline-then-rays order is inside `face_rise`.

**Not the pin's.** A best on the rim (at 0.9 r or more) is refined by golden section over the rim angle (±TAU/24, 30 steps), with a Newton foot at each. The eight-neighbour steps stall where the rim cuts them aslant: without this step the cylinder case read 1.7e-3 low.

**Differences from the pin** (truth over pin):
- a face with material on both sides or neither is refused `NoMaterialSide`, not read with every normal allowed;
- a failing foot, ray or classification is an error, not a miss;
- a rise or re-entry of no height is `None` (the pin's net path answered `Some(0)`);
- the outward normal comes from the regions, so the caller passes no face normal (the pin's `face_normal_in_brep` and `outer_faceuse` are replaced by them).

**Sampled.** Both answers are `Sampled { owed: ColumnRise }` (new Owed 51; `scx-record` tag 51). The heights are the best of the points read; a fully split patch's hull top is an upper estimate. ColumnRise owes a bound on the whole column (the certified patch hulls are the start).

**Tests and truths.** `scx-bodyq` `tests/rise.rs`, all against closed forms:
- `a_sphere_rises_to_its_pole`: the pole, 1.3 (to 1e-9), and on its NURBS twin through the Bézier patches (to 2e-4, the settling height);
- `a_cylinder_wall_rises_across_its_axis_to_the_column_rim`: sqrt(1.2² - 0.3²) at the column's rim (to 1e-6; its NURBS twin to 2e-4);
- `a_block_top_rises_under_a_tilted_axis`: (top - z + r sin a) / cos a at a = 0.3 (to 1e-6), and `None` above the top;
- `a_bilinear_saddle_rises_to_its_rim`: the bilinear top z = 1 + xy/4 (a NURBS face with fitted pcurves), (s² - 1)/4 with s = 1 + r/√2;
- `a_saddle_peak_past_the_trim_falls_back_to_the_trimmed_face`: the ray fallback;
- `bad_columns_are_refused`: every typed refusal;
- `material_comes_back_at_the_upper_cube`: two stacked cubes, re-entry at 2.5; `None` below the upper cube and for one cube.

The test helper `fitted_face` builds a NURBS face with fitted pcurves. No test removed.

**Ledger.** 15 `face_rise` rows, rule LP3-B: the five assigned (`query::face_rise::{ray_face_rise, spline_face_rise, material_reentry_along}`, `solidcore_ops::face_rise::{face_rise_in_cylinder, material_reentry_along}`) and their helpers (`v3`, `any_perp`, `golden_section_max`, `outer_faceuse`, `face_normal_in_brep`, `blossom_span_1d`, `split_bezier_1d`, `BezierPatch::split_u`/`split_v`, `patch_bounds_in_hole`). `pin-ledger --check`: 33431 pin functions, 35084 rows, all present.

**Cost.** `instructions:u`, release, one pinned core, best of 3, 20 reps. Op only = the run with the op minus the run with only the body built, over 20. Pin `08ddd4cd09` through `solidcore_ops::face_rise_in_cylinder` (`1e-6`) and `material_reentry_along` (0.3, 5, 1e-3); scx through `face_rise` and `material_reentry` on the same bodies, columns and limits. Main has no face rise, so every case is new (no refused case on main to compare).

| Case | Pin op | Branch op | |
|---|---|---|---|
| sphere r 1.3, column r 0.5 at the centre | 1844M | 0.94M | 0.0005x pin |
| sphere, NURBS twin | n/a | 1.62M | 0.0009x pin's sphere |
| cylinder wall, column r 0.3 across the axis | 360M | 0.51M | 0.0014x pin |
| cylinder, NURBS twin | n/a | 7.09M | 0.020x pin's cylinder |
| block top, axis tilted 0.3, column r 0.25 | 0.51M | 0.41M | 0.80x pin |
| block top, NURBS twin | n/a | 1.82M | 3.6x pin's plane (pin not run on a twin) |
| re-entry, two stacked cubes | 111M | 5.26M | 0.047x pin |

Test binaries (`scx-bodyq`, `scx-surface`, `scx-num`, `scx-record`; 118 binaries), main to branch: every one within +0.25% except `scx-num` `vector_ops` (+0.41% on 0.5M, the process start). The largest real rises are `scx-surface` `src_b_truth` +0.23%, `gap_truth` +0.23%, `nurbs_invert` +0.15% and `scx-bodyq` `nurbs_cast` +0.16%: de Casteljau's halves now go through a generic split. `rise` is new (336M).

Difftest groups that read inversion (debug build), main to branch: `t_curve_query` 2.2034G to 2.2024G, `t_curve_surface` 11.4748G to 11.4748G, `t_ssi` 156.999G to 157.001G, `t_pbox` 129.047G to 129.048G, `t_rest` 10.1887G to 10.1891G (all within 0.05%). `cargo xtask diff --changed-since b1df3f63`: all pass except `t_slice7` and `t_slice` (boolean work rises on cubes, e.g. `s7-all-intersect-3-cubes` 1242 against 1068). Those fail identically on main `b1df3f63`, so they are not from this branch.

**Open.**
- Certify ColumnRise: a bound on the column's top from the patch hulls and the trim.
- No scx caller yet. In the pin, the feature holes' entry reads it; it comes with that port.
- The block's NURBS twin costs 3.6x the pin's plane op. The pin was not run on a NURBS block, so the ratio is not like for like.
## LP1-NG1b as built (12-03)

**Scope.** PF68 #24554 (short seam pieces), and the ports of #24782 and #24959 left by LP1-NG1.

**Built.** `scx_brep::seam::turn_seam` carries a seam its face's own loops split (seam/chain.rs): where the seam's pieces lie on one curve in order, used by that face alone, it keeps the first piece as the whole seam, drops the others, takes the edges between the pieces out of the seam loop as loops of their own, turns, and joins the edges at each old inner vertex (`Draft::join_edges_at_rewriting`, which lets the first use's pcurve stand in and has the caller write the faces' pcurves exactly after; the draft is put back where the writer refuses). `seam_room` with `Region::Loops` reads the same carried layout. The turn reports its joins and `carried_whole`; `turn_back` leaves such a face turned (the pieces are gone). `scx_blend::blend_with` first takes the seam off any chain that splits it at a short or closed asked edge (`seam_pieces::off_split_seams`; short is proved by a length bound from the derivative's enclosure, as the pin), maps the asks onto the joined edges, and blends on the turned body; the seam is not put back, as in the pin. A join that would run an asked edge into one not asked, or join two asks, leaves the body as given.

**Tests.** `scx-make/tests/seam_turn.rs` `a_split_seam_is_carried_whole_and_the_hole_joined` (seams 60.001, 60.0001, 99.5938: valid, agrees, joins 2/0/2, one edge per join less). `scx-blend/tests/seam_band.rs` `a_seam_through_the_opening_turns_off_its_short_pieces` (60.001) and `a_seam_touching_the_opening_turns_off_it` (60.0001), each against the twin at rel 1e-9 and face count (16545.830181382, 10 faces; they failed `Trace Folds` and `Loop` before). The pin's own #24554 truths are the notch cases, still behind BL60; these stand in.

**Ported, ignored (Open).**
- #24782 `a_swept_cut_rounds_at_the_cylinder_seam` (seam_band.rs): the swept cut builds at all six placements to the pin's 6128.769529474; the round r 0.25 of the picked edge then fails `Geom RunOut` at the edge's end at every placement, the seam far from it included, so the gap is the run-out at that corner, not the seam.
- #24959 (sheet_tube.rs, new): the open square tube's corner, alone or beside the circular tube in one two-shell sheet, does not chamfer (`Overflow Unsettled NoCrossing` on the lamina edge's face); the oversize chamfer fails the same way before its size check. scx's blend reads only the asked edges' faces, so the pin's fix (skip the untouched lamina edges' boundary tests) has no counterpart; the gap is chamfering an open sheet's corner at all.

**Left.** Seam 99.5938: the turn and joins hold (valid), the round then fails `Rail NoSeries` on the joined edge near t 3.19 (proposed PF note). Shell, offset and local callers of `seam_room`/`turn_seam` with `Region::Loops` now carry split seams they refused before.

**Cost** (instructions:u, unscaled, before at 7f75479e / after). fillets_corpus_progress 3233.3G / 3233.4G; blend_replay_progress 218.8G / 218.9G; seam_band's twin tests unchanged to 0.01G (round 129.42G, chamfer 172.20G, centred 124.59G): a blend whose asks split no seam pays one look at each asked edge's faces. The new tests: seam_band 60.001 109.35G and 60.0001 109.28G (the twin about 65G of each, the turned blend the rest; both failed before), seam_turn's split-seam test 95.49G (three bodies built, turned, checked and agreed).

## LP2-A6 as built (12-03)

Builder LP2-A6, branch `lp2a6`, on the main of LP2-A5. The last of A1 to A6 (PF97, #23155): the thread catalogue and the rest of the pin's thread code in `scx-threads`. Ported: `catalogue` (the one door over every family, with its groove, designation reading and tapped-hole drills), `tap_drills`, `custom`, and `pg` and `square`, which the catalogue lists and no earlier row took. The catalogue's rows, the tap drills' columns and the hose part of the pin's cross-family sweep are tested.

**Modules.**
- `catalogue.rs`: `Item`, `Group`, `Family`, `FamilyThread`, `Thread`, `Class`, `ClassLimits`, `Dimensions`, `TapDrill`, `Standing`, `find`/`all`/`read`. `catalogue/groove.rs`: `Groove`, the basic and modelled grooves, the drill range and the sections. `catalogue/read.rs`: `Special` (a size off the lists), `read`, `find`, `read_as_written`, `Reading`, `Misread` and every `*_spelled` helper.
- `tap_drills.rs` (ISO 2306 tables 1 to 6, handbook H28 appendix A3), `custom.rs`, `pg.rs`, `square.rs`.

**Idiom.**
- One `ThreadError`. New typed causes only: `Quantity` (catalogue, Pg, tap drill figures), `Sought` (the catalogue's lookups, tap drill and Pg/square/custom designations) and `Broken` (custom form, groove, class and drill refusals). The pin's free-text `Invalid { why }` and `NotFound { what }` strings are `Broken` and `Sought` variants; `Misread::Refused` holds a `ThreadError`.
- Units are typed. The catalogue's dimensions are `Dimensions<D>` with `D` `Inches` or `Length`, and `Measured` says which; `Thread::dimensions` gives the standard's unit and `dimensions_mm` the same times 25.4 unrounded. `ClassLimits.limits` is `MeasuredLimits` (the family's own `Limits<Inches>` or `Limits<Length>`), `limits_mm` the limits files' millimetres. Drill diameters, groove widths and sizes are `Length`; `Distance` and `Pitch` give `Item::find` its numbers in either unit. Flank angles stay `f64` degrees.
- No failing defaults: `Special` holds the family's exact numbers as whole nanometres or hundredths, as the pin's does; the pin's `Class` enums of the families with no classes (knuckle, Pg, square) are not ported, as in A3.
- Printed text beside its value: tap drill cells kept as printed are `KeptCell`s with the rule's value beside them; the probable hole is one `Hole`.
- One implementation: the Pg tap drill is the Pg family's own `basic().tap_drill`, the Acme included angle is `acme::INCLUDED_ANGLE_DEGREES` (the catalogue's constant is an alias), and `types::MAX_DESIGNATION_BYTES` is the one 64.

**Tests** (398 in the crate, 106 new, all pass). Data copies in `tests/data/threads/`: `catalogue/threads.csv` (2176 rows x 29 columns, 600046 bytes), `all/tap-drills-iso.csv` (198 rows) and `all/tap-drills-unified.csv` (719 rows), in `DATA_FILES`; the harness scans the new `catalogue` directory.
- Catalogue, row by row: `catalogue_every_row_every_column` chains the families' catalogue rows (`<family>::oracle::catalogue_rows`, test-only, new for every family) in the file's order and compares in six parts that cover each of the 63,104 cells once (57,947 compared, 5,157 named with their reason); 11 `catalogue_rows` tests and 9 `catalogue_rows2` tests check each family's rows and the tap drill columns alone (Pg, square, collected drills, none left out).
- The public view against the file (`public_view_against_the_file`: the largest difference of every column pinned), the grade A threads exactly those with class limits, every limits file through the catalogue (14,662 classes, 87 taper), conversions and find by numbers, forms and angles against the families' depth constants, items' facts, ISO 7-1 sides, sizes by numbers, a size off the lists read back, the size a cylinder takes, a face's fit, nominal and spelling, hostile input and the bounds of `find`.
- Reading: one reading per catalogue designation, the tools' designations, read as written, an inch buttress size with no basic dimensions, hostile text (and the 64-byte bound).
- Grooves and drills: the basic groove of each profile, every thread, the modelled 6g, 6h and unified 2A/2B at the middle of their class, no class, a refused class, every class, a groove's geometry, a hole's section, a tapped hole's drills and its taper classes, the default tap drill.
- Tap drills: both files every row and column, the handbook's lines, ISO's rule and its ties, the inch and pipe drills, kept cells, the hole columns, the accepted ranges, absurd input, predictions beyond the tables, three property sweeps. Pg and square: the sizes by name, the depth-factor interval, `threads-all.csv` and `tables-all.csv`; custom: a V of any angle on ISO 68-1, the other profiles at a size no standard lists, designations read back, refusals with their cause.
- Hose: `sweep_calls_every_public_function`, the pin's `hostile::hose`: every public function of `hose.rs` and its oracle called with hostile numbers, integers and text under `catch_unwind`; no answer not finite, limits pass `checked_as_thread` unchanged, basic diameters in order, every public function of the two files called (the `*_rows` generators excepted).

Not ported, on purpose:
- The pin's `hostile` sweep of the other families and of the catalogue as one cross-family harness: each family's own hostile test covers its public functions, and the harness's source scan of the pin's file layout has no scx twin; the hose sweep above is the one A5 left to this row.
- `catalogue::oracle::readings_of` is `catalogue::readings` (test-only).
- `Class` for Pg, square and knuckle (empty enums) and their `Class::name`/`side`/`Thread::limits`; the 12 ledger rows are `not-needed`.

**Cost** (`instructions:u`, test profile, `cpu_core`, one pinned core, `--test-threads=1`, best of 3; main is the base `0e91c80f`, the crate unchanged on it since).

| Binary | Main | Branch |
|---|---|---|
| `scx-threads` tests | 67.839 G | 143.900 G (+76.1 G: 106 new tests, 75.4 G, ten of them 3.6 to 10.8 G each, the pin's own sweeps of every thread and class) |

No crate depends on `scx-threads`, so no other crate's tests and no difftest group change; no kernel op or case is touched, so there is no refused case and no built case of an op. Each new test against its pin twin (the same test of the pin's kernel test binary built at opt-level 2; the pin's empty run is 2.77 M, scx's 0.86 M); the heaviest, then the ratio of the rest:

| Test | Pin | scx | Ratio |
|---|---|---|---|
| `catalogue_groove::every_class_makes_a_modelled_groove` | 10672 M | 10762 M | 1.01 |
| `catalogue::every_offered_class_gives_its_limits` | 8621 M | 8664 M | 1.00 |
| `catalogue::every_limits_file_through_the_catalogue` | 8329 M | 8028 M | 0.96 |
| `catalogue_read::designations_are_read_one_way` | 9175 M | 7862 M | 0.86 |
| `catalogue::grade_a_is_exactly_the_threads_with_class_limits` | 6012 M | 5603 M | 0.93 |
| `catalogue::the_size_a_cylinder_takes` | 5040 M | 5067 M | 1.01 |
| `catalogue::catalogue_every_row_every_column` (+ 11 `catalogue_rows` parts, 0.85 G) | 5154 M | 4467 M (+845 M) | 0.87 (1.03 with the parts) |
| `catalogue::hostile_input` (+ `catalogue_read::hostile_text_is_never_read_long` 354 M) | 4948 M | 4184 M | 0.85 |
| `properties::tap_drill_free_functions` | 3617 M | 3728 M | 1.03 |
| `catalogue::an_items_facts_are_its_threads` | 3601 M | 3611 M | 1.00 |
| `catalogue_read::designations_are_read_as_written` | 2752 M | 2801 M | 1.02 |
| `catalogue::public_view_against_the_file` | 2372 M | 2161 M | 0.91 |
| `catalogue::tap_drills_against_the_file` | 2402 M | 2024 M | 0.84 |
| `catalogue::conversions_and_find_by_numbers` | 1859 M | 1816 M | 0.98 |
| `catalogue::a_face_takes_a_thread_its_series_fits_to_it` | 707 M | 709 M | 1.00 |
| `hose::sweep_calls_every_public_function` | 49.9 M | 49.7 M | 1.00 |

Every other new test (86) is at or below 1.00x its twin; the catalogue's grooves and tapped-hole tests are 0.64x to 0.92x, the Pg, square and custom tests 0.01x to 0.37x (the pin's go through the catalogue). Four tests have no pin twin: `custom::a_v60_is_the_iso_metric_basic_profile`, `custom::the_flanks`, `pg::threads_all_has_the_ten_sizes`, `square::threads_all_has_the_22_sizes` (0.9 M, 0.9 M, 118 M and 118 M, each reading `threads-all.csv`). `catalogue_groove::the_default_tap_drill`: pin 39.7 M, scx 35.2 M (0.89x). The branch binary was measured again at the final tip (143.900 G); the library is unchanged since the table was taken.

**Ledger.** 252 rows `ported` (156 of `threads/catalogue.rs`, 27 of `custom.rs`, 21 of `pg.rs`, 17 of `square.rs`, 42 of `tap_drills.rs`), 12 `not-needed` (Pg and square `Class`, `classes`, `limits`), each target one existing scx function as a bare path (rule R8). Where the pin's one function became typed pieces, the note says which: `Special::major_value` is `major_length` (`major_inches` for an inch item), `Special::pitch_value` is `pitch_length`, `custom_dimensions` is an arm of `Thread::dimensions`.

**Open.**
- The `SCXT` record: its layout and declaration (a thread spec as a record); `scx-threads` stays free of `scx-record`.
- The link from a thread's groove to `scx_make::screw` (the catalogue gives the polygon; the screw sweep takes it).
- The pin's cross-family `hostile` harness, if a shared one is wanted (each family's own hostile test stands in).

## R10-K audit (12-03)

Row R10-K: the ledger rows (outside `solidcore-tess`, which R10-T audits) that rule R10 had marked `not-ported -> PTnn` only because their file was named by a whole-module PT row. 202 rows, 7,871 pin LOC, in 16 files: `curve/proximity.rs` (PT43), `curve/arc.rs` and `nurbs/crv_proportion.rs` (PT45), `nurbs/crv_approx.rs` (PT46), `nurbs/srf_adv/{p1,p3,p4}.rs` (PT47), `nurbs/b_spline_curve/trim_image.rs` (PT48), the two `conic_projection` and two `fit_projection` files and ops `curve_fit.rs` (PT49), `surface/b_spline_volume{,_n_lib}.rs` (PT44) and `prism/fill.rs` (PT34). None was PT42: its rows are all in `solidcore-tess`. Docs and ledger only; nothing was run except `cargo xtask pin-ledger --check`.

**Method.** Each row's pin function was read in the pin (`08ddd4cd09`) and matched to the scx code that does the same job, using the "PTn as built" sections (PT34, PT43, PT44, IN3, PT26) as the map and reading the scx function where a section did not name it. Every row now has rule `R10K` and a note saying why. A `ported`, `replaced` or `partial` target is one existing scx function (the check passes); a `not-ported` row's target is the port row below.

**Result (202 rows, 7,871 pin LOC).**

| status | rows | pin LOC |
|---|---|---|
| ported | 74 | 2,663 |
| replaced | 28 | 1,102 |
| partial | 14 | 812 |
| not-needed | 29 | 238 |
| not-ported | 57 | 3,056 |

By file: PT43 proximity, PT45 arc and proportion, PT34 fill and PT44 volume are done (the as-built sections were right: only 3 volume rows and no fill rows stay open). PT46 `crv_approx` is `replaced` by the certified `fit_within` search (FT3). PT49's fit-spline half and the planar projection core are built (PT26, IN3); the control-spline and arc projection half is not. PT47 (`srf_adv`), PT48 (`trim_image`) are mostly unbuilt. The partial rows are: `shallow` (fill, the conic-window sweep floor), `evaluate_bounding_box_simple` and `calculate_continuities_simple` (volume), `fit_splines` (both files), `eval_pt_derivs_unbounded`, `extend_to`, `extend_by_param_dist`, `grid_pts_normals`, `create_b_vectors`, `create_coons_srf`, `combine_coons`, `rebuild`, `fit_spline_bounds`. The `replaced` rows of ops `curve_fit` (`ep_curve`, `ep_curve_with_ends`) cover the fit and its certified bound, not the ops argument checks or the pairing of curve and bound, because scx has no ops layer.

**Port rows from the real not-ported behaviour (57 rows, 3,056 pin LOC).** Sizes are pin LOC of the rows still not ported. All are Sampled-or-certified decisions for the builder; none changes an existing path.

| row | what | pin rows / LOC | note |
|---|---|---|---|
| R10K1 | A certified lower bound on the radius of curvature and the speed of a UV trim's image on its surface (`trim_image.rs`: `patch_clears`, `piece_clears`, `sliver_within`, `jacobian_over`, interval-polynomial helpers, and the three rows of the file that the ledger already had as not-ported: `speed_clears_on_surface`, `image_clears`, `ImageBound::tol`). Lets a trim sharp in (u, v) but smooth on the surface (near a sphere's pole) pass the check | 13 / 513, plus 3 more rows | Not upstream. A validity check: scx-check or `scx-nurbs-surface`. Interval arithmetic already in scx (`Ivl`, `enclose`). About 560 LOC. |
| R10K2 | Projection of control splines and certified arcs between sketch planes: `classify_control`, `classify_control_at_plane`, `project_control_between`, `classify_pieces`, `one_arc_chain`, `project_arcs`, and the ops wrappers `project_control`, `project_beziers`, `project_fit`, `project_arcs`, `classify_pieces` | 11 / 391 | Finishes IN3 in `scx-planar::sketch_projection` (its module docs name these as Open). Needs R10K3's `linear_image`. About 400 LOC. |
| R10K3 | Compact and certified fit-spline controls: `fit_splines` as compact chord-knot controls split to a control limit, `compact_fit` (accepted only after a whole-Bezier coefficient certificate), `check_control`, `homogeneous_controls`, `linear_image`, `bezier_scalar_range`, `reversed_metadata` | 9 / 354 | In `scx-planar::spline` beside `fit_pieces`. The certificate is the bound `compact_fit` needs, so it can be certified rather than Sampled. About 350 LOC. |
| R10K4 | Surface extension by a parameter distance with the G1, ruled G1 (#21383), G2 (rational, Shetty-White) and C-max continuations (`extend_rec` and its helpers); a surface point and derivatives outside the domain (`eval_pt_derivs_unbounded`); the grid of points and unit normals with pole handling (`grid_pts_normals`) | 6 / 621, plus the 3 partial rows | scx's `NurbsSurface::extended` is the C-max kind only (every-order smooth). A builder should decide whether G1/G2 extension is wanted before staffing: the app call sites are `BSplineSurface` and the offset surface's pending extension (check by grep before spawning). About 700 LOC. |
| R10K5 | NURBS surface constructions from curves: swung surface (`create_swung_srf`, 30 lines), translational sweep surface (`create_trans_sweep_srf`, 27 lines), skin along a spine with derivative options (`create_skin_spine`, 310 lines), and cross-boundary derivative strips from a vector field | 4 / 420 | Smallest first: the two sweeps are about 60 lines of net arithmetic in `scx-nurbs-surface`. About 450 LOC. |
| R10K6 | Sweep frames along a NURBS trajectory: B vectors (projection normal) with the closed-curve correction (#18117), the rotation rate of change (curve, up and rotation-minimising z), and the cross-tangent curve and row | 6 / 198, plus 2 partial rows | `scx_surface::frames` covers a path of lines, arcs and screws only. About 300 LOC; belongs with R10K5's skin along a spine. |
| R10K7 | The bicubic Coons patch with cross-boundary derivatives: boundary and cross-boundary derivative curves, their approximation, derivative strip and weight-scale adjustment, and the bicubic combination | 5 / 519, plus 2 partial rows | `scx_make::patch::coons::coons` is the bilinear G0 patch. Ledger note on WR-547/613 (PT67b) says the corner fallback's one bicubic patch is not in scx. Check whether the fillet corner needs it before staffing (it is the only pin caller besides the NURBS library). About 600 LOC. |
| R10K8 | B-spline volume leftovers: `fixup_knots`, the iso-parametric curve of a volume, the geometric continuity scan | 2 / 21, plus 1 partial row | Small, about 150 LOC. Beyond the pin's own use (`USE_VOLUMES` is off in the pin, so most of the volume code there is a stub). Lowest priority. |
| R10K10 | `as_itself` of ops `curve_fit`, and the fixed degree-and-span rebuild and fit-point bounds of `rebuild` and `fit_spline_bounds` | 1 / 19, plus 2 partial rows | A thin ops-level wrapper over `scx_nurbs::fit` and `scx_nurbs::deviation`; only if an app-facing ops layer is built. About 100 LOC. |



**Order by value.** R10K1 is a validity check the pin has and scx lacks (the pin uses it so that a trim sharp in (u, v) but smooth on the surface passes test 13; whether scx refuses such a trim today is unchecked); R10K3 then R10K2 finish IN3's open half and are mostly mechanical; R10K5 and R10K6 are the NURBS constructions with no scx counterpart; R10K4 and R10K7 are large and have no known corpus case, so check the corpus before staffing them; R10K8 and R10K10 are tail.

**Not touched.** The `solidcore-tess` rows (R10-T). The 3 PT-tagged rows of `trim_image.rs` that already had no rule (`speed_clears_on_surface`, `ImageBound::tol`, `image_clears`) stay as they were; R10K1 names them.

**Ledger.** 202 rows moved from rule `R10` to `R10K`. `cargo xtask pin-ledger --check` passes (33,431 pin functions, 35,084 rows).
## R10-T audit (12-03)

Docs only. Rule R10 marked 197 open rows of `solidcore-tess` `not-ported -> PTnn` only because their file was named by a whole-module row (PT1 to PT5, PT28, PT42). The rows were read function by function against the pin (`solidcore-tess/src`) and `scx-tess` / `scx-mesh` as they now stand (PT-tess, PT-tess2, PT5, PT5b and PT5c as built). Each row's rule is now `R10-T`, its target a single scx function (or a port row for `not-ported`), and its note says why.

**Counts (197 rows).**

| status | rows | meaning here |
|---|---|---|
| ported | 13 | `plan`, `extent`, `MeshTolerance` constructors and `key`, `Mesh::faces_with_triangles` and `transformed`, `PreviewBudget` and its `over` |
| replaced | 120 | done another way in scx's design: see the three themes below |
| partial | 7 | named gaps in the note: `sample_edge_sized`, `bisect_at`, edges `insert`, `closed_boundary`, `spec::mesh`, `Collapser::collapse` and `collapse_with` |
| not-needed | 22 | pin plumbing with no scx counterpart (component picks, error text, structured-grid and evaluator adapters, optimal-point placement) |
| not-ported | 35 | behaviour scx lacks: the five port rows below |

**Why most rows are replaced.**
- *The mesh is proved, not sampled.* The pin's grid, sag refinement, flips and seed lattice (`grid`, `uv`, `sag`, `size`, `fastest`, `mesh_seeds`, `graded`) are one job in scx: `Grid::lattice` and `curved::refine` lay and refine from interval enclosures of the chord and turn, then `cdt::triangulate` makes the Delaunay triangulation. The pin's `relax_crowded_faces` has no scx twin: scx keeps the angle bound and refines.
- *Trims are read, not projected.* The pin projects each 3D loop to uv and repairs seams, poles and period copies (`seam`, `polygons`, `open_at_pole`, `holes_beside_outer`, `point_loop_has_area`, `cutgrid`, `pieces`, `coons`). scx loads each trim's own pcurve (a seam is two pcurves a period apart, a pole vertex is marked), so those repairs, and the Coons and trimmed-grid fast paths, are not needed. The Coons and structured paths are speed only: no port row unless profiles ask for one.
- *Options and plan.* `MeshSpec` is `TessSpec::with_min_angle`; `TessPlan` has no uv stage, because scx evaluates as it meshes and `plan` returns the `Mesh` and `PlanStats`. `shape.rs`'s dynamic triangulation (`Mesh::locate`, `insert`, `flip`) is replaced by `shape::points` adding points and `cdt` triangulating again.
- *Display simplification.* `scx-mesh::reduce` is the pin's `mesh_reduce` (ME7), a different module from `solidcore-tess::simplify`. It does the same quadric-ordered collapse, but under stricter guards (fold limit 18 degrees against the pin's 80, creases and boundaries kept, exact crossing test) and only to one target with every position an input's. The pin's `Quadric::best` (optimal vertex placement) is not-needed for that reason and may be revisited. The level error (`Surface::deviation`) is replaced by the certified `mesh_hausdorff`.

**Port rows (real not-ported behaviour).** Sizes are the pin's lines of the functions named and an estimate for scx, which re-expresses them in its own design. None is started.

| row | what it does | pin lines / est | ledger rows | evidence and order |
|---|---|---|---|---|
| PT2u | Repair a face boundary that crosses or touches itself or sits on one point: find where boundary chords cross in uv (period copies, poles), insert shared curve nodes there for every face of the edge, snap touching edges to a common node, split thin two-arc loops, and weld two boundary points at one uv (pole copies, loops touching at a vertex). scx refuses these as `TessDefect::Crossing` or `Duplicate` | about 770 / 700 to 900 | 18: `untangle`, `crossing_parameters`, `snap_touches`, `touch`, `inside_out`, `split_thin_loops`, `tangle::*` (8), edges `insert_crossings`, `snap`, partial edges `insert` and `closed_boundary` | PT-tess2's probe of 744 bodies found Crossing 8, Duplicate 3, Crack 4, all on blend and fillet bodies. First step: run the pin recorder on those bodies to see which the pin builds; stop if it also fails them |
| PT5d | A size function: `TessSpec` gains a typed per-point longest side (the pin's `size_at`), read by edge sampling (`sample_edge_sized`, `bisect_at`, `local`), the lattice and shaping, with the existing `with_edge_length` as its constant case | about 150 / 200 | `size::local`, partial `sample_edge_sized`, `bisect_at`, `spec::mesh` | The app mesh path is the only caller. Small |
| PT5e | Pole caps under min-angle shaping: fan a pole's cap from the pole with a ring whose segments keep the angle, split ring sides at their off-centre, and name a cap too far out. scx now exempts pole triangles from shaping | about 480 / 400 | 10: `pole_caps`, `ring_*` (4), `cap_ring`, `cap_fan`, `shape::off_centre`, `split_ring`; `ring_off_boundary` | Only meshes made with `with_min_angle` differ; low priority |
| PT28 | Display isoparm lines of a face: `u_count` and `v_count` evenly spaced lines in the parameter box, cut by the face's triangles in uv and mapped onto them, joined across shared sides, carried into a pole, with period copies on a closed direction | 223 / 300 | 5: `isoparms`, `copies`, `Crossing::nodes`, `Triangles::line`, `to_pole` | Needs the face's per-node uv, which `Mesh` does not keep: add a plan variant (or a per-face uv list) first. 2 `iso_curves` and 2 `iso_grid` call sites outside the kernel |
| PT42a | Display levels of detail: one run of `scx_mesh::reduce` per descending target count, skipping a level not at least a fifth smaller, each level's error monotone and certified by `mesh_hausdorff` (or the cheaper `vertex_distances` for display), with the facet-order weld of `levels_from_indexed_facets` and the 50 million triangle cap | about 150 / 150 to 250 | 3: `make_levels`, `levels_from_indexed_facets`, `Collapser::level` | The viewport calls `simplify::levels`. Thin driver over existing code; the pin's optimal vertex placement is not part of it |

**Not a port row.** The pin's structured-grid and Coons meshing for four-sided faces, the sag flips, and the pin's lenient fill of an unmeshable face are replaced or refused in scx's design; a Coons speed row would be opened only from a profile.
