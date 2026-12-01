# 80 - Steps 9 and 10: the idiom hunt ahead of the blend and the offset

> **Revised 11-29 after review.** This revision applies every blocking and should-fix finding of
> review-80 and the coordinator's 11-29 rulings for 78 to 80 (the rulings win where they differ
> from review-80). The main changes:
>
> - BL3a is dropped: the intervals, series and Taylor models are in `scx-num` since 11-26 (05).
>   `tay.rs` goes to BL2 and `feet_tm.rs` to BL3, both in `scx-surface` (04 row 87).
> - The per-definition `OnceLock` station memo is replaced by a station cache the caller owns.
>   The equal-area weight is an exact solve keyed by (order, α) with a memo local to the call.
> - BL5 maps `FilletSection` onto `(Size, Section)`, with a chord-width size.
> - The flag list is corrected from `K/kernel/fixes`. Six flags were retired, the site counts are
>   fixed, and the pin's default is the upstream path. The difftest runs the pin with
>   `UpstreamFixes::all()`.
> - Old-class corners go through the Setback, with an `Unproven` N-sided fill as its last step
>   (04 row 113, ruling H). `Unsupported` is the answer only where even that fill is not built.
>   BL14 is split, and BL22 handles the chamfer corners the pin sends to old patches.
> - Rows that need unbuilt step-5 or step-7 work are split into an analytic-now row and a
>   NURBS-later row, each naming what it waits on (ruling I).
> - The BL18 gate has an exhaustive `classify`, and every result that moves from the pin is
>   checked against truth. At BL9 it is only a progress count.
> - OF1's exact identity is limited to the circle and the exact classes. Every other blend offsets
>   as `Definition::Offset` of the blend.
> - Renames and moves:
>   - The layers row is LY4 (ruling A).
>   - BL19 extends 78's LO6 entry and adds no second API (ruling B).
>   - The analytic surface offset is OF2a, in `scx-surface` (ruling C).
>   - Move-with-reblend is new row BL27 (ruling F).
>   - Missing pin work has rows BL21 to BL26.
> - The seven proposed 04 rows are amended to review-80's verdicts. Open questions are marked
>   answered where they are.

Written for solidcorex, 2026-11-29. Step 9 of 01 §10.2 is layer 10, `scx-blend`, with the new
fillet system only. Step 10 is layer 11, `scx-offset`. The gates are:

- **Step 9:** every corner the pin's old classes took is built, and none is refused. Where its own
  event is not built, the corner goes through the Setback's last step, an N-sided fill answering
  `Unproven`. It is `Unsupported` by name only where even that fill is not built (04 row 113).
  Results that move from the pin are checked against the truth (01 step 9).
- **Step 10:** a G2 round that is offset and then reblended stays G2.

This note does for steps 9 and 10 what 75 did for step 7. It builds on two earlier notes and does
not repeat them:

- 61 is the blend and offset plan: the module map (§0.3), the entry points (§0.4), the fallbacks F1
  to F16 (§0.5), the not-ported list (§0.7) and the truth checks (§4.4).
- 76 is the corner census. It gives the line count of each corner path, the census of cases, and
  the order in which the corner events are built (04, 11-28).

The note is organised by module family, not by crate. For each family it gives:

1. what the pin does, its size and its callers;
2. the lessons the pin records;
3. the idiom hazards, with file and line;
4. which tests assert truth and which only assert the pin's output;
5. the performance traps;
6. what the family needs from lower layers, and which rows it waits on;
7. the proposed Rust shape.

The rest of the note is laid out as follows:

- §1.3 is the capability ledger.
- §7 is the task table (BL for blend, OF for offset) and §7.1 is the graph.
- §8 gives the truth tests for each task.
- §9 holds the open questions, §10 the case against this plan, and §11 the proposed 04 rows.

- **Labels** (as in 57, 63, 72, 74 and 75):
  - READ: read from the pin's code or docs.
  - MEASURED: counted here; §0 gives the method.
  - JUDGED: a design judgement.
- **Pin paths.**
  - `K/` is the pin kernel's `src/` and `O/` is `solidcore-ops/src/`.
  - `BL/` is `K/blend/` and `OF/` is `K/offset/`.
  - `FE/` is `BL/fillet_executive/` and `OX/` is `OF/offset_executive/`.
  - Line numbers are at the pin commit of 63 (the same pin 61, 75, 76 and 77 used).
- **The pin was not built or run.** It was read with grep, sed and wc only. Its licence is
  Apache-2.0.

## 0. How the counts were made (MEASURED)

The columns of the table below were counted with 75 §0's definitions, by grep over each family's
directory and its top-level `name.rs` file:

- `wc -l` counts every `.rs` file, tests included.
- "Non-test" means above each file's first `#[cfg(test)]`.
- A **swallow** is a non-test `.ok()`, `unwrap_or*`, `Err(_) =>` or `let _ =`.
- "`&mut Kernel`" and "`&mut Brep`" count those strings on non-test lines.
- A **literal** is a float literal below 1e-2 on non-test lines.
- Unit tests are the `#[test]` items. Integration tests are the `#[test]` items in the ops
  `tests/` files the family's entries reach.
- The counts are grep counts. They were not read one by one, except where this note lists a site
  by line.
- The table's counts were taken with a slightly wider pattern than the one above. Re-running the
  narrower grep gives smaller numbers in places: `fillet_solver` swallows 27 against 43, and
  `blend_setback` literals 59 against 74. `fillet_section` gives the same counts both ways
  (96 and 68). Read the columns as rough sizes, not exact counts.
- The definition row's swallow, `&mut` and literal counts cover `fillet_section` only.

| Family (§) | Pin files | Lines | Non-test | Swallows | `&mut Kernel` | `&mut Brep` | Literals |
|---|---|---|---|---|---|---|---|
| Blend definition and section (§2) | `BL/fillet_section/`, `K/surface/procedural_blend*` | 22,342 + 8,428 | 15,772 + 7,696 | 96 | 1 | 0 | 68 |
| Station, trace, intersector (§3) | `BL/fillet_solver`, `fillet_standard_solver`, `fillet_custom_solver`, `fillet_intersector` | 43,582 | 31,011 | 86 | 2 | 71 | 31 |
| Face insertion, session, geometry (§4) | `FE/`, `BL/fillet_geom` | 84,967 | 69,431 | 275 | 384 | 220 | 64 |
| Corner events (§5) | `BL/fillet_corner`, `blend_corner`, `blend_setback`, `fillet_tangent_rollover` | 54,382 | 46,727 | 108 | 7 | 105 | 143 |
| Exact rounds (§2.6) | `BL/fillet_exact*`, `BL/exact_round` | 8,526 | 6,985 | 31 | 0 | 2 | 24 |
| Overflow (§6) | `overflow`, `cliff_overflow`, `law_corners` | 2,802 | 2,718 | 3 | 4 | 13 | 8 |
| Room, refusal, carried, chamfer side, checks | six small modules | 3,064 | 2,556 | 2 | 0 | 17 | 3 |
| Recognition and removal (§6b) | `fillet_removal`, `identify_fillet` | 5,858 | 5,471 | 46 | 18 | 36 | 0 |
| Not this step | `feature_executive`, `hcr`, `weld_bead` | 6,921 | 6,392 | 77 | 48 | 43 | 9 |
| **blend/ total** | | **232,752** | | | | | |
| Offset faces and geometry (§6c) | `OF/offset_faces.rs`, `offset_geometry_creation.rs`, `curve_on_surfaces`, `construction` | 17,704 | 14,177 | 72 | 8 | 16 | 13 |
| Offset executive (§6d) | `OX/` | 32,567 | 17,418 | 80 | 55 | 77 | 9 |
| Shell, thicken, thin features (§6e) | `shell_seams`, `thin_features`, `wall_room` | 1,492 | 1,078 | 4 | 9 | 6 | 7 |
| Not this step (scx-taper) | `OF/draft.rs` | 1,910 | 1,243 | 1 | 0 | 1 | 11 |
| **offset/ total** | | **53,729** | | | | | |

**Ops layer** (READ, `wc -l`):

| File | Lines |
|---|---|
| `O/blend.rs` | 3,412 |
| `O/blend/exact_round.rs` | 1,196 |
| `O/blend/room.rs` | 152 |
| `O/blend_definition.rs` | 56 |
| `O/round_face.rs` | 418 (seat probes, `solidcore::teeth::round_face`; not a blend caller and not step 9) |
| `O/offset.rs` | 796 |
| `O/offset/surface.rs` | 142 |
| `O/offset/tests.rs` | 3,588 (73 tests) |

**Tests** (MEASURED, `#[test]` count):

- Unit tests: 873 under `BL/` and 335 under `OF/`.
- Ops integration tests by file:
  - `tests/blend.rs`: 104
  - `tangent_rollover.rs`: 59
  - `blend_surface.rs`: 20
  - `blend_chamfer_corner.rs`: 13
  - `blend_hollow.rs`: 11
  - `blend_crossing.rs`: 8
  - `turn_over.rs`: 5
  - `blend_room.rs`: 4
  - `offset_history.rs`: 4
  - `offset_surface.rs`: 4
  - `blend_overflow_first.rs`: 3
  - the four `round_*` files: 6
- The fillets corpus has 326 cases (76).

The 01 row sizes are 150,425 lines for `scx-blend` and 36,702 for `scx-offset`. They are what is
left once the moves in 01's area table are made. Those moves are:

- the section's general numerics go to `scx-num`. This was done 11-26: `interval.rs`,
  `series.rs` and `taylor_model.rs` are built (05). The section-specific `tay.rs` and `feet_tm.rs`
  stay with the definition in `scx-surface` (04 row 87);
- the definition, station, section and certificate go to `scx-surface`;
- removal and identification go to `scx-local`;
- `hcr` goes to `scx-hlr`;
- the weld bead goes to `scx-weld`;
- `draft` goes to `scx-taper`;
- the Bernstein construction goes to `scx-algo`.

## 1. Shapes common to steps 9 and 10, and the rulings

### 1.1 What the pin does on every path (READ)

- **Refuse, then try again on a copy.** Three passes in `O/blend.rs` each run a whole second call
  on `brep_copy` of the untouched input. If the second pass fails, the first call's refusal
  stands.
  - Overflow goes first. `fn overflow_first` (`O/blend.rs:1316`) is called at `:2136`. The
    `may_go_first` setup is at `:1984-2021`. It is switched by `const OVERFLOW_GOES_FIRST: bool
    = true` at `:1207`.
  - The roll-over is built in two passes after the corner step refuses: `:2030-2080`. It is
    accepted only after `proved_as_given`.
  - The "chain alone" second pass runs after a refusal: `:2079-2095`, `chain_alone` at `:1470`.
  - `brep_copy` is also called at `:2372` and `:2448`. `without_splits_at_picks` (`:2285`) works
    on a copy as well.
  - In each case the kernel's face log and the session's note are saved and put back
    (`k.blend_face_log`, `:2038`, `:2073`).
- **Try-chains of builders.** 61 §0.5 lists them:
  - F1: `c3_try_analytic` and the exact-class ladder (`BL/fillet_solver/p4.rs:504-507`,
    `:2220-2265`; `BL/fillet_geom/p3.rs:1319`).
  - The exact-round ops front (76 front 2) hands any other case, or a result that does not
    finish, to the sessions. It is a fallback.
  - F4 (`FE/session.rs:2504`) is an old-class route, not a retry. A chamfer corner that the
    chamfer event declines "stays the pinned 3x3 one". The event declines it when an edge is not
    straight, a face is not a plane, or the chamfer is not of constant width.
  - F5 and F11: the Setback falls back to a patch (`FE/session.rs:3185`, `:5811`;
    `BL/blend_corner/setback.rs:1192-1340`). `classify_setback` (`:1192`) takes `b: &mut Brep`,
    so the pin's classifier mutates the body. It returns `None` for 13 reasons, listed in 61 F11.
    They include unequal radii, chord or variable rounds, B-spline faces, a curved edge between
    planes, mixed kinds, and G2 beside a curved face. Each `None` leaves the corner as the old
    NxN patch.
  - F14: four or more non-coplanar chamfers become bilinear patches, and three chamfers of both
    convexities are refused.
  - F15: the setback-scale search is "monotonicity checked, not proved"
    (`BL/blend_setback/scale.rs:255`, `:322`, `:339`, `:526`).
  - F16: G2 corners build only with fit exact. Reduce and taper fail, and the session retries the
    fit.
  - F12: the Ball's closed form tried first (`BL/blend_corner/ball.rs:574`).
  - F6: the Coons patch for a three-edge cap (`BL/fillet_geom/p3.rs:1334`, `:1431`).
  - 76 Q2 found that the End three-edge cap reaches the old Coons patch at `p3.rs:2155` in 5
    corpus cases.
- **Upstream-fix flags select old paths.** The pin's `UpstreamFixes` default (`K/kernel.rs` near
  1076) is "all off by default (upstream behaviour)". The app preset is `UpstreamFixes::all()`.
  So the default is the old path, and the app runs the fixed path. The difftest runs the pin with
  `UpstreamFixes::all()`, the app preset, because that is the behaviour we port.
- **The live flags** are the 11 files in `K/kernel/fixes`. Six of them are blend or offset flags:
  - `fillet_exact_round_classes`: 2 non-test sites (`BL/fillet_solver/p4.rs:504`,
    `BL/fillet_geom/p3.rs:1319`).
  - `fillet_trace_reaches_rails`: 5 (`BL/fillet_solver/p2.rs:2421`, `:3741`;
    `FE/session/finish.rs:1807`; `FE/p3.rs:4787`; `FE/session/trace_reach.rs:250`).
  - `fillet_knife_edge_rounds`: 4.
  - `fillet_chamfer_cone_on_arc`: 2.
  - `fillet_patch_keeps_fillet_edges`: `FE/p3.rs:4145`, `:4148`.
  - `offset_extension_as_itself`: `BL/fillet_solver/p4.rs:2366`, `:5088`, and
    `K/surface/offset_surface.rs`.
  - `offset_extension_from_base`: 6 sites in `K/surface/offset_surface.rs`.
  - The other live files (`closed_smooth_pole_tangent_limit`,
    `edgeuse_convexity_propagates_step_off_failure`, `keep_exact_pcurves`,
    `linear_sweep_arc_is_cylinder`) belong to earlier steps' crates. Their fixed path is ported
    there.
- **Retired flags**, named only in doc comments. Their fixed path is the pin's only path:
  - `fillet_cliff_overflow`;
  - `fillet_refuse_rails_leaving_faces`, and the `fillet_refuse_*` in the `NoRoom` doc;
  - `fillet_mitre_concave_face_corners` (`BL/fillet_corner/topology.rs:32`, "formerly");
  - `fillet_removal_takes_ring_fillets` (`BL/fillet_removal.rs:40`, "formerly");
  - `offset_resolve_crossing_loops` (`OX/crossing_loops.rs:20`, "always on ... until that flag
    was retired").
- **State on the kernel, shared across calls.**
  - The station memo: `K/kernel.rs:1374` (`blend_station_memo`, 4 slots).
  - The equal-area thumbweight memo: `:1390` (`blend_w_memo`).
  - The memo is emptied by an operation-scope depth counter held on the kernel
    (`BL/fillet_section/section.rs:401-420`, `OperationScope`).
  - The net tolerance scope: `NetScope::within_mut` (`FE/session/finish.rs:912`, `:1000`). It is
    the fork's `SmBlendNetScope` depth, a global there, with the caller's tolerance
    (`K/kernel.rs:1359`, `blend_net_tolerance` near `:1364`). While the scope is open, a blend
    evaluates as its certified net wherever the bound is within tolerance. That applies to every
    surface evaluation, not only `to_nurbs`.
  - A certificate behind interior mutability:
    `BL/fillet_geom/tangent_end_rib/certificate.rs:130`, `Box<RefCell<GnDefFace>>`.
- **Mutation everywhere.** The blend counts are 380 `&mut Kernel` and 133 `&mut Brep` parameters
  in `FE/` alone. Every session step mutates the body it reads.
- **The offset's gap fill falls back to a pipe.** `OX/p1.rs:1608-1650` works like this:
  - When either side's gap fill fails (`Err(_) => problems = true`, `:1617`), a pipe of the offset
    distance is swept along the edge's trimmed NURBS curve (`create_pipe_sweep`, `:1636`).
  - That pipe is a rounded join used as a fallback, which 01's `scx-offset` row forbids. The
    comment says "the faces it makes are not used", yet the pipe is built into the offset B-rep,
    so removing it changes the output in those cases.
  - Four sites read a step's failure as "did not apply" (`ignored_unless_defect`, defined at
    `OX/p1.rs:86`; called at `OX/p2.rs:903`, `:920`, `:1072`, `:1334`).
- **Reblend forces a circle.** `OF/offset_faces.rs:1079` (`reblend`) pushes
  `FilletSurfaceGeneratorType::Circular` for every blend it puts back (`:1108`), whatever section
  the blend had. This is 61's F9.
- **Removal grows faces without recertifying.** `BL/fillet_removal.rs:1782` (`grow_face`) extends
  a neighbour's domain and writes it, with no new bound. This is 04 row 93.
- **Caps that end work with a refusal.**
  - `OX/reach.rs:888-891`: `MAX_HALVINGS` = 40, `MAX_PIECES` = 4096.
  - `OX/reach.rs:2019-2022`: `MAX_INTERVAL_HALVINGS` = 40, `MAX_INTERVALS` = 2^14.
  - `OX/step_gaps.rs:59`: `MAX_GAP_PASSES` = 64.
  - `O/blend.rs:174`: `MAX_SIZE` = 1e6.
  - `O/blend.rs:181`: `MAX_LAW_RADII` = 100.
- **Sampled acceptance.** `O/blend.rs:176-178` checks a variable round's law against its band's
  room at `LAW_STATIONS` = 32 stations.
- **Mode flags in the ops signatures.**
  - `thicken(body, thickness, symmetric: bool)` (`O/offset.rs:583`).
  - `Corners{Filled, Open}`, `Turn{Mitre, Swept, Auto}` and `ChamferCorner{Mitre, Facet}`.
  - `Blended { dropped: Vec<bool>, .. }` (`O/blend.rs:185-303`).
  - `offset_faces(body, order, faces, distance: f64)` takes one distance for all faces.
- **Refusals as the result.** `O/blend.rs:433` `Refusal { TooLarge, SetbackTooShort, NoRoom,
  CornerUnsupported }`. The first two carry the largest size that works. `session_refusal`
  (`:569`), `failure` and `session_failure` (`:1616`, `:1633`) map the session's state onto it.

### 1.2 Rulings for steps 9 and 10 (JUDGED)

75 §1.2 R1 to R10 apply unchanged:

- no retry;
- no tolerance ladders;
- build exactly;
- choose before building;
- caps become the budget;
- results are `Made`/`Done`;
- no global modes;
- reads take `&Brep`, writes go through a `Draft`;
- sampled acceptance becomes a proof.

Steps 9 and 10 add these rulings:

- **R11. One corner event, one builder.**
  - The corner classifier decides the event from the geometry before anything is built. The event
    is one of End, Join, Turn, Ball, Chamfer, Roll-over or Setback, with its sub-kind.
  - A built event either succeeds, or answers with a typed cause that names the event and the
    size that failed.
  - No event falls back to another event or to an old patch.
  - `classify` is total. It is an exhaustive `match` over the event definitions, with no arm that
    refuses, and its completeness is argued from those definitions, not from the corpus.
  - A vertex whose own event is not built yet goes to the Setback, ending in its N-sided fill
    (`Unproven`). That is the planned route of 04 row 113, decided by `classify`; it is not a
    retry after a failure. Only where even that fill is not built is the answer
    `Unsupported::Corner { event, sub }`. It is never a refusal.
- **R12. Overflow and roll-over are decided, not retried.**
  - The trace finds where a round leaves its support faces (§3). The overflow and roll-over cases
    are classified from that, and from the edge graph, before any face is inserted.
  - Their order of building is part of the plan the classifier returns.
  - There is no `brep_copy` and no second pass.
- **R13. The section is data from the request to the record.**
  - `Section` (04, 11-27) is carried by the blend definition, stored exactly in `scx-record`
    (01's row: exact procedural records), and read back by reblend and removal.
  - Size is separate from shape. The request is `(Size, Section)`, and a chord-width size is a
    `Size`, not a `Section`.
  - Nothing substitutes another section.
- **R14. The rounded join is a mode the caller names.**
  - `Join::Extend` (faces meet) and `Join::Round` (slabs, tubes, balls) are separate builders.
  - A gap that `Join::Extend` cannot close answers `Unsupported::Join { edge, why }` with the size
    that failed.
- **R15. Memos are owned by the call, never by the kernel or the shared definition.**
  - The station cache is a value the caller owns: `Blend::station_in(&self, t, &mut
    StationCache)`. It is local to one trace or one corner build and dropped with it. The
    definition holds no cache, so it stays immutable, `Send + Sync` and cheap to share. Its
    `PartialEq` and `Clone` compare and copy geometry only.
  - The equal-area weight is an exact solve keyed by (order, α), with a memo local to the call. A
    hit equals a fresh solve, as the pin's `ThumbweightMemo` keyed by (order, exact bits) does
    (`BL/fillet_section/section.rs:383`). A process-wide table may serve only as a seed for a
    certified refinement, never as the value.
  - A blend face carries its certified net with the per-span bound (04 row 93) as its surface,
    and the definition as its record. Every reader (SSI, tessellation, measure) names which one it
    reads. The net's tolerance is a parameter of `to_nurbs`, not a scope.
  - This removes `K/kernel.rs:1374`, `:1390`, the scope counter, `NetScope` and the `RefCell` at
    `tangent_end_rib/certificate.rs:130`.
- **R16. Accuracy is reported only as a certified upper bound** (75 R10, ruling J). An `Unproven`
  result carries a bound only where one is certified. Otherwise it carries none, and no measured
  or sampled value is reported in its place.
- **R17. Operations do not run the result contract** (04 row 106). The tests run it on what the
  operations return.

### 1.3 Capability ledger (READ the pin's pub items and ops entries; JUDGED homes)

| Pin entry | Pin site | Home | Task |
|---|---|---|---|
| `Blend::{Round, Curvature, Chord, Chamfer}` sections | `O/blend.rs:185` | `scx_surface::blend::Section` (04, 11-27) | BL2 |
| the blend surface's station, section, net and certificate | `BL/fillet_section/`, `K/surface/procedural_blend.rs` | `scx_surface::Definition::Blend` | BL1, BL3 |
| exact rounds (cylinder, torus, sphere, cone) | `BL/fillet_exact*`, `O/blend/exact_round.rs` | `scx_surface::blend::exact` (decided before building) | BL4 |
| `fillet_sheets` | already in `scx-make` (`sheet_blend/fillet.rs`) | moved onto `(Size, Section)` and `Definition::Blend` | BL5 |
| `blend`, `blend_ordered`, `blend_with` | `O/blend.rs:1702`, `:1740`, `:1770` | `scx_blend::blend` | BL8c, BL18 |
| exact-round ops front | `O/blend/exact_round.rs` | none: BL4 decides the exact round before building, and the general path is never a fallback for it | BL4, BL9 |
| `without_splits_at_picks` | `O/blend.rs:2285` (on a copy) | a `&Brep` read inside the plan, no copy | BL18 |
| `edge_faces_along`, `edge_faces_along_ordered` | `O/blend.rs:2592`, `:2600` | `scx_blend::query` (`&Brep`) | BL18 |
| `Refusal`, `session_refusal`, `failure`, `session_failure` | `O/blend.rs:433`, `:569`, `:1616`, `:1633` | `BlendError` variants with named sizes (`TooLarge { largest }`, `SetbackTooShort { largest }`, `NoRoom { need, have }`); `CornerUnsupported` becomes `Unsupported::Corner` only where the N-sided fill is not built | BL18 |
| `fillet_classification` | `BL/fillet_classification.rs` (262) | read into `classify` | BL9 |
| `chamfer_sides*` | `O/blend.rs:2849-2955` | `scx_blend::blend` with `Section::Chord` or `Chamfer::{Distances, DistanceAngle}` | BL17 |
| `fillet_variable*` | `O/blend.rs:3151-3277` | `scx_blend::blend` with `Size::Law` | BL17 |
| `SetBack`, `Corners`, `Turn`, `ChamferCorner` | `O/blend.rs:200-270` | `BlendOptions` fields as enums; `Corners::Open` is End Open (BL15) | BL9-BL15 |
| `band_room`, `carried_faces`, `tangent_chain`, `edges_share_wedge` | `O/blend.rs`, `O/blend/room.rs` | `scx_blend::query` (reads, `&Brep`) | BL18 |
| `delete_fillet_chain`, identify | `O/blend.rs:108`, `BL/identify_fillet` | 78's LO6 entry in `scx-local` (analytic kinds by predicate, step 8), extended in step 9 with stored definitions and BL4; one entry, one signature | 78 LO6, BL19 |
| move faces with their blends | `O/offset.rs` `offset_faces` remove-and-reblend shape | `scx_blend::move_faces` (translate and rotate, then reblend; ruling F) | BL27 |
| `blend_definition::{definitions, adopt}` | `O/blend_definition.rs` | record read and write of `Definition::Blend` | BL20 |
| `offset_faces` | `O/offset.rs:516` (one distance) | `scx_offset::offset_faces` with a distance per face (new) | OF2, OF3a, OF6 |
| analytic surface offsets | `OF/offset_geometry_creation.rs` closed forms | `scx_surface` offset of plane, cylinder, cone, sphere, torus; called by 78 LO4 and OF2 | OF2a |
| `outline_touch` | `O/offset.rs:136` | `scx_offset` read | OF3a |
| `refuse_draft_closing_wall` | `O/offset.rs:81` | `scx-taper` with draft (step 8, not here) | — |
| `shell` | `O/offset.rs:471` | `scx_offset::shell` | OF5 |
| `thicken`, `offset_sheet` | `O/offset.rs:583`, `:618` | `scx_offset::thicken(Thicken::{Out, In, Both})`, `offset_sheet` | OF5 |
| `offset_surface`, `certified_offset_net` | `O/offset/surface.rs:39`, `O/offset.rs:118` | `scx_surface::Definition::Offset` (77 PK2) and its `to_nurbs` | OF7 |
| offset of a blend surface | `K/surface/procedural_blend/offset.rs:40`, `:201-208` | `Blend::offset` exact for a constant circle on non-B-spline supports and the exact classes only; every other blend as `Definition::Offset` of the blend (PK2) | OF1, OF2 |
| rounded join | the pipe fallback, `OX/p1.rs:1608-1650` | `scx_offset::Join::Round` | OF4 |
| `draft` | `O/offset.rs:723`, `OF/draft.rs` | `scx-taper` (step 8, not here) | — |
| `hcr`, `weld_bead`, `feature_executive` | `BL/` | `scx-hlr`, `scx-weld`, `scx-local` (not here) | — |

**Not ported (04 row 112), so no builder ports them by accident:**

- the analytic try-chain (`c3_try_analytic`);
- the old Linear and Circular section classes;
- the old 4x3, 3x2, Nx2 and NxN corner classes;
- the Eiffel tower and secant solvers;
- recognition and removal that work on old sections only.

## 2. The blend definition and the section generator (`scx-surface`)

77 §3.1 and its Q1 leave `Definition::Blend` to step 9. 01 §10.2 step 5 lists it as step-5 work.
This section closes that gap: the definition, the section generator and the certificate are rows
BL1 to BL4 here, in `scx-surface`, and nothing in step 5 owns them.

### 2.1 What the pin does (READ)

- **The station** (`BL/fillet_section/station.rs`, 3,027 lines) solves, at a spine parameter, for
  the two contact points on the two supports and the centre.
  - It uses Newton's method on the offset-surface intersection with the radius law.
  - `setback_station.rs` (568 lines) is the same solve with one support swapped for a setback
    plane.
- **The section** (`section.rs`, 2,984 lines) builds the cross-section curve between the contacts.
  The kinds are circular, chord, and the Gⁿ "curvature" section (orders 2 to 4).
  - The Gⁿ section is a Bernstein form whose inner weights are chosen by the equal-area law
    (thumbweights, the `ThumbweightMemo`) or by a middle radius.
- **The definition** (`definition.rs`, 847 lines; `definition_box.rs`, 960) holds the inputs
  (supports, rails, spine, law, section) and the memo of the last four stations.
- **The certificate** (`certificate.rs`, 7,433 lines; `recertify.rs`, 1,362) bounds the NURBS net
  against the definition, span by span.
  - It uses Taylor models (`tay.rs`, `feet_tm.rs`), series (`series.rs`) and interval arithmetic
    (`interval.rs`).
- **The surface side** (`K/surface/procedural_blend.rs` and `procedural_blend/`, 8,428 lines in
  all) has these parts:
  - the record (`record.rs`, 1,351);
  - conversion (`convert.rs`, 1,846);
  - corner patches (`corner.rs`, 1,066);
  - exact classes (`exact.rs`, 558);
  - the offset of a definition (`offset.rs`, 340);
  - chamfer and bead.
- **Callers.** The station and section are read by the whole of `BL/` and by the offset's reblend.
  The definition is read by recognition and removal (`identify_fillet`, `fillet_removal`), by the
  record (`O/blend_definition.rs`) and by the offset of a blend surface. 01's couplings count 41
  offset references to the certified section.

### 2.2 Lessons the pin records (READ)

- **The equal-area law** is r²(cot(α/2) − (π − α)/2) for the area between the section and the
  corner. The inner weight that meets it is a root found per angle, so the pin memoises the roots
  (b8ec238).
  - A memo keyed by angle on the kernel let one operation read another's roots until the scope
    counter emptied it (smlib#109). That is why `OperationScope` exists.
- **The middle radius has a published reference value**, 1.38860 (61 §4.4), which the pin's tests
  hold.
- **The net tolerance used to be global.** A round kept as its definition is read at the
  tolerance the session asked (`finish.rs:992-1000`). The pin passes this through a scope, not a
  parameter, because the C++ API had no parameter for it.
- **The exact classes matter for both speed and truth.** A circular round between a plane and a
  cylinder with parallel or perpendicular axes, or between two planes, is a cylinder, a torus or a
  plane exactly. The pin found these by trying the analytic builder first and falling back
  (`c3_try_analytic`).

### 2.3 Idiom hazards (READ)

- The kernel memos: `K/kernel.rs:1374`, `:1390`, and `section.rs:401-420`.
- The net scope: `finish.rs:912`, `:1000`, and `K/kernel.rs:1359`.
- `RefCell` in a certificate: `tangent_end_rib/certificate.rs:130`.
- 96 swallows in `fillet_section`, the most of any blend family by density. Most are a failed
  station read as "no station here" in the certificate's sampling.
- 68 literals. These include Newton step caps and the certificate's split limits.
- The analytic try-chain: `fillet_solver/p4.rs:504-507`, `:2220-2265`.

### 2.4 Truths and tests (READ 61 §4.4; JUDGED split)

**Truths:**

- Contact order n+1 for a Gⁿ section.
- Meusnier's theorem at the contact.
- The curvature scan of Q11 and Q12.
- The equal-area law at α = 90° and at two other angles.
- The middle radius 1.38860.
- The conic's implicit equation λ_P² = 4w²λ_Aλ_B.
- A conic with cos(θ/2) = 3/5 is exactly the circle.
- ρ = √2 − 1 at a square edge, in double-double.
- The chord section equals the ruled chamfer.
- The certified bound is at least the sampled distance.
- The definition is invariant under rigid motion, and scales by s under scaling by s.

**Pin-only:** the `section.rs` tests asserting memo sizes (`section.rs:2653`). They are not
ported.

### 2.5 Perf traps (READ, JUDGED)

- The station solve is called from the trace, the certificate and every corner. The 4-slot memo
  exists because the same station is asked for again within one step. Under R15, a
  `StationCache` owned by the caller and passed `&mut` keeps that hit rate with no shared state
  and no lock. BL1 counts station solves per round on the corpus, before and after (side-channel
  counts, not committed).
- The equal-area weight depends on (order, α). The pin keys its memo by (order, exact bits), so a
  hit equals a fresh solve. BL2 keeps the exact solve, with a memo local to the call. A table
  between knots would interpolate and change results, so it may only seed a certified refinement.
  BL2 counts solves before and after.

### 2.6 Exact rounds (READ)

- `BL/fillet_exact*` (7,268 lines), `BL/exact_round` (1,258) and `O/blend/exact_round.rs` (1,196)
  recognise rounds that are quadrics or tori.
- 76 §2.3 counts 2,456 lines of corner paths for the exact round.
- `scx-make` already builds `Round { Cylinder, Torus, Sphere }` in `fillet_sheets` (MK12 and
  MK12b).

### 2.7 Proposed shape (JUDGED)

```rust
// scx-surface::blend
pub enum Section {
    Chord,
    Circle,
    Smooth { order: SmoothOrder /* G2 | G3 | G4 */, fullness: Fullness },
    Conic(Rho),
}
pub enum Fullness { EqualArea, MiddleRadius(Length) }   // EqualArea default (04, 11-27)

pub struct Blend {
    supports: [SupportRef; 2],   // Arc<Surface> plus side
    spine: Spine,                // exact curve or the edge's curve
    size: Size,                  // Constant(Length) | ChordWidth(Length) | Law(LawRef) | Distances([Length; 2])
    section: Section,
}                                // no cache field; PartialEq and Clone are over geometry only
pub struct StationCache { /* last few stations; owned by one trace or corner build */ }
impl Blend {
    pub fn station_in(&self, t: f64, cache: &mut StationCache)
        -> Result<Station, StationError>;                            // certified foot pair
    pub fn exact(&self) -> Option<ExactRound>;                       // decided, not tried
    pub fn offset(&self, d: Length) -> Result<Blend, OffsetBlendError>;
        // OF1: only for Section::Circle with constant size on non-B-spline supports, and exact
        // classes; any other blend answers NoIdentity and is offset as Definition::Offset (PK2)
}
// Definition::Blend(Blend) joins Revolution, Extrusion, Sweep and (PK2) Offset.
```

- **Errors** are typed with named sizes:
  - `StationError::NoFoot { t, support }`;
  - `StationError::Undecided { t, width }`;
  - `SectionError::RhoOutOfRange { rho }`;
  - `OffsetBlendError::Collapses { radius, by }`;
  - `OffsetBlendError::NoIdentity { section }`, which sends the caller to `Definition::Offset`.
- `to_nurbs(tolerance, fit, budget, stop)` returns a net with a per-span bound and its uv region
  (04 row 93). An edit recertifies only its spans. `fit` is the fit mode (exact, reduce, taper;
  61 F16), chosen by the caller, with no fit retries. A mode that cannot hold G2 answers that by
  name.
- The face stores the certified net as its surface and the definition as its record (R15).
- The general numerics are already in `scx-num` (`interval.rs`, `series.rs`,
  `taylor_model.rs`, moved 11-26). The section-specific Taylor work stays here: `tay.rs` (590
  lines, the thumbweight's area integral and its implicit series along s) goes with BL2, and
  `feet_tm.rs` (743 lines, feet over a piece) goes with BL3. 04 row 87 keeps such code out of
  `scx-num`.
- The pin modules `continuation`, `form`, `offset_box`, `smooth_interior` and
  `smooth_interior_plan` in `fillet_section` are read by BL1 to BL3 and placed with the row that
  uses them.

## 3. Station, trace and intersector (`scx-blend`)

### 3.1 What the pin does (READ)

- **Three solvers** trace the round along an edge chain and give the rails.
  - `fillet_solver` (25,822 lines) is the general one.
  - `fillet_standard_solver` (9,315) handles constant radius on analytic supports.
  - `fillet_custom_solver` (2,631) handles laws.
  - Each solver marches stations with step control and stops at the support faces' boundaries.
- **`fillet_intersector`** (5,814 lines) finds where a rail leaves its face. It intersects the
  rail with the face's boundary edges, and the section with the neighbour faces.
- **Callers:** the executive's session (`FE/session.rs`) and the corner builders.

### 3.2 Lessons (READ)

- **Trace to the rails.** WR-609 (`fillet_trace_reaches_rails`) made the trace go to the face
  boundary instead of stopping short and patching. The old path stays behind the flag.
- **Knife edges.** Rounds where the two supports meet at a near-zero angle need a knife-edge rule
  (`fillet_knife_edge_rounds`).
- **Cone on an arc.** A chamfer on an arc edge is a cone exactly (`fillet_chamfer_cone_on_arc`).

### 3.3 Idiom hazards (READ)

- The live flags listed in §1.1: trace reach (5 non-test sites), knife edge (4), chamfer cone (2)
  and exact classes (2).
- 86 swallows. The march reads a failed station as a step to halve.
- 71 `&mut Brep` in solvers that should only read.

### 3.4 Truths and tests (JUDGED split)

**Truths:**

- A constant-radius round between two planes is a cylinder of that radius, with rails at the
  closed-form offset lines.
- A round between a plane and a perpendicular cylinder is a torus.
- A traced rail lies on its support within its certified bound.
- The rail ends on the face boundary (WR-609).

**Pin-only:** the solver tests that assert step counts.

### 3.5 Perf traps (JUDGED)

- The march's step control is the cost. A certified step (Taylor model of the station over a
  step) replaces halving on failure, so failures do no work.
- 76 found the closed-form plane rounds in 263 of 297 step-1 cases. Deciding the exact class first
  (BL4) skips the march in those cases.

### 3.6 Proposed shape (JUDGED)

```rust
pub fn trace(b: &Brep, chain: &Chain, def: &Blend, budget: &mut Budget, stop: &Stop)
    -> Result<Trace, TraceError>;
// Trace { rails: [Rail; 2], ends: [TraceEnd; 2], leaves: Vec<Leave> }
// TraceEnd::{OnFaceBoundary { edge, t }, AtSmooth, RunsOut { support }}
// Leave: where the section meets a neighbour face (input to overflow, §6).
```

`trace` takes `&Brep` and writes nothing. Its budget counts stations; past the budget the
answer is `Exhausted` with the station reached.

## 4. Face insertion, the session, and geometry (`scx-blend`)

### 4.1 What the pin does (READ)

- **`FE/`** (53,171 lines) runs the fillet session.
  - It selects chains and orders the work.
  - It calls the solvers, trims the supports along the rails and inserts the blend faces.
  - It runs the corner loop (`FE/p1.rs:1336-1410`) and builds the corner patches
    (`FE/session.rs:5517-5813`).
  - It finishes the body (`FE/session/finish.rs`).
- **`fillet_geom`** (31,796 lines) builds the blend face geometry: the surface from the
  definition, the pcurves, and the end ribs.
- **Callers:** `O/blend.rs` (`blend`, `chamfer_sides`, `fillet_variable`) and offset's reblend.
  (`O/round_face.rs` is the gear seat probe and does not call the session.)

### 4.2 Lessons (READ)

- **The face log.** The faces made are logged on the kernel (`k.blend_face_log`) because callers
  need to know them for history. This should be a `Made` record, not kernel state.
- **Fillet edges in a patch.** A corner patch must keep the fillet edges it meets
  (`fillet_patch_keeps_fillet_edges`). The old path rebuilt them.

### 4.3 Idiom hazards (READ)

- 380 `&mut Kernel` and 133 `&mut Brep` in `FE/`.
- 194 swallows in `FE/` and 81 in `fillet_geom`.
- F4 (`FE/session.rs:2504`): a declined chamfer corner left as the old 3x3 patch.
- The face log (`O/blend.rs:1821-1829`).
- The net scope (`finish.rs:912`).

### 4.4 Truths and tests (JUDGED split)

**Truths:**

- Volume: a block with one edge rounded at radius r loses (1 − π/4) r² L.
- The area and the Euler characteristic are what the closed form gives.
- The result contract, run by the test (R17), passes.
- The faces made are named in `Made`, with their parent edge.

**Pin-only:** the session tests that assert the face log's order.

### 4.5 Proposed shape (JUDGED)

```rust
pub fn blend(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions, budget: &mut Budget, stop: &Stop)
    -> Result<Done<Blended>, BlendError>;
// BlendAsk { edges: Vec<EdgeId>, size: Size, section: Section }
// BlendOptions { turn: Turn, chamfer_corner: ChamferCorner, corners: Corners, setbacks: Vec<SetBack>,
//                continuity: ContinuityDemand /* 04 11-27: the typed hard-G2 option; Q6 */ }
// ContinuityDemand { AcceptG1Fill, RefuseBelowG2 }
// Blended { made: Made<BlendFace>, holes: Vec<Hole> }   // no dropped: Vec<bool>
```

The steps are:

1. Plan from `&Brep`: chains, trace, overflow, corner events.
2. Build in one `Draft`.
3. Commit.

A `Draft` is never handed to a step that may refuse after writing. Steps 1 and 2 are kept
separate so that the plan is the only thing that can say no. `ContinuityDemand` is the typed
hard-G2 option from 04 (11-27), an enum by Q6's answer.

## 5. Corner events (`scx-blend`), in the order of 76

### 5.1 What the pin does (READ 76)

- **Dispatch:** `BL/fillet_corner/p3.rs:932-1450`.
- **Path lines (76 §2.3):**

  | Path | Lines |
  |---|---|
  | Setback | 13,940 |
  | Shared corner machinery | 10,501 |
  | End | 5,589 |
  | Roll-over | 4,819 |
  | Mixed | 3,769 |
  | Ball | 3,119 |
  | Exact round | 2,456 |
  | Join | 1,994 |
  | Chamfer | 1,975 |
  | Separated ends | 1,226 |
  | Turn and Mitre | 1,172 |
  | Swept | 996 |
  | Old N×N | 631 |
  | Old 3×2 | 384 |
  | **Total** | **52,571** |

- **Census of corners:** End OnEndFace 184; Join 124; Turn Mitre 37; Setback G2 1.
- **Build order** (04, 11-28; 76):
  1. End OnEndFace + Join + Turn Mitre + the shared machinery + the closed-form plane rounds. This
     covers 263 of 297 cases. The Setback interface is designed with this step.
  2. End RunsOut and AtSmooth.
  3. Mixed, which absorbs the old 3×2.
  4. CliffJoin.
  5. Ball, with the session and closed-form builders as one.
  6. Setback, G1 then G2, ending in an `Unproven` N-sided fill. Every old-class vertex that no
     earlier step builds is routed here (04 row 113).
  7. Chamfer corners, Swept turn, roll-over and End Open.

  The app switch waits for the Setback. The G2 cases are re-captured before BL9 designs the
  Setback interface (04 11-28; BL21).

### 5.2 Lessons (READ)

- **The Setback reaches a patch.** It ends in an N-sided fill that the pin cannot certify G2.
  04 (11-27) rules that this fill is `Unproven`.
- **G2 beside a curved face.** A G2 corner beside a curved face becomes a G1 Setback fill with a
  warning. It is refused only under the hard-G2 option (04, 11-27).
- **The conic's corner cells are new work.** They are `Unsupported` until built (04, 11-27).
- **Concave mitre corners** had their own fix (`fillet_mitre_concave_face_corners`, now retired,
  `BL/fillet_corner/topology.rs:32`). Its fixed path is the only path.
- **The roll-over** (#10876, #19476, #19505) was found case by case, and is built by refusing and
  retrying (§1.1).

### 5.3 Idiom hazards (READ)

- F5 and F11 (the Setback falls back to a patch), F12 (the Ball tries the closed form first), F6
  (the Coons patch for a three-edge cap; 76 Q2's five cases), and the old N×N and 3×2 classes.
- F4 and F14 (chamfer corners left as old patches or refused).
- F15 (the scale search's monotonicity checked, not proved) and F16 (G2 only with fit exact).
- `classify_setback` takes `&mut Brep` (`BL/blend_corner/setback.rs:1192`). Ours takes `&Plan`
  and writes nothing.
- 143 literals across the corner families. `blend_setback` alone has 74, mostly tangent-length
  factors and fill weights.
- The roll-over's two passes on a copy (`O/blend.rs:2030-2045`).

### 5.4 Truths and tests (JUDGED split)

**Truths:**

- A three-edge corner of a block with equal radii is a sphere octant (Ball).
- The End on an end face meets that face along a closed-form curve.
- A Mitre turn between two plane rounds is the plane of the bisector.
- Setback G1: tangent continuity at every boundary, certified. This needs a G1 n-sided fill with
  certified inner joins, which MK11 does not have yet (its sides are G0 proved, its inner joins
  `Within` or `Unproven`).
- Setback G2: `Unproven`, carrying a curvature-jump bound only where certified (R16).
- The N-sided last step: `Unproven`, with G0 sides proved.
- Every corpus corner is built, routed through the Setback, or named `Unsupported` only where the
  N-sided fill is not built. Results that move from the pin are checked against a truth named per
  class.

**Pin-only:** the patch tests that assert control-point values; the old 3×2 tests.

### 5.5 Perf traps (READ 76)

- The shared machinery runs on every corner, so its classification must be a read of the plan,
  not a rebuild.
- The pin's Setback builds and then tests. Ours decides first.

### 5.6 Proposed shape (JUDGED)

```rust
pub enum CornerEvent {
    End(EndKind /* OnEndFace | RunsOut | AtSmooth | Open */),
    Join(JoinKind /* Plain | Mixed | Cliff */),
    Turn(TurnKind /* Mitre | Swept */),
    Ball, Chamfer(ChamferCorner), RollOver, Setback(SetbackOrder /* G1 | G2 */),
}
pub fn classify(plan: &Plan, v: VertexId) -> CornerRoute;   // total; exhaustive match, no refusal arm
pub enum CornerRoute { Built(CornerEvent), ViaSetback { event: CornerEvent, why: SetbackWhy },
                       Unsupported { event: CornerEvent, sub: &'static str } }
// ViaSetback: the event's own builder is not built or does not cover the case (the F11 reasons,
// F4, F14); the Setback with its N-sided last step builds it, Unproven where not certified
pub trait BuildCorner { fn build(&self, plan: &Plan, d: &mut Draft, budget: &mut Budget, stop: &Stop)
    -> Result<CornerMade, CornerError>; }
// Unsupported is reached only where even the N-sided fill is not built (04 row 113)
// CornerError::NoRoom { vertex, need: Length, have: Length }
```

The Setback interface (`SetBack { vertex, distance }`, the fill boundary, and `Unproven` with a
certified bound or none) is designed in BL9 from BL21's re-captured G2 cases, so later builders
slot in without changing `classify`. `classify` reads `BL/fillet_classification.rs` and the
separated-end case (BL24).

## 6. Overflow (`scx-blend`)

### 6.1 What the pin does (READ)

- `overflow`, `cliff_overflow` and `law_corners` (2,802 lines in all) handle a round that meets a
  face edge before its rail ends. The round rolls onto the neighbour face, or ends at a cliff.
- In the ops layer, rounds that overflow are run first, on a copy (`O/blend.rs:1984-2021`).
- The cliff overflow's flag (`fillet_cliff_overflow`) is retired. Its path is the only one.

### 6.2 Hazards, truths, shape (READ, JUDGED)

- **Hazards:**
  - the copy and second pass (`overflow_first`, `O/blend.rs:1316`, called at `:2136`);
  - `OVERFLOW_GOES_FIRST` (`:1207`);
  - the retired refusal where the rail leaves its face (`fillet_refuse_rails_leaving_faces`,
    doc comments only). Ours builds the overflow.
- **Truths:**
  - A round on a block edge whose radius exceeds the neighbour face's width rolls onto the next
    face. The result's volume equals the closed form for the rolled section.
  - The overflowed body's volume and area match the closed form. (Comparing two build orders is
    not a truth: once the plan sorts the order, it holds by construction.)
- **Shape:** the trace's `Leave` records feed `plan_overflow(&Trace, &Brep) -> OverflowPlan`. That
  plan orders the builds and names each roll. A roll the plan cannot build is
  `Unsupported::Overflow { edge, onto }`.

## 6b. Recognition and removal against stored definitions (`scx-local`)

### 6b.1 What the pin does (READ)

- `identify_fillet` recognises a blend face. It reads the stored definition when there is one;
  otherwise it fits a section and checks it at samples.
- `fillet_removal` (with `ring.rs`) deletes a chain and grows the neighbours to meet. It grows
  them with `grow_face` (`BL/fillet_removal.rs:1782`), which does not recertify.
- The ring case's flag (`fillet_removal_takes_ring_fillets`, `BL/fillet_removal.rs:40`) is
  retired. Ring chains are the only path.
- `delete_fillet_chain` (`O/blend.rs:108`) is the ops front.
- 46 swallows and 18 `&mut Kernel`.

### 6b.2 Shape (JUDGED)

- **One entry (ruling B).** 78's LO6 owns fillet identification and removal in `scx-local`, with
  one signature. In step 8 it recognises the analytic kinds (cylinder, cone, torus, sphere) by
  predicate. BL19 extends that same entry in step 9 and adds no second API. 78 cites and amends
  04 row 112 for this.
- **Identify** has these routes, in order:
  - Read `Definition::Blend` from the face. That is exact.
  - Otherwise recognise the face by BL4's exact classes with a certificate (`Proven`).
  - A face that only samples agree with is not identified, and is not removed or reblended
    (review-80 finding 16). It is treated as an ordinary face.
- **Remove.** `remove(&Brep, chain) -> Done<Removed>` extends the neighbours by their exact
  surfaces where they have one, or by `Definition` extension with recertification (04 row 93). It
  never writes a grown domain without a bound.
- **Placement.** Recognition sits below `scx-blend` (in `scx-local`, by 01's area table) and reads
  only `scx-surface`'s definition.

## 6c. Offset faces and offset geometry (`scx-offset`)

### 6c.1 What the pin does (READ)

- **`offset_geometry_creation.rs`** (10,578 lines) makes each face's offset surface:
  - analytic kinds in closed form;
  - B-spline and procedural kinds through `certified_offset` (WR-718), which replaced NLib's
    `N_SrfOffset` fit checked at samples (`OX/p1.rs:91-92`).
- **`offset_faces.rs`** (2,086 lines) runs offset faces in this order:
  1. remove the blends that touch the faces;
  2. offset;
  3. put the blends back (`reblend`, `:1079`).
- **`curve_on_surfaces`** (1,779) and **`construction`** (3,261: Bernstein, sheets) supply edge
  curves and the Bernstein forms. The Bernstein construction goes to `scx-algo` (01).

### 6c.2 Hazards (READ)

- **Reblend forces `Circular`** (`offset_faces.rs:1108`).
- **The offset of a blend surface** exists in the pin (`K/surface/procedural_blend/offset.rs:40`,
  `:201-208`), but reblend does not use it to carry the section.
- **`offset_extension_as_itself`** (`BL/fillet_solver/p4.rs:2366`, `:5088`,
  `K/surface/offset_surface.rs`) and **`offset_extension_from_base`** (6 sites in
  `K/surface/offset_surface.rs`) are live flags. Their fixed paths are the only path in OF2 and
  OF7.
- 39 swallows in geometry creation.

### 6c.3 Truths (JUDGED)

- The offset of a plane, sphere (r ± d), cylinder and torus (minor radius r ± d) matches the
  closed form. This is 77 PK2's truth.
- An offset past the least radius of curvature is `Collapses { face, radius, by }`.
- The offset of a constant-radius circular round between planes is the round of radius r ± d.
  The identity holds only for the circle with constant size on non-B-spline supports, and for the
  exact classes. This is the pin's own header in `K/surface/procedural_blend/offset.rs`: "A section
  of order 2 and up, or a radius law, has no such identity and is not built here; nor is a round
  on a B-spline face". Any other blend offsets as `Definition::Offset` of the blend. An offset of
  G2-joined faces keeps G2.
- **The step-10 gate:** a G2 round offset and reblended has contact order 3 at both rails, by
  certificate.

### 6c.4 Shape (JUDGED)

```rust
pub fn offset_faces(b: &Brep, faces: &[(FaceId, Length)], join: Join, budget: &mut Budget, stop: &Stop)
    -> Result<Done<Offset>, OffsetError>;
pub enum Join { Extend, Round }
// OffsetError::Collapses { face, radius: Length, by: Length }
// OffsetError::Unsupported { what: OffsetUnsupported::Join { edge, why } | ::Kind { face } }
```

The surface of each face is decided by kind (R4):

- planes, quadrics and tori in closed form, by OF2a, a function in `scx-surface` that 78's LO4
  also calls (ruling C);
- a constant circular blend on non-B-spline supports, or an exact class, by `Blend::offset`
  (OF1);
- anything else, including every other blend, by `Definition::Offset` (77 PK2) with its bound, or
  `Unproven` where 55 does not hold yet (04 row 43).

The distance is per face. The pin takes one distance (`O/offset.rs`, `distance: f64`), so this
part is new work.

## 6d. The offset executive (`scx-offset`)

### 6d.1 What the pin does (READ)

`OX/` (32,567 lines) runs the offset. It works in this order:

1. Offset each face.
2. Intersect the neighbours' offsets along each edge (`edgeuse.rs`, 1,983).
3. Fill the gaps where they do not meet (`step_gaps.rs`, 3,174), with the pipe fallback at
   `p1.rs:1608-1650`.
4. Resolve crossing loops (`crossing_loops.rs`, 2,428).
5. Remove extinct branches (`extinct_branches.rs`, `cell.rs`).
6. Bound the reach (`reach.rs`, 5,988; `reach/net.rs`, 1,746; `reach/quadric.rs`, 392).
7. Clean the laminas through merge p4's arena intersector.

The largest files are `p1.rs` (6,929 lines) and `p2.rs` (6,741).

### 6d.2 Lessons (READ)

- **The crossing-loop fix** is always on in the pin (`OX/crossing_loops.rs:20`: its flag
  `offset_resolve_crossing_loops` was retired). OF3a ports it as is.
- **Reach.** The pin certifies how far an offset may go before it self-intersects. It halves
  intervals up to fixed caps.

### 6d.3 Hazards (READ)

- The pipe fallback (`OX/p1.rs:1608-1650`).
- The four `ignored_unless_defect` call sites (`OX/p2.rs:903`, `:920`, `:1072`, `:1334`).
- The caps: `MAX_HALVINGS`, `MAX_PIECES`, `MAX_INTERVAL_HALVINGS`, `MAX_INTERVALS` and
  `MAX_GAP_PASSES` (§1.1).
- 55 `&mut Kernel` and 77 `&mut Brep`.

### 6d.4 Perf traps (JUDGED)

- **Reach's interval halving** is the cost on curved faces. 75's R6 applies: a fixed per-operation
  budget of pieces, with an undecided answer past it, never a refusal.
- **The lamina clean-up** runs a full merge. With BO12's merge built, the cell selection can be
  done in the same merge as the self-intersection removal, not as a second Boolean.

### 6d.5 Shape (JUDGED)

- `meet_edges(&Plan) -> Result<EdgeMeets, MeetError>` uses `scx-ssi`. Analytic pairs work now
  (OF3a). General pairs wait on the SSI march, output and Boolean stage (75 SM7, SM8, SM9; OF3n).
- `close_gaps(&EdgeMeets) -> Result<Gaps, GapError>` handles `Join::Extend` only.
- `select_cells(&Brep, merge) -> Done<..>` uses BO12's merge and selection.
- **No pipe.** A gap that `Join::Extend` cannot close is `Unsupported::Join { edge, why }`, where
  `why` names the size that failed (for example, the angle of the two offsets' normals).

## 6e. Shell, thicken, sheet offsets, thin features (`scx-offset`)

### 6e.1 What the pin does (READ)

- `shell(body, order, open, thickness)` (`O/offset.rs:471`) hollows a solid, leaving the `open`
  faces open.
- `thicken(body, thickness, symmetric: bool)` (`:583`) offsets a sheet into a solid.
  `symmetric` moves it back by half (`:595-598`).
- `offset_sheet` (`:618`) offsets a sheet.
- `shell_seams` (576 lines), `thin_features` (294) and `wall_room` (622) handle seams of shelled
  periodic faces, walls thinner than the offset, and the room a wall has.

### 6e.2 Shape (JUDGED)

```rust
pub fn shell(b: &Brep, open: &[FaceId], thickness: Length, join: Join, ..) -> Result<Done<Shelled>, OffsetError>;
pub fn thicken(b: &Brep, how: Thicken, join: Join, ..) -> Result<Done<Thickened>, OffsetError>;
pub enum Thicken { Out(Length), In(Length), Both { out: Length, inside: Length } }
```

- `Thicken::Both` replaces `symmetric: bool`. It also allows unequal sides, which the bool could
  not express.
- `OffsetError::WallTooThin { face, room: Length, asked: Length }` replaces `wall_room`'s
  refusals.

**Truths:**

- A shelled block has volume abc − (a − 2t)(b − 2t)(c − t) with one face open.
- A thickened square sheet has volume t·A.
- `Thicken::Both` with equal sides is symmetric about the sheet.

## 6f. Rounded join (`scx-offset`)

### 6f.1 Shape (JUDGED)

`Join::Round` builds the offset as a union of three kinds of pieces:

- **face slabs:** the face and its offset, joined by side walls;
- **edge tubes:**
  - a cylinder for a line;
  - a torus for a circle;
  - otherwise a pipe along the edge, by 77 PK3b's path sweep, with its bound;
- **vertex balls:** spheres.

- **Outward (d > 0):** the body is joined with the pieces.
- **Inward (d < 0):** the result is an erosion, so the pieces are subtracted, not joined.
- **A subset of faces** (`offset_faces`): slabs are built for the asked faces, tubes only on
  edges between two asked faces, and balls only at vertices where every face is asked. An edge
  between an asked face and an unasked one is closed by extending the unasked face, as in
  `Join::Extend`. A case that rule cannot close is `Unsupported::Join { edge, why }`.
- **Perf:** do not run `boolean_all` over O(F + E + V) pieces. Place the tubes and balls only
  where adjacent offsets leave a gap, and finish with one merge. OF4 counts merge pieces and time
  on many-faced bodies before and after (side-channel).

Each piece is exact where the edge is a line or a circle. This is the pin's pipe made a mode, and
it is never a fallback for `Join::Extend` (01's row).

### 6f.2 Truths (JUDGED)

- The rounded offset of a block by d has volume abc + 2d(ab + bc + ca) + πd²(a + b + c) +
  (4/3)πd³, by the Steiner formula.
- The rounded offset of a convex body equals its Minkowski sum with a ball, checked against the
  Steiner formula. The Steiner formula holds for convex bodies only.
- A concave case has its own truth. Take an L-section prism of length L with section area A and
  perimeter P, and offset its side faces outward by d, below the inner corner's room. The end
  faces are not asked. The volume is L·(A + P·d + (5π/4)d² − d²): each of the five convex corners
  adds a quarter disc, and at the reflex corner the two strips overlap in a d×d square.
- An inward rounded offset of a block by d is the block (a − 2d)(b − 2d)(c − 2d) with no rounding:
  erosion by a ball keeps a convex polytope's faces flat.

## 6g. Reblend carries the section (`scx-offset`)

### 6g.1 Shape (JUDGED)

`offset_faces` with blends touching the asked faces runs as follows:

1. **Identify** each blend (LO6 as BL19 extends it). This reads `Definition::Blend` with its
   `Section`, or recognises an exact class by certificate.
2. **Choose by case**, from the definition alone:
   - Both supports move by the same d, and OF1's identity holds (a constant circle on
     non-B-spline supports, or an exact class): the blend face is offset exactly by
     `Blend::offset`. It is not removed.
   - Both supports move by the same d, and the identity does not hold (Smooth, Conic, Chord, a
     law, B-spline supports): the blend face is offset as `Definition::Offset` of the blend (PK2).
     An offset of G2-joined faces keeps G2, so a G2 round stays G2.
   - Only some supports move: remove the blend (LO6 and BL19), offset the faces (OF2, OF3a), and
     put the blend back with its recorded `Section` and its recorded size (Q5).
3. A face not identified (only samples agree) is not removed. It is offset as an ordinary face.

No `Circular` substitution happens.

**The step-10 gate measures both routes.** A G2 round whose supports all move by d is offset
exactly and has contact order 3 at both rails by certificate. A G2 round where only one support
moves is reblended with its recorded `Section`, with contact order 3 at both rails by certificate.

## 6h. Move faces with their blends (`scx-blend`, ruling F)

`scx-local` does no reblend (78 Q1). Translating or rotating faces that carry blends is an entry
in `scx-blend`, which sits above `scx-local` in the layer graph:

```rust
pub fn move_faces(b: &Brep, faces: &[FaceId], motion: Rigid /* translate | rotate */,
                  budget: &mut Budget, stop: &Stop) -> Result<Done<Moved>, BlendError>;
```

It identifies the blends that touch the moved faces (LO6 and BL19), removes them, moves the faces
by 78's local move, and reblends each one with its recorded `Size` and `Section` through BL8c.
Blends that lie wholly within the moved set move rigidly with it and are not rebuilt. Truths:

- a moved block face with its rounds keeps the round volumes of the closed form;
- moving a set and then moving it back gives the input within its bound.

## 7. Task table

**Model:** Opus where a correctness argument is the work (a certificate, a classifier's
completeness, an order-independence argument); Sonnet where the work is porting tests, mapping or
plumbing.

**Edges** names each new Cargo dependency. Each must be legal under `layers.txt` after LY4.

**Step-8 crates.** `scx-local` and `scx-taper` are planned in 78 (LY3 creates them). A row here
that "needs scx-local" waits on the 78 row named. Its face move, replace and delete must have a
gap heal.

**Unbuilt lower rows named here** (ruling I). These come from 73 and 75 (general SSI) and 77:
- the general SSI march, its output, the Boolean stage and tracing: SM7, SM8, SM9 and SM6b;
- the pcurve fitter on NURBS: FT5 and FT6;
- the offset surface and the path sweep: 77's PK2 and PK3b;
- certified G1 inner joins for MK11's n-sided fill: **MK11g, a new row to file in 75's table**.
  Today MK11 proves only G0 sides, and its inner joins are `Within` or `Unproven`.

| Id | Crate | Work | Needs | Edges | Model |
|---|---|---|---|---|---|
| LY4 | layers | `layers.txt`: `scx-blend` and then `scx-offset`, after 78 LY3's step-8 crates (`scx-local`, `scx-taper`). Both crates are created empty, with testkit test bodies | 78 LY3 | — | Sonnet |
| BL1 | surface | `Definition::Blend`: supports, spine, `Size` (including `ChordWidth`), `Section`. `station_in(t, &mut StationCache)` is certified by Krawczyk on the offset-surface system (no try-chain). The cache is owned by the caller and the definition holds none; `PartialEq` and `Clone` are over geometry only (R15). Rigid and scale invariance. Station solves are counted before and after (§2.5) | — | — | Opus |
| BL2 | surface | The section generator: `Section::{Chord, Circle, Smooth{G2,G3,G4; EqualArea, MiddleRadius}, Conic(Rho)}`, all in closed form in the section's plane. The equal-area weight is an exact solve keyed by (order, α), with a memo local to the call; any table only seeds a certified refinement. Includes the pin's `tay.rs`. Contact order n+1. The conic is new work | — | — | Opus |
| BL3 | surface | The blend net's certificate: per span with its uv region (04 row 93), including the pin's `feet_tm.rs`. `to_nurbs(tolerance, fit, budget, stop)`, where fit is exact, reduce or taper (61 F16) and there are no fit retries and no `NetScope`. The face carries the certified net as its surface and the definition as its record. An edit recertifies its spans. `Unproven` where undecided | BL1, BL2 | surface → num (exists) | Opus |
| BL4 | surface | Exact rounds decided before building: a predicate on the definition gives `ExactRound::{Plane, Cylinder, Cone, Sphere, Torus}` or `None`. It replaces `c3_try_analytic`, the exact-class flag and the exact-round ops front's fallback to the sessions | BL1 | — | Opus |
| BL5 | make | Move `scx-make`'s `FilletSection` onto `(Size, Section)`: `Radius` → `(Constant, Circle)`, `Chord` → `(ChordWidth, Circle)`, `Curvature` → `(Constant, Smooth{G2, EqualArea})`. Move `fillet_sheets` onto `Definition::Blend` with BL4's exact rounds. `Curvature` builds once BL2 lands | BL1, BL2, BL4 | — | Sonnet |
| BL6 | blend | `trace` for constant size: chains, the two supports, and rails marched by certified steps (no halving on failure), ending at the face boundary, always (WR-609). Knife-edge and cone-on-arc rules are geometry, not flags. Takes `&Brep`. Ports the march from `fillet_solver` and the analytic constant cases from `fillet_standard_solver`; law tracing (`fillet_custom_solver`) is BL17 | LY4, BL1, BL3 | blend → surface, brep, ssi, bodyq | Opus |
| BL7a | blend | The intersector on analytic supports and boundaries: where a rail leaves its face, and where the section meets neighbours (`Leave` records), with certified roots, through `scx-ssi`'s built analytic pairs | BL6 | — | Opus |
| BL7n | blend | The intersector where a support or neighbour is NURBS or procedural | BL7a; SM7, SM8, SM6b | — | Opus |
| BL7p | blend | Rib-cut pin parity, by count in 80 "FG1 as built": `RibNeedsGeneral` (13 t_fillets, 4 replay; end-face cuts with no closed form), then `RibTrace` (7, 1). Start from how the pin cuts a rib on a general surface, certified per 04 §1 (12-01) | BL7n | — | Opus |
| BL7q | blend | The Join rail end at vertex 9 on flange-ledge#20 misses edge 13 by 0.43: fix it in the join/insert corner, then re-land BL7p's net-round rib cut (a4220226) with its full checks (80 "BL7p as built") **12-01:** the cause is the Join at vertex 9 on curved supports. The rail end must sit where the rail crosses the boss's seam edge 13, as the pin's `calc_rail_int_edgeuse` does, not at the Join section's foot. Moved to BL9n (Join on curved supports); the held cut re-lands after it. Vertex 8's edge-11 end is likely the same defect. | BL7p | — | Opus |
| BL8a | blend | The plan, ported from `FE/`'s chain selection and work order: chains, trace, overflow (BL16) and corner events, as a `&Brep` read with no session state | BL6, BL7a | blend → boolean, repair | Opus |
| BL8b | blend | Blend face geometry from `fillet_geom` (surface from the definition, end ribs) and supports trimmed on the rails, with exact pcurves where the support is analytic | BL8a, BL3 | — | Opus |
| BL8c | blend | Insertion in one `Draft`. `Made<BlendFace>` replaces the kernel face log, and the blend definition is stored on the face. The `blend` front, constant size, analytic supports | BL8b | — | Opus |
| BL8n | blend | Insertion on NURBS supports: pcurves by the fitter, point-in-face reads | BL8c, BL7n; FT5, FT6 | — | Opus |
| BL9 | blend | Corner step 1 (76) on analytic supports. The total `classify` (exhaustive `match`, `CornerRoute`, reading `fillet_classification`), the shared machinery, End OnEndFace, Join, Turn Mitre and the closed-form plane rounds. The Setback interface is designed from BL21's cases. Every other event is routed `ViaSetback` or, until BL14d lands, `Unsupported` by name | BL8c, BL4, BL21 | — | Opus |
| BL9n | blend | Turn Mitre and Join on curved supports, where they need the general marcher (76 Q3) | BL9, BL7n | — | Opus |
| BL9o | blend | Support hand-off at a join: flange-ledge#20 stops at v8 with `blend_rib`, because edge 8's rail on face 3 leaves it across edge 9 (into face 4) before the join, so the join rib's foot on face 4 is not that rail's end. Hand the rail to face 4 at edge 9 first, then end it at the join (80 BL9n as built) | BL9n, BL33b | — | Opus |
| BL10 | blend | Corner step 2: End RunsOut and AtSmooth | BL9 | — | Opus |
| BL11 | blend | Corner step 3: Mixed, absorbing the old 3×2 | BL9 | — | Opus |
| BL12 | blend | Corner step 4: CliffJoin, with the cliff overflow (no flag) | BL9, BL16 | — | Opus |
| BL13 | blend | Corner step 5: Ball; the session and closed-form builders as one (no F12 try) | BL9 | — | Opus |
| BL14a | blend | Corner step 6a: the Setback geometry from `BL/blend_setback` (setback, spring, qp, saddle, curved) and the scale search. Either the bracket is proved monotone, or the result is `Unproven` and says the scale is not proved (F15) | BL9 | — | Opus |
| BL14d | blend | Corner step 6b: the Setback's last step, one N-sided fill (MK11 as built), giving `Unproven` with G0 sides proved and no other accuracy claimed (R16). From here on, `ViaSetback` routes build | BL14a | blend → make | Opus |
| BL14b | blend | Corner step 6c: the G1 fill with its certificate (`certify`) | BL14a; MK11g | — | Opus |
| BL14c | blend | Corner step 6d: G2. `Unproven` with a certified curvature-jump bound or none. G2 beside a curved face becomes G1 with a warning, and is refused only under `ContinuityDemand::RefuseBelowG2`. G2 needs fit exact (F16) | BL14b, BL21 | — | Opus |
| BL14e | blend | Corner step 6e: the 13 F11 reasons `classify_setback` returns `None` for, each built by the Setback or its N-sided fill. One sub-row per group: unequal radii; chord, variable and law rounds; a curved edge between planes; mixed kinds; G2 beside a curved face; the rest, as named in 61 F11. B-spline faces wait on BL8n | BL14d; BL8n for B-spline faces | — | Opus |
| BL14f | blend | Corner step 6f: the cases BL14e refused by name, most common first: a turn of two unequal rounds across its sharp edge; unequal asked setbacks at a join's seam; then ends of unequal rounds, joins with no seam, curved neighbours, law/chord/conic/G2 holes, setbacks with no closed form and `Crowded` | BL14e | — | Opus |
| BL14g | blend | Corner step 6g: what BL14f left refused by name (`SharpEdge` beyond a turn's one edge, `Seam` at a ratio of 3 or more, `NotLine`, `NotCircle`, setbacks with no closed form, ends, `Crowded`), listed in 80 "BL14f as built" | BL14f; BL8n for B-spline faces | — | Opus |
| BL14h | blend | Setback corners BL14g left refused, by fillets-corpus count: Crowded ends (12), NotPlanar springs (9), G2 rail trim on procedural rails (2); then chords at turns and joins, law and conic sections, seam ratio 3 or more, NotLine (80 "BL14g as built") | BL14g | — | Opus |
| BL14i | blend | Setback pin parity, by count in 80 "FG1 as built": `Setback Crowded` (15 t_fillets, 4 replay), then `NotPlanar` springs (11), then the `Ball Section` pair (2). Start from the pin's `blend_setback` for each, certified per 04 §1 (12-01) | BL14h | — | Opus |
| BL14j | blend | The rest of BL14i: the other 11 Crowded calls (BL14h ends that fail inside the build), the 11 NotPlanar springs, and the Ball Section pair; the pin's solutions, certified (80 "BL14i as built") **12-01 parked:** group 2 (11 NotPlanar) cannot take the rounds' traced intersection as its mitre. Both rounds are tangent to the shared support, so they touch there and the rib's end is a tangential point that the tracer cannot certify. The proposed route (trace one round against the rounds' bisector, a parabolic cylinder for a line and a circle) reaches only 485 and 851-top-front-and-arc, with truth on one; it waits on BO23s (certified NURBS SSI). The attempt's patch is kept off-repo. Group 3 (G2 ball corner, 1 pin-built call) is parked as heavy for one call. | BL14i | — | Opus |
| BL15 | blend | Corner step 7: Chamfer corners (Mitre, Facet) where the closed form holds, Swept turn, the corner roll-over (classified from the plan and `Leave` records, no second pass), End Open | BL9, BL16 | — | Opus |
| BL16 | blend | Overflow: `plan_overflow` from the trace's `Leave` records, with ordered builds. No copy, no `overflow_first`, no `OVERFLOW_GOES_FIRST`. Where a rail leaves its face, the overflow is built, never refused. Analytic now; NURBS cases follow BL7n | BL7a, BL8c | — | Opus |
| BL17 | blend | Sizes and sections: `Section::Chord` and chamfers (`Distances`, `DistanceAngle`), `ChordWidth`, `Size::Law` (traced as in `fillet_custom_solver`; the law is checked against the room by a certified bound, not 32 stations), and Smooth and Conic sections from BL2 on straight runs. Conic corner cells are `Unsupported` (04, 11-27) | BL8c, BL2 | — | Opus |
| BL18 | blend, difftest | The ops front and its queries as `&Brep` reads: `band_room`, `carried_faces`, `tangent_chain`, `edges_share_wedge`, `edge_faces_along*`, `without_splits_at_picks` with no copy. The `Refusal` mapping becomes `BlendError` with named sizes. The fillets corpus (326 cases) goes in the difftest, with the pin run under `UpstreamFixes::all()`. It is a progress count at BL9. **It is the step-9 gate** once every corner row lands, with three conditions: `classify` is total by construction; each case is built, routed through the Setback, or `Unsupported` only where the N-sided fill is not built; and every result that moves from the pin is checked against the truth named for its class in §8. The corpus includes BL21's re-captured G2 cases and 76 Q6's goldens with models | BL9 (count); gate: BL9n-BL17, BL14a-e, BL21-BL26 | — | Sonnet |
| BL18b | blend, import, mass, difftest | Fix the correctness bugs BL18's fillets count found and shrink its `KNOWN` and `HANGS`: the two march hangs end typed, the chamfer past the top is refused, the importer's surface sense follows the record's form (the `face_unbounded` contracts), the mass sign on a C0 traced edge; diagnose the two volume misses and group the trim and finish failures (BL18b as built) | BL18 | — | Opus |
| BL19 | local | Extend 78's LO6 entry (one entry, one signature; ruling B). Identify reads the stored definition first, then uses BL4 with a certificate; a face only samples agree with is not identified. Remove extends neighbours exactly or recertifies them, never `grow_face` without a bound. Ring chains are geometry, not a flag | 78 LO6, BL1, BL3, BL4 | local → surface (exists) | Opus |
| BL20 | record | Write and read `Definition::Blend` in `scx-record` exactly (01's row) (`blend_definition::{definitions, adopt}`) | BL1 | — | Sonnet |
| BL21 | blend, difftest | Re-capture the G2 cases (76 Q1) and rerun the goldens with the upstream models (76 Q6), as side-channel counts that are not committed. Read `blend_setback_open`. This feeds BL9's Setback interface (04 11-28) | — | — | Sonnet |
| BL22 | blend | Chamfer corners the pin sends to old patches: F4 (a declined chamfer corner left as the 3x3), F14 (four or more non-coplanar chamfers; three of both convexities refused), and the generalised chamfer (#2345, #2348; 61 §0.7, new work). Closed form where it holds, otherwise routed through the Setback's N-sided fill | BL15, BL14d | — | Opus |
| BL23 | blend | Full rounds, where the rails meet (`BL/fillet_geom/p1.rs:2518`, `law_radii.rs`), and law-curve intersection (01's `scx-blend` row) | BL17 | — | Opus |
| BL24 | blend | Separated ends (`separated_end_passes`, 1,226 lines; 76 Q4) as a `classify` case: built, or routed `ViaSetback` | BL9, BL14d | — | Opus |
| BL25 | blend | The tangent roll-over along a whole chain (`fillet_tangent_rollover`, 76 Q5; tests in `tangent_rollover.rs`), planned from the trace and distinct from BL15's corner roll-over | BL16 | — | Opus |
| BL26 | blend | Fit modes through the ops front: exact, reduce and taper as a caller's choice on `to_nurbs` (BL3), with no fit retries. A G2 face asked with reduce or taper answers by name (F16) | BL3, BL8c | — | Sonnet |
| BL27 | blend | `move_faces` (translate, rotate) with reblend (§6h; ruling F) | BL19, BL8c, BL17; 78's local move | blend → local | Opus |
| BL28 | blend | A section that cuts a non-support face's interior while both rails stay on their supports (BL7a open question 1): test each blend face against the faces that are not its supports by a certified separation before the draft, and refuse by name or trim (from the 11-30 gist review) | BL16, BL7a | — | Opus |
| BL29 | blend | Chamfers of every edge of a convex polyhedron (the octahedron brep-bench cases): each vertex a plane-only corner solved in closed form, built with no setback search (from the 11-30 gist review) | BL15, BL22 | — | Sonnet |
| BL22b | blend | Chamfer corners BL22 refuses by name: the both-convexity triple as one combined planar pass (exact plane arrangement, ruled 11-30), then the generalised chamfer (#2345, #2348), law and curved chamfers, crowded vertices and skew facets once the setback fill takes chord sections (BL14g) | BL22, BL14g | — | Opus |
| BL30 | blend | A distance-and-angle chamfer whose second face is curved (ball, sector, hemisphere, frustum) ends on that surface, not its tangent plane: 13 brep-bench chamfer cases are wrong in both scx and the pin (74 §79); the chamfer line's end is the curve where the cutting plane or cone meets the second surface | BL15, CO10 | — | Opus |
| BL31 | blend | Rim blends on circular and elliptic edges refused at `plan_trace` (all 14 such brep-bench fillet cases, 74 §79): find why the plan refuses, then build them (closed-form torus rims first) | CO10 | — | Opus |
| BL31b | blend | rims with no station at the edge middle (9 bbench cases): sphere-class rims (major radius 0: dome, pocket floors) in closed form, apex chamfers, distance-angle chamfers on cones and spheres (80 BL31 as built) | BL31 | — | Opus |
| BL31c | blend | the march stalls on dense traced spines (a cubic of 8838 control points; step capped by a contraction rate near 4e-5): an exact iso-line cut in ssi/boolean or a span-sized contraction test (3 bbench cases) | BL31 | — | Opus |
| BL32 | blend | bbench fillet: the 1 wrong case first (find the cause, fix or refuse by name), then the 11 refusals by cause | BL31c | — | Opus |
| BL33 | blend | Consumed support faces (the `blend_trim` refusals: 4 bbench fillet, 1 chamfer): rails coincide or land on the far edge; remove the consumed face and merge the coincident edges in `Insert` | BL32 | — | Opus |
| BL34 | blend | bbench blend singletons by cause: `finish`, `nurbs`, the BL14g setback case, `corner_solve`, Law (fillet), and the chamfer `finish` case | BL32 | — | Opus |
| BL35 | blend | Pin parity, largest cause: the 41 `t_fillets` calls the pin builds and scx refuses as `BL10: blend_corner End(RunsOut)` (a round running out on a smooth face) | BL10 | — | Opus |
| BL35s | blend | Spoke ends: a run-out rail crossing off its support's edge (6 calls refused `geom_run_out`); grow the end face with a spoke edge on the support, through Insert (80 BL35 as built) | BL35, BL33 | — | Opus |
| BL35j | blend | The tangent Mixed corner refused `Unsupported{row:"BL35j"}` (peg front and concave chamfers, d2): define the corner's treatment and its truth before building (80 BL35 as built) | BL35, BL11 | — | Opus |
| BL36 | blend | Pin parity: the 30 `t_fillets` calls refused as `BL16: blend_unrolled` (Chain 9, Partway 7, Section 6, NotLine 3, NotStrip 3, Blocked 2) | BL16 | — | Opus |
| BL37 | blend | Pin parity: the 27 `t_fillets` calls failing in `plan_trace` (trace_rail 13, trace_undecided 7, trace_knife_edge 4, stalled, station, procedural) | BL18 | — | Opus |
| BL38 | blend | Pin parity, the rest: Setback Crowded (22 routed, not built), BL9 Turn (7), BL7n rib traces (12), BL12 cliff join (6), blend_finish (4), record build (4) | BL14d, BL9, BL7n, BL12 | — | Opus |
| BL39 | blend | Round corners at near-straight kinks (1e-5 to 1.15e-3 degrees, convex and concave) fail in `blend_trim` and `blend_corner_solve`; the pin builds them (14 PR3 rows, 81 §60) | PR3 | — | Opus |
| BL40 | blend | Room check for thin walls: a round or chamfer that would open the cavity behind a thin wall is refused by name, not built (6 PR3 rows in `blend_hollow` scx builds where the pin refuses) | PR3 | — | Opus |
| BL41 | blend | Run-on end against cap at an earlier round's end arc: the closed forms are the rolling ball's run-on, scx and the pin both cap (#2364); 12 PR3 rows, 7e-7 to 1e-4 off | PR3, BL32 | — | Opus |
| BL42 | blend | Too-large and below-tolerance sizes fail as `Failed` (trim, finish, rib) where they should be `Refused` naming the size that fits | PR3 | — | Sonnet |
| BL43 | blend | A chamfer-corner mitre point outside the corner (`BL9 Meet`, 4 rows) refuses naming the fit | PR3 | — | Sonnet |
| BL44 | blend | Rolling-ball stations fold near high spine curvature: on the slant-cut cylinder (R 5, 45°) grown by d ≥ 1.5, face 12's u-parametrization reverses within about ±0.58 rad of the ellipse's major end, so area counts the fold (+25.7 at d=2) while volume cancels it. Find whether the spine or Newton's root branch causes it and build the face injective. Truth at d=2: face area 97.1418 (Steiner total less the other faces). Check fillets of radius ≈2 on the same edge | OF14 | — | Opus |
| BL36b | blend | Chamfer rim past its wall (t_fillets 2893): the chamfer's cone band onto a plane square to the axis, as BL36 rolls a round rim; refused as Section until then | BL36 | — | Sonnet |
| BL36c | blend | Roll-over pin parity, the groups the pin builds to truth: `Partway` (7 t_fillets + 13 replay, rails leaving partway, `Overflow::Leaves`) and `NotStrip`/`NotLine`/`Blocked` (9 + 3), starting from the pin's `fillet_overflow.rs` and `fillet_cliff_overflow.rs` (80 "FG1 as built", "BL36 as built") | BL36 | — | Opus |
| BL36d | blend | The other unrolled-strip refusals the pin builds: `blend_unrolled` Section (7 t_fillets calls), Chain (7), NotStrip (4) and NotLine (3), plus the matching blend_replay rows (NotStrip 3, NotPlane 17 where the pin builds). Start from the pin's handling of each (fillet_overflow.rs and its callers), rewritten onto BL36c's crease path (one region per round, certified boolean) where it fits. Certified only; anything not yet certifiable stays refused by name | BL36c | — | Opus |
| UK1 | record | Withdrawn 12-01 (04 §1: ports are certified before merge). Was: `Basis::Unknown` for results of ported, uncertified methods (04 §1, 12-01): the variant and its wire tag in `scx-record`, a result warning naming the method, and propagation (an op reading an Unknown entity yields Unknown, never a bound; caches replay it; `Unproven` and `Measured` unchanged). Design first with an adversarial pass, then build; a blocker for any builder merging a ported uncertified method | — | — | Opus |
| BL45 | blend | Rails across NURBS knot lines (7 t_fillets calls): a zero-length rail step (an infinite RailKnot rate where the probe meets a knot line) is refused as `rail_order`, 5 calls misnamed; name it, then trace across the knot | BL37 | — | Opus |
| BL45b | blend | Rails across NURBS knot lines, sub-step 2: trace across the knot (80 "BL45 as built" Decision 2) — a one-sided rate probe, a station pinned on the knot line, one-sided pieces either side, a certified bound for the few-ulp sliver, and C0 joints accepted in rail_curve and the faces' consumers; the 7 t_fillets calls (1213 bent tube, 15858 lofts) build to truth or keep a named refusal | BL45 | — | Opus |
| BL45c | blend | Knot-line crossing, rail: first refuse by name any rail crossing a C0 knot line uncertified (sound), then build the hulled-jet pinned Krawczyk box P (componentwise hull of the two pieces' jets, t unknown) and the margin σ added to both spans (80 "BL45b as built"); prove P contracts on the 7 `rail_knot_line` calls | BL45b | — | Opus |
| BL45d | blend | Knot-line crossing, face net: carry BL45c's hulled box and margin σ into the face net's spans so the 7 `rail_knot_line` calls build with certified faces across C0 knots | BL45c | — | Opus |
| BL46 | blend | Tangent fade-out ends (6 t_fillets calls): a round whose edge fades to tangent at an end, refused today | BL37 | — | Opus |
| BL47 | blend | Roll-on across a G1 seam onto a round (7 t_fillets calls), with BL36's rim work | BL37, BL36 | — | Opus |
| BL52 | blend | Tangent-end run-out (9 t_fillets calls now `trace_tangent_end`, XT10; the pin builds `14283-chamfer-tangent-bore-edges#3` to truth): a round or chamfer whose edge ends where its faces meet tangentially. Stop the march at a certified angle off tangency and close the end on the faces' common tangent plane, not by marching into the singularity (rate grows as the angle off tangency to the -4). Overlaps BL46 (rounds that fade out at a tangent end); do them as one task | XT10 | — | Opus |
| BL52a | blend | Tangent-end chamfer without the virtual ball: a setback chamfer station system with no 1/θ term, proved regular at the tangent end, so `14283-chamfer-tangent-bore-edges#3` builds to the pin's truth (80 BL52+BL46 as built) | BL52 | — | Opus |
| BL52b | blend | Tangent-end endgame for rounds: blow up the tangent vertex (numerical-continuation endgame) so the certified march stays regular to the end, plus an insert end kind for rails meeting at a vertex; the 7 round calls (BL46's six, `cov-junction-y-junction-120-round#3`) (80 BL52+BL46 as built) | BL52 | — | Opus |
| BL52c | blend | Build BL52b's certified tangent-end endgame for rounds: first the single closing box on the tee and Y calls (C), then the blow-up station system (A: x = x_e + sξ, t = t_e − s, nested D1<Ser> normal row) through rails and net to the vertex, plus an insert vertex end kind; the five pin-built calls (tube-tee, tee-equal, edge-tangent, two pegs) checked by volume interval and fine mesh (80 "BL52b as built") | BL52b | — | Opus |
| BL53 | blend | Slow cone chamfers: a single blend call chamfering the README pulley's 4 web edges, or the enclosure's 4 boss feet (cones), takes about 515 ms against 1.3 ms for the 12-edge rounded block (82 "README3 as built"); profile it, find the cost (station count, SSI, setback or checks), fix it with the same bodies (bytes or closed forms) | — | — | Opus |
| BL54 | blend | Chamfers on curved supports: (1) a certified fold check so a held-setback chamfer whose feet leave the wedge refuses by name, never builds (BL17c decision 3 is false on curved supports, 80 "BL52a as built"); (2) analysis plus an adversarial pass on the chamfer definition on curved supports, fixed offsets against held setbacks, scored against every corpus truth (14283, 2893-elliptical, t_fillets, blend replay), then a ruling and the build if it moves | BL52a | — | Opus |
| BL54a | blend | Chamfers on curved supports with the pin's fixed offsets: measure the wedge once (from the chain's planar anchor, or else the narrowest wedge at the edge middles), then trace as an offset round; 14283 and 2893-elliptical checked against truth; BL17c's tilted-bar test updated and named (80 "BL54 as built") | BL54 | — | Opus |
| BL54b | blend | Unequal chamfer sizes through `unfolded_wedge` with a certified widest-wedge bound, refusing by name on a fold | BL54a | — | Opus |
| BL54c | blend | Retire the held-setback switch, keeping held setbacks only in the pin's stationwise case (planes conflict, distances uniform and equal) | BL54b | — | Sonnet |
| BL56 | blend | Wrong bodies first: `cov-fillet-variable-box-edge-1-to-5-on-its-cone#3` (law round on a cone, rel 4.8e-5) and `cov-fillet-section-curvature-pipe-on-plate-r2#3` (G2 EqualArea beside a curved support, rel 1.3e-4) build wrong volumes. Refuse both by name at once, then build the law section as the characteristic circle of the ball family and the G2 section's second-order jets, starting from the pin's algorithm (80 "FG1 as built") | FG1 | — | Opus |
| BL56b | blend | Variable-radius law kind named in the API (cross-section or rolling ball); rolling ball refused by name until the envelope exists, then built: ExactRound::Cone for a plane–plane linear law, then the characteristic circle in the net (80 "BL56 as built") | BL56 | — | Opus |
| SE1 | brep | From research by @N3MI (near-seam fixes in the pin). Seams clear of the operation, as one shared step before per-symptom seam fixes are ported. On each closed analytic face an operation reaches, turn the seam into the widest free gap of the region it touches (exact: a frame rotation about the axis, with a certified angular hull of the loops). The region is the other operand's footprint for a boolean, the band for a blend, and the moved loops for local and offset operations. Turn the seam back on faces whose input seam is still free afterwards, keeping face ids. Step 1: survey the corpus rows with near-seam refusals or defects (booleans 6, step replay 15, defeature 3, fillets 3, cadir 1), with the pin's per-symptom fix for each, and decide the step's API and where it hooks in. Step 2: build it. Then fold the scattered seam predicates and period helpers into one each. Out of scope: closed B-spline faces, a sphere's seam reaching a pole inside the band, and footprints covering the whole turn | — | — | Opus |
| TG1 | surface | From research by @N3MI (the pin's trim-gap bounds). Measure, don't build yet: a closed-form first try in `pcurve_edge_gap` and `curve_surface_gap` before bisection. Cut the curve, the trim and the net into Bézier pieces at common breakpoints (blossoming in outward-rounded intervals), then bound the gap by the largest numerator coefficient over the smallest denominator coefficient of the composed difference in Bernstein form. Count, over t_booleans and the blend suites, the evaluations it would save and where its bound is looser, plus extraction cost on long trims; adopt only if it is faster and no looser | — | — | Opus |
| EC1 | correctness | Wrong-body probe from the pin's later fixes: 51 of the fixes the pin made after its pin date (11-26) mended a wrong or invalid body (booleans 8, shell/offset 11, fillet/chamfer 5, sweep/coil/revolve 10, import 7, queries 3, other 7). For each one in an operation scx has, rebuild the shape from its description as our own difftest case and run it in scx. A wrong body goes to the front of the queue; a named refusal or truth is recorded. From research by @N3MI (a survey of 1,607 edge-case fixes in the pin's history, 12-01). The list is in the coordinator's private notes, not in this repo | — | — | Sonnet probe, Opus fixes |
| EC2 | correctness | Sampled decisions: list every place scx decides a side, a crossing, a coincidence or a classification from sample points (e.g. `scx-bodyq` side.rs's 7 fractions, `scx-boolean` faceface.rs and imprint.rs's 16, `scx-brep` check/radial.rs's 3, `scx-offset` revolved.rs's 9, `scx-check` cross.rs's 9). For each, say whether the samples only find a candidate that is then proved, or are the decision itself. Make the second kind certified, or refused when unproved, per the 12-01 rule. Also check, in the same pass, every tolerance compared with a quantity of other units (a speed or a squared distance read as a length, the pin's WR-51 and curve-check family). Estimates (mass quadrature, tessellation) are out of scope. From research by @N3MI (a survey of 1,607 edge-case fixes in the pin's history, 12-01). | — | — | Opus |
| EC3 | tests | Trigger matrix: the recurring edge cases (a notch or hole within 1e-5 of a seam, a pole or apex on a rim, a body far from the origin, faces flush or overlapping by the tolerance, a tangent contact at one point, a feature past an edge's end) as small shapes run through every scx operation, not only the one that reported them, so one operation's fix is guarded in all. Pairs with SE1, whose seam step covers the first case. From research by @N3MI (a survey of 1,607 edge-case fixes in the pin's history, 12-01). | EC1 | — | Sonnet |
| BO23s | boolean | Survey before building: the 99 t_booleans calls refused as `BooleanUnsupported::Nurbs` (the largest gap outside blends). For each, say where it is refused (SSI on a NURBS pair, a NURBS edge in `given`, imprint, pcurve fit, classify), what it waits on (SM9's general intersector, the fitter, the NURBS ray), and how the pin builds it. Propose build rows ordered by calls each unlocks, with BO23's own steps as the frame; the blend NURBS rows (BL7n) are counted too | BO23 | — | Opus |
| BL57 | blend | `5300-fillet-tube-rim-as-wide-as-its-wall#3` fails the contract (`Undecided`, a zero-width rim face): drop the zero-width face; write the loop sense right where a rail is a whole circle (80 BL18 note 1's 5 bodies); never return a body that fails the contract (80 "FG1 as built") | FG1 | — | Opus |
| BL55 | blend | `TooLarge` refused where the pin builds to truth (`every-fillet-after-fillet-front-r3-then-vertical-r2#3`: asks 2, room check says 1.49998): decide by closed form which side is right, then fix the room check after an earlier fillet (80 "FG1 as built") | FG1 | — | Opus |
| BL58 | blend | Replay `ladder_021_round_runs_on_into_the_earlier_round`: "no edge at [60.0, 39.79, 16.0]", the pick no longer resolves after the earlier round; a test-input fix, plus replay `#fit` (2.6e-7 against a 1e-9 truth) checked by closed form (80 "FG1 as built") | FG1 | — | Sonnet |
| BL59 | blend | A chamfer or round whose remainder face falls under the coincidence reach (replay `#fit`, d = 1 - 1e-6 on a 2e-6 top face): judge by PR1i's 12-01 rule. If merged, every vertex lies within the reach of its true place and the volume within the tolerance band, built symmetrically; else refuse TooLarge by name. Also the 1 - d = 1e-5 case that builds no body. Start from what the pin does at these sizes (80 "BL58 as built") | BL58 | — | Opus |
| OF2a | surface | Analytic surface offsets in closed form: plane, cylinder, cone, sphere, torus, with `Collapses` named. One function, called by 78's LO4 and by OF2 (ruling C). No blend dependency | — | — | Sonnet |
| OF1 | surface | `Blend::offset(d)`, exact only for `Section::Circle` with constant size on non-B-spline supports, and for BL4's exact classes: the blend of the offset supports (by OF2a), radius r ± d. `Collapses` when r − d ≤ 0. Any other blend answers `NoIdentity` (pin `procedural_blend/offset.rs` header) | BL1, BL4, OF2a | — | Opus |
| OF2 | offset | Offset faces by kind, with a distance per face (new): OF2a for analytic kinds, OF1 where its identity holds, `Definition::Offset` (PK2) for everything else, including other blends. `Collapses` named. The fixed paths of `offset_extension_as_itself` and `offset_extension_from_base` are the only paths | LY4, OF2a; PK2 and OF1 for the rest | offset → surface, brep | Opus |
| OF3a | offset | The executive with `Join::Extend` on analytic edge meets: edge meets by `scx-ssi`'s built pairs, gap closes, crossing loops resolved (always on in the pin), cells selected in BO12's merge. Reach has a budget (no `MAX_*` refusals). No pipe; `Unsupported::Join`. `outline_touch` as a read | OF2 | offset → ssi, boolean | Opus |
| OF3n | offset | Edge meets and gap closes on NURBS and procedural faces | OF3a; SM7, SM8, SM9 | — | Opus |
| OF4 | offset | `Join::Round`: slabs, tubes (cylinder, torus) and balls, joined outward and subtracted inward (erosion). The subset-boundary rule of §6f. Pieces are placed only at gaps and closed with one merge. The Steiner truths on convex bodies, plus the L-prism concave truth. Merge pieces and time are counted | OF2 | offset → make, boolean | Opus |
| OF4n | offset | Tubes on curved edges other than lines and circles, by the PK3b pipe | OF4; PK3b | — | Opus |
| OF5 | offset | `shell`, `thicken(Thicken)`, `offset_sheet`, thin features and wall room, with typed `WallTooThin`. Ports the `O/offset/tests.rs` tests that assert volumes and areas | OF3a | — | Sonnet |
| OF6 | offset | Offset with blends (§6g): the route is chosen by case (exact offset, `Definition::Offset` of the blend, or remove and reblend with the recorded `Size` and `Section`). Faces not identified are offset as ordinary faces. **The step-10 gate**, measured on both routes | OF3a, OF1, BL19, BL8c, BL17; PK2 | offset → blend, local | Opus |
| OF7 | offset | `offset_surface` and `certified_offset_net` fronts on PK2 | PK2 | — | Sonnet |
| OF8 | offset | A feature thinner than twice the wall (a pin on a cylinder, three pins on a block, a pin on a cut-ball cap) is refused `WallTooThin` where a closed form exists and the pin builds it; and a rounded disc shelled open at its rounded end, refused at wall 1.6 to 2 (PR2, 81 §61) | PR2 | — | Opus |
| OF9 | offset | `TopologyChanges` refusals the pin builds: a boss on a block, a ledge frustum, a slotted frustum at t=1, a holed plate's whole offset (PR2) | PR2 | — | Opus |
| OF10 | offset | `Faces.Face` on a countersink cone moved 2.9 to 3.18 (the pin builds it) and on a whole ball offset to its centre (PR2) | PR2 | — | Opus |
| OF11 | offset | A half ball with its flat on x=0, shelled either way, refused `Local.Unsupported.Replace.Collapsed`; the same on z=0 builds (PR2) | PR2 | — | Opus |
| OF12 | offset | Argument rulings for hostile offsets: a zero distance (scx builds the no-op body, the pin says Argument) and a 2e6 mm offset (scx builds, the pin caps it); decide and record, no wrong geometry either way (PR2) | PR2 | — | Sonnet |
| OF13 | offset | Shell thin bosses that are not cylinders (prisms, cones) and pins on curved, tilted or open bases, as OF8 does for cylinder pins on planes; the rounded disc at wall 1 in configuration (-5, -5), still `TopologyChanges` (80 OF8 as built) | OF8 | — | Opus |
| OF14 | offset | Wrong bodies: `offset/slant-cut-cylinder-grown-by-one-and-a-half` and `-by-two` build with volume exact and area off (dA 5.9e-3, 4.6e-2) since mr1i-sq (c0744c1f) let mass box the procedural offset face that used to refuse `NoBox`; find whether the offset face or its mass area is wrong and fix it, or refuse by name | — | — | — |
| OF14a | offset | Gate folded blend faces in `Join::Round`: after `scx_blend::blend`, check each new face's `Su×Sv` against the ball-to-foot direction at its stations and refuse by a typed fold cause, so the two slant-cut-cylinder cases refuse by name until BL44 lands | OF14 | — | Sonnet |
| OF15 | offset | `TopologyChanges` refusals on curved bodies the pin builds: the slotted frustum at t=1 (a face vanishes on a body with a concave notch) and the ledge frustum at 0.5, 1, 2 (planes tangent to the cone and cylinder); a CSG-of-sides reading or a vanishing-face event in the join (80 OF9 as built) | OF9 | — | Opus |

### 7.1 Graph and critical path

```
78 LY3 ──> LY4 ──────────────┬─> BL6 ──> BL7a ──┬─> BL8a ──> BL8b ──> BL8c ──┬─> BL9 ──┬─> BL10, BL11, BL13
BL1 ──┬─> BL3 ───────────────┘                  │                           │         ├─> BL14a ──> BL14d ──> BL14e
BL2 ──┘                                         └─> BL16 (with BL8c) ───────┤         │      └──> BL14b (MK11g) ──> BL14c
BL1 ──> BL4 ──> BL5 (with BL2)    BL4 ──> BL9   BL21 ──> BL9                │         ├─> BL12, BL15 (with BL16) ──> BL22
                                                                            │         ├─> BL24; BL9n (with BL7n)
SM7, SM8, SM6b ──> BL7n ──> BL8n (FT5, FT6) ──> BL14e B-spline              ├─> BL17 ──> BL23
                                                                            ├─> BL25 (via BL16); BL26
                                                                            └─> BL18 (count at BL9; gate when all corner rows land)
78 LO6 + BL1, BL3, BL4 ──> BL19 ──┬─> BL27 (with BL8c, BL17)
BL1 ──> BL20                      │
OF2a ──> OF1 (with BL1, BL4)      │
PK2 ──> OF7                       │
LY4 + OF2a ──> OF2 ──> OF3a ──┬─> OF5
      └─> OF4 ──> OF4n (PK3b) ├─> OF3n (SM7, SM8, SM9)
                              └─> OF6 <──┘  (and OF1, BL8c, BL17, PK2)
```

- **Critical path to the step-9 gate:** BL1 → BL3 → BL6 → BL7a → BL8a → BL8b → BL8c → BL9 →
  BL14a → BL14d → BL14e. In parallel, two chains decide when the gate closes:
  - BL14b and BL14c wait on MK11g;
  - BL8n and BL14e's B-spline group wait on SM7, SM8, SM6b, FT5 and FT6.
  The gate (BL18) closes when the last of these lands. BL21 must land before BL9.
- **Critical path to the step-10 gate:** BL8c and BL17 from the step-9 path, 78's LO6 → BL19,
  OF2a → OF2 → OF3a, and PK2 (for G2 rounds whose supports all move). All of these lead to OF6.
  The step-10 gate does not wait for the step-9 corner tail (BL10 to BL26).

**Can start now:** BL1, BL2, BL21 and OF2a. They wait on no unbuilt row. 77's PK2 and PK3b can
also start now (they need PK1 and FT7, both built). LY4 is a one-line change that follows 78's LY3
as soon as LY3 lands. BL3, BL4 and BL20 follow BL1 (and BL2, for BL3).

**Waits on:**

- BL3 waits on BL1 and BL2.
- BL4 waits on BL1. BL5 waits on BL1, BL2 and BL4.
- BL6 waits on LY4, BL1 and BL3. BL7a waits on BL6. BL7n waits on BL7a, SM7, SM8 and SM6b.
- BL8a waits on BL6 and BL7a. BL8b waits on BL8a and BL3. BL8c waits on BL8b. BL8n waits on BL8c,
  BL7n, FT5 and FT6.
- BL9 waits on BL8c, BL4 and BL21. BL9n waits on BL9 and BL7n.
- BL10, BL11, BL13 and BL14a wait on BL9. BL14d waits on BL14a. BL14b waits on BL14a and MK11g.
  BL14c waits on BL14b and BL21. BL14e waits on BL14d, and on BL8n for its B-spline group.
- BL12 and BL15 wait on BL9 and BL16. BL22 waits on BL15 and BL14d.
- BL16 waits on BL7a and BL8c. BL17 waits on BL8c and BL2. BL23 waits on BL17.
- BL24 waits on BL9 and BL14d. BL25 waits on BL16. BL26 waits on BL3 and BL8c.
- BL18 counts from BL9, and is the gate once BL9n to BL17, BL14a to BL14e and BL21 to BL26 land.
- BL19 waits on 78's LO6, BL1, BL3 and BL4. BL20 waits on BL1.
- BL27 waits on BL19, BL8c, BL17 and 78's local move.
- OF1 waits on BL1, BL4 and OF2a. OF2 waits on LY4 and OF2a; on PK2 and OF1 for the rest.
- OF3a waits on OF2. OF3n waits on OF3a, SM7, SM8 and SM9.
- OF4 waits on OF2. OF4n waits on OF4 and PK3b.
- OF5 waits on OF3a. OF6 waits on OF3a, OF1, BL19, BL8c, BL17 and PK2. OF7 waits on PK2.

## 8. Truth tests per task

Every row also has its result contract run by its tests (R17). Counts of added work (station
solves, merge pieces, evaluations) are taken by side-channel before and after, and are not
committed.

| Task | Truths (assert geometry, not the pin's output) | Pin tests to port that assert outcome |
|---|---|---|
| LY4 | the layer check passes with both crates present | — |
| BL1 | the station of a constant round between two planes at angle α is at the closed-form centre; rigid and scale invariance; the station is certified (its box contains the root); a cache hit equals a fresh solve | `BL/fillet_section/station.rs` tests asserting feet |
| BL2 | contact order n+1; Meusnier; the equal-area law at three angles and two orders; the middle radius 1.38860; the conic's implicit equation; cos(θ/2) = 3/5 gives the circle; ρ = √2 − 1 at a square edge (double-double); chord = ruled chamfer | `section.rs` and `tay.rs` tests asserting geometry; not the memo-size test (`:2653`) |
| BL3 | the certified bound ≥ the sampled distance on every span; an edit recertifies only the touched spans; a cylinder round's net is within bound of the cylinder; reduce and taper either hold the asked continuity or answer by name | `certificate.rs` and `feet_tm.rs` tests asserting bounds |
| BL4 | plane-plane gives a cylinder; plane and perpendicular cylinder give a torus; three planes give a sphere at the corner; a non-exact case gives `None` | `fillet_exact` tests asserting kind |
| BL5 | `Radius` and `Chord` sheets keep their kind and size (the chord width w gives r = w/(2cos(θ/2))); `Curvature` builds with contact order 3 | scx-make's existing tests |
| BL6 | rails on the supports within bound; rails end on the face boundary; knife edge (angle → 0) handled or a named cause; cone on an arc is exact | solver tests asserting rail geometry |
| BL7a, BL7n | `Leave` points on both the rail and the boundary, within bound | `fillet_intersector` tests asserting points |
| BL8a-c, BL8n | one block edge: volume loss (1 − π/4) r² L; area by closed form; `Made` names every face; on a NURBS support (BL8n) the pcurve lies within its bound | `tests/blend.rs` single-edge cases |
| BL9, BL9n | Join of two plane rounds is a plane round; Mitre is the bisector plane; End on an end face is the closed-form curve; `classify` returns a route for every vertex of the corpus (totality is by the `match`, this only exercises it) | `tests/blend.rs` and `blend_chamfer_corner.rs` cases of those events |
| BL10 | a round that runs out on a smooth face ends on the face's tangent line | `round_runs_out_past_its_side_edge.rs`, `round_ending_at_a_slight_bend.rs` |
| BL11 | Mixed corners of convex and concave edges meet the closed-form patch boundaries | old 3×2 cases asserting volume |
| BL12 | the cliff join's volume against the closed form on a stepped block | `blend_overflow_first.rs` |
| BL13 | equal-radius three-edge block corner is a sphere octant; unequal radii give a certified patch | Ball cases asserting volume |
| BL14a | setback points at the closed-form distances on a block corner; the scale search's bracket is proved, or the result says it is not | `blend_setback` scale tests asserting geometry |
| BL14d | the N-sided fill's sides lie on the setback boundary (G0, proved); the result is `Unproven` with no other claim | — (new) |
| BL14b | Setback G1 tangent-continuous at every boundary by certificate | the re-captured G1 cases |
| BL14c | G2 `Unproven` with a certified bound or none; G2 beside a curved face gives G1 with a warning, or is refused under `RefuseBelowG2` | the re-captured G2 cases (BL21) |
| BL14e | each F11 group: the corner is built (G0 proved at least), never the old patch | the pin's F11 cases asserting volume |
| BL15 | facet chamfer corner is planar; Swept turn is a swept round of the turn; corner roll-over volume is the closed form on #10876's fixture; End Open leaves the named hole | `turn_over.rs`, `blend_hollow.rs` |
| BL16 | rolled volume and area by closed form on a block whose round exceeds the neighbour's width | `blend_overflow_first.rs`, `blend_crossing.rs` |
| BL17 | chord equals chamfer; distance-angle chamfer by trigonometry; a linear law round's volume by integration; Smooth round on a straight run has contact order n+1 | `tests/blend.rs` chamfer and variable cases |
| BL18 | every corpus case built, routed through the Setback, or `Unsupported` only where the N-sided fill is not built; none refused for a class; every result that moves from the pin passes its class's truth above | `kernel_cases.rs` |
| BL19 | identify reads the stored section exactly; a sample-only face is not identified; remove then re-blend gives the input back within its bound; a grown face is certified | `fillet_removal` tests asserting volume |
| BL20 | write then read gives the same definition bit for bit | `O/blend_definition.rs` tests |
| BL21 | — (measurement; side-channel counts) | — |
| BL22 | four non-coplanar chamfers meet in a corner whose faces lie on the chamfer planes or a fill with G0 proved; a both-convexity triple is built, not refused | `blend_chamfer_corner.rs` |
| BL23 | a full round between parallel planes at gap 2r is a half cylinder | `law_radii.rs` tests asserting geometry |
| BL24 | separated ends meet their end faces on the closed-form curves | — (new; 76 Q4 found no corpus case) |
| BL25 | the whole-chain tangent roll-over volume by closed form | `tangent_rollover.rs` |
| BL26 | a G2 face with reduce or taper answers by name; with exact it builds | — |
| BL27 | a moved block face with its rounds keeps the closed-form round volumes; move and move back gives the input within its bound | — (new) |
| OF2a | the offset of a plane, sphere (r ± d), cylinder, cone and torus (minor radius r ± d) matches the closed form; collapse named | `OF/offset_geometry_creation.rs` analytic tests |
| OF1 | the offset of a constant circular round between planes is the round of r ± d; r − d ≤ 0 gives `Collapses`; a Smooth round gives `NoIdentity` | `procedural_blend/offset.rs` tests |
| OF2 | per-face distances give the closed-form surfaces; a non-identity blend's offset is within its PK2 bound | `OF/offset_geometry_creation.rs` tests asserting geometry |
| OF3a, OF3n | an offset block by d (extend) has volume (a + 2d)(b + 2d)(c + 2d); an inward offset past half the least width is empty or `Collapses`; crossing loops resolved | `O/offset/tests.rs` volume cases |
| OF4, OF4n | the Steiner formula for convex blocks and cylinders; the L-prism concave volume (§6f.2); an inward rounded block offset is the shrunk block | — (new) |
| OF5 | shelled-block and thickened-sheet volumes; `Thicken::Both` symmetric | `O/offset/tests.rs` shell and thicken cases; `offset_history.rs` |
| OF6 | **the step-10 gate:** a G2 round with all supports moved, offset exactly, and a G2 round with one support moved, reblended, both have contact order 3 at both rails by certificate; a conic round stays conic with the same ρ | `offset_faces.rs` reblend tests asserting outcome (not the `Circular` push) |
| OF7 | PK2's truths through the front | `offset_surface.rs` (4 tests) |

## 9. Open questions

Answers marked **Answered 11-29** follow review-80, as accepted by the coordinator's ruling L.
Questions that belong to the owner stay open.

- **Q1. Where does the blend definition live?** **Answered 11-29:** in `scx-surface`, as 01
  places procedural definitions. There is no new crate. The growth is split by module, and
  dropping BL3a's duplicate trims it.
- **Q2. Is there one corner classifier, or one per event?** **Answered 11-29:** one total
  `classify` with one plan type, in a corner module of `scx-blend`, with its own `CornerError`.
  Builders share the plan. They do not fall back to each other.
- **Q3. The End three-edge cap** (76 Q2, 5 corpus cases reaching the old Coons patch at
  `p3.rs:2155`). **Answered 11-29 (ruling H):** where all three supports are planes, a
  closed-form cap comes first. Otherwise the cap is routed through the Setback's N-sided fill
  (`Unproven`). It is `Unsupported` only until BL14d lands.
- **Q4. Do records store the blend definition exactly?** **Answered 11-29 for `scx-record`:**
  yes, by 01's row (exact procedural records), so BL20 does not wait. **Open (owner, 04 §6,
  #13789):** whether `scx-import-sc` recovers a definition from a pin record. If it does not, an
  imported round without a stored definition is identified only by BL4's certificate, or not at
  all, and is then offset as an ordinary face.
- **Q5. Size on reblend.** **Answered 11-29:** when only some supports move, the blend is put back
  at its recorded size (as the pin does, `rb.size`, `offset_faces.rs:1110`). When all supports
  move by the same d, the face is offset, not reblended: exactly by OF1 where its identity holds,
  otherwise by `Definition::Offset`.
- **Q6. Is `hard_g2` a bool or an enum?** **Answered 11-29:** an enum,
  `ContinuityDemand { AcceptG1Fill, RefuseBelowG2 }`.
- **Q7. The roll-over without a second pass.** **Answered 11-29:** it is classified from the plan
  plus the trace's `Leave` records. A miss is `Unsupported` by name and counted, and is then
  fixed by extending the classifier, never by a second pass.
- **Q8. Which join does `shell` use by default?** **Answered 11-29:** none. `Join` is a required
  parameter with no `Default`.

## 10. Against this plan

- **It is a big step.** About 150,000 pin lines become `scx-blend`, plus about 30,000 into
  `scx-surface`. Deciding instead of retrying (R11, R12) means the classifier must be complete
  where the pin's retries patched gaps case by case. `classify` is total by construction. Where
  an event is not built, the corner goes through the Setback's N-sided fill (`Unproven`), so the
  long tail shows up as `Unproven` corners, counted by BL18, rather than as refusals.
- **The gate waits on unbuilt lower rows.** The step-9 gate needs MK11g for certified G1 and needs
  the general SSI and NURBS pcurve rows for B-spline supports. Analytic work goes first, so most
  of the corpus is built early, but the gate closes only when those rows land.
- **The order of 76 puts the app switch late.** The app switch waits on the Setback (BL14a to
  BL14d). Users keep the pin's blend until then.
- **Certified steps may cost more than halving on easy cases.** BL6 counts stations and units
  before and after, on the corpus (the regression rule).
- **Recognition in `scx-local`, below `scx-blend`, splits the blend code** across two crates, and
  BL19 waits on 78's LO6. If step 8 slips, step 10's gate (OF6) slips with it.
- **The rounded join** may still be slow on many-faced bodies, even with pieces placed only at
  gaps. It is a mode the caller asks for, so its cost does not touch `Join::Extend`. OF4 counts
  it.
- **Imported rounds** without stored definitions depend on the owner's answer to the import part
  of Q4.

## 11. Proposed 04 rows (for review; amended 11-29 after review-80)

| date | status | decision | why/against | ref |
|---|---|---|---|---|
| 11-29 | Proposed 11-29, for review | **Step 9 and 10 plan.** `scx-blend` plans from `&Brep` and builds in one `Draft`. Corner events are decided before building by one total `classify` (an exhaustive `match`, no refusal arm), with one builder per event and no fallback between events or to an old patch. A vertex whose own event is not built is routed through the Setback, whose last step is an N-sided fill answering `Unproven` (04 row 113). This covers 61's F11 `None` reasons, F4 and F14. `Unsupported::Corner { event, sub }` is the answer only where even that fill is not built. It is never a refusal. The step-9 gate (BL18) is the fillets corpus with the pin under `UpstreamFixes::all()`, after every corner row has landed, and every result that moves from the pin is checked against its class's truth. No refuse-then-retry on a copy: overflow and roll-over are planned from the trace. This removes `overflow_first` (`O/blend.rs:1316`, called at `:2136`), `OVERFLOW_GOES_FIRST` (`:1207`), the roll-over passes (`:2030-2080`) and `chain_alone` (`:1470`). No upstream-fix flags: each live flag's fixed path is the only path, and six blend and offset flags are already retired in the pin. Tasks: 80 §7 | The pin's retries and flags are the hazards; deciding first gives one set of proofs. Against: the classifier must be complete where retries patched gaps. It is total by construction, and its weak cases come out `Unproven`, counted by BL18. The gate waits on MK11g and the step-5 and step-7 NURBS rows | 80 §1.1, §1.2, §5, §6; 04 row 113; review-80 |
| 11-29 | Proposed 11-29, for review | **`Definition::Blend` is in `scx-surface`, owned by step 9 (BL1-BL4)**, with the section generator (including the pin's `tay.rs`), the certificate (per span with its uv region, 04 row 93, including `feet_tm.rs`), and exact rounds decided by predicate. The general numerics are already in `scx-num` (11-26), and nothing more moves there (04 row 87). The definition holds no cache. The station cache is owned by the caller and passed `&mut`, and the equal-area weight is an exact solve keyed by (order, α) with a memo local to the call. There is no kernel memo, no operation-scope counter and no `NetScope`. A face carries its certified net as its surface and its definition as its record, and each reader names which one it reads. The net's tolerance and fit mode are parameters of `to_nurbs` | Closes the gap between 01 step 5 and 77 Q1. Interior mutability and process-wide tables would bring back shared state or interpolated values. Against: `scx-surface` grows by about 30,000 lines | 80 §1.2 R15, §2; review-80 findings 2, 3, 10, 11 |
| 11-29 | Proposed 11-29, for review | **`scx-make`'s `FilletSection` moves onto `(Size, Section)`** (BL5): `Radius` → `(Constant, Circle)`, `Chord` → `(ChordWidth, Circle)`, `Curvature` → `(Constant, Smooth{G2, EqualArea})`. `Size` gains `ChordWidth`. One request type runs from the request to the record | `FilletSection::Chord` is a circle sized by its chord, not the straight chord section. Mapping it to `Section::Chord` would turn a round into a chamfer. Against: the scx-make API changes; it has no outside callers yet | 80 §1.2 R13, BL5; review-80 finding 9 |
| 11-29 | Proposed 11-29, for review | **The rounded join is `Join::Round`, a mode the caller names.** It builds slabs, tubes and balls, joined to the body outward and subtracted from it inward (erosion). On a subset of faces, tubes and balls are built only between asked faces, and edges to unasked faces are closed by extension. Pieces are placed only at gaps and closed with one merge, and the cost is counted. `Join::Extend` never falls back to it: a gap it cannot close is `Unsupported::Join { edge, why }` with the size that failed (removes `OX/p1.rs:1608-1650`). `shell`, `thicken` and `offset_faces` take `Join` as a required parameter with no default | 01's `scx-offset` row; a fallback hides the gap. The Steiner truth holds only for convex bodies, so a concave truth is added. Against: callers must choose | 80 §6d, §6f, Q8; review-80 finding 17 |
| 11-29 | Proposed 11-29, for review | **Offset with blends carries the recorded `Section`** (removes the `Circular` push at `OF/offset_faces.rs:1108`). The route is chosen by case. When all supports move by d, the blend face is offset: exactly by `Blend::offset` (only a constant circle on non-B-spline supports, or an exact class), otherwise by `Definition::Offset` of the blend. When only some supports move, the blend is removed and put back at its recorded `Size` and `Section`. Blends are identified from the stored definition, then by BL4's certificate. A face that only samples agree with is not removed; it is offset as an ordinary face. The step-10 gate is contact order 3 at both rails, by certificate, on both routes | 01's step-10 gate. The pin's own `procedural_blend/offset.rs` limits the exact identity to the circle and exact classes. Against: an imported round without a stored definition depends on the owner's import answer (Q4) | 80 §6c, §6g, Q4, Q5; review-80 findings 1, 14, 15, 16 |
| 11-29 | Proposed 11-29, for review | **Removal never writes a grown face without a bound**: neighbours extend by their exact surface or are recertified (replaces `grow_face`, `BL/fillet_removal.rs:1782`). Implemented in 78's LO6 entry as BL19 extends it | 04 rows 93 and 94. Against: recertifying costs more than writing the domain; only touched spans are recertified | 80 §6b |
| 11-29 | Proposed 11-29, for review | **`thicken` takes `Thicken::{Out, In, Both { out, inside }}`**, replacing `symmetric: bool`. `Both` offsets its two sides with opposite signs, so OF1's `Collapses` case is reachable from `In` and `Both`. Caps in the offset's reach become the budget, with an undecided answer past it (`OX/reach.rs:888-891`, `:2019-2022`; `OX/step_gaps.rs:59`) | 75 R6, R7. Against: none known | 80 §6d, §6e |

## 12. What this note did not do

- It did not build or run the pin, measure any work count, or run any scx code.
- It did not read copyleft kernels. Every algorithm named is from the pin (Apache-2.0) or from a
  published source (the equal-area law, the Steiner formula, the conic's implicit form).
- It did not plan step 8 (`scx-local`, `scx-taper`). That is 78. This note names what BL19, BL27
  and OF6 need from 78's rows (LY3, LO4, LO6, the local move).
- It did not plan `feature_executive`, `hcr` or the weld bead, which 01 places in other crates.
- It did not re-derive 76's corner census or 61's fallback list. It cites them.
- It did not count swallows by kind beyond the §0 patterns. Some of the 194 in `FE/` may be
  benign reads of an optional.

## 13. BL1 as built (11-29)

BL1 adds `scx_surface::blend` (the definition and its certified station) and moves the
interval patch jets from `scx-ssi` into `scx_surface::patch`, so the station can certify
without depending upward. `scx-ssi` re-exports them and is otherwise unchanged.

### 13.1 What exists

- `Blend { supports: [Support; 2], spine: Curve, size: Size, section: Section }`, built by
  `Blend::new` (refuses a size that is not positive and finite, `BlendError::SizeNotPositive`).
  It derives `Debug`, `Clone` and `PartialEq`, it is `Send + Sync`, and it holds geometry only.
- `Support { surface: Arc<Surface>, side: Side, rail: Curve2 }`. `Side::{Front, Back}` says
  which side of `S_u x S_v` the ball lies on. The rail is the uv curve that seeds the foot at
  each spine parameter (the edge's pcurve, or a traced contact curve), as the pin's definition
  holds its rails.
- `Size::{Constant(Length), ChordWidth(Length)}` (`#[non_exhaustive]`, room for BL17's laws).
- `Section::{Chord, Circle, Smooth { order: SmoothOrder, fullness: Fullness }, Conic(Rho)}`
  (`#[non_exhaustive]`). `SmoothOrder::{G2, G3, G4}`; `Fullness::EqualArea` (the default; the
  enum is `#[non_exhaustive]` for BL2); `Rho::new` refuses ρ outside (0, 1) with
  `SectionError::RhoOutOfRange`. The section is data only (R13): BL2 builds it.
- `Blend::station_in(t, &mut StationCache) -> Result<Station, StationError>`.
  `Station` holds `t`, the feet's parameters `uv`, the `feet`, the `centre`, the `radius`, the
  proved box `proved: [Ivl; 4]` in `(u1, v1, u2, v2)`, and `bound`, the certified upper bound on
  how far the centre and the feet lie from the exact ones (R16).
- `StationCache<'b>`: four slots (`StationCache::SLOTS`, the pin's memo of four), owned by the
  caller, keyed by the blend's identity (`ptr::eq` under the borrow `'b`) and `t`'s bits.
  A different blend empties it.
- `StationError::{ParamNotFinite { t }, NoFoot { t, support }, Undecided { t, residual }}`.
  Each error type has `kind()`, `name()`, `Display` and `std::error::Error`.
- `scx_surface::patch::{Patch, Jet, Jet1}`: `Patch::new(surface, &Extent2d)` as before, and the
  new `Patch::at(surface, uv)`, which homes the patch at a point. `Jet` is now `Jet<T = Ivl>`
  with public fields, so the station builds an `f64` jet with the same type.

### 13.2 How the station is solved

The system is the module's: `F(x) = [S1 + r m1 − S2 − r m2, (S1 + r m1 − C(t)) · C'(t)]` in
`x = (u1, v1, u2, v2)`, with `m_i` the unit normal towards the ball. `ChordWidth(w)` puts
`r = w / |m1 − m2|` into the system, so there are still four unknowns. It is written once,
generic over `Trig` (implemented by `f64` and `Ivl`).

1. Seed from the rails at `t`. Newton (`scx_algo::krawczyk::newton`) runs in `f64` on the
   surfaces' own second-order jets.
2. Home each support's `Patch` at Newton's foot. Precondition with the inverse of the
   Jacobian's midpoints, then run `krawczyk_region` with `F` and its Jacobian enclosed over
   boxes by the patch jets.
3. A proved box gives the station: the value at Newton's root, and `bound`, the largest
   distance from it to the enclosures of the two offset points and the two feet over the
   proved box.

Nothing falls back. A support with no normal at an iterate is `NoFoot`; a root Krawczyk does
not prove is `Undecided`, carrying the point residual when it could be enclosed.

### 13.3 Decisions, for and against

- **`Definition::Blend` is not a `Procedural` variant yet.** The data type is
  `scx_surface::blend::Blend`. It joins `Definition` with BL3, which builds the net that
  `Procedural` evaluates. For: adding the variant now would need an arm that fails in
  `Procedural::new` and in every evaluator, the failing default R1 forbids. Against: BL1's
  row names `Definition::Blend`, and BL20 (record) needs the variant. BL20 already waits on
  BL1 and is better placed after BL3.
- **Patch jets moved to `scx-surface`.** For: the station needs interval jets of a support, and
  they are surface geometry. Leaving them in `scx-ssi` would make `scx-surface` depend upward.
  The move is mechanical; `scx-ssi` re-exports and its `dot`, `lift` and `mid` helpers stay
  there. Against: the move touches compared code in `scx-ssi`, so `t_ssi` must stay green
  (it does, §13.5).
- **The rails are in the definition, and the station is a pure function of `(blend, t)`.** The
  seed is the rail's point, never a cached neighbour's root. For: a cache hit equals a fresh
  solve bit for bit, so the cache cannot change a result, and no inversion or budget is needed
  to seed. Against: a rail far from the true contact costs Newton steps, and a rail on the wrong
  branch gives the wrong station (certified as a root, but of the other branch). A traced rail
  (BL6) is close by construction.
- **The cache is keyed by the blend's identity, not equality.** For: an equality test over two
  `Surface`s and two curves costs more than a solve's first step. Under the `'b` borrow the
  blend cannot change while the cache refers to it. Against: two equal clones do not share
  hits. Neither the trace nor a corner build uses two clones of one blend.
- **`Undecided` carries `residual: Option<f64>`, not the plan's width.** For: the box width
  means nothing when no box was proved; the residual at Newton's point says how far it is from
  a root. Against: a caller wanting the width of a failed box gets nothing. No caller wants it.
- **The spine is `scx_curve::Curve`.** For: no new type. Its jet and interval jet already
  exist. Against: none known.
- **`Fullness` has only `EqualArea`.** `MiddleRadius` comes with BL2, which builds sections.
  `Rho` is checked now, so a bad conic is refused when the definition is made.
- **Procedural supports have no `Patch` enclosure yet**, so their stations are `Undecided`,
  not guessed. That is honest until the procedural kinds get interval jets.
- **`bound` covers the centre and both feet.** One number, the largest of the four reaches,
  since the trace and the certificate need all three points.

### 13.4 Tests

All are new; none were removed. `patch::tests::jets_hold_the_surface_partials` moved with
the patch from `scx-ssi` to `scx-surface`, unchanged except for its imports.

- `constant_round_between_planes_is_at_the_closed_form_centre`: three wedges (90°,
  cos a = ±3/5) × three radii × four `t`. The centre is within `bound` of `(t, r cot(a/2), r)`,
  `bound < 1e-9`, and the proved box holds the closed-form feet.
- `square_edge_box_holds_the_exact_feet`: at the 90° wedge the frames are exact, and the box
  holds the exact feet with no slack.
- `chord_width_round_between_planes`: `r = w / (2 cos(a/2))`, and the centre is checked
  against the closed form.
- `cache_hit_equals_fresh_solve`: a hit equals a fresh solve bit for bit. A cache used with
  another blend answers for that one. Past the four slots the oldest is replaced and the
  answers do not change.
- `blend_is_plain_shareable_data`: `Send + Sync`. A clone equals the original and still does
  after a station is solved; a different size is unequal.
- `round_between_plane_and_cylinder`: centre `(t, 2√(Rr), r)` and the cylinder's foot. The
  rails are off the feet, so Newton does the work. The closed-form cylinder and its NURBS net
  give the same stations to 1e-12.
- `station_is_rigid_and_scale_invariant`: rotation, translation and uniform scaling by 2.5,
  with the rails moved through the uv map and the spine's reparameterisation. The station
  moves with the motion.
- `a_foot_with_no_normal_names_its_support`: a rail held at a sphere's pole gives
  `NoFoot { support: 1 }`.
- `refusals_are_typed`: a size that is not positive, ρ outside (0, 1), and `t` not finite are
  refused by type. Two facing parallel planes 1 mm apart with a radius-2 round have no
  station, and the answer is `Undecided`.

### 13.5 Measured (throwaway counters in `station.rs`, not committed; release)

Best of one release run of 1,000 calls per row, on wedges with radius or chord width 2 mm.
"Newton evals" are calls of the `f64` system with its Jacobian. "Interval evals" are enclosures
of the system over a box: one at Newton's point (the residual and the preconditioner), then
one each for Krawczyk's value and Jacobian.

| case | solves per call | Newton evals per solve | interval evals per solve | µs per call |
|---|---|---|---|---|
| constant, fresh cache each call (3 wedges) | 1 | 2 | 3 | 22.8-24.7 |
| chord width, fresh cache each call (3 wedges) | 1 | 2 | 3 | 25.3-25.7 |
| constant, four `t` repeated with one cache | 0.004 | 2 | 3 | 0.09-0.10 |

A cache hit costs about 0.1 µs, against 23 µs for a solve. Planes are linear in uv, so
Newton takes one step and one check here; curved supports take more steps (§13.6).

Before: there was no station in scx. The pin's station sits behind its four-slot memo; BL1
keeps four slots, owned by the caller. A per-round count on the fillets corpus needs a caller
(the trace, BL6), so it moves to BL6, which counts solves per round with and without the
cache.

### 13.6 Open

- Newton steps on curved supports, and the cost of a solve on the fillets corpus, are counted
  by BL6, which has the rails a trace gives.
- BL3 adds `Definition::Blend` to `Procedural` once the net exists.
- Procedural supports (offset, extrusion, revolution, blend-on-blend) need interval jets to
  be certified. Until then they are `Undecided`.
- A rail on the wrong branch is certified on the wrong branch. BL6's trace owns the choice of
  branch, and its truth row should include a case where the branches are close.

## 14. OF2a as built (11-29)

`Surface::offset(d: Length) -> Result<(Surface, UvMap), OffsetError>` and the same method on `Plane`, `Cylinder`, `Cone`, `Sphere` and `Torus` (`scx-surface/src/offset.rs`; exported `OffsetError`, `Collapse`). It is the closed-form surface offset that 78's LO4 and this note's OF2 and OF1 call (ruling C). Exact by rule: each size is one sum; no fit, no sample, no allocation.

**The map.** The offset by `d` is the surface of the points `p + d n(p)`, `n` the unit normal along `S_u x S_v` (the kind's own, so a reversed kind offsets the other way). The result is a surface of the same kind and the `UvMap` of the crate's edits (`reversed`, `transformed`): the offset's point at `map.apply(uv)` is the source's point at `uv` moved by `d n(uv)`. A pcurve of the source is a pcurve of the offset under it.

| kind | the offset by `d` (`s` = the sense's sign) | uv map |
|---|---|---|
| plane | the frame moved `d` along its z, axes kept to the bit | identity |
| cylinder | radius `r + s d` | `u` (arc length) scaled by `r' / r`, the angle kept; `v` identity |
| sphere | radius `r + s d` | identity (fractions of a turn) |
| cone | radius at `v = 0` is `r + s d cos(h)`; frame moved `-d sin(h)` along its z; slope and half-angle `h` the same | identity |
| torus | minor radius `m + s d`; major and frame the same; the horn torus where `m'` equals the major radius exactly | identity |

The cone's pair is derived from `S(u, v) = O + rho D + v s Z` and `n = c (s D - k Z)` (`c = cos h`, `k = tan h`, on the nappe `rho >= 0` the domain holds): moving by `d n` changes `rho` by `s c d` and the height by `-c k d = -d sin h`, which keeping `v` fixes as a radius change and an origin shift. It is the pin's `base_radius + cos(semi) d` and `-sin(semi) d` along the axis (`cone/p2.rs:946`), with the sense's sign on the radius only: the pin folds the sign into both because its z is already flipped; here the point reads `axes.z = s Z` and the normal reads `Z`, so the shift has none.

**Where it is not a surface** (`OffsetError`, typed, with the exact place):
- `Collapses { part: Radius, radius, at }` for a cylinder or sphere whose radius would be zero or less; `Tube` for a torus's minor radius; `Apex` for a cone whose radius at `v = 0` would be negative (zero builds). `radius` is the size the offset would have and `at` the signed distance at which it is exactly zero (`-s r`, and `-s r / cos h` for the cone), so a caller with a tolerance (the pin's `approx_tol_3d`) compares `radius` to it. 78's face-level `Collapses { face, radius, by }` is this with the face added.
- `Spindle { major, minor }` (Unsupported) for a torus whose minor radius would pass the major: no such kind. Equality is the horn torus.
- `NotFinite` (the distance), `Overflow` (a size or the origin), `Unsupported { surface }` for NURBS and procedural surfaces (PK2 and OF1's).

**Decisions.**
- **Exact zero, not the pin's tolerance.** The pin returns `None` below `approx_tol_3d`. A radius of `1e-9` is a surface; the caller who wants a tolerance reads `radius`. For: the surface function has no tolerance to pick. Against: every caller repeats the comparison; `at` and `radius` are there to make it one line.
- **A cone is not truncated at its new apex.** The pin builds a cone truncated at the new apex when one end radius goes below tolerance. Here the cone is infinite, so the surface exists whatever `d`, except that the cone kind cannot place a negative radius at `v = 0` with the same uv (`Apex`). For any offset the part of the domain with `rho + s d cos h <= 0` has no image; `Cone::pole` of the result says where the new nappe starts. For: no extent invented; a face's own extent decides. Against: the face-level caller must check its `v` range against the pole, which the pin did by truncation. OF2 does that once for all kinds.
- **A cylinder's offset carries a nontrivial `UvMap`.** Its `u` is arc length, so the same point has a different `u` on the offset. The first draft returned the surface alone and called the uv unchanged; `t_offset` found the cylinder wrong at 45 of 250 inputs. All five kinds return the map, so a caller does not special-case the cylinder.
- **Signed by the surface's own normal** (not by the outward normal): a reversed kind offsets the other way. For: it is `p + d n`, whatever the sense. Against: a caller thinking in "grow the solid" must know the face's sense.

**Tests.**
- `scx-surface/tests/offset.rs` (8): every kind in both senses (cones of both signs of half-angle) at 865 points: the offset's point at `map.apply(uv)` equals `p + d n` to `1e-13 (1 + |p| + |d|)`, and its normal equals the source's; each size is its closed form to the bit; the offset of an offset is the offset by the sum; zero is the surface itself; a cylinder, sphere and torus collapse at their exact `at` (both senses, `0` and negative radii), a torus is horn at `m' = M` and `Spindle` past it, a cone collapses at `-r / cos h` (1% short builds, 1% past does not); non-finite distances and NURBS are refused with their kind and name.
- `scx-difftest` `t_offset::offset_point`: against the pin's `create_offset_surface` on 250 specs (frames off every axis, both senses via the mirror, parameters on and off the breaks, `|d| <= 0.15` so nothing collapses or truncates): the same point at the same pin parameter to `1e-12` relative.

**Added work** (release timer, 2,000,000 calls each, throwaway, not committed; a bare `Kind::new` of the same size is the baseline):

| call | offset | bare constructor |
|---|---|---|
| plane | 23 ns | 1.5 ns |
| cylinder | 12 ns | 5 ns |
| sphere | 12 ns | 5 ns |
| torus | 19 ns | 7 ns |
| cone | 95 ns | 38 ns |

Each is O(1): a sum or two, the constructor's checks, and for the cone one `fmath::sin_cos` (27 ns; it is the correctly rounded one, std is 9 ns) and, for the plane and cone, `Frame::from_axes`'s unit and square checks to keep the axes bit for bit. All five kinds are `Copy` (checked at compile time in the timer), so a call allocates nothing. There was no offset function before; the pin builds a copy and moves every NURB control point (a cone: one row per sweep control point).

Open questions:
1. `Cone::offset` could take the new-apex truncation as an option (`Reach`) so OF2 need not check the pole; left to OF2.
2. The pin's offset of a surface of revolution is not here (a procedural kind, `OffsetError::Unsupported`); OF1 and PK2 decide whether a generator arc of a circle offsets in closed form (the pin's `revolution_offset_collapses`).

## 15. BL2 as built (11-29)

BL2 adds the section generator to `scx_surface::blend` (`blend/section.rs` and its modules
`area`, `feet`, `form`, `tay`). Nothing outside `blend` changes.

**What exists.**
- `Blend::section_at(&Station, &mut SectionMemo) -> Result<SectionCurve, SectionError>`: the
  section of `Blend::section`'s shape between the station's feet, as a rational Bézier
  `NurbsCurve<3>` on `[0, 1]` in the station's plane, in closed form.
  - `Chord`: the line between the feet.
  - `Circle`: the ball's arc, a rational quadratic with its apex where the tangents meet (two
    arcs past 120°).
  - `Conic(rho)`: the quadratic with the same ends and apex and middle weight `rho / (1 - rho)`.
  - `Smooth { order, fullness }`: the pin's Gⁿ form, degree `3n + 1`, from the feet's jets to
    order `n` (the feet as the ball shrinks, by a chord iteration in truncated series at the
    station's Jacobian: `feet.rs`), so it meets each support with contact of order `n + 1`.
- `SectionCurve { curve(), weight(), proved_weight() }`: for a Gⁿ section the weight and, for
  `EqualArea`, the interval proved to hold the exact root (R16).
- `SectionMemo`: the equal-area weights of one call, keyed by (order, half angle's bits), owned
  by the caller (R15). A hit is the same bits as a fresh solve.
- `Fullness::MiddleRadius(Length)` (BL1 left the enum `#[non_exhaustive]` for it); `Fullness`
  is now `Copy` and `Default` (`EqualArea`).
- `SectionError` gains `NoWedge { cos }`, `WeightUndecided { order, half_angle }`,
  `MiddleRadiusUnreachable { radius }` (Refused), `NoJet { support }` and `NotFinite`
  (Unsupported), each with its name and `Display`.

**How the equal-area weight is solved** (`area.rs`). The weight is the root of `I(w) = T(u)`,
`I` the exact integral over `[0, 1]` of the pin's rational integrand and `T` the circle's
`(sin u - u cos u) / sin³ u` (enclosed; below `u = 1` by its alternating series).
1. The bracket grows below `-1` as the pin's. Newton's steps (safeguarded by the bracket) use a
   seed: Gauss-Legendre's 8-point rule in `f64` on panels graded towards the integrand's real
   poles, with `I'` from a series in `w`.
2. The last iterate `w` is proved by two certified integrals: `I(w - d) > T > I(w + d)`. `I` is
   continuous for `w < 1` (no pole reaches `[0, 1]`) and falls, so the root is in
   `[w - d, w + d]`. `d` starts at four times the enclosure's expected width over the seed's
   slope and widens four times per failure (six tries).
3. A certified integral is Gauss-Legendre's rule in `Ivl` on halved dyadic panels. The rule's
   nodes and weights are double-double pairs within `1e-28` and `1e-26` of the exact ones (a test
   proves it). The rule's error on a panel is at most `(64/15) M rho^-16 / (rho² - 1)` of the half
   width (Trefethen 2008, Theorem 4.5), `M` bounding the integrand on the Bernstein ellipse,
   from one evaluation of its numerator and denominator over a complex box holding the ellipse
   (`rho` in 32, 16, 8, 4; a box meeting a pole, or a bound over budget, halves the panel). The
   terms' ends are summed with their roundings kept (`two_sum`), and `t` and `1 - t` are formed
   apart, so the width left is the integrand's own interval rounding (about `2e-14`).

**Decisions, for and against.**
- **The root of the exact integral, not of the pin's Simpson sum** (truth over pin). For: the
  pin's weight is the root of a 2048-interval Simpson sum and bisection, so it is off the true
  root in its last digits; this one is proved. Against: weights differ from the pin's by up to
  `1e-10` relative (the test bounds it), so a section compared bit for bit with the pin would
  differ. No difftest compares sections.
- **Proof by bracketing, not interval Newton.** The first build proved the root by one interval
  Newton step with `I'` enclosed over `W` by Taylor cells. It took 20-115 ms per solve
  (230-430 cells of 60 µs). Bracketing needs no slope enclosure, and the Gauss-Legendre
  enclosure needs about a hundred panels of nine evaluations. For: 100-300 times faster, and
  the proof is the intermediate value theorem. Against: uniqueness rests on `I` falling, which
  the tests check along the range but nothing proves for every `w`; the Newton step had proved
  one root in `W`.
- **The Taylor-cell integral is kept for the tests** (`cells.rs`, `#[cfg(test)]`). It shares
  nothing with the shipped integral but the integrand, so each checks the other, and it takes
  `w` as a series, which checks `I'` and the weight's series along the angle.
- **No table.** The row allows a table to seed a certified refinement. For: a fresh solve costs
  150-500 µs and the seed's Newton converges in 6-17 seed integrals from the bracket, so a table
  would save little of the cost, which is the proof's. Against: a call that meets many distinct
  angles pays a full solve per angle.
- **The memo is the caller's, per call.** The pin's `blend_w_memo` lives on the kernel, cleared
  per operation scope. Both give one solve per distinct (order, angle) in their scope.
- **The middle-radius weight is not certified.** It is the Illinois root of the section's
  middle radius minus the one asked for, a value with no enclosure (`proved_weight()` is `None`).
  For: the middle radius is a design input, not a law to hold. Against: BL3's certificate takes
  the weight as given in either case.
- **Contact order is tested by Richardson**, the order read from distances at `h` and `h/2`, not
  by the pin's exact-zero derivative checks. For: the section is in `f64`. Against: the floor
  case reads between `n + 1` and `n + 2` (its `h^(n+1)` term is small), so its bound is wider.
- **Left to BL3:** the pin's `GnAreaCells` and the section's certificate (the pin's ring-generic
  form serves it), and the Hermite curves along the rails.

**Tests** (`blend/section/tests.rs`, 19). Removed on purpose: the pin's
`equal_area_thumbweights_are_solved_once_each` (`section.rs:2653`), which proved its kernel memo
held one entry per angle; the memo is the caller's here and `memo_hit_equals_fresh_solve` checks
what matters (a hit equals a fresh solve).
- Truth row: `smooth_section_meets_its_supports_with_contact_of_order_n_plus_1` (plane-plane,
  plane-cylinder, G2-G4); `smooth_section_bends_as_its_supports_do_at_the_feet` (Meusnier);
  `equal_area_section_takes_off_the_circle_s_area` (three wedges, G2 and G4, two radii);
  `middle_radius_is_the_reference_and_is_met` (1.38860 and the radius asked);
  `conic_lies_on_its_implicit_equation`; `conic_of_weight_three_fifths_is_the_circle_there`;
  `rho_root_two_less_one_at_a_square_edge_is_the_quarter_circle` (double-double);
  `chord_is_the_chamfer_line`; `circle_is_the_ball_s_arc`.
- Weight: `equal_area_weights_are_the_pin_s_to_its_quadrature` (the pin's values to `1e-10`,
  proved width under `1e-11`, the area at 90° in the enclosure); `area_integral_and_its_derivative`
  (series, difference, seed and both certified integrals agree; the enclosure under `5e-14`);
  `gauss_rule_intervals_hold_the_exact_rule`; `weight_series_follows_the_angle`;
  `target_is_the_cot_form`; `series_ring_and_functions` (the pin's `tay.rs`).
- Others: `sections_run_foot_to_foot_in_the_station_plane`, `memo_hit_equals_fresh_solve`,
  `section_is_rigid_and_scale_invariant`, `refusals_are_typed`.

**Measured** (throwaway counters in `area.rs` and a timer, not committed; release, 20 solves
per row, 200 calls per call row; wedges of 90° and cos a = ±3/5).

| solve | seed integrals | certified panels (both integrals) | µs | proved width (relative) |
|---|---|---|---|---|
| G2, α 0.05 to 3.1 | 6-17 | 72-184 | 153-403 | 1.1e-12 to 8.5e-12 |
| G3 | 7-13 | 104-200 | 225-439 | 1.1e-12 to 8.5e-12 |
| G4 | 6-12 | 128-216 | 293-504 | 1.0e-12 to 8.5e-12 |

| call | solves per call, fresh memo | µs | solves per call, one memo | µs |
|---|---|---|---|---|
| chord, circle, conic | 0 | 0.1 | 0 | 0.09-0.14 |
| G2 equal area | 1 | 172-205 | 0 | 9.8 |
| G4 equal area | 1 | 321-381 | 0 | 27.8 |
| G2 middle radius 1.6 mm | 0 | 55-59 | 0 | 55-59 |

Before: the pin solves each weight by about 55 bisection steps (with bracket growth), each a
Simpson sum of 2049 integrand values: about 110,000 `f64` evaluations per solve, uncertified
(not timed here; at the pin's per-value cost an estimate is 0.5-1 ms). Here a solve is 6-17
seed integrals (each some 30-60 panels of 8 values in a two-term series) and two certified
integrals (36-108 panels each of 8 interval values and at most four complex-box values): some
2,000-4,000 evaluations. Solves per call are equal: one per distinct (order, angle) in the
memo's scope, in the pin per operation, here per caller's memo. The first build of BL2 (Taylor
cells, interval Newton) took 20-115 ms per solve; this one 150-500 µs. The middle radius went
from 260 µs to 55 µs per call with Illinois in place of bisection.

**Open.**
1. Uniqueness of the root rests on `I` falling in `w`; a proof (or a certified sign of `I'` over
   the bracket) would close it. The tests check the slope's sign along the range.
2. The integrand's interval evaluation leaves about `2e-14` relative; a centred form would
   narrow the proved width further if BL3 needs it.
3. A G3 or G4 section between curved supports at a sharp wedge has not met the fillets corpus;
   BL6's trace counts solves per round with the memo.

## 16. BL4 as built (11-29)

`Blend::exact(&self) -> Option<ExactRound>` in `scx_surface::blend` (module `blend/exact.rs`). `ExactRound` is `#[non_exhaustive] { Plane, Cylinder, Cone, Sphere, Torus }`, each holding its kind, and `ExactRound::surface()` gives the `Surface`. Nothing is built or traced first. The predicate reads the definition only: each support at its rail's point at one spine parameter (the domain's middle), the section and the size. It takes the place of the pin's `c3_try_analytic` and of the exact-class flag the pin's blend carries. There is no flag and no fallback: the caller asks `exact()` and builds the analytic face, or builds the procedural blend.

**The classes.** A ball touching two supports has its centre where the supports' offsets by `s_i r` meet. Where both supports are invariant along one line or about one axis, that meeting is a 2-D problem, and the round is the 2-D answer swept or revolved:
- **The line class**: two non-parallel planes, a plane and a cylinder whose axis is parallel to it, or two cylinders with parallel axes that are not coaxial. Each section square to the line is a line or a circle. A circular section gives a `Cylinder` of radius `r` about the centre's line. A chord gives the `Plane` through the feet's lines.
- **The circle class**: supports of revolution about one axis (a plane square to it, a cylinder, cone or torus on it, a sphere centred on it), worked in the meridian half-plane `(rho, h)`. A circular section gives a `Torus` when `rho > r`, a horn torus when `rho = r`, and a `Sphere` when `rho = 0`. A spindle (`0 < rho < r`) is `None`, since no torus kind holds it. A chord gives the `Plane` (`dh = 0`), `Cylinder` (`drho = 0`) or `Cone` that the chord between the feet sweeps.
- **A ball that does not move**: a cylinder of radius `r` with the ball inside offsets to its axis. Where that axis meets the other support's offset at one point (an oblique plane, or another such axis), a circular round is the `Sphere` about that point. The corner of three planes, rounded edge then corner, is the circle class's centre on the axis: the plane square to the edge round's axis.

The 2-D meeting (`meet`) is line-line, line-circle or circle-circle. The candidate nearest the seed (the average of `P_i + s_i r N_i` at the rails' points) is the centre. A chord width gives a radius only when both sections are lines (`w / |m_0 - m_1|`, with `m` the unit normals towards the ball). Elsewhere the radius the width needs varies, and the answer is `None`.

**Orientation.** The round's normal agrees with support `0`'s at its foot. A cylinder, sphere or torus round is `Forward` exactly when support `0`'s side is `Back`. A chord's plane or cone takes the sense whose normal matches.

**Decisions.**
- **The chord classes are exact too** (Plane, Cylinder, Cone). The plan listed the five kinds without saying which sections give them. For: the pin's chamfer of planes is a plane and its boss chamfer a cone, and calling those procedural would build a fitted surface where a closed form exists. Against: the predicate has two branches per class instead of one. They share every step but the last.
- **Rounding, not a body tolerance.** Sizes and directions are compared to `1e-12` of the scale. A blend is classed when its data says it is one (the planes are parallel to the bit's rounding), not when it is near one. For: the decision is the definition's, and a caller with a modelling tolerance cannot make a near-cylinder into a cylinder silently. Against: data that went through a lossy import may miss a class it was meant to be in. It then traces the procedural blend, which is correct, only slower.
- **Two collapsed cylinder axes that meet give a `Sphere`.** The pin calls line-and-line a point class and circle-and-line traced. Here every fixed centre is a sphere, because the ball is the same ball at every station.
- **The spine is read only for its seed parameter.** The classes are the supports' geometry, and the spine is the station's seed. For: a spine with a stray kink does not change the class. Against: a spine far from the round would seed the wrong meeting point when there are two. The rails seed the station the same way, so the two cannot disagree.

**Tests** (`scx-surface/tests/blend_exact.rs`, 8). Each checks the kind, its closed-form size and frame, and that the stations (`station_in` at several `t`) have their feet on the round to `1e-9` with the round's normal agreeing with support `0`'s:
- `two_planes_give_a_cylinder_about_the_centres`: three wedges (`cos a` = 0, 0.6, −0.6), both sides.
- `two_planes_give_a_chord_plane_and_a_width_its_radius`.
- `a_plane_and_a_perpendicular_cylinder_give_a_torus`: a boss and a hole. Includes the horn torus at `rho = r`, and `None` for the spindle.
- `a_boss_chord_is_a_cone_and_its_width_a_torus`.
- `three_planes_give_a_sphere_at_the_corner`: the corner of three planes, as the plane and the edge round's cylinder, gives the sphere at `(r, r, r)`.
- `a_collapsed_cylinder_crossed_by_a_plane_is_the_ball`.
- `the_other_blends_are_none`: Smooth, Conic, an oblique plane and cylinder, a chord width along a cylinder, and coaxial cylinders.
- `a_tilted_boss_is_its_torus`: axis `(1, 2, 2)/3`.

These are the pin's `fillet_exact` kind assertions (line, circle and point classes), restated as the kinds they build. The pin's rational, conic and traced classes are `None` here.

**Added work** (release timer, 200,000 calls each, throwaway, not committed): `exact()` costs 174–205 ns on the four classed cases (square round, square chord, boss round, boss chord) and 1.2 ns for a Gⁿ section (refused on the section). For scale: one cold `station_in` on the square is 23 µs, and a `Blend` clone is 28 ns. It is O(1) and allocates only the meeting points' small `Vec`. Nothing called it before; the pin's `c3_try_analytic` ran after the build had started.

Open questions:
1. The pin's point class of a torus tube collapsed and crossed by a plane through its axis is `None` here. It would need the torus's own collapsed circle as a trace.
2. The exact-round ops front (the pin's fallback to the sessions) has no caller in this repo yet. BL5 and the ops front call `exact()` first.
3. A rounding-only comparison may leave imported near-classes procedural. A caller-supplied tolerance could be added as a separate predicate if a corpus shows it matters.

## 17. OF1 as built (11-29)

`Blend::offset(&self, d: Length) -> Result<Blend, OffsetBlendError>` (module `blend/offset.rs`): the blend whose round is this one's offset by `d` along the round's normal (support `0`'s at its foot), its supports the supports' offsets (`Surface::offset`, 80 §14), its sides, section and spine the same.

**The identity.** Offsetting the round by `d` moves support `i` by `sigma_i d` along its own normal, with `sigma_i = s_0 s_i`, and leaves every station's centre where it was exactly when `r' = r - s_0 d`. So:
- **A circular round of constant radius** on analytic supports offsets to the circular round of radius `r - s_0 d`, whether it is an exact class or not.
- **A chord** is the identity only across a wedge (both sections lines, in either exact class). There the chord's distance `l` from the apex scales with the radius, and the offset chord is the chord of radius `r l' / l`, with `l' = l + s_0 d (1 - |c - apex| / r)`.
- **A chord width** across a wedge scales by the same factor.

**Errors** (typed, `#[non_exhaustive]`, with `kind()` and `name()`):
- `NotFinite`.
- `NoIdentity { cause: Section | Size | Support { support, surface } }` (Unsupported). This covers a Gⁿ or conic section, a chord or chord width off a wedge, and a NURBS or procedural support.
- `Collapses { radius, at }` (Refused): `radius` is what the offset would have and `at` the signed distance where it is zero. That is `s_0 r` for a round and `-r / rate` for a chord.
- `Support { support, cause: OffsetError }`, for a support whose own offset collapses.
- `RailNotMapped { support }`, for a cylinder support (its uv map is not the identity) whose rail is not a line.

**Decisions.**
- **The identity is stated for the round, not checked by building.** For: it is exact algebra (the centre equation), so `offset` costs two surface offsets and no station. Against: a blend whose definition is inconsistent (rails off their surfaces) offsets to a blend just as inconsistent. `Blend::new` does not check rails today either.
- **Wedge chords and widths are included**, beyond the row's "circle, constant". For: a box chamfer offsets to the parallel chamfer, which the pin's offset tests use, and closed forms check it. Against: one more branch, which needs `analyse` (BL4's) for the apex.
- **Exact zero for `Collapses`**, as in OF2a: a caller with a tolerance compares `radius`.
- **Rails through a non-identity map**: only a line is mapped (an affine image of a line is a line). Any other rail on a cylinder is `RailNotMapped`, not an approximation.

**Tests** (`scx-surface/tests/blend_offset.rs`, 6), against closed forms. The offset blend's `exact()` must equal the source's `exact()` offset by `d` (radius, axis, frame and sense), and every station's centre must be the source's:
- `a_planes_round_offsets_to_the_round_of_r_minus_d`.
- `a_boss_round_offsets_to_its_torus_offset`: the floor plane moves to `z = d`, and the cylinder's line rail is mapped.
- `the_box_chamfer_offsets_to_its_parallel_chamfer`: the plane `y + z = 48 + d√2` with legs `2 + d(2 − √2)`, and `Collapses` at `−(2 + √2)`.
- `collapses_are_named`: the round at `d = r` and past it, a support's collapse named with its index, and NaN.
- `the_other_offsets_have_no_identity`: Smooth, a chord off a wedge, a chord width off a wedge, and a NURBS support.
- `a_wedge_width_scales_with_the_radius`.

**Added work** (same timer): `offset` costs 109 ns for a constant round between planes, 121 ns for the boss round, and 288 ns for the square chord (it runs BL4's `analyse` for the apex). That is two `Surface::offset`, two `Arc`s and `Blend::new`, all O(1). Nothing existed before. The pin builds offset procedural surfaces instead.

Open questions:
1. Non-line rails on a cylinder support: scx-brep's pcurve mapping is private. Moving it to scx-curve would let `offset` map circles and NURBS rails too.
2. A spindle exact round's offset would need the spindle kind (same as BL4 Q1's gap).

## 18. BL20 as built (11-29)

`scx-record` now writes and reads the blend definition: `Record for scx_surface::blend::Blend` (module `blend`), with `Record` for its parts `Support`, `Size` and `Section`. It is the counterpart of the pin's `blend_definition::{definitions, adopt}`, which hand a face's definition to the record and give a record's definition back to the face.

**What differs from the row.** The row says `Definition::Blend`. There is no such variant: BL1 kept `Blend` a free-standing type until BL3 gives `Procedural` something to evaluate (13.3), and `scx-record` writes no `Procedural` of any kind yet (`Surface::Procedural` is `NoRecord`). So BL20 records the definition itself, not a face. For: the definition is complete data and is what the pin's record holds (`BlendDefinition`), so nothing later changes its bytes. Against: a body does not store its blend faces until the `Procedural` surface has a record and BL3 gives the variant. `Procedural::Blend`'s record then writes this one, with a tag in front. `definitions` and `adopt` are not ported: they walk a pin `Brep`'s faces and certify its nets, which here are the body record's and BL3's work.

### 18.1 The record

- `Blend`: support 0, support 1, spine (`Curve`), size, section.
- `Support`: surface (`Surface`'s own record), side tag, rail (`Curve2`).
- `Size`: tag (`constant`, `chord_width`) and the length in millimetres.
- `Section`: tag (`chord`, `circle`, `smooth`, `conic`); `smooth` adds the order tag (`g2`, `g3`, `g4`) and the fullness tag (`equal_area`); `conic` adds `rho`.
- Nothing derived is stored: `exact()`, `offset()` and every station come from the definition, so no stored copy can disagree.

**Reading** rebuilds through the checked constructors, and a refusal is the constructor's cause: `ReadCause::Blend(Box<BlendError>)` (size not finite and above zero) and `ReadCause::Section(Box<SectionError>)` (`rho` outside `(0, 1)`), with their kinds, named `bad_blend` and `bad_section`. Each value has one spelling in each encoding (the tags are exhaustive maps, numbers are IEEE bits or shortest text). A surface or rail that is not a record kind (a procedural support, for now) is the surface record's `NoRecord` on write.

### 18.2 Decisions

- **The two supports' surfaces are written in full, not shared by reference.** For: the record is self-contained and bit-exact, and a blend's `PartialEq` compares surfaces by value. Against: where both supports share an `Arc` (the same plane twice) the read gives two `Arc`s and the bytes carry the surface twice. A body record that wants shared surfaces refers to its table instead, which is BL3's and the body record's choice.
- **`rho` is written as a bare number and checked on read**, not as a tagged record. For: one field, the constructor already owns the check. Against: the error offset points at the number, not the section; it does name `section_rho_out_of_range`.
- **Size refused at read through `Blend::new`**, so a record with a zero or negative size is a typed `Blend` cause, never a blend with a bad size.

### 18.3 Tests (`scx-record/tests/blend.rs`, 6)

The pin's blend-definition tests are body-level (a kernel body saved, reopened and rebuilt); the part that is the record's carries over as the truths below.
- `every_section_and_size_round_trips`: 9 sections (chord, circle, G2, G3, G4, conic at 1/2, at √2 − 1, at 1e-300 and at the double below 1) times 12 sizes (constant and chord width at 0.3, 1, 2.5e-9, 1e12, the smallest normal and 0.1 + 0.2), binary and text, bit for bit, and binary -> text -> binary the same bytes.
- `every_support_kind_side_and_rail_round_trips`: every ordered pair of plane, cylinder, cone, sphere, torus and NURBS (weighted) supports, three side combinations, line and circle rails, line and circle spines (108 blends).
- `a_rims_round_survives_save_and_reopen` (the pin's `a_rounds_definition_survives_save_reopen_and_rebuild`, `blend_definition_record.rs`): the round on a bore's rim (plane and cylinder, circle spine, r = 0.3). After a round trip `exact()` is the same exact round, sixteen stations along the spine agree to the bit (centre, feet, uv, radius), and `offset` of the reopened round is the offset of the original, itself recordable.
- `a_definition_that_does_not_build_is_refused_with_its_cause`: a size of 0 or −1 is `Blend(SizeNotPositive)`, a `rho` of 0, 1, 1.5 or −0.5 is `Section(RhoOutOfRange)` at the number's offset.
- `non_finite_numbers_are_refused_on_both_sides`: a NaN size in the bytes is `NonFinite`.
- `corrupt_input_never_panics_and_each_value_has_one_spelling`: every truncation of three blends' bytes is an error, every single-byte change is an error or a value that writes back to those changed bytes, and the same for text prefixes.
- `the_rims_record_is_its_size`: 324 bytes binary, 179 bytes text.

### 18.4 Added work

Nothing existed before (no "before"). Release build, throwaway timer in a copy of the test file (not committed), mean of 100,000 calls:

| blend | binary bytes | text bytes | binary write | binary read | text write | text read |
|---|---|---|---|---|---|---|
| bore rim (plane, cylinder, circle spine, circle section) | 324 | 179 | 175 ns | 267 ns | 1.29 us | 1.34 us |
| square edge (two planes, line spine) | 273 | 122 | 178 ns | 183 ns | 0.67 us | 0.93 us |

A write and a read are O(size of the definition) with a few allocations (the `Vec` buffer, the `Arc`s of the read surfaces); nothing in the kernel calls them yet.

Open questions:
1. `Procedural::Blend` (BL3) and the body record: how a face names its definition, and whether two faces' equal surfaces share a table row.
2. The pin's `adopt` re-certifies a net against the definition. Here a net does not exist until BL3, so the certified-net check on reopen is BL3's.

## BL3 as built (11-29)

BL3 adds the blend's net to `scx_surface::blend` (`blend/net.rs`, its series ring `net/ser.rs`), the face that carries it (`procedural/blend.rs`: `BlendSurface`, `Definition::Blend`), the face's record in `scx-record`, and the pin's `GnAreaCells` (`blend/section/cells.rs`, now shipped).

**What exists.**
- `Blend::to_nurbs(along, tolerance, &mut Budget, &Stop) -> Result<BlendNet, NetError>`: the blend's surface over the run `along` of spine parameters as one rational NURBS surface, `u` the spine's `t`, `v` the section's own `tau` on `[0, 1]`.
  - Down `v` the net is the section's exact rational form: a line (chord), a rational quadratic (circle, conic), two quadratics at knot 1/2 where a station of the run is past about 113° (circle), the degree `3n + 1` form (Gⁿ).
  - Along `u` each homogeneous control point `Q_j(t)` is held by its cubic Hermite interpolant between the stations at the span ends; interior knots have multiplicity 3, so the net is `C1` along `u` by construction. The station values and derivatives are the middles of enclosures, so nothing is fitted and nothing is retried. NURBS spine knots are span ends.
- **The certificate per span (04 row 94).** For a span `[a, b]` of width `h`:
  1. `station::over` (BL1's Krawczyk test with the spine enclosed over the span) proves a box of the feet's parameters holding the root at every `t` of the span;
  2. the station's Taylor series to order 4 is enclosed coefficient by coefficient by the interval form of Neumaier's preconditioned bound (`Y = mid(J)^-1`, `E = I - YJ`, `|E| < 1`), each support read through its own formula or its NURBS knot span's polynomial;
  3. the control points are built from the feet, centre and radius as series about the span's own origin, and the Hermite remainder `h^4/16 |q_4|` bounds the interpolant's gap;
  4. the stored `f64` control data are compared with the exact Hermite data's Bézier coefficients, so every rounding is held;
  5. the bound is `(max dX + R max dw) / w_min` at every `(t, tau)` of the span.

  A span over the tolerance is bisected, at most 12 times. `SpanBound { along, uv, proof }` keeps each span's run, its uv region and `SpanProof::{Certified { bound }, Unproven { sampled, why }}`.
- **`Unproven` where undecided**, by name (`Undecided`): `NoSeries` (a Gⁿ section: its feet's series in two variables is BL3b's), `Break` (a NURBS support's knot line meets the feet's box), `Floor` (bisection floor), `Budget`. An unproven span carries the distance sampled at 3 × 5 points, which is not a bound, and the net still builds. A spent stop is `NetError::Stopped`, and a run with no width or a bad tolerance is `Refused`.
- **Edits recertify their spans.** `BlendNet::edited(along, budget, stop)` keeps every span lying inside the new run with its certificate, to the bit, and certifies only the spans the new ends cut or add (`recertified()` counts them).
- **The face carries the net as its surface and the definition as its record.** `BlendSurface { base: Arc<BlendNet>, place: Affine, flip, net, bound }`:
  - point, jet and enclosure read the placed net, so they are exact on the surface the face carries;
  - `bound()` is the largest span bound, or infinite where a span is unproven (`Procedural::new` then reports `Floor`);
  - reversing reverses the net exactly;
  - an affine map applies to the control points and grows the bound by `InVolume`'s rule;
  - extending along `u` is `edited`, and extending along `v` is `NotExtendable("blend section")`.

  `Definition::Blend(BlendSurface)` routes through `Procedural`; `to_nurbs` and `invert` fall through to the net, which is the surface.
- **How a face names its definition** (BL20's open item 1). `scx-record` writes `Procedural::Blend` under the surface tag `blend` (6). The record is BL20's `Blend` record, then `t0`, `t1`, the tolerance, the placement (three axes and a translation, 12 numbers) and the two flips. It does not hold the net: the net is derived, so no stored copy can disagree.
- **Re-certifying on reopen** (BL20's open item 2). Reading a face rebuilds the net by `to_nurbs` from the definition with an unlimited budget, then places it. The reopened face's net and every span certificate are the same bits as the saved face's (the test checks binary and text). This is the pin's `adopt` without a stored net to check: there is nothing stale to re-certify against.
- **`GnAreaCells`** is `AreaCells`: `I`'s Taylor coefficients in `w`, enclosed over intervals of `w`. It keeps a grid of cells over a run of weights, each integrated once, and intervals narrower than a cell (a proved weight) on their own, memoised by their ends' bits. `weight_series(cells, target, proved)` is the pin's `sm_GnInvert` over intervals: the weight's series along the half angle, every coefficient enclosing the exact one. Its one division is by `I'`, which is proved negative (below). Nothing in the shipped net reads it yet; the Gⁿ certificate (BL3b) will.

### Open item 1 of BL2: I falls monotonically in w (proved)

Let `v = 1 - w > 0` (every `w < 1`), `p = t u` with `p ∈ [0, 1/4]` on `[0, 1]`, and `q = d_1 d_2 = v + (1 - v)^2 p > 0`. The area integrand of order `n` is `p^(n+1) / D^2 · g(v)` with `D` free of `w` and

`g = v^2 [(n + 2) q + p (1 - v^2)] / q^2`.

Differentiating gives `∂g/∂v = v P / q^3` with

`P = n p (1 - 2p) v^3 + [(n + 2) - 4(n + 2) p + 6(n + 1) p^2] v^2 + 3(n + 2) p (1 - 2p) v + 2(n + 3) p^2`.

- For `p ≤ 1/4`, `p (1 - 2p) ≥ 0`, so the `v^3`, `v` and constant coefficients are `≥ 0`.
- The `v^2` coefficient, as a quadratic in `p`, has discriminant `8 (n + 2)(1 - n) < 0` for `n > 1` (every Gⁿ order here is 2 to 4), so it is strictly positive.

Hence `P > 0` and `∂g/∂v > 0` for `v > 0`, so the integrand falls strictly in `w` at every interior point, `I'(w) < 0` on `w < 1`, and the equal-area root is unique. BL2's solve already assumed this, and its docs now cite the proof. The identity and the coefficients were checked symbolically (sympy: `∂g/∂v · q^3 / v - P` simplifies to 0, and the discriminant is as stated). The same fact makes `weight_series`'s division safe.

### What differs from the row

- **No `fit` argument.** The row's `to_nurbs(tolerance, fit, budget, stop)` names fit modes exact, reduce and taper (61 F16). Only the exact form is built: the net is the section's exact form down `v` and Hermite along `u`. Reduce (a lower-degree or fewer-span net to a looser tolerance) and taper are consumers' choices that BL6 and BL26 own, and a parameter whose other values only refuse would be a failing default. So the truth "reduce and taper hold the asked continuity or answer by name" is not yet testable; it moves with the modes.
- **`along` is an argument.** A blend has no run of its own until BL6 traces one, so the caller names it.
- **Gⁿ spans are `Unproven(NoSeries)`.** Their control points come from the feet's jets and the equal-area weight, whose series along the spine needs the feet's series in two variables. `AreaCells` and `weight_series` are its half that exists; the feet's half is BL3b.
- **`feet_tm.rs` is not ported as a file.** Its job (the feet's Taylor models over a span) is step 2 of the certificate (`station_series`), done by the series ring rather than the pin's Taylor-model type.

### Tests

`blend/net/tests.rs` (6):
- `a_cylinder_rounds_net_is_within_bound_of_the_cylinder` (truth row): radius 0.5 and 2, on a straight spine and on a turning one; every grid point of every span is within its span's bound of the exact cylinder, on the quarter between the feet.
- `a_rims_net_is_within_bound_of_its_torus`: the bore rim (plane, reversed cylinder, circle spine, r = 0.3) over `t` in `[0.05, 1.5]` is within bound of the torus of major radius 5.3 and minor 0.3.
- `the_bound_is_at_least_the_sampled_distance` (truth row): circle, chord and rim, every span.
- `a_conic_net_is_certified`.
- `an_edit_recertifies_only_the_touched_spans` (truth row): widening recertifies exactly the spans a fresh net of the added run certifies and keeps the rest to the bit; cutting inside a span recertifies one or two spans.
- `undecided_spans_are_named`: Gⁿ gives `NoSeries` with a small sampled distance; `Budget::new(1)` gives `Budget`; a set stop gives `Stopped`; an empty run gives `Refused`.

**The rim fixture was wrong, in BL20's record test too.** BL20's bore rim put the ball on the top plane's front (above the top, so the round's centre ran at `z = 10.3`, a round in the air) and gave the bore the rail `u = t`. A cylinder's `u` is arc length round it in quarter-arc pieces, not the angle, so on a bore of radius 5 the rail's start lags the spine by a factor of 5. BL1's Newton still converged from that start up to `t ≈ 1.4`; beyond it the station came back `Undecided`, or jumped to the far side of the bore at `t ≥ 2.1`. BL20's tests only ran to `t = 1.2`, so it did not show. Both fixtures now put the ball on the top's back and give the bore the rail `u = 5 t` (at height 9.7, read as `v = -9.7` on the reversed bore). The station and the net needed no change. One question for BL6: a rail is a start, not a constraint, so a rail this far off fails silently by distance. BL6's tracer, which makes the rails, should check that each station's feet lie near them.

**Rim spans where a foot crosses an axis of the top's frame are unproven.** With the fixture fixed, rim spans touching `t = 0` (and `pi / 2`) come back `Unproven { why: Floor }` after 12 bisections, with a sampled distance of about 1e-14. The cause is in `scx_algo::krawczyk_region`, not in the net. At those `t` the Jacobian entry coupling the top's `u` (or `v`) row to the bore's `u` passes through 0, so the root's range in that coordinate is tiny, about `2 |J| r`, where `r` is the bore's radius. The entry's own interval width, about `r`, adds a coupling of about `r^2` to the same row. `krawczyk_region` grows every radius by 1.5 each step it fails, so the `r^2` term grows 2.25 times as fast as the radius it must fit in, and the test never closes. Bisection keeps the ratio, so a span that starts there never certifies. Probes: `station::over` fails on `ts = [1e-5, 1e-4]` and passes on `[0.01, 0.0101]`. With the bore's frame turned 0.3, its arc knot at `u = 0` certifies, and only the top's axis fails. Proposed fix (not in BL3, since it changes every proof's boxes): grow only the radii where `K(Y)` pokes out of `Y`, to 1.5 times its reach, and keep the rest. The rim tests ran on `[0.05, 1.5]` until that was decided; BL3c built it as a second widening, and they now run over the whole turn ("BL3c as built" below).

Also `section/tests.rs::area_cells_enclose_the_weight_series` (the series encloses the point series and the finite-difference slope; each cell is integrated once), and `scx-record/tests/blend.rs::a_blend_face_round_trips_as_its_definition` (three placements and flips, binary and text, net and certificates the same bits).

### Added work

There was no net before BL3, so there is no "before": every row is new work, and nothing in the kernel calls it yet. The counts come from throwaway counters (not committed) on `station::solve`, `station::over` (Krawczyk) and the span certificate. Times are release builds, mean of 20 nets.

| blend, run | tolerance | spans | station solves | Krawczyk tests | certificates | bound | time |
|---|---|---|---|---|---|---|---|
| square edge, straight spine, `[0, 4]` | 1e-4 to 1e-8 | 8 | 27 | 24 | 15 | 5.3e-13 | 4.3 ms |
| square edge, turning spine, circle, `[1.2, 1.9]` | 1e-4 / 1e-6 / 1e-8 | 32 / 52 / 99 | 99 / 159 / 300 | 96 / 156 / 297 | 63 / 103 / 197 | 6.6e-6 / 8.9e-7 / 9.9e-9 | 17 / 26 / 49 ms |
| same, chord | 1e-4 / 1e-6 / 1e-8 | 8 / 19 / 60 | 24 / 57 / 180 | 24 / 57 / 180 | 15 / 37 / 119 | 2.8e-5 / 8.9e-7 / 9.1e-9 | 3.9 / 9.3 / 29 ms |
| same, conic rho 0.6 | 1e-4 / 1e-6 / 1e-8 | 32 / 46 / 84 | 96 / 138 / 252 | 96 / 138 / 252 | 63 / 91 / 167 | 4.4e-6 / 9.4e-7 / 9.5e-9 | 16 / 23 / 42 ms |

Per span the cost is about 3 station solves, 3 Krawczyk tests and 2 certificates (one for each half where a span was bisected), roughly 0.5 ms. The straight spine's net is exact to rounding, since its control points are linear in `t`, so it stops at the 8 starting spans.

**An edit against a fresh net.** Widening the run by 10% recertifies only the added spans:

| blend, tolerance | edit: spans recertified / solves / certificates | fresh net over the wider run |
|---|---|---|
| straight spine, any | 1 / 3 / 1 | 8 / 27 / 15 |
| turning, circle, 1e-6 | 6 / 18 / 11 | 61 / 186 / 121 |
| turning, circle, 1e-8 | 10 / 30 / 19 | 116 / 351 / 231 |
| turning, chord, 1e-8 | 8 / 24 / 15 | 63 / 189 / 125 |
| turning, conic, 1e-8 | 8 / 24 / 15 | 103 / 309 / 205 |

An edit is about a tenth of a fresh build, and the kept spans are the same bits.

Reopening a face rebuilds its net: one fresh build per blend face read (the rows above). That is the price of storing no net. If reading many faces shows up in profiles, the record can carry the net with its certificates and check them, which is the pin's `adopt`.

Open questions:
1. BL3b: the feet's series in two variables, for Gⁿ certificates (with `weight_series`).
2. The fit modes (reduce, taper) and their truth row: BL6/BL26.
3. `krawczyk_region`'s radius growth (above): settled by BL3c, a second widening of only the components that poke out, tried where the first runs out ("BL3c as built").
4. Whether two faces sharing a blend share a table row in the body record (BL20's open item 1, second half): not decided here; each face writes its definition.

## BL3c as built (11-29)

BL3c settles open question 3 of "BL3 as built": `scx_algo::krawczyk_region` gets a second widening, and the rim's spans at the top's axes now certify.

**The rule.** The first step is as before: a box twice Newton's step wide about the middle. If it fails, #15009's widening runs as before, every radius grown to `1.5 max(reach, r)`, for the remaining 7 steps. Only if those 7 steps run out does a second widening run, for 7 steps from the same first step's `K`. It grows only the components where `K(Y)` is not strictly inside `Y`, to `1.5 max(reach, r)`, and keeps the rest. A Jacobian `None` or a non-finite radius ends the search in either widening, with no second pass. So:

- **Every box the pin proves is proved as before, to the bit.** The first widening is the pin's loop unchanged, and the second runs only where it returned unproved.
- **The proved set only grows.** Krawczyk's strict inclusion `K(Y) ⊂ int Y` proves existence and uniqueness in `Y` for any box `Y`, whatever order the boxes are tried in, so a box found by the second widening is as proved as one found by the first.
- **At most 15 Jacobian calls**, up from 8, and only where the first widening has run out.

Why the old rule cannot close: when a coupling partial passes through 0 in the box, the component of `K` it feeds grows with the other radius squared, faster than ×1.5 of its own radius. Widening only what pokes out leaves the well-fitting radius alone, so the coupling term stops growing. The unit test `widening_only_what_pokes_out_proves_a_coupled_root` shows it on `(x − y², y)`. One alternative was measured and set aside: second widening first, with #15009's as the fallback. It costs fewer calls where both fail, but it changes the boxes wherever the old rule proved after step 1. This order keeps them.

**The rim.** `a_rims_net_is_within_bound_of_its_torus` now runs over `[0, 2π]`, and the rim case of `the_bound_is_at_least_the_sampled_distance` runs over `[0, π/2]`. Measured over `[0, a]` at 1e-6:

| run | old rule: spans, unproven (Floor), bound | BL3c: spans, unproven, bound |
|---|---|---|
| `[0, 1.5]` | 280, 6, none | 256, 0, 1.66e-7 |
| `[0, π/2]` | 304, 12, none | 256, 0, 2.33e-7 |
| `[0, 2π]` | 1120, 48, none | 1024, 0, 2.33e-7 |

**Added work, over every caller's tests.** These counts come from a throwaway counter on `krawczyk_region` (not committed), run over the same tests (scx-algo, scx-ssi, scx-surface, scx-sheetmetal, scx-teeth, scx-record) with the old and the new rule. They count Jacobian calls, which is one Krawczyk step each.

| caller | old: proved / unproven, calls | BL3c: proved (by the second widening) / unproven, calls |
|---|---|---|
| scx-ssi (`general/solve.rs`) | 4919 / 0, 4919 | 4919 (0) / 0, 4919 |
| scx-sheetmetal (`relief.rs`) | 1 / 0, 1 | 1 (0) / 0, 1 |
| scx-surface (station, NURBS hits) | 10329 / 501, 13508 | 10317 (120) / 237, 12344 |
| scx-record (blend faces rebuilt) | 11484 / 455, 14431 | 10602 (84) / 203, 12205 |
| scx-algo (unit tests) | 1 / 0, 1 | 3 (1) / 0, 11 |
| scx-teeth | no calls | no calls |
| total | 26734 / 956, 32860 | 25842 (205) / 440, 29480 |

- **Per call:** every box the old rule proved was proved on the first step, and BL3c proves it the same way with one call.
- **The second widening:** every box it proved, it proved on its first step, for 9 calls where the old rule spent 8 and failed.
- **Where BL3c leaves a box unproved:** the search ended early in the first widening, on a Jacobian `None` or a non-finite radius. That is the same place and the same calls as the old rule. No call ran both widenings to the end.
- **Totals go down**, from 32860 calls to 29480, because the net no longer bisects the rim's spans to the floor. The rows count different numbers of tests because those bisections stop.

An error from a callback now propagates where the old rule had already returned unproved, but only in the second widening, and none was seen.

**Difftest.** `kz_krawczyk1` and `kz_krawczyk2` compare against the pin, and BL3c adds `kz_krawczyk3`, the coupled case `(x − k y², y)`. Each difference from the pin is judged by the harness's new `Better` rule:

- The pin's search must have run all 8 steps unproved.
- scx's search must begin with the pin's, to the bit.
- scx's result is then labelled one of three ways:
  - `better` when scx proves a box that holds the true root (`±√a`; the closed-form circle-line points; the origin) and whose region holds no other root;
  - "a longer search, still unproved";
  - the failure injected past the pin's last call.

Anything else fails the test, and every `better` input is printed. `kz_krawczyk1` now starts its call count again for its second call, `krawczyk`, so the two calls are judged apart.

| test | inputs | exact | better | longer, still unproved |
|---|---|---|---|---|
| `kz_krawczyk1` (`x² − a`) | 3106 | 2626 | 0 | 480 |
| `kz_krawczyk2` (circle and line) | 3125 | 2917 | 0 | 208 |
| `kz_krawczyk3` (`(x − k y², y)`) | 3125 | 2927 | 198 | 0 |

The 198 `better` cases are the coupled ones: the pin's 8 steps fail and scx proves the origin, unique in its region. The test's output lists each one with its root box and region; examples are `k = 1e-12, mid = (5e-324, 1)` and `k = 2, mid = (−1234567, −1234567)`. In the first two tests no difference is `better`: where the pin fails on one variable, or on a circle and a line, the second widening fails too.

Checks: scx-algo's unit tests, and its wasm32-wasip1 tests (unit and `xplat_pin`); the callers' suites, 787 tests; difftest `t_kraw` and `t_surface`; `xtask headers`.


## BL5 as built (11-29)

BL5 moves `scx-make`'s sheet round onto the blend definition. `FilletSection` is gone: `Fillet::between(a, b, size, section, doc)`, `fillet_sheets(a, b, size, section, cx)` and `fillet_crossing(a, b, sides, size, section, cx)` take a `scx_surface::blend::{Size, Section}`. The old kinds map as `Radius(r)` to `(Constant(r), Circle)`, `Chord(w)` to `(ChordWidth(w), Circle)` (the radius is `w / (2 cos(theta / 2))` at the sheets' angle, as before, now read by `Size`), and `Curvature(r)` to `(Constant(r), Smooth { G2, EqualArea })`.

**What a request does.**
- The sheets' shared edge, its interior directions, the ball (radius, setback, centre, contacts) and the contact curves are found as before. Every contact is the edge moved along each sheet's interior, on the edge's own parameter.
- A `Blend` of the two sheets is built: the spine is the edge's line or circle moved to the centre, on the edge's parameter; each support's `Side` is the side of its sheet the centre lies on; each rail is the uv of the contact curve (a plane across the axis gets the circle in its uv, every other sheet a line through two nearby points of it).
- A circular section asks `Blend::exact()` first. A cylinder on two planes along a line, or a torus on sheets of revolution about the edge's circle, is built in closed form exactly as before. Where it answers `None` (a section that is not circular, a near-class the exact predicate does not take) the round is the rolling blend. `Round::Rolling` is new, with the face on `Surface::Procedural(Definition::Blend)`.
- The rolling face: `Blend::to_nurbs` over the edge's interval at the document's resolution (an unlimited budget: the span bisection stops at 12), a `BlendSurface`, turned along `v` where its normal at the first foot disagrees with the first sheet's, and a face on the box of the net's domain (`face_nurbs` now takes the net apart from the surface, so it serves a procedural surface).
- `Fillet` gains `order` (contact order: 2 for a circle, `n + 1` for a Gⁿ section: 3 for G2) and `proof` (`NetProof`: certified bound `0` for a closed-form round, the net's own for a rolling one).
- `SheetBlendUnsupported::Curvature` is replaced by `Section` (a chord or conic section or another size law: the chamfer faces and conic rounds are not built here), and `SheetBlendError::Net` carries the net's own error.

**Decisions** (each with the case for and against).
- **A chord width on sheets of revolution asks `exact()` twice.** BL4 answers `None` for a chord width off a pair of lines, because the radius the width needs varies along a general spine. About one axis the sheets meet at the same angle all round, so the radius at the edge's middle is the radius everywhere, and the exact query is repeated with `Constant(that radius)`. For: the chord-width ring of the old tests keeps its torus. Against: a second `Blend` is built on that path (one more `exact()`, 200 ns, and the blend's construction). The record of a rolling face keeps the size as asked.
- **A ball that does not move (the centre on the axis) is built without a `Blend`.** There is no spine to give it. The sphere stays the closed form it was; `Smooth` there is `Unsupported(RollingBall)`. For: no invented spine. Against: the one case that does not pass through `Blend::exact`.
- **The spindle refusal stays before the blend.** A centre on the far side of the axis, or a major radius within `r` of it, was `SpindleTorus`; a rolling surface could hold it, but a self-meeting round is not what the call asked for and the old test kept the name.
- **Closed-form faces keep their own frames and boxes.** `exact()` decides the class and the kind agrees with the builder's (a cylinder on lines, a torus on circles); the surface is not taken from `ExactRound::surface()`, whose frame and sense are the exact predicate's, since the box in uv is cut from the builder's own turn. For: every existing area, contact and vertex assertion is unchanged. Against: two descriptions of one surface; a disagreement shows only as a different kind, which falls through to the rolling blend and is still correct.
- **A rolling round along a whole circle is `Make(Unsupported(NurbsFace))`.** The net's face meets its own seam, which `face_nurbs` refuses (MK15b). The blend is built first, so the refusal is on the face, not the definition.
- **`Section::Smooth` takes any order and fullness; only G2 is tested here.** `to_nurbs` builds all.

**What it does.** For the right corner (two planes, a radius-5 ball) with `Smooth { G2 }`: the feet are the circle's contacts `(5, y, 0)` and `(0, y, 5)` to 1e-9, the face stays in the corner's square, and it leaves each sheet as the fourth power of the step (halving the step divides the distance by 16 ± 0.8), where a circle's falls as the square (4). Between two planes the cubic term vanishes as well, as in the pin's `two_planes_meet_the_section_at_order_n_plus_2`; 'contact order 3' is position, tangent and curvature agreeing, which that distance shows. `fillet_sheets` cuts both sheets back to the same contacts as the circular round (areas 150 and 150). The net is `Unproven(NoSeries)` (Gⁿ spans wait on BL3b), so `proof` is `Unproven` with an infinite bound; that is the net's truth, not a failure.

**Tests** (scx-make `sheet_blend::tests`, 3 added; each existing one keeps its kind, size and assertion, with the new call form):
- `a_curvature_round_is_a_rolling_blend_of_contact_order_3`: the above.
- `a_chord_width_on_a_ring_is_the_same_torus`: the ring and tube of the torus test sized by `ChordWidth(5 sqrt 2)` is `Round::Torus` of radius 5.
- `a_rolling_round_along_a_whole_circle_waits_for_the_seam`.
- `a_chord_gives_the_radius_through_the_angle` also asserts the round is a `Cylinder`.
- **Assertion removed, on purpose.** In `the_fillet_refusals_name_the_input` the line that `Curvature` was `Unsupported(Curvature)` is gone: it proved the not-yet-built state, which BL5 ends. In its place, a chord section is `Unsupported(Section)`.
- The difftest case `fillet-sheets-right-corner` takes the new call form; its three wanted areas are unchanged.

**Added work** (throwaway timer, debug build, 300 calls each, user time; interleaved runs of the old and new binary; the machine was shared, so read the ratios only):

| Case | Before | After |
|---|---|---|
| `between`, radius 5, right corner (closed-form cylinder) | 0.04-0.05 s | 0.04 s |
| `between`, chord width, same corner | 0.07 s | 0.07-0.08 s |
| `fillet_sheets`, radius 5, right corner | 0.39-0.54 s | 0.44-0.50 s |
| `between`, radius 5, ring on a tube (torus) | not timed | 0.05-0.12 s |
| `between`, `Smooth { G2 }`, right corner | refused | 24-37 ms per round (the net's 12-fold span bisection to its `NoSeries` floor) |

The closed-form rounds add one `Blend` (three surface inversions, two rails, two normals) and one `exact()` (about 200 ns) to a call that costs 150 µs to 1.5 ms in debug, within the noise. The smooth round has no earlier cost to compare against: it was refused. Its price is the bisection to the floor on every span, which BL3b's series ends.

Open questions:
1. A rolling round along a whole circle needs the net's seam to be a face's seam (MK15b's `meets_itself`). Until then a G2 round on a ring or a tube end waits.
2. A chord or conic section is `Unsupported(Section)`. The exact chord classes (`Plane`, `Cone`) have no sheet builder here; a chamfer between sheets is a ruled strip, not a round.
3. `fillet_crossing` and `fillet_sheets` read the sheets' cut only on planes (`CurvedImprint`); a rolling round on a curved sheet cannot be cut back yet.

## BL6 as built (11-29)

BL6 builds `scx-blend`'s trace for a constant-size round. It ports the march from the pin's `fillet_solver` and the constant analytic cases from `fillet_standard_solver`, and it leaves law tracing to BL17. The rails are certified spans from `scx-surface`'s blend net (BL1, BL3), marched with a step decided before each span is solved. Nothing is halved or retried.

**API** (`scx-blend`, all reads of `&Brep`):

- `Chain::new(&Brep, &[EdgeId])`: a tangent-continuous run of edges, open or closed. Its `links()` give each edge and its direction.
- `sides(&Brep, EdgeId, size, budget, stop) -> [Side; 2]`: the side of each face the ball rolls on. This is the knife-edge rule, decided from geometry alone. The first-order into-face directions decide it where they differ; at a cusp the normal curvatures decide it; an edge where the faces continue each other is `Smooth`, and one where they agree to second order is `Osculating`.
- `trace(&Brep, &Chain, radius, Section, tolerance, &mut Budget, &Stop) -> Result<Trace, TraceError>`. It gives one `Run` per edge, with:
  - `blend()`, the BL1 definition;
  - `spans()`, the certified `RailSpan`s in spine order;
  - `rails()`, each rail's `[t_lo, t_hi]`;
  - `ends()`, each rail end as a `TraceEnd`: `Boundary { bracket }` (the parameters inside and outside, the foot within the tolerance) where its face's region is proved left, `Join` at the chain's next edge, or `RunsOut` at the reach past an open end;
  - `exact()`, BL4's `ExactRound`, where the round is one;
  - `bound()`, the certified distance from the stored rails to the exact feet.
- `TraceError` has 18 typed causes, each with its kind and stable name.
- New in `scx-surface`'s `blend` module: `RailKnot::rate`, `station::over_box`, `station::contraction_over` and `net::system_slope`.

**Decisions.** Each was blocking. Each was decided by analysis and then an adversarial pass; the case against is recorded with it.

1. **The span's box is seeded with the sweep of its feet, not with Newton's step.**
   - For: the box must contain the feet over the whole span. Newton's step at the Hermite middle is the error of the middle point only, often 1e-12 against a sweep of 1e-2, so seeding from it never reaches a box that holds the run. Epsilon-inflation from `2 · reach` (only the components that poke out, at most 8 steps) proves the span in one or two Jacobians.
   - Against: a wider seed makes K's overestimate worse on ill-conditioned spans, and those then fail sooner. This is answered by decisions 2 and 3, and every test's span proves at its first or second step.
2. **The first Krawczyk sum is centred in the spine parameter.** It is `x − C F(x, t_m) − (C F_t(x, ts))(ts − t_m)`, intersected with the wide `x − C F(x, ts)`.
   - For: enclosing the spine's point and tangent over `ts` separately loses their correlation, and `C` magnifies the loss where the rims are close. On the rim one tenth wider than the ball, `C F` was ten times the box radius at every step until this form. `F_t` comes from BL3's Taylor series (`system_slope`) at fixed `x`, so nothing is new.
   - Against: one more series evaluation per box. It is cheap next to the Jacobian, and it is skipped when the wide form already fits.
3. **The step is the least of three limits, decided before the solve:**
   - the Hermite remainder `h⁴/16 · |x_4|`, aimed at half the tolerance;
   - a turn of the spine of at most 1/8 rad;
   - a contraction limit, 0.15 over the knot's rate. The rate is Krawczyk's contraction over a probe 1/1024 wide about the knot, divided by the probe's width.

   The march then caps the step by the last span (decision 11).
   - For: R11 and R12 forbid retrying with a smaller step, so the step must be one the span will prove. Contraction grows with the span roughly linearly near a knot, so the probe predicts it. Measured along the R = 5 rim, the predicted step gave q ≈ 0.25 at a 0.25 aim. 0.15 leaves margin for the probe's error; 0.25 failed on that rim.
   - Against: a halving ladder is simpler, and a parametric Krawczyk over `t` could prove longer spans. The ladder is forbidden. The parametric test is a larger port with no pin precedent, and this rule is open to it later.
   - Measured: of these three, the contraction limit binds at every knot of every test (below). The Hermite and turn limits never bind at these tolerances. They stay, because they bind at a looser contraction or a tighter tolerance, and are what aims a step where the system is well conditioned.
4. **A span over the tolerance stands, with its bound reported** (R16).
   - For: the bound is certified, and the caller (BL3's `to_nurbs`, the plan) decides. Retrying smaller here is the ladder R11 forbids.
   - Against: a caller may not read the bound. `Run::bound` is the first accessor, and the tests check every rail against `TOL + bound`.
5. **Only a proved Outside ends a rail.** The rail's cells are told against the face by `side_of_cell` to depth 3, and the exit is bisected to the tolerance.
   - For: an undecided cell is not evidence of an exit. Ending there would trim a face that the rail is still on.
   - Against: an undecided boundary march runs on to the reach. It ends there as `RunsOut`, not as a wrong `Boundary`.
6. **WR-609: the reach past an open end is `2d + r`**, where `d = r / tan(θ/2)` is the feet's distance from the edge. It is lengthened by `closing_extension` where an arc past half a turn meets itself.
   - For: this is the pin's lesson, kept. It ensures the rails reach the face boundary on slanted and flared end faces (both tested).
   - Against: a long reach costs spans on short edges. It is bounded by `2d + r`, and the march stops at the first proved exit.
7. **One station is seeded at the edge's middle from the wedge, and the march goes both ways.**
   - For: the seed is closed form, and one certified station replaces the pin's start-order, tangent-start and guess seeds (20 tests, dropped).
   - Against: a middle off the faces' common part fails as `StartsOutside` where an end seed might work. That is a named cause, and BL8a's plan can split the edge.
8. **A cusp, or a wedge whose feet cannot be placed, is `KnifeEdge`** (or `StartsOutside` when the feet fall off the faces). It is never traced as a degenerate round.
   - For: the truth row asks for "handled or a named cause". A degenerate round has no section, and its rails coincide.
   - Against: a narrow wedge with long faces could be traced. It is: the 30° wedge test is, and only a wedge whose feet lie past its faces is refused.
9. **Cone on an arc is exact.** `Run::exact` reports BL4's `ExactRound::Cone` for a chord section on a circular rim, and `Cylinder`/`Torus` for circle sections. The rails are checked against the closed form either way.
10. **A branch is decided by containment.** Each span's proved box must hold both end stations' proved boxes, with the span's `ts` widened by `2^-20 h` at each end so that a station at an ulp-rounded knot is inside. A box on another root is `RailError::Branch`.
11. **The next step is capped by the last span's certified bound:** at most `(aim / bound)^(1/4)` times the last step, and at most 2×.
   - Why: a span's deviation reads its fourth coefficient enclosed over the span's whole box, and that enclosure can be far above the knot's point value. On the R = 5 rim it was about 10³ times as large, so steps sized from the knot alone left 60 of 234 spans over the tolerance (bound 4.67e-4 against 1e-4). With the cap, no span is over the tolerance (bound 6.0e-5), for 250 spans.
   - Why continuous: a first version allowed a full 2× after any span under the aim. The step then alternated between a span under the aim and one 4× over it.
   - For: it is decided from evidence in hand before the next solve, and the last span stands with its bound. It is not a retry (R11, R12), and nothing is redone.
   - Against: the first span of each leg is not capped, and a sudden rise in the enclosure lets one span through over the tolerance. Decision 4 covers that span: its bound is reported, and the rim test now asserts `bound ≤ tolerance`.

**Tests** (scx-blend `tests/trace.rs` plus 4 unit tests, all asserting rail geometry against closed forms):

- block edge: rails at the radius, ending at the faces' ends;
- cylinder rim: rails at `R − r` and `h − r`;
- a rim one tenth wider than the ball (branches close);
- on both rims every span's bound meets the tolerance;
- chord on the rim is an exact cone;
- slanted end faces end the cap rail before the vertex, and flared ones end it past the vertex (WR-609);
- a 30° wedge is traced;
- a narrow wedge (1 mrad) is a named cause;
- a tangent edge is `Smooth`;
- a block edge's sides are decided from geometry;
- `closing_extension`'s four cases.

**Measurements.** Release build, one trace per test, tolerance 1e-4, budget counted in units (1 per station, knot, cell and invert; 2 per span):

| test | spans | budget used | time | bound |
|---|---|---|---|---|
| block edge | 2 | 114 | 3.9 ms | 9.6e-14 |
| 30° wedge | 2 | 108 | 3.8 ms | 5.6e-14 |
| slanted end faces | 4 | 171 | 6.3 ms | 7.0e-14 |
| flared end faces | 4 | 171 | 6.5 ms | 7.3e-14 |
| rim R = 5, r = 1 (circle or chord), without decision 11 | 234 | 962 | 104 ms | 4.67e-4 (60 spans over) |
| rim R = 5, r = 1 (circle or chord), as built | 250 | 1026 | 107 ms | 6.0e-5 |
| rim R = 1.1, r = 1 | 4012 | 16074 | 1.74 s | 1.2e-6 |

- **Added work for existing callers: none.** `station::solve` is split into `solve_from` with the same start. Every new function is reached only from the rail knots and spans. The station, net and `to_nurbs` paths do the same work as before, and their tests are unchanged.
- **Before BL6 there was no trace** in scx, so the table is the new work itself. The counts come from a throwaway counter in the test (not committed), one trace per test, in a release build.
- **The R = 1.1 rim** costs most. Its rims are a tenth of a radius apart, Krawczyk's contraction grows fast with the span there, and the contraction limit keeps the step near 1.5e-3.

The pin's march runs only inside its whole fillet pipeline (`fillet_solver` driven by `FE/`'s session, with its geometry contexts), so a like-for-like count of the pin's march would mean instrumenting the session. That comparison is left to BL8a, where scx's whole pipeline exists. This is an open question below.

**Open questions.**

1. `TraceEnd::RunsOut` carries no cause. An undecided boundary and a reach truly past the face look the same, and BL7a's intersector may want to tell them apart.
2. Compare the pin's march with scx's when BL8a runs the same edges end to end.
3. A parametric Krawczyk over `t`, or a series enclosure centred like decision 2's form, could prove longer spans than the contraction limit allows. It would also tighten the fourth coefficient that decision 11 compensates for. The R = 1.1 rim's 4012 spans are the case to measure.

**Pin tests dropped.** BL6 ports no pin test one-to-one. The pin's 170 `fillet_solver`, `fillet_standard_solver` and related tests fall into eight groups, each dropped on purpose for the reason given:

- **Halving (3).** retry by halving or growing the step after a failed or overshooting solve; R11/R12 forbid it, and the step here is decided before the solve (§ step rule): `fillet_solver/curve_blend_sih.rs::step_back_halves_overshooting_steps`, `fillet_solver/p4.rs::bigger_step_retry_uses_the_bigger_step`, `fillet_solver/p4.rs::the_step_is_the_points_own_whatever_the_kernel_evaluated_before`.
- **Reach (11).** the trace's reach past an open end and the closing extension; ported as `closing_extension` (its four unit tests are these cases in scx form) and the WR-609 reach `2d + r`, checked end to end by the block, slanted and flared tests. Dropped as pin tests because they test `trace_reach`'s fields and `trace_setup`'s domains, which have no scx counterpart: `fillet_solver/p4.rs::trace_setup_extends_the_natural_domains`, `fillet_solver/p4.rs::extension_distance_only_for_an_extended_arc`, `fillet_solver/trace_reach.rs::no_reach_is_the_factor_times_the_size`, `fillet_solver/trace_reach.rs::a_reach_grows_only_the_directions_across`, `fillet_solver/trace_reach.rs::a_line_that_does_not_turn_back_has_no_meeting`, `fillet_solver/trace_reach.rs::three_quarters_of_a_turn_meets_a_radius_past_its_ends`, `fillet_solver/trace_reach.rs::an_arc_past_half_a_turn_is_extended_to_where_its_sides_meet`, `fillet_solver/trace_reach.rs::an_arc_of_at_most_half_a_turn_keeps_its_extension`, `fillet_solver/trace_reach.rs::an_arc_most_of_the_way_round_is_not_extended_over_itself`, `fillet_standard_solver/p1.rs::base_curve_snaps_extends_and_keeps_the_extension`, `fillet_standard_solver/p1.rs::surface_surface_extension_of_a_plane`.
- **Boundary (9).** the clipped step that ends on a domain boundary, and the WR-643/654 run-on along a side or seam to the boundary; scx ends each rail where its face's region proves it outside (bisected to tolerance), tested by the block, slanted and flared tests; the clipped `step_solve` and its status paths do not exist: `fillet_solver/p1.rs::clipped_parallel_offsets_fail_at_the_first_intersection`, `fillet_solver/p1.rs::clipped_tilted_plane_evaluates`, `fillet_solver/p1.rs::clipped_point_domain_fails_after_the_radius_step`, `fillet_solver/p1.rs::clipped_far_domain_fails_at_the_first_intersection`, `fillet_solver/p2.rs::wr643_side_edge_runs_on_past_its_far_end_only`, `fillet_solver/p2.rs::wr654_widened_bspline_trim_runs_on_along_its_line`, `fillet_solver/p2.rs::a_tangent_seam_s_trim_runs_on_to_the_boundary_at_its_own_rate`, `fillet_solver/p3.rs::step_solve_zero_step_hits_the_boundary`, `fillet_solver/p3.rs::step_solve_clipped_step_ends_on_the_domain_boundary`.
- **Seed (20).** where the march starts and which way: scx seeds one station at the edge's middle from the wedge (`d = r / tan(θ/2)`) and marches both ways, so the start-order, tangent-start, missed-point, previous-tangent and guess-solve seeds have no counterpart; the Jacobian-size checks belong to the pin's dynamic sizes: `fillet_solver/p2.rs::rail_edgeuse_normal_jacobian_size_reaches_load_initial_values_with_added_dimension`, `fillet_solver/p2.rs::rail_rail_normal_jacobian_sizes_reach_load_initial_values_with_combined_dimension`, `fillet_solver/p3.rs::step_solve_steps_along_the_centre_line`, `fillet_solver/p3.rs::find_fillet_tsect_pnt_solves_on_the_plane`, `fillet_solver/p4.rs::trace_start_keeps_the_order_without_a_tangent_end`, `fillet_solver/p4.rs::trace_start_reverses_at_a_tangent_end`, `fillet_solver/p4.rs::trace_from_a_tangent_first_point_starts_toward_the_next`, `fillet_solver/p4.rs::trace_start_with_no_points`, `fillet_solver/p4.rs::missed_point_skips_the_first_and_finds_the_first_negative`, `fillet_solver/p4.rs::next_t_keeps_the_upstream_operation_order`, `fillet_solver/p4.rs::crossing_point_constant_radius`, `fillet_solver/p4.rs::tangent_without_previous_returns_early`, `fillet_solver/p4.rs::tangent_with_zero_previous_derivative_fails_unitize`, `fillet_solver/p4.rs::tangent_with_previous_reaches_step_solve`, `fillet_standard_solver/p1.rs::constant_distance_setup_and_initial_values`, `fillet_standard_solver/p1.rs::a_shallow_station_can_solve_above_the_chord_radius_limit`, `fillet_standard_solver/p1.rs::guess_sphere_solve_starts_from_the_sphere`, `fillet_standard_solver/p2.rs::guess_plane_solve_finds_the_ball_on_a_corner`, `fillet_standard_solver/p2.rs::point_on_plane_solve_finds_the_ball_on_a_corner`, `fillet_standard_solver/p2.rs::surface_surface_initial_values_use_its_extension`.
- **Analytic (12).** the analytic constant cases: BL4's `ExactRound` (cylinder, torus, cone) is what `Run::exact` reports, tested on the block edge, the rim and the rim's chord; the cast, offset-unwrapping, dispatch and parallel-plane refusals are the pin's solver plumbing (parallel planes have no edge between them): `fillet_solver/p4.rs::analytic_planes_reach_the_cylinder_attempt`, `fillet_solver/p4.rs::analytic_needs_can_make_analytic`, `fillet_solver/p4.rs::bspline_base_unwraps_one_offset_level`, `fillet_solver/p4.rs::analytic_through_an_offset_base`, `fillet_standard_solver/p1.rs::constant_radius_from_surfaces_finishes_construction`, `fillet_standard_solver/p1.rs::constant_radius_from_surfaces_offsets_by_oriented_radius`, `fillet_standard_solver/p1.rs::constant_radius_jacobian_of_parallel_planes`, `fillet_standard_solver/p1.rs::linear_and_circular_sections_of_a_box_edge`, `fillet_standard_solver/p1.rs::circular_centre_line_dispatches_on_its_line_kind`, `fillet_standard_solver/p2.rs::calc_fillet_geom_rejects_parallel_planes_then_steps`, `fillet_standard_solver/p2.rs::type_queries_and_generators`, `fillet_standard_solver/touch_circle.rs::corner_angle_is_the_smaller`.
- **Law (8).** variable radius, constant distance and rational laws are BL17 (law tracing) and BL5 (sizes); BL6 traces `Size::Constant` and `Section` only: `fillet_solver/p1.rs::variable_radius_and_constant_distance_balls_vary`, `fillet_solver/p3.rs::step_solve_casts_to_the_variable_radius_solver_and_runs_the_plane_solve`, `fillet_solver/p4.rs::variable_radius_crossing_reaches_step_solve`, `fillet_standard_solver/p1.rs::failed_radius_law_keeps_both_offset_distances`, `fillet_standard_solver/p1.rs::variable_radius_queries`, `fillet_standard_solver/p2.rs::a_joint_weight_that_is_not_positive_is_named`, `fillet_standard_solver/p2.rs::a_reversed_rational_law_reverses_its_points_and_weights`, `fillet_standard_solver/p2.rs::a_definition_net_joins_on_the_joined_surface_s_weight_scale`.
- **Later (74).** rollover, cliff, corner, split, trim, reversal, interval classification and topology edits after the trace: rows BL7 onward (rollover, trimming and corners); BL6 hands back rails and their ends and edits nothing: `fillet_solver/p1.rs::audit_483_edge_domain_is_no_trimmed_curve_after_a_failed_trim`, `fillet_solver/p1.rs::trim_callback_borrows_actual_solver_and_stops_after_failure`, `fillet_solver/p1.rs::extension_lookup_uses_actual_oriented_endpoints_and_live_corners`, `fillet_solver/p1/rails.rs::rollover_split_notifies_actual_copy_before_owner_and_keeps_callback_failures_ignored`, `fillet_solver/p1/rails.rs::rollover_identity_refusal_retains_installed_copy_and_prior_topology_without_late_tolerance`, `fillet_solver/p1/rails.rs::rollover_refuses_foreign_domain_even_with_equal_numeric_serial`, `fillet_solver/p2.rs::rollover_needs_the_rails_original_face`, `fillet_solver/p2.rs::rollover_skips_the_unclassified_first_interval_of_an_unprocessed_start`, `fillet_solver/p2.rs::rollover_ending_on_an_unprocessed_end_vertex_returns_without_a_side_edge`, `fillet_solver/p2.rs::rollover_before_the_last_interval_needs_an_edge_end`, `fillet_solver/p2.rs::cliff_side_geometry_runs_until_its_unported_callees`, `fillet_solver/p2.rs::cliff_side_geometry_builds_patch_and_new_rail_on_side_edge`, `fillet_solver/p2.rs::corner_ball_centre_is_where_the_axes_meet`, `fillet_solver/p3.rs::split_and_trim_returns_a_failed_intersect`, `fillet_solver/p3.rs::other_fillet_corner_needs_the_executive`, `fillet_solver/p3.rs::split_and_trim_deletes_a_surface_without_overlapping_good_intervals`, `fillet_solver/p3.rs::split_and_trim_splits_overlapping_good_intervals`, `fillet_solver/p3.rs::split_and_trim_needs_rail_classifications`, `fillet_solver/p3.rs::refine_rail_curve_classification_reports_unrefinable_intervals`, `fillet_solver/p3.rs::calc_rail_x_edge_needs_an_edge_use_on_the_rail_face`, `fillet_solver/p3.rs::process_full_roll_over_needs_the_solver_edge_use`, `fillet_solver/p4.rs::rail_ends_skip_mates_order_by_orientation_and_clean_noise`, `fillet_solver/p4.rs::same_orientation_inserts_in_front`, `fillet_solver/p4.rs::g1_knot_point_error_leaves_the_split_knot`, `fillet_solver/p4.rs::closed_trim_curves`, `fillet_solver/p4.rs::missing_trim_curve_creation_status_is_returned`, `fillet_solver/p4.rs::insert_index_dedups_and_orders`, `fillet_solver/p4.rs::sort_orders_dedups_marks_and_extends_past_the_end`, `fillet_solver/p4.rs::clean_ends_drops_close_end_points`, `fillet_solver/p4.rs::trace_swaps_reversed_flags_then_defers_in_cusp_recovery`, `fillet_solver/p4.rs::an_unmade_geometry_is_refused_before_the_cusp_recovery`, `fillet_solver/p4.rs::an_unmade_geometry_fails_unless_a_later_flush_makes_it`, `fillet_solver/p4.rs::a_trace_fails_only_for_its_own_unmade_geometry`, `fillet_solver/p4.rs::single_geometry_without_split_or_reversal_changes_nothing`, `fillet_solver/p4.rs::reversed_trace_reverses_rails_uv_curves_centre_line_and_surface`, `fillet_solver/p4.rs::reversed_trace_reverses_rails_before_the_centre_line_check`, `fillet_solver/p4.rs::reversed_trace_returns_a_failed_uv_trim_curve_creation`, `fillet_solver/p4.rs::reversed_trace_rejects_a_rail_edge_without_a_curve`, `fillet_solver/p4.rs::split_flag_with_one_geometry_reaches_topology_split`, `fillet_solver/p4.rs::split_rail_rejects_a_callers_rail_without_curve_or_uv_curve`, `fillet_solver/p4.rs::split_flag_with_two_geometries_is_skipped`, `fillet_solver/p4.rs::self_intersection_patches_cross_sections_then_blends`, `fillet_solver/p4.rs::drop_ladder_returns_the_rail_parameter`, `fillet_solver/p5.rs::a_side_edge_crossing_on_a_loop_of_two_edges_is_judged_at_its_nearer_end`, `fillet_solver/p5.rs::a_non_finite_radial_sector_dot_is_refused_not_concave`, `fillet_solver/p5/tests.rs::both_full_rollovers_execute_in_order_and_preserve_first_mutation_on_error`, `fillet_solver/p5/tests.rs::failed_first_full_rollover_stops_before_second`, `fillet_solver/p5/tests.rs::tangent_split_rebuilds_both_segments_and_restores_offset_identity_and_orientation`, `fillet_solver/p5/tests.rs::a_rolled_end_without_a_side_edge_does_not_seed_the_other_end`, `fillet_solver/p5/tests.rs::tangent_split_solves_a_mated_rail_end_once`, `fillet_solver/p5/tests.rs::failure_before_trim_keeps_partial_surface_removal_corner_and_changed_offsets`, `fillet_solver/p5/tests.rs::cliff_corner_support_is_accumulated_then_computed_before_final_trim`, `fillet_solver/p5/tests.rs::a_broken_corner_callee_cannot_spin_the_segment_walk_forever`, `fillet_solver/p5/tests.rs::empty_class_copies_geometry_but_never_calls_the_side_search`, `fillet_solver/p5/tests.rs::tiny_internal_intervals_are_collected_in_reverse_order_and_end_connects_keep_direction`, `fillet_solver/p5/tests.rs::failed_end_connection_retains_completed_mutations_and_stops_the_walk`, `fillet_solver/p5/tests.rs::refinement_receives_rail_index_geom_and_short_list_and_preserves_warning_only_mutation`, `fillet_solver/p5/tests.rs::typed_split_adapter_keeps_vertex_backlinks_cached_ends_and_copied_rail_data`, `fillet_solver/p5/tests.rs::support_intersection_failure_marks_the_edge_and_keeps_existing_curve`, `fillet_solver/p5/tests.rs::support_recovery_intersects_trims_installs_and_notifies_the_actual_curve`, `fillet_solver/p5/tests.rs::public_split_helper_rejects_a_missing_infinite_region_after_partial_edits`, `fillet_solver/p5/tests.rs::public_split_helper_uses_the_ported_edge_builder_and_actual_geometry_id`, `fillet_solver/p5/tests.rs::end_squeezing_uses_the_real_connect_intervals_port`, `fillet_solver/p5/tests.rs::split_preserves_tolerances_smaller_than_the_zone_default`, `fillet_solver/p5/tests.rs::public_support_helper_uses_the_real_surface_intersection`, `fillet_solver/p5/tests.rs::rollover_trim_uses_the_live_solver_at_its_nonzero_id`, `fillet_solver/p5/tests.rs::rollover_corner_vertex_delegates_to_the_available_geom_port`, `fillet_solver/p5/tests.rs::rollover_topology_split_preserves_actual_solver_id_and_partial_edits`, `fillet_solver/p5/tests.rs::rollover_recalc_uses_the_real_solver_and_reports_missing_edge_curve`, `fillet_solver/p5/tests.rs::landed_p3_refinement_is_a_noop_without_small_intervals_and_restores_errors`, `fillet_solver/p5/tests.rs::landed_p3_rail_intersection_reports_the_actual_missing_face_use`, `fillet_solver/p5/tests.rs::a_rail_without_classification_is_the_callers_input`, `fillet_solver/p5/tests.rs::an_edge_bounding_no_material_has_no_concavity`, `fillet_solver/p5/tests.rs::a_crossing_that_does_not_drop_and_one_too_far_off_keep_one_status_and_split_the_cause`.
- **Plumbing (33).** SMLib solver plumbing with no scx counterpart: status codes and filters, handlers, error-info records, geometry contexts and lent surfaces, offset copies and identities, knot insertion statuses, store handles; a refusal here is a typed `TraceError`: `fillet_solver/curve_blend_sih.rs::blend_returns_a_failed_knot_insertion`, `fillet_solver/curve_blend_sih.rs::handler_is_smoothing`, `fillet_solver/curve_blend_sih.rs::temporary_solver_reads_the_executive_handler`, `fillet_solver/p1.rs::a_certificate_past_its_budget_passes_the_solver_s_status_filters`, `fillet_solver/p1.rs::extension_second_lookup_failure_preserves_both_flags`, `fillet_solver/p1.rs::constructor_geometry_gets_the_offset_copies_at_finish`, `fillet_solver/p1/rails.rs::retained_scope_registers_fresh_body_and_preserves_error_prefix_without_foreign_rebinding`, `fillet_solver/p2.rs::rail_edgeuse_jacobian_size_overflow_returns_invalid_input_before_outputs_change`, `fillet_solver/p2.rs::rail_rail_jacobian_sum_overflow_and_below_two_are_invalid_input_before_callbacks`, `fillet_solver/p2.rs::record_fillet_error_in_populates_error_info_and_honours_wr_190`, `fillet_solver/p3.rs::step_solve_returns_a_failed_setup_of_the_offsets`, `fillet_solver/p3.rs::step_solve_keeps_the_flags_set_before_a_failure`, `fillet_solver/p4.rs::setup_reads_edge_surfaces_and_geometry`, `fillet_solver/p4.rs::setup_statuses`, `fillet_solver/p4.rs::rail_with_wrong_edgeuse_count_is_sm_err`, `fillet_solver/p4.rs::caller_rail_faults_through_calc_fillet_geom_are_invalid_input`, `fillet_solver/p4.rs::trace_copies_follow_the_solver_offsets`, `fillet_solver/p4.rs::bspline_surface_cast_keeps_bspline_kinds`, `fillet_solver/p4.rs::base_solver_setup_offset_values_fails`, `fillet_solver/p4.rs::unitize_matches_upstream_in_place`, `fillet_solver/p4.rs::point_intersection_runs_the_fillet_driver_and_copies_back`, `fillet_solver/p4.rs::store_handles_write_back_to_their_storage`, `fillet_solver/p5.rs::resolver_is_lazy_and_failure_preserves_caller_output`, `fillet_solver/p5/tests.rs::a_failed_copy_status_is_returned`, `fillet_solver/p5/tests.rs::offset_copy_uses_the_real_port_and_preserves_base_identity_and_options`, `fillet_solver/surfaces.rs::selected_objects_and_nested_jacobian_writes_stay_in_actual_geometry`, `fillet_solver/surfaces.rs::actual_geometry_context_is_restored_on_target_lookup_failure`, `fillet_solver/surfaces.rs::get_and_set_surface_reach_the_lent_geometry_surfaces`, `fillet_solver/surfaces.rs::base_solver_geometry_context_resolves_offsets_and_guards_ub_204`, `fillet_standard_solver/p1.rs::end_span_knots_return_a_failed_insertion`, `fillet_standard_solver/p2.rs::a_certificate_past_its_budget_is_not_flattened_to_sm_err`, `fillet_standard_solver/p2.rs::a_failed_jacobian_load_keeps_its_cause`, `fillet_standard_solver/p2.rs::p2_causes_keep_their_status_and_class`.

Checks: fmt; clippy on `scx-surface` and `scx-blend` (all targets, `-D warnings`), before and after the merge; scx-blend's tests and scx-surface's blend tests; difftest `t_surface`.

## BL3b as built (11-29)

BL3b gives a Gⁿ span its certificate: the feet's jets and the equal-area weight as series in the spine parameter, so `Blend::to_nurbs` certifies a G2, G3 or G4 net as it does the others, where every span was `Unproven(NoSeries)`. It adds `blend/net/smooth.rs`; `station_solved` (the station's series with the feet's parameters, normals and spine); `SectionMemo::weight_series`; `area::derivatives`; and a ring-generic `form_in`. Nothing public changes except the cause: `Undecided::NoSeries` is now a NURBS or procedural support, or a Gⁿ section that is not equal area.

**How a span is certified.**
1. The station's series `x(t)` is BL3's (Krawczyk's box and Jacobian; `Ser`, series about each `t` of the span whose coefficients enclose the exact ones at every `t`).
2. The feet's jets `c_ik` of `feet.rs` (each foot's curve as the ball shrinks, `F_i(1 + e) = sum_k c_ik e^k`, `k <= 4`) are found by the same chord iteration, run in the ring `R` of series in `e` whose coefficients are `Ser`s (`Tay<Ser, 5>`). The analytic kinds' `eval` takes any ring, so the surfaces run unchanged on `R`; the station's Jacobian `J0` is a 4 x 4 matrix of `Ser`s, inverted by cofactors, so each of the four passes fixes one more coefficient of `e` at every `t` of the span, as at a point. The step is the point formula run on intervals, so no ball or contraction argument is added to the station's.
3. The weight's series along `t` is the pin's `sm_GnInvert` over intervals (`weight_series`): `I(w(s)) = T(u(s))` with `u` the half angle of the cosine between the radii, `w` the equal-area root proved over the span's half angles (`equal_area_weight_over`: the same proof, `I(w - d) > T > I(w + d)`, with `T` enclosed over the interval of `u`; `I` falls strictly, so each point's root lies between), and the Taylor coefficients of `I` in `w` over that root.
4. The control points are `sum_ik g_ik[j](w) c_ik` over `W_j(w)` (`form_in::<Ser>`: the pin's form in any ring, bit for bit as before in `f64`), shifted by the span's centre as the others are. From here the certificate (the cubic Hermite remainder from the fourth coefficient, the stored coefficients against the Hermite data, the bound) is BL3's unchanged.

**Decisions** (each with the case for and against).
- **The cosine is `m1 . m2`, not `(f1 - c) . (f2 - c) / r^2`.** The feet and the centre are each as wide as the span's travel along a straight spine, so their difference was twice that wide and the weight's proof failed (128 spans for a straight 3-long round at any tolerance). The unit normals are the radii over `-r` and carry no travel. For: 128 spans to 1. Against: `Feet` carries one more field.
- **The derivatives of `I` in `w` are a Gauss-Legendre rule with a Cauchy bound, not the cells of `AreaCells`.** BL3's `AreaCells` integrates `I`'s Taylor polynomial in `t` by cells of a nested series; at `w0` of width 3e-12 it took 140 to 300 cells and 2 to 4 s in the debug profile of the time, per span end. `area::derivatives` evaluates the series in `w` at the 8-point rule's nodes on `certified`'s panels and bounds each coefficient's rule error by the ellipse bound over the disc `|w' - w0| <= rho`, `rho` a quarter of the way to the nearest pole (Cauchy: `|c_m| <= M / rho^m`). For: 1.1 ms for the same coefficients (3.2 ms before the cost pass). Against: a second bound to trust; its tests are the enclosure of `weight_series_follows_the_angle`'s values and the net's truth rows. `AreaCells` and `cells::weight_series` stay (tested, the cell integral is an independent check) but the net does not read them.
- **The proved root is widened outward to a grid of 2^-36 before its derivatives are integrated, and the integral is kept by the widened ends' bits.** The stations of one run with one wedge (every plane-plane round, a rim) have roots equal to rounding, so they share the one integral. For: 3 ms once per net instead of per span end. Against: 1.5e-11 of width in each coefficient, which with the rule's tolerance of 1e-12 sets the floor of a Gⁿ bound at about 1e-8 (G4) to 1e-9 (G2): below it the spans bisect to the floor (G4 at 1e-8: 452 spans, `Floor`). The tolerance the fillet asks (the document's zone, 1e-5) is far above it.
- **A NURBS or procedural support, or a fullness that is not equal area, stays `NoSeries`.** The first has no formula over `R`; the second is a different weight solve. They are named before any series is tried.

**Added work** (release timer, the document's profile after BL6; the G2 round of radius 5 on a right corner, 10 long, tolerance 1e-5 as `Fillet::between` asks it; 100 calls each). Counts are the side-channel `Budget::used` and the net's own span counts:

| | before BL3b | first BL3b | after the cost pass |
|---|---|---|---|
| proof of the round's face (`Fillet::proof`) | `Unproven { bound: inf, ended: Floor }` | `Certified { bound: 3.66e-9 }` | `Certified { bound: 3.66e-9 }` |
| spans, budget units, certificates | 1, 1, 1 | 1, 1, 1 | 1, 1, 1 |
| `to_nurbs` | 1.0 ms | 10.4 ms | 4.1 ms |
| `Fillet::between` | 1.0 ms | 10.3 ms | 4.05 ms |
| `fillet_sheets` | 1.25 ms | 10.5 ms | 4.8 ms |

The cost pass (the first figure was 10.4 ms) changed four things, each measured on the net:
- **Pass `j` of the jets' chord iteration runs at `j + 1` coefficients of `e`, and the form of order `n` takes only `n + 1` of them** (G2: three, not five). Each pass reads only the coefficients up to the one it fixes, and writes only that one, so the lower ones are not widened by a zero correction. Jets 3.5 ms to 0.4 ms per certificate.
- **A quotient or root takes its constant term's reciprocal once** (`recip`, `root` in `smooth.rs`), and the cofactor inverse takes the determinant's once. `Tay`'s own division repeats the reciprocal of the series for every coefficient.
- **The weight's derivatives start on 16 panels at a tolerance of 1e-9** (36 panels, 1.1 ms; was 84 panels at 1e-12, 2.0 ms). Bound unchanged to the digit: the floor is the 2^-36 grid and the enclosure of the weight's proof, not the rule.
- Not changed, by decision: the derivatives integral is kept per net (the memo is the call's, R15), so `between` and `fillet_sheets` each pay it once; a process-wide table would share it across calls and give the same bits, at the price of state the definition says it does not hold.

Where the 4.1 ms is: per certificate 0.75 ms (the Jacobian and its inverse 0.2, the three passes 0.2, the final jets 0.1, the form 0.25) times three (the two span ends and the span), plus once per net the weight's proof 0.2 ms and its derivatives 1.1 ms. The floor with this design is the three certificates and the integral: about 3.4 ms. The panel count is set by the integrand's complex zeros (`(1 - t)^(n+1) + t^(n+1)` has them at `0.5 +- 0.29 i`, so an ellipse of the rule's error bound must stay narrower than that), not by the tolerance: at 1e-3 it is still 20 panels. Lower would take a closed-form `I^(m)(w)` or an integral shared across calls. Orders and runs measured (bounds as certified): G2 3.7e-9, G3 4.1e-9, G4 1.1e-8 on a straight spine; a turning spine (`bent`, 0.2 to 1.2, 1e-5) 87 spans, bound 9.6e-6, as many as a circle needs on it.

**Tests** (`blend/net/tests.rs`, 4 added, 1 changed): `a_smooth_round_on_a_straight_spine_is_certified` (G2 to G4, one span, bound at most 1e-7), `a_smooth_round_on_a_turning_spine_is_certified`, `a_smooth_rim_is_certified` (plane and cylinder, the torus's wedge), `a_smooth_bound_is_at_least_the_sampled_distance` (truth row, the bound over the sampled distance on every span); `undecided_spans_are_named` now uses `Fullness::MiddleRadius` for its `NoSeries`. In scx-make `a_curvature_round_is_a_rolling_blend_of_contact_order_3` asserts `Certified` with the bound at most 1e-5 where it asserted `Unproven`. No test is removed.

Open questions:
1. The derivatives of `I` (1.1 ms, a quarter of the round) depend on the wedge only; a caller-owned table of them across calls would take it to zero. `to_nurbs` has no such argument yet.
2. A Gⁿ section on a NURBS support (the feet's series over a knot span's polynomial in two variables) stays `NoSeries`.
3. The 1e-9 floor could come down with a finer grid, at the price of fewer shared integrals.

## BL7a as built (11-30)

BL7a finds where each rail of a traced run leaves its face, on analytic supports and analytic faces across. It adds `scx-blend`'s `leave` module and builds on BL6's `trace`. NURBS and procedural supports or faces across are BL7n's: they are refused with a cause that names that row.

**API** (all reads of `&Brep`):

- `scx_blend::leaves(&Brep, &Run, &mut Budget, &Stop) -> Result<Vec<Leave>, TraceError>`. It gives one `Leave` per rail end that BL6 ended at `TraceEnd::Boundary`, in rail order and then start before end. A rail end at `Join` or `RunsOut` gives none.
- Each `Leave` holds:
  - `rail()`, `end()`;
  - `t()`, the spine window that holds the one crossing;
  - `point()`, the rail's certified point there, and `bound()`, its certified distance to the exact crossing;
  - `edge()`, the boundary edge crossed; `at()` and `on_edge()`, the edge's nearest point; `gap()`, the distance to it;
  - `onto()`, the face across (the face the section meets at the rail's end, and the one an overflow rolls onto);
  - `vertex()`, the edge's end vertex where the crossing is within the bound of one.
- `TraceError` gains three causes, all `Unsupported`:
  - `NeedsGeneral { face }` (`trace_needs_general`): the support or the face across is NURBS or procedural, row BL7n's;
  - `NoCrossing { edge, face }` (`trace_no_crossing`): no boundary edge is certified in the window;
  - `Grazing { edge, boundary }` (`trace_grazing`): the rail is tangent to the surface across, so the root is not simple.
- `scx-ssi`: `general::Implicit` is now public, with `of`, `shift` and `reach`, and two new reads over a box in space: `value` (the form `f_used`) and `grad` (its gradient, `Mᵀ ∇f0`). The private `gradient` reuses the same local-coordinate helpers and does the same arithmetic.
- `scx-surface`: `Blend::rail_sweep(a, b, sub) -> Option<[RailSweep; 2]>` encloses each rail's `(u, v)` and their derivatives in `t` over a sub-window of a span. It is `rail_cells`' box (the Hermite middle, the sweep radius, `station::over_box`) followed by the feet's first two Taylor coefficients.

**How a crossing is certified.** `g(t) = f_N(x_j(t))`, where `f_N` is the implicit form of the surface across a candidate edge and `x_j(t)` is rail `j`'s exact foot.

1. **Candidates.** Every edge of the face's loops except the traced edge, seams and collapsed edges.
2. **Window.** It starts from BL6's bracket. The inside end is widened back by the bracket's width, doubling up to 6 times, until some candidate's `g` has proved signs that differ at the two ends. The outside end widens outwards too, while a sign there is unproved (decision 5).
3. **Root.** `g'(T)` is enclosed over the window from `rail_sweep` and `Patch::jet1` and `Implicit::grad`.
   - While `0 ∈ g'(T)`, the window is halved by the sign at its middle, at most 24 times. If that fails, the cause is `Grazing`.
   - Otherwise interval Newton `N(T) = m − g(m)/g'(T)` narrows `T`, at most 40 steps. Each `g(m)` is evaluated over the certified station's proved uv box at `m`, widened by `|∇f|·shift(reach)` so that it holds the exact surface's root too.
4. **Boundary.** The point is inverted onto the edge's curve inside its interval. It is accepted when the foot is inside and `gap ≤ bound + accuracy`, or outside the interval but near an edge end. Otherwise the candidate's surface is crossed away from this edge, and the candidate is passed over.
5. **First.** Of the accepted candidates, the first along the march is taken.

**Decisions.** Each was decided by analysis followed by an adversarial pass.

1. **`leaves` is its own function, not a field of `Trace`.**
   - For: BL6's trace stays usable on a body that has NURBS faces next to its supports. Only callers that need `Leave` records (BL8a's plan, BL16's overflow) pay for them. The trace's signature and tests are unchanged.
   - Against: 80 §3.6 sketches `Trace.leaves`, so `plan_overflow` must call `leaves` itself, and a caller could pair a run with the wrong body. That costs one call in the plan. The run comes from the same `&Brep`, and a wrong body fails as `NoCrossing` or `RegionUnproved`; it does not return a wrong point.
2. **"Where the section meets neighbours" is the `Leave`'s `onto`.** At the root, the section's end lies on the face across, so the section meets that face there, and only there along this rail's end.
   - For: this is the record BL16's overflow needs: which face, at which spine parameter, at which point. One record answers both halves of the row.
   - Against: a section that cuts through a neighbour's interior while both rails stay on their faces (a ball wider than a groove's far wall) is not a rail leaving its face, so no `Leave` sees it. That is the blend surface against a face, the general intersection that BL9 and BL16 run. It is open question 1.
3. **A crossing is certified by a proved sign change together with `0 ∉ g'(T)`.** Together they prove exactly one root in the window. Newton only narrows the window. It is never the proof.
   - For: no tolerance enters the proof. It is the pin's interval rule (`fillet_intersector`'s clipped step that lands on the boundary) without its retry ladder. A second root in the window cannot pass, because `g'` would then have to vanish (the wr503 lesson, kept as a proof, not as a landing distance).
   - Against: a rail that meets the neighbour tangentially (a fillet whose rail grazes a cylinder) is refused as `Grazing` and not solved. That is the right answer at this row. A double root needs the higher-order test that BL9 owns.
4. **"Through `scx-ssi`" means `scx-ssi`'s implicit forms, not `scx_ssi::intersect`.** The plan's row says "through `scx-ssi`'s built analytic pairs".
   - For: the question is where one curve (the rail) crosses a surface, not where two surfaces meet. Intersecting the blend's support with the neighbour, then matching that curve against the rail, would be a second root-find on top of the first, and it would need the blend surface, which is BL3's spline, not a pair. `Implicit` is the analytic kinds' form that `scx-ssi`'s field path already proves (`shift`, the 73 §4.5 bound), so the certified sign comes from the same proof.
   - Against: `Implicit` was crate-private. Making it public widens `scx-ssi`'s API by one type and five methods. It is a read-only value type with no setters. The existing field path is unchanged (the shared helpers do the same arithmetic, and difftest `t_ssi` still passes).
5. **The outside end of the window widens too, while a sign there is unproved.**
   - Why: on a block edge, the end face is square to the spine, and the rail meets it exactly at the spine's end. BL6's outside parameter is then `-2.8e-17`, and the foot's proved box straddles the plane, so no candidate had a proved sign there. The first build refused the block and the arc profile as `NoCrossing`.
   - For: the outside end is BL6's "proved off the face", which is a region test, not a sign of `f_N`. Moving out by the same doubling restores a proved sign. The certificate (decision 3) still decides the root.
   - Against: station solves past the spine's end. The spine curves are analytic and evaluate there, and the reach is at most 64 times the bracket's width (6e-6 here).
6. **Errors stay in `TraceError`; there is no new `LeaveError`.**
   - For: a `leaves` failure is either a station or knot failure the trace already names (`Station`, `Rail`), or one of three new causes about the same run. Callers (BL8a) match one enum. The stable names follow the `trace_*` prefix.
   - Against: `TraceError` grows to 21 variants, and a trace caller sees variants that `trace` never returns. The docs of each name the function that returns it.

**Tests** (`scx-blend/tests/leave.rs`, 10; one in `scx-ssi`):
- **plane:**
  - `a_block_edge_leaves_onto_its_end_faces`: the cap rail leaves at `(0|10, 1, 10)` and the wall rail at `(0|10, 0, 9)`, with no vertex;
  - `a_slanted_end_face_is_left_at_the_lean`: the cap rail leaves half a radius in.
- **cylinder:**
  - `an_arc_in_the_profile_is_a_cylinder_left_on_its_circle`: `x = 8 + √7`;
  - `a_round_bar_is_left_on_its_cylinder`: a block cut by a bar, `(x − 5)² + 16 = 36`.
- **cone:** `a_cone_is_left_where_its_radius_meets_the_rail`.
- **sphere:** `a_sphere_is_left_on_the_nearer_root_at_each_end`. Each rail's line crosses the ball twice, and each end takes its own root.
- **torus:** `a_torus_is_left_on_its_outer_tube`.
- **cylinder support:** `a_cylinder_support_leaves_on_its_planes`, the rim of a bar through a block leaving on the walls `y = 0` and `x = 10`.
- **no crossing:** `a_closed_rim_leaves_nowhere`.
- **refusal:** `a_nurbs_face_across_is_row_bl7n`. The end face is rewritten as its NURBS image, and the refusal names that face and BL7n.
- **What every closed form checks:**
  - the point lies within its certified bound of the truth (each bound at most 1e-4; measured 1.5e-13 to 7.1e-13);
  - the edge foot lies within the bound plus the edge accuracy;
  - the window is at most 1e-6 wide;
  - each rail leaves at both of its truths.
- **`scx-ssi`:** `general::tests::field::the_value_and_gradient_over_a_box_hold_the_point_forms`.
  - At a surface point of every kind (tilted, both senses), the value is a rounding off zero.
  - Over a box about the point, the value holds every corner's value, and the gradient holds a central difference.

**Added work.**

- **For existing callers: none.**
  - `trace` is unchanged.
  - `rail_sweep` is new and reached only from `leaves`.
  - `Implicit::gradient` (the field path) does the same operations through the shared helpers.
- **The new work.** Counted with a throwaway test (not committed), one `leaves` call after one trace, release build, averaged over 200 runs. The trace's count is shown for scale. Budget units are those of `leaves`' docs: a station, knot or inversion is 1, a sweep is 2.

| case (4 leaves each) | trace units | trace time | `leaves` units | `leaves` time | worst bound |
|---|---|---|---|---|---|
| block | 114 | 4.6 ms | 46 | 2.3 ms | 1.9e-13 |
| slanted prism | 171 | 7.2 ms | 42 | 2.1 ms | 1.6e-13 |
| bar (cylinder across) | 168 | 7.6 ms | 80 | 4.1 ms | 3.8e-13 |
| cone across | 170 | 8.0 ms | 80 | 4.1 ms | 4.9e-13 |
| sphere across | 116 | 5.3 ms | 80 | 4.1 ms | 3.3e-13 |
| torus across | 176 | 350 ms | 140 | 37 ms | 7.1e-13 |

  Each leave costs 10 to 35 units, mostly certified stations: Newton's steps, plus the window's widening when the inside end is only near the face. The torus's time per unit is its station solve, the same cost that makes its trace 350 ms. That is BL6's cost, not this row's.

**Pin tests.**
- **Ported (3 of 31 `fillet_intersector` rows, now P in 81's inventory):**
  - `next_point_uses_the_step_size_step_solve_returns`: a clipped step lands exactly on the boundary. Ported as the block's leaves on the edge.
  - `wr503_next_point_rejects_unclipped_short_step`: a landing on another root is refused. Ported as the sphere's nearer root at each end.
  - `next_point_needs_a_crossing`: ported as the closed rim.
- **Not ported (28 rows, still N):**
  - the skin-bound and span-accuracy rows belong to the fillet surface's certification (BL3/BL3b and BL8b);
  - the plumbing rows (construction, flags, solver delegation, flush lists) have no counterpart;
  - `next_point_aliased_non_crossing_is_no_point` tests aliasing two point handles, which `&Run` reads cannot express.

**Open questions.**
1. A section that cuts a neighbour while both rails stay on their faces (decision 2) is not a `Leave`. BL9/BL16's blend-against-face intersection must cover it. Should BL8a's plan ask for it explicitly?
2. BL6's `RunsOut` still carries no cause (BL6 Q1). `leaves` skips it. An undecided boundary that ran to the reach is not examined.
3. A `Grazing` rail (a tangent crossing) is refused. A double-root test (`g = g' = 0` with `g''` signed) could certify it if BL8a's plan meets one in practice.

Checks: fmt; clippy on `scx-blend`, `scx-ssi` and `scx-surface` (all targets, `-D warnings`), before and after the merge; scx-blend's tests, scx-ssi's field tests and scx-surface's blend tests; difftest `t_ssi` and `t_surface`.

## BL21 as measured (11-30)

BL21 re-ran the 31 G2 cases through SolidCraft with the current exporter, and the 25 `blend.*`
goldens units with the upstream models in place. Both runs used side-channel counts on a copy of
the pin; nothing from the runs is committed. The full results are in 76 §9.

What BL9's Setback interface is designed against:

- **11 corners reach `blend_setback_open`.** All have three edges. The default setback is 1.5 r,
  and every hole has 9 edges.
  - 4 have Round sections. `classify_setback` declines them, and the marked-setback path takes
    them at order 1.
  - 6 have Curvature sections and are the Setback of order 2 at creation.
  - 1 declines and fails with 1001.
- **The kernel's fill is never used.** It is discarded (`Corners::Open`), and the app's patch
  refuses 5 of the 6 order-2 holes on curvature match.
- **The app refuses the 4- and 5-edge apex corners before the kernel.** The default setback
  does not reach there, so no N > 3 corner reaches the Setback from the G2 set.
- **With the models, every goldens unit runs and passes.** One unit, `fillet_executive_p3`,
  reaches four of 76 §4's paths:
  - End Open, 14 vertices;
  - the old N x N patches, 97 vertices;
  - the declining classification, 95;
  - a marked Setback, 1.

  So BL9's routing of the N x N corners to the Setback re-blesses that unit.

Decision (JUDGED): the runner should port `blend_setback_open` with BL18's corpus, not now.

- **For:** the 11 entries make the Setback's demand visible at the gate.
- **Against:** porting the call now builds a runner path ahead of BL9's redesign of it.

## BL8a as built (11-30)

BL8a is the plan: which asked edges form chains, each chain's trace and leaves, and typed events at each corner and each overflow, for the corner rows (BL9-BL15) and the overflow row (BL16) to settle. It adds `scx-blend`'s `plan` module, ported from `BL/fillet_executive/`'s chain selection and work order. It is a read of `&Brep` with no session state: the pin's executive builds `filleted_vertices` and overflow lists on a session object as it goes; here they are fields of the returned `Plan`.

**API** (all reads of `&Brep`):

- `scx_blend::plan(&Brep, &[BlendAsk], tolerance: Length, &mut Budget, &Stop) -> Result<Plan, PlanError>`.
- `BlendAsk { edges, radius, section }`, 80 §4.5's ask with a constant circular-or-chord radius.
- `Plan`: `chains() -> &[Planned]`, `corners() -> &[Corner]`, `corner(VertexId) -> Option<&Corner>`, `overflows() -> &[Overflow]`.
- `Planned`: `chain()` (BL6's `Chain`, edges in path order), `ask()` (index into the asks), `bend()` (`Bend::{Convex, Concave}`), `trace() -> Option<&Trace>` (none when `Off`), `leaves() -> &[Vec<Leave>]` (one list per run).
- `Corner`: `vertex()`, `kind()`, `blended()` (asked edges there), `others()` (the rest).
- `CornerKind` (non-exhaustive), the plan's half of 80 §5.6:
  - `End(EndKind::{OnEndFace, RunsOut, AtSmooth { edge }})`: one open blended edge;
  - `Join(JoinKind::{Plain, Cliff, Unequal})`: a closed edge meeting itself, or two blended edges running on tangentially; `Cliff` when another edge there is sharp, `Unequal` when the two tangent edges are in different chains (different radius or section);
  - `Turn`: two blended edges of the same bend meeting at an angle;
  - `Mixed`: a convex and a concave blended edge;
  - `Meet { bend }`: three or more, with the bend they share if any.
- `Overflow` (non-exhaustive), BL16's input:
  - `Leaves { chain, run, leave }`: a rail leaves onto a face that does not hold the vertex at that end of its edge;
  - `Off { chain, edge, face }`: BL6's `StartsOutside`, the round wider than the face all across;
  - `Unsettled { chain, run, cause }`: `leaves` gave `NoCrossing` or `Grazing`; that run's leaves are empty.
- `PlanError` (non-exhaustive, `Copy`): `NoEdges { ask }`, `Twice { edge }`, `NoVertex`, `NoBend { edge }` (Refused); `Read { edge, cause }` and `Trace { ask, cause }` (the cause's kind); `Exhausted`, `Stopped`. Names `plan_*`.
- `chain.rs` gains a crate-private `runs_on(body, a, b, v)` (does `a` continue tangentially into `b` at `v`), sharing `smooth_join`'s test.

**How it plans.**
1. Asked edges in first-appearance order; an edge asked twice is `Twice`. Each edge's bend is read from BL6's `sides` at its middle against the material side of each face (`(side == Front) == solid in front`): both faces agree convex or concave, or `NoBend` (a sheet). A smooth asked edge is `Read { cause: Smooth }`.
2. Two open asked edges link at a vertex when they are the only asked edges there, have the same bend, radius and section, and `runs_on` holds.
3. Chains: from the first unplaced edge walk back by links, then forward; a loop is rebuilt from its first edge. `Chain::new`, then `trace`, then `leaves` per run.
4. Corners: each chain's vertices in path order, first appearance only, classified as above from the asked edges at the vertex.

**Decisions.** Each was decided by analysis followed by an adversarial pass.

1. **No propagation to unasked tangent edges.** The pin's executive asks the caller for propagated lists; here the plan blends exactly what was asked, and an unasked tangent continuation is an `End(AtSmooth { edge })`.
   - For: the plan is a pure function of the asks; propagation is a UI policy (and BL18's corner work decides what a smooth end becomes).
   - Against: a caller who wants tangent chains must expand the asks. A helper can be added without changing `plan`.
2. **Links need equal radius and section, not the same ask.**
   - For: two asks with the same size on tangent edges are one round; splitting them would make an `Unequal` join at a seam with nothing unequal.
   - Against: a caller who asks twice on purpose gets one chain; `Planned::ask` names the first ask. Asks with different sizes stay apart and meet as `Join(Unequal)`.
3. **Convexity from `sides` and material, not `scx-bodyq`'s `convex_at`.**
   - For: `convex_at` gives `NoEnd(Closed)` on closed edges and is `Unsupported` on NURBS; `sides` is what the trace uses, so the plan and the trace cannot disagree on which side is which.
   - Against: one point (the middle) decides a whole edge; an edge whose convexity changes along it gets one bend. That edge is BL13's (inflection) and is not planned specially here.
4. **A closed edge never links to another**; it is its own chain and its vertex a `Join`.
   - For: a closed edge's ends meet at its own vertex, so a second edge there cannot continue it.
   - Against: none found that holds on a manifold body.
5. **Overflow is "the face across does not hold the end vertex".**
   - For: a rail that leaves across an end face at the edge's end is an ordinary end (the block); one that leaves earlier onto another face is the round outgrowing its face. The test is topological and exact.
   - Against: a face that holds the vertex but is met far from it (a long curved end face) is not flagged. BL16 sees every `Leave` anyway.
6. **`StartsOutside` is `Overflow::Off`, not an error.** BL6's note says the plan may split the edge; splitting is BL16's.
   - For: the plan stays total over valid bodies; BL16 gets the edge and face.
   - Against: the chain has no trace, so callers must handle `trace() == None`.
7. **`leaves`' `NoCrossing` and `Grazing` are `Overflow::Unsettled`, not errors.**
   - Why: the tangent line and arc. The wall rail of the line meets the smooth seam onto the tangent quarter cylinder, where `g(t) = (t − 10)²` has a double root, so `leaves` refuses it (BL7a Q3). With both edges asked, BL6 still ends the arc's wall rail at a `Boundary` on that seam rather than a `Join` (the rail starts on the seam), with the same refusal.
   - For: the plan of a whole body should not fail on one run's undecided leave; the event names the run and the cause, and the run's leaves are empty, not guessed.
   - Against: a caller that ignores `Unsettled` builds without that run's leaves. Every other `leaves` error still fails the plan.
8. **`AtSmooth` is decided before `RunsOut`.** The pin checks run-out (degenerate) first.
   - For: a tangent continuation is a fact of the body; BL6's `RunsOut` is a fact of the trace (here the cap rail of the line runs past the open end), so it said `RunsOut` where the round plainly meets a tangent edge.
   - Against: a round that truly runs out of the part at a smooth vertex is now `AtSmooth`; the pin's run-out exclusion is open question 2.
9. **Sheets refused (`NoBend`), so no `End(Open)`.**
   - For: a lamina edge has material on one side only and no bend; the rows that blend sheets are not planned.
   - Against: 80 §5.6 lists `Open`; it can be added to the non-exhaustive enum when sheets are.
10. **No reordering of work.** The pin's order (overflowing chains last, corners by valence) is a build order. The plan keeps ask order and leaves the build order to BL16.
    - For: deterministic and simple; the plan records the facts an order needs.
    - Against: the build rows must sort; they have every field to do it.

**Tests** (`scx-blend/tests/plan.rs`, 13; every expectation from the body's geometry):
- `a_block_edge_is_one_chain_ending_on_its_end_faces`: one convex chain, two `End(OnEndFace)`, four leaves, no overflow.
- `the_top_edges_of_a_block_are_four_chains_turning_at_four_corners`.
- `three_block_edges_at_a_vertex_meet_there_convex`: `Meet { bend: Some(Convex) }`.
- `a_tangent_line_and_arc_are_one_chain_in_path_order_whatever_the_ask_order`: one chain both ways, three corners, a `Plain` join at the joint, the arc run `Unsettled` (decision 7).
- `a_line_asked_alone_ends_at_the_smooth_vertex_into_the_arc`: `AtSmooth { edge: arc }`.
- `a_tangent_pair_asked_with_two_radii_is_two_chains_joining_unequally`.
- `cylinder_rims_are_separate_closed_chains_joining_themselves`: two closed chains, each a `Join(Plain)` at its own vertex (the cylinder's seam is not a sharp edge), no leaves.
- `a_cap_narrowing_below_the_radius_overflows_where_its_width_is_the_radius`: trapezoid cap `(0,0),(10,0),(10,1),(0,4)`, r = 2: one `Leaves` at `(20/3, 2, 5)`, where the cap's width is the radius.
- `a_round_wider_than_its_wall_is_off_the_wall`: 1 mm plate, r = 2: `Off`.
- `a_convex_and_a_concave_round_meet_mixed`: an L prism.
- `no_asks_plan_nothing_and_bad_asks_are_named`, `a_smooth_edge_asked_is_refused_by_name`, `a_spent_budget_and_a_stop_are_the_plans_own`.

No difftest: the pin exposes no comparable plan value.

**Added work.**
- **For existing callers: none.** `trace` and `leaves` are unchanged; `smooth_join` calls the shared `continues` with the same arithmetic.
- **The new call**, throwaway test (not committed), release, 20 runs each, against the bare `Chain::new` + `trace` + `leaves` on the same chains:

| case | plan units | plan time | bare units | bare time |
|---|---|---|---|---|
| block edge | 162 | 6.3 ms | 160 | 5.6 ms |
| block top, 4 edges | 695 | 24.4 ms | 687 | 24.2 ms |
| line + arc | 425 | 29.7 ms | 419 | 29.8 ms |
| cylinder rims | 2056 | 184 ms | 2052 | 184 ms |
| trapezoid | 216 | 7.6 ms | 214 | 7.6 ms |

  The plan adds two `sides` reads per asked edge (one unit each) plus a `character` read of the other edges at each corner; time is within run noise except the single block edge (+0.7 ms).

**Pin tests.**
- **Ported (3, now P in 81's inventory):** `feature_executive.rs::fix_edge_chain_list_orders_a_shuffled_face_loop` (as the line and arc in either ask order; a tangent path, not a face loop), `fix_edge_chain_list_closed_edges_are_separate_chains` (the cylinder rims), `fix_edge_chain_list_empty` (no asks).
- **Not ported:** the corner-creation and session overflow rows build geometry (BL9-BL16); the session-state rows have no counterpart in a pure read.

**Open questions.**
1. Knife edges at two blended edges: the pin gives no corner; here they are `Turn`. Should the plan detect them?
2. `AtSmooth` lacks the pin's run-out-of-part exclusion (decision 8).
3. BL6 ends the arc's wall rail at a `Boundary` on the smooth seam at a tangent joint, not a `Join` (decision 7). Should BL6 treat a rail that starts on a smooth edge into the neighbour run's face as joined?
4. BL7a's double-root test (BL7a Q3) would settle the line-alone case.

Checks: fmt; clippy on `scx-blend` (all targets, `-D warnings`), before and after the merge; `scx-blend`'s plan, trace and leave tests; `xtask lint`.

## BL8b as built (11-30)

BL8b is the blend face geometry: for each run of a planned chain, the round's surface, its two rails with their pcurves on the round and on the supports, and a rib at each end the plan settles. It adds `scx-blend`'s `geom` module, ported from `BL/fillet_geom/` (the surface from the blend definition, the end ribs, and the supports trimmed on the rails). It is a read of `&Brep` and a `Plan`, and returns typed values. Insertion into a `Draft` is BL8c's. Supports are analytic only: a NURBS support is BL8n's.

**API** (all reads of `&Brep`):

- `scx_blend::faces(&Brep, &Plan, chain: usize, tolerance: Length, &mut Budget, &Stop) -> Result<Vec<BlendFace>, GeomError>`: one face per run of the chain's trace, in run order.
- `BlendFace`: `edge()`, `surface() -> &Surface`, `exact() -> Option<ExactRound>` (BL3's closed form, when the face is one), `proof() -> Option<NetProof>` (the net's certificate, when it is a net), `rails() -> &[FaceRail; 2]`, `ends() -> &[FaceEnd; 2]` (the edge's start, then its end).
- `FaceRail`: `face()` (the support), `curve()` with `over()`, `on_blend() -> &Curve2` (on the round), `on_support() -> &Curve2`, `closed_form()` (whether `on_support` is `pcurve_of`'s closed form or the traced rail), `bound() -> Option<f64>` (the certified gap between `curve` and `on_support`'s lift: 0 for a closed form; the trace's bound, plus the net's for a net, otherwise).
- `Rib`: `curve()`, `over()`, `on_blend()`, `on_face() -> Option<&Curve2>` (on the end face, for a cut).
- `FaceEnd` (non-exhaustive): `Join { vertex, rib }` (the section the next face shares), `Cut { vertex, face, rib }` (the round cut by its end face), `Corner { vertex }` (BL9's or BL16's; no rib).
- `GeomError` (non-exhaustive, `Copy`, names `geom_*`): `NoChain`, `NoTrace` (an `Off` chain), `Tolerance` (not positive), `Empty { edge }` (a rail of no length) (Refused); `NeedsFitter { face }` (names row BL8n), `RibNeedsGeneral { edge, face }` (names BL7n), `Net`, `Surface`, `Orient`, `Station`, `Pcurve` (each with its cause) (Unsupported); `Exhausted`, `Stopped`.
- `scx-blend` gains `scx-nurbs-surface` as a dependency (for `ParamAxis` and the net's iso rows); the layer table allows it.

**How it builds a face.**
1. A support that `scx_ssi::general::Implicit::of` cannot read is `NeedsFitter`.
2. Each rail runs from where it leaves (the middle of the leave's certified window), else the middle of the trace's boundary bracket, else the traced end.
3. Each end is a `Join`, a `Cut` or a `Corner` (the module docs give the rule; decisions 4 and 5).
4. **The exact path.** BL3 gives `ExactRound` (a cylinder about a line, a torus about a circle). Each rail is the spine moved rigidly through the traced foot at the middle of the rail's run: a line along a line, or a coaxial circle along a circle. It is accepted only if it lies within the trace's bound plus the tolerance of the traced rail at 9 stations. `pcurve_of` gives its pcurve on the round (a failure is an error) and on the support (a failure falls back to the traced rail).
   - A join rib is the station's section: the arc from foot to foot about the centre for a circle, else the chord.
   - A cut rib is the piece of `analytic::intersect(round, end face)` whose curve both rails' ends invert onto, within four tolerances plus the trace's bound. On a circle or ellipse it takes the short arc between them. Its pcurves on the round and on the end face come from `pcurve_of`.
   - If BL3 has no closed form, or a rail fails its check, the face takes the net path.
5. **The net path.** BL3's `to_nurbs` covers the union of both rails' runs. The net's `v` is flipped where its normal disagrees with support 0's, the same rule as scx-make's rolling face. Each rail is the boundary row (`v = vmin` or `vmax`, whichever is nearer that rail's foot) with the pcurve `v = const`; on the support it takes `pcurve_of`'s closed form where it holds, else the traced rail.
   - A join rib is the net's `u` row at that `t`.
   - A cut rib is the net's end row, accepted only where the end face is a plane and `pcurve_of` puts the row on it; anything else is `RibNeedsGeneral`.

**Decisions.** Each was decided by analysis followed by an adversarial pass.

1. **One call per chain, taking the `Plan`.**
   - For: the end rules need the plan's corners and leaves, and a chain is the unit BL8c inserts.
   - Against: a caller with a bare `Run` cannot use it. The run-level work is private and could be exposed if BL9 needs it.
2. **Exact rails are built rigidly and checked against the trace; there is no new solve.**
   - For: on an `ExactRound` the rail is a rigid copy of the spine, so a closed form with a 1e-9 lift is available without a fitter. The check against the traced rail catches a support whose rail is not that copy (the slanted end face, any future surprise) and sends it to the net path.
   - Against: the check samples 9 stations and is not a proof. The closed form itself is exact, and the sample only guards the choice between the two paths.
3. **A support pcurve is the closed form first, else the traced rail with its bound recorded.**
   - For: the plane, cylinder and torus cases in the tests are all closed forms. Where none exists, the traced rail is BL6's certified curve, so its gap is known and goes in `bound()`.
   - Against: a traced rail is a fitted curve on the support, not an exact one; BL8c must carry `bound()` into the edge's tolerance.
4. **`Join` also covers a plain join where only one rail reports `Join`.** At the tangent line and arc, BL6 ends the wall rail at a `Boundary` on the smooth seam (BL8a decision 7). The plan's `Join(Plain)` decides that end.
   - For: the section at the joint is shared, and the test shows both faces' ribs coincide within 1e-4 (the trace's bracket).
   - Against: this accepts BL8a's open question 3 instead of settling it in BL6. If BL6 changes, this arm is dead code, not wrong.
5. **A `Cut` needs both rails to leave onto one face. Where the plan left the run's leaves unsettled, the end face is read from the corner:** the one face that every unblended edge at the vertex bounds, other than the supports.
   - For: the arc of the line and arc has its leaves `Unsettled` because of its seam at the start, not its end, so its far end would otherwise be a `Corner` although its end face is plain. The corner's other edges name that face exactly.
   - Against: a run whose leaves were refused at its far end (a genuine graze) gets a cut there anyway. The SSI piece must still pass through both rails' ends within four tolerances plus the trace's bound, or the cut is `RibNeedsGeneral`.
6. **Closed-form cuts only.** Anything the analytic intersector does not solve is `RibNeedsGeneral`, naming BL7n.
   - For: the plan's analytic-now/NURBS-later split (04, research 80 ruling). The block, trapezoid and line-and-arc cuts are all closed forms (a circle, an ellipse, a meridian circle).
   - Against: a torus cut by an oblique plane, or a net cut by a curved end face, is refused now.
7. **A conic's cut takes the short arc between the rails' feet.**
   - For: the rib lies between the rails on the round, which is under a half turn for a convex round of either section.
   - Against: a round sweeping more than a half turn would need the long arc; no analytic support pair gives one.
8. **A net's orientation follows scx-make's `rolling_face` rule** (the normal at one probe point agrees with support 0's).
   - For: one rule across the crate family.
   - Against: a single probe; a net folded on itself would fool it, but BL3 certifies the net first.

**Deviations from the plan.**
- The plan says "supports trimmed on the rails". BL8b returns each support's trimming curve (the rail with its pcurve) but trims no face: trimming is a `Draft` edit and belongs to BL8c.
- Decision 5's corner reading is new; the plan expects `Cut` to come from `Leave` records only.

**Tests** (`scx-blend/tests/geom.rs`, 7; every expectation from closed forms):
- `a_block_edge_round_is_a_cylinder_about_the_offset_edge`:
  - the surface is a `Cylinder`;
  - both rails are lines at distance 1 from the axis `y = 1, z = 9`, one on the top `z = 10` and one on the wall `y = 0`, running from `x = 0` to `x = 10`;
  - their support pcurves are closed-form `Line2`s with `bound() == 0`;
  - every pcurve lifts within 1e-9;
  - both ends are `Cut`s onto planes: quarter circles about the axis, meeting the rails' ends.
- `a_cylinder_rim_round_is_a_torus`: the surface is a `Torus`; the rails are full circles at radius 4, `z = 4` and radius 5, `z = 3`, both 1 from the tube's centre circle; both ends are `Join`s whose sections coincide.
- `a_slanted_end_face_cuts_the_cylinder_in_an_ellipse`: the trapezoid prism `(0,0),(10,0),(8,6),(2,6)`. Both cuts are `Ellipse`s, lying on the slanted wall and at 1 from the axis.
- `a_tangent_line_and_arc_share_their_section_and_the_arc_is_a_torus`:
  - a cylinder and then a torus about `(10, 5)`;
  - the joint ribs coincide on the plane `x = 10`;
  - the arc's far end is a meridian circle on `y = 5` (decisions 4 and 5).
- `a_conic_round_is_the_certified_net_with_its_rails_on_the_faces`: `Section::Conic(ρ = 0.5)` on the block edge.
  - `exact()` is `None` and `proof()` is `Certified` within the tolerance;
  - the rails lie on the foot lines within 1e-4, with closed-form plane pcurves;
  - the cut ribs are the net's end rows on `x = 0` and `x = 10`.
- `a_nurbs_support_is_row_bl8n`: the block's top replaced by its NURBS image gives `NeedsFitter { face: top }`, whose message names BL8n.
- `bad_reads_are_named`: `NoChain`, `Tolerance`, `Exhausted` and `Stopped`.

No difftest: the pin's `fillet_geom` builds faces into its session body and exposes no comparable value from a plan.

**Added work.**
- **For existing callers: none.** `faces` is a new function that nothing calls yet. `plan`, `trace` and `leaves` are unchanged.
- **The new call.** Measured on the BL8a bodies with a throwaway test (not committed), in release, 20 runs each, summed over every chain. BL8a's plan numbers are given for scale.

| case | geom units | geom time | BL8a plan units | BL8a plan time |
|---|---|---|---|---|
| block edge | 7 | 0.01 ms | 162 | 6.3 ms |
| block top, 4 edges | 20 | 0.02 ms | 695 | 24.4 ms |
| line + arc | 14 | 0.15-0.30 ms | 425 | 29.7 ms |
| cylinder rims | 14 | 0.33-0.63 ms | 2056 | 184 ms |
| trapezoid (overflowing cap) | 6 | 0.01 ms | 216 | 7.6 ms |
| block edge, conic ρ 0.5 (net path) | 38 | 32.4 ms | — | — |

  The units undercount: `pcurve_of` and the analytic intersector take no budget, so only the run, rail and rib steps and BL3's net are charged. The time is the real measure. The exact path costs under 1% of the plan. The net path costs about as much as the plan, almost all of it BL3's `to_nurbs`. The ranges are two runs on a loaded machine.

**Pin tests.**
- **Ported (1, now P in 81's inventory):** `fillet_geom/p4.rs::uv_curve_on_plane_is_a_line`, as the block's rail pcurves on the planes being closed-form lines that lift within 1e-9.
- **Not ported:**
  - the `fillet_geom` session, pseudo-brep, trim-installation, executive and solver-lookup rows have no counterpart in a pure read; the trim rows go to BL8c;
  - the corner, mate and int-fillet rows belong to BL9-BL15;
  - the tangent-end-rib rows belong to BL13/BL18 (a smooth end);
  - `fillet_intersector`'s skin-bound and span rows stay with BL3's net certification, which this row reuses without re-testing it.

**Open questions.**
1. General cuts: a torus cut by an oblique plane, or a net cut by a curved end face, is `RibNeedsGeneral` until BL7n's general intersector lands. Should BL8b then take any SSI piece through both rail ends?
2. Should `Plan` carry its tolerance, so that `faces` cannot be called with a different one?
3. Decision 4 accepts BL8a's open question 3 (BL6's boundary-at-the-seam). If BL6 learns to report the joined rail as a `Join`, this arm can go.
4. Decision 5 reads the end face off the corner when leaves are unsettled. Should BL8a instead record leaves per end, so that one unsettled end does not empty the other?

Checks: fmt; clippy on `scx-blend` (all targets, `-D warnings`), before and after the merge; `scx-blend`'s geom tests (7/7); `xtask lint`.

## BL8c as built (11-30)

BL8c is the blend operation: `scx_blend::blend` plans the asked edges (BL8a), reads each chain's faces (BL8b) and inserts them in one `Draft`. It adds `scx-blend`'s `insert` module, ported from `ops/blend.rs`'s `blend_impl` and `blend_on_body`. It builds constant-size circular rounds on analytic supports whose ends are plain joins or are cut by an end face. Everything else is refused by name before the draft is written, with the row that builds it.

**API.**
- `scx_blend::blend(&Brep, &[BlendAsk], &mut Cx) -> Result<Blended, InsertError>`.
- `Blended { done: Done<NoItems>, made: Vec<MadeFace> }`: the body, its `Changes` and `Report` (work = the plan's and faces' budget), and each face made.
- `MadeFace`: `face()`, `edge()` (the edge it rounds), `chain()`, `ask()`, `blend() -> &Blend` (the definition: supports, `Size`, `Section`).
- `InsertError` (non-exhaustive, names `blend_*`, `row() -> Option<&str>`):
  - Refused: `OtherDocument`.
  - Unsupported: `Section { ask }` (BL17), `Overflow` (BL16), `Corner { vertex, kind }` (BL9; BL10 for an end that runs out or meets a smooth edge; BL12 for a cliff join), `Crowded { vertex }` (an end vertex of more than three edges, BL9), `Unbounded { edge, face }` (a support pcurve with no certified bound).
  - The inner kind and name: `Plan(PlanError)`, `Geom { chain, cause: GeomError }` (`NeedsFitter` names BL8n, `RibNeedsGeneral` BL7n).
  - Defect: `Trim`, `Rib`, `Loop`, `Side`, `Finish`, `Full`, `Lineage`. `Exhausted`, `Stopped`.
- `scx_brep::pcurve::shifted` is now `pub` (it was `pub(crate)`): the whole-period move of a pcurve of any kind, which the face loops need on the cylinder and torus.
- `scx-blend` gains dev-dependencies `scx-check` and `scx-mass`; `scx-difftest` gains `scx-blend`.

**How it inserts.** The module docs give the steps: rails as edges replacing the old edge's use in each support (same sense, the rail's support pcurve), the corner's other edges re-ended at the nearest new vertex on one of their faces with their interval trimmed, join ribs shared, cut ribs inserted where the trimmed edges leave a gap in the end face's loop, the new face's loop counter-clockwise in uv on support 0's sides, pcurves moved by whole periods to close each loop, and the old edges and vertices removed. `Draft::finish` then checks the body.

**Decisions.** Each was decided by analysis followed by an adversarial pass.

1. **`Blended { done, made }` stands in for `Made<BlendFace>`.**
   - For: `Made<T>` in scx-make is a body plus named faces of a fixed shape (`BlockFaces`); a blend makes a variable list, and the op convention (`Done`, its `Changes` and `Report`) already carries the body. `made` is the face log as data, with the edge, ask and definition the pin's log lacked.
   - Against: a second "made" shape in the family. If BL18 wants `Made<Vec<MadeFace>>`, it is a rename.
2. **The definition is stored on the face only where the face is a net.** A net face's surface is BL3's `Definition::Blend`; an exact round stays a plain `Cylinder` or `Torus`, and its `Blend` is returned in `MadeFace`.
   - For: an analytic surface is the exact geometry, and downstream code (mass, SSI, STEP) reads it at full speed. Storing it as a `Definition::Blend` would hide the cylinder behind a procedural face.
   - Against: a later reblend (BL19, BL27, OF6) cannot find an exact round's size on the body alone; it needs the caller's `MadeFace` or a face attribute store. Open question 1.
3. **Refusals name the precise row, not only BL9 or BL16.** `CornerKind::End(RunsOut | AtSmooth)` → BL10, `Join(Cliff)` → BL12, other sections → BL17, NURBS → BL8n, general ribs → BL7n.
   - For: each refusal tells the caller which row lifts it, as BL8b's `NeedsFitter` does.
   - Against: the row map in `row()` must follow the plan when rows are renumbered.
4. **`Overflow::Unsettled` is accepted when the faces settle the end.** The line and arc's arc run is `Unsettled` (its seam at the start, BL8b decision 5), but its far end is a plain cut. An `Unsettled` run whose end BL8b leaves a `Corner` is refused as `Overflow` (BL16); `Leaves` and `Off` are always refused.
   - For: the tangent chain test (the brief's) needs it, and the overflow test (a 12 mm round on a 10 mm block, `Off`) shows a real overflow is still refused.
   - Against: it trusts BL8b's corner reading; a graze that BL8b cuts anyway would be built. `finish` and the tests' check catch a wrong loop, not a missed overflow.
5. **The four top edges of a block are refused (`Corner` `Turn`, BL9).** This design does not build corners: a turn needs the corner patch (BL9's mitre or setback).
6. **New vertices are merged by position within `reach` (4 tolerances plus the runs' largest bound), keyed per old vertex.**
   - For: two rails, or a rail and a rib, that end at one point of one corner share a vertex without a topological search; keying by the old vertex stops a merge across corners.
   - Against: a round whose rails pass within `reach` of each other at one corner would merge wrongly. Such a round is under 4 tolerances wide, far below any size the plan accepts.
7. **The corner's other edges keep their pcurves and only trim their interval.**
   - For: a pcurve shares its edge's parameter, so trimming the interval is exact. No refit, no new error.
   - Against: an edge whose new end is not on its curve within `reach` is a `Trim` defect rather than a refit. None occurs on analytic supports, where the rail's end lies on the edge exactly.
8. **The support pcurve's bound is recorded as a Krawczyk certificate when it exceeds the tolerance.** BL8b's `bound()` is a certified gap: 0 for a closed form, the trace's bound otherwise. A bound within tolerance records nothing.
   - For: the finish check reads the record's accuracy, and the claim says where it came from.
   - Against: none found. An uncertified bound is refused (`Unbounded`) rather than guessed.
9. **The front takes `&mut Cx`, with no `BlendOptions`.** It follows the scx-local fronts' convention. Options (corner fill, overflow order) come with BL9 and BL16, which have choices to make.

**Deviations from the plan.**
- Decision 1's `Blended` for `Made<BlendFace>`.
- `scx_brep::pcurve::shifted` made public (a one-word change in scx-brep).

**Tests** (`scx-blend/tests/insert.rs`, 12; every expectation from closed forms; every body passes `scx_check::check` as a `Solid` and `contract`):
- `a_block_edge_round_takes_the_corner_section_and_adds_a_cylinder`: r = 0.5, 2, 4.5 on the 10 mm block. Volume `1000 - (1 - π/4) r² 10` to 1e-9; 7 faces; the made face is a `Cylinder`; `MadeFace` records the edge, chain, ask and `Section::Circle`; the old edge is gone.
- `a_concave_edge_round_adds_the_corner_section`: the inside edge of an L prism, r = 1.5. Volume `300 + (1 - π/4) r² 4`; one face more; a `Cylinder`.
- `two_parallel_block_edges_round_in_one_draft`: two chains, volume `1000 - 2 (1 - π/4) 4 · 10`, 8 faces.
- `a_cylinder_rim_round_is_a_torus_taking_the_swept_section`: r = 0.5, 1, 2 on the R 5, h 4 cylinder. Volume `100π - 2π((R - r)(1 - π/4) r² + r³/6)` (Pappus); 4 faces; a `Torus`.
- `a_tangent_line_and_arc_round_as_one_chain_of_two_faces`: one chain, a `Cylinder` and a `Torus`, volume `V - (1 - π/4) r² 10 - (π/2)((5 - r)(1 - π/4) r² + r³/6)`.
- Refusals by name: `the_four_top_edges_of_a_block_turn_at_corners_row_bl9`, `unequal_sizes_at_a_join_are_row_bl9`, `other_sections_are_row_bl17`, `a_body_of_another_document_is_refused`, `plan_refusals_pass_through_by_name`, `a_round_too_wide_for_its_faces_overflows_row_bl16`, `the_error_names_are_stable` (`NeedsFitter` → BL8n, `Stopped` → Cancelled).

**Difftest** (`t_slice7`): `blend-box-edge-solid` had only the pin's side; it now runs `scx_blend::blend` too. Both match the closed-form volume `480 - 40 (1 - π/4)`, and scx's body passes the contract with 7 faces. `blend-cylinder-rim-solid` is new and scx-only (closed-form volume, 4 faces, contract); the pin's rim round is not set up there. Their work rows are blessed into `slice_work.txt`.

**Added work.**
- **For existing callers: none.** `blend` is new and nothing calls it. `pcurve::shifted` changed only its visibility.
- **The new call.** A throwaway timer (not committed), 200 runs each in the test profile (optimised), against `plan` plus `faces` alone on the same body:

| case | plan + faces | blend | insertion adds |
|---|---|---|---|
| block edge, r 2 | 6.5 ms | 8.4 ms | ~1.9 ms |
| cylinder rim, r 1 | 190 ms | 192 ms | ~1.8 ms (1%) |
| line + arc, r 1 | 52.7 ms | 49.8 ms | within noise |

  The insertion is about 2 ms. The plan (BL8a's trace) dominates everything but the block. The machine was loaded (load 9-12), so the line and arc's difference is noise.

**Pin tests.** None ported: `ops/blend.rs`'s tests drive the kernel session; their outcomes are covered by the closed-form tests above and the `t_slice7` entry.

**Open questions.**
1. Exact rounds return their definition in `MadeFace` only (decision 2). Should the body carry a face attribute store, so that reblend and offset (BL19, BL27, OF6) find a cylinder's size without the caller?
2. Decision 4 trusts BL8b's corner reading for unsettled runs. BL8b's open question 4 (leaves per end) would let BL8c refuse by the plan alone.
3. `blend` builds one chain at a time in one draft. Chains that share a vertex (corners) are refused today; BL9 must decide whether a corner is built inside a chain's insertion or after all chains.

Checks: fmt; clippy on `scx-blend` and `scx-brep` (all targets, `-D warnings`), before and after the merge; `scx-blend`'s insert tests (12/12); `xtask lint`; `t_slice7` difftest.

## BL9 as built (11-30)

Corner step 1 of `scx-blend` (`corner.rs`, with the insertion in `insert.rs`): a total `classify` routing every planned corner, the closed-form plane corners built, and the Setback interface's distances in closed form.

**Routes** (`classify(body, plan, asks, corner, opts) -> CornerRoute`, an exhaustive match on `CornerKind` with no refusing arm):

| plan's kind | route |
|---|---|
| `End(OnEndFace)` at a vertex of three edges | `Built(End(OnEndFace))`; more edges: `ViaSetback { Crowded }` |
| `End(RunsOut \| AtSmooth)` | `Unsupported { row: "BL10" }` |
| `Join(Plain)` | `Built(Join(Plain))` |
| `Join(Unequal)` | `ViaSetback { UnequalSizes }` |
| `Join(Cliff)` | `Unsupported { row: "BL12" }` |
| `Turn` | `Built(Turn(Mitre))` when the closed form holds, else `ViaSetback` with why |
| `Meet { bend: Some }`, 3 edges | `Built(Ball)` when the closed form holds, else `ViaSetback` with why |
| `Meet { bend: Some }`, more edges | `ViaSetback { Setback, Crowded }` |
| `Mixed`, `Meet { bend: None }` | `ViaSetback { MixedConvexity, fallback: ConcaveFirst { concave, convex } }` |

The closed form's conditions are checked in this order, and the first that fails names the why: no asked setback at the corner (`AskedSetback`); equal sizes, to 1e-12 relative (`UnequalSizes`); every round a line edge between two planes (`NotPlanar`); one sharp edge for a turn, none for a ball (`Crowded`). `blend_with` refuses a `ViaSetback` corner as `InsertError::ViaSetback` (row `BL14d`, name `blend_via_setback`), and an `Unsupported` one as `InsertError::Corner` with its row. `blend` is `blend_with` with `BlendOptions::default()`.

**Built corners.**
- **Mitre.** Two equal cylinders whose axes meet at `M` meet on the plane through `M` with normal `normalize(u_a - u_b)` (`u` each axis toward the corner), in an ellipse centred at `M` with semi-axes `r / |u_a · n|` (in the plane's direction `j` of `u_a`) and `r`. Each rail is trimmed where it crosses the plane; the rib is the ellipse's short arc between the two rail ends, shared by both faces (`FaceEnd::Rounded`).
- **Ball.** The centre `C` is the least-squares meeting point of the three axes, refused (`AxesApart`) when its gap passes the reach. Each round is trimmed at the plane through `C` normal to its axis; its rib is the circle of radius `r` about `C` there. The sphere of radius `r` about `C` is the fourth face, bounded by the three ribs end to start, its sides those of the round it meets compared by normal at a rib's middle. This is the zero-setback case of the vertex blend: the three section planes meet in one point and the hole closes on one sphere.
- Both are solved after every chain's faces are read, and every face goes into one `Draft` (04, BL8c Q3). Each rail's pcurves are recomputed by `pcurve_of` after the trim (closed forms on planes and cylinders), and each rib's pcurves by `pcurve_of` on the cylinder and the sphere. Each corner solve charges one budget unit.

**Setbacks** (`setbacks(body, plan, asks, corner, opts) -> Vec<EdgeSetback>`): for each round at a corner of line edges between planes, the rail lies `rail_i = r_i cot(φ/2)` into each face (`φ` the angle between the two faces' in-face perpendiculars; a sharp edge's rail is 0). On a face between round `i` and edge `j` at angle `θ`, `i`'s section clears `j`'s rail at `(rail_j + rail_i cos θ) / sin θ` along `i`; `least` is the largest over its two faces. `default = max(1.5 r, least + r/4)`; `chosen` is the asked override (`BlendOptions::setbacks`, per edge, at one vertex or all), refused below `least` as `SetbackError::TooShort`; `section` gives the two points on the faces where the round is cut, `v + d·chosen + rail·w`. Non-line edges and non-plane faces are `SetbackError::NotLine` and `NotPlanar` (`Unsupported`, for BL14d).

**Decisions** (proposed coordinator rulings):
1. **Route by name, refuse in the front.** `classify` never refuses; `blend_with` refuses what is not built. For: one place decides what builds what, and every corner's route is testable without a body edit; BL10, BL12 and BL14d replace a route's target without touching the match. Against: two enums (`CornerKind`, `CornerEvent`) say nearly the same thing. Adversarial check: could `CornerEvent` be `CornerKind`? No: `Turn` becomes `Turn(Mitre)` here and later other turns (unequal mitre, setback turn), and `Meet` splits into `Ball` and `Setback`, which the plan cannot read without radii and options.
2. **The mitre and ball are built only for equal plane rounds on line edges.** For: these are exact closed forms (Várady and Rockwood 1997 treat the equal-radius ball as the degenerate setback vertex blend; Hoschek-Lasser's blending chapter the rolling ball's bisector intersection of equal cylinders), checked against closed-form volumes. Against: an equal torus-torus turn or a ball on curved supports also has an analytic answer in special cases. They go to the vertex blend until a closed form is shown; the conditions are named (`NotPlanar`), so they are findable.
3. **Setbacks in closed form from the faces, with the default `max(1.5 r, least + r/4)`.** For: BL21 measured 1.5 r as the app's default at all 11 setback corners; the least guards the case 1.5 r does not clear (unequal radii: the small round's section must pass the large round's rail). Against: the pin's `blend_setback` reads its distances off traced rails; ours needs plane faces. Pin formulas were read as reference, the least was derived here.
4. **Concave-first as a named fallback, not executed.** `Fallback::ConcaveFirst { concave, convex }` carries the order: the concave rounds first, the convex ones then run onto their faces. For: the vertex blend (BL14d) is the only consumer and executes it; naming it now fixes the interface. Against: nothing builds it yet, so a mixed corner is still refused.
5. **An asked setback forces the vertex blend.** For: the user asked for a distance only a setback hole honours; a ball ignoring it would be wrong. Against: an asked setback equal to zero could mean "ball"; none can be asked below the least, which is positive, so the case does not arise.
6. **No attribute store** (04): the corner's records are the route and `EdgeSetback`, returned as data.

**Sources.** Várady and Rockwood, "Geometric construction for setback vertex blending" (Computer-Aided Design, 1997): the setback, the hole bounded by section curves and face curves, and the equal-radius ball as its degenerate case. Hoschek and Lasser, *Fundamentals of Computer Aided Geometric Design*, the blending chapter: rolling-ball corners and bisector intersections. springrep (permissive code only): nothing ported; its corner handling is not exact. The pin's fillet executive as reference: `blend_corner.rs` `exact_mitre_curve` (the ellipse frame: the same construction, re-derived here), `blend_setback.rs` default formulas (the 1.5 r default, matched against BL21), `fillet_classification` (nothing to port: its switch is `classify`'s match).

**Tests** (`scx-blend/tests/corner.rs`, 9; every built body passes `scx_check::check` as a `Solid` and its contract, volumes to 1e-9 against closed forms):
- `three_equal_rounds_at_a_block_corner_meet_on_a_sphere_octant` (r 0.5, 1, 2.5): `1000 - r³(1 - π/6) - 3(1 - π/4)r²(10 - r)`, 10 faces, one sphere of radius r about `(10 - r)³`.
- `every_edge_of_a_block_rounds_to_eight_balls` (r 1.5): `1000 - 8r³(1 - π/6) - 12(1 - π/4)r²(10 - 2r)`, 26 faces, 8 spheres.
- `a_turn_of_two_block_edges_is_a_mitre_on_the_bisector_plane` (r 0.5, 1, 3): `1000 - 2((1 - π/4)r²10 - r³(5/6 - π/4))`, one ellipse rib with both ends on `x = y`.
- `a_mitre_at_a_120_degree_turn_on_a_prism` (r 0.5, 1): each round short by `(cot(α/2) + cot β) r³(5/6 - π/4)` at its ends.
- `three_equal_rounds_at_a_prism_corner_meet_on_a_ball_equidistant_from_its_planes`: the plane-only corner of 120°, 90°, 90°; the sphere's centre r from all three planes.
- `unequal_rounds_at_a_corner_go_to_the_vertex_blend_with_closed_form_setbacks` (r 1, 2, 3): route `ViaSetback { Ball, UnequalSizes }`; least 3, 3, 2 and default 3.25, 3.5, 4.5; x's section at `(6.75, 9, 10)` and `(6.75, 10, 9)`; `blend` refuses with row `BL14d`.
- `an_asked_setback_is_honoured_and_one_under_the_least_refused`: an asked 2 is chosen and routes `AskedSetback`; 0.5 is `TooShort { least 1 }`; one asked at the edge's other vertex leaves the ball.
- `every_corner_gets_a_route`: every corner of five ask sets on the block.
- `a_mixed_corner_names_concave_first`: an L prism's inside edge and a top edge; the concave edge first.

**Deliberately changed tests** (`tests/insert.rs`): `the_four_top_edges_of_a_block_turn_at_corners_row_bl9` proved the turn was refused; it is now `the_four_top_edges_of_a_block_turn_in_four_mitres` (volume `1000 - 4((1 - π/4)10 - 2(5/6 - π/4))`, 10 faces). `unequal_sizes_at_a_join_are_row_bl9` proved an unequal join was refused as `Corner`; it is now `unequal_sizes_at_a_join_go_to_the_vertex_blend` (`ViaSetback`, row `BL14d`). Both changes are on purpose: the behaviour they pinned is what this row replaces.

**Added work.** A throwaway timer (not committed), 300 runs each in the test profile on the 10 mm block at r 1, against `plan` plus `faces` alone in the same process, on the branch base and on BL9:

| case | base: plan + faces | base: blend | BL9: plan + faces | BL9: blend |
|---|---|---|---|---|
| one edge | 7.10 ms | 7.15 ms | 7.24 ms | 7.25 ms |
| two parallel edges | 14.5 ms | 14.3 ms | 14.5 ms | 14.6 ms |
| mitre (two edges) | 14.5 ms | refused | 14.5 ms | 14.7 ms |
| ball (three edges) | 21.8 ms | refused | 22.0 ms | 22.0 ms |

- **For existing callers:** none measurable. A blend without corners adds one `classify` per corner (a match and, for an end, a count of the vertex's edges) and the reach computed once instead of per chain.
- **The new corners:** the mitre and ball solves add under 0.2 ms over plan and faces, within the noise of a loaded machine (load 7-28). The plan (BL8a's trace) dominates every case. A first pair of runs without the control showed BL9 up to 3x slower on one edge; with `plan` + `faces` timed in the same process as a control, the control moved with it (all 12 edges: 92 ms on the base, 152 ms on BL9 for the same unchanged code), so it was the machine's load.

**Open.**
1. Executing `Fallback::ConcaveFirst`, and the vertex blend's fill itself (BL14d) from `EdgeSetback`.
2. Unequal mitres (a turn of two radii) and turns or balls on curved supports.
3. BL21's holes have 9 edges at three-edge corners; `EdgeSetback` gives the N sections and their 2N ends on the faces. BL14d must say whether the other 3 are the trimmed sharp edges' pieces or rail stubs.
4. `fillet_executive_p3`'s N x N corners re-bless when BL14d's runner path lands (BL21).

## BL17 as built (11-30)

A clean first sub-step of row BL17: chords and chamfers, and the chord width. `Size::Law`, Smooth and Conic sections in `blend` are Open below.

**Built.**
- `scx_blend::Size` (`Radius`, `ChordWidth`, `Chamfer`) and `scx_blend::Chamfer` (`Equal`, `Distances { first, second, along }`, `DistanceAngle { distance, angle, along }`). These are the ask's sizes, and `BlendAsk.size` is now this type (API change; the callers' literals become `Size::Radius(..)`). `Size::at_wedge` turns an ask's size into the definition's size at an edge, with typed `SizeError` causes (`size_not_positive`, `size_angle_out_of_range`, `size_no_wedge`, `size_angle_too_large`, `size_folds`, `size_not_along`, `size_chamfer_needs_chord`), surfaced as `TraceError::Size`.
- `scx_surface::blend::Size::Offsets([Length; 2])` is a chord whose centre stands off support 1 by `r1` and support 2 by `r2`. The station solves it, `exact()` gives the plane between planes, `to_nurbs` nets it, and the record writes it under `SizeTag::Offsets = 2` (round-trip test). Any other section is refused (`BlendError::OffsetsNeedChord`), and so is `offset` (`NoIdentity`).
- The formulas, with the wedge angle `a` between the supports: setbacks `d1 = (r2 + r1 cos a)/sin a` and `d2 = (r1 + r2 cos a)/sin a`, inverted to give the offsets. A distance and angle give `d2 = d sin θ / sin(a+θ)`, and need `a + θ < π`. An equal chamfer is a ball's chord of radius `d tan(a/2)`. A chord width `w` gives `d = w / (2 sin(a/2))`.
- `blend` inserts `Section::Chord` with every size above. Corners whose edges are not all circular ball rounds route to `Unsupported { row: "BL17" }`. Conic and Smooth are still refused by name.

**Decisions** (proposed rulings).
1. *The definition keeps offsets, not setbacks.* For: the station's system stays the ball's with two radii; between planes this is exact and the setbacks hold all along; it adds one tag and needs no new solver. Against: on curved supports the setbacks drift as the wedge changes, whereas a chamfer of held setbacks is a different surface. Adversarial check: a user asks for a 2 mm chamfer on a cylinder rim and gets 2 mm at the middle only. This is acceptable for analytic supports at this step, because every blended edge's wedge is constant between planes and the cylinder rim's wedge is constant too. Edges with a varying wedge are Open (held setbacks).
2. *The wedge is read once, at the edge's middle.* This matches the pin's `chamfer_side::wedge_at_middle`. For: it is cheap and exact wherever the wedge is constant. Against: a varying wedge would need the pin's certified `widest_wedge_bound` to prove the chamfer never folds. Open, together with decision 1.
3. *Corners of chords and chamfers are `Unsupported` by row BL17.* For: no ball or mitre closed form exists for unequal offsets, and the refusal is honest. Against: an equal chord's mitre is the plane cut of the equal round's mitre, which could be built now. Left to BL15 (chamfer corners), which owns Mitre and Facet.
4. *A rail's span is judged inside the Krawczyk uniqueness region, not the tight root* (bug fix, `scx-surface` rail and station). Unequal-offset chords on a 60° prism failed with a spurious `RailError::Branch`. The tight root K∩Y in a component that does not move can be narrower than a station's own proved box. Containment in Y, where the root is proved unique, is what soundness needs. For: it is sound and removes false branch refusals. Against: Y is wider, so a true branch switch inside Y would be missed. Adversarial check: Y holds exactly one root by the Krawczyk test, so two stations inside Y are on the same branch.

**Work counts** (throwaway `eprintln!` counters, not committed; the scx-blend, scx-surface and scx-make blend, rail, fillet and sheet tests, 170 tests):

| change | rail_span calls | Branch refusals | tests |
|---|---|---|---|
| root test (before) | 8016 | 1 | 169 pass, 1 fail |
| region test (after) | 8017 | 0 | 170 pass |

The one extra span is the prism test, which now finishes. Existing traces do the same work. `at_wedge` costs one call per traced edge: a handful of trigonometric calls, which cannot be measured against the trace.

**Tests.** `crates/scx-blend/tests/size.rs` (7 tests): a ball's chord equals the equal chamfer of `r cot(a/2)`; two distances land on their faces and swap with the face named; a distance and an angle land where the triangle puts them, with the angle read back from the feet; a chord width gives equal setbacks; the fold, too-wide angle, off-edge face, non-chord and non-positive cases are refused by name; corners of chords are row BL17 and a conic is refused; the wedge conversion inverts the setbacks. `scx-surface` has 2 more blend tests (two offsets chamfer a wedge at the trigonometric setbacks; offsets refuse a round section). `scx-record` has 1 more (an offsets chamfer round-trips). No tests were removed or weakened.

**Sources.** The pin: `blend/chamfer_side.rs` (wedge at the middle, the certified widest-wedge bound) and `fillet_custom_solver.rs` (the law trace, read for the Open part). The formulas are plane trigonometry (the two right triangles, and the law of sines). Hoschek-Lasser's blending chapter covers chords across a rolling ball's feet. The public chamfer definitions of Parasolid, ACIS and OCCT (two distances, or a distance and an angle, measured from a named face) set the ask's shape, from their docs only. The permissive kernels (truck, Fornjot) have no chamfer of this kind to compare against.

**Difftest.** The pin's comparable function is `wedge_at_middle`, which reads a `&mut Brep` the difftest facade does not build here. Our wedge is internal to `trace`, so no entry was added. The `t_slice7` and `t_kraw` groups were rerun because the rail and station code changed.

**Open.**
1. `Size::Law` traced as in `fillet_custom_solver`, with a certified room bound.
2. Smooth and Conic sections in `blend` on straight runs (BL2 and BL5 have the sections), and the test that a Smooth round on a straight run has contact order n+1.
3. Held setbacks on edges whose wedge varies, using a certified widest-wedge bound for the fold check.
4. Mitre and ball corners of chords and chamfers (BL15).
5. `scx_blend::setbacks` still returns `SetbackError::NoSize` for an edge whose size is not a ball's radius.

## BL16 as built (11-30)

BL16 builds the blend overflow in its own module, `scx-blend/src/overflow.rs`. `blend_with` calls `plan_overflow` once after the corners are routed, and builds what it returns in the same `Draft` as every other round. There is no copy, no second pass, no `overflow_first` and no flag. Where a rail runs off its face, the round is built across. Shapes not built yet are refused by name before the draft is written; nothing is refused merely for overflowing.

**API.**
- `plan_overflow(body: &Brep, plan: &Plan, asks: &[BlendAsk], tol: f64, res: Resolution, budget, stop) -> Result<OverflowPlan, InsertError>`.
  - It is a `&Brep` read and charges 1 per `Overflow::Off`.
  - An overflow it cannot build is `InsertError::Unrolled { overflow: Box<Overflow>, why: RollWhy }`, with kind `Unsupported`, name `blend_unrolled` and row `BL16`.
- `OverflowPlan::{rolls, roll(chain)}`. Each `Roll` exposes `chain`, `edge`, `off` (the face consumed), `onto` (the face across), `blend` (the definition kept) and `face` (the `BlendFace` built).
- `RollWhy` is `#[non_exhaustive]`. Its variants are `Partway`, `Chain`, `NotPlane`, `NotLine`, `NotStrip`, `Crowded`, `NoCrossing`, `Blocked`, `Interacts`, `NotExact` and `Section`. `Section` covers BL17's chords, chamfers and chord widths, which do not roll yet.
- The edits to `insert.rs` are small:
  - `refuse_corners` stops refusing overflows.
  - A rolled chain's faces come from its `Roll`.
  - `Insert` clears the consumed strip first and sweeps its edges last.
  - `replace_use` takes the sense of the face across.
  - `reend` keys on the vertex it re-ends.
  - `InsertError::Overflow` stays for `Unsettled` ends, which `refuse_ends` still refuses.

**Construction.** The round keeps its definition: the same supports, size and circular section, continued past their edges. The face F_off that the rail leaves is consumed, and the face across F3 is trimmed (convex edge) or run on (concave edge) to where the round's cylinder crosses it.
- The cylinder's axis is the ball's centre line: the lift `αn0 + βn1`, with `α = r(σ0 − gσ1)/(1−g²)`, `β = r(σ1 − gσ0)/(1−g²)` and `g = n0·n1`.
- The crossing with plane 3 is the closed form `B ± w √(r² − h²)`, where `h = (A − q3)·n3`, `B = A − h n3` and `w = du × n3`. The root kept lies on the ball's arc between its feet, which means both arc coefficients are ≥ 0.
- The rail ends are line ∩ end plane. The ribs are `analytic::intersect` of the cylinder with each end plane, as in `geom.rs`'s round cut.
- `blend.exact()` must give a cylinder whose axis and radius match the construction, so `MadeFace::blend` is the definition the face is.
- Built scope:
  - an `Overflow::Off` chain of one line edge between planes;
  - F_off is a four-edge strip `[E, s0, E2, s1]` with E2 along E;
  - E's ends meet plane end faces at three-edge vertices.

**Decisions** (proposed coordinator rulings):
1. **One overflow behaviour: keep the section and trim the face across (the pin's cliff overflow, with its flag retired).**
   - For:
     - The round stays analytic and its definition stays the face's.
     - Convex and concave are one topology.
     - The crossing is a closed form with no marching.
     - Vida, Martin and Várady's blending survey and Hoschek and Lasser's blending chapter treat the constant-section round continued across a neighbour as the base case. Parasolid's documentation describes overflow options that keep the cross-section as distinct from the roll along a cliff edge.
   - Against: where the user wants the ball rolled along E2 (a smooth cliff-edge roll), the result has a sharp edge at the crossing instead. That needs a new definition (a pipe about E2) and is Open.
2. **`plan_overflow(&Brep, &Plan, …)`, not 80 §6's `(&Trace, &Brep)`.**
   - For: an `Off` chain has no trace (the rail starts outside), so a trace argument cannot carry it. The plan already holds both the `Leave` records and the `Off` overflows.
   - Against: the signature differs from the plan text, and a caller could pass a plan from another body. The plan is built from the same `&Brep` inside `blend_with`, and every face id is re-read from the body and refused if absent.
   - Adversarial check: could a `Leaves` overflow need the trace runs themselves? Yes, for `Partway`. Its runs are reachable through `plan.chains()` without changing the signature.
3. **Refuse by named shape before writing, not by trying and rolling back.**
   - For: the draft is never half-written. Each refusal says which face or edge blocks it.
   - Against: the checks are conservative:
     - a convex-quad clearance test (Cyrus-Beck clipping of every other line edge against the changed quads on F1, F3 and each end face);
     - lies-on checks for each new end;
     - `Interacts` when another chain touches the strip.

     Some bodies a general trimmer would build are refused.
   - Adversarial check: a refusal is never a wrong body. The 12 mm round on the 10 mm block, which overflows both faces, is refused as `Blocked`, not built wrongly.
4. **A 12 mm round on a 10 mm cube is now `Unrolled { why: Blocked }`, not `Overflow`.**
   - For: the round is planned and only the both-sides case is refused.
   - Against: the error name changes, from `blend_overflow` to `blend_unrolled`. The row (BL16) and the kind (Unsupported) are unchanged.

**Tests** (`tests/overflow.rs`, 4; every built body passes `scx_check::check` as a `Solid` and its contract, and volumes and areas match closed forms to 1e-9):
- `a_round_wider_than_the_front_face_rolls_onto_the_bottom`: a 10×10×3 block with its top front edge rounded at r 4.
  - Volume `300 − 10A`, where `A = 12 − (4π − √15/2 − 8 asin(1/4))`.
  - Area `60 + 30 + 10(6 + √15) + 2(30 − A) + 40 acos(1/4)`.
  - 6 faces and one cylinder face, whose definition is the cylinder of radius 4 about `(y, z) = (4, −1)`.
  - The crossing vertices are at `y = 4 − √15` on the bottom.
- `a_concave_round_taller_than_its_wall_runs_the_top_on`: a step whose 2 mm wall is under an r 4 round.
  - Volume `340 + 4(8 − 8π/3 + 2√3)`.
  - 8 faces.
  - The top runs on to `x = 4 − √12`.
- `a_round_too_wide_for_both_its_faces_is_refused_by_name`: `Unrolled { Off, Blocked }`, `blend_unrolled`, row BL16.
- `a_rail_leaving_partway_is_refused_as_partway`: `Unrolled { Leaves, Partway }`.

**Deliberately changed test** (`tests/insert.rs`): `a_round_too_wide_for_its_faces_overflows_row_bl16` proved that the 12 mm round was refused as `Overflow`. It is now `a_round_too_wide_for_both_its_faces_is_unrolled_row_bl16`, which asserts `Unrolled`, `blend_unrolled`, row BL16 and kind Unsupported. Nothing is weakened: the refusal now names its reason.

**Added work.** I timed this with a throwaway timer that is not committed. Each case ran 5 × 300 times in the test profile on server-class hardware at load 15-29, and the table gives the best of the 5. Each run times `blend` against `plan` + `faces` (chain 0) in the same process, on the branch base (BL9) and on BL16:

| case | base: plan + faces | base: blend | BL16: plan + faces | BL16: blend |
|---|---|---|---|---|
| 10 mm block, r 2 (no overflow) | 7.25 ms | 7.45 ms | 7.09 ms | 7.13 ms |
| 10×10×3 block, r 2.9 (no overflow) | 7.24 ms | 9.31 ms* | 6.87 ms | 6.90 ms |
| 10×10×3 block, r 4 (overflow) | 30 µs | refused, 30 µs | 29 µs | built, 67 µs |

\* This run hit a load spike (load 29). Its own control is 7.24 ms.

- **For existing callers:** none measurable. With no overflow, the added work is a scan of `plan.overflows()` (empty), plus the `removes`/`replaced` lookups and `clear`/`sweep` over an empty roll list. The gap between `blend` and its control stays within 0.05-0.2 ms on both sides.
- **The overflow itself:** the roll costs about 38 µs over the plan: the closed forms, the clearance checks, two end-plane cuts and the draft edits. A rolled `Off` chain has no trace, so its whole blend takes 67 µs, against about 7 ms for an ordinary round.

**Sources.**
- Vida, Martin and Várady, "A survey of blending methods that use parametric surfaces" (Computer-Aided Design 26(5), 1994).
- Hoschek and Lasser, *Fundamentals of Computer Aided Geometric Design*, the blending chapter.
- Parasolid's public documentation on blend overflow.
- The pin's `overflow` and `cliff_overflow` modules, as reference and as the record of lessons.

No pin numbers are used as expectations.

**Open.**
1. `Overflow::Leaves`, where a rail leaves partway (`RollWhy::Partway`). The face across must be cut at the leave point, and the round split into a kept piece and a rolled piece.
2. `Unsettled` ends still refused by `refuse_ends` (`InsertError::Overflow`).
3. Both rails off (`Blocked`), chains of several edges (`Chain`), curved strips and curved supports. The NURBS cases follow BL7n.
6. Overflow of BL17's chords, chamfers and chord widths (`RollWhy::Section`). The crossing is a plane, not a cylinder, so the construction carries over.
4. The cliff-edge roll along E2 (a pipe about the far edge), as a user option. It needs a new definition and a row.
5. Overflow at a corner (an `Off` chain meeting another round) is refused as `Interacts`. BL12 and BL15 take it.
## OF2 brep half as built (11-30)

Row OF2's face step, crate `scx-offset` (the surface half, `Surface::offset`, merged earlier). Each asked face's surface is offset by its own distance, by kind; edges, neighbours and joins are left to OF3a.

**API.**
- `offset_surfaces(body: &Brep, asks: &[(FaceId, Length)], aim, &mut Budget, &Stop) -> Result<Vec<FaceOffset>, OffsetFacesError>`: one `FaceOffset { face, distance, along, offset }` per ask, in order.
- `offset_surface(&Surface, Length, over: Option<Extent2d>, aim, &mut Budget, &Stop) -> Result<SurfaceOffset, OffsetSurfaceError>`: the same step for one surface, `over` its box in uv.
- `SurfaceOffset { surface, map: UvMap, route: Route }`: `map` takes the source's uv to the offset's, so a source pcurve is an offset pcurve under it. `Route` is `Unmoved | Closed | Identity | Defined`.
- `OffsetSurfaceError { NotFinite, Collapses { part: Part, radius, at }, Spindle, NoBox, Stopped, Surface(OffsetError) }`. `Part` is `Radius | Tube | Apex | Round | Fold { at }`. `radius` is the size the offset would have and `at` the signed distance where it reaches zero.
- `OffsetFacesError { NoFace, Repeated, Interior, Face { face, cause }, Stopped }`. Every error has `kind()` and `name()`.
- `scx_surface::UvMap::shifting(du, dv)`: a new public constructor, used for a re-placed cone.

**Routes.**

| surface | offset | route |
|---|---|---|
| any, by zero | itself, no budget | `Unmoved` |
| plane, cylinder, sphere, torus | OF2a's closed form | `Closed` |
| cone | OF2a's closed form, the face's least radius checked against the new apex; re-placed at the face's wide end when the kind cannot hold its frame | `Closed` |
| circle or chord round, analytic supports, rigid placement | OF1's round of the offset supports, its net built again | `Identity` |
| NURBS, other procedurals, other blends; a spindle torus offset | `Definition::Offset` (PK2) over the face's box | `Defined` |

**Decisions.**
1. **The step is `offset_surfaces`, not `offset_faces`.** §6c.4's `offset_faces(b, faces, Join, ..) -> Done` makes a body, and joins belong to OF3a. This step makes surfaces only, so it takes another name and leaves `offset_faces` to OF3a.
   - For: OF3a keeps the plan's name and shape, and this step's return type does not pretend to be a body.
   - Against: it departs from the task's wording ("`offset_faces`"). Any caller wanting one body-level call waits for OF3a.
2. **A distance is measured away from the material.** A face with solid in front of its normal is offset by `-distance` along the normal (`along` records it). A sheet's face takes its natural normal. A face with solid on both sides is refused as `Interior`. Every face is checked before any surface is offset.
   - For: one sign means "grow" on every face of a solid, whichever way its surface was made. OF3a and shell/thicken (OF5, OF4) read a solid's sides, not surface normals.
   - Against: the caller cannot ask a solid's face to move "along its normal" directly; it negates the distance when the material is in front. `along` gives that back.
3. **A cone face is judged on its own radii.** OF2a refuses a cone whose radius at `v = 0` would go negative, even where the face (its `v` box) stays clear of the new apex. Here the least radius over the face's `v` box decides: below zero is `Collapses { Apex }` with `at` where the face's narrow end reaches the apex. Otherwise, when OF2a refuses, the cone is re-placed at the face's wide end and offset there, its map `UvMap::shifting(0, -v0)`.
   - For: a frustum face far from its kind's apex offsets inward as far as its own geometry allows. That is the truth, which the kind's frame placement does not change.
   - Against: the face's box is an enclosure of its pcurves, so a loose box can refuse a little early near the limit. It needs a new public constructor in `scx-surface` (additive; no compared code changes).
4. **A spindle torus is offset by its definition.** When OF2a refuses a torus as a spindle and the face has a box, `Offset::new` on the torus itself decides. A face clear of the inner equator builds (`Defined`); a face reaching it folds (`Collapses { Fold }`).
   - For: an outer band of a torus has a true offset, and the fold check is the right judge of whether the face reaches the fold.
   - Against: a spindle face pays a fit (0.37 s at aim 1e-2, release) where a refusal was free. A face with no box still gets `Spindle`.
5. **OF1 is tried only for rigidly placed rounds on analytic supports.** The face's normal is compared with the way to the ball's centre at the middle station: `|cos| > 0.5` decides the sign between the face's and the round's normals. OF1's `Collapses` is a refusal (`Part::Round`). Every other OF1 or net failure falls to `Defined`.
   - For: §6c.4 limits the identity to non-B-spline supports. A rigid placement keeps distances, so the face's distance is the round's. Falling back keeps every face offsettable.
   - Against: a NURBS-supported circular round loses its blend record and pays a fit. The middle-station sign test assumes the face's normal does not turn against the round within the face, which holds for a round's single-signed curvature.
6. **PK2's fold is a collapse.** `ProceduralError::SelfIntersecting { at, radius }` becomes `Collapses { part: Fold { at }, radius: radius - |d|, at: radius·sign(d) }`, in the same shape as the closed forms' collapses.
   - For: callers handle one refusal shape. `at` is where it folds at that point.
   - Against: `at` is the local radius at the point found, not the least radius over the face, so it is an upper bound on where the face first folds.
7. **The extension flags hold by construction.** The pin's `offset_extension_as_itself` and `offset_extension_from_base` each have one path. A closed form is the whole surface of its kind. `Definition::Offset` evaluates `base + d n` at any uv of its base. No flag exists. A test evaluates a NURBS offset made over a part of its domain across the whole domain.
8. **Closed forms read nothing else.** The face's box is passed lazily and read only by the cone, a spindle torus and `Defined`. Plane, cylinder, sphere and torus offsets cost no budget and no box.
   - For: an analytic face costs about 50 ns.
   - Against: none found.

**Sources.**
- The pin (read-only): `offset_geometry_creation.rs` `faceuse_offset`, which checks a collapse with the signed distance before making the offset; and its offset surface's two extension flags.
- Research 77 (PK2) and this document's §6c.
- The offset regularity condition `1 - k d > 0` as in Patrikalakis and Maekawa, *Shape Interrogation for Computer Aided Design and Manufacturing*, ch. 11, from the standard result rather than a re-reading. PK2 already applies it, and here it only names the fold.
- No other kernel's code was read. The choices above are geometry argued from closed forms.

**Tests** (`scx-offset/tests/offset_faces.rs`, 15; every expectation from closed forms):
- `a_blocks_faces_move_outward_each_by_its_own_distance`: six faces, six distances. Each point moves by its distance away from the block's centre; zero budget used.
- `a_cylinders_wall_grows_by_the_distance_and_collapses_at_its_radius`: radius 7 at +2. -4.99 builds; -5 is `Collapses { Radius, 0, -5 }`.
- `a_sphere_grows_and_collapses_at_its_centre`: radius 5 at +1, points moved; -6 is `{ Radius, -2, -4 }`.
- `a_frustums_wall_refuses_only_past_its_narrow_rims_apex`: radii 2 and 6 over 8. 0.99 of `-2 / cos h` builds with points moved; 1.01 of it is `Apex` with `at = -2 / cos h`.
- `a_cone_to_its_apex_refuses_any_inward_offset`: `Apex` at 0.
- `a_cone_face_clear_of_its_apex_is_placed_again_at_its_wide_end`: a face over `v` in [4, 8] of an apex-at-origin cone. -1 builds with `v = 8` mapped to 0 and points moved; past its own limit is `Apex`.
- `a_torus_tube_collapses_and_a_spindle_folds_over_the_whole_torus`: minor 4 at +1; `Tube` at -3; the whole torus at +8 is a `Fold`.
- `a_spindle_offset_of_a_torus_face_clear_of_the_axis_is_defined`: an outer band at +8 is `Defined`, points moved to 1e-9.
- `a_nurbs_face_offsets_to_its_definition_and_extends_past_its_box`: the exact NURBS cylinder at +1 lies on radius 6. An offset made over the middle box agrees with `B + d N` over the whole domain.
- `a_g2_round_has_no_identity_and_offsets_to_its_definition`: `Defined` over a part of the face, with points moved. The whole face runs out of a small budget in the fit (Open 1).
- `a_circular_round_offsets_as_the_round_of_the_offset_supports`: a boss round as placed, flipped, and rotated and flipped. Of ±2 one is `Collapses { Round, 0, at }` and the other is `Identity` of radius 4 with points moved; ±0.5 are `Identity`.
- `a_round_scaled_by_its_placement_takes_its_definition`: within 3000 budget units the rigid round is `Identity`; the scaled one runs out in its definition's fit (Open 1).
- `zero_moves_nothing_and_charges_nothing`, `a_nurbs_surface_without_a_box_is_refused`, `faces_not_in_the_body_asked_twice_or_not_finite_are_refused` (`NoFace`, `Repeated`, `NotFinite` inside `Face`, `Stopped`).

**Added work.** No existing caller changes: `scx-offset` was a stub and nothing calls it. `UvMap::shifting` is new. Costs of the new call were measured with a throwaway timer (not committed), in release, on one face per call:

| face | time | budget |
|---|---|---|
| plane, cylinder, torus (closed) | 0.05 µs | 0 |
| cone frustum (closed, radii checked) | 0.15 µs | 0 |
| cone re-placed | 0.21 µs | 0 |
| boss round, identity (net rebuilt at 1e-9) | 0.43 s | 1023 |
| torus outer band at +8, defined, aim 1e-2 / 1e-4 | 0.37 s / 8.4 s | 18 600 / 454 107 |
| NURBS cylinder quarter turn, defined, aim 1e-2 / 1e-4 | 1.5 s / 4.5 s | 45 639 / 126 192 |
| G2 round, defined, part [0, 0.05] × [0.4, 0.6] | 2.2 s | 11 834 |
| G2 round, defined, whole face | not finished: 2 000 000 units in 233 s on [0, 0.05] × [0, 1] | — |

The `Defined` costs are PK2's own (77), not this step's.

**Pin tests.** None ported. The pin's offset tests drive whole-body offsets (OF3a and later).

**Difftest.** Not run: no compared code changed. `UvMap::shifting` is a new constructor that nothing compared calls.

**Open.**
1. **PK2 does not finish on some blend nets.** A G2 round's net, as a procedural or as a plain NURBS copy, exhausts 2 000 000 units (about 4 min in release) on a strip that reaches its rails, but fits its middle in 2 s. A uniformly scaled circular round's net does not finish in debug even on a 0.02 × 0.1 part. This is for PK2 (`scx-surface` `procedural::offset`) and blocks the truth row's "a non-identity blend's offset is within its PK2 bound" over whole faces.
2. OF1 for rounds on NURBS or procedural supports is not routed (decision 5).
3. A cone face's limit uses the face's uv box, an enclosure; a loose box refuses early (decision 3).
4. `Interior` is not tested: `scx-make` has no body with a face between two solid regions.
5. OF3a wraps this step as `offset_faces` with `Join` (decision 1).

Checks: fmt; clippy on `scx-offset` and `scx-surface` (all targets, `-D warnings`), before and after the merge; `scx-offset` tests (15/15); `xtask lint`; `xtask layers`.

## BL26 as built (11-30)

BL26 puts the fit modes on `to_nurbs` (BL3) and through the ops front (`scx-blend`). The caller chooses; nothing retries.

**What the plan left open, and what was decided.** The row says "exact, reduce and taper", and BL3's note glossed reduce as "a lower-degree or fewer-span net to a looser tolerance" and left taper undefined. The pin's `fit` is the user-level fillet fit (refuse a radius that is too large, reduce the radius, taper it along the edge), which is a size matter (BL17b), not a net matter, and which fails on G2 in both non-exact modes (61 F16). Sources read: 61 (F16 and its two known-failing cases), the pin's `fillet_fitted`, 80's BL3 and BL8c sections, Piegl-Tiller on bounded-error approximation by fewer spans. Decision: `NetFit`, a property of the net, as below.

**API.**
- `scx_surface::blend::NetFit { Exact (default), Reduce { bound }, Taper { bound } }`.
  - `Exact`: each span within the tolerance (what BL3 built).
  - `Reduce { bound }`: each span within `bound >= tolerance`, so fewer spans.
  - `Taper { bound }`: allowance `tolerance` at the run's two ends, rising linearly to `bound` at its middle; a span's allowance is the least of its two ends' (the allowance is concave, so this holds over the whole span). The ends are where the net meets a neighbour's patch, an end-face rib or a corner, so they stay tight.
- `Blend::to_nurbs(along, tolerance, fit, &mut Budget, &Stop)`; `BlendNet::fit()`; `NetFit::allowance(tolerance, along, a, b)`. `BlendNet::edited` keeps the fit, and for a taper keeps a certified span only while its bound is still within the moved allowance.
- `NetError::ContactNeedsExact { fit, order }` (kind Refused, name `blend_net_contact_needs_exact`): a Gⁿ section with reduce or taper (F16). A bound proves a position; an order of contact with the supports is a claim about derivatives, which only the exact form held to the tolerance makes. A bound below the tolerance or not finite is `Refused`.
- `scx-blend`: `BlendOptions::fit` (default exact), `faces(.., tolerance, fit, ..)`. An exact round (cylinder or torus) has no net and is the same under every fit. A G2 face asked with reduce or taper comes back as `GeomError::Net { cause: ContactNeedsExact }`; today `blend_with` still refuses a non-circle, non-chord section first (BL17), so the answer is reachable through `faces` and arrives at the front when BL17 lifts that.
- `scx-record`: a blend face record now carries the fit (a `u8` code and a bound after the tolerance), so a reopened face rebuilds the net it was saved as. This changes the face record's spelling; no stored golden held one. `scx-offset` carries the net's fit to the offset round's net.

**Decisions** (proposed coordinator rulings).
1. **Fit is a net property with a stated bound, not the pin's radius fit.**
   - For: it is testable against the definition (certified span by span and sampled); size fitting needs a room computation that belongs with BL17b's sizes; F16 reads naturally (a looser net gives up contact).
   - Against: the name `reduce` differs from the pin's, where it reduces the radius. A caller wanting the pin's reduce needs BL17b's size fit, which this does not build.
2. **Taper is end-tight, middle-loose.**
   - For: gaps matter at ends (ribs, end faces, corners); the middle can be coarse; one linear rule, no new certificate.
   - Against: a taper's end spans bisect geometrically toward the end, so it can have more spans than reduce (rim: 958 against 752). A caller who wants the fewest spans uses reduce.
3. **`ContactNeedsExact` is raised before any work, for every Gⁿ order.**
   - For: no wasted certificate; the refusal names order and fit.
   - Against: a G2 net certified to a loose bound could be of use as a preview; the caller may ask exact with a looser tolerance instead, which is the same net.
4. **The fit is stored in the face record.** For: reopen gives the same bits. Against: format change (no golden affected).

**Tests.**
- `scx-surface` `blend::net::tests` (5 new): `exact_reproduces_the_definition_to_rounding` (straight-spine round within 1e-12 of the cylinder); `reduce_and_taper_stay_within_their_stated_bound` (turning spine, tolerance 1e-9, bound 1e-4: every span's certificate within its allowance, every grid point within its span's certificate of the cylinder, fewer spans than exact, taper's end spans within the tolerance); `a_fit_bound_below_the_tolerance_is_refused`; `a_smooth_face_with_reduce_or_taper_answers_by_name` (G2, G3, G4; exact builds); `a_tapered_edit_holds_the_moved_allowance`.
- `scx-blend` `tests/geom.rs`: `fit_modes_pass_to_the_net_and_a_smooth_round_answers_by_name` (conic net certified within the stated bound under both; G2 named under both, built under exact).
- `scx-record` `a_blend_face_round_trips_as_its_definition` now runs the three fits.
- No test removed or weakened. Call sites gained the fit argument (`NetFit::Exact`) and three `BlendOptions` literals gained `..default()`.

**Added work on `to_nurbs`** (throwaway counters and timer, not committed; release; `certs` is the budget used, one unit per span certificate tried; before = main at the seed, after = this branch with `NetFit::Exact`):

| case | spans | certs | bound |
|---|---|---|---|
| straight circle [0,4] 1e-6 | 8 / 8 | 15 / 15 | 5.3e-13 / same |
| turning circle [1.2,1.9] 1e-6 | 52 / 52 | 103 / 103 | 8.9e-7 / same |
| turning circle 1e-8 | 99 / 99 | 197 / 197 | 9.9e-9 / same |
| turning chord 1e-8 | 60 / 60 | 119 / 119 | 9.1e-9 / same |
| rim [0, 2pi] 1e-6 | 1024 / 1024 | 2047 / 2047 | 2.3e-7 / same |
| turning G2 [0.2,0.7] 1e-4 | 35 / 35 | 69 / 69 | 9.9e-5 / same |

Exact is identical in every count and bound (one allowance call per piece is the only addition). The timings differ by machine load between the two runs and are not evidence. The new modes, same cases at bound 1e-4 (spans / certs): turning circle 1e-8 reduce 32 / 63, taper 36 / 71 (exact 99 / 197); turning chord 1e-8 reduce 8 / 15, taper 14 / 27 (exact 60 / 119); rim reduce 752 / 1503, taper 958 / 1915 (exact 1024 / 2047). G2: named refusal, no work.

**Open.**
1. The pin-style size fit (reduce the radius to the largest that fits; taper the radius along an edge) is BL17b's, with `Size`. 
2. Reduce's "lower degree": down `v` the sections' forms are already of least degree, so reduce changes only the spans. A degree-reduced Gⁿ form (a conic with the same end tangents, G1) would need its own certificate.
3. The rim's whole turn gains little from reduce (752 spans against 1024 at 1e-4 against 1e-6): the cause (the bisection halving, or the rim's rail rows) is not examined here.

Checks: fmt; clippy workspace all targets `-D warnings`; nextest on `scx-surface`, `scx-record`, `scx-blend`, `scx-offset` filtered to blend, fit and net tests; `xtask lint`.

## BL17b as built (11-30)

The rest of row BL17: `Size::Law` (a radius or chord width varying along the edge) and the Smooth and Conic sections in `blend`. Held setbacks on a varying wedge stay Open.

**Built.**
- `scx_surface::blend::Law` (new `blend/law.rs`): one polynomial piece in Bernstein form, two to four values (linear to cubic), over `s = (t - origin) scale` of the spine parameter, measuring a radius or a chord width (`Measure`). `Law::at` evaluates it in any `Ring`, so the station's system, its Krawczyk certificate, the rail-span series and the net all carry the varying size; `Law::range` is a certified enclosure over any run (32 pieces, each the tighter of the direct and centred forms). `LawError` (`law_count`, `law_not_positive`, `law_map`). `scx_surface::blend::Size::Law(Law)`; the station reads every size through `size_at` in the ring it works in. `exact()` gives `None` for a law (no closed form), `offset` refuses it (`NoIdentity`).
- The record writes a law under `SizeTag::Law = 3` with its measure, values, origin and scale; a stored law that does not build is refused as `ReadCause::Law` (`bad_law`), with the law's own cause.
- `scx_blend::EdgeLaw`: the ask's law, values from the vertex `from` to the edge's other vertex; `Size::Law(EdgeLaw)`. `EdgeLaw::on` maps it onto the edge's parameter (reversed when `from` is the end vertex); a closed edge or a vertex off the edge is `size_law_not_on_edge`. `law_at_wedge` turns it into the definition's size at the middle of the edge. New `SizeError`s: `size_law`, `size_law_not_on_edge`, `size_law_not_mapped` (`at_wedge` on a law), `size_law_not_positive`.
- The trace reads the law's certified range over the edge: its top sets the reach (WR-609, `2 d + r`), and a range not above zero is refused. Past an open end the polynomial runs on and may fall to zero inside the reach: each march limit is drawn in to the furthest parameter where the law's range from the edge's end stays above half its least value on the edge (40 bisection steps of `Law::range`, only for a law).
- `blend` inserts Smooth and Conic sections: the `InsertError::Section` refusal and its variant are removed (API change). BL16's overflow keeps refusing every ask but a radius with a circle (`RollWhy::Section`), so laws, Smooth and Conic do not roll.

**Decisions** (proposed rulings).
1. *One polynomial piece, not a B-spline law.* For: smooth everywhere, so a rail span's series never crosses a break and the march needs no stops; the Bernstein convex hull bounds it on the edge for free; linear to cubic covers the asks the docs of the commercial kernels show (two end values, or a few). Against: a law through many interior points needs pieces. Adversarial check: a user's "radius 1 at this vertex, 3 at that, 2 in the middle" is a quadratic, built; anything needing interior breaks is refused at the ask (four values at most), not silently fitted. Pieces are Open.
2. *The law lives in the definition and is evaluated in every ring*, not sampled into a table. For: every certificate (station box, span series, net bound) holds the true varying size; nothing is fitted. Against: every station evaluation pays a match on the size (`size_at`). Measured below: no extra spans or stations on existing asks.
3. *Reach and positivity from a certified range; march limits drawn in where the law falls.* For: the reach is a certified upper bound on the room the law needs; a cubic whose extrapolation dives (values 1, 2, 0.8, 1.5) builds instead of being refused for a value no face ever sees. Against: the march may stop before a far exit it would have found with a constant radius. Adversarial check: the limit is only drawn in past an open end, beyond the edge; the face boundary near the end is met within it on every test (the law [0.2, 3.0], which reaches zero 0.71 mm past the end, still builds and reads back). The pin's `law_fits_band` refuses instead; refusing an ask whose edge is fine is worse.
4. *Lift the Section refusal in `blend`; keep overflow refusing.* For: the sections were built and tested in scx-surface (BL2, BL5); the trace and net are section-agnostic. Against: overflow of a non-circular section has no roll construction yet. Kept refused under BL16's `RollWhy::Section` as the coordinator asked.
5. *The Smooth contact truth is n + 2 between two planes, n + 1 in general.* The plan said "contact n+1 at the feet". Between planes the section's terms vanish one order further (the scx-surface section test, from the pin's `two_planes_meet_the_section_at_order_n_plus_2`); the made face measures 4.0, 5.1, 6.1 for G2-G4, and the test asserts n + 2 within 0.15. It is stronger than n + 1, not a weakening.

**Tests changed on purpose.** `tests/insert.rs` `other_sections_are_row_bl17` (proved Conic and Smooth were refused with `InsertError::Section`) became `a_conic_section_is_built_no_longer_refused`; `tests/size.rs` `a_corner_of_chords_is_row_bl17` lost its conic-refusal half for the same reason. Both refusals no longer exist; the new behaviour is tested against closed forms in `tests/law.rs`.

**New tests.** `crates/scx-blend/tests/law.rs` (8, between the two planes of a block, each section's area read off the made face and the volume integrated): a linear radius law removes `(1 - π/4) L (r0² + r0 r1 + r1²)/3` (three directions, including constant); a chord-width law is the radius law over √2; a cubic law's sections read back its Bernstein values; a law reaching zero past the edge is marched only where it holds and still reads back; a law on a foreign vertex is refused by name; an equal-area Smooth section (G2-G4) removes the circle's area; a conic of rho 1/2 removes a third of its triangle's area (`r²/6`, the parabola) and rho √2 - 1 the circle's; a Smooth section meets its planes with contact of order n + 2. `scx-surface` `law.rs` (3: a linear law, the range encloses every sample within 0.02, bad laws refused by name); `scx-record` (2: every section and law round-trips; a law that does not build is refused with its cause).

**Work counts** (throwaway `eprintln!` counters in `rail_span` and `station_from`, never committed; scx-blend's tests apart from the new ones, and the scx-surface and scx-make blend, rail, fillet and sheet tests):

| | rail_span calls | stations | tests |
|---|---|---|---|
| before (477936ba) | 8017 | 25800 | 170 pass |
| after | 8021 | 25917 | 173 pass |

Every existing test does the same number of spans and stations; the whole difference is the conic ask that used to be refused and now builds (4 spans, 117 stations), and three new record and range tests that do not trace. A constant size pays one match per station evaluation in `size_at`, not measurable against the solve. A law adds, per traced edge, two `Law::range` calls for the reach and positivity and at most 2 × 41 for drawing in the march limits (each 32 pieces of a cubic), only when it falls past an end; the law tests run in 0.3-0.9 s each in the dev profile, like the constant-radius tests beside them.

**Sources.** The pin as reference and lessons: `fillet_custom_solver.rs` (the law trace and its band check `law_fits_band`) and `chamfer_side.rs` (`widest_wedge_bound`, for the Open held setbacks). Farin, *Curves and Surfaces for CAGD*, and Piegl-Tiller, *The NURBS Book* (Bernstein form, de Casteljau, the convex hull bound). Várady, Rockwood et al. (the survey of vertex and edge blending) and Hoschek-Lasser (variable-radius rolling-ball blends, the conic section and its rho). Public docs of Parasolid, ACIS and OCCT for variable-radius fillet asks (values at vertices, a law along the edge) and conic chamfers, docs only. truck and Fornjot have no variable fillet to compare against.

**Difftest.** No comparable pin function is exposed for laws (the pin's custom solver works on a `&mut Brep`). `t_slice7` and `t_kraw` were rerun after the merge of main because the station and net code changed: `t_slice7` 2 passed, `t_kraw` 10 passed. Checks after the merge: fmt clean; clippy on scx-surface, scx-record, scx-blend and scx-make clean; nextest scx-blend, scx-record, scx-make 465 passed, scx-surface blend 48 passed; `xtask lint` passed.

**Open.**
1. Laws of several pieces (a B-spline law with interior knots), with the march stopping at each break.
2. Procedural faces in `scx_check::contract` and `scx_mass::volume`: a blended face on a net has a uv box rounded about one ulp past the net's domain, so `Procedural::net_over` refuses, the box falls back to `analytic`, which fails for a blend, and contract reports `FaceUnbounded`; `scx_mass` has no arm for `Surface::Procedural` (`NoSeries`). The tests here read areas off the face instead. Pre-existing, now reachable by any non-exact blend.
3. Corners of laws, Smooth and Conic rounds (BL14/BL15 own corners; they route to `Unsupported`).
4. Held setbacks on edges whose wedge varies, with a certified widest-wedge bound for the fold check (from BL17).
5. Overflow (BL16's roll) for any ask but a circular radius.

## PK2fix as built (11-30)

Fixes OF2's open item 1 (PK2 does not finish on some blend nets) and its open item 3 (a cone's limit read from an enclosure), and the same enclosure misuse in `scx-bodyq`'s bore extents. Crates `scx-surface` (`procedural::offset`, `approximate::box_jet`), `scx-offset`, `scx-bodyq`. No public API changes.

**Why PK2 did not finish.** FT7's certificate bounds the offset's gap over a box from enclosures of its partials (`Def::jet`, a `BoxJet` over the box), and the fold check bounds the two curvature quantities over a box (`shape` on a dual over the box). Both read the base through `base_eval`, which for a NURBS base, and for a blend (whose points are its placed net), runs the net's own formulas, de Boor's recurrence and the tensor sum, on intervals. Each step of the recurrence adds the width of its inputs, so the enclosure widens by the degree at every level. For the G2 round's net (one Bézier patch, degrees 3 and 7) over a box `[0.04, 0.043] x [0, 0.01]`, the base's `x` was enclosed as `[4.38, 5.67]` (the true range is about `[4.967, 5.0]`) and `B_u`'s `x` as `±3.9` (truly 0). `|B_u x B_v|` then held zero, so the unit normal and every partial of the offset were unbounded. With the error estimates `eu`, `ev` infinite, the fit's rank split gives both directions the full rank, so it halved every cell both ways on every round (spans 16 x 16 at fit 5) and never certified; the fold check bisected about 9 700 pieces before the first fit. The rails were not singular: `|S_u| = 10` and `|S_v| = 3.3` there.

**Fix.** Where the base is a net (a NURBS base, or a blend's placed net), `Def::jet` and the fold check seed their jets from the net's centred Taylor form about the box's middle, cut at its knots (NS4's `NurbsSurface::partials_over`, `About::Middle`). That form's width shrinks with the box. A flipped direction negates the box and the odd partials in that direction, matching `flipped`. `BoxJet::from_partials` builds a jet from partials (dividing by `i! j!`). Any other base, or a net whose form refuses (a weight not proved positive), keeps the old reading.

**Decisions.**
1. **Seed the box jets from the net's centred form, not a tighter interval de Boor.** A subdivided or Bernstein-form reading (convex hull of the control points of the sub-patch) was the other candidate.
   - For: NS4's `partials_over` already exists, is certified, cuts at knots and gives every partial to the order the jet needs in one call. Its width is O(box²) for the value and O(box) for each partial (mean-value form), which is what FT7's branch and bound needs to make progress as it halves. No new enclosure code.
   - Against: it costs a Taylor jet per box, more than one point evaluation; the measurements below show the fits' total cost falls by one to three orders, because far fewer boxes are read. A Bernstein hull would be tighter over wide boxes but needs a subdivision per box and a separate path for derivatives.
   - Adversarial check: over a box that straddles a knot, `partials_over` cuts and unions, so the enclosure stays sound. Over a box outside the net's domain it errs and the old path answers. The new unit test checks the enclosures hold the closed form at points of a box at the net's edge, for a net raised to degrees 3 and 7, and that flips meet the point reading.
2. **Only nets take the new path.** Analytic bases (torus, sphere) and other procedurals keep `base_eval` on box jets.
   - For: their formulas are a handful of trig and products, which widen little; the torus band costs the same before and after (17 476 units at aim 1e-2).
   - Against: the torus band at aim 1e-4 still takes 447 409 units (about 9 to 15 s in release, load dependent). A centred form for analytic bases would help it (Open 1).
3. **A cone's limit reads the face's extent; the fits keep the enclosure.** `offset_surfaces` passes `Face::uv_extent` (FX2, 81 §45) for a cone and `Face::uv_box` for every other kind.
   - For: the cone's least radius is a property of the face's region, which the extent gives within `1e-12` of scale. A fit (PK2, a spindle torus) must cover every point of the face, so it needs the enclosure, which holds every pcurve.
   - Against: the extent may fall short of the true extreme by its tolerance, so a step within about `1e-12` of the limit can be accepted where the true face would collapse by that amount. That is below the document's resolution.
4. **A bore's extent is its wall's reach.** `scx-bodyq`'s `bores` reads `Face::uv_extent`'s `v` span, not `uv_box`'s.
   - For: `Bore::t` says it is the wall's extent along the axis; the enclosure is a hull of pcurve enclosures that may pass it. On a drilled plate in a turned frame the two already differ by a rounding (`-10.000000000000004` against `-10.000000000000005`), and on a curved rim they would differ by the enclosure's overshoot.
   - Against: `uv_extent` is computed on every read (not cached): about 7 to 9 µs more per bore wall face in release (below).
   - Adversarial check: `uv_extent` is `None` exactly where `uv_box` is (it falls back to the box where the region is not proved bounded), so the `NoUvBox` defect is unchanged. No fixture in the workspace makes a cylinder wall with a curved rim (the extrusion and testkit walls have iso-line pcurves), so the test pins the reach at a rounding, not a visible overshoot.

**Sources.**
- Moore, Kearfott and Cloud, *Introduction to Interval Analysis* (2009), ch. 6, and Neumaier, *Interval Methods for Systems of Equations* (1990), ch. 2: the mean-value (centred) form's quadratic convergence against the naive extension's linear one, and the dependency problem that widens a recurrence. From the standard results, not a re-reading.
- Piegl and Tiller, *The NURBS Book*, ch. 2 and 3: de Boor's recurrence, whose interval form is what widened.
- In this repo: NS4 (`partials_over`, research 77), FT7's certificate (`approximate`), FX2's `uv_extent` (81 §45).
- No other kernel's code was read. The pin was not consulted for the fix: its offset surface is a fitted net without this certificate, so it holds no lesson for the enclosure.

**Tests.**
- `scx-surface` `procedural::offset::tests::a_nets_offset_is_read_by_its_centred_form` (new): the biquadratic base raised to degrees 3 and 7, over `[0.04, 0.043] x [0, 0.01]`. Every partial of the offset to third order holds the closed form's at four points of the box, the first partials are narrower than 0.1, and the three flips meet the point reading.
- `scx-offset` `a_g2_round_has_no_identity_and_offsets_to_its_definition` (changed): the whole face is now `Defined` and certified. The net's bound is within the aim, and at 81 points the net is within its bound of `B + d N`. Points are moved along the normal to `1e-9`. It no longer asserts `Exhausted` with a small budget; that assertion recorded the bug.
- `scx-offset` `a_round_scaled_by_its_placement_takes_its_definition` (changed): the round scaled by 2 is a round of radius 4 about a spine circle of radius 24 at height 4. Its whole-face offset by 0.5 is `Defined`, every point lies `4 ± 0.5` from that spine (closed form, `1e-6`, the net's build tolerance), and the net is certified as above. The rigid round is still `Identity`. It no longer asserts `Exhausted`.
- `scx-offset` `a_cone_face_clear_of_its_apex_is_placed_again_at_its_wide_end` (tightened): 0.999 of the limit builds with points moved, and the refusal's `at` matches the closed form to `1e-12`.
- `scx-bodyq` `a_bores_extent_is_the_span_its_wall_reaches` (new): a drilled plate in a turned frame. The bore's ends lie at heights 0 and 10 along the frame's axis, the span is 10 to `1e-12`, `t` equals the wall's `uv_extent` exactly, and the extent lies inside the box. With the old `uv_box` read, the exact-equality line fails by one rounding.
- No test was removed.

**Costs.** Before and after in one release binary, the old path switched on by a throwaway environment flag (removed), one call each. Times vary with machine load by up to about 1.5x. Budget units are exact.

| case | before | after |
|---|---|---|
| boss round, identity (no PK2) | 1 023 units, 0.38-0.77 s | same |
| round scaled by 2, part `[0.6, 0.62] x [0.45, 0.55]` | not finished: 300 000 units, 35 s | 104 units, 1.5 ms |
| round scaled by 2, whole face | not finished: 300 000 units, 83 s | 101 355 units, 1.9 s |
| torus outer band at +8, aim 1e-2 | 17 476 units, 0.4-0.5 s | same (analytic base) |
| torus outer band at +8, aim 1e-4 | 454 107 units, 8.4 s (OF2's table) | 447 409 units, 15 s under load |
| NURBS cylinder, whole domain, aim 1e-2 | 45 639 units, 3.2 s | 387 units, 6 ms |
| NURBS cylinder, whole domain, aim 1e-4 | 126 192 units, 5.1 s | 1 823 units, 27 ms |
| G2 round, part `[0, 0.05] x [0.4, 0.6]` | 11 834 units, 1.7 s | 111 units, 6 ms |
| G2 round, strip `[0, 0.05] x [0, 1]` | not finished: 2 000 000 units, 233 s (OF2) | 22 493 units, 1.1 s |
| G2 round, whole face | not finished (300 000 units, 94 s) | 18 193 units, 1.2-1.5 s |
| G2 round's net as a plain NURBS, each box | as the procedural | as the procedural |
| `bores`, one drilled plate | 0.9-1.0 µs | 7.7-10.4 µs |
| `bores`, plate with four holes | 2.5-2.8 µs | 28-30 µs |

The torus band's after figure at aim 1e-4 does not change the path it takes (no net); the budget differs from OF2's by the box (a face's enclosure there, the exact box here).

**Difftest.** `t_offset` (compared code in `scx-surface` changed): see the hand-back's check lines.

**Open.**
1. Analytic bases still read the naive box jet. The torus band at aim 1e-4 is the slowest case left (447 409 units). A centred form for analytic and other procedural bases would apply the same cure.
2. `uv_extent` is recomputed on every read. If more callers move to it, caching it with the face's cells would remove the bores cost.

## PF-proc as built (11-30)

Open 2 of "BL17b as built": a blended face on a net failed `scx_check::contract` (`FaceUnbounded`) and `scx_mass` had no arm for `Surface::Procedural` (`NoSeries`).

**Causes.** (1) The face's `uv_box` is the hull of its loops' enclosures, rounded outward, so it ran about 1e-300 to 1 ulp past the net's domain (`[0, 1]` by `[-1, -0.0]`); `Procedural::net_over` then refused, the box fell to `analytic`, which has no blend, and `Face::bounding_box` was `None` (`mass::volume` said `NoBox`). (2) `scx_mass` evaluated no procedural kind in series. (3) Found on the way: a rational net's cell on a knot line never refined its `s` (it split `t` only), so its weight over the whole `s` range held zero and the cell stayed infinite to the cell cap.

**Built.**
- `scx-brep` `Boundary::made`: the face's `uv_box` is cut to the ends of each bounded direction of its surface's domain (`within_domain`; periodic and open directions, and a box not meeting the domain, are left). A face lies on its surface's domain, so the cut box still holds the region; `Face::uv_extent` and the boxes of every other face are unchanged unless they protruded.
- `scx-mass` (revised after review, see Decision 2): `patch::net_of` (a NURBS surface, or a procedural surface's net) feeds the series (`patch::eval`), the break lines (`surface_breaks`, `rough`) and the torn-knot test. `walk`'s `strip_box` cuts a pcurve's enclosure to the domain the same way. A knot-straddling cell with a non-finite value alternates `t` and `s` splits, as the smooth cells do.
- Soundness (revised): the enclosure engine reads a procedural face as its net, and the net's gap to the definition is certified in value only, so no enclosure of the definition's volume is proved. `enclose_volume`, `enclose_shell`, `volume_sign` and `outward` therefore refuse a procedural face as `MassUnsupported::ProceduralGap` (`procedural_gap`). New `enclose_net_volume` and `net_volume_sign` are true enclosures of the body whose procedural faces are their nets, with no gap term, identical to the others on any other body. `scx_check::contract` signs shells with `net_volume_sign`, so it certifies the net body's orientation (the net's value gap is the `NetProof`'s).
- The estimate (`volume`, `mass`, `area`) needed only the box: it integrates the definition itself through `Surface::point`/`jet` with the `Unknown` rounding terms.

**Decisions** (proposed rulings).
1. *Clip the face's box to the surface domain in `scx-brep`, not widen `net_over` to accept a box within rounding of the domain.* For: the face is a region of the domain, so the cut box is as true as the loose one and tighter; every consumer (the 3D box, mass, contract, bodyq) gains and none needs a tolerance; `net_over`'s bound stays exact ("inside the knots' box"). Against: it changes `Face::uv_box` bits for NURBS and procedural faces that protruded by rounding. Adversarial check: `uv_box` stays an enclosure of the true region; 389 faces' boxes changed over the scx-brep, scx-check and scx-mass tests, all by rounding past a domain end, every test passing. A widened `net_over` would have read the net where its bound does not hold. PK2fix's switch to `uv_extent` is orthogonal.
2. *Refuse the definition's enclosure and offer the net body's, not a first-order allowance.* The first version added `bound x area` to the caps and was unsound at second order (a gap's slope is unbounded by a value bound); the coordinator asked for a bound or a refusal. A bound needs the difference of first partials between net and definition over each cell, which the blend's solved definition does not give (it has no series form). For (refusal plus a named net variant): every interval returned is true for what it names; the contract keeps working on blended bodies; nothing is hidden in a sum. Against: the contract's sign is the net body's, not the definition's (documented; the value gap is certified separately and orders of magnitude under any sign margin); a caller wanting the definition's volume gets only the estimate. Adversarial check: the refusal is tested by name, and the net body's enclosure holds the closed form.

**Tests.** `crates/scx-blend/tests/law.rs`: `made_face` asserts `scx_check::contract` clean for every made face, and `holds` reads the body's volume through `scx_mass::volume` (within its stated error) for the linear, chord-width, falling-law, Smooth G2-G4 and conic cases; the cubic test gets the contract. `the_net_bodys_enclosure_holds_the_closed_form_and_the_definitions_is_refused` runs `enclose_net_volume` at width 50 on a constant radius and asserts `enclose_volume` refuses by name; the width-1 enclosure of a 32-span linear law is `#[ignore]` with its reason (about 20 s). Each law test takes 3-14 s in the dev profile under a parallel run (7-10 s alone for the contract on the cubic: the contract's sign enclosure on the 32-span net is the cost). No test removed or weakened.

**Work counts** (throwaway `eprintln!` in `within_domain` and `net_allowance`, never committed; scx-brep, scx-check and scx-mass tests together, 351 tests, all pass, before and after):

| | box cuts that changed a box | strip cuts that changed a box | allowances | tests |
|---|---|---|---|---|
| before | 0 | 0 | n/a | 351 pass |
| after | 389 | 354 | n/a | 351 pass |

No existing test reaches a procedural face (the new arm costs nothing on other kinds: one `match`; the first version's area allowance is gone). The cuts are a min and a max per box; they changed boxes only by rounding past a domain end. New code on the blend cases: the contract's sign on a 32-span net takes 5-10 s in the dev profile; the width-1 net enclosure about 20 s.

**Sources.** The pin (`scx_mass`'s own series engine as reference); Piegl-Tiller (convex hull and the weight positivity of rational patches); Patrikalakis-Maekawa (offset and approximation gaps of surfaces); no other kernel's code.

**Open.**
1. A certified bound of the net-versus-definition gap's slope (the difference of first partials over a cell), which would let `enclose_volume` accept a procedural face; today it refuses.
2. The enclosure's speed on many-span nets: a 32-span rational net needs about 20 000 cells for width 1 (about 20 s) and its contract sign 5-10 s in the dev profile; a net of fewer spans, or span-local refinement, would help.
3. A procedural face whose net does not cover the face's uv (a periodic revolution past its base box) is not read by the series arm.

## BL17c as built (11-30)

Two items from "BL17b as built" Open: (a) held setbacks on a varying wedge, built; (b) corners where law, chord-width, Smooth or Conic rounds meet, a clean sub-step: honest routing and closed-form setbacks for every size, with the corner fills left to the rows that own them (BL14d/e, BL15).

**Built.**
- `scx_surface::blend::Size::Setbacks([Length; 2])`: a chamfer's setbacks held at every station. With `q = m_1 . m_2` (the feet's unit normals towards the wedge) and `s = sqrt(1 - q^2)`, the offsets are `r_1 = (d_2 + d_1 q)/s` and `r_2 = (d_1 + d_2 q)/s`, so each foot lies its setback back from where the supports' tangent planes at the feet meet, in the plane of the two normals. The station's system carries it in every ring (f64, intervals, series): its Jacobian gains `r_1' = q' r_2/s^2`, `r_2' = q' r_1/s^2` with `q'` per unknown `[m_1u.m_2, m_1v.m_2, m_1.m_2u, m_1.m_2v]`, so each support's offset now has its own column term (`dr1`, `dr2`; a ball and a width keep one). The net's series arm is the same formula. Only a Chord takes it (`OffsetsNeedChord`); `exact()` gives `None`, `offset` refuses it (`NoIdentity`). Equal setbacks reduce to `d sqrt((1+q)/(1-q))`, the pin's stationwise formula.
- The record writes it under `SizeTag::Setbacks = 4` (two lengths, as Offsets).
- `scx_blend::Size::held(edge, faces)`: a chamfer's setbacks (Equal or Distances) in the trace's support order. The trace builds the seed definition with the middle's offsets as before; where its `exact()` is `None` (no analytic class: the wedge varies) it switches to `Size::Setbacks`. Between planes and on the other analytic classes nothing changes, closed forms included. DistanceAngle stays converted at the middle.
- Corner routing (`classify`): a corner with a Chord round (chord or chamfer) is `Unsupported { row: "BL15" }` (BL15 owns chamfer mitres and facets; it said BL17, which is done); one with a law or chord-width round is `ViaSetback { why: SetbackWhy::SizeNotRadius }`; one with a Smooth or Conic round of a radius is `ViaSetback { why: SetbackWhy::Section }`. Both new `SetbackWhy` variants reach `InsertError::ViaSetback` (row BL14d) as before.
- `setbacks` takes every size the trace takes (BL17 Open 5). Each round's rails at the corner are per face: `Size::at_wedge`'s setbacks at the face corner's wedge (a ball's `r cot(φ/2)` for any section, a chord width's `w / 2 sin(φ/2)`, a chamfer's own per face). A law whose Bernstein values step evenly (linear, any degree) has a straight rail `ρ(x) = α + β x`; the rails of `i` and `j` on a face at angle `θ` meet at `x (sin θ - β_i cos θ - β_j cos θ - β_i β_j sin θ) = α_j + α_i cos θ + β_j α_i sin θ`, closed form, reducing to the old `(ρ_j + ρ_i cos θ)/sin θ`. The default's `r` is the round's radius at the vertex (a chamfer's larger offset). New `SetbackError`s: `Size { edge, cause }` (the size gives no rail at the wedge), `LawNotLinear { edge }`, `NeverClears { edge, beside }` (rails parallel or running apart; Refused).

**Decisions** (proposed rulings).
1. *Held setbacks measured in the tangent planes at the feet (option A), not the chordal `|S - C(s)| = d` station (option B, the pin's unbuilt `setback_station`, OCCT's `BlendFunc_Corde` shape).* For: one formula in the existing four-unknown system, so every certificate (station box, span series, net bound) holds it without a new solver; equal setbacks give the pin's stationwise chamfer formula; between planes it is exactly the offsets chamfer (tested to 1e-12). Against: on a curved support the foot is `d` back from the tangent planes' meeting point, not from the edge itself; they differ by about `d^2 κ / 2` (0.1 mm on the rim test's 5 mm bar at `d = 1`). Adversarial check: the user's "1 mm back from the edge" on a strongly curved support reads short by that term; option B fixes it but decouples into two 2x2 systems with their own certificate, a larger change. Option A is the definition the pin's stationwise chamfer surface uses; B is Open as a refinement.
2. *Switch only where `exact()` is None.* For: every chamfer with an analytic class (two planes, a plane square to an axis, coaxial pairs) keeps its offsets definition and closed form, so no existing output moves; the class test is the definition's own. Against: one more `analyse` per chamfer trace (counted below), and a class with a fixed centre (`Class::Fixed`, a chord) has no closed form yet switches although its wedge is constant; there both definitions are the same chamfer, so it is equally correct. Adversarial check: could a varying-wedge edge have an analytic class? The classes are exactly those where the section is the same rigid shape at every station, so no.
3. *No fold check for held setbacks.* The feet are defined by the setbacks, so the chamfer cannot leave the wedge; a negative offset is only an artefact of measuring from the point the feet hang from. A wedge reaching `π` at the feet sends `s` to zero and the certificate fails, a typed `TraceError::Station`. A certified widest-wedge bound for an earlier, clearer refusal is Open.
4. *Corners of law, chord-width, Smooth and Conic rounds go to the vertex blend, not to a closed form.* For: a law's rail tilts by `dr/dt`, so a sphere meets it only G0, and the mitre's bisector plane cuts a net face along a curve with no closed-form pcurve; the vertex blend (BL14d, setbacks known) is the construction the plan owns for "chord, variable and law rounds". Against: nothing is built at those corners yet; users still get a refusal, now naming BL14d and why. Adversarial check: the brief said follow how the constant-radius corners are built. Those closed forms (the ellipse rib, the sphere) need a rigid circular section of equal radius, which these rounds lack; forcing them would build G0 corners that pass a volume check while being wrong. A ball of three equal Conic rounds has no tangent sphere either (the conic is not a circle).
5. *Setbacks in closed form for linear laws only.* For: a linear law's rail is a straight line in a plane face, so the least is one linear equation; the old formula is its β = 0 case. Against: quadratic and cubic laws are refused (`LawNotLinear`) though their least is a polynomial root. Open.

**Tests changed on purpose.** `tests/size.rs` `a_corner_of_chords_is_row_bl17` renamed `a_corner_of_chords_is_row_bl15`: it proved chord and chamfer corners were refused naming BL17; they are now refused naming BL15, the row that builds them. Nothing removed.

**New tests.**
- `scx-blend tests/size.rs`: `a_chamfer_holds_its_setbacks_where_the_wedge_varies` (a 5 mm bar cut by a plane tilted 20°, the rim an ellipse with the wedge running 70° to 110°: at every span start the feet's setbacks from the tangent planes' meeting point equal the asked 1 and 0.6 within 1e-9; the middle's offsets held instead drift by over 1e-2; a second trace gives the same spans bit for bit; the net over the middle span is certified within 1e-6 and its rows end on the feet); `between_planes_held_setbacks_are_the_offsets_chamfer` (prism edge: the trace keeps Offsets and the closed form; held setbacks give the same feet within 1e-12).
- `scx-blend tests/corner.rs`: `law_chord_width_and_conic_corners_go_to_the_vertex_blend_by_name` (four block-corner mixes, `classify` and `blend` both name the why and BL14d); `a_linear_law_s_setbacks_are_where_its_straight_rails_meet` (law 1 → 6 on a 10 mm edge: least 1/1.5/1.5, defaults 1.5/1.75/1.75, section points by hand; two slope-1 laws `NeverClears`; a bent law `LawNotLinear`; evenly stepped quadratic values give the linear answer bit for bit); `chord_width_and_chamfer_rails_set_the_setbacks_per_face` (chord √2 = the radius-1 ball's setbacks; a 1/2 chamfer's per-face rails set its neighbours' leasts 1 and 2, its default 3, section points by hand; its corner is BL15).
- `scx-record tests/blend.rs`: `a_chamfer_of_two_held_setbacks_round_trips`.

**Work counts** (throwaway file-append counters in `rail_span`, `station::solve_from` and `Blend::exact`, never committed; scx-blend's tests apart from the new ones, and the scx-surface and scx-make blend, rail, fillet and sheet tests; same test set both sides):

| | rail_span calls | stations | `exact()` calls | tests |
|---|---|---|---|---|
| before (main) | 8083 | 35150 | 216 | 185 pass |
| after | 8083 | 35150 | 237 | 185 pass |

Spans and stations are identical: constant sizes, laws and between-plane chamfers take the same path. The only added work is one `exact()` (the class analysis, no solve) on the seed definition of each Equal or Distances chamfer trace, 21 calls over the set. The station's system pays one more `[zero; 4]` array per evaluation for the split `dr1`/`dr2`, not measurable against the solve. The new varying-wedge test traces its rim in 0.39 s (dev profile) including the boolean that makes the body.

**Not built here, found pre-existing.** Inserting any blend on the varying-wedge test bodies fails before BL17c's code runs, for a constant radius too: the tilted bar's closed rim is `InsertError::Trim` at its one vertex, and an arc on a turned block corner with a tilted top is `Unrolled` (overflow `NotLine`). So the held chamfer is tested at the trace and net, not as an inserted body; no closed form for its volume exists anyway.

**Sources.** The pin as reference: `blend/chamfer_side.rs` (`widest_wedge_bound`, `wedge_at_middle`), `surface/procedural_blend/chamfer.rs` (the stationwise equal-setback formula, which option A generalises to unequal setbacks), `blend/fillet_section/setback_station.rs` (the unbuilt chordal station, option B), `fillet_executive/session/two_offsets.rs` (`unfolded_wedge`). OCCT's public docs for `BRepFilletAPI_MakeChamfer` and `BlendFunc_Corde` (chordal distance chamfers), docs only. Várady, Rockwood et al. on vertex blends (setback vertex blends for rounds of varying size); Hoschek-Lasser on rolling-ball and variable-radius blends. Parasolid and ACIS public docs on chamfer setbacks along curved faces and vertex blends of variable rounds, docs only. truck and Fornjot have no chamfer of curved faces or vertex blend to compare.

**Difftest.** No pin function compares held setbacks. `t_slice7` and `t_kraw` rerun because the station and net code changed: `t_slice7` 2 passed, `t_kraw` 10 passed.

**Open.**
1. Option B (the chordal setback station) as a refinement for strongly curved supports.
2. A certified widest-wedge bound over the edge, refusing a chamfer whose wedge reaches π before the march.
3. DistanceAngle held along a varying wedge (its second setback follows the wedge).
4. Setbacks of quadratic and cubic laws (the least is a polynomial root), and laws on curved edges or faces.
5. The corner fills themselves: BL14d/e (vertex blend for law, chord-width, Smooth, Conic) and BL15 (chamfer mitre and facet).
6. Inserting blends on closed single-vertex rims (`Trim`) and arcs whose ends meet curved boundary edges (`Unrolled NotLine`), for every size.
## OF3a as built (11-30)

**Landed (the first sub-step).** `scx_offset::offset_faces(body, &[(FaceId, Length)], Join, &mut Cx) -> Result<Done<Offset>, OffsetError>`: a distance per face, measured away from the material, joined by `Join::Extend`. The steps:

1. OF2's closed-form surface offset for each face. A collapse is the face's own refusal (`OffsetError::Faces`).
2. Edge meets and vertex placement by `scx_local::replace_faces` (78 LO3), with the topology kept. LO3 already does what this step needs: it takes the edge curves from `scx_ssi::analytic`'s built pairs and puts the vertices at curve-surface hits. So the executive calls it instead of writing a second copy.
3. The reach, for when LO3 says an edge's ends meet or cross (`GapDoesNotClose`).
4. A gate on the result. Each plane face's loops must read as a `scx_planar::Region`, and `scx_check` `Scope::Full` must find no `FacesCross`.

New errors: `OffsetError { NoFaces, OtherDocument, Faces, Collapses { short }, Unsupported, Exhausted, Local, Stopped }`, `OffsetUnsupported { Join { edge, why }, Kind { face }, TopologyChanges { faces } }` and `JoinWhy { Round, Tangent, NoClosedForm }`. The mapping:

- `Join::Round` gives `Unsupported(Join { edge: None, why: Round })`.
- A tangent meet or a meet with no closed form gives `Join` with the edge named.
- A face that is not analytic, or a neighbour that is not, gives `Kind`.
- A crossing the gate finds gives `TopologyChanges`.
- An undecided crossing gives `Exhausted`.
- There is no pipe fallback and no `MAX_*` cap.

`scx_offset::outline_touch(&Brep, &mut Budget, &Stop) -> Result<Option<OutlineTouch { face, vertex, point }>, BodyqError>` is the pin's read: a loop through a vertex twice that is not a seam's end, or a vertex of one loop that is on another loop of the same face. Distances use `scx_bodyq::closest_to_point`, the exact nearest point within the edge's interval. A vertex counts as on an edge within the sum of the vertex's and the edge's recorded accuracies, with the resolution as the floor.

**The reach (decision).** On a convex body bounded by planes, the offset with extended joins is the intersection of the faces' moved half-spaces, whatever topology results. It holds a solid exactly when the largest inscribed ball has a positive radius, which is the Chebyshev-centre LP `max t s.t. n_i.x + t <= h_i + d_i`. It is solved exactly by enumerating 4-subsets (Cramer's rule), at C(m,4)·m budget units, with no cap. When t* is at most the tolerance, the result is `Collapses { short: -t* }`.

- *For:* exact and deterministic. It gives the overshoot as a number, which is the honest reason. It replaces the pin's fixed travel caps.
- *Against:* it covers convex planar bodies only. Every other topology change is `TopologyChanges`. The cost is O(m^5): 6 faces cost 15 subsets, but 40 faces would cost about 3.7M units. A simplex would cost about O(m²) per pivot.
- *Adversarial check:* a non-convex body whose offset is empty would be wrongly called non-empty by the LP. So convexity is checked first (every vertex behind every face plane within tolerance), and a non-convex body returns `None`, which becomes `TopologyChanges`, never a wrong `Collapses`. When t* is exactly 0 (cube 10 at -5), the result is `Collapses { short: 0 }`, a solid of no thickness.
- *Sources:* Ziegler, *Lectures on Polytopes* §1 (the half-space form); Boyd and Vandenberghe, *Convex Optimization* §8.5.1 (the Chebyshev centre); the pin's `O/offset.rs` (`outline_touch`, the test cases, the travel caps it uses instead). No other kernel's source was read.

**The gate (decision).** A run that keeps the topology can still produce a body that passes through itself, for example when a moved face crosses a face that is not its neighbour.

- *For:* `Scope::Full` is the kernel's own validity proof (CF3), so the executive never returns a crossing body.
- *Against:* it costs 10-20x the replacement (below).
- *Adversarial check:* skipping the gate on convex inputs would be cheap. But a convex body offset by unequal distances can still cross itself, so the gate stays on for every input. A narrower check over only the moved faces' pairs would be cheaper; it is listed under Open.

**Deviations from the plan's row.**

- Dependencies are `offset → local, check, bodyq, planar` (plus ssi through local), not `offset → ssi, boolean`. Boolean is needed only once the gap closes merge cells in BO12, which is still open.
- Line 901's port of `offset_resolve_crossing_loops` is not done here. Crossing loops are refused by name (`TopologyChanges`), not resolved.

**Tests** (crates/scx-offset/tests/offset_executive.rs, all new, all closed forms; each result is held to the check's `Solid` and to equal record bytes on a second run):

- `the_top_moves_out`: the pin's 30x20x10 block with the top +2 gives 7200.
- `a_block_offset_by_d_is_the_block_grown_by_2d`: d = 1, 2.5, -2 and -4.5 give (a+2d)(b+2d)(c+2d); a different distance on each face gives the box grown face by face.
- `an_inward_offset_past_half_the_least_width_collapses`: cube 10 at -6, -7.5 and -5 gives short 1, 2.5 and 0; a 30x20x4 slab at -3 gives short 1.
- `a_cylinder_offset_by_d`: π(r+d)²(h+2d) for d = 1 and -2; the wall alone at -6 is the surface's collapse.
- `a_non_convex_prism_offset_by_d_extends_every_corner`: an L prism, (h+2d)(A + P·d + 4d²) for d = 1 and -2. The 4d² is five convex mitres less one reflex.
- `a_sphere_past_its_radius_collapses_and_its_seam_is_typed`: -10 is OF2's `Collapses`. +2 is `Local(Unsupported(Replace(Seam)))`, because LO3 does not move a sphere's seam and poles yet.
- `the_unbuilt_joins_and_asks_are_typed`: Round, no faces and a repeated face.
- `a_clean_body_has_no_outline_touch`: the block before and after the offset.

No test was removed.

**Costs** (throwaway release timer, removed; mean of 200 calls; server load low). No existing path changed, so there is no "before". The table splits what the executive adds over `replace_faces` alone:

| case | `offset_faces` | `replace_faces` alone | added (mostly the Full check) |
|---|---|---|---|
| block, top +2 | 348 µs (work 8) | 20 µs | 328 µs |
| block, all +1 | 237 µs (work 20) | 30 µs | 207 µs |
| cube, all -6 (reach decides) | 14.7 µs | 13.3 µs | 1.4 µs (15 subsets) |
| cylinder, all +1 | 279 µs (work 4) | 14 µs | 264 µs |

**Open.**

1. Topology changes. Resolve crossing loops (port the pin's `offset_resolve_crossing_loops` as an idiom), close gaps where an edge vanishes or a face shrinks away, and select the cells in BO12's merge. Until then these are `TopologyChanges`.
2. The pin's step-gap cases (half a cylinder's side, a sphere cap or a cone moved over a step) and its cut-ball cap with a room of 20 need item 1.
3. A sphere's seam and poles in LO3, so a whole-sphere offset gives (4/3)π(r+d)³.
4. Tangent meets (SM6b) are `Join { why: Tangent }` today.
5. A reach for non-convex and curved bodies. For the convex planar reach, a simplex in place of 4-subset enumeration once bodies have tens of faces.
6. A gate narrowed to the moved faces' pairs, to cut the 200-330 µs the Full check costs.
7. A test that finds a positive `outline_touch` on a body with two loops sharing a vertex.
8. NURBS and procedural meets (OF3n).

## OF7 as built (11-30)

Two parts: the `OF7` fronts (`scx-offset`: `offset_sheets`, `certified_offset_net`) and the PK2fix follow-up (`Face::uv_extent` cached with the face's cells, `scx-brep`). Crates `scx-offset`, `scx-brep`; `scx-offset` gains `scx-curve` and `scx-stitch` as dependencies (both below it in `layers.txt`) and `scx-mass` as a dev-dependency.

### Part 1: the fronts

**`offset_sheets(body, asks, aim, cx) -> OffsetSheets`** is the pin's `offset_surface` (`solidcore-ops/src/offset/surface.rs`) on `offset_surfaces` and `scx_stitch::stitch`. It takes a distance per face (the pin took one for all), measured away from the material, and an `aim` for the surfaces that need a fit. Each asked face becomes a sheet of one face on its offset surface; the sheets are stitched at the document's coincidence (the pin's `tolerance` argument), first with `Want::Solid`, and with `Want::Sheets` when the stitch refuses with `NotSolid { why: Open }`. `OffsetSheets { done, closed, joined, faces }`: `faces` pairs each asked face's `FaceOffset` (route, uv map, distance) with its face in the result (sheet 0 keeps its id; the others are found by their `Origin::Operand`). Typed `OffsetSheetsError`: `NoFaces`, `NotAim`, `Faces` (the surface step's refusals, a collapse naming the radius), `NeedsEdgeCurves` and `Edge` (Unsupported, below), `Pcurves`, `Stitch`, `Defect`. The name is not `offset_surface` because that is the surface step's (`scx_offset::offset_surface`).

**How an edge moves.** The image of an edge with pcurve `p` is `S'(map(p(t)))`, the offset surface at the mapped pcurve. For every kind the surface step gives in closed form that image is a line or a circle: a plane's edge is translated, a cylinder's ruling is translated and its rim scaled about the axis, a cone's rim is moved along the axis and scaled, a sphere's or torus's circle is scaled about the centre or tube. So the sheet's edge is the line or circle through three image points (the circumcircle, counter-clockwise from the first point), checked at nine more to 1e-9 of the image's size; the pcurves are then `Draft::exact_loops` on the new surface, which checks them against the document's resolution. A distance of zero copies the face with its records as they are, so it works on any surface. A pole's collapsed edge takes its vertex from the pole's image.

**Decisions.**
1. **Image of an edge: three points and a check, not a table of closed forms by kind.**
   - For: one rule for plane, cylinder, cone, sphere and torus, no curve kind added, and it fails by name (`EdgeImage::Off`) where the image is not a line or circle (a cylinder's slanted section is an ellipse), instead of making a wrong edge.
   - Against: sampled, not certified: nine points to 1e-9 relative would pass a curve that bends less than that between them. A per-kind table is exact but is five kinds by two curves of formulas that repeat the surface step's.
   - Adversarial check: the vertices and pcurves go through `exact_loops` and the stitch's own certified gap, which check the edge against the surface and the neighbour at the document's resolution (above 1e-9 of the image for any model of size under 1000 at the default). The `Off` refusal has no test: no fixture in the workspace has a face whose edge image is an ellipse. Open.
2. **Faces on `Defined` or `Identity` routes are refused (`NeedsEdgeCurves`).**
   - For: their edges need a curve on `Definition::Offset` or a certified fit of each edge's image, which 77's Open named for `OF7` and which no caller needs yet (OF3a/n's edge meets are on the face's own pcurves).
   - Against: a NURBS face or a blend face cannot be offset into a body here.
   - Adversarial check: the refusal is Unsupported and names the route; the test builds a NURBS face and checks it.
3. **Stitch with `Want::Solid` first, `Sheets` on `Open`.**
   - For: one stitch gives the body and the `Changes` the faces are found by; a closed set is oriented by MA4's sign, so a ball is a solid with its material inside.
   - Against: a result that stays open runs the stitch twice (the join is cheap: block top and side moved by 1: about 12 µs for one face, 108 to 117 µs for six).
   - Adversarial check: only `NotSolid { why: Open }` falls back; any other refusal, budget and stop come out as they are.
4. **`certified_offset_net(surface, tolerance, budget, stop) -> Option<OffsetNet>`** reads the net a `Definition::Offset` already carries (`Offset::net`, `bound`) when its proof is `Certified` and its bound is within `tolerance`, at no budget; otherwise it builds the same offset again at `tolerance` (`Offset::new`) and returns that net if certified. `OffsetNet { net: Surface::Nurbs, bound, over }` carries the box, since a net holds only over it.
   - For: PK2 already certifies the net and its bound, so the front is a read in the common case; no net is built for a surface that is not an offset (`Ok(None)`, as the pin's `None`).
   - Against: a transformed or reversed offset (`place`, `flip`) whose net is looser than the tolerance is `Placed` (Unsupported), not refitted: the refit would have to rebuild through the base's `reversed` and `transformed` and the offset's box in the flipped coordinates. The pin's choice of an extended base first has no counterpart: the offset evaluates at any `uv` of the base, so the net's box is the offset's.
   - Adversarial check: the test's NURBS cylinder offset has a known radius, so the net's radial miss is measured against 6 at 81 points, below the bound returned, for the recorded net (no budget) and for a refit at a twentieth of the recorded bound (budget used, bound within the tolerance).

**Sources.** The pin's `offset_surface.rs` tests (4) and its two front functions as the reference and the lessons (distance per call, the stitch at a tolerance, `None` for a non-offset); `scx-stitch`'s and `scx-surface`'s own docs; the standard circumcentre formula of three points in space. No other kernel's code was read.

**Tests (`scx-offset/tests/offset_sheets.rs`, 9).** The pin's four, as truth: `planes_move_and_sharp_edges_come_apart` (a cube's top moved by 5 has area 100 and its four corners at the closed form's, two faces moved by 1 have 8 edges and none joined, a distance of zero copies and joins the shared edge, the volume of the body is 1000), `a_cylinder_side_changes_radius` (area `2 pi 12 20`, two rims of radius 12, as many edges as the copy, refusal past the axis naming `Part::Radius`), `a_ball_closes_and_is_refused_at_its_centre` (closed, as many edges as the ball, area `4 pi 144`, volume `4/3 pi 1728`, refusal at the centre), `bad_arguments_are_refused` (no face, a face twice, a face the body lacks, `aim` 0). Not ported by intent: the pin's `recorded_into` history lines (`Change::Generated`, `FaceOrigin::OffsetOf`), which `SheetFace::offset` and the stitch's `Changes` replace. New truths: `a_cone_wall_moves_to_the_closed_form_frustum` (area `pi (r1 + r2 + 2 d cos a) L` and both rim radii, for +1.5 and -1), `a_torus_closes_on_its_seams_with_the_new_tube` (area `4 pi^2 R r'`, volume `2 pi^2 R r'^2`), `a_defined_offset_is_refused_by_name`, and for `certified_offset_net` `the_stand_in_net_is_within_its_certified_bound_of_the_known_radius` and `a_surface_that_is_no_offset_has_no_net_and_a_bad_tolerance_is_refused`. No test was removed.

**Cost (release, one call each averaged over 300, loaded machine).** `offset_surfaces` alone for a block face: 0.1 µs. `offset_sheets`: block top 11-12 µs, six block faces (open) 108-117 µs, cylinder wall 19-28 µs, ball 23-51 ms. The ball's time is the stitch's certified volume sign: `scx_mass::outward` of the source ball alone takes 41 ms. Nothing existing was changed by part 1.

### Part 2: `uv_extent` cached with the face cells

**What it was.** After PK2fix, `bores` and a cone's limit call `Face::uv_extent` on every read, which finds the box of every pcurve of the face: 7-9 µs per wall.

**What it is.** `uv_extent` is a third face cell (`UvExtent` in `scx-brep`'s `cells.rs`, a `OnceLock<Box<_>>` beside the boundary tree and the surface box), filled on first read by the same search. `FaceRecord::uv_extent` reads the cell.

**Decision: a face cell, not a `Scratch` memo (RB1, 84).**
- For: a cell reads its record alone, so what a hit must compare, the full input, is the record itself: nothing to key or hash. The existing rules already make it sound: `face_mut` and `add_face` reset the cells, `edit_face` leaves a seed that carries no extent (the first read refills it), a clone keeps equal fields and so an equal value, `PartialEq` ignores cells, and `shed_cells` empties it. Nothing is evicted, so nothing depends on what was evicted.
- Against: 16 bytes more per face record (a pointer and a once-flag; the record-size test's cell allowance goes from 32 to 48, the documented 16 per cell). A `Scratch` memo grows no record, but its key must be the full input (every pcurve, the surface and the loops: as costly to hash as the search it saves), a `FaceId` key is wrong across bodies and edits, and it needs an eviction rule.
- Adversarial check: the brep cell tests fill the cell (`fill` reads it twice and compares with the record's own search) and then every write path's reset is asserted through `FaceCells::is_empty`, which now includes it. A stale value could only come from a path that changes a record's fields without going through `add_face`, `face_mut`, `edit_face` or a copy: the module's rules say there is none.

**Before and after (release, `bores` on one body called 2 000 times, warm):**

| case | before | after |
|---|---|---|
| `bores`, one drilled plate | 8.4 µs (7.7-10.4 in PK2fix) | 0.76 µs |
| `bores`, plate with four holes | 52 µs (28-30 in PK2fix) | 2.3 µs |
| first call on a fresh body (build included) | 57 / 226 µs | 108 / 283 µs (machine load; the first read does the same search plus one allocation) |

The before column was measured on the same loaded machine as the after; PK2fix's figures were on a quieter one. The first call is unchanged in work (the same search once). Added work on existing paths: one `OnceLock` check per `uv_extent` read and 16 bytes per face record.

**Open.**
1. An edge image that is neither a line nor a circle (`EdgeImage::Off`) is untested for lack of a fixture.
2. Faces on `Defined` or `Identity` routes need a curve on the offset surface or a certified fit of each edge's image (also the `OF3n` need); a placed or reversed offset's refit in `certified_offset_net`.
3. The sampled check on edge images could be a certified one (the gap of the edge from the surface by `scx_surface`'s edge-gap bound, which the stitch's own join already computes between neighbours).

## OF3b as built (11-30)

**Landed (the topology-changing half, planar bodies).** `offset_faces` keeps its signature. When LO3 or the gate refuses (`TopologyChanges`, `Join { why: NoClosedForm | Tangent }` or `Local`), the executive now hands the body to a new boundary evaluation, `planar::planar_offset` (crates/scx-offset/src/planar.rs). It returns `None` for a body that is not its input: a curved face, a face with solid on both sides, a curved edge, or an edge without two fins on distinct faces. In that case the original refusal stands. Otherwise:

1. **The raw offset soup.** Each asked face's plane moves by its distance, and the others stay put. Planes are deduped by geometry with a canonical sign. Where an edge's two faces are coplanar but move apart, a step plane goes through the edge, square to the face (normal n × dir). Each corner is the meet of three planes, cached by the sorted key triple so that neighbouring polygons share it bit for bit. A face whose two neighbours at a vertex are parallel takes two corners from the step plane of the third edge. Each moved face becomes its polygon of moved corners. Each step becomes a quad [a_e, a_s, b_e, b_s]. The soup is welded within tolerance and must be closed: every directed edge has a reverse twin.
2. **Crossing-loop resolution by winding number.** For each distinct plane, W₊ is the projected winding of the soup's parts strictly above the plane: Sutherland–Hodgman clipping, with crossing points computed in canonical id order so they are reproducible. W₋ is W₊ plus the coplanar polygons' winding. The coplanar segments are cut wherever they cross. Each piece samples both sides at ±δ, with δ a quarter of the distance to the nearest other piece. A piece is kept as boundary where the solid indicator (winding ≥ 1) changes across it: solid below gives a face along +n, solid above a face along −n. Kept pieces chain into loops by the smallest clockwise turn. Outer loops and holes are told apart by signed area.
3. **Gap closes and cell selection.** These come out of step 2 with no separate pass. A slot whose walls cross closes because the two walls' windings add up. A tread pushed past its riser turns the riser over. A step face appears where coplanar halves part. A cell left with no winding drops out.
4. **Assembly.** Vertices are clustered within tolerance, T-junctions split, and collinear degree-2 vertices removed. Each edge must have exactly one use each way. Shells are union-find components. The sign of a shell's volume makes it a solid or a void. A void goes to the smallest solid around it, found by solid-angle winding (Van Oosterom–Strackee). The result is a fresh `Draft` from `body.edit()`: every old entity is removed, then regions, shells, vertices, line edges and plane faces with `Line2` pcurves are added, as `scx_mesh`'s faceted build does. Lineage is `Origin::Face` for a moved face and `Origin::Edge` for a step. The gate (`Scope::Full`) then runs on the result as before.
5. **Empty results.** If no cell is solid, `convex_reach` decides. On a convex body it gives `Collapses { short }` as in OF3a. On any other body it gives the new `OffsetError::NoSolid`, a typed "nothing is left" with no measured shortfall.

**Winding rule (decision).** The kept region is winding ≥ 1 of the raw offset (the positive fill rule).

- *For:* this is the standard rule for raw offset curves and surfaces (Chen and McMains; Zhou et al.; Campen and Kobbelt). It resolves every crossing loop, gap close and cell choice in one pass, with no case list. It is exact on planes, and deterministic, because crossings are computed in a canonical order and the welds are by geometry.
- *Against:* a region inverted twice by a large inward move winds +1 and would be wrongly kept. It is O(n²) in the pieces per plane. It is planar only.
- *Adversarial check:* the L prism at −5 (past its short arm) did keep a spurious +1 cell. Hence a guard: when no distance is outward, each asked face's removal slab (within |d| of the face, over it, on the material side) is computed. A shell whose faces' inner sample points all lie in slabs is dropped, and assembly reruns. A shell with only some faces in slabs is refused as `TopologyChanges`. It is never returned as a wrong solid. With mixed signs the guard is off, so a double inversion there is listed under Open. The split-top tests with mixed signs pass.

**Why not BO12's merge (deviation).** The plan's row says to select cells in BO12's merge. The merge takes valid operand bodies, at most 64 of them, while the raw offset is one self-crossing soup with no valid operands. Breaking it into operands would first need the very arrangement step 2 already does. So cell selection is the winding classification itself, and `scx-offset` gains no `scx-boolean` dependency.

**The pin.** `offset_resolve_crossing_loops` and the pin's step-gap and cut-ball tests were read as a record of the cases only. No numbers were copied. Every expectation is a closed-form volume.

**Sources:** Chen and McMains, *Polygon Offsetting by Computing Winding Numbers* (2005); Zhou, Grinspun, Zorin and Jacobson, *Mesh Arrangements for Solid Geometry* (2016); Campen and Kobbelt, *Exact and Robust (Self-)Intersections for Polygonal Meshes* (2010); Sunday, *Inclusion of a Point in a Polygon* (2001) for the crossing rule; Van Oosterom and Strackee (1983) for the solid angle; Ziegler, and Boyd and Vandenberghe as in OF3a. No other kernel's source was read.

**Tests** (crates/scx-offset/tests/offset_topology.rs, new; each result is held to the check's `Solid`, a closed-form volume, and equal record bytes on a second run):

- `a_split_top_moves_one_half_out_and_in`: a 30×10×20 block whose top is split in two. +2 on one half gives 6600 and −2 gives 5400. Both halves at +2 give 7200. One half at +2 and the other at −2 gives 6000 with a step face 4 high.
- `a_tread_moved_past_its_riser_turns_the_riser_over`: tread +3 gives 6300; +2 gives 6000 with 6 faces.
- `a_slot_narrower_than_twice_the_offset_closes`: all faces +3 close a 4-wide slot, giving 14976 with 6 faces. All faces +1 keep the slot (the LO3 path), giving 8316.
- `an_l_offset_inward_past_its_short_arm_keeps_the_long_one`: −3 gives 112 with 6 faces, −2.5 gives 225, and −5 gives `NoSolid`.

The 12 tests in `offset_executive` and `offset_topology` pass. No test was removed or changed.

**Costs** (throwaway release timer, removed; median of 21 calls; server load low). Only refusal paths gain work. A body LO3 and the gate accept never reaches `planar_offset`.

| case | before | after |
|---|---|---|
| block top +2 (LO3 path) | unchanged | 269 µs, work 8 |
| slot all +1 (LO3 path) | unchanged | 512 µs, work 40 |
| split top +2 | refusal `TopologyChanges` | 537 µs, work 1506 |
| tread +3 | refusal | 496 µs, work 1218 |
| slot all +3 | refusal | 392 µs, work 2222 |
| L all −3 | refusal | 328 µs, work 1318 |
| L all −5 | refusal | 69 µs, `NoSolid` |

Budget is charged per corner, per clipped polygon vertex, and pieces × (segments + 1) per plane, and `Stop` is polled per plane.

**Open.**

1. Curved bodies. The pin's step-gap cases (a half cylinder side, a sphere cap or a cone over a step) and its cut-ball cap need a curved soup and curved arrangements. They still refuse as before.
2. Double inversions under mixed-sign distances. The slab guard covers inward-only asks.
3. Singular corners: a parallel-neighbour vertex of degree above 3, and four or more planes through one point. These are refused as `TopologyChanges`.
4. The gate is not narrowed. `Scope::Full` still runs on both paths and is most of the cost.
5. The arrangement and vertex clustering are O(n²) per plane. A sweep or grid is needed once faces have hundreds of edges.
6. A `Draft::finish` refusal maps to `TopologyChanges`, losing its cause.
7. Carried over from OF3a: tangent meets (SM6b), the non-convex reach measuring a shortfall for `NoSolid`, and OF3n.

**Fix after merging main (the OF5 L shell, 11-30).** After main (with OF5) merged in, `offset_shell::an_ell_shells_round_its_inside_corner` failed: its −6 shell of the L (arms 10 wide, top open, `Join::Extend`) expected `TopologyChanges` and got `NoSolid`. The test was wrong against truth, not the resolution. With extended faces the cavity is the L inset by t: the square [t, 20 − t]² less the part beyond (10 − t, 10 − t), area (20 − 2t)² − 10², depth 10 − t. That is empty from t = 5 on, so the cavity vanishes rather than changing topology. OF3a refused it as `TopologyChanges` only because it could not tell. Probed against this closed form, the shell gives 2736 at −4, 2884.5 at −4.5 and 2979.396 at −4.9, all exact, and `NoSolid` at −5.5 and −6. The test now expects `NoSolid` at −6 and adds the −4.5 volume. The docs of `shell` list `NoSolid` (a non-convex cavity that vanishes; the room is not measured, Open 7). No code path changed, so no work is added.
## FX3 as built (11-30)

Four small fixes left Open by merged work, one commit each. Sources: the hull code's own derivation (Bezier control hull, Piegl-Tiller ch. 1 and 4 on weights as a free homogeneous scale), the stitch's lineage records (`scx-brep` `Changes`), research 74 §68.7, 75 §13.90, and the pin's `local_operation` rows (81 §54). No other kernel was read: each fix is internal.

**1. `Curve2::extent_over` on a uniformly scaled weight set (scx-curve).**
- Cause: `hull::controls` ran de Boor's recurrence on the weights as stored. At 1e-300 the products `w * alpha` fall to subnormals or zero (so the piece hull had `w.lo <= 0`, and the interval fallback was infinite: `None`); at 1e300 the products overflow into an interval that is not finite or is hopelessly wide (box 91.8 against a true peak of 44.05).
- Fix: each piece takes its weights times the power of two that brings the largest of its `p + 1` weights into `[1, 2)` (`weight_norm`). The scaling is exact, so the quotients and the derivative `(A' - w' C) / w` are the same numbers a unit-scale curve gives; the weighted points are scaled by the same factor. Non-rational curves skip it.
- Shared fault check: the 3-D `Curve` shares `hull` and is fixed by the same change (new test `a_uniform_weight_scale_leaves_the_hull_alone`, 2-D and 3-D, at 1e-300 and 1e300). `nurbs_invert` reads `controls` for ratios only, so it is unaffected. Surface hulls (`scx-surface` `control_hull`) use the control points and a positivity test, never the weights' size, so they never had the fault.
- `tp_src_d.rs::the_range_of_a_cubic_survives_extreme_weight_scales` is un-ignored and passes.
- Work added on the existing path (rational NURBS pieces only): `p + 1` comparisons per `controls` call and one multiply by the factor per control built, `(p + 1)^2` of them (times `1 + D` for the weighted point). Counted from the code, not timed: the factor is a power of two, so no new rounding enters.
- Difftest (`-E 'test(/curve|interval|extent|nurbs_surface_enclose|invert/)'`): 154 passed. scx-curve nextest: 120 passed. The wasm check is not needed (no scx-num, scx-algo or scx-nurbs change).

**2. `exact_loops` and a reversed polygon (scx-brep).**
- Decision: `exact_loops` stays orientation-agnostic; the refusal is a new opt-in `Draft::exact_face_loops`, `PcurveWriteError::Reversed { lp }` (Refused, `pcurve_loop_reversed`).
- For refusing in `exact_loops`: one function, the contract (01 §2.1) says the outer loop is counter-clockwise, and the BO16 failure was silent. Against, measured: I built it first, and 3 `scx-step` tests (`faces_and_edges_written_against_their_sense...`, `an_edge_of_three_faces_waits`, and the face writer in general) and one `scx-offset` test failed. The STEP builder writes a face's loops as the file gives them, asks `FaceRecord::is_bounded_region`, and turns the face when the loops prove it inside out (`write_faces`): the writer there is also the probe, so it must write a clockwise loop. `exact_loop` (one loop alone, to sort loops into faces) likewise needs holes. Orienting instead (reversing a clockwise first loop) would change the face's region (holes in the whole domain become the face), which is a decision about the face the writer cannot make.
- `exact_face_loops` writes as `exact_loops` does and then refuses when the first loop's polyline area in uv (8 samples per curved use, ends for a line) is negative AND the face boundary's certified sign says the region is not bounded by an outer loop. A sliver whose sign does not show is passed on to `finish`'s `LoopOrientation` check, never refused here. The certified sign is only computed when the cheap area is negative, so a correct polygon pays the polyline alone, and `exact_loops` pays nothing.
- Adopting it: builders that wind their own polygons (the boolean section and trim helpers, scx-make assembly) can switch; that is not done here (Open). The test `a_first_loop_wound_clockwise_is_refused` covers a square on a plane both ways, the same polygon from the back (surface turned: accepted), an inner clockwise loop after an outer one (accepted), a hole alone (`exact_loop` accepts, `exact_face_loops` refuses), and `exact_loops` accepting the clockwise loop.
- Work: existing paths add none (`exact_loops` is unchanged).

**3. `Built` edge and vertex maps on a stitched body (scx-step).**
- Filled, by `through`: the stitch's lineage names where each sheet entity went in four ways, all read. A new entity's `origins` (`Operand(_, e)` or a part-of origin), a survivor's `merged.absorbed` and `taken`, `coincident` entities (a vertex found lying on another), and a kept entity's own id. A file entity is listed for each result entity its copy ended in (a cut edge: every piece), in the file's first-used order. A file entity two faces share has two copies (one per sheet) that sew to one result entity, so the result entity is listed once per file entity that stands for it.
- Found while building: `merged` alone is not enough (the vertex lineage lives in `coincident` and `origins`); the first version lost 8 of 24 vertices until `coincident` was read.
- Test (added to `a_solid_with_small_edge_gaps_is_closed_by_close_gaps`): the gapped box has 24 file edges and 24 file vertices, each listed once; each of the 12 result edges is reached by 2 file entities, each of the 8 vertices by 3.
- Work: only the stitched path (`close`), after the stitch: one pass over the result's edges and vertices into a `BTreeMap`, plus a linear search of `merged` and `coincident` per result entity. No existing path changes; a good file pays nothing, as before.

**4. `replace_faces` on a whole torus (scx-local).**
- The test `a_torus_given_a_wider_coaxial_torus_grows_to_it_with_the_same_topology` already passes at the seed: LO3s (e645b421) gave `replace_faces` its sphere and torus walls and the ring torus's lone seam vertex, after TP-src-c ignored the test. Run with `--run-ignored all`: counts unchanged, volume `2 pi^2 R r^2` (R 3, r 1.5) to 1e-9, class Solid. No code changed; the ignore is removed.

**Checks.** fmt clean; clippy `-p scx-brep -p scx-step -p scx-local -p scx-curve --all-targets -D warnings` clean; nextest of scx-brep, scx-step, scx-local, scx-curve, scx-offset: 575 of 576 passed. The one failure, `scx-offset::offset_executive::a_sphere_past_its_radius_collapses_and_its_seam_is_typed` ("not the seam: Ok(0)"), fails the same with every FX3 change stashed or the hull change reverted, so it is not from this work (not run on a clean main checkout). scx-make, scx-taper, scx-bodyq and scx-boolean (all but `algebra`, 363 tests) passed with the first, refusing, version of item 2; the final version leaves `exact_loops` unchanged. `xtask lint`: passed.

**Open.**
1. `a_sphere_past_its_radius_collapses_and_its_seam_is_typed` fails at the seed (above): its owner should look.
2. Builders that wind their own polygons could use `exact_face_loops` (boolean section, trim and split helpers; scx-make assembly) so BO16's silent no-cut becomes a typed refusal.
3. `exact_face_loops` decides only by the first loop; a face whose loops are all holes with a sign that never shows is left to `finish`.

## OF5 as built (11-30)

**Landed (the first sub-step: shell on plane, cylinder and turned bodies; thicken and sheet offset of one plane face).** Three functions in `scx-offset`, built on OF3a's `offset_faces`:

- `shell(&Brep, open: &[FaceId], thickness: Length, Join, &mut Cx) -> Result<Done<Shelled>, OffsetError>`. A negative thickness puts the wall inside the body, a positive one outside it (the sign rule of `offset_faces`: positive grows).
- `thicken(&Brep, Thicken, Join, &mut Cx) -> Result<Done<Thickened>, OffsetError>` with `Thicken::{Out(Length), In(Length), Both { out, inside }}`, along and against the face's natural normal.
- `offset_sheet(&Brep, distance, Join, &mut Cx) -> Result<Done<Offset>, OffsetError>`: a solid has every face offset (`offset_faces` of all of them); a sheet of one plane face moves along its natural normal.

New errors: `OffsetError::{WallTooThin { face: Option<FaceId>, room, asked }, Thickness { value }, NotSolid, NotSheet, AllOpen, Defect(OffsetDefect)}`, `OffsetUnsupported::{Shell(ShellWhy), Sheet(SheetWhy)}`, `ShellWhy::{OpenFacesMeet { edge }, RimSplits { face }, Shells}`, `SheetWhy::{Faces { count }, NotPlane { face }, Edge { edge }}`, and `OffsetDefect::{Finish, Pcurve, Table, Lineage, Transform, Geometry}`. Each has a stable name (`offset_wall_too_thin` and so on) and a kind: the refusals are `Refused`, the shapes not built are `Unsupported`, and `Defect` is `Defect`.

**How the shell is built (decision).** The wall's other side is `offset_faces` of every closed face by the thickness, with the open faces left where they are. Its topology is the body's, or it is refused. That offset is written straight into the body's own draft, with no Boolean.

- Inward: the offset (the cavity) is copied in. Each face's sides are turned so its old void side faces the wall's material.
- Outward: the offset is copied in as the new outside, and the body's own faces turn round to line the cavity.
- Closed (no open face): the lining is its own shell round a new void region.
- Each open face becomes the rim. It keeps its id and gains the cavity's loop on its plane as a hole (inward). Outward, it takes the grown face's loop as its outer loop and its own loop, reversed, as the hole.
- The result goes through OF3a's gate: plane loops read as regions, and `scx_check` `Scope::Full` finds no `FacesCross`.
- *For:* exact wherever `offset_faces` is exact, with no intersection work beyond the offset itself. Every id of the body is kept. The new records have true lineage: each copied face, edge and vertex is `Origin::Offset` of the entity it offsets, and an open face is a kept face with `Touch::Boundary`. That is what the pin's `offset_history.rs` asks for. The cost is about 3x `offset_faces` alone (below); a Boolean of the body less the cavity would add a full face-pair intersection pass on top of the offset.
- *Against:* it covers only shells whose cavity keeps the body's topology. A pin thinner than the wall, a cavity that would split or reach through, and a rim with more than one cavity loop are refused, not resolved. A Boolean route (body minus cavity) would get the open-face rims for free once the cavity existed, but it needs the cavity to exist, which is the same limit.
- *Adversarial check:* could the copied cavity cross the body's outside while the topology is kept (a wall thinner than zero somewhere that no face collapse names)? The gate finds it: `FacesCross` gives `TopologyChanges`, never a self-crossing body. An L-prism at wall 6, past half an arm, is refused that way in the tests. Could an open face's cavity loop leave the face? The cavity face is on the same surface (checked: `surface ==`, otherwise `RimSplits`), and the gate's plane-loop read finds a hole outside its outer loop.
- *Sources:* the pin's `O/offset.rs:440-620` (shell and thicken wrap `shell_brep_full` and `offset_brep_simple`; symmetric thicken moves the sheet back by half first) and its tests as cases; Rossignac and Requicha, "Offsetting operations in solid modelling" (CAGD 3, 1986), from memory and not re-read, for the definition of a shell as the body less its inward offset; our own `scx-make` assembly for the shell and region layout of a hollow. No other kernel's source was read.

**Wall room (decision).** A wall that does not fit is `WallTooThin { face, room, asked }`. `room` is the largest wall that fits and `asked` is the thickness asked, both as positive lengths.

- A face whose surface collapses (OF2's `Collapses { at, .. }`, for example a cylinder's radius) names that face, with `room = |at|`.
- A convex body of planes whose offsets miss each other (OF3a's reach, `Collapses { short }`) has `face: None` and `room = |t| - short`.
- *For:* the caller gets the number it needs to pick a thinner wall, and which face stops it when one face does.
- *Against (deviation):* the plan's row named `WallTooThin` without a shape. `face` is an `Option`, because the reach's answer is a property of the whole body and no single face can be named honestly.
- *Adversarial check:* the 30 x 20 x 10 block open at the top has room exactly 10. That is half its least width (20/2) and also its height from the bottom alone (the top does not move). The reach gives 10 there, and the test asserts it. The thin pin (radius 0.15, wall 0.18) names the pin's wall with room 0.15.

**Thicken (decision).** Built for a sheet of one plane face bounded by lines, arcs and circles. The solid is a prism:

- the face is kept;
- a copy of it is moved along the natural normal (the copied face, edges and vertices are `Origin::Offset`);
- each edge gets a wall (`Origin::Edge`): a plane on a line, or a cylinder about the circle's axis on an arc or a circle, its seam at the counter-clockwise-first end;
- each vertex gets an upright edge (`Origin::Vertex`);
- `Both` first moves the draft back by `inside` (the face is then `Touch::Geometry`), so `Both { out: t/2, inside: t/2 }` is symmetric about the sheet;
- the work in the report is one unit per record written.
- *For:* exact, with no intersection at all and every id of the sheet kept. A sheet of one face is the common case (the pin's tests all are).
- *Against:* several faces and curved faces are refused (`SheetWhy`). A curved sheet needs `offset_faces` of a sheet, with walls ruled between the two edges.
- *Adversarial check:* do the walls face out on holes? Each wall's front is the right of the use's travel seen from the natural normal, which is outward on a counter-clockwise outer loop and into the hole on a clockwise hole. The holed plate (a circle hole, so a concave cylinder wall) holds its closed-form volume and the check's `Solid`. `Join` is kept as a parameter for the curved case, and only `Round`'s refusal reads it for now.

**offset_sheet (decision).** For a solid it is `offset_faces` of every face, so a block grows by 2d in each direction. For a sheet of one plane face it is a translation.

- *For:* one entry point, as the pin has (`O/offset.rs:618`). It is not OF7's `offset_sheets` (merged alongside), which copies a body's faces out as a stitched sheet (the pin's `offset_surface`); the names differ by one letter, so the docs of each say which.
- *Against:* a curved sheet's offset is `offset_faces` work on a sheet, and `offset_faces` reads solid sides. It is refused as `SheetWhy`.

**Work counts.** No existing path does more work: `join::gate` became `pub(crate)` and nothing else changed. The new functions' own costs, as release medians of 41 runs on a build machine (throwaway timer, not committed):

| case | `offset_faces` alone | new function |
|---|---|---|
| block 30x20x10, wall 2, closed | 376 µs | `shell` 1184 µs |
| block, wall 2, open top | 236 µs | `shell` 726 µs |
| cylinder r5 h10, wall 1, open top | 278 µs | `shell` 821 µs |
| plate 30x20 | — | `thicken` 19 µs (work 19) |
| rounded plate 30x40 r6 | — | `thicken` 52 µs |
| plate, `Both` | — | `thicken` 23 µs |

The shell's extra time is the copy plus a second gate on the result (the `Scope::Full` check), which dominates. A narrower gate over only the new face pairs is Open, as it is for OF3a.

**Tests** (crates/scx-offset/tests/offset_shell.rs, 16, all new, every expectation in closed form; each result is held to its volume, the check's `Solid`, and equal record bytes on a second run):

- `a_block_shells_to_its_closed_forms`: 30x20x10 at t ∈ {1, 2, 3.5}, inward/outward and open-top/closed (abc - (a-2t)(b-2t)(c-t) and so on). This ports the pin's block cases.
- `a_closed_shell_has_a_void_region`: counts 12/24/16; the open top has two loops.
- `a_block_open_at_two_opposite_faces_is_a_tube`.
- `an_ell_shells_round_its_inside_corner`: the L-prism's inset-L cavity; at wall 6, `TopologyChanges`.
- `a_cylinder_shells_open_at_its_top`: r5 h10 at t ∈ {1, 2.5}, open, closed and outward. This ports the pin's cylinder case.
- `a_turned_pin_shells_while_the_wall_fits`: a revolved base and pin at wall 0.1.
- `a_pin_thinner_than_the_wall_is_wall_too_thin`: the pin's thin-feature case, with `face = pin wall` and `room = 0.15`.
- `a_wall_with_no_room`: block wall 15 gives room 10 with `face: None`; cylinder wall 6 gives the wall face with room 5.
- `shell_refusals_are_typed`: `AllOpen`, `Thickness`, `NotSolid`, `Repeated`, `OpenFacesMeet`, `Join::Round`.
- `a_shelled_cube_carries_its_lineage`: the pin's `offset_history.rs` cube, at 1000 - 8·8·9. Every face is kept, the top has `Touch::Boundary`, the 5 new faces are `Offset` of the 5 closed faces, and the 12 edges are kept with 12 `Offset` edges added.
- `a_plate_thickens_each_way`: `Out`, `In`, symmetric `Both` and unequal `Both`, with vertex heights at the span's ends and counts 6/12/8. This ports the pin's plate case.
- `a_rounded_plate_thickens_to_its_prism`: 30x40 with r ∈ {2, 6, 14} and t ∈ {2, 104}, area lh - (4-π)r², counts 10/24/16. The pin's radii do not fit a 30-wide plate, so the radii are our own.
- `a_disc_and_a_holed_plate_thicken`: πr²t with counts 3/3/2; (lh - πr²)·t for the holed plate.
- `a_thickened_sheet_carries_its_lineage`: the pin's history sheet. The face is kept, one `Offset` copy, the walls `Edge(e)` for each edge, and `Both` touches the face's geometry.
- `thicken_refusals_are_typed`: `Thickness` (zero, negative, NaN, a negative part), `NotSheet`, `Sheet(Faces { count: 2 })`.
- `offset_sheet_grows_a_solid_and_moves_a_sheet`.

Not ported:

- the pin's ball offset as a sheet (a sphere is a solid here, and its offset is OF3a's);
- the Y-sheet thicken (several faces: `SheetWhy::Faces`);
- the #865 plate's `offset_sheet` (it needs crossing loops, OF3b).

No test was removed or weakened.

**Bugs found:** none in existing code.

**Check tails:** listed in the hand-back of this branch: fmt clean, clippy `-p scx-offset --all-targets -D warnings` clean, nextest `binary(offset_shell) | binary(offset_executive)` passed, and `xtask lint` passed. Difftest was not run: no compared code changed, and scx-offset is not compared.

**Open.**

- Thin features: take off a feature thinner than the wall, shell, and put it back. They are `WallTooThin` naming the face for now.
- Shells whose cavity changes topology, which need OF3b's crossing loops and gap closes.
- Open faces that share an edge (`OpenFacesMeet`), and a rim with several cavity loops (`RimSplits`).
- A body that is already hollow (`Shells`).
- A sheet of several faces or a curved sheet, for both thicken and `offset_sheet`.
- `Join::Round` (OF4).
- A narrower result gate.
- Non-analytic faces, as `offset_faces` refuses them.

## FX4 as built (11-30)

Two items TP-src-e (81 §56) left open: `scx_planar::simplify` of a closed loop, and `split_faces` with a quadric tool. Both ignored tests are on and pass (`scx-planar/tests/tp_src_e.rs::a_square_of_nodes_is_its_four_corners_whichever_node_it_starts_at`, `scx-boolean/tests/tp_src_e_split.rs::a_cylinder_tool_splits_the_faces_it_crosses`); the two test files are copied from branch `tp-src-e`.

Sources: the pin's `simplify_lines` and `split_faces` (`O/split.rs:282`, tool set below), the pin's `split/tests.rs::faces_by_a_cylinder`, Douglas-Peucker (Ramer 1972, Douglas and Peucker 1973), the sheet recipes of scx-make's cylinder, cone and sphere, and Patrikalakis-Maekawa on quadric sections. No code from a non-permissive source.

### 1. `simplify` of a closed loop

**Bug.** A closed loop of lines was thinned from its first vertex and the vertex farthest from it, both kept as run ends. A seam inside a straight run therefore stayed as a collinear vertex: the five-node square started at node 1 gave 5 segments, not 4.

**Fix.** `loop_start` chooses the cut: a loop with a non-line starts at the first non-line (as before); a loop of lines only that chains end to start starts at its lexicographically least vertex (x, then y; the first such vertex if repeated); anything else is left as given. That vertex is an extreme point of the loop, so it cannot lie inside a straight run and is a corner of every simplification. The existing farthest-vertex split then runs from it. The farthest vertex from an extreme point is itself extreme, so both split points are corners. The output is the same segments in the same order whichever vertex the loop is given from.

Decision (proposed ruling): the cut is the least vertex, not the sharpest corner.
- For least vertex: it is always a true corner, with no tolerance reading; it is one `min_by` pass, and a rotation-invariant total order (`total_cmp`) fixes it.
- Against: it is arbitrary, so the output starts at the lower left, not where the drawing started. The first vertex of the input is no longer kept as a run end unless it is a corner.
- Adversarial check: ties between equal least vertices (a loop touching itself) break by the input order, so a self-touching loop is invariant only up to which touch comes first; that loop is invalid as a region anyway. A coarse `dist` that makes the loop touch itself is `Region::new`'s to say, as before.
- Sharpest corner was rejected: it needs a turn-angle compare and ties for a regular polygon, and at a coarse tolerance the sharpest vertex can still be dropped by Douglas-Peucker.

**Callers.** `simplify` has no caller outside `scx-planar`'s own tests (greps over crates and difftest; scx-difftest does not compare it). So no other output changes, and difftest was not needed.

**Counts.** The 20 starts of the five-node square at 1e-6: before 4 starts gave 4 segments and 16 gave 5; after all 20 give 4. A 20 000-node loop at 1e-3: 1024 segments before and after; the added work is one chained check and one min scan, O(n), against Douglas-Peucker's n log n or worse (3.6 ms after, 8.6 ms before in release, noise; no regression). The mixed-loop path is unchanged.

**Tests.** The two TP-src-e tests (the corner starts, then every start), the node moved 1e-3 off its side, and new `a_closed_loop_simplifies_alike_from_every_start` (an L of 11 nodes, a node 1e-4 off its side kept at 1e-6 and dropped at 1e-3, all 11 starts equal to the same segments, closed, every node within the tolerance).

### 2. `split_faces` with a cylinder, cone or sphere tool

**Pin's tool set.** The pin's `Tool` is any record surface over a domain (plane, cylinder, cone, sphere, torus, spline); each tool cuts every face it has left, in turn, and a plane gets its own exact section. Ours takes a `&Surface`, unbounded, so the quadric tools are the three kinds the task names; a torus and NURBS stay refused.

**Design.** A quadric tool becomes one sheet face on its surface, cut down to reach past the body's box, and then goes down the same stages as a sheet tool (`quadric.rs`, `Held::Made`). Stages 1 to 5, the crossing step and the lineage are unchanged.
- A cylinder is the wall from twice the box's reach below the box's middle along the axis to twice above it, with the seam ruling and two rim circles.
- A cone is the nappe the surface's domain holds (`Cone::domain`, from the apex along the nappe of the circle of radius r): apex with its collapsed edge, the seam, and a rim twice the box's reach past the box's middle. The other nappe is not met; `a_cone_meets_only_its_own_nappe` fixes that.
- A sphere is the whole surface: seam meridian and two poles.
- The surface is re-framed with the sense folded in (z along the points' axis), so a reversed cylinder is the same cut (`a_reversed_cylinder_cuts_as_the_forward_one`). The loops are scx-make's, counter-clockwise in uv, which `Draft::exact_loops` pcurves exactly.

Decision (proposed ruling): the tool is a bounded sheet from the existing `Tool::Surface`, not an infinite-surface mode in stage 1.
- For: no change to stages 1 to 5 for any existing tool; the same code path as a user sheet; closed forms only; the reach is a function of the box, so a miss costs one pair test on boxes.
- Against: a sheet's rim circles are real edges that stage 1 reads, and the reach is a number chosen twice the box radius, so a tool is never exactly infinite; if a caller asks for faces far larger than the body's box the choice is the box of the body, not of the asked faces (they are the body's, so the same).
- Adversarial check: rims and apex lie outside the body's box by at least the reach, so no face pair, and no point, can touch them; and the cone's nappe edge case was tested (apex inside the body's height).

**Bug found and fixed in the same path: a tool's seam lying in a face.** A quadric's seam ruling lies in a plane of the body when that plane contains the axis (a cylinder on the cube's edge) or is tangent to it (radius 5 on a cube of side 10). Stage 4 keeps that stretch as an edge lying in the face (`Lying`), not as a section, and `split_faces` ignored lying pieces, so those faces were not cut: the corner cylinder gave 9 faces not 10, and the tangent cylinder 17 not 18, with the top's vertices placed for a cut the side never got. `split_faces` now turns a lying piece of a surface tool's own edge (side B, `along` none, asked face) into a cut with the edge's curve over the piece. This applies to any `Tool::Surface`; sheets are not changed.

**Counts of added work on existing paths.** Over the 84 tool passes of the split-face tests (`split_faces`, `tp_kernel_split`, `tp_kernel_contact`, `tp_src_e_split`): 67 are plane tools, each seeing one loop over `ff.lying` with 0 pieces in 65 passes and 1 in 2, none converted; the other 17 are sheets and quadrics, and the only 2 conversions are the corner and tangent tests' tool. Sheets are untouched. So no added work for plane or sheet tools beyond an empty-list loop. New cost: the tool sheet is 3 to 6 edges and one face, built in microseconds; each test above runs in under 50 ms in the dev profile.

**Tests (all closed forms, each also through `scx_check::contract`).** The cylinder through the cube (discs of 9 pi, 100 - 9 pi, 8 faces); reversed sense; tilted 30 degrees (ellipses of pi r^2 / cos 30); a miss (body unchanged); a sphere of radius 6 about the cube's middle (11 pi on all six faces); cones narrowing and widening (discs of 16 pi and 4 pi / 9 by their radii at z = 0 and 10); one nappe only; a plane and a cylinder together (halves of 4.5 pi and 50 - 4.5 pi, four pieces on each end); the corner cylinder (quarter discs of 9 pi / 4 and sides 30 and 70, 10 faces); the tangent cylinder (four corners of 25 - 25 pi / 4, a disc of 25 pi, sides in halves of 50, 18 faces); a sphere cutting a bar (discs 11 pi, annuli 5 pi, wall caps and the band, 7 faces, volume 160 pi).

**Test changed.** `scx-boolean/tests/split_faces.rs::refusals` read a sphere tool as its example of an unsupported surface; a sphere is now a tool, so the same case reads a torus (still `Unsupported(Split(Surface(Torus)))`). The test proves a surface that is not a tool is refused by kind; its power is the same. `scx-boolean/tests/split.rs` is unchanged: `split` (one tool, two sides) still takes a plane only.

**NURBS tools.** Not contained, so Open: a NURBS face is `BooleanUnsupported::Nurbs` at stage 4 for every pair, and a bounded NURBS sheet needs the general intersector's certified curves through stages 5 and the crossing step. Torus is a contained change (4 edges, the periodic-both-ways face) but it was not asked and its sections with planes are quartics that stage 4 does not have in closed form; Open.

**Checks.** fmt clean; `cargo clippy -p scx-boolean -p scx-planar --all-targets -D warnings` clean; nextest `binary(tp_src_e_split) | binary(split_faces) | binary(tp_kernel_split) | binary(tp_kernel_contact) | binary(split) | binary(join) | binary(tp_src_e)` 77 passed (1 skipped, an unrelated ignore; the two ignores this branch set out to lift are on); scx-make `split_by_sheets` and scx-local `tp_kernel_untrim` (callers) 6 passed; `xtask lint` passed. Difftest not run: neither `simplify` nor `split_faces` is compared, and no compared crate's code changed. The wasm check was not needed (scx-num, scx-algo, scx-nurbs untouched).

**Open.**
- NURBS and torus tools (above).
- A sheet tool's own edge lying in an asked face is still ignored (the new cut covers surface tools only).
- Two quadric tools whose cuts cross on a face are answered only where the existing crossing code answers (a plane with a cylinder is; two curved cuts on a curved face are `Crossing`).
- The cone's other nappe is not a tool; a caller who wants a double cone passes two cones.
## BL-ins as built (11-30)

Picks up BL17c Open 6. Part (a), blends on a closed single-vertex rim, is built. Part (b), an arc whose ends meet curved boundary edges (`Unrolled NotLine`), is still open (below).

**What failed.** A closed edge has one vertex `v` at both ends. Its `FaceEnd::Join` rib at the run's start is shared, so the blend face's seam is that one rib. A cylinder's wall from `made::cylinder` or the boolean has its own seam edge running from `v` down the face. `reend` moves the seam's end to the rail vertex, and it needs that vertex within the reach of the seam. On a rim square to the axis, and on the cone and sphere cases, the round's section through `v` lies in the seam's plane, so the rail's start foot is on the seam. On the tilted bar (a plane at 20° cutting a radius-5 bar) the section through `v` is turned. The wall's rail leaves `v` about 0.45 mm round from the seam, and insertion was `InsertError::Trim { edge: seam, vertex: v }`. This happened for every size, which is why BL17c could only test its held chamfer at the trace.

**Decision: split the closed rail where it crosses the seam (option B).**
- Option A, as in the pin (`blend/join.rs`, `make_join_topology` with `SM_FV_RAIL_X_EDGEUSE`): move the join section so it lies where the rail crosses the side edge. For: the topology stays minimal (one rail edge per support). Against: the trace starts at `v`, so the run has to be re-traced or re-parametrised to start at the crossing. A closed run has no free end to slide. The pin allows at most one such edge per side, and on a closed run the two supports' seams can lie at different places, so one join cannot sit on both.
- Option B (chosen): the rail is still traced from `v`. `Insert::crossings` finds where each support's closed rail crosses each other edge of that support at `v`, and `rails` splits the rail edge there. The pieces share the rail curve and its pcurves, each over its own run, and the seam is re-ended at the cut vertex as before. For: it is local to insertion; there is no trace change, so the rib is unchanged; it handles a seam on either or both supports; and a rail whose end already meets its seam is left as one edge. Against: a seamed support gets one more vertex and edge. A later heal could merge them, but the face stays valid without that.
- Option C: rebuild the wall's seam curve so it passes through the rail start. Against: it moves a support edge the blend does not own, and on a non-ruled face a seam is not free to move.
- Adversarial check on B. (1) Could a crossing land on the rail's own end? The cut is only made when the rail's start foot is more than the reach from the edge, and the root has to lie strictly inside the run. Otherwise it is `Trim` by name, never a zero-length piece. (2) Could the root be spurious, where the rail passes near the extended seam line and not the seam? The root is kept only if its foot is inside the seam's interval and within the reach; of several roots, the nearest is kept. (3) Could the loop order break? The reversed rail on a support runs last to first, and the seam's re-end moves the joint, so `connect` turns the run of pieces after the re-ends so that it starts where the use before it ends. The first failing build caught exactly this (`LoopNotConnected`), and the tests now pass through `finish`. (4) Is it deterministic? A fixed 32-point bracket grid and bisection to an ulp; no sampling-dependent choice.

**Crossing solve.** Signed offset `(R(t) - C(s)) . (C'(s) x N)`, where `C(s)` is the rail point's foot on the seam and `N` is the support normal at the rail's pcurve point. It is bracketed on 32 samples of the run and bisected (at most 64 steps, stopping at an ulp). One budget unit per solve.

**Tests** (`scx-blend` `tests/insert.rs`, new):
- `a_closed_rim_round_meets_the_wall_seam_wherever_it_lies`: the tilted bar with its seam at 0°, 37° and 90° about the axis, round r = 1. Each result is a `Class::Solid` with 4 faces; the edge count is 6 where the rail is split and 5 at 90°, where it is not. Truth: the ball centre runs where the radius-4 cylinder meets the plane offset 1 into the bar. So the wall below the rail has area `2π·5·(6 - 1/cos 20°)`, and the top face is that centre ellipse moved along the normal, area `16π/cos 20°`. Both match to 1e-9 relative (measured agreement about 1e-12). The wall rail's total length and the body's volume (`scx_mass::volume`, 463.6219171806, 7.62 below the uncut bar's 150π) are the same at every seam angle; the volumes agree to about 1e-14.
- `a_held_setback_chamfer_on_a_closed_rim_is_the_same_wherever_the_seam_lies`: BL17c's held chamfer (`Distances` 1 / 0.6 along the top, so `Size::Setbacks`) is inserted on its net at each seam angle. Each result is a solid, and the wall area, top area, rail length and volume (462.4191062532) agree across seam angles to 1e-9. There is no closed form for this face.
- The plain cylinder rim test still passes with its rails unsplit (Pappus volume, contract).

**Contract on these net faces.** Before the merge of main, contract and mass refused the net face (`FaceUnbounded`, `NoBox`; BL17b Open 2). With PF-proc merged, `scx_mass::volume` gives the estimates above in about 80 ms. `scx_check::contract` still fails here, though: `net_volume_sign` stays `SignUndecided` at its cell cap after 20-55 s (debug), for the round and the chamfer, at seam 90° where nothing is split as well as at 0°. So the split does not cause it. The tests check the class and leave the contract out; the sign belongs to scx-mass, so it is listed here and not fixed.

**Work added.** Throwaway counters, not committed. Open edges never reach the new code: the block, concave, mitre, line-and-arc and size tests make 0 calls. The plain cylinder rim (3 inserts) makes 6 `crossings` calls, 3 inversions (one per wall rail) and 0 solves, 0.3-6 µs each, against about 2 ms of insertion. The tilted bar adds one solve per split rail, 40-55 µs.

**Part (b), still open.** I could not rebuild BL17c's `Unrolled NotLine` body on my own. On a line-and-arc block cut by a top tilted 10°, the arc alone is `Corner End(AtSmooth)` (BL10), and the line-and-arc chain is `Geom RibNeedsGeneral` (a rib across a non-analytic pair), before overflow is reached. `plan_overflow` builds `Overflow::Off` only for strip edges that are lines (`At::line`). The curved-strip case needs the strip edge's crossing on a curve (as `crossings` does for a seam, but along a strip face), and needs a body that reaches it.

**Sources.** The pin as reference: `blend/join.rs` (`make_join_topology`, the rail-cross-edge-use rule, option A). Hoschek-Lasser on rolling-ball blends (the centre curve as an offset-surface intersection, used for the truth). No other kernel's docs were read for this step. truck and Fornjot have no closed-edge blend to compare.

**Difftest.** Not run: only `scx-blend` changed, and it is not compared.

**Open.**
1. Part (b): arcs whose ends meet curved boundary edges (`Unrolled NotLine`), and a body that reaches it.
2. `net_volume_sign` undecided on the tilted bar's round and chamfer (contract `SignUndecided`), so their orientation and volume are not certified; and a certified enclosure of the definition's volume (PF-proc's `ProceduralGap`).
3. Merging a split rail back into one edge when a later step removes the seam.
## MS-net as built (11-30)

**Task.** Make the certified volume sign and enclosure fast on many-span rational NURBS nets. PF-proc left two costs. `scx_check::contract` signed the 32-span cubic-law blend body in 7-10 s (`net_volume_sign`). `enclose_net_volume` took about 20 s at width 1, so its test was ignored.

**Built.** All changes are in `crates/scx-mass/src/patch.rs`, with two small helpers in `tseries.rs`. Nothing public changed.

- **Patches.** The surface patch series (`nurbs`) is now the knot span's power form about the box's middle: `S = Σ c_kl (u − mu)^k (v − mv)^l`. The coefficients are found once per call by Cox-de Boor on polynomials in `d = x − m` (`basis`). Every knot difference in it is a constant, so nothing divides by a polynomial. The old form ran Cox-de Boor directly on the box series. The homogeneous point is then divided by the weight's series.
- **Weight clip.** Where the box lies on the span, the weight's constant term is also met with `[min w_i, max w_i]` over the span's local weights. This holds because the basis is a non-negative partition of unity there (`Ser::clip_constant`).
- **Trims.** A NURBS trim or edge curve over a box with no knot strictly inside it takes the same centred form (`curve_centred`, used by `coeffs2`/`coeffs3`). The form is Horner in `d = t − m` over the series, with the same weight clip. The scalar jet path still answers points, boxes across a knot, and boxes whose weight constant may vanish.
- **Truncation contract.** The answer's first `n + 1` coefficients are the same bits at every degree asked: products and the quotient's recurrence only read lower terms, and the fallback choice reads only the constant term. So the `Recent` memo's cut contract holds. A test checks it.

**Why it was slow (profiled with throwaway counters, removed).**

1. *Infinite trims.* The planar faces next to the blend are trimmed by rational cubic NURBS pcurves made of C0 Bezier pieces (311 knots on the cubic case). `jet_over::<Ivl>` over a whole piece runs interval Cox-de Boor on the box, and the weight's enclosure there held zero. Every such cell's coefficients were `(−∞, ∞)`, so every cell on those faces became an infinite range cell: 4 474 of 16 252 range evaluations on the cubic sign, and 204 of 410 in setup alone.
2. *Loose patches.* Interval Cox-de Boor over a box encloses each basis function's whole range independently (the dependency problem), so its width shrinks only linearly with the box. The power form about the middle is a centred form: each term's width is its coefficient times the half-width to that power.

**Decisions.**

- *Centred power form per span, in scx-mass (chosen).*
  - For: exact per-span polynomials, so it is sound by construction, up to outward rounding. It is quadratic-or-better in width, finite over whole Bezier pieces, local to the integrator, and fixes both causes with one mechanism. The coefficients cost `O(p²)` polynomial operations per call, which is small next to the series products.
  - Against: it duplicates span evaluation that scx-nurbs owns, and power-basis coefficients can grow on badly scaled spans (they are about the middle of the cell, not the span, so `|d|` stays at most half the cell).
  - Adversarial check: is the clip sound when the box is only on the span by rounding? The clip applies only when `[lo, hi] ⊂ [k_i, k_{i+1}]` exactly, so a box past the span keeps the unclipped polynomial, which is the span's continuation as before. Could a weight that may vanish slip through on curves? It is refused by the constant-term test, and the jet path answers instead. Surfaces past their span were already the span's continuation, with the engine's `crosses` routing knot-crossing cells to the range path, which is unchanged.
- *Fix `NurbsCurve::jet_over` in scx-nurbs instead (rejected).*
  - For: every caller would benefit.
  - Against: it is wider in scope (scx-nurbs is compared code and wasm-checked), and its point semantics are bit-for-bit pinned by other callers.
  - Recorded as Open.
- *Per-span Bezier extraction with convex-hull bounds (rejected for now).*
  - For: Bernstein bounds are tight and keep the weight positive with no clip.
  - Against: it gives a range, not Taylor coefficients. The engine needs a series for its Taylor cells, so it would only help the range cells.
- *Sign decided at the first width excluding zero.* `sign_of` already does this, so nothing changed. With tight setup values the cubic sign is decided after 3 splits.
- *Sliver bound for cells that straddle a knot only by rounding (not built).* Lines with `u = t` overshoot a knot by an ulp and send the cell to the range path. The width-1 enclosure still spends 1 247 range evaluations there. The targets were met without it, so it is Open.

**Work counts** (debug profile, main box at load 30-45; cells, range/series evaluations, time):

| case | before | after |
|---|---|---|
| cubic-law contract sign | 29 555 cells, 16 252 range (4 474 infinite), 37 934 series, 21.5 s | 857 cells, 204 range (0 infinite), 216 series, 43 ms |
| linear-law sign | 13 570 cells, 6.9 s | 169 cells, 7 ms |
| width-1 net enclosure | 34 066 cells, 16 885 range, 51 145 series, 22.3 s (test 29 s) | 2 822 cells, 1 247 range, 4 590 series, 2.1 s (test 1.0 s in nextest) |
| scx-mass `an_enclosure_across_a_c0_knot_holds_its_closed_form` (the only scx-mass test reaching the changed code) | enclose 516 cells, 128 ms; signs 92 cells each | 160 cells, 11 ms; signs settle at setup, 44 cells |
| scx-mass analytic bodies | — | 0 calls into the changed code (counted), so the same work |

BL-ins's tilted bar (a closed rim round of radius 1 and a held-setback chamfer on a round bar cut by a plane at 20°; `scx-blend/tests/insert.rs` on that branch) was probed with that branch's insertion and this scx-mass. `scx_check::contract` now passes at every seam tried: the round in 4.1 s (seams 0° and 90°) and 6.0 s (37°), the chamfer in 0.44-0.66 s. Before, the sign stayed `SignUndecided` at its cell cap after 20-55 s. That branch's `solid` helper can now ask the contract.

The scx-mass suite's wall times moved within the box's load noise (repeated runs of the same test varied 1.3-3.5 s on both versions).

**Tests.**

- New in `patch.rs`: `a_rational_patch_series_over_a_span_box_holds_every_sample` (a rational surface over a whole span box: finite, and the point and both partials hold 49 sampled jets).
- New in `patch.rs`: `a_rational_trim_over_a_whole_piece_is_finite_and_holds_its_jets` (a rational C0 cubic trim with weights 0.2-5 over whole pieces and a part of one: finite coefficients that hold `C^(k)/k!` at 9 samples; a lower degree gives the same bits).
- `the_net_bodys_enclosure_is_tight_on_a_many_span_net` is no longer ignored.
- No test was removed or weakened.

**Bugs found.** None in the existing code. The infinite rational interval jets are a looseness, not an unsoundness.

**Sources.**

- Read for this task: Wikipedia, "Interval arithmetic". It covers the dependency problem, and the mean-value form as the degree-0 Taylor interval extension about the midpoint.
- Standard texts relied on from background, not re-read here:
  - Moore, Kearfott and Cloud, *Introduction to Interval Analysis* (2009): centred forms and their quadratic order.
  - Piegl and Tiller, *The NURBS Book*: the span-local basis, the partition of unity and non-negativity behind the weight clip, and a span's power-basis form.
  - Makino and Berz's Taylor models: a polynomial about the middle plus a remainder, which the existing `Ser` cells already follow.
- The pin was not the model for this change, and its integrator was not compared. The difftest group `t_mass` is the net.

**Open.**

1. The sliver bound for cells across a knot only by rounding (about 44% of the width-1 range cells).
2. The same centred form inside `scx_nurbs::NurbsCurve::jet_over` for its other callers.
3. The tilted-bar round's contract still takes 4-6 s. It is not profiled, and the sliver bound (item 1) may be most of it.
4. Power-form coefficient growth on spans far wider than the cell is untested at extreme scales.
## OF7b as built (11-30)

Two follow-ups to OF7's Open 1 and 3 and its cost line. Crates `scx-offset` (`sheets.rs`), `scx-mass` (new `closed.rs`, a hook in `enclose.rs`), `scx-surface` (`Cone::slope` made public).

### Part 1: the edge image is proved, not sampled

`certified_image` replaces the three-point line or circle and its nine-point check. The offset moves a point `x` of the source surface to `x + d n(x)`, so for each pair the image of a line or circle is again one, at the same parameter and over the same interval, built from the source curve and the image of its start point (the surface step's own, through the face's pcurve). The table:

| surface | curve | image |
|---|---|---|
| plane | line, circle | translated by the start's move |
| cylinder | ruling (parallel to the axis) | translated |
| cone | ruling (through the apex) | translated (the normal is constant along a ruling) |
| cylinder, cone, torus | circle about the axis | centre moved along the axis, radius changed, by the start's move in its meridian |
| sphere | any circle | scaled about the centre by `\|start' - c\| / \|start - c\|` |
| torus | meridian (tube) circle | scaled about its own centre |

Every other pair is `EdgeImage::Off { surface, curve }` by name (the field `miss` is gone, there is no distance to report): a torus's Villarceau circle, a line on a sphere or torus, a circle off the axis. The structure tests (parallel, on the axis, through the apex, in a meridian plane, and that the start moved in its meridian) hold to `IMAGE` = 1e-9 of the curve's size. Ends of the new edge are the new curve's own points, so vertex and edge agree to the bit.

**Decision: structure at 1e-9, not at the document's resolution.**
- For: an image built from an idealised structure carries the idealisation's error into the sheet; at 1e-9 that is far below the document's 1e-5, so `exact_loops` and the stitch still decide the rest. It is as strict as the old nine-point check, so no body that used to move is refused now. It also gives a fixture: the body validity check lets an edge a hair off its surface through (a gap within 1e-5), and 1e-7 rad of tilt is above 1e-9, so the refusal is reachable on a finished body.
- Against: a boolean's circle edge that is 1e-8 off its cylinder's axis is refused although the document would call it coincident. The document's resolution would take it and bake its 1e-5 into the sheet.
- Adversarial check: nothing in the workspace's bodies is that far off (every `scx-make` primitive is exact to rounding, and the 9 offset_sheets tests, the offset_executive ones and the cone and torus closed forms all pass), and a refusal is typed and names the pair. Open: take the structure tolerance from the document if a caller needs it.

**Fixtures for `Off`.** The only valid edges of an analytic face whose offset is no line or circle are a torus's Villarceau circles; no fixture builds one (a torus face cut by one needs a non-contractible loop). The tests are (1) `an_edge_whose_image_is_no_circle_is_refused_by_name`: a cylinder's and a cone's rim circle tilted by 1e-7 rad (the body still finishes, the rim's gap is 1e-6 under the resolution 1e-5) is refused with `Off { surface: "cylinder" | "cone", curve: "circle" }` through `offset_sheets`, and the same faces untilted, and a tilted face at distance 0 (copied, not moved), succeed; (2) unit tests of `certified_image`: a torus meridian at azimuth 0.7 comes out as the circle of radius `r + d` about the same centre and its points lie on the offset torus to 1e-11, a sphere's small circle on the sphere of radius `R + d`, and a line on a sphere and a slanted circle on a torus are `Off` by kind.

**Sources.** The surface step's own forms (`scx-offset::surface`), the parametrisations in `scx-surface`; closed forms of offset surfaces of quadrics and tori (every text on offsets of surfaces of revolution: the offset of a circle on a surface of revolution about its axis is a circle). No other kernel's code was read.

### Part 2: `outward` on an analytic body

**Profile first.** `scx_mass::outward` of a ball took 33 ms (release, best of 5): 220 cells and 40 596 work units to reach a sign, 130 of the cells over the pole trim `v = const` (the piece whose span is the whole sphere), at order 8, split down to a depth of 6, each at 0.14 ms. The width at which the sign is decided is already the first that excludes zero (`run(|x| x.lo > 0.0 || x.hi < 0.0)`), so deciding earlier has nothing to gain: the cost is the interval Taylor series over the whole span, which is as wide as the surface and splits for its dependency blow-up, not for the answer. A torus took 51 ms (64 640 units), the cylinder 1.4 ms, the cone 2.0 ms, a block 0.36 ms.

**What it is.** A span cell whose trim is a straight iso-`v` path (a `Segment`, a `Line`, or an `AngleLine` along `u` at rate zero) on a sphere, cylinder, cone or torus is the integral of the enclosure's integrand `-(S_z - z0)(S_u x S_v)_z` over a rectangle of the surface's own `(u, v)` (Green's theorem in the cell's own variables: `Phi_t x Phi_s = u'(t)(b - a)(S_u x S_v)` between two constant `v`). For these four kinds the integrand is `g0(v) + g1(v) A(u) + g2(v) A(u)^2` with `A = a cos u + b sin u` and `a, b, c` the world `z` components of the frame's axes (`c` times the sense), so its primitive `P = u G0 + A1 G1 + A2 G2` is closed (`A1 = a sin u - b cos u`, `A2 = (a^2 + b^2) u / 2 + (a^2 - b^2) sin 2u / 4 + a b sin^2 u`, the `G_i` the integrals of the `g_i`, tabulated per kind in `closed.rs`) and the rectangle is four corners in `Ivl`, with no remainder: the cell is exact and never splits (`depth = MAX_DEPTH`, `rem = 0`). The corners are put in the angles the formulas use through the surface's own rational quarter arcs (`2 atan(tau)` on arc `k`, `scx-curve`'s `Arcs`), or, on an angle line, the line's own `start + s t`; the sense multiplies `P` by `-1`; a cell on any other trim (a circle in a plane's uv, a NURBS pcurve, a slanted line) takes the old path unchanged, as does every other surface kind. Rounding: arc angles are padded by `8 eps` (the arcs' own rounded `tan(pi/8)` and the break), and `Cone::slope` is made public to read the stored slope the surface evaluates with.

**Decision: a closed form inside the enclosure's cell, not a separate fast sign.**
- For: the gap strips, caps, balance check and the sum stay the engine's, so the result is the same enclosure (rigorous, refinable to any width) and every existing guarantee holds; nothing new to trust but the primitive, which the unit test checks.
- Against: only iso-`v` trims on four kinds benefit; a plane cap with a circular trim (a cylinder's and cone's caps) still runs the Taylor series. A separate closed-form body volume would be faster still (`O(faces)`) but would have to re-prove the gaps and refuse every other shape itself.
- Adversarial check (the alternative of deciding the sign from the topmost point's normal is cheaper but trusts the shell to be embedded, which the stitch does not prove): the primitive is checked against a Simpson quadrature of the surface's own jet, cut at the arc breaks, to 2e-8 for sphere, cylinder, cone (widening and narrowing) and torus, at a rotated and offset frame, both senses, four rectangles including a backward range and a wrapped one; every `scx-mass` closed-form test (110) passes, among them `every_kind_holds_its_closed_form` and `every_kind_holds_at_random_frames`; the difftest `t_mass` against the pin passes.

**Work and time (release, best of 5, one machine).**

| case | before: ms / work | after: ms / work |
|---|---|---|
| `outward` ball | 33.4 / 40 596 | 1.0 / 1 656 |
| `outward` torus | 50.7 / 64 640 | 1.65 / 2 160 |
| `outward` cone (wall, base cap, apex) | 1.96 / 6 852 | 1.65 / 5 188 |
| `outward` cylinder | 1.42 / 5 908 | 1.8 / 5 908 (no iso-`v` curved trim to close: its rims are on plane caps; noise) |
| `outward` block | 0.36 / 2 328 | 0.47 / 2 328 (unchanged path) |
| `enclose_volume` ball to width 1 | 911 cells, [4188.316, 4189.309] | 55 cells, [4188.345, 4189.235] (the true 4188.790) |
| `offset_sheets` ball (+2) | 16.5 ms | 0.65 ms |
| `offset_sheets` torus (+2) | 25.7 ms | 0.68 ms |
| `offset_sheets` cylinder wall, block top | 13 µs, 7 µs | 13 µs, 7 µs |
| `scx-mass` nextest (109 tests before, 110 after: one new) | 17.1 s (`widths_fall_to_the_floor` 17.1 s) | 5.0 s (5.0 s) |

Added work on existing paths: one `match` per span cell on the trim's and the surface's kind, ahead of the series; cells on other trims pay it and nothing else.

**Tests added.** `scx-mass`: `closed::tests::rectangle_integrals_match_quadrature`. `scx-offset`: `an_edge_whose_image_is_no_circle_is_refused_by_name`, `a_torus_meridian_scales_about_its_centre`, `a_sphere_circle_scales_and_the_rest_are_off_by_name`. None removed.

**Checks.** `cargo fmt --check`, clippy `-D warnings` on `scx-mass`, `scx-offset`, `scx-surface` (`--all-targets`), `xtask lint`, nextest `scx-mass` (110), `scx-offset` lib and `offset_sheets`, `scx-stitch`, difftest `t_mass`. wasm check not run: `scx-num`, `scx-algo` and `scx-nurbs` are untouched.

**Found.** `scx-offset`'s `offset_executive::a_sphere_past_its_radius_collapses_and_its_seam_is_typed` fails on main `e6edff5e` before this change (the offset of a ball by 2 now succeeds where the test expects `ReplaceUnsupported::Seam`); not touched here.

**Open.**
1. A plane face bounded by a circle (a cylinder's or cone's caps) is still on the Taylor path: a closed form for a plane over a circle trim is the same shape (`g` in one variable, the angle linear) and would take the cylinder's `outward` from 1.8 ms to about 0.5.
2. Slanted trims on these kinds (a cylinder cut by a plane, a torus by a plane) are not iso-`v`: they stay on the series.
3. The structure tolerance of `certified_image` from the document's resolution, if a caller meets a coincident-but-not-exact edge.

## BL10 as built (11-30)

**Landed (a sub-step: the AtSmooth cap of a plane round along a line).** A constant circular round on a line edge between two planes that ends at a smooth vertex (the chain stops there, but the edge runs on smoothly into an edge that is not blended) now builds. It ends on a plane cap through the vertex, square to the edge. `RunsOut`, and AtSmooth ends of any other kind, stay `CornerRoute::Unsupported { row: "BL10" }` (Open below).

- `corner::classify`: `End(AtSmooth)` is `Built` when the vertex has one blended edge, the round is a ball radius between planes along a line (`ball_round`, `plane_round`), and `corner::cap` finds the cap. Otherwise it is `Unsupported { row: "BL10" }`, as before.
- `corner::cap(&Brep, &Plan, v, e) -> Option<Cap>` (crate-private) reads the cap off the body. It has the vertex, the cap plane, the two spokes, and the cap's sides. Each spoke runs from a rail's foot at the vertex's spine parameter to the vertex. It is one of two kinds:
  - **lean-away:** the support's next edge at `v` leans away from the round, so the spoke is a new line on the support;
  - **split:** the next edge is a line through the foot, longer than the setback, so it is split at the foot and the spoke goes on its other face.
  Anything else returns `None` and the route stays BL10. That covers an edge leaning over the round (a held cap, the pin's #15437), and one that runs through the foot but is no line or ends short.
- geom: `FaceEnd::Capped { vertex, rib }`, the rib being `round_section(t_v)`. Both rails are cut to end exactly at `t_v`. A rail that leaves its face before `t_v` is the new `GeomError::CapShort { edge, face }`, `Unsupported` (it is the overflow's, BL16).
- insert: `Insert::add_cap` writes the spokes (splitting the next edge with `reend` for a split spoke), closes each host face's loop gap, and adds the cap face on the cap plane. Its loop is rib, spoke, spoke, turned counter-clockwise by signed area. Its lineage is `Origin::Vertex(v)`. The vertex is kept, and the edge that runs on keeps it.
- overflow: an `Overflow::Leaves` whose window lies past a capped vertex's spine parameter is cut off by the cap, and is no longer an overflow (`past_cap`). Before this, a rail that ran past the cap point on the far piece of a split face read as an overflow.

**The cap shape (decision).** A plane through the smooth vertex, square to the edge; the rib is the round's section there.

- *For:* it is exact (the round's section on a plane square to a line spine is its circular arc), and it needs no intersection. It leaves the edge that runs on, and its vertex, untouched. The removed volume is a closed form: the spandrel's area times the capped length. It is the cap the pin builds for this case (`end_at_smooth_vertex`, #2656), and it is the end condition the blend literature calls a cap. Vida, Martin and Várady's survey of parametric blending (CAD 26(5), 1994) and Hoschek-Lasser's blending chapter treat a blend that stops short of the end of its edge chain as needing a terminating cap or a run-out. Both are recalled from memory, not re-read this session. ACIS and Parasolid's public docs describe a "cap" (an end face at a blend that stops) the same way, as an option beside letting the blend run out or roll on.
- *Against:* a cap square to the edge is not the only reasonable end. A designer may want the round to run out along the next edge (a tapering blend, `RunsOut`), which is smoother but needs a net blend with a degenerate end. A cap also leaves a sharp step where the round meets the cap plane. It is chosen here because it is exact and cheap. The run-out stays BL10 Open, and a caller who wants it can't get it yet.
- *Adversarial check:* could the cap plane cut a support's next edge somewhere other than the spoke? Only an edge leaning over the round can reach the cap's side, and `cap` refuses that case (held cap → `None` → BL10). Is the next edge's split right when its far end is within the setback? It is refused: `split` needs length > d + tol. Could a rail end before the cap without being noticed? `CapShort` checks each rail's traced end (its `Boundary` leave or its `RunsOut` trace end) against `t_v` in the outward direction.

**Keep v (decision).** The smooth vertex stays, and the round's ends land on the spokes' feet.

- *For:* the edge that runs on keeps its ids and its geometry, so no other face is touched beyond the support split. It also matches how the vertex reads after the blend: the cap's corner.
- *Against:* the vertex trades the blended edge for the two spokes, so it gains an edge. A later blend of the edge that runs on sees the cap as an end face. That is the right reading, but it is new.

**Sides from support 0 (decision).** The cap face's sides are support 0's, swapped if support 0's front region is solid, so the cap faces out of the material. The normal is −out for a convex edge and +out for a concave one. *Adversarial check:* the tests check `Class::Solid` and the closed-form volume, both of which fail on a flipped cap. The concave case is untested (Open).

**Sources consulted.** The pin's `end_at_smooth_vertex` path and its #2656 and #15437 regressions (the held cap), as reference and lessons. The literature and docs named above, from memory. No other kernel's source was read.

**Work counts** (`Report::work` from `blend`, a throwaway test, not committed; seed e5344a39 against this branch):

| body | before | after |
|---|---|---|
| block, one edge (OnEndFace both ends) | 187 | 187 |
| block, two edges (mitre) | 373 | 373 |
| block, three edges (ball) | 560 | 560 |
| prism, both pieces of a split edge (Plain join) | 232 | 232 |
| prism, one piece of a split edge (a cap) | refused `blend_corner` | 154 |

No existing path does more work. Where no end is AtSmooth, the cap lookups run no extra corner lookups: the corner kinds are read once per run and reused. The cap itself costs 1 unit to find and 1 to insert, plus its records.

**Tests** (crates/scx-blend/tests/end.rs, 4, new). Every case is checked against its closed-form removed volume, `Class::Solid`, its face count and cap face, and bit-equal `scx_record` bytes on a second run.

- `a_line_round_running_on_into_a_tangent_arc_ends_on_a_cap_square_to_it`: the edge runs on into a tangent arc, r ∈ {0.5, 1, 2}. The removed volume is (1 − π/4)·r²·10, with 8 faces, one cap at x = 10, and the vertex kept.
- `a_round_on_part_of_a_split_edge_ends_on_a_cap_at_the_split`: a prism edge split at x = 6, r ∈ {0.5, 2, 3}, removed (1 − π/4)·r²·6. At r = 2 and 3 the far piece's rail passes the overflow exemption; at r = 0.5 it is the run-out trace end.
- `a_round_on_the_middle_of_a_split_edge_is_capped_at_both_ends`: split at 3 and 7, r ∈ {0.5, 1.5}, removed (1 − π/4)·r²·4, with a cap at each end.
- `a_smooth_end_routes_to_the_cap_and_a_chamfer_s_stays_bl10_s`: a Circle end is `Built`; a Chord end is `Unsupported` with `row() == Some("BL10")`.

The scx-record dev-dependency was added for the bytes check. No test was removed or weakened.

**Inventory.** No row in 81-data/inventory.tsv waits on BL10 as P or C-truth. The nearest N rows are `round_ending_at_a_slight_bend.rs`, `round_runs_out_past_its_side_edge.rs`, blend_room's variable rounds, and #2656's `a_tangent_field_edge_at_the_smooth_vertex_keeps_the_cap` and crease caps. They are run-outs, creases (not smooth vertices), variable rounds, or tangent-field curves, so none is covered by this sub-step and none is re-cited. 80's truth row for BL10 (a round that runs out on a smooth face) is the run-out, still Open.

**Bugs found:** none in existing code.

**Check tails:** fmt clean (`cargo fmt --all --check`); `cargo clippy -p scx-blend --all-targets -- -D warnings` finished clean; nextest `binary(end)|binary(corner)|binary(geom)|binary(insert)|binary(plan)|binary(overflow)`: 53 tests run, 53 passed (4 of them `end`); `xtask lint`: passed. Difftest was not run: only scx-blend changed, and it is not compared.

**Open.**

- `RunsOut`: a round that tapers out along the next edge. It needs a net blend with a degenerate point end and the wedge closing.
- AtSmooth for chamfers and chords, laws, rounds on non-plane supports, and arc spines. These stay `Unsupported { row: "BL10" }`.
- The held cap, where a support's next edge leans over the round (#15437). The cap plane must then be trimmed by that edge's face.
- A concave AtSmooth cap is built by the same code but untested.
- A smooth end whose rail leaves before the cap (`CapShort`) is the overflow's (BL16).

## BL11 as built (11-30)

**What landed.** A corner where rounds of both convexities meet (`CornerKind::Mixed`, and `Meet { bend: None }` for three blended edges of mixed bend) is now `CornerRoute::Built(CornerEvent::Mixed)`. Before, it was `ViaSetback { why: MixedConvexity, fallback: Some(ConcaveFirst) }`, refused as BL14d. `blend_with` builds such a corner in two passes. Pass 1 blends every concave chain of the asks on the body. Pass 2 blends the rest on pass 1's body. Edge ids survive pass 1, so pass 2 takes the same ids. Each pass's corners are of one convexity, and each is built by the existing BL8/BL9/BL10 code:

- the concave fillet ends `OnEndFace` on the top face;
- the convex round now runs into the fillet's tangent arc, so it ends `AtSmooth` and gets the BL10 plane cap square to its edge at x = 5 + r.

The changes are the two passes' changes composed with `Changes::then`. The work is the sum of both passes. Each `MadeFace` is renamed back to the chain and ask of the asked plan, sorted by chain. A blend with no mixed corner runs the same single pass as before (`once`), and its work is unchanged.

**Truth** (crates/scx-blend/tests/corner.rs). Both cases use an L prism of height h = 4.

- `a_mixed_corner_is_built_concave_first` (replaces `a_mixed_corner_names_concave_first`; see below). This is the old 3×2, the L notch: the concave inside edge plus one convex top edge, with the third edge convex and not asked. For r ∈ {0.5, 1, 2}:
  - volume = V0 + (1 − π/4) r² h − (1 − π/4) r² (5 − r);
  - vertices on the closed-form patch boundaries: the fillet's tangent point (5, 5 + r, h); the round's rails ending on the cap plane at (5 + r, 5, h − r) and (5 + r, 5 − r, h); the rails' outer ends at x = 10;
  - one cap plane at x = 5 + r with normal along x;
  - `Class::Solid` and the contract;
  - bit-equal `scx_record` bytes on a second run;
  - two `MadeFace`s, both naming ask 0 and the two asked edges.
- `a_concave_edge_between_two_asked_convex_edges_is_built_concave_first`: the concave edge and both top edges, as two asks. For r ∈ {0.5, 1}: volume = V0 + (1 − π/4) r² h − 2 (1 − π/4) r² (5 − r); Solid and bytes as above; the faces name asks [0, 1, 1].

The outer-end vertices sit within the resolution of x = 10 (3.6e-7 at r = 0.5), not on it. That is the existing `OnEndFace` cut, not this row. The vertex check uses the document resolution.

**Removed test, on purpose.** `a_mixed_corner_names_concave_first` asserted that the L-prism Mixed corner routes to `ViaSetback { MixedConvexity, ConcaveFirst { [inside], [top] } }` and that the blend is refused with row BL14d. Both assertions are now false by design. Its corner-kind assertion (`CornerKind::Mixed`) is kept in the replacement, which asserts `Built(Mixed)` and builds the body.

**Decisions.**

1. *Concave first in two passes, rather than the pin's mixed patches.* The pin's `blend_corner/mixed.rs` builds two Coons patches in R⁴ for the case where the rails cross (the peg, #2360), and one Coons patch for the old 3×2.
   - For: every face is a closed form already proven (cylinder, plane cap), and the volume is exact. Nothing new is fitted. The order is decided up front from the plan's bends, so there is no refuse-and-retry. Rounding fills before rounds at a mixed vertex is common rolling-ball practice in the blending literature (Várady et al.'s survey of vertex blends). I recalled this rather than re-reading it for this row.
   - Against: the convex round ends on a plane cap, a G0 step at the cap, where the pin's patch blends smoothly into the fillet. The two-pass body also costs a second plan.
   - Adversarial check: is the cap wrong rather than just different? The 3×2's unasked third edge stays sharp, so the corner is not G1 in either kernel. The cap is the closed form of "round ends at a smooth vertex" (BL10), and the volume matches the hand formula exactly. The smooth wrap is reached by asking the fillet's tangent arc too; see Open.
2. *Split per chain by the plan's bend, keeping each ask's size and section.* An ask that holds both bends becomes one ask per pass. `MadeFace::ask` still names the original ask, so callers see one blend.
   - Against: a caller that relied on `Changes` from one draft now gets a composed `Changes`. `Changes::then` is the kernel's own composition, so this is its contract.
3. *A second pass that meets a mixed corner again is `ViaSetback { Mixed, MixedConvexity }`, not a loop.* That cannot happen with one concave and one convex part, but the guard keeps it total.
4. `Fallback::ConcaveFirst` is no longer produced by `classify`. It stays in the public API for now: removing it and the `fallback` field touches about 40 asserts shared with parallel rows (see Open).

**Work** (budget units, L prism, r = 1, inside + top; throwaway count, not committed):

| case | before | after |
| --- | --- | --- |
| no mixed corner (every existing test) | n | n (same code path; one scan of the routes) |
| L notch 3×2 | refused BL14d (plan only) | 627 = first plan 310 + pass 1 179 + pass 2 138 |
| same, as two caller calls | — | 317 |

Wall time is 26.6 ms against 12.9 ms for the two calls by hand. The first plan, which is needed to see the mixed corner and the bends, is about half the work and is thrown away. Reusing its concave chains for pass 1 is Open.

**Sources.** The pin's `blend_corner/mixed.rs` and the fork_cae8618/issue_1475 3×2 were read as references, and research 76's census for the cases. The concave-first order is the general blending-literature practice, recalled rather than re-read. No other kernel's code or docs were read for this sub-step, which reuses closed forms already built (BL9, BL10). No code was copied.

**Check tails:**
- fmt clean;
- `cargo clippy -p scx-blend --all-targets -- -D warnings`: clean;
- `cargo nextest run -p scx-blend`: 96 tests run, 96 passed, 1 skipped;
- `xtask lint`: passed.

Difftest was not run, because scx-blend is not compared. The difftest's scx-blend use (t_slice7) blends single edges only.

**Open.**

- The smooth wrap with three blended edges: pass 2 asking line + tangent arc + line as one chain gives the torus (major radius rc + rv, minor rv). It fails at finish with `UseEndOffVertex`. At a Plain join between a line run and an arc run, the smooth seam edge between the wall and the fillet is not re-ended to the rails' common end. That is an insert fix, and it would let a caller (or an automatic "wrap" option) ask for the G1 corner.
- The peg (rails cross; 76's `MIXED_CORNER_RAILS_CROSS`): a convex and a concave round continuing each other G1. It goes through the same two passes. Pass 1's fillet then ends at a smooth vertex of the other convexity, which is untested here and refuses by its own pass's name if not built.
- Reusing the first plan's concave chains for pass 1, to drop about half the work.
- Removing `Fallback`, and `ViaSetback.fallback` (always `None` now), in a cleanup once parallel blend rows have merged.

## OF4 as built (11-30)

`Join::Round` for `scx_offset::offset_faces`: the rounded offset of a solid. Outward it is the set of points within `d` of the body (slabs, edge tubes, vertex balls). Inward it is the erosion: the points at least `|d|` inside. Built for faces whose offsets OF2 makes, under every topology OF3a's extended join keeps. OF3b was not merged; see below.

**API.**

- `offset_faces(body, asks, Join::Round, cx) -> Result<Done<Offset>, OffsetError>`. The signature is unchanged; `Round` is now built instead of refused.
- `JoinWhy::Unequal`: two faces whose offsets part across an edge are moved by different distances. No single ball rounds that edge.
- `JoinWhy::Convexity`: an edge whose convexity is not proved, or is not the same along it (read at its middle and at each distinct end).
- `JoinWhy::Round` now means only "not built for this operation": `shell` and `thicken` refuse `Join::Round` by name.
- `OffsetError::Round(scx_blend::InsertError)`: the blend refused a tube or ball. Its kind is the blend's kind, its name `offset_round`, and its source the blend error, which names the row that builds the case.
- `scx_bodyq::convex_mid(body, edge, smooth)`: an edge's convexity read at its middle. Unlike `convex_at` it works on a closed edge (a cylinder's rim), where `convex_at` answers `NoEnd(Closed)`. `convex_at` is unchanged: its tail moved into a shared private `convex_on`.
- `scx-offset` now depends on `scx-blend`. The layers check passes.

**How it is built** (`crates/scx-offset/src/round.rs`):

1. `extend`: OF3a's extended join, unchanged code moved out of `offset_faces` into its own function, without the gate.
2. `gaps`: the edges where the two faces' offsets part. These are edges between two asked faces that are convex with `d > 0`, or concave with `d < 0`. Each must have equal distances, and each gets the radius `|d|`.
3. `scx_blend::blend` on the extended body: one `BlendAsk` per distinct radius, with `Section::Circle`. The blend makes each edge's tube: a cylinder on a line, a torus on a circle. Where three plane rounds meet, it puts the ball (BL9's zero-setback sphere). Where an edge ends on an unasked face, it cuts the tube with that face.
4. The executive's crossing gate on the result.

Lineage is `ext.changes.then(blend.changes)`. A tube is `Origin::Edge` of the old edge, which the test checks.

**Decision (proposed coordinator ruling): Round = Extend + rolling-ball blend of the gap edges, radius `|d|`, then the gate.**

- Why this is exact: a ball of radius `d` touching both offset surfaces has its centre at distance 0 from both faces, so its centre lies on the old edge. The rolling-ball round of radius `d` on the extended join's edge is therefore exactly the edge's tube: the points at distance `d` from the edge, between the two offsets.
  - Outward, the blend takes away the extended corner beyond the tube.
  - Inward, at a reflex edge, it adds back the material the extended join cut that lies more than `|d|` from the edge. In 2D, the erosion boundary at a reflex corner is an arc centred on the corner, with the material outside the disc.
  - Three equal plane rounds meet in a sphere centred on the old vertex: the vertex ball.
- §6f's subset rule follows directly:
  - Only an edge between two asked faces can part.
  - An asked/unasked edge is closed by extending the unasked face, which LO3 already does.
  - A ball comes only where three rounds meet, so only where every face is asked.
- For:
  - Every piece is a closed-form surface (plane, cylinder, torus, sphere).
  - It needs no tangent Boolean. In the plan's "union of pieces", every tube is tangent to two slabs and every ball to three tubes. Tangent Booleans are the hardest case in `scx-boolean`.
  - It is one extended join plus one blend draft, with no merge.
  - Pieces are placed only at gaps, by construction: an overlap edge keeps the extended meet and makes no piece at all. A union would build pieces and then discard them.
  - The operation's cost is linear in the edges that part.
  - Lineage carries through both steps.
- Against:
  - It inherits the extended join's topology. A vertex where more than three faces meet (a pyramid's apex) and a face the extended join loses are refused as `TopologyChanges`, as in `Extend`. A union of pieces would build them.
  - It inherits the blend's corner coverage. Mixed corners, unequal sizes at a corner (the vertex blend), and non-plane balls are refused by the blend's rows.
  - It departs from §6f's literal "join the pieces and finish with one merge". It also departs from the pin's pipe (`OX/p1.rs:1608-1650`), which sweeps a pipe and unions it.
- Adversarial check:
  - Q: Two tubes of edges far apart that collide (a thin slot rounded outward) would not be seen by the blend. A: The final gate is the executive's crossing gate and refuses them as `TopologyChanges`.
  - Q: The extended join alone can spike past a neighbour where the rounded result does not, so gating it would refuse a valid round. A: The intermediate gate is skipped in Round, and only the result is gated.
  - Q: Could a tangent edge be rounded? A: An edge within `SMOOTH = 1e-4` rad of tangent never parts. The gap left unrounded is at most about `1.3e-9 d`.
  - Q: Could an edge be convex at one end and concave at the other? A: Convexity is read at the middle and at each end, and any disagreement is `JoinWhy::Convexity`.
  - Q: Could an edge be rounded on a face nobody asked for? A: Only edges whose two faces are both asked are passed to the blend.

**OF3b not merged.** OF3b's winding-number evaluation is planar and handles topology changes in the extended join. Round's pieces are curved (cylinders, tori, spheres), and Round builds on Extend's kept topology. So OF3b's method would not apply here. Round on top of a changed topology waits for OF3b to land, and then needs its loops on curved faces.

**Sources.**

- The pin's pipe join (`OX/p1.rs:1608-1650`), read as reference: it sweeps a pipe along each edge and unions it. We do not follow it, for the reasons under Against.
- Steiner's formula and the Minkowski sum with a ball: Schneider, *Convex Bodies: The Brunn-Minkowski Theory* (the Steiner formula for a polytope, `M = Σ ℓ θ / 2`).
- Rossignac and Requicha, "Offsetting operations in solid modelling" (CAGD 1986): the rounded offset as the union of the body with slabs, tubes and balls, and the erosion as its dual. That is the decomposition §6f takes. The gap-only placement is our own.
- Rolling-ball blends: Várady et al. on blends, and our own BL8c/BL9 as-built rows (the blend this calls).
- Pappus's theorem for the cylinder rim.

**Tests** (`crates/scx-offset/tests/offset_round.rs`). Every result is checked as `Class::Solid`, encodes to the same bytes on a second run, and reports the same work. Expected values are closed forms, never pin numbers.

- `a_block_rounds_outward_to_its_steiner_volume`: 30x20x10 with d ∈ {1, 2.5, 4}. Checks the Steiner volume; 26 faces, of which 12 are cylinders and 8 spheres of radius d; each ball centred on an old corner; 12 tubes with `Origin::Edge` lineage from the old edges.
- `a_hexagonal_prism_rounds_to_its_steiner_volume`: side 6, height 9, d ∈ {0.5, 2}. Here M = πh + 3πs (walls at exterior angle π/3, rims at π/2). 38 faces.
- `a_block_erodes_to_the_smaller_block`: (a-2d)(b-2d)(c-2d) for d ∈ {1, 2.5, 4.5}, with 6 plane faces. Past half the least width it gives `Collapses`, as with Extend.
- `a_cylinders_rim_rounds_to_a_torus`: r 5, h 10, d ∈ {1, 3}.
  - With the top and wall asked: π(r+d)²(h+d) less the corner square minus a quarter disc swept about the axis (Pappus); one torus.
  - With every face asked: the Steiner volume πr²h + (2πr² + 2πrh)d + (π²r + πh)d² + (4/3)πd³; two tori with major r and minor d.
  - Inward by 2: the smaller cylinder.
- `an_ell_prism_with_its_ends_not_asked_grows_by_its_rounded_section`: §6f.2's concave truth L(A + Pd + (5π/4)d² − d²), with 5 tubes and the ends kept.
- `an_ell_prism_erodes_with_its_reflex_corner_rounded`: L(A − Pt + (5 − π/4)t²), with one fillet tube at the reflex edge.
- `a_block_with_its_bottom_not_asked_is_half_the_rounded_block_twice_as_tall`: the subset rule, with 8 tubes and 4 balls.
- `unequal_distances_across_a_parting_edge_are_typed`: `Join { edge, why: Unequal }` naming the edge between the two faces. Unequal distances across an overlap edge (a convex edge inward) are built, as the extended join.
- `scx-bodyq` `joint.rs`: `convex_mid_reads_a_closed_rim_and_agrees_with_the_ends_elsewhere`.

**Changed test, on purpose:** in `offset_executive.rs`, `the_unbuilt_joins_and_asks_are_typed` asserted that `Join::Round` is refused. It now asserts the built result. Only the top face is asked there, so no edge parts and the volume is the extended join's 1100. Two unused imports went with it. No test was removed or weakened.

**Work.**

- The `Join::Extend` path runs the same code, moved into `extend()` with the gate called after it. Its reported work is equal to the bit on every case below (the base is `e5344a39`), and its time is unchanged within noise.
- Round adds the blend on the gap edges only. Release build, best of 20, on server-class hardware:

| case | Extend before (base) | Extend after | Round | Round work | Round faces (tubes, balls) |
|---|---|---|---|---|---|
| block 30x20x10, all +2 | 0.257 ms, work 20 | 0.256 ms, work 20 | 107 ms | 2256 | 26 (12, 8) |
| block, all −2 | 0.256 ms, work 20 | 0.255 ms, work 20 | 0.268 ms | 20 | 6 (none: no edge parts) |
| cylinder r5 h10, all +2 | 0.296 ms, work 4 | 0.292 ms, work 4 | 375 ms | 4158 | 5 (2 tori) |
| L prism walls +2 | 0.401 ms, work 30 | 0.391 ms, work 30 | 33.5 ms | 945 | 13 (5) |
| L prism walls −2 | 0.403 ms, work 30 | 0.392 ms, work 30 | 7.1 ms | 213 | 9 (1) |
| 32-gon prism, all +1 | 2.27 ms, work 160 | 2.15 ms, work 160 | 752 ms | 14952 | 194 (96, 64) |

Round's cost is almost all `scx_blend::blend` (plan, trace, leaves, faces, corners). It is general machinery that certifies each rail even where the tube is a closed-form cylinder or torus, at roughly 4-9 ms per tube on planes and about 190 ms per rim torus. A gap edge with no part (the eroded block) costs only the convexity reads, about 0.01 ms. That is fine for correctness but far from the fastest correct kernel. A direct closed-form tube and ball builder for plane/plane and plane/cylinder gaps would likely cost under 1 ms. That is Open (first item below), and it is a blend-side speedup (an exact fast path in `blend`'s trace for `ExactRound` classes) that every blend caller would gain.

**Bugs found:** none in existing code.

**Check tails.**

- fmt clean.
- clippy `-p scx-offset -p scx-bodyq --all-targets -D warnings` clean.
- nextest `binary(offset_round) | binary(offset_executive) | binary(offset_shell)`: 32 passed.
- nextest scx-bodyq: 371 passed.
- `xtask lint` passed; `xtask layers`: 35 crates in order.
- Difftest was not run. `convex_at` is not compared, and its results are unchanged (the same code, moved). scx-offset is not compared.
- The wasm check does not apply: scx-num, scx-algo and scx-nurbs are unchanged.

**Open.**

- Speed: Round is 30x to 300x the extended join, because the blend certifies rails it could write in closed form. An exact fast path in `scx_blend` for `ExactRound` line/circle classes on planes and cylinders (skip the march; rails and pcurves are closed form) is the first follow-up.
- `Join::Round` for `shell` and `thicken`.
- Round where the extended join changes topology: vertices where more than three faces meet, faces that vanish, crossing loops. This waits on OF3b, and then needs its loops on curved pieces.
- Unequal distances across a parting edge: a variable or elliptic tube, which needs the blend's unequal corners.
- Corners the blend does not build: non-plane balls (for example a cone apex rim), mixed corners, and the vertex blend.
- Tubes on curved edges other than lines and circles (OF4n, by PK3b).
- Faces OF2 offsets as `Definition::Offset` rounded by the blend on NURBS supports (BL8n).

## OF4f as built (11-30)

OF4f makes `Join::Round` fast. OF4 built the round as the extended join plus `scx_blend`'s general rolling ball on the parting edges. Every piece that ball makes is closed form, yet the blend marched and certified each rail span by span. OF4f adds a closed-form path inside `scx_blend`'s trace and gives the offset gate a crossing-only check.

**Decision: a closed-form path inside the blend (A), not a direct tube-and-ball builder in `scx-offset` (B).**

- For A:
  - Every blend caller gains, not only the offset. A ball along a block edge or a cylinder rim is the commonest fillet there is.
  - The blend's corners, overflow plan, insertion and end cuts are reused unchanged, so the topology the round makes is the topology the truth tests already hold.
  - Falling back is natural: the general trace runs wherever the class does not hold.
- Against A: it touches a shared crate, and it must keep the trace's contract (`Run`, `TraceEnd`, `Leave`) exact for downstream code that was written for marched runs.
- For B: no shared code is touched.
- Against B:
  - It would duplicate the blend's insertion, end cuts, ball corners and overflow handling: about 3000 lines of code that is already tested.
  - Two builders of the same surfaces would have to agree on every corner case.
- Adversarial check on A:
  - "The rails are no longer certified." True. The claim is closed form at the rounding level. The rail is the spine's rigid copy through one foot. Its distance to the exact foot curve is affine in the parameter along a line, and constant about a coaxial circle. So the largest residual at the reach's ends and middle bounds it everywhere. Each residual is the distance to the centre's foot plus how far that foot is off the radius. The bound is twice that plus 1e-12 of the model's scale.
  - The bound is checked against a thousandth of the tolerance. On every case here it is about 1e-12. A larger bound falls back.
  - `Run::bound`, `analytic_rail` and the insert's `use_bound` read this bound as they read a certified one. It is far tighter than the marched bound it replaces, which was at the tolerance.
  - The test `a_ball_along_a_line_or_about_an_axis_is_closed_form_and_a_chord_is_marched` holds the rails to it against the closed-form truth.
- Verdict: A.

**What landed.**

- `scx_blend::closed` (new): `trace::run` asks it after the seed blend and before the first station, for any run without a radius law.
  - **Class.** The seed blend's `Blend::exact` is a cylinder along a line spine, or a torus coaxial with a circle spine. The size is a constant radius (or a constant chord width, whose radius is the round's). The section is a circle.
  - **Feet.** The centre (the cylinder's axis point, or the torus's centre-circle point, at the middle) is inverted on each support in closed form. The foot must be the radius off the centre, to 1e-9, and strictly inside its face; a foot only near its face falls back.
  - **Ends.** Each boundary edge of the rail's face, taken as `leaves` takes them, is cut by the rail with `scx_surface::intersect_curve` (line or circle against an analytic surface, closed form).
    - A crossing counts where its point is on the edge, judged as `leave` judges it (`invert_within`, gap within the bound plus the edge's accuracy, or near an end).
    - The first crossing each way from the middle ends the rail there as `TraceEnd::Boundary`. Its `Leave` is made at once: the window is `t ± 2 bound / (speed sin a)` plus 4 ulps, and the vertex is judged as `leave` judges it.
    - A tangent contact or an overlap falls back, unless it lies at a joined end, within the tolerance. There the chain runs on, and a smooth seam into the next face is met tangentially.
    - With no crossing, the rail joins the next edge or runs out at the march's own limit.
  - **Pcurves.** `pcurve_of` closed forms; `Blend::new` with them must keep `exact()`.
  - Work is charged one unit per inversion, curve-surface cut and pcurve.
- `Run::closed_form()` is new public API. A closed run has no spans, and `Run::bound` returns its closed bound. `leaves` returns the leaves a closed run made, with no stations.
- `geom::analytic_rail` uses the same `closed::rigid` copy; the copy was a duplicate before.
- `scx_check::faces_cross(body, cx)` is new public API. It runs only `check`'s faces-crossing part, and returns `Findings` with the class.
  - `scx_offset::join::gate` read nothing but `FacesCross` from `check(Scope::Full)`. It now calls `faces_cross`. The structure, gap, clearance and radial parts, whose results it threw away, are no longer run.
  - The gate's verdict is the same. It now fails only on a crossing (or an undecided one), and no longer when the budget runs out in the parts it ignored.

**Fallback count** (temporary prints, not committed), over every scx-blend and scx-offset test:

- 713 runs were closed form.
- 78 runs were not of the class: chords, conics, smooth sections, offsets and setbacks. Radius laws never ask.
- 14 runs had the class but fell back:
  - 6 had a foot off or only near its face: the too-wide and overflow cases, which the general trace and the overflow plan exist for.
  - 5 had a tangent contact at a smooth vertex that is not a join (a line asked alone into a tangent arc).
  - 2 did not hold the class: a spindle torus and a NURBS support.
  - 1 had a NURBS face across.
- The offset timing cases below had none.

**Times.** Release build, best of 20, on the same server as OF4's table. The base is the of4 tip `e42f0d58`, rerun alongside.

| case | Extend before | Extend after | Round before | Round after | Round work before → after | faces |
|---|---|---|---|---|---|---|
| block 30x20x10, all +2 | 0.269 ms | 0.086 ms | 108.9 ms | 1.66 ms | 2256 → 576 | 26 = 26 |
| block, all −2 | 0.262 ms | 0.085 ms | 0.286 ms | 0.108 ms | 20 → 20 | 6 = 6 |
| cylinder r5 h10, all +2 | 0.306 ms | 0.044 ms | 385.6 ms | 0.461 ms | 4158 → 64 | 5 = 5 |
| L prism walls +2 | 0.425 ms | 0.136 ms | 34.2 ms | 0.626 ms | 945 → 265 | 13 = 13 |
| L prism walls −2 | 0.424 ms | 0.139 ms | 7.27 ms | 0.261 ms | 213 → 77 | 9 = 9 |
| 32-gon prism, all +1 | 2.35 ms | 0.923 ms | 761.7 ms | 19.9 ms | 14952 → 9856 | 194 = 194 |

- Extend's reported work is unchanged (20, 20, 4, 30, 30, 160). It is 2.5x to 7x faster, because its gate no longer runs the checks it ignored.
- Round is now 10x to 22x Extend, down from 30x to 1300x.
- What is left (32-gon, from temporary phase timers):

| phase | 32-gon | block |
|---|---|---|
| faces-crossing gate | 13.4 ms | 1.0 ms |
| ball corners | 3.1 ms | 0.31 ms |
| plan | 1.3 ms | 0.10 ms |
| insert, faces and finish | 1.5 ms | — |

- The gate is `scx_check`'s general crossing search over the box-meeting pairs of 194 faces. That is the next cost to cut (Open).

**Changed test, on purpose.** `scx-blend` `tests/plan.rs` `a_tangent_line_and_arc_are_one_chain_in_path_order_whatever_the_ask_order`:

- It asserted that the arc's wall rail, starting on the smooth seam to the wall, was `Overflow::Unsettled` (`NoCrossing`). The comment there called this the marched trace's limitation: it read a boundary at the seam, where the faces are tangent and no clean crossing exists.
- The closed-form run reads the join there, which is the truth: the rail runs on into the line's rail at the joint.
- The test now asserts more:
  - no overflows;
  - both runs closed form;
  - every rail of both runs joins at the joint;
  - two leaves per run.
- No test was removed or weakened. One test was added: `tests/trace.rs` `a_ball_along_a_line_or_about_an_axis_is_closed_form_and_a_chord_is_marched`.

**Sources.**

- Rossignac and Requicha, "Constant-radius blending in solid modelling" (1984), and Hoschek-Lasser on rolling-ball blends: a ball of one radius between planes is a cylinder, and between coaxial surfaces of revolution about a circle spine it is a torus. Its contact curves are the spine's parallels. That is the class taken here.
- Várady et al. on blends: the march is for the general case only.
- Research 60 §3.7 for the permissive kernels' fillets (cadrs's tool-body fallback). No permissive kernel there has a closed-form rolling-ball path to borrow.
- The pin was not used for numbers. Every expectation is a closed form (OF4's truth tests, unchanged and passing).

**Check tails.**

- fmt clean; clippy `-p scx-blend -p scx-check -p scx-offset --all-targets -D warnings` clean.
- nextest scx-blend, scx-offset and scx-check: 231 passed.
- `xtask lint` passed.
- Difftest `t_slice7` (the compared blend cases): 2 passed.
- The wasm check does not apply.

**Open.**

- The faces-crossing gate is now most of Round's time. A gate that skips pairs whose contact the build made in closed form (a tube on its supports, a ball on its tubes) would cut it.
- The ball corners at 0.05 ms each.
- The fast path does not take chords between planes (plane and cone classes), unequal radii, or a ball whose foot starts only near its face.

**Merged with OF3b (11-30).** `offset_faces` keeps two paths over one ungated extended join. `Join::Extend` resolves a refusal of the replacement, or a crossing found by the gate, through OF3b's winding-number re-offset on the same budget, then gates. `Join::Round` uses the extended join without that resolve: the tubes are named by the old edges, and the winding path builds a new topology. So a change of topology under Round stays `TopologyChanges`, as the OF4 Open above says, and it is not resolved by planar evaluation.

## BL12 as built (11-30)

Corner step 4, a sub-step: the plane cliff join. Two concave rounds share a support `S` and run on into each other at a vertex where each one's other support `L_i` is pinched off by a plane cliff face `W_i`. The two cliffs meet on a third edge (the apex), a line lying in `S`'s plane. Each round runs on onto its cliff and is cut by that cliff's plane. The two cuts meet on `S`'s rail at the point where the apex line, run on, crosses it. The apex edge is re-ended there, and the old vertex is removed. That point `Q` becomes a vertex of five edges: two rails, two ribs and the apex. Every other cliff join stays `Unsupported { row: "BL12" }`.

**What changed** (all in `scx-blend`):

- `corner.rs`:
  - `classify` routes `Join(Cliff)` to `Built(Join(Cliff))` when the shape qualifies: both rounds are ball rounds between planes along lines, they have equal sizes, and `plane_cliff` holds.
  - `plane_cliff` (private) checks the topology and geometry:
    - exactly two blended edges, both concave, sharing one face;
    - three other edges: one rim edge on each pinched face, plus the apex on both cliffs;
    - every cliff face a plane;
    - the apex a line within cosine 1e-9 (`APEX`) of `S`'s plane.
  - A cliff that fails this is not sent to the vertex blend. A cliff is not a corner of rounds, so no setback applies.
- `geom.rs`:
  - At a `Join(Cliff)` end, the face end is `FaceEnd::Cut` on the cliff when one rail runs on (`TraceEnd::Join`) and any rail that leaves does so onto that same cliff.
  - The cliff is found from the topology by `cliff_face`: the face across the one corner edge that bounds exactly one of the run's supports.
  - Anything else is `FaceEnd::Corner`, which is refused as before.
  - The rib is the existing closed-form `round_cut`, which also checks that the cut reaches both rails' ends.
- `insert.rs`:
  - `refuse_ends` accepts a cut at a cliff vertex with three other edges.
  - A cliff cut's rib marks its new vertices as lying on the cliff (`Insert::on_cliff`). The existing `reend` then re-ends the apex edge, run on, at `Q`, and trims each rim edge back to its ledge rail's end. The existing `close_gap` puts each rib into its cliff's loop.
  - No new topology operator was needed.

**Decisions** (proposed coordinator rulings):

1. **Run on and cut by the cliff's plane, keeping the section.**
   - For:
     - It is BL16's one overflow behaviour (04, BL16 Q1) applied at a join: the face across is run on and the round keeps its circle.
     - The pin's `blend/fillet_corner/topology/join.rs::tangent_cliff_join` does the same for its tangent-pinch case (12060: a boss whose side planes pinch the plate): the round runs past the rim and the cliff planes cut it.
     - Vida, Martin and Várady's blending survey treats the constant-section round continued across a neighbour as the base case. Parasolid's public documentation describes cliff-edge overflow as the round trimmed by the face across a sharp edge. Both were recalled, not re-read for this row.
   - Against:
     - The result has a sharp edge where each round meets its cliff, and a five-edge vertex at `Q`.
     - A user who wants the cliffs blended into the rounds needs another option: a cliff-edge roll, which is a new definition (BL16 Open 4).
   - Adversarial check: is the extended cliff region inside the body? Yes. The region added to `W_i` lies between the old rim, the rib and the apex, all in `W_i`'s plane, which holds the apex line. It closes exactly the gap the cut opens. The closed-form volume below includes the spandrel's overlap with the notch extended upward, and it matches to 1e-9 relative.
2. **Find the cliff from the topology, not from the leave.**
   - For: a cliff square to the edge (the half-notch's `x = 5` wall) gives no leave. The pinched rail reaches the vertex's own section, so both rails trace as `Join`. Reading the face across the pinched support's rim edge covers both cases with one rule. A leave onto another face still refuses.
   - Against: it depends on the corner having exactly one rim edge per pinched face. That is `plane_cliff`'s condition anyway.
   - Adversarial check: the first version used the leave's `onto`. It built the V-notch but failed the half-notch at finish (`LoopNotConnected`) because the square cut came out as a `Join` rib. The truth test caught it.
3. **Reuse `reend`, and mark rib vertices as on the cliff, instead of adding an apex operator.**
   - For: the apex is just another edge at the old vertex. Its nearest new vertex on one of its faces is `Q`, at distance 0 on its line, and `reend` already runs an edge on past its end. The marking is limited to cliff cuts, so end-face cuts see exactly the candidates they saw before.
   - Against: this relies on "nearest new vertex sharing a face", so a rim edge also sees `Q` as a candidate. `Q` is at least `r` from the rim's line, against 0 for the rail's end.
   - Adversarial check: in both truth cases each rim ends at its rail's end. The degree-3 vertices at `(5 ∓ r/2, 4 - r, 5)` are asserted for all three radii.
4. **Concave only, planes only.**
   - For: a convex cliff needs the cliffs trimmed down rather than run on, and curved cliffs need a general cut (BL7n).
   - Against: the pin's 12060 case is a tangent pinch on curved rims, which stays refused.
   - Adversarial check: the curved-wall notch is asserted to be `Unsupported` BL12, both in `classify` and in `blend`'s error row.

**Truth** (`crates/scx-blend/tests/cliff.rs`, new):

- The body is a stepped block:
  - a plate 10 x 10 x 5;
  - a riser `y` 4..10, `z` 5..10;
  - a V-notch through the plate with walls from `(3, 0)` and `(7, 0)` to the apex `(5, 4)`.
- Rounding both halves of the step edge at `r` gives `V = 760 + 10 r² (1 - π/4) - r³ (5/6 - π/4)`. The last term is `∫₀ʳ (r - u)(r - sqrt(r² - u²)) du`, the spandrel over the notch, which is `r - u` wide at `u` from the ledge rail.
- The half-notch has one wall at `x = 5` (a square cut) and loses half that overlap: `V = 780 + 10 r² (1 - π/4) - r³ (5/6 - π/4) / 2`.
- Checks at `r` = 0.5, 1 and 2:
  - volume to 1e-9 relative;
  - `Class::Solid` and the contract;
  - faces +2, edges +6, vertices +4;
  - `Q` of degree 5;
  - the rail ends of degree 3.
- Further tests:
  - `the_step_is_a_cliff_join_this_row_builds`: the plan names one `Join(Cliff)` with three others, and `classify` builds it;
  - `a_cliff_join_is_the_same_bytes_twice`: bit-equal `scx_record` bytes on a rerun;
  - `a_curved_cliff_stays_refused`: an arc wall stays BL12.
- The task row named the pin's `blend_overflow_first.rs`. That test is about two-pass overflow-first rounds meeting as one blend, not a cliff join with a closed form, so the truth here is our own block. No pin numbers are used. No tests were removed or changed.

**Work.** Throwaway count, never committed, over the `end`, `overflow`, `corner`, `insert` and `geom` test binaries (43 tests):

| path | before | after |
| --- | --- | --- |
| a cut end (every existing end-face cut) | 0 corner lookups | 176 lookups in all (2 per cut end, each a linear find over the plan's few corners); no budget units, no geometry |
| `geom::face` ends | — | one kind compare per end |
| `classify`, non-cliff corners | n | n (the cliff arm runs only on cliffs) |
| plane cliff (new) | refused BL12 | one closed-form cut per run, the same `round_cut` an end face uses (1 budget unit each); the 3-radius test with check and volume runs in 0.07 s |

**Sources.**

- The pin's `blend/fillet_corner/topology/join.rs` (`tangent_cliff_join` and the 12060 case) and its `blend_overflow_first.rs`, as reference.
- BL16's write-up for the run-on rule and its sources: Vida, Martin and Várady; Parasolid's overflow documentation. These were recalled, not re-read.
- No other kernel's code was read for this sub-step, which composes closed forms already built (BL8b's `round_cut`, BL8c's `reend` and `close_gap`). No code was copied.

**Check tails:**

- fmt clean;
- `cargo clippy -p scx-blend --all-targets -- -D warnings`: clean;
- `cargo nextest run -p scx-blend -E 'binary(cliff)|binary(corner)|binary(end)|binary(overflow)|binary(insert)|binary(geom)|binary(plan)'`: 61 tests run, 61 passed;
- `xtask lint`: passed.

Difftest was not run, because scx-blend is not compared.

**Open.**

1. The pin's tangent pinch (12060): curved rims tangent to the chain, on a boss foot that is not a plane round. It stays BL12 and needs the general cut (BL7n) and a rail that leaves tangentially.
2. Cliffs whose apex is not in `S`'s plane: the two cuts then meet `S`'s rail at different points, and the gap needs a patch between them.
3. Convex cliffs: the cliffs are trimmed rather than run on.
4. A pinched ledge that is one face, with the vertex twice in its loop: the face splits in two. `plane_cliff` refuses it, because one rim edge per pinched face fails.
5. Net rounds (Smooth, Conic, laws, chords) at a cliff: `round_cut` covers plane cuts of nets, but routing is limited to ball rounds for now.
6. Overflow at a corner (BL16 Open 5), still `Interacts`.

## BL13 as built (11-30)

**Built.** Corner step 5, the ball, as one builder. BL9 had already built the equal-radius
three-edge ball (`CornerEvent::Ball`, the sphere about the point the three axes meet), so BL13
adds the missing piece: unequal radii in the one case where a closed form exists, the
**suitcase corner**. Here two equal plane rounds `r` meet a larger plane round `R` that is
square to both, with all three convex and `R >= 2 r`. The surface they all meet is the torus
the small ball sweeps about the large round's axis:

- major radius `R - r`, minor radius `r`;
- at `R = 2 r` it is `Torus::horn`;
- its centre is where the large axis meets the plane of the small axes;
- the large round ends on the torus's outer equator, each small round on a meridian (its
  section through its axis's foot from the large axis);
- the small rounds' shared face meets the torus on its top circle, a new edge put in that face's
  gap between the two small rails' ends (`CornerFace::contacts`, `Insert::contacts`).

`corner::ball` is the single entry point. It reads the radii: equal radii take the sphere path,
unchanged; unequal radii take `suitcase_ball`. `classify` names the route once:

- `corner::suitcase` is only consulted when the sizes differ. A pass is `Built(Ball)`.
- `r < R < 2 r` is `ViaSetback { Ball, SpindleTorus }`. `SetbackWhy::SpindleTorus` is a new
  variant.
- Every other unequal corner keeps `UnequalSizes`: no equal pair, the odd round smaller, edges
  not square, concave rounds, or a round that is not a plane round.

There is no try and no fallback; that is "the session and closed-form builders as one". The
rib arcs of both builders now share `arc` and `end_on`, which are the sphere path's old inline
code moved out unchanged.

**Proposed ruling 1: no payload on `Ball`.**

- *Decision.* `CornerEvent::Ball` stays a unit variant. The builder tells sphere from torus by
  the radii.
- *For:*
  - one route needs one builder;
  - no public enum churn: eight test matches and every caller stay as they are;
  - the built face's surface says which it is.
- *Against:*
  - a caller reading routes cannot tell a sphere from a torus without building.
- *Adversarial check.* Could the builder mistake a corner? It only sees unequal radii where
  `classify` passed `suitcase`, because every other unequal corner is routed `ViaSetback` and
  never reaches it. The suitcase solve then rechecks the geometry in place:
  - each small axis must lie `R - r` from the large axis in the plane square to it, within the
    reach, or the solve returns `AxesApart`;
  - each pair of feet must coincide, or it returns `Apart`.

  A wrong route therefore fails typed; it does not build a wrong shape. A `BallKind` payload
  can be added later without breaking callers, since the enum is `non_exhaustive`.

**Proposed ruling 2: unequal radii beyond the suitcase stay with the vertex blend.**

- *Decision.* BL13's test row asks that "unequal radii give a certified patch". Only the
  suitcase has an exact surface. Every other unequal three-edge corner, such as (1, 2, 3), keeps
  routing to the Setback's N-sided fill (rows BL14d and BL14e), as the plan's routing already
  says.
- *For:*
  - the certified patch for general radii is BL14d/e's job (the n-sided fill with its
    certificate);
  - building a second filler here would duplicate it.
- *Against:*
  - the row's wording reads as if BL13 should certify a patch for any radii.
- *Adversarial check.* The pin's session ball (`blend_corner/ball.rs`) also covers only equal
  radii (closed form or Krawczyk-certified centre). Its unequal cases go to its setback; F12 is
  that decline-then-Setback try, which we have not ported. So nothing the pin builds as a ball
  is lost.

**Proposed ruling 3: build convex suitcases only, and refuse spindle tori.**

- *Decision.* Concave suitcases, and the spindle case `r < R < 2 r`, are routed `ViaSetback`.
- *For:*
  - the convex case is the one tested against a closed form;
  - `Torus::new` refuses `minor >= major`, and there is no spindle surface kind.
- *Against:*
  - the patch used (outer upper quarter) never reaches the self-intersecting part, so a spindle
    surface kind would make the case exact.
- *Status.* Open; it needs that surface kind.

**Sources.**

- The pin's `blend_corner/ball.rs`, read for scope and for the F12 lesson.
- This plan's routing (§5.6, R11–R17), and BL9's and BL12's as-built notes.
- `scx_surface::Torus`: its ring and horn kinds, and its uv layout.
- The standard rolling-ball construction. A constant-radius ball rolling along a round about a
  fixed axis sweeps a canal surface, here a torus (Hoschek–Lasser, on canal and blending
  surfaces).

No other kernel's code was read. No new outside source was needed: the geometry is closed form
and is checked by the volume truth.

**Truth tests** (`tests/corner.rs`):

- `two_equal_rounds_and_a_larger_square_one_meet_on_a_torus`. Five (r, R) pairs: (1, 2) horn,
  (1, 3), (1, 4), (0.5, 2.5) horn, (2, 4) horn. Each checks:
  - the route is `Built(Ball)`;
  - the body is `Class::Solid` and passes its contract;
  - the volume matches the closed form within 1e-9;
  - there are 10 faces;
  - there is one torus, of major `R - r` and minor `r`, centred at `(10 - R, 10 - R, 10 - r)`.
- How the closed form was derived. Integrate the section over z:
  - below the top `r`, the section is the square with its corner rounded by `R`;
  - at depth `s` within the top `r`, with `h = √(r² − s²)`, it is the square `[0, 10 − r + h]²`
    with its corner rounded by `R − r + h`.

  This gives `removed = k R² c + 100 r − (c² r + c π r²/2 + 2r³/3) + k (m² r + m π r²/2 + 2r³/3)`,
  where `c = 10 − r`, `k = 1 − π/4` and `m = R − r`.
- `the_suitcase_volume_at_equal_radii_is_the_ball_s`. At `R = r` the formula reproduces BL9's
  `r³(1 − π/6) + 3 k r² (10 − r)` (r = 0.5, 1, 2.5).
- `the_suitcase_corner_is_bit_equal_run_to_run`. Same torus, same volume bits.
- `unequal_rounds_off_the_suitcase_go_to_the_vertex_blend_by_name`. (1, 1, 1.5) gives
  `SpindleTorus`; (2, 2, 1) and (1, 2, 3) give `UnequalSizes`, both from `classify` and from
  `blend`.
- One expectation changed on purpose. In `every_corner_gets_a_route`, the case x, y = 1 with
  z = 2 was `ViaSetback { Ball, UnequalSizes }` and is now `Built(Ball)`: it is the horn
  suitcase. No test was removed.

**Work counts.** Taken with throwaway `eprintln` counters, not committed.

| Path | Before | After |
|---|---|---|
| Equal-radius balls: `three_equal…block` (3 runs), `every_edge…` (8 balls), prism | sphere path once per ball | the same; `suitcase` 0 calls; 3 radius compares added per ball |
| Unequal routes: `every_corner_gets_a_route`, `unequal_rounds_at_a_corner` | equality test only | plus 1 `suitcase` check per unequal three-edge ball corner (1 and 2 calls) |
| `add_corner_face` with no contacts | as before | the same (an empty loop) |

New code: a whole suitcase blend on the 10 mm block takes about 21 ms per run (mean of 20),
against about 21 ms for the equal-radius sphere ball, in the test profile. The corner solve
itself is lost in the blend's cost.

**Checks:**

- `cargo fmt` clean;
- `cargo clippy -p scx-blend --all-targets -D warnings` clean;
- nextest scx-blend `binary(corner|insert|cliff|end|geom|plan)`: all passed (see the tail in the
  hand-back);
- `xtask lint`: run.
- Difftest was not run: scx-blend is not compared.

**Open:**

- Concave suitcase.
- Spindle torus, which needs a surface kind.
- Suitcases whose large edge is not square to the small ones (no exact torus).
- Balls of n ≥ 4 planes whose offsets meet in one point.
- Balls on quadric supports (the pin's session-ball scope).
- The general unequal corner, which is BL14d/e's n-sided fill.

## BL14a as built (11-30)

Corner step 6a, a sub-step: the Setback's hole on planes and the scale search with an honest claim (F15). It answers BL9 Open 3. The hole BL21 counted as 9 edges is 3 sections plus 3 springs, each spring split at its base point. The fill (qp, saddle, certify) is not built. This step gives the boundary it will fill and the search it will drive.

**What landed** (all in `scx-blend`, a new module `setback.rs`; `lib.rs` gains the module, the re-exports and a crate-doc paragraph; `corner.rs` and `insert.rs` are untouched because BL13 is in them):

- `setback_hole(body, plan, asks, corner, opts) -> Result<SetbackHole, HoleError>`, a `&Brep` read. For a corner where every edge is a round with a circular section and a radius size, it takes BL9's `setbacks` and gives, in loop order around the vertex:
  - `SectionArc` per round: the short arc (under π) at the setback, about the centre where the lines through the two rail ends normal to their faces meet in the plane normal to the edge. Each face normal is `a × (end − foot)`, so convex and concave rounds take the same path. It is a `Curve::Circle` with its range and ends.
  - `Spring` per face between two rounds: the quadratic Bézier on the rail ends `P`, `Q` and the rails' crossing `X`, written exactly as a `scx_curve::Parabola`. With `D = X − P` and `A = P − 2X + Q`, the vertex is at `u0 = −D·A/|A|²`, `g = |D + u0 A|`, the focal factor is `F = g²/|A|`, and `t = (u − u0)|A|/g`. The spring also carries its crossing, its base point `(P + 2X + Q)/4` and its parameter there.
  - The loop closes: spring k runs from section k's second end to section k+1's first end, on the face they share.
- `HoleError` (non-exhaustive, `kind()`, `row()`): `Setback(SetbackError)`, `SharpEdge`, `NotCircle` (both name BL14e), `NoLoop`, `NoCentre`, and `Pinched { face }`, which means a spring has no room because a setback is at or short of the rails' crossing.
- The scale search:
  - `ScaleGrid` with `new(lo, hi, per)`, `THOUSANDTHS` = [1, 2] by 0.001 (the pin's grid), `scale(i)` and `ends()`.
  - `search_scale(grid, Monotone, holds)` is generic over the predicate and its error. It tests the grid start, then the end, then bisects, so at most 12 tests on thousandths. It returns `ScaleSearch { found: At { index, scale, claim } | Nowhere { claim }, attempts }`.
  - `ScaleClaim` is either `Proved(GridStart | Monotone(argument))` or `Unproven(NotMonotone)`.
  - `Monotone::unproven()` is public. `Monotone::proved(argument)` is crate-private, so no caller outside the crate can claim a proof. An unproven predicate still finds a scale where `holds` is true and the one below is false, but the claim says it may not be the least (F15).
- `scaled_options(.., k)` gives `BlendOptions` with every round's setback at `k` times its chosen one, asked per vertex and put ahead of the caller's asks, because `asked` takes the first match.
- `open_scale(.., grid)` is the in-crate predicate with a proof: the least scale at which no spring is pinched. The argument is that at scale k a spring's room along a rail is `k d` minus the crossing's distance, which k does not move, so the room grows with k. The search reports `Proved(Monotone(..))`.

**Decisions** (proposed rulings):

1. *The spring on a plane is the parabola PXQ*, not a circle or a general conic.
   - For: the parabola is G1 to both rails for any angle and any pair of setbacks, lies in the triangle PXQ (so it stays on the face near the corner), and is exact as a `Parabola`. A circular arc is G1 to both rails only when the two setbacks reach the crossing at equal distances. A conic with a free shape factor needs a rule to pick that factor, which belongs with the fill (BL14c).
   - Against: the parabola's curvature at the ends is not zero, so it is not G2 to straight rails. A G2 fill will need a quartic or another conic there.
   - Adversarial check: is the base point well defined? Várady–Rockwood split each spring at a base point on it; here it is the Bézier middle `u = 1/2`, the point `(P + 2X + Q)/4`; the tests check it against the evaluated curve at `base_at`. Tangency at both ends is checked by central differences, which are exact for a quadratic.
2. *The proof token is crate-private.*
   - For: a claim of "least" can be made only by code in this crate, whose argument is written down (`OPEN_MONOTONE`) and reviewed with it. Outside callers get the search and an honest `Unproven`.
   - Against: a downstream crate with its own proved predicate has to add it here.
   - Adversarial check: can a caller forge it? `Monotone`'s field is private and `proved` is `pub(crate)`, so it cannot.
3. *The search is generic, with the pin's grid and bracketing order* (start, end, bisect).
   - For: BL14b's G1-fill predicate drops in unchanged, and the cost is bounded (12 tests).
   - Against: for a predicate that is not monotone, bisection finds a scale where it switches from false to true, not the least one. That is why the claim says so.
   - Adversarial check: the non-monotone test (true on [1.1, 1.2) and from 1.7) gets a scale that holds, whose neighbour below fails, with `Unproven(NotMonotone)`.
4. *`open_scale` is the proved predicate shipped now.*
   - For: it is the first condition any fill needs (no spring without room), and its monotonicity has a two-line argument.
   - Against: it is not the pin's predicate (a certified G1 fill), so the scale it finds is necessary, not sufficient.
   - Adversarial check: k does not move the rails or their crossing on a plane. So the room on each rail is linear in k with slope d > 0, and a crossing passed at k stays passed at every larger k. A face beyond which a larger k runs off is not caught, because the `most` cap is Open.
5. *Only corners whose edges are all circular rounds.*
   - For: sections are exact circles there, and the plane springs are exact.
   - Against: sharp edges, chamfers and law rounds at a setback corner are refused (BL14e).
   - Adversarial check: the refusals are tested by name.

**Sources:**

- T. Várady and A. Rockwood, "Geometric construction for setback vertex blending", CAD 29(6), 1997: the hole of sections and springs, and the base point.
- J. Hoschek and D. Lasser, *Fundamentals of CAGD*: the quadratic Bézier as a parabola, and its vertex and focal form.
- J. Hoschek 1992 and R. Dietz, J. Hoschek and B. Jüttler 1993, on quadric parameter planes, for the curved-face springs (not built).
- The pin's `blend_setback/spring.rs` and `scale.rs` and its finding `blend_setback--scale-search-degree-order`, as reference: the grid, the bracketing order and the "checked, not proved" lesson. No pin numbers are used as expectations.

**Tests** (`crates/scx-blend/tests/setback.rs`, 6 new; the block corner at (10, 10, 10) with rounds of 1, 2, 3 along x, y, z; every number derived by hand):

- Sections at setbacks 3.25, 3.5 and 4.5, centred at (6.75, 9, 9), (8, 6.5, 8) and (7, 7, 5.5), each a quarter arc whose middle faces the corner.
- Springs with crossings (8, 9, 10), (7, 10, 9) and (10, 7, 8), and base points from `(P + 2X + Q)/4`. Each is evaluated at its ends and its base, its end tangents lie along the rails, and it lies in its plane.
- The loop closes, and the result is the same bytes on a rerun.
- An asked x setback of 3 (its least) is `Pinched`. `open_scale` then gives index 1001, `Proved(Monotone)`, within 12 tests, and the hole at that scale has every setback 1.001 times its own. At the defaults the result is `GridStart` after 1 test.
- `search_scale` with unproven, non-monotone, nowhere and error predicates, plus grid validation.
- A turn corner gives `SharpEdge`, and a chamfer gives `NotCircle`.

**Work:**

- No existing path changed, so no added work there.
- New code, from a throwaway timer on the block corner (optimised test profile, 2000 runs each):

  | Call | Time |
  |---|---|
  | `setbacks` | 4.3 µs |
  | `setback_hole` | 4.5 µs (0.2 µs over the setbacks it reads) |
  | `open_scale`, opening at the grid start | 8.1 µs |
  | `open_scale`, opening at 1.001 (12 tests) | 91 µs |

**Checks:**

- fmt clean.
- `cargo clippy -p scx-blend --all-targets -- -D warnings` clean.
- `cargo nextest run -p scx-blend -E 'binary(setback)|binary(corner)'`: 19 passed.
- After merging main: clippy clean again, the same filter 23 passed (with BL13's corner tests), and `xtask lint` passed. On the seed, lint stopped at "layers.txt lists scx-features twice", which main has since fixed.

**Open:**

- Springs on curved faces: the parameter-plane conics on cylinders, cones and spheres, as in the pin's `spring.rs` (BL14b/c).
- The fill and its certificate: qp, saddle and certify (BL14b/c/d), and its G1 predicate for the search, which stays `Unproven` until proved.
- A G2 spring.
- The `most` cap on scaled setbacks, and a check that a spring's triangle stays inside its face.
- Sharp edges, chamfers and law rounds at a setback corner (BL14e).

## OF6 as built (11-30)

OF6 carries blends through `offset_faces` with `Join::Extend` (§6g; rows OF6 and its truth row). New module `scx-offset/src/blends.rs`; `join.rs` asks it first and falls through to the unchanged extended join when the offset touches no blend.

**Built.**

- *Which faces are blends.* A face whose surface is a stored `Definition::Blend`, its supports the faces across its edges lying on the definition's two support surfaces (one face each, else `BlendWhy::Supports`). An analytic round (an exact round between planes is a plain cylinder) is found by `LO6`'s `scx_local::blend::identify`, a chain of this one cylinder, only when a face across one of its rulings is asked, and is read as a circle of the cylinder's radius. Every other face is offset as an ordinary face.
- *Routes* (with `d1`, `d2` the supports' distances, zero when not asked):
  - `d1 = d2 = d ≠ 0`, constant circle: the exact offset. The ball of radius `r' = r + d` (signed away from the material) rolling on the moved supports has the old spine, and its feet are the old feet moved by `d` along the normals, so the round made again at `r'` *is* the offset of the round. `r'` comes from `offset_surfaces` of the round face, so the sign convention is the executive's own; a collapse leaves the edge sharp (the extended join's truth).
  - `d1 = d2 ≠ 0`, any other section (G2, conic, chord): the offset by `Definition::Offset` of the blend. **Not built**: `BlendWhy::NotExact` (Open 1).
  - otherwise (one support moves, or neither and an end face does): the blend is removed (`scx_local::delete_faces`, LO5), the other faces are offset by the extended join (with OF3b's resolve), and the blend is made again on the supports' new edge with its recorded `Size` and `Section` (`scx_blend::blend`). A G2 round stays G2; a conic keeps its ρ. There is no `Circular` push.
  - A blend face asked with a distance other than both its supports' is `BlendWhy::Distance`; blends meeting each other are `BlendWhy::Chain`; a recorded size other than constant or chord width is `BlendWhy::Size`; supports that no longer meet after the move are `BlendWhy::NoEdge`. A failed reblend is `OffsetError::Reblend(InsertError)`.
- *scx-surface fix (bug found).* A G2 reblend after the move had no box, so `scx_mass` said `NoBox`. The reblend edge's line runs over `-5..5`, so its net has `u` knots on `[-5, 5]` against `v` on `[0, 1]`, rational in `v`. Where the convex-hull test cannot prove the weights positive, `enclose.rs` bisected the wider side by raw parameter width (three sites: `patch`, `patch_along`, `patch_normal`), so all six bisections went to `u` and the rational direction was never split. It now cuts the side wider relative to its knot span (one helper, `halves`). Nets with equal spans cut exactly as before. A fresh blend on a `0..1` edge never hit this; any net with unequal spans could.

**Decisions** (proposed coordinator rulings).

1. *Route by the supports' distances, not by a push to a circle.*
   - For: it is the plan's case table (80 Q5); the recorded section survives, which the gate demands; the exact circle case needs no re-solve of geometry, only a new radius.
   - Against: the reblend path re-runs `scx_blend` (the trace, the insert) where the pin's push would also, so no saving; and identification reads support surfaces by equality, so a support whose surface was replaced by an equal-but-reparametrised one is missed (then the blend is an ordinary procedural face, the executive's `Kind` refusal, typed).
   - Adversarial check: "the circle's exact route is just the reblend at another radius, so why call it exact?" The rolling-ball argument above makes it exact by construction, and the test measures it: the volume after `d = ±1` equals the closed form of the offset round to 1e-9, with the round still a `Cylinder` of radius `R ± 1`.
2. *Analytic rounds are found only when a ruling's face is asked.*
   - For: a body without blends pays nothing beyond a neighbour scan; `LO6`'s proofs run only where a round may move.
   - Against: a round whose end face alone is asked is offset as an ordinary cylinder face (correct, as the cylinder does not move).
3. *Split by relative width in `enclose.rs`.*
   - For: deterministic, free on unit nets (they cut the same), fixes every net with unequal spans.
   - Against: changes the bisection order on such nets (their boxes may differ in the last bits).
   - Alternative weighed: split on the direction whose weights vary. Better aimed, but needs a scan of the weights per piece; kept simple.
   - Adversarial check: the difftest groups on enclosures and boxes pass unchanged (below), and the suites of scx-surface and scx-mass bisect exactly as before (one bisection each, before and after).

**Sources.** The pin's `offset/offset_faces.rs` (reference: it reblends every followed blend on the moved edge with `FilletSurfaceGeneratorType::Circular`, the push the plan forbids, and refuses `NoRoom` when the edge is gone; the lesson kept is that refusal, here `BlendWhy::NoEdge`); the rolling-ball definition of a constant-radius blend (the envelope of a ball whose centre runs on the spine), from which the exact-offset argument is derived here directly; `scx_local` LO5/LO6 and `scx_blend` as built. No outside paper was read for this row: the choices left open were small, and the case table is the plan's.

**Work counts** (side-channel prints, not committed).

| Case | Before | After |
|---|---|---|
| `scx-offset` suite, every existing `Join::Extend` call (109 calls, 63 tests) | per-call work | identical per call |
| `scx-surface` + `scx-mass` suites, bisections in `enclose.rs` | 1 | 1 |
| circle round, both supports `d = ±1` (new) | refused | work 64 |
| circle round collapsing (`d = −3`) / round asked too (new) | refused | 17 / 64 |
| circle round, one support moved (new) | refused | 59 |
| conic round, one support moved (new) | refused | 214 |
| G2 round, one support or an end face moved (new) | refused | 200 |
| G2 reblend box (`offset_blends`, bisections) | 135, then `NoBox` | 1230 in all, boxed |

**Tests** (`crates/scx-offset/tests/offset_blends.rs`, block `[0,10]³` with its top-front edge blended at `R = 2`; volumes against closed forms; every case checks `Class::Solid`, a bit-equal second run, and nonzero work):

- `a_g2_round_with_one_support_moved_is_reblended_g2_with_contact_of_order_3`: top `+1.5` and front `−1`; volume `1000 + 100d − 10·r²(1 − π/4)` to 1e-6; the face is still `Definition::Blend` with the same section and size, `NetProof::Certified` (bound about 4e-9); the log-log slope of the gap to each support plane near each rail is 4 ± 0.15 (contact of order 3: position, tangent and curvature agree at both rails).
- `a_g2_round_runs_on_when_its_end_face_moves`: end face `+1`, volume `11·(100 − r²(1 − π/4))`.
- `a_conic_round_with_one_support_moved_keeps_its_rho`: ρ = 0.5 kept, volume `1100 − 10·r²/6`.
- `a_circular_round_with_one_support_moved_is_reblended_at_its_radius`.
- `a_circular_round_with_both_supports_moved_is_its_exact_offset`: `d = 1` with and without the round asked, `d = −1`, and `d = −3` collapsing to a sharp edge (volume 490).
- `a_blend_asked_apart_from_its_supports_and_an_inexact_offset_are_typed`: `Distance`, `Distance`, `NotExact`.

No test removed or weakened.

**Checks.** fmt clean; `cargo clippy -p scx-offset -p scx-surface --all-targets -D warnings` clean after the last merge of main; `cargo nextest run -p scx-offset` 69 passed; `cargo nextest run -p scx-surface -p scx-mass` 664 passed, 3 skipped; difftest `t_nurbs_surface_enclose t_surface t_pbox t_slice` 28 passed; `xtask lint` clean.

**Open.**

1. *The gate's first half is not met:* a G2 (or conic, chord) round with all supports moved by `d` is `BlendWhy::NotExact`. The offset of such a round is not the same section at another size (the offset of a G2 curve is no curve of its family), so it needs the face put on `Definition::Offset` of the blend. The design: reblend at `r + d` with the recorded section, which puts the rails exactly where the offset's rails are (the section's feet are the ball's feet); then a draft edit puts the face on `offset_surface(blend, d)` (identity uv map), keeps the rail edges, and replaces the end edges on unmoved end faces with the offset net's end iso curves, with pcurves written and the gate run. `replace_faces` (LO3) is analytic only, so this needs its own draft step. Contact order 3 then follows from the offset of a G2 contact (curvature zero at the rails stays zero), and is measured the same way.
2. Chains and corners of blends (`BlendWhy::Chain`), law and setback sizes (`BlendWhy::Size`), and `Join::Round` with blends.
3. Exact rounds carry no record on the body (BL8c Open 1): an analytic round is recognised by LO6's predicate only, so a cylinder round between non-planar supports is not carried yet.

## BL14b as built (11-30)

Corner step 6c of the Setback: the n-sided fill of `BL14a`'s hole, made G1 to the rounds and faces it meets, with a certificate on every side.

**Built:**

- scx-make, `n_sided_tangent(sides, neighbours, doc, budget, stop) -> Made<TangentFaces>`. It is `MK11g`'s n-sided Coons fill, with one `Neighbour` per side (`Plane { normal }` or `Cylinder { origin, axis }`, `#[non_exhaustive]`). `TangentFaces { fill: NSidedFaces, outer: Vec<OuterJoin> }`. There is one `OuterJoin { edges, faces, tangency, flipped }` per side, one for each half of the side. `TangentFaces::is_g1` holds only where every inner and outer join is proved within `G1_ANGLE`. The new refusals are `patch_neighbour_count`, `patch_neighbour` and `patch_lead`.
- `n_sided` itself is unchanged. It is the same `build` with no neighbours and the same arithmetic, so its output is bit-identical (tested on the flat square).
- scx-blend, `setback_fill(body, plan, asks, corner, opts, budget, stop) -> SetbackFill { hole, sheet, faces }`:
  - each section arc goes in with its round's cylinder (the ball centre on the axis of the section circle's frame);
  - each spring goes in with its face's plane, as the exact quadratic Bezier `P, X, Q` on `[0, 1]`;
  - `section_join(i)` and `spring_join(i)` give each side's certificate;
  - errors are `FillError::{Hole, NotPlane, Patch}`.
- scx-blend, `g1_scale(..., grid, budget, stop) -> ScaleSearch` is `BL14a`'s `search_scale` with `setback_fill(..).is_g1()` as its predicate, unchanged. A `Pinched` hole counts as false, and the predicate is `Monotone::unproven()`.
- scx-blend now depends on scx-make. Layers allow it, since scx-make sits below scx-blend.

**Decisions (proposed coordinator rulings):**

(a) **How G1 to a neighbour is reached: project only the middle lead and the twist.**

Each patch's cross derivative along an outer side is a Hermite blend:
- the ends are its corner derivatives, which are the next side's rail tangents and so already lie in the neighbour's tangent plane at the corners;
- the middle is the inner curve's lead `L'(0) = c - m` and the twist.

We project the lead and the twist onto the neighbour's tangent plane at the side's middle point, homogeneously (`E = d_xyz - d_w p`, take out its normal part, keep `d_w`). For a plane this is exact everywhere along the side. For a cylinder, the side is a circle of the section plane, so the axial direction `a` is tangent all along it, and the projected lead `(E·a/a·a) a` is tangent at every point.
- For: one change at the base of the construction, and the inner G1 of `MK11g` holds for any lead and twist, so nothing else moves. The work is unchanged.
- Against: G1 at an outer side is exact only where the neighbour's tangent plane holds the projected vector along the whole side (true for planes and for the section circles of cylinders). Other neighbours (cones, tori and NURBS, as in `BL14e`) would need the lead to vary along the side.
- Adversarial: does the projection fold the patch? The lead keeps its component along the rail, and only the normal part goes. A lead that is all normal (zero after projection) is refused as `patch_lead` rather than giving a degenerate patch. The tests on equal and unequal radii (1, 2, 3) all certify.

(b) **The certificate is a Bernstein bound against the neighbour's exact normal, not a sample.**

For each patch span next to the side:
- take the Bernstein form of the patch over the box (`bernstein_over`);
- take the edge form of `N = X_u × X_v`, the point `X` and the weight `w` along the side;
- build the neighbour's normal as a polynomial in the same parameter: constant `n` for a plane, and `a × (Y × a)` with `Y = X - wO` for a cylinder, with interval-rounded (`Bounded`) arithmetic;
- bound `|N × M|² / (|N|²|M|²)` by `bernstein_bound`.

A box that does not settle is halved, down to depth 10 at most, at one budget unit per piece. The middle is measured first, so a side whose sample already fails ends early as Unproven. `flipped` records whether the patch faces against the neighbour at the corner.
- For: it proves the bound over the whole side with rounding counted, as the truth row asks. It reuses `MK11g`'s inner-join machinery (`edge_form` now generalises it).
- Against: it is degree-heavy: `N` has degree about 2p in the edge parameter, times the cylinder's degree.
- Adversarial: tilted neighbours that are not tangent come back `Unproven`, not `Proved` (tested). The plain `n_sided` on the same hole shows a worst angle of 0.88 rad, so the certificate does see the difference.

(c) **Springs are passed as the exact Bezier, not through `exact_form`.**
- For: a spring is a parabola `P, X, Q` (`BL14a`), whose exact NURBS is that Bezier, and its middle is where the fill splits the side.
- Against: a second place that knows the spring's shape.
- Adversarial: the Bezier's ends and end tangents are the rail ends and the rails' directions, the same as the hole's, so the corners match.

(d) **A new entry point, `n_sided_tangent`, rather than an option on `n_sided`.**
- For: `n_sided` keeps its signature and its output to the bit. The neighbour count is checked once.
- Against: two public functions.
- Adversarial: they share `build`, so they cannot drift apart.

(e) **The G1 predicate drops into `search_scale` unchanged (checked, as the task asked).**
- G1 is not proved monotone in the scale, so it is `Monotone::unproven()`, and an answer past the grid's first scale is `Unproven(NotMonotone)`, as `BL14a` intended (F15).
- Against: a scale search that could prove a least G1 scale would need a monotonicity argument we do not have.

**Sources:**
- Várady and Rockwood, "Geometric construction for setback vertex blending" (1997), on setbacks and boundary tangent ribbons.
- Hoschek and Lasser, on Coons, Gregory and twist compatibility.
- Gregory's and Hosaka-Kimura's n-sided patches, for the cross-derivative Hermite form.
- `MK11g`.
- The pin's `blend_setback` as reference. Its fill also takes a zero cross-derivative term at the middle, but it has no bound on the boundary normal jump: it checks by samples. Ours proves the bound instead.

**Work:**
- Existing path (`n_sided`), measured with a throwaway timer in the optimised test profile over 200 runs:

  | Case | Units before | Units after | Time before | Time after |
  |---|---|---|---|---|
  | pentagon | 15 | 15 | 596 µs | 295 µs |
  | octant | 9 | 9 | 363 µs | 203 µs |
  | wavy6 | 18 | 18 | 531 µs | 335 µs |

  The units are equal and so is the arithmetic. The time difference is machine noise: both runs execute the same code with no projection.
- New: `setback_fill` on the block corner is 30 units and about 600 µs (the hole is 4.4 µs of that). The fill is 6 bicubic-by-bicubic faces, (4, 4) with 10 knots each way. `g1_scale` at the defaults is 1 attempt and about 560-610 µs.

**Tests:**
- scx-make `patch_tangent` (4 tests):
  - a rounded-corner hole of quarter arcs and Bezier springs: outer proved within about 3e-13 rad on cylinders and 2e-16 on planes, while the plain fill is off by 0.88 rad;
  - a flat square, bit-identical to `n_sided`;
  - tilted neighbours, `Unproven`;
  - refusals.
- scx-blend `setback_fill` (3 tests):
  - equal radii proved G1 (about 3e-12 and 7e-13);
  - unequal radii 1, 2, 3 proved within 2.4e-11, with a bit-equal repeat;
  - `g1_scale`: `GridStart` at the defaults; with a pinched x of 3.0 it gives `At { 1001, Unproven(NotMonotone) }` after 11 attempts.

**Open:**
- Neighbours other than planes and section cylinders (cones, tori, NURBS faces and curved springs, `BL14e`), where the lead must vary along the side.
- Concave and mixed setbacks.
- Inserting the fill into the body: trimming the rounds at the sections and stitching.
- A G2 fill.
- A monotonicity proof for the G1 scale.
## BL15 as built (11-30)

A clean sub-step of row BL15: the chamfer corners where the closed form holds (the two-chamfer mitre and the three-chamfer facet), with every other chord or chamfer corner routed by name. The Swept turn, the corner roll-over and End Open are left Open (below).

**Built (`scx-blend`).**

- `classify` routes a corner where chords and chamfers alone meet (any `Section::Chord` ask of a radius, chord width or chamfer) through `chord_corner`; that replaces the blanket `Unsupported { row: "BL15" }`. A chord meeting rounds is now `ViaSetback { why: SetbackWhy::Section }`, because no plane face meets a ball tangentially. The route is total and exhaustive:
  - a turn whose two side rails reach the sharp edge at one point is `Built(Turn(Mitre))`;
  - three chamfers at a vertex of three edges are `Built(Facet)` under `ChamferCorner::Facet`, and `Unsupported { event: Apex, row: "BL15" }` under the default `ChamferCorner::Mitre` (Open 1);
  - an asked setback is `ViaSetback { why: AskedSetback }`;
  - a turn whose side rails miss each other, a law's ruled chord, a curved support, a crowded vertex, four or more chamfers, and a facet lying along a chamfer or tilting past it are all `Unsupported { row: "BL22" }`, the generalised chamfer.
- New public API:
  - `ChamferCorner { Mitre (default), Facet }`, a field of `BlendOptions`;
  - `CornerEvent::Facet` and `CornerEvent::Apex`;
  - `CornerError::NotPlane { edge }`.
- `TurnKind::Mitre` now also names the chord mitre. A turn of chords meets on the line its planes meet in, not on the bisector plane.
- Corner solves:
  - `mitre` hands plane faces to `chord_mitre`. Each face's rails are trimmed at the other face's plane, and both faces end on the straight rib of `Pa ∩ Pb`, from the crossing on the shared support to the sharp edge.
  - `facet` solves `Built(Facet)`. It takes the three rail crossings, one per support (each checked against the neighbour's plane within the reach), and the plane through them. Each chamfer is trimmed at that plane and ends on the straight rib between its two crossings. The facet is a plane `CornerFace` inserted by the ball's machinery.
  - `insert.rs` dispatches `Facet` and accepts its face ends in `refuse_ends`.
- Two checks are read from the plan and the body before any solve:
  - `chord_turn_closes`: each side rail `d` back from its edge, at `θ` to the sharp edge, reaches that edge `d / sin θ` from the vertex. The two must agree to the body's resolution.
  - `facet_crossings`: the crossings by the setbacks' rail-meet formula, with every chamfer's edge crossing the facet plane to the same side.
- `setbacks`' rail closure is now the function `rails_at`, shared with these checks. It does the same work.

**Decisions (proposed rulings).**

1. *How the three-chamfer default behaves: route the apex mitre by name, and build the facet when asked.*
   - For: the facet needs one rib per face end, which is the machinery that exists. The apex needs two ribs per end (one to each neighbour, through the apex), which means a new `FaceEnd` and new `Insert::add_face` work.
   - Against: the pin's default (`ChamferCorner::Mitre`) at three chamfers now refuses where the pin builds.
   - Adversarial check: would making `Facet` the default be better? No. It would silently change the meaning of the default option, and a caller porting from the pin would get a different shape. The refusal names the row and the event, so nothing is built wrong.
2. *What a chamfer meeting rounds is: `SetbackWhy::Section`, not a new variant.*
   - For: the reason is the same as for Smooth and Conic rounds, namely no closed form meets both tangentially, and the same fill (BL14d/e) takes it.
   - Against: `Section` was documented as Smooth or Conic only. Its doc now names the chord too.
   - Adversarial check: a `MixedKinds` variant would let a caller tell the cases apart. But the caller already can, from the asks, and an extra variant would widen `SetbackWhy` matches in setback.rs (BL14b's file) for no new behaviour.
3. *Unequal or non-closing chamfer turns go to BL22, with no setback.*
   - For: row BL22 is the generalised chamfer, which builds the corners the pin sends to old patches. The pin refuses where no mitre exists (`O/blend.rs` `ChamferCorner::Mitre` docs).
   - Against: the vertex blend could fill them.
   - Adversarial check: is a closed form being missed? The gap between the side rails is a triangle on the side faces, and closing it needs an extra planar face. That is BL22's corner face, not a mitre.
4. *Checks in `classify`, not in the solve.*
   - For: a `Built` route should not fail in the solve for a reason the body already shows.
   - Against: the checks repeat some of the solve's geometry.
   - Adversarial check: the solve keeps its own reach checks (`Apart`, `Trim`), so a wrong classify still fails typed, never builds a bad body.

**Sources.**
- The pin as reference: `O/blend.rs` `Turn`, `ChamferCorner` and `Corners` docs; `blend_corner/rollover.rs` read for Open 3.
- The polyhedral closed forms are worked by hand (prism unions by inclusion-exclusion).
- The Várady et al. blend survey's vertex-blend taxonomy: setback versus closed-form corner.
- The permissive kernels in 60/66 were not read for this sub-step. The corners here are plane-plane-plane intersections with no design choice left open beyond the routing; the Swept turn and roll-over (Open 2, 3) are where they should be consulted.

**Work counts.**
- Existing paths: the round corner tests (the corner and setback binaries, 23 tests) were counted with throwaway call counters on `away`, `beside`, `rails_of`, `trim_rail` and `rib_on`. Before and after, the counts are identical: 1413, 911, 342, 134 and 67. The round classify gains one count over the asks per corner, and `mitre` gains two `exact` matches.
- New code costs:
  - chord mitre: 4 `trim_rail` (8 pcurves) and 2 ribs (2 pcurves);
  - facet: 6 `trim_rail` (12 pcurves) and 3 ribs (6 pcurves);
  - classify of a chord turn: 3 `away` and 2 `rails_at`;
  - classify of a facet: 3 `rails_at` plus one per face.
- Each new test runs in 0.1 to 0.3 s in debug, like the round corner tests.

**Tests** (`tests/chamfer_corner.rs`, new; all closed-form volumes to 1e-9):
- two equal chamfers mitre at a block turn, `1000 − (10 d² − d³/3)`, with the mitre's ends at `(10−d, 10−d, 10)` and `(10, 10, 10−d)`;
- a radius chord mitres as the chamfer of its feet;
- 2/1 distances on both edges mitre, `10 t s − t² s / 3`;
- a 120° prism turn, `d² 10 − 3 cot 60° d³/6`;
- unequal 1/2 chamfers at a turn are BL22's;
- three equal chamfers meet on a facet normal to (1,1,1), through the three crossings, `1000 − (15 d² − 2 d³/3)`;
- unequal 1/2/2 chamfers meet on the facet through `(8,9,10)`, `(8,10,9)` and `(10,8,8)`, while 1/2/3 (a facet lying along z's chamfer) is BL22's;
- routes by name: the apex is BL15, an asked setback is `AskedSetback`, and a chamfer with rounds is `Section`;
- the facet is bit-equal from run to run.

**Tests changed on purpose.**
- `tests/size.rs` `a_corner_of_chords_is_row_bl15` is renamed `a_corner_of_chords_is_row_bl15_s`. It proved chord and chamfer corners were refused naming BL15. Now a two-chord turn is built, and three chords under the default are refused naming BL15 (the apex).
- `tests/corner.rs` `chord_width_and_chamfer_rails_set_the_setbacks_per_face` asserted that a chamfer meeting two rounds was `Unsupported { row: "BL15" }`. It now asserts `ViaSetback { why: Section }`.
- Nothing was removed.

**Bugs.** None found in existing code. One finding: the truth row names the pin test `turn_over.rs`, but that file is about turning a sheet over (SwapUV), not blend corners. The pin's chamfer-corner reference is `blend_chamfer_corner.rs`.

**Checks.**
- `cargo fmt --all`: clean.
- `cargo clippy -p scx-blend --all-targets -- -D warnings`: clean, also after the merge of main.
- `cargo nextest run -p scx-blend` on the chamfer_corner, corner, size and setback binaries: 41 passed.
- `xtask lint`: clean.
- No compared code changed (scx-blend has no difftest group yet), so no difftest ran.

**Open.**
1. The three-chamfer apex mitre (`ChamferCorner::Mitre`, the default): each face end needs two straight ribs through the apex. This needs a `FaceEnd` with two ribs and `Insert::add_face` taking more than one edge per end.
2. Swept turn (`Turn::Swept`): for a convex upright edge between concave rounds, the corner is the inner horn torus about the upright edge. Its pole on the axis needs a collapsed edge in a corner face, and the plate gets a new quarter-circle contact. The volume follows from Pappus.
3. Corner roll-over (#10876), classified from the plan and the `Leave` records: a torus about the convex round's axis (major `r1 + r2`, minor `r2`) plus creases with the cliff faces.
4. End Open (`Corners::Open`): remove each set-back corner's patch and return the named `Hole`. It waits on the vertex blend's fill (BL14d) to have a patch to leave out.
5. Concave chamfer corners (a pocket's inside corner) take the same routes but have no closed-form test yet.

## BL19 as built (11-30)

**Built.** 78's LO6 entry, widened in place (ruling B: one `identify`, one `remove`, no second API), in `crates/scx-local/src/blend.rs`:

- `identify` reads each face by three routes, strongest first, and every chain face carries how it was read:
  1. **Stored** (`Identified::Stored`, `RoundKind::Blend`): a procedural face on `Definition::Blend` is a round when its net is certified (a finite bound; `NotAFillet::Unproven { bound }` otherwise) and a face on each support's surface (the base's, moved by the net's `place`) lies beside it (`NotAFillet::SupportsNotBeside` otherwise). The edges to those faces are its rails, every other edge is transverse, its radius is the constant size where there is one. The definition is the round, so no tangency proof runs.
  2. **Certified** (`Identified::Certified`): a cylinder or torus round that passes LO6's predicate and has one support face on each side gets a definition rebuilt from the body (spine the ball centre's path, the cylinder's axis or the torus's core circle; rails the supports' pcurves of the rail edges; each side the one the centre lies on; `Size::Constant(r)`, `Section::Circle`). It is the certificate when BL4's `Blend::exact` decides it is exactly this face's surface (same kind, radius and axis to the zone).
  3. **By predicate** (`Identified::ByPredicate`): cones, balls, and rounds whose supports BL4 has no class for (a NURBS support, a split side). No definition.
- `FilletChain` gains `hows()` and `definitions()` per face; `how()` is the weakest of them (the enum is ordered weakest first).
- A face that only samples agree with is never a round: a NURBS face is `NotAFillet::Kind` whatever it approximates.
- `remove` is unchanged: `LO5`'s `delete_faces` over the chains' faces. LO5 extends analytic supports only, unbounded closed forms, so a grown support is exact. A NURBS or procedural support is refused as `DeleteUnsupported::Surface`, so `grow_face` is never run without a bound. Rings stay geometry: `closed` is read from the walk, with no flag.
- OF6 (`scx-offset/src/blends.rs`): its `debug_assert` now takes `Certified` too. It still asks LO6 only when a ruling-across face is offset. Its tests pass unchanged.

**Bug found and fixed (LO5).** `ring()` boxed the part added to each spoke by comparing the new interval with the old. A periodic spoke (a sphere's meridian seam) can come back a whole period on (`[6.20, 7.13]` against `[0, 0.85]`). The box then took in nearly the whole circle and reported `MeetsOtherFaces` on faces the closure never reaches. Every ring next to a sphere was refused (post with a spherical cap, plate with a ball). The new interval is now read in the old one's period before comparing.

**Decisions (proposed rulings).**

1. *Certify by rebuilding a definition and asking BL4, not by a second predicate.*
   - For: BL4 is the one place that says which blends are analytic. Its answer for the rebuilt definition being exactly the face is a certificate in the plan's sense (80 row BL19: "uses BL4 with a certificate"). The rebuilt definition is what a caller (OF6, a reblend) needs anyway.
   - Against: the rebuild reads the face's own axis to place the spine, so the check is partly circular. The circularity is broken by the supports: BL4 derives the centre line from the support offsets alone and must land on the face's axis and radius.
   - Adversarial: a face tangent to supports that BL4 can't class (a NURBS support) loses nothing; it stays `ByPredicate`. A wrong side choice gives a different `exact()` that fails the comparison, so no false certificate results, at worst a demotion.
2. *Stored definitions are trusted without tangency proofs.*
   - For: the net is certified against the definition within its bound (BL3). Proving tangency of a net to its supports would re-derive what the record states, at the cost of the slowest proofs LO6 runs.
   - Against: a corrupted record (supports edited since) could be read as a round. That is why the supports must be the faces beside it (exact surface equality, `place` applied), and an unproven net is refused.
   - Adversarial: a face whose supports were trimmed but not re-surfaced still matches, which is right, because trimming keeps the surface.
3. *Exact equality for stored supports*, as OF6 does, rather than geometric near-equality.
   - For: `blend` writes the same surface, `Draft::transform` moves both the same way (tested: a translated G2 round is still `Stored`, its `place` not the identity).
   - Against: a support re-fitted by another op would no longer match. That gives `SupportsNotBeside`, a refusal, never a false round.
4. *Remove recertification is not built.* The plan's "or recertifies them" applies to procedural supports. LO5 refuses those by name, so nothing is grown unbounded. `BlendNet::edited` recertification for a grown procedural support is Open, below.

**Sources.**
- The pin, as reference and lessons: `identify_fillet.rs`, a sampled circle fit with a `9999` sentinel, not ported; the `fillet_removal_check` and `fork_*_fillet_removal` tests, used as cases with our own closed forms.
- BL3's and BL4's write-ups (this doc).
- The public behaviour of commercial defeaturing, from general knowledge, not re-read in this session. Parasolid documents blend identification returning the blend's parameters, and blend deletion that heals by extending the neighbours. OCCT documents `BRepAlgoAPI_Defeaturing` (documentation only, its code is LGPL) as removing faces and extending the adjacent ones.

Both match the route taken here: definition first, heal by exact extension.

**Work counts** (release, best of 5×300 `identify` calls on a 24-core build machine; before = 583d7fc3):

| Case | Before | After |
|---|---|---|
| one block-edge round (one cylinder face) | 22.7 µs | 23.9 µs (+1.2 µs: one certificate) |
| every block edge rounded (20-face chain, 12 cylinders) | 8452.7 µs | 8445.2 µs (noise; 12 certificates ≈ 0.15%) |
| tangency proofs per `identify` | unchanged | unchanged (the certificate runs none; a stored face runs none) |
| LO5 `ring()` | — | 2 flops per spoke; rings beside spheres now close instead of refusing |

**Tests.**

`crates/scx-local/tests/blend.rs`: revolved rings with the round in the profile (the 2-D round by half-angle forms). Each is identified as one closed certified torus whose definition's `exact()` has the face's radii, and is removed back to the closed-form sharp volume (solid, bit-equal second run):

| Case | Sharp volume |
|---|---|
| post r5 h6 with a frustum 5→2 h4, at r 0.5 and r 1 | 202π |
| two frustums | 352π/3 |
| post r4 with a spherical cap (R5 about z 3) | 340π/3 |
| concave ring between a plate r8 and a ball r3 | 464π/3 |

The same file also has `a_nurbs_face_that_samples_agree_with_a_round_is_not_identified` (the cube round's exact rational NURBS as a face: `Kind`). `a_cube_edge_round...` now asserts `Certified` where it asserted `ByPredicate`. This is a stronger truth, on purpose.

`crates/scx-blend/tests/identify.rs`:
- `a_circular_block_round_is_certified_and_its_definition_is_the_face`: size, section, axis and radius to 1e-12.
- `a_g2_block_round_is_read_from_its_stored_definition_and_round_trips`: `Stored`, `RoundKind::Blend`, G2 section and size 2 read back. Removed to 1000 and 6 faces; reblended from the read definition, the rounded volume comes back to 1e-9.
- `a_moved_g2_round_is_still_read_from_its_stored_definition`: translated body, `place` not the identity, still `Stored`, removed to 1000.

No test removed or weakened.

**Checks.**
- fmt clean.
- `cargo clippy -p scx-local -p scx-blend -p scx-offset --all-targets -D warnings` clean.
- nextest of `scx-local` `blend` and `delete`, `scx-blend` `identify` and `scx-offset` `offset_blends`: 34 passed.
- `xtask lint` passed; difftest `t_local` 2 passed.

**Open.**
1. An unproven stored net (`NotAFillet::Unproven`) has no test body. No public route builds a blend face with an infinite bound on a body. The arm is a one-line read of `BlendSurface::bound`.
2. `SupportsNotBeside` likewise has no test body: no op yet edits a support's surface under a stored round.
3. A turned (oblique-rotated) body: the stored round is still read, but LO5's axis-aligned box check refuses the removal as `MeetsOtherFaces`. An oriented-box or exact-patch check in LO5 is needed.
4. Recertifying a grown procedural support on removal (`BlendNet::edited` over the grown span) instead of refusing it.
5. Still open from LO6:
   - chains past one round or ring (turns, balls, the rounded block's top rim, which needs a band closure in LO5: one whole loop on the top face, the other over the walls with a spoke at each junction);
   - an open chain ending on a section plane;
   - rounds split along a ruling (`NoRails`).
6. OF6 could read `definitions()` instead of its own stored-definition reader. Left as is, to keep OF6's tested path unchanged.
## BL7n as built (11-30)

A sub-step of row `BL7n`: the leave intersector (BL7a's `leaves`, where a rail leaves its face) now certifies the crossing with a **NURBS face across**, and the crossing on a **NURBS support** needs nothing new. Procedural faces are refused by name. The rib cut (`GeomError::RibNeedsGeneral`, the blend surface against an end face) is not part of this step (Open 1).

**Prerequisites checked.** SM6b, SM7 and SM8 are built (04 rows 11-28). The leave intersector needs none of them directly. It uses `scx_surface::patch::Patch` (homed on one knot span, moved there from scx-ssi with BL1) and scx-algo's `newton` and `krawczyk_region`. scx-ssi's general marcher fits the rib cut (a surface-surface curve), not this question (a curve-surface point): decision 1.

**API.**
- `TraceError::NeedsGeneral { face }` is renamed `TraceError::Procedural { face }` (`trace_procedural`). It is now raised only for a procedural face across or a procedural support.
- New `TraceError::Undecided { edge, boundary }` (`trace_undecided`, kind Unsupported). A NURBS crossing near `boundary` whose Krawczyk test proves no box, or an edge-curve inversion that fails there. Never a Newton point in place of a proof.
- `leaves` itself has an unchanged signature. A NURBS face across now gives a `Leave` with the same contract as an analytic one: `point` within `bound` of the exact foot, `on_edge`/`gap` on the edge, the window `t` holding the crossing, unique within Krawczyk's region.
- scx-blend depends on scx-algo (layers allow it).

**How** (`crates/scx-blend/src/leave/patch.rs`). The crossing is a root of `F(t, a, b) = x_j(t) − S(a, b)`. Here `x_j` is the rail's exact foot (a certified station's proved box through the support's patch) and `S` is the NURBS face across through its patch on one knot span.
1. Seed: the station at the middle of the trace's bracket, and its foot inverted onto `S` (the certified NURBS inversion, charged 1).
2. Newton in `(t, a, b)`. The columns are `x'(t) = S_u·u' + S_v·v'` (from the station's knot velocity) and `−S_a`, `−S_b`. The home span moves to the root's span, at most twice. A step farther than 128 bracket widths from the seed stops Newton, and a root farther than 64 (the analytic path's `2^WIDEN` reach) is passed over: both are another crossing of the surface, as the analytic window passes over one outside it.
3. Screen: the root's point must lie within 4 edge accuracies of the candidate's edge (or of an edge end), else the root is a crossing of the surface away from this edge and is passed over.
4. Proof: `krawczyk_region` about the root. `F` at the middle comes from the station's proved box (taken once, before the test, since the test reads `F` only there). `F'` over a box is `x'(T)` from `Blend::rail_sweep` over `T` through the support's `Jet1`, with `−S_a`, `−S_b` from the face's `Jet1` over `A × B`. A box whose `A × B` leaves the home span is refused, except past the surface's own domain end (decision 2).
5. The proved root's `T`, a station at its middle, and the sweep over `T` then take the analytic path's `offer` step unchanged (point and bound by `reach`, the edge inversion, the first along the march).

The analytic faces across keep BL7a's window loop, run only over the analytic candidates, with the same stations in the same order. A NURBS support needed no change: `station::in_piece` already keeps a station's box in one span of a NURBS support, and `foot_over` and `slope` read the support through `Patch`. `closed.rs` (the closed-form trace) now declines a face whose candidates include a NURBS face across, as it did before by failing `candidates`. Its `intersect_curve` hit is not certified to the closed path's window rule, so the general trace decides.

**Decisions (proposed coordinator rulings).**
1. *A direct curve-surface Krawczyk system, not scx-ssi's general marcher.* For: the question is a point (where a curve meets a surface), so a 3 × 3 square system with a proof is the minimal certified answer. The marcher would give the curve support ∩ across, which is the boundary edge itself, and a second root-find along it would still be needed. SM7's marcher costs 440-4400× the pin per call (73), against about 2 ms here. Against: two certified intersectors to maintain, and this one finds one root per candidate (the one Newton reaches from the bracket's middle). Adversarial check: could Newton converge to a crossing other than the first one along the march and miss the true exit? The seed is the trace's own bracket, which holds the exact exit to the trace's bound, and the screen requires the root on this edge. A different crossing of the same surface on the same edge within 64 bracket widths would have to come within the bracket's reach, and the Krawczyk region then proves the root unique there. A missed root gives `NoCrossing`/`Undecided`, never a wrong point, unless an analytic candidate beyond it is certified first (Open 4).
2. *Past the domain end the span polynomial is the surface.* For: an edge on the NURBS boundary (the usual case: a face trimmed to its patch, as `as_nurbs` makes it) puts the root on the domain edge, so a proof box must poke past it. `Patch` encloses there on the end span's continuation, which is the surface as an analytic formula continues an analytic kind. The face's crossing is still screened to the edge. Against: the continuation is not the face, so a root just outside the domain is accepted as a crossing of the edge. The `offer` step's edge test (gap within bound plus accuracy) still holds the point to the edge, as for analytic faces whose formulas continue too. Past an interior knot the box is refused: that would be another span's polynomial.
3. *`Undecided` rather than pass-over when the proof fails.* For: a root Newton found on this edge is a likely exit, and passing over it could pick a later crossing, a wrong answer. Against: some cases that a sampled answer would get right now refuse. Adversarial check: a grazing NURBS crossing (tangent rail) is exactly where no box proves, and the analytic path gives `Grazing` there, a refusal too.
4. *Procedural is a typed refusal.* Patch gives no enclosure of a procedural surface (its net plus an uncertified bound: PF-proc, research 75 §13.27), and scx-ssi refuses it too (`SsiError::Procedural`). A sampled answer is ruled out.

**Sources.** The pin's `fillet_intersector` (lands a clipped marching step on the boundary, no certificate and no NURBS-specific path: lesson only, the window and on-edge screen kept from BL7a). Krawczyk (1969) and Moore, Kearfott and Cloud, *Introduction to Interval Analysis* (2009) for the existence-uniqueness test. Neumaier, *Interval Methods for Systems of Equations* (1990) for the region uniqueness. Patrikalakis and Maekawa, *Shape Interrogation for CAD/CAM* (2002), ch. 5 (curve-surface intersection as a square system, Newton then interval verification).

**Tests** (`crates/scx-blend/tests/leave.rs`; truth is the closed forms, not the pin):
- `a_nurbs_end_face_is_left_where_its_plane_is`: one end of the block as its NURBS image. All four leaves are at `x = 0, 10` on the rail lines, two of them onto the NURBS face, none at a vertex.
- `both_nurbs_end_faces_are_left`: both ends NURBS, all four leaves onto NURBS.
- `a_nurbs_round_bar_is_left_on_its_circle`: the bar's cylinder as its rational image. Leaves at `x = 5 ± √20` (cap) and `5 ± √11` (wall), bounds ≤ 1e-4, windows ≤ 1e-6.
- Removed on purpose: `a_nurbs_face_across_is_row_bl7n` (it proved the NURBS refusal named BL7n). That refusal is what this row replaces, and the three truth tests above stand in for it.
- All BL7a analytic tests unchanged and passing.

**Work.**
- Existing paths: no added work. The analytic leave cases (block, bar, cylinder support) charge 0 units before and after, because the closed-form path answers them. BL7a's general window loop runs the same stations in the same order. `closed.rs` adds one scan of the candidates.
- New path (release, a loaded 24-core build machine, 20 repeats; throwaway timers, not committed), `leaves` of one run:

| case | units | time |
|---|---|---|
| block, one NURBS end | 216 | 5.4-8.2 ms |
| block, both NURBS ends | 390 | 8.7-13 ms |
| bar's NURBS cylinder | 436 | 12-15 ms |

- Per NURBS candidate: seed inversion about 70-130 µs, Newton about 0.55-0.8 ms (each step a station and a knot), Krawczyk proof about 1.0-1.6 ms (each `F'` box two stations, two knots and a sweep).
- Stopping a far Newton early (the other end's face) took the units from 222/404/480 to 216/390/436.

**Checks.** fmt clean; `cargo clippy -p scx-blend --all-targets -D warnings` clean (and after the merge of main); `cargo nextest run -p scx-blend --test leave --test trace` all passed; `xtask lint` clean. No compared crate changed, so no difftest.

**Open.**
1. The rib cut on a NURBS end face (`GeomError::RibNeedsGeneral`): the blend surface against the face, a surface-surface curve. This is where `scx_ssi::general::intersect` fits.
2. Tracing on a NURBS support. Leaving one needs nothing new, but BL6's trace on the block with its top as a NURBS image runs out at its first station (`RunsOut { t: 0.5 }` both ends), so no leave is reached. That is a trace (BL6/BL8n) item, untested here.
3. Procedural faces across and supports: certify on the net plus a derivative bound on the gap (PF-proc's open item).
4. One root per NURBS candidate, the one Newton reaches from the bracket's middle. Two crossings of one NURBS face on one edge within the bracket's reach are not separated (a subdivision of the window, as the analytic path's sign test does, would be the fix).
5. A proof region straddling an interior knot is refused (`Undecided`). Splitting the box at the knot, or a two-span patch, would prove it.
6. Proof cost: the Krawczyk widenings each take fresh stations and knots at `T`'s ends. Caching them per end would roughly halve the proof.

## OF4n as built (11-30)

OF4n asked for tubes on curved edges other than lines and circles, built with PK3b's pipe. `Join::Round` already builds them: OF4's round is the extended join plus `scx_blend`'s rolling ball of radius `|d|` on each parting edge, and the ball's centre runs on the old edge `E` for any edge curve, since both offset supports are `d` from it. OF4 refuses no edge by curve kind. Probing found one defect on the way, in the curve hull (below), and no new refusal to add. OF4n fixes that defect and adds closed-form truth tests on ellipse rims.

**Decision: the rolling ball is the tube (A); no PK3b pipe (B).**

- For A:
  - It is exact by construction. The envelope of a ball of radius `|d|` whose centre runs on `E` is the tube, and the blend's stations are certified (Krawczyk) with the net's bound recorded. The ellipse-rim rounds below match Steiner's volume to 1e-9 relative (1e-12 in probes) and pass the check.
  - It reuses the blend's ends, leaves, corner balls and insertion, so the tube meets the analytic tubes (OF4f) and vertex balls with the topology OF4's tests already hold.
  - It covers every edge kind the blend's trace covers: ellipse, parabola, hyperbola and NURBS edges between analytic supports.
- Against A: it marches and certifies. A cut-cylinder round costs about 1.2-2.9 s and a cut-cone round about 7 s, against milliseconds for OF4f's closed forms. Each rail is a NURBS fit with thousands of spans (the cone's top rail has 11 386 control points).
- Against B:
  - PK3b's `Path` has only lines, arcs and helices (`frames.rs` `Piece`). An ellipse or NURBS edge is not a path, so B would first need a new piece kind for every edge curve.
  - PK3b certifies slowly (04 row: a quarter torus takes 31 s, and a straights-and-rounds wire stops `Unproven` after 149 s).
  - The pipe would still need the blend's rails, ends and corners to sit in the body.
  - The pin's pipe fallback (`offset_executive/p1.rs`, `create_pipe_sweep` along the edge's trimmed NURBS) is a sweep followed by a union. The plan forbids that union for Round (§6f; 04 row OF4).
- Adversarial check: is the blend's tube the same surface as the pipe? Both are the set of points `|d|` from `E` on the parting side, bounded by the two contact rails. At each spine station the ball touches both offset supports, so its centre is `d` from both and lies on `E`. Every rim test below checks this through the volume, since Steiner's formula holds only for the exact Minkowski sum. The cases were also run inward: an elliptic boss probed inward (concave edges) builds too.

**Defect fixed: a derivative box over a range a few ulps wide** (`scx-curve` `hull.rs`). A cut frustum of radii 6 and 3, cut at 0.4 rad, round `d = 1`: `Exhausted`, though the blend built. The offset top plane's single loop is one closed rail pcurve (degree 3, rational, 11 390 knots). `Boundary::made` could not sign its area, so the face had no `uv_box` and the gate's `faces_cross` stayed undecided (`Why::Enclosure`). The cause: an eighth-cut of the area's mean-value form landed 8.9e-16 below a knot. The hull's derivative over that sliver was the difference of its Bezier points over `b - a`, so rounding over ulps gave ±1447 for a derivative of size 5. Below a 1024th of its span, a range's derivative now comes from the blossoms with the unit direction as one argument (`p f(δ, a^(p-1-j), b^j)`). These divide by the recurrence's knot intervals, each at least the span's width, never by `b - a`. Wider ranges keep the old differences bit for bit.
  - For: exact (the same Bezier hodograph, computed stably), local to the narrow case, and every hull caller gains: area signs, enclosures, `nurbs_invert` reads.
  - Against: two code paths. One path everywhere would cost 1.55x per hull call (measured 240 against 370 ms for 200 000 calls, release build); the threshold keeps the common range at the old cost (225 against 228 ms, noise).
  - Alternative weighed: snap area cuts to knots in `boundary.rs`. That fixes one caller and leaves `enclose_jet_over` wrong for the others.

**Work counts** (side-channel prints, not committed; `report.work` of `offset_faces`).

| Case | Before | After |
|---|---|---|
| cut cylinder r 5, α 0.35, d 1 | 3653 | 3653 |
| cut cylinder r 5, α 0.8, d 0.5 | 3933 | 3933 |
| cut cone 6→3, α 0.4, d 1 | `Exhausted` (blend built, gate undecided) | 39 479, about 7 s debug |
| `enclose_jet_over`, range ≥ span/1024 | same code | same code, same bits |
| hull call, range < span/1024 | differences | p more blossom passes |

OF4's own code and the existing `Join::Round` and `Join::Extend` calls are unchanged. Their hull ranges are untouched unless a cut lands within a 1024th of a span from a knot.

**Tests.**

- `crates/scx-offset/tests/offset_round_curved.rs` (new). Two cut cylinders and a cut cone, each rounded with every face asked. The tests check that the rim is an `Ellipse` edge, the input volume, Steiner's volume `V + S d + M d² + (4/3)π d³`, `Class::Solid`, one procedural tube face, and equal bytes and work on a second run. `V`, `S` and `M` are closed-form integrands in the angle about the axis, summed by the midpoint rule (periodic, so 4096 points reach rounding). `M` is the side's mean curvature (`cos β / (2ρ)`) plus each rim's length times exterior angle over 2. The cone test fails before the hull fix (`Exhausted`) and passes after.
- `hull::tests::an_ulp_range_keeps_a_tight_derivative` (new): a polynomial and a rational cubic over 4-ulp ranges either side of a knot hold the derivative with a box under 1e-6 wide.

No test removed or weakened.

**Sources.** The rolling-ball envelope definition of a constant-radius blend, and the canal surface (envelope of spheres on a spine curve) in Hoschek-Lasser and Patrikalakis-Maekawa: the tube about `E` is the canal surface of constant radius. Steiner's formula for convex bodies, with the mean-curvature integral for a smooth face plus the edge term. Piegl-Tiller on the derivative of a B-spline as a B-spline of degree `p - 1` on differences over knot intervals, and the blossom with a direction argument (Ramshaw's blossoming). PK3b as built and its 04 row. The pin's offset executive pipe fallback (reference only, not taken). No permissive kernel's code was read for this row.

**Refusals kept.** Faces OF2 cannot offset (procedural screw faces: `Unsupported(Kind { face })`), NURBS supports in the blend (BL8n), unequal distances (`JoinWhy::Unequal`) and topology changes (OF3b) stay typed as before.

**Open.**

1. Speed. A closed-form tube for any edge between analytic supports whose offsets share the old uv: rail pcurves equal to the old edge's pcurves, no march. This would take Round on ellipse rims from seconds to milliseconds, and needs a blend face whose rails are given rather than fitted.
2. The rail fits are large (11 386 control points on one cone rim). A coarser certified fit would cut both the blend's and the gate's cost.

## BL14c as built (11-30)

Corner step 6d (row BL14c): the Setback's fill for G2 rounds.

**What landed.**
- scx-make:
  - `n_sided_curvature` makes the same patch as `n_sided_tangent` through one shared private core, so the work is the same. It then bounds the normal-curvature jump across every side: outer sides against the neighbour, inner sides between the two faces. The result is `CurvedFaces { tangent, outer, inner }`, each entry a `CurvatureJump::Within { jump, sampled }` or `Unbounded { sampled }`.
  - New neighbour `Neighbour::Sweep { axis }`: a side curve swept along a line, with normal `a × X'` (rational: `a × (wX' − w'X)`).
  - `Neighbour::cross_curvature()` is 0 for every kind. Plane, cylinder and sweep are all ruled along the direction across the side.
- scx-blend:
  - `setback_fill_g2` returns `SmoothFill { fill, continuity }`.
  - `FillContinuity::G2Unproven { jump, outer, inner }`, or `G1Beside { face }` as the warning.
  - `BlendOptions::continuity: ContinuityDemand` (`AcceptG1Fill` by default, or `RefuseBelowG2`).
  - New `FillError::Net { edge, cause }` (kind from the `NetError`) and `FillError::BelowG2 { face }` (Refused).
  - `setback_hole`'s builder is shared and now takes Gⁿ rounds (radius size) for this path.

**Decisions (For / Against / adversarial).**
1. *A Gⁿ round's side is its own section at the setback, with the round's sweep as neighbour.*
   - For: between planes along a line the round is exactly the sweep of its section. `Blend::section_at` at the station in the section's plane gives the same ball's feet as the circle, so the hole still closes and the rail ends are unchanged.
   - Against: the side is a rational NURBS of higher degree than the arc, so the certificate takes more pieces (below).
   - Adversarial: keeping the circle as the side would leave a gap between the fill and a G2 round, since the round's boundary is not the circle. The spine is the edge's line through the point where both planes meet the section plane, computed from the two plane normals, not taken from the centre. The test checks each side's ends against the rail ends, tangency to both planes to 1e-9, and zero curvature at the feet, which is G2 contact with a plane.
2. *G2 is never asserted; the result is `Unproven` with a certified jump bound or none.*
   - For: the patch matches tangent planes only, and nothing constrains second order. A bound is honest, and the caller can judge it.
   - Against: a caller asking for G2 gets a number, not a guarantee.
   - Adversarial: the bound has to be a real enclosure, not a sample. It encloses the normal curvature `κ = n·((C·T)²S_TT − 2(C·T)|T|²S_TC + |T|⁴S_CC)/(|n|³|T|²)` (do Carmo §3-3; `T` along the side, `C` across) over Bernstein enclosures of the partials (`partials_over::<2>`). Pieces are halved, to depth 8, while the bound exceeds 1.125× the sampled jump. Middles are sampled first, and `jump = max(proved, sampled)`. A non-positive weight gives `Unbounded`, not a guess. The scx-make test checks every bound against an independent fundamental-forms sampling at 65 points.
3. *F16 and the curved-face rule run before any work.*
   - The F16 check is a `NetError::ContactNeedsExact` for a Gⁿ round under `Reduce`/`Taper`, as `BlendNet` does (62 F16).
   - Beside a face that is not a plane, the fill can only be G1 (61 F11; 04 11-27). It is refused under `RefuseBelowG2` (budget unused, tested on a quarter-cylinder corner). Otherwise it goes on to the G1 fill and reports `G1Beside`.
   - Against: today the hole itself is built only between planes, so the accepted path ends at the hole's error (`NotLine` on that corner). That is BL14e's, and is recorded as Open.

Sources: do Carmo, *Differential Geometry of Curves and Surfaces* §3-3 (normal curvature, fundamental forms); Várady, Rockwood, Salvi on n-sided patches and setback vertex blends (G1 by construction, G2 needing curvature data at the sides); Farin, *Curves and Surfaces for CAGD*, on Bernstein bounds of rational partials; pin research 61 F11 and 62 F16. The pin builds no G2 corner fill to compare with. Truth here is closed form: plane curvature 0, the circle's 1/r, and the independent sampling.

**Tests.**
- `scx-make/tests/patch_curvature.rs` (3): a cylinder given as a sweep makes the same patch; a flat square has no jump; on a rounded corner every bound is at least the independently sampled jump, the patch equals `n_sided_tangent`'s, and runs are deterministic down to the budget used.
- `scx-blend/tests/setback_fill_g2.rs` (5):
  - G2 sides are the rounds' sections with zero curvature at the feet;
  - the G2 corner is `Unproven` with a finite bound ≥ every sampled jump, and a repeat is bit-equal down to the budget;
  - `Reduce` is refused with 0 units used;
  - a circle corner through the G2 path gives the G1 fill unchanged (hole, joins, surfaces);
  - `RefuseBelowG2` names the cylinder face with 0 units, and `AcceptG1Fill` is not refused.

**Work** (block corner, radii 1/2/3; debug-optimised test profile; throwaway timers, not committed).

| path | units | time |
|---|---|---|
| `setback_fill` (G1, before and after) | 30 | 1.3 ms |
| `setback_fill_g2`, circle rounds | 1732 | 44 ms |
| `setback_fill_g2`, G2 rounds | 3540 | 0.7 ms sections + 150 ms patch |

- `n_sided_tangent` and `setback_fill` do exactly the same calls as before: no added work.
- The new cost is all in the curvature certificate, one unit per piece. The largest bound is 31.7/mm (sampled 28.2) on one outer side of the G2 corner, and 33.4/mm (29.8) for circles. Inner sides stay under 2.1/mm.

**Open.**
1. A fill that is G2 by construction: match the neighbours' normal curvature across each side (Várady/Salvi curvature-matched n-sided patches). This would turn `Unproven` into a proof.
2. The accepted path beside a curved face ends at the hole (`NotLine`/`NotPlanar`) until BL14e builds holes beside curved faces.
3. The bounds are 10-15% over the samples at depth 8. Deeper halving or a tighter enclosure of `|n|³` would tighten them at more units.
4. `Size::Radius` only. A chord or law size on a Gⁿ round is refused at the hole, as before.

## BL18 as built (11-30)

**Scope.** A sub-step of BL18, as the brief allows: the fillets corpus is in the difftest as the progress count (not the step-9 gate), with one new `&Brep` query, `scx_blend::edge_faces_along`, that the corpus needs for `chamfer_sides`. The rest of the `&Brep` front (`band_room`, `carried_faces`, `tangent_chain`, `edges_share_wedge`, `without_splits_at_picks`) and `InsertError` → `BlendError` with named sizes are Open.

**Built.**

- `crates/scx-difftest/tests/diff/t_fillets.rs`, test `fillets_corpus_progress` (release, about 15 min on 24 cores). Every blend call of the 326 cases of the pin's `kernel_cases/fillets` (`blend_dropping`, `chamfer_sides`, `blend_setback`, `blend_setback_open`, `fillet_variable`; 307 calls), each on the recorded body it starts from (traced through the case's `copy` and `tagged` steps). scx opens the record with `scx_import_sc` (`record::Brep::from_value`, `build`, `finish`) and maps the picks through the build's index; the pin opens it with `Body::from_record` under `UpstreamFixes::NAMES` set per worker thread, as the rig does. Each call lands as `built` (volume and the `scx_check` contract), `setback` (`ViaSetback`/`Crowded`), `unsupported` (with its row or name and the trace or corner cause), `refused`, `failed` (defect, budget, panic) or `input` (the record does not open or the call does not map). Truth is the case's hand-derived `expected.volume_mm3` within its tolerance (the rig's `within` rule), judged on a case's one blend call when it is the last step; an expected refusal takes a refusal as correct. No pin number is an expectation.
- The gate it carries: a call landing worse than `fillets_count.txt` records (rank: built+truth > built > setback > unsupported > refused > failed > input); a built body breaking the contract or missing its truth, unless named in `KNOWN` (each a bug below; a listed call that stops failing fails the test, so the list stays current). `HANGS` names two calls that spin outside the budget; they land `failed` with the reason and are not run. `SCX_BLESS_FILLETS=1` rewrites the count; `SCX_FILLETS_ONLY=<substring>` runs a subset. The side-by-side table goes to `fillets_outcomes.txt` in the test's temporary directory.
- `scx_blend::edge_faces_along(&Brep, EdgeId, Vec3, &mut Budget, &Stop) -> Result<[(FaceId, f64); 2], TraceError>`: the edge's two faces with the dot of each face's outward normal at the edge's middle with `dir` (the `chamfer_sides` "along" pick). A read of `&Brep`, no copy; two foot inversions. Test `tests/query.rs` on a block edge with exact expectations.

**Where blends stand (307 calls, tip of this branch, after merging main with BL7n, BL14b and BL14c).**

| scx lands | calls | detail |
|---|---|---|
| built | 92 | truth met 80, no truth to judge 9 (not a case's last step, or no volume), truth missed 3 (bugs 2, 3, 4) |
| setback (`ViaSetback`/`Crowded`) | 18 | `Crowded` 12, `NotPlanar` 4, `Section` 2 |
| unsupported | 160 | trace (plan) 58: `trace_rail` 40, `trace_station` 8, `trace_undecided` 6, `trace_knife_edge` 3, `trace_procedural` 1; corner (BL9-BL14e) 45: `End(RunsOut)` 34, `Join(Cliff)` 6, `Meet{Convex}` 3, `Turn` 2; unrolled (BL16) 41: `Section` 21, `Partway` 7, `Chain` 5, `NotLine` 3, `NotStrip` 3, `Blocked` 2; geometry (BL7n) 14: `geom_rib_needs_general` 13, `geom_needs_fitter` 1; swept turn (BL15) 2 |
| refused | 2 | `trace_size` 1 (the expected refusal, met), `trace_smooth` read 1 |
| failed | 25 | `blend_trim` 15, `blend_finish` 8, hangs 2 (bugs 5, 6) |
| input | 10 | the record does not build at a face 9 (scx-import-sc), `finish` refuses 1 |

The pin on the same calls, under every upstream fix: built 291 (truth met 214, no truth 77), refused 15 (12 are the expected refusals), unsupported 1. Of the 92 scx builds, 91 are built by the pin too, and every volume scx and the pin both judge meets the same truth except the three misses. Of the 15 calls whose truth is a refusal, scx refuses 1, sends 11 to `unsupported`, 1 to the Setback, 1 to `failed`, and builds 1 wrongly (bug 4). So scx meets 81 truths (80 volumes, 1 refusal) where the pin meets 226 (214 volumes, 12 refusals); the trace (58 calls), corners (45) and unrolled overflows (41) are the largest gaps. Merging main moved four calls against the pre-merge count: `every-chamfer-pocket-rim-two-distances-2-1` unsupported → built (truth met), two to the Setback (`14755-round-between-cone-and-plane-chamfers#0`, `4141-fillet-corner-after-wedge-cut-beside-bspline`), and `1390-chamfer-hole-rim-touching-bottom` from the Setback (`Crowded`) to `unsupported` (corner `Meet{Convex}`); its truth is a refusal, so neither landing meets it. The count is blessed after the merge.

**Bugs found (named in the test's `KNOWN` and `HANGS`).**

1. *Contract: `face_unbounded` on 5 built bodies* whose volumes meet their truths: `1986-chamfer-arc-edge-of-joined-sectors`, `219-pattern-of-filleted-pockets`, `2852-fillet-outer-round-concentric-with-inner`, `5300-fillet-tube-rim-as-wide-as-its-wall`, `every-l-bracket-both-bends-r3-r8-concentric`. A face's first loop is wound the wrong way (scx-check's reading); all have a round or chamfer along a closed or concentric arc, so the insert writes a loop's sense wrongly where a rail is a whole circle.
2. *`cov-fillet-variable-box-edge-1-to-5-on-its-cone`*: scx 11955.6490 mm³ against the truth 11956.2224 (rel 4.8e-5 against a 1e-5 tolerance; the pin meets it). The case's method names the true envelope of the rolling ball; scx's law round reads as great-circle sections, which differ off a constant radius.
3. *`cov-fillet-section-curvature-pipe-on-plate-r2`*: scx 40302.5908 against 40307.8856 (rel 1.3e-4 against 1e-7). The G2 `EqualArea` section beside a curved support is not the section the truth derives.
4. *`2893-chamfer-two-distances-past-the-top-refused`*: the truth is a refusal (the chamfer is wider than the face); scx builds a body without a box on face 3 (contract `Undecided`), where the plan's room check should refuse with the largest size that fits.
5. *`14283-chamfer-tangent-bore-edges#3` hangs* (over 10 min, no budget charge within 150 s at 1e9): `Tracer::march` → `Boundary::side_cell` → `Tree::side_at` → `walk` → `boundary::halve` (recursive) → `Curve2::enclose_over`. `side_at` has its own `u32` budget, but neither it nor the march charges the op's `Budget`, so the march repeats it without end.
6. *`cov-fillet-exact-cone-cylinder-sharing-a-ball-r1#3` hangs* the same way in `Tracer::march` → `Blend::rail_knot` → `net::feet_series` → `system_series`: unbudgeted inside the march.
7. *Contract: mass sign undecided* on `cov-junction-tee-oblique-round` (volume equals the pin's to 1e-9; no truth): `scx_mass` cannot decide shell 1's sense.

**Decisions (proposed rulings).**

- *The unit is the call, not the case.* For: setback and copy cases hold several blend calls, each a distinct ask, and the count must show each. Against: the truth only judges one call per case. Adversarial: a case with several calls could hide a broken early call; every call still gets the contract, so only the volume goes unjudged there (9 such builds).
- *scx opens the recorded body itself* (`scx_import_sc`), not a body translated from the pin. For: the count measures scx end to end, and the 10 `input` calls are real import gaps. Against: import gaps hide blend results behind them. Adversarial: 10 of 307 is small and named; translating pin bodies would test a path no user takes.
- *Known defects are listed, not gated silently.* For: the progress count must pass on today's tree and still fail on any new break; listing each case with its cause keeps every defect visible, and a listed case that starts passing fails the test until it is taken off. Against: a list is a place for defects to sit. Adversarial: the list is 9 rows, each tied to a bug above; a blanket "known failures pass" switch was rejected.
- *Hangs are named and not run.* For: the run finishes in 110 s on 24 cores instead of never; the reason is in the outcome. Against: a fix elsewhere could make them pass unseen. Adversarial: both are bugs 5 and 6, and removing them from `HANGS` is the fix's test.
- *`auto` turns run as the default; `swept` is `Unsupported` (BL15).* The pin's `Turn::Auto` picks per corner, which scx's corners do by construction.
- *`chamfer_sides`' `along` pick is a library query* (`edge_faces_along`), not test code, since the row names `edge_faces_along*` as part of the front. The larger dot picks the face, ties to the first, as the pin's rig does.

Sources: the pin's rig (`solidcore-ops/tests/kernel_cases.rs`: the step semantics, the `within` rule and fixes per thread), research 76's corpus census, research 61 F11 (the corner reasons), and each case's `method` text for its truth. No pin number is an expectation; the pin's column is shown beside scx's for reading only.

**Work counts.** No existing path changes: `edge_faces_along` and the test are new code, and `scx-import-sc` is a new dev-dependency of scx-difftest. `edge_faces_along` costs one `chain::read` and two foot inversions per call. The corpus run: 110 s wall in release on 24 cores (the pin's side included).

**Checks.** `cargo fmt --all --check` clean; `cargo clippy -p scx-blend -p scx-difftest --all-targets -- -D warnings` clean (after the last merge of main); `cargo nextest run -p scx-blend --test query` 1 passed; difftest `t_fillets::fillets_corpus_progress` (release, blessed) `test result: ok. 1 passed`; `xtask lint` passed.

**Open.**

1. The rest of the `&Brep` front: `band_room`, `carried_faces`, `tangent_chain`, `edges_share_wedge`, `without_splits_at_picks` as reads, and `InsertError` → `BlendError` with named sizes (the refusal carries the largest size that fits, which bug 4 also needs).
2. The step-9 gate: waits on the corner rows BL14b (running), BL14c/d/e, BL15, BL22, BL24, and on BL7n and the plan for the 58 trace and 14 geometry `unsupported` calls; then the three conditions of the row (total `classify`, built/Setback/`Unsupported` only where the N-sided fill is missing, moved results checked against §8 truths).
3. Bugs 1-7 above; the 15 `blend_trim` and 8 `blend_finish` failures (each a call the pin builds) are not yet diagnosed one by one.
4. The 10 `input` calls are scx-import-sc gaps (a face that does not build), outside blends.

## BL14d as built (11-30)

`blend_with` now fills a setback corner in the body. A corner routed `ViaSetback` that is a meeting of three or more rounds or a turn of two gets the Setback's hole and G1 fill (`setback_fill`, BL14a/BL14b). Its rounds end at their sections. The fill's sheet is copied into the same draft as the rounds.

The result is reported as `Blended::fills`, one `MadeFill { vertex, faces, sides }` per corner:
- `faces` are the fill's faces in the blended body;
- `sides` are the G0 bounds that `n_sided` proved, one per side of the hole.

The fill has no exact surface to measure against. Its faces are `Unproven`, and nothing is claimed for them except the sides' bounds (R16).

**Insertion** (`insert.rs`, `corner::setback`):
1. **Routing.** `refuse_corners` lets a `ViaSetback` corner of kind `Meet` or `Turn` through. Each such corner's fill is made before any face is read, so every refusal still comes before the draft is written.
2. **Corner solve.** `corner::setback` trims each round's two rails at its section's plane (the circle's plane, at the setback). It checks each rail end against the hole's section end on the same face, within the reach, and sets the face end to `FaceEnd::Rounded` with slot `i` and the section arc as its rib. From there the ball's machinery makes the rib edge, shared by slot.
3. **Sheet vertices.** A sheet corner takes the new vertex at the rail end within reach (the vertices the rails made). The centre and the side middles are new vertices derived from the old vertex.
4. **Sheet edges.** Every sheet edge is copied with its shape and recorded accuracy.
5. **Sections.** Side `2i`'s two sheet edges replace round `i`'s rib in its loop (`splice_rib`). They are chained from the rib use's start vertex to its end, each with its own sense. Each takes its pcurve on the cylinder from `pcurve_of` and is moved by a period where needed (`fit_face`). The rib edge is then removed.
6. **Springs.** Side `2i+1`'s two edges go into the plane face's gap between the two trimmed rails (`close_gap_with`, the old `close_gap` generalised to a chain of pieces; one piece gives the old behaviour exactly).
7. **Fill faces.** Each sheet face is copied with its surface and loops, the edges remapped and each use's sense, pcurve and bound kept. It takes the sides of the face across an outer side, swapped where the normals at the edge's middle disagree (`add_face`'s rule). Budget: one unit for the corner solve and one per fill face, plus the fill's own units.

**Decisions.**
1. **Copy the sheet's edges rather than split each round's rib at its middle.**
   - For: the sheet's sides are exact rational forms of the circle and parabola, and the fill faces' pcurves are lines over those edges' own parameter. A circle edge in place of a sheet edge would need its fill pcurve reparametrised (rational against angle), which is not exact.
   - Against: each section's round gets a vertex at its middle and two edges where one would do.
   - Adversarial check: is the middle vertex a defect for the check or for downstream booleans? No. The check passes the body as a solid, and the vertex is on the circle exactly (to the sheet's recorded accuracy).
2. **Map the refusals.** A hole that `setback_fill` refuses with row `BL14e` and kind `Unsupported` stays `InsertError::ViaSetback`, now with row `BL14e`. These are a sharp edge at the vertex, a round that is not a ball's circular one (law, chord, conic, G2), and setbacks with no closed form. Any other fill refusal is the new `InsertError::Fill { vertex, cause: FillError }`, named `blend_setback_fill` with the cause's kind and no row: a setback asked under the least (`Refused`), no room for a spring, or a patch not made.
   - For: callers keep one by-name variant for "a later row builds this", and a caller's own mistake is not dressed as unsupported.
   - Against: two variants about one step.
   - Adversarial check: could `Fill` hide a real BL14e case? Only the hole's own `row()` decides, and it is the same table the fill uses.
3. **Only meetings and turns are filled.** A join or end of unequal rounds (`Join(Unequal)`, `End`), a cap needing a fill, and `Crowded` stay refused, now with row BL14e. They have no hole of their own; the Setback hole is defined at a vertex where rounds meet.
4. **Sides from the neighbour's normal, not `OuterJoin::flipped`.**
   - For: this is `add_face`'s rule for rounds, read off the body as it stands. `flipped` is relative to the hole's idea of the neighbour's outward normal, not the face's sides.
   - Against: one normal evaluation per fill face.
5. **The fill is made before the faces.**
   - For: refusals stay before any write, and the fill reads only the input body.
   - Against: a corner whose chains later fail still paid for its fill (about 30 units at a block corner).

**Truth tests** (`scx-blend/tests/setback_insert.rs`, 3). Block `[0,10]³`, corner `(10,10,10)`:
- **Volume bounds.** Each round takes `rᵢ²(1 − π/4)` off its straight run `10 − sᵢ`. Those runs are disjoint and lie outside the setback box `Π[10 − sᵢ, 10]`, so `1000 − Σ rᵢ²(1 − π/4)(10 − sᵢ) − Π sᵢ < V < 1000 − Σ rᵢ²(1 − π/4)(10 − sᵢ)`.
- **Cases:**
  - radii 1/2/3, setbacks 3.25/3.5/4.5: V = 962.559, in (931.16, 982.35);
  - radii 1/1.5/2, setbacks 2.25/2.375/3: V = 982.060, in (972.61, 988.65);
  - equal radii 1 with x's setback asked at 2: setbacks 2/1.5/1.5.
- **Each case checks:**
  - `Class::Solid` and the contract;
  - 15 faces;
  - one `MadeFill` of 6 faces, every side `Bounded` under 1e-9 mm;
  - a second run bit-equal (`scx_record::encode`, and equal `fills`).
- **Refusals kept by name:**
  - a conic corner → `ViaSetback { Ball, Section }`, row BL14e, `Unsupported`;
  - two unequal rounds turning at a sharp edge → `ViaSetback`, row BL14e;
  - a setback asked under the least → `InsertError::Fill { Hole(_) }`, `Refused`, no row.

**Deliberately changed tests.** All on purpose: what they pinned is what this row replaces.
- `tests/corner.rs`:
  - `unequal_rounds_at_a_corner_go_to_the_vertex_blend_with_closed_form_setbacks` proved `blend` refused radii 1/2/3 with row BL14d. It is now `unequal_rounds_at_a_corner_are_set_back_by_closed_forms_and_filled`: same route and setbacks; the blend builds a sound solid with one fill.
  - `an_asked_setback_is_honoured_and_one_under_the_least_refused`: the asked setback at 2 on equal rounds was refused as `ViaSetback { AskedSetback }`. It now builds a sound solid with one fill; the rest is unchanged.
  - `law_chord_width_and_conic_corners_go_to_the_vertex_blend_by_name`: row BL14d → BL14e (still refused).
  - `unequal_rounds_off_the_suitcase_go_to_the_vertex_blend_by_name` proved the three off-suitcase cases were refused. It is now `unequal_rounds_off_the_suitcase_go_to_the_vertex_blend_and_are_filled`: the same routes, each built sound with one fill.
- `tests/insert.rs` `unequal_sizes_at_a_join_go_to_the_vertex_blend`: row BL14d → BL14e (a join has no hole of its own).

**Work** (release test build on a 20-core host; throwaway counters and timers, not committed).

| path | units | time |
|---|---|---|
| ball corner, 3 rounds r 1 (before and after) | 140 | 0.15 ms |
| setback corner 1/2/3, whole blend | 175 | 1.1 ms |
| setback corner 1/1.5/2, whole blend | 175 | 0.85 ms |
| of which `setback_fill` | 30 | 0.35-0.45 ms |

- No unit is charged on any path but a setback corner's. Elsewhere the code adds one `Vec` of one piece per cut rib (`close_gap` through `close_gap_with`) and a scan of the empty fill list in `refuse_ends`.
- A setback corner adds the fill's units, one for the corner solve and one per fill face.

**Sources.**
- Read for this row:
  - this plan's BL14a, BL14b and BL14c as-built sections, with the works they cite: Várady and Rockwood, "Vertex blending based on the setback split" (1995), on the hole's sections and springs; Várady, Rockwood and Salvi on n-sided patches, on a G1 patch whose accuracy is its sides'; Hoschek and Lasser on the springs' conics;
  - 61 F11 through the BL14e row, for what stays refused;
  - in-house, BL9's ball insertion (a shared rib per slot, sides from the neighbour's normal), which this reuses.
- Not read for this row:
  - the pin's insertion code. It builds no comparable body to diff against, so truth is the closed-form volume bounds and the check;
  - commercial kernels' vertex-blend documentation. The stitching here is the body's own draft model, with no choice left that those documents would settle.

**Open.**
1. A G2 round's fill (`setback_fill_g2`) is not inserted. Its hole is refused as `NotCircle` (BL14e).
2. Joins and ends of unequal rounds, holes beside curved faces, and law, chord and conic rounds are BL14e.
3. The volume bound inside the setback box is loose (the box). A tighter truth would need the fill's own volume, which has no closed form.
## BL8n as built (11-30)

Row `BL8n`: rounds on **NURBS supports** trace, leave and insert end to end. This closes BL7n's Open 2 (the trace on a block whose top is a NURBS image ran out at its first station). A face replaced by its exact NURBS image is the same point set, so the truth is the analytic round's closed form.

**What changed.**
- `scx-surface` `blend::station::in_piece`: past the domain's end, a NURBS support's end span continues the surface (decision 1).
- `scx-surface` `blend::net::deboor` (new): the series certificate reads a NURBS support by de Boor's triangle in difference form, not as a basis sum (decision 2).
- `scx-blend` `trace`: a step whose predicted rail crosses an interior knot line is refused before any proof. A knot-line failure is never read as the trace running out (decision 3).
- `scx-surface` `blend::station`, `rail`: a refusal of the proof because a box met an interior knot line is typed (`station::Miss`). `rail_knot` and `rail_span` then name it `RailError::KnotLine` (`rail_knot_line`), where they gave `NoBox` (decision 5).
- `scx-blend` `geom`: a NURBS support is no longer `GeomError::NeedsFitter`. Its pcurve is the traced rail with its certified bound (decision 4). `NeedsFitter` now names procedural supports only.
- `scx-curve` `hull`: unchanged by BL8n at merge. Its own directional-blossom derivative was dropped for `OF4n`'s, which landed first with the same fix (decision 6).

**Decisions.**
1. *The end span continues past the domain.* `in_piece` accepted a box only inside the home knot span. The block's top image fills exactly its face, so a station box at the edge's end reached past the domain and was refused. `RunsOut { t: 0.5 }` came from this.
   - For: a NURBS image's end-span polynomial is the analytic continuation, as the analytic kinds' formulas are. BL7n's leave intersector reads a face across the same way (BL7n decision 2). Only an interior knot changes the polynomial.
   - Against: past the domain the "surface" is not the face's geometry. A rail traced there could be taken for a point on the surface.
   - Adversarial check: the trace still decides inside or outside by the face's proved boundary (`point_side`, `cell_side`), never by the domain. A rail past the domain is past the face, and `leaves` cuts it at the boundary edge. The continuation only lets the proof boxes that straddle the end exist.
2. *The series certificate reads a NURBS support by de Boor's triangle in difference form.* On the line-and-arc cylinder image, the old `NurbsSurface::point_over` over `D1<Ser>` enclosed the point's x as `[10.4, 21.1]` for 14.84, over a v share of about 0.175. Its normal then held zero, and the certificate failed as `NoSeries`. The cause: the basis-sum form `Σ N_i(u) Σ_j N_j(v) P_ij` encloses each basis function apart. That loses the partition of unity, so the width grows as `|P|` times the run's share of the span, wherever the piece lies. The difference form `d[i-1] + α (d[i] - d[i-1])` (de Boor's recurrence; Piegl-Tiller §2.5 and Algorithm A3.5 in homogeneous form; Ramshaw's blossoms for why the affine step is exact) carries width as the share times the points' differences. A ruled direction gives no width at all.
   - For: tight where it matters, the same cost order (`(p+1)(q+1)` points, `p(p+1)/2 + (p+1) q(q+1)/2` affine steps against the basis sum's `(p+1)(q+1)` products plus two basis triangles), deterministic, and no new tolerance.
   - Against: a second NURBS evaluator in scx-surface's blend module, apart from scx-nurbs-surface's.
   - Adversarial check: is the enclosure still sound? Each step is a ring operation on enclosures, the knots are lifted exactly, and `t - lo` and `hi - lo` are ring subtractions rounded outward. It is the same polynomial (the home span's, continued as decision 1), so soundness is that of the ring.
   - The evaluator is private to the series certificate. Moving it into `NurbsSurface::point_over` would tighten every caller, but those are compared code (difftest against the pin), so it is left for its own row.
3. *A rail crossing an interior knot line is refused by name, before any proof.* One span's series is one polynomial piece (`in_piece`), and the station at a knot line straddles two pieces.
   - The march now checks the step's predicted landing (`RailKnot::ahead`). If it crosses an interior knot line of either support, the step is refused as `TraceError::Rail { cause: RailError::KnotLine }`.
   - A `KnotLine` from the proof itself is never swallowed as the trace running out past the edge's end.
   - Before this, a step past the edge's end that crossed a knot became `RunsOut`, and insertion refused the corner as `End(RunsOut)` (row BL10). That pointed at the wrong row.
   - For: the refusal names its cause wherever it falls. It costs one span lookup per support per step on NURBS supports only (nothing for analytic kinds).
   - Against: a real NURBS support usually has interior knots, so many rails across one are refused until the crossing is built (Open 1).
   - *Tried and dropped:* a fourth step rule capping each step at a quarter of the knot span (`KNOT_SHARE`). With the basis-sum evaluator it was needed (r = 2 on the top image gave `NoSeries`). After decision 2 every test passes without it, and it cost 24-28 more units per NURBS round on the block and 25 on the arc at r = 2.
4. *Pcurves on a NURBS support are the traced rail, not FT5's `fit_pcurve`.* `faces` already takes the traced rail as the support pcurve wherever `pcurve_of` has no closed form, and it already carries its certified bound (`FaceRail::bound`). On the block top the bound is about 1e-13. Insertion writes it as on a net.
   - For: no second fit, no added work, and a bound already certified. FT5 would fit the 3-D rail's inverse image and certify it again, to within a tolerance, which is no closer.
   - Against: the traced rail is a cubic Hermite spline with one span per step, so it has more spans than a fit to the tolerance would have.
   - Adversarial check: is the trace's pcurve on the right surface? The rail's feet are proved on the support (the station system), and the bound is the certificate's. So the pcurve lifts onto the rail curve within it, which `faces`' test asserts.
   - The plan row's "point-in-face reads" needed nothing new: `contains_uv` and `side_of_cell` on a NURBS face already answer, given decision 6.
5. *A proof that failed because a box met a knot line says so.* `station::over_met` and `over_box_met` return `Err(Miss::KnotLine)` when the system's box left the home piece: the closure's error ends Krawczyk's test, as the out-of-piece `None` did before, so no box is tried that was not tried before. Before this, a first station on a knot line gave `rail_no_box`, and a span crossing one gave `rail_no_box` or `rail_knot_line` depending on the hull of three points. The old entry points keep their signatures.
   - Against: the cause says only that some box tried met a knot line, not that this was the only cause. That is the honest reading: the proof would have needed the next piece.
6. *A curve piece's derivative by a directional blossom: taken from main (`OF4n`).* With decisions 1-3, rounds of r = 3 on the NURBS top built, but `scx_check::contract` stayed `Undecided`. The region proof's signed area `∮(u - c) dv` used `Curve2::enclose_jet_over` over parts, and a part that ends a rounding past a knot is a sliver of the next span. There the derivative, as the differences of the blossomed points over `b - a`, was about ±4000 for a true value near 10.
   - BL8n built the blossom with one argument the unit direction, `p f(a^(p-1-j), b^j, δ)` (Ramshaw), and a point-only `hull_points` for `enclose_over`. `OF4n` landed the same derivative on main first, for the same cause (a cut a few ulps from a knot).
   - For taking main's: one implementation, already reviewed, with its test `an_ulp_range_keeps_a_tight_derivative`; BL8n's NURBS tests pass on it.
   - Against: BL8n's `hull_points` (point-only callers skip the derivative pass) is dropped, so `enclose_over` keeps main's cost. That is not a regression against main; it is a possible saving left for later.
   - BL8n's test `a_sliver_of_a_span_keeps_the_derivative_narrow` (a triple knot at 0.25, y = 1000, derivative width under 1e-9 on slivers) was removed on purpose with its code: it proved the same property as main's `an_ulp_range_keeps_a_tight_derivative`.

**Sources.**
- Piegl and Tiller, *The NURBS Book* §2.5 and A3.5 (de Boor's recurrence for points and its homogeneous form).
- de Boor, *A Practical Guide to Splines* (the recurrence in difference form).
- Ramshaw, "Blossoming: a connect-the-dots approach to splines" (directional blossoms for derivatives).
- The pin's `eval/collapse.rs` evaluates by de Boor's recurrence in point form, for its collapse tests. The interval enclosure here follows the texts, not the pin.
- The permissive kernels in 60 and 66 were not read for this row: the choices are certified-enclosure questions the texts above settle.

**Tests** (`scx-blend/tests/nurbs_support.rs`, new; closed forms):
- `a_round_on_a_nurbs_top_takes_the_corner_section`: the block's top as its NURBS image. At r = 0.5, 1, 2 and 3 the volume is `1000 - (1 - π/4) r² · 10` to 1e-9, with 7 faces, one made face, `Class::Solid`, and the contract passed.
- `a_round_on_two_nurbs_supports_takes_the_corner_section`: the top and the front as NURBS images; the same truths.
- `a_round_on_a_nurbs_cylinder_takes_the_arc_corner`: a line tangent to a quarter cylinder of radius 5, the cylinder as its degree-(2,1) rational image. At r = 0.5, 1 and 2 the volume loses the closed-form plan corner `R² θ/2 - a r/2 - r² (π/2 + θ)/2`, with `a = √((R-r)² - r²)` and `θ = atan2(r, a)`, times the height, and the result is sound.
- `a_knot_line_along_the_rail_is_not_crossed`: a v knot inserted at 0.3, 0.5 and 0.95 of the top. The rail runs along it, and the volume is the plane's.
- `a_rail_crossing_a_knot_line_is_refused_by_name`: a u knot at 0.3, 0.5 and 0.95 gives `TraceError::Rail` with `rail_knot_line` each time. Before this they gave `rail_no_box`, `rail_no_box` and `rail_knot_line`.
- In `scx-blend/tests/geom.rs`, `a_nurbs_support_takes_the_traced_rail` replaces `a_nurbs_support_is_row_bl8n`. The old test proved that `faces` refused a NURBS top as `NeedsFitter` naming BL8n. That refusal is what this row removes, so the test was removed on purpose. The new one asserts the traced pcurve and its bound, with the rail on `z = 10`, `y = r` within it.
- In `scx-curve` `hull`: none at merge. BL8n's `a_sliver_of_a_span_keeps_the_derivative_narrow` was removed on purpose with its code; main's `an_ulp_range_keeps_a_tight_derivative` proves the same (decision 6).

**Work** (budget units per `blend` call, from `Blended.done.report.work`, measured with a throwaway test):

| case | base 81e04688 | BL8n |
|---|---|---|
| block edge, analytic, r = 0.5..3 | 47 | 47 |
| line-and-arc edge, analytic, r = 0.5..2 | 47 | 47 |
| block, NURBS top, r = 0.5 / 1 / 2 / 3 | refused (`blend_corner`) | 264 / 236 / 220 / 216 |
| block, NURBS top and front | refused | 282 / 254 / 238 / 234 |
| line and arc, NURBS cylinder, r = 0.5 / 1 / 2 | refused (`plan_trace`, `blend_corner`) | 390 / 400 / 318 |
| with `KNOT_SHARE` (dropped), NURBS top / arc r = 2 | | 292-244 / 343 |

- Analytic paths do identical work. The knot check is one match on the surface kind per step.
- The de Boor evaluator replaces the basis sum in the NURBS arm only.
- The hull is main's (`OF4n`); BL8n adds nothing there.

**Checks.** See the hand-back for the tails: fmt; `clippy -p scx-blend -p scx-surface -p scx-curve --all-targets -D warnings`; `nextest -p scx-blend -p scx-curve` and `-p scx-surface -E 'test(/blend/)'`; `xtask lint`; difftest `t_slice7`, `t_curve`, `t_extent` and `pin_extent` (scx-curve and scx-surface are compared).

**Open.**
1. Crossing an interior knot line. A station on the line can be proved with the foot's `u` pinned at the knot and `t` free. There the two pieces agree to order `p - 1`, so either piece's polynomial is the surface at a simple knot of degree 2 or more. The spans on each side are then one piece each. Until then the crossing is `rail_knot_line`.
2. Closed NURBS supports (a periodic image with a seam) are untested. BL-ins splits analytic seams only.
3. Procedural supports stay `GeomError::NeedsFitter` (PF-proc's open item: a derivative bound on the net's gap).
4. The difference-form evaluator could replace `NurbsSurface::point_over` for every ring caller. That is compared code and needs its own difftest pass.

## OF3n as built (11-30)

OF3n asked for edge meets on NURBS and procedural faces. Before it, `offset_faces` refused any asked face or neighbour that was not analytic (`Unsupported(Kind)`), and an analytic pair with no closed-form intersection (`JoinWhy::NoClosedForm`, from `ReplaceUnsupported::NoClosedForm`). Now a NURBS face goes on the certified net of its offset, and every pair the closed forms do not cover is traced by `scx_ssi::general::intersect` and held to the boolean's bar, as 78 `LO3n` does for NURBS faces. New module `scx-offset/src/meets.rs`; `join.rs` calls it; `scx-local` `replace.rs` traces analytic pairs with no closed form and stops widening replacement surfaces; one `scx-ssi` certify defect fixed.

**Decision 1: a NURBS face's offset goes on its certified net (A), not on the procedural surface (B), not refused (C).**

- For A: OF2's `Definition::Offset` already carries a fitted net with a Krawczyk-certified bound (`o.proof().is_certified()`, `o.bound()`). The general intersector reads NURBS, so the net needs no new SSI path. The fit is held to the resolution's approximation tolerance (5e-6 mm), the bar every fitted entity meets. An uncertified or loose net is refused by name: `OffsetUnsupported::Net { face, why: NetWhy::Uncertified }`.
- Against A: the face moves onto an approximation, not the exact offset. The approximation tolerance bounds the error, and the tests hold every volume to area times that tolerance.
- For B: exact. Against B: the general intersector reads no procedural surface (research 75 §13.27), so B means building procedural SSI first.
- Adversarial check: can the net certify while the face strays from it? The certificate covers the whole fitted box, folds included (OF2's fold check), and the replacement takes the net over that box and no further (decision 4). Every NURBS test checks volume against the closed form of the analytic body the NURBS images, so a stray face would show.

**Decision 2: analytic pairs with no closed form are traced (A), not refused (B).** `ReplaceUnsupported::NoClosedForm`, `DeleteUnsupported::NoClosedForm` and `JoinWhy::NoClosedForm` are removed. The pair goes to `traced()`, the same path as a NURBS pair, with the same bar. For: one path for every pair the closed forms miss, with typed `Section` causes when a trace is not certified. Against: a trace costs milliseconds to seconds where the refusal cost nothing. Only a refused case pays, though, and it now gets an answer. Adversarial check: `round_walls`' tilted plane through a torus (a spiric section) used to refuse with `NoClosedForm`. It is now traced and refused as `ClosedTraced`, because the loop closes on itself and LO3n builds no periodic traced edge. The refusal is still typed, but the cause has changed. `DraftUnsupported::NoClosedForm` stays: draft's hinge check reads the pair before any replacement.

**Decision 3: room to grow, in two steps (A), not one fixed margin (B) or the whole net widened by LO3n (C).** An outward offset moves an edge past the face's old box. The base is continued by `scx_surface::extend`. The net is fitted over the face's box, grown in each parameter direction by `GROW` (4 distances at the least chord speed, at most one box width). A mitre at interior angle `a` runs `d cot(a/2)` past the face, so 4 distances hold corners down to 28 degrees. When nets are in play and the replacement refuses with `GapDoesNotClose` or `Undecided`, the replacement is run once more at `WIDE` (16 distances, at most 4 widths: corners down to 7 degrees).

- For A: the common corner pays for a small net. Only a sharp corner pays for a second fit. The retry runs only on a refusal path with nets in play, so analytic bodies never see it.
- Against A: a sharp corner pays twice. The 20-degree corner test costs 32 154 work units against 8 203 for the 30-degree one.
- Against B: one margin is either too small for sharp corners or too costly for every face. The pin uses B with one correction: `extended_by_margin` in `offset_executive/reach.rs` extends by a margin, then once more by `margin²/shortest` when the surface reached short. We keep the shape but grow the fitted net, not only the base, because the certificate must cover the whole net.
- Against C: LO3n's `widen` continues a surface by its own domain width on each side. For a net, that extrapolates past the certified box. In the segment prism, the trace's certificate was 1.48e-5 over the widened net, above the 5e-6 bar, and 4.65e-6 over the net alone.
- Adversarial check: is "Gap or Undecided means the net was short" sound? Not always: the retry may refuse the same way, and then that second refusal stands. The retry is bounded at one, it is deterministic, and its cost is charged to the same budget.

**Decision 4: LO3n does not widen replacement surfaces.** `replace_faces` continues only kept NURBS neighbours. A new surface is taken over the domain its caller gives it. For: the caller knows where the surface holds (a net is certified only on its box), and a guessed continuation only lengthens traces over geometry no face keeps. Against: a caller passing a small new NURBS surface now gets a gap where it used to get an extrapolated meet. Every scx-local suite passes unchanged (replace, round_walls, move_faces, draft, delete, extend, dome, blend: 116/116).

**Defect fixed: a zero-length span from near-coincident knot lines** (`scx-ssi` `general/march/certify.rs`). When the fully-NURBS block marched, two surfaces' knot lines lay a rounding apart. The knot cut made a span of zero length, the fit got a knot of multiplicity 4 in a cubic (`KnotVector` Multiplicity 4 > 3), and the march ended `Stalled` at step 0. The fix: a knot cut that lands within the resolution of a span's end snaps that end onto the knot line and drops the end's certificate, so the span is recertified, instead of cutting a sliver. Closed curves wrap the snap to the other end. For: no sliver span, and the certificate is recomputed rather than assumed. Against: the end vertex moves by up to the resolution, which is within the zone. Dropping the cut instead was tried and gave `Uncertified`.

**Refusals kept (typed).**

- Procedural faces, asked or adjacent: `OffsetUnsupported::Kind` (no procedural SSI).
- A vertex where a traced edge meets a third NURBS face: `ReplaceUnsupported::Undecided`. A NURBS curve against a NURBS surface is `SurfaceError::NurbsIntersection`, not built.
- A traced loop that closes on itself: `ClosedTraced`.
- An uncertified net: `OffsetUnsupported::Net { why: Uncertified }`.

**Work counts** (`report.work` of `offset_faces`, side-channel prints, not committed; debug build).

| Case | Before | After |
|---|---|---|
| analytic bodies (every existing offset test) | same | same: no budget is charged on analytic routes, `widen` skips non-NURBS surfaces, the retry needs nets |
| NURBS block (4 of 6 faces NURBS), d 1 / -1.5 | `Unsupported(Kind)` | 324 / 324, 0.3-0.4 s |
| NURBS block, top only, d 2 | `Unsupported(Kind)` | 83, 0.9 s |
| segment prism 60° (NURBS wall, caps), d 1 / -0.5 | `Unsupported(Kind)` | 8 203 / 6 369, 5.2 / 1.6 s |
| segment prism 40°, d 1 (retry at `WIDE`) | `Unsupported(Kind)` | 32 154, 4.7 s |
| all six faces NURBS | `Unsupported(Kind)` | `Undecided`, 0.2 s |

**Tests.** `crates/scx-offset/tests/offset_nurbs.rs` (new). Each case is held to the closed-form volume of the analytic body its NURBS images, within area × approximation tolerance, plus `Class::Solid` and equal record bytes on a second run.

- `a_nurbs_block_offset_by_d_is_the_block_grown_by_2d`: `(a + 2d)³`.
- `a_nurbs_top_moves_out_and_its_sides_are_met_past_their_domain`.
- `a_segment_prism_with_a_nurbs_wall_offset_by_d`: closed-form circular-segment area × height.
- `a_sharp_corner_runs_past_the_first_net_and_is_fitted_again_wider`.
- `a_vertex_of_three_nurbs_faces_is_undecided_by_name`: the typed refusal.

**Test changed on purpose:** `scx-local` `round_walls::a_tilted_plane_cuts_a_torus_in_no_closed_form` is renamed `a_tilted_plane_cuts_a_torus_in_a_closed_traced_loop`. It now asserts `ClosedTraced` instead of `NoClosedForm`. It still proves the spiric case is refused by name, now after a trace. No test removed.

**Sources.**

- Maekawa, "An overview of offset curves and surfaces" (CAD 1999), and Patrikalakis-Maekawa ch. 11: an offset of a NURBS surface is not NURBS, so it is approximated within a tolerance, with self-intersection (fold) checks.
- Patrikalakis-Maekawa ch. 5, on marching SSI with certified branches.
- Piegl-Tiller ch. 2 and 5: a knot's multiplicity is at most degree + 1, so a sliver span between near-coincident knots breaks the fit.
- The pin, as reference only: `offset_executive/p1.rs` `get_create_extended_surface` and `reach.rs` `extended_by_margin` (a margin extension with one longer retry, ruled continuation), and the approximation tolerance on approximate offsets. We keep its two-step reach but fit and certify the grown net, and we refuse uncertified nets instead of using them.

**Open.**

1. A NURBS curve against a NURBS surface (`SurfaceError::NurbsIntersection`), needed for a vertex of three NURBS faces.
2. Periodic traced edges (`ClosedTraced`): a closed spiric loop, or a full NURBS cylinder wall.
3. Procedural SSI, for procedural faces (`Kind`).
4. Speed: the 60-degree prism takes about 5 s in debug, most of it in tracing. A coarser certified net, or a trace that reuses the old edge's parameters, would cut this.

## BL14e as built (11-30)

A sub-step. A join of unequal rounds is now set back and filled. The other BL14e groups stay refused by name, now as row BL14f.

**Built.** A `Join(Unequal)` corner: two asked edges that run on through a vertex with different radii. Each edge must be a line between two planes, with a circular round of `Size::Radius`, and the vertex's other edges must be seams. A seam splits one support into two coplanar faces and runs from the vertex square to the line.
1. **The hole.** It has four sides: the two rounds' sections at their setbacks, and two springs, one on each support. A spring joins the rails `P` (on a) and `Q` (on b). The rails are parallel and offset by `r_b/tan(φ/2) − r_a/tan(φ/2)`, so no parabola PXQ fits between them. The spring is a cubic S-curve `P, P + (L/3) d, Q − (L/3) d, Q` along the line's direction `d`. It is tangent to both rails, lies in the plane, and its middle is the midpoint of PQ. `SpringForm::{Parabola, Cubic}` says which form a spring has. `Spring::faces` names the face on each half, so a spring split by a seam closes each half in its own face.
2. **Setbacks.** The default is `1.5 max(r_a, r_b)` on both edges. An asked setback is honoured. When a seam is present the two setbacks must be equal, so that the spring's middle lies on the seam. Unequal setbacks with a seam are `HoleError::Seam` (row BL14f).
3. **The fill.** This is BL14b's `n_sided_tangent`, unchanged, with section cylinders and spring planes as neighbours. `bezier()` now builds a spring of any degree from its control points.
4. **Insertion.** BL14d's `add_fill` adds the fill. Each seam edge is re-ended at the sheet's vertex at the spring's middle, and the split spring's halves close the two faces' gaps.
5. **Trace.** A rail in a split support runs in the plane of the face across the seam. The closed-form run read that as an overlap and gave the run to the general trace, which found no crossing. `seam_at_end` now skips an overlap with a coplanar plane across a straight seam from the edge's own vertex, where the rail meets the seam on its segment. A seam from elsewhere, or a rail meeting the seam's line off the segment, is still not crossed. The other rail runs past the vertex over the unsplit face. Overflow's `past_cap` now treats a leave past a `Join(Unequal)` vertex as it treats one past a smooth vertex's cap: the setback cuts the round there.

**Decisions.**
1. **A cubic S-curve spring, not two parabolas or a conic.**
   - For: it is tangent to both parallel rails with one segment, and it lies in the plane. It is symmetric about its middle, so the seam meets it at a known point. The fill takes any degree with no change.
   - Against: it is not a conic, so it has no implicit form for a later closed-form check. Its lead of `L/3` is a choice; a longer lead bulges the spring.
   - Adversarial check: could the S-curve leave its face? It stays inside the strip between the rails, which is in the face when both setbacks fit within their edges. A face shorter than that is untested (BL14f).
2. **Equal setbacks when seamed, not a spring bent to the seam.**
   - For: it keeps the seam straight and unchanged, and the default case meets it exactly.
   - Against: an asked unequal setback at a seamed join is refused (BL14f).
3. **Skip the coplanar overlap in the closed-form run, not in the general trace.**
   - For: the closed form already knows both lines, and the skip is decided exactly from the seam's segment. The general trace has no exact reading of an overlap.
   - Against: closed.rs is shared trace code. The skip is reached only where the run was given up before, so no existing run changes.
   - Adversarial check: could a rail cross a seam mid-run and be skipped? Only if the seam leaves from the asked edge's own end vertex and the rail meets it on the segment. That is the corner the setback cuts back from.

**Sources.**
- Várady and Rockwood, "Vertex blending based on the setback split" (1995): the hole as sections plus springs at setbacks. A join is the two-sided case they do not treat; the springs here follow their rule (tangent to the rails, in the face).
- Hoschek and Lasser, *Fundamentals of CAGD*: the cubic Bézier with tangent end conditions, and degree elevation for the fill's sides.
- The pin, as reference: its `classify_setback` refuses two edges tangent at the vertex (61 F11), so a join of unequal rounds falls to the old NxN patch there. This departs from the pin: the join is built through the Setback and certified as BL14d's fills are. The truth is closed-form bounds, never the pin's output.

**Tests.**
- New `tests/join_setback.rs`:
  - `unequal_rounds_at_a_join_are_set_back_and_filled`: a split prism over `[0, 10]²` with a vertex at `(5, 0)`, rounds 1/2 and 1.5/0.5. It is a sound solid with 13 faces, two made rounds and one fill of four faces, every side G0 within 1e-9. The seam ends at the spring's middle. `V₀ − 2 s R² < V < V₀` with `V₀ = 1000 − (1 − π/4)(r_a² + r_b²)(5 − s)`. Bit-equal repeat.
  - `a_seam_off_the_springs_middle_stays_refused_by_name`: an asked setback of 2 on a gives `ViaSetback { Join(Unequal), UnequalSizes }`, row BL14f.
- Row names changed on purpose, BL14e → BL14f, with the same assertions: `corner.rs` `law_chord_width_and_conic_corners_go_to_the_vertex_blend_by_name`; `setback_insert.rs` (two asserts); `setback.rs` (the sharp-edge hole); `insert.rs` `unequal_sizes_at_a_join_go_to_the_vertex_blend`. That last one is a line-and-arc join, still refused, now from the hole (`NotLine`).
- `setback.rs` and `setback_fill.rs` read `Spring::faces` and `SpringForm::Parabola` in place of `face` and `crossing`. They assert the same.

**Work** (budget units per `blend` call, `Blended.done.report.work`, throwaway release test, not committed):

| path | before (seed) | after |
|---|---|---|
| ball corner, 3 rounds r 1 | 140 | 140 |
| setback corner 1/2/3 | 175 | 175 |
| join 1/2 | refused after 15 ms | 120, 0.86 ms |
| join 1.5/0.5 | refused after 24 ms | 119, 0.84 ms |

- No unit is added on the ball or setback path. Each corner vertex adds one scan of the setback list. `add_fill` adds one check that the corner has other edges. `past_cap` adds one pattern arm. `seam_at_end` runs only on an overlap hit, which before ended the closed-form run.

**Row BL14f (refused by name, built later).**
1. A join whose seam would not meet the spring's middle (unequal asked setbacks), or with no seam (a two-edge vertex), or whose other edges are not seams. The last two are untested.
2. A join where an edge is not a line between planes (a curved neighbour, the line-and-arc join).
3. Ends of unequal rounds, and turns of unequal rounds with sharp edges at the vertex (`SharpEdge`).
4. Law, chord, conic and G2 rounds at a setback (`NotCircle`), and setbacks with no closed form.
5. `Crowded` corners.

## BL14f as built (11-30)

BL14f builds the two most common cases BL14e refused by name, one commit each. The rest stay refused by name under the new row BL14g. This is a partial landing, as the brief allows.

**Group 1: a turn of two unequal rounds across its sharp edge.** `hole()` used to refuse any corner with a sharp edge (`SharpEdge`). A turn has two rounds sharing one face (`top`) and one sharp edge between the other two faces (`fa`, `fb`). That turn is now set back and filled (`turn_hole` in `setback.rs`):
- Each round's setback and section come from `setbacks()`. The sharp edge's fins must be `{fa, fb}`, otherwise `SharpEdge`.
- The least setback is where each round's rail meets the sharp edge's line, `u = (w·c − k w·a)/(1 − k²)`. A rail that does not cross it ahead of the vertex is `Pinched`. The default setback is `max(1.5 r, least + r/4)`, with `r` the larger section radius. An asked setback at or under `least` is `Setback(TooShort { edge: sharp, least })`. An edge shorter than the setback is `Pinched`.
- The spring on `top` is BL14d's parabola. The spring across the sharp edge is the new `SpringForm::Crease { inner, at, normal }`: a degree-2 NURBS with knots `[0,0,0,.5,.5,1,1,1]` and controls `[p_b, inner_0, cut, inner_1, p_a]`. Each half is a quadratic tangent to its rail at the end and lying in its own face. They meet at `cut`, the point the setback leaves on the sharp edge. The fill's side there has the mitre plane (normal `(w_a − w_b)/|·|`) as its neighbour, through `fill.rs`'s new `spring_side`.

**Group 2: unequal asked setbacks at a join's seam.** BL14e required the seam to end at the cubic spring's middle, so it refused unequal asked setbacks (`Seam`). `cubic_spring` now takes the seam point. It shifts the two inner controls along the spring's chord by `shift = −2((p − o)·d + (q − o)·d)/3`, so the Bézier's value at `t = ½`, `(P + 3A + 3B + Q)/8`, is the seam point. That needs `|shift| < l/3`, otherwise `Pinched`. The ratio of the two setbacks must be under 3, otherwise `Seam` (row BL14g). With equal setbacks the shift is zero and the spring is bit-identical to BL14e's.

**Decisions (proposed rulings).**
1. *A crease spring with the mitre plane as its neighbour, rather than one curve through the corner point K.*
   - For: K is where the rails cross. A single curve through K has a cusp, because the two faces' tangents disagree there. Two quadratics, each in its own face and joined at the setback point on the sharp edge, keep every point on a face of the body. The fill meets them at G0, which the side check proves. The mitre plane is the one plane holding both halves' end tangents at the crease.
   - Against: the fill is G0 across the crease, not G1. A sharp edge is G0 already, so this matches the body.
   - Adversarial check: can the crease leave its faces? Each half's three controls lie in its face plane, and a quadratic lies in the plane of its controls. The test checks this point-wise.
2. *Shift the cubic's inner controls (polynomial), rather than a Möbius (rational) reparametrisation that moves `t = ½`.*
   - For: it stays polynomial, lands exactly on the seam, needs no rational support in the fill, and leaves the equal case bit-equal.
   - Against: it works only within a setback ratio under 3. Past that the inner controls cross. A Möbius map would reach further but brings weights into the N-sided fill.
   - Adversarial check: does the shift change the spring's end tangents? Only their lengths. Both inner controls move along the spring's own direction `d`, so the tangent at each end keeps direction `d`. Its lengths `l/3 + shift` and `l/3 − shift` both stay positive because `|shift| < l/3` is required. The spring stays in its face plane, since `p`, `q` and `d` lie in it.
3. *A sharp-edge setback under its least is refused as `TooShort`*, the same as a round's, rather than clamped.
   - For: no failing default; the caller's ask is honoured or refused by name.

**Sources consulted.** The pin's vertex-blend code, as reference only (it has no set-back turn across a sharp edge). Várady, Rockwood et al. on vertex blends and setbacks (the setback vertex blend, with springs on the faces). Piegl and Tiller, *The NURBS Book*, ch. 2-3 and 5 (knot vectors with a double interior knot, and Bernstein forms for the cubic's midpoint). No numbers were copied from the pin.

**Tests.**
- New `tests/turn_setback.rs`:
  - `unequal_rounds_turning_at_a_sharp_edge_are_filled`: rounds 1/2 (setbacks 2.25, 3, 3) and 2/0.5 (3, 2.125, 3).
  - `an_asked_setback_on_a_turn_is_filled`: x asked 2 at 1/1 (2, 1.5, 1.5), and z asked 4 at 1/2 (2.25, 3, 4).
  - `the_creased_spring_is_on_its_faces_and_tangent_to_its_rails`: closed-form ends, `at`, inner points, the faces, tangency, the crease angle and the mitre normal.
  - `a_sharp_edge_setback_under_its_least_is_refused`: z asked 1.5 gives `Fill { Hole(Setback(TooShort)) }`.
  - Each built case checks: 12 faces; one fill of four faces; every side Bounded G0 under 1e-9; `Class::Solid`; the sharp edge ends at `10 − s_z`; `U − s_x s_y s_z < V < U` with `U` the closed-form volume of the rounded box; and a bit-equal repeat.
- `tests/join_setback.rs`:
  - New `unequal_asked_setbacks_at_a_seam_are_filled`: a asked 2 at 1/2 gives setbacks (2, 3), and b asked 4 at 1.5/0.5 gives (2.25, 4). It uses the same bounds as BL14e, with the box widened to `[5 − s_a, 5 + s_b]`.
  - The refusal test now asks a = 1.0 at 1/2, a ratio of 3, and expects row BL14g. Its old ask (2.0) now builds and is covered by the new test.
- Removed on purpose: the turn case in `setback_insert.rs` `what_the_fill_does_not_take_stays_refused_by_name`. It proved the turn was refused; the turn is now built and tested in `turn_setback.rs`.
- Changed on purpose: `setback.rs` `corners_the_hole_does_not_take_are_named` now takes its sharp-edge case from a single round (`SharpEdge`, row BL14g), since a turn is now built.
- Row names changed from BL14f to BL14g, with the same assertions: `corner.rs` `law_chord_width_and_conic_corners_go_to_the_vertex_blend_by_name`, `insert.rs` `unequal_sizes_at_a_join_go_to_the_vertex_blend`, and the conic row in `setback_insert.rs`.

**Work** (budget units per `blend` call, `Blended.done.report.work`, throwaway release test, not committed):

| path | before (seed) | after |
|---|---|---|
| ball corner, 3 rounds r 1 | 140 | 140 |
| setback corner 1/2/3 | 175 | 175 |
| mitre corner r 1 | 93 | 93 |
| join 1/2 (BL14e) | 120 | 120 |
| join 1.5/0.5 (BL14e) | 119 | 119 |
| turn 1/2 | refused (BL14f) | 117, about 1-1.5 ms |
| turn 2/0.5 | refused (BL14f) | 117, about 1-1.5 ms |
| join 1/2, a asked 2 | refused (BL14f) | 120 |

No unit is added on any existing path. `hole()` adds one length check on the other edges, and only when some exist. `spring_side` adds one match per spring. The cubic's shift is a few dot products, and it is zero when the setbacks are equal.

**Checks.** `cargo fmt --check` clean; `cargo clippy -p scx-blend --all-targets -- -D warnings` clean (`Finished`); `cargo nextest run -p scx-blend`: `160 tests run: 160 passed, 0 skipped`; `cargo run -q -p xtask -- lint`: `lint: passed`.

**Row BL14g (refused by name, built later).**
1. Ends of unequal rounds (`End`, by `Crowded` or `CapNeedsFill`).
2. Sharp edges anywhere but a turn's single edge (`SharpEdge`): ends and meetings with sharp edges.
3. A join with no seam (a two-edge vertex), or whose other edges are not seams. No test body yet; untested.
4. Unequal setbacks at a seam with a ratio of 3 or more (`Seam`). These need a rational reparametrisation or a split spring.
5. Joins with a curved neighbour (`NotLine`, the line-and-arc join).
6. Law, chord, conic and G2 rounds at a setback (`NotCircle`), and setbacks with no closed form.
7. `Crowded` corners.

**Open.**
- The crease is G0 across the sharp edge, as the body is. A G1 option there would need a neighbour other than the mitre plane.
- The cases in BL14g, most common first: ends, then curved neighbours.

## BL18b as built (11-30)

**Scope.** The correctness bugs BL18's fillets count named (BL18 as built, bugs 1-7), in its order: the two hangs, the build where a refusal is due, the `face_unbounded` contracts, the mass sign, the two volume misses (diagnosed, not fixed), and the groups of the trim and finish failures (diagnosed, not fixed). `HANGS` goes from 2 to 0 and `KNOWN` from 9 to 3. Each fix is local: two `TraceError` causes in scx-blend, the analytic surfaces' sense in scx-import-sc, and the strip enclosure over a NURBS edge in scx-mass.

**Built.**

- *Hangs (bugs 5, 6): `TraceError::Stalled { edge, t, step }`* (`Unsupported`, `trace_stalled`). The two hangs are not a missing budget in `boundary::halve` or `feet_series`: each call of those is bounded and is metered. Rather, the march's step rule (the contraction limit, a Krawczyk rate times the step) shrinks the step toward a point where the rails' system turns ill-conditioned, and the march never passes it. It was still shrinking after 36,000 spans, at about a millisecond a span, so a 1e9 budget takes hours to run out. `Tracer::march` now stops a leg at `MAX_SPANS` = 65,536 spans. The longest leg the corpus completes takes about 29,500 spans, under half of that. `14283-chamfer-tangent-bore-edges#3` now ends `trace_stalled` after 84 s and `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1#3` after 67 s (release, one thread). Both are `unsupported`, where they were `failed`. A first try tied the stop to step against leg length; it misfired on `14755`'s legit fine legs and was dropped.
- *Refusal past the top (bug 4): `TraceError::TooTight { edge, face, offset, fits }`* (`Refused`, `trace_too_tight`). At the first station, each face's largest principal curvature toward the centre, `k`, is read from the first and second fundamental forms (`curvature_toward`). Where `1 - offset k < -1e-6`, the offset surface the centre rides on folds and no blend of that size fits, so the trace refuses and names `fits = 1/k`. This is the pin's `BallIsRegular` reading and its focal margin. `2893-chamfer-two-distances-past-the-top-refused#3` lands `refused [truth]`.
- *Contracts (bug 1): the importer's analytic sense follows the record's form.* The record writes a face's loops about its NURBS form, and a form may run its parameters the other way from the kernel's analytic uv: a cylinder's form with `u` along the axis has the inward normal. scx-import-sc built every cylinder, cone, sphere and torus `Sense::Forward`, so those loops wound backwards on the kernel's surface. `natural` reads the form's normal at its domain's middle and compares it with the analytic normal at the foot of that point. Where the two oppose, it builds the surface `Sense::Reversed`. In the reversed sense the kernel runs the axis along `-z` (research 63 D14), so `on` turns the frame half a turn about `x` to keep the point set. Without that turn a cone was mirrored, and `3753` failed with `FormOffLabel` before it was added. Four of the five `face_unbounded` cases now pass. `5300-fillet-tube-rim-as-wide-as-its-wall#3` meets its volume but now breaks the contract on a zero-width rim face (`Undecided { face: FaceId(3) }`), so it stays in `KNOWN` under that name.
- *Mass sign (bug 7).* `cov-junction-tee-oblique-round#3` has a traced NURBS edge: a C0 cubic with triple knots about every 0.00097 over 0..34.89. A strip cell across a knot reads `jet_over` as ±inf. Halving never clears every knot before the 131,072-cell cap, so the enclosure stays (-inf, inf) and the sign is undecided. There are two changes. `patch::coeffs3` falls back to the control hull (`Curve::enclose_jet_over`) for a NURBS whose point or first-derivative enclosure is open. This is finite by the convex-hull property of the curve and its hodograph. `enclose::strip_value` also takes a cell as `coarse` when the edge has a knot inside it and its series is open, the same rule as a pcurve join. The tee's sign is decided and its volume matches the pin's.

**Count (307 calls), seed ea749759 → this branch.**

| scx lands | seed | now |
|---|---|---|
| built, truth met | 80 | 85 |
| built, no truth | 9 | 9 |
| built, truth missed | 3 | 2 |
| setback | 18 | 19 |
| unsupported | 160 | 157 |
| refused, truth met | 1 | 2 |
| refused, other | 1 | 0 |
| failed | 25 | 23 |
| input | 10 | 10 |

Moves against the seed:
- *To built [truth]:* `1191`, `3753`, `2903-original-rim-chamfer#0`, `2903-original-rim-round#0`, `cov-fillet-pocket-floor-round-corners-r3-chain-r1`. These were blocked by the wrong sense.
- *To unsupported:* `14283` and `cov-fillet-exact-cone-cylinder…` (hang → `trace_stalled`), and `851-chamfer-knife-edge-tip-2-sketched` (refused → unsupported).
- *To the Setback:* `851-fillet-three-edges-at-knife-edge-arc-corner`.
- *To refused [truth]:* `2893-…-past-the-top-refused`.
- *Down, from unsupported to failed:* `334-fillet-top-outline-after-concave-rounds` and `every-l-bracket-front-inner-outline-after-bend-round-r1`. The right sense lets their corner planning pass, where it refused `End(RunsOut)` on wrong-sense normals. Finish then catches a defect (group B below) and ships no body. The count is blessed with both moves named.

**Diagnosed, not fixed.**

- *Law round on a cone* (`cov-fillet-variable-box-edge-1-to-5-on-its-cone#3`, ours 11955.649 against the truth 11956.222; we remove 0.573 mm³ too much). `Section::Circle` (`Wedge::of`) draws the arc centred at the station's centre, a great circle of the ball. The envelope of a sphere family of varying radius touches it on the characteristic circle: centre `c - (r r' / |c'|²) c'`, in the plane `(p - c)·c' = -r r'`, through both feet (Hoschek-Lasser; Várady et al. on variable-radius blends). The truth's method notes that the great circle's middle stands 0.0101 off the true surface, and the sign and size agree. The fix needs `c'` at every station, which changes the section's definition and its insert, so it is not small. It stays in `KNOWN`.
- *G2 section beside a pipe* (`cov-fillet-section-curvature-pipe-on-plate-r2#3`, ours 40302.591 against 40307.886). The case is prismatic, so tracing is not the cause. Our section's area is about 2.280 against the truth's 2.368 (3.7% less). The gap is in the `EqualArea` section's definition: either the feet's second-order jets the truth takes (the normal part of `2F''`) or its equal-area weight (`w = -0.8544`). It stays in `KNOWN` for BL21's G2 work.
- *The 23 trim and finish failures* (each a call the pin builds) fall into three groups:
  - **A. A zero-length edge left where a blend uses a face up exactly** (`Finish EdgeTooShort`, length 1e-15 against 1e-5), 4 calls: `1080-…-top-outline-r7`, `190-fillet-rim-as-tall-as-wall`, `4265-chamfers-meeting-on-a-face-as-tall-as-both`, `every-hole-top-rim-chamfer-10-full-depth`. The insert should merge the vertices of an edge it shrinks to nothing.
  - **B. A use end on the wrong rail** (`Finish UseEndOffVertex`, gap exactly `r√2`), 6 calls: `1207`, `2672`, `334`, `5157`, `every-fillet-after-fillet-front-r3-then-vertical-r2`, `every-l-bracket-front-inner-…`. Each is a blend meeting an earlier round or concave cylinder. A use end lands at the other rail's vertex.
  - **C. `Trim { edge, vertex }`**, 13 calls. Ten use a face up entirely (a fillet or chamfer as tall as its wall, or a full round): `199`, `20450#36`, `318`, the three `4782` calls, `854`, `every-l-bracket-inside-bend-r35`, `every-boss-root-round-r10`, `every-hole-top-rim-r10`. Three trim along a non-circular or offset rim: `2893-chamfer-two-distances-elliptical-rim`, `cov-fillet-exact-oblique-plane-cylinder-rim-r2`, `cov-junction-tee-offset-round`.

  Groups A and C's first part are the same missing case, a band whose rail lands on the face's far edge. They overlap with the Setback's work (BL14d), so they are left for it or a follow-up.

**Decisions.**

- *A span cap, not a budget reach, for the hangs.* For: the loops the brief named are already metered, and the spin is a step rule converging on a point it never passes. A cap names that as `Stalled` with the parameter, where a budget would read as `Exhausted` hours later. Against: a cap is a number, and a legit leg could need more. Adversarial: the longest completed leg in 307 calls is 29.5k spans, 2.2 times under the cap. A leg that hits the cap lands `Unsupported`, never wrong geometry, and the first stall rule (step against length) was rejected because it fired on a legit leg.
- *Refuse at the first station only.* For: the pin's check is the same, and it is one curvature read per face per run. Against: a face can tighten further along the edge. Adversarial: past the first station the march's station solve fails or certifies, and it never builds through a fold. The refusal is a quick, named exit, not the only guard.
- *Sense from the form's normal, at the source.* For: the loops are written about the form, so its normal is the record's truth. It fixes four contracts and unblocks five builds without touching the insert, the check or the record. Against: one sample point decides the sense. Adversarial: an analytic surface's normal does not change side across its domain, so one interior sample decides it. A face with no form, or with an unreadable normal, keeps `Forward` as before. Rejected alternative: flipping loops after the build, which would hide the mismatch rather than fix it.
- *Hull fallback in mass.* For: the convex-hull bound is exact and cheap, and it is used only where the jet is open. Against: a hull is looser than a series. Adversarial: open cells were unbounded before, so any finite bound is no looser, and the `coarse` rule keeps such cells from being trusted at series accuracy.

**Work counts.**
- *Trace:* one span-count compare per step. At the first station, one normal and one second-order jet per face (2 faces), once per run.
- *Import:* per cylinder, cone, sphere or torus face with a NURBS form, one form decode, one point and one normal of the form, one analytic invert and one normal. A reversed face builds its surface a second time. Planes, NURBS and procedural faces are unchanged.
- *Mass:* one knot binary search per strip-cell evaluation on a NURBS edge, plus a memoised series lookup only when a knot lies in the cell. The hull is computed only where the jet was open. Cells whose series was finite before are evaluated as before.
- *Corpus:* the two former hangs take 84 s and 67 s to stop.

**Sources.** The pin, as reference and lessons (`BallIsRegular`, the focal margin, `sm_LargestCurvatureTowardBall`). Krawczyk/interval-Newton contraction for the step rule. Piegl-Tiller, *The NURBS Book* (the convex-hull property of a B-spline and its derivative). Hoschek-Lasser and Várady et al. on the envelope of a variable-radius sphere family. Research 63 D14 (the reversed sense). Each case's `method` text for its truth.

**Open.** The law-round characteristic section and the G2 `EqualArea` definition (both stay in `KNOWN`). `5300`'s zero-width rim face. Groups A-C of the trim and finish failures. The step rule's convergence near ill-conditioned rails, which could let the two stalled legs finish.
## BL22 as built (11-30)

BL22 builds the chamfer corners the closed forms reach: the mitre (apex) of three or more chamfers, the facet of four or more where their crossings are coplanar, and the inside (concave) apex. BL29 (every edge of a convex polyhedron chamfered) is folded in: the octahedron builds under both corner options with no setback search. What stays off the closed forms is refused by name under the new row BL22b.

**Built.**
- `ChamferCorner::Mitre` (the default) at three or more chamfers, all-convex or all-concave, is now `CornerRoute::Built(CornerEvent::Apex)` (was `Unsupported{Apex, "BL15"}`). `corner::apex` solves it in closed form from the chamfer planes alone:
  - Each chamfer's strip is the quad between its two rails in its own plane, run long along the edge. Every other chamfer plane clips it (Sutherland-Hodgman), keeping the side away from the vertex, and each cut side is labelled with the plane that cut it.
  - The face's end at the corner is the chain of cut sides from rail 0's end to rail 1's end. Points within reach are merged, and zero-length ridges are dropped.
  - Checks, each a refusal by name when it fails:
    - each rail is first cut by the chamfer that shares its support;
    - every inner point lies strictly inside the vertex's cone (the support planes oriented inwards);
    - every ridge appears in exactly two chains.
  - Every point is the crossing of three planes, so the corner's faces lie on the chamfer planes exactly. Nothing new is added under the mitre.
- `ChamferCorner::Facet` takes any number of chamfers ≥ 3. `facet_crossings` gathers the n rail crossings, and `plane_through` fits a plane through them. The facet is refused unless every crossing is within the body resolution of that plane and all edges lie on one side of it. Three crossings are always coplanar, so BL15's facet is unchanged.
- Topology: a new `FaceEnd::Mitred { vertex, ribs }` holds a face's chain of ribs. `Insert::all` shares each ridge between its two faces, keyed by (vertex, slot) with slot `n + n·min(i,j) + max(i,j)`, and makes the inner vertices free, on no support, through `Insert::shared_free`. `add_face` walks a mitred chain in place of the single end rib.
- Mixed corners: a corner of three or more chords where both convexities meet is refused as `Unsupported{Mixed, "BL22b"}`. So are law chamfers, curved supports, crowded vertices (a chamfered vertex with an unchamfered edge), a two-chamfer turn whose side rails miss each other (the generalised chamfer), a skew facet and a cone failure.

**Decisions (proposed rulings).**
1. *The mitre as the polytope of the chamfer planes, by clipping each strip, rather than a pairwise ridge construction or the pin's per-count cases.*
   - For: it is one routine for any n and any convexity. Every vertex is three planes' crossing, and the chain is read off the clip labels, with no case table.
   - Against: a clip in floating point can produce near-duplicate points. These are clustered within reach. A degenerate corner (four planes through one point, as on the regular octahedron) relies on that clustering.
   - Adversarial check: can clustering join two real points? Only if they lie within the body resolution, and then they are one vertex to the body anyway. The ridge-pairing check catches any chain that does not close. The octahedron (four planes through one point) and the skew unequal octahedron both build, and their volumes match an independent polytope sum.
2. *The leftovers refused by name under BL22b, rather than routed to the setback fill as the row says.*
   - For: the fill refuses chord sections today (BL14g, `NotCircle`), and a curved support would leave unnamed `Fill` errors. A named refusal is truthful, and BL22b's cases can move to the fill once it takes chords.
   - Against: the row asked for a route through the fill. Callers get a refusal where a fill might in time build.
   - Adversarial check: is any case BL15 built now refused? No. Every BL15 test passes, with only the row name changed from BL22 to BL22b on its two refusals.
3. *A three-chamfer corner of both convexities refused (`Mixed`, BL22b), rather than built.* This is a deviation from the truth line ("a both-convexity triple is built, not refused").
   - For: in the two-pass Mixed path the concave chamfer is built first. The convex chamfers then run out on the concave chamfer's face (`End RunsOut`, the BL10 code), and their strips do not form one closed chain. The convex chamfer planes bound only local half-spaces there, so the polytope closed form is ill-defined. Probed on the L block's inside top corner.
   - Against: the plan's truth line asks for it built. The F14 plan row itself says "three of both convexities refused", so the two lines disagree.
   - Adversarial check: is it simply unsolved here? Yes. It needs either a combined pass, with the convex strips clipped by the concave chamfer's plane, or a fill. Recorded as BL22b, needing a coordinator ruling.
4. *A free vertex (on no support) for the mitre's inner points*, rather than a vertex placed on a support.
   - For: the apex lies on chamfer faces only, and placing it on a support would be false.
   - Adversarial check: the check passes (`Class::Solid`, the contract with contacts refused) on every built case.

**Sources consulted.** The pin's `blend_corner/chamfer.rs` (`classify_chamfer`), as reference: it has per-count cases and sends the rest to old patches (F4, F14). Sutherland and Hodgman, "Reentrant polygon clipping" (1974), for clipping a convex polygon by half-planes. Standard half-space intersection of a convex polytope (for example de Berg et al., *Computational Geometry*, ch. 8 and 11), used for the independent volume sum in the tests. No pin numbers were copied.

**Tests.**
- New `tests/chamfer_apex.rs`:
  - `the_polytope_volume_is_right_on_known_solids`: the test's independent polytope volume, sum of pyramids over the faces of the half-space intersection, checked on a cube (1000) and an octahedron (4/3 r³).
  - `three_equal_chamfers_mitre_at_their_apex`: d = 0.5, 1 and 2.5 on the 10-block corner. Checks the route `Built(Apex)`, volume `1000 − 15d² + 3d³/4` by hand and by the polytope sum, faces on the planes, 9 faces, and the apex at `10 − d/2` and the rail ends.
  - `three_concave_chamfers_mitre_at_an_inside_corner`: a plate plus an L wall (boolean union), with the inside corner (4, 4, 5). Checks volume added `7.5d² − 3d³/4`, and the apex `(4 + d/2, 4 − d/2, 5 + d/2)`.
  - `every_edge_of_an_octahedron_chamfered_mitres_at_each_vertex` (BL29): r 10, d 0.5 and 1.5. Four planes meet at each vertex. Checks 20 faces, all on the planes, and the volume equal to the polytope sum.
  - `every_edge_of_an_octahedron_chamfered_meets_on_square_facets` (BL29 under Facet): checks 26 faces, each facet normal to its axis through the three-plane crossing, and the volume against the polytope sum.
  - `unequal_chamfers_at_four_edges_mitre_where_the_facet_is_skew` (F14): two edges at +z deeper (1.75 against 1). The facet is refused as `Unsupported{Facet, "BL22b"}` because the four crossings are skew. The mitre builds, with faces on the planes and the volume equal to the polytope sum.
  - `chamfer_corners_off_the_closed_forms_stay_refused_by_name`: the mixed L triple gives `Unsupported{Mixed, "BL22b"}` and `InsertError::Corner`; three of an octahedron vertex's four edges give `Unsupported{Apex, "BL22b"}`.
  - Every built case checks `Class::Solid`, the contract with contacts refused, and a bit-equal repeat (`scx_record::encode`).
- Changed on purpose:
  - `chamfer_corner.rs`: the turn whose rails miss, and the 1/2/3 facet, now expect row BL22b (was BL22). The three-chamfer default now asserts `Built(Apex)` (was `Unsupported{Apex, "BL15"}`).
  - `size.rs`: `a_corner_of_chords_is_row_bl15_s` is renamed `a_corner_of_chords_mitres_at_a_turn_and_at_an_apex`. It now asserts that three chords (radius and chamfer) build with no refusal; it used to assert BL15's refusal.
- No test removed.

**Work** (budget units per `blend` call on the 10 block, `Blended.done.report.work`, throwaway release test, not committed):

| path | before (seed) | after |
|---|---|---|
| ball corner, 3 rounds r 1 | 140 | 140 |
| setback corner 1/2/3 | 175 | 175 |
| mitre corner r 1 | 93 | 93 |
| chamfer turn d 1 | 405 | 405 |
| chamfer facet, 3 at d 1 | 592 | 592 |
| chamfer apex, 3 at d 1 | refused (BL15) | 591 |

- No unit is added on any existing path. The apex charges 1 unit, like the facet.
- `add_face` now builds each end's rib uses as a small `Vec` (one element unless mitred). That is one allocation per face end, with no change in units.
- `classify` adds one `all_chords` scan, and only at a Mixed or unbent Meet corner of three or more edges.
- Wall time was within noise on the loaded machine.

**Checks.** `cargo fmt` clean; `cargo clippy -p scx-blend --all-targets -- -D warnings` clean (`Finished`); `cargo nextest run -p scx-blend`: all passed (see the hand-back for the final count); `cargo run -q -p xtask -- lint`: `lint: passed`.

**Row BL22b (refused by name, built later).**
1. Three or more chords where both convexities meet (`Mixed`). This needs a combined pass or a fill; it is the truth line's both-convexity triple.
2. Law chamfers, chamfers on curved supports, and chords of non-constant section at a corner.
3. Crowded vertices (a chamfered corner with an unchamfered edge).
4. The generalised chamfer: a two-chamfer turn whose side rails miss each other (#2345, #2348).
5. A skew facet (four or more crossings off one plane), and the 1/2/3 facet whose crossings span a chamfer's own plane.
6. Corners whose clip leaves the cone or does not close.

**Open.**
- BL22b, most common first: the mixed triple (needs a ruling: combined pass or fill), then the generalised chamfer, then curved supports once the fill takes chord sections (BL14g).

## BL14g as built (11-30)

BL14g builds the priority case of the row, `NotCircle` for chord sections, so the N-sided fill now takes a chamfer's (or any constant chord's) section and a round of a chord width at a setback meeting. The other BL14g cases stay refused by name and are listed under Open with what each needs. This is a partial landing, as the brief allows.

**Corpus first.** Before building, the t_fillets corpus (307 calls: 101 built, 23 failed, 5 input, 2 refused, 23 setback, 153 unsupported) was split by the setback refusal's cause:
- `Crowded`: 12. All are ends (`End(OnEndFace)`) whose vertex has three or more other edges, so the hole is refused with `SharpEdge` before any section is taken (e.g. `report-drafted-peg-front-round-r2` on cone faces).
- `NotPlanar`: 9 (rounds on curved faces; the springs are planar parabolas).
- `NotCircle`: 2, both G2 corners (`cov-fillet-g2-oblique-three-edge-corner`, `cov-fillet-g2-corner-beside-a-cylinder`).
- No call is a chord meeting rounds. So the brief's priority (chords for BL22b) was built first, though it does not move the count; the corpus-common cases are recorded as Open with their diagnosis.

**Built.**
- `setback.rs`: `SectionArc` is replaced by `HoleSection { edge, form, curve, over, ends, faces, along }` with `SectionForm::{Arc { centre, radius }, Chord { normal }}` (`#[non_exhaustive]`). `HoleSection::plane()` is the section's plane (the arc's frame, or the chord's first end with the edge direction), and `size()` is the radius or the half chord.
- `chord(edge, a, ends, faces)` builds the section as the straight line between the two rail ends at the setback. It checks that both ends lie in the plane normal to the edge direction `a`, and its normal is `a × d` normalised. It is a `Curve::Line` over `[0, |d|]`.
- `hole()` at a meeting now takes each edge's section by its ask: a chord of a constant size (not a law) is a chord; a circle of a radius or a chord width, or a smooth section of a radius under the G2 fill, is an arc; anything else is `NotCircle` (a law size, a conic, or a Gⁿ section outside the G2 fill). A chord width's arc is found exactly as a radius's, since the setback rail ends fix it. Turns and joins still take arcs only.
- `fill.rs`: `section_neighbour` gives the fill's neighbour per side: an arc gives its cylinder, a chord gives `Neighbour::Plane` with the chamfer's normal. The fill itself is unchanged.
- `corner::setback` trims the rails at `section.plane()`, so a chamfer's rails are trimmed at the chord's plane as a round's are.
- `insert.rs`: module doc names the new case.

**Decisions (proposed rulings).**
1. *A chord side takes the chamfer's plane as its neighbour, and the fill is G0 at the chord's two ends, rather than blending the chamfer's crease away.*
   - For: the chamfer meets each face at an angle along its rail, so the body is G0 there already. The fill matches it: G1 along the chord (sampled 3.3e-13 rad, proved `Within`) and G1 on every round's side and every spring away from the chord. Only the two springs touching the chord turn from their face to the chamfer, and each turns no further than the crease between them (atan 2 = 1.107 and 0.464 rad for distances 1/2; the test asserts the bound).
   - Against: those two springs are `Unproven` (sampled, not certified), and `SetbackFill::is_g1()` is false for such a fill. A caller who wants G1 everywhere cannot have it with a chamfer at the corner.
   - Adversarial check: could the crease leak into the round's sides? No: each round's side keeps its cylinder neighbour, and the test proves those sides `Within` 2.6e-11. Is the body still sound? Yes: the insert tests check `Class::Solid`, 15 faces, one fill of 6 faces, side gaps under 1e-9, the closed-form volume bounds, and a bit-equal repeat.
2. *One `HoleSection` with a form enum, rather than a second section type for chords.*
   - For: the hole, the springs, the trim and the fill all need the same edge, ends, faces and plane; only the neighbour differs. A match on `SectionForm` is the one place that differs.
   - Against: a public type is renamed (`SectionArc` to `HoleSection`), so callers change. The only callers are in scx-blend and its tests.
   - Adversarial check: could a chord be taken where its ends are not coplanar with the section plane (a skew chamfer)? `chord` refuses it (`NotCircle`) unless both ends lie in the plane normal to the edge, so the trim plane is exact.
3. *A G2 corner is still refused (`NotCircle`) at insertion, though the hole takes smooth arcs.* Routing it to `setback_fill_g2` was tried and reverted: the G2 round is a procedural surface with NURBS-row rails, and `trim_rail` needs a closed-form line rail (`CornerSolve Trim`). Building it needs rail trimming on procedural faces, which is outside this row.

**Sources consulted.** The pin's vertex-blend code (setback fill and chamfer corner), as reference only: it does not fill a chamfer at a setback hole. Várady, Rockwood et al. on setback vertex blends (the hole's sides as the blends' cross-sections, springs on the faces). Hoschek and Lasser, ch. on N-sided patches and boundary conditions (a plane cross-boundary neighbour for a straight side). BL14f's crease spring and BL22's chamfer planes in this doc. No numbers were copied from the pin; every expectation is a closed form.

**Tests.**
- `setback.rs`: new `a_chamfers_section_is_its_chord` (ends (10−s, 9, 10) and (10−s, 10, 8), length √5, size √5/2, normal ∥ (0, 2, 1), along −x, plane x = 10−s; the rounds' sections stay arcs). The radius/centre test matches `SectionForm::Arc`.
- `setback_fill.rs`: new `the_fill_beside_a_chamfer_meets_its_chord` (every side's certificate bounds its sampled angle against the closed-form neighbour; the chord side and all sides away from it proved G1; the two springs at the chord's ends bounded by the crease; gaps proved). `closed_form` takes the chord's normal.
- `setback_insert.rs`: new `a_chamfer_meeting_rounds_at_a_block_corner_is_filled` (distances 1/1 and 1/2) and `chord_width_rounds_at_a_block_corner_are_filled` (widths 2, 3, 4). Each checks sound, 15 faces, one 6-face fill, gaps < 1e-9, `1000 − Σ area·(10−s) − Πs < V < 1000 − Σ area·(10−s)` with the closed-form section areas (d₁d₂/2, and (w²/2)(1 − π/4)), and a bit-equal repeat.
- Changed on purpose:
  - `setback.rs` `corners_the_hole_does_not_take_are_named`: its `NotCircle` case was a chamfer, which now builds; it is now a conic (ρ 0.5), still `NotCircle`.
  - `corner.rs` `law_chord_width_and_conic_corners_go_to_the_vertex_blend_by_name`: the chord-width case no longer expects a refusal. It asserts the corner still classifies as `ViaSetback { Ball, SizeNotRadius }` and that the blend builds with one fill. The law and conic cases still expect row BL14g.
- No test removed.

**Work** (budget units per `blend` call on the 10 block, `Blended.done.report.work`, throwaway release test, not committed):

| path | before (seed) | after |
|---|---|---|
| setback corner 1/2/3 | 175 | 175 |
| setback corner 1/1.5/2 | 175 | 175 |
| ball corner, 3 rounds r 2 | 140 | 140 |
| chamfer 1/1 + rounds r 1 | refused (BL14g) | 347, about 16 ms |
| chamfer 1/2 + rounds r 1 | refused (BL14g) | 315, about 13 ms |
| chord widths 2/3/4 | refused (BL14g) | 175 |

No unit is added on any existing path: an arc section is built as before, and the per-edge match replaces the old all-circles check. The t_fillets outcome table is identical before and after, work column included (307 calls: 101 built, 23 failed, 5 input, 2 refused, 23 setback, 153 unsupported), so no re-bless.

**Bugs.** None found in existing code. BL18b's trim/finish groups A and C (a face used up exactly by the trim) do not share a cause with the hole's sections, so they are untouched.

**Checks.** `cargo fmt --all --check`: clean; `cargo clippy -p scx-blend --all-targets -- -D warnings`: `Finished`; `cargo nextest run -p scx-blend`: `171 tests run: 171 passed, 0 skipped`; `cargo test --release -p scx-difftest --test diff t_fillets`: `ok`, table unchanged; `cargo run -q -p xtask -- lint`: `lint: passed`.

**Open (BL14g, still refused by name), corpus-common first.**
1. `Crowded` ends (12 corpus calls): an end whose vertex has three or more other edges. The hole sees the unblended edges as sharp edges (`SharpEdge`). It needs the end's cap to cross the end faces (one spring per end face, creased as BL14f's) rather than a single cap.
2. `NotPlanar` (9): springs on curved faces. They need springs as face curves (a parabola on the face's parameter plane, or an intersection curve) and the fill's neighbour from the face.
3. G2 rounds at a setback (2): the hole and the G2 fill take them, but the rails of a procedural round cannot be trimmed yet (`trim_rail` needs a line rail). Needs rail trimming on procedural blend faces.
4. Chords at turns and joins (arcs only there), law and conic sections, setbacks with no closed form, a seam ratio of 3 or more, `NotLine` joins, and sharp edges beyond a turn's one edge: unchanged from BL14f.
5. BL22b's curved and generalised chamfer corners can now route through the fill, which takes chords; that routing belongs to BL22b.

## BL31 as built (11-30): rim blends refused at `plan_trace`

**Task.** CO10 (74 §79) found 14 brep-bench blend cases on circular and elliptic rims refused with `plan_trace` (6 fillet, 8 chamfer; the row says "14 fillet cases", but the count spans both groups). BL31 finds why each is refused and builds what can be built.

**Why the plan refuses: three causes.** Each case was run alone through `crates/scx-bench/examples/bbench.rs` (brep-bench at fd392175) with throwaway prints on the refusal (not committed).

| cause | cases | what happens |
|---|---|---|
| A. no station at the edge's middle (`TraceError::Station`, "no Newton root") | fillet `cylinder-rim-to-dome`, `pocket-floor-round-as-tight-as-its-corners`, `l-pocket-floor-round-as-tight-as-its-corners`; chamfer `cylinder-rim-to-point`, `capped-frustum-rim-distance-1-angle-60`, `capped-frustum-rim-distance-2-angle-45`, `narrow-sector-rim-distance-2-angle-45`, `spherical-sector-rim-distance-2-angle-60`, `spherical-sector-rim-distance-3-angle-30` (9) | degenerate rims, below |
| B. a NURBS crossing not certified (`Undecided`) at a chain join | fillet and chamfer `elliptic-cylinder-rim` (2) | **fixed here** |
| C. the march stalls (`Stalled`: the step shrinks below the span cap) | fillet and chamfer `elliptic-hole-rim`, fillet `tee-of-two-cylinders` (3) | Open, cause found |

None of the 14 is a plain plane-and-cylinder torus rim. That rim (fillet `cylinder-rim`) already builds through the closed-form run (`closed.rs`, OF4f), exactly. The "torus" cases here are the degenerate ones:

- `cylinder-rim-to-dome`: round r 5 on a cylinder of radius 5. The exact class is the Circle class with major radius 0, a sphere: the top face is used up whole (a dome), and the rail on it collapses to the axis point, so the station on the top has no regular root.
- the pocket floors "as tight as its corners": a concave r 4 floor round meeting corner cylinders of r 4. At the corners the round is a sphere-class piece, and the floor rail collapses to a point (edge 12 at t = pi/4 has no Newton root).
- chamfer `cylinder-rim-to-point`: the chamfer reaches the cone's apex, and the top face vanishes.
- the distance-angle chamfers on cone and sphere rims: the station residual stays at 3 to 6. §79 already records that scx's distance-angle definition on a curved face builds a different chamfer from the truth's, so building these needs that definition settled first (74 §79's row).

All of A needs either a sphere-class closed form in `closed.rs` (`centre_of` takes a major radius above zero only) with topology for a vanishing face or a rail that collapses to a point, or a definition fix. That is a different piece of work from the rim trace, so it is Open (1, 2).

**Built: a rail that reaches a chain join along the smooth seam its face continues across does not leave there (cause B).** An ellipse's prism has four quarter-ellipse edges and four NURBS side faces (rational quadratic extrusions); the top rim is one closed chain of four links, each join smooth. On the link along quarter k, the side-face rail runs to the join at the end of the quarter, where it meets the vertical seam between side faces k and k+1. The march brackets an exit there (the rail's foot is on the face's boundary at the span's end), and `leaves` tries to certify the crossing: Krawczyk on the seam fails, as it must. The rail touches the seam tangentially there (it meets it at the join vertex, running along the seam's normal plane): a double root (y = [7.95e-8, 1.00000008, 6.0], bracket [3.18e-7, 0]). It is not an exit: the rail goes on onto face k+1, which is the next link's support. The plan's join already takes it there.

`Tracer::march` now takes the join vertex at the leg's limit (`start_join` / `end_join`, already known in `run`). A found exit whose bracket ends at the leg's limit, on the leg toward a join, is dropped when `on_seam_at_join` holds. That check takes the rail's face's boundary-edge candidates (`leave::candidates`, the same ones the exit test uses) that end at the join vertex. It inverts the rail's foot onto each one's curve. If the foot lies within the tolerance plus the curve's accuracy and the edge is smooth (`sides` answers `TraceError::Smooth`, the plan's own test for a smooth edge), the rail runs on. Anything else keeps the exit as before.

Decision: drop the exit at the join, or teach `leaves` to certify tangent crossings.
- For dropping it at the join:
  - The crossing is a double root, and no crossing test certifies a double root without a second-order argument.
  - The plan has already decided what happens at a join (the next link carries on).
  - The test is narrow: it needs the leg's limit, a join, an exit bracketed to that limit, the foot on a boundary edge ending at that vertex, and that edge smooth.
- Against:
  - A rail that truly leaves its face exactly at a join, across a smooth edge, would no longer be caught at that join.
  - Answer: across a smooth edge the faces join G1, so the rail's continuation is the next face's rail, which is the next link's leg. Its own march and exit test run there.
  - A tangent-crossing certificate in `leaves` would be general, but it is a larger piece of work with no case needing it yet.
- Adversarial check: could this hide a real exit on an existing path?
  - The guard fires only when all five conditions hold. On every previously built bbench fillet and chamfer case and the t_fillets corpus it does not change an outcome (tables below), and its call count on those cases is in the work table.
  - If a non-tangent crossing at a join were wrongly dropped, the next link's leg would start off its face, and its station proof (`rail_knot`'s box test) refuses it. So the error is a refusal, not a wrong body.

Sources:
- Krawczyk's operator: it cannot contract on a double root, which is the standard limitation (Moore, Kearfott and Cloud, *Introduction to Interval Analysis*, ch. 8). The way round it is to recognise the tangency, not to certify it.
- The pin: not read for this fix. The question is local to scx's certified exit test, which the pin does not have.
- The permissive kernels in research 60 and 66: none traces rolling-ball rims across NURBS chain joins (truck and Fornjot have no such fillets), so there was nothing to compare.

**Truth.** The new test file `crates/scx-blend/tests/ellipse_rim.rs` has three tests:
- the rim is four edges;
- a round r 2 on the top rim of the 10 x 6 x 8 elliptic prism;
- an equal chamfer 2 on the same rim.

Each built body passes the check as a solid and the contract (`Contacts::Refused`) and repeats bit for bit. Its volume matches the Pappus closed form along a planar convex spine to 1e-6 relative: removed = A (L - 2 pi c), with A the section's area, c its centroid's inset from the edge, and L the ellipse's perimeter (trapezoid rule over the whole turn). This is exact while the size stays under the least radius of curvature, b²/a = 3.6.
- For the round: A = r²(1 - pi/4) and c = r (10 - 3 pi)/(3 (4 - pi)).
- For the chamfer: A = d²/2 and c = d/3.

Without the change, the chamfer test fails (refused, checked by reverting `trace.rs`). The bbench grading (manifest volume and area at 1e-6) is the second truth.

**Cause C, the stall (Open 3).** Along `elliptic-hole-rim`'s rim the edge is a traced intersection curve, not an ellipse. It is the Boolean's cut of the block's top plane with the cut tool's side, a NURBS extrusion: a cubic B-spline of 8838 control points over t in [0, 7.27] (knot spacing about 8e-4). The step rule's terms there, printed every knot:
- Hermite allows about 0.35;
- the spine turn allows about 0.8;
- the contraction allows only about 4e-5 (`RailKnot::rate` about 3700).

So the march takes about 1.8e5 spans and hits the span cap at t = 6.78. The rate is measured over `PROBE` = 1/1024, which already crosses a knot of the dense spline. There `||I - C F'||` is about 3.6, not small, so the linear extrapolation q/PROBE has a floor that does not shrink with the span.

Two remedies, both outside this task's files:
- (a) `scx-ssi`/`scx-boolean`: a plane square to an extrusion's direction cuts it along an iso line, so the edge is the profile curve itself (here an exact ellipse quarter), not a trace;
- (b) the step rule: test the contraction at the span actually taken, or over a probe that stays inside a knot span.

`tee-of-two-cylinders` stalls with the same signature (a step of 3.75e-5 on edge 7, a cylinder-cylinder intersection, also traced). Not confirmed term by term.

**Results.**

bbench (brep-bench fd392175, `--no-pin`, graded at 1e-6 relative volume and area against the manifest):

| group | before scx built/refused/wrong | after |
|---|---|---|
| fillet (46 cases, 38 run) | 19/18/1 | 20/17/1 |
| chamfer (41 cases, 27 run) | 4/10/13 | 5/9/13 |

The `plan_trace` refusals go from 14 to 12: fillet and chamfer `elliptic-cylinder-rim` now build and grade correct. No other case changes outcome.

t_fillets (307 calls), per case against the seed's own run:
- `3779-fillet-all-spline-spans` moves from unsupported to setback (`ViaSetback NotPlanar` at a chain end). It is past the trace now.
- `4332-two-distance-chamfer-of-spline-rim` moves from unsupported to failed (`InsertError::Trim` at vertex 0, edge 14, `blend_trim`). The new rule fires at its joins 1 and 4. The trim fails at vertex 0, a chain end the plan never reached before, so the defect belongs to that end's trim. No body is built wrong, but the corpus rank drops (failed ranks below unsupported). Open 4.

Totals go from failed 23, setback 23, unsupported 153 to failed 24, setback 24, unsupported 151. Built truth stays at 90. `fillets_count.txt` is re-blessed in the same commit. The re-bless also records lines that had already moved before this branch (inputs now built, and so on), as any re-bless does.

**Work on existing paths.** Side-channel prints, not committed, over every bbench fillet and chamfer case that runs (65):
- `on_seam_at_join` runs only on a leg toward a join whose found exit is bracketed to the leg's limit. Calls, inversions and `sides` readings per case:
  - fillet `elliptic-cylinder-rim`: 3/3/3;
  - chamfer `elliptic-cylinder-rim`: 3/3/3;
  - `frame-rim-lobe-into-reverse-arc`: 2/2/2 (built before and after, unchanged);
  - `lobed-plate-rims`: 6/6/6 (built before and after, unchanged).
- It ran on no other case.
- Each call costs:
  - one budget unit per candidate edge ending at the join;
  - one foot inversion onto that edge's curve;
  - one `sides` reading (the plan's own smoothness test).
- Paths that do not end at a join pay nothing, and neither do legs with no bracketed exit.

**Tests.** New file `crates/scx-blend/tests/ellipse_rim.rs` (3 tests; the two builds take about 60 s in debug). Without the change, its chamfer test fails (refused; checked by reverting `trace.rs`). No test was removed or weakened.

**Checks.** `cargo fmt --all --check`: clean. `cargo clippy -p scx-blend --all-targets -- -D warnings`: `Finished`. `cargo nextest run -p scx-blend -E 'binary(ellipse_rim) | binary(trace) | binary(leave) | binary(plan) | binary(cliff) | binary(end)'`: `48 tests run: 48 passed`. `cargo test -p scx-difftest --test diff t_fillets`: ok after the re-bless (the run before it failed only on 4332's rank, as above). `cargo run -q -p xtask -- lint`: `lint: passed`. No wasm check: scx-num, scx-algo and scx-nurbs are untouched.

**Open.**
1. Sphere-class rims (`cylinder-rim-to-dome`, the two pocket floors "as tight as its corners") need a closed form for the Circle class with major radius 0. That means `closed.rs`'s `centre_of` must take a zero major radius, plus topology for a face used up whole or a rail that collapses to a point.
2. Chamfers to an apex (`cylinder-rim-to-point`) and the five distance-angle chamfers on cone and sphere rims: the definition comes first (74 §79: the built ones already disagree with the truth).
3. The stall on dense traced spines (`elliptic-hole-rim` fillet and chamfer, likely `tee-of-two-cylinders`). The cause and the remedies are above. Remedy (a), the exact iso-line cut of an extrusion by a plane square to it, belongs to scx-ssi/scx-boolean and would also make the edge exact.
4. `4332-two-distance-chamfer-of-spline-rim`: the trim at its chain end (vertex 0) fails now that the plan reaches it.

## BL30 as built (11-30): distance-and-angle chamfers end on a curved second face

**What was wrong.** A distance-and-angle chamfer was turned into two offsets `[r1, r2]` by the wedge formula (plane trigonometry on the two faces' tangent lines at the edge's middle). When the second face's section square to the edge is curved (a ball's meridian, a cylinder's circle), the chamfer line stopped on that face's tangent line, not on the face. So the 13 brep-bench cases built wrong (74 §79), and five more were refused at `plan_trace`, where the tangent-line offsets put the station off the ball.

**What landed.** New module `crates/scx-blend/src/angle.rs` (`true_feet`), wired into `trace.rs` before the size is read:
- At the edge's reading point `p`, both faces' normal curvature vectors in the direction into each face are read (`chain::curvature_vector`, now `pub(crate)`). When both sections are lines (`|κ| d <= 1e-10`), `true_feet` returns `None` and the existing wedge formula runs, unchanged.
- When the other face's section is curved, it is a normal section, so near `p` it is the circle of curvature: centre `q = p + κ/|κ|²`, radius `1/|κ|`. In every class where the chamfer's section stays a rigid copy along the edge (`Blend::exact()`: a sphere centred on the axis, a coaxial torus, a cylinder beside a straight edge), that circle is the section itself, not an approximation.
- The foot `a = p + d b` (`b` into the along face). The line `a + t u`, `u = -cos θ b + sin θ w`, meets that circle at the smaller positive root of a quadratic, solved by the non-cancelling pair of forms. This is the far foot `f`. It must lie on the other face's side (`AngleMissesFace` otherwise).
- The station solves `c = a + r_k m_k = f + r_o m_o` (the `m`s are the unit normals towards the ball at the feet; the curved one turns with its circle). The 2 by 2 solve in the plane's axes gives the two offsets, both above zero (`Folds` otherwise). Those offsets are handed to the trace as `Offsets`, and the seeds are the true feet. Every station, rail and trim downstream is the existing machinery.
- If the seed definition has no `exact()` class, the constant offsets would drift from the true chamfer along the edge, so it is refused by name: `SizeError::AngleNotHeld`.
- A distance measured along a face whose section is curved is refused by name: `SizeError::AlongCurved`. Its distance could be read along the arc, as a chord, or on the tangent plane, and none of these is settled.

New typed causes (`SizeError`): `AlongCurved { edge, face }`, `AngleMissesFace { edge, angle }`, `AngleNotHeld { edge }`.

**bbench** (brep-bench cache at fd392175, `--no-pin chamfer fillet`; before = e44e35fb, after = this branch):

| group | before scx built/refused/wrong | after |
|---|---|---|
| chamfer | 5/9/13 | 23/4/0 |
| fillet | 20/17/1 | 20/17/1 (the same lines) |

- All 13 wrong cases now build within the manifest's tolerance: ball-in-conical-seat x3, ball-on-plate x3, hemisphere x2, spherical-sector 1-45, wide-sector x3 and capped-frustum 1-45.
- The five `plan_trace` refusals also build, and match their truth: capped-frustum 1-60 and 2-45, narrow-sector 2-45, spherical-sector 2-60 and 3-30. These were BL31 Open 2's distance-angle part.
- Four chamfers are still refused, all for causes outside this row: `block-ridge` (blend_finish), `cylinder-rim-to-point` and `elliptic-hole-rim` (plan_trace, BL31 Open 2 apex and Open 3 stall), and `l-block-inside-consumed` (blend_trim).

**t_fillets.** `cargo test --release -p scx-difftest --test diff t_fillets`: ok before and after (1 passed, 1 ignored). The corpus's only distance-angle case (`2893`, past the wall) stays refused. No re-bless.

**Work on existing paths.** Side-channel print in `true_feet` (not committed), over every bbench fillet and chamfer case. `true_feet` ran once per case on exactly the 18 distance-angle chamfers (two curvature reads each), and on no other case. Fillets and every chamfer that is not distance-and-angle never reach `true_feet` (the match arm in `trace.rs`). A distance-and-angle chamfer on two straight sections pays two curvature-vector reads per edge trace, then takes the unchanged wedge formula. New code cost: one quadratic and one 2 by 2 solve per edge trace, on top of those two reads.

**Decisions (proposed rulings).**
1. *Translate the true feet into constant offsets, versus a new size variant in scx-surface's station system.* For: one place to compute the definition (the closed form). The station, rail, trim and record code stay as they are, and the result is exact wherever the section is rigid, which covers all 18 distance-angle bench cases. Against: it does not give the true chamfer along a non-rigid edge (a sphere beside an off-axis edge, a free-form face), where the true feet vary. Adversarial check: could the offsets be right at the edge's middle but wrong at its ends in a class `exact()` admits? No. In those classes every section is a rigid motion of the middle one (exact.rs's line and circle classes), so the same offsets give the same feet. The volume tests confirm this to 1e-9 relative. Outside the classes, the refusal (`AngleNotHeld`) keeps it from building wrong. Per-station true feet (the station solving the angle condition directly) are Open.
2. *Refuse rather than approximate when the along face is curved or the class is not rigid.* For: a wrong body is worse than a named refusal (truth over pin; the pin builds these wrong too). Against: some users would accept a close chamfer. Adversarial check: does any bench case lose a build? No. All 18 have the along face on a plane or cone (a straight meridian), and all build.
3. *Read the curved section from the normal curvature, versus from the surface's kind (sphere radius, torus minor radius).* For: one rule for every analytic kind and any orientation. It is exact for a normal section (Meusnier), and the rigid-class gate already guarantees the section is that circle. Against: a curvature read on a NURBS face is only local, but the gate refuses those. Adversarial check: is the circle of curvature the section when the edge is not a line of curvature? Only if the class is rigid. That is exactly what the gate requires.

**Sources.** 74 §79 (CO10's recipes and the true-chamfer finding; its feet for ball-on-plate and the hemisphere are reproduced in the tests). The pin's `blend/chamfer_side.rs` as reference: it uses the same wedge-at-the-middle conversion, which is the defect, so nothing is ported. OCCT's public documentation of the distance-angle chamfer (`BRepFilletAPI_MakeChamfer::AddDA`), docs only: it measures the distance on the reference face, and the angle against it. Hoschek and Lasser's blending chapter (chordal blends between the rolling ball's feet). do Carmo for the normal curvature and Meusnier's theorem. truck and Fornjot (permissive) have no distance-angle chamfer to compare.

**Tests.** New `crates/scx-blend/tests/chamfer_angle.rs` (5 tests, about 50 s in debug). Every expected volume is a hand-derived closed form (Green/Pappus `π|∮ρ² dh|` on lines and arcs, the end point from the line-circle quadratic). Each body is checked as a solid, against the contract, and for bit-identical repeats:
- the hemisphere rim, d 1 and 2 at 45° (removed ring);
- ball-on-plate, d 2 at 45° (end at (4, 3), as 74 §79) and d 1 at 50° (added ring);
- the spherical sector (cos 0.6), d 1 at 45° along the cone;
- a D-prism's straight edge beside its half cylinder (the line class: area times length);
- `AlongCurved` refused by name.

No test was removed or weakened.

**Checks.** `cargo fmt -p scx-blend` clean. Workspace `cargo fmt --all --check` and `xtask lint` report only a diff in `crates/scx-offset/tests/relations.rs`, which is already on main and not touched here. `cargo clippy -p scx-blend --all-targets -- -D warnings`: clean (no output). Filtered `cargo nextest run -p scx-blend` (chamfer_angle, size, trace, plan, ellipse_rim, chamfer and angle tests): `61 tests run: 61 passed`. t_fillets ok. No wasm check: scx-num, scx-algo and scx-nurbs are untouched.

**Open.**
1. True feet per station for non-rigid supports (now `AngleNotHeld`): the station would solve the angle condition itself, with a new size variant in scx-surface.
2. A distance measured along a curved section (`AlongCurved`): which reading (arc, chord, tangent plane) to settle.
3. `corner.rs` still sizes chamfer corners by `at_wedge`. No bench case has a distance-angle chamfer meeting a corner beside a curved face.

## BL31b as built (11-30): rims whose blend closes to a point

**Task.** BL31's Open 1 and 2: the rim cases with no station at the edge's middle. Recount at the seed (BL30 merged): four such cases remain. BL30 had already built the five distance-angle chamfers on cone and sphere rims.
- fillet `cylinder-rim-to-dome`;
- fillet `pocket-floor-round-as-tight-as-its-corners`;
- fillet `l-pocket-floor-round-as-tight-as-its-corners`;
- chamfer `cylinder-rim-to-point`.

In each, one rail collapses to a point on the spine's axis.

**What the round is.** The round is a closed form in each case. There is no torus of major radius 0 to march.
- A rolling ball whose centre stays on a circle spine's axis does not move. Its round is the sphere about that centre. `Blend::exact` already returns it (the Circle class, `ExactRound::Sphere`). One foot is the axis point itself (a round as large as a cylinder's top; a floor round as tight as a pocket's corners).
- A chord whose foot on one support is on the axis is the class's cone (`ExactRound::Cone`), with its apex at that foot (a chamfer as large as the top).

So no case here needs a refusal by name: the true result exists in all of them.

**What landed (`crates/scx-blend`).**

`closed.rs`:
- The closed-form run takes a third class: a pole. `centre_of` accepts the Sphere class when its centre is on the spine's axis, as `Centre::Fixed`.
- `dome` builds the rolling-ball case and `apex` builds the chord case:
  - The feet are the seeds' points. A centre on the axis of a support of revolution has a circle of feet, so it is not inverted.
  - Each foot must be the radius off the centre, with the support's normal along that radius, and inside its face.
  - Exactly one foot may be on the axis. That rail is `Rail3::Point`, and its pcurves are the constant curve at its uv.
  - The other rail is the spine's rigid copy. It is bounded at the reach's ends and middle, as before.
- The round is the sphere re-framed so that its `v = 1` pole is the pole point (`pole_sphere`), or the class's cone, whose apex is the cone's own pole.
- `Closed` carries the `Pole { rail, point, uv }`.
- A pole run is closed form only where the other rail leaves its face nowhere. A crossing with a pole present goes back to the general trace.
- A pole run is closed form only where the links across both its joins also run on the pole's support (`held_on`, from the new `Ask::beside`, which `trace.rs` fills with the chain's neighbouring links). Otherwise the general trace decides.

`geom.rs`:
- `on_pole` builds the face. The pole rail is constant: its curve, its pcurve on the support, and its pcurve on the round (the pole line `v`).
- The ends at chain joins are ribs (`rib_between`, split out of `round_section`).
- A cut or capped end beside a pole is refused by name, `GeomError::PoleEnd` (`geom_pole_end`). The rims here are closed or smoothly joined chains, so no case needs one.
- `FaceRail::is_pole` is new.

`insert.rs`:
- A pole's rail is one vertex, made at both old ends of its edge, plus a collapsed edge (`EdgeShape::Collapsed`).
- The round's face goes around that edge with the pole segment: a line along the pole's `v`, over `[0, 1]`, from where the loop arrives to where it leaves (`pole_loop`; see scx-brep's `pcurve.rs` pole rules).
- The support lets go of the old edge with nothing in its place. The rails beside it end at the vertex, so a pocket floor keeps sharp corners at the axis points.
- A support left with no edge is removed: a dome's top disc, or the cut top of a cone.
- A join's rib whose shared edge runs against this face's rib now takes its pcurve from the edge itself (`against_rib`). The first face to reach a join makes the shared edge from its own rib. When the link across has its rails in the other order, the second face's rib runs the other way, and its pcurve ran against the edge (a use ending off its vertex). This was latent until pole links built beside links whose supports swap sides. The edge's pcurve is taken by reversing the edge, so from a pole it is the meridian leaving it. An edge overrunning the pole by its rounding is taken from the pole when the overrun is within the resolution.

`closed.rs` `crossings`:
- A hit that `intersect_curve` reads as a crossing but that grazes (sine under `LEAST_SINE`) at a joined limit is now passed over, as `at_join` already passed tangent and overlapping hits.
- This is the corner arc's rail meeting the straight wall it continues into, at the join. That wall is the next link's face.
- Before, such a hit sent the whole link back to the march.

**Decisions.**

1. **Pole as a collapsed edge, or trim the round to a degenerate torus patch and keep the point a vertex only.**
   - For the collapsed edge: it is the B-rep's own representation of a surface pole (scx-brep has `EdgeShape::Collapsed` and pole pcurve rules; `made::cone` builds its apex this way). The check and the contract accept it. The sphere's and cone's own poles carry it with no new surface type.
   - Against: insert gains a special case (one vertex at two old ends, a support use removed with nothing in its place).
   - Adversarial check: can two different poles claim one vertex? `pole` refuses (`InsertError::Rib`) when an old end already holds a different vertex near the point. Can the face be left empty but kept? It is removed, and `fit_face` skips it.
   - Decided: collapsed edge.
2. **Feet from seeds, not from inverting the centre.**
   - For: with the centre on the axis of a support of revolution, every point of a circle is a foot, so the inversion is degenerate and `foot_on` returns an arbitrary one, or none.
   - Against: a bad seed is trusted.
   - Answer: the seed is checked three ways (radius off the centre, normal along the radius, inside the face), and the far rail is bounded against its support at three parameters. A wrong seed refuses; it cannot build.
3. **Grazing crossing at a join passed over.**
   - For: the chain plan has already decided what happens at a join (the next link carries on). BL31's `on_seam_at_join` and the existing `at_join` take the same view.
   - Against: a true crossing that is nearly tangent at a join would be skipped in closed form.
   - Answer: across a G1 join the faces continue each other, and the next link's own run judges its start. On every bbench case where it fires, the outcome is unchanged or newly correct (below).
4. **A pole only between links on its support (`held_on`), or wherever the run's own feet check passes.**
   - For: the pole stands for the old edge, so the support's other edges at the old ends must be carried by the neighbouring links' rails. Where a neighbour runs on another pair of faces, the support keeps edges that meet an end the pole does not reach.
   - Against: an extra check, and a case where the pole would still close (a neighbour's rail on the support by another face id) falls to the general trace.
   - Adversarial check: is the check too strict for the four bench cases? Each is a closed rim or a pocket floor whose neighbours share the support; all four still build. Is it loose enough to let the t_fillets corner cases through? Yes, and those needed decision 5, not a stricter guard.
   - Decided: `held_on`.
5. **Fix the join rib's direction (`against_rib`), or refuse a pole beside a swapped link.**
   - For the fix: the defect is in the shared-edge path, not the pole. Any link pair with swapped rails would hit it; poles only exposed it. It turns 7 t_fillets corner cases from "unsupported" into correct builds, rather than parking them.
   - Against: it changes an existing path that every join rib takes (two curve points per join rib use).
   - Adversarial check: does the reversed pcurve agree with the edge? It is the edge's own pcurve on the round, run back, over the edge's interval, so it does by construction; where `pcurve_of` has no closed form (one procedural round) it refuses as `Side`, as the mismatched rib did before. Does the pole overrun relax a tolerance? Only the part of the interval within the resolution of the pole, which the edge's endpoint already sits within.
   - Decided: the fix.

Sources:
- Rossignac and Requicha, *Constant-radius blending in solid modeling* (1984): a rolling ball's round is the envelope of its sweep; a ball that cannot move gives a sphere patch.
- Várady, Vida and Martin's survey of blending methods (1994), on rolling-ball blends and vertex blends whose round is a sphere.
- Hoschek-Lasser, ch. 14 (blending surfaces) on rounds of surfaces of revolution as surfaces of revolution.
- Public Parasolid and ACIS documentation: a blend whose cross-section collapses ends on a degenerate (pole) edge.
- The permissive kernels in research 60/66 (truck, Fornjot) have no rolling-ball rims to compare against.
- The pin was not read for this row.

**Truth.** New test file `crates/scx-blend/tests/pole_rim.rs`, 4 tests. Each built body passes the check as a solid and the contract (`Contacts::Refused`), and repeats bit for bit. Volumes match to 1e-6 relative.
- Dome: a cylinder r 5, h 10, rounded r 5, gives `625 pi / 3`. Its faces are wall, floor and sphere.
- Apex: the same cylinder chamfered 5 gives `500 pi / 3`. Its faces are wall, floor and cone.
- Pocket floor: an 80 x 60 x 16 block with a 50 x 30 pocket 10 deep, corner radius 4, floor rounded r 4, gives `64488 - 1952 pi / 3` (derivation in the file), with four sphere faces.
- Ordinary rim: a round r 2 on the cylinder still gives the Pappus torus volume and 4 faces.

The bbench grading (manifest volume and area, 1e-6) is the second truth.

**Results.**

bbench (`--no-pin`, graded against the manifest):

| group | before scx built/refused/wrong | after |
|---|---|---|
| chamfer | 23/4/0 | 24/3/0 |
| fillet | 20/17/1 | 24/13/1 |

The four `plan_trace` cases (`cylinder-rim-to-point`, `cylinder-rim-to-dome`, both pocket floors) now build and grade correct. `plate-rim-over-a-blended-lug` (before refused at `blend_finish`) also builds and grades correct, from the join-rib fix (decision 5). No other case changes outcome; the one wrong fillet (`l-block-end-mixed-corner`) is unchanged.

t_fillets (`fillets_corpus_progress`, 307 calls), re-blessed on purpose because outcomes improved; nothing lands worse:

| scx outcome | before | after |
|---|---|---|
| built truth | 90 | 104 |
| failed | 24 | 19 |
| unsupported | 151 | 142 |

The 14 changes, all to `built truth`:
- from `failed`: `1207-fillet-box-end-edge-into-unblended-round`, `2672-chamfer-one-pick-large-plate`, `334-fillet-top-outline-after-concave-rounds`, `5157-chamfer-bottom-loop-of-box-with-rounded-corners`, `every-l-bracket-front-inner-outline-after-bend-round-r1`;
- from `unsupported`: `1667-fillet-rim-line-beside-quarter-turns`, `2719-chamfer-as-wide-as-corner-round`, `2893-chamfer-two-distances-across-the-whole-top-is-a-cone`, `5236-fillet-cylinder-end-with-its-own-radius`, `851-fillet-top-front-then-front-left-upright`, `every-fillet-after-fillet-front-then-vertical-r2`, `every-fillet-after-fillet-vertical-then-front-r2`, `report-fillet-corner-after-round-running-into-cylinder` and its `-solver-residues` variant.

Seven of these first went from `unsupported` to `failed blend_finish` once poles built, because of the join-rib direction (decision 5); with the fix they build correct.

**Work on existing paths.** Side-channel prints over every bbench fillet and chamfer case (not committed):
- A chord run on a line spine pays nothing new (36 runs).
- A chord run on a circle spine with no apex pays 2 surface points before it refuses (20 runs over 18 cases; the 21st run is `cylinder-rim-to-point`'s apex).
- A sphere-class circular run without a pole pays 2 surface points (none in the bench; before, it returned `None` at once).
- Torus and cylinder runs pay nothing new.
- The grazing skip adds no work: it replaces a refusal. It fired 16 times, on `frame-rim-lobe-into-reverse-arc` (2), `plate-rim-over-a-blended-lug` (2), `rounded-block-top-rim` (4) and `lobed-plate-rims` (8). Each of those links previously fell to the march and now runs in closed form, which is less work. Three keep their correct builds; the lug, still refused at `blend_finish` with the skip alone, builds correct with decision 5.
- geom and insert: one `is_pole` test per rail.
- `held_on`: one fin scan of each neighbouring link's edge, only on pole runs (15 such runs over the t_fillets corpus, all held).
- `against_rib`: two rib curve points and one edge curve point per join rib use, on every join. It took the new branch 30 times over the t_fillets corpus; each time the old path would have given a pcurve running against its edge, and no t_fillets case lands worse.

**Tests.** New file `pole_rim.rs` (4). No test was removed or weakened.

**Checks** (last lines): `cargo fmt --all --check` clean; `cargo clippy -p scx-blend -p scx-difftest --all-targets -- -D warnings` finished clean; `cargo nextest run -p scx-blend`: "189 tests run: 189 passed (3 slow), 1 skipped"; `xtask lint`: "lint: passed"; `t_fillets`: "test result: ok. 1 passed; 0 failed; 1 ignored"; bbench as above.

**Open.**
1. A pole run where the other rail leaves its face, and a cut or capped end beside a pole (`GeomError::PoleEnd`). No case has one yet.
2. Two poles on one run (a ball touching both supports on the axis) is refused to the general trace.
3. BL31 Open 3 and 4 stand: the dense-spine stall and 4332's chain-end trim.

## BL31c as built (11-30): the march on dense traced spines

**Task.** BL31 Open 3: the march stalls on dense traced spines. Three bbench cases hit it: fillet and chamfer `elliptic-hole-rim`, and fillet `tee-of-two-cylinders`. The row offers two remedies: (a) an exact iso-line cut in ssi/boolean, so the edge is no longer a trace; (b) a span-sized contraction test. Neither was built. Measuring both showed the cause is a third thing: the loose enclosure of the spine over a step. That enclosure is what got fixed.

**What the measurements showed.** Throwaway prints (not committed) gave the Krawczyk contraction `q(w) = ||I - C F'||` over a run of width `w` about a knot of `elliptic-hole-rim` edge 36. The spine is a cubic of 8838 control points, with knot spacing about 8e-4.

| w | 1e-4 | 4e-4 | 2e-3 | 1e-2 | 5e-2 | 2e-1 |
|---|---|---|---|---|---|---|
| q before | 0.45 | 1.8 | 3.5 | about 4 | about 4.5 | 4.7 |
| q after | 3.8e-4 | 1.5e-3 | 7.6e-3 | 3.8e-2 | 0.19 | 0.83 |

Before, `q` has a floor of about 4 from the width of one knot spacing up. So a run longer than about 3e-4 never contracts, and remedy (b) as stated would still cap the step there: about 2.4e4 spans, under `MAX_SPANS` but no real fix. The floor does not come from the geometry: the rim is a smooth ellipse-like curve.

It comes from `station::system_over`, which enclosed the spine's point and derivative with `Curve::jet_over`, the interval B-spline evaluator. Over a range that meets a knot span only in part, the evaluator's basis-function form suffers the dependency effect: its width grows with the control points' size divided by the knot spacing. On a trace whose spacing is 8e-4, that is thousands of times the derivative's real variation. The second derivative over one step came out as ±7333, against a true value of order 1.

After the fix, `q` is linear in `w`, as a contraction should be. The contraction rate drops from 3713 to 3.8, and the step cap it sets rises from 4e-5 to 3.9e-2. Fillet `tee-of-two-cylinders` (edge 7, a quartic cylinder-cylinder intersection with no iso cut) had the same signature: rate 2.56 after, step cap 5.9e-2.

**Decision (proposed ruling): tight spine enclosures, not (a) or (b).**
- For:
  - It removes the cause, so every dense traced spine benefits: iso cuts, quartic intersections, imported splines.
  - (a) fixes only the plane-square-to-extrusion case. The tee is a genuine quartic, and (a) leaves it stalled.
  - (b) still meets the floor, as measured above.
  - The fix is small and sits where the enclosure lives (scx-curve, next to the existing control hull). It does not touch scx-ssi or scx-boolean, which MR1i owns.
  - It only narrows enclosures, so every certificate that held before still holds.
- Against:
  - A dense spine still costs work per step that grows with the spans the step covers (see the work counts below).
  - (a) would also make the elliptic edge exact, and an exact edge is better geometry. It is still worth doing for its own sake (Open 1).
- Adversarial check:
  - *Could the meet with the hulls lose the true value?* No. Each hull is a rigorous enclosure (rounding enclosed), and the meet of two enclosures holds the true value. If rounding leaves an empty meet, the code falls back to the evaluator's enclosure.
  - *Is the second-derivative hull valid at knots and at ends?* `the_derivative_boxes_hold_the_derivatives` samples both sides of every knot, including a double one, on a cubic of uneven spans, and samples past both ends. A hodograph point whose basis has no support (a gap of no length at a multiple knot) is left out, because it weighs nothing in any span.
  - *The run's margin reaches past the domain's end.* At the end of `elliptic-hole-rim`'s march the run overshot the domain (7.26634 against 7.266336), and the first cut of the hodograph boxes refused it. The end piece's continuation is enclosed by the mean value theorem, from the degree down: order `k` = order `k`'s box at the end + overshoot × order `k+1`'s box. The test covers it.

**Built.**
- `scx-curve`:
  - `hull::derivatives` (crate-private): the boxes of a polynomial NURBS curve's derivatives of orders 1..K over `[a, b]`. They are built from the k-th hodograph control points (Piegl-Tiller §3.3 eq. 3.8), differenced in place over the spans the range meets, with each step enclosed. Orders above the degree are zero. The end pieces are continued past the domain. Rational curves get `None`.
  - Public `Curve::enclose_derivs_over::<K>(t: Ivl) -> CurveJet<K, Ivl>`: `jet_over` from above, met with the control hull (`hull`, point and first derivative) and with `derivatives` (orders 2 and up) when the curve is NURBS and `t` is wider than a point. Other curves get `jet_over` unchanged.
- `scx-surface` blend:
  - `station::system_over` reads the spine through `enclose_derivs_over::<1>`.
  - `net::spine_series` reads it through `enclose_derivs_over::<K>`. This is the span's series: the rail and the net certify over the same series. With the first fix alone, every span failed `NoSeries`, because the series' second derivative was still the evaluator's ±7333.

**Truth.**
- New `crates/scx-blend/tests/hole_rim.rs` (3 tests): a 30 x 20 x 4 plate less an elliptic prism (6 x 3) run through it. The Boolean makes the rim a traced cubic. The tests:
  - the cut's volume;
  - a round r 1 on the rim, removing the Pappus volume `A (L + 2 pi c)` for the spandrel;
  - an equal chamfer 1 on the rim, removing the Pappus volume for the triangle.
  
  The centroid's path lies outside the hole, hence `+`. Both blends must be solids that pass the contract, with volumes to 1e-6 relative.
- New unit test in `hull.rs`: `the_derivative_boxes_hold_the_derivatives`.
- The bbench grading (manifest volume and area) is the second truth.

**Results.**

bbench (`--no-pin fillet chamfer`, graded against the manifest):

| group | before scx built/refused/wrong | after |
|---|---|---|
| chamfer | 24/3/0 | 25/2/0 |
| fillet | 24/13/1 | 26/11/1 |

The three stalled cases (fillet and chamfer `elliptic-hole-rim`, fillet `tee-of-two-cylinders`) now build and grade correct. No other case changes outcome.

t_fillets (`fillets_corpus_progress`), re-blessed because outcomes improved; nothing lands worse:

| scx outcome | before | after |
|---|---|---|
| built truth | 104 | 105 |
| built (no truth in the corpus) | 9 | 11 |
| failed | 19 | 20 |
| unsupported | 142 | 138 |

The 4 changes:
- `cov-fillet-tee-pipe-r8-into-pipe-r20-r3`: unsupported to built truth.
- `cov-junction-tee-unequal-round` and `cov-junction-tee-oblique-unequal-round`: unsupported to built. No truth is recorded for them, and their volumes match the pin's to the printed digits.
- `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1`: unsupported (`plan_trace`) to failed (`blend_trim`). The march now completes, and the case refuses later, at the trim. That is still a refusal, not a worse outcome, and the gate passes.

**Work on existing paths.** Side-channel counters (not committed) over every bbench fillet and chamfer case, before and after: `Tracer::step` calls (one per span marched), the trace's wall time, the `enclose_derivs_over` calls, and the control points `derivatives` read.

| cases | steps before | after | trace time before | after | new hull calls | points read |
|---|---|---|---|---|---|---|
| the 3 stalled cases | 3 × 65537 (cap) | 1080, 1080, 340 | 145 s | 2.3 s | 34157 | 225128 |
| `elliptic-cylinder-rim` ×2 (rational spine) | 2 × 4416 | 2 × 3296 | 7.5 s | 5.6 s | 26600 | 0 |
| the other 58 | 252006 | 252006 | 136.2 s | 135.2 s | 102024 | 204048 |

- On the other 58 cases the steps are identical. Each `system_over` and span series on a NURBS spine now adds one control hull and one hodograph pass. That is about 2 points per call on these spines, and no measurable time (136.2 s against 135.2 s, within noise).
- Non-NURBS spines pay nothing: a `match` that returns the evaluator's jet.
- On the rational elliptic rims, the first-derivative hull alone gives a tighter contraction: 25% fewer spans.
- On a dense spine, a pass reads the control points of the spans the step covers (about 50 knot spans per 3.9e-2 step on `elliptic-hole-rim`): 79808 points over its whole march. That is far less than the 65537 capped steps it replaces.

**Sources.**
- The pin's `fillet_solver` `trace_reach`: an uncertified march, with no contraction term, so there is no lesson on enclosure width.
- Moore, Kearfott and Cloud, *Introduction to Interval Analysis*, ch. 5 and 8: the dependency problem, and Krawczyk's operator whose contraction needs a tight enclosure of `F'` over the box.
- Piegl and Tiller, *The NURBS Book*, §3.3: B-spline derivative control points (hodographs) and their convex-hull property.
- Certified path-tracking with interval step control in general: the step is bounded by the contraction over the step's box, which only works when the box's enclosure is tight. This is background (Kearfott's interval continuation; certified curve-tracing work in the constraint-programming literature) and was not reread for this row.
- The permissive kernels in research 60/66 (truck, Fornjot) trace intersections without interval certificates, so they offer nothing to compare.

**Checks** (last lines):
- `cargo fmt --all --check`: clean.
- `cargo clippy -p scx-curve -p scx-surface -p scx-blend --all-targets -- -D warnings`: clean.
- nextest (scx-curve `hull`, the scx-surface `blend::{net,station,rail}` tests, scx-blend `hole_rim`, `ellipse_rim`, `trace`, `pole_rim`): all passed.
- `t_fillets`: "test result: ok. 1 passed; 0 failed; 1 ignored".
- `xtask lint`: "lint: passed".

**Open.**
1. Remedy (a), the exact iso-line cut, is still worth doing for exact geometry: it would make `elliptic-hole-rim`'s edge an ellipse. It belongs to scx-ssi/scx-boolean.
2. Rational NURBS spines keep the evaluator's higher derivatives. A dense rational trace would need the quotient rule over the homogeneous hodographs. None is in the corpus.
3. `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1` now refuses at `blend_trim`, which is a separate cause.

## BL14h as built (11-30): a round ending on two end faces, and traced end cuts

BL14h takes the biggest setback refusal BL14g left, `Crowded` ends, where the geometry allows it, and lets an end face no closed form cuts be traced. `NotPlanar` springs and G2 rail trims were not reached; they are Open below. This is a partial landing, as the brief allows.

**Corpus first.** At the seed (c43a23fd) t_fillets had 307 calls: 118 built (105 truth met, 11 with no truth, 2 missed), 20 failed, 5 input, 2 refused, 24 setback (`Crowded` 12, `NotPlanar` 10, `Section` 2), 138 unsupported. Every `Crowded` call is an `End(OnEndFace)` whose vertex has three other edges: `e_AF` (support A to face F), `x` (F to G) and `e_GB` (G to support B). Rail 0 leaves A onto F and rail 1 leaves B onto G, so the round's end meets two faces, not one.

**Built.**
- `corner.rs`: `two_end_faces(body, others, supports)` recognises that end. There must be exactly three other edges, each with two distinct faces. Exactly one other edge must bound each support, giving F across support 0 and G across support 1. F and G must differ, neither may be a support, and the third edge must have faces {F, G}. `classify` routes such a corner (one blended edge) to `Built(End(OnEndFace))`, as it routes a one-face end.
- `geom.rs`: `FaceEnd::Cuts { vertex, edge, cuts: [(FaceId, Rib); 2] }`. The shared edge `x` goes through `scx_surface::intersect_curve` against the round over the rails' padded uv box. It must cross at points, and an overlap is `GeomError::Crossing`. The point P nearest the midpoint of the rails' ends is kept. The two ribs are the round cut by F from rail 0's end to P and by G from P to rail 1's end (`cut_between`). `round_cut` (the one-face end) now uses the same `cut_between`.
- `geom.rs`: `cut_pieces` takes the closed forms (`analytic::intersect`) where they answer in pieces. Where they do not, it traces with `scx_ssi::general::intersect` over the face's own uv box. Each branch must be certified on its intersection and on both surfaces to `res.approx()`, the bar the Boolean and the local operations hold traced edges to. A branch outside that bar is kept but marked loose, and a rib on it is `GeomError::RibTrace { cause: Uncertified }`. A tracer refusal is also `RibTrace` (row `BL7n`). A closed form that answers other than in pieces is still `RibNeedsGeneral`. A traced piece's feet are found by `Curve::invert_within`, the certified NURBS inversion.
- `insert.rs`:
  - each Cuts rib makes or reuses its vertex (P is registered on both F and G), so `reend` puts `x` at P and `e_AF`/`e_GB` at the rails' vertices;
  - both ribs go to `cuts`, so both faces' gaps are closed;
  - the chain is walked as a mitre's is;
  - `refuse_ends` checks the three edges;
  - `reend` now finds an old NURBS edge's foot with `invert_within` (charged to the budget, polled against the stop) where `invert` refused NURBS.
- `insert.rs` `once`: a pass with a two-face end that cannot finish with an `Unsupported` answer (a crossing that is not one point, an untraceable cut, an overflow) answers that corner's old refusal, `ViaSetback { End(OnEndFace), Crowded }`. A corner the cuts cannot prove is refused by the same name as before. A defect, a spent budget or a stop is answered as it is.
- New `GeomError` variants `RibTrace { edge, face, cause: SsiError }` (`geom_rib_trace`, row `BL7n`) and `Crossing { edge, other }` (`geom_crossing`).

**Decisions (proposed rulings).**
1. *Two ribs meeting at P = x ∩ round, with x re-ended at P, rather than sending the end to the vertex blend.*
   - For: the true body of a convex round ending on two faces is exactly this. The round is clipped by F and by G, and the two cuts meet on their common edge. No fill surface is needed, so the result is exact wherever the cuts are.
   - Against: it holds only where x crosses the round once near the end. Beside a concave round (15768: the line x stays outside the round, and the cuts would meet on x's extension, which lengthens x), it does not.
   - Adversarial check: could a wrong P be picked when x crosses the round twice? P is the crossing nearest the rails' ends, and each rib must then pass within `4·tol + bound` of both its points on one certified piece, or the end is refused. Could a concave end build wrongly? No: `intersect_curve` finds no crossing, and the end is `Crossing`, then `Crowded` as before (15768 ×2, 10876, drafted-peg-front-and-concave).
2. *Fall back to the old refusal, not the new cause, when a two-face pass cannot finish.*
   - For: classify cannot know before geometry whether the cuts exist. Without this, 12 calls moved from `setback` to `unsupported` or `BL16` (the gate ranks that worse), and their cause would hide that the vertex blend would also take them once it handles crowded holes.
   - Against: the precise cause (`geom_crossing`, `RibNeedsGeneral`) is not reported for those calls.
   - Adversarial check: is a body that used to build now refused? No. Before BL14h every such corner was refused in `refuse_corners`, so any failure of the pass maps to exactly the earlier answer. The table shows no call worse.
3. *Trace a cut no closed form gives, with the Boolean's certificate bar, rather than refusing it (BL7n).*
   - For: it is what gains 851 and 926 (the latter against truth) and the second rib of 4141.
   - Against: 9 BL7n calls now refuse inside the tracer (`geom_rib_trace`: e.g. 1207 "a region of size 0 ... is neither proved apart nor loop-free") after spending its work, where before they refused at once.
   - Adversarial check: could an uncertified branch make a rib? No. A loose branch refuses by name, and the traced pcurves are the tracer's certified ones.
4. *Certified inversion for NURBS edges in `reend`.* Before, a NURBS edge at a corner could not be re-ended (`invert` refuses NURBS), which failed `4332-two-distance-chamfer-of-spline-rim` with `blend_trim` (a defect). Analytic edges answer as before and charge nothing.

**Sources consulted.**
- Closed-form geometry of a cylinder clipped by two planes (the test's truths).
- Várady, Rockwood et al. on vertex blends and setbacks, for when an end needs a fill and when the cut faces close it.
- Patrikalakis and Maekawa on curve-surface intersection and point inversion (the certified foot).
- The Boolean's and local operations' use of `general::intersect` in this repo, for the certificate bar.
- The pin's end-face cut, named in `geom.rs`'s table, as reference only. It was not followed. No pin numbers were copied: every expectation is a closed form or the corpus truth.

**Tests** (new `crates/scx-blend/tests/two_end_faces.rs`). The bar is x ≥ c·max(y, z), x ≤ 10, y and z in [−4, 0]. The round is along the top-back edge, ending on the two slanted faces.
- `the_corner_of_two_end_faces_routes_to_the_built_end`: classify gives `Built(End(OnEndFace))`, and `faces()` gives a `Cuts` end on the diagonal edge whose ribs meet the rails' ends and P = (−c·s, −s, −s), with s = r(1 − 1/√2).
- `a_round_ending_on_two_end_faces_removes_the_clipped_corner`: (c, r) ∈ {(0.5, 1), (0.25, 2), (1, 0.5)}. Volume = LW² + cW³/3 − [L(1−π/4)r² + c(r³(1+√2)/3 − πr³/4)]. Each case is sound, a bit-equal repeat, 8 faces, a vertex at P and none at the old corner.
- No test removed or weakened.

**t_fillets** (307 calls), before → after (blessed):

| outcome | seed | BL14h |
|---|---|---|
| built, truth met | 105 | 106 (`926-fillet-top-edge-ending-on-boss-wall-above-it`) |
| built, no truth | 11 | 14 (4141 two-face end; 4332 NURBS reend; 851-top-front-and-front-left-upright traced cut) |
| built, missed | 2 | 2 |
| failed | 20 | 19 (4332) |
| setback | 24 (Crowded 12) | 23 (Crowded 11) |
| unsupported | 138 | 136 |

The three new no-truth builds match the pin's volume to within 2e-6 relative. That is corroboration only, not truth. Nine BL7n calls change cause from `geom_rib_needs_general` to `geom_rib_trace`, with the same category and row.

**bbench** (`--no-pin fillet chamfer`, built/refused/wrong): chamfer 25/2/0 and fillet 26/11/1, unchanged from BL31c (no brep-bench case has a crowded end or an end face only the tracer cuts).

**Work.** Every call built at the seed has the same `w=` before and after (the t_fillets work column is unchanged on all 118). That includes every existing corner path: mitre, ball, facet, apex, setback, cap, and the one-face cut. No unit is added on any path that built before. `reend` charges only for a NURBS edge, which failed before. The new paths cost: 4141 2853, 926 2646, 4332 7044, 851 7706 units. The traced cuts are the bulk of that.

**Checks** (after the merge of main): `cargo fmt --all --check`: clean; `cargo clippy -p scx-blend --all-targets -- -D warnings`: `Finished`; `cargo nextest run -p scx-blend`: `194 tests run: 194 passed (4 slow), 1 skipped`; `cargo test --release -p scx-difftest --test diff t_fillets`: `test result: ok. 1 passed` (blessed, no call worse); `cargo run -q -p xtask -- lint`: `lint: passed`.

**Open.**
1. Concave rounds ending on two faces (15768 ×2, 10876, drafted-peg-front-and-concave): the cuts meet on x's extension past the vertex, so x must be lengthened, not trimmed. They are `Crowded` as before.
2. The other `Crowded` ends: 14755, 15505 ×2 (the end face is a whole cylinder with no uv box), report-drafted-peg-front-round (cone), 3369, 4365, 4369 (the overflow, `BL16`, after routing). They are `Crowded` as before.
3. `NotPlanar` springs (10) and G2 rail trims on procedural rails (2): not reached; unchanged from BL14g's Open.
4. The tracer's refusals on the 9 `geom_rib_trace` calls (degenerate regions at tangent end faces) belong to scx-ssi.

## BL32 as built (11-30): a convex round wraps round the concave round at a mixed corner

**Task.** The task had two parts. First, find the cause of bbench fillet's one wrong body, `l-block-end-mixed-corner`, and fix it or refuse it by name. Second, group the 11 refusals by cause. Following the coordinator's 11-30 instruction, the refusals are proposed as rows and not built on this branch.

**The wrong case.** The recipe rounds three edges of an L-block in one call. Two are convex edges, and the third is the concave edge between them. All three have the same radius.

BL11's two-pass mixed corner builds the concave round first. The convex pass then ends each convex round `End(AtSmooth)` on the concave round's tangent arc and closes it with a plane cap (BL10), leaving the arc sharp. The manifest's body is the sequential build: concave first, then the three edges the convex rounds now meet. In that body the convex round runs across the arc as a torus about the concave round's axis. The result was off by dV = 1.6e-3.

**Fix.** The fix is in `blend_with` (`insert.rs`). In each pass after the plan, `wraps` finds the corners `End(AtSmooth { edge })` that meet these conditions:
- the corner has one blended edge;
- `edge` is not in the input body, so an earlier pass made it;
- two such corners of asks of one size and section (the plan's `same_ask`) end on that edge.

That arc joins the ask, and the pass re-plans. The chain then runs through the arc, and the existing chain machinery builds the torus (major radius 2r, minor radius r).

An arc reached from only one asked end keeps its BL11 cap. The made face of the arc names the arc itself as `MadeFace::edge` (the doc says the input body lacks it), and the ask is the asked edge's. BL11's Open "the smooth wrap fails with UseEndOffVertex" is now closed: the wrap builds.

**Decision (proposed ruling; the coordinator accepted it 11-30): wrap in one call; do not change the recipe.**
- For:
  - The one-shot body now equals the manifest and the sequential build, to 2e-16 relative in volume.
  - The wrap is G1 everywhere, while the cap leaves a sharp arc.
  - It reuses the chain machinery, and adds no new geometry.
- Against:
  - It changes BL11's ruled result for two convex edges and one concave edge from caps to a wrap. `tests/corner.rs` was updated; see below.
  - A two-call sequence that asks only the two convex edges second still gives caps. That is consistent with what was asked, because the arc was not asked, but it differs from the one-call result.
  - It costs one extra plan in a pass where a wrap is found.
- Adversarial check:
  - *Could the bridge join rounds the user meant to stop?* Both convex chains already meet the arc tangentially, and the arc was made by the same call's own concave round. Any cap closes a body whose sharp arc no sequential build of the same asks produces, so the wrap is the only body consistent with the asks' order.
  - *Asks of different sizes* do not link, as in the plan, and keep their caps.
  - *Truth* is checked by a closed form that is independent of the code (below), not by the pin.

**Sources.** Consulted: the brep-bench manifest and recipe (truth); BL11 and BL10 as built (this doc); the rolling-ball blend construction as treated in Várady et al.'s blend surveys, for the torus wrap's shape. The pin's sequential behaviour served as reference only. No pin numbers were copied.

**Truth.** `crates/scx-blend/tests/mixed_wrap.rs` is new and has 4 tests. The L-block is extruded from an xz profile over y ∈ [-10, 0], and the closed form is computed with Pappus's theorem:
`V(r) = 2040 + 10A − 2(14−r)A − (π/2)(r+d)A`, where A = (1−π/4)r² and d = r(10−3π)/(12−3π).
- `the_manifest_value_is_the_closed_form_at_r_2`: V(2) = 2024.683159826111, the manifest's value.
- `the_convex_round_wraps_around_the_concave_one`, for r ∈ {1, 2, 3}:
  - the volume equals the closed form;
  - the body is a sound solid;
  - it has one torus, centred at (6+r, r, 6+r), with major radius 2r and minor radius r;
  - a repeated call gives a bit-equal body;
  - it has 4 made faces, all of ask 0, one of them naming the arc.
- `one_call_builds_what_two_calls_one_after_another_build`.
- `convex_rounds_of_two_asks_of_one_size_wrap_too`.

`tests/corner.rs` `a_concave_edge_between_two_asked_convex_edges_is_built_concave_first` now expects the wrap. Its closed form gains the torus term `(π/2)(r+d)·section(r)`, and its made asks become [0,1,1,1]. The test's truth changed; it was not weakened. The coordinator accepted the change 11-30. No test was removed.

**Counts.**

| | before (seed cf307609) | after |
|---|---|---|
| bbench fillet (built/refused/wrong) | 26/11/1 | 27/11/0 |
| bbench chamfer | 25/2/0 | 25/2/0 |
| t_fillets (307 calls) | built truth 106, built 14, missed 2, failed 19, setback 23, unsupported 136 | unchanged (count file has no diff) |

**Work on existing paths.** The counts come from throwaway counters, which were not committed. `wraps` runs once per pass of a mixed (two-pass) call, as one scan over the plan's corners.
- Over t_fillets: 11 calls, 23 corners scanned, 0 wraps found, so 0 extra plans.
- Over bbench fillet and chamfer: 2 calls, with 1 wrap found (the fixed case), so 1 extra plan.

Single-pass calls do no added work. t_fillets ran in 104.7 s before and 107.3 s after; that difference is within run-to-run noise.

**Refusals, grouped by cause. Open; proposed rows, not built here.**
- `blend_trim`: 4 fillet cases (slab-half-round, hole-waist, boss-s-curve, l-block-inside-consumed) and 1 chamfer case (l-block-inside-consumed). In every case a support face is consumed:
  - In some, two rounds meet tangent, so their rails coincide and the face between them vanishes.
  - In others, a rail lands exactly on the face's far edge.
  - `Insert::crossings` and `reend` raise `Trim` there.

  Building this needs the support face removed and the coincident rails, or a rail and an edge, merged into one edge between the two round faces. Proposed row: **BL33, consumed support faces.**
- BL16 `blend_unrolled`, 2 cases (l-prism-convex-edges, round-swallowing-a-tiny-face). These belong under the existing BL16 row.
- Singletons, 1 case each:
  - `blend_finish`: rib-end-rounded-a-hair-under-half-its-width; the chamfer block-ridge case has the same cause;
  - `nurbs`: elliptic-boss-root;
  - BL14g `blend_via_setback`: half-cylinder-every-edge-rounded;
  - `blend_corner_solve`: plate-full-round;
  - `law:Law`: variable-radius-to-a-point.

  Proposed: one row, **BL34, bbench singletons by cause.**

## BL35 as built (11-30)

**Task.** Pin parity for the 41 `t_fillets` calls that the pin builds and scx refused as `BL10: blend_corner End(RunsOut)`: a round whose trace runs past its end vertex on a smooth face without leaving it.

**What a run-out end is.** A probe over the 41 calls (throwaway, side channel) showed one shape in most of them. The vertex `v` has two other edges, `e_j` on support `S_j` and the end face `F`, and `e_k` on `S_k` and `F`. One rail leaves onto `F` as usual. The other rail's support edge `e_k` meets the rail exactly at `v`'s own parameter, so the leave search, which skips the vertex's own crossing, finds nothing and the trace runs out. There are two cases:

- **A, on the edge.** Rail `k` crosses `e_k` itself, at (or within tolerance of) `v`. The end is just `OnEndFace`'s cut by `F`.
- **B, a spoke.** Rail `k` crosses only the extension of `e_k` past `v`, for example a pocket-corner rim. Here `F` must grow, and a new edge on `S_k` from the rail's end back to `v` along `F ∩ S_k` closes it. The pin's "degenerate corner" does this.

**Built (case A).**

- `crate::runout` (new):
  - `end_face` checks, from topology only, that `v` has exactly two other edges, both on one non-support face `F`, each on a different support, and that each rail either leaves onto `F` or runs out.
  - `crossing` finds rail `k`'s end as the root of the signed side `g(t) = (x_k(t) − q)·(n_k × τ(q))`, where `q` is the foot of the rail point on `e_k`'s curve. It scans 32 samples, from as far before the vertex as the trace ran past it out to where the trace stopped, then bisects 64 times. An exact zero is taken as is.
  - The root is kept only if its point lies on `e_k` within its interval, to the trace's reach `4·tol + bound`. Otherwise the call is refused as the typed `GeomError::RunOut { edge, face }` (`geom_run_out`). That covers case B and a tangent end face with no sign change.
- `geom::face`: at a `RunsOut` end with an end face, each run-out rail's range ends at its crossing, and the end becomes `EndAt::Cut(v, F)`. From there the existing end-face cut (`cut_between`) and Insert's Cut path (re-end the two other edges, close `F`) build it unchanged.
- `corner::classify` routes `End(RunsOut)` to `Built` only when there is one blended edge and `end_face` holds. Otherwise it stays `BL10`.
- Insert, the trim code and other shared files are untouched.

**Sources.**

- The pin's `fillet_corner`, its degenerate-corner topology and `trace_reach` (WR-609 lesson: a trace ending exactly at the vertex is not a leave). Read as reference.
- Várady, Martin and Vida's blend survey for ends on a third face: the end is the blend's cut by the end face, bounded by the rail crossings.
- Piegl and Tiller for the inversion and bisection.

The pin builds case B by growing the end face. We build case A the same way the pin does: the end face's cut. Case B is left to a follow-up because it needs Insert arms, which BL33 owns now.

**Decision: find the crossing by a side-function root, not by re-running the leave search with the vertex included.**

- For: the root is found and certified directly against `e_k`'s own curve, including its extension, so case B is detected, not mistaken. The work is bounded (at most about 100 inversions per run-out end) and deterministic. Nothing on existing paths changes.
- Against: it is a second crossing finder beside the leave search. A rail that touches `e_k` tangentially (no sign change) is refused rather than solved.
- Adversarial check: could the root land on a wrong branch, for example a closed `e_k` crossed twice? The scan starts inside the run, no further before `v` than the trace ran past it, and takes the first sign change. The interval check then rejects any crossing off the edge.

**Results.**

t_fillets (re-blessed; no call worse, by rank):

| scx outcome | before | after |
|---|---|---|
| built truth | 106 | 112 |

bbench (`--no-pin fillet chamfer`): fillet 27/11/0 and chamfer 25/2/0, unchanged (no brep-bench case has a run-out end).

On main after BL33 and BL40 (90c5b4c2), re-blessed: built truth 119 → 125 (the same 6 calls), one call (1080 r4 two edges) unsupported → setback, none worse.

Of the 41:

- 6 build and match truth: 1262 boss-bottom-arc, 4702 slot-wall chamfer, 556 edge on the curved boss, 5129 concave edge at the cylinder, 12342 wall-and-ledge r2.5, and peg concave chamfer d2.
- 1 is refused as `BL35j` (`Mixed`): peg front-and-concave chamfers together. Built, it gave V = 9393.03 against the pin's 9383.37. The concave chamfer's run-out end is the one that meets truth in peg concave chamfer d2, but at the front vertex (40, 0, 10) it also joins the convex front chamfer (a `Mixed` corner, built in two passes, row BL11), and pass 1 ends there by running out. No exact volume fixes that corner: the concave chamfer is a cone, not a plane, so the result is no polytope, and where the cone's run-out end is cut against the front chamfer is the corner's choice, not a fact of the inputs. The independent sum of the two single-chamfer truths (6400 + 960π − 74.1306 + 41.6568 = 9383.455) is no truth either, since the two overlap at that corner. So `classify` refuses a `Mixed` corner where two blended edges touch (tangent at the vertex; here the front edge and the concave arc turn back on each other) and a blended edge's rail runs out unled (`runout::runs_out_into_mixed`), the outcome the call had before BL35. The guard changes no other t_fillets call; a broader one (any run-out rail at a `Mixed` corner) also caught two BL11 unit tests and 10876, so the touch test is what names this corner.
- 1 moves to setback NotPlanar.
- The other 33 are now refused under the cause they really meet:
  - 14 `BL7n` rib-needs-general: the end face's cut has no closed form, and the traced piece misses the second rail end, for example on the every-block crease;
  - 10 `BL16` Chain;
  - 6 `geom_run_out`, case B;
  - 1 `BL9` Turn;
  - 2 still `BL10`: one with two blended edges, one AtSmooth.

**Work on existing paths.** The budget work (`w`) of every call that built both before and after is identical: 122 calls, 165620 before and after. The new code runs only at `RunsOut` corners, which were refused before. Its cost is a topology check in `classify`, and in `geom` at most `32 + 64 + 2` side evaluations, each one curve inversion, per run-out rail. t_fillets wall time is not changed by BL35. Timed in one lane, back to back, with BL35's route switched off and on (per-call time of `blend_with`, summed over calls): wall 184.9 s off, 174.2 s on. The 123.5 → 159 s seen before was machine load. Split of the summed call time: the 7 newly built calls 1.56 → 0.98 s; the 39 calls still refused but now under a later cause 13.74 → 17.31 s (+3.6 s, of which 14 `BL7n` calls +3.7 s, three of them +2.4, +1.9 and +1.4 s; the 7 `geom_run_out` −0.8 s); the 254 unchanged calls 708.5 → 570.1 s (load noise). The `BL7n` refusals come from the general-rib check in `geom`, after the trace; telling them apart earlier would need that check's geometry, so they stay where they are.

**Tests.** `tests/run_out.rs`, `a_round_on_a_boss_s_bottom_half_circle_runs_out_onto_the_box_side`:

- Box 40 × 40 × 20 ∪ cylinder R12 on its side.
- The bottom half circle is rounded at r = 0.5, 0.8 and 2. The removed volume must equal Pappus `(1 − π/4) r² π (R − x̄)` to 1e-7 relative.
- Each result passes as a solid, a repeat run gives the same record bytes, and every run-out corner routes `Built`.

The peg concave chamfer was not added as a test: the testkit union of the stacked bar and disc fails (`Defect(Loops)`, a boolean issue, not blend code).

**Open.**

- **Case B (spoke):** 6 calls. Grow `F` with a spoke edge on `S_k` from the rail end to `v`. This needs a new `FaceEnd` variant and Insert arms. Proposed row **BL35s**, after BL33 lands.
- **The rib-needs-general family:** 14 calls. These are the end-face cuts with no closed form (`BL7n`).
- **The 10 `BL16` Chain calls on 18823:** `BL16`.
- **The peg front-and-concave join (`BL35j`):** refused. It needs a defined treatment of a run-out end that meets a round of the other convexity, and a truth for it (quadrature of the cone part, once the corner is defined).

## OF8 and OF11 as built (11-30)

**Built.**

- **Thin pins (OF8, `scx-offset::thin`, new).** When an inward shell refuses because a face's inset collapses, and the CO13 plane reading has no answer, `shell_without_pins` looks for pins the wall collapses. A pin is certified when: its side is one cylinder face whose inset collapses by `offset_surfaces`' own test (`r <= |t|`); its other faces are planes bounded only by the side (the caps); every other edge of the side lies on one plane (the base) whose normal is the axis (sine below 1e-9); and no pin face is open. Under that certificate every point of the pin lies within the wall of the boundary, so the cavity loses nothing. Every such pin comes off together (`scx_local::delete_faces`, which drops the footprint loop from the base). The rest is offset once with `Join::Extend`, and the shell is the body less that cavity (`shell::by_boolean`, now `pub(crate)`). A step that refuses leaves the original `WallTooThin`; a stop or an exhausted budget is returned.
- **Rounds ending on the opening (OF8, `regions.rs`).** The CO13/CO17 plane reading used to exclude a convex round with an end on an open face. It now reads such a round when the wall collapses it (`r + t <= tol`). The end line on the opening is the opening's own side and drops with it; the other end line moves with the wall (`opened_rounds`). With both ends open, the side is open.
- **Poles on a flat (OF11, `scx-local::replace`).** Cause: on the x=0 half ball, the sphere's poles (z = ±10) lie on the boundary of the flat. Each pole vertex carries two collapsed pole edges and the circle edges, so placement fell to `Placing::Hit`, which refused `Replace.Collapsed`. On z=0 no pole lies on the flat, so the shell built. New `pole_on_faces` places such a vertex at the new sphere's or cone's pole (`lone_point`). This is certified by the point lying on every other face round the vertex within `res.approx()`. The pcurve writer (`scx-brep::pcurve`) used to refuse two collapsed uses in a row (`CollapsedRun`). It now shares the pole's turn evenly across the run.

**Decisions.**

1. *Take the pins off and subtract, rather than extend the offset with a "vanishing face" event.* For: exact by the certificate; reuses the delete, offset and Boolean that are already proven; follows the pin's lesson (`thin_features.rs`, solidcore#3353: every collapsing pin is taken off together, never one shell per pin). Against: it costs a delete, an offset and a Boolean on that path; cylinders on a plane base only. Adversarial: a pin whose material reaches beyond the wall (a tilted base, a curved base, a cap that is not bounded by the side alone) fails the certificate and keeps the refusal. Tested on a pin on a ball.
2. *Pole placement certified by distance to the other faces' surfaces, not by topology alone.* For: a wrong pole is caught by the same tolerance the replace already uses. Against: it adds one foot-point per face round such a vertex. That runs only where the refusal used to occur.
3. *Spread the turn evenly across a collapsed run.* For: any split is a valid pcurve of a degenerate edge; an even split is deterministic and symmetric. Against: none found. The old refusal had no case it protected beyond the run itself.

Sources: the pin's `thin_features.rs` and its `shell` (reference and lessons); offset and shell definitions as Minkowski erosion (Rossignac and Requicha, "Offsetting operations in solid modelling", CAGD 1986); the CO13/CO17 reading (74 §95).

**Counts.** Offset replay (t_offset_replay, re-blessed): scx truth 48 → 55, refused 11 → 4. The seven are pin-on-cylinder, three-pins-on-block, pin-on-cut-ball-cap, wr567 disc open at z-5 (t 1.6, 2), and issue1502 poles cap at ±1. No landing worsened. bbench (`--no-pin`, built/refused/wrong): offset 42/20/0, shell 48/3/0, thicken 16/8/0, unchanged from main (no bbench case is a thin pin, a round on the opening, or a pole on a flat).

**Work on existing paths.** No success path changes. `thin_pins` runs only where the shell would refuse `WallTooThin`: one `offset_surfaces` call per cylinder face, no box read. `pole_on_faces` runs only where placement used to end in `Hit` (a `Collapsed` refusal). The pcurve change runs only where `CollapsedRun` used to be returned. The regions change only widens which bodies attempt 1 accepts. Every bbench offset, shell and thicken case lands as on main, so nothing that built before reaches the new code.

**Tests.**

- `crates/scx-offset/tests/offset_thin.rs` (new): each case checks the closed-form volume to 1e-9 relative, the checker's Solid, and deterministic record bytes.
  - a pin on a cylinder;
  - three pins on a block;
  - a pin on a cut ball's cap;
  - a pin on a curved face keeps `WallTooThin`;
  - the rounded disc opened at its rounded end, three configurations × wall 1.6 and 2;
  - the half ball opened at a flat through its poles (x=0) and through its equator (z=0), ±1.
- **Changed on purpose** (both asserted refusals that are now built correctly):
  - `offset_shell::a_pin_thinner_than_the_wall_is_wall_too_thin` became `a_pin_thinner_than_the_wall_stays_solid`, with the closed form `π·1.5²·1 + π·0.15²·2 − π·1.32²·0.82`.
  - `offset_shell::a_round_ending_on_the_opening_keeps_the_refusal` became `a_round_ending_on_the_opening_drops_out_past_the_wall`: the puck at wall 1.5, cavity r 4.5 from z 1.5 through the opening. The no-cavity refusal still holds.
- `scx-brep` `pcurve::refusals_by_cause`: the `CollapsedRun` assertion became a check that two pole uses in a row share the turn evenly and meet end to end.

**Bugs found.** None outside the rows.

**Checks.** fmt clean; `clippy -p scx-brep -p scx-local -p scx-offset --all-targets -D warnings` clean; `nextest -p scx-offset -p scx-local -p scx-brep`: "456 tests run: 456 passed, 1 skipped"; `xtask lint`: "lint: passed"; `difftest t_offset` (with the replay): "2 passed; 0 failed". After the merge of main: clippy clean, nextest "456 tests run: 456 passed (1 slow), 1 skipped".

**Open.**

- Thin bosses that are not cylinders (prisms, cones), and pins on curved or tilted bases or on an open face. These keep `WallTooThin`. Proposed row **OF13**.
- The rounded disc at wall 1 in configuration (-5, -5) is refused `TopologyChanges`, as it was before this work. The round is not collapsed, so the cavity keeps a rounded corner. It is not in the replay; it goes under OF13.
## BL33 as built (11-30): a blend consumes a support strip

**Task.** Build the blends that `blend_trim` refused because a support face is consumed: two rounds meet tangent so their rails coincide, or a rail lands on the face's far edge. bbench had 4 fillet cases (slab-half-round, hole-waist, boss-s-curve, l-block-inside-consumed) and 1 chamfer case (l-block-inside-consumed). By the coordinator's 11-30 additions the task also covers t_fillets' `blend_trim` calls that the pin builds and the PR3 replay's exact-fit rows (81 §60).

**Built (`crates/scx-blend/src/insert.rs`).**
- `reend`: when an edge's re-ended end lands within the reach of its other end, the edge collapses to that point. It is re-ended there and noted (`Insert::collapsed`), not refused as `Trim`.
- `consume`, run in `Insert::all` before the touched faces are fitted, does nothing when no edge collapsed. Otherwise:
  - each collapsed edge leaves its faces' loops and is removed;
  - its two ends become one vertex: an input vertex outlives a new one, and a new one outlives a corner (`merge_vertex`, with lineage through `Draft::merge_vertex`);
  - a face left with one loop of two uses on coincident edges is the consumed strip. "Coincident" means the same end vertices, with the second edge's quarter, half and three-quarter points within the reach of the first. That face is removed and its two edges merged into one (`merge_edge`): the input edge outlives a new rail, else the lower id. Each use of the dropped edge in the faces beside it becomes a use of the kept edge, with its sense found by comparing the two tangents, and its pcurve that of the kept edge on that face, shifted by whole periods so that it starts where the old use started. Those faces join `touched`, so their pcurves are fitted.
  - A face that is a strip of two coincident edges but has other loops is refused as the new `InsertError::Consumed { face, loops }` (`blend_consumed`, Unsupported): the rounds would swallow what those loops bound. A face with other uses left keeps its width and is not touched, so lens and disk faces still build.
- Per case: on the slab, the two top end edges collapse and the top face becomes rail A plus rail B, so B merges into A and the two half rounds meet tangent along one ridge edge. On the hole and the boss, the cylinder's seam collapses and the cylinder becomes two closed rails, merged into one circle. On the L-block, the edges across the consumed faces collapse onto the block's far edge, which survives.

**Decision (proposed ruling): consume the strip inside `Insert`; refuse only a strip with more loops.**
- For:
  - The body is the one a rolling ball defines. At the exact fit the support has no width left, and the two blend faces (or a blend face and the face across) meet tangent along one edge.
  - The work is topological only: no new geometry, and the kept edge's curve is already exact.
  - It runs only after a collapse, so calls that built before do the same work (below).
- Against:
  - The coincidence test uses the reach (4·tol plus the bound). A support a hair wider than the reach is still refused as `blend_trim`, not built as a sliver. That is correct, but the boundary sits at the tolerance.
  - The merged edge's pcurves are refitted on the faces beside it, which a near-coincident pair would not need.
- Alternatives: cadrs builds a fillet as a tool body subtracted by a Boolean (60 §cadrs). That handles consumption generally, but at the exact fit the Boolean meets a tangent coincidence, its hardest case. The pin refuses blends that take a whole face at an angle (`refuse_face_consuming_blends`, `FacesOutlastTheirBlends`, WR-320) and builds the tangent full round where rails meet (`fillet_geom/p1.rs`). We keep the pin's split between the angled case (still refused, by BL14g, BL16 and the corner paths) and the tangent case, but build the tangent case as a topological merge after the insert, not inside the trace.
- Adversarial check:
  - *Could `consume` remove a face that should stay?* Only a face whose last loop is exactly two coincident edges, each between the same two vertices, is removed. Every closed-form test checks the face count and that the body is a sound solid. No call in t_fillets or bbench that built before changed its body (work units bit-equal, below).
  - *Could a strip with holes be built wrong?* It is refused by name (`blend_consumed`).
  - *Is truth checked independently of the pin?* Yes, by closed forms of volume and area (below); no pin number is copied.

**Sources.** The brep-bench manifest and recipes (truth). The pin as reference: `blend/fillet_executive/p3.rs` (`refuse_face_consuming_blends`, the angled case), `blend/fillet_tangent_rollover.rs` (a consumed strip beside a tangent far rim) and the full round of `blend/fillet_geom/p1.rs`. 60-other-kernels for cadrs's Boolean fallback. BL32 as built for the cause grouping.

**Truth.** `crates/scx-blend/tests/consumed.rs` is new and has 6 tests. Each blend test checks a sound solid, the volume and area in closed form to 1e-9, the face count, and a bit-equal repeat. With d = (10−3π)/(12−3π), the centroid offset of a quarter round's spandrel (Pappus):
- `the_closed_forms_are_the_manifest_values`: all 10 manifest values.
- `a_slab_top_rounded_from_both_sides_is_a_half_cylinder`: block 10×4×6, both top long edges r 2. V = 160+20π, A = 152+24π, 7 faces, no plane left at z = 6, one ridge edge at y = 2.
- `a_hole_rounded_from_both_rims_to_its_waist`: plate 20×20×2 with a hole of r 3, both rims r 1. V = 800−18π−4π(3+d)(1−π/4), A = 960−36π+8π², 8 faces.
- `a_boss_rounded_at_rim_and_root_is_an_s`: plate 40×40×4, boss r 5 high 4, rim and root r 2. V = 6400+100π+(8π/3)(10−3π), A = 3840−40π+20π², 9 faces.
- `an_l_block_inside_corner_rounded_to_its_faces_full_width`: r 7 on the inside corner of a 3-thick L. V = 10(100−49π/4), A = 460+21π/2, 7 faces.
- `an_l_block_inside_corner_chamfered_to_its_faces_full_width`: equal 7. V = 755, A = 411+70√2, 7 faces.

**Counts.**

| | before (seed b00b8ba1) | after |
|---|---|---|
| bbench fillet (built/refused/wrong) | 27/11/0 | 32/6/0 |
| bbench chamfer | 25/2/0 | 27/0/0 |
| t_fillets (307 calls) | built truth 106, built 14, missed 2, failed 19 | built truth 119, built 14, missed 2, failed 6 |
| PR3 blend replay (240 rows; built/differs/refused/unsupported) | 135/39/4/61 | 137/37/4/61 |

**The PR3 replay's exact-fit rows (81 §60, coordinator's 11-30 addition).**
- To built truth (2): `tangent_rollover.rs::controls_build_exactly#3_2_1` (the foot round r = the flat) and `wr697_end_and_join.rs::a_square_bar_rounded_on_its_four_long_edges_is_a_rod` (80π).
- `blend.rs::a_chamfer_too_large_is_refused_with_the_distance_that_builds#fit`, a chamfer 1−1e-6 on both edges of a 2 mm wall: before, `failed blend_finish`; after, built with volume 2.6e-7 off the closed form. The strip left is 2e-6 wide, inside the reach, so it is consumed as if the chamfer were 1.0. That is the tolerant reading of a face narrower than the tolerance. The row stays `differs`.
- `blend_hollow.rs::a_round_past_an_inside_round_is_refused_as_breaking_through#r30`: before, `failed blend_trim`; after, `differs built_where_the_pin_refuses`. The outer R30 rounds now consume the U's top, and their arcs pass inside the inner R15 rounds (the break-through at R 25.24). This is the room check of row BL40, which scx lacks for every hollow (the 6 rows of 81 §60 class 3). The `blend_trim` that refused it before was an accident of the trim, not a room check. Flagged; BL40 now covers 7 rows.
- Still `failed blend_trim` (2): `#asked` (chamfer 1.5) and `a_round_larger_than_its_faces_is_refused_with_the_size_that_fits`. Both ask more than fits; they are BL42's refusals that name the fit.

bbench gains one more case than the 5 asked in each group: fillet rib-end-rounded-a-hair-under-half-its-width and chamfer block-ridge, both `blend_finish` before, also consume a strip. All 13 t_fillets calls that moved are failed (`blend_trim`) → built truth; no other call changed. The count files are re-blessed.

**Work on existing paths.** Over t_fillets, the 122 calls that built before and after charge bit-equal budget work (sum 165620 units both). The added code on a call without a collapse is one distance between two vertex points per `reend` that passed the reach check; `consume` returns at once. t_fillets, timed on one machine, ran 104.9 s before and 88.1 s after: the 13 calls that used to fail are now built, and the rest is noise.

**Open.**
- t_fillets still fails 4 `blend_trim` calls the pin builds: 2893-chamfer-two-distances-elliptical-rim, cov-fillet-exact-cone-cylinder-sharing-a-ball-r1, cov-fillet-exact-oblique-plane-cylinder-rim-r2 and cov-junction-tee-offset-round. These are not a strip consumed (the trimmed edge does not collapse); their cause is a separate row.
- A consumed face whose remaining loop is more than two edges (three rounds meeting at one ridge point) is left as is; no case in the corpora has it.
- `blend_consumed` has no test: no case in the corpora or the replay reaches a consumed strip with a hole in it.
- BL40 (room check for hollows) now also owns the U shell's R30, which this change moves from an accidental `blend_trim` to a built body with an opening.

## BL40 as built (11-30): the room check for thin walls

**Truth of the six PR3 rows** (`blend_hollow.rs`; bodies rebuilt in `crates/scx-blend/tests/hollow.rs`; each built body checked with `scx_check::faces_cross` and judged by closed forms, never by the pin's numbers):

| row | scx before | truth | now |
|---|---|---|---|
| `thin_wall#r7` (R7 top round, 2 mm wall) | built | the round face crosses the hollow's ceiling, side wall and both end walls (depth up to 0.10): not a body. Fit `4 + 2 sqrt 2` | refused `blend_breaks_through`, fit 6.828427 |
| `concave_round_too_small#r8_r1` (R8 outside, R1 inside) | built | the R8 face crosses the R1 round and both end walls: not a body. Fit `5 + sqrt 8` (the arc reaching the R1 ball) | refused, fit 7.828427 |
| `an_inside_round_meeting_another_round_is_no_fill` (R7 top + inside + end-roof edge) | built | a valid body: no crossing, contract clean, volume `39552 + A (160 - 14 x - 104)`, `A = (1 - pi/4) 49`, `x = (10 - 3 pi)/(3 (4 - pi))` (two concave rounds mitred at the hollow's corner plus the top round) = 40107.98391, matched to 1e-9 | built truth (kept; the replay now judges it by this volume instead of the pin's refusal) |
| `hollow_running_on#alone` (stepped hollow, R7 alone) | built | 6 crossings: not a body. Fit `3.5 + sqrt 6` (the step's 1.5 mm wall) | refused, fit 5.949490 |
| `curved_face_clear#stepped` (R6.5) | built | 4 crossings: not a body | refused, fit 5.949490 |
| `curved_face_clear#blind_hole` (R6.5, blind hole in the ceiling) | built | 4 crossings: not a body | refused, fit 5.949490 |
| (BL33's row) `a_round_past_an_inside_round#r30` (U shell, R30 outer rounds over R15 inside rounds) | refused by `blend_trim` by accident; built with an opening once BL33 lands | the R30 arc dips inside the R15 rounds: not a body | refused `blend_breaks_through` (checked with BL33 merged) |

The pin refuses the meeting row by policy (an inside round counts as fill only where it ends alone, `fillet_executive/p3.rs` `NoRoomReason::BreaksThrough`); the body is well defined, so truth over pin keeps it built.

**Built.** `crates/scx-blend/src/room.rs` (new): after each pass's draft, inside `insert::once` (the one call site), each new face (blend faces and setback fill faces) is boxed against the body's box tree; faces sharing a vertex with it are skipped (supports, end faces, neighbouring blends, fill sides: they meet it by construction; a section cutting a neighbour is BL28's); the pairs left go to `scx_check::faces_cross_pairs` (new, `scx-check/src/findings.rs`, a pair-restricted entry to the certified `CF3/CF4` crossing test; `cross::run` now calls `run_pairs`). A proved crossing is `InsertError::BreaksThrough(Box<BreaksThrough>)`, kind Refused, name `blend_breaks_through`, carrying `by()` (`Breaker::Round { edge, ask }` or `Breaker::Fill { vertex }`), `at()` (witness), `depth()` and `fit()`. The fit is closed form for a constant circular round between planes on a cylinder face: obstacles parallel to the spine are points (line edges of crossed planes) or discs (cylinders with the cavity inside, e.g. a concave round), each a quadratic in `r` (module docs); any other crossed face gives `None`. Chamfers get the same check with fit `None`. Shared-file edits: `insert.rs` (one variant with its kind/name/Display arms; `once` calls `room` on its Ok result), `lib.rs` (`mod room`, `pub use room::{Breaker, BreaksThrough}`), `scx-blend/Cargo.toml` (scx-check moved from dev-deps to deps; layers allow it), `scx-check` (`faces_cross_pairs`), and the replay's meeting row.

**Decision: check the result, not the section (proposed ruling).**
- For: the criterion is the definition of failure (a self-crossing body), certified by the existing crossing test; it judges rounds of one pass together for free (the R7 pair and the meeting row build, R8/R1 is refused) with no fill-policy rules; it covers chamfers, fills and any surface kinds; it costs only box queries where nothing is near.
- Against: it runs after the draft is built (wasted work on a refusal); a crossing the test leaves undecided builds as before; a void wholly inside the region a round takes (no face crossed) is not seen; the fit is closed form only for planar circular rounds.
- Alternatives: the pin's section test (centre-to-obstacle distance against the radius, plus policy about which neighbouring rounds count as fill) gives a fit everywhere it applies but refuses the valid meeting row and needs a rule per neighbour kind; a full `scx_check::check` after every blend costs every pair of the body. Sources: the pin's `blend_hollow.rs` and `p3.rs` (reference), Hoschek-Lasser ch. 14 and Várady et al. on rolling-ball blends (the ball's global interference with the rest of the boundary is a separate test from the local construction), Parasolid's public blending docs (blend faults reported by kind, not built).
- Adversarial check: could the check refuse a valid blend? Only if a new face truly crosses a non-adjacent face, which no valid body has. Could it pass an invalid one? Yes, the undecided and enclosed-void cases above (Open). Could it slow the common path? Counts below.

**Counts.**

| | before (6cd3f5d1) | after |
|---|---|---|
| PR3 replay (239) | built 135, refused 4, differs 39, unsupported 61 | built 136, refused 9, differs 33, unsupported 61 (exactly the six lines move; none falls) |
| t_fillets (307 calls) | built truth 106, failed 19 | unchanged (count file has no diff) |
| bbench fillet / chamfer | 27/11/0, 25/2/0 | 27/11/0, 25/2/0 |
| with BL33 merged (`a0749901`) | U shell R30 built with an opening; t_fillets built truth 119, failed 6 | U shell R30 refused `blend_breaks_through`; t_fillets built truth 119, failed 6; replay as above plus R30 |

**Work on existing paths.** Throwaway prints, not committed. Over t_fillets: 123 room checks (one per pass), 86 face pairs sent to the crossing test in all, no refusal; every other check is box queries only. Over the PR3 replay: 221 checks, 104 pairs. t_fillets ran 157.3 s before and 146.8 s after on the main box (noise; 196 s after the BL33 merge, which builds 13 more calls).

**Tests.** `crates/scx-blend/tests/hollow.rs` (7 tests): the walls' controls build with closed-form volumes (R5, R6.8, chamfer 2.5, R7+R7 inside); R7 and R8/R1 refused with fits to 1e-9 of the closed forms; the meeting row built at its closed-form volume; the stepped hollow and blind hole refused at R7 and R6.5 with fit `3.5 + sqrt 6`, built at R5.9; a chamfer of 7 refused with no fit. No test removed.

**Open.** Undecided crossings build as before; a void swallowed whole is not seen; fits for non-planar supports, variable sizes and chamfers; refusing before building the draft (a section pre-test) as a speed-up where refusals are common.

## OF9 as built (11-30): offsets whose topology changes

**Cause per case.** The face-by-face offset (`offset_faces`) builds each face's offset and joins them; where a face's offset meets faces it did not meet before, or vanishes, the join gives `TopologyChanges`. The seven replay cases (PR2, 81 §61) fall in three groups.

- *boss-on-block-shell-in-1.2-closed.* The 2 x 2 boss's opposite side planes, each moved in by 1.2, cross (2 < 2 · 1.2). The winding reading of the moved planes keeps a doubly inverted cell on top of the block's cavity, and `assemble`'s slab test finds a shell partly inside the removal slabs and refuses. The true shell has no cavity in the boss: every point of the boss lies within 1.2 of the boss's boundary.
- *issue865 holed plates, offset whole by -1.5.* The hole (r 1.5, its centre 2.5 from the front wall) grows to r 3, and the front wall moves back to y = 1.5, so the moved hole cuts through the moved wall: the hole opens into a notch. The plate is a prism along z and the intersection of its faces' sides, so every edge is convex. Its extended inward offset is therefore the intersection of the sides moved by the distance, with the caps moved in too. CO13's section reading (`by_section`) read only revolved bodies.
- *slotted-frustum-lens-shell-in-1-closed and frustum-on-ledge-shell-in-{0.5,1,2}-open-end-and-lid.* On the slotted frustum, the z = 10 step face vanishes at t = 1: the moved cone's radius at z = 11 is 5.656, below the moved slot plane at 5.8, so the slot plane meets the cone directly. The body has a concave notch, so it is neither revolved, nor a prism, nor the intersection of its sides. On the ledge, the box's side planes are tangent to the cone and the cylinder along z = 0, so the moved faces meet tangentially and the curved topology changes with them. Both keep the named refusal (Open, **OF15**).

**Built.**

- **A boss the wall reaches through (`thin.rs`, `boss`).** `thin_pins` also certifies a boss of planes: a cap face, at least three side planes square to its axis, each bounded only by the cap, the other sides and one common base plane facing the cap's way below it; every cap corner on the inner side of every side plane (a convex prism); and two opposite sides no further apart than twice the wall. Every point of such a boss lies within the wall of its own side faces, so the shell has no cavity in it. As for OF8's pins, the boss's faces are deleted (`scx_local::delete_faces`), the rest is offset, and the shell is the body less that cavity (`by_boolean`). `shell` now tries `shell_without_pins` when a `TopologyChanges` refusal has no plane reading, as it already did for `Collapses`.
- **A prism offset whole, read in its section (`regions.rs`, `by_prism_section`).** When `by_section` finds no revolved reading and the offset is `Join::Extend` with d < 0, it reads the body as a prism (`prism`). It takes the section regions at mid height and proves the body is the intersection of its sides (`proved_sides`, both differences empty). It intersects the moved sides (`intersect` with the wall) and extrudes the one piece between the caps moved in. Lineage: each wall is the offset of the faces whose sides it lies on (`traced`, which needed `prism_along` to keep each face's side), and each cap is the offset of the caps at its height. Several pieces, or none, keep the refusal.

**Decisions (proposed coordinator rulings).**

1. *The boss as a thin feature, rather than clipping the winding offset to the erosion.* For: exact by a certificate (every boss point within the wall of the boss's sides); reuses OF8's delete, offset and Boolean; the result's faces are the raw offset planes. Against: it covers only convex prism bosses of planes on a plane base. Adversarial check: a clip by the pointwise erosion would also cover the other bosses, but the erosion's boundary is curved (cylinders and spheres about edges and corners), not the extended offset's planes, so it builds a different body from the sharp shell. A boss wider than twice the wall is never taken off (opposite-side test), which `a_boss_wider_than_the_wall_keeps_its_cavity` holds.
2. *The prism section only when the body is proved the intersection of its sides.* For: then every edge is convex, and the extended offset equals the intersection of the moved sides exactly (Rossignac and Requicha). A body with a concave edge fails `proved_sides` and keeps the refusal, so no wrong body. Against: a cost on the refusal path only (one section, one proof). Adversarial check: could two moved sides leave two pieces? Then the extruded body would be correct, but its lineage untested. Kept refused (one piece only).
3. *The curved cases stay refused.* For: no certificate is at hand that the face-by-face offset with the step face dropped is the true offset. Wrong bodies are never acceptable. Against: the pin builds them. A CSG reading of the sides (Shapiro and Vossler's construction of a body as a Boolean expression of its half-spaces) would cover the slotted frustum. It is larger than this row: OF15.

Sources: the pin's `offset/topology` and `thin_features.rs` (reference and lessons); Rossignac and Requicha, "Offsetting operations in solid modelling" (CAGD 1986), on the offset of a convex intersection of half-spaces; Shapiro and Vossler, "Separation for boundary to CSG conversion" (ACM TOG 1993), for the Open route; CO13/CO17 (74 §94, §95) and OF8 above.

**Counts.**

| | before (087c7737, main with CO29 backed out) | after |
|---|---|---|
| offset replay (t_offset_replay) | scx truth 55, refused 4, unsupported 15 | truth 58, refused 4, unsupported 12 (re-blessed; exactly the boss and the two issue865 lines move) |
| bbench offset (built/refused/wrong) | 42/18/2 | 42/18/2 |
| bbench shell | 47/4/0 | 47/4/0 (every landing as before, line by line) |

The brief's 42/20/0 and 48/3/0 were not this tree's counts. On 087c7737 shell/dumbbell-neck-filled refuses `Round/BreaksThrough`, and so does `offset_shell::a_dumbbell_whose_neck_the_wall_fills`, with and without this work. Offset's two "wrong" are slant-cut-cylinder grown by 1.5 and 2: the volume is right, the area is off.

**Work on existing paths.** No success path changes: every new call is reached only after `offset_faces` refused. Throwaway prints, not committed. Over the offset replay (108 cases): `shell_without_pins` 11 times from the new `TopologyChanges` branch (and 4 from OF8's), `boss` 114 times (one per face those 15 scan, early exits on non-planes), `by_prism_section` 7 times. Over bbench offset and shell (114 cases): `by_prism_section` 3 times (on cases refused before and after), `boss` and the new branch never. `prism_along` now also keeps each face's side (one push per face) for lineage.

**Tests.** `crates/scx-offset/tests/offset_reshaped.rs` (new). Each built case checks the closed-form volume to 1e-9 relative, the checker's `Solid`, and equal record bytes on a second run.
- `a_boss_the_wall_reaches_through_stays_solid`: 6000 + 12 − 27.6 · 17.6 · 7.6.
- `a_boss_wider_than_the_wall_keeps_its_cavity`: the 3 x 3 boss, 6000 + 27 − 27.6 · 17.6 · 7.6 − 0.6² · 3.
- `a_hole_offset_through_the_plates_front_opens_a_notch`: (27 · 17 − (9π − s)) · 3 with s = 9 acos(1/3) − √8; every face has an origin.
- `a_second_hole_offset_whole_stays_a_hole`: less π · 2.5² · 3.
- `curved_topology_changes_stay_refused`: the slotted frustum and the ledge at t = 1 refuse `TopologyChanges` by name.

No test was removed or weakened.

**Checks.** fmt clean; `clippy -p scx-offset --all-targets -D warnings` clean; nextest on offset_reshaped, offset_shell, offset_thin, offset_section, offset_topology: "60 tests run: 59 passed, 1 failed" (the dumbbell, failing before this work too); `xtask lint`: "lint: passed"; difftest t_offset_replay: "1 passed; 0 failed".

**Open.**
- **OF15** (new): the slotted frustum at t = 1 (a vanishing face on a body with a concave notch) and the ledge frustum at 0.5, 1 and 2 (planes tangent to the cone and the cylinder). Both keep `TopologyChanges`. A CSG-of-sides reading, or a vanishing-face event in the join, would build them.
- OF13 is narrowed: convex prism bosses of planes on a plane base are built here. Cones, non-convex bosses, and bosses on curved or open bases remain.
- `a_dumbbell_whose_neck_the_wall_fills` fails on 087c7737 (see Counts) and passes after the merge of main; it is not touched here. After that merge: fmt and clippy clean, nextest offset_reshaped, offset_shell, offset_thin "49 tests run: 49 passed".
## BL35 fix as built (11-30): a run-out crossing past the side edge's far end

**Regression.** Five `t_blend_replay` rows from the pin's `round_end_past_side_edge.rs` fell from `unsupported BL10` to `failed blend_trim` after BL35 merged: `a_round_past_its_side_edge_end_is_cut_by_the_end_face#r2.5`, `#r3`, `#r4`, `#r6` and `a_round_past_an_oblique_end_face_is_cut_by_its_plane#r3`. Before BL35 (gate at 8d759810) the count file has all five as `unsupported BL10:_blend_corner_End(RunsOut)`; BL35 (6197c0bd) is the only blend change since, and its `classify` arm is what now routes them to `Built`.

**Cause.** The block is a step: the round's end face is the riser, whose side edge on the front face is only 2 long. For `r > 2` the front rail crosses that edge's line below its far end (at `y = 12 − r`, under the lower part). `runout::crossing` meant to refuse a crossing off the edge by inverting the point onto the edge's curve within its interval, but an inversion's foot outside the interval is the curve's own foot, not moved to the interval's end (scx-curve's `Inversion::Outside`, CU4). On a line that distance is 0, so every off-edge crossing passed, the end was cut there, and Insert could not re-end the riser's side edge to a point off it (`blend_trim`).

**Fix.** `crossing` reads the inversion's side. A foot inside the interval is measured as before. For a foot outside it, the nearer of the edge's two end points (by distance, since a periodic curve's parameter wraps) says which way the crossing lies: past the far end (the end that is not `v`), the crossing is measured from that end, so these five are refused by name as `GeomError::RunOut` (`geom_run_out`, Unsupported; building them is row BL35s's spoke, which needs a face of its own across the lower part). Past `v` itself it keeps the foot's own distance, as BL35 built it: there the end face runs on over the round's run-out, which is how the boss-bottom-arc case (BL35's own test, t_fillets 1262) builds to its closed form. BL35's as-built text says a crossing past `v` (its case B) is refused; in fact it builds, and its truth tests hold. The rule now is to refuse only past the far end. A first try that compared parameters instead of distances lost t_fillets 556 and 4702 (circle edges, wrapped parameter); the distance rule keeps them.

- For: the measured distance is never less than the true one, so no end is trimmed to a point off the edge; the five rows are refused by name instead of failing in Insert; BL35's built cases are untouched.
- Against: a foot outside the interval on a curved edge is measured from an end point, which can overstate the distance and refuse a crossing that does lie on the edge (none seen).
- Adversarial check: could a crossing past `v` build a wrong body? BL35's boss test checks the Pappus closed form to 1e-7 and the full check at Import scope for three radii, and every t_fillets and replay call that builds is graded on its truth (below).

**Results.** `t_blend_replay` (re-blessed; it had not been blessed since BL35): built truth 138 → 144, unsupported 60 → 54, failed 17 → 17, none worse. The five rows go `unsupported BL10` → `unsupported geom_run_out`. Six rows BL35 builds now show as built truth: `neighbouring_unequal_chamfers_build_in_either_history_order#s{0.5,1,2}_fa1_fd1_rev1`, `issue_2845_stepped_wall.rs::both_rounds_that_fit_build_their_closed_form#r{2.5,3}` and `wr697_end_and_join.rs::a_mixed_convexity_end_on_a_sloped_wall_has_its_closed_form`. `t_fillets`: unchanged against its count file (125 built truth), passes. `cargo nextest run -p scx-blend -p scx-offset`: 348 passed, 2 skipped.

**Work.** Only when the inversion's foot falls outside the interval: two curve evaluations, once per run-out rail. No other path changes.

## BL36 as built (11-30)

BL36 takes the `t_fillets` calls refused as `BL16: blend_unrolled`, grouped by cause, through BL16's `plan_overflow`. On the branch base (51a1f9f4) there were 45 such calls, not the 30 the row names: the 18823 window and slot calls added since put 14 more under `Chain`. This step builds the one group with a certified closed form and refuses the rest by name, as before.

**Groups at the base** (each refused as `blend_unrolled` with its `RollWhy`):

| cause | calls | what they are | outcome |
|---|---|---|---|
| Chain | 23 | 13 `18823-chain-and-wall-window-*` and 2 slot-across-a-groove calls: procedural tangent chains. Also `20421` (two arcs), `cov-…-touching-at-a-point` (NURBS), `every-block-cylinder-…-no-tangent-chain` (an arc chain), and three **closed rims**: `190-fillet-disc-rim-past-its-2mm-wall`, `every-hole-top-rim-r12-past-plate-bottom` and `2893-chamfer-two-distances-past-the-bottom` | **the two round rims are built and meet their truth**. The chamfer rim now names `Section`. The other 20 are still `Chain`: they need curved or several-edge strips, or a procedural roll |
| Partway | 7 | rails leaving partway (`Overflow::Leaves`) | unchanged (BL16 Open 1) |
| Section | 6 | chamfers that overflow (now 7, with 2893) | unchanged (BL16 Open 6) |
| NotStrip | 4 | `324-…over-hole` ×2 and `12342-…r5` ×2: the face rolled off has more than four edges | unchanged |
| NotLine | 3 | rims of arcs (`851` ×2, `1080-…r4`) | unchanged |
| Blocked | 2 | both rails off (`4782`, `5158`) | unchanged |

**Built: a closed circular rim rolled off its band** (`overflow.rs`, `At::rim`). The overflow is an `Overflow::Off` chain of one closed circle edge E between a plane P and a coaxial cylinder band B with the same radius. The band is bounded by E, a far rim E2 (a coaxial circle of the same radius) and at most one seam line. The round rolls off B onto the plane Q across E2, and Q must be square to the axis.
- **Geometry.** The strip's closed forms are evaluated in the meridian at E's middle: the lift `αn0 + βn1`, the feet, and the crossing `B ± w√(r² − h²)` on the ball's arc between the feet. The results are then swept about the axis. Rail 0 is the circle on P through the kept foot, and rail 1 is the circle on Q through the crossing. Both use E's frame and sense, so the spine parameter matches.
- **Definition kept.** `Blend::new` takes the supports (P, then B), with pcurves of the rail circles on the continued faces. Its `exact()` must be a torus whose axis, major radius and minor radius match the construction; otherwise the call is `NotExact`. `MadeFace::blend` is therefore the definition the face really is.
- **Seam.** The seam is the ball's arc at E's vertex, from rail 0 to rail 1. It is the same rib at both `FaceEnd::Join` ends, as for an ordinary closed rim.
- **Topology.** B is consumed, and so are its seam and E2 (the roll's `sides` and `far`). E2's use on Q is replaced by rail 1. There are no end faces and no re-ends. `Roll`'s `sides`, `far_ends`, `trims` and `ends` became `Vec`s so that a band can carry none (a private change).
- **Room check.** Every other edge of the body must stay out of the `(ρ, z)` box the roll changes: the open annulus between the least and greatest of E's radius and the two rails' radii, within the closed slab between P and Q.
  - A line is clipped to the slab. Its least ρ is at the clamped foot, because the radial offset is linear along the line.
  - A coaxial circle is compared by its radius and height.
  - Any other curve is refused as `NotLine`.
  - A blocked roll is `Blocked { face: Q }`.

**Decisions** (proposed coordinator rulings):
1. **Largest group first means the rims inside `Chain`, not all of `Chain`.**
   - For: of the 23 `Chain` calls, only the three closed rims have a closed form that this construction certifies. The other 20 are procedural tangent chains (15), NURBS (1) or several-edge arc chains (4). Those need a general roll, which belongs with BL7n and BL25. The brief allows refusing by name.
   - Against: 20 of the largest group are still refused.
   - Adversarial check: could a chain of line edges in the window cases go through the strip construction edge by edge? No. Their chains run tangent into r1 rounds and grooves (procedural faces), and they have no truth to certify against (`pin built [-]`).
2. **Sweep the meridian's closed forms rather than intersecting the torus with Q.**
   - For: it reuses BL16's certified formulas, needs no marching, and the circle's radius and height are exact. The torus test on `exact()` checks the result independently.
   - Against: it requires Q to be square to the axis. A tilted Q crosses the torus in a quartic curve and is refused (`NotPlane { Q }`).
3. **Check room against the whole body's edges, not only the changed faces.**
   - For: the changed region is a solid of revolution, so a simple box in `(ρ, z)` covers it. The scan runs only on the roll path.
   - Against: it is conservative. A non-coaxial circle anywhere in the body is refused (`NotLine`), even when it is far away from the roll.
   - Adversarial check: a second hole inside the region (the test) is refused, not built.
4. **Chamfer rims (2893) stay refused (`Section`).** The section is a chord, and the round would be a cone. The construction carries over, but the chamfer's feet (distances or an angle measured along each face) need their own derivation. That is Open (BL36b).

**Tests** (`crates/scx-blend/tests/overflow.rs`, 3 new; each built body passes `scx_check::check` as a `Solid` and its contract, and volumes are compared with closed forms to 1e-9):
- `a_disc_rim_round_past_its_wall_rolls_onto_the_bottom`: a disc R13 × 2 whose top rim is rounded r2.5.
  - Volume: `338π − π∫(169 − ρ²)dz`. The integral is written exactly in `c = cos t`.
  - 3 faces. The torus is (10.5, 2.5). The bottom rim is at `10.5 + √6`.
- `a_hole_rim_round_past_the_plate_trims_the_bottom`: a 40 × 40 × 10 plate with a hole R5, its top rim rounded r12.
  - Volume: `16000 − 250π − π(4080 − 1720/3 − 34S)`, with `S = 36π − √140 − 72 asin(1/6)`.
  - 7 faces. The bottom hole is at `17 − √140`.
- `a_rim_roll_blocked_by_another_edge_is_refused_by_name`: a second hole inside the region gives `blend_unrolled` (Unsupported).

No test was removed or weakened.

**Counts** (`t_fillets`, 307 calls; blessed):

| | base 51a1f9f4 | BL36 |
|---|---|---|
| built truth | 125 | 127 |
| unsupported | 129 | 127 |
| `blend_unrolled` | 45 (Chain 23, Partway 7, Section 6, NotStrip 4, NotLine 3, Blocked 2) | 43 (Chain 20, Partway 7, Section 7, NotStrip 4, NotLine 3, Blocked 2) |

- No call lands worse.
- The 304 other rows are identical, including each call's work (`w=`).
- `t_blend_replay` is unchanged by BL36. It fails at the base and on this branch, with the same five `round_end_past_side_edge` rows falling to `differs failed blend_trim`: `#r3` (oblique end face), and `#r2.5`, `#r3`, `#r4` and `#r6` (side-edge end). These are BL39's trim area. `blend_replay_count.txt` was not re-blessed, because that would record those falls.

**Added work.**
- **Existing paths: none.** Each of the 304 other `t_fillets` calls spends the same budget (`w=`) as at the base. The only added test on an existing path is one comparison of a closed one-edge chain before the `Chain` refusal.
- **The new rolls:** w=14 (disc) and w=18 (hole) budget units.
- **`t_fillets` wall time**, both runs back to back in one server lane: 61.36 s at the base and 61.28 s on BL36.

**Checks.** fmt; clippy `-p scx-blend --all-targets -D warnings` clean; nextest `scx-blend --test overflow` 7/7 and `--test hollow` 7/7 (BL40's `blend_breaks_through` stays clean); nextest `scx-offset` 135 passed, 1 skipped; difftest `t_offset_replay` ok; `t_fillets` ok (blessed, 67.5 s); brep-bench `--no-pin fillet chamfer`: fillet 32/6/0, chamfer 27/0/0 (built/refused/wrong), as at the base.

**Sources.**
- BL16 as built (this document) for the strip's closed forms.
- Vida, Martin and Várady's blending survey and Hoschek and Lasser's blending chapter, for a round continued across a neighbour, keeping its section (the rolling ball's torus about an axis).
- The pin's `fillet_cliff_overflow`, as reference only. No pin numbers are used: the truths are the cases' and the tests' own closed forms.

**Open.**
1. Chamfer rims (2893, `Section`): the cone frustum. Proposed as row BL36b.
2. The remaining groups, unchanged: `Partway` (BL16 Open 1); `Section` on strips (BL16 Open 6); `NotStrip` (a face rolled off with holes or more edges); `NotLine` (arc rims); `Blocked` (both rails off).
3. The 20 remaining `Chain` calls: procedural tangent chains and arc chains (BL7n, BL25).
4. A Q tilted against the rim's axis (a quartic crossing).

## OF14 and OF14a as built (11-30)

**Diagnosis (OF14).** Per-face closed forms of the slant-cut cylinder (radius 3, cut at 45 degrees)
grown by d with `Join::Round` isolate the fault. Side 314.159, bottom 9 pi, slant top
9 pi sqrt 2 and torus 2 pi d (3 pi / 2 + d) agree with the built faces; only the blend face (face 12) is off: 122.879 built against
97.142 at d = 2. The volume is exact, since a fold cancels in the boundary integral and the
area counts it twice. A sign map of `Su x Sv` shows the u-parametrization reversing within
about +-0.58 rad of u = 0 (the ellipse's major end) for every v. d = 1 is sound; the fold
appears between d = 1 and d = 1.5. Before mr1i-sq (c0744c1f) mass refused the procedural
offset face with `NoBox`, which hid the fault.

**Built (OF14a).** `OffsetError::Fold { face, at }` (name `offset_blend_fold`, kind
`Unsupported`: the blend cannot yet build the face injective, BL44). After `scx_blend::blend`
in `Join::Round`, `fold` checks every made face whose surface is procedural or NURBS: it samples
the face's uv box on 64 x 5 points and compares the unit normal (`Su x Sv`) of each sample with
its previous neighbours along u and v. A sound face's normal turns smoothly however far it goes
round the ellipse; a fold reverses it across the line where `Su x Sv` vanishes, so a step with a
negative dot finds it (a fold has two such edges). `at` is the first sample after the edge, in
the face's uv. Faces of analytic kinds (plain rounds) are skipped.

**Decision (proposed ruling).** Neighbour test, not a sign against the ball-to-foot direction.
For: needs no spine parameter mapping (the net's u is not the spine's t) and no station
solve, so it adds no blend work; the 64-sample step is 0.1 rad, 5 samples inside a 0.58 rad
strip. Against: a legitimate normal turn of over 90 degrees within one step reads as a fold
(a false refusal, never a wrong body), and a fold narrower than a step (and not reaching a
sample) is missed. Adversary: the closed-form check on the bench cases and d = 1 and 0.5 builds
pass; BL44 replaces this by building the stations injective.

**Counts.** bbench offset group (scx built/refused/wrong): main 7afe1160 46/14/2, now 46/16/0
(the two cases refuse `Fold`). The brief's 42/18/2 predates CO22. Offset replay and t_offset
see no change from the gate (their results in the checks below). Time: the gate costs 88 us on
d = 1 and 0.5 (two made faces), 14 us on a refusing case, against seconds for a round; the
whole group ran 82 s on main and 66 s now (noise: shared host). No change on non-round joins:
`fold` runs only after `scx_blend::blend` in `Join::Round`.

**Tests.** Added `a_blend_face_that_folds_is_refused_by_name` in `offset_round_curved.rs`
(d = 2 refuses `Fold`; d = 1 rounds to its Steiner volume). No test removed or weakened.

**Open.** BL44 (build the stations injective); `Join::Reblend` (OF6) blends are not checked;
fillets may fold the same way.
## BL39 as built (11-30): rounds mitred at near-straight turns

**Rows.** 14 PR3 replay rows from the pin's `blend.rs`: `blends_join_at_a_near_straight_corner_only_within_the_vertex_check#k{0.001,0.00114,0.00115}_concave_round`, `#k0.00115_convex_round` (`failed blend_trim`); `blends_turn_round_a_corner_a_ten_thousandth_of_a_degree_off_straight#k0.00001_{concave,convex}_round` (`failed blend_corner_solve`) and `#k{0.00005,0.0001,0.0002,0.0003}_{concave,convex}_round` (`failed blend_trim`).

**Cause.** Every one is a `CornerKind::Turn` and goes to `corner::mitre`, which places the mitre where the two rounds' axes meet. `meet` solved the normal equations of the least-squares point by Cramer's rule; for two lines their determinant is `2 sin² θ`, so the solve squares the turn's conditioning. At 1e-5° (`sin θ ≈ 1.7e-7`) the determinant is below the `1e-12` floor and the solve returns `AxesApart{inf}` (`blend_corner_solve`). At the larger kinks it returns a point that is right across the axes but millimetres off along them; the rails are then trimmed to a plane far from the corner and `Insert::reend` finds no vertex of the upright edge within reach (`blend_trim`). Chamfers were never affected: they use `chord_mitre`, which does not solve for a meet.

**Fix.** `meet_two` (corner.rs) first moves each axis origin to its foot of the corner vertex, so the solve works on the short vector `w` between the two feet rather than on origins that can be far down the axes. The closest points then follow in closed form, `c = za × zb`, `ta = ((w × zb) · c)/|c|²`, `tb = ((w × za) · c)/|c|²` (Ericson, *Real-Time Collision Detection* §5.1.8; Eberly, *Distance Between Two Lines*, Geometric Tools), whose error is of order the rounding over `sin θ`, not over `sin² θ` (Higham, *Accuracy and Stability of Numerical Algorithms* §20.4 on normal equations squaring the condition number). It also returns a bound on how far along the axes the meet may stand from the exact one, `drift = (gap + 8 ε · scale)/sin θ`. `mitre` refuses when `drift` exceeds the model's reach, as `CornerError::NearStraight`, mapped to `InsertError::NearStraight` (`blend_near_straight`, Refused). `ball` still uses `meet` (three or more lines, not near-parallel in any row seen).

- For: the meet is exact to rounding over the sine, so every row the pin builds is built to its closed form; where the bound cannot be certified the call is refused by name instead of trimming rails to a wrong plane.
- Against: the drift bound is conservative (a factor of 8 on the rounding), so a far-from-origin model at a turn near 1e-5° may be refused where the actual meet would have been close enough.
- Adversarial check: could a built mitre be wrong yet pass? `tests/near_straight.rs` builds kinks from 3e-7° to 1e-2°, convex and concave, rounds and chamfers, and checks the removed volume against its closed form `90a ± 2m tan(kink/2)` to 1e-11 relative, each rib vertex against `v + r(na+nb)/(1+na·nb)` and each side vertex against `v − (0,0,r)`, the full contract check, and that no faces cross (the only undecided pairs allowed are adjacent rounds sharing their mitre edge, nearly tangent along it at 1e-5°). BL40's `blend_breaks_through` room check runs on all of them unchanged.

**Results.** `t_blend_replay` re-blessed: the 14 rows go to `built truth`, none falls (built truth 144 → 158, failed 17 → 3; after merging main, whose BL36 also builds `the_disc_round_is_on_the_continued_wall`, 159). `t_fillets` unchanged (125 built truth before the merge, 127 on merged main; count file has no diff). bbench fillet 32/6/0, chamfer 27/0/0 (unchanged).

**Work.** `meet_two` replaces `meet` one for one at the same call site in `mitre` (a cross product, two triple products and two foot projections instead of a 3×3 normal-equation build and solve), so no call is added: throwaway prints count 51 mitre calls over the PR3 replay and 34 over t_fillets, 0 refused `blend_near_straight` in either. No other path changes.

**Tests.** `crates/scx-blend/tests/near_straight.rs` (new, 2 tests): `rounds_and_chamfers_mitre_at_near_straight_turns` (above) and `a_turn_too_near_straight_to_place_is_refused_by_name` (the corner moved 1e5 mm out: a 1e-5° turn is refused `blend_near_straight`, Refused, with its sine and a drift above the reach; a 1e-3° turn there builds).

**Open.** `ball` keeps the normal-equation `meet`; it would want the same treatment if a near-straight three-way corner shows up.

## BL37 as built (11-30): pin parity in `plan_trace`

**Task.** The 27 `t_fillets` calls the pin builds and scx refused in `plan_trace` (13 `trace_rail`, 7 `trace_undecided`, 4 `trace_knife_edge`, one each `trace_stalled`, `trace_station`, `trace_procedural`), grouped by cause, each group either built to its truth or refused by name.

**Groups, by cause** (from the harness, which now prints each trace cause's text beside its name):

| Group | Calls | Cause found | Outcome |
|---|---|---|---|
| Rail across a knot line | 7 (`trace_rail`) | Rim rounds of lofts and a bent tube (`15858-*` ×6, `1213-round-end-circle-of-bent-tube`): the rail has to cross interior knot lines of its NURBS support, and the march refuses every crossing by design (BL8n decision 3). Five show as `rail_order` over `[t, t]`: the first knot's contraction probe (`PROBE` about `t`) meets a knot line, so `RailKnot::rate` is infinite, the step rule gives 0 and the zero-length span is refused as out of order. Two show as `rail_knot_line` at the first knot. | Open (BL45). Refused, but five under a misleading name (see Bugs). |
| Faces turning tangent at an end | 6 (`trace_rail`) | `16654-*` ×2, `cov-junction-tee-equal-round`, `report-fillet-edge-tangent-at-one-end-into-cylinder`, `report-peg-front-round*-then-concave-round*` ×2: the edge's faces turn tangent at one end vertex, so the round fades to zero width there and the rails' system turns singular; the march fails (`rail_no_box`, `rail_no_series`) within 1e-7 to 5e-5 of the end. | Open (BL46): needs a certified fade-out end. Refused by name. |
| Rail meets a smooth seam onto a NURBS round | 7 (`trace_undecided`) | `11991-*` ×2, `1207-fillet-bar-top-edge-after-boss-arc-round*` ×3 (one the pin refuses), `every-block-cylinder-crease-top-edge-after-arc-round-r1`, `report-peg-concave-round*-then-front-round*` ×2: the rail reaches a G1 boundary edge between its face and an earlier round. Every one fails at the proof step of `leave::patch::root` (Krawczyk over `x_j(t) - S(a, b)`): the rail's tangent lies in the round's tangent plane there, so the three columns are coplanar (a double root). The ball does not leave there; it rolls on onto the round. | Open (BL47): a roll-on across the seam, the overflow's ground (BL36), not an exit. Refused by name. |
| Knife edge | 4 (`trace_knife_edge`) | A cusp (faces folding back tangent) was refused before any station. | **Built**, all 4 meet their closed-form truth. |
| Stalled, station, procedural | 3 | `14283-chamfer-tangent-bore-edges` stalls at `t = 52.47` (step 5e-5); `851-fillet-top-front-then-upright` has no Newton root at `t = 1.5702`; `cov-fillet-g2-mixed-corner` meets a procedural face. | Not investigated (token budget). Refused by name. |

**What was built.** `chain::decide_sides` now returns, at a cusp, the faces' curvature gap across the edge (the lesser of the two second-order parts it already computed) in place of a bare flag. `trace::run` seats the ball in the cusp from it (`trace::in_cusp`): the faces part by `gap s^2 / 2` at a distance `s` back from the edge, so a ball of radius `r` touches both where `s = sqrt(4 r / gap)`; that is the seed, and the station is solved from it as at any other edge. The sizes a cusp defines are a circular round of radius `r` and an equal chamfer `d`, cut along the chord of the ball of radius `d` that fits there. Every other size or section (distances, distance and angle, chord width, a law, conic and smooth sections) is still refused as `trace_knife_edge`. A cusp chamfer skips the held-setback path (`Size::held`), since there is no wedge to measure setbacks along.

**Decision (proposed ruling): what an equal chamfer means in a cusp.**
- *For* the chord of the ball of radius `d`: it is the only reading the corpus's closed forms state (all three `851-chamfer-knife-edge-tip-*` truths derive their volume this way). It is continuous with the wedge rule (`r = d tan(theta/2)`) only in the sense that both cut where a ball fits. It needs no new machinery.
- *Against*: in a wedge, `d` is a setback along the faces. Read that way in a cusp, the feet would sit `d` back and the chord would be nearly zero width (the faces part by `gap d^2 / 2`), which is useless as a chamfer.
- *Adversarial check*: could a caller expect setbacks? Equal setbacks `d` in a cusp would cut almost nothing, and no source defines them. Distances and distance-and-angle chamfers stay refused, so a wrong body is never built.

The seed is a second-order estimate, exact for a plane tangent to a circle (`sqrt((R + r)^2 - (R - r)^2) = sqrt(4 R r)`). Elsewhere Newton corrects it. A seed that fails to converge is refused as `trace_station`, never built.

**Sources.** The corpus's closed forms (truth); the pin as reference only (it builds these cases; its seed was not read or copied). The seat is derived here from the faces' second-order separation and checked against the plane-tangent-to-circle closed form. The seam group's diagnosis is the known behaviour of Krawczyk's test at a double root (singular Jacobian).

**Counts.** t_fillets, re-blessed: built truth 125 → 129, unsupported 129 → 125, every other category unchanged. The only calls that moved are the four knife edges (unsupported → built truth); no call got worse. The work units for the new calls are 187 (each chamfer) and 47 (the fillet).

**Work on existing paths.** None added. A non-cusp edge takes the same path as before: `decide_sides` returns `None` where it returned `false`, and the trace adds one `Option` match and one `is_none` test. A cusp computes one `min` and one `sqrt`. t_fillets wall time, base (69f55052's scx-blend) and new binaries alternated back to back in one lane: base 100.9 / 84.4 s, new 97.4 / 101.6 s; the spread within one binary (16 s) is wider than any difference, and the only new cost is the four knife-edge calls now built. Checks: scx-blend + scx-offset nextest 348 passed (incl. `blend_breaks_through`); t_offset_replay passes; t_blend_replay fails only the five known `round_end_past_side_edge` rows (BL39); brep-bench fillet 32/6/0, chamfer 27/0/0.

**Tests.** New: `trace::tests::a_cusp_seats_its_ball_where_the_faces_part_by_its_diameter` (the `sqrt(4 R r)` seat, the equal chamfer's ball, and refusal of a chord width, a chord round, a circular chamfer and a zero gap). Truth: the four 851 knife-edge calls in t_fillets against their analytic volumes. Changed: the t_fillets harness prints a trace cause's text after its name in its outcome detail (the count file's categories are unchanged by it). None removed or weakened.

**Bugs found.** A zero-length step is refused as `rail_order` ("ends not increasing"). When `RailKnot::rate` is infinite because its probe met a knot line, `Tracer::step` returns 0 and the march asks for a span over `[t, t]`; the true cause is the knot line. Not fixed here, because the right fix is BL45's one-sided knot. Main's `Cargo.lock` is stale: a build adds `scx-step` to a dependency list. Not committed here.

**Open.** BL45: certified knot-line crossing for the rails (spans end on knot lines, knots taken one-sided, the rate probe kept inside the knot's piece); 7 calls. BL46: a certified fade-out where an edge's faces turn tangent at an end; 6 calls. BL47: rolling on across a G1 seam onto a NURBS round, with the overflow (BL36); 7 calls. The stalled, station and procedural calls (3) were not investigated.


## BL44 as built (11-30)

**Cause.** The spine, not Newton's branch. Every station on the folded `offset/slant-cut-cylinder`
round was a correct root (centre on the radius-3 cylinder to rounding, on the offset cut plane
to 1e-15). The spine was the extended edge, the ellipse on the radius-`R + d` cylinder; its
normal planes meet between it and the ball's centre near the major ends, so the centre runs
back as the spine runs on. Differentiating the plane `(P - C(t)) . C'(t) = 0`, the centre's
rate along its path has the sign of `g = |C'|² - (P - C) . C''`. At the major end of the
bench body (R 3, 45 degrees) `P - C = (0, -d, -d (1 + sqrt 2))` and `C'' = (0, -(R + d), -(R + d))`:
`g < 0` for d = 1.5 (23.05 > 20.25) and d = 2 (34.14 > 25), not for d = 1 (13.66 < 16).
(The OF14 note that the closed form predicts no fold left out the spine's z curvature.)
The same holds for fillets: R 5 at 45 degrees with the ball inside folds once
`r (2 + sqrt 2) 5 > 25`, r > 1.46; a concave rim (ball outside) never does.

**Built.** `scx-blend` only (round.rs, runout.rs, trim and rail.rs untouched).
- `Tracer::folds` checks `g > 0` at every rail knot the march makes (its first knot, each
  step's knot and each exit knot): one spine `jet::<2>` and two dot products. Not above
  zero refuses `TraceError::Folds { edge, t }` (`trace_folds`, Unsupported).
- On `Folds`, or a `Stalled` march (where the fold begins the planes turn tangent to the
  centre's path and the step collapses before a knot shows the sign; d = 2.5 and r = 2.5
  stalled this way), a ring edge (a closed chain of one edge) is traced again along
  `centre_spine`: the centre curve, where the supports' offsets by the centre's offsets
  meet, marched once round from the vertex's centre (predictor along `m0 x m1`, corrector
  `centre_on`: feet, offset tangent planes and the plane normal to the step, a 3x3 solve,
  Patrikalakis-Maekawa §5.8.2), parametrized by arc length scaled to the edge's period and
  closed on its first point and tangent (a cubic interpolant, 256 steps a lap). Its normal
  planes are the centre curve's own, so each meets the centre once. Stations are still the
  exact ball in their plane, certified as before, and the fold is checked again along the
  new spine. If the second march fails, the first error stands.
- Open runs (not a ring) that fold keep the `Folds` refusal: the arc-length map would not
  meet the edge's ends at its joins' setbacks. Open.

**Decision (proposed ruling).** Retrace along the centre curve, only after a detected fold.
For: the section is spine-independent, so the spine only orders stations; the centre curve
is the one spine whose planes can never fold against the centre (its own normal planes); the
rolling-ball literature parametrizes by the centre (spine) curve (Choi and Ju 1989; Várady
et al., blends survey), and the pin's edge-spine shape is what failed. Gating on the fold
keeps every non-folding blend on its old path, bit for bit. Against: a second march and a lap
of SSI steps on folding rings (about 2x the trace cost there); the param no longer equals the
edge's, so an open run cannot use it yet. Considered and rejected: the tangent-plane corner
spine (exact for planes, 0.83 off on the cylinder and itself folded at d = 2); refining
stations on the first spine (non-monotone in the fold zone, so the samples are out of order).
Adversary: every grown and filleted case past the fold matches each face's closed form to
1e-7; non-folding t_fillets made no retry (instrumented, side channel: 0 retries).

**Truth (per-face area, closed forms).** Offset of the cut cylinder R 3 (side `2 pi (R+d) H`,
base, cut `pi R² sqrt 2`, base torus Pappus, total Steiner `S + 2Md + 4 pi d²`, round = rest):
slanted round d = 1/1.5/2/2.5 is 42.287701/68.143941/97.141773/129.281198; before,
d = 2 gave 122.879355 (+25.74, the fold) and d = 2.5 refused `Stalled`. Fillets on R 5 at 45
degrees (both rims, truth = the opening: K_r is the cut cylinder of radius 5 - r and mean
height 10 - r (1 + sqrt 2), Steiner again): r = 1 matched before and after; r = 1.5, 2 folded
before (the past-fold test fails at the slanted round's area on 0ffc40ee) and r = 2.5
stalled; all match after. Concave rims r 1 to 2.5 build sound before and after.

**Counts.** t_fillets and t_blend_replay pass before and after. Wall time is load noise on
the shared host (load 45 on 24 cores): t_fillets back to back main / bl44 / main / bl44 read
97 / 142 / 117 / 65 s; t_blend_replay 0.5-1.0 s. The side-channel count is the measure: an
instrumented t_fillets made 0 retries, so the only added work on every non-folding blend is
`Tracer::folds`, one spine `jet::<2>` and two dot products per rail knot, against a
Krawczyk-certified station solve per knot. bbench (brep-bench fd392175, `--no-pin`), after:
offset 50/12/0 and fillet 32/6/0 (built/refused/wrong); all six `slant-cut-cylinder` cases
build, where at 0ffc40ee by-1.5 and by-2 were wrong (dA 5.9e-3, 4.6e-2), by-4 and
past-its-ellipse-curvature refused at Trace, and on main (OF14a) by-1.5 and by-2 refused
`Fold`. The refusals left are the same names as before.

**Tests.** Added `crates/scx-blend/tests/slant_rim.rs` (three tests: convex short of and past
the fold, per-face areas; concave builds) and `crates/scx-offset/tests/slant_cut_round.rs`
(two tests, d = 1 and d = 1.5/2/2.5, per-face areas). Changed on purpose: OF14a's
`a_blend_face_that_folds_is_refused_by_name` became `a_blend_face_past_the_rims_fold_builds_unfolded`
(d = 1, 1.5, 2 round to their Steiner volume, sound, deterministic, through OF14a's gate):
it proved the fold was refused by name; the body no longer folds, so the gate passes. The
gate itself is unchanged and still guards open runs and other blends.

**Open.** Open-run folds (refused `trace_folds`); a non-ring chain of several edges that
folds; whether OF14a's gate can be relaxed once open runs are covered.

## OF12 as built (11-30)

**Built.** The five hostile rows the replay marked `truth=refuse` for a build are checked against their closed forms, independently of the pin, and all five meet them. No scx-offset code changed. The replay's truth table changed (`crates/scx-difftest/tests/diff/t_offset_replay.rs`): a new `Truth::Exact { vol, area, counts, rel }` judges the body's face, edge and vertex counts, volume and boundary area (each at `RelAccuracy` 1e-12 integration) on its own, then the body contract (`scx_check` class `Solid`). The five rows now read `truth=exact scx=truth`; the pin still refuses all five with `Argument`.

| Row | Closed form | Counts (f/e/v) | Volume err | Area err | Solid |
| --- | --- | --- | --- | --- | --- |
| hostile-offset-faces-0 | the input: 6000, area 2200 | 6/12/8 | 0 | 0 | yes |
| hostile-offset-sheet-0 | the input: 6000, area 2200 | 6/12/8 | 0 | 0 | yes |
| hostile-offset-faces-2e6 | top moved out: 600 (10 + t), area 1200 + 100 (10 + t) = 1.2e9, 2.000022e8 | 6/12/8 | 0 | 0 | yes |
| hostile-offset-sheet-2e6 | box of each side + 2t (`Join::Extend`: sharp corners, so not the rounded Steiner polynomial): 6.4000960004400005e19, area 9.60009600022e13 | 6/12/8 | 0 | 0 | yes |
| hostile-shell-2e6 | that box minus the block (two shells): volume 6.40009600044e19, area 9.60009600044e13 | 12/24/16 | 0 | 0 | yes |

The errors are exact to the printed value (relative 0e0 against the closed form evaluated in f64), well inside the 1e-12 (zero) and 1e-9 (2e6) bounds the rows are held to. The brief's "Steiner" is the mitred box here because the replay joins with `Join::Extend`; the rounded join would add the `4/3 pi t^3`, `pi t^2 S/2` and `t^2` edge terms and is covered by the ball and cylinder rows.

**Still refused (unchanged).** `hostile-shell-0` and `hostile-thicken-0` (`Thickness`: a zero wall has no solid), the four nan rows (`Thickness`, `Faces.Face`), `hostile-thicken-2e6` and `hostile-thicken-a-solid` (`NotSheet`: the source is a solid, not the distance).

**Decision (proposed coordinator ruling).** A zero distance in `offset_faces` and `offset_sheet` returns the body unchanged; `shell` and `thicken` at zero keep refusing `Thickness`. An offset of 2e6 mm builds when the result meets its closed form and the body contract; scx has no absolute length cap.
- For: the zero offset has one exact answer, refusing it is the pin's argument check (a C++ failing default); scx tolerances are relative, so scale alone is no reason to refuse; the 2e6 bodies are exact to the closed form and check as `Solid`; a cap would be a constant with no derivation.
- Against: a caller that passes zero by mistake gets a silent no-op; a 2e6 mm offset (2 km) on a 30 mm part is almost surely a unit slip, and downstream tolerances (absolute 1e-6 mm of a consumer) lose meaning at 6e19 mm^3.
- Adversarial check: ran every row's volume, area and counts through an independent closed form (above); a wrong body at 2e6 would show as a volume or area error and none does. Where the answer is not exact the replay would land `differs` and the count gate fails, so a regression to a wrong body cannot pass quietly. The no-op's silent nature is the same as `offset_faces` with an empty ask.
- Open: whether a caller-side sanity cap belongs in the app (a unit-slip warning), not the kernel; the zero rows compare counts, volume and area, not vertex coordinates (a zero move that returned a moved copy of equal area would pass the area test; the offset code returns the input unchanged, which the counts and exact zero errors bear out).

**Counts (work).** No code on any path changed, so no added work. Replay landings, before to after: scx truth 58 to 63, scx differs 5 to 0, scx refused-as-truth 14 (unchanged), pin refused-as-truth 23 to 18 (the five rows are no longer truth-refuse; they land as pin `refused`, now counted as `# pin refused 5`).

**Tests changed.** `t_offset_replay::offset_replay` (the five rows' truth changed from `Refuse` to `Exact`, re-blessed; `judge_exact` added; the `Truth` enum gained `Exact`). No test removed or weakened.

## OF15 as built (11-30)

**Built.** `crates/scx-offset/src/terms.rs` (new): a body with a concave edge whose face-by-face offset changes topology is read as a union of terms of its faces' sides, and shelled as the body less the same union with its closed sides moved by the wall. It runs only after `offset_faces`, the regions route (OF9) and the prism/revolved route have all refused, from the `reshapes` branch of `shell`; a `None` keeps the `TopologyChanges` refusal by name. The slotted frustum at t = 1 builds (its z = 10 step face vanishes: the moved slot wall y = 5.8 leaves the moved cone below the moved step z = 11, so the wall meets the cone). The ledge frustum stays refused at 0.5, 1 and 2.

**How.** Each face's surface bounds a side on its material side: a plane's half-space, or the inside or outside of a cylinder or cone (moving a cone side by w changes its radius by `w sqrt(1 + k^2)`). Concave edges (from `convex_along`, plus `fins`) give pairs of sides; one term per way of dropping one side of each pair (at most 4 pairs, 16 terms), each the intersection of its sides inside a box round the body. A term is kept only when `term − body` is empty, and the reading only when `body − ∪ kept` is empty, so `body = ∪ kept` is proved by the Boolean. The cavity is the kept terms with closed sides moved and open sides dropped (an open side must be in no concave pair and lie on no closed face); the shell is `body − cavity`. Any Boolean failure gives `None`.

**Decisions.**
1. *A union of terms of the faces' sides, not a vanishing-face event in the join.* For: at a convex edge the extended inward offset is the intersection of the moved sides and at a concave one their union, so the moved union is the sharp cavity by definition (Rossignac and Requicha 1986: the shell is the body less its inward offset), and a face that vanishes simply contributes nothing; no event tracking, no new trimming code. The reading is certified by Booleans both ways (Shapiro and Vossler 1993, constructing CSG from a boundary: the representation must be verified, and may need separating half-spaces). Against: up to 2·16 + 3 Booleans on a path that was a refusal, and it covers only plane, cylinder and cone sides. Adversarial check: a body that needs a side no face lies on fails the certificate and keeps its refusal (the ledge, below); each kept term is proved inside the body, so the cavity (its moved subset) is too, and the built case matches its closed form and an independent Boolean of offset primitives.
2. *The ledge stays refused.* Its truth cavity is `[(cyl' ∩ y ≤ 0) ∪ cone' ∪ (|x| ≤ r − t ∩ 0 ≤ y ≤ len ∩ z ≤ −t)] ∩ z ≥ −h + t`, which needs the separator y = 0 (the plane through the tangent rulings), on no face: two points with the same signs against every face side differ in membership, so no expression in the face sides alone exists, and the full-cylinder form overrides the moved box top on y > 0 (a wrong body). For: never a wrong body. Against: the pin builds it. Adversarial check: the certificate rejects it at every t (the test holds it).
3. *Placed last in the fallback chain.* For: no case built before changes (they never reach it). Against: a case another route refuses slowly pays both. Adversarial check: counts below.

**Sources.** Shapiro and Vossler, "Separation for boundary to CSG conversion" (ACM TOG 1993); Rossignac and Requicha, "Offsetting operations in solid modelling" (CAGD 1986); Kim and Wilde's alternating sum of volumes, considered for the ledge and rejected (its convex hulls are not the faces' sides on curved bodies, and it does not supply the missing separator); the pin's offset executive (`step_gaps`, `empty_lens`) as reference only.

**Counts.** `t_offset_replay`: slotted-frustum-lens-shell-in-1-closed `unsupported TopologyChanges` → `truth` (re-blessed for that row only); the three ledge rows keep `unsupported TopologyChanges`; no row falls. bbench (no pin): offset 46/16/0 → 46/16/0, shell 51/0/0 → 51/0/0, the result files byte-identical with and without the new route.

**Work.** Throwaway prints (removed) on the new entry: bbench offset and shell never reach it (0 calls), so cases that built before do no added work. Over `t_offset_replay` it runs 6 times: the slotted frustum built in 11 ms, the three ledge rows refuse after 20–47 ms of certificate Booleans, two other refused rows leave at the first check in 40 µs. `t_offset_replay` wall 21.8 s without the route, 21.4 s with it (noise); bbench offset 60.2 s / 58.8 s, shell 3.0 s / 3.0 s.

**Tests.** `crates/scx-offset/tests/offset_reshaped.rs`: `curved_topology_changes_stay_refused` is replaced on purpose by two tests. `a_slotted_frustum_whose_step_face_vanishes_shells` builds the slotted frustum at t = 1 and 0.1 and holds each to the closed form `core(0) − core(t)` (the moved frustum less the moved slot's circular segments, integrated by Gauss-Legendre in `u² = r(z) − wall`), the checker's `Solid`, equal record bytes on a second run, and to an independent Boolean (the body less the moved cone less the moved slot box) in area and volume to 1e-9. `a_ledge_frustum_tangent_to_its_walls_stays_refused` holds the ledge's `TopologyChanges` at 0.5, 1 and 2 (it held t = 1 only before). The slotted half of the old test proved a refusal that is now a built truth; nothing is weakened.

**Open.** The ledge: build it by adding separating half-spaces where the certificate fails (Shapiro and Vossler's separators; here the plane through the tangent rulings, y = 0), each proved by the same certificate. Sides other than planes, cylinders and cones (spheres, tori) refuse; more than 4 concave edge pairs refuse.
## BL42+BL43 as built (11-30)

**Built.** Sizes too large for the body, and chamfer corners whose mitre point lies outside the corner, are refused by two typed causes that name the size that fits: `InsertError::TooLarge { edge, fits }` (`blend_too_large`) and `InsertError::TooSmall { edge, fits }` (`blend_too_small`), both `ErrorKind::Refused`. No body that built before changes; only the error classification moves.

- **BL43 (corner).** `classify` still routes a facet or mitre corner whose planes do not close to `Unsupported` (row `BL22b`). `refuse_corners` now asks `corner::too_large` first, for those two events only. It scales one chamfer's size at a time (`scaled_size`: a chamfer's setbacks, a radius, a chord width; a law has no one scale and is left as it was), and asks `chord_corner` itself whether the corner then routes to `Built`. It scans down in sixteenths to the first scale that builds, bisects 40 times to the build's edge (the closed form's tests are linear in the scale, so the built scales are an interval), and names the least fit over the corner's chamfers, less four tolerances (at the open bound the mitre's ridge has no length and `CornerSolve` fails). The judge is the router's own predicate, so a fit is named only where the same code builds it.
- **BL42 (trim, finish, rib).** `blend_with` is now a wrapper over the old body (`blend_once`). Only on a `Trim`, `Rib` or `Finish` failure, `refit` scales every ask together (ratios held) and tries the blend: halving up to 3 times for a size too large, doubling up to 8 times for one below 64 tolerances (a larger size is not one too small), then 16 bisections between the last failure and the first build. A fit that builds is `TooLarge` or `TooSmall` with the limiting ask's size (the ask of the largest size) at that scale; for `TooLarge` it is backed off four tolerances where the blend builds at the backed-off size too (the strip within the tolerance of the boundary is consumed, so the bare boundary builds a hair past the true fit, e.g. a 2 mm wall rounded 1.00001). Where nothing builds, or a size is a law, the original defect is answered unchanged. A stop or a spent budget in a trial is answered as it is.

**Decisions (proposed coordinator rulings).**
1. *Detect up front, or map the failure?* For the corner, up front (the router's predicate). For trim/finish/rib, map the failure with a retry search. For: those sites sit deep in the insert, after the faces are made; an up-front test per support (strip widths, tolerance of the crease) would repeat the geometry, and would be a second closed form to keep true. The search can only name a size at which the blend was built. Against: a failure that is a real defect at the asked size but builds smaller is now `Refused` rather than `Defect`, so the defect count of the corpora can fall without the bug going; and the failing path costs extra blends (3 where nothing builds; measured below). Adversarial check: the trial blends run only on those three defect kinds, and nothing that built before takes the path (counts below). The t_fillets "failed" count is the defect signal and now excludes the size-caused ones; the four that still fail did not build at any scale tried.
2. *One scale for all asks* rather than per-ask: the asks of a call are one design, and per-ask fits would be a search in n dimensions. The fit named is the limiting (largest) ask's size at the common scale. Against: it can name a larger size than one ask alone could take. Open.
3. *Margin of four tolerances* on a fit (pin: 1000 edge tolerances, in the pin's units). Four clears the tolerance band; both cases build at it (tests).

**Counts (before = seed b51d7b0f).**

| | before | after |
|---|---|---|
| t_blend_replay (239 rows; built/differs/refused/unsupported) | 135/39/4/61 | 135/35/11/57 |
| t_fillets (307 calls) failed | 6 | 4 (the 2 moved: 1 to `refused truth`, 1 to `refused`) |

Moved rows (all to `refused`): `a_chamfer_too_large_is_refused_with_the_distance_that_builds#asked`, `a_round_larger_than_its_faces_is_refused_with_the_size_that_fits`, `a_round_too_small_to_change_the_part_is_refused#1e-4` (BL42, were `failed blend_trim`/`blend_rib`); `a_mitre_point_outside_the_corner_is_refused_with_its_fit#facet` and `#mitre`, `a_chamfer_as_wide_as_the_other_two_together_is_refused_with_its_fit#facet` and `#mitre` (BL43, were `unsupported BL9`). t_fillets: `4782-fillet-two-end-verticals-past-a-full-round#3` (failed to refused truth) and `every-fillet-after-fillet-front-r3-then-vertical-r2#3` (failed to refused). No built or truth count moved; the count files are re-blessed for these improvements only.

**Work added.** On a call that builds, none: `refit` and `too_large` are reached only from an error return. The added work per refused call is bounded: `too_large` at most 3 chamfers x (15 + 40) `chord_corner` routes (no solve); `refit` 17 to 21 trial blends where it finds a fit (the 5 rows and calls that moved; trial blends of those cases are small) and exactly 3 where it finds none (the 4 t_fillets calls that still fail: `2893-chamfer-two-distances-elliptical-rim#3`, `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1#3`, `cov-fillet-exact-oblique-plane-cylinder-rim-r2#3`, `cov-junction-tee-offset-round#3`, each now spends 4 blends where it spent 1). A first version tried 8 halvings and 24 doublings: it made `cov-fillet-exact-cone...#3` (one failing blend is about 16 s) cost 537 s alone and t_fillets 578 s; cut to the above, t_fillets and t_blend_replay together run in 96 s. Counted with a throwaway eprintln, removed.

**Tests.** New `crates/scx-blend/tests/too_large.rs` (4): `a_chamfer_too_wide_for_a_wall_names_the_distance_that_builds` (fit under 1, and the chamfer at it removes 30 d²), `a_round_too_big_for_a_wall_names_the_radius_that_builds`, `a_chamfer_past_its_neighbours_at_a_corner_names_the_size_that_closes_it` (1,1,3 gives fit under 2 and 1,2,3 under 3, facet and mitre, the third chamfer named, and the fit builds), `a_round_within_the_tolerance_of_a_crease_names_the_least_that_builds` (fit above 1e-4, builds, and 0.5 builds). No test removed or weakened.

**Open.** A per-ask fit; naming the limiting face; the pin's exact `TooLarge` point (`at`) is not carried.

## BL52+BL46 as built (11-30): analysis sub-step, no code

**Outcome.** No call moved. The design the row names (stop the march at a certified angle off
tangency, close the end on the faces' common tangent plane) would build wrong bodies at any angle
the march can reach, so it was not built. This section records why, what the singularity is, and
the design that replaces it. The 8 calls stay `trace_tangent_end` (unsupported) by name. Code,
tests and counts are unchanged, and no work is added.

**The calls.** XT10's list (research 82 §12) names eight rows, not nine:
`14283-chamfer-tangent-bore-edges#3` (equal-setback chamfer; the pin builds it to truth) and seven
rounds. Six of the rounds are BL46's rows: `16654-*` ×2, `cov-junction-tee-equal-round#3`,
`report-fillet-edge-tangent-at-one-end-into-cylinder#3`, and `report-peg-front-round*-then-concave-round*` ×2.
The seventh is `cov-junction-y-junction-120-round#3`. Open: the ninth row was not identified, and
the count of nine in BL52's row and 82 §12 may be off by one.

**Why a plane closure at a reachable angle is wrong.** Take θ as the faces' angle off tangency.
Two costs work against each other.
- *How deep the march can go.* The march's certified step is `h ≈ c θ⁴`. XT10 measured
  `rate · (1 + n0·n1)² ≈ 11-13`. With θ falling linearly toward the end, the span count to reach θ
  grows as `θ⁻³`. 14283#3 took 65,536 spans to reach `1 + n0·n1 = 0.068`, about θ = 0.37 rad
  (21°). Halving θ costs eight times the spans.
- *How much the closure leaves out.* Past the stop, the plane closure drops whatever the blend
  still cuts there.
  - A round of radius r in a wedge θ off flat cuts to a depth of `r (1 - cos(θ/2)) ≈ r θ²/8`.
    For r = 2 at θ = 0.37 that is 0.034.
  - An equal-setback chamfer cuts to `d sin(θ/2) ≈ d θ/2` at the edge, so 0.18 d at the same θ.
  - Within a 1e-6 tolerance, a round needs `θ ≤ sqrt(8 tol / r)`, about 2e-3 for r = 2. The march
    would need about `(0.37 / 0.002)³ ≈ 6e6` times the 65,536 spans.

No certified angle exists that is both reachable and within tolerance. A closure at a reachable
angle is a wrong body, and the brief forbids that.

**What the singularity is.** Near the end vertex V, the faces differ by
`h ≈ a x² - b y²` in their common tangent frame. That is a saddle tangency, and the zero set of h
is an X through V. The edge is one branch of the X, and the other branch is the faces' other
crossing through V. The two ways of building the blend fail differently:
- *Round.* The offset surfaces at r are tangent at `V + r n`, and the ball's centre curve is one
  branch of their own X. The true centre curve and rails are smooth up to V: the rails meet at V
  and the round fades to zero width. The station system `o1 - o2 = 0` has a Jacobian that loses
  rank in the normal direction as θ → 0, so the solution is a near-double root. A Krawczyk box
  that isolates it must stay clear of the other branch and shrink with the Jacobian's smallest
  singular value. That is where the `θ⁻⁴` rate comes from. The geometry is not singular; the
  isolation of the root is.
- *Setback chamfer* (14283#3). The station solves a virtual ball, with offsets
  `r_k = (d_j + d_k q) / s` and `s = |m1 × m2| → 0` (scx-surface `blend/station.rs` and
  `blend/net.rs` `SizeAt::Setbacks`). The ball's radius goes as 1/θ and its rate as 1/θ², even
  though the feet stay finite and well defined. The rails do not meet at V: the feet stay d back
  on each face, and the chamfer face turns into the tangent plane only in the limit. So a chamfer
  and a round end differently, and one closure cannot serve both.

**Proposed design (not built): an endgame that blows up V.** This is a decision for the
coordinator.
- *For.* Path tracking into a singular endpoint is the "endgame" problem of numerical
  continuation. The stop-and-extrapolate endgames (power-series and Cauchy; Morgan, Sommese and
  Wampler 1992; Bates, Hauenstein, Sommese and Wampler, *Numerically Solving Polynomial
  Systems with Bertini*, ch. 3) are fast but not certified. The certified route is to resolve the
  double point: write the feet about V as `x = s (x̂ + ξ)`, where s is the spine's distance to V
  and x̂ is the branch's tangent direction, read from h's quadratic part. Then divide the system
  by the power of s it vanishes to. In those coordinates the X becomes two separate lines.
  - For a round, the system is regular at s = 0, Krawczyk boxes keep a size bounded below, and
    the march runs to V itself. The rails close at V on the branch's tangent, which lies in the
    common tangent plane, so the round fades out in the tangent plane exactly.
  - For a setback chamfer, the feet-form equivalent of the virtual ball may need no blow-up.
    From `V = p1 + m1 r1 = p2 + m2 r2`, dotting with m1 and m2 gives
    `(p2 - p1)·m1 = d2 s` and `(p1 - p2)·m2 = d1 s`. With the coplanarity of the two normal
    lines and the centre's plane multiplied through by s, these hold no 1/s. They are bounded at
    s = 0, but their regularity there is not proved: the plane condition reduces to `m1·d = 0`
    in the limit, and it may need the same blow-up. The chamfer ends where the feet's chord lies
    in the tangent plane.
- *Against.*
  - It is a change inside scx-surface's certified series machinery (`net.rs` system_series and
    its Krawczyk step), not in `trace.rs`, so it overlaps BL45's knot-line work there.
  - The blow-up needs h's quadratic part at V to be non-degenerate (a ≠ 0 ≠ b). A higher-order
    contact (a flat or cusp-like tangency) needs a weighted blow-up, or it stays refused.
  - A downstream piece is also needed: insert has no end kind for rails that meet at a vertex.
    Today's ends are OnEndFace, RunsOut, AtSmooth and Join. A round that fades out ends on a
    vertex with no end face.
- *Adversarial check.*
  - Could the feet-form chamfer differ from today's chamfer where both are regular? No: the
    equations are the virtual-ball system multiplied through by s, which is nonzero away from
    the end. Built chamfers would not move, though they must still be re-checked against truth.
  - Could the blow-up pick the wrong branch? The branch is fixed by the march's own last knot,
    whose direction decides between the X's two lines. Those lines are separated by `2 atan(sqrt(b/a))`,
    which is not small.

**Sources.** The pin (reference: it builds 14283#3); research 82 §12 (XT10's measurements);
scx-surface `blend/station.rs`, `blend/net.rs`; the endgame literature above (papers only); the
rolling-ball blend's centre curve as an offset-surface intersection (Choi and Ju 1989;
Patrikalakis-Maekawa §5.8, §11.2). No permissive kernel among those in research 60/66 builds a
fade-out end that could be read.

**Counts.** t_fillets and t_blend_replay are unchanged (no code changed; not re-run). bbench
blend is unchanged. Added work: none.

**Tests.** None added, changed or removed.

**Open.** BL52a: the feet-form setback chamfer system in scx-surface (14283#3; prove its regularity
at the end first; check every built chamfer against truth before and after). BL52b: the blow-up endgame for
rounds (7 calls), plus the insert end kind for rails that meet at a vertex. Identify XT10's ninth
row.
## BL41 as built (11-30)

**Cause.** A round whose edge `e` runs on tangentially into an unasked sharp edge `o` took
`AtSmooth`, a cap square to `e` at the vertex, whatever `o` did past it. Where `o` turns into
the face `A` the two share, toward the round's side (an earlier round's end arc, or a wall
running on into a convex cylinder), the part falls away from the round run on: the rolling
ball runs on past the vertex until it leaves the material, and the cap built a body off that
truth (rig_1207, upright#r3, round_runs_out r0.42 to r2: 7e-7 to 1e-4 off). Planned as the
run-on end, the box case still failed on one mirror side (`SidesDisagree`): the round's two
rails read the periodic cylinder on different turns (u = 18.85 and 4.71 at r = 3), so the
round's box spanned the long way; and the closed cylinder-cylinder cut over a bounded domain
put a foot on its seam at the wrong end, so the rib took the three-quarter arc round the far
side.

**What was built.** `plan::end_at` takes `AtSmooth` only where `run_on_leaves` is false: the
pin's `run_on_leaves_the_part` test (#2656, its `depth_under_edge_continued` too), comparing
`e` and `o` as heights over the distance past the vertex into `A`, third order, over the
shorter chord, against the resolution. Otherwise the end is the trace's (`OnEndFace` or
`RunsOut`). `geom::same_turn` moves rail 1's pcurve on the round by whole periods to rail 0's
turn; `Ctx::inner_arc` takes, for a closed cut piece with a foot at a domain end whose arc's
middle falls off the round's box, the other arc when its middle falls on it.

**For.** The run-on is the rolling ball's own continuation, the closed form the rows are
judged by; the pin made the same change (#2656, solidcore-ops
`round_runs_out_past_its_side_edge`). The test is local to the vertex (one read, two order-3
jets). **Against.** It changes `BL10`'s cap at a wall running on into a tangent arc (scx's
`line_and_arc`): that body was the cap convention, now off the run-on truth.
**Adversarial check.** The wall case is the box case turned on its side (the face continuing
tangentially, the arc turning into the shared face, convex); a rule telling them apart would
be arbitrary, so both run on. At r = 2 the wall case builds and meets its closed form to
1e-9; at r = 0.5 and r = 1 the trace runs out and it is refused as `End(RunsOut)`.
Neither body is wrong geometry: the cap body (removed volume `(1 − π/4) r² · 10`, sound) and
the run-on body (that, less the run-on's closed form) are both valid solids, and the rolling
ball alone does not fix where a round stops at a tangent continuation: they differ by the end
convention. The corpus's truths for this turn use the run-on (the pin's #2656 regression rows
and `round_runs_out_past_its_side_edge`, as SMLib did before smlib#124); no corpus row holds
the cap where the continuing edge turns into the shared face toward the round, and the cap
rows that remain (continuing edge straight, or turning away) are unchanged. Both mirror sides of
the box case meet the closed form to 1e-9.

**Counts.** t_blend_replay built/differs/refused/unsupported 159/16/10/54 → 160/4/10/65:
rig_1207 builds its truth; upright#r3, round_runs_out r1 and r2 refused
`rib_needs_general`, r0.7 `rib_trace`, r0.42 to r0.65 `End(RunsOut)`; ladder_012 moves
between unsupported names (`AtSmooth` → `rib_needs_general`). t_fillets: no row moved. Added
work (side-channel counts, replay / fillets): `run_on_leaves` 27 / 2 calls, only at tangent
continuations; `same_turn` 422 / 370 calls, two pcurve evaluations each (103 / 81 shifted);
`inner_arc` 495 / 304 calls, a domain match, plus two curve points on 12 / 1 closed pieces and
two inversions on 12 / 1 seam feet.

**Tests.** Added `crates/scx-blend/tests/run_on.rs`: the box run-on on both mirror sides
(8 faces, volume to 1e-9), and the wall into a tangent arc (built: 7 faces and its run-on
volume; else refused `End(RunsOut)`). Changed on purpose: end.rs
`a_line_round_running_on_into_a_tangent_arc_ends_on_a_cap_square_to_it` removed (it proved
the cap at the vertex, now off truth; the run_on.rs test replaces it) and plan.rs
`a_line_asked_alone_ends_at_the_smooth_vertex_into_the_arc` became
`..._runs_on_past_the_smooth_vertex_into_the_arc` (`End(RunsOut)`).

**Open.** The run-on that ends across two faces (the third step's upright and upright#r3:
the earlier round and the top, Cuts/BL14h) and a run-on end where the rail runs out (`BL10`
RunsOut) are refused by name; ladder_021's third step stays unsupported (its edge address).
## OF10 as built (11-30)

**Diagnosis.**
- *The countersink cone moved out by 2.9 to 3.18.* The cone runs at 45 degrees from the well's rim (radius 4, z = 1.5) to the hole's (radius 2, z = 3.5). The surface step (`surface::cone`) carries the face's own radii along the normals and refuses `Part::Apex` when the least goes below zero: `2 - d cos 45` is negative from d = 2 sqrt 2 = 2.83, so 2.9 and up refused before any join ran. But the join does not carry the face's edges; the replacement makes them again where the moved cone meets its neighbours, and the hole's wall meets it at radius 2, at z = 3.5 - d sqrt 2, far from the new apex (z = 5.5 - d sqrt 2). The refusal was the surface step's, not the geometry's.
- *The ball offset to its centre.* The sphere's radius reaches zero: `Faces(Face { Collapses { Radius } })`, a name for the face's surface, not for the result.

**Built.**
- `surface::Apex { Carried, Remade }` and `offset_with` (crate-private). `offset_over` and the public `offset_surface` keep `Carried` (a face offset alone still refuses past its apex). The join's `meet_surface` asks `Remade`: the cone is the closed form whatever the face's old radii, and `scx_local::replace_faces` already refuses any new vertex at or past the new apex (`ReplaceRefusal::ConePastApex`, the pin's #21188 check), so a face that truly reaches the apex is still refused by name.
- `join::ball_reach`: when the face-by-face refusal is a radius collapse and the body is a ball (every face on one sphere within the intersection tolerance, solid on one side, every face asked at one distance `d <= -r`), `offset_faces` returns `OffsetError::Collapses { short: |d| - r }` (zero at the centre). `shell` then reads a wall of exactly the radius as a cavity of no volume and returns the ball, as it already does for a block whose walls just meet.

**Decisions (proposed coordinator rulings).**
1. *The apex check moves to the replacement for joined faces.* For: the replacement makes every vertex of the face again and checks each against the new cone's nappe, so a face reaching the apex is still refused, now with its true cause; a connected edge between two vertices on one nappe cannot cross the apex. No body that built before changes (the check only ever returned early). Against: a face with no vertex on an edge it gains at the apex (a ring) would escape the vertex check. Adversarial check: such a face had least radius 0 before, which the old check also let through (`least > 0`), so nothing is newly unguarded; the built cases match closed-form volume and area to 1e-9.
2. *The ball at its centre is a named refusal, not a point body.* For: solids here are regularized sets (r-sets); the erosion of a ball by its radius is its centre, a set of no volume, whose regularization is empty. A point is not a solid: it has no face, so it cannot meet the body contract (the checker's `Solid`), and an acorn body is not a kind this kernel has. `Collapses { short: 0 }` is the existing name for exactly this (a block offset inward by half its least width), so a caller already handles it. Against: a point-degenerate body would carry the centre's location. Adversarial check: the centre is available from the input sphere; the pin also refuses (`Empty`). Beyond the radius the same name carries the overshoot.

**Counts** (release; before = e77f2318).

| | before | after |
|---|---|---|
| t_offset_replay scx | truth 59, refused-as-truth 14, refused 4, unsupported 11, differs 5, input 5 | truth 63, refused-as-truth 13, refused 0, unsupported 12, differs 5, input 5 |
| bbench offset (built/refused/wrong) | 50/12/0 | 50/12/0 |
| bbench shell | 51/0/0 | 51/0/0 |

Rows moved (re-blessed): countersink-cone-moves-out-{2.9, 3, 3.1, 3.18} `refused:Faces.Face` → `truth`; ball-r10-offsets-in-10-to-its-centre `refused:Faces.Face` → `refused:Collapses`; countersink-cone-moves-out-3.5-past-the-wells-foot `refused:Faces.Face` → `unsupported:Unsupported.TopologyChanges`. That last row ranks lower (truth `refuse`, landing unsupported): its old refusal was the apex check, a wrong cause, since the hole's wall still meets the moved cone at radius 2. The true cause is that the moved cone's foot (z = 1.5 - 3.5 sqrt 2) passes below the block, so the well's wall vanishes: a change of topology, `Unsupported` because the extended offset exists (the block less a frustum of radii 8.5 - 3.5 sqrt 2 and 2 under the hole). Flagged for the coordinator.

**Work on existing paths.** None on cases that built before: `Apex::Remade` only skips an early return that never fired on them, and `ball_reach` runs only on the error path (once per refused `offset_faces` call, O(faces)). bbench offset and shell result files are byte-identical before and after. Replay wall 30.1 s before, 26.6 s after (noise, shared host).

**Tests.** `crates/scx-offset/tests/offset_apex.rs` (new): `a_countersinks_cone_moves_past_its_narrow_rims_apex` (d = 1, 2.9, 3, 3.1, 3.18: volume `V0 + 12 pi d sqrt 2` and area `4640 + 54 pi + 12 sqrt 2 pi - 4 sqrt 2 pi d` to 1e-9 relative, the checker's `Solid`, equal record bytes on a second run); `a_countersinks_cone_moved_past_the_wells_foot_is_refused`; `a_ball_offset_to_its_centre_leaves_no_solid` (`Collapses` short 0 at -10 and 2 at -12; -9 builds 4 pi / 3); `a_ball_shelled_by_its_radius_is_the_ball`. Changed on purpose: `offset_executive::a_sphere_past_its_radius_collapses_and_grows_past_its_seam` now expects `Collapses { short: 0.0 }` instead of the face's surface collapse (the decision above); it asserts a stricter name, nothing weakened. No test removed.

**Checks.** fmt clean; `clippy -p scx-offset --all-targets -D warnings` clean; nextest offset_apex, offset_faces, offset_reshaped, offset_executive, offset_topology: 37 run, all pass after the executive test's update; `xtask lint`: "lint: passed"; t_offset_replay: "1 passed; 0 failed" (re-blessed).

**Sources.** Requicha, "Representations for rigid solids" (ACM Computing Surveys 1980), on r-sets and regularization; Rossignac and Requicha, "Offsetting operations in solid modelling" (CAGD 1986), offsets as regularized erosions; the pin's offset executive and #21188 apex check (reference only).

**Open.** The 3.5 row: build the vanishing well face (a topology-change event in the join) or give the row its closed-form truth. The ringed countersink rows still fail at input (the scx Boolean).
## BL45 as built (11-30): the knot line in the rate probe is named; the crossing stays Open

**Scope landed.** Sub-step 1 of BL45: the zero-length step is refused by its true cause. The crossing itself (sub-step 2) is designed below and left Open; it did not fit this sitting's budget with a sound certificate (see Decision 2).

**Cause, confirmed.** `Blend::rail_knot` sizes the next step by `RailKnot::rate`, Krawczyk's contraction over a probe of `PROBE` (1/1024) about the knot. Where that probe's box meets an interior knot line of a NURBS support, `station::contraction_over` returned `None`, the rate became infinite, `Tracer::step` gave `h = 0`, and the march asked for a span over `[t, t]`, refused as `rail_order` ("the ends are not increasing and finite"). The knot line was the cause; the empty span was a symptom.

**What changed.**
- `scx-surface` `blend::station::contraction_over` returns `Result<f64, Miss>` (was `Option<f64>`), so a probe that met a knot line says so (`Miss::KnotLine`), as `over_met` and `over_box_met` already did (BL8n decision 5). Crate-private.
- `scx-surface` `blend::rail`: `RailKnot` keeps whether its rate's probe met a knot line; new `RailKnot::rate_knot_line() -> Option<RailError>` gives `RailError::KnotLine` over the probe's span `[t - PROBE/2, t + PROBE/2]`. `rate()` is unchanged (still infinite there).
- `scx-blend` `trace::Tracer::march`: when the step is not above zero and the current knot's probe met a knot line, the march refuses with `TraceError::Rail { cause: RailError::KnotLine }` before asking for the empty span. Any other zero step still reaches `rail_order` as before.

**Decision 1 (proposed ruling): the name is `rail_knot_line`, over the probe's span.**
- For: it is the cause (the rail would have to cross the knot line within the probe), the same stable name BL8n gives a crossing found by the predicted landing or by the proof, so the 7 calls now share one name and one row (BL45) and the harness groups them.
- Against: a separate name (say `rail_knot_probe`) would tell "the probe met it" from "the step would cross it". That difference is where the line was found, not why the rail cannot go on; both are cured by the same crossing.
- Adversarial check: could the probe meet a knot line the rail never crosses (a line just behind the knot, opposite to the march)? Yes: the probe is two-sided, so a line within `PROBE/2 |x'|` behind the station also stops the march. The name is still honest (a knot line is within the probe), and the one-sided probe of Decision 2 removes that case. No body changes: every such call was refused before and is refused now.

**Decision 2 (proposed design for the crossing, Open): split at the knot with one-sided pieces.** From the papers (Piegl-Tiller §2.2, §5.2: a B-spline is a polynomial on each knot span and `C^(p-k)` across a knot of multiplicity `k`; de Boor's *Practical Guide* for the truncated-power form `P_hi - P_lo = c (u - u_k)^p` at a simple knot; Patrikalakis-Maekawa §5.8 for the marching rail with fixed parameter constraints) and BL8n Open 1:
1. When a step's predicted landing crosses a knot line `u = u_k` of support `j` (BL8n's `knot_free` test), solve for the station on the line: unknowns `t` and the three other foot parameters, `u_j` pinned at `u_k` (a 4x4 Newton from the predicted crossing), and take the f64 `t*` on the near side (nudged by ulps until the computed foot is not past the line).
2. The span `cur..t*` is proved in the piece `cur` lies in, its box allowed past `u_k` by the polynomial's continuation, with the crossing unknown's derivative over the span box (`feet_coefficients` order 1, already computed) of one strict sign. Then the continued root stays on the near side on `[cur, t*)`, so it is the true root there (the two systems agree on the near piece).
3. A second knot at `t*` homed in the far piece (`Approach::Below`/`Above` by the march's direction, in `Patch::at`, `in_piece` and the rate probe, which becomes one-sided along the march). Position is shared; the tangent `x'` is shared for `p >= 3` and may jump for `p = 2` (the normal's derivative jumps), so spans meet `C0` there and each span keeps its own end derivative.
4. What is not yet settled: the sliver between the near-side `t*` and the line is a few ulps of `u` read on the far piece's continuation; its error is `|c| δ^p` with `δ` the sliver, which must enter `RailSpan::bound` through `||C|| / (1 - q)` to keep the certificate honest; and the rail's consumers (`rail_curve`, `faces`) must accept a `C0` joint.
- For: every span stays one polynomial piece, so the Hermite remainder `h^4/16 |x_4|` stays valid; no new tolerance; cost only at crossings (one pinned solve and one extra `rail_knot`).
- Against: two knots at one `t` (or one-ulp apart) need care in every consumer that assumes strictly increasing span ends.
- Rejected: a piecewise (hulled) enclosure over a box straddling the line. It is sound for Krawczyk (the mean-value inclusion holds for a piecewise `C1` map with the hull of both Jacobians), but the series bound needs `x` in `C^4` over the span, which fails across the line.
- Pin: builds these calls without a certificate (read as lessons only; not copied).

**Truth.** No call builds that did not before, so there is no new body to check against pin truth. The five renamed calls (pin truth: 1213 bent tube V 131367.94 built truth; the four 15858 lofts pin-built, no truth) stay refused.

**Counts** (t_fillets outcome table, base e77f2318 vs this branch; categories in `fillets_count.txt` unchanged, both `unsupported`):

| call | before | after |
|---|---|---|
| `1213-round-end-circle-of-bent-tube#3` | `rail_order` over `[0.5, 0.5]` | `rail_knot_line` over `[0.49951, 0.50049]` |
| `15858-chamfer-spline-loft-larger-end-rim#4` | `rail_order` `[6, 6]` | `rail_knot_line` `[5.99951, 6.00049]` |
| `15858-round-loft-circle-to-ellipse-rim-normal-jump-7e-11#4` | `rail_order` | `rail_knot_line` |
| `15858-round-loft-circle-to-ellipse-rim-normal-jump-7e-9#4` | `rail_order` | `rail_knot_line` |
| `15858-round-spline-loft-larger-end-rim#4` | `rail_order` | `rail_knot_line` |
| every other call | | identical line for line |

t_blend_replay passes before and after, identical. Wall time (debug difftest binaries, back to back on one host, base / new / base / new): t_fillets 71.9 / 66.2 / 73.0 / 81.4 s (load noise, shared host); t_blend_replay 0.49 / 0.49 / 0.49 / 0.49 s.

**Work added on calls that already built: none.** The rate probe runs exactly as before (the same `contraction_over` call; only its error is typed). The march adds one `!(h > 0.0)` test per step; the `rate_knot_line` read happens only on a zero step, which no building call takes (a zero step always ended in `rail_order`).

bbench (brep-bench fd392175, `--no-pin fillet chamfer`, release), before and after identical row for row: fillet 32 built / 6 refused / 0 wrong, chamfer 27 / 0 / 0.

**Tests.** New: `scx-blend/tests/nurbs_support.rs` `a_knot_line_in_the_first_knots_probe_is_named` (a u knot 3e-5 either side of the first station, inside its probe but not its proved box: `rail_knot_line`; it failed before with `rail_order`). None removed or weakened.

**Checks.** fmt clean; `clippy -p scx-surface -p scx-blend --all-targets -D warnings` clean; nextest `scx-blend` + `scx-surface` filtered to `nurbs_support`, `/blend/`, `/trace/`: 72 passed; `xtask lint` passed; difftest t_fillets and t_blend_replay pass (above). scx-surface's blend module is not compared by difftest beyond t_fillets/t_blend_replay.

**Sources.** Piegl and Tiller, *The NURBS Book* §2.2, §5.2 (continuity across knots); de Boor, *A Practical Guide to Splines* (truncated powers); Patrikalakis and Maekawa §5.8 (marching with a pinned parameter); the pin as reference only. The permissive kernels in 60 and 66 were not read: the open questions are certificate questions the texts settle.

**Open.** The crossing itself (Decision 2), 7 calls: the pinned station on the line, one-sided homes and probe, the sliver's bound, and `C0` joints in `rail_curve`/`faces`.

## BL52a as built (11-30)

**Outcome: named refusal, no code.** The row asked for a setback chamfer station system with no 1/θ term, proved regular at the tangent end, so that `14283-chamfer-tangent-bore-edges#3` builds to truth. The analysis below shows two things. First, no regular held-setback system exists at that end: the held chamfer degenerates long before the end. Second, the case's truth is not a held-setback chamfer at all. 14283 therefore stays `unsupported` with its present refusal (`trace_tangent_end`). Building it to truth needs a coordinator decision on the chamfer's definition (see the proposed ruling) and then BL52b's endgame. No code changed, so the t_fillets, t_blend_replay, bbench chamfer and work-count rows are unchanged by construction and were not run.

### The case

- **Geometry.** The bore is the cylinder x² + y² = 625. The cut is a torus with major radius 50 and minor radius 25, centred at (−50, 0, 0) with its axis along y. Edges 17 and 18 are x = 25 cos α, y = 25 sin α, z = sqrt(−200x) for α in [π/2, π]. They run from (−25, 0, 70.71) down to V = (0, ±25, 0) on the floor z = 0.
- **The tangency is degenerate.** The cylinder and the torus are tangent along the whole circle z = 0, so the contact is degenerate, not transversal: the gap between the two faces goes as z² times a smooth factor. The dihedral defect φ between the face normals along the edge falls as z²:
  - 1.91 rad at the top;
  - 0.58 at z = 39;
  - 0.12 at z = 17.7;
  - 0.031 at z = 8.9.
- **What the truth is.** The case JSON gives the volume 740832.7227191 (abs tolerance 0.03) and the removed volume 272.7938832, described as "symmetric offset wedges". The topology is 10 faces, 24 edges and 15 vertices, which means the rails meet at V.
  - Our own mesh integration (signed tetrahedra) of the **fixed-offsets** chamfer reproduces this. The offsets are measured once, at the edge's arc-length middle (α = 1.93627, wedge 141.56°, offset r = tan(a/2) = 2.86850). That gives a removed volume of 136.3817 per edge, converged to about 2e-4, against the truth's 136.3969.
  - The gap is consistent with where the middle is read. dV/dr ≈ 92, so the gap equals Δr ≈ 1.7e-4. Spline length 87.134 against arc length 87.139 accounts for it.
  - This is the pin's `prepare_chamfers_along` (two_offsets.rs): "with fixed offsets on a curved face, the sizes hold where the wedge was measured". The offsets' contact curves converge at V, which matches the truth's topology.
- **A held-setback chamfer is a different body.** With setbacks held at 1 and 1 (BL17c), the removed volume is about 24.6 per edge. The feet stay at least the setback away from the edge and cannot meet at V.

### Analysis: the feet form, and where it loses rank

The held-setback station (`SizeAt::Setbacks`) solves for r1 = (d2 + d1 q)/s and r2 = (d1 + d2 q)/s, where q = m1·m2 and s = sqrt(1 − q²). The 1/s term is the 1/θ term the row names. Multiplying through by s gives the **feet form**, which has no division:

- (p2 − p1)·m1 = d2 s
- (p1 − p2)·m2 = d1 s
- (p2 − p1)·(m1 × m2) = 0 (the feet and the normals are coplanar)
- the station plane equation

With unsigned s, the form is not C¹ at s = 0. With signed s = (m1 × m2)·T it is smooth.

**It is still not regular at the end.** At s = 0 we have m1 = ±m2, so:

- the first two equations become the same equation;
- the coplanarity equation vanishes identically.

The Jacobian loses rank 2 at the end. No Krawczyk box around the end point contracts, so the regularity the row asked for cannot be proved, because it does not hold.

### Numbers: what held setbacks do on this edge

Newton continuation of the signed-s feet form, from the middle towards V (scratch script, not committed):

| z | s | \|p1 − E\| | \|p2 − E\| |
|---|---|---|---|
| 33 | 0.34 | ~1 | ~1 |
| 16.6 | 0.036 | 1.02 | |
| 13 | 0.0059 | 1.64 | |
| 10 | 0.001 | 4.0 | |
| 3 | 1e-5 | 10.9 | |
| 1.8 | 1.9e-6 | 12.09 | 11.98 |
| 0.014 | 4.0e-12 | 13.87 | 13.74 |

- The residual stays at round-off (≤ 4e-14) all the way down. So this is the solve's true root, not a Newton failure: the held feet **run away from the edge**, to nearly 14 setbacks away.
- A circle model explains it. On circles of radius R, the chord of setback d enters the opposite face once φ < 2d/R, which is about 0.08 rad here (z ≈ 13).
- So the held chamfer leaves the wedge from about z ≈ 13–15 onward. This contradicts BL17c decision 3 ("No fold check for held setbacks ... the chamfer cannot leave the wedge"), which holds only for planar supports.

### Decisions (proposed rulings)

1. **Refuse; land no feet-form system.**
   - For: the brief requires a proof of regularity and forbids wrong bodies. The proof fails (the rank drops by 2 at s = 0), and even a regular held system would build a body about 5.5 times smaller in removed volume than the truth.
   - Against: the feet form is still a cleaner station system than the 1/s form for held chamfers away from the end. It could land on its own merit.
   - Adversarial check: "a blow-up chart (divide out s, or use (s, t) polar coordinates) would make it regular". A blow-up regularises the parameterisation, but the limit it reaches is the held body, which here runs off the edge by 14 setbacks. It cannot reach this case's truth, so it does not serve the row.
   - The feet form is left for a design row of its own, if wanted.
2. **14283's truth is the fixed-offsets chamfer, and that needs a coordinator ruling.** Building it means measuring the chamfer once, at the middle, as the pin does and as the case's own method describes. That reverses BL17c (held setbacks) for at least this family of chamfers.
   - For: the truth says so, and the mesh check agrees to 1.7e-4 in r. Fixed offsets are a round with a known ball (radius r, offset supports), so they inherit OF1/BL4 machinery and are well defined at every station.
   - Against: on curved supports, fixed offsets drift from the stated sizes away from the middle, which is why BL17c chose held setbacks. Other rows that build today under held setbacks may move.
   - Adversarial check: are other varying-wedge chamfer truths fixed-offset too? `2893-chamfer-two-distances-elliptical-rim` is: its JSON measures one wedge (86.43°) and gives the offsets 1.9415 and 0.8772. Today it is `failed`. `4332-two-distance-chamfer-of-spline-rim` is invariants-only (built, no volume truth). So the truths lean towards fixed offsets, and the ruling should cover the family, not one case.
3. **Even with fixed offsets, 14283 needs BL52b's endgame.** The offsets' ball centre curve is the intersection of the cylinder of radius 25 + 2.87 with the torus tube of radius 25 + 2.87. That has the same degenerate tangency along z = 0, so the round station system's end needs the same treatment as BL52b's (blow-up or limit end).

### Sources

- The pin: `two_offsets.rs` (`prepare_chamfers_along`, fixed offsets at the middle) and `setback_station.rs` (unbuilt, refused).
- The case JSONs: 14283, 2893-elliptical-rim and 4332.
- 80 BL17c as built and 80 BL52+BL46 as built; 04's BL17c ruling.
- Literature on numerical continuation at singular endpoints: endgames, deflation and blow-up of rank-deficient roots (Sommese–Wampler, *The Numerical Solution of Systems of Polynomials*, ch. 10; Allgower–Georg, *Introduction to Numerical Continuation Methods*, on turning points and bifurcation).
- Hoschek–Lasser on rolling-ball and chordal blends, for the definitions of held setbacks and constant chord.

### Checks

- No code changed.
- Docs only: doc 80 (this section) and 05 (the row clause).
- t_fillets, t_blend_replay, bbench chamfer, the work counts and nextest: not run, because nothing compiled changed.
- `14283-chamfer-tangent-bore-edges#3` stays `unsupported`.

### Open

- **Coordinator: definition ruling.** Use fixed offsets measured at the middle for chamfers on curved supports whose truth says "offset wedges" (14283, 2893-elliptical). This is a partial BL17c reversal.
- **BL52b:** the round tangent-end endgame (needed by 14283 under fixed offsets).
- **Held-setback fold check:** BL17c decision 3 is wrong on curved supports. A held chamfer can leave the wedge (here from z ≈ 13). Add a check that refuses when a foot leaves its face's wedge side, or when s falls below a tolerance-scaled bound. Until then, a held chamfer on curved tangent-ending supports may build a wrong body instead of refusing. In 14283 the tangent_end refusal fires first, so nothing wrong is built today.
- **Optional:** the feet form as a division-free held-setback station away from the ends (a design row of its own).

## BL45b as built (11-30)

**Scope landed: none in code; stopped by the brief's rule.** The crossing as Decision 2 designs it cannot be made sound for any of the 7 target calls, because none of them crosses the kind of knot line Decision 2 assumes. This section records the evidence, why the certificate fails, a sound design that replaces it, and the split into sub-steps. No body, outcome or count changes.

**Evidence: every target crosses a full-multiplicity (C0-parametric) knot.** The support surfaces' knot vectors and control nets (corpus `.bodies.json.gz`, read with a throwaway script):

| call | support crossed | knot crossed | multiplicity / degree | angle between the two sides' cross-boundary control legs, worst over the net |
|---|---|---|---|---|
| `1213-round-end-circle-of-bent-tube#3` | rational loft (circle sections) | v = 0.5 | 2 / 2 | 7.8e-16 rad |
| `15858-round-circle-loft-larger-end-rim#4` | rational loft | v = 0.5 | 2 / 2 | 1.8e-16 |
| `15858-chamfer-spline-loft-larger-end-rim#4` | cubic loft, 12 Bézier segments | v = 6 | 3 / 3 | 1.2e-15 |
| `15858-round-spline-loft-equal-sections-rim#4` | same | v = 6 | 3 / 3 | 1.2e-15 |
| `15858-round-spline-loft-larger-end-rim#4` | same | v = 6 | 3 / 3 | 1.2e-15 |
| `15858-round-loft-circle-to-ellipse-rim-normal-jump-7e-11#4` | same | v = 6 | 3 / 3 | 1.3e-15 |
| `15858-round-loft-circle-to-ellipse-rim-normal-jump-7e-9#4` | same | v = 6 | 3 / 3 | 3.2e-16 |

These 7 are the only `knot line` refusals in the t_fillets baseline (c4e8c5b5). Every crossed line is `C0` in parameter: the surface's `S_v` jumps in length and, by rounding, in direction. The supports are G1 only to rounding, with a crease of about 1e-15 rad. The named 7e-11 and 7e-9 normal jumps of two cases are elsewhere on the rim, not on these lines.

**Why Decision 2's certificate is unsound here.**
- Decision 2 step 3 says position is shared and `x'` is shared for `p >= 3`. That holds across a knot of multiplicity `k < p`, where the surface is `C^(p-k)` with `p-k >= 1`, so the normal is continuous and the station systems of the two pieces agree on the line.
- At `k = p` the normal is two-valued on the line (`n_lo` and `n_hi`, a crease of angle `δ`). The near piece's root meets the line at `τ_lo`. The far piece's root meets it at `τ_hi`, which differs from `τ_lo` by about `r δ / |x'|`.
- Between those times, the ball's true contacts on support `j` are configurations that pivot on the line. In each, the foot is on the line and the ball's normal lies in the arc from `n_lo` to `n_hi`. If the crease is concave, both roots are tangent configurations over the overlap.
- Neither one-sided system has these configurations as zeros. The sliver bound of Decision 2 step 4 (`|c| δ^p` from the truncated power) is the gap between two polynomials that agree to order `p-1` at a simple knot. At a full-multiplicity knot they agree only to order 0, so the bound does not apply.
- Shipping Decision 2 here would assert a certificate that does not cover the true contact set. The crease is ~1e-15, so the body would almost certainly be fine. The claim would still be unproved, and the brief says to stop rather than ship that.

**Proposed sound design (replaces Decision 2 for `C0` knots; for review).**
1. **Family.** Let `S_θ = (1-θ) S_lo + θ S_hi`, `θ ∈ [0, 1]`, with the two pieces' polynomials continued over the crossing box. On the line `S_θ = c(v)` for every `θ`. Its normal `((1-θ) S_lo,u + θ S_hi,u) × c'` sweeps the whole arc from `n_lo` to `n_hi`. So every true configuration (near root, far root, or pivot) is a zero of the station system `F_θ` for some `θ`. The values and Jacobians of every `F_θ` over a box are enclosed by evaluating the station system with support `j`'s jet replaced by the componentwise hull of the two pieces' jets over that box. That needs no new tolerance and no `θ` unknown. Krawczyk's mean-value inclusion holds for each `F_θ` (smooth on the box), so `K(X) ⊂ X` on the hulled jets encloses every true configuration in `X` for every `t` of `T`.
2. **Pinned hull box `P`.** Krawczyk on the pinned system: `u_j = u_k` fixed; unknowns `t` and the other three feet; hulled jets; `t`-column from `system_slope` evaluated on boxes. It encloses every pivot configuration and both line-crossings `(τ_lo, x_lo(τ_lo))` and `(τ_hi, x_hi(τ_hi))`. A strict sign of `u_j'` over each span (`feet_coefficients` order 1 for the near and far roots) and over the hulled box proof (each `F_θ`'s root is unique in the box) makes each `x_θ` cross the line once. Then pivots happen only at times in `P.t`.
3. **Spans.** Near span `[cur, t*]` proved on `F_lo` continued, and far span `[t*, next]` on `F_hi` continued, with `t*` the f64 mid of `P.t`. Both spans' proved `t`-ranges, which have margins, must cover `P.t`; otherwise refuse `rail_knot_line` as now. Add the same `σ_i = width(P.x_i) + (L_lo,i + L_hi,i) · width(P.t ∪ {t*})` to both spans' deviation, with `L` the spans' `|x'|` bounds. The proof is the triangle inequality through `P`: the rail is within its own deviation of `x_lo`/`x_hi`, those are within `L · width` of their crossing points in `P`, and every pivot is in `P`.
4. **Consumers.**
   - `rail_curve` already makes triple interior knots, so it is `C0`-capable. Each span keeps its own end tangent, and the doc's C1 claim needs fixing.
   - The face net (`net.rs`) runs its own station solves and series per span. It would need the same split at `t*`: near and far series and the same `σ` lifted to the surface through the hulled patch partials. Until then its crossing span stays `SpanProof::Unproven`, so `geom` has no bound for that face.
   - `leave.rs` and `Run::bound` need two knots at one `t` (or one ulp apart).
- For: the bound covers the true contact set at any crease, not only G1 lines. It reuses `system_over`, Krawczyk and `feet_coefficients` unchanged. Cost falls only at crossings: one pinned 4x4 hull proof, one extra `rail_knot` and one extra span proof. It adds no tolerance, and with `δ ≈ 1e-15` the hull widths are rounding-sized.
- Against: three new pieces (hull jets in `system_over`, a pinned Krawczyk with `t` unknown, net splitting) and a second certificate shape to review. The pinned proof needs its Jacobian spread over `P` to contract, which a long step could break; refusing then is safe.
- Adversarial check: does the hull overstate so much that `P` never contracts? The hull of two jets that agree on the line to rounding (position) and to `δ` (normal direction, but not `|S_v|`) has width about `|S_v,hi - S_v,lo|` in the cross-boundary partial. That partial enters the Jacobian column of the crossing unknown, which the pinned system does not have (`u_j` is fixed), and enters `F` only through the normal direction, which is `δ`-close. So `P` should be as tight as an ordinary station proof. This is untested; measuring it is the first step of the next sub-step.
- Alternatives rejected: (a) Decision 2 as written (unsound at `k = p`, above). (b) Requiring `k < p` and refusing `C0` lines: sound, but it builds none of the 7 calls, and corpus lofts of Bézier sections are `C0` everywhere. Worth doing only as the first half of (c). (c) Making the support's knot `G1` by reparametrization (BL-style knot removal with a proved crease bound): it changes the support and still needs a crease bound. (d) Treating the crease as a vertex blend (rolling over a sharp edge): right for real creases, far too heavy for 1e-15.
- Pin: builds all 7 without a certificate. Read as a lesson only.

**Proposed split.**
- BL45c (Opus): the rail crossing. This covers hull jets in `station::system_over` (`Patch` homed per axis with `Approach::Below`/`Above`), the one-sided probe, the pinned hull proof `P`, near and far spans with `σ`, `rail_curve` C0 joints, and `leave.rs` seeds. The face net refuses the crossing span by name until BL45d.
- BL45d (Opus): the net's split at `t*`, with `σ` lifted to the face bound. Both sub-steps are needed before any of the 7 calls builds.

**Counts.** No code changed, so no outcome moved and no work was added. Baseline recorded for the next sub-step: t_fillets and t_blend_replay pass at c4e8c5b5 (debug, 134.9 s together), and the 7 calls are `unsupported` with `rail_knot_line`.

**Checks.** Doc-only change. No cargo check was needed beyond the baseline difftest run above. bbench and the full nextest were not run, since no code changed.

**Sources.** Piegl and Tiller, *The NURBS Book* §2.2 and §5.2 (`C^(p-k)` across a knot of multiplicity `k`); de Boor, *A Practical Guide to Splines* (truncated powers, which explain why the sliver bound needs `k < p`); Neumaier, *Interval Methods for Systems of Equations* §5 (Krawczyk with interval parameters; mean-value inclusion per member of a family); Clarke, *Optimization and Nonsmooth Analysis* §2 (generalized gradients, the hulled Jacobian of a piecewise map); Patrikalakis and Maekawa §5.8 (marching with a pinned parameter); the corpus's support nets (measured above); the pin as reference only.

**Open.** BL45c and BL45d above. The 7 calls keep the named refusal `rail_knot_line`.
## FG1 as built (11-30)

Analysis only: no library or test code changed. The runs used the existing `t_fillets` outcome table (`fillets_outcomes.txt`, scx and pin side by side) and the blessed `blend_replay_count.txt` lines; the full typed error chain (`{InsertError:?}`) was printed once through a throwaway `eprintln!` in `t_fillets.rs::scx_run` behind an env var, and removed before hand-back (not kept). Run at main 571d01d9.

### Today's totals (they differ from the brief's)

- t_fillets, 307 calls: scx built 147 (131 to truth, 2 missed truth, 14 no truth), unsupported 123, setback 28, failed 4, refused 4 (3 expected by truth, 1 not), input 1. Pin: built 291 (214 to truth, 77 with no truth), refused 15 (12 expected), unsupported 1. The pin builds no body that misses a truth.
- Blend replay, 239 rows: built 160, unsupported 61, refused 17, differs 1. (The brief's "13 differ" is out of date: the blessed file and a fresh run both give 1.) The replay has no pin side; its truths are closed forms.

### Wrong bodies today (loud)

- `cov-fillet-section-curvature-pipe-on-plate-r2#3` builds 40302.591 against truth 40307.886 (rel 1.3e-4). The G2 EqualArea section beside a curved support is not the truth's section. In KNOWN.
- `cov-fillet-variable-box-edge-1-to-5-on-its-cone#3` builds 11955.649 against 11956.222 (rel 4.8e-5). Law round on a cone: the section is a great circle, the truth's envelope is the characteristic circle. In KNOWN.
- `5300-fillet-tube-rim-as-wide-as-its-wall#3`: volume meets truth but the contract is `Undecided { face }` (a zero-width rim face). In KNOWN.
- Replay `blend.rs::a_chamfer_too_large_is_refused_with_the_distance_that_builds#fit` differs: volume 2.6e-7 relative against a 1e-9 truth (a chamfer at 1 - 1e-6 of the size that fits, 600 mm3 body). A built body past tolerance, not a crash.

### The 4 failed calls (all `Trim { edge, vertex }`, i.e. `blend_trim`; no body, so no volume)

- `2893-chamfer-two-distances-elliptical-rim#3` (edge 1, vertex 0): pin builds (1725.22, no truth). Owner BL54 / BL36b.
- `cov-fillet-exact-oblique-plane-cylinder-rim-r2#3` (edge 1, vertex 0): pin builds to truth (6214.41).
- `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1#3` (edge 4, vertex 1): pin builds to truth (21765.71).
- `cov-junction-tee-offset-round#3` (edge 3, vertex 2): pin builds (13459.44, no truth).
All four: BL33 (consumed support faces) first; BL39 if the rails are near-tangent.

### Cause table (t_fillets / replay; pin outcome on the t_fillets calls: T built to truth, B built with no truth, R refused)

| Cause (typed chain) | tf | rp | Owner | Pin | Pin module (starting algorithm) | Examples |
|---|---|---|---|---|---|---|
| Unrolled Chain (`Off`, why `Chain`) | 20 | 0 | BL36 | T3 B13 R4 | `fillet_overflow.rs`, `session/overflow_first.rs` | 18823-chain-and-wall-window-*, cov-fillet-exact-cylinders-touching-at-a-point |
| Unrolled Section | 7 | 0 | BL36 / BL36b | T7 | `fillet_overflow.rs`, `session/trim_at_creases.rs` | 1080-chamfer-runs-into-openings, 1113-chamfer-arc-top-edge-full-wall-height |
| Unrolled Partway (`Leaves`) | 7 | 13 | BL36 | T7 | `fillet_overflow.rs`, `fillet_cliff_overflow.rs` | 1080-fillet-notched-block-top-outline-r8; replay neighbouring_unequal_chamfers_* |
| Unrolled NotStrip / NotLine / Blocked | 4/3/2 | 3/0/0 | BL36 | T9 (1 R) | `fillet_overflow.rs` (`plane_of`, `edge_on_surface`) | 324-fillet-over-hole-cut-by-overlong-cylinder, 851-fillet-arc-top-edge-9-5 |
| Unrolled NotPlane (tangent rollover) | 0 | 17 | BL25 | n/a | `fillet_tangent_rollover.rs`, `session/tangent_rollover.rs`, `blend_corner/rollover.rs` | tangent_rollover.rs full_length_rollover_builds#* |
| ViaSetback End(OnEndFace) `Crowded` | 15 | 4 | BL14h | T9 B6 | `blend_corner/setback.rs` + `blend_setback/{spring,qp,scale}.rs` | 14755-round-between-cone-and-plane-chamfers, 15505-chamfer-end-cap-... |
| ViaSetback Turn(Mitre) `NotPlanar` (+1 Ball) | 11 | 0 | BL14h | T7 B4 | `blend_setback/{curved,spring,face_plane}.rs` | 1080-fillet-sloped-basin-1-mm-rim-r4-4-edges |
| ViaSetback Ball `Section` | 2 | 0 | BL14h (G2 rail trim) | B1 unsupported 1 | `blend_corner/ball.rs` | cov-fillet-g2-corner-beside-a-cylinder |
| Geom RibNeedsGeneral | 13 | 4 | BL7n / BL38 | T10 B3 | `fillet_geom/p1..p6.rs` (end ribs) | 1207-fillet-concave-arc-at-boss, 16654-fillet-tube-joint-across-a-chamfer-crease-r1 |
| Geom RibTrace (`Unresolved`) | 7 | 1 | BL7n / BL38 | T5 B2 | `fillet_geom/p*.rs`, `fillet_intersector.rs` | 1207-fillet-straight-edge-ending-on-boss, 16654-fillet-drum-rim-under-a-box-... |
| Geom RunOut | 7 | 5 | BL35s | T3 B3 R1 | `blend_corner/end.rs`, `session/insertion/curves.rs` | 1080-chamfer-sloped-basin-1-mm-rim-half-its-width; replay round_end_past_side_edge |
| Corner Turn (Mitre/Swept) | 8 | 4 | BL9n / BL38 | T7 B1 | `blend_corner/chamfer.rs` (mitre), `blend_corner/swept.rs`, `piece.rs` | 3779-chamfer-all-spline-spans, 1080-chamfer-equal-slope-basin-* |
| Corner Mixed | 7 | 0 | BL11 / BL35j | B7 | `blend_corner/mixed.rs`, `mixed/algebra.rs` | report-fillet-concave-arc-and-front-top-edge-together-* |
| Corner Join(Cliff) | 6 | 0 | BL12 | T5 B1 | `fillet_cliff_overflow.rs`, `session/cliff_overflow.rs` | 12060-chamfer-closed-shoulder-at-tangent-seam, 12034-round-loft-square-to-circle |
| Corner End(RunsOut) / AtSmooth | 2 | 8 | BL10 | T2 | `blend_corner/end.rs` (`end_at_smooth_vertex`) | 4174-fillet-cylinder-base-arc-ending-at-block-edge |
| trace Undecided (NURBS crossing) | 9 | 0 | BL37 | T2 B5 R2 | `fillet_solver/p5/recovery.rs`, `fillet_intersector.rs` | 11991-round-cylinder-edge-ending-on-a-round-tangent-line, 1207-...-partial-chain |
| trace Rail KnotLine | 7 | 0 | BL45 / BL45b | T1 B6 | `fillet_solver/p5/rails_fit.rs` | 1213-round-end-circle-of-bent-tube, 15858-round-circle-loft-larger-end-rim |
| trace TangentEnd | 8 | 0 | BL52 / BL46 / BL52b | T1 B6 R1 | `fillet_geom/tangent_end_rib.rs`; chamfers `session/two_offsets.rs` | 14283-chamfer-tangent-bore-edges, 16654-fillet-equal-tube-tee-pinched-at-the-sides-r2 |
| trace Station / Procedural / NoSeries | 3 | 0 | BL37 | B2 R1 | `fillet_solver/p5/*` | 851-fillet-top-front-then-upright, cov-fillet-g2-mixed-corner |
| Trim (failed) | 4 | 0 | BL33 (BL39) | T2 B2 | `session/original_trim.rs`, `trim_at_creases.rs` | cov-fillet-exact-oblique-plane-cylinder-rim-r2, cov-junction-tee-offset-round |
| Turn swept (`BL15: turn swept`) | 2 | 1 | BL15 | T1 R1 | `blend_corner/swept.rs` | cov-fillet-turn-swept-boss-base-r1 |
| Refused, truth expects it | 4 | 17 | n/a (correct) | R4 | `blend/room.rs`, `round_room.rs`, `band_room.rs` | 2893-...-past-the-wall-refused |

### Causes with no owning row

1. `TooLarge` refused where the pin builds to truth (2 calls: `every-fillet-after-fillet-front-r3-then-vertical-r2#3` asks 2, scx says it fits 1.49998; `4782-fillet-two-end-verticals-past-a-full-round#3` the pin refuses, correct). BL42 covers only Failed to Refused naming, not a wrong refusal. Proposed **BL55**: the room check after an earlier fillet (the fit is measured on the already-rounded body) refuses a size the pin builds to truth; find which of the two is right by closed form, then fix.
2. Law round on a cone and G2 section beside a curved support build a wrong body (the two MISSED calls above). They are KNOWN with no row (BL21 names G2 only as re-capture). Proposed **BL56**: law round section as the characteristic circle of the ball family (centre c - (r r'/|c'|^2) c', Hoschek-Lasser, Varady et al.), and the G2 EqualArea section's second-order jets (80 "BL21 as built" notes).
3. `5300-fillet-tube-rim-as-wide-as-its-wall#3` contract `Undecided` (zero-width rim face left, and `face_unbounded` on 5 others, 80 BL18 note 1). Proposed **BL57**: a rim whose width is the wall drops its zero-width face; loop sense written right where a rail is a whole circle.
4. Replay `no edge at [60.0, 39.79, 16.0]` (ladder_021, 1 row): a fixture whose pick no longer resolves after the earlier round; a test-input bug, not a blend cause. Proposed **BL58** (Sonnet): re-derive the pick from the built body.
5. Replay `#fit` 2.6e-7 differs: folded into BL42 (sizes at the limit), no new row.
6. `851-fillet-arc-then-top-front#3` input (`finish: Unfinished`): BL38's "record build" bucket; unchanged, no new row.

### Open

- Rows to land first by volume (pin builds to truth): BL36 (about 38 tf + 3 rp), BL14h (28 tf + 4 rp), BL7n/BL38 (20 tf + 5 rp), BL25 (17 rp), BL9n (8 + 4).

## BL58 as built (11-30)

Test-input fix and a closed-form check; no library change. Only `crates/scx-difftest/tests/diff/t_blend_replay.rs` and `blend_replay_count.txt` changed.

### 1. ladder_021: the pick

- The pin's `pick` (`issue_2656_blend_regressions.rs`) takes the edge nearest the point, accepting up to 0.5. The replay's `edge_at` demands 1e-9 (its doc said "as the pin's edge_at", which it is not). The test's three r2 chain points are SolidCraft golden coordinates that lie off the built edges: (60, 39.7913, 16) is 0.105 from the right face / r5 cylinder edge (the true edge there is y = 35 + sqrt 24 = 39.899), and the third is 9.6e-4 from the r3/r5 seam. After the two earlier rounds nothing lies within 1e-9, so the replay never reached the third round.
- Fix: `edge_near` (nearest within 0.5, as the pin) and `Step::RoundNear`, used only for ladder_021's third step. Other rows keep the exact pick. The case's points are unchanged (they are the pin's golden values).
- Result: all three edges resolve (the upright, the arc up the r5 round, the seam), and the case now reports its real cause, `unsupported plan_trace_trace_tangent_end` (BL52 territory). It is not built, so no volume is compared yet; its truth stays 47589.771046 at 1e-8.
- Adversarial check: nearest-within-0.5 could pick a wrong neighbour. The next-nearest edges are at 1.02 (point 2) and 2.53 (point 3), so the pick is unambiguous here; `edge_near` is not used elsewhere.

### 2. `a_chamfer_too_large_is_refused_with_the_distance_that_builds#fit`

- Closed form: wall 30 x 2 x 10, both long top edges chamfered d: the cross-section loses two triangles of d^2/2, the chamfers end on planar end faces, so V = 600 - 30 d^2. At d = 1 - 1e-6 that is 570.00006. **The truth is right.**
- **The body is wrong.** Printed through a throwaway `eprintln` (removed): the built body has 7 faces and 10 vertices, and the top face is gone. Per end it has one top vertex (y = 0.999999, z = 10) where the truth has two (y = 0.999999 and y = 1.000001): the second chamfer's top vertex collapsed onto the first, so the right chamfer face ends at (0.999999, 10) instead of (1.000001, 10). Volume 569.99991, 1.5e-4 low (2.6e-7 relative): an asymmetric, wrong body that still passes the contract.
- Sweep of 1 - d with the same code: 1e-4, 1e-3, 1e-2 and 0.3 build exact to 1e-13; 1e-5 builds no body (nothing printed); 1e-6 is wrong as above. So the defect is a remainder face narrower than about 2 x the linear resolution (here 2e-6 wide).
- Tolerance not loosened. Proposed **BL59** (Opus): a chamfer or round that leaves a sliver face (width at the vertex-merge resolution) must either build both top vertices, drop the sliver symmetrically (a ridge, whose volume error is then about 1e-12), or refuse `TooLarge`; never merge one vertex asymmetrically. Starting point: the pin's behaviour at this size (not read yet).

### Counts

- Blessed file: one line changes (ladder_021: "no edge at ..." to "plan_trace_trace_tangent_end"). The run reports 239 rows as before: built 160, unsupported 61, refused 17, differs 1.
- No library code changed, so no work counts apply.

## BL52b as built (11-30)

**Scope landed.** Doc only, a measured design sub-step. No code changes and no outcome changes. The six tangent-end round calls keep their named refusal `trace_tangent_end` (the 16654 drum rows fail on BL7n first), because no endgame could be certified in this sitting. Chamfers are untouched (BL54).

**What the pin does.** The pin's fillet solver traces the intersection of the two offset surfaces with an uncertified marcher. At a tangent end it reverses the trace, so the march starts at the regular end and runs toward the tangent point (`c3_trace_start`). On reaching a point whose offset normals are parallel to within `100 * EFF_ZERO`, it marks the point `TangentPoint`. It reuses the previous point's direction there, or takes a one-sided finite difference with step `1e-3` and orients it by the cross product of the normals stepped off. The trace then stops at the tangent point, and a lone tangent point flushes to a degenerate curve. Where the rails meet at the edge's vertex, it picks the branch from the regular end and the edge tangent, because there "the offsets admit multiple intersection directions".

Pin outcomes on the targets:

| Call | Pin outcome | Truth check |
|---|---|---|
| `report-fillet-edge-tangent-at-one-end-into-cylinder#3` | builds, V = 9399.38 | inside truth [9395, 9622] |
| `report-peg-front-round-then-concave-round-r2#3` | builds | — |
| `report-peg-front-round-r1-5-then-concave-round-r3#3` | builds | — |
| `cov-junction-tee-equal-round#3` | builds | — |
| `16654-fillet-equal-tube-tee-pinched-at-the-sides-r2#12` | builds | — |
| `cov-junction-y-junction-120-round#3` | refuses ("round too small to change the part") | — |

The two `16654-fillet-drum-rim-under-*` rows also build in the pin. In scx they fail earlier, on BL7n `geom_rib_trace`, not on the tangent end, so they are out of BL52b's scope and stay with BL7n.

**Why we leave the pin's method.** It is unsound at the end it must reach. Near the tangent end the station system has a near-double root: two branches cross in an X. An uncertified step there, especially a `1e-3` finite difference, can land on the other branch, and nothing detects it. Our refusal stands until a certificate covers the end. The pin's ordering survives as the starting point: march from the regular end toward the tangent point, and pick the branch from the regular end.

**Measurement.** The refusal was lifted locally, in an uncommitted measurement build, so the existing certified march could be run on each target:

| Call | Where the certificate stops | Named refusal |
|---|---|---|
| equal-tube-tee | 2.2e-7 short of the end | `trace_rail`, Krawczyk proves no box |
| tee-equal | 2.1e-7 short | same |
| y-120 | 1.3e-7 short of `t = π` | same |
| edge-tangent-into-cylinder | 3.6e-5 short | `trace_rail`, "the station's series is not enclosed" |
| peg-front r2 | 3.6e-5 short | same |
| peg-front r1.5/r3 | 5.1e-5 short | same |

So with the guard off the march stays sound. It never produces a wrong body, it only stops short of the end.

There are two failure modes:
- **Tee and Y calls.** The Krawczyk box can no longer contract. The step size goes as `h ~ θ⁴`, where θ is the angle between the faces, and the stall happens a few tenths of a micro-unit short of the end.
- **Peg and edge-tangent calls.** The cubic Hermite remainder's series is no longer enclosed. This happens about 1000 times earlier, at about 4e-5.

**Options weighed (proposed ruling).**

*A. A certified blow-up endgame.*
- **Construction:**
  - Change variables to `x = x_e + s ξ` and `t = t_e − s`.
  - Divide the tangent-plane rows by `s`, the normal row by `s²` and the plane row by `s`.
  - At `s = 0` the system becomes three linear equations plus a quadratic with two simple roots, so it is regular there.
- **For:** it is the textbook endgame for a singular end in numerical continuation (Morgan, Sommese and Wampler's power-series endgame; Sommese and Wampler, *The Numerical Solution of Systems of Polynomials*, ch. 10). It keeps the march regular right down to `s = 0`. It also tells the branches apart: the two roots of the quadratic are separated at `s = 0`.
- **Against:**
  - The end point `x_e`, the end parameter `t_e` and the normal `n` are known only in floating point. A residual of `δ` divided by `s²` is unbounded as `s → 0`, so the centred enclosure has to carry `x_e` as an interval and be second order.
  - That needs either third surface derivatives, or a nested dual over the `Ser` series ring already used by the face net.
  - The face net needs the same endgame.
  - It is the larger build: about 600 to 900 lines across station, rail and net.
- **Adversarial check:** could the closing interval `[0, s_lo]` hide a jump to the other branch? No. Both roots of the quadratic are simple at `s = 0`, so a Krawczyk test on the blown-up system over `[0, s_lo] × Ξ₁` proves a unique root on branch 1 all the way down, provided Ξ₁ excludes Ξ₂. That is exactly the part the pin cannot show.

*B. The pin's march, certified afterwards (the coordinator's cheaper option).*
- **Construction:** trace toward the tangent point as the pin does, then run a Krawczyk or interval check on the produced piece, and refuse by name if it fails.
- **For:** it reuses the pin's algorithm, and the certificate is a check rather than a new march.
- **Against:** the check runs Krawczyk on the same unblown system, and that test is what stops our own march at 2e-7 and 4e-5. An after-the-fact check on a traced piece faces the same near-double root, so it can certify no more of the piece than the march already does. It can never cover the last `s_lo` gap, so it makes none of the six pin-built calls sound. Tracing first is also not cheaper: the certified march already produces the certified spans.
- **Adversarial check:** could a larger box rescue B? No. Near `s = 0` the box must hold both branches or neither. When it holds both, the uniqueness proof fails, and that proof is the soundness claim.

*C. Closing the last gap by tolerance.*
- **Construction:** stop the certified march at `s_lo`, then close the gap to the vertex with a straight piece. This is sound if every root of the station system at any `t` in `[t_e − s_lo, t_e]` lies within `K s_lo` of `x_e`, and `K s_lo` is below the model tolerance.
- **For:**
  - It needs no branch identity, because both branches converge to `x_e` at the rate `s`.
  - It needs no new march.
  - On the tee and Y calls, `s_lo ≈ 2e-7`, so `K s_lo` is sub-micron for any modest `K`.
- **Against:**
  - Certifying `K` takes a root-exclusion proof on the shell `K s ≤ |x − x_e| ≤ R`. That proof needs the same second-order normal-row bound as A, so most of A's difficulty remains.
  - It cannot serve the peg and edge-tangent calls, where `s_lo ≈ 4e-5`.
  - It closes rails but not the face net.
- **Adversarial check:** is a straight closing piece a wrong body within tolerance? Only if `K` is proved. An estimated `K` would be the pin's unsoundness by another route.

**Ruling proposed.** Build A. Treat C as A's first increment for the tee and Y calls: one closing box on the blown-up system, with its normal row enclosed by a nested `D1<Ser>` dual. Reject B, because it adds no certified reach. Keep `trace_tangent_end` until A lands.

y-120 matches the pin's refusal ("too small to change the part"). Its truth check (invariants only) cannot tell a sub-micron round from none, so it stays refused even after A until a truth for it exists.

**Work counts.** None added; no code changed.

**Checks.** None run beyond the measurement, because the docs-only change compares no code. t_fillets and t_blend_replay rows are unchanged, as no code changed.

**Sources.**
- The pin: fillet solver `c3_trace_start` and the tangent-point step, the surface tracer's `test_point_base` and `flush_curve`, and the `tangent_end_rib` module.
- Sommese and Wampler, ch. 10 (endgames).
- Morgan, Sommese and Wampler, "A power series method for computing singular solutions to nonlinear analytic systems" (Numer. Math. 1992).
- Neumaier, *Interval Methods for Systems of Equations* §5 (Krawczyk).
- Hoschek and Lasser §14 (rolling-ball blends at tangent edges).

**Open.**
1. Option A in station.rs: the blown-up residual, with `x_e` as an interval and a `D1<Ser>` normal row.
2. Rail spans to the vertex.
3. The face net to the vertex.
4. The insert end kind for rails meeting at a vertex.
5. Truth checks:
   - the edge-tangent call against its volume interval;
   - tee-equal, equal-tube-tee and the peg calls against a fine mesh.

Items 1 to 5 are the remaining BL52b work. The 16654 drum rows wait on BL7n.


## BL45c as built (11-30)

**Scope landed: the gate and the certified crossing `P` as a public mechanism; the rail's split at the crossing is Open.** The brief's gate (prove `P` contracts on the 7 `rail_knot_line` calls) passes. The crossing proof is in `scx_surface::blend` as `Blend::knot_crossing(KnotLine, &Station) -> Result<KnotCrossing, RailError>`, with truth tests. The trace does not call it yet, so no outcome or count moves: the 7 calls keep `rail_knot_line` with identical text.

**What the pin does (kept as the shape, left as the proof).** At a `C0` knot the pin's rail march places a sided station at the crossing. It finds the crossing parameter by a secant search on the before/after solves (`ai_before`/`ai_after`, `solve_before`) and builds sided Hermite data either side (`hermite_points_sided` in `form.rs`). `crosses_knot` detects the crossing with a 1e-9 margin, and the rail joins the two pieces at a `C0` knot. It builds all 7 calls with no certificate. That is unsound per "80 BL45b as built": across a full-multiplicity knot the one-sided systems miss the pivot configurations. Kept: the structure, meaning one crossing station, one-sided spans either side and a `C0` joint (step 2 below follows it). Left: the f64 secant crossing, replaced by the proved box `P`, because it is unsound.

**Built.**
- `Patch::at_from(surface, m, [Approach; 2])`: a patch homed per axis on the piece below or above `m`. On a knot line, `Below`/`Above` reach the two pieces that meet there. `Patch::at` now delegates to it with `Above` on both axes, which is the same piece as before.
- `Jet::hull`: the componentwise hull of two jets. Every convex combination of the two pieces' polynomials has its jet inside it.
- `KnotLine { support, axis, knot }` and `KnotCrossing { t, x }`, both public.
- `Blend::knot_crossing`:
  - The pinned system is the station's four equations with the line's support's foot held at the knot. Its unknowns are `t` and the three other feet's parameters. Its `t` column comes from dual numbers over the spine's enclosed derivatives (`enclose_derivs_over::<2>`), not from a divided difference.
  - The crossed support's foot is the jet hull narrowed by the crease rule below. The other support is read on its single piece.
  - It runs f64 Newton on the mid system, then `krawczyk_region` about that root.
  - Errors are `RailError::KnotLine` (a box met another line) and `RailError::NoBox` (no convergence or no contraction, or a support other than 0 or 1).
- **Crease normal (new; departs from BL45b's plain hull).** On the line the pieces share `p`, `S_u` and `S_uu`. So the family `S_θ` has normal `(1-θ) n_lo + θ n_hi`, and its unit normal lies on the arc from `m_lo` to `m_hi`. That arc is within `1 - cos(δ/2)` of the chord. The crossed support's `m` is therefore enclosed by `hull(m_lo, m_hi) ± (1 - cos(δ/2))`, rounded outward and intersected with the jet hull's `m`. The other foot parts (`su`, `sv`, `mu`, `mv`) come from the jet hull. The plain hull normalises a hulled `S_v` whose length jumps across a `C0` knot, so it spreads `m` by the relative length jump. On the 7 calls that made `P` up to 1e5 times wider.

**Gate (the 7 calls, from the station at which `rail_knot` failed, every interior breakpoint within 1e-2 of a foot).** Every case contracted. With the plain jet hull (first run), the cubic lofts had a `P.t` width of 1.6e-5 to 1.6e-4 and region widths up to 3e-3. With the crease foot:

| call | line | `P.t` width | region max width |
|---|---|---|---|
| `15858-round-spline-loft-equal-sections-rim#4` (station on the line, `t = 6`) | support 0, `v = 6`, mult 3/3 | 3.8e-13 | 7.4e-11 |
| `15858-round-circle-loft-larger-end-rim#4` (`t = 0.5`, on the line) | `v = 0.5`, 2/2 | 1.3e-14 | 6.5e-11 |
| three cubic `15858` cases (spline-loft larger end, chamfer, `7e-11`) | `v = 6`, 3/3 | 8.8e-11, 1.1e-11, 7.4e-11 | 1.5e-9, 2.5e-10, 1.3e-9 |
| `15858-...-normal-jump-7e-9#4` | support 1, `v = 6`; crossing `t ≈ 6.0000442` | 1.0e-9 | 1.7e-8 |
| `1213-round-end-circle-of-bent-tube#3` | support 0, `v = 0.5`, 2/2; crossing `t ≈ 0.50039` | 6.6e-15 | 6.5e-11 |

**Step 1 (named refusal) needs no code.** Every `in_piece` check inside every proof box already refuses a crossing by name (`rail_knot_line`, "a NURBS support's knot line is crossed"), and the face net marks such spans `Undecided::Break`. That is sound today. A classification step that names the line but keeps the identical text would add code with no effect, so it waits for step 2, which consumes it.

**Truth tests** (`blend/station/tests.rs`). The setup is a round between a plate creased along `x = 1/2` (degree 1, knot of multiplicity 1 = degree, so `C0`) and the plane `y = 0`, on the spine `(t, r, r)`.
- A flat plate (a smooth knot line) is crossed at exactly `t = 1/2`, with the foot at `(1/2, (r+1)/3)`. `P.t` is under 1e-9 wide, from stations at 0.49, 0.5 and 0.51.
- A crease by `δ` ∈ {1e-9, 1e-6, 1e-3}, convex and concave: `P.t` holds the whole closed-form run on the crease, `[1/2, 1/2 + r sin δ]` (convex) or `[1/2 - r sin δ, 1/2]` (concave), and is less than twice as wide.
- A sharp crease (0.5 rad) is proved or refused by name, never wrongly, and a support index of 2 is `rail_no_box`.
- `Patch::at_from` reaches both pieces' slopes on the line, and `Jet::hull` holds both and their shared point.

**Work counts.**
- Existing paths: no added work. `Patch::at` is the same lookup with the same piece, the trace and net are unchanged, and the difftest is unchanged (below).
- New code, per crossing: one f64 Newton solve on the 4x4 mid system (a few iterations) and one `krawczyk_region`, at most 8 widenings, each one hulled evaluation of both supports' pieces. That is the same order as one `rail_knot` proof. On the 4 truth tests the whole run takes 0.02 s.

### Decisions (proposed rulings)
1. **Crease foot over the plain jet hull.**
   - For: it is sound by the arc argument (the normal of every `S_θ` lies on the arc), and it is tight. `P` shrinks from 1e-4 to 1e-11–1e-9 on the cubic lofts, which is what makes the `σ` margins of step 2 negligible.
   - Against: it is one more enclosure rule to review, and it uses that the pieces share `S_u`, which holds only on the line, i.e. only for the pinned coordinate exactly at the knot.
   - Adversarial check: `P`'s boxes always hold the pinned coordinate exactly at the knot (`KnotLine::feet` inserts it as a point), so the shared-`S_u` premise holds on every box the test evaluates. Where the arc and the hull disagree (empty intersection by rounding) it falls back to the hull's `m`, which is sound.
2. **Public `Blend::knot_crossing` before the trace uses it.**
   - For: it exposes the mechanism (04 §1), it is testable against closed forms on its own, and it is the clean sub-step at the brief's gate.
   - Against: it is public API with no caller in the crates yet.
   - Adversarial check: could it certify a wrong crossing? Krawczyk with interval coefficients encloses the root of every member of the family that it proves. The convex and concave truth tests check that whole solution set against the closed form.
3. **Step 2 design (for the next builder; not built): side blends via `NurbsSurface::split`.**
   - Build the near and far blends with the crossed support replaced by its piece below or above the knot, which is an exact split at a full-multiplicity knot with no insertion.
   - `solve_from`, `rail_knot`, `rail_span` and `feet_coefficients` already read past a domain end as the end piece's polynomial, so they continue `F_lo`/`F_hi` across the line unchanged.
   - Set `t* = P.t.mid()`. The near span runs `cur → t*` on the near blend and the far span `t* →` on the far blend. The `Tracer` holds its `Blend` by value, so the march switches blends at `t*`.
   - Add `σ_i = width(P.x_i) + (L_lo,i + L_hi,i)·width(P.t ∪ {t*})` to both spans' deviation, with `L` from `feet_coefficients` order 1. Add `|x_far(t*) - x_near(t*)|` to the far span, because `rail_curve` drops the next span's `p0`.
   - Check that the spans' proved ranges cover `P.t`, and that `u_j'` has a strict sign over each span. Otherwise refuse `rail_knot_line`.
   - For: no refactor of homing, and it reuses every proof. Against: a third and fourth `Blend` per crossing (two `Arc` surfaces), and the far span's `t*` start is an f64 mid inside `P.t`. Adversarial: the split pieces must equal the original pieces' jets bit for bit, which needs a test.

### Sources
- "80 BL45b as built" (the design and its sources).
- Neumaier, *Interval Methods for Systems of Equations* §5: Krawczyk with interval parameters encloses every member's root.
- Piegl and Tiller, *The NURBS Book* §2.2 and §5.3: continuity at a knot of multiplicity `k`, and splitting at a full-multiplicity knot without insertion.
- Patrikalakis and Maekawa §5.8: marching with a pinned parameter.
- The pin's rail march at `C0` knots (`form.rs` sided Hermite, the secant crossing), read as the structure to keep.

### Checks
- fmt: clean.
- `cargo clippy -p scx-surface -p scx-blend --all-targets -- -D warnings`: clean after the last fix.
- `xtask lint`: clean.
- Full unfiltered nextest of scx-surface, scx-blend, scx-boolean and scx-make: 1674 tests, 1671 passed and 3 failed.
  - The 3 failures are `scx-boolean::api_cases arcs_tangent_to_bowing_past_or_grazing_a_coplanar_box_face_join`, `scx-boolean::ops_cases a_bore_starting_at_a_clipped_spheres_rim_opens_the_bottom` and `scx-make::relations a_sweep_of_a_moved_body_is_the_moved_sweep`.
  - All three also fail at the base `ee2cd357`, so they predate this branch.
- New truth tests: 4 of 4 pass.
- Difftest `t_fillets`: 307 calls. The outcome table is byte-identical to the BL45b baseline, outcomes and work units both, with no changed row.
- Difftest `t_blend_replay`: 239 cases, `{built 160, differs 1, refused 17, unsupported 61}`, passes.

### Open
- Step 2 as in Decision 3:
  - side blends, near and far spans with `σ` and the joint gap;
  - the one-sided `rail_knot` for a station on the line (the two `[t, t]` cases);
  - the `u_j'` sign and coverage checks;
  - the trace wiring in `march`, `knot_free` and `k0`;
  - `rail_curve`'s `C0` doc;
  - `leave.rs` seeds for two knots at one `t`;
  - a split-pieces-equal test.
- BL45d (the face net's split) after it.
- bbench was not run, since no existing path's work changed (the fillets table's work column is identical).
- The 7 calls stay `rail_knot_line`.
## BL57 as built (11-30)

Scope: `5300-fillet-tube-rim-as-wide-as-its-wall#3` built to its volume truth but failed the contract
(`Undecided`). The round is as wide as the tube wall, so both rails land on the two circles of the top
annulus and the annulus is left a ring of no width. The other `face_unbounded` bodies of 80 BL18 note 1
(a rail that is a whole circle) were already fixed by 80 "BL18b as built" (the importer's analytic
sense, not the insert). The three native tube cases below show the insert writes whole-circle rail
loops in the right sense once the ring is gone, so no separate loop-sense change was needed.

What the pin does: when it imprints a curve onto a face that already has an edge between the same
vertices along the same curve within tolerance, it reuses that edge rather than making a second one
(solidcore `topology/proto_topology/p2.rs`, the "one edge or two" note; `face_coincident_edge`,
`SmTools::FindCoincidentEdge`). On 5300 its body has 4 faces, 7 edges and 4 vertices: the top annulus
is gone and the round meets the inner wall at its rim. Kept: we reach the same body in the insert, by
extending the BL33 strip merge (`consume`: `coincident`, `merge_vertex`, `merge_edge`) to a ring of two
closed one-use loops. Departed only in where it runs: a pass after the rails over the supports whose
rail closed on itself, rather than a lookup at every imprint, which keeps the cost off every other call.

Built (`crates/scx-blend/src/insert.rs`):
- `rails()` notes a support whose new rail edge closed on itself (one new edge, both ends one vertex).
- `rings()` runs after `consume()` over those supports only. If the face is two loops of one closed
  edge each (`ring_pair`) and the two edges lie on one curve (`on_one_curve`: the 1/4, 1/2 and 3/4
  points of one lie on the other within the BL33 reach `4*tol + bound`), the face is removed, the seam
  vertices merged (corner over new over input) and the edges merged (an input edge outlives a new one,
  else the lower id).
- `InsertError::Ring { face }` (`blend_ring`, `Unsupported`): the named refusal for a ring whose seam
  vertices are farther apart than the reach. It landed first in its own commit, so no build of the
  branch returns the failing body.
- `coincident` split into its end test and `on_one_curve`; unchanged for the BL33 strips.

Decision (proposed ruling): merge the ring in the insert, as the pin reuses a coincident edge, and
refuse by name only when the seams disagree.
- For: the same body as the pin and the truth (4 faces); reuses the proven BL33 merge; runs only where
  a rail is a whole circle; the refusal means no contract-failing body escapes.
- Against: a ring whose two seams sit at different angles is refused, not built (splitting the kept
  edge at the other seam would build it).
- Adversarial check: could a real face with width be taken for a ring? No: both loops must be single
  closed edges and sampled points of one must lie on the other within the reach, so any face wider
  than the reach keeps both edges. Could the merge keep the wrong edge? Both lie on one curve within
  the reach, so either carries it; the input edge is kept so later picks by input edge still resolve.
  Repeat runs are bit-equal (record encode).
- Sources: the pin (above), 80 "BL33 as built", 80 "BL18b as built". No outside source was read: the
  design is the pin's reuse rule plus our own merge, and nothing in it was left open.

Truth tests (`crates/scx-blend/tests/rim_full_width.rs`; tube of radii 9 and 10, 20 high, size 1;
Pappus): outer rim round V = 362π − π/3 + 4.5π² (the case's 1180.6226), A = 761π + 9π²; inner rim round
V = 360π + π/3 + 5π², A = 759π + 10π²; outer rim chamfer V = 380π − 29π/3, A = 759π + 19√2π. Each checks
Solid, the contract, V and A to 1e-9, 4 faces, no plane left at the rim, one rim edge at the other
radius, and a bit-equal repeat. All three failed `Undecided` before, `Ring` with the refusal commit, and
pass with the merge.

Corpus (t_fillets, base ceb81d28 against bl57): one call changed outcome, 5300 (was `built [truth]
contract: Undecided`, now `built [truth]`). No call is worse. `fillets_count.txt` re-blessed: besides
5300 it picks up four 22186 rows that already read `setback` (Crowded) at the base commit; the file had
not been re-blessed since. t_blend_replay is unchanged (count file identical). KNOWN: the 5300 entry is
removed. `VARIANTS_KNOWN` is narrowed from `5300...#3 *` to `5300...#3 far`: mirrored, scaled x0.3,
scaled x3 and turned now hold; `far` still keeps two vertices 1e-15 apart (MR1j).

Work (`w=` budget charges per call, t_fillets): 32 calls changed. 31 gain +1 to +3, one charge per
whole-circle-rail support, +60 in all (for example 1191 73 to 76, 16019 r50 30 to 32,
every-hole-top-rim-r1 50 to 52). 5300 falls from 20702 to 9408. The corpus total goes from 282818 to
271584. Calls with no whole-circle rail are bit-equal.

bbench (brep-bench at fd392175, groups fillet and chamfer, no pin): the same outcome table before and
after, 59 built and 6 refused, 4 cases with no recipe. No bench case has a rim as wide as its wall.

Checks: `cargo nextest run -p scx-blend` (unfiltered) 232 passed, 1 skipped; difftest
`fillets_corpus_progress` and `blend_replay_progress` pass; `wide_fillets_corpus_transformed`
(`SCX_FILLETS_ONLY=5300`) passes with the narrowed entry; fmt, clippy (`-p scx-blend -p scx-difftest
--all-targets -D warnings`) and `xtask lint` clean after the merge of main.

Open:
- A ring whose seam vertices differ by more than the reach refuses `blend_ring`; build it by splitting
  the kept edge at the other seam (none in the corpus).
- `5300...#3 far` (MR1j, coincident vertices 1e-15 apart) stays known.

## BL54 as built (11-30)

**Outcome.** Part 1 is built. A held-setback chamfer now refuses by name (`trace_leaves_wedge`) unless a certified proof shows its section wedge keeps one orientation along the whole march. No corpus chamfer changes. Part 2 is ruled, not built: chamfers on curved supports should keep **fixed offsets**, the pin's convention, which both curved-support truths use. The build is large, so it is split into the follow-up rows below.

### Part 1: the fold check

- **The criterion.** In a section the held chamfer measures each setback back from where the supports' tangent lines at the feet meet. That point is the wedge's corner while the lines cross the way the edge's own do. Once the support normals turn through parallel, the point lies past the chord: the feet have left the wedge and the chord can cut the faces.
  - The orientation is D = (n₁ × n₂) · T, with n_k = S_u × S_v of each support at its foot and T the spine's tangent. The face sides and the normals' lengths only scale D, so the sign is all that matters.
- **Why it is a proof, not a sample.**
  - Each rail span (`Tracer::knot_at`) encloses n_k by `normal_over` over the rail's cell, which holds the exact foot's parameters.
  - T is enclosed by the spine's control hull over the span's t-interval (`Curve::enclose_jet_over`).
  - If the interval D excludes zero, the sign is constant over the span. Spans share their knots, so the sign is the seed's along the whole march. A span whose enclosure reaches zero refuses (`TraceError::LeavesWedge { edge, t }`, Unsupported). That refusal is conservative: it can refuse a chamfer that is in fact fine, but never builds one that folds.
- **The hull matters.** With the interval evaluator (`jet_over`) for T, the traced elliptic hole rim (`hole_rim::an_equal_chamfer_on_a_traced_hole_rim…`, bbench `elliptic-hole-rim`) refused: over Δt = 0.04 the tangent box was x ∈ [−5.5, 3.1], so D ∈ [−27.8, 50.2] though the true D stays near +9. The two bbench sector-rim chamfers also timed out under the loose box. With the control hull, all three build as before.
- **Model findings (scratch Python, not committed).**
  - In 2D, over 160155 random cases, a held chord never folded while det > 0. Every fold had det < 0, that is, after the tangent lines turned through parallel. This is the basis of the criterion.
  - **Correction to BL52a.** On 14283, D keeps its sign all the way down. It goes to zero much faster than the edge's own det, and the held feet run away *along* the edge (up to about 10 mm in this model; BL52a measured up to about 14 setbacks); they do not fold out of the wedge. BL52a's "leaves the wedge from z ≈ 13" is not confirmed. 14283 stays refused for BL52a's other reason: there is no regular station at the tangent end, and the held body is not the truth.
- **Corpus search: no wrong bodies found.**
  - t_fillets: `fillets_count.txt` is identical before and after. The only held-setback chamfer that builds is `4332-two-distance-chamfer-of-spline-rim`. It passes the proof, and its volume is the same with held setbacks switched off, so its wedge is effectively constant.
  - t_blend_replay: `blend_replay_count.txt` is identical. No replay case reaches the held branch.
  - bbench chamfer: 27 built and 1 scx, before and after, row for row.
  - scx-blend tests: every held chamfer (elliptic rim, traced hole rim, sector and ball rims) passes the proof and builds as before.
  - So no chamfer that builds today has its feet out of the wedge.
- **Added work.**
  - Two budget units per span, on held-setback chamfers only.
  - 4332: 7127 → 9333 units (+2206, about 1103 spans).
  - hole_rim and ellipse_rim tests: base and new wall times are within 1 s (75.3 s against 74.4 s for the slowest).
  - 4332 wall times were dominated by host load (6–43 s across runs), so they show nothing either way.
  - Nothing is added to rounds, exact chamfers or offset chamfers.
- **Tests.** A unit test, `trace::tests::a_wedge_is_kept_only_where_the_normals_cannot_turn_parallel`, covers turns on each side of parallel, enclosures that reach parallel, and a tangent whose box crosses zero.

### Part 2: which chamfer definition on curved supports

**What the pin does** (solidcore `blend/fillet_executive/session/two_offsets.rs`; `surface/procedural_blend/chamfer.rs`).
- The chamfer is **fixed offsets**. Its docs say: "the offsets, not the setbacks, are what the definition keeps along the edge." The sizes are turned into offsets once, from one wedge, and the surface is the round-like offset-surface wedge.
- That wedge is the chain's planar anchor where there is one (`chain_wedge`), else the narrowest wedge at the edges' middles.
- Unequal sizes are moved by `unfolded_wedge(narrowest, setbacks, widest, margin)` so that no station folds. It is bounded by a certified widest-wedge bound with `FOLD_MARGIN` times the tolerance.
- Held setbacks station by station (`stationwise`, `at_every_station`) are used only where the planes conflict, the sizes are uniform and the distances are equal.
- Outcomes:
  - 14283: the pin builds it to the truth.
  - 2893-elliptical: the pin measures one wedge at 86.43°, with offsets 1.9415 and 0.8772, the numbers the case JSON gives.

**Scoring against the truths.**

| Truth | Fixed offsets | Held setbacks (BL17c) |
|---|---|---|
| 14283 (volume 740832.7227, abs 0.03) | matches: 136.38 per edge measured at the middle, against the truth's 136.397 (BL52a mesh) | wrong body: about 24.6 per edge |
| 2893-elliptical (invariants, wedge 86.43°, offsets 1.9415 / 0.8772) | matches the JSON's own construction | does not use the JSON's offsets |
| t_fillets | no row changes either way (held on or off gives identical counts) | same |
| blend replay | never reaches the held branch | same |

**Other sources (documentation only).**
- Ansys DesignModeler: the chamfer offsets the faces and intersects them, which is fixed offsets.
- SolidWorks "offset face" chamfer: it offsets the adjacent faces, intersects them, and drops normals back to the faces (help.solidworks.com, 2017 What's New, chamfer enhancements), which is fixed offsets. Its offset-surface help adds that offsets fail past the smallest curvature radius.
- OCCT's `BlendFunc_Corde` (documentation): a chordal distance from the edge, close to held setbacks.
- AIAA 2019-1717 notes chamfers as ruled surfaces, without settling the measure.
- No public Parasolid statement was found.

**Arguments.**
- For fixed offsets:
  - both curved-support truths are fixed offsets;
  - so are the pin and two commercial kernels;
  - a fixed-offset chamfer is a round with a known ball (radius r on offset supports), so it reuses the OF1/BL4 round machinery and is well defined where held setbacks are not, such as 14283's tangent end;
  - held setbacks change no corpus row.
- Against fixed offsets:
  - the sizes hold only where the wedge was measured and drift elsewhere;
  - unequal sizes on a widening wedge can fold, which is why the pin carries `unfolded_wedge` and its certified bound;
  - BL17c's tilted-bar test expects held setbacks and would change;
  - held setbacks never fold on the 2893-type unequal sizes in the 2D model.
- Adversarial check: "held setbacks are the more natural reading of 'distance d from the edge' and users see drifting sizes as a bug."
  - The corpus truths, the pin and the documented commercial behaviour all read it as offsets.
  - A drift that matches every reference is not a bug against any of them.
  - The held reading also has no regular station at a tangent end (BL52a).
  - The objection would need a truth case that measures held setbacks on a curved support. None exists in the corpus.
- **Ruling proposed: fixed offsets, the pin's default.** Held setbacks stay only for the pin's stationwise case (conflicting planes, uniform equal distances). The Part 1 check stays as the guard for that case.

### Follow-up rows proposed (not built: each is a station-system change with its own checks)

- **BL54a.** Fixed-offset chamfers on curved supports: measure the wedge as the pin does (the chain's planar anchor, else the narrowest wedge at the edges' middles), turn the sizes into offsets once, and trace as an offset round.
- **BL54b.** `unfolded_wedge` for unequal sizes, with a certified widest-wedge bound and a fold refusal along the march for fixed offsets.
- **BL54c.** Retire the held-setback switch except for the pin's stationwise case, and update BL17c's tilted-bar test to the fixed-offset body.
- After these, 14283 needs BL52b's tangent-end endgame, and 2893-elliptical needs its blend_trim fix.

### Overlap

- The code change is in `trace.rs` `Tracer::knot_at` (the rail span path), plus a new `in_wedge`, and in `error.rs`.
- BL45b (rail knot lines) and BL53 (slow cone chamfers) also work in scx-blend's trace; `knot_at` is shared, so expect a textual merge overlap there, though not a semantic one.
- BL53: the check adds two budget units per held span, which a cone chamfer would pay only if it takes the held branch.

### Checks

- fmt: clean.
- `cargo clippy -p scx-blend --all-targets -- -D warnings`: clean.
- Full unfiltered nextest of scx-blend: 227 of 229 pass. The two failures, `identify::the_four_top_rounds_of_a_block_are_one_closed_chain_of_turns` and `identify::a_tangent_line_and_arc_round_is_one_chain_of_two`, also fail on the base (0c80c4ba) and are not caused by this change. After merging main, `identify`, `hole_rim`, `rim_full_width`, `insert` and the wedge unit test pass (37 of 37), with fmt and clippy clean.
- t_fillets and t_blend_replay counts: unchanged.
- bbench chamfer: 27 built and 1 scx, row for row as base.
- `cargo doc` of scx-blend with `-D warnings` already fails on main for links in corner.rs, geom.rs, insert.rs and lib.rs; nothing new from this change.
- scx-surface was not touched.

### Open

- The coordinator's ruling on Part 2, and the rows BL54a, BL54b and BL54c.
- BL52a's "feet leave the wedge on 14283" should read "the held feet run away along the edge".

## BL59 as built (11-30)

**Built.** A remainder face narrower than the reach now drops onto the ridge of the two planes beside it, symmetrically. Before, one of its two edges was kept, so the other plane's face ended a sliver's width off its own plane. The change is `Insert::ridge` in `crates/scx-blend/src/insert.rs`, called from `consume` (row BL33) before `merge_edge`. It applies when `consume` removes a two-edge face and the faces beside the pair are two planes that meet. It then:
- puts each end vertex where the planes' common line meets a third plane at that vertex, or else at the line's foot;
- re-ends every other edge at those vertices;
- replaces the kept edge with the line between the two new points, with its pcurves on both planes.

It changes nothing (and returns `false`) when any of these holds: a face beside the pair is not a plane, the planes are parallel, an end would move further than the reach, or an edge at an end does not pass within the resolution of its new place. The only typed errors it raises are a spent budget or a stop. New truth tests are in `crates/scx-blend/tests/sub_reach.rs`.

**What the pin does.** Probe: `blend` on a 30 x 2 x 10 block, both top edges, at 1 - d = g. The pin finishes through stitching with `remove_laminar_slivers` and tolerant edges (`fillet_executive/session/finish.rs`).
- Chamfer:
  - g ≤ 1e-5: one top vertex per end, on the top plane (y = 1 - g, z = 10), 7 faces. The volume printed is the true one.
  - g = 3e-5: builds a body that its own check marks **invalid**.
  - g = 1e-4 and 1e-3: 8 faces, exact.
- Round: 7 faces up to 3e-5, then 8 faces, all valid.

So the pin merges by tolerance, keeping one vertex, and fails at the edge of its band. We keep its idea (merge a sliver narrower than the tolerance) but not its asymmetric vertex or tolerant edge. The reason: scx records exact geometry, so a kept edge left off a face's plane is a real gap. That gap made the volume depend on the origin, and at g = 1e-5 it made the pcurve fail.

**Was today's body within PR1i's rule?** At g = 1e-6 the merged vertex lies 2e-6 from one true top vertex and 0 from the other, inside the reach (2e-5). The volume was 1.5e-4 low. The band (reach x area of the faces whose boundary moved, about 2e-5 x 42 mm² = 8.5e-4) holds it. So it passed, but only because of how wide the band is. Its error is about 150 g and depends on where the body sits, because the gap strip is open. With the ridge the error is 30 g², the ridge's own prism (3e-11 at 1e-6), and it is symmetric.

**Why g = 1e-5 built no body.** At that size the kept rail lies about 1.4e-5 off the other chamfer's plane, more than the 1e-5 resolution `pcurve_of` allows. So `merge_edge` failed with `blend_loop` ("a loop of face 7 does not close"), which `blend_with` does not pass on to `refit`, and no cause was named. The ridge puts the kept edge on both planes before the merge, so the case now builds: 7 faces, volume truth + 30 g² (3.0e-9).

**Sweep** (g is the remainder's width short of the fit; "before" is today's main; each "after" build is a sound solid with the contract passing and bit-equal on a repeat):

| case | g | before | after |
|---|---|---|---|
| wall, two equal chamfers (`#fit`) | 1e-6 | 7 faces, -1.5e-4 | 7 faces, +3.0e-11 (30 g²) |
| | 1e-5 | blend_loop, no cause | 7 faces, +3.0e-9 |
| | ≥ 1.5e-5 | 8 faces, exact | same |
| wall, two equal rounds | ≤ 3e-6 | 7 faces, exact (tangent to the top, mismatch ~g²/2r) | same (not planes: no ridge) |
| | 1e-5 | TooLarge, fits 0.99996 | same |
| | ≥ 1.5e-5 | 8 faces, exact | same |
| unequal chamfers 0.6 + (1.4 - g) | 1e-6 | -7.5e-5 | +7.2e-12 (7.5 g²) |
| | 1e-5 to 2e-5 | blend_loop | 7 faces, +7.5 g² |
| chamfer 0.6 + round (1.4 - g) | ≤ 1.5e-5 | exact | same |
| | 2e-5 | TooLarge, fits 1.39995 | same |
| one chamfer across the top (d = 2 - g) | 1e-6 | -7.5e-5 | +1.5e-11 (15 g²) |
| | 1e-5 to 2e-5 | blend_loop | 6 faces, +15 g² |
| one round across the top | ≤ 1.5e-5 | exact | same |
| | 2e-5 | TooLarge | same |
| one chamfer down a 1 mm plate's side (d = 1 - g) | 1e-6 | -1.5e-5 | +1.5e-11 |
| | 1e-5 to 2e-5 | blend_loop | 6 faces, +15 g² |
| one round down the plate's side | ≤ 1.5e-5 | +15 g² | same |
| | 2e-5 | TooLarge | same |
| every case | 2.5e-5, 1e-4 | 7-8 faces, exact | same |

Ten cases that built no body without a cause now build. Four that were off by up to 1.5e-4 are now within 30 g². Rounds at the edge of the reach still refuse `TooLarge` by name, with a fit that builds. The tests check that this is what happens.

**Decisions** (proposed rulings):
1. *Drop to the ridge rather than keep one edge, build both vertices, or refuse.*
   - For: each face stays on its own plane. The error is the ridge's prism (≤ 30 g², 1.2e-8 at the reach), not about 150 g, and it does not depend on the origin. Every vertex is within 1.5 g of its true place. It also fixes the g = 1e-5 failure for free.
   - Against: the ridge sits g above the top plane, outside the input body, by at most the reach. Building both vertices keeps a face narrower than the resolution, which PR1i says cannot be held. Refusing loses a body that is correct within tolerance.
   - Adversarial check: could the ridge lie far away when the planes are nearly parallel? Each end is limited to the reach, and the change is all-or-nothing (all checks pass before any write), so near-parallel planes fall back to today's behaviour.
2. *Planes only.*
   - For: a closed form (`intersect_two_planes` and `intersect_three_planes`). Rounds and planes meeting tangentially already agree to about g²/2r.
   - Against: a chamfer meeting a cylinder or cone at a sliver keeps today's single-edge merge. Listed as Open.
3. *The replay truth check is unchanged.* `#fit` now builds to its closed form (600 - 30 d², 1e-9) without any looser band, so PR1i's allowance is not needed there.

**Sources.**
- The pin: probe above; `finish.rs` stitch settings and `remove_laminar_slivers`.
- The tolerant-modelling ideas in the public Parasolid and ACIS documentation (tolerant edges and vertices that absorb sub-tolerance gaps), from general knowledge, not re-read for this row. The ridge is the exact-geometry counterpart: it moves the vertex rather than widening a tolerance.
- No permissive Rust kernel handles sub-reach blend remainders (truck and Fornjot have no chamfer merge), so none was read.

**Work counts.** Taken with uncommitted side-channel counters (a file append inside `ridge`, removed before the commit).
- Over the full scx-blend suite (234 tests), `ridge` ran 75 times: built 39, declined 36. It runs only after `consume` removes a face, so it adds no work on any other path.
- Each call does closed-form plane intersections, one curve inversion per edge at its two vertices (lines and circles are closed form, so no budget), and two `pcurve_of` onto planes.
- bbench (`--no-pin fillet chamfer`, release), with the ridge off and on: identical row for row (chamfer 27/0/0, fillet 32/6/0).

**Tests.** `sub_reach.rs` (4 tests):
- equal chamfers at g = 1e-6 and 1e-5: ridge vertices at (x, 1, 10 + g) to 1e-9, volume truth + 30 g²;
- unequal chamfers: truth + 7.5 g²;
- a chamfer across the top and down a plate: truth + 15 g²;
- rounds at the reach: TooLarge, and the fit builds to 600 - 60 f² (1 - π/4).

All check a sound solid, the contract, and a bit-equal repeat.

**Bugs found.** g = 1e-5 (and the sweep's sliver chamfers up to 2e-5) failed with `blend_loop` and no named cause; this is fixed. The pin builds an invalid body for the wall chamfer at g = 3e-5 (pin side only; scx builds it exactly).

**Changed rows.**
- t_blend_replay: one row, `a_chamfer_too_large_is_refused_with_the_distance_that_builds#fit` from "differs volume 2.6e-7" to "built truth"; re-blessed.
- t_fillets: no row changed by BL59. A bless on today's main moves four `22186-*#0` rows from `input` to `setback` whether or not the ridge is on, so main's file was already behind. It is left as on main (not re-blessed here).

**Check tails.** `cargo fmt --all --check` clean; `cargo clippy -p scx-blend -p scx-difftest --all-targets -- -D warnings` finished clean; `cargo nextest run -p scx-blend` (full, unfiltered): "232 tests run: 232 passed (11 slow), 1 skipped"; t_blend_replay: "test result: ok. 1 passed"; t_fillets: "test result: ok. 1 passed; 0 failed; 1 ignored"; `xtask lint`: "lint: passed"; bbench as above.

**Open.**
- A sliver between a plane and a curved face (a chamfer meeting a cylinder at its fit) keeps the single-edge merge.
- `blend_loop` from `merge_edge` is still not passed to `refit`, so a curved-face sliver past the resolution could still fail without a size named. A narrow route (Loop raised from `consume` mapped to Trim) would close that.
- PR1i's "tolerance band" has no number; this write-up used reach x moved area. A ruling should fix one.
## BL14i as built (12-01)

**Landed (sub-step: Crowded, the free cap).** A round ending at a crowded `OnEndFace` vertex, one
with more edges than one end face (two others) or row BL14h's two end faces (three) take, is built
as the pin's free cap where both supports are bounded at the vertex by a line through their rail's
foot: the plane through the vertex square to the edge, bounded by the rib at the vertex's station
and the two side lines from the feet to the vertex. New module `scx-blend/src/free_cap.rs`
(`free_cap(body, plan, v, e) -> Option<Cap>`), reusing BL10's `corner::cap` and its builder
(`Insert::add_cap`). Hooks: `classify` routes such an end `Built(End(OnEndFace))` (ball rounds
only); `geom::face` ends the run `Capped` there; `insert::once_routed` reads the cap (a small hook
in insert.rs, eight lines in the existing caps loop; overflow.rs untouched).

**Outcomes.** t_fillets: the four 22186 calls (`free-caps-on-a-through-opening`,
`inside-edge-at-rounded-pocket-opening`, `inside-round-in-a-hexagonal-socket`,
`seven-inside-edges-at-a-pocket-opening`; 9 corners) go from `setback Crowded` to `built truth`,
each volume the truth's (61817.556163, 142644.659439, 53742.967854, 144955.198454 mm^3; the
inside-edge truth is the prism `65 (4 - pi)` with a flat end, which is the cap). No other outcome
changed (outcome table diffed against the base run). `fillets_count.txt` re-blessed for those four
rows; `blend_replay_count.txt` unchanged (none of its rows reach the cap).

**Proof (Certified, exact).** The cap's region `C` (rib and spokes) lies in the triangle `T` of
vertex and feet. If no face of the body meets open `T`, the body's indicator is the same on both
sides of open `C`, so the region the round takes continues past the station and `C` is exactly
the boundary between what the round changes and what it keeps. Every face whose box meets `T`'s
box (`Brep::faces_meeting`, complete to the resolution) is shown clear of open `T` in closed form
against the cap plane `P`: a plane by its line on `P` (coplanar refused); a cylinder whose axis
lies along `P` by its at most two lines on `P`; a sphere by its touching point; a NURBS face by its
control net on one closed side of `P` (positive weights, face within the domain) with its on-`P`
control points separated from `T` by a side line or the corner's bisector-normal line. Anything
else (cone, torus, procedural, tilted cylinder, a sphere or net through `P`) is not proved and the
end stays `ViaSetback Crowded` by name. The geometry is plane, lines and the exact rib: no
approximation, so no bound to record.

**Decision (proposed ruling).** Free cap via BL10's cap, proved by the open-triangle clearance.
For: it is the pin's algorithm for these ends ("an End whose sides do not lie on the same extended
face builds a free cap bounded by its end rib and side edges", `original_trim.rs`; the cap plane at
the end rib, `blend_corner/end.rs` `create_end_cap_patch`), one implementation shared with BL10,
truth met on all four calls, and the proof is closed form. Against: the clearance test refuses
some valid caps (a face tilted through `P` outside `T` but with a tilted axis; any cone or torus
near the end); the pin's extended-face Nx1 path (`nx1_end.rs` `finish_nx1_end`) is not ported.
Adversarial check: a lip or boss whose face reaches over the cap would make the cap a face inside
material; it meets open `T`, so the end is refused. A corner face that only touches `P` at the
vertex (the 22186 sphere-like NURBS corner, whose tangent-row control points lie on `P`) passes
only because those points lie in the quarter opposite `T` (bisector test), not by tolerance.
A concave round is covered by the same argument (the indicator is void on both sides).

**Sources.** The pin (`fillet_executive/session/original_trim.rs` free cap, `blend_corner/end.rs`
end cap patch, `nx1_end.rs` multi-neighbour end); BL10's cap (80 BL10 as built); convex-hull
property of rational B-splines with positive weights (Piegl-Tiller, The NURBS Book, 4.2).

**Work counts** (side-channel `eprintln` counters in `free_cap`, removed before commit; release
t_fillets 307 calls + blend replay):

| path | before | after |
| --- | --- | --- |
| `free_cap` gate (edge count read, returns) on built `OnEndFace` ends, t_fillets / replay | 0 / 0 | 847 / 1359 |
| BL14h `two_end_faces` re-read in `free_cap`, t_fillets | 0 | 5 |
| full cap + proof (was refused before), t_fillets | 0 | 21 (9 corners: classify, geom, insert) |
| faces given the clearance test, t_fillets | 0 | 105 (5 per proof) |

The gate is one corner lookup and a length compare; no existing built call does more than that
plus, at BL14h ends, one `two_end_faces`.

**Tests.** `free_cap::tests` (4): line, point and hull clearance against the triangle, and a
cylinder tangent along a spoke versus one through the cap and one tilted to it. The corpus truths
above are the body-level checks.

**Checks.** fmt clean; `cargo clippy -p scx-blend --all-targets -- -D warnings` clean; nextest
scx-blend `test(free_cap) | test(cap) | test(end) | test(corner)`: 59 passed; difftest t_fillets
(release) 1 passed and re-blessed; t_blend_replay 1 passed; xtask lint (see hand-back).

**Bugs.** None found in existing code.

**Open.**
- The other 11 `Setback Crowded` t_fillets calls (10876, 14755, 15505 x2, 15768 x2, 3369, 4365,
  4369, the drafted peg x2) are not crowded at classify: they are BL14h two-end-face ends whose
  build fails inside and is reported as Crowded by `once`. Causes seen: `RibNeedsGeneral` (14755,
  15505, peg front-round), `Crossing` (10876, 15768, peg front-and), `Unrolled Off/Chain` (4365,
  4369), `Unrolled Leaves/Partway` (3369). Each needs its own geometry fix; the pin's Nx1 end
  (extended end-face surface, cap topology only `if mixed`) is the reference.
- `NotPlanar` springs (11) and the `Ball Section` pair (2): not started.
- A free cap whose spokes lean away (new lines on the supports) instead of running along existing
  lines is not taken (BL10's held cap).

## BL56 as built (11-30)

Row BL56: two wrong bodies, refused first, then built where the section could be made right.

**Commits.**
1. `blend: BL56 refuse two wrong bodies by name` (standalone). Both calls stop building and refuse by name.
2. `blend: BL56 take a Gn section's top jet along the normal`. Builds the G2 section to truth and removes its refusal.

**What the pin does.** The pin builds both calls to truth.
- *Law.* In `fillet_section/section.rs`, the `n == 1` branch of `NetForm::station_rows` builds the row for the law circle (`self.law`) as the ball's characteristic circle. Its centre is `c + k c'` with `k = -r r' / |c'|²`, in the plane square to `c'`. It refuses `CentresStandStill` and `ArcHalfTurn`.
- *Gn.* `fillet_section/station.rs` `gn_top_jets` replaces the jets of order `k >= n` by their normal part `N (N · C_k)`. The lower jets stay whole.

**Decision 1: the law's circle is a correct section of another round; the refusal lives in the recipe (coordinator ruling needed).**
- *Finding.* The plan called scx's law circle a wrong body. bbench says otherwise. brep-bench's `fillet/variable-radius-*` cases (edge, concave edge, obtuse edge, semicircular rim) define a variable round by circular sections of radius `r(z)` square to the edge, tangent to both faces. On the edge case that is an oblique cone with its apex at (10, 10, -10). scx builds these to their closed-form truths at 1e-6, and the pin misses them (dV 1.7e-5 to 9.3e-5).
- The corpus cone row defines the pin's `fillet_variable` as the envelope of the balls (the "method" text in the case's JSON: the characteristic circle, "not along the great circle"). scx misses it by 4.8e-5.
- So two well-defined rounds share one name.
  - **The cross-section round.** At each station it is the ball's great circle through its feet. Every radius to a foot is along the support normal, so the round is tangent along both rails.
  - **The rolling-ball envelope.** Between two planes with a linear law it is a right circular cone about the centre line, with `sin(half angle) = r' / |c'|`. It touches each ball on the circle of centre `c + k c'` and radius `r cos α`, since `ds/dt = |c'| cos² α` and `dρ/dt = r' cos α`.
- *What was built.* A first commit 1 refused every varying law circle in the kernel (`SectionError::LawCircleNotEnvelope` in `section_at` and `to_nurbs`). bbench caught it: the 4 cases went from built (truth) to refused. That cut was dropped before push. As pushed:
  - the kernel's law circle is unchanged;
  - the `scx_surface::blend::law` module docs now say which round it makes and that the envelope is not built;
  - t_fillets refuses a varying `fillet_variable` law as `Land::Unsupported("a ball-envelope radius law")`.
- *For.* No correct body is lost: bbench and the law tests are unchanged. The wrong pairing is a recipe asking for a body scx does not build, so the refusal sits where the request is made. The tests in `law.rs` that hold the area to `(1 - π/4) r²` are truths of the cross-section round and stay.
- *Against.* The kernel has one law round and no way to ask for the other. A caller who means the rolling ball gets the cross-section round without a refusal. `Measure::Radius` reads "the ball's radius", which fits both.
- *Adversarial check.*
  - Is the great circle a valid G1 round off planes? Its plane holds the centre and both feet, and each foot's radius is the support normal, so the circle is square to the normal at each foot and the rail lies in the support. Yes.
  - Does it match the cross-section definition off planes? Not in general: on curved supports the feet's plane is not square to the spine, so the "sections square to the edge" wording holds only where both normals are square to the spine, as between planes along a line.
  - `ladder_012` (replay) keeps its base cause.
- *Proposed ruling.* Name the two rounds in the API: a law request states the cross-section circle or the rolling-ball envelope. scx-make and the recipes map `fillet_variable` to the envelope, which refuses by a typed cause until it is built. That is follow-up row BL56b (Open).

**Decision 2: project the Gn top jet onto the normal, as the pin does.**
- *Why.* The form's end controls are the feet's jets up to order `n`. The order-`n` jet's part along the support is the feet's parametrisation, not the support's shape. Kept, it tilts the section's bend at the foot off the support's normal section. The projection keeps contact of order `n` (the lower jets are whole) and leaves Meusnier untouched, since Meusnier reads only the normal part.
- *Between planes.* `C_n` is zero for `n >= 2`, so those sections do not change.
- *Sources.* The pin's `gn_top_jets`, read. On contact conditions, Várady et al. on blends and Hoschek-Lasser (recalled, not re-read this sitting): geometric contact is set by the normal components at the foot, and the tangential part is reparametrisation. For the law, brep-bench's variable-radius case texts and the pin corpus case's method text, both read.
- *Against.* Projecting only the top jet is the pin's choice. A derivation from the surfaces' second fundamental forms would be independent of the feet's parametrisation. The projection gives the same normal part and is cheaper.
- *Adversarial check.* The pipe call now meets its truth at 1e-7. The Meusnier test holds to 1e-10 at both feet. The contact orders off the cylinder are 4.0, 4.0 and 5.0 for G2, G3 and G4, against 3.0 for G2 before: at least `n + 1` (the definition), and higher for G2.

**Outcomes (t_fillets and t_blend_replay; every changed row; none worse).**

| row | before | after |
|---|---|---|
| `cov-fillet-section-curvature-pipe-on-plate-r2#3` | built MISSED (40302.591; truth 40307.8856312) | built truth (rel tol 1e-7) |
| `cov-fillet-variable-box-edge-1-to-5-on-its-cone#3` | built MISSED (11955.649; truth 11956.2224267) | unsupported (recipe: a ball-envelope radius law) |

- Built MISSED and unsupported have the same rank, so the cone row is no worse.
- No replay row changes.
- Both KNOWN entries are removed.
- The `far` entries in VARIANTS_KNOWN for both cases stay (MR1t: a far copy's `StepControl` is a different defect).
- *Host artefact.* On one run, on a loaded build host, four `22186-*#0` rows read `setback` against the blessed `input`. Commit 1 alone showed it with nothing else moved, and a later run on the final tree did not show it, so the blessed file keeps main's lines.

**Same path, other calls.**
- *Gn beside a curved support.*
  - t_fillets: the pipe row was wrong and is now right.
  - The other curvature rows (`box-edge-r3`, `boss-root-r2`, `862`, `l-bracket`, `hole-top-rim`) did not move under commit 1's refusal, so their top jets are already normal to 1e-9 or they lie between planes. Their bodies are unchanged.
  - scx-surface: under commit 1, `a_smooth_rim_is_certified` reads undecided (`NoSeries`), and the curved-support section tests assert `section_top_jet_off_normal`. After commit 2 all of them are restored. One expectation changes on purpose: `smooth_section_meets_its_supports_with_contact_of_order_n_plus_1` measured exactly `n + 1` off the cylinder, an artefact of the tangential top jet. It now reads 4.0, 4.0 and 5.0 for G2, G3 and G4 and is held between `n + 1` and `n + 2` (the definition is "at least `n + 1`").
  - Between planes `C_n = 0`, so the planar G2 tests, bbench and replay are unchanged.
- *Varying law.* Nothing changes in the kernel.
  - t_fillets: the cone row (recipe refusal).
  - bbench `fillet/variable-radius-*`: still built to truth.
  - Replay `ladder_012`: unchanged.
  - scx-blend `tests/law.rs`: unchanged and correct for the cross-section round.

**Work counts.** Side-channel arithmetic, no repo counters.
- A Gn point section adds the projection: two dot products and two scaled subtractions per foot, which is about 12 flops on top of the `feet_jets` solve, itself hundreds.
- A Gn series knot adds the same on series: two `Vec3<Ser>` dots and scales per foot.
- No added iteration, solve or allocation. Before/after counts of stations, sections and series per call are unchanged, because the projection adds no stations. The law change adds no kernel work.

**bbench (fillet and chamfer groups, before and after).**
- The final tree's TSV is identical to base: fillet scx 32/6/0 (pin 29/5/4); chamfer 27/0/0 (pin 9/12/6).
- The dropped kernel-level law refusal had turned 4 built rows (`variable-radius-edge`, `-concave-edge`, `-obtuse-edge`, `-semicircular-rim`) into refused (`geom_net`). Those cases have truths at 1e-6, so that refusal was a regression, which is why it was dropped (decision 1).
- No bbench case is a Gn round beside a curved support.

**Checks.**
- fmt clean.
- clippy `--all-targets -D warnings`, clean on scx-surface, scx-blend and scx-difftest, both on commit 1 alone and on the tip (with scx-make and scx-boolean after the merge).
- nextest scx-surface plus scx-blend: 806 passed, 4 skipped before the merge; 815 passed, 4 skipped after it.
- FULL unfiltered nextest of scx-blend, scx-boolean and scx-make on the pre-merge tip: 1093 passed (61 slow), 20 skipped.
- `cargo run -q -p xtask -- lint`: passed.
- Difftest `t_fillets` and `t_blend_replay`: ok. The counts match the blessed files.
- After the merge of main, the KNOWN list is empty: main fixed the 5300 entry, and this branch took the other two.

**Overlap.**
- BL45c (rail knot crossings) and BL52b (tangent-end endgame) touch other modules.
- BL53 and BL54 are chamfers (`Section::Chord`), which neither change reaches.
- No overlap.

**Open.**
- Proposed **BL56b**: the rolling-ball law round as a named request beside the cross-section one.
  - Start with `ExactRound::Cone` for plane/plane, a line spine and a linear law. Review every reader of `Blend::exact`: `trace`, `closed` (which takes a `Cone` to be a swept chord), `overflow`, the ribs in `geom` (great circles about `st.centre()`) and `sheet_blend` in `scx-make`.
  - Then put the characteristic circle into the net's point and series forms, for cubic laws and curved supports, as the pin's `station_rows` does.
  - Truth: the corpus cone row to 1e-5, plus a closed-form cone volume on the block in `law.rs`.
- Coordinator ruling: whether `fillet_variable` (and scx-make's variable round) means the envelope, as the pin's corpus defines it, or the cross-section round, as brep-bench defines it.

## BL7p as built (11-30)

**Outcome: diagnosis landed, code held.** The net-round cut was built and passes its truth test, but it moves one corpus call from a named refusal to a downstream `blend_trim` failure. The difftest ranks that as worse, so the code is committed and then reverted on this branch (commits "blend: cut net rounds at end faces ..." and "Revert BL7p net cut"). The follow-up row can cherry-pick the first. No path on main changes, so there are no work counts and no bbench change.

### What the pin does

`calc_fillet_int_side_face` (p5.rs) hands the round and the end face to `srf_srf_intersection_with_context` (p2.rs), which works in this order:
1. the analytic plane cases;
2. `surface_plane_curve`;
3. `two_pnts_intersection`, a curve through the two rail ends;
4. the general SSI.

Of the curves it gets back, it keeps the one through both rail ends. scx already has steps 1 and 4 in that order (`cut_pieces`: `analytic::intersect`, then `scx_ssi::general::intersect`, certified). Step 2 is step 4 restricted to a plane, so it adds no separate case. Step 3 is the pin's uncertified shortcut. 04 §1 (12-01) allows one certified implementation per case and no uncertified tier, so step 3 is not ported. A cut that the certified trace cannot give stays refused by name.

### What was built (held)

- **Net rounds** (procedural faces whose points are exactly their NURBS net, `Procedural::exact_net`):
  - The end section is kept when the end face is the plane that holds it.
  - Otherwise the net is cut by the end face, `Cut` with one face or `Cuts` with two, through the same `cut_between`. The trace on the net is the cut on the round, and its pcurve uses the same uv. Before this, `Cuts` on a net was always `RibNeedsGeneral`.
  - `round_cut` and `round_cuts` now take the round's uv box. `on_round` passes the lazy `round_box`, so the exact rounds do no added work.
  - New test `a_slanted_end_face_cuts_a_conic_net_on_its_wall`. Its truth: every rib point on the wall plane within tolerance, inside the wall's box, and meeting both rails; `check_lifts`.
- **`scx_ssi` `derivative_bounds`:**
  - It used to refuse a whole net piece when the rational weights' enclosure was not positive over the box, for example `WeightsNotPositive [-0.59, 1.14]` on a degree 3×7 net. That gave a whole-pair `Unresolved` for every net cut (all `refuse-4` in field `trace`).
  - It now halves the box, at most 6 times, and joins the halves' bounds. This is the same bisection scx-surface's `patch_normal` uses, and it is sound because each half's bound holds over that half.
  - The success path is unchanged: one enclosure, as before.

### Per-call outcomes with the held code (t_fillets; replay similar)

- **report-round-branch-tube-under-flange-ledge#20: worse.**
  - Before: `RibNeedsGeneral` on edge 8, a net cut at plane z=84.
  - With the code, the cuts of edges 8 and 10 build. The trace is certified and the rail ends' feet are 0 to 3e-7.
  - Insert then refuses `Trim { edge 13, vertex 9 }`. At the `Join` of edges 12 and 10 at vertex 9, the join's rail end on face 4 lies 0.43 (then 0.055 on a retry) from edge 13, a vertical line, so `reend` cannot re-end it.
  - The defect is in the join and insert corner, not the cut. It was hidden because geom refused first. This is the reason the code is held.
- **Net cuts that still stop, as `RibTrace Unresolved` instead of `RibNeedsGeneral`:**
  - 2708-angled-ends (net vs plane), every-block-crease-r2-curvature and report-peg-front-curvature (net vs cylinder), 4143-notch-rim (net vs plane), 16654-tube-joint-across-chamfer-crease (net vs cone); in replay, (6,6).
  - With the bisection, the three whole-pair refusals become point refusals of size 0 at the rail ends: the end face meets the net tangentially there.
- **Still `RibNeedsGeneral`, refused correctly:**
  - chamfer-slot-back-wall#25: no piece through both rail ends.
  - cov-junction-boss-tilt-40#3: two pieces, and neither meets both ends.
  - Torus concave arcs: 1207-concave-arc-at-boss, 1207-bar-top-and-boss-arc, every-block-concave-arc-r2 and report-concave-arc ×2. On 1207 the rail ends lie on the torus (their pcurve uv maps to the 3D ends within 1e-14) and inside the round's uv box. The certified trace of the torus against plane y=-15 returns no branch between them; the ends sit at z=10 and z=12. The cause is not settled; the suspicion is that the end runs past its end face (an end-classification case, not a rib cut). Open 3.
- **Tangent end faces on exact rounds (`RibTrace` with size 0 or about 7e-6):**
  - cylinder vs cylinder: 1207-straight-edge-on-boss, every-block-crease-no-tangent-chain, every-block-tangent-no-tangent-chain, report-bar-top-tangent-into-cylinder, report-peg-step;
  - torus vs plane: 16654-drum-rim-box; torus vs cylinder: 16654-drum-rim-tube.
  - The pin builds these with `tangent_end_rib`, which is uncertified as it stands. They need a certified tangent-end design, as BL52b's tangent end did.

### Checks

- Diagnosis runs: t_fillets on a lane, with uncommitted `BL7P_DBG` traces that are reverted and not committed.
- With the held code: the new geom test and the 9 geom tests pass, and t_fillets fails only on flange-ledge#20. That failure is the reason for the hold.
- Not run on the held code: clippy and the full scx-boolean, scx-make and scx-blend nextests that the scx-ssi change requires. The follow-up must run them.

### Open

1. Fix the `Join` rail end at a vertex with an unrounded third edge (flange-ledge#20, vertex 9). This is insert and corner work. Then land the held commit, after clippy and the full dependent nextests.
2. A certified tangent end (rail end where the end face is tangent to the round, nets included): 12 calls and replay (6,6).
3. End classification for a round that runs past its end face (the 5 torus concave-arc calls).
4. Sources consulted: the pin (p5.rs, p2.rs), read for its order of work and its two-point fallback; scx-surface's own `patch_normal` bisection, which the derivative-bound change follows. For porting the two-point fallback: it would build the seven tangent-end calls on exact rounds quickly. Against: it has no proof that the curve lies on both surfaces, so 04 §1 forbids it. Adversarial check: the held net cut is checked by its truth test, and the flange-ledge#20 failure was traced to the join, not the cut (cut feet 0 to 3e-7).

## BL36c as built (11-30)

**Outcome: the Partway sub-group, built where certified.**
- t_fillets: 6 of the 7 `Partway` calls build to truth.
- The replay: 3 of its 12 `neighbouring_unequal_chamfers` rows build to truth.
- Every other call stays refused by name. No wrong body. No other row changed.
- `NotStrip`/`NotLine`/`Blocked` were not started; they are in Open.

### What the pin does
The pin's `fillet_overflow.rs` (the fork's `TrimAtCreases`, smlib#79 step 6) keeps the blend surface, built on the faces continued past the cliffs. It then:
1. sections each sheet face by the body's faces past the cliffs (`creases`);
2. splits the sheet along the creases inside both faces (`pieces_in_face`);
3. carries on a support face whose kept rail runs past its boundary (`extend`);
4. sews the sheet in (the session's `trim_at_creases`).

The sharp edge moves to the creases.

### What was built (`crates/scx-blend/src/crease.rs`)
The same order of work, in scx's types. The pin's sheet pieces become one region per round, and its sectioning and sewing become the boolean.

1. **Per chain, per link, the section** (`section`).
   - Both faces must be planes (`NotPlane`) and the edge a line (`NotLine`).
   - The setbacks come from `Size::at_wedge`, so they are the same numbers as the closed-rim build (BL36).
   - The feet are the face directions times the setbacks.
   - A circular round's centre is on the bisector at `r / sin(wedge/2)`.
   - A concave chain is refused as `Partway`: the trim removes material, and a concave round adds it.
2. **Per end vertex, the cap plane** (`end_cut`). The vertex must have degree 3 (`Crowded`).
   - A turn inside the chain is a mitre. Its plane is the bisector of the two rounds' directions, and it is certified: the other round's feet and circle are this round's mirrored in it, within tolerance, or the call is refused as `NotMirror`.
   - An `End(OnEndFace)` uses the end face's plane. The face must be a plane (`NotPlane`) and must cross the edge (`Corner`).
   - The end face is the cap only where each rail either ends on it or has already left its face. A rail ends on it where it meets the face's plane on one of the face's own edges at the vertex (the pin's "the rail reaches its face's end there"). A rail has left its face where a `Leaves` of the plan lies on that rail, on the edge's side of the vertex.
   - Otherwise the call is refused as `Cap` (below).
   - Any other corner kind is refused as `Corner`.
3. **The region** (`region`).
   - The round's section region (line, arc or chord, line), extruded along the edge with a pad.
   - Intersected with a hexahedron bounded by the two cap planes. It is refused as `Short` when the planes cross within the section.
4. **The trim.** Subtract each round's region from the body, in turn, with `scx_boolean`.
   - The boolean's face-face intersections are the pin's creases. Its result is exactly `B ∖ W1 ∖ W2 …`: a straight-edge region against planes, so the coincident and tangent contacts are exact.
   - `Changes` are composed per step (`Changes::then`). Each round's face maps to `Origin::Edge(e)`, and the made faces carry their run's blend.
   - `room` checks the result as on every other path.

**Gate in `once`.** The trim runs only when every overflow in the plan is a `Leaves` not past a cap (`leaves`), every corner routes `Built`, and the two-face crowded end does not apply. A setback corner keeps the routed path, in its old order. This also keeps the 1080 basin and 3369 rows on their setback outcomes.

**Certification.** Each step is either exact or certified with a stated check:
- the sections are closed form on planes and lines;
- the mitres are checked by the mirror test;
- the caps are checked by the rail test;
- the boolean is the certified kernel boolean on exact planar and cylindrical faces.

No `Unproven` part. Whatever fails a check is refused by name, with `RollWhy::{Corner, NotMirror, Cap, Short}` (new) or `NotPlane`/`NotLine`/`Crowded`/`Partway`. The cause goes through `InsertError::Crease` (`CreaseError::{Make, Boolean, NoRound}`) where a construction fails.

### Left, and why: `Cap`
In two places a rail is still on its face where it crosses the end face's plane, and the right cap depends on more than the vertex:
- **15437 (round at a 3-degree crease).** Truth stops the round on the plane through the crease, square to the edge. The end face's plane would take the short edge's corner too (`V` 458.876 against 459.949).
- **The 9 `neighbouring_unequal_chamfers` rows where chamfer 2's rail passes below chamfer 1.** Truth runs chamfer 2 on through chamfer 1 to the cube face, which the end face's plane gives. The square cap would leave material: the first try measured `differs` 6e-4 to 1.3e-3.

The vertex geometry of the two is the same shape, so no local rule builds both. Both are refused as `Cap`. The pin's own split is its `end_at_smooth_vertex` (scx `EndKind::AtSmooth`): it reads 15437's vertex as smooth, whereas scx's plan types it `OnEndFace` at 3 degrees. That reading is the next step (Open).

### Per-call outcome changes
- **t_fillets**, from `unsupported BL16: blend_unrolled Partway`:
  - to `built truth`: 1080-notched-block-top-outline-r8#3, 5158-adjacent-plate-edges-as-thick-as-plate#3, 5181-two-distance-chamfer-runs-past-tapered-sides#3, every-chamfer-pocket-rim-4-9-fits#3, every-chamfer-pocket-rim-5-full-depth#3, every-pocket-rim-edges-r5-as-deep-as-pocket#3;
  - to `Cap`: 15437-round-ends-at-crease-beside-drafted-side#13.
- **Replay**, from `Partway`:
  - to `built truth`: `neighbouring_unequal_chamfers…#s{0.5,1,2}_fa1_fd1_rev0`;
  - to `Cap`: the other 9 `rev0` rows.
  - `blend_hollow…is_refused#with_the_inside_round` stays `Partway`: it is concave, and it is an expected refusal.
- The 4 `22186` count rows moved from `input` to `setback`. That is count-file drift: base already lands them `setback Crowded`.

### Tests
`crates/scx-blend/tests/overflow.rs`, all closed form:
- `a_rail_leaving_partway_is_trimmed_at_the_crease` replaces `a_rail_leaving_partway_is_refused_as_partway`. **The removal is on purpose:** the case it proved refused is now built, to `V = 125 − (20/3)(4−π) − (1/3 − 2π/3 + 3√3/2)/0.3`.
- New: `a_concave_rail_leaving_partway_is_refused_as_partway`.
- New: `a_pocket_rim_chamfer_runs_on_and_mitres_at_the_corners`, with `V = 21000 − (50d² + 4d³/3)`.
- New: `a_pocket_rim_round_runs_on_and_mitres_at_the_corners`, with `V = 21000 − (100(1−π/4)r² + 4r³(5/3−π/2))`, the made faces cylinders of `r`.
- New: `a_round_ending_at_a_shallow_crease_is_refused_as_capless`, the 15437 shape with `y` and `z` swapped.

### Decisions (proposed rulings)
1. **One region per round and a boolean subtract, over the pin's sheet split and sew.**
   - For: one implementation that reuses the certified boolean. The creases fall out exactly, with no new sectioning code.
   - Against: one boolean per round, so the work grows with the chain length (bbench below).
2. **Caps certified by the rail test, and the ambiguous case refused.**
   - For: no wrong body. It caught 15437 and the neighbouring chamfers, both wrong under the plain end-face rule.
   - Against: it leaves 10 calls refused that the pin builds.
3. **The gate keeps setback plans on the routed path.**
   - For: no outcome got worse.
   - Against: a plan mixing a setback corner with a `Leaves` stays `Partway`.

### Sources
- The pin's `crates/solidcore/src/blend/fillet_overflow.rs` (`TrimAtCreases`: `creases`, `pieces_in_face`, `extend`) and `fillet_executive::session::trim_at_creases`, read for the order of work.
- "80 BL16 as built" (`plan_overflow`, `Overflow::Leaves`, `past_cap`) and "BL36 as built".
- Vida, Martin and Várady, "A survey of blending methods that use parametric surfaces" (1994), §2: rolling-ball blends trimmed at their boundary curves.
- Hoschek and Lasser, *Fundamentals of CAGD*, §14.2: constant-radius blends of planes as cylinders on the bisector.

### Checks
- fmt: clean.
- `cargo clippy -p scx-blend --all-targets -- -D warnings`: clean.
- nextest `scx-blend --test overflow`: 11 of 11.
- Difftest t_fillets and t_blend_replay: pass, re-blessed.
- `xtask lint`.
- bbench `--no-pin fillet chamfer`, base vs branch: chamfer 27/0/0 both; fillet 31/7/0 before, 32/6/0 after. The one change is `fillet/elliptic-hole-rim`, refused as a timeout at base and built after (no Partway plan in it, so this is timing noise, not this change). No bbench case has a Partway plan. t_fillets: the 300 unchanged rows keep identical outcomes and work counts.

### Open
- **`Cap`** (15437 and 9 replay rows): read the pin's `end_at_smooth_vertex` split. Either type the 3-degree vertex `AtSmooth` and cap it square through the crease, or keep `OnEndFace` and run on.
- **`NotStrip`/`NotLine`/`Blocked`** (9 + 3): not started.
  - `NotLine`: curved edges need a swept region (the NURBS rows).
  - `NotStrip`/`Blocked`: the roll-over strip of BL16 (`fillet_cliff_overflow.rs`).
- Plans mixing a setback corner with a `Leaves`.
- Concave `Leaves`: the region would be added, not subtracted.
## BL14j as built (12-01)

**Landed (group 1 of 3: the Crowded calls, partial).** A BL14h two-end-face end whose shared
edge `x` crosses the round exactly at one rail's end (a concave end: the crossing is on `x`'s
extension past the corner) is now one cut on the other end face, from rail end to rail end; the
rail's own face is left whole. This is the pin's choice for these ends: cap on the face whose
plane holds both side edges. `geom::round_cuts` searches `x` over its interval widened by its own
length each way (within half the rest of a period on a closed curve and within a bounded curve's
domain), then compares the crossing `P` with the rail ends at `4 tol + run bound`: one rail's end
gives one cut, both gives the old `Crossing` refusal, neither gives BL14h's two cuts unchanged.
`FaceEnd::Cuts` now carries `faces: [FaceId; 2]` and a slice of one or two cuts. In insert.rs the
ends loop reads `faces` from the end, and `cut_rib` tags a found end vertex with both end faces
(the shared edge ends there). insert.rs `consume` and overflow.rs are untouched.

**Outcomes.** t_fillets, diffed against the base run:
- the two 15768 calls (`ledge-concave-edge-beside-bore`, `-mirror`) go from `setback Crowded` to
  `built truth` (V = 43914.279834, the pin's);
- 10876 goes from `setback Crowded` to `unsupported BL10: blend_corner End(AtSmooth)`. Its end now
  builds, and the next corner (a smooth one, which the pin reaches by `roll_over_seam_end`) is
  refused by name. Both outcomes are refusals; the rank goes from 4 to 3;
- no other outcome changed.

`fillets_count.txt` is re-blessed for those three rows. `blend_replay_count.txt` is unchanged.

**Proof.** The one cut is the same exact cut by the plane face as BL14h's (`cut_between`), so it is
Certified as before. The only new decision is `|P - q| <= 4 tol + run bound`, which uses the
recorded bound of the round.

**Not fixed, refused by name (same outcome as before).**
- **Net crossings.** In 14755, 15505 x2 and the drafted peg x2, the round is a procedural net
  whose crossing lies beyond the spine's bounded domain: 14755's spine is [0, 10.75] against an
  `along` from -1.72, and the peg's spine ends at 40. In 15505, the single cut leaves face 12's
  uv box. A trial that traced the net cut on the fitted grid and ran the net past its ends turned
  six other refusals from `rib_needs_general` into `rib_trace`, and one unsupported call into a
  failed `blend_trim`. It was withdrawn. These ends need the spine extended past its domain first, and meet BL7p's held net-round cut
  (80 BL7p as built); they wait on its ruling.
- **Overflow.** 3369, 4365 and 4369 fail as `Unrolled` in overflow.rs, which is BL36c's.

**Work counts** (the budget's work per call, t_fillets release, base run against this one):
- 4141: 2857 to 2886 (+29, the wider `x` search);
- the two 15768 calls: 62 each (they now build);
- every other call: unchanged.

**Tests.** The corpus rows above are the body-level checks: the two 15768 calls meet their truth
volume, and the count file asserts it. The BL14h two-cut tests (`two_end_faces`) are unchanged
and pass.

**Checks.**
- fmt clean.
- `cargo clippy -p scx-blend --all-targets -- -D warnings` clean.
- nextest scx-blend: all passed.
- difftest t_fillets (release): passed after re-bless.
- t_blend_replay and xtask lint: see the hand-back.

**Open.** The net-crossing ends (above); 10876's smooth corner (roll-over at a seam end); group 2
(11 NotPlanar springs); group 3 (the Ball Section pair).

**Sources.** The pin (`blend_corner/nx1_end.rs` multi-neighbour end, the cap on the face holding
both side edges; `roll_over_seam_end` for 10876); BL14h as built (80).

## SE1 design (12-01)

From research by @N3MI: their survey of the pin's near-seam fixes (which per-symptom fix went where, and where the
widest-gap placement, the seam turn and the turn back are each written more than once) is the basis of this design.
This is step 1 of SE1 (survey and design, docs only). No code was written and no probe was run: the corpus survey and
scx's own near-seam tests gave the answer a probe would have (see Survey).

### Survey: corpus rows near a seam, by cause

Read from the count files in `crates/scx-difftest/tests/diff/` and the kernel_cases texts (every case mentioning a seam
or a period), each placed by cause. "Turn removes it" asks whether moving the seam of the reached face into the widest
gap would take the case away.

| Count file | Row(s) | Operation, face kind | Tool to seam | scx today | Turn removes it | Pin fix |
|---|---|---|---|---|---|---|
| booleans (6) | 17167 cylinder touching a sphere's seam; 17167 cylinder touching a torus seam (r10, r2-5) | boolean, sphere / torus | touching (0) | built, truth+pin | yes (the free gap is most of the turn) | #17167 vertex kept where two edges touch a seam |
| | ladder 013 cut across a cylinder seam | boolean, cylinder | across | built | yes | none needed |
| | sweeps 3528 revolved dome cut by a ball on its seam | boolean, revolved | across (ball at 15 degrees) | built | yes | none needed |
| | tessellation 819 cup pocket splits wall seam | boolean, cylinder | not reached | built | not reached | none |
| step_replay (15) | seam-only sphere and torus, cylinder seam, a periodic spline seam, `a_seam_is_moved_into_the_widest_gap_round_the_face` and others | STEP import | n/a | match-truth, or not replayed for a missing entry point (assembly records, spline input, partial torus) | not an operation; the widest-gap test is an import consumer of the same placement | `step_seam::seam_into_widest_gap` |
| defeature_replay (3) | revolved rows with the note `revolved_no_seam_split` | defeature, revolved | n/a | match-truth | n/a (a note, not a defect) | none |
| fillets (3) | 12060 chamfer and round of a closed shoulder at a tangent seam | blend, closed circle on a cylinder boss | at the seam, band covers the whole turn | unsupported, Corner Join(Cliff), owner BL12 | no: whole turn, out of scope | (SE1g below would place by a seam point) |
| | 3369 fillet edge ends on a tangent seam | blend | "seam" is a tangent edge, not periodic | setback | n/a | n/a |
| cadir_replay (1) | periodic spline's seam | import, closed B-spline | n/a | not replayed | no: B-spline, out of scope | none |

Found by cause outside the seam-named rows:

| Rows | Cause | Relation to the step |
|---|---|---|
| blend_replay: 17 tangent_rollover rows | unsupported BL16 NotPlane, owner BL25 (the Roll-over) | prerequisite only: the pin's Roll-over second pass turns the chain's cylinders' seams off it in a copy and turns them back (#19505); porting BL25 needs the step, the step alone removes none |
| offset_replay: cone side broken by a hole, shell 2, open bottom | `Local.Unsupported.Replace.Section` (general SSI) | unconfirmed: the hole is at 85 degrees from the seam, so the seam is not the obvious cause; SE1b's first test decides it |
| fillets: cov oblique-plane cylinder rim r2, cov cone-cylinder ball r1 (BL33 `blend_trim`), cov junction boss tilt 40 | closed rounds | whole turn: out of scope |
| 3011, 4542, 18 external threads | closed B-spline | out of scope |
| 1207 boss arc split at the cylinder seam, 15505 two faces of one cylinder at a ruling | tangent chain / a face boundary | not a periodic-seam cause |

Totals by cause, over the 28 seam-named count-file rows: 6 boolean guards that build truth; 15 import rows (no
operation); 3 defeature notes (match-truth); 2 whole-turn blend rows (out of scope); 1 tangent-edge "seam" (not
periodic); 1 closed B-spline (out of scope). None is a refusal or defect that turning the seam would remove. Rows the
step removes directly: 0. Rows it unblocks through a port: the 17 tangent_rollover rows (with BL25), and possibly the
cone-side shell row.

Why the count is 0: scx's Boolean was built after the pin's per-symptom seam fixes and does not share their cause.
Its cellular merge works on periodic parameter boxes (`one_period`, `seams` in faceface.rs) and CO6's `seam_cut`
splits SSI branches at seam jumps. `scx-boolean/tests/ops_cases.rs` already holds the pin's near-seam boolean cases
as truth tests that build: a block edge grazing a tiny sphere across its seam (4.2e-6), a ball with its poles on a
cylinder's seam, a notch passing 5e-6 to 2e-5 outside a ball's seam corner, the #18546 analogue (a round notch 9.2e-5
rad past a cone's seam, "refused at `ssi_pair` until CO6's `seam_cut`; it now builds"), a drill grazing the seam
vertex of a cut ball's rim, and the clipped-sphere bore with the seam turned 45 degrees. The pin's #17167, #18274,
#18804, #18546, #22813 and #22814 fixes are therefore not owed by scx's Boolean. #23648 (a cone rim notched 1e-4 from
its seam at r 0.1) is the one boolean case not yet in ops_cases; SE1e adds it as a guard.

### scx's seam handling today, and what folds in

| Where | What | Folds into the step? |
|---|---|---|
| `scx-num` extent1d (`periodic_wrap`, `intersect_periodic`, `contains_periodic_value`, ...), `PeriodicExtent1d`, `ParamDomain::Periodic` | interval arithmetic on a period | no: these are the step's tools (the hull is a `PeriodicExtent1d`; the gap is its `complement`) |
| `scx-curve` chart `periods`, invert `turn_wrap` / `place_periodic` | naming a parameter in a period | no; SE1f's one period-naming helper is built on them |
| `scx-brep` pcurve `moved_by_periods`, `seam_pair`; check/geometry `wraps`; cells `spans_a_period`; draft/heal `period`, merge of twins a period apart; finish `PeriodJump` | topology over periods | `moved_by_periods` and the heal's twin merge are reused by the turn; `wraps`/`spans_a_period` become the step's "face has a seam in u/v" test |
| `scx-boolean` faceface `one_period`, `seams`; build `period` | cellular merge on periodic boxes | no: stays; it is why the Boolean has no near-seam defect. `seams` and `period` go to SE1f's single helpers |
| `scx-ssi` march `seam`, field `seam_jumps` / `seam_cut` (CO6) | SSI branches across a seam | no: intersection-level, stays |
| `scx-surface` fit_pcurve `seam_nearest`, intersect `wrap`, enclose `wrap`; `scx-bodyq` flush; `scx-mass` `face_periods`; `scx-make` sheet_blend `seam_gap` | local period wraps | SE1f: the local wraps become calls to one helper |
| `scx-local` replace `seam` (new iso line at the period start), `ReplaceRefusal::SeamOpens`, `ReplaceUnsupported::Seam`; extend `Wraps` | local op refuses or remakes a seam | SE1d: the refusals stay as refusals for whole-turn cases; where a gap exists the step clears the seam first |
| `scx-offset` shell direct rims (one loop, no seam or pole) | shell picks the direct route only for seam-free faces | SE1b: the step widens the direct route to faces whose seam it turned clear |
| `scx-step` assemble/seam (adds missing seams on import) | adds a seam where import has none | no widest-gap placement; may later call the placement (not in scope) |
| `scx-blend` closed `seam_at_end` (BL14e), trace `on_seam_at_join` (BL31) | "seam" = a smooth edge between faces | no: not periodic |

No widest-gap placement or seam turn exists in scx today; the step adds one of each (one implementation, against the
pin's three placements and two turn-backs).

### The design

**Home.** `scx-brep`, new module `seam.rs` (a `Draft` edit, so beside `draft/`). It needs only surfaces, curves and
the body: no classification, no SSI, matching scx-brep's layer (01 architecture). The callers are scx-boolean,
scx-blend, scx-offset and scx-local, all above it.

**Signatures** (honest: reads take `&Brep`, the write takes `&mut Draft`):

```rust
/// Where a closed face's seam can go: the widest free gap of `region` on it (both directions of a torus).
pub fn seam_room(body: &Brep, face: FaceId, region: &Region) -> Result<SeamRoom, SeamError>;
/// Turn `face`'s seam(s) to `room`'s placement; face id, attributes and fates are kept.
pub fn turn_seam(draft: &mut Draft<'_>, face: FaceId, room: &SeamRoom) -> Result<Turned, SeamError>;
/// After the operation: turn back each turned face whose input seam position is still free on it.
pub fn turn_back(draft: &mut Draft<'_>, turned: &[Turned]) -> Result<Vec<FaceId>, SeamError>;
```

`SeamRoom` is `Clear` (already within the gap's middle third: no turn), `Turn { u: Angle, v: Option<Angle>, gap }`,
or a refusal reason, never a default. `Region` is `Loops` (the face's own loops: the pin's STEP use), `Footprint(Box/
hull of another body's points)`, or `Band(the angular extent of named edges plus a margin)`. `SeamError` names the
cases left out (below) with their cause; the caller decides whether that is a refusal of the operation or "run without
the step" (the latter only where the operation was built and tested without it, i.e. never a fallback path to a second
implementation: the operation simply proceeds on the input parameterisation, as it does today).

**The rotation, exactly.** Every kind is turned by a rotation of its `Frame` about its axis, so the surface's point
set is unchanged and its pcurves move by a shift (`UvMap` u' = u - a, or v' = v - b), never a refit:
- cylinder, cone: new x = cos a x + sin a y, new y = axis x new x; u shifts by a (the cone's apex and half-angle,
  the cylinder's radius are unchanged);
- sphere: the same about its pole axis, u (longitude) only; v (latitude) has no seam;
- torus: u about the axis as above; v (round the tube) by turning the tube's start: the torus's own frame has no tube
  start of its own, so v's seam is the parameter origin b, kept as the surface's v base (the pin returns an angle and
  keeps v within [b - 2 pi, b]); in scx this is `ParamDomain::Periodic { base: b }`, so the turn is a change of base,
  exact by construction;
- surface of revolution: rotate the frame about the revolution axis (the profile is carried rigidly), u shifts by a;
  the profile parameter (v) has no seam unless the profile is closed, which is out of scope (B-spline-closed in v).
- exactness: sin/cos of a are reduced to the nearest quarter line first (the pin's `sin_cos_deg`), so a seam put on a
  quarter line gets exact axes, and the gap's middle is rounded to the nearest of 2^-k of a turn that stays inside
  the gap's middle third. Points on an axis then get exact multiples of a quarter. The frame stays orthonormal to the
  last bit because it is built from (cos, sin) of one angle, not a product of rotations.

**The certified angular hull.** The angles a loop covers come from each edge's curve (its 3D form, read through the
surface's polar angle about the axis): an exact line or circle gives its exact angular interval; a rational B-spline
with positive weights is inside the angular hull of its control points if those points lie in an open half-plane
through the axis (a convex combination of points in a half-plane stays in it and covers no more angles than its
extremes: the pin's #3353 argument, Piegl-Tiller's convex-hull property). An edge whose control points do not fit a
half-plane is split at its knots (subdivision, as the pin's `query/seam_bound.rs` does: "surfaces turning together are
proved in long pieces") to a budget; past the budget the hull is the whole turn, which is the conservative bound
(no gap: `SeamRoom::NoGap`), never an unproved narrower one. The loops' hull is the union (`PeriodicExtent1d::
add_interval`), widened by the tolerance's angle at the smallest radius the edges reach (on a cone near its apex
that widening grows; an apex inside the region is `NoGap`). The gap is the complement's widest interval. This is
Certified by construction: every step is an exact interval or a convex-hull enclosure.

**The region each operation clears.**
- boolean: on each closed face of each operand, the other operand's footprint: the angular hull of its bounding
  box's corners about this face's axis, cut to the face's v range (cheap, conservative); if that covers the whole
  turn, the face is not turned (the cellular merge already handles it). The proto-vertex region (the pin's open
  question) is narrower but known only mid-operation; the footprint is chosen because the step must run before the
  merge, and the merge does not need it (SE1e is a guard row).
- blend: the band, the angular hull of the asked edges' feet plus the radius at the face (the rail can lie a radius
  away from the edge), on each closed face beside an asked edge;
- offset and shell: the moved loops (each face's loops, which the offset moves along the normal: the angle about the
  axis does not change for a cylinder, and for a cone it changes only through the apex, so the face's own loop hull
  is the region);
- local (replace, extend, offset face): the loops of the faces that move, plus each moved face's new loop if known
  in advance.

**Turn-back rule.** After the operation, for each turned face that survives under its id (fate `Same` or `Modified`),
turn it back to its input seam angle if that angle is still free of its new loops (the hull test again, on the new
loops). If not, the seam stays where it is and the face's new seam edges carry fresh ids with fate `Made`. The face
id and attributes are kept either way. A face that the operation split keeps the turned seam on every piece (each
piece's own seam test decides it); there is no rule that moves a seam back onto an edge.

**Fates and names.** `turn_seam` records in `Changes`: the face `Modified` (same id, surface replaced by its turned
form); the old seam edge `Deleted`; the new seam edge `Made` from the face; each crossed edge `Split` into two with the
original id kept on the first piece (scx's split rule); the old seam-end vertices `Merged` into the joined edges. The
turn back records the inverse, so a turn followed by its turn back on an untouched face is the identity in names (the
pin's #19505 test: "face and edge names unchanged"), which is SE1a's round-trip test.

**Hook points.** boolean: in `boolean()` before the merge, on the operands' copies; blend: in `blend_with` after the
asks are read and before plan/trace; offset: `shell` and `offset_sheet` before the direct rims are chosen; local:
`replace_faces`/`replace_open` and extend before the moved loops are built. Each hook turns back at its end.

**What stays out**, named by `SeamError`:
- `ClosedBSpline`: a closed B-spline face (#19684, #23056): no rotation is the identity on its point set;
- `PoleInBand`: a sphere whose seam runs to a pole inside the region (#21940): a turn about the axis keeps the poles,
  so no turn clears it;
- `NoGap`: the region covers the whole turn (or the hull is the conservative whole turn): the operation's own crossing
  code applies (today's path, which builds the boolean cases above);
- `ApexInRegion`: a cone's apex inside the region (the angle is undefined there).

### Work it adds, and how to count it

Per closed face reached: one hull pass over its loop edges (each exact curve O(1); each B-spline edge O(control
points), O(knots) more when split), plus the region's hull (8 box corners, or the asked edges' feet). When the face
is `Clear` that is all. When turned: one surface replaced (O(1)), one shift of every pcurve on the face (O(edges)),
splits of the edges the new seam crosses (usually 1 or 2), one heal join at each old seam end, and the same again
for the turn back. On the guard rows this is a few hundred operations against an operation of 10^5-10^7. Count it per
operation with a side-channel tally (uncommitted, as 04's measurement rule asks): faces visited, faces turned, edges
split, pcurves shifted; and wall time of the step against the whole call over the booleans and blend_replay groups.
The booleans group should show faces turned = 0 on nearly every row (footprints are usually away from seams), which is
the check that the boolean hook costs only the hull pass.

### For, against, adversarial check

For: one placement, one turn and one turn-back, where the pin has three placements and two turn-backs (per @N3MI's
survey); it is the prerequisite of BL25's Roll-over port (the pin's second pass turns seams, #19505) and of the
#3353-like shell; it is exact (a frame rotation and pcurve shifts), so it cannot change a body's geometry, only its
parameterisation; it removes a family of fuzz-reachable configurations rather than one case at a time.

Against: the corpus has no row the step removes today (0 direct), because scx's Boolean already builds the pin's
near-seam cases; a turn creates and deletes edges, so name-sensitive callers must check fates; the boolean hook adds a
hull pass per closed face on every call for no current gain.

Adversarial check. (1) "The turn changes results": the point set is unchanged, the pcurves shift exactly, and the
turn back restores the input parameterisation where free, so the only observable change is a seam edge's position
on faces the operation reshaped; a round-trip test (turn, turn back, compare body and names) proves it per kind.
(2) "The hull is wrong near an apex or a pole": both are refused by name (`ApexInRegion`, `PoleInBand`), not bounded
loosely. (3) "The boolean hook is waste": agreed for today's corpus, so SE1e builds the boolean hook last and only as
a guard; if its counts show 0 turned faces with a measurable cost, it is dropped, and the boolean keeps its own
periodic boxes (recorded as Open). (4) "Rounding the angle to a dyadic fraction of a turn moves the seam off the gap's
middle": it stays inside the middle third, which keeps a third of the gap on each side; a gap narrower than three
tolerance angles is `NoGap`.

Sources: the pin (`surface/step_seam.rs`, `topology/brep/seam_turn.rs`, `offset/shell_seams.rs` (#3353),
`blend/blend_corner/rollover.rs` (#19505), `topology/brep/local_operation.rs` `seam_gap`/`cone_seam_gap`,
`query/seam_bound.rs`); @N3MI's survey of the pin's per-symptom fixes; Piegl and Tiller, The NURBS Book, the
convex-hull and strong convex-hull properties of rational B-splines with positive weights. Not read in this step
(Open, for SE1a): the permissive kernels of research 60/66 and the public Parasolid/OCCT docs on reparameterising a
closed face's seam; SE1a reads at least one before building.

### Proposed step 2 rows

| Row | Scope | Target rows |
|---|---|---|
| SE1a | `scx-brep::seam`: `seam_room` (certified hull, gap, exact rotation per kind), `turn_seam`, `turn_back`, with fates. Truth tests: per kind, turn then turn back is the identity in body and names; a turned body passes `check` and has the same volume and area to rounding; hull tests on line, circle, rational B-spline edges, apex and pole refusals | none in the corpus (new truth tests); the pin's `step_seam` 7 and `seam_turn` tests as difftest entries where comparable |
| SE1b | Shell and offset hook in scx-offset: seams turned clear of the moved loops before the direct rims are chosen, turned back after | the Ø100 drum with a Ø6 hole 1.7 degrees short of its seam, shelled 2 (#3353, new truth test); offset_replay cone side broken by a hole, shell 2, open bottom (first decide whether the seam is its cause) |
| SE1c | Roll-over hook in scx-blend, as BL25's second pass needs it (the chain's cylinders' seams turned off it in the copy and back after) | the 17 tangent_rollover blend_replay rows, jointly with BL25 |
| SE1d | Local-op hook in scx-local: replace/extend/offset face turn the moved faces' seams clear first; `SeamOpens`/`Seam` stay only for `NoGap` | a torus whose tube seam a moved loop meets (#22804, new truth test); local rows refused `Seam` today |
| SE1e | Boolean hook in scx-boolean behind the footprint test, measured; kept only if it costs within noise on the booleans group | guards: the 6 seam rows in booleans_count, ops_cases' near-seam tests; new: a cone rim notched 1e-4 from its seam at r 0.1 (#23648) |
| SE1f | Fold: one "face has a seam" test (from `wraps`/`spans_a_period`) and one period-naming helper; the local wraps in scx-surface, scx-bodyq, scx-mass, scx-make and scx-boolean call them | none (refactor; work counts before/after) |
| SE1g | Whole-turn case: place the seam by a given point away from the event (the pin's `seam_point`) when the band covers the turn | fillets 12060 chamfer and round of a closed shoulder at a tangent seam (with BL12) |

Open: whether the boolean hook earns its cost (SE1e decides by measurement); whether the offset cone-side row is a
seam case at all; the v seam of a closed-profile surface of revolution (left out with closed B-splines).

## BL33b as built (12-01)

**Scope.** The BL33 row as written (4 bbench fillet and 1 chamfer `blend_trim` refusals) was built and accepted on 11-30. This follow-up takes the four t_fillets `Trim` calls that FG1 assigned to "BL33 (BL39)". In each, a seam or side edge of a support crosses a rail inside the rail's run, rather than at a corner, and `reend` found no vertex there. All four calls now build. The change is confined to `crates/scx-blend/src/insert.rs`.

**What the pin does.** `session/original_trim.rs` splits each rail at every point where an edge of its support meets it, then trims the support edges at those points. `trim_at_creases.rs` does the same for crease edges. We keep that idea, rewritten as three steps of `Insert`:
1. *Rail cuts at crossings.* `crossings` now covers a closed rail (one ring corner) as well as an open rail whose corner is a smooth join (`CornerKind::Join(JoinKind::Plain)`). A closed rail cuts at every edge of the corner's star that crosses inside its run. An open rail cuts only where an edge crosses strictly inside the run, not at either end. Knots go through `vertex_at`, so a crossing that lands on an existing vertex reuses it.
2. *Chain connect.* An open rail split at a crossing leaves several pieces on the same support face. The pieces are gathered per face (`chained`) and handed to `connect` once both rails are in. `connect` now orders any number of seam blocks: from each block's end it walks the rail pieces until the next block starts, and returns `Loop` on any inconsistency. With a single block it gives the same result as before.
3. *Own-rib section on a procedural round.* `against_rib` returned `Side` when `pcurve_of` had no closed form (a NURBS rib on the procedural round between two quadrics). When the join's section is the face's own rib run back (the same span, with both ends within the resolution of the edge's ends), the rib's own pcurve is used, reversed over the edge's interval.

**Certification.**
- A crossing comes from a 32-cell grid plus bisection of the signed offset, and is accepted only if its foot on the edge lies within the reach. That a-posteriori check is the bound. A root the grid misses leaves the old `Trim { edge, vertex }` refusal, by name. It never builds a body.
- The own-rib pcurve applies only on an exact span match with the ends within the resolution. Every other `NoClosedForm` still refuses `Side`.
- `connect` builds nothing it cannot close: any block that does not chain returns `Loop`.
- Each of the four bodies passes the contract and is a sound solid.

**Outcomes** (t_fillets, 307 calls; the pin is unchanged):

| call | before | after | truth |
|---|---|---|---|
| cov-fillet-exact-oblique-plane-cylinder-rim-r2#3 | failed blend_trim | built truth, 6214.410264 | manifest (analytic) |
| cov-fillet-exact-cone-cylinder-sharing-a-ball-r1#3 | failed blend_trim | built truth, 21765.707385 | manifest (analytic) |
| cov-junction-tee-offset-round#3 | failed blend_trim | built, 13459.438339 (equals the pin's) | none |
| 2893-chamfer-two-distances-elliptical-rim#3 | failed blend_trim | built, 1727.533256 (pin 1725.224872) | none |

- Totals: built truth 131 → 133, built (no truth) 14 → 16, failed 4 → 0. Nothing else moved.
- The elliptical chamfer builds under today's held-setback definition. BL54a (the pin's fixed offsets, measured once) is the row that would move it towards the pin's 1725.22; its difference here is the definition, not the trim.
- blend_replay: unchanged (87 cases, same rows). bbench: unchanged (chamfer 27/0/0, fillet 32/6/0).

**Work counts** (the t_fillets `w=` side-channel): every previously built call keeps the same count except `4332-two-distance-chamfer-of-spline-rim#3`, 9333 → 9347 (+14, 0.15%: one extra foot per open smooth-join rail end). The four new builds cost 7062, 69410, 5016 and 7672.

**Tests.** I drafted a unit test, a cylinder cut by the plane z = 20 + x/2 with its rim rounded, across 12 seam angles. scx's boolean always gives a single closed rim, and it built to truth (within 3e-9) both before and after the change. So it did not reach the split case, and it was dropped. The t_fillets truth rows (oblique and cone) are the regression cover.

**Open.**
- The tee and the elliptical chamfer have no truth.
- An open rail whose corner is not a smooth join still refuses `Trim` by name.

**Sources.** The pin: `fillet_executive/session/original_trim.rs` and `trim_at_creases.rs`, read for the method only. The case JSONs' analytic truths. This doc: "FG1 as built" (the triage row), "BL33 as built", "BL54 as built".
## BL53 as built (11-30)

**Cause.** A chamfer about a circle spine whose round is a coaxial cone (the README pulley's 4 web edges, the enclosure's 4 boss feet) had no closed form in `scx-blend/src/closed.rs`: only the apex shape (a chord meeting the axis) was tried, so every such run went to the general march, whose spans are certified with Taylor interval nets (`scx_surface::blend::net`). That was ~500 ms for four circles (perf: the nets and their station solves were nearly all of it).

**Built.** `closed::chord`: a chord about a circle spine whose round (`Blend::exact()`) is a cone or cylinder coaxial with the spine, or a plane square to its axis, is closed form. Its feet and centre are one Krawczyk-certified `station_in` at the edge's middle; each rail is the rigid coaxial circle through its foot; the bound is the station's bound plus the residuals (foot-to-support, foot-to-round, offset error) at the run's two ends and middle, doubled and rounded up. The rest of `closed::run` (pole check, share of tolerance, crossings, pcurves) is unchanged and decides as before; any refusal there still falls back to the march. A NURBS face across either support (which `run` always turns back) is checked before any work is charged.

**Decisions.**
1. Closed form by revolution, not a faster march. For: the section of a chamfer about a circle spine with a coaxial cone round is the same at every angle, so the rails are exact circles and one certified station proves them all; the answer is exact (volume error 0 against Pappus in the tests) and ~600x faster. Against: a new shape path in `closed.rs` is more code to keep sound; the march's certificate is more general. Adversarial check: could the rigid rail drift off its support away from the station? No for the admitted classes: support and round are both surfaces of revolution about the spine's axis (the round's axis is tested to `ON_RADIUS`; the supports must hold the foot at the residual checks), and the residuals at both ends and the middle are folded into the bound, so a non-coaxial support shows as a residual above tolerance and the run is refused by `run`'s share check, not built wrong.
2. Circle spines only. Line-spine chords (prism edges) are already fast and keep the march; a chord whose round class is not cone/cylinder/plane keeps the march. Open below.
3. Pin first. The pin traces a chamfer around a circle by default (746 ms on a drum rim r10 h6 chamfer 1, release, median of 5) and revolves it into a cone only under the opt-in `fillet_chamfer_cone_on_arc` (WR-421, default off; 27.5 ms; with `fillet_exact_round_classes`, WR-669, 26.5 ms; volume error 1.2e-16). Its fast path is the same algorithm class (revolve the section about the axis). scx keeps it on by default, with the station certified and the residual bound, because the certificate makes it a proof rather than a guess. scx on the same rim: 0.24 ms, volume error 0. On a hub foot (disc r10 h2 with hub r4 h6, foot chamfer 1) the pin's `fillet_edges` refused in all three modes; scx builds it in 0.27 ms.

**Times** (render_svg, release, main box, 3 runs; scene, then the blend op):

| scene | before | after |
|---|---|---|
| pulley (op 2, 4 cone chamfers) | 583.98 / 537.00 / 763.00 ms (blend 581.57 / 534.69 / 760.22) | 3.51 / 3.12 / 3.12 ms (blend 1.01 / 0.90 / 0.90) |
| enclosure (op 14, 4 boss-foot chamfers) | 515.11 / 541.44 / 541.75 ms (blend 510.91 / 536.95 / 537.22) | 5.98 / 5.31 / 5.30 ms (slowest op now shell, 1.33-1.50 ms) |

The six SVGs regenerated into `docs/assets` are byte-identical (git status clean). Pulley volume vs closed form 4.9e-16, enclosure 7.4e-16, contract ok.

**Work counts** (trace budget units):
- bbench `--no-pin fillet chamfer` (brep-bench fd392175): chamfer 24/3/0 to 27/0/0 (ball-on-plate-rim-distance-2-angle-40, -45 and capped-frustum-rim-distance-2-angle-45 no longer time out); fillet 32/6/0 unchanged. 252 runs: 1,061,386 to 57,555 units; 232 runs bit-equal, 20 runs from 1,004,308 units to 477 (closed form).
- t_blend_replay: all 601 runs bit-equal units (51,481); tally unchanged (239 cases: built 160, differs 1, refused 17, unsupported 61).
- t_fillets: outcomes identical on all 291 calls with a count. 277 same, 11 better (sum 27,915 to 3,259; e.g. 16019 2,345 to 35, 2797 2,857 to 35, every-hole-top-rim-chamfer-9-9-fits 4,625 to 55), 3 worse on refused closed attempts:

| call | before | after | why |
|---|---|---|---|
| `3753-circular-pattern-of-hole-and-its-rim-chamfer#3` | 1758 | 1759 | the middle station fails (1 unit charged), march as before |
| `every-hole-top-rim-chamfer-10-full-depth#3` | 30079 | 30117 | the rail circle touches a face across tangentially (`Contact::Tangent`), `crossings` refuses, march as before |
| `report-peg-concave-chamfer-d2#3` | 1025 | 1072 | same: the r8 rail grazes the wall plane y=16 at t=pi/2 |

A fourth (2903-original-rim-chamfer, +52) was removed by checking for a NURBS face across before the station. The `fillets_count.txt` diff (4 `22186-*#0` rows input to setback) is the same before and after this change: pre-existing drift, not re-blessed here.

**Tests.** New `scx-blend/tests/cone_chamfer.rs` (bodies revolved about z, volumes against Pappus to 1e-9 relative, each run asserted closed form with no spans, bound <= 1e-9, round `ExactRound::Cone`, solid check and contract): `an_equal_chamfer_on_a_drum_rim_is_a_closed_form_cone`, `unequal_setbacks_on_a_drum_rim_hold_both_offsets`, `a_chamfer_at_a_hub_foot_fills_the_pappus_volume`, `a_chamfer_between_a_disc_and_a_cone_is_closed_form`. Changed: `tests/trace.rs` test renamed `a_ball_along_a_line_and_a_ball_or_a_chord_about_an_axis_are_closed_form`; its cone run is now asserted closed form (it was asserted marched). None removed.

**Bugs.** `identify` tests `the_four_top_rounds_of_a_block_are_one_closed_chain_of_turns` and `a_tangent_line_and_arc_round_is_one_chain_of_two` fail on the base (606407be) too, with HEAD's `closed.rs` (identify.rs:167, `not_yet` expects Unsupported, remove returns Ok); not this change.

**Overlap.** Only `closed.rs` (a new `chord` function and one match arm) and scx-blend tests; no overlap with BL45b or BL52a code.

**Checks.** See the hand-back tail below.

**Sources.** The pin's fillet solver (`p2.rs` chamfer-around-arc branch, `fillet_exact.rs`) and its fixes notes for WR-421 / WR-669, as reference; Pappus's centroid theorem (test volumes); Krawczyk's operator as already used by `station_in`; Patrikalakis and Maekawa ch. 10 (surfaces of revolution as exact blends).

**Open.**
- A rail tangent to a face across (the two worse calls above) is refused by `crossings`; a certified one-sided touch would let them close and remove the added units.
- Chords about line spines, and rounds of other classes (torus, NURBS), still march.

## BL56b as built (12-01)

Step 1 of row BL56b: the variable-radius round is named on the request. The envelope is not built.

**API.**
- `scx_surface::blend::LawRound { CrossSection, RollingBall }` is a field of `Law`: `Law::new(measure, round, values, origin, scale)`, with `Law::round()` and `Law::varies()`.
- `scx_blend::EdgeLaw::new(measure, round, values, from)` carries it into the law, and `EdgeLaw::round()` reads it back.
- `Blend::new` refuses a law that varies and asks for `RollingBall` with `BlendError::RollingBallLaw` (name `blend_rolling_ball_law`, kind Unsupported). A constant law is the same body under either round and builds.
- `BlendError::kind()` is now a match. `TraceError::Blend` takes its cause's kind, so this refusal lands as Unsupported rather than Refused.
- Record: the new size tag `BallLaw = 5` (`ball_law`) holds a rolling-ball law. `Law = 3` records still read as cross-section, so FORMAT_VERSION is unchanged.

**Callers.**
- The brep-bench cases (`blend_cases.rs`) and the scx-blend tests ask for `CrossSection`.
- `t_fillets` `fillet_variable` and `t_blend_replay` `law` ask for `RollingBall`, which is what the pin's corpus defines. BL56's refusal in the `t_fillets` recipe is removed, so the kernel now refuses by name.

**Counts.** Unchanged.
- The `t_fillets` cone row `cov-fillet-variable-box-edge-1-to-5-on-its-cone#3` stays unsupported. Its cause is now `trace_blend` (the rolling-ball round), not the recipe.
- The `t_fillets` and `t_blend_replay` count files are not re-blessed.
- bbench: fillet 32/6/0 and chamfer 27/0/0, the same as before. All 4 variable-radius cases that built still build.

**Work.** `Blend::new` gains one enum compare, plus a scan of at most 4 values when the size is a law. Nothing else changes.

**Tests.**
- New in scx-blend `tests/law.rs`: a varying rolling-ball law (linear both ways, and cubic) is refused as `RollingBallLaw`; a constant one builds the closed-form cylinder.
- scx-record round-trips a rolling-ball law through `ball_law`.

**Next (BL56b step 2).** `ExactRound::Cone` for a plane-plane linear law, then the characteristic circle in the net (see "BL56 as built", Open).

## BL54a as built (12-01)

Row BL54a: chamfers on curved supports take the pin's fixed offsets.

### What the pin does

- Each chamfered edge is measured at its middle. An edge between two planes keeps its own wedge.
- Any other edge takes the wedge of its chain's edges between planes (the planar anchor), counting only edges of the same chain and size.
  - If those planar wedges differ by more than the rounding of a measured angle (64 eps / sin w), the edge keeps its own wedge and is marked conflicting.
  - With no planar edge, it takes the narrowest wedge of the chain.
- The sizes are turned into offsets once, at that wedge, and the chamfer is traced as an offset round.
- Held (stationwise) setbacks are used only where the planar wedges conflict and the sizes are uniform equal distances.

### What landed

- `chain::measure_chain` reads each link at its middle once and gives its reading, its chain wedge and whether it conflicts. It is the pin's rule rewritten over scx's chain, with no extra budget beyond the reading `run` already made.
- `trace::run` uses that reading, turns the sizes into offsets at the chain wedge, and keeps held setbacks only when the link conflicts or the setbacks are unequal. The BL54 check (`trace_leaves_wedge`) still guards every held run.
- One implementation per case:
  - equal setbacks without a conflict: fixed offsets;
  - unequal setbacks: held until BL54b (fixed offsets fold there, see below);
  - conflicting planar wedges: held, the pin's stationwise case.

### Decision: unequal sizes stay held until BL54b

- For: the tilted bar (wedge 70 to 110 degrees, sizes 1.0 and 0.6, measured at 70) folds under fixed offsets; its second setback is about -0.014 at 110. The pin avoids that with `unfolded_wedge`, which is BL54b. Without it, fixed offsets would build a folded chamfer there.
- Against: unequal chamfers on curved supports still differ from the pin until BL54b.
- Adversarial check: "the middle measure depends on the seam of a closed single-edge rim, so the chamfer changes with where the seam lies." True for the pin as well: it measures at the parameter middle. Matching the pin keeps the same bodies as the reference; no corpus count changed with it. A seam-free measure (the narrowest wedge over the whole edge) would differ from the pin and needs a truth case to justify it. Recorded as Open.

### Deliberate test change

- BL17c's tilted-bar test for equal sizes now expects fixed offsets: `an_equal_chamfer_keeps_its_offsets_where_the_wedge_varies` (tests/size.rs) checks a constant offset section whose setbacks drift with the wedge (most minus least above 1e-2). It replaces the held-setback expectation for equal sizes on purpose.
- `a_chamfer_holds_its_setbacks_where_the_wedge_varies` (unequal sizes) is unchanged and now says why: until BL54b.

### Outcome changes

- t_fillets counts, t_blend_replay counts: unchanged.
- One refusal changes its cause: `chamfer-slot-back-wall-across-a-rounded-groove-0-4#25` was unsupported at `BL16: blend_unrolled Chain`, now unsupported at `plan_trace trace_station` (edge 23, plane against the groove cylinder: the station at t = -0.253 is not proved, residual 0.069). The same failure appears with the edge's own wedge (offset 0.932) instead of the anchor (0.966), so it is the station proof of an offset round at this size, not the wedge choice. The round of r 0.9 on the same edge traces. It stays unsupported, as before; the pin builds it.
- 14283 (equal, truth V 740832.7227): now traced with fixed offsets; still unsupported at `trace_tangent_end` (edge 17's faces meet tangentially at its end). It needs BL52b's tangent-end endgame.
- 2893-elliptical (unequal 2-distance): stays held (BL54b) and still fails at `blend_trim`.
- bbench chamfer: 27 built and 1 scx, row for row as before.

### Work counts

- `measure_chain` replaces the per-run middle reading (same count) and adds one `decide_sides` per link (no budget, no iteration). No added work on held runs.

### Checks

- fmt, `cargo clippy -p scx-blend --all-targets -- -D warnings`: clean.
- Full unfiltered nextest of scx-blend: 234 of 234 pass (1 skipped).

### Open

- BL54b: `unfolded_wedge` for unequal sizes, then 2893-elliptical's blend_trim.
- The station proof on the rounded-groove chamfer (above).
- Seam dependence of the middle measure on closed single-edge rims (pin convention).
## BL55 as built (11-30)

**Which side is right: the pin.** `every-fillet-after-fillet-front-r3-then-vertical-r2#3` rounds a 40 x 30 x 20 block's top front edge 3, then the chain at x = 40 (the vertical edge, the r3 arc, the top edge along y) 2. Across the arc the ball rolls between the plane x = 40 and the r3 cylinder, its centre `3 - r` from the axis: the round is a torus of major `3 - r`, minor `r`, a spindle for `r > 1.5`. The part the face keeps is the quarter of each section toward the corner, `(3 - r) + r cos` of its angle from the axis, at least `3 - r`, so the spindle's self-crossing on the axis is never reached and the round fits up to 3; past 3 the centre's offset folds on the cylinder (`TooTight`, fits 3). Removed volume in closed form: `A(r) = (1 - pi/4) r^2` along the straight lengths 17 and 27, and over the quarter turn by Pappus `(pi/2)(3 A(r) - M(r))`, `M(r) = r^3 (5/6 - pi/4)` the corner's first moment about its side on the cylinder. At r = 2 the body is 23881.5306, which the pin's 23881.53 meets. scx's fit 1.49998 is the horn torus `r = R/2`: a limit of our surface kinds, not of the room.

**How each measures the room.** The pin's room checks (`blend/round_room.rs`, `blend/band_room.rs`) run on the built faces after the build; nothing in them caps this call, and its torus (`surface/torus.rs`) takes a spindle (minor above major), so `blend/fillet_exact.rs` (`fillet_exact/rational.rs`, the torus class in `fillet_solver/p4.rs`) makes the arc's round an exact torus. scx refused through no room check: our `circle_round` (scx-surface `blend/exact.rs`) has no spindle kind (`Torus::new` refuses `minor >= major`), so the arc's round is a net (`on_net`, a `Procedural` blend). Its join rib is shared with the exact vertical round, which made the edge first as a circle; the net's end runs against that edge, so `against_rib` asked `pcurve_of(circle, procedural)`, got `NoClosedForm`, and the face was refused (`Rib`). BL42's `refit` then bisected the scale down to the last size whose arc round is exact and named it `TooLarge { fits: 1.49998 }`.

**The fix (insert.rs only).** `against_rib`, on `NoClosedForm` for a `Procedural` face whose points are exactly its net (`Procedural::exact_net`, the blend kind), fits the edge's pcurve on that net (`spline_pcurve`, within the blend's tolerance, certified span by span) and records the certified bound with the use (`use_bound`, as rails do). `add_face` takes the tolerance and the budget for it; a spent budget or a stop in the end ribs now passes through instead of being renamed `Rib`. Every other refusal is unchanged.

- For: the smallest change that builds the truth; the fit is certified against the face's own points; it reuses the scx-surface fitter and the rails' bound recording; no shared geometry changes.
- Against: the pin's route, an exact spindle torus (scx-surface `Torus` and `circle_round`, with closed-form pcurves), is the better end state (smaller faces, closed forms throughout) but touches shared geometry (scx-surface, and every reader of `Torus`) and the difftested torus code; left Open below. A net face where an exact one is possible costs more downstream (booleans, mass) than a torus.
- Adversarial: could the fit hide a wrong body? The fit refuses past the tolerance (the net's iso row and the circle must agree there) and its bound is certified, so a mismatch stays a refusal; volumes at 1.6, 2, 2.5, 2.9 and 3 meet the closed form to 4e-11 (below).
- Sources: the pin (above); Hoschek-Lasser and Varady et al. on rolling-ball blends (the ball-centre offset and the spindle/horn torus classes); Piegl-Tiller for pcurve fitting. No other kernel source read: the question was which body is right, decided by closed form.

**Built volumes** (scratch run, 1e-10 relative mass accuracy; closed form minus built): 1.4 0, 1.5 0, 1.6 3.6e-11, 2 4.4e-11, 2.5 2.5e-11, 2.9 3.6e-12, 3 0; 3.5 refused `TooTight` fits 3. Before: 1.6 and up refused `TooLarge` fits 1.49998.

**Tests.** New `crates/scx-blend/tests/spindle_round.rs`: `rounds_past_half_the_earlier_radius` (1.5, 2, 2.9, 3 build the closed-form volume to 1e-9 relative; the spindles' face is the net) and `past_the_earlier_radius_is_refused` (3.5 refused naming fit 3). No test removed.

**Changed rows.** `t_fillets` (re-blessed after merging main): `every-fillet-after-fillet-front-r3-then-vertical-r2#3` refused to built truth, the only row changed. `4782-fillet-two-end-verticals-past-a-full-round#3` stays refused truth. None worse. `t_blend_replay`: no row changed.

**Work counts.** The new branch runs only where `pcurve_of` answered `NoClosedForm` on a `Procedural` face, which before refused the face: no call that built before reaches it, so they do no new work. bbench `--no-pin chamfer fillet` before and after: identical (59 built, every row the same). The new work is one certified pcurve fit per such join on calls that were refused before.

**Checks.** `cargo fmt --all --check` clean; `cargo clippy -p scx-blend -p scx-difftest --all-targets -- -D warnings` clean; `xtask lint`: "lint: passed"; `cargo nextest run -p scx-blend` (unfiltered, after merging main): "243 tests run: 243 passed (10 slow), 1 skipped"; `t_fillets` and `t_blend_replay`: "test result: ok".

### Open

- An exact spindle torus (the pin's route): scx-surface `Torus` with `minor > major`, `circle_round`'s spindle class, and closed-form pcurves on it; then this face is exact and the fit above is not reached for it.
- A net face's join whose shared edge runs *with* its rib takes the rib's own pcurve over the edge's interval; where the edge was made by an exact neighbour (a circle in angle, not the net's `v`) the parameters differ. Not reached by any case here; worth a check when nets meet exact rounds more often.

## BL9n as built (12-01)

**Landed (sub-step: the Turn mitre of two chamfers or chords on curved supports).** A chord
corner of two chamfers or chords at a turn, where a support is not a plane (so the faces are
nets, not the closed-form chamfer plane), routes `Built(Turn(Mitre))` where the two rails
beside the sharp edge leave their supports at one point, within the reach the corner step
allows any rail end (four approximation tolerances and the runs' bound): new module
`scx-blend/src/turn.rs`, `closes(body, plan, corner)` at the route and
`net_mitre(...)` at the solve, called from `corner::mitre` after the plane case.
The mitre is the curve the two nets meet in, traced by `scx_ssi::general::intersect`; the
branch through the side point is cut where its pcurve on the first net reaches the shared
rail's `v` row, the four rails are trimmed to its two ends, and both faces end `Rounded` on
it as their one rib. A refused trace is `InsertError::Mitre { vertex, cause: SsiError }`
(`blend_mitre`, kind the intersector's: Unsupported, Exhausted or Cancelled), never the
Defect `blend_corner_solve`. Turns of curved supports that do not close (the pin's
`FilletXSideFace`), three or more chamfers on curved supports, and round (ball) mitres on
curved supports stay row BL22b's by name (`blend_corner Turn`). No other file's owner area
was touched: corner.rs (route condition, `mitre` gains `budget` and `stop`, four
`CornerError` variants), insert.rs (the `mitre` call and its error mapping, one variant),
lib.rs (`mod turn`).

**Join seam (scope addition, flange-ledge#20).** Folded in and then dropped at the merge with
main: row BL33b (80 BL33b as built) had landed the same split in `Insert::crossings`, an open rail at
a plain join cut where any support edge at the vertex (a seam among them) crosses inside its
run, and the loop rejoined after the re-ends, one implementation, so BL9n keeps none of its
own. Measured locally on BL9n's own split before the merge, with the held rib cut applied (not
committed): vertex 9's boss seam 13 and vertex 10's tube seam 16 split and re-end; the call
then stops at vertex 8 (`blend_rib`), a different shape: edge 8's rail on face 3 leaves face 3
across edge 9 (a real edge, faces 3 and 4) before the join, so the join's rib foot on face 4
is not that rail's end, a support hand-off at a join (overflow's), left open.

**Outcomes.** t_fillets: `3779-chamfer-all-spline-spans#3` goes from `unsupported BL9:
blend_corner Turn` to `built` (no truth in the corpus; V=5499.580239, the pin's to the
printed digits; the check and contract pass). `1080-chamfer-equal-slope-basin-1-mm-rim-loop-0-5#3`
moves from `BL9: blend_corner Turn` to `BL16: blend_unrolled Partway` (all four turns now
mitre; the run overflows, row BL16's). No other outcome changed (table diffed against the
base run). `fillets_count.txt` re-blessed for the 3779 row; `blend_replay_count.txt`
unchanged.

| call | pin | before | after |
| --- | --- | --- | --- |
| 3779-chamfer-all-spline-spans#3 | built, V 5499.580239 | BL9 blend_corner Turn | built, V 5499.580239 |
| 1080-...-rim-loop-0-5#3 | built truth | BL9 blend_corner Turn | BL16 blend_unrolled Partway |
| 1080-...-rim-loop-2#3 | built truth | BL9 Turn | BL9 Turn (two turns close; two runs untraced, overflow's) |
| 5835-...-rim-0-5-4-edges#3 | built truth | BL9 Turn | BL9 Turn (two of four turns 0.124 mm apart: FilletXSideFace) |
| 5835-...-rim-2-two-edges#3 | built truth | BL9 Turn | BL9 Turn (run untraced, overflow's) |
| 5835-...-4-mm-rim-2-2-edges#3 | built truth | BL9 Turn | BL9 Turn (0.31 mm apart: FilletXSideFace) |
| 851 (plane and cone) | built | BL9 Turn | BL9 Turn (exact faces, not nets: a round mitre's) |

**Pin.** `fillet_geom/p4.rs` `calc_nx2_vert_fillet_x_fillet`: the two fillet surfaces of the
cross-section edges are intersected (`srf_srf_intersection`, a marcher with no certificate) at
the fillets' approximation and angle tolerances, and the curve's end nearer the processed vertex
across the `FilletXSideFace` edge is the vertex. Kept: the mitre is the two blend surfaces'
intersection, between the shared-support crossing and the side point. Left: the uncertified
marcher (the general intersector certifies each branch, and the branch is accepted only with
`to_intersection` and both `on_surface` bounds within the resolution's approximation, which is
the face's own tolerance); the `FilletXSideFace` cut (refused at the route, BL22b).

**Proof (Certified).** A procedural blend face evaluates as its net, so a curve certified on
both nets is certified on both faces. Each net is continued past its rims and ends by
`NurbsSurface::extended` (each line as its end piece's polynomial; bit for bit the same surface
inside its domain), so the two ends of the mitre, each on two rails and at a run's end, are no
corner of both survey boxes at once; on the nets as given the survey refused exactly there
(`Unresolved` at the corner of 3779, `Uncertified` on the NURBS block). The two boxes take
different pads (a quarter and three eighths of `v`, an eighth of that of `u`) so their rims do
not cross the mitre at one point either. The rib is the branch's arc from the side point to the
shared row, inside both domains. Certificates: 3779's branch is accepted, so within the 5e-6 approximation;
the NURBS block `to_intersection` 2e-12 to 5e-12, `on_surface` under 1.1e-12.

**Decision (proposed ruling).** Mitre of two nets by the general intersector over the
extended nets, cut at the shared row. For: it is the pin's method (surface-surface
intersection of the two blends) with a certificate the pin lacks; one implementation for every
net pair; the rails, the nets' `v` rims, need no separate rail-net search. Against: the pads
are a fixed fraction, not derived (a branch leaving through the padded region is cut, never
used, but a very short side arc could leave the survey near a pad corner again: refused by
name, not wrong); the side and shared ends come from foot inversions within reach, as in
BL7n. Adversarial check: a turn whose side rails leave apart is refused at the route (gap
test) and again at the solve (`Apart`); a branch whose ends do not sit on both shared rails
within reach is skipped, so an unrelated branch of the two nets cannot be taken as the rib;
an uncertified branch is refused, never used.

**Tests.** `scx-blend/tests/turn_nets.rs`
(`two_chamfers_on_nurbs_supports_mitre_as_on_the_planes`): the 10 mm block with its top and
two sides as their exact NURBS images, two equal chamfers d in {0.5, 1, 2.5} at the turn:
sound, volume `1000 - (10 d^2 - d^3/3)` within 1e-6 relative, and the mitre's two ends at
`(10-d, 10-d, 10)` and `(10, 10, 10-d)`. No test removed or weakened.

**Sources.** The pin (`fillet_geom/p4.rs` Nx2 fillet-by-fillet vertex, `srf_srf_intersection`);
80 BL7n as built (the plane mitre and its reach); `scx_ssi::general` (research 62, its
certificate); Várady et al. on vertex blends (consulted for the turn's taxonomy);
Hoschek-Lasser on surface-surface intersection by marching; Piegl-Tiller (end-piece extension of
B-spline curves and surfaces).

**Work counts** (throwaway counters, t_fillets and blend replay, removed before commit). The
curved-turn route's `closes` runs 19 times and `net_mitre` 4, both only on turns that were
refused before (`curved()` is lazy, so plane turns do no new work). bbench fillet and chamfer:
chamfer 27 built, fillet 32 built and 6 refused, before and after, the same calls.

**Open.** The non-closing curved turn (`FilletXSideFace`: one face cut by the other's side
face; 5835 rim-0-5 and 4 mm), three or more chamfers on curved supports, and the ball/round
mitre on curved supports stay BL22b's. 1080 loop-2 and 5835 rim-2 wait on their runs (overflow). A join where a rail leaves its
support across a real edge before the join's section (flange-ledge#20 vertex 8) is open.
## BL36d as built (12-01)

**Outcome: the straight-edge sub-group, built where certified.**
- t_fillets: 6 calls the pin builds to truth now build to truth: 1080-chamfer-runs-into-openings-cut-by-them#3 (was `Section`), 12342-round-wall-edge-r5-past-the-wall-refused#0 (`NotStrip`), 324-fillet-over-hole-cut-by-overlong-cylinder#3 and 324-fillet-over-hole-overlap#3 (`NotStrip`), 4055-chamfer-bar-edge-over-joined-pin#3 (`Section`), every-chamfer-pocket-rim-5-5-past-the-floor#3 (`Section`).
- The replay: the 3 `issue_2845_stepped_wall` rows (`the_wall_alone_past_its_width_is_trimmed_at_its_crease#r{4.5,5,6}`, `NotStrip`) build to truth.
- Every other call stays refused by name, under a more exact name where the crease path reached further. No wrong body. No other row changed outcome or work count.

### What the pin does
The rows here are `Overflow::Off` plans: the round is wider than a face it rolls on, so the trace starts outside and the chain has no trace. The analytic roll (BL16, `At::roll`) takes only a 4-edge strip with a circular round. The pin sends the rest to the same `TrimAtCreases` as BL36c (`fillet_overflow.rs`): the round's sheet on the supports continued past their faces, cut at the creases. Its tangent rollover (a face that runs on smoothly into the next) is a different method, in the fillet solver (`fillet_solver/p5`), not the crease trim.

### What was built
1. **Off chains on the crease path** (`crease.rs`). Where the plan has an `Off` for the chain and no trace, `section` builds the round's definition from the edge and its two planes: each rail a line along the edge through its foot, its pcurve on the plane, the span the edge's length padded by twice the setback plus the offset. The `Blend` the made face carries is that definition. Any part that fails is refused as `NotExact`.
2. **The gate** (`insert.rs`, `once`). A plan whose overflows are all `Leaves` or `Off` is offered to the crease path when the analytic roll refuses it (`rolls`). A roll that builds keeps the routed path; the roll is passed on to `once_routed`, so it is planned once (the double planning had raised 190-disc-rim and every-hole-top-rim by 4 work each in the first draft; both are back to base).
3. **Caps** (`left`): a rail whose face the round is off has left its face, so the end face's plane is the cap there, by BL36c's rail test.
4. **New refusals, by name** (`RollWhy`):
   - `Concave`: a concave chain (was reported as `Partway`, which named the wrong cause). The trim takes a convex round's region away; a concave one's would be added.
   - `Rollover`: the face the round is off runs on smoothly across another edge into the next face (normals parallel there, the faces continuing each other). Truth rolls the ball over onto the next face, so the crease trim's cliff is the wrong body: the first draft built `full_length_convex_rollover_builds` 2e-4 to 1.7e-2 off in volume and two `a_convex_round_larger…` rows where the pin refuses. All 7 are now refused as `Rollover`.
   - `Interacts` (existing name, new use): another chain rounds an edge of the face a round is off. The two rounds meet over that face, and two separately cut regions do not build that. bbench `fillet/round-swallowing-a-tiny-face` (two rounds over a 1e-4 flat, truth one quarter cylinder) caught this: the first draft built it `wrong` (dV 2e-3); it is refused again.
   - A roll refused as `Blocked` stays `Blocked`: both rails are off (4782, the round wider than both faces) or a new end falls off its edge. The crease region would run past both faces; on 5158 the boolean reported a seed defect.

### Certification
As BL36c: planes, lines and the run's cylinder are exact, the boolean certifies the sections and classification, the caps pass the rail test, and nothing is fitted. The definition built for an `Off` chain is closed form (lines and their pcurves on planes).

### Per-call outcome changes
- **t_fillets**:
  - to `built truth`: the 6 above (work 42, 33, 30, 30, 29, 117);
  - `Section` → `NotLine` (arc edges): 1080-chamfer-sloped-basin-1-mm-rim-2-past-the-rim, 1113-chamfer-arc-top-edge-full-wall-height, 2893-chamfer-two-distances-past-the-bottom, 851-chamfer-arc-top-edge-9-5;
  - `Chain` → `NotLine`: the 14 18823-chain-and-wall-window rows, 18823-chamfer-slot-wall-edge-running-on-into-a-round, chamfer-slot-back-wall-across-a-rounded-groove-0-4#25, round-slot-back-wall-across-a-rounded-groove-r0-9#25;
  - `Chain` → `Concave`: 20421-round-ending-on-a-side-a-hair-inside…, cov-fillet-exact-cylinders-touching-at-a-point-r1, every-block-cylinder-tangent-concave-arc-r2-no-tangent-chain;
  - `NotStrip` → `Interacts`: 12342-round-wall-and-ledge-edges-r5-refused (the ledge's round bounds the wall's top; the pin refuses it too).
- **Replay**:
  - `NotStrip` → `built truth`: the 3 stepped-wall rows;
  - `NotPlane` → `Rollover`: `a_convex_round_larger_than_the_round_beyond_is_not_rolled_over#{3_1_2.5,3_2_2.4}`, `full_length_convex_rollover_builds#*` (5);
  - `NotPlane` → `Concave`: `a_round_past_a_side_running_into_a_boss_rolls_onto_the_boss#*` (5), `full_length_rollover_builds#*` (5);
  - `Partway` → `Concave`: `blend_hollow…is_refused#with_the_inside_round` (a rename of the cause).

### Tests
`crates/scx-blend/tests/overflow.rs`:
- New: `a_round_wider_than_its_wall_is_trimmed_at_the_crease`, an L section rounded at 2 over a 1 mm wall, `V = 110 − 10(2 − 2π/3 + √3/2)`, the made face a cylinder of 2.
- New: `two_rounds_swallowing_a_narrow_flat_are_refused_as_interacting`, the bbench swallowing case.
- Renamed: `a_concave_rail_leaving_partway_is_refused_as_partway` → `a_concave_rail_leaving_partway_is_refused_as_concave`, now asserting `RollWhy::Concave`. Same body, same refusal; only the name of the cause changed.
- No test removed.

### Decisions (proposed rulings)
1. **Off chains reuse the crease trim.**
   - For: one implementation, the pin's own method for these rows, certified as BL36c.
   - Against: a boolean per round (work above).
2. **A smooth run-on is refused as `Rollover`, not trimmed.**
   - For: truth there is the rolled-over ball; the trim gave wrong volumes.
   - Against: 5 `full_length_convex_rollover_builds` rows the pin builds stay refused.
3. **`Blocked` stays refused.**
   - For: no defect reaches the caller (5158 was a boolean seed defect).
   - Against: 4782 and 5158, pin-built, stay refused.

### Sources
- The pin's `fillet_overflow.rs` (`TrimAtCreases`) and `fillet_executive::session::trim_at_creases`, read for the method; `fillet_solver/p5` for where the tangent rollover lives.
- "80 BL36c as built" and "BL16 as built".

### Checks
- fmt, `cargo clippy -p scx-blend --all-targets -- -D warnings`: clean.
- nextest `scx-blend --test overflow`: 13 of 13.
- Difftests t_fillets and t_blend_replay: pass, re-blessed.
- `xtask lint`.
- bbench `--no-pin fillet chamfer`, base vs branch: chamfer 27/0/0 both, fillet 32/6/0 both, the same 6 not built (none of the bbench cases is one of these rows).
- t_fillets: every row whose outcome is unchanged keeps its work count (190-disc-rim 20, every-hole-top-rim 24).

### Open
- **`NotLine`** (4 Section and 17 Chain rows now name it): arc edges, a torus or cone region by revolve; tangent joins mitred with normal `d1`.
- **`Concave`** (3 t_fillets, 10 replay): the region is added, not taken.
- **`Rollover`** (7 replay): the ball rolled onto the next face (the pin's solver path).
- **`Blocked`** (4782, 5158) and **`NotLine`** fillets (1080-fillet-sloped-basin-r4, 851-fillet-arc-top-edge-9-5 and full-wall-height).

## EC1 as built (12-01)

EC1 probe (research by @N3MI). Of the 51 post-pin fixes that mended a wrong or invalid body, 14 were left out because scx has no such operation (STEP, FCStd, DXF and STL import and export, sheet metal, drawings, sketch projection, an internal analytic-copy bound, a speed-only change) or cannot express the shape (a coil profile on a plane that misses the axis: `screw` always puts the profile in a plane holding the axis). 29 were rebuilt as our own small cases and run; 8 are Open. All 29 are in `crates/scx-offset/tests/ec1_probe.rs` (28 tests, each named by shape; the file reaches make, boolean, blend, offset, bodyq and check, so it needs no pin). Each test asserts scx's current outcome; the volumes are closed forms (Pappus, Steinmetz, rounded-box, Green's theorem on a removed corner), never pin output.

**Result: 0 wrong bodies.** 19 cases come out truth (valid solid, contract passing, volume to the closed form, mostly 1e-9 relative), 8 are refused by name, and 2 end in an unnamed `Defect` on a valid input (not a body, but not a named refusal either; each has an `#[ignore]`d twin asserting the right answer).

| Shape | Operation | Outcome |
|---|---|---|
| cone frustum, round tool overlapping its seam by 1e-5 | boolean (subtract, intersect, union) | refused `TouchSpread` |
| rectangle turned 270 degrees, block flush on either flat cap | boolean union | truth (13.5 pi + 12) |
| block touching a cylinder's rim at one point | boolean | truth (intersect empty; subtract and union exact) |
| bore crossed by an equal cylinder, axis miss 0, 1e-7 | boolean subtract | truth (Steinmetz) |
| same, axis miss 1e-5 / 1e-3 | boolean subtract | DEFECT `LooseSection` / `Loops` (twin ignored) |
| equal cylinders end to end, overlap = tolerance | boolean union | truth |
| equal cylinders side by side, overlap = tolerance / 2 x tolerance | boolean union | refused `Pcurve` / DEFECT `Classify` (twin ignored) |
| slot tool with a corner on a cylinder's rim; tools touching along a line or a point | boolean subtract | truth |
| two separate blocks, box joined flush on one | boolean union | truth |
| pointed cone at 1e5 and 1e7 from the origin | make | truth, valid |
| plate with a boss tangent to its edge, closed shell | shell | truth (cavity = plate core + boss core) |
| plate with a pad of width 2t, narrower, narrower and turned, wider | shell | truth (a pad with no cavity of its own stays solid) |
| plate with a hemispherical dome, wall = radius / less | shell | refused `WallTooThin` / `TopologyChanges` |
| stepped block, upper floor moved down; each floor moved past the other | offset_faces | truth |
| cylinder top rim rounded, seam turned seven ways | blend | truth, equal at every turn |
| ball cut by a plane, rim rounded | blend | truth (Green's theorem) |
| sealed box pocket, all 12 edges rounded | blend | truth (rounded-box void) |
| post foot touching the disk rim at a point, chamfered | blend | refused `Cliff` (together or singly) |
| profile with a split arc, turned, then rim rounded | revolve, blend | truth (the split arcs stay two faces) |
| closed rounded path, profile edge clear of the corner centre | sweep | truth |
| same, edge on a corner centre or within 1e-7 of it | sweep | refused `TightArc` (conservative) |
| profile with a hole round a closed path | sweep | truth |
| screw of a rectangle beside the axis; profile across the axis | screw | truth / refused `Axis` |
| coiled round wire; cut from a shaft end | screw, boolean | wire truth / cut refused `Nurbs` |
| plate turned a whole turn in its own plane | sweep_solid | truth |
| loft through three circles, certified box | tight_body_box | truth (within 1e-4 of 5) |
| rays tangent, shallow and near axial | pick | truth (a ray within the coincidence zone of tangent gives one touch at its closest point) |
| very short arc extruded; arc 1e-7 short of a turn | extrude, region | truth / refused `Degenerate Short` |

**Defects, with suspected causes.** (1) The bore crossed by an equal-radius cylinder with the axis miss between the tolerance and a few thousandths: the two intersection branches pass within a tolerance zone of crossing at the singular points, and the section stage cannot close them into loops (`LooseSection` at 1e-5, `Loops` at 1e-3); an exact crossing and a miss of 1e-7 build. (2) Equal cylinders overlapping side by side by twice the tolerance: the lens between them is thinner than the classifier's zone and a face classification is undecided (`Classify`); at one tolerance the pcurve of a face is refused by name (`Pcurve`). Both should be a body or a named refusal.

**Refusals worth a second look.** The closed-path sweep refuses a profile edge within 1e-7 of a corner centre (`TightArc`), where the profile does not reach the centre; the refusal is conservative, not wrong. The post foot touching the rim refuses at the touching vertex (`Cliff`) however the edges are asked.

**Work counts.** No existing code path changed: none added.

**Checks.** `cargo test -p scx-offset --test ec1_probe`: "26 passed; 0 failed; 2 ignored" (the ignored are the two defect twins); fmt and clippy on scx-offset, xtask lint, see the hand-back.

### Open

Not probed: thicken of a split closed sheet and of a seamed sheet (no sheet-split operation to build them); stitch of a closed shell whose regions are all void; a draft that must keep exact trims; a dome on a chamfered base, shelled; a shell of a lofted neck on a cylinder; a shell of a cut sphere with a hole 1e-4 from its rim; the arc-area bound of a region. Each is a small shape with a closed form when picked up.
## BO23s survey (12-01)

Survey only; no code changed. Measured on main 4b2e152f with t_booleans (363 calls; 99 `unsupported nurbs`, all
built by the pin, 88 of them to truth). Method: a throwaway probe (not committed) tagged every
`BooleanUnsupported::Nurbs` and `BodyqUnsupported::Nurbs` construction with its source line and printed each
operand's surface kinds and the refused entity's curve or surface; a second probe lifted the first wall (below) to
see what stands behind it, and a third printed the `Debug` of every non-`nurbs` refusal and of the loose certificate.

### Where the 99 stop today (first wall)

| site | stage | calls | what is refused |
|---|---|---|---|
| `geom::edge_foot` | 2 (contact and vertex tests in `contact.rs`; the same helper serves faceface and imprint) | 94 | the foot of a point on a NURBS edge (a traced intersection or a lofted/swept rim) whose control hull lies within `reach`: `edge_foot` still calls `Curve::invert`, which has no NURBS arm, so it refuses `Nurbs { at: Edge }` |
| `given::of_edge_face` | 2 (edge against face) | 5 | `intersect_curve` of a NURBS edge against a NURBS face: `SurfaceError::NurbsIntersection`, the pair 77 Q5 deferred |
| classify (`scx-bodyq`), pcurve fit, imprint, faceface's own NURBS arm | 3-6 | 0 | none of the 99 reaches them first |

By folder: ladder 30 (25 of them 06-threads), sweeps 23, booleans 19, threads 19, plastic 4, crashes 2, shell 1,
tessellation 1. The refused edge's two faces, over the 99: NURBS and cylinder 35, NURBS and plane 33, NURBS and
NURBS 11, cone and plane 8, cylinder and plane 6, plane and plane 5, sphere and plane 1.

Not a refusal: the probe found no wrong body. The 99 are refused before any body is written.

### What stands behind the first wall (probe: `edge_foot` by `Curve::invert_within`, RY4's certified inversion)

| outcome of the 99 with the first wall lifted | calls | cause, from the error's `Debug` |
|---|---|---|
| built | 33 | all within 7.8e-8 relative of the pin's volume and area (28 to truth, 5 pin-only); e.g. booleans/4505 coil through a cylinder wall, sweeps/443 loft intersect cone, threads/2038, 4191, 5146, ladder/06-threads/015 nut, booleans/1195 text cut, crashes/4542 fluted wall |
| `ssi_pair` `Uncertified` | 42 | stage 4: the general intersector's branch certificate is just looser than `Resolution::approx` (debug on ladder/06-threads/001: `to_intersection` 4.99e-6 and `on_surface` 6.34e-6 on the cylinder against 5e-6, curve of 3964 control points, one helix). Pairs: Cylinder/NURBS 37 (every modelled thread on a shaft or in a hole, sweeps/2552, 2891, 3088, crashes/4092), Cone/NURBS 4 (threads 006, 017, 027, 028, chamfered ends), NURBS/Plane 1 (sweeps/4683). `faceface::traced` refuses it rather than write an edge with no accuracy (73 §25.2) |
| `nurbs` at `given` | 13 | NURBS edge against NURBS face, as the 5 above (booleans/1140, 13462#16, 3604; ladder 04/011, 06/007, 11/004 housing; sweeps/1140, 1856#10x, 968 ×2; tessellation/1615; threads/2526, 4149) |
| `nurbs` at a face (`of_surface` `Undecided`) | 1 | sweeps/1391: an analytic edge against a NURBS face undecided at t≈1e-7, an end of the edge on the face |
| `ssi_pair` `Unresolved` | 2 | sweeps/5037 (Plane/NURBS), ladder/04/012 (Cylinder/Cylinder beside a NURBS rib) |
| `failed build` (`Defect(Build)`) | 3 | sweeps/793 coil cut by a box, coil split by a plane (#6, #13) |
| `failed exhausted` (5,000,000 units) | 3 | sweeps/3936 loft on a cylinder, 561 extrude the end face of a loft, 561 extrude the start face of a coil |
| `failed imprint_loops` (`Defect(Loops)`) | 1 | booleans/21687#7 |
| `no_exact_pcurve` | 1 | booleans/3011#11, revolved dome 1e-8 off its mirror |

Flags from the probe: the 7 `failed` calls land worse than today's refusal (the harness rejects that), so lifting the
wall alone is not mergeable; 4 of them are defects the Boolean catches in itself (`Defect`) and must be
found before or with the lift. Cost: t_booleans went from 52 s to 1239-1679 s on the same host with the lift. A
profile sample of the slow stretch was 96% in `scx_mass::face::attempt` (the harness's volume and area of the newly
built NURBS bodies: the MA-nurbs enclosure cost 75 §13.85e records), and two built calls charge 1.2M and 2.0M units
(booleans/4505, sweeps/443). Per-call times were not taken; the build row takes them.

### What each waits on, and how the pin builds it

- **The NURBS edge foot (94).** Waits on nothing: RY4 (`Curve::invert_within`, certified per Bézier piece) is
  built and unused here; `edge_foot` keeps the hull cull in front of it. The pin finds edge-against-face contacts
  through the topology solver (`intersect/topology_solver/p2.rs` `solve_edge_face` → `solve_curve_face`) and a
  point's foot on a NURBS curve by Newton from a seed (`nurbs/crv_geom.rs` `closest_pt`), uncertified.
- **The loose certificate (42).** Waits on the general intersector (SM9, built) closing its branch certificate to
  the tolerance it was asked for: today the march returns a branch whose bound is a little over `approx` and
  faceface refuses it. The pin marches the same pairs (`intersect/surface_intersector`, `surface_tracer.rs`) to its
  tolerance and keeps the curve without a bound, which is not portable (04 §1, 12-01).
- **NURBS curve against NURBS surface (13).** Waits on an arm 77 Q5 deferred: `intersect_curve` answers a NURBS
  curve against an analytic surface span by span (RY1) and an analytic curve against a NURBS surface by patch
  search (`nurbs_hits`), but refuses both NURBS. 77 Q5's "against" foresaw this. The pin uses one routine for every
  pair, `Surface::global_curve_intersect` (`surface/surface/p8.rs`): cache-tree leaf boxes, a global solve per leaf
  pair, then combined and culled.
- **The rest (10).** Two `Unresolved` subdivisions, one undecided end root, one pcurve with no exact form, three
  build defects, three budget runs. Each has one or two calls; they are named in the rows below, not designed here.

### Blends

None of the blend refusals goes through these sites. t_fillets (bl55's table at 6758e195) has 125 unsupported, none
from scx-boolean (its crease subtraction never refuses `nurbs` there); the NURBS-dependent ones are blend-internal:
`geom_rib_needs_general` 13 and `geom_rib_trace` 7 (blend_replay: 4 and 1), BL7n's closed-form rib cut and traced
end; `trace_undecided` 9 and the NURBS knot-line `trace_rail` 7, the rail tracer's. So the rows below unlock 0 blend
calls by count. BO23f's work is in the same march BL14h traces ribs with, so it may move some `geom_rib_trace`; not
counted.

### Proposed build rows (by calls unlocked)

| Row | Scope | Target calls | Depends on | Model |
|---|---|---|---|---|
| BO23e | `edge_foot` reads a NURBS edge by `Curve::invert_within` (budget and stop the Boolean's), hull cull kept in front; the 3 `Defect(Build)` (sweeps/793 coils) and the `Defect(Loops)` (booleans/21687#7) it exposes found and fixed, and the 3 budget runs either built or kept refused by name, so no call lands worse; per-call time and work before/after, and the harness's mass cost on the new bodies measured (if `scx_mass` dominates, a separate MA row, not this one) | the 33 built above, first wall lifted for all 94 | RY4 (built) | Opus |
| BO23f | The general intersector's branch certificate closed to the asked tolerance (refine or re-fit the span whose on-surface or to-intersection bound is over it) instead of returning a looser branch; long helices (thousands of control points) in budget | 42 `Uncertified`: 37 Cylinder/NURBS threads and coils, 4 Cone/NURBS chamfered threads, sweeps/4683; what each meets next re-surveyed in the row | BO23e | Opus |
| BO23g | `intersect_curve` for a NURBS curve against a NURBS surface: Bézier pieces of the curve against Bézier patches, hull culling and certified roots as `nurbs_hits`, undecided refused by name (lifts 77 Q5) | 13 at `given`: the 5 refused there today (sweeps/1856#108, 968 ×2, tessellation/1615, threads/4149) and the 8 behind the first wall | none for the 5; BO23e for the 8 | Opus |
| BO23h | Residue after BO23e-g, re-surveyed first: `Unresolved` subdivisions (sweeps/5037, ladder/04/012), the end root on a NURBS face (sweeps/1391), the fitted pcurve (booleans/3011#11) | 4 | BO23e-g | Opus |

Not proposed: a classify (RY3, built) or fitter (BO24, built) row; none of the 99 reaches either first, and the 33
built through both. Order: BO23e first (it gates 94 of the 99), BO23g's 5 can run beside it, then BO23f.

Open: what stands behind BO23f's 42 (a third wall is not yet seen); whether the mass cost belongs to the Boolean's
rows or to an MA row; per-call times.
## OF13 as built (12-01)

Branch `of13`. Two changes in `scx-offset`: a corner of four planes parts into an edge in the
plane offset (`planar.rs`), and one width certificate for thin features replaces the cylinder
pin (OF8) and convex boss (OF9) tests (`thin.rs`).

**The 13 `TopologyChanges` calls in `t_offset_replay`, by cause.**

| Calls | Truth | Cause | Here |
|---|---|---|---|
| `wr657-two-chamfers-shell-{-1-open-x30, -1-open-y0, 1-open-y0, 1-open-chamfer0, 1-open-chamfer9, 1-open-x30}` | vol | A corner of four planes (two chamfers meeting at a box corner) whose moved planes no longer meet in one point; the raw plane offset leaves a gap and is not closed | Fixed: all six land truth |
| `frustum-on-ledge-shell-in-{0.5,1,2}-open-end-and-lid` | vol | Planes tangent to a cone and a cylinder (04, OF15 ruling: stays refused) | Still refused, OF15's |
| `cut-ball-cap-moves-out-25-past-the-sphere`, `countersink-cone-moves-out-3.5-past-the-wells-foot`, `ringed-countersink-cone-moves-{-2,2}-closes-a-face` | refuse | The true answer is a refusal | Still refused by name |

None of the 13 is a thin-feature call: OF13's thin bosses, tilted and open-base pins and the
rounded disc are not in the replay (80 OF8 as built said so for the disc). The wr657 corner is
not in OF13's row text; it is taken here because it is the shell cause the replay names and the
fix is small and local. Flagged as a deviation.

**Corner split (`planar::split`).** The pin's lesson (`wr_657_offset_splits_corner_vertices`,
"the corner becomes the edge the offset needs", default since solidcore#2981): at a vertex of
four plane faces, no two parallel, whose moved planes miss one point, two opposite faces become
neighbours along a new edge. Which two is decided in closed form: near a convex corner the body
is the intersection of the four half-spaces, so `b` and `d` join when the meet of `a`, `b`, `d`
lies inside `c`'s moved half-space, else `a` and `c`; a concave corner (union) turns the test
round. Each joined face gets two corners (through the other's moved plane), as the existing
parallel-neighbour pair does. Kept as before: three-face corners, parallel planes, corners
neither convex nor concave, and moved planes that still meet within tolerance.

- For: exact (plane meets only), local to the raw soup, no new surface kinds; the pin's rule.
- Against: corners of five or more planes, and mixed (saddle) four-plane corners, still leave a
  gap and stay `TopologyChanges`.
- Adversarial: a closed shell of a symmetric chamfer meets in a point: kept by the tolerance
  test, so no zero-length edge is made. The decision is a sign of one plane test; where it is
  within tolerance the corner is kept (the old behaviour).

**Width certificate (`thin::feature`).** The pin (`thin_features.rs`) floods features across
convex edges (at most half the faces), takes each off with a planar cap and keeps it if its
room test finds no witness, which shows a cavity but never proves there is none; all features
come off together before one offset (solidcore#3353, kept). Here a feature is every face reached
from a loop of a plane, non-open base face without crossing it, touching the base only round
that loop, no face open, every edge on the base's outer side. Its faces must be planes,
cylinders or cones (ruled: a linear function's extremes are on the face's edges) and its edges
lines, circles, ellipses or a collapsed apex (a circle's or ellipse's full-curve extent, never
less than the arc's). It is thin when along some direction `u` in the base plane its width is at
most twice the wall: a line along `u` through any feature point stays parallel to the base and
leaves through the feature's own faces at both ends, at most that width apart, so the point is
within the wall of the boundary and no cavity is lost. Directions read: the base frame's axes,
each feature plane's normal projected into the base plane, and across each cylinder's or cone's
axis (and square to that). This is Certified (a closed-form bound); anything else is not a
feature and keeps the refusal. One implementation: `pin()` and `boss()` are removed.

- For: one test covers OF8 pins (width 2r), OF9 convex bosses, and now non-convex prism bosses,
  frustums and tilted pins; it is a proof where the pin's is a search for a witness.
- Against: conservative (an L is judged by its overall width, not its arms'); faces of other
  kinds (a dome, a torus) are not certified.
- Adversarial: the whole body flooded from a face's outer loop lies on the base's inner side, so
  the outer-side test refuses it; a pocket (feature below the base) likewise. Caps and the base
  are plane, so `delete_faces` fills the footprint on the base's plane, as the mitred offset
  runs the base on across it (OF8's reading).

**Still refused (Open).**
- Cone to its apex: certified thin, but `scx_local::delete_faces` refuses taking off a face
  bounded by a collapsed apex edge (`NonManifold`); the wall's refusal stands. Test
  `a_cone_to_its_apex_keeps_the_walls_refusal` holds that and names the truth for when it is
  built.
- Pins on curved bases (the ray along `u` may leave through the base's footprint) and on open
  faces (the pin would be left standing on nothing): refused, `WallTooThin` by name.
- Rounded disc at wall 1 and 1.2 in configurations (-5, -5) and (0, 0): `TopologyChanges`
  (probed; the moved torus no longer reaches the unmoved open plane, so a step surface is
  needed, no truth yet). (-5, 0) builds; 1.5 builds in all three.
- Five-or-more-plane and saddle corners in the plane offset.

**Work counts** (throwaway prints, not committed; full offset replay, 567 cases' one test):
the corner test ran at 114 vertices (each once per raw soup, cached by vertex), joining 6 (one per
wr657 two-chamfer call); before, 0 (those calls refused). The feature test ran on 50 footprint
loops, 38 floods over 255 faces in all, only on shells already refused (the `shell_without_pins`
route); before, the same calls ran `pin()` and `boss()` on every face. No change on the
direct shell path.

**Replay** (`offset_replay_count.txt` re-blessed): 6 calls from `unsupported` to truth, none
worse; the other 7 `TopologyChanges` unchanged.

**Tests.** `offset_split_corner.rs` (new): the chamfered block shelled in 1 open at x = 30 and
out 1 open at y = 0, each against its half-space volume (box less two triangle prisms plus their
overlap), `Solid`, equal record bytes. `offset_thin.rs`: a frustum, an L-shaped boss and a pin
tilted 30 degrees on a block, each closed form (frustum volume; prism area times height; a
slanted cut of a cylinder holds `pi r^2` times the axis length), all three refused before this
change; a pin on an open face and a cone to its apex keep `WallTooThin`. No test removed or
weakened; OF8's and OF9's tests pass unchanged.

**Sources.** The pin (`thin_features.rs`, the wr_657 test). The certificate is our own design;
no outside source was read for this row.
