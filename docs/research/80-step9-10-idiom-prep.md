# 80 - Steps 9 and 10: the idiom hunt ahead of the blend and the offset

Written for solidcorex, 2026-11-29. Step 9 of 01 §10.2 is layer 10, `scx-blend`, with the new
fillet system only. Step 10 is layer 11, `scx-offset`. The gates are:

- **Step 9:** every corner the pin's old classes took is built, or `Unsupported` by name. None is
  refused.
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
| `O/round_face.rs` | 418 |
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

- the section's numerics go to `scx-num`;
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
  - Overflow goes first: `O/blend.rs:1984-2021`, switched by `const OVERFLOW_GOES_FIRST: bool =
    true` at `:1206`.
  - The roll-over is built in two passes after the corner step refuses: `:2030-2045`.
  - The "chain alone" second pass runs after a refusal: `:2079-2095`, `chain_alone` at `:1465`.
  - In each case the kernel's face log and the session's note are saved and put back
    (`k.blend_face_log`, `:2038`, `:2073`).
- **Try-chains of builders.** 61 §0.5 lists them:
  - F1: `c3_try_analytic` and the exact-class ladder (`BL/fillet_solver/p4.rs:504-507`,
    `:2220-2265`; `BL/fillet_geom/p3.rs:1319`).
  - F4: the session retry (`FE/session.rs:2504`).
  - F5 and F11: the Setback falls back to a patch (`FE/session.rs:3185`, `:5811`;
    `BL/blend_setback/setback.rs:1192-1340`).
  - F12: the Ball's closed form tried first (`BL/blend_corner/ball.rs:574`).
  - F6: the Coons patch for a three-edge cap (`BL/fillet_geom/p3.rs:1334`, `:1431`).
  - 76 Q2 found that the End three-edge cap reaches the old Coons patch at `p3.rs:2155` in 5
    corpus cases.
- **Upstream-fix flags select old paths.** Each flag below is read at run time (non-test sites).
  The default of each flag is the fixed path.
  - `fillet_exact_round_classes`: `BL/fillet_geom/p3.rs:74`, `:1319`;
    `BL/fillet_solver/p2.rs:75`, `:1006`, `:1448`; `p4.rs:82`, `:504`, `:2270`.
  - `fillet_trace_reaches_rails`: `BL/fillet_solver/p1.rs:678`, `:1420`; `p2.rs:65`, `:2414`,
    `:2421`, `:3741`; `FE/p3.rs:4782`, `:4787`; `FE/session/finish.rs:1807`;
    `FE/session/trace_reach.rs:8`, `:250`; `BL/fillet_solver/trace_reach.rs:9`.
  - `fillet_knife_edge_rounds`: `BL/fillet_standard_solver/p1.rs:67`, `:452`, `:636`;
    `p2.rs:1442`, `:1589`; `BL/fillet_corner/p1.rs:1332`.
  - `fillet_chamfer_cone_on_arc`: `BL/fillet_exact.rs:3565`; `BL/fillet_solver/p2.rs:1416`,
    `:1494`, `:1499`.
  - `fillet_patch_keeps_fillet_edges`: `FE/p3.rs:4145`, `:4148`.
  - `fillet_cliff_overflow` and `fillet_refuse_rails_leaving_faces`: `FE/session.rs:3118`,
    `:3119`.
  - `fillet_refuse_*`: `BL/fillet_geom/p1.rs:315`.
  - `fillet_mitre_concave_face_corners`: `BL/fillet_corner/topology.rs:32`.
  - `fillet_removal_takes_ring_fillets`: `BL/fillet_removal.rs:40`; `ring.rs:7`.
  - `offset_extension_as_itself`: `BL/fillet_solver/p4.rs:2366`, `:5088`.
  - `offset_resolve_crossing_loops`: `OX/crossing_loops.rs:20`.
- **State on the kernel, shared across calls.**
  - The station memo: `K/kernel.rs:1374` (`blend_station_memo`, 4 slots).
  - The equal-area thumbweight memo: `:1390` (`blend_w_memo`).
  - The memo is emptied by an operation-scope depth counter held on the kernel
    (`BL/fillet_section/section.rs:401-420`, `OperationScope`).
  - The net tolerance scope: `NetScope::within_mut` (`FE/session/finish.rs:912`, `:1000`). It is
    the fork's `SmBlendNetScope` depth, a global there, with the caller's tolerance
    (`K/kernel.rs:1359`).
  - A certificate behind interior mutability:
    `BL/fillet_geom/tangent_end_rib/certificate.rs:130`, `Box<RefCell<GnDefFace>>`.
- **Mutation everywhere.** The blend counts are 380 `&mut Kernel` and 133 `&mut Brep` parameters
  in `FE/` alone. Every session step mutates the body it reads.
- **The offset's gap fill falls back to a pipe.** `OX/p1.rs:1608-1650` works like this:
  - When either side's gap fill fails (`Err(_) => problems = true`, `:1617`), a pipe of the offset
    distance is swept along the edge's trimmed NURBS curve (`create_pipe_sweep`, `:1636`).
  - That pipe is a rounded join used as a fallback, which 01's `scx-offset` row forbids.
  - Nine sites read a step's failure as "did not apply" (`ignored_unless_defect`, `OX/p1.rs:86`).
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
  - No event falls back to another event or to a patch.
  - A class not built yet is `Unsupported::Corner { event, sub }`, never a refusal. This is the
    step-9 gate.
- **R12. Overflow and roll-over are decided, not retried.**
  - The trace finds where a round leaves its support faces (§3). The overflow and roll-over cases
    are classified from that, and from the edge graph, before any face is inserted.
  - Their order of building is part of the plan the classifier returns.
  - There is no `brep_copy` and no second pass.
- **R13. The section is data from the request to the record.**
  - `Section` (04, 11-27) is carried by the blend definition, stored in the record (subject to Q4)
    and read back by reblend and removal.
  - Nothing substitutes another section.
- **R14. The rounded join is a mode the caller names.**
  - `Join::Extend` (faces meet) and `Join::Round` (slabs, tubes, balls) are separate builders.
  - A gap that `Join::Extend` cannot close answers `Unsupported::Join { edge, why }` with the size
    that failed.
- **R15. Memos are per definition, never per kernel.**
  - The station memo and the equal-area thumbweights become a `OnceLock` inside the definition, or
    a local inside the call.
  - The net tolerance is a parameter of `to_nurbs`, not a scope.
  - This removes `K/kernel.rs:1374`, `:1390`, the scope counter and the `RefCell` at
    `tangent_end_rib/certificate.rs:130`.

### 1.3 Capability ledger (READ the pin's pub items and ops entries; JUDGED homes)

| Pin entry | Pin site | Home | Task |
|---|---|---|---|
| `Blend::{Round, Curvature, Chord, Chamfer}` sections | `O/blend.rs:185` | `scx_surface::blend::Section` (04, 11-27) | BL2 |
| the blend surface's station, section, net and certificate | `BL/fillet_section/`, `K/surface/procedural_blend.rs` | `scx_surface::Definition::Blend` | BL1, BL3 |
| exact rounds (cylinder, torus, sphere, cone) | `BL/fillet_exact*`, `O/blend/exact_round.rs` | `scx_surface::blend::exact` (decided before building) | BL4 |
| `fillet_sheets` | already in `scx-make` (`sheet_blend/fillet.rs`) | moved onto `Section` and `Definition::Blend` | BL5 |
| `blend`, `blend_ordered`, `blend_with` | `O/blend.rs:1702`, `:1740`, `:1770` | `scx_blend::blend` | BL8, BL18 |
| `chamfer_sides*` | `O/blend.rs:2849-2955` | `scx_blend::blend` with `Section::Chord` or `Chamfer::{Distances, DistanceAngle}` | BL17 |
| `fillet_variable*` | `O/blend.rs:3151-3277` | `scx_blend::blend` with `Size::Law` | BL17 |
| `SetBack`, `Corners`, `Turn`, `ChamferCorner` | `O/blend.rs:200-270` | `BlendOptions` fields as enums; `Corners::Open` is End Open (BL15) | BL9-BL15 |
| `band_room`, `carried_faces`, `tangent_chain`, `edges_share_wedge` | `O/blend.rs`, `O/blend/room.rs` | `scx_blend::query` (reads, `&Brep`) | BL18 |
| `delete_fillet_chain`, identify | `O/blend.rs:108`, `BL/identify_fillet` | `scx_local::blend::{identify, remove}` | BL19 |
| `blend_definition::{definitions, adopt}` | `O/blend_definition.rs` | record read and write of `Definition::Blend` | BL20 |
| `offset_faces` | `O/offset.rs:516` | `scx_offset::offset_faces` | OF2, OF3, OF6 |
| `shell` | `O/offset.rs:471` | `scx_offset::shell` | OF5 |
| `thicken`, `offset_sheet` | `O/offset.rs:583`, `:618` | `scx_offset::thicken(Thicken::{Out, In, Both})`, `offset_sheet` | OF5 |
| `offset_surface`, `certified_offset_net` | `O/offset/surface.rs:39`, `O/offset.rs:118` | `scx_surface::Definition::Offset` (77 PK2) and its `to_nurbs` | OF7 |
| offset of a blend surface | `K/surface/procedural_blend/offset.rs:40`, `:201-208` | `Definition::Blend::offset` (exact by rule) | OF1 |
| rounded join | the pipe fallback, `OX/p1.rs:1608-1650` | `scx_offset::Join::Round` | OF4 |
| `draft` | `O/offset.rs:723`, `OF/draft.rs` | `scx-taper` (step 8, not here) | — |
| `hcr`, `weld_bead`, `feature_executive` | `BL/` | `scx-hlr`, `scx-weld`, `scx-local` (not here) | — |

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
  exists because the same station is asked for again within one step. A per-definition `OnceLock`
  of the last few stations keeps that hit rate without shared state. BL1 counts station solves
  per round on the corpus, before and after.
- The equal-area root depends on α alone. A table built once (process-wide, immutable, computed
  in a `LazyLock`) replaces the memo with no invalidation. This is safe because it is a pure
  function of α.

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
    size: Size,                  // Constant(Length) | Law(LawRef) | Distances([Length; 2])
    section: Section,
    stations: OnceLock<StationCache>,
}
impl Blend {
    pub fn station(&self, t: f64) -> Result<Station, StationError>;  // certified foot pair
    pub fn exact(&self) -> Option<ExactRound>;                       // decided, not tried
    pub fn offset(&self, d: Length) -> Result<Blend, OffsetBlendError>;  // OF1
}
// Definition::Blend(Blend) joins Revolution, Extrusion, Sweep and (PK2) Offset.
```

- **Errors** are typed with named sizes:
  - `StationError::NoFoot { t, support }`;
  - `StationError::Undecided { t, width }`;
  - `SectionError::RhoOutOfRange { rho }`;
  - `OffsetBlendError::Collapses { radius, by }`.
- `to_nurbs(tolerance, budget, stop)` returns a net with a per-span bound and its uv region
  (04 row 93). An edit recertifies only its spans.
- The certificate's numerics (Taylor models, series, intervals; about 2,800 lines) go to
  `scx-num` first (BL3a). 01 already places them there.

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

- The flags listed in §1.1: trace reach (13 sites), knife edge (6 sites), chamfer cone (4 sites)
  and exact classes (8 sites).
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
- **Callers:** `O/blend.rs` (`blend`, `chamfer_sides`, `fillet_variable`), offset's reblend and
  `round_face`.

### 4.2 Lessons (READ)

- **The face log.** The faces made are logged on the kernel (`k.blend_face_log`) because callers
  need to know them for history. This should be a `Made` record, not kernel state.
- **Fillet edges in a patch.** A corner patch must keep the fillet edges it meets
  (`fillet_patch_keeps_fillet_edges`). The old path rebuilt them.

### 4.3 Idiom hazards (READ)

- 380 `&mut Kernel` and 133 `&mut Brep` in `FE/`.
- 194 swallows in `FE/` and 81 in `fillet_geom`.
- The session retry (F4, `FE/session.rs:2504`).
- The face log (`O/blend.rs:1821-1829`).
- The net scope (`finish.rs:912`).

### 4.4 Truths and tests (JUDGED split)

**Truths:**

- Volume: a block with one edge rounded at radius r loses (1 − π/4) r² L.
- The area and the Euler characteristic are what the closed form gives.
- The contract passes.
- The faces made are named in `Made`, with their parent edge.

**Pin-only:** the session tests that assert the face log's order.

### 4.5 Proposed shape (JUDGED)

```rust
pub fn blend(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions, budget: &mut Budget, stop: &Stop)
    -> Result<Done<Blended>, BlendError>;
// BlendAsk { edges: Vec<EdgeId>, size: Size, section: Section }
// BlendOptions { turn: Turn, chamfer_corner: ChamferCorner, corners: Corners, setbacks: Vec<SetBack>,
//                hard_g2: bool /* 04 11-27: the typed hard-G2 option */ }
// Blended { made: Made<BlendFace>, holes: Vec<Hole> }   // no dropped: Vec<bool>
```

The steps are:

1. Plan from `&Brep`: chains, trace, overflow, corner events.
2. Build in one `Draft`.
3. Commit.

A `Draft` is never handed to a step that may refuse after writing. Steps 1 and 2 are kept
separate so that the plan is the only thing that can say no. `hard_g2` is the typed option from
04 (11-27). Q6 asks whether it should be an enum.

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
  6. Setback, G1 then G2, ending in an `Unproven` N-sided fill.
  7. Chamfer corners, Swept turn, roll-over and End Open.

  The app switch waits for the Setback. The G2 cases are re-captured first (76 Q1 and Q6).

### 5.2 Lessons (READ)

- **The Setback reaches a patch.** It ends in an N-sided fill that the pin cannot certify G2.
  04 (11-27) rules that this fill is `Unproven`.
- **G2 beside a curved face.** A G2 corner beside a curved face becomes a G1 Setback fill with a
  warning. It is refused only under the hard-G2 option (04, 11-27).
- **The conic's corner cells are new work.** They are `Unsupported` until built (04, 11-27).
- **Concave mitre corners** had their own fix (`fillet_mitre_concave_face_corners`,
  `BL/fillet_corner/topology.rs:32`).
- **The roll-over** (#10876, #19476, #19505) was found case by case, and is built by refusing and
  retrying (§1.1).

### 5.3 Idiom hazards (READ)

- F5 and F11 (the Setback falls back to a patch), F12 (the Ball tries the closed form first), F6
  (the Coons patch for a three-edge cap; 76 Q2's five cases), and the old N×N and 3×2 classes.
- 143 literals across the corner families. `blend_setback` alone has 74, mostly tangent-length
  factors and fill weights.
- The roll-over's two passes on a copy (`O/blend.rs:2030-2045`).

### 5.4 Truths and tests (JUDGED split)

**Truths:**

- A three-edge corner of a block with equal radii is a sphere octant (Ball).
- The End on an end face meets that face along a closed-form curve.
- A Mitre turn between two plane rounds is the plane of the bisector.
- Setback G1: tangent continuity at every boundary, certified.
- Setback G2: `Unproven` with the measured curvature jump as its bound.
- Every corpus corner is built or named `Unsupported`.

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
pub fn classify(plan: &Plan, v: VertexId) -> Result<CornerEvent, CornerError>;
pub trait BuildCorner { fn build(&self, plan: &Plan, d: &mut Draft, budget: &mut Budget, stop: &Stop)
    -> Result<CornerMade, CornerError>; }
// CornerError::Unsupported { event, sub }  (the step-9 gate)
// CornerError::NoRoom { vertex, need: Length, have: Length }
```

The Setback interface (`SetBack { vertex, distance }`, the fill boundary, and `Unproven` with its
bound) is designed in BL9, so later builders slot in without changing `classify`.

## 6. Overflow (`scx-blend`)

### 6.1 What the pin does (READ)

- `overflow`, `cliff_overflow` and `law_corners` (2,802 lines in all) handle a round that meets a
  face edge before its rail ends. The round rolls onto the neighbour face, or ends at a cliff.
- In the ops layer, rounds that overflow are run first, on a copy (`O/blend.rs:1984-2021`).
- The cliff overflow is behind a flag (`FE/session.rs:3118`).

### 6.2 Hazards, truths, shape (READ, JUDGED)

- **Hazards:**
  - the copy and second pass;
  - `OVERFLOW_GOES_FIRST`;
  - the flag;
  - `fillet_refuse_rails_leaving_faces` (`FE/session.rs:3119`) refuses where the rail leaves its
    face instead of building the overflow.
- **Truths:**
  - A round on a block edge whose radius exceeds the neighbour face's width rolls onto the next
    face. The result's volume equals the closed form for the rolled section.
  - The order of overflowing rounds does not change the result (run in two orders, compare).
- **Shape:** the trace's `Leave` records feed `plan_overflow(&Trace, &Brep) -> OverflowPlan`. That
  plan orders the builds and names each roll. A roll the plan cannot build is
  `Unsupported::Overflow { edge, onto }`.

## 6b. Recognition and removal against stored definitions (`scx-local`)

### 6b.1 What the pin does (READ)

- `identify_fillet` recognises a blend face. It reads the stored definition when there is one;
  otherwise it fits a section and checks it at samples.
- `fillet_removal` (with `ring.rs`) deletes a chain and grows the neighbours to meet. It grows
  them with `grow_face` (`BL/fillet_removal.rs:1782`), which does not recertify.
- The ring case is behind `fillet_removal_takes_ring_fillets` (`BL/fillet_removal.rs:40`).
- `delete_fillet_chain` (`O/blend.rs:108`) is the ops front.
- 46 swallows and 18 `&mut Kernel`.

### 6b.2 Shape (JUDGED)

- **Identify.** `scx_local::blend::identify(&Brep, FaceId) -> Option<Identified>` has two routes:
  - It reads `Definition::Blend` first; that is exact.
  - Otherwise it recognises the face by BL4's exact classes with a certificate, giving `Proven`,
    or `Unproven` when only samples agree.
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
- **`offset_extension_as_itself`** (`BL/fillet_solver/p4.rs:2366`, `:5088`) is a blend flag read
  in the offset context.
- 39 swallows in geometry creation.

### 6c.3 Truths (JUDGED)

- The offset of a plane, sphere (r ± d), cylinder and torus (minor radius r ± d) matches the
  closed form. This is 77 PK2's truth.
- An offset past the least radius of curvature is `Collapses { face, radius, by }`.
- The offset of a constant-radius round between planes is the round of radius r ± d.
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

- planes, quadrics and tori in closed form;
- a blend definition by `Blend::offset` (OF1);
- anything else by `Definition::Offset` (77 PK2), with its bound, or `Unproven` where 55 does not
  hold yet (04 row 43).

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

- **The crossing-loop fix** (`offset_resolve_crossing_loops`, `OX/crossing_loops.rs:20`) is
  behind a flag. Without it, self-intersecting offsets are left open.
- **Reach.** The pin certifies how far an offset may go before it self-intersects. It halves
  intervals up to fixed caps.

### 6d.3 Hazards (READ)

- The pipe fallback (`OX/p1.rs:1608-1650`).
- The nine `ignored_unless_defect` sites (`OX/p1.rs:86`).
- The caps: `MAX_HALVINGS`, `MAX_PIECES`, `MAX_INTERVAL_HALVINGS`, `MAX_INTERVALS` and
  `MAX_GAP_PASSES` (§1.1).
- 55 `&mut Kernel` and 77 `&mut Brep`.
- The flag on crossing loops.

### 6d.4 Perf traps (JUDGED)

- **Reach's interval halving** is the cost on curved faces. 75's R6 applies: a fixed per-operation
  budget of pieces, with an undecided answer past it, never a refusal.
- **The lamina clean-up** runs a full merge. With BO12's merge built, the cell selection can be
  done in the same merge as the self-intersection removal, not as a second Boolean.

### 6d.5 Shape (JUDGED)

- `meet_edges(&Plan) -> Result<EdgeMeets, MeetError>` uses `scx-ssi`.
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

The union is `boolean_all` (BO11, built). Each piece is exact where the edge is a line or a
circle.

This is the pin's pipe made a mode. It is never a fallback for `Join::Extend` (01's row).

### 6f.2 Truths (JUDGED)

- The rounded offset of a block by d has volume abc + 2d(ab + bc + ca) + πd²(a + b + c) +
  (4/3)πd³, by the Steiner formula.
- The rounded offset of a convex body equals its Minkowski sum with a ball, checked against the
  Steiner formula.

## 6g. Reblend carries the section (`scx-offset`)

### 6g.1 Shape (JUDGED)

`offset_faces` with blends touching the asked faces runs as follows:

1. **Identify** each blend (BL19). This reads `Definition::Blend`, with its `Section`.
2. **Remove** it (BL19).
3. **Offset** the faces (OF2, OF3).
4. **Put each blend back** with its recorded `Section` and its size adjusted by the offset where
   the blend is on an offset face. `Blend::offset` (OF1) gives the exact answer where the whole
   round is offset.

No `Circular` substitution happens. A blend whose definition is not stored and is not recognised
exactly is put back as `Unproven` with the section recognition found, and a warning.

## 7. Task table

**Model:** Opus where a correctness argument is the work (a certificate, a classifier's
completeness, an order-independence argument); Sonnet where the work is porting tests, mapping or
plumbing.

**Edges** names each new Cargo dependency. Each must be legal under `layers.txt` after LY3.

**Step-8 crates.** `scx-local` and `scx-taper` do not exist yet, and step 8 has no idiom note yet.
75 says `scx-local` starts once BO12, BO25 and BR11 land (all three are built), and `scx-taper`
once MK5 and BO12 land (both are built). A row here that "needs scx-local" waits on step 8
creating that crate. Its face move, replace and delete must have a gap heal.

| Id | Crate | Work | Needs | Edges | Model |
|---|---|---|---|---|---|
| LY3 | layers | `layers.txt`: `scx-blend` and then `scx-offset` after the step-8 crates (`scx-local`, `scx-taper`). Until step 8 adds them, the two lines go after `scx-step`, and step 8 inserts its crates above them. Both crates are created empty, with testkit test bodies | — | — | Sonnet |
| BL1 | surface | `Definition::Blend`: supports, spine, `Size`, `Section`; `station(t)` certified by Krawczyk on the offset-surface system (no try-chain); a per-definition `OnceLock` station cache (R15); rigid and scale invariance; the station-count measure (§2.5) | — | — | Opus |
| BL2 | surface | The section generator: `Section::{Chord, Circle, Smooth{G2,G3,G4; EqualArea, MiddleRadius}, Conic(Rho)}`, all in closed form in the section's plane; the equal-area root table in a `LazyLock` (pure in α); contact order n+1; the conic is new work | — | — | Opus |
| BL3a | num | Port `fillet_section`'s intervals, series and Taylor models (`interval.rs`, `series.rs`, `tay.rs`, `feet_tm.rs`; about 2,800 lines) to `scx-num`, with their tests | — | — | Sonnet |
| BL3 | surface | The blend net's certificate: per span with its uv region (04 row 93), and `to_nurbs(tolerance, budget, stop)` with the tolerance as a parameter (no `NetScope`); an edit recertifies its spans; `Unproven` where undecided | BL1, BL2, BL3a | surface → num (exists) | Opus |
| BL4 | surface | Exact rounds decided before building: a predicate on the definition gives `ExactRound::{Plane, Cylinder, Cone, Sphere, Torus}` or `None` (replaces `c3_try_analytic` and the exact-class flags) | BL1 | — | Opus |
| BL5 | make | Move `scx-make`'s `FilletSection` onto `Section`, and `fillet_sheets` onto `Definition::Blend` with BL4's exact rounds; `Curvature` is no longer `Unsupported` once BL2 lands | BL2, BL4 | — | Sonnet |
| BL6 | blend | `trace`: chains, the two supports, and rails marched by certified steps (no halving on failure), ending at the face boundary, always (WR-609); knife-edge and cone-on-arc rules as geometry, not flags; `&Brep` | LY3, BL1, BL3 | blend → surface, brep, ssi | Opus |
| BL7 | blend | The intersector: where a rail leaves its face and where the section meets neighbours (`Leave` records), from `scx-ssi`, with certified roots | BL6 | — | Opus |
| BL8 | blend | Face insertion: plan, then one `Draft`; supports trimmed on the rails with exact pcurves where the kind gives one; `Made<BlendFace>` replaces the kernel face log; the blend definition is stored on the face; `blend` front, constant size | BL6, BL7 | blend → boolean, repair | Opus |
| BL9 | blend | Corner step 1 (76): the classifier, the shared machinery, End OnEndFace, Join, Turn Mitre and the closed-form plane rounds; the Setback interface designed; every other event `Unsupported` by name | BL8, BL4 | — | Opus |
| BL10 | blend | Corner step 2: End RunsOut and AtSmooth | BL9 | — | Opus |
| BL11 | blend | Corner step 3: Mixed, absorbing the old 3×2 | BL9 | — | Opus |
| BL12 | blend | Corner step 4: CliffJoin, with the cliff overflow (no flag) | BL9, BL16 | — | Opus |
| BL13 | blend | Corner step 5: Ball; the session and closed-form builders as one (no F12 try) | BL9 | — | Opus |
| BL14 | blend | Corner step 6: Setback G1, then G2, with MK11's n-sided fill; G1 certified, G2 `Unproven` with its curvature-jump bound; G2 beside a curved face becomes G1 with a warning, refused only under `hard_g2`; re-capture the G2 cases first (76 Q1, Q6) | BL9 | — | Opus |
| BL15 | blend | Corner step 7: Chamfer corners (Mitre, Facet), Swept turn, roll-over (classified from the plan, no second pass), End Open | BL9, BL16 | — | Opus |
| BL16 | blend | Overflow: `plan_overflow` from the trace's `Leave` records; ordered builds; no copy and no `OVERFLOW_GOES_FIRST`; rail-leaves-face builds the overflow, never refuses it | BL7, BL8 | — | Opus |
| BL17 | blend | Sizes and sections: `Section::Chord` and chamfers (`Distances`, `DistanceAngle`), `Size::Law` (the law checked against room by certified bound, not 32 stations), Smooth and Conic sections from BL2 on straight runs; corner cells for Conic `Unsupported` | BL8, BL2 | — | Opus |
| BL18 | blend, difftest | The ops front and queries (`band_room`, `carried_faces`, `tangent_chain`, `edges_share_wedge` as `&Brep` reads); the fillets corpus (326 cases) in the difftest, judged by outcome, with each corner class built or `Unsupported` by name: the step-9 gate | BL9 | — | Sonnet |
| BL19 | local | `identify` (stored definition first, then BL4 with a certificate) and `remove` (neighbours extended exactly, or recertified; never `grow_face` without a bound); ring chains as geometry, not a flag | BL1, BL3, BL4; step 8's `scx-local` | local → surface (exists) | Opus |
| BL20 | record | Write and read `Definition::Blend` in records (`blend_definition::{definitions, adopt}`), subject to Q4 | BL1; Q4 | — | Sonnet |
| OF1 | surface | `Blend::offset(d)`: the offset of a blend definition is the blend of the offset supports, with size r ± d and the same `Section` (pin `procedural_blend/offset.rs:40`, `:201-208`); `Collapses` when r − d ≤ 0 | BL1, PK2 | — | Opus |
| OF2 | offset | Offset faces by kind: closed form for analytic kinds (can start after LY3); `Definition::Offset` (PK2) and OF1 otherwise; `Collapses` named | LY3; PK2 and OF1 for non-analytic | offset → surface, brep | Opus |
| OF3 | offset | The executive with `Join::Extend`: edge meets by `scx-ssi`, gap closes, crossing loops always resolved (no flag), cells selected in BO12's merge; reach with a budget (no `MAX_*` refusals); no pipe; `Unsupported::Join` | OF2 | offset → ssi, boolean | Opus |
| OF4 | offset | `Join::Round`: slabs, tubes (cylinder, torus, PK3b pipe) and balls, unioned by `boolean_all`; the Steiner truths | OF2; PK3b for curved edges | offset → make | Opus |
| OF5 | offset | `shell`, `thicken(Thicken)`, `offset_sheet`, thin features and wall room, with typed `WallTooThin`; ports the `O/offset/tests.rs` tests that assert volumes and areas | OF3 | — | Sonnet |
| OF6 | offset | Reblend: blends identified or read (BL19), removed, the faces offset, and the blends put back with their recorded `Section`: the step-10 gate | OF3, BL19, BL8, BL17 | offset → blend, local | Opus |
| OF7 | offset | `offset_surface` and `certified_offset_net` fronts on PK2 | PK2 | — | Sonnet |

### 7.1 Graph and critical path

```
LY3 ─────────────────────────────┬─> BL6 ──> BL7 ──┬─> BL8 ──┬─> BL9 ──┬─> BL10, BL11, BL13
BL3a ──┐                         │                 │         │         ├─> BL14  (Setback; the app switch)
BL1 ───┼─> BL3 ──────────────────┘                 └─> BL16 ─┤         ├─> BL12 (with BL16)
BL2 ───┘                                                     │         ├─> BL15 (with BL16)
BL1 ──> BL4 ──> BL5 (with BL2)          BL4 ──> BL9          │         └─> BL18 (corpus gate)
                                                             └─> BL17 (with BL2)
BL1, BL3, BL4 + step-8 scx-local ──> BL19 ──┐
BL1 ──> BL20 (Q4)                           │
PK2 ──> OF1 (with BL1);  PK2 ──> OF7        │
LY3 ──> OF2 ──> OF3 ──┬─> OF5               │
            └─> OF4   └─> OF6 <─────────────┘  (and BL8, BL17)
```

- **Critical path for step 9:** BL1 → BL3 → BL6 → BL7 → BL8 → BL9 → BL14 and BL18.
- **Critical path for step 10:** that path, then BL19 (with step 8's `scx-local`), then OF6.

**Can start now:** LY3, BL1, BL2 and BL3a. They wait on nothing; PK1, FT3 and FT7 are built.

**Waits on:**

- BL3 waits on BL1, BL2 and BL3a.
- BL4 waits on BL1.
- BL5 waits on BL2 and BL4.
- BL6 waits on LY3, BL1 and BL3.
- BL7 waits on BL6.
- BL8 waits on BL6 and BL7.
- BL9 waits on BL8 and BL4.
- BL10, BL11, BL13 and BL14 wait on BL9.
- BL12 and BL15 wait on BL9 and BL16.
- BL16 waits on BL7 and BL8.
- BL17 waits on BL8 and BL2.
- BL18 waits on BL9.
- BL19 waits on BL1, BL3, BL4 and step 8's `scx-local`.
- BL20 waits on BL1 and Q4.
- OF1 waits on BL1 and 77 PK2.
- OF2 waits on LY3 for the analytic kinds; on PK2 and OF1 for the rest.
- OF3 waits on OF2.
- OF4 waits on OF2; on 77 PK3b for curved edges.
- OF5 waits on OF3.
- OF6 waits on OF3, BL19, BL8 and BL17.
- OF7 waits on PK2.

77's PK2 and PK3b can both start now (they need PK1 and FT7, both built). They are not built
yet.

## 8. Truth tests per task

| Task | Truths (assert geometry, not the pin's output) | Pin tests to port that assert outcome |
|---|---|---|
| LY3 | the layer check passes with both crates present | — |
| BL1 | the station of a constant round between two planes at angle α is at the closed-form centre; rigid and scale invariance; the station is certified (its box contains the root) | `BL/fillet_section/station.rs` tests asserting feet |
| BL2 | contact order n+1; Meusnier; the equal-area law at three angles; the middle radius 1.38860; the conic's implicit equation; cos(θ/2) = 3/5 gives the circle; ρ = √2 − 1 at a square edge (double-double); chord = ruled chamfer | `section.rs` tests asserting geometry; not the memo-size test (`:2653`) |
| BL3a | the ported numerics' own tests (enclosure holds, widths shrink) | `interval.rs`, `series.rs`, `tay.rs` tests |
| BL3 | the certified bound ≥ the sampled distance on every span; an edit recertifies only the touched spans; a cylinder round's net is within bound of the cylinder | `certificate.rs` tests asserting bounds |
| BL4 | plane-plane gives a cylinder; plane and perpendicular cylinder give a torus; three planes give a sphere at the corner; a non-exact case gives `None` | `fillet_exact` tests asserting kind |
| BL5 | `fillet_sheets` results unchanged in kind and size; `Curvature` now builds | scx-make's existing tests |
| BL6 | rails on the supports within bound; rails end on the face boundary; knife edge (angle → 0) handled or a named cause; cone on an arc is exact | solver tests asserting rail geometry |
| BL7 | `Leave` points on both the rail and the boundary, within bound | `fillet_intersector` tests asserting points |
| BL8 | one block edge: volume loss (1 − π/4) r² L; area by closed form; contract passes; `Made` names every face | `tests/blend.rs` single-edge cases |
| BL9 | Join of two plane rounds is a plane round; Mitre is the bisector plane; End on an end face is the closed-form curve; the 263 step-1 corpus cases built; the rest `Unsupported` by name | `tests/blend.rs` and `blend_chamfer_corner.rs` cases of those events |
| BL10 | a round that runs out on a smooth face ends on the face's tangent line | `round_runs_out_past_its_side_edge.rs`, `round_ending_at_a_slight_bend.rs` |
| BL11 | Mixed corners of convex and concave edges meet the closed-form patch boundaries | old 3×2 cases asserting volume |
| BL12 | the cliff join's volume against the closed form on a stepped block | `blend_overflow_first.rs` |
| BL13 | equal-radius three-edge block corner is a sphere octant; unequal radii give a certified patch | Ball cases asserting volume |
| BL14 | Setback G1 tangent-continuous by certificate; G2 `Unproven` with its bound; G2 beside a curved face gives G1 with a warning, or `Refused` under `hard_g2` | the re-captured G2 cases (76 Q1) |
| BL15 | facet chamfer corner is planar; Swept turn is a swept round of the turn; roll-over volume is the closed form on #10876's fixture; End Open leaves the named hole | `tangent_rollover.rs`, `turn_over.rs`, `blend_hollow.rs` |
| BL16 | two orders of overflowing rounds give the same body (bits); rolled volume by closed form | `blend_overflow_first.rs`, `blend_crossing.rs` |
| BL17 | chord equals chamfer; distance-angle chamfer by trigonometry; a linear law round's volume by integration; Smooth round on a straight run has contact order n+1 | `tests/blend.rs` chamfer and variable cases |
| BL18 | the corpus gate: every case built or `Unsupported` by name; none refused for a class | `kernel_cases.rs` |
| BL19 | identify reads the stored section exactly; remove then re-blend gives the input back within its bound; a grown face is certified | `fillet_removal` tests asserting volume |
| BL20 | write then read gives the same definition bit for bit | `O/blend_definition.rs` tests |
| OF1 | the offset of a constant round between planes is the round of r ± d; r − d ≤ 0 gives `Collapses` | `procedural_blend/offset.rs` tests |
| OF2 | the offset of a plane, sphere, cylinder and torus matches the closed form; collapse named | `OF/offset_geometry_creation.rs` tests asserting geometry |
| OF3 | an offset block by d (extend) has volume (a + 2d)(b + 2d)(c + 2d); an inward offset past half the least width is empty or `Collapses`; crossing loops resolved | `O/offset/tests.rs` volume cases |
| OF4 | the Steiner formula for blocks and cylinders | — (new) |
| OF5 | shelled-block and thickened-sheet volumes; `Thicken::Both` symmetric | `O/offset/tests.rs` shell and thicken cases; `offset_history.rs` |
| OF6 | **the step-10 gate:** a G2 round, offset and reblended, has contact order 3 at both rails by certificate; a conic round stays conic with the same ρ | `offset_faces.rs` reblend tests asserting outcome (not the `Circular` push) |
| OF7 | PK2's truths through the front | `offset_surface.rs` (4 tests) |

## 9. Open questions

- **Q1. Where does the blend definition live?** This note puts it in `scx-surface` (with 01's area
  table), not in `scx-blend`. That lets recognition (`scx-local`) and the offset of a definition
  read it.
  - Against: about 30,000 pin lines move into `scx-surface`, which grows a lot.
  - The alternative is a small `scx-blend-surface` crate below `scx-local`. That needs a 01
    amendment.
- **Q2. Is there one corner classifier, or one per event?** R11 says one `classify` with one
  builder per event. 76's shared machinery (10,501 lines) suggests the builders share a plan
  type. Does that plan belong in `scx-blend` or in a corner submodule with its own error type?
- **Q3. The End three-edge cap.** 76 Q2 has 5 corpus cases reaching the old Coons patch
  (`p3.rs:2155`).
  - This note answers them `Unsupported::Corner { End, ThreeEdgeCap }` until BL10.
  - Should BL10 build it as an n-sided fill (MK11), or as a closed-form cap where the three
    supports are planes?
- **Q4. Do records store the blend definition exactly?** This is 04 §6 (#13789). If not, BL20 is
  dropped and BL19 recognises the face by certificate only, so reblend of an imported round is
  `Unproven` where the certificate fails.
- **Q5. Size adjustment on reblend.** When only some of a blend's support faces are offset, is the
  put-back size the recorded size, or the recorded size ± d? The pin keeps the size (`rb.size`,
  `offset_faces.rs:1110`).
  - This note keeps the recorded size, and uses `Blend::offset` only when both supports are
    offset by the same d.
- **Q6. Is `hard_g2` a bool or an enum?** 04 (11-27) calls it a typed hard-G2 option.
  - A `ContinuityDemand { AcceptG1Fill, RefuseBelowG2 }` enum reads better than a bool, and leaves
    room for G3.
- **Q7. The roll-over without a second pass.** The pin found the roll-over from refusals (#10876,
  #19476, #19505).
  - This note classifies it from the plan (a concave chain meeting a rounded convex chain).
  - BL15 must show that the classifier finds every corpus roll-over. If it misses one, is the
    answer `Unsupported` (the gate allows it), or does the classifier need the trace's `Leave`
    records too?
- **Q8. Which join does `shell` use by default?** The pin has only extend (with the pipe as a
  fallback). Should `shell` and `thicken` take `Join` explicitly, or default to `Extend`?
  - This note makes `Join` a required parameter, so the caller always names it.

## 10. Against this plan

- **It is a big step.** About 150,000 pin lines become `scx-blend`, plus 30,000 into
  `scx-surface`. Deciding instead of retrying (R11, R12) means the classifiers must be complete
  where the pin's retries patched gaps found case by case. Where they are not, the answer is
  `Unsupported`, and the corpus gate (BL18) counts those answers. Expect a long tail.
- **The order of 76 puts the app switch late.** The app switch waits on BL14, the Setback. Users
  keep the pin's blend until then.
- **Certified steps may cost more than halving on easy cases.** BL6 measures stations and units
  before and after, on the corpus (the regression rule).
- **Recognition in `scx-local` below `scx-blend` splits the blend code** across two crates, and
  BL19 waits on step 8. If step 8 slips, step 10's gate (OF6) slips with it.
- **The rounded join through `boolean_all`** may be slow on many-faced bodies. It is a mode the
  caller asks for, so its cost does not touch `Join::Extend`.
- **Carrying the section through reblend** depends on Q4. Without stored definitions, the step-10
  gate holds only for blends made in the same session, or recognised exactly.

## 11. Proposed 04 rows (for review)

| date | status | decision | why/against | ref |
|---|---|---|---|---|
| 11-29 | Proposed 11-29, for review | **Step 9 and 10 plan.** `scx-blend` plans from `&Brep` and builds in one `Draft`. Corner events are classified before building, with one builder per event and no fallback between events or to a patch. A class not built yet is `Unsupported::Corner { event, sub }`, never a refusal: the step-9 gate, measured on the fillets corpus (BL18). No refuse-then-retry on a copy: overflow and roll-over are planned from the trace (removes `O/blend.rs:1984-2095` and `OVERFLOW_GOES_FIRST`). No upstream-fix flags: each flag's fixed path is the only path. Tasks: 80 §7 | The pin's retries and flags are the hazards; deciding first gives one set of proofs. Against: classifiers must be complete where retries patched gaps; the answer where they are not is `Unsupported`, counted by BL18 | 80 §1.2, §5, §6 |
| 11-29 | Proposed 11-29, for review | **`Definition::Blend` is in `scx-surface`, owned by step 9 (BL1-BL4)**, with the section generator, the certificate (per span with its uv region, 04 row 93), and exact rounds decided by predicate. The certificate's numerics go to `scx-num` (BL3a). Memos are per definition (`OnceLock`) or a pure `LazyLock` table; no kernel memo, no operation-scope counter, no `NetScope`: the net tolerance is a parameter of `to_nurbs` | Closes the gap between 01 step 5 and 77 Q1. Against: `scx-surface` grows by about 30,000 lines (Q1) | 80 §2, Q1 |
| 11-29 | Proposed 11-29, for review | **`scx-make`'s `FilletSection` moves onto `Section`** (BL5), so one section type runs from the request to the record | One type, no mapping. Against: the scx-make API changes; it has no outside callers yet | 80 §1.3, BL5 |
| 11-29 | Proposed 11-29, for review | **The rounded join is `Join::Round`, a mode the caller names** (slabs, tubes, balls, unioned by `boolean_all`). `Join::Extend` never falls back to it: a gap it cannot close is `Unsupported::Join { edge, why }` with the size that failed (removes `OX/p1.rs:1608-1650`). `shell`, `thicken` and `offset_faces` take `Join` explicitly | 01's `scx-offset` row; a fallback hides the gap. Against: callers must choose; Q8 | 80 §6d, §6f, Q8 |
| 11-29 | Proposed 11-29, for review | **Reblend carries the recorded `Section`** (removes the `Circular` push at `OF/offset_faces.rs:1108`); blends are identified from the stored definition first, then by certificate; one not identified exactly is put back `Unproven` with a warning. The step-10 gate is contact order 3 at both rails of an offset and reblended G2 round, by certificate | 01's step-10 gate. Against: depends on Q4 for imported rounds | 80 §6g, Q4, Q5 |
| 11-29 | Proposed 11-29, for review | **Removal never writes a grown face without a bound**: neighbours extend by their exact surface or are recertified (replaces `grow_face`, `BL/fillet_removal.rs:1782`) | 04 row 93. Against: recertifying costs more than writing the domain; only touched spans are recertified | 80 §6b |
| 11-29 | Proposed 11-29, for review | **`thicken` takes `Thicken::{Out, In, Both { out, inside }}`**, replacing `symmetric: bool`; caps in the offset's reach become the budget, with an undecided answer past it (`OX/reach.rs:888-891`, `:2019-2022`; `OX/step_gaps.rs:59`) | 75 R6, R7. Against: none known | 80 §6d, §6e |

## 12. What this note did not do

- It did not build or run the pin, measure any work count, or run any scx code.
- It did not read copyleft kernels. Every algorithm named is from the pin (Apache-2.0) or from a
  published source (the equal-area law, the Steiner formula, the conic's implicit form).
- It did not plan step 8 (`scx-local`, `scx-taper`) beyond naming what BL19 and OF6 need from
  `scx-local`.
- It did not plan `feature_executive`, `hcr` or the weld bead, which 01 places in other crates.
- It did not re-derive 76's corner census or 61's fallback list. It cites them.
- It did not count swallows by kind beyond the §0 patterns. Some of the 194 in `FE/` may be
  benign reads of an optional.
