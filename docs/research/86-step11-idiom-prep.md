# 86 - Step 11: the idiom hunt ahead of the helper crates

> **Revised 11-30 after review-86** (4 blocking, 10 should-fix, all applied). To Next keeps
> wall pieces by a proved side of each cut edge, not by connected component (B1). `Roles` are
> built from plain ids, so there is no fates → make edge (B2). IS3 heals through scx-stitch only,
> and the repair edge is Q14 (B3). ST11 is split into an scx half and an application half (B4).
> Also: IS1 is split into IS1a and IS1b, the cope and pattern truths are corrected, WE1 drops the
> blend edge, and opening cost is watched.

Status: designed 11-30, proposed for review. Plans roadmap step 11 (01 §10.2): the helper crates
`scx-fates`, `scx-features`, `scx-frames`, `scx-weld`, `scx-cadir` and `scx-import-sc` (01 §1.2).
Modelled on 78 and 80: counts, shapes common to the step, rulings, a capability ledger, one
section per crate, the task table, truths, open questions, proposed 04 rows.

**Scope.** The shared timeline, graph and parallel rebuild crate (`scx-rebuild`) is deferred
(85, 11-30) and is not planned here. `scx-features` gets only what 01 gives it, plus the seam
84's RB6 needs (the operation memo lives in the feature layer). Where the line between this plan
and 85 is unclear it is an open question (§9 Q1), not a task.

**Labels.** READ: read in the pin or in scx. MEASURED: counted by a script. JUDGED: a design
decision argued here. Pin paths are relative: `K/` = `solidcore/src`, `O/` = `solidcore-ops/src`,
`R/` = `solidcore-record/src`, `C/` = `solidcore-convert/src`, `D/` = `solidcore-cadir/src`, `A/`
= the application's `crates/` (read only where 01 or the inventory names an application file).
The pin is commit 03e16c9ee7, read with grep, sed and wc only, Apache-2.0.

**Gates.** Step 11 is done when every row of 01 §1.3 has a home that passes its tests, and the
application's design corpus runs on solidcorex (01 §10.2). ST11 (§7) is that gate.

## 0. How the counts were made (MEASURED)

One script over the pin's files for each family. "Non-test" drops `#[cfg(test)]` modules and
`tests.rs`/`tests/` files. "Swallows" counts `unwrap_or`, `.ok()`, `let _ =`, `unwrap_or_default`
and `Err(_) =>`. "Literals" counts numeric literals below 1e-2 outside tests.

| Family | Pin files | Lines | Non-test | Swallows | `&mut Kernel` | `&mut Brep` | Literals | Tests |
|---|---|---|---|---|---|---|---|---|
| fates: record history | `R/brep/history.rs`, `R/brep/envelope.rs` | 665 | 665 | 1 | 0 | 0 | 0 | 0 |
| fates: ops tags | `O/history.rs`, `O/provenance.rs` | 676 | 676 | 3 | 0 | 4 | 0 | 0 |
| features: ops | `O/stop.rs`, `O/shaft_spline.rs` | 1,693 | 999 | 4 | 0 | 0 | 2 | 17 |
| features: planner | `K/teeth/shaft_spline.rs` | 1,039 | 1,039 | 20 | 0 | 0 | 9 | 0 |
| features: records | `R/shaft_spline.rs`, `C/shaft_spline.rs` | 1,773 | 1,773 | 0 | 0 | 0 | 0 | 0 |
| frames: ops | `O/frame_*.rs`, `O/tube_cope.rs`, `O/section_corners.rs` | 1,222 | 924 | 1 | 0 | 0 | 1 | 6 |
| frames: kernel | `K/prism/{member,gusset}.rs`, `K/query/{tube_cope,section_corners}.rs` | 1,703 | 1,496 | 4 | 0 | 0 | 28 | 7 |
| frames: sweep member | `K/sweep/member.rs` | 819 | 527 | 0 | 0 | 0 | 17 | 8 |
| frames: records | `R/frame.rs`, `C/frame.rs` | 412 | 390 | 0 | 0 | 0 | 0 | 1 |
| weld: ops | `O/bead.rs` and its tests | 656 | 189 | 0 | 1 | 1 | 0 | 15 |
| weld: kernel | `K/blend/weld_bead.rs`, `K/weld_symbol*` | 1,244 | 947 | 0 | 2 | 3 | 8 | 10 |
| cadir | `D/` | 8,070 | 3,598 | 8 | 0 | 0 | 1 | 61 |
| import-sc: records | `R/native*.rs`, `R/brep*.rs` | 5,309 | 3,670 | 9 | 0 | 0 | 6 | 23 |
| import-sc: convert | `C/` | 8,603 | 4,973 | 18 | 6 | 5 | 0 | 38 |

The application's emboss (`A/kernel/src/emboss.rs` and `emboss/`, 3,830 lines) is not in the pin;
the inventory homes 18 of its tests in `scx-features`.

**Inventory (81-data, N rows citing step 11; MEASURED):** 156 rows.

| Area | Home | Rows |
|---|---|---|
| `solidcore-cadir` | scx-cadir | 61 |
| application emboss | scx-features | 18 |
| ops `shaft_spline` (13), `stop` (4) | scx-features | 17 |
| ops `bead` | scx-weld | 15 |
| kernel `weld_symbol/tests.rs` | scx-weld | 8 |
| kernel `query/tube_cope.rs` | scx-frames | 7 |
| ops `frame_trim` (4), `frame_member` (1), `frame_gusset` (1) | scx-frames | 6 |
| record `native.rs` (10), `kernel_cases_corpus.rs` (10) | scx-import-sc | 20 |
| tess `weld_symbol` | application helper, no scx row | 2 |

Two further rows cite step 11 but test offset-ribbon self-intersection
(`intersect/surface_intersector/p5.rs`); they belong to scx-offset (80's OF rows) and are moved
there (§12).

## 1. Shapes common to step 11, and the rulings

### 1.1 What the pin does on every path (READ)

- **Ops sequences the kernel through tags.** `O/stop.rs`, `O/history.rs` and `O/provenance.rs`
  tag faces and edges with attribute ids (`FIRST_ID + 20`, `ids::OPS_HISTORY`, `OFFSET_ROLE`)
  and read them back after the kernel's notify callbacks have copied them. History is
  reconstructed from what survived. scx has `Changes` from every edit (BR7 ported the pin's
  provenance and history tests onto it), so none of this is needed.
- **History is positions, composed by mutation.** `R/brep/history.rs` names faces by canonical
  position, composes with `substitute(&mut self, k, &History)` and `renumber(&mut self, map,
  operands)`, and has by-value twins (`substituted`, `renumbered`, `over`). `mark_shared_split(&mut
  [FaceProv])` writes into its argument. The error is `Failed(&'static str)`.
- **Records do conversion for every family.** Each family has a record twin (`R/frame.rs`,
  `R/shaft_spline.rs`) with `data()`/`from_data()` round trips. These are the application's
  document types, not kernel types.
- **Sampled acceptance.** `O/stop.rs` checks each kept piece at `SIDE_SAMPLES` = 7 fractions of
  each cut edge. `K/blend/weld_bead.rs` checks toes at `TOE_PIECES` = 32 and the boundary at
  `BOUNDARY_SAMPLES` = 32, the latter as a fallback when an edge "is unported". The tube-cope
  template is an interpolation with a bounded error, though the cope curve is closed form.
- **Degrade loops.** `D/` reads a solid, and on refusal leaves out the refused face and retries,
  up to `MAX_LEFT_OUT_ROUNDS` = 8, so "a solid refused for one face comes in as an open surface of
  the others". `C/` builds with the kernel's healer gated by a version number
  (`HEALER_VERSION - 2` for untrusted), and returns `NotYet` when healing changed topology,
  because the record order is then unknown.
- **Snapping.** `D/` reads "a cone of nearly a right angle" as its plane.
- **Bool flags and options.** `bore`, `outside`, `back`, `at_end`, `terminal_ok`/`mate_ok`,
  `[Option<Plane>; 2]` for a member's two ends, `Result<Option<(Vec3, Vec3)>>` for axes, and
  `into_frame -> Option<[[f64; 4]; 4]>`.
- **Silent adjustment.** `fit_to_shaft_within` returns fitted numbers without saying they moved.
- **Caps as constants.** `MAX_BODIES` 10,000, `MAX_STARTS` 100,000, `MAX_REACH` 1e6,
  `MAX_PLACEMENTS` 16, `BUDGET` 4096, plus 54 small literals across frames and weld (§0).
- **`&mut` where nothing changes.** `weld_bead` takes `target: &mut Brep` although its doc says
  the body is never changed, and `&mut Kernel` for session state.
- **One external crate.** `D/` depends on `cadmpeg-ir = "=0.6.12"` (Apache-2.0); `R/` on serde and
  serde_json. scx libraries use only the standard library (`layers.txt` `[external]`).

### 1.2 Rulings for step 11 (JUDGED)

75's R1-R10 and 80's R11-R17 apply (no retry, no tolerance ladders, build exactly, choose before
building, caps become the budget, results are `Made`/`Done`, no global modes, reads take `&Brep`
and writes go through a `Draft`, sampled acceptance becomes a proof, operations do not run the
result contract). Step 11 adds:

- **R18. Helpers compute no new geometry.** `scx-features` computes none (01 §11.2). `scx-frames`
  and `scx-weld` compute only closed-form placement (planes, frames, toe lines, a section's
  corners) and call core crates for every curve, surface and body. A construction a helper needs
  that core lacks is a core row, named in the helper's Needs (emboss, §3.6, is the case).
- **R19. Where the contract runs.** `scx-features` runs `scx_check::contract` on what it returns
  and returns the proved body (04, 11-27). `scx-frames` and `scx-weld` return `Done` like
  operations, and the caller runs the contract (R17). `scx-cadir` and `scx-import-sc` validate
  what they load as part of deciding what to heal (R22); that is their job, not the result
  contract.
- **R20. Libraries stay standard-library only.** An outside format is reached through scx's own
  plain-data types; a converter from an outside crate's types lives outside the library layer
  (as `[difftest-external]` does). The CADIR crate and JSON are the cases (§6, §9 Q2, Q12).
- **R21. Names are ids, not positions.** History and loaded records name entities by id (01
  §2.2). Where a step renumbers or heals, the map from old to new is a `Changes`, never "order
  unknown".
- **R22. Loading decides once per entity.** Each loaded entity is accepted, healed with a recorded
  `Raise`, or refused with a typed cause, in one pass. No rounds that leave faces out and retry.
  What comes back says which happened to each entity.
- **R23. No application policy in helpers.** Feature definitions, the document format, undo,
  pick and measure helpers for the UI, and naming policy (which entity an ambiguous reference
  means) stay in the application (85 §3). Helpers supply lineage and typed results.
- **R24. Features are memo-ready.** A feature is a pure function of its inputs (bodies by
  `&Brep`, parameters, `Cx`, whose `Document` and `Settings` are part of the key). Its parameters
  encode canonically through `scx-record`, so RB6's memo can key on them (84 RB1 ruling 4). Features hold no state; the memo is the caller's value.

### 1.3 Capability ledger (READ the pin's pub items and ops entries; JUDGED homes)

| Pin entry | Pin site | Home | Task |
|---|---|---|---|
| `History`, `FaceProv`, `Change`, `FaceOrigin`, `EdgeOrigin`, `Side` | `R/brep/history.rs` | `scx_fates::{Fate, Step, History}` | FA1, FA3 |
| `substitute`, `renumber`, `mark_shared_split` | `R/brep/history.rs` | `History::push` over `Changes::then`; shared splits are a query | FA1 |
| `FaceOrigin::Profile{segment}`, `Cap{end}` | `R/brep/history.rs` | `scx_fates::Role` from makers' maps | FA2 |
| history and face sources in `Metadata` | `R/brep/envelope.rs` | `scx_fates` record (history); the rest is application data | FA3 |
| ops `history`, `provenance` (attribute tags) | `O/history.rs`, `O/provenance.rs` | not ported: `Changes` (BR7, built) | — |
| `stop_at_bodies` (surface extrude To Next) | `O/stop.rs:124` | `scx_features::to_next` | FE2 |
| `stop_extension` | `O/stop.rs:187` | `scx_features::to_next` (start is the extended surface) | FE2 |
| ops `shaft_spline` cut and body | `O/shaft_spline.rs` | `scx_features::shaft_spline` over `scx_teeth` TE6, TE8 | FE4 |
| `teeth::shaft_spline` planner | `K/teeth/shaft_spline.rs` | `scx_teeth` TE8 (79), not here | — |
| emboss and wrap | `A/kernel/src/emboss*` | geometry in core (§9 Q3, settled by FE5a: `scx-surface` + `scx-deform`), composition in `scx_features` | FE5a, FE5b, FE5c |
| hole, pocket, pattern, extrude-cut, gear body | no pin source (01 §1.2 names them) | `scx_features` | FE6a-c |
| `frame_member` pieces, `orient`, `member_axes`, `terminal_planes`, `check_bend_clearance` | `O/frame_member.rs`, `K/sweep/member.rs`, `K/prism/member.rs` | `scx_frames::member` | FR1 |
| `frame_trim` (`axis`, `extent`, `trim`) | `O/frame_trim.rs` | `scx_frames::trim` | FR2 |
| `tube_cope` (`terminal_at`, `fit`, `template`, `ends_cross`) | `O/tube_cope.rs`, `K/query/tube_cope.rs` | `scx_frames::cope` | FR3 |
| `frame_gusset` (`support`, `prepare`, `support_plane`) | `O/frame_gusset.rs`, `K/prism/gusset.rs` | `scx_frames::gusset` | FR4 |
| `section_corners` | `O/section_corners.rs`, `K/query/section_corners.rs` | `scx_frames::corners` | FR5 |
| `weld_bead` | `K/blend/weld_bead.rs` | `scx_weld::bead` | WE1 |
| ops `beads` | `O/bead.rs:59` | `scx_weld::beads` | WE2 |
| `weld_symbol` | `K/weld_symbol*` | `scx_weld::symbol` | WE3 |
| `read_bodies`, `Bodies`, `Failure`, `tolerance` | `D/lib.rs` | `scx_cadir::read` | CD1, CD2 |
| `write_body` | `D/write.rs:156` | `scx_cadir::write` (§9 Q5) | CD3 |
| native body file (`SCBREP05`), `decode`, `check` | `R/native.rs`, `R/native/binary.rs` | `scx_import_sc::native` | IS1a |
| pin body record (`Brep`, topology, curves, blend, part) | `R/brep*.rs` | `scx_import_sc::record` | IS1b, IS2 |
| `to_kernel`, `to_kernel_body`, `heal_made` | `C/brep.rs` | `scx_import_sc::open` | IS3 |

**Not ported:** attribute-tag provenance (`Changes` replaces it); the by-value twins
`renumbered`/`substituted`/`over`; `data()`/`from_data()` record twins of frames and shaft splines
(application document types, R23); the shaft-spline UI pick and measure helpers; the healer
version gate; `MAX_LEFT_OUT_ROUNDS`; `Runtime::size` and `coarse_missing` (scx bodies carry no
measured size that tolerances depend on; read and dropped by IS1b); the tess `weld_symbol` wrapper
(application, 2 inventory rows); `record_vec3`/`vec3` conversions.

## 2. Fates (`scx-fates`)

### 2.1 What the pin does (READ)

`R/brep/history.rs` (493 lines) gives each face of a result a `FaceProv`: a `Change` class (`Kept`,
`Modified`, `Split`, `Merged`, `Generated`) and its `FaceOrigin`s, by canonical position. Origins
include `Profile{segment}` and `Cap{end}` for makers. Composition across a chain substitutes the
history that made operand k, by mutation. `R/brep/envelope.rs` stores it in the body file's
metadata, beside colour, paint, boundaries and face sources. The application's persistent names
(`F5:side:l1`, `A/kernel/src/history.rs`) are built on top; that is naming policy.

### 2.2 What scx already has (READ)

`scx_brep::Changes` (faces, edges, vertices; `Touch`, `Operand`, `Origin` incl. `Offset` and
`Operand`, sorted non-empty `Origins`, `Merge`, `Split`, `Coincidence`, `carry`, `LineageError`).
`Changes::then(self, next, body, operand)` composes two edits. scx-make's makers return typed maps
(`walls[loop][segment]`, start and end caps) instead of a `Profile` origin.

### 2.3 Idiom hazards (READ)

Positions as names; `&mut self` composition with by-value twins; an out-param marker; stringly
errors; `Change` stored beside origins although it follows from them (two sources of truth).

### 2.4 Truths and tests (JUDGED)

- Partition: every entity of the input has exactly one fate per step, and every entity of the
  output is reached from at least one input entity or is `Made`.
- Chain: following through `History` of steps 1..n equals following through the single
  `Changes` made by folding `then` (associativity of the fold, checked on three-step chains).
- Inverse: `follow` forward then `origins` back contains the start entity.
- Record round trip: `decode(encode(h)) == h`, binary and text, canonical bytes.
- The pin's history behaviours are already ported onto `Changes` by BR7; FA1 does not re-port
  them.

### 2.5 Perf traps (JUDGED)

Following a name through a long chain must not refold the whole chain each query. `History` keeps
each step's `Changes` and answers `follow(entity, from, to)` by walking the steps once; a caller
that queries many names folds once with `then` and reads the fold. Both are offered.

### 2.6 Proposed shape (JUDGED)

```text
pub enum Fate<I> { Kept, Modified(Touch), Split(Vec<I>), Merged { into: I }, Deleted }
pub fn fates<I: Tracked>(changes: &Changes, before: &Brep, after: &Brep) -> Fates<I>   // derived, not stored
pub enum Role { Wall { lp: u32, segment: u32 }, Cap(End), Side(u32), ... }
impl Roles { pub fn walls(walls: &[Vec<FaceId>], start: &[FaceId], end: &[FaceId]) -> Self }  // plain ids (FA2)
pub struct History { steps: Vec<Step> }   // Step { changes: Changes, roles: Option<Roles> }
impl History { pub fn push(self, step: Step) -> Self; pub fn follow(..); pub fn origins(..); }
```

`Fate` is computed from `Changes`; only `Changes` and `Roles` are stored. `Roles` takes plain
ids, so scx-fates needs no edge to scx-make (01 gives it brep and record only); the caller holding
a maker's map fills it. Errors are typed
(`FateError::{UnknownEntity, StepOutOfRange}` plus `LineageError`). The record (FA3) uses
`scx-record`'s `Sink`/`Source` with its own magic, version 1.

## 3. Features (`scx-features`)

### 3.1 What the pin does (READ)

- `O/stop.rs` (829): a **surface** extrude To Next. The walls are imprinted with each body in
  their way one at a time; the pieces joined to the walls' start are kept and checked at 7
  fractions of each cut edge to lie on the start side (`ON_PAST` 1e-6 as a cosine). The same
  for extending a surface up to a body. `unwrap_or` at :221, :418, :438, :510.
- `O/shaft_spline.rs` (864): wrappers that cut or build a splined shaft or hub from
  `K/teeth/shaft_spline.rs`'s plan, plus pick and measure helpers for the UI.
- The application's emboss computes geometry: radial emboss, and wrap onto cylinders by cubic
  B-splines fitted "within a quarter of tolerance".
- Hole, pocket, pattern and extrude-cut are application engine code; the pin has no source.

### 3.2 Lessons (READ)

- To Next is about which piece is kept, not about geometry: the pin's own doc says ops "computes
  nothing itself". The sampling exists because tags could not say which side a piece is on.
- The shaft-spline planner silently fits numbers to the shaft; users were surprised when the
  result differed from what they typed (the function's name says "within").

### 3.3 Idiom hazards (READ)

Bool flags (`bore`, `outside`, `back`, `at_end`); `Option<[[f64; 4]; 4]>` frames; silent fit;
sampled side test; per-body imprint loop under a `MAX_BODIES` cap; geometry in the feature layer
(emboss).

### 3.4 Truths and tests (JUDGED)

- To Next on a box wall against a slab at known height: the kept walls end exactly on the slab's
  face (closed form); a body behind the start is ignored; two bodies, the nearer wins; a body
  that cuts only part of a wall stops only that part, and the wall beside it runs on to the next
  body (the case a connected-component rule gets wrong).
- Shaft spline: the cut's tooth count, root and major radii equal TE8's plan; `Fit::Adjusted`
  names both values when the plan moved them.
- Emboss: a wrapped straight axial line is a line on the cylinder, a wrapped oblique line is a
  helix (exact); other curves carry a certified distance bound.
- Pattern of n disjoint instances has volume n × instance and the expected face count, and
  costs one n-ary Boolean; the n-ary call gives `same_content` results on repeat.
- Every feature's returned body passes the contract (R19), and the same inputs give
  `same_content` results twice (determinism, which RB6 relies on).

### 3.5 Perf traps (JUDGED)

- One Boolean per feature where the pin did one per body or instance: `scx_boolean::boolean_all`
  for patterns and for To Next.
- RB6's miss costs a hash of the inputs (84: about 2.5% of a small Boolean). The seam (FE1) adds
  no work until the caller supplies a memo.

### 3.6 Proposed shape (JUDGED)

```text
pub struct Featured { pub body: Proved, pub changes: Changes, pub roles: Option<Roles>, pub report: Report<..> }
pub enum FeatureError { Op { step: StepName, cause: ... }, Contract(ContractError), Params(..) }
pub fn to_next(walls: &Brep, start: Start, bodies: &[&Brep], cx: &Cx) -> Result<Featured, FeatureError>
pub fn shaft_spline(body: &Brep, spec: &SplineSpec, place: Place, cx: &Cx) -> Result<(Featured, Fit), FeatureError>
pub enum Place { Shaft { end: End }, Bore { end: End } }   // replaces bore/outside/back/at_end
```

- **To Next (FE2).** Choose before building. Imprint the bodies on the walls once
  (`scx_boolean::imprint`, whose `Changes` name the cut edges). A wall point is kept when its
  generator from the start meets no body before it. Each piece is classified by the cut edges it
  borders: the side is the sign of the edge use's in-face normal against the extrusion
  direction, proved constant along the edge by an interval bound. Where the bound contains zero
  (the generator tangent to the cut), the edge is split at the certified root. One proof per cut
  edge replaces 7 samples. A piece is kept when it is reached from the start edge without crossing
  a cut edge from its start side. Connectivity alone is not enough, because a partial cut leaves the
  wall connected past the hit (review-86 B1). `MAX_BODIES` and `MAX_STARTS` become the budget.
- **Shaft spline (FE4).** Composes TE6's sections and TE8's plan with scx-make extrude/revolve
  and one Boolean. `Fit::{Exact, Adjusted { asked, used }}` is returned, never silent.
- **Emboss (FE5).** Wrapping a planar curve onto a cylinder is geometry and goes to core (§9 Q3;
  FE5a settled it 11-30 in `scx-surface`'s bend and `scx-deform`, not `scx-make`); FE5c composes
  it with a Boolean.
- **Hole, pocket, extrude-cut, pattern, gear and spline bodies (FE6).** No pin source: the
  sources are 01 §1.2, the application's engine schema (READ only for what parameters exist) and
  commercial documentation of hole and pattern features. Each is a revolve or extrude through
  scx-make plus one Boolean; gear bodies use TE9's `gear` outlines.
- **RB6 seam (FE1).** Features take `&Brep` and canonical parameters (R24). RB6 (84) adds a
  caller-owned `Memo` and a `memoized(feature, inputs, &mut Memo)` wrapper in this crate; no
  feature signature changes.

## 4. Frames (`scx-frames`)

### 4.1 What the pin does (READ)

- Members: a section swept along a path of lines and arcs (`O/frame_member.rs`, `K/sweep/member.rs`,
  `K/prism/member.rs`), oriented by `orient(&mut [Piece])`, axes by `member_axes -> Result<Option<..>>`,
  end planes by `terminal_planes`, a bend clearance check.
- End trims (`O/frame_trim.rs`): a member cut by planes, `[Option<Plane>; 2]` for its two ends.
- Tube copes (`K/query/tube_cope.rs`, 663): the end of a round tube cut to fit mating tubes'
  outside cylinders. The cut is closed form (the larger root `t = (c w + sqrt(w² + a (R² - r²)))/a`,
  documented in the file). It also unwraps the cut onto the tube as a 1:1 template, interpolated
  with a bounded error.
- Gussets (`K/prism/gusset.rs`, 508): an attached plate, choosing the support material and
  checking both contact strips, returning an exact outline and extrusion levels.
- Section corners: corner points of a section, a 2-D query.
- Constants: `MIN_CROSSING` 1e-6, `MAX_REACH` 1e6, `MIN_LENGTH` 1e-6, `FRAME_TOLERANCE` 1e-9,
  `ALONGSIDE` 1e-12, `EXTENT_TOLERANCE` 1e-9, `PARALLEL` 1e-9, `AXIS_SNAP` 1e-7, `MIN_SINE` 1e-3,
  `CLEAR` 1e-5, `MIN_SEGMENTS` 16.

### 4.2 Lessons (READ)

The pin already computes the cope and the gusset outline exactly; the hazards are in the
interfaces, not the mathematics. `AXIS_SNAP` and `MIN_SINE` refuse near-parallel mates, which is
a real geometric limit (the cut reaches to infinity as the sine goes to zero) and should be a
typed refusal naming the sine, not a snap.

### 4.3 Idiom hazards (READ)

Out-param `orient`; `Result<Option<..>>`; `[Option<Plane>; 2]`; `at_end: bool`; `terminal_ok` and
`mate_ok` bool checks callers must remember; record twins; 11 tolerance constants; the template's
interpolation where a closed form exists.

### 4.4 Truths and tests (JUDGED)

- Cope: for perpendicular equal tubes the outside cylinders meet in two planar ellipses at 45°,
  so the cut lies in those planes; the template's height at angle θ equals the closed-form root at
  θ; every cut point lies on the mate cylinder.
- Member: the swept body's volume equals section area × path length for straight members, and
  Pappus for arcs (closed form, via scx-mass).
- Trim: the trimmed end face lies on the plane exactly; a mitre between two equal members gives
  congruent end faces.
- Gusset: both contact strips lie on their support faces; the plate's volume is outline area ×
  thickness.
- The 13 inventory rows (6 ops, 7 tube cope) ported with these truths in place of pin numbers.

### 4.5 Proposed shape (JUDGED)

```text
pub enum End { Square, Plane(Plane), Mitre { with: Axis } }
pub struct Member { path: Path, section: Section, ends: [End; 2], turn: Angle }  // Path is scx_make::frames::Path
pub fn member(m: &Member, cx: &Cx) -> Result<Done<..>, FrameError>
pub fn cope(tube: &Terminal, mates: &[Mate]) -> Result<Cope, CopeError>          // Cope { cut: CurveFn, template: Template }
pub enum CopeError { MateParallel { sine: f64 }, MateMisses { distance: f64 }, ... }
```

`orient` returns an ordered `Path`; axes return `Result<Axes, ..>` with `Degenerate` as a cause.
The path reuses scx-make's sweep `frames::Path` (TP-curve-c ruled the pin's path recognition into
it). Constants become rules on the request (`MIN_LENGTH` is a typed `TooShort`) or the budget
(`MAX_REACH`); `FRAME_TOLERANCE`, `ALONGSIDE` and `PARALLEL` are replaced by exact predicates on
the inputs. The template is the closed-form cut unwrapped, exact as a `CurveFn<2>`; a polyline
for printing is a separate call with a stated bound.

## 5. Weld (`scx-weld`)

### 5.1 What the pin does (READ)

- `K/blend/weld_bead.rs` (779): the exact bead between two planes along a straight edge. The
  section is a chord with a sagitta (a circular arc through the toes), so the bead face is an
  exact cylinder. Refusals are typed: `WeldGap::{CurvedJoint, BeadsMeetAtVertex, ObtuseToe}` and
  `NoRoom` naming the size (`LegPastFace`, `BeadCutsFace`). The toe check samples 32 pieces; the
  boundary check samples 32 points as a fallback when an edge "is unported". `target: &mut Brep`
  though unchanged; `&mut Kernel`. "No record writes a sagitta yet".
- `O/bead.rs` (221): beads for picked joints, 15 tests.
- `K/weld_symbol*` (122 + 255 tests): 2-D weld symbol marks.

### 5.2 Lessons and hazards (READ)

The pin's typed refusals are good and are kept. The hazards: sampled toe and boundary checks, a
try-chain on "unported", `&mut` where nothing changes, and a sagitta no record stores.

### 5.3 Truths (JUDGED)

- The bead face is a cylinder through both toe lines with the asked sagitta (closed form); its
  cross-section area equals the triangle plus the circular segment.
- The toe lines lie on their planes and inside the faces' trims, decided by exact
  point-in-polygon on planar faces (no samples).
- `NoRoom` names the size at which the leg reaches the face boundary (closed form on planar
  faces).
- Symbols: geometric invariants (two-sided symbols mirror about the reference line, marks sit
  on the line's correct side, outlines close); the 8 inventory rows ported. Drafting standards are
  background, not test sources.

### 5.4 Proposed shape (JUDGED)

```text
pub fn bead(body: &Brep, joint: Joint, crown: Crown, cx: &Cx) -> Result<Done<..>, BeadError>  // a new bead body
pub enum Crown { Flat, Sagitta(f64) }
pub mod symbol { pub fn marks(spec: &Symbol) -> Marks }   // 2-D, on scx-planar types
```

The bead body is built from analytic faces (planes and the crown cylinder) through scx-make,
not through the blend machinery: no blend definition is needed when the crown is a cylinder, so
WE1's edge is to scx-make only. 01's weld → blend dependency is a ceiling; the edge is added only
if Q10 chooses a stored definition.
Whether the record keeps the weld's parameters as a definition is §9 Q10.

## 6. CADIR (`scx-cadir`)

### 6.1 What the pin does (READ)

`D/` (8,070 lines, 61 tests) reads cadmpeg's neutral model into pin records, one record per body
region, finished "as the STEP reader finishes its solids" so a file read through CADIR and the
same file as STEP give the same record. Input is hostile: ids looked up, caps counted before
reading. It writes the other way (`write_body`). Procedural surfaces are written as NURBS nets
without a definition (`SAMPLES` 16, `MAX_STEP` π/4, `ROUNDING_SHARE` 0.25). A refused face leaves
the solid as an open surface of the rest, in up to 8 rounds. A nearly-right-angle cone is read as
its plane. It depends on the external `cadmpeg-ir` crate.

### 6.2 Hazards (READ)

The external dependency (R20); the left-out rounds (R22); snapping; NURBS written without a
bound; a writer 01 does not mention.

### 6.3 Truths (JUDGED)

- Round trip: write then read gives the same body (`same_content`) for analytic bodies.
- STEP parity: a model read through CADIR and the same model through scx-step give
  `same_content` bodies (the pin's own claim, now a test against scx-step).
- Hostile input: every malformed id refuses its region with a typed cause; work is linear in
  input size (counted).
- A refused face is named, and the region comes back as a sheet of the others in one pass.

### 6.4 Proposed shape (JUDGED)

- **CD0, the dependency.** `scx-cadir` defines its own neutral plain-data model (`Model`,
  `Region`, `Shell`, `Face`, `Loop`, `Coedge`, carriers by kind) mirroring CADIR's topology,
  which is STEP's. A converter from `cadmpeg_ir` types to it lives outside the library layer
  (the application, or an adapter crate under a new `[adapter-external]` group). Libraries stay
  standard-library only. Owner question §9 Q2.
- **CD1, the assembler.** Shared with scx-step: the finishing step (pcurves, seams, tolerances,
  canonical order) moves to where both can call it. scx-step's `build` is p21-specific today;
  §9 Q7.
- **CD2, the reader.** One pass per region: each face accepted, healed with a `Raise`, or refused
  with a cause (R22). A cone is read as a cone; a recognition to a plane is offered only through
  scx-bodyq's recognisers with a proved bound, and is never silent.
- **CD3, the writer.** Exact definitions where the neutral model has them; procedural surfaces as
  NURBS with a certified distance bound recorded in the result (not 16 samples).

## 7. Opening solidcore designs (`scx-import-sc`)

### 7.1 What the pin does (READ)

- `R/native.rs` (858) and `R/native/binary.rs` (736): the body file `SCBREP05`, a versioned,
  bounded, tagged binary encoding of a JSON-like value tree (`MAX_BYTES` 256 MiB, `MAX_ITEMS`
  1e6, `MAX_VALUES` 2e7), decoded into serde-derived records (`Saved { solid, metadata, runtime }`).
  `Error(String)`.
- `R/brep*.rs` (892 + submodules): the body record, schema 4 (regions, unbounded geometry,
  pcurves, canonical order), with blend and procedural definitions in some versions.
- `C/` (8,603): `to_kernel(k, record, trusted)` builds the kernel body, records the order, and for
  untrusted input runs the kernel's healer; if healing changed topology it returns `NotYet`.

### 7.2 What scx already has (READ)

`scx-record` reads and writes only scx's own exact form (04, 11-27). `scx-difftest` holds a
pin-record ↔ `Brep` converter that links the pin; scx-import-sc must decode without the pin.
`scx-stitch` and `scx-repair` heal.

### 7.3 Hazards (READ)

Stringly errors; serde/serde_json; healing gated by a version number; "order unknown" after
healing; measured runtime values carried to keep tolerances.

### 7.4 Truths (JUDGED)

- Decoding is total on the format: every input either decodes or is refused with a typed cause;
  the caps are enforced before allocation (fuzzed with proptest).
- A trusted record opens with no raises and passes `scx_check`'s structure checks; re-saving it
  through `scx-record` and opening that gives `same_content`.
- An untrusted record with a known defect (gap, flipped face) opens healed, with one `Raise` per
  healed entity, and the record-index map is a `Changes` (R21).
- Volume and area of corpus bodies agree with closed forms where the body is a primitive.

### 7.5 Proposed shape (JUDGED)

```text
pub fn decode(bytes: &[u8], limits: &Limits) -> Result<Saved, DecodeError>     // std only (IS1a, IS1b)
pub fn open(saved: &Saved, trust: Trust, cx: &Cx) -> Result<Opened, OpenError>  // IS3
pub enum Trust { Exact, Heal }
pub struct Opened { pub body: Brep, pub index: RecordIndex, pub changes: Changes, pub report: Report<..> }
```

`Trust::Exact` builds through a `Draft` and refuses anything that fails validation; `Trust::Heal`
validates, heals only failing entities through scx-stitch (gaps, orientation, merges; 01 and
04 11-27 give stitch and record only), records each raise, and refuses with a typed cause what
stitching cannot heal (repair is Q14). Opening cost per body is counted against the pin's
`to_kernel` on the same corpus (an existing application path).
`RecordIndex` maps record positions to ids at build time, and `changes` maps them through the
heal. Metadata other than history (colour, paint, boundaries) is returned as plain data for the
application (R23); history goes to scx-fates (FA3).

## 8. Task table

**Model:** Opus where a correctness argument is the work (a choice that replaces sampling, a
decoder's totality, a heal's map); Sonnet where the work is porting tests, mapping or plumbing.
**Size:** S under a day, M one to three days, L more (84's scale). **Edges** names each new Cargo
dependency; each crate's first row creates the crate and appends its `layers.txt` line (04,
11-27), in the order `scx-fates`, `scx-frames`, `scx-weld`, `scx-cadir`, `scx-import-sc`,
`scx-features` after `scx-step`.

| Id | Crate | Work | Size | Needs | Edges | Model |
|---|---|---|---|---|---|---|
| FA1 | fates | Create the crate. `Fate` derived from `Changes`; `History` of `Step`s with `push`, `follow`, `origins`; shared splits as a query; typed errors | M | — | fates → brep | Opus |
| FA2 | fates | `Role` and `Roles` from plain ids, covering extrude, revolve, sweep and loft walls and caps; recorded per step; a test fills it from each maker's map | S | FA1 | — (make as dev-dependency only) | Sonnet |
| FA3 | fates | The history record through `scx-record` primitives, own magic, version 1, ids not positions; round-trip tests | M | FA1 | fates → record | Sonnet |
| FE1 | features | Create the crate. `Featured`, `FeatureError` (errors as data with the step), the contract at exit, parameters as canonical records (R24) | S | — | features → check, record, brep | Sonnet |
| FE2 | features | `to_next` for walls and extensions (the pin's two entries; no separate FE3): one imprint, pieces kept by the proved side of each cut edge (split at certified tangency roots), caps as budget; 4 inventory rows | M | FE1 | features → boolean | Opus |
| FE4 | features | `shaft_spline` cut and body over TE6/TE8, `Place` and `Fit` enums; 13 inventory rows | M | FE1; 79 TE6, TE8 | features → teeth, make | Sonnet |
| FE5a | features | Decide the wrap/emboss geometry's core home and shape (§9 Q3); exact lines and helices, certified otherwise | S | — | — | Opus |
| FE5b | core | Deform's wrap edges: exact helix pcurves from `Bend::helix_image`, 3-D edge fitted from the closed form with its bound; helicoid and arc walls certified (PK3a screw or fit); geometry truths for the 18 inventory rows (settled by FE5a) | M | FE5a | none new | Opus |
| FE5c | features | `emboss`/`wrap` in `scx-features` composing extrude, deform (bend) and Boolean; partial walls; the tangent-plane chain (open: a piecewise map) | M | FE5b, FE1 | features → make, deform, boolean | Opus |
| FE6a | features | Hole (simple, counterbore, countersink), pocket, extrude-cut, extrude to next solid | M | FE1, FE2 | — | Sonnet |
| FE6b | features | Pattern (linear, circular, along a path) as one `boolean_all` | M | FE1 | — | Opus |
| FE6c | features | Gear and spline bodies from TE9's `gear` and TE3/TE4 outlines | S | FE1 | — | Sonnet |
| FR1 | frames | Create the crate. `Member` with `End`, ordered `Path` (scx-make's), axes and end planes typed; sweep through scx-make; 1 inventory row | M | — | frames → make | Opus |
| FR2 | frames | End trims and mitres as one Boolean; 4 inventory rows | S | FR1 | frames → boolean | Sonnet |
| FR3 | frames | Tube cope: closed-form cut, exact template, typed refusals; 7 inventory rows | M | FR1 | — | Opus |
| FR4 | frames | Gusset: support choice, contact strips, plate; 1 inventory row | S | FR1 | — | Sonnet |
| FR5 | frames | Section corners, 2-D on scx-planar | S | FR1 | frames → planar | Sonnet |
| WE1 | weld | Create the crate. The bead body: crown cylinder or flat, exact toe and room checks, `&Brep`, typed refusals kept | M | — | weld → make | Opus |
| WE2 | weld | `beads` for picked joints; 15 inventory rows | S | WE1 | — | Sonnet |
| WE3 | weld | Weld symbols on scx-planar types; 8 inventory rows | S | WE1 | weld → planar | Sonnet |
| CD0 | cadir | The dependency study: neutral model in scx, converter outside (§9 Q2); owner ruling | S | — | — | Opus |
| CD1 | cadir + step | The shared finishing step for neutral models (§9 Q7) | M | CD0 | per Q7 | Opus |
| CD2 | cadir | The reader, one pass per region (R22), no snapping; hostile-input caps | L | CD1 | cadir → brep, stitch | Opus |
| CD3 | cadir | The writer with certified NURBS bounds (§9 Q5) | M | CD2 | — | Sonnet |
| CD4 | cadir | Port the 61 tests as truths (one ~100-row slice) | M | CD2, CD3 | — | Sonnet |
| IS1a | import-sc | Create the crate. Pin-free decoder of `SCBREP05`'s bounded tagged value tree, caps before allocation, typed errors, proptest fuzzing; 10 `native.rs` rows | S | — | import-sc → record | Opus |
| IS1b | import-sc | The schema-4 body record (regions, topology, curves, pcurves, blend and part) mapped by hand from the value tree to plain data; metadata as data | M | IS1a | — | Sonnet |
| IS2 | import-sc | Records to scx geometry by checked constructors, curves (TP-curve-c rows) and stored definitions where present (§9 Q13) | M | IS1b | import-sc → brep, surface, curve | Sonnet |
| IS3 | import-sc | `open` with `Trust`, `RecordIndex`, heal through stitch with raises and `Changes`; opening work per body against the pin's `to_kernel`; 10 corpus rows | M | IS2 | import-sc → stitch | Opus |
| IS4 | difftest | Re-base the difftest's pin-record converter on scx-import-sc's decoder (its pin side stays) | S | IS3 | — | Sonnet |
| ST11 | all | Step gate, two halves. scx: every 01 §1.3 row listed with home and test status (not-ported rows with reasons, the 2 tess rows included); every corpus body opened by IS3 with structure checks passing and opening work recorded. Application: its own rebuild of the design corpus on solidcorex, reported back | M | all above | — | Sonnet |

RB6 (84) is not repeated here; it needs FE1 only.

### 8.1 Graph

```text
FA1 → FA2, FA3
FE1 → FE2 → FE6a ; FE1 → FE4 (and TE6, TE8) ; FE1 → FE6b, FE6c ; FE5a → FE5b → FE5c
FR1 → FR2, FR3, FR4, FR5
WE1 → WE2, WE3
CD0 → CD1 → CD2 → CD3 → CD4
IS1a → IS1b → IS2 → IS3 → IS4
everything → ST11
```

**Critical path:** CD0 → CD1 → CD2 → CD3 → CD4 → ST11 (two M, one L, owner ruling at CD0).
IS1a → IS3 is the second longest and feeds ST11's design corpus.

**Can start now:** FA1, FE1, FE5a, FR1, WE1, CD0, IS1a. Each touches only built crates (brep,
record, check, make, boolean, planar).

**Waits on:** FE4 on 79's TE6 and TE8; CD1 on the Q2 and Q7 rulings; FE5b on FE5a (both built 11-30); FE5c on FE5b and FE1 (both built 11-30).

## 9. Open questions

- **Q1. The boundary with 85.** 85's deferred `scx-rebuild` lists a memo and "lineage
  passthrough of `Changes`". This plan puts lineage composition in `scx-fates` (`History`) and
  RB6's memo in `scx-features`. Recommended: both are values a future `scx-rebuild` would consume,
  so nothing here is graph or scheduler. A reviewer may judge `History::follow` already a piece
  of the deferred crate.
- **Q2. CADIR's external crate (owner).** Depend on `cadmpeg-ir` (the first non-std library
  dependency), or keep a neutral model in scx with the converter outside (recommended, R20)?
- **Q3. Emboss geometry's home.** Wrapping planar curves onto cylinders (and radial emboss) is
  geometry; recommended in `scx-make` (it makes faces from curves), with `scx-local` the
  alternative. 01 §1.3 does not list emboss (it is application code). Settled by FE5a (11-30,
  below): the map is `scx-surface`'s `VolumeMap::Bend`, bodies are `scx-deform`'s, and the
  feature composes them; not `scx-make`.
- **Q4. The 1.3 ledger gap.** Hole, pocket, pattern and gear bodies are named in 01 §1.2 but
  have no row in 01 §1.3 (no pin source). Should 01 §1.3 gain an "application features" row so
  ST11 can count them?
- **Q5. CADIR writer.** 01 names only the reader. Recommended: the writer in `scx-cadir`, 01
  amended.
- **Q6. What a "design" is.** Recommended: `scx-import-sc` opens body files (`SCBREP05` and the
  body records they hold) and returns history and metadata as data; the application's document
  (feature tree, parameters) is the application's to read.
- **Q7. The shared finishing step.** scx-step's builder or scx-stitch? If scx-step, scx-cadir
  needs an edge to scx-step, legal by order but odd for a "neutral" reader.
- **Q8. The `scx-frames` name.** scx-make has a `frames` module (rotation-minimising sweep
  frames). Recommended: keep 01's crate name; its docs say "structural frames".
- **Q9. Maker roles.** A `Role` in scx-fates (recommended) or a new `Origin::Profile` in scx-brep?
- **Q10. Weld definition in records.** Store the crown as a weld definition on the face, or only
  the analytic cylinder (recommended)? "No record writes a sagitta" then needs no record change.
- **Q11. Weld symbols' home.** 01 places symbols in `scx-weld`; they are 2-D only. Kept there
  (recommended) or moved to the application with the tess wrapper?
- **Q12. JSON.** If any saved design stores records as JSON text rather than `SCBREP05`, a
  standard-library JSON reader is needed in scx-import-sc. To be established by IS1.
- **Q13. Import half of #13789 (80 Q4).** Does `scx-import-sc` recover blend and offset
  definitions from pin records? Owner.
- **Q14. Repair on load.** 04 (11-27) gives `scx-import-sc` stitch and record. Should it also
  call `scx-repair` for defects stitching cannot heal (an amendment to that row), or refuse them
  (the plan as written)?

## 10. Against this plan

- `scx-fates` may be thin: `Changes` plus `then` already does most of it. Against that, 01 gives
  it the record and the chain, and makers' roles have no other home.
- To Next's side proof is an interval bound per cut edge; on curved walls against curved bodies
  the bound may need subdivision near tangency, which costs more than seven samples. FE2 must
  report its work against the pin's on the same cases.
- The neutral-model answer to Q2 duplicates CADIR's types in scx; the converter outside must be
  kept in step with cadmpeg's releases.
- FE6 has no pin source, so no difftest; its truths are closed forms only.

## 11. Proposed 04 rows (for review)

| date | status | decision | why/against | ref |
|---|---|---|---|---|
| 11-30 | Proposed 11-30, for review (amended after review-86) | **Step 11 plan.** Helpers compose and compute no new geometry (R18); features run the contract at exit, frames and weld return `Done` (R19); libraries stay std-only (R20); names are ids (R21); loading decides once per entity (R22); no application policy (R23); features are memo-ready (R24). To Next keeps pieces by a proved side per cut edge; import-sc heals through stitch only; ST11 has an scx half and an application half | 01 §1.2, §11.2; 04 11-27. Against: FE2's proof may cost more than sampling on curved walls | 86 §1.2, §8 |
| 11-30 | Proposed 11-30, for review | **`scx-fates` derives fates from `Changes`, stores only `Changes` and makers' `Role`s, and composes by `Changes::then`** | One source of truth. Against: thin crate | 86 §2 |
| 11-30 | Proposed 11-30, for owner review | **CADIR through a neutral model in scx**, the converter from `cadmpeg-ir` outside the library layer (a new external group in `layers.txt`) | R20. Against: duplicated types | 86 §6 |

## 12. What this note did not do

- It did not build or run anything, or count work; the counts are line and pattern counts.
- It did not plan `scx-rebuild` (85) or RB6 itself (84).
- It did not read the application beyond the files 01 and the inventory name.
- It moves the two offset-ribbon inventory rows to 80's OF rows without editing 81-data.

## 13. FA1 as built (11-30)

### 13.1 What it builds

New crate `scx-fates` (layers.txt after `scx-step`; edges fates → brep and fates → num, the
latter for `ErrorKind` only; dev-dependencies scx-make and scx-boolean for the tests).

- `Fate<I> { Kept, Modified(Touch), Split(Vec<I>), Merged { into }, Deleted }`, derived from a
  step's `Changes` when asked and never stored. A split lists its pieces in the order the edit's
  `Split` gives them; a kept or modified entity reads its `Touch` from the `Changes`.
- `Step`: one edit's `Changes`, plus each entity's heirs of its own kind found once when the step
  is made (the pieces of its split, the survivor that absorbed it, the new entities made from a
  part of it). `Step::new`, `changes`, `into_changes`; its queries are crate-private.
- `History`: the start body's live face, edge and vertex ids (a bit per id) and the steps. Bodies
  are numbered `0..=len`.
  - `push(&mut self, Step) -> Result<(), FateError>` checks that the step fits the last body:
    everything it changes, removes, merges, splits or names as an origin is held, and everything
    it creates has an id never used before. It checks before it writes anything, so a refused
    step leaves the history unchanged.
  - `check_head(&Brep)` certifies that a body holds exactly the last body's ids.
  - `holds(id, at)`, `fate(id, at)`, `fates::<I>(at)`.
  - `follow(id, from, to) -> Vec<I>` walks a name forward step by step.
  - `origins(id, at, back_to) -> Vec<Source>` walks it back, across kinds as `then` does. A kept
    entity stands for itself, the entities it absorbed and what it took in.
  - `shared_split(id, at, since) -> Option<Vec<I>>` asks the pin's `mark_shared_split` question.
    When `id` comes from one entity of its kind that lives on in two or more, it returns those
    entities. It is a query, not a stored flag.
  - `fold(from, results, operand) -> History` composes steps by `Changes::then` into a one-step
    history starting at body `from`, so the same queries read the fold.
- `Source { Face, Edge, Vertex, Offset(Entity), Operand { step, operand, entity }, Made { step } }`.
  `Made` is listed only when nothing else is, as in `Origins`.
- `FateError { UnknownEntity { entity, at }, StepOutOfRange { step, len }, Reversed { from, to },
  Conflict { step, entity, cause: Conflict { NotAlive, Reused } }, Head { entity, in_body } }`.
  Every variant has kind `Refused`, a stable name and Display.

Lines: src 1,021 in six files, tests 398 in one.

### 13.2 Finding: the fold is not the walk across a merge then a split

86 §2.4's chain truth says following through `History` equals following through the `then` fold.
It does not hold where a step splits the survivor of an earlier step's merge. MEASURED on the test
chain:

- Step 1's slot cuts face 7 off the top (face 1).
- Step 2's fill merges 7 back into 1.
- Step 4's slot splits 1 into {1, 27}, across both former halves.

The walk gives `follow(7, 1, 4) = {1, 27}`. The fold over steps 1..4 gives `{1}`. The cause is in
`then` (`First::own`): a later origin naming a merge survivor resolves to the survivor plus its
`taken` origins, not its `absorbed` entities. That is the documented rule for one edit, "splits
before merges". Geometrically the walk is right: face 27 holds area that was face 7.

The test `a_fold_agrees_with_the_walk_but_across_a_merge_then_split` checks every range and all
three kinds. Fold and walk are equal everywhere, except on ranges that hold both that merge and
that split. There the fold's answers are a subset of the walk's, and the difference includes
face 7. The fold's docs say so. Whether `then` should resolve a survivor to include what it
absorbed is a brep question (Open).

### 13.3 Decisions (proposed for ruling)

1. **`push(&mut self, Step) -> Result<(), FateError>`, not 86 §2.6's `push(self, Step) -> Self`.**
   - For:
     - A step that does not fit is a typed refusal, not a silently wrong history.
     - A by-value push that fails would drop the history unless it returned it inside the error.
     - Checking before writing gives the same all-or-nothing guarantee as the by-value form.
   - Against: the shape differs from the plan's, and a builder chain reads as statements, not one
     expression.
   - Adversarial check: `Result<Self, (Self, FateError)>` would keep the by-value form, but it
     makes every caller destructure a pair to recover.
     `a_step_that_does_not_fit_is_refused_and_changes_nothing` checks that the history is equal
     before and after a refused push, for both causes.
2. **The history keeps the start body's live ids, not only `Changes`.**
   - For:
     - Without them a stale or never-made id cannot be told from an untouched one. 86 §2.6 asks
       for `UnknownEntity`, and a silent `Kept` for a wrong id is the failing default 86 §2.3
       hunts.
     - The ids also give `push` its fit check and `check_head` its certificate.
     - The cost is one bit per id at the start.
   - Against:
     - `History::new` takes a body, where the plan's `History { steps }` took none.
     - `fates` asks for a body index, not `(changes, before, after)`.
   - Adversarial check: passing `before`/`after` to every query (the plan's `fates` signature)
     moves the same knowledge to every caller and checks nothing at `push`. Only `Changes` and the
     start ids are stored. Heirs are derived once per step and never serialised (FA3 stores
     `Changes`).
3. **Step queries are crate-private; `fold` returns a `History`.**
   - For: every public question goes through a check that the entity exists at that body. The fold
     is read through the same API, so no second query surface exists.
   - Against: a caller holding one bare `Changes` must wrap it as `History::new(before)` plus one
     `push` to ask a fate.
4. **`follow` stays within a kind; `origins` crosses kinds.**
   - For:
     - Heirs of one kind are what fates and shared splits need.
     - Origins read the declared `Origin`s, which name other kinds (a face made along an edge),
       as `then` does.
     - `origins` includes absorbed entities, so the inverse truth holds: forward then back gives
       the start. It is tested over every pair of bodies, all three kinds.
   - Against: `follow` and `origins` are not exact mirrors. A face made along an edge is in that
     edge's `origins` walk, but not in its `follow`.
5. **`LineageError` is not wrapped.**
   - For: no path in FA1 calls `carry` or produces it, and a variant no code returns is dead
     surface.
   - Against: 86 §2.6 listed it. FA2 or FA3 adds it when a path produces it (`#[non_exhaustive]`).
6. **scx-num as a normal dependency, for `ErrorKind`.**
   - For: every crate's errors report `kind() -> scx_num::error::ErrorKind`, and scx-brep does not
     re-export it.
   - Against: 86 §8 names only fates → brep. num sits below brep, so the edge adds no layer
     cycle (`xtask lint` layers pass).
7. **No difftest.**
   - For: the pin's history names faces by canonical position (`FaceProv` vectors), which ids do
     not map to, and BR7 already ported its behaviours onto `Changes` (86 §2.4).
   - Against: nothing in FA1 is compared against the pin. Every truth is a law of the walks over
     real edits.

### 13.4 Tests

`crates/scx-fates/tests/history.rs` runs a real chain of edits on a 10 mm block:

1. A slot cut through the top: a split.
2. The slot filled again: the boolean merges the top's pieces.
3. `Draft::merge_faces`: a heal that finds nothing, an empty edit.
4. A slot across the merged top: a split of the survivor.

The tests:

- `every_entity_is_accounted_for_once_a_step` (partition, all kinds). One fate per entity, each
  agreeing with `follow`. Everything followed to is in the next body. Every entity of the next
  body is followed to or new. `check_head` passes after each push.
- `forward_then_back_gives_the_start` (inverse, every body pair, all kinds).
- `a_merged_face_follows_its_survivor_into_a_later_split`.
- `a_fold_agrees_with_the_walk_but_across_a_merge_then_split` (§13.2). Every range and kind, for
  `follow` and for the body sources of `origins`.
- `a_one_step_fold_is_the_step`: a fold of one step with the identity numbering equals that
  step's `Changes`.
- `the_pieces_of_a_split_are_a_shared_split`. This includes step 4's pieces asked since body 2,
  across the empty heal.
- `stale_unknown_and_out_of_range_names_are_refused`: `UnknownEntity` for a face already merged
  away and for one not yet made, `StepOutOfRange`, `Reversed` both ways, and a fold past the end.
  It also checks the kind, name and Display.
- `a_step_that_does_not_fit_is_refused_and_changes_nothing`: `Conflict::Reused` and
  `Conflict::NotAlive`, then `Head`.
- `the_same_edits_give_the_same_history`: determinism.

No expectation is a number from the pin. Bugs found: the fold difference (§13.2, in brep's
`then`, not fixed here).

### 13.5 Work and cost

Existing paths: none changed, so no work is added to them. The crate is new, and nothing calls it
yet. Throwaway timers, not committed, ran on the test chain on a loaded box (optimised test
profile, mean of 2,000 runs). The final body has 10 faces, 24 edges and 16 vertices.

| What | Mean time |
|---|---|
| `Step::new` + `push` + `check_head`, all four steps | 12.2 µs |
| `follow`, one face, 0 → 4 | 150 ns |
| `origins`, one face, 4 → 0 | 295 ns |
| `fold` of the four steps | 22.3 µs |
| One of the chain's booleans | 384 µs |

The history costs about 3% of one boolean per step. A query is linear in the steps walked, and
logarithmic per step through the heirs map. Validating a step in `push` and holding the start ids
in bits is linear in the step's `Changes`.

### 13.6 Checks

- `cargo fmt --all`: clean.
- `cargo clippy -p scx-fates --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-fates`: 9 passed.
- `cargo run -q -p xtask -- lint`: "layers: 36 crates in order", "headers: 1185 files", "lint:
  passed".

### 13.7 Sources

- The pin's `R/brep/history.rs` (read with grep and sed): `FaceProv`, `Change`, `substitute`,
  `mark_shared_split`. The shared-split rule is taken from `mark_shared_split`: a face whose single
  origin is the origin of several faces is a split piece.
- scx-brep's `Changes`, `EntityChanges`, `Origin`, `Origins` and `Changes::then`
  (`changes/then.rs`, BR7), read in full. Reading them found §13.2.
- No other kernel's naming or history code was read for FA1. The shape follows from `Changes`
  and 86 §2.

### 13.8 Open

- **brep:** should `Changes::then` resolve a merge survivor to include the entities it absorbed,
  so that the fold equals the walk (§13.2)? It changes `then`'s output and its tests, so it is a
  brep task, not FA1's.
- FA2: `Roles` per step, an `Option<Roles>` field on `Step`.
- FA3: the record. It stores the start ids and each step's `Changes`; heirs are rebuilt by
  `Step::new`.
- Compaction (`IdMap` renumbering) as a step kind. It is not in `Changes` today, so a history
  across a compaction must start again.
- `LineageError` once a path produces it (§13.3 decision 5).

## 14. BR-then as built (11-30)

### 14.1 What changed

`Changes::then` (`scx-brep/src/changes/then.rs`) now resolves a later origin that names the
survivor of an earlier merge to the survivor and **all it took in**: the entities it absorbed,
then what the new entities it took in came from. Before, `First::own` returned the survivor
plus `Merge::taken` only, so the absorbed entities were dropped (§13.2). The change is three
lines in `First::of`: each survivor's holdings are `absorbed` (as origins) followed by
`taken`, kept even when `taken` is empty. No public API changes.

On FA1's chain the fold now gives `follow(7, 1, 4) = {1, 27}`, as the walk does.

### 14.2 Decision (proposed for ruling)

**A survivor stands for itself, what it absorbed and what it took in, across edits as within
one.**
- For:
  - It is what one edit already does. `Log::resolve` reads a started-with survivor as itself
    plus `held`, and `held` includes the absorbed entity (`Log::absorbed` pushes
    `Origin::of(absorbed)`). The port test `a_merge_then_a_cut_is_carried_edit_by_edit`
    already checks this within one edit: `g`'s origins are `[f0, f1]`. `then` was the only
    place that disagreed.
  - It is what the geometry says. Face 27 holds area that was face 7.
  - It makes 86 §2.4's chain truth hold: fold equals walk, forward and back, for every kind.
  - `then`'s own doc promised "as within one edit".
- Against:
  - The composed origins of a piece cut from a survivor get longer, by the survivor's
    absorbed count.
  - §13.2 read the old output as the rule "splits before merges". That rule is about what
    `carry` does within one edit. It is not a lineage rule: `Log` itself resolves a survivor
    with its absorbed entities.
- Adversarial check: could a caller depend on the old, smaller answer? The pin's attributes
  copy on split (`Join`), so more origins means more marks carried. That is the one-edit
  answer the port test already accepts. A quantity rule (`Halve`) still differs between
  "carry edit by edit" and "carry the fold". That is 63 §6.13's known limit of any
  composition, and it is unchanged. No caller's tests changed (§14.4).

### 14.3 A second finding: one ambiguity of the `Changes` form (not a bug, not changed)

The random chains (§14.5) found that `then` is associative on lineage but not always on the
bytes. Two events give the same `Changes`:
- an old entity merged into a new one;
- an old entity removed, with a new one derived from it.

Both read as "removed, and an origin of the new one". When a later edit merges that new entity
into a kept survivor, the old entity comes out in one of two forms:
- the left fold lists it removed and in the survivor's `taken`;
- the right fold, or one edit (which remembers the merge), lists it absorbed by the survivor.

`follow`, `back` and the fates agree in both forms. Only the record differs.

**Left as is (proposed).**
- For: callers fold left (fates, boolean `merge`, repair), so the output is deterministic per
  caller. Picking one form would also mean changing `Log` for the "removed and derived" case,
  which is outside this task.
- Against: a recorded fold's bytes depend on how it was associated.
- Open: a canonical form for `Changes`, if a record ever compares folds byte for byte. The
  test's `canonical` shows the rewrite: move such an entity from `removed` into the
  survivor's `absorbed`, and take the survivor out of its split.

### 14.4 Callers and work counts

The callers of `then` on this tree and on main are boolean `merge` (the n-ary fold),
boolean `trim`, the repair pipeline (`repair.rs`), repair `patch`, and `History::fold` in
scx-fates. Offset and blend do not call it, on this branch or on main.

Counted with throwaway instrumentation, not committed. Each `then` ran both the old and the
new resolution, compared the results, and appended one line per call. The run covered
scx-boolean's `merge`, `trim` and `tp_kernel_trim` tests, all of scx-repair, and scx-fates.

| Caller | Calls | Holdings entries old → new | Resolved origins old → new | Results changed |
|---|---|---|---|---|
| boolean `merge` | 241 | 0 → 0 | 12,320 → 12,320 | 0 |
| boolean `trim` | 14 | 0 → 0 | 0 → 0 | 0 |
| repair pipeline | 45 | 48 → 63 | 326 → 326 | 0 |
| repair `patch` | 28 | 0 → 0 | 0 → 0 | 0 |
| repair tests' own folds | 39 | 52 → 64 | 247 → 247 | 0 |
| fates `fold` (its tests) | 2,703 | 4,475 → 6,056 | 47,259 → 47,817 | 186 |

Added work is one small vector per merge survivor of the first edit, holding its absorbed ids.
The extra origins appear only where a later edit names such a survivor. Every changed result
is a scx-fates fold over a range holding the fill's merge and the second slot's split. Those
folds were wrong before. In general, results change for `merge` and repair only when an earlier
step merges entities and a later step derives from, or merges new entities into, the survivor.
Their tests have no such case.

### 14.5 Tests

- `changes::tests::a_cut_from_an_earlier_merges_survivor_comes_from_what_it_absorbed`. One
  edit merges `f0` into `f1`, the next cuts `g` from `f1`. `g` comes from `[f0, f1]`, and the
  fold equals the same events made as one edit. It failed before the fix (`[f1]`).
- `changes::tests::chains::a_fold_follows_as_the_walk_does`, a proptest with a fixed seed, no
  persisted failures, and 1,024 chains of 2–5 edits with 1–4 events each. The events are
  faces merged, cut from a face or an edge, removed or made free, and loose edges and
  vertices merged, cut and removed. For every run of edits it checks:
  - follow through the fold equals the walk;
  - back through the fold equals the walk, across kinds;
  - associativity (up to §14.3's canonical form);
  - the whole chain folded equals the chain made as one edit (up to the same form).

  Without the fix it fails on follow and on back. A cross-kind case it found: a face made
  from an edge that a later edit merged. 24,576 more chains under three other seeds passed;
  that run was exploration only and is not committed.
- `chains::a_merge_an_empty_edit_and_a_cut_of_the_survivor_fold_as_walked`: FA1's chain in
  small.
- scx-fates (`tests/history.rs`) now asks its questions across steps through both the walk and
  the fold (`By::{Walk, Fold}`). `forward_then_back_gives_the_start` and
  `a_merged_face_follows_its_survivor_into_a_later_split` run both ways.
  `a_fold_agrees_with_the_walk_but_across_a_merge_then_split` became
  `a_fold_agrees_with_the_walk`, which asserts equality on every range, kind and direction.
  The exception it allowed is gone. That is a strengthening, not a removal. `History::fold`'s
  docs drop the subset caveat.
- No test removed or weakened. No difftest: `Changes` has no pin counterpart (§13.3
  decision 7).

### 14.6 Checks

- `cargo fmt --all -- --check`: clean.
- `cargo clippy -p scx-brep -p scx-fates --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-brep -p scx-fates`: 181 passed.
- `cargo run -q -p xtask -- lint`: passed.
- The callers' tests (`scx-boolean` merge/trim/tp_kernel_trim, all `scx-repair`): 134 passed and
  2 failed. The failures are `ends::an_empty_piece_is_cut` and
  `truths::a_piece_wider_than_its_edge_reach_is_no_item`, both `check(..).is_clean()`. They fail
  the same way with the old `then`, so they are not caused by this change.

### 14.7 Sources

- `scx-brep/src/changes.rs`: `Log::absorbed`, `Log::resolve`, and how `Log::changes` derives
  `taken`. These are the one-edit rule that `then` now matches.
- The port test `a_merge_then_a_cut_is_carried_edit_by_edit` (63 §6.13) and
  `scx-fates/src/step.rs`'s `back` (FA1), which already read survivors this way.
- No other kernel was consulted. The question was internal consistency between `then`, `Log`
  and the walk, and truth here is the walk over real edits.

### 14.8 Open

- §14.3: a canonical form of `Changes` for the merged-into-new versus removed-and-derived
  ambiguity, if byte-equal folds are ever needed.
- The random chains do not cover operands, coincidences or touches. Those parts of `then`
  are unchanged and covered by the existing tests.
- The two scx-repair `is_clean` failures (§14.6) predate this branch. They need an owner if
  main also has them.
## IS1a as built (11-30)

**What was built.** A new crate, `crates/scx-import-sc`, std-only (R20). Its library depends on
`scx-num` only (for `ErrorKind`). Its one dev-dependency is `proptest`, already in `[external]`.
`layers.txt` lists it after `scx-step`, so its later edge to `scx-record` is allowed. The crate's
one entry point is `native::decode_value(bytes, &Limits) -> Result<Value, DecodeError>`. It reads
`SCBREP05`: an 8-byte magic, one tagged value (0 null, 1/2 bool, 3 i64, 4 u64, 5 f64 bits,
6 text, 7 array, 8 object), and nothing after it. The output is a plain `Value` tree, with
`Object` as a sorted `Vec<(String, Value)>` looked up by binary search. Mapping the tree to a
record (body, metadata) is IS1b's job. There is no encoder in the library: the library opens
files and does not write the pin's format (R23). The tests carry their own writer.

**Caps, checked before allocation.** `Limits::FORMAT` repeats the pin's caps: 256 MiB file,
2e7 values, 1e6 items per collection, depth 48 (root at 0), 1 MiB texts. The file size is
checked before anything is read. A text's length is checked against its cap and the bytes left
before any copy. A collection's count is checked against three things before `with_capacity`:
the item cap, the values left after those owed to collections still open, and the bytes left
after those owed (1 byte per array item, 5 per object entry). The owed accounting makes nested
claims share one budget. So the slots allocated are never more than `limits.values`, plus text
no longer than the input. The pin's reader instead checks `n <= remaining` per level, which lets
nested collections claim the same bytes again.

**Errors.** They follow scx-record's shape: a `DecodeError { at, cause }` frame, where `at` is
the byte offset of the field that failed (the magic, a tag, a count, a length or a key), and a
`#[non_exhaustive]` `DecodeCause` with 16 variants. Each variant has a computed `kind()` and a
stable `name()`. Seven are Refused (malformed). Five are Exhausted (`TooLarge`, `TooDeep`,
`TooManyItems`, `TextTooLong`, `TooManyValues`). `Version` is Unsupported (`SCBREP` with another
two bytes).

**Decisions.**

- *Canonical reading.*
  - The reader refuses keys out of ascending order (`KeyOrder`), a key repeated (`DuplicateKey`)
    and a non-negative integer under tag 3 (`NonCanonical`). So a file that reads is its tree's
    one spelling, and writing the tree back gives the same bytes.
  - For: the pin's writer always sorts keys (serde_json `Map` without `preserve_order`; the pin's
    `Cargo.toml` does not enable it) and writes non-negative integers under tag 4. Dedup
    and replay can compare bytes.
  - Against: the pin's reader accepts both spellings, so a hand-made file the pin opens is refused
    here.
  - Adversarial check: re-encoding the pin's real saved body (`tests/data`, 88,108 bytes) gives
    it back byte for byte, and the proptest `any_bytes_are_total_and_canonical` checks the
    claim on random and mutated input.
- *Owed-bytes accounting, stricter than the pin.*
  - For: allocation is bounded by the caps, whatever the nesting.
  - Against: one more pair of counters per read.
  - Adversarial check: could it refuse a valid file? The proptest
    `the_caps_refuse_exactly_the_trees_past_them` draws random caps and trees. A tree reads
    exactly when it is within every cap, and any refusal is Exhausted, never Truncated.
- *Floats.*
  - Non-finite (`NonFinite`) and |x| > 1e12 (`FloatTooLarge`) are refused anywhere in the tree,
    at value level. This is the pin's `check_value` rule.
  - For: one rule for every field.
  - Against: a record-level field with a wider range would need a looser reader. None exists in
    the pin.
- *No `scx-record` Cargo dependency yet.*
  - `scx-record`'s `Source` has no byte-slice read for texts, and its frame is shaped for scx's
    own format.
  - The `layers.txt` edge is in place for IS3, when the re-saved truth goes through `scx-record`.

**Inventory rows (81-data, `native.rs`, 10 rows).** Each row's value-level half is a test in
`tests/native.rs`. The record-level half (runtime size, face sources, colour, paint, counts) is
IS1b's, and each test's docs say which. The mapping:

| inventory row | test |
|---|---|
| `a_file_is_its_record_number_for_number` | `a_file_is_its_tree_number_for_number` |
| `existing_errors_precede_nonfinite_metadata` | `the_first_fault_in_byte_order_is_reported` |
| `finite_writer_limits_and_empty_metadata` | `writer_limits_and_empty_collections` |
| `malformed_files_are_refused_and_never_panic` | the same name, plus the fuzz tests |
| `metadata_that_disagrees_with_its_record_is_refused` | `a_float_past_the_cap_is_refused_anywhere` |
| `nonfinite_boundary_is_refused` | the same name |
| `nonfinite_metadata_fields_are_refused` | `nonfinite_floats_are_refused_in_every_field` |
| `runtime_size_negative_file_refused` | `a_negative_float_reads_at_the_value_level` |
| `runtime_size_valid_bits_and_bytes_roundtrip` | `float_bits_round_trip` |
| `source_variants_and_finite_bytes` | `tiny_floats_keep_their_bits_nested` |

**Tests.** 21 in all:

- 17 in `tests/native.rs`: the 10 row tests, 6 cause and offset tests, and 1 fixture test.
  - The cause and offset tests cover each refusal at its exact offset; caps at their field;
    nested claims refused before allocation; the size cap first; names, kinds and messages.
  - The fixture test reads the pin's saved body `issue_17016_six_section_loft_boss.brep`, copied
    with its origin in `tests/data/README.md`, and writes it back byte for byte.
- 4 proptests at 1024 cases each in `tests/fuzz.rs`: every tree round-trips to the bit; arbitrary
  bytes are total and canonical; mutated real trees are total and canonical; the caps refuse
  exactly the trees past them.

**Work counts.**

- On the fixture, release-optimised test profile, measured with a throwaway timer that is not in
  the repo: 88,108 bytes and 9,343 values take 238 µs per decode (about 370 MB/s, ~26 ns per
  value).
- One pass, no backtracking. Per value, the added work is one depth compare and one budget
  decrement; per collection, three compares and two adds. No pin code runs.

**Bugs found.** None in the pin. The pin's per-level `n <= remaining` check allows nested
over-claims (bounded by its caps). This is a hardening note, not a correctness bug.

**Checks.** Results of the final runs:

- `cargo clippy -p scx-import-sc --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-import-sc`: 21 passed.
- `xtask lint`: passed (headers 1186 files).
- `xtask layers`: 36 crates in order.
- Difftest: not run. No compared code changed.

**Sources.** The pin's `solidcore-record` `native.rs` and `native/binary.rs`: the format, caps
and `check_value`. scx-record's `binary.rs`, `error.rs` and `wire.rs`: frame and cause
conventions. scx-p21's `Limits` style.

**Open.**

- IS1b maps the tree to the record and carries the record-level halves of the 10 rows.
- The `scx-record` Cargo edge waits for IS3.
- An optional difftest `t_native` against the pin's `read_value` + `check_value`, with
  `KeyOrder`/`NonCanonical` as declared differences, was not built: it costs a pin build for a
  reader the fixture already pins.
- Q12: JSON records appear only as pin test fixtures. `SCBREP05` is the cache format, so IS1a
  has no JSON reader.

## IS1b as built (11-30)

**What was built.** `scx_import_sc::record`, std-only, no serde: the schema-4 body record mapped
by hand from IS1a's value tree to plain data. Entry points are `open(bytes, &Limits) ->
Result<Saved, OpenError>` and `Saved::from_value(&Value)`; every record type also has a
`from_value`. The files:

| file | holds |
|---|---|
| `record.rs` | `Saved { solid, metadata, runtime }`, `open`, `Saved::check`, `MAX_NEST`, `MAX_OPERANDS` |
| `record/topology.rs` | `Brep`, `Region`, `Shell`, `OrientedFace`, `Face`, `Loop`, `OrientedEdge`, `Edge`, `EdgeUseRef`, `Vertex` |
| `record/geom.rs` | `Frame`, `Curve` (7 variants), `Surface` (11), `Curve2` (2) |
| `record/blend.rs` | the 18 blend types (`BlendDefinition`, supports, radius, chamfer, exact rounds) |
| `record/meta.rs` | `Metadata`, `Runtime`, `Paint`, `FaceSource` (8), `Segment` (5), `History` and its origins |
| `record/part.rs` | `Part`, `Contact`, `RegionContact` |
| `record/error.rs` | `RecordError { path, cause }`, `RecordCause` (11 variants), `OpenError` |

The mapping is one reader per record over three helpers: `Fields` (an object whose keys are all
known, read by name), `tagged` (`{"kind": ...}` enums) and `external` (serde's external tags, used
by the blend records: bare text for a unit variant, a one-entry object otherwise). It computes
nothing and builds no geometry (IS2).

**Errors.** `RecordError` holds the path of the failing field (`solid.faces[3].loops[0].kind`;
`path_text()` prints it; a decoded tree has no byte offsets left, so the offset stays with
`DecodeError.at`), and a `#[non_exhaustive]` `RecordCause`: `WrongType`, `Missing`, `Unknown`,
`UnknownVariant`, `VariantShape`, `Length`, `OutOfRange` (u32, u8, f32), `NonFinite`,
`Inconsistent`, `Version` (Unsupported) and `TooDeep` (Exhausted). Everything else is Refused.
A missing or unknown field is reported at its object; nothing is defaulted.

**Decisions** (proposed coordinator rulings; each with an adversarial check).

- *Hand-written readers, no serde.*
  - For: R20 (std-only libraries), a path in every error, one place that says what each field
    is, and the schema closed by construction (serde's `deny_unknown_fields` is missing from the
    pin's blend records, which therefore ignore extra fields).
  - Against: about 2,900 lines (docs included) of mapping against the pin's derives, and a new field must be
    added in the reader, the type and the test writer.
  - Check: the real body writes back to its tree bit for bit, and the `every_field_removed`
    sweep removes each of the 3 sample trees' and the real file's object fields (over 1,000) and
    sees each refused unless the schema marks it optional.
- *Stricter than the pin, on purpose.* An unknown field in a blend record is refused (the pin
  ignores it). An integer in a float field is refused (the pin's serde takes it). An `f32` field
  must be exactly an `f32` (serde `as f32` rounds). All three are spellings solidcore's writer
  never produces.
  - Against: a hand-made file the pin opens is refused here, as with IS1a's canonical reading.
    Adversarial check: the real body and every sample round-trip, so nothing the writer
    produces is refused.
- *Optional means absent or null.* The pin's `Option` fields read as absent when missing or
  null (the writer writes null, or skips: `nurbs`, `revolution`, blend `chamfer`, and
  `tube_start` of 0). Two fields have a documented default: `tube_start` (0) and a chamfer's
  `kind` (offsets), as in the pin's `serde(default)`. Required fields the pin writes as null
  (`preserve_boundaries` is a bool, so required) stay required.
- *Metadata rules live in `Saved::check`, topology rules in IS2.* `check` reads counts and
  ranges only (the pin's `native::check` minus `Brep::validate`): one face source per face,
  one history entry per face and per edge, history and paint faces among the body's, operands
  at most 1,000,000, colour and opacity channels in 0 to 1, size not negative. `from_value`
  runs it, so a record that maps already agrees with its body's counts.
  - For: the 10 `native.rs` rows (runtime size, face sources, colour, paint, counts) carry
    record-level halves that need these rules, and they need no geometry.
  - Against: `Brep::validate` (index and topology checks, knot and degree checks, canonical
    order) and `BlendDefinition::validate` are not here. They check meaning; IS2 builds with
    checked constructors that must refuse the same cases, and the pin's `brep/tests.rs` cases
    (structural refusals) are IS2's truths.
- *Reading order.* Fields are read in schema order (solid, metadata, runtime) and the first
  unreadable field is reported; the rules of `check` run after all of them read. So an
  unreadable field is reported before a broken rule (`existing_errors_precede_nonfinite_metadata`).
- *`Part` has no tree.* `Part` is a result the kernel computes (`Brep::part`, `canonical`); a
  body file does not store one, so there is nothing to map. The record carries the plain
  `Part` struct and the one part type with a wire form, `RegionContact`/`Contact`. Cutting a
  part is IS2 or later.
- *`Plane` and `Frame` are one type.* The metadata's sketch plane and the geometry's frame have
  the same three fields; one `Frame`.
- *Floats.* The reader refuses NaN, infinity and |x| > 1e12 again at record level, so a tree
  built by hand obeys what a decoded one does.
- *Nesting.* `MAX_NEST` (64) bounds the mapping's recursion (a curve's surfaces, a
  revolution's profile, a blend's supports, a shell's source), above the file's own cap of 48,
  so a decoded file never meets it and a hand-built tree cannot overflow the stack. The pin's
  own limits (geometry depth 16, blends nested 3) are structural checks left to IS2.
- *`Brep.version` is not a field.* It is checked equal to 4 (`Version`, Unsupported) and
  dropped, as is `metadata.version` (1).

**The ten `native.rs` rows, record level** (value level is in IS1a's table):

| inventory row | test (`tests/record.rs`) |
|---|---|
| `a_file_is_its_record_number_for_number` | `a_record_is_itself_number_for_number`, `the_real_body_maps_and_writes_back_to_its_tree` |
| `existing_errors_precede_nonfinite_metadata` | `the_body_is_refused_before_the_metadata` |
| `finite_writer_limits_and_empty_metadata` | `empty_metadata_and_empty_lists_map` |
| `malformed_files_are_refused_and_never_panic` | `record_fuzz.rs` (below) |
| `metadata_that_disagrees_with_its_record_is_refused` | `metadata_that_disagrees_with_its_body_is_refused` |
| `nonfinite_boundary_is_refused`, `nonfinite_metadata_fields_are_refused` | `nonfinite_metadata_is_refused_at_its_field` |
| `runtime_size_negative_file_refused` | `a_negative_size_is_refused` |
| `runtime_size_valid_bits_and_bytes_roundtrip` | `a_size_keeps_its_bits_through_a_file` |
| `source_variants_and_finite_bytes` | `every_face_source_round_trips_and_refuses_a_nan` |

**Tests.** 28 new (49 in the crate):

- 21 in `tests/record.rs`:
  - the real body maps and writes back to its tree bit for bit (16 faces, history of 16 faces
    and every edge, face sources one per face);
  - a sample body with every variant of every enum (13 surfaces, 7 curves, both pcurves, 3 shell
    kinds, both loops, 11 face sources including a nested planar shell, 5 segments, every
    history origin, a procedural blend nested one deep and an exact round) round-trips through
    the tree and through file bytes;
  - each part maps alone;
  - missing, unknown, wrong-type, wrong-length, out-of-range, unknown-variant, version, nesting
    and non-finite refusals, each at the exact path;
  - optional fields and the two defaults;
  - the 10 rows.
- 7 in `tests/record_fuzz.rs` (proptests of 256 to 2,048 cases each):
  - one and two edits of a valid tree (remove, replace by another kind, add an unknown field,
    cut an array, double an item) and arbitrary trees in the schema's vocabulary: never a
    panic, and a refusal's path always leads to a field in the tree;
  - a mapped tree is the one tree of its record (write it back and it maps equal);
  - the file's bytes and the tree it holds are refused alike;
  - the real file's bytes with flips and cuts;
  - the every-field-removed sweep (over 1,000 removals, over half refused, the rest optional
    fields or array items).

The tests carry their own writer (`tests/common/record_writer.rs`, a record to a tree, spelled as
the pin's writer spells it); the library has none (R23).

**Work counts.** No existing code path changed (IS1a's reader untouched; `lib.rs` re-exports
only). New: mapping the real body (88,108 bytes, 9,343 values) takes about 116 µs, against 254 µs
to decode it, in this repo's optimised test profile with a throwaway timer that is not
committed: about 12 ns per value. One pass, no backtracking; each field is a binary search in an
object of at most 10 keys and the unknown-key scan is a linear check against the known list.
Nothing on the error path costs the success path anything.

**Bugs found.** None in the pin. Noted: the pin's blend records do not deny unknown fields and
its serde reader takes integers for floats and rounds `f32` (departures above).

**Checks.** `cargo fmt` clean; `cargo clippy -p scx-import-sc --all-targets -- -D warnings`
clean; `cargo nextest run -p scx-import-sc`: 49 passed; `xtask layers`: 36 crates in order;
`xtask lint`: passed (headers 1198 files). Difftest not run (no compared code changed); wasm check not
run (scx-num, scx-algo and scx-nurbs untouched).

**Sources.** The pin's `solidcore-record` (`brep.rs`, `brep/topology.rs`, `brep/curve2.rs`,
`brep/blend.rs`, `brep/envelope.rs`, `brep/history.rs`, `brep/part.rs`, `native.rs`) for the
schema, the optional fields and the checks; serde's published enum representations (external
and internal tagging) for the two spellings; scx-record's and IS1a's error shapes. No other
kernel stores this record, so no alternative reader design was available to compare; the
choices above are judged on the real file and the truths.

**Open.**

- IS2: `Brep::validate`'s structural checks (indices, loops, canonical order, knots, degrees,
  pcurve intervals) and the blend records' `validate` (degrees, counts, nesting to 3) as checked
  constructors; the pin's `brep/tests.rs` refusals are their truths.
- IS3: the `scx-record` edge, the re-saved truth.
- `Saved::check` has no difftest against the pin's `native::check`; the pin builds a `Saved`
  with serde, so a comparison needs a pin build (as IS1a's optional `t_native`).
- `FaceSource::BoxFace::axis` is kept as written (0 to 2 expected); the pin's checks do not
  range it, so neither does the mapping.

## 13. FE1 as built (11-30)

Branch `fe1`. New crate `scx-features` (layers.txt after `scx-step`; edges to scx-brep, scx-check,
scx-record and scx-num; scx-testkit as a dev-dependency). It holds the frame every feature shares
and no feature yet (FE2 onward add them). It computes no geometry (R18).

**Built.**

- `Featured<C = Cause> { body: Proved, changes: Changes, report: Report<C> }`, non-exhaustive.
  `exit(feature, Done<C>, &Cx, Contacts) -> Result<Featured<C>, FeatureError<E>>` is the only
  way to build one: it runs `scx_check::contract` and fails as `FeatureError::Contract` at the
  feature's `Stage::Contract`. `contacts` is a parameter, not a default: the feature says
  whether a body meeting itself along an edge may pass. `roles: Option<Roles>` from 86 §3.6 is
  not there: `Roles` belongs to scx-fates (FA1, built at the same time), and the struct is
  non-exhaustive so the field is added when FA2 lands.
- `FeatureError<C = Cause>`: `Op { step, cause: C }`, `Contract { step, cause: ContractError }`,
  `Params { step, cause: ParamError }`; every variant names its `StepName { feature: Feature,
  stage: Stage }`. `kind()`, `name()` and `Display` read from the cause, never stored. `Caused`
  (kind + name) is the one-method trait a feature's own cause enum implements; `Cause { kind,
  name }` is the plain-data default for a feature with no enum.
- `Feature` (nine variants, a `scx_record::Tag`, stable codes 0-8) and `Stage` (params, make,
  imprint, select, boolean, contract), both non-exhaustive.
- Parameters as canonical records (R24): `trait Params: Record { const FEATURE: Feature }` and
  `Canonical`: `Canonical::of(&p)` writes `SCXF` header, the feature's tag, then the record
  through the binary `Writer`; `Canonical::decode::<P>(bytes)` reads exactly one record of `P`
  and refuses trailing bytes, another feature's record, a bad header or tag; `Canonical` is
  `Eq + Ord + Hash`, so RB6's memo can key on it. No memo and no hash is built here (84 RB6
  adds `Memo` and `memoized` in this crate; no feature signature changes).

**Decisions (proposed coordinator rulings).**

1. *Generic cause `FeatureError<C>` over a plain `Cause` struct only.* For: each feature maps the
   operations it calls (boolean, make, imprint) to its own typed enum, so callers match on
   causes (typed-errors goal); no crate here needs the union of every op's error. Against: a
   result type per feature; a boxed `dyn Error` or the plain `Cause` would give one type.
   Adversarial check: the plain `Cause` is kept as the default `C`, so a feature that wants
   one type loses nothing, and `Contract` and `Params` are uniform. Accepted.
2. *The step on every variant, including `Contract`.* For: "errors as data carrying the step"
   (86 §8) with one accessor `step()`; the plan's sketch had it on `Op` only. Against: the
   contract's stage is implied. It costs 2 words and lets a caller log one shape. Accepted.
3. *Stage as an enum beside the feature, not a free `&'static str`.* For: comparable, orderable,
   matchable, no stringly typing. Against: a new stage is a crate change (the enum is
   non-exhaustive, so not a breaking one). Accepted.
4. *The parameters' one spelling is the record's own.* For: the format is already canonical and
   bit-exact (63 §7). Against: `0.0` and `-0.0` are two keys, and `put` of a NaN is refused.
   The first is a missed reuse and never a wrong one; the second is the right refusal (63 D1).
   Accepted; a feature that wants the zeros joined normalises in its own `put`.
5. *`contacts` is passed to `exit`.* For: no hidden default for an edge of more than two fins
   (a pattern of touching instances needs `Radial`). Against: one more argument. Accepted.
6. *Magic `SCXF`, a new top-level record in this crate* (the header is scx-record's `header`,
   version 1). Decoding uses the shared version rule, so a later layout is a new arm.

**Sources.** 86 §1.2 (R18-R24), §3.6; 84 RB1 ruling 4 (the key); the pin's `O/stop.rs` and
`O/shaft_spline.rs` for what the features return (a body, never a record of why); scx-check's
`contract` and scx-record's wire primitives. No other kernel's feature API was read: this
step is the calling frame, and OCCT/Parasolid feature trees are history-document designs (R23
puts them in the application).

**Truths and tests** (`crates/scx-features/tests/frame.rs`, 12 tests). Equal parameters give
equal bytes and each changed field (one ulp included), another feature or `-0.0` gives other bytes;
the bytes are exactly header, tag, fields; decode then encode returns the same bytes; every
prefix of a record and a one-byte extension are refused (kind `Refused`); a wrong feature, a bad
magic byte and an unknown tag are refused; NaN and both infinities are refused on write; the
`Feature` tag maps agree both ways with nine distinct words. `exit` passes five testkit bodies
(block, prism, holed block, cavity, cylinder) through with `same_content`, the changes and the
report's work unchanged and twice-equal; a quad sheet is refused as `Breach::FaceNotBounding`
at `pattern (contract)`; two blocks sharing a corner pass `Contacts::Refused` and are refused
by `Contacts::Manifold` as `VertexNotManifold { pieces: 2 }`; error kind, name and `Display`
come from each variant's cause, and a custom cause enum plugs in through `Caused`.

**Work.** No existing code path changes (a new crate and two manifest lines): added work to
existing paths is none. New cost: `exit` is one `contract` call, whose cost is scx-check's
(72 §7); the feature owns the `Done` it hands over and nothing is cloned beyond the contract's
own `Brep` clone, which shares every table. `Canonical::of` is one pass over the fields into
a `Vec`: 28 bytes for a four-field record, so a memo's miss costs one small allocation before
RB6's hash.

**Checks.** `cargo fmt --check -p scx-features` clean; `cargo clippy -p scx-features
--all-targets -- -D warnings` clean; `cargo nextest run -p scx-features`: 12 passed;
`cargo run -q -p xtask -- lint`: passed; `layers`: 36 crates in order; `headers`: 1183 files.
No scx-num, scx-algo or scx-nurbs change, so no wasm run; no compared code, so no difftest.

**Open.** `Featured.roles` (waits for FA1/FA2's `Roles`). `Report<C>` carries the operation's
`Skipped` items with the feature's own cause; whether a feature's report should also name its
steps' work separately is for FE2's first real use. A numbers-as-text spelling of `Canonical`
(for logs) is not built: the `TextWriter` is there if a caller asks.

## FE5a as built (11-30)

**Ruling (proposed).** The wrap/emboss geometry core lives in `scx-surface`'s volume map, which
already holds the wrap as `VolumeMap::Bend` (neutral radius `d` = the cylinder's radius). The
bend takes `(u, v, w)` to `(u cos(v/d), u sin(v/d), w)`, so the plane `u = r` is the footprint
and `u = rr` the cap, exactly as the application's wrap places them. The tool body is
`scx-make` extrude of the profile (in the plane `u = r`, from `r` to `rr`), then `scx-deform`
by the bend (DF1/DF2), then `scx-boolean`. `scx-features` composes those three and computes no
geometry (R18).

**For.** The map, its domain checks (`|v| <= pi d`, `u > 0`), its exact surface and curve rules
and the certified fit path (VM2, FT3, DF2) already exist; a second home would copy them. Deform
already turns a body and its records through a map, so the emboss body inherits fates and pcurve
handling. One new function covers the only missing exact rule.

**Against.** 86 §9 recommended `scx-make` (it makes faces from curves); the bend is less
discoverable there for a reader looking for "emboss". A deformed prism keeps the prism's
topology, so a profile that needs splitting at the seam is refused rather than split.

**Adversarial check.** (1) "Lines and helices exact" is not fully met for edges: no
`scx_curve::Curve` kind is a helix (a helix is not rational, Piegl-Tiller), and STEP is not known to have
a helix curve entity (not checked against the standard), so an edge's 3-D curve stays a certified fit until a helix kind exists;
the value, the cylinder and the pcurve are exact. Answer: the fit is checked against the exact
closed form and carries its bound; a `Curve::Helix` kind is listed as open below. (2) The side
wall of a slanted segment is a helicoid, with no exact surface rule: certified (PK3a screw or a
fit). (3) The application's tangent-plane chain bends successive planes about different axes,
which one bend cannot express: open (a piecewise map). (4) A wrap past half a turn each way
from the frame's centre is refused (`OutsideDomain`), as the application refuses it; the frame
is centred on the profile.

**Not chosen.** `scx-make` (duplicates the map and fit path); `scx-local` (local ops edit faces
in place, emboss builds a body); a `Curve::Helix` kind now (touches every `Curve` match across the
workspace and the record format, with no STEP entity; open).

**API (built).** `scx_surface::Bend::helix_image(&self, line: &Line, over: Extent1d, sense:
Sense) -> Result<Option<HelixImage>, CurveNot>`; `HelixImage { cylinder, uv: AngleLine2, over,
param: CurveParam }` with `curve() -> CurveOnSurface`, `at_source(s)`, `pitch()`. A line
`(u0, v0 + a s, w0 + b s)` maps to the helix of radius `u0`, angle `(v0 + a s)/d`, pitch
`2 pi d b/a`; `uv` is exactly the pcurve on the cylinder `VolumeMap::image` gives the plane
`u = u0` (same frame and sense). `None` for lines with a radial part and for axial or round
lines (their rules are line and circle); `MeetsAxis` for `u0 <= 0`, `OutsideDomain` past
`|v| = pi d`, `BadSpan` for a span not finite. Files: `crates/scx-surface/src/volume_map/curve/helix.rs`
and its `helix/tests.rs`.

**Exactness under the wrap.**

| source | image | how |
| --- | --- | --- |
| line along the axis | line | exact (existing rule) |
| line round the axis (along v) | circle | exact (existing rule) |
| radial line (along u) | line | exact (existing rule) |
| slanted line in a plane `u = u0` | helix | exact value and pcurve (`helix_image`); 3-D edge FT3 fit, bound recorded |
| arc, spline | free curve | certified fit (DF2) |
| footprint and cap planes `u = r`, `u = rr` | cylinders | exact (existing rule) |
| walls of axial and round segments | planes | exact (existing rule) |
| wall of a slanted segment | helicoid | certified (PK3a screw or fit), FE5b |
| wall of an arc | free surface | certified fit, FE5b |

**Tests (5, closed forms only).** The helix against `(u0 cos th, u0 sin th, w0 + b s)` and
against the bend of every point for five lines (on, above and below the neutral layer, steep,
shallow, non-unit velocity) on a skew frame; the pitch, the rise over `2 pi`, the speed
`sqrt((u0 a/d)^2 + b^2)` and the kept length at `u0 = d`; the reversed cylinder holds the same
points and the bend's image of the plane `u = u0` is the helix's own cylinder; the refusals by
name; the existing fit at `1e-6` stays within its bound of the exact helix at 401 points.

**Measurements (release, throwaway test, not committed).** `helix_image` 109 ns. The existing
fit of the same helix over a span of 6: 0.37 ms at `1e-3` (2 spans), 14.2 ms at `1e-6` (16
spans). Added work on existing paths: none (a new function, no caller changed).

**Checks.** fmt clean; `cargo clippy -p scx-surface --all-targets -- -D warnings` clean;
nextest of the helix and volume map tests 43/43 passed; `xtask lint`: "lint: passed". Difftest
not run (no compared path changed); wasm not needed (not scx-num, scx-algo or scx-nurbs).

**FE5b settled.** Split into FE5b (core: exact helix pcurves in deform, 3-D edge fitted from the
closed form, certified helicoid and arc walls, geometry truths for the 18 rows) and FE5c
(features: `emboss`/`wrap` composing extrude, deform, Boolean; partial walls; the tangent
chain). §8 updated.

**Sources.** The pin (no emboss; the volume map and deform are scx's own); the application's
emboss source (MIT/Apache, reference only: it also keeps axial and round lines exact and fits
oblique lines and curves with cubic Hermite B-splines inside a quarter of tolerance); scx's
rulings VM2, DF1, DF2, PK3a, FT3; research 63 §4.11 (`AngleLine2`) and 77; Piegl-Tiller (no
rational helix); ISO 10303-42 (no helix curve entity known; not checked against the text).

**Open.** A `Curve::Helix` edge kind (core owner; record format and STEP export); the piecewise
map for the tangent-plane chain (FE5c); whether radial emboss needs more than the bend.

## FE5b as built (11-30)

**Built (core half of the coordinator's row; FE5c, the `scx-features` composition, is Open).**
`scx_deform::deform` under `VolumeMap::Bend` now wraps an emboss tool body (a prism of a profile
in the plane `u = r`, extruded to `u = rr`) with slanted and curved profiles. Before, any slanted
segment was refused (`Unsupported::Surface`: its helicoid wall had no exact image). One file
changed in the core (`crates/scx-deform/src/lib.rs`), one test file added
(`crates/scx-deform/tests/wrap.rs`).

- **Helix edges.** A line under a bend is asked `Bend::helix_image` first. If it is a slanted
  line in a plane `u = u0`, the 3-D edge is the FT3 fit of the map along the source line run at
  the helix angle `tau = k s + c` (`k = |a/d| > 0`), with its bound recorded. The edge's
  parameter is therefore `tau`, an increasing affine function of the source parameter.
- **Exact pcurves on the footprint and the cap.** On the cylinder its plane maps to, a helix
  edge's pcurve is the exact `AngleLine2` of `helix_image`, at `tau` and moved by whole turns
  onto the loop's place. FT5's spline fallback is skipped there. The face cylinder and the
  helix's cylinder must have the same frame and sense, and radii within `1e-12` relative (the
  same plane's `u0` found from two origins). The radius gap is added to the use's bound, so the
  recorded bound is the fit bound plus that gap.
- **Helicoid and arc walls.** A face whose surface has no exact rule (`NotExact::NoRule`) gets
  PK4's in-volume kind (`VolumeMap::image_over` over `Face::uv_box`, at the doc's aim, under the
  op budget and stop). It is exact by definition in the source uv, with a certified net. This
  rewrite is called `Rewrite::Carried`. Its uses keep the source pcurves, reparametrised to each
  edge's new parameter (`Line2` and NURBS exactly by `t -> k t + c`; any other kind is refused
  by name, `DeformUnsupported::Carry { face, edge }`). Its bounds are widened by each fitted
  edge's fit bound.
- **Image records survive the write.** The edge write keeps the images (shape moved out, not
  the whole record), so the pcurve pass can read each helix.
- **Seam case.** A wrap reaching past `|v| = pi d` is refused as before (`OutsideDomain`).

**Decisions (proposed for ruling).**

1. *Fit helix edges at the helix angle, not at the source parameter.*
   - For: the exact `AngleLine2` is then the pcurve at the edge's own parameter, so the
     footprint and cap carry the closed form instead of FT5's spline. The face sign then reads
     an exact line, which is what made the inward half-disc decide; FT5's two splines left it
     undecided.
   - Against: the edge's parameter changes from the source's (an affine change, kept
     increasing). A caller that matched old and new parameters by value must use `k, c`.
   - Adversarial: "the fit is now in a different parameter, so its bound means something
     else". No: the bound is a distance, `|C(tau) - exact(tau)|`. The test checks it against the
     closed-form helix at 65 points per edge, at four depths.
2. *Certify no-rule walls as PK4 in-volume faces rather than fit a helicoid (PK3a screw) or a
   spline surface.*
   - For: it exists and is certified. It is exact by definition, needs no new surface kind, and
     needs no surface fit or tolerance choice. The source pcurves stay valid (`Uv::Same`). It
     covers both the helicoid and the arc wall (the bend of a cylinder whose axis runs along
     `u`).
   - Against: downstream operations on a procedural face are slower and some are undecided
     (see Open). The change applies under every map, not only the bend: a twist's no-rule face
     is now certified instead of refused.
   - Adversarial: "a certified net over `uv_box` may cover more than the face". The box
     encloses the region (it is `Face::uv_box`, an enclosure), and `image_over` refuses past the
     domain before any net is built. The edges are checked first, so `OutsideDomain` still names
     the edge.
   - Not chosen: a PK3a screw kind for the helicoid (exact, but a new `Surface` kind across the
     workspace, and no arc-wall answer); an FT fit of the wall (a second tolerance on top of the
     edge fits).
3. *Carry an in-volume face's pcurves by the affine reparam; do not switch existing exact
   faces to carrying.*
   - For: exact for the kinds the extrude makes (lines and NURBS). Existing exact faces keep
     their path, so no added work and no change of result there.
   - Against: a pcurve kind other than `Line2` or NURBS on such a face is refused (`Carry`),
     not converted.
   - Adversarial: such faces arise only from no-rule surfaces, whose builders write lines,
     arcs-as-NURBS or splines. An arc `Curve2` would be refused by name. No current maker does
     that on a plane wall, but it is listed as Open.
4. *Radii compared within `1e-12` relative, not bit-equal.*
   - For: bit equality failed on the inward tool (the cap plane's origin is `o + z*10`, the
     helix's `u0` is from the line's origin), which sent the use to FT5 and an undecided face.
   - Against: a tolerance in a certified path.
   - Adversarial: the gap is added to the recorded bound, so nothing is claimed beyond what
     holds.

**Sources.**
- The application's emboss source (MIT/Apache, reference only): it fits oblique edges and walls
  with cubic Hermite splines. We keep the walls exact by definition instead.
- scx's own rulings: VM2 (volume map fits), PK4 (in-volume kind), FT3/FT5 (curve and pcurve
  fits), DF1/DF2 (deform), research 63 §4.11 (`AngleLine2`).
- Piegl-Tiller (a helix is not rational, so no exact NURBS edge).
- The pin has no emboss; it served for nothing beyond the inventory names.

**Work counts (release, a throwaway timing test, not committed; 300 runs each; the main box at
load about 20, so timings are noisy).**

| case | before | after |
| --- | --- | --- |
| bent block (12 axis lines) | 45.6 us | 49.8 us |
| bent wedge (12 lines, slanted in `v = const`) | 42.9 us | 41.2 us |
| rectangle emboss tool (exact) | 41.7 us | 35.4 us |
| slanted emboss tool | refused (1.5 us) | 1.14 ms (4 helix fits, 2 in-volume walls) |

Added work on existing paths: one `helix_image` call per line edge under a bend (109 ns each,
FE5a; it exits early for lines not in a plane `u = const` or not slanted), so 12 calls, about
1.3 us, on the block and the wedge. That is within the noise above. Twist and unbend do no new
work. No other existing path changed: a solid with a slanted line in a plane `u = u0` always
also had a no-rule face, so it was refused before.

**Tests (`crates/scx-deform/tests/wrap.rs`, 6; skew frame; closed forms only).**
- Volume = area · `|rr^2 - r^2| / 2r` to `1e-9` relative for four profiles (slanted
  parallelogram, rectangle, circle, half disc on a slanted chord) at four depths. The depths
  cover raised and sunk tools on a wall of radius 10, and the bore-style inward case at radius
  8. A holed profile (parallelogram less a circle, `15 - pi`) is tested at the same depths.
- Every slanted edge is within its recorded accuracy (at most `1e-3`) of the closed-form helix
  `(u cos(v/d), u sin(v/d), w)` at 65 points. Each of its uses evaluates to the exact helix to
  `1e-9` and lies within its recorded bound of the edge. The footprint and cap uses are
  `Curve2::AngleLine`, one per edge.
- A helicoid wall equals the bend of its source wall at 81 uv points (to `1e-12`).
- A profile past half a turn is refused `OutsideDomain`.
- Two runs give the same edges and exact faces by content, and the same wall points to the bit.
  Procedural surfaces compare by address in `content`, so the walls are compared by points.
- The contract holds on every result.
- Inventory rows whose geometry truth is now held:
  - `curved_and_slanted_profiles_wrap_to_the_analytic_volume` (the tool body);
  - `exact_wrapped_rectangle_is_connected_and_has_radial_depth`;
  - `wrapped_curves_are_checked_as_curves_not_chords`;
  - `a_bore_is_embossed_and_debossed_to_exact_geometry` (the tool);
  - `wrapped_holes_and_concave_profiles_preserve_material_on_rotated_axes` (holes; concave
    not yet).
- The other 13 need the Boolean, wall selection, projection, the seam split or the tangent
  chain (FE5c).

**Bug found and fixed.** The inward tool's footprint missed the exact pcurve, because the two
cylinders were compared bit-equal. It fell back to FT5, and the face's region sign was
undecided (contract `Undecided`). Fixed by decision 4.

**Merge fix-up.** FE1's `scx_features::exit` took `&Cx`, but main's `contract` now takes
`&mut Cx`, so the fe1 + main merge did not compile. `exit` now takes `&mut Cx`, and its one
test call is changed to match.

**Checks.**
- `cargo fmt --all --check` clean.
- `cargo clippy -p scx-deform --all-targets -- -D warnings` clean.
- `cargo clippy -p scx-features --all-targets -- -D warnings` clean.
- nextest scx-deform: 25 passed. nextest scx-features: 12 passed.
- `xtask lint`: "lint: passed".
- Difftest not run: scx-deform is not compared, and scx-surface is unchanged.
- wasm not needed.

**Open.**
- FE5c: `emboss`/`wrap` in `scx-features` (extrude, deform, Boolean, partial walls, the
  tangent chain as a piecewise map).
- Whether the Boolean and mass take in-volume faces at speed: volume did here, in tests up to
  about 4 s in debug for 16 cases.
- Exact faces with affine-reparametrised edges (`Uv::Same` surfaces next to a helix): carry
  instead of re-projecting.
- Carrying arc and other `Curve2` kinds.
- A `Curve::Helix` edge kind (from FE5a).
- FT5's spline pair leaving a half-disc footprint undecided (seen before the fix; a pcurve-fit
  matter for 77).
