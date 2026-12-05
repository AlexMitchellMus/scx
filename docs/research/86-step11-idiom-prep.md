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
| CD0 | cadir | The dependency study (§9 Q2). Studied 11-30: neutral std-only `Model` in scx, converter in the application, no new group ("CD0 study"); owner ruling | S | — | — | Opus |
| CD1 | cadir + step | Create the crate with the `Model` types (plain data, string ids, carriers by kind, `Other`); the shared finishing step (§9 Q7) | M | CD0 | cadir → brep, stitch; per Q7 | Opus |
| CD2 | cadir | The reader from `Model`, one pass per region (R22), no snapping; hostile-input caps; the converter copy counted against the pin's `read_bodies` | L | CD1 | — | Opus |
| CD3 | cadir | The writer into `Model` with certified NURBS bounds (§9 Q5) | M | CD2 | — | Sonnet |
| CD4 | cadir | Port the 61 tests as truths over hand-built `Model`s (one ~100-row slice); cadmpeg-behaviour tests named and moved to the application | M | CD2, CD3 | — | Sonnet |
| IS1a | import-sc | Create the crate. Pin-free decoder of `SCBREP05`'s bounded tagged value tree, caps before allocation, typed errors, proptest fuzzing; 10 `native.rs` rows | S | — | import-sc → record | Opus |
| IS1b | import-sc | The schema-4 body record (regions, topology, curves, pcurves, blend and part) mapped by hand from the value tree to plain data; metadata as data | M | IS1a | — | Sonnet |
| IS2 | import-sc | Records to scx geometry by checked constructors, curves (TP-curve-c rows) and stored definitions where present (§9 Q13) | M | IS1b | import-sc → brep, surface, curve | Sonnet |
| IS3 | import-sc | `open` with `Trust`, `RecordIndex`, heal through stitch with raises and `Changes`; opening work per body against the pin's `to_kernel`; 10 corpus rows | M | IS2 | import-sc → stitch | Opus |
| IS4 | difftest | Re-base the difftest's pin-record converter on scx-import-sc's decoder (its pin side stays) | S | IS3 | — | Sonnet |
| ST11 | all | Step gate, two halves. scx: every 01 §1.3 row listed with home and test status (not-ported rows with reasons, the 2 tess rows included); every corpus body opened by IS3 with structure checks passing and opening work recorded. Application: its own rebuild of the design corpus on solidcorex, reported back | M | all above | — | Sonnet |
| ST11a | all | First pass of the scx half of ST11, started early: every 01 §1.3 row with its home crate, public entry point and the test that covers it, or the reason it is not ported; gaps become plan rows. Re-run at the step gate | M | — | — | — | Sonnet |
| IN1 | planar | The `geom` leftovers (SmGrid, paper_gaps, SmTools, SmRelation, plane_departures): per item, needed by an app-corpus caller (build it; paper_gaps in scx-planar per 01) or replaced (record by what) | S | ST11a | — | — | Sonnet |
| IN2 | record | Confirm `scx_import_sc::record::validate` covers the pin's `record_check` and that labels are carried; a row in scx-record if not | S | ST11a | — | — | Sonnet |
| IN3 | planar | Curve-on-surface and projection family (tangent_field, geodesic_offset, curve_plane, iso and projected `AnyCurve` arms, conic/spline projection): list app-corpus callers, build those, record the rest as replaced | M | ST11a | — | — | Sonnet |
| IN4 | bodyq | Body-query reads (topology_solver, ShellRayWorld, VertexSector, vertex corner, curve onto body, views, point_identity): each covered by rays, near, on or `scx_hlr::project`, or built | S | ST11a | — | — | Sonnet |
| IN5 | bodyq | `face_props`: replaced by `scx_bodyq::reads` or cell reads, or built | S | ST11a | — | — | Sonnet |
| IN6 | sketch | Decision only: `find_profiles` on the Boolean arrangement (79 SK3d) replaces `cell_grid`, or name what cell_grid still does | S | ST11a | — | — | — |
| IN7 | docs | Correct 01 §1.3 homes ST11a found wrong (gordon, n_sided, network live in `scx-make::patch`) | S | ST11a | — | — | Sonnet |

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
  - 12-05 (PF1201, coordinator ruling): `Trust::Heal` gains one exact, reported repair. A closed
    shell the checks find inside out (`Orientation(Inward)`) is reversed in place: each of its
    faces has its two sides swapped, no geometry moves, every id stays, and a `ShellReversed`
    warning names the shell. A shell found inward again is refused, and `Trust::Exact` still
    refuses it. Found on the Platte record's four voids, which the pin counts as material
    (docs/12 `inside-out-void-shells-counted-as-material`). In the same slice, a record pcurve
    proved past its edge's reach while the face is written (`PcurveWriteError::PastReach` on
    a given) takes the measured gap as its use's bound under `Heal`, as a pcurve off its edge
    does at finish (rule 3 of the IS3 section).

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
| 11-30 | Proposed 11-30, for owner review (settled by CD0) | **CADIR through a neutral model in scx**, the converter from `cadmpeg-ir` in the application; no new `layers.txt` group (CD0 study) | R20. Against: duplicated types | 86 §6, CD0 study |

## 12. What this note did not do

- It did not build or run anything, or count work; the counts are line and pattern counts.
- It did not plan `scx-rebuild` (85) or RB6 itself (84).
- It did not read the application beyond the files 01 and the inventory name.
- It moves the two offset-ribbon inventory rows to 80's OF rows without editing 81-data.

## FR1 as built (11-30)

**Built.** New crate `scx-frames` (layer edge frames → make; `layers.txt` after `scx-step`;
deps scx-brep, scx-make, scx-num, scx-planar; std only, R20). It has:

- `order(&[Piece], Resolution) -> Result<Path, FramesError>`, the pin's `orient` as a function
  to scx-make's ordered `Path`. It keeps the order the user picked and reverses pieces by the
  pin's nearest-end rule. `reversed(&Piece)`: a line swaps its ends; an arc or helix runs from
  its end about the reversed axis, and a helix keeps its rise.
- `Axes::square_to(UnitVec3, Turn) -> Axes`: `y` nearest `+Z`, `x = y × t`, then the turn.
- `Member::new(path, section, Turn, Ends<End>)` is the only constructor. It checks the path
  once: no corner (`NotTangent{index, angle}`, by scx-make's G1 rule) and not closed.
- `End { Square, Plane(Cut), Mitre { other } }`. `Member::end_planes()` gives typed end
  planes, each normal along travel. `Member::end_frames()` gives the start axes and the end
  frame carried by the path's rotation-minimising frame.
- `member(&Member, &Cx) -> Result<Framed, FramesError>`, where `Framed { done: Done<NoItems>,
  faces: SweepFaces }`. It is scx-make's plain sweep with the start end frame, returned as
  `Done` (R19). The caller runs the contract.
- `FramesError` is one typed cause, with `kind()` and `name()`.

**Decisions** (each For / Against; the adversarial check is in the Against):

1. *Bend clearance is the sweep's `Refusal::TightArc`*, not a second check.
   - For: one rule, exact against the section's real extent, so it cannot disagree with the
     body that gets built.
   - Against: there is no pre-check without a sweep. Answered: `TightArc` is refused before
     any geometry is built.
2. *Axes are total on a `UnitVec3`, and the turn is validated in `Turn::radians`*, instead of
   §4.5's "Result with Degenerate". A unit tangent always has axes.
   - For: the only degenerate inputs were a zero tangent or a NaN turn, and both are now
     unrepresentable.
   - Against: a fallback branch inside is unreachable. It is documented as such.
3. *`VERTICAL_SINE = 1e-6` stays as a convention switch*, not a tolerance.
   - Under the switch, `x` is world X projected square to the tangent. The pin uses raw X,
     which is not quite square.
   - Against: "nearest up = +Z" is an application convention (R23?). Answered: it is the
     member's documented default orientation, and `Turn` overrides it. It goes to Open.
4. *The anchor offset is not ported.* The section is drawn with the path through its origin,
   because `Region` has no translate.
   - Against: callers must offset their own section. That is cheap at the call site.
5. *`Done` carries `Changes::default()` for a new body*, as for other makers (72 S6).
   `Changes` cannot be built outside scx-brep.
6. *Cut and mitre ends are only validated here* (`CutAlong`, `MitreFolds`). `member` returns
   `Unsupported::CutEnd` until FR2's Boolean.
   - Against: a half-supported enum. Answered: the planes are FR2's input and are tested now
     against closed forms.
7. *`End::Plane` takes a local `Cut`* (point and unit normal), avoiding a frames → surface
   edge. `Mitre` takes the mate's direction away from the joint. The bisector normal is
   `unit(t + other)` at the end and `unit(t - other)` at the start.
8. *`member` returns `Framed` rather than a bare `Done`.* FR2 cuts the caps by role, so it
   needs the `SweepFaces`.

**Work** (throwaway timer, square section, line + quarter bend + line, mean of 300,
optimized build): `Path::new` 245 ns; `order` 930 ns (one 1-piece path per pick plus the final
path); `Member::new` 240-270 ns; `sweep` alone 70.2-72.4 µs; `member` 71.5-75.0 µs, a
difference of about 1-3 µs (2-4 %). No existing path changed, so nothing added work elsewhere.
`member` charges `pieces × section segments + 2` units before sweeping.

**Tests** (`crates/scx-frames/tests/member.rs`, 8, all truths in closed form):

- The inventory row's port (the pin's `a_pieces_data_makes_it_again_and_other_data_is_refused`):
  back-to-front picks are reversed; the path rebuilds from its own pieces and `order` is
  idempotent; a moved piece is a `Gap`; a turned one is `NotTangent{1, π/2}`.
- Pick order is kept; closed paths and empty picks are refused.
- `reversed`, for a line, an arc and a helix: the same points and opposite tangents along it,
  and twice gives the piece back.
- Axes are orthonormal with `x × y = t`; `y = Z` for a horizontal tangent; `y` is nearest up
  for a leaning one; the turn is cos/sin; vertical gives `x = X`; under the switch the axes are
  still square; a NaN or infinite turn is refused.
- End frames: straight is a translation; a quarter bend about `+y` is the closed-form rotation;
  the pin's compound path matches the rotations composed by hand.
- End planes: square; a caller's plane flipped along travel; a right-angle mitre with normal
  `(1,1,0)/√2`; a mate running on gives the square plane; `CutAlong`; `MitreFolds` at both ends.
- Volume: straight and turned is `A·L`; a bent rectangle and a bent tube are `A·(l + rπ/2 + l2)`
  (Pappus), at 1e-9 relative, each through `scx_check::contract`.
- Refusals: `TightArc{piece: 1}`, `CutEnd`, `Exhausted` at budget 13 (work exactly 14),
  `NotTangent`.

**Sources.** The pin's `frame_member`, `sweep::member` (`orient`, `member_axes`,
`terminal_planes`, `check_bend_clearance`) and `prism::member` (FR2's scope only). Bishop
1975, "There is more than one way to frame a curve" (parallel transport), and Wang, Jüttler,
Zheng and Liu 2008, "Computation of rotation minimizing frames" (the basis of scx-make's
frames, reused here, not reimplemented). Pappus's centroid theorem for the bent volumes; the
mitre bisector is elementary geometry.

**Checks.** `cargo fmt`; `cargo clippy -p scx-frames --all-targets -- -D warnings` (clean);
`cargo nextest run -p scx-frames`: "8 tests run: 8 passed, 0 skipped"; `xtask lint`:
"layers: 36 crates in order … lint: passed"; `xtask layers`: "layers: 36 crates in order". No
compared crate and no scx-num/algo/nurbs change, so no difftest or wasm run.

**Open.**

- Is "nearest up = +Z" an R23 application policy, so that it should become a caller's `up`
  argument? FR1 keeps the pin's convention behind `Turn`.
- Should a new body's `Done` list its entities as created? This affects every maker (72 S6).
- The anchor offset: add a `Region` translate if callers need it.
- Helix pieces order and reverse, but the sweep refuses them (`Unsupported::HelixPiece`).

## FR2 as built (11-30)

**Built.** `scx-frames` gains cut ends and the trim workflow (layer edge frames → boolean; the
crate now depends on scx-boolean and scx-surface, both below it in `layers.txt`).

- `member(&Member, &mut Cx)` (the context is now `&mut`, since the Boolean needs it) builds
  plane and mitre ends. It returns `Framed { done, faces, ends }`; `ends: Ends<Vec<FaceId>>`
  are the faces of the *result* lying in each end's plane (the cap, or the cut face).
  `faces` stays the sweep's own `SweepFaces`, whose ids are the pre-cut body's.
- How an end is made (`cut.rs`). The reach `rho` of the end's plane beyond the cap is taken at
  the four corners of the section's box (arcs and circles count as their circles' boxes, which
  bound them). Equal reaches (a plane square to the path): the cap is *moved* to the plane, no
  Boolean. A straight member's line is moved either way; a bent member's path is run on for an
  outward move, and an inward one is a cut. Unequal reaches (every mitre, any slanted plane):
  the path is run on past the farthest corner by half the box diagonal, and the plane is cut.
  All cuts of one member are **one** `boolean_all(Subtract)`: one cube tool per cut end,
  unioned first, then subtracted. The tool is a cube reaching `1.5 × (farthest hull corner) + 1`
  past the plane, centred on where the path's line meets it, so it is a half-space for the body.
- `trim` module: `axis`, `extent`, `trim(&Member, Moves, &[Target], gap) -> Ends<End>`, with
  `Target::{Member{member, side}, Plane(Cut)}`, `Side`, `Moves::{Nearer, Start, End}`. It ports
  the pin's `axis`, `extent`, `to_plane` and `butt`. The result is typed `End`s (an end no
  target moves keeps its end), not `[Option<Cut>; 2]`. Cuts keep the pin's convention (normal
  out of the member); `Member::new` accepts either sign.
- Errors added to `FramesError` (one typed cause; `Unsupported` and `CutEnd` are gone):
  `TooFar{end}`, `EndsCross`, `FacesAway{target}`, `SameEnd{first, second, end}`, `MeetsNone`,
  `NotStraight{target}`, `Boolean(BooleanError)`. `CutAlong` now refuses a plane leaning less
  than `MIN_CROSSING` (1e-6) from along, as the pin did (it was exactly 0 in FR1).
- Public constants kept from the pin: `MIN_CROSSING`, `MAX_REACH` (1e6), `MIN_LENGTH` (1e-6),
  nothing else. The pin's `FRAME_TOLERANCE` and `MIN_SINE`-style snaps are not needed (axes are
  unit by type); `ALONGSIDE` and the butt contact slack are private, named and documented.

**Decisions** (proposed coordinator rulings; each For / Against with the adversarial check):

1. *One Boolean, not one cut per end.*
   - For: the brief and 86 §8; `boolean_all` unions the tools, so the work is one fold; order
     of ends cannot change the result.
   - Against: two tools can overlap when the ends cross. Answered: a straight member is refused
     before any geometry (`EndsCross`), a bent one by its empty result, also `EndsCross`.
2. *Move the cap when the plane is square; cut only when slanted.* The pin extruded to the
   plane exactly in that case (its `Extent.cut == false`); a Boolean there would add work and
   a seam for nothing.
   - Against: two code paths. Answered: both are tested to the same closed forms, and the work
     test shows a moved end costs the same as a square one (6 units, 33 µs).
3. *Cut faces found by geometry, not lineage.* After a fold of tools the final `Changes` name
   the folded tool, not the member's, so the faces in each end's plane are found by plane
   equality (`n × z` ≤ 1e-9, offset ≤ one resolution zone).
   - Against: a face on the plane that is not the cut (a wall that happens to lie in it) would
     be listed. A plane within `MIN_CROSSING` of the walls is refused as `CutAlong`, so no wall
     can lie in an end's plane.
4. *Lengthen the last line, never follow it by a collinear one.* A second line on a tube
   made two walls of one cylinder and the Boolean refused operand 0 (`Defect::Loops`); caught
   by the bent-tube mitre test.
5. *Section box from the section's circles, not exact.* The reach only needs a bound; the
   margin (half the diagonal) keeps the plane off the extended cap's vertices, which would be a
   degenerate contact for the Boolean.
   - Against: the body is run on further than needed. Answered: the extension is cut away.
6. *`trim` takes straight members only* (`NotStraight`): the pin's kernel members are lines.
   A bent member's end is trimmed by choosing its plane, not by a target search.

**Work** (throwaway timer, optimized build, mean of 200; line 10 long, 4 x 2 section unless
said). `member` before this task, square ends: 33 µs (work 6) and unchanged by it (the square
path adds one `Plan::Keep` branch and the reach is not computed). After: moved planes 33 µs,
work 6 (no Boolean); one mitre 388 µs, work 145; two mitres 1.01 ms, work 505. Tube (R1,
0.75 wall): square 38 µs (4); one mitre 642 µs (94). Bent tube (line, quarter bend, line):
square 223 µs (8); mitre at the end 1.22 ms (128). No existing path changed; the FR1 work
test (`14` units, and `13` exhausted) still passes as written.

**Tests** (`tests/trim.rs`, 9; the FR1 file's 8 stay, one reworded):

- The four inventory rows. Butt and plane trim (the rail and the post, volume `45² × 227.5`,
  one face of area `45²` per end, axis length 227.5, extent -77.5..150 uncut); two targets on
  one end and none meeting; the refusal naming its target (`FacesAway{0}`, `CutAlong`,
  `NotStraight` as member and as target); the data row was FR1's, and a rebuild from parts
  incl. ends gives the member back.
- Straight 4 x 2 member between two planes: volume `A × axial distance at the centroid` for
  square planes moved (extension, trim, both) and for slanted planes (three angles, two tilt
  axes, with and without a slanted start), and the cut face's area `A / cos`.
- Mitre pair: both bisector normals equal `(1,1,0)/√2`; each volume 40; the cut faces equal
  `4√2` and lie on `x + y = 0` (box corners); their union is one solid of volume 80, through
  `scx_check::contract`.
- Bent member (rect and tube): a trim of 3 is `A (along - 3)`, mitres at both ends `A × along`,
  an extension by 2 is `A (along + 2)`; each through `contract`.
- Refusals: `EndsCross` (also from `extent`), `TooFar`, a normal 1e-7 from square is `CutAlong`.
- Work: moved ends cost what square ones do; a cut costs more.

**Sources.** The pin's `frame_trim` (ops) and `prism::member` (`axis`, `extent`, `to_plane`,
`butt`) as reference; its test for the inventory rows. For the design (a half-space tool
subtracted in one Boolean, run-on past the farthest corner): the solid-modelling texts' trim
by half-space (Mäntylä, "An Introduction to Solid Modeling", the regularised difference) and
public documentation of commercial "trim to plane" and mitre-joint features (the mitre is the
bisector of the two axes' directions; the pin and these agree). Nothing was copied.

**Checks.** See the hand-back; `fmt`, `clippy -p scx-frames --all-targets -D warnings`, `nextest
run -p scx-frames` (17 tests), `xtask lint`. scx-boolean is called, not changed, so no difftest
or wasm run.

**Open.**

- `Framed.faces` ids name the pre-cut body for a cut member. Should the result's `Changes`
  carry the lineage from the sweep's faces through the tools (a composed `Changes`)?
- A section whose box is far larger than its outline (a thin diagonal bar) runs on further
  than needed; an exact bound needs the outline's support function.
- Mitre of a mate that is not in the same plane as the member's section axes (a compound
  mitre) is the same bisector; a mitre with unequal sections leaves a step. Both are the
  caller's, not detected here.
- A trim of a *bent* member by targets: only plane ends exist.
## CD0 study (11-30)

The dependency study for `scx-cadir` (§6.4, §9 Q2). It is a study only: no crate, no code, so there
are no check tails and no work counts. Sources: the `cadmpeg-ir` 0.6.3, 0.6.7 and 0.6.12 packages
and their manifests, the cadmpeg repository's licence files, the pin's `D/` (manifest, `lib.rs`,
`geometry.rs`, `write.rs`, both test files), the pin's callers (`A/kernel` exchange route and
backend, `A/kernel` `step_in/records.rs`, `A/io` `native_cad`), scx's `layers.txt` and scx-step's
`build` and `skeleton`. Labels as in the header.

### What `cadmpeg-ir` is (READ)

- **Licence.** The code is Apache-2.0. The package manifest says so, and the repository holds
  `LICENSE` (Apache-2.0) and `LICENSE-docs` (CC BY 4.0, for the documentation only). The package
  ships no licence file of its own. It meets the licence bar, so it may be read and used.
- **What it is.** cadmpeg's neutral CAD document (`CadIr`): the topology `body → region → shell →
  face → loop → coedge → edge → vertex` over arenas with typed string ids, surface and curve
  carriers (analytic, NURBS, procedural, placed, polygonal, unknown), plus annotations, PMI,
  appearance, drawings, sketches, features, tessellation, provenance, a codec API, validation and
  diffing. About 188,000 lines in 0.6.12 (MEASURED, `wc`). Its README says constructors leave
  document invariants unchecked and `validate_neutral` must be called. The wire form is JSON, and
  it refuses any `ir_version` other than its own (`IR_VERSION = "10"` in 0.6.12).
- **What it pulls in.** Normal dependencies: serde with derive, serde_json (`unbounded_depth`,
  `raw_value`), serde-value, sha2, base64, thiserror, libm and `cadmpeg-core`. `cadmpeg-core`
  adds flate2, memchr, roxmltree and ruzstd. The pin's lock graph reachable from it has 74 crates.
  That is an upper bound, because optional features such as schemars are counted.
- **How fast it changes.** The pin pins it exactly (`=0.6.12`), and its root manifest says the
  "IR and codec APIs change between minor versions". In the three cached releases `topology.rs` is
  unchanged, but the geometry modules change by about 400 diff lines between 0.6.7 and 0.6.12, and
  `document.rs` by about 30 (MEASURED, `diff`). Geometry is the part a reader depends on most.

### What the pin's CADIR code does, and what the application needs from it (READ)

- `D/` reads a `CadIr` into pin records region by region (`read_bodies(ir, trims) -> Bodies`, with
  `Failure`s naming refused regions, and `tolerance(ir)`). It writes a record back as one body
  (`write_body(model, record, prefix, name) -> Result<Written, WriteError>`). The finishing step is
  solidcore-step's `Assembly` (pcurves, seams, tolerances, canonical order), so a file read through
  CADIR and the same file read as STEP give the same record. Its cadmpeg surface is narrow:
  topology (`Shell`, `Face`, `Loop`, `Coedge`, `Edge`, `Vertex`, `Region`, senses), the carrier
  enums (`SolvedSurfaceGeometry`, `SolvedCurveGeometry`, `ProceduralSurfaceDefinition`, placed
  forms, analytic and NURBS payloads), `Transform`, ids and checked scalars. It uses no
  annotation, PMI, appearance, codec or diff type.
- Of the 61 tests, 34 are reader tests and 27 writer tests. Two start from cadmpeg's `unit_cube`
  example. Four go through serde_json to set a field (a position, or a face's or edge's tolerance)
  to a value cadmpeg's constructors would not accept: hostile input is built by going round the
  type.
- **The application** (`A/io` `native_cad`) already depends on `cadmpeg-core`, `cadmpeg-ir` and
  `cadmpeg-registry` itself. It decodes FreeCAD, Rhino and USD files into `CadIr`, calls
  `read_cadir` (the kernel route to `read_bodies`) and keeps the records in the design
  (`A/kernel` `step_in/records.rs`). Going the other way, it calls `write_cadir` per body
  (`cadir_out.rs`) and lets cadmpeg's STEP and IGES codecs write the file. So what it needs from
  the kernel is a pair of conversions: a neutral B-rep to bodies, with a named refusal per region,
  and a body to a neutral B-rep. It does not need cadmpeg's types to cross the kernel boundary.
  The application pins cadmpeg itself, and its version is the application's choice.

### Options (JUDGED)

**A. A neutral model in scx, with the converter in the application.** `scx-cadir` defines plain
data with public fields: a `Model` of bodies, regions, shells, faces, loops, coedges, edges and
vertices, referenced by the source's string ids, and carriers by kind (line, circle, ellipse,
parabola, hyperbola, NURBS curve, polyline; plane, cylinder, cone, sphere, torus, NURBS surface,
extrusion, revolution, placed; and `Other { kind }` for what scx does not read). Senses follow
STEP, units are declared, and the tolerance is a field. The application maps `CadIr` to this model
and back, one field at a time.
- For: libraries stay std-only (R20, `layers.txt` `[external]`), so scx's CI, its wasm check and
  its lock never see cadmpeg. A cadmpeg release never forces an scx release, and scx's public API
  never exposes another crate's types. Public fields make hostile values directly constructible, so
  the pin's four serde round trips become plain assignments and the hostile-input truths (§6.3) are
  ordinary tests. Every judgement stays in scx and is tested there: id lookup, caps, a rigid
  placement, degenerate edges, the cone kept a cone, rounding of near values. Whoever already pins
  cadmpeg, the application, owns the code that changes when cadmpeg changes. The topology is
  STEP's, so the same model can carry scx-step's plans if CD1 shares the finishing step (Q7).
- Against: the types are duplicated (§10), so adding a carrier needs two edits. The converter is
  not tested in scx's CI. An import makes one extra linear copy of the model.

**B. `scx-cadir` depends on `cadmpeg-ir`.**
- For: no duplicated types and no copy. The pin's reader would port more literally, and
  cadmpeg's `validate_neutral` would come for free.
- Against: it is the first non-std library dependency, and it breaks R20 and the `[external]`
  rule that 04 accepted (S11). It brings serde, serde_json, sha2, base64, cadmpeg-core and its
  decompressors into every scx build, including wasm. The pin has to be exact (`=`), and the
  geometry modules change in patch releases, so scx would release in lockstep with cadmpeg and
  with whatever the application pins. Two `=` pins in one semver range cannot both resolve, so a
  mismatch breaks the application's build. cadmpeg's constructors leave invariants unchecked, so
  scx would still validate everything itself, and "free validation" gains little. Hostile-input
  tests would still need serde detours.

**C. A as the model, plus an adapter crate in the scx workspace under a new group** (for example
`[adapter]`, which may use crates listed in `[adapter-external]`; nothing depends on it).
- For: the converter is tested in scx's CI against cadmpeg's own examples. A STEP-parity test
  through cadmpeg's STEP codec could run in scx.
- Against: scx's CI and lock carry cadmpeg's dependency tree all the same, just outside the
  libraries. The adapter must use exactly the application's cadmpeg pin or the application cannot
  use it. That makes it application code in scx's repository, bumped in two places. The parity it
  would test is cadmpeg's reading of STEP against scx-p21's, which is cadmpeg's property, not
  scx's. scx's own parity truth is better made structural: scx-step and `scx-cadir` share one
  finishing step over the same model (CD1).

### Adversarial check (JUDGED)

- *"A just moves the risk into an untested converter."* The model is shaped so that the converter
  makes no judgement: every reference stays a string id, every carrier keeps its source form
  (placed stays placed, cone stays cone, unknown kinds become `Other`), and every check is in scx.
  What is left is a rename. The application's own tests will have to cover it: today
  `A/kernel` `route/exchange.rs` only checks that the routed and direct `write_cadir` agree
  and that the refusal text matches, so the converter needs its own round-trip tests there. ST11's application half
  re-runs the application's CADIR imports on solidcorex, so the converter is tested end to end
  before step 11 closes.
- *"The copy costs time on large imports."* It is one allocation pass, linear in the model, next to
  surface building and the finishing step. CD2 counts it: copy time against `read_bodies`' total on
  the same models. If it is not small, a borrowed-view variant (`Model<'a>` over `&str`) removes
  the string copies without changing the decision.
- *"Duplication drifts from cadmpeg."* The model mirrors STEP's topology, which cadmpeg's does too
  and which has not changed in the three releases. Carrier kinds scx cannot read arrive as `Other`
  and are refused with their name, never silently.
- *"C costs little and catches drift early."* The deciding cost is the lockstep pin, not the
  compile time: an adapter that does not match the application's exact cadmpeg version is useless
  to the application. C stays open if the application asks for it later. Adding the group then
  is a `layers.txt` change and a ruling, and it needs nothing from A's types.

**Decision (proposed): A.** `scx-cadir` owns a std-only neutral `Model` and reads it and writes it.
The `CadIr` ↔ `Model` converter lives in the application, which already pins cadmpeg. There is no
cadmpeg-ir dependency and no new `layers.txt` group now. This replaces §11's third row, which
proposed the new group.

### CD1-CD4 settled to match (JUDGED)

- **CD1** creates `scx-cadir` with the `Model` types (plain data, public fields, string ids,
  carriers by kind, `Other { kind }`, declared units and tolerance). It also decides Q7, the home
  of the finishing step shared with scx-step. If that home is scx-step, the edge is cadir → step.
  If the model should also carry scx-step's plans, the model moves to wherever the finishing step
  lands. Edges: cadir → brep, stitch, plus Q7's edge.
- **CD2** reads `Model` into bodies: one pass per region (R22), each id looked up, caps checked
  before any work, rigid placement checked, no snapping. It counts the cost of the application's
  copy against the pin's `read_bodies` on the same models, built in Rust because scx has no
  cadmpeg.
- **CD3** writes a body into `Model`: exact definitions where the model has them, and NURBS with a
  certified distance bound otherwise (Q5). The application converts the `Model` to `CadIr`.
- **CD4** ports the 61 tests as truths over `Model` values built in Rust. The two `unit_cube` tests
  start from a hand-built cube, and the four serde-detour tests become direct field values. Any
  test of cadmpeg's own behaviour goes to the application's converter tests, and CD4 names each one
  it moves.
- **ST11's application half** covers the converter: the application's CADIR imports and exports
  run on solidcorex through it.

**Proposed 04 row:** `| 11-30 | Ruled 11-30 (coordinator), for review | CD0: scx-cadir owns a
std-only neutral Model (plain data, string ids, carriers by kind, Other for unread kinds) and reads
and writes it; the CadIr ↔ Model converter lives in the application, which already pins cadmpeg;
no cadmpeg-ir dependency and no new layers.txt group. Accepted. | For: R20 and [external] kept;
cadmpeg releases never force scx releases; hostile values directly constructible; every judgement
tested in scx; cadmpeg-ir is Apache-2.0 but brings serde, serde_json, sha2, cadmpeg-core and an
exact pin whose geometry changes in patch releases. Against: duplicated types; converter tested
only by the application and ST11; one linear copy per import (CD2 counts it). Open: an in-repo
adapter group (option C) if the application asks; Q7 decides where Model and the finishing step
live. | 86 CD0 study |`

## CD1 as built (11-30)

CD1 creates `scx-cadir` with the neutral `Model` and settles §9 Q7: the finishing step is now
`scx_step::assemble`, a public module with no file reading in it, and scx-step's build is a front
end that feeds it from the file's entities.

### Q7: where the shared finishing step lives (decided)

**Decision: in scx-step, as the public module `assemble`, free of `scx_p21`; the edge is cadir →
step.** The builder's second half (gaps, pole joints, seams, pcurves, orientation, the draft's
finish) reads only the shells' entity, role and reversal, the body's kind and its uncertainty, so
it splits cleanly from the half that reads entities. `Assembler` takes vertices, edges and faces
pushed by the caller under the caller's `u64` keys, then `finish`es; `sew` is the closing-gaps
tail (exploded sheets sewn by `sew_within`).

- For: the smallest move that shares the step. The code moves as it was, the STEP build makes the
  same calls in the same order (the push API keeps step's lazy traversal, so the same error
  surfaces first), and the module keeps scx-step's own result types (`BuildError`, `Raise`,
  `Note`, `Recognition`) that the CADIR reader must also give. scx-p21 is std-only, so the edge
  costs compile time and nothing else. The module imports nothing of p21, so a later move to
  cadir or a crate of its own is a file move plus re-exports.
- Against: a neutral reader depends on a crate named for a format and pulls scx-p21 in
  transitively. The result types are named for STEP's build (`BuildError`), which a CADIR caller
  will read as odd.
- Alternatives rejected: **scx-stitch** (stitch heals within a distance; the assembler builds
  exactly what the source says and only records raises, so putting it there blurs R22's line
  between building and healing). **cadir below step** (cadir would own the types step returns:
  `BuildError`, `Note`, `Raise` and the shell roles move, a public-API churn on every step
  caller for a placement question). **A new crate `scx-assemble`** (cleanest name, but not in
  01's crate table and it needs a ruling; it stays the move to make if a third reader appears).
- Adversarial check. *"The model should carry step's plans too, so the model moves with the
  step"* (CD0's conditional): step does not need `Model` as an intermediate; making the STEP build
  copy its entities into string-keyed `Model` values would add a linear copy and string keys to
  every STEP import for no correctness gain. Both readers share the step at the `Assembler` API
  instead, which is where parity is decided. *"The `u64` keys leak STEP's entity numbers into a
  neutral API"*: they are the caller's keys, never read for meaning; CD2 maps each string id to
  its index. *"Opaque `Corner` is ceremony"*: it makes an edge whose vertex the assembly never
  made unrepresentable, which matters once a hostile `Model` drives the API.

### What landed

- `crates/scx-step/src/assemble.rs` (+ `assemble/seam.rs`, moved from `build/seam.rs`):
  `Assembler::{new, allowance, vertex_of, add_vertex, edge_of, add_edge, add_face, note,
  recognized, finish}`, the specs `ShellSpec`, `EdgeSpec`, `BoundSpec`, `FaceSpec`, the opaque
  vertex handle `Corner`, the result `Assembled`, and `allowance(doc, uncertainty)` and `sew`.
  An edge's sense comes back as `Sense`, not a bool.
  Main's 11-30 stitch lineage (`through`: a stitched body's edge and vertex maps follow the
  stitch) and the scratch-taking `volume_sign` came in with the merge and live in `sew` and
  the orientation step.
- `crates/scx-step/src/build.rs`: the p21 front end (`Reading`: exchange, reader, assembler),
  `build`, `build_closing_gaps`, `import` unchanged in signature and behaviour.
- `crates/scx-cadir`: `Model` (units, `tolerance: Option<f64>`, and per-kind tables of bodies,
  regions, shells, faces, loops, coedges, edges, vertices, curves, surfaces), all plain data
  with public fields and `String` ids. Topology after STEP: `FaceLoops::{Unspecified,
  Classified}`, `Boundary::{Vertex, Ring}`, `EdgeCarrier::{Free, Endpoints, Curve, Bounded}`,
  a crate-local `Sense` and `BodyKind`. Carriers: `CurveCarrier::{Line, Circle, Ellipse,
  Parabola, Hyperbola, Nurbs, Polyline, Degenerate, Placed, Other { kind }}` and
  `SurfaceCarrier::{Plane, Cylinder, Cone, Sphere, Torus, Nurbs, Extrusion, Revolution, Placed,
  Other { kind }}`; placements are a 3×4 matrix the reader checks for rigidity; `LengthUnit`
  with `Other { name, millimetres }`. Nothing is validated on construction (CD2 does it).
  `scx_cadir::assemble` re-exports the step. Edges: brep, step, stitch (brep and stitch for
  CD2). The crate's own `Sense` is used rather than `scx_num::frame::Sense`, whose meaning is
  about frame axes and which has a `Default`.
- `layers.txt`: `scx-cadir` after `scx-step`. Workspace members and default-members.

### Sources

The pin's `solidcore-cadir` (`lib.rs`, `geometry.rs`) for what the reader needs from the model
and the lesson that its records are finished as STEP's are; cadmpeg-ir 0.6.12's `topology.rs`
(Apache-2.0, read for shape only: face loops, loop boundary, edge carrier, shell members); ISO
10303-42's topology for the senses and `VERTEX_LOOP`. The decision to keep the pin's "finish as
STEP does" is kept because it makes STEP parity structural, which beats a parity test.

### Tests and work counts

- `scx-step/tests/assemble.rs` (3, new): a box `[0,2]×[0,3]×[0,4]` fed straight to the
  assembler: 8/12/6 entities, volume 24 (closed form), no notes, import check clean; fed with
  every normal inward, one `TurnedShell` and volume +24; face keys back in order.
- `scx-cadir/tests/model.rs` (4, new): a hand-built unit cube (counts; each edge used twice in
  opposite senses; every loop closes) and a hostile model as a plain value.
- The 138 existing scx-step tests pass unchanged (none edited or removed).
- Work added to the STEP path: one `BTreeMap` lookup per vertex made and per edge made (the
  assembler's own guard against a repeated key, which the front end already checked). Nothing
  else: the same entity reads, inversions, gap enclosures and pcurve writes in the same order.
- Difftest: not run; scx-difftest does not compare scx-step.

### Open

- CD2 maps string ids to `u64` keys and reads carriers through scx-step's `geom` equivalents;
  any shared carrier-to-`Curve`/`Surface` conversion it needs is its call.
- The result types keep STEP's names (`BuildError`, `Built`); a neutral rename is a later
  cleanup if a third reader appears (with the move to `scx-assemble`).
- Angular tolerance is not in `Model` (scx reads none); add it when a reader needs it.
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

## 15. FA2 as built (11-30)

### 14.1 What it builds

In `scx-fates` (`src/role.rs`, 280 lines; `tests/roles.rs`, 400), on top of FA1:

- `End { Start, Finish }`, `Part { Whole, Before, After }`.
- `Role`: `Wall { piece, lp, segment, part }` (extrude, revolve, sweep), `Side(j)` (loft wall `j`),
  `Cap(End)`. `Ord`, so iteration is deterministic. No position in a body appears anywhere (R21).
- `Roles`: a map from `FaceId` to `Role`, at most one role per face and one face per role.
  - `insert(face, role)` is the one mutation, checked (`RoleError::{FaceTwice, RoleTwice, TooMany}`,
    kind `Refused`, stable names, Display). A refused insert adds nothing.
  - Plain-id constructors, one per maker shape, all returning `Result`:
    - `walls(&[Vec<FaceId>], start, end)` for extrude;
    - `swept(&[Vec<Vec<FaceId>>], start, end)` for sweep (`[piece][loop][segment]`);
    - `revolved(&[Vec<SegmentFaces>], start, end)`, where `SegmentFaces` is `OnAxis`, `Whole(f)` or
      `Split { before, after }`, the plain-id image of scx-make's `Wall`;
    - `skinned(&[FaceId], start, end)` for loft.
    The caps are `Option<FaceId>` because a full turn and a closed path have none.
  - `role(face)`, `face(role)`, `len`, `iter`.
- `Step::with_roles(Roles)` and `Step::roles()`. `History::roles(step)` and `History::role(face, step)`:
  step `i` records the roles of body `i + 1`. `push` refuses (`Conflict::NotAlive`, doc widened) a
  step whose roles name a face the body it makes does not hold; the history is unchanged.
- scx-brep: `Changes::made(&Brep)`, the first edit of a history (every live face, edge and vertex
  created with no origin). `Changes` is `#[non_exhaustive]` and `Origins` has no public
  constructor, so no outside crate could build a maker's first step without it. It is the only
  change outside scx-fates (`changes.rs`, not `then.rs`).

scx-fates has no edge to scx-make; the tests (dev-dependency) convert each maker's map. The only
new dev-dependency is scx-planar, for the profiles.

### 14.2 Tests (truth, not pin numbers)

- Each maker's body: every face has exactly one role, every role names a face of the body, `face`
  inverts `role` (partition).
- Where the profile put it, read from the face's bounding box against the profile's own
  coordinates:
  - extrude (square with a hole, z 1 to 8): the cap z ranges, each outer segment's wall box equal to
    its segment's, hole walls inside the hole;
  - revolve: a quarter turn's caps at z = 0 and x = 0; a full turn has no caps; a segment on the
    axis has no face and no role; an arc touching the axis is `Before` and `After`, equal to the
    maker's two faces;
  - sweep (two line pieces, mitred): cap ranges, piece 0 walls inside the first leg's x range, piece 1
    walls reaching x = 4;
  - loft (two squares, 20 apart): four sides spanning z 0 to 20, caps at both.
- History: an extrusion recorded as step 0 (`Changes::made`, `check_head` passes), a slot cut through
  its end cap as step 1: roles read back for step 0 only, the cap follows to two or more faces of
  the cut body, and roles naming an id the step did not make are refused with the history equal
  before and after.
- Doubles: `FaceTwice`, `RoleTwice`, a repeated id in a constructor.

### 14.3 Decisions (proposed for ruling)

1. **`Role` is one enum with `piece`, `lp`, `segment`, `part` in `Wall`, and `Side(j)` apart.**
   - For:
     - Extrude, revolve and sweep share the `[loop][segment]` shape. Sweep adds a piece and revolve
       adds a cut part, so one shape names all three.
     - A loft's wall `j` is between segments of every section, not a profile segment, so it gets its
       own variant instead of a made-up loop.
   - Against: an extrude's walls carry an always-zero `piece`.
   - Adversarial check: one variant per maker (`ExtrudeWall`, `SweepWall`, ...) would stop a
     feature from asking "the wall of segment 3" across makers. That question is what FE2 and
     frames need.
2. **Plain-id constructors per shape, plus `insert`, not one `walls(&[Vec<FaceId>], &[FaceId], &[FaceId])`.**
   - For:
     - 86 §2.6's signature takes caps as slices. Caps are zero or one face, so `Option` says that.
     - It covers sweep pieces, revolve's `OnAxis` and `Split`, and loft sides, which the one signature
       cannot hold.
   - Against: four constructors where the plan had one.
   - Adversarial check: `insert` alone would make every caller write the loops. The constructors
     keep the maker-to-role mapping in one place, and the tests exercise all of them.
3. **Roles are checked at `push` against the body the step makes.**
   - For: a role on a face that is not there is the stale name 86 §2.3 hunts. The check is one bit
     per role.
   - Against: a step made by an operation other than a maker may record roles for faces it only
     kept. That is allowed (alive after the step).
   - Adversarial check: checking only at read time moves the failure from the writer to every reader.
4. **`Changes::made` in scx-brep.**
   - For: the first step of every history is a maker's body from nothing. Without it a history
     starts at a body the maker never produced.
   - Against: a new public constructor on `Changes`.
   - Adversarial check: adding a `Step::made` in scx-fates would need `Origins` public, a larger
     change to brep than one constructor.
5. **A maker's roles are not derived from its `Changes`.**
   - For: a maker returns a map, not `Changes` (§2.2). The map is the information.
   - Against: two things stored per step (`Changes` and `Roles`), as the plan said.
   - Adversarial check: nothing in `Changes` says a face was a segment's wall, so no derivation exists.

Sources consulted: 86 §2, §13; scx-make's own maps and their tests; the pin's `FaceOrigin::Profile`
and `Cap` (reference only, not ported: it names by position and is stored beside the change class).

### 14.4 Work and cost

- Existing path changed: `History::push` now applies a step to a clone of the head's bit sets, then
  swaps it in, so a refused roles check leaves the history untouched. Added work per push is one
  clone of three bitsets of `ceil(max_id / 64)` words each (about 1 word each on the test chain)
  where there was none; the step's own `apply` work is unchanged. Counted by reading the code, not
  timed; no step is made in a loop of consequence (one push per edit, next to a boolean of hundreds of
  microseconds, 13.5).
- New code: `Roles` builds in time linear in the faces (a map insert per face, one `face(role)` scan
  per insert, so quadratic in faces for the constructors: a maker's wall count, tens). `face(role)`
  is a scan.
- No difftest (nothing compared to the pin).

### 14.5 Checks (on the build host, optimised test profile)

- `cargo fmt --all --check`: clean.
- `cargo clippy -p scx-fates -p scx-brep --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-fates`: 15 tests run: 15 passed (9 FA1, 6 FA2).
- `cargo run -q -p xtask -- lint`: passed (36 crates in order, 1187 headers).

### 14.6 Open

- FA3's record must store `Roles` beside each step's `Changes` (format version 1 has no slot for them
  yet).
- `Roles::face` is a linear scan. A reverse map would cost a second copy to keep equal. A caller
  asking many roles of a large body should read `iter` once.
- Screw, cone, cylinder and the other primitives' face maps are not covered (86 §8 names extrude,
  revolve, sweep and loft).
- Sheet makers (`revolve_sheet`, `sheet`) fit `walls` and `revolved` with no caps, untested here.

## FA3 as built (11-30)

### What landed

`History::{to_bytes, to_text, from_bytes, from_text}` (`scx-fates/src/record.rs`): the history as a
record through `scx-record`'s `Sink`/`Source`, magic `SCXH` (`scx_record::HISTORY`), format version
1, binary and text from one `put`/`take`. `LoadError::{Read(ReadError), Fit(FateError)}`.

Layout: header; the start's faces, edges, vertices as three tables by id (`Sink::slots`, a live
slot per held id, runs of gaps as counts); then a list of steps. A step is its `Changes` (per kind:
`replaced`, `created` with each origin list, `merged`, `coincident`, `removed`, `split`, every list
as the operation returned it, ids as `u32`) and a flag then, if set, its `Roles` as (face, role)
pairs in ascending face order. Not stored: heirs (`Step::new` rebuilds them), the head (rebuilt by
`push`), the bodies.

### Decisions (proposed coordinator rulings)

1. **The start is stored as held ids, the next id derived.** For: `Alive::of` gives next = greatest
   held + 1, so the held set fixes it; a table ending in a gap would be a second spelling, so the
   reader refuses it (`NonCanonical "start"`). Ids not positions: a face is the number it has in
   its body, and the test uses a body with gaps in every table. Against: a live slot costs a tag
   byte per held id, where runs of (first, count) would cost less on a dense start. The primitive
   gives the cap check (`Limits`, `TooMany`) and the gap rules for free, and a start is read once.
   Adversarial: a start of 1e6 faces is 1 MB of tags; acceptable beside the body record it
   accompanies, which is far larger.
2. **Reading is `take` then `push` per step; a step that does not fit is `LoadError::Fit` with the
   push cause.** For: a decoded history is one `push` could have built, and the fit check (live,
   fresh ids, roles on made faces) is the same code, not a second one. Against: `ReadError` has no
   offset for a fit refusal (it names the step instead); `scx-record` cannot hold the cause (the
   crate edge would point up). Rejected: a `ReadCause::History` variant in scx-record.
3. **The reader enforces what `Changes` documents** (lists sorted by id, `merged` by survivor,
   `coincident` by (operand, entity), `absorbed` ascending, `taken` sorted, new origins in
   `Origins::normal` form, roles faces ascending and unique) with `NonCanonical`, at the offset of the
   list. For: consumers binary-search these lists; a record is untrusted input. Against: the writer
   does not check (hand-built unsorted `Changes`, since the fields are public, are written and then
   refused). A writer check needs a `WriteCause` scx-record does not have; operations return sorted
   lists, so only a hand-built value meets it. Tested as such.
4. **`Option<Roles>` is a flag, so no roles and empty roles are two records** (each reads back to
   itself). For: `Step::roles()` tells them apart, so the record does too. Against: a maker with
   no faces cannot make it matter.
5. **Two small edits outside scx-fates.** `scx_brep::Origins::new` (public form of the private
   `normal`, which the reader needs to build and to check the normal form) and `scx_record::tags!`
   exported (`#[macro_export]`; the history's six enums use it, so the tag/word maps stay
   exhaustive matches) plus `HISTORY` beside the other magics (one place sees every magic). Rejected:
   a copy of the macro in scx-fates; hand-written `Tag` impls.
6. **Version dispatch.** One version; `take` reads it and a later one adds a `match` there (01 §7.4).
7. **Fold results are histories**, so they are records: tested.

### Sources

Only scx-record's own primitives and the body record's conventions (63 §7, `body.rs`). The pin
stores no history (its `History` lives in `Metadata`, 86 §2.2), so there was nothing to compare; no
other kernel's history format was read.

### Work and cost

- Existing paths: none changed in work done. `Origins::new` and the macro export add no work;
  `History`'s three fields became `pub(crate)`.
- New code, optimised test profile, the 4-step block chain (10 faces at the end): 1711 bytes, 1936
  bytes of text; write 2.6 us, read (decode plus four `push`es) 12.4 us.

### Tests (`scx-fates/tests/record.rs`, 15)

Truth tests: a chain of real booleans and a face merge round-trips in both encodings, every prefix
of it too, and text to binary gives the same bytes; every query (fate, origins, `check_head`, a
fold) on the read history equals the written one; the start of a body with id gaps keeps ids;
the empty history is exactly `SCXH`, version 1 and zeros; a maker's roles and one of every `Role`
variant round-trip; every list and every `Origin` kind round-trips; wrong magic (and the body
record's), newer version (`Unsupported`), version 0, every truncation, trailing byte, a start table
ending in a gap, a table over `Limits` (`Exhausted`), unsorted `removed`, `Free` beside another
origin, and a step that names entities the start lacks (`Fit(Conflict)`, then the same bytes on the
right start fit); every single-bit flip of the chain's bytes either is refused or re-encodes to
itself; same edits, same bytes.

### Checks

- `cargo fmt`: clean.
- `cargo clippy -p scx-fates -p scx-record -p scx-brep --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-fates -p scx-record`: 101 passed (with the 15 new and the earlier
  FA1/FA2 tests; scx-record's 3 skipped are its own ignored ones); `-p scx-brep -E 'test(changes)'`:
  38 passed.
- `cargo run -q -p xtask -- lint`: passed (37 crates in order).
- No difftest (nothing compared to the pin); no wasm check (scx-num/algo/nurbs untouched).
- Run again after merging main (which carries BR-then's `Changes::then`): same results. Nothing here
  calls `then` except the fold test, which passes with the fix.

### Open

- `ReadError` has no slot for a fit refusal's step; `LoadError::Fit` carries it. If more records
  need a checked rebuild, a shared "checked after read" cause in scx-record is the place.
- Compaction (`IdMap`) is not a step kind (as 13.8): a history across one starts again.
- The writer does not refuse unsorted hand-built `Changes` (decision 3).
- A record that wraps a history inside a larger one (a saved design) needs a nested form without
  header; `put`/`take` are private until that caller exists.
## WE1 as built (11-30)

`scx-weld` (layer 9, after `scx-step`; edge weld → make, plus brep, curve, num, planar,
surface). One bead per call; the list is WE2.

- API. `bead(&Brep, Joint { edge, legs, along }, Crown, &Cx) -> Result<Bead, BeadError>`.
  `Legs::{Distances, DistanceAngle, Chord}`; `Crown::{Flat, Convex(h), Concave(h)}`. `Bead`
  holds `done: Done<NoItems>` (a new body, empty `Changes`, R19), `faces: BeadFaces { crown,
  sides, ends }` and the checked `Section` (legs, wedge, chord, toe angles, bound, arc, area in
  closed form). `BeadError::{Refused, Unsupported, Exhausted, Stopped, Defect}`, each cause typed
  with the numbers that decided it.
- Build. The section (edge point, two toes, line or arc crown) goes to `scx_planar::Region` and
  `scx_make::extrude` along the whole edge: the crown is an exact plane or cylinder through both
  toe lines.
- Toe and room check. Each face's trims are read once in closed form in the joint's frame
  (line: linear; circle and ellipse: `k + a cos t + b sin t`). The slab ends are cut at exact
  roots and `w`'s least value is taken at piece ends and its turns. `LegPastFace` names the exact
  room. Other trim kinds are `Unsupported::TrimKind`.

### Decisions

1. **Typed `Crown` instead of a signed sagitta (86 §5.4).** For: the sign stops carrying
   meaning, and a sagitta at or below the zone is refused as `Crown` instead of quietly becoming
   flat. Against: one more type than the pin. Adversarial: is a tiny sagitta a valid ask that
   should round to flat? No. Rounding would return a different face kind than the one asked for.
2. **`ObtuseToe` kept, typed `Unsupported`, not `Refused`.** For: the pin refuses it because its
   ball blend folds. That is a limit of the construction, not of the geometry; the extrude build
   could make this bead. Against: the caller gets no bead where one exists. Open: lift it once
   a truth for the obtuse crown is agreed.
3. **Room over the whole strip, stricter than the pin's toe line.** For: a hole or notch between
   the edge and the toe also leaves the bead off the face, and the pin's 33 toe stations miss it.
   Against: some beads the pin makes are refused here. Adversarial: those beads hang over a hole,
   so they are wrong per truth over pin.
4. **`&Cx`, not `&mut Cx`.** Nothing in `Cx` is mutated; the budget is a local copy.
5. **Throat and overhang bound left out.** Both are informational, with no refusal depending on
   them; they go to WE2 or later if a caller asks.
6. **Tangent and outside edges** are refused by `EFF_ZERO_RAD` on `out1 · into2`.

Sources: the pin's `weld_bead.rs`, `bead.rs` and `chamfer.rs` (refusal set and closed forms
read, not ported); laws of sines and cosines and circle segment geometry for the section;
Piegl and Tiller, *The NURBS Book*, ch. 7, for the conic parametrization the room reads.

### Cost (release build, measured outside the repo)

- Square corner, legs 5: 8 work units (2 edge uses, 3 + 3 trim reads).
- Flat bead built: 18.2 µs. Convex: 21.1 µs. `LegPastFace` refusal: 0.2-0.3 µs.
- The pin: 2 × 33 point-on-face classifications per bead, plus up to 64 halvings × 33 on a
  refusal. Here: 6 trim reads, one pass, no halvings.

### Tests (14 in `tests/bead.rs`, 1 unit test in `room`)

Volumes are checked against the closed-form area × length at 1e-9 relative (`scx_mass`), and
each body passes `scx_check` at import scope. Pin rows covered: square flat bead (right
triangle), 60° chord bead (equilateral), convex crown (cylinder through both toes), concave
crown, distance-angle legs (law of sines), unequal legs along the picked face, sagitta past its
bound (`BeadCutsFace` names the fit), leg past the face (room exactly 40), outside and tangent
edges, curved joint, obtuse toe, leg below resolution, hostile sizes, `along` off the edge. Unit:
the room reaches a dipping arc at its turn (`9 - √50`, 3 units).

Checks: clippy `-D warnings`, nextest 15/15, fmt, `xtask layers` (36 crates), `xtask headers`,
rustdoc `-D warnings`.

Open: lift `ObtuseToe`; throat; WE2 bead lists and `BeadsMeetAtVertex`.

## WE2 as built (11-30)

`scx_weld::beads(&Brep, &[Joint], Crown, &Cx) -> Result<Vec<Bead>, BeadsError>`, in
`crates/scx-weld/src/beads.rs`. The 15 inventory rows (81-data, `step 11 helper scx-weld`, ops
`bead.rs` unit test and 14 of `tests/bead.rs`) are covered as outcomes in `tests/beads.rs`
(its header maps each pin test to ours); 17 tests in all.

- API. One body, one crown for the call (a weld has one profile), the beads in the order of the
  picks. Each bead is exactly `bead(body, joint, crown, cx)`: its record bytes do not depend on the
  order or on the other picks (tested by encoding). `BeadsError::{NoJoints, TwiceListed,
  Joints(Vec<JointFailure>), MeetAtVertex, Stopped}`. The helpers `BeadRefusal::largest_leg` and
  `largest_sagitta(floor)` return the retry size only when it is finite and above the zone;
  `BeadsError::largest_sagitta` is the smallest fit over all failures, so one retry clears them.
- Order. Failures are sorted by edge id and all reported, not the first met; a duplicate or
  a vertex is named by its smallest id. Only `Stopped` depends on timing.
- Not carried over from the pin: a list of bodies (the signature takes one `&Brep`, the caller
  loops), a body listed twice, an `Argument` catch-all (each cause is typed on its joint), the
  halving that found the fit (the room and the bound are closed forms).

### Decisions (proposed coordinator rulings)

1. **Joints sharing a vertex: refuse, typed `MeetAtVertex { vertex, edges }`.**
   Options: (A) refuse; (B) build each prism with square ends; (C) mitre the ends in the bisector
   plane; (D) union the beads.
   For (A): the straight prisms on two inside edges at a foot corner leave a void of
   about `leg1 · leg2` at the corner (or overlap where three planes meet), so (B) returns
   bodies that are wrong for a weld; (D) changes the contract of one body per joint, adds a
   weld → boolean edge, and still has the void. (A) is what the pin does and loses nothing a
   caller can have now, since each joint alone still builds.
   Against (A): the block-foot corner, the common real case, is refused. (C) is right for
   equal legs on a shared face but is a new construction (a mitre between two sections, then
   non-planar ends when legs or crowns differ), not an S task.
   Adversarial: could a pair be wrongly refused? Edges that continue each other in a line on
   the same faces (an edge split by a vertex) share a vertex and their beads would meet end to
   end with no corner. I tried to make such a body (a union merges the seam; `scx-brep` has no
   edge split call) and could not, so a carve-out would be untested code. Not built: they are
   refused too, and the case is Open. Could a pair be wrongly accepted? Yes: two parallel
   joints closer than the legs (a narrow groove) overlap with no shared vertex. Beads are
   separate bodies, so that is a union the caller can take; Open.
2. **Build every joint, then look at corners.** For: a joint that cannot have a bead alone
   (outside edge, leg past the face) is reported as that, not hidden behind a corner. Against:
   a refused corner call wastes up to n bead builds (about 20 µs each, WE1). Accepted: it is
   the refused path.
3. **All failures as a set, not the first.** For: the answer cannot depend on the pick order,
   and one report shows every joint to fix. Against: one more type (`JointFailure`). The pin
   returned the first error, and found "the smallest fit over several joints" by a special
   case for sagitta only.
4. **A shared `Crown` per call.** For: the pin's one weld one profile; the fit across joints
   is then one number. Against: no mixed crowns in one call; a caller makes two calls. Per-joint
   crowns are the same call shape with a field added if a caller asks.
5. **A fit is a size only above the zone.** The pin's `fit = 0` is "no room". Here the fit is
   `Option<Length>`, absent for 0, NaN, infinity or a size not above the zone, since a retry at
   it would be a different refusal. Truth over pin: a face 5e-5 wide with zone 1e-5 gets a
   bead of leg 5e-5 (a valid solid, tested); the pin's eight-times floor refused every leg
   there. The pin's floor is a tolerance rule, not geometry.

Sources: the pin's `solidcore-ops/src/bead.rs` and its 15 tests (shape and refusals read, not
ported: its call took a list of bodies, one `f64` sagitta, a status-number refusal); WE1's
`bead` (the only bead builder here); no other kernel has an equivalent list (checked
docs/research/60 and 66's index: none lays weld beads).

### Cost

No work is added to an existing path. `beads` is n calls of `bead` (WE1: 8 work units and
about 18-21 µs each) plus an id sort and a map of 2n entries (nanoseconds; not timed). The pin
did one kernel call per body and one halving search per refusal; here none.

### Tests (17 in `tests/beads.rs`)

Flat bead (triangle area × length), convex and concave (circular segment), pick order and
order independence by record bytes (also across a second body), `along` for each joint, the
leg past a face (room exactly 45, retry at it builds), a 1e6 leg past a 0.05 face, a 5e-5
face, the fit helper's bounds, sagitta bounds (`(c/2) tan 67.5` and `(c/2) tan 22.5`) with a
retry at the fit, the smallest fit across two joints in both orders (equal errors), vertex
refusal (same corner named for any order and any extra pick; each bead alone builds; opposite
feet build), bad arguments, the input's refusals as a sorted set, and `Stopped`. Every body
passes `scx_check` at import scope. None removed or weakened.

Checks: clippy `-D warnings` on `scx-weld --all-targets`, nextest 31/31, rustdoc
`-D warnings`, `xtask lint`, `layers`, `headers`, fmt. The wasm check and difftest are not
needed (no scx-num/algo/nurbs or compared code touched).

Open: edges that continue each other in a line (a mitre-free meeting); overlapping beads on
close parallel joints; the corner itself (mitre, #17916); per-joint crowns; `ObtuseToe`, throat
(WE1).

## FE1 as built (11-30)

Branch `fe1`. New crate `scx-features` (layers.txt after `scx-step`; edges to scx-brep, scx-check,
scx-record and scx-num; scx-testkit as a dev-dependency). It holds the frame every feature shares
and no feature yet (FE2 onward add them). It computes no geometry (R18).

**Built.**

- `Featured<C = Cause> { body: Proved, changes: Changes, report: Report<C> }`, non-exhaustive.
  `exit(feature, Done<C>, &mut Cx, Contacts) -> Result<Featured<C>, FeatureError<E>>` is the only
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

## FE2 as built (11-30)

**Built.** `scx_features::to_next(walls, Start { edges, along }, Reach, bodies, cx) ->
Result<ToNext, FeatureError<ToNextCause>>` (`crates/scx-features/src/to_next.rs`) and the side
proof `scx_features::side` (`src/side.rs`). Both pin entries are one function: `Reach::Walls`
(the pin's `stop_at_bodies`) and `Reach::Extension { original }` (`stop_extension`).
`ToNext::Clear { work }` means nothing stops the walls. `ToNext::Stopped(Box<Done<NoItems>>)`
holds the kept sheet, its `Changes` against the walls (operand `k + 1` is `bodies[k]`) and the
report.

How it runs:
1. The parameters are checked: `along` finite and non-zero, start edges given and belonging to
   the walls.
2. Each body is imprinted on the walls in turn with `scx_boolean::imprint(.., Imprint::Edges)`,
   and the changes are chained with `Changes::then`.
3. A cut edge is any edge of the result that is neither a walls edge nor a piece of one, read
   from the composed origins. Names are ids (R21) and nothing is sampled.
4. The start edges (and their pieces) must have their faces proved past them.
5. The kept faces are those reached from the start faces across uncut edges.
6. For an extension, a kept face that is proved behind an uncut boundary edge that is not a
   start edge has reached the far end, so the answer is `Clear`. This is the pin's "never
   meets".
7. Every kept use of a cut edge must be proved `Behind` or `Along`. `Past` or `Mixed` gives
   `PartialShadow`, and an unproved side gives `SideUndecided`.
8. For an extension, a body that cuts `original` (its own imprint makes a section) gives
   `CutsOriginal`.
9. The dropped faces are removed in one edit, cleaned as `scx_boolean`'s `finish_target`
   cleans, and the changes are chained once more.

The feature computes no geometry (R18).

**Side proof.** A use leaves into its face along `d = sense (N x T)`. Over a piece `[a, b]` of
the edge, the proof encloses three boxes: the pcurve's uv box, the natural normal box over it
(`Surface::normal_over`) and the tangent box (`Curve::enclose_jet_over`). If the box of
`d . along`, widened by `1e-12 |N||T||along|` because plain `Ivl` sums do not round outward,
keeps one sign, that proves the side over the whole piece. A box that holds zero is halved, up
to 24 times.
- A piece whose `T x along` box is within `1e-9 |T||along|` of zero runs along a generator, so
  it is `Along`.
- A floor piece whose `T x along` box holds zero grazes a tangency root and takes its
  neighbours' side.
- Opposite signs on two pieces prove a sign change, so the edge is `Mixed`. That is the
  certified root.

This follows scx-check's radial certificate (`radial.rs`: leaving direction, normal box over
the pcurve box).

**Decisions (proposed rulings).**
- *A partial shadow is refused, not split.* 86 §3.4's fourth truth asks the wall beside a
  partial body to run on. That needs the walls split along the generators where the shadow
  begins.
  - For refusing: the split edge is new geometry on a curved wall, and R18 keeps geometry out
    of features. `imprint_curves` cuts planar faces only. The pin refuses the same case
    (`runs_on_past`, Unsupported).
  - Against: the §3.4 truth is not met yet, and a user's partial body gets a typed refusal
    (`PartialShadow`, Unsupported) rather than walls.
  - Adversarial check: can a refusal here be wrong where the pin accepted? Only where the
    pin's 7 samples missed a sign change between them, and there the pin kept a wrong piece.
    Every acceptance here is proved.
- *To Next returns `Done`, not `Featured`.* The result is a sheet, and `scx_check::contract`
  proves solids only (`FaceNotBounding`). This follows R19's own exception for frames and weld.
  Against: a caller cannot tell from the type that the sheet was checked. The sheet comes from
  `Draft::finish`'s checks.
- *The start is edge ids plus one `along`, and the extension's far end is found by the same
  proof.* There are no inside points and no nearest-point search (the pin's `cut_feet`).
  - For: R21, and one rule for both entries.
  - Against: an extension whose generators do not share one direction (a surface extended
    across edges facing different ways) is not expressible. The pin handled that through the
    nearest point of the original.
- *One imprint per body, chained, not one imprint of all bodies.* 86 §3.5 named
  `boolean_all`. The bodies can mix solids and sheets, and a Boolean among them is refused for
  such mixes ("a body of solids and sheets both"). Uniting them first would add a Boolean
  among the bodies to the same section work on the walls. The pin's `MAX_BODIES` cap becomes
  one unit of budget per body, per start edge and per piece enclosed, plus each imprint's own
  work. Against: each imprint meters a fresh `cx.budget()`, so the total may exceed the limit
  by at most one imprint before `Exhausted`.

**Sources.** The pin's `O/stop.rs` (both entries, `runs_on_past`, `runs_away`, the caps) as
reference and lessons. scx-check's `radial.rs` for the interval leaving-direction pattern.
Interval subdivision for sign proofs is the standard method (Moore; Snyder, "Interval analysis
for computer graphics", SIGGRAPH 1992), used from general knowledge with no text copied. No
other kernel has a To Next to read: the permissive kernels in 60/66 have no feature layer.

**Truths and tests** (`tests/to_next.rs`, 6 tests; the pin's 4 inventory rows):
- `walls_stop_at_the_first_body_in_their_way`:
  - a 10 x 50 wall under a slab keeps area 200 up to z 20;
  - with a lid at z 8 it keeps 80 up to z 8, in either order;
  - a block aside or behind the start gives `Clear`;
  - behind plus slab still keeps 200;
  - half a block plus a high sheet is refused as `PartialShadow` (Unsupported);
  - the bodies are unchanged.
- `walls_stop_on_a_curved_body`:
  - a drum (axis along y, radius 8) keeps `400 - (5 sqrt 39 + 64 asin(5/8))` up to
    `40 - sqrt 39`, with the side proved along the arc;
  - a drum inside the wall cuts a whole circle, whose sign change is proved, giving
    `PartialShadow`.
- `an_extension_runs_past_no_side_of_the_body`:
  - a 2-high wall extended to 100 under a stair keeps 250 up to z 30;
  - a leaning riser is refused.
- `an_extension_stops_on_every_face_of_the_body`:
  - a square tube under the roof `z = 20 - |x|/2` keeps 725 up to z 20. This is a deviation:
    the pin's ring of radius 5 (`200 pi - 50`) is a square tube here, because no cylinder sheet
    maker was at hand in the test;
  - half the roof, or a roof beside the tube, gives `Clear`;
  - a roof through the original gives `CutsOriginal`.
- `hostile_stops_are_refused`:
  - no start;
  - a zero, NaN or infinite `along`;
  - a foreign edge id;
  - the top edge as start gives `StartNotBehind`, while the same edge with `along` reversed
    stops at z 22.
- `a_small_budget_is_exhausted`.

Every stopped case also checks `same_content` twice, equal `Changes` twice, and the walls
unchanged.

**Work.** No existing code path changes: two manifest lines and new modules, so the work added
to existing paths is none. The new code's cost was counted with a throwaway counter, since
removed, as pieces enclosed per run, against the pin's 7 samples per kept cut edge use:

| case | pieces (start + far + cut) | pin samples |
|---|---|---|
| slab | 2 (1 + 0 + 1) | 7 |
| lid and slab | 2 | 7 |
| stair | 6 (1 + 2 + 3) | 21 |
| tube under roof | 10 (4 + 0 + 6) | 42 |
| drum arc | 2 (1 + 0 + 1) | 7 |

A piece costs one jet box, one uv box and one normal box, a few point evaluations' worth. No
case needed a halving. The imprints are the same section work as the pin's per-body imprint
loop.

**Checks.**
- `cargo fmt --check -p scx-features`: clean.
- `cargo clippy -p scx-features --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-features`: 18 passed.
- `cargo run -q -p xtask -- lint`: passed (36 crates in order, 1186 headers).
- No scx-num, scx-algo or scx-nurbs change, so no wasm run. No compared code, so no
  difftest: the pin's `stop.rs` has no difftest entry, and adding one needs the pin's
  record-order inputs.

**Open.**
- Generator splits for partial shadows. Planar walls first, through `imprint_curves`; curved
  walls need a core edge maker.
- Extensions without one `along`.
- A test that exercises the grazing excusal: a cut tangent to a generator at an end.
- The cylinder ring of the pin's test, once a cylinder sheet is easy to build in tests.
- A difftest entry.

**Merge of main.** Main's `scx_check::contract` now takes `&mut Cx`, so FE1's `exit` takes
`&mut Cx` too (its one test caller changed with it). After the merge, clippy on scx-features is clean
and its 18 tests pass.


## WE3 as built (11-30)

`scx_weld::{contour_mark, v_groove_height}` with `Facing`, `Side`, `WeldContour`, `SymbolError`,
in `crates/scx-weld/src/symbol.rs`. Two plane constructions on `scx_planar::Seg2` and
`scx_num::vector2d` types, no dependency added. The 8 inventory rows (kernel
`weld_symbol/tests.rs`) are covered as outcomes in `tests/symbol.rs` (its header maps each pin
test to ours); 9 tests. The tess wrapper (2 rows) is application, as 86 §1.2 says.

- API. `contour_mark(face: Point2, Facing, size: Length, WeldContour) -> Result<Seg2,
  SymbolError>`: a `Seg2::Line` for `Flush`, a `Seg2::Arc` (radius 1.5 g, sweep 60 degrees,
  chord equal to the flush line) for `Convex` and `Concave`. `v_groove_height(Length) ->
  Result<Length, SymbolError>`. `Facing::new(UnitVec2, Side)` is infallible;
  `Facing::from_directions(tangent, outward)` takes vectors of any length but zero, as the pin
  did, and refuses non-finite, zero, or more than 1e-9 off a right angle. `SymbolError::{NotFinite,
  ZeroDirection, NotPerpendicular { dot }, Size { value }}` (all `Refused`).
- Idiom hunted: the pin's call took two free vectors and then refused them for not being
  perpendicular, and recovered the side from `signum` of their cross product. Here the
  outward normal is the tangent's quarter turn to a `Side`, exactly, so the arc's turn needs no
  recovery and a non-perpendicular pair has no way into `contour_mark`. The pin's `InvalidInput`
  text becomes typed causes carrying the value that decided them.

### Decisions (proposed coordinator rulings)

1. **`Facing` (unit tangent plus `Side`) instead of tangent and outward vectors.**
   For: perpendicularity is true by construction, the sign of the turn is a named type, and the
   check happens once at the boundary where a caller holds raw vectors. Against: a caller with
   two vectors makes one more call (`from_directions`); one more type than the pin.
   Adversarial: does the check lose information? A pair within 1e-9 of square is accepted and
   snapped to exactly square (the pin used the given outward in the offsets, off by at most
   1e-9 of the size; below any drawing's resolution), and the side is decided by the same
   handedness. Tested on both sides and at a 1e-10 skew.
2. **Sizes as `Length`.** For: units say what the number is; matches `Crown`, `Legs`. Against:
   a wrapper over `f64` for a drawing quantity. Adversarial: symbol sizes are drawing units, not
   always mm? The type is a unit-free mm number in practice; the value is only scaled, never
   compared with a tolerance.
3. **Arc kept as `Seg2::Arc { centre, radius, start, sweep }`, not a conic or a Bezier.** For:
   the type the planar crate and the drawing both use; the arc is exact, not approximated.
   Against: angles are floats, so ends are within an ulp or two of the flush line's ends, not
   bit equal. Adversarial: is that an error? No: the tests bound the ends at 1e-9 for size 4
   (observed far less); `Seg2::end` computes them, never stored (as `Seg2` already says).
4. **Own error type, not `PlanarError`.** For: none of the planar causes fit (they name loops
   and segments), and `weld → planar` is already the edge. Against: another error type in the
   crate (as `BeadError` is another). Adversarial: could one `WeldError` hold bead and symbol
   causes? A caller of a drawing mark never meets a bead cause; merging would make every match
   non-exhaustive for no reason.
5. **`atan2` through `scx_num::fmath`**, as the workspace lint requires, so the arc's start
   angle is the same on every platform.

Sources: the pin's `weld_symbol.rs` and its 8 tests (shape and refusals read, not ported); the
geometry is plane geometry (equilateral triangle, circle through a chord of one radius, sagitta
`r (1 - cos 30)`); ISO 2553 / AWS A2.4 weld symbol conventions are not read here (the mark's
size and where it is drawn stay with the caller, as at the pin). No other kernel has the
construction (60 and 66 checked: none).

### Cost (release build, measured outside the repo)

No existing path changes. `contour_mark`: 6 ns flush, 10 ns arc (1e6 calls); `v_groove_height`:
a multiply. No allocation.

### Tests (9 in `tests/symbol.rs`, 40 in the crate)

Over 32 facings (16 tilts, both sides): flush ends at exactly +-0.75 g along the tangent and
`0.5 g + 1.5 g (1 - sqrt 3 / 2)` off the face; arcs start and end at the flush ends; radius
1.5 g, sweep 60 degrees, chord equal to the radius; convex and concave bulge on the right
side by `r (1 - cos 30)` with the crown over the chord's middle; the tilt from the tangent
(`2 pi / 3 - pi / 4` for the fillet diagonal, `2 pi / 3` flat, mirrored for `Right`); any
length is its own direction (diagonals, scale 2 and 3, 1e200); the groove's equilateral
triangle; hostile input (each non-finite, zero, size cause typed); perpendicularity checked
on the way in. None removed or weakened; no inventory row dropped (the two perpendicularity
asserts of `hostile_input_is_refused` move to `Facing::from_directions`, where the check now is).

Checks: fmt, clippy `-D warnings` on `scx-weld --all-targets`, nextest 40/40, rustdoc,
`xtask lint`, `layers`, `headers`. Wasm and difftest not needed (no scx-num/algo/nurbs or
compared code touched; the pin's function has no difftest row).

Open: a caller in the application that holds the record's plane types needs a conversion at the
edge (IS3, not here); the tess wrapper's 2 rows stay application tests; sizes per standard.
## FR4 as built (11-30)

**Built.** `scx_frames::gusset` (one new module; `lib.rs` gains `pub mod gusset;`, the shared
error enum is untouched: `GussetError` lives in the module). Inventory: the one gusset row.

- `Support::new(Frame, Vec<Region>)`: a face's plane (frame `z` is the normal) and its material in
  the frame's own `x, y`. Regions of one support may overlap or touch, and the planar Boolean
  treats an operand as their union, so split coplanar faces need no merge. `Support::pick` is the
  pin's `support_pick`; `coplanar(first, other, size, res)` is `same_plane`/`support_plane`.
- `plan([&Support; 2], Dimensions, Placement) -> Plan` from numbers alone: the outline (a
  `Region`), the two levels, the two contact strips (each in its support's own frame).
- `Plan::prove(self, [&Support; 2], &mut Cx) -> Gusset` runs `strip \ material` per support and
  returns a `Gusset` only if both are covered. `prepare` is `plan` then `prove`. `Gusset::body`
  extrudes the plate through scx-make and returns `Plated { done: Done, faces }` (R19: the caller
  runs the contract).
- `GussetError` (typed, `kind()`/`name()`): `NoMaterial`, `Resolution`, `NotFinite`,
  `Dimension{which, value}`, `Consumed{leg, left}`, `ClipTooLong`, `Parallel{sine}`, `JointFar`,
  `NoCommonSpan{shared}`, `NotCoplanar{deviation}`, `Uncovered{support, area}`, and the causes of
  scx-planar, the planar Boolean and scx-make.

**Decisions** (proposed coordinator rulings; For / Against, with the adversarial check):

1. *Typestate instead of `prepare` plus a caller's check.* Only `prove` makes a `Gusset`.
   - For: the pin's `plan` returned strips that "ops checks"; skipping the check was possible.
   - Against: two steps for the caller. Answered: `prepare` is both, and `plan`'s `Plan` is useful
     alone (outline for a drawing, strips for a weld map).
2. *The cover rule is `remainder area <= zone x strip's half-perimeter x 2`*, in place of the
   pin's `area x 1e-6 + 1e-8` (a relative number with no geometric reading). A remainder no larger
   than a sliver the resolution wide all round the strip is "covered to the resolution".
   - Against: a long thin real gap narrower than the zone passes. Answered: that gap is below the
     resolution, which is the document's own definition of "the same place".
3. *A support is its frame plus regions; no source/author frame pair.* The pin kept
   `to_source`/`to_author` because a face lived in a source body placed elsewhere. Placing is the
   application's (R23); the crate's inputs are already in one frame.
   - Against: callers must move regions into the face's frame. Answered: that is `Region` data they
     already have from the face's own loops.
4. *No Béziers, no extent recursion.* scx-planar regions are lines and arcs; extents are closed
   form (a line's ends, an arc's ends plus `centre +- r e/|e|` when on the arc, a circle's
   `centre +- r |e|`). The pin's 24-halving positive-weight recursion and its
   `EXTENT_TOLERANCE` go.
5. *Parallel and nearly parallel supports.* Exactly parallel is `Parallel{sine: 0}`. The pin refused
   `sin^2 < 1e-8` as a tolerance; here the joint point is solved by
   `(h1 (n2 x d) + h2 (d x n1)) / |d|^2` (no `1 - dot^2` cancellation), and a joint farther than
   `MAX_SIZE` from the first frame is `JointFar`. Anything nearer is a real gusset or fails the
   cover proof. Against: a sine of 1e-5 is accepted if the joint is near. Answered: it is then
   computed to full precision and proved against the material.
6. *Dimension limits.* Legs and thickness must exceed the resolution (the pin's 0.01 mm was a
   literal); `MAX_SIZE` 1e6 stays as a public constant (as `MAX_REACH`). Relief and clip are
   `>= 0`; a leg left no longer than the resolution is `Consumed`; the pin's separate
   `r + c >= leg` and "contact consumed" checks are one.
7. *The pin's profile "area < 1e-6" check is dropped*: `Region::new` already refuses a degenerate
   or touching outline.

**Work** (throwaway timer in a deleted test file, optimized build, mean of 200; right-angle corner of two
100 x 100 faces, legs 60 and 40, thickness 10). `plan` 22 µs (28 µs with relief and clip);
`prepare` (plan plus two covering Booleans) 102 µs, work 22 units (98 µs, 16 with relief and
clip); `body` 39 µs (69 µs). No existing code path changed, so nothing added work elsewhere.

**Tests** (`tests/gusset.rs`, 15, all closed forms):

- The pin's one row, as `a_support_without_material_or_with_a_bad_frame_is_refused` (no material,
  mixed resolutions, a NaN frame is not even made) and `a_support_is_its_frame_and_material`
  (rebuilding from the parts gives the same plan; the record twins are not ported, R23).
- Right-angle outline area `l1 l2 / 2`; plate volume `area x thickness` through
  `scx_check::contract` for all three placements and their levels; the joint at the middle of the
  shared span; strips at the exact places on both supports.
- Area at 60, 90, 120 degrees and 1.1 rad with relief and clip: `1/2 sin(phi) (l1 l2 - r^2 -
  c^2 (l1 + l2) / L)`; with no relief or clip the three corners lie on the planes and the legs
  have their lengths.
- Offset and a narrower shared span move the plate; an arc's interior extreme (half disc, both
  senses) and a whole circle fix the span; the same gusset after a translation.
- Refusals: `Uncovered` with the exact overhang area (20 x 10, 3 x 60), under a hole (`16 pi`)
  but not beside it; a seam between split faces is covered, a 4 mm gap is `4 x 10` uncovered; a
  strip flush with the edge is covered; `Parallel` (both ways up), `NoCommonSpan{-100}`,
  `JointFar`, every `Dimension`, `Consumed`, `ClipTooLong`, `Resolution`, `NotCoplanar`.

**Sources.** The pin's `frame_gusset` and `prism::gusset` (reference and lessons: the strips, the
levels, the polygon order; `AXIS_SNAP`-style snaps are not needed); the planar Boolean's own
union semantics (scx-planar docs); elementary plane-plane intersection (`x0 = (h1 n2 x d + h2 d x
n1) / |d|^2`, Mäntylä-style regularised difference for the cover test: the part of the strip not in
the material is empty). Public documentation of commercial "gusset plate" features agrees on the
two-support, two-contact-strip shape. Nothing was copied.

**Checks.** `cargo fmt`; `cargo clippy -p scx-frames --all-targets -- -D warnings` clean;
`cargo nextest run -p scx-frames`: "32 tests run: 32 passed" (17 before, 15 new); `xtask lint`:
"lint: passed". No compared crate or scx-num/algo/nurbs change, so no difftest or wasm run.

**Open.**

- A support from a body's face: a `Support::from_face(&Brep, FaceId)` that reads the face's plane and
  planar loops belongs with the face queries (needs a core loop-to-`Region` reader).
- Support faces curved or conic-bounded beyond arcs (ellipses) are not representable in `Region`.
- The plate's faces carry no lineage to the supports; a weld (scx-weld) would take the strips.
- `coplanar`'s disc bound is conservative for a tilt about an axis through the origin.
## IS2 as built (11-30)

**What was built.** Two things in `scx-import-sc`, with the crate's edges to `scx-brep`,
`scx-curve`, `scx-surface`, `scx-nurbs`, `scx-nurbs-surface` (Cargo, all below it in
`layers.txt`) and a dev edge to `scx-mass`.

- *The structure check*, `record::Brep::validate` (and `validate_within(items)`, `Curve::validate`,
  `Surface::validate`): the pin's `Brep::validate` and every blend definition's `validate`, in
  the pin's order, so a record with several defects is refused for the same first one. Files
  `record/validate.rs` (the error), `validate/geometry.rs` (numbers, radii, knots, weights,
  nesting to 16, forms, intervals, the 4,000,000-item budget), `validate/blend.rs` (curves,
  surfaces, supports nested to 3, chamfer and exact-round rules), `validate/topology.rs`
  (references, loops, regions and shells, face uses, closed shells, per-edge use lists, canonical
  order). `StructureError { site: Site, cause: StructureCause }`: the site is a position in the
  record (`Edge(3)`, `Use { face, loop, position }`), the cause one of 47 typed variants (blend
  causes `BlendWhy`, 24 more) with computed `kind()` (`Depth` and `Budget` are Exhausted, the rest
  Refused) and a stable `name()`.
- *The builder*, `scx_import_sc::build`: `build(&Brep, &Document, &mut Budget, &Stop) -> Result<Built,
  BuildError>` and the two constructors it is made of, `build::curve(&Edge, allowance)` and
  `build::surface(&Face, allowance)`. `Built { draft, index, forms, stored, fitted }`: the
  `Draft` unfinished (finishing it, the kernel's structure and geometry checks, is IS3's
  `Trust` decision); `Index` (the id at each record position: vertices, edges, then regions,
  shells, faces, so a record position is the entity's id); `forms` (faces whose geometry is
  their form, with the reason); `stored` (definitions kept as data); `fitted` (each use the
  fitter wrote).

**What a record becomes** (module docs of `build` and `build/geom.rs` say the same).

- Line `start + t (end - start)` is `Line::through`, polyline the degree-1 spline with segment `i` on
  `[i, i + 1]`, splines their own knots and points (homogeneous points copied through
  `from_homogeneous`, not divided and multiplied again).
- A circle or ellipse (and a line that has one) carries its NURBS form: the curve SMLib holds the edge
  as, with the interval and every pcurve in the form's parameter. The label is built exactly as
  `Circle` or `Ellipse` on the record's frame, in radians; the form is proved on it by sampling (16
  samples per knot span, at most 4,096), and the interval is the angle of the form at the start
  and the turn it makes to the end, refused unless counter-clockwise and at most once round.
- A plane is the frame with `z` the unit cross of its axes; a cylinder, cone, sphere, torus its exact
  kind on the record's frame (normals checked against the record's `dS/du x dS/dv`); a form on
  one is proved on it by sampling and dropped. A cone of no angle or a torus whose tube reaches its
  axis (the kernel's constructor refuses) keeps its form as the geometry.
- A ball patch, placed revolution or blend keeps its form as the geometry, and its record
  surface is returned in `Built::stored`. An intersection curve (a leader only) is refused.
- A closed shell is two kernel shells, one in the region it encloses and one in the region
  around it; a face's normal side is the one that is not material (the pin's `to_kernel` rule),
  turned by `forward`. A vertex loop is a loop of one collapsed edge at the vertex's uv.
- Pcurves: on a face the kernel holds as an analytic kind, the record's are in a uv the kernel's
  surface does not use, so each use gets the exact pcurve from its edge (as scx-step does for a
  file's `PCURVE`s). A use with no exact pcurve is fitted under the caller's budget; on a face whose
  geometry is a spline, the record's own pcurve is handed to the fitter for each use whose edge
  has no form (there the record's uv is the kernel's and the edge's parameter the record's).

**Decisions** (proposed coordinator rulings; each with For, Against and an adversarial check).

1. *A label is the geometry; its form is a checked witness.*
   - For: the label is the exact object (a circle, a cylinder), the kernel's constructors give
     it exact queries, and `scx-step` and the pin (rule 13564) both make the exact kind where
     the numbers are one. The form, a rational spline, is only the producer's route to the
     same numbers.
   - Against: sampling is not a proof (16 samples per span can miss a form that dips between
     them); the pin's check is certified (`curve_on_quadrics_with_constants`).
   - Check: a form 1e-3 off its circle is refused at an allowance of 1e-6; sampling error on the
     exact rational circle is at rounding (1e-16 of the radius). The certificate is Open.
2. *Pcurves of analytic faces are written, not read.*
   - For: the record's pcurve is in the form's uv (here `[0, 4]` over a turn, in the pin's files
     the SMLib quarter-arc uv), a mapping the kernel's analytic kinds do not have; one source of
     pcurves (the exact writer) is the one `finish` was built to check.
   - Against: the stored pcurves carry information (a seam's period choice, a pole's line) that
     the writer re-derives; a producer that stored something odd is not noticed.
   - Check: the cylinder with its seam builds and finishes with the volume `pi r^2 h` to 1e-9,
     and the pin's real body (16 faces: 12 splines, 4 planes) builds and finishes with its
     record pcurves given to the fitter, no fit needed.
3. *Q13 (proposed): definitions are kept, not rebuilt.* A ball patch, placed revolution or
   blend face keeps its form (a certified net of its definition, per the record's own doc) as
   its geometry and returns its definition in `stored`. Rebuilding a kernel kind from a definition
   (`Procedural` revolution, a blend) is a later row.
   - For: nothing is lost and nothing is guessed; the face is as exact as the record made it.
   - Against: a blend face opens as a plain spline and cannot be re-filleted or offset exactly
     until the definition is rebuilt.
   - Check: the cylinder wall relabelled as a placed revolution keeps its net and returns its
     record.
4. *The record's redundant lists are checked, not trusted.* The canonical order and each edge's
   use list follow from the loops; they are checked (the pin does) because a record whose lists
   disagree with its loops is corrupt, and `scx` ids are positions.
   - Against: two sources of truth in the record; a stricter reader than a record needs.
   - Check: the real body and all the pin's valid fixtures pass; the 28 one-defect fixtures
     each give their own cause.
5. *The draft is returned unfinished, and `build` takes a budget.* Whether a heal is allowed is
   IS3's `Trust`; fitting is work (research 74), so it is charged.
6. *Typed Unsupported refusals, not guesses:* `BackwardSheetFace` (a sheet's face used backward
   would need its surface turned and its loops reversed), `SharedFace` (a face two shells use),
   `IntersectionCurve`.

**The pin's rows.**

- `brep/tests.rs` (the structural half): `one_defect_fixtures_are_refused` (29 cases) is
  `validate::one_defect_fixtures_are_refused_each_for_its_cause`, each with its own `Site` and
  cause (the `version` case is the reader's: IS1b refuses it at the root);
  `every_structure_validates_and_round_trips` is `every_valid_shape_is_accepted` (the round trip is
  IS1b's); `the_item_budget_bounds_input_records_and_not_the_kernels_own`,
  `spline_domains_weights_and_nesting_are_bounded`,
  `degenerate_cone_and_torus_labels_are_valid_only_with_their_form` and the
  blend rows are `validate.rs` tests of the same names or near; `a_reversed_face_is_walked_backwards`
  is `build::backward_sheet` (a valid record the builder refuses as Unsupported).
- The 19 TP-curve-c curve-record rows (81 §33): the 11 that go record to curve are
  `build.rs` tests:

  | pin row | here |
  |---|---|
  | `a_circle_is_its_closed_form_in_degrees` | `a_conic_edge_is_its_label_over_the_angles_its_form_turns` (radians) |
  | `a_circle_on_its_form_keeps_it_and_a_moved_form_is_refused` | `a_form_off_its_label_or_turning_the_wrong_way_is_refused` |
  | `a_flat_arc_about_a_far_centre_is_proved_on_its_circle_and_no_further` | `a_flat_arc_about_a_far_centre_is_on_its_circle_and_no_further` |
  | `a_form_past_a_whole_turn_is_refused`, `a_form_that_turns_back_between_samples_is_refused` | `a_form_past_a_whole_turn_or_turning_back_is_refused` |
  | `a_polyline_has_a_segment_per_unit`, `a_polynomial_spline_and_polyline_are_non_rational`, `a_rational_spline_keeps_its_homogeneous_points` | `polylines_and_splines_are_their_numbers_as_written` |
  | `a_trim_runs_over_its_edges_kernel_interval` | the interval checks of the conic and line tests |
  | `an_arc_that_needs_five_quarters_of_its_grid_is_taken_on_its_form`, `an_unevenly_parameterised_closed_form_is_the_whole_turn` | `an_arc_of_three_hundred_and_fifteen_degrees_and_an_uneven_whole_turn` |
  | `arc_of::bad_circles_and_intervals_are_refused` | `validate::bad_circles_and_intervals_are_refused` |
  | `a_skew_frame_or_no_radius_is_refused` (P) | `a_frame_that_is_not_right_handed_or_not_square_is_refused` |

  The 8 that go the other way or are solver details have no counterpart, on purpose: this library
  writes no record (R23): `a_circle_goes_back_as_its_label_on_its_form`,
  `a_line_goes_back_as_the_kernel_holds_it`, `a_reversed_line_goes_back_with_its_vector_turned`,
  `a_trim_goes_back_onto_its_edges_record_interval`, `arc_of::a_circle_is_the_arc_about_x_cross_y_from_x`,
  `the_record_parameter_inverts_the_kernel_parameter` (the record's parameter of a kernel
  parameter is only needed to write); `a_parameter_rounded_past_an_end_is_on_it` (the kernel's
  solves classify against intervals themselves); `an_arc_past_a_turn_moves_back_by_whole_turns`
  (scx intervals are radians over any range; the structure check refuses more than a turn).
  `a_line_runs_through_its_two_points` stays P (`t_curve`'s `curve_line_through`).

**Tests.** 31 new (80 in the crate): `tests/validate.rs` 9, `tests/build.rs` 21 (closed forms: a
tetrahedron's volume `1/6` and area `3/2 + sqrt(3)/2`, a body with a tetrahedral void
`(1 - 1e-3)/6`, a sheet's area, a cylinder with its seam `pi r^2 h` and `2 pi r (r + h)`; each
surface's normal against the record's `dS/du x dS/dv`, on the identity and a turned frame, for
cylinder, cones of both signs, sphere, torus, plane and plane through three points; conic
intervals, form off label, direction; labels the kernel refuses; kept definitions; positions are
ids; the real body), and `tests/build_fuzz.rs` 1 proptest of 400 cases (about one in ten
edits leaves a record that validates, one in twelve builds, one in twenty finishes: no panic).

**Work counts.** No existing code path changed: `record.rs` gained two lines (the module and its
re-exports). New code on the pin's real body (88,108 bytes, 16 faces, 39 edges), optimised test
profile, throwaway timer not committed: `validate` 23 us; `validate` + `build` 1.44 ms (0 fitted
uses: each spline face's record pcurves were given); finishing the draft adds about 18 us;
decoding and mapping the file is 0.52 ms. So opening a body costs about 2 ms of which the build is
3/4, mostly the sampled form checks (16 samples per span over every spline face and conic
form). Against the pin's `to_kernel` for the same body: IS3's row.

**Bugs found.** None in the pin. Differences from the kernel's constructors worth a line:
`Cone::new` accepts a half angle of 1e-13 (the pin refuses under 1e-12 without a form) and
`Frame::from_axes` allows 8 epsilon of non-unit axes where the pin's kernel check is looser, so
a hand-made record with a rounded frame is refused as `Frame` where the pin would take it.
Neither affects what solidcore writes (the real body passes).

**Checks.** `cargo fmt` clean; `cargo clippy -p scx-import-sc --all-targets -- -D warnings`
clean; `cargo nextest run -p scx-import-sc`: 80 passed; `xtask lint`: passed (headers 1223
files); `xtask layers`: 36 crates in order. Difftest not run (no compared code changed); wasm
check not run (`scx-num`, `scx-algo`, `scx-nurbs` untouched).

**Sources.** The pin's `solidcore-record` (`brep.rs`, `brep/topology.rs`, `brep/blend.rs`,
`brep/tests.rs`) for the checks and the fixtures; `solidcore-convert/src/brep.rs` (`to_kernel`)
for the region, shell and side rules; `curve/from_parameters.rs` for the conic, spline and form
rules; `scx-step`'s `geom.rs` and `build.rs` for the kernel's own way of building a face
(frames, exact pcurves, the fitter's `Given`, collapsed edges); `docs/native-brep.md`. No other
kernel stores this record. Piegl-Tiller for the rational circle's form.

**Open.**

- The form-on-label proof is sampled; a certificate (the pin's `curve_on_quadrics`, or
  `scx_surface::recognize` with a bound) would make it a proof.
- Vertex loops at poles: the record puts a pole as an inner vertex loop; the kernel wants a
  collapsed edge in the outer loop (`scx-step` inserts it by a distance test). IS3 decides
  (heal or refuse). A vertex loop inside a plane is built (a collapsed use at its uv).
- Sheet faces used backward and faces two shells use (Unsupported above); intersection curves
  (no scx traced-curve kind).
- Edge, vertex and body tolerances are not carried; the draft is checked at the `Document`'s
  resolution, so a body with a tolerance past it needs a resolution chosen from the record
  (IS3's `Trust`).
- The record's pcurves on analytic faces are not used even as a check; comparing them to the
  writer's (in the form's uv) would need the form-to-kernel uv map per kind.
- Rebuilding blend, revolution and ball-patch kinds from `stored` (Q13).
- `Saved::check` against the pin's `native::check` and this validate against the pin's
  `Brep::validate` have no difftest (a pin build); the one-defect fixtures are the net.

## FR5 as built (11-30)

**Built.** `scx_frames::corners` (one new module; `lib.rs` gains `pub mod corners;`; its error enum
`CornersError` lives in the module). Inventory: `section_corners` (the pin's two measures,
`measure_corner_turns` and `exit_through_box`). The pin has **no test rows** for either (its
inventory row count is 0), so the 18 tests in `tests/corners.rs` are all truths, not ports.

- `corners(&Region) -> Result<Corners, CornersError>` on the region's outer loop. `Corners::turns()`
  gives a `Turn { joint, at, angle, reach, inside }` per joint; `inward_arcs()` per segment;
  `inside_joints()`, `sharpest()`, `is_open()`, `total_turning()`.
- `SectionBox::new([Point3; 4], Resolution)` checks the rectangle once; `SectionBox::passage(end,
  toward) -> Passage { enter, exit }` is the interval of the line inside both slabs, with `hits()` and
  `exit() -> Option<f64>` (the pin's number).
- `CornersError { General{segment}, NotFinite, ZeroDirection, DegenerateBox{side},
  NotRectangle{deviation} }` with `kind()`/`name()`.

**Decisions** (proposed coordinator rulings; For / Against, with the adversarial check):

1. *The outline is a `Region`'s outer loop, not a loose `Loop2`.* It is closed, simple and
   counter-clockwise already, so the winding sum goes. For: the pin's winding was a shoelace over
   segment *ends* (chord polygon), which mis-signs an outline made mostly of arcs; the region decides
   orientation exactly. Against: callers with a bare segment list must build a region first.
   Answered: a section is a region everywhere else in the crate (members, gussets).
2. *Turns are angles, `atan2(cross, dot)` of the unit-free tangents*, not `(b-a) x (d-c) * winding`.
   For: scale-free (a channel scaled tenfold has the same sharpest turn; the pin's grew 100x), works
   at arc joints through `derivative_at` (the pin only measured line-line joints, so an inside corner
   between a line and an arc was invisible). Against: `atan2` per joint. Answered: one call, 4-12 joints.
3. *"Inside corner" is a geometric rule on the region's zone, not `-1e-9`.* A negative turn is inside
   when `|angle| x min(adjacent chord) > zone`, the sideways deviation the turn makes. For: the pin's
   constant was scale-dependent (a cross product of side vectors); this one reads "the same place
   as straight" off the document's own definition. Against: chord underestimates an arc's length, so a
   long gentle arc joint is judged smooth sooner. Answered: conservative toward "no corner", and arcs
   joint tangentially in real sections (angle ~ 1e-16).
4. *Inward arcs are decided by sense* (reversed arc or ellipse arc in the counter-clockwise loop),
   exact, for lines, arcs, circles, ellipse arcs. Cubic outlines are `General{segment}` (Unsupported):
   a cubic has no one bend sense and the Boolean and offset refuse them too. Against: a cubic section
   cannot be asked. Answered: refused by name, never guessed.
5. *Only the outer loop.* A hole is a bore (concave to the material by construction), so a tube
   is not "open"; the pin took one outline, so this is the same question.
6. *`exit_through_box` becomes `SectionBox` plus `passage`.* The rectangle is checked once (a
   typed `NotRectangle` when `c` is off `b + d - a` or the sides are skew, which the pin ignored: it
   read only `a, b, d`); `toward` is a normalized direction. The pin's `PARALLEL = 1e-9` snap that
   made a nearly-along slab "never stop" the line is gone: a line 1e-9 off a slab has a real,
   far crossing (tested), and a line exactly along a slab it is outside of is a *miss*, not
   "never leaves" as the pin's skip made it. Against: infinities in `Passage`. Answered: documented
   (`-inf`/`inf` for along both and inside), `exit()` hides them as `None`.

**Work.** New code only; no existing path changed. `corners` on a rectangle, an L and a beam are
tens of nanoseconds per joint (one `atan2` and two `derivative_at` calls); `passage` is two dot
products and two divisions per slab. No throwaway timers were kept (the cost is a handful of flops).

**Tests** (`tests/corners.rs`, 18, all closed forms). Rectangle: four `pi/2` turns, clockwise and
counter-clockwise alike; open sections: angle, channel, tee and beam have 1, 2, 2 and 4 inside joints
and `convex - inside = 4`; the angle's root is at (5, 5) and is segment 3; a filleted root is
exactly one inward arc with tangent joints (`|angle| < 1e-12`) while the square root has an inside
joint; a stadium, a tube, a lone circle (either sense) are closed; a crescent-like arcs outline is
flagged by sense; the total turning (joint turns plus arc sweeps) is `2 pi` for every straight and
circular outline; a kink of height `h` turns `-2 atan(h/50)` and is inside only above the zone
(0.1, 0.45, 0.55, 10 zones, and a convex bump); scale-free sharpest turn and a V apex at
`-2 atan(35/20)`; a cubic is refused by name. Box: exits on a 4 x 2 box from the centre along x, y,
the diagonal (`sqrt 2`) and backwards; a slanted direction with a z part; along-slab hit and miss;
a line 1e-12 and 1e-9 off a slab; covariance under rotation and scale; the exit point lies on a side;
every refusal.

**Sources.** The pin's `section_corners` (reference and lessons: inward arcs, the open-section test,
the slab exit); the turning-number theorem for simple closed curves (do Carmo, Differential Geometry
of Curves and Surfaces, 5-7) and the exterior-angle identity for rectilinear polygons; the slab
method for ray-box intersection (Kay and Kajiya, 1986, as in standard texts). Nothing was copied.

**Checks.** `cargo fmt`; `cargo clippy -p scx-frames --all-targets -- -D warnings` clean;
`cargo nextest run -p scx-frames`: "50 tests run: 50 passed" (32 before, 18 new); `xtask lint`:
"lint: passed". No compared crate or scx-num/algo/nurbs change, so no difftest or wasm run.

**Open.**

- `Corners::total_turning` does not sum an ellipse arc's turning (a conic's tangent turn is not its
  centre angle); ellipse arcs are classified by sense but the identity holds only for lines and arcs.
- Holes' corners (a bore with a keyway) are not reported.
- A face-based entry (a section read from a body's planar loop) belongs with the face queries.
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
## FR3 as built (11-30)

**Built.** `scx-frames` gains round-tube copes: a closed-form query (`cope` module) and the
coped body, built on FR2's single subtraction. No new crate edges (scx-make, scx-planar,
scx-num were already there).

- The cut. At a tube end `O` with unit axis `a` into the stock and section axes `x`, `y`, a mate
  of radius `R ≥ r` whose axis `m` passes through `O` removes the stock inside its cylinder.
  With `c = a·m`, `σ = |a × m|`, a section point `p` (`|p| = ρ`) and `w = p·m`, the stock
  leaves the mate at the larger root of `|p + s a - ((p + s a)·m) m|² = R²`:
  `s(p) = (c w + √(w² + σ²(R² - ρ²))) / σ²`. Several mates: the stock survives past the
  largest `s`. Bounds used: depth `(R + |c| r) / σ`; the span of the joint along the mate
  `along + min(0, c d) - rσ .. along + max(0, c d) + rσ`; the slope of the outside station in
  `θ`, `L = r (1 + |c|) / σ` (it holds through the cusp at `R = r` and where one mate takes over
  from another, because `|w'| ≤ rσ` and `√D ≥ |w|`).
- API (`cope.rs`): `Terminal::{new, of(&Member, Which)}` (the end frame into the stock and the
  straight length there), `round(&Region)`, `Tube::{new, of}` (terminal, radius, and the other
  pieces' boxes padded by the radius), `Mate::{new, of}` (origin, unit axis, radius, length,
  how far its own ends are coped), `fit(&Tube, &Mate, index) -> Fit` (cosine, sine, depth,
  the tool cylinder), `cope(&Tube, &[Mate]) -> Cope` with `station`, `point`, `depth`,
  `slope`, `template(seam) -> Template` (exact `station(u)`, `segments(tol)`,
  `polyline(tol, &mut Budget, &Stop)`, circumference, diameter, seam direction), and
  `ends_cross(depths, length, clear)`. One typed `CopeError`: `Range{what: Quantity, value}`,
  `NotRound`, `NotStraight`, `NoMates`, `OffAxis`, `Smaller`, `Parallel{sine}`,
  `PastTerminal`, `MateEnd`, `MateCope`, `MeetsOther`, `Exhausted`, `Stopped`.
- The body: `End::Cope(Vec<Mate>)`. `Member::new` fits each cope end (refusing as
  `FramesError::Cope{end, cause}`) and keeps the `Cope` (`Member::cope(which)`). `member` adds
  one outside cylinder per mate (`scx_make::cylinder`, the mate's length) to FR2's tools, so a
  member with copes and plane or mitre ends is still **one** `boolean_all(Subtract)`. The
  straight member's `EndsCross` check counts each cope's depth. `Framed.ends` lists, for a
  coped end, the result's faces on the mates' cylinders.

**Decisions** (proposed coordinator rulings; each For / Against with the adversarial check):

1. *The resolution zone replaces the pin's `AXIS_SNAP` (1e-7) and `CLEAR` (1e-5).* An axis
   off the end by more than one zone is `OffAxis`; ends cross when their depths leave less than
   one zone.
   - For: one document-scaled tolerance instead of two constants; the default zone is the
     pin's `CLEAR`.
   - Against: the pin's `AXIS_SNAP` was 100× tighter, so an axis 1e-6 off now fits.
     Adversarial check: the cut of an axis `e` off is within `e` of the exact cut, which is
     under a zone, the precision every other placement in the document has.
2. *`MIN_SINE` (1e-3) removed; σ from the cross product.* A near-parallel mate is refused only
   when its depth passes `MAX_REACH` (`Parallel{sine}`) or the straight (`PastTerminal`).
   - For: the pin's own seventh test (sine 0.0014, depth 7.14) needed it lowered; the cross
     product keeps σ accurate where `√(1 - c²)` loses half its digits.
   - Against: very oblique joints are thin slivers. Answered: the depth check refuses those that
     do not fit; those that fit are exact.
3. *Template interpolation bound without the sag term.* The step is `2 tol / L`, at least 16
   segments: 1257 segments for the pin's equal-tube case at 0.05, where the pin drew 2514.
   - For: an unwrapped straight segment wraps back to a helix on the tube, so the only error is
     the interpolation of the station, bounded by `L h / 2`; the test checks every segment
     against the exact station.
   - Against: the pin added the chord sag `r h² / 8`, which is the error of a *flat* drawing
     wrapped. Adversarial check: a template is printed flat and wrapped; the flat segment
     becomes the helix, not a chord, so no sag arises.
4. *The budget replaces `max_segments`, `Stop` replaces the cancel flag.* `polyline` charges
   its segment count before drawing and checks `Stop` every 1024 points.
5. *`OutsideDepth` is not ported.* It refused a record whose stored depth disagreed with its
   mates; a `Cope` is built from its fits, so the state cannot occur.
6. *`End` is no longer `Copy`* (it carries `Vec<Mate>`).
   - For: a cope end is data of its own, like a plane; one `End` type keeps `Ends<End>` and
     `trim` unchanged.
   - Against: an API change; two FR2 test lines now borrow or clone (`tests/trim.rs`, not
     weakened). An index into a side table was considered; it splits an end from its data.
7. *Coped end faces found by geometry* (cylinder faces on a mate's axis and radius, within the
   zone), as FR2 does for planes, for the same lineage reason.
8. *The tool cylinder's seam faces into the stock.* scx-ssi cannot yet certify a
   cylinder/cylinder curve where it crosses a seam (below). Putting the mate's seam on the
   stock side made every perpendicular case (both ends, either mate direction) and every
   in-plane oblique solid case work: 9 of 18 probed oblique cases, against 6 with the mate's
   seam on a fixed world axis.
   - Against: it works around another crate's limit. Answered: the seam's place is free (the
     cylinder is a tool, removed by the Boolean), so choosing it costs nothing.
9. *The cut is not a NURBS curve.* A `CurveFn` would need breaks where one mate takes over
   from another and a frames → nurbs edge; the closed form and the template serve the
   current callers. Open below.

**Work** (throwaway timer, optimized build; tube r 20, wall 2, 200 long, one mate R 30
square to it). `Tube::of` + `cope`: 0.33 µs. Template polyline: tolerance 0.1, 630 points,
61 µs; 0.01, 6285 points, 0.56 ms. `Member::new` square 0.97 µs, coped 0.97 µs. `member`:
square 23-27 µs, work 4; coped 0.65-0.73 s, work 102138 (the Boolean of the cylinder pair).
Existing paths: square, moved and plane ends charge what they did (the cope tools are added
only for cope ends; FR2's work test passes unchanged).

**Tests** (`tests/cope.rs`, 12; FR1's and FR2's stay):

- The seven inventory rows, ported (the module docs map them): end frame into the stock and
  refused lengths; a square mate's depth `R` and its coped-end refusal (`MateCope` at 130,
  fits at 129); every refusal carrying what failed (incl. `MeetsOther` from a member with a
  bend, `NotRound`, `PastTerminal`, `MateEnd`, `NoMates`); equal tubes unwrapping to
  `r |cos θ|` with every segment within tolerance; tolerance and cancel refusals; the
  near-parallel depth `r (1 + c) / σ`; ends crossing within the clearance, NaN and infinite
  lengths.
- Cut truths: perpendicular equal tubes cut in the planes `x = ±y` on both cylinders; two
  slanted mates: every point on the deepest mate and outside the other, slope within `L`
  and within 5× of it.
- Bodies against `A L - ∫∫ s dA` (quadrature, Simpson across the wall, trapezoid round it;
  independent of the kernel): hollow perpendicular, solid at 0.5 rad, hollow at 0.3 rad
  with R 25, equal radii (1e-9; 1e-6 for equal radii, where the integrand has square-root
  corners); both ends coped; a cope with a plane end in the same Boolean; coped faces on the
  mates' cylinders; `scx_check::contract` on each; `EndsCross` for a 50 mm tube coped 30 deep
  at both ends; `NotStraight` for an arc end.

**Sources.** The pin's `query::tube_cope` (kernel) and `solidcore-ops` `tube_cope` (record)
as reference and for the seven test cases (cases kept, expectations recomputed from the closed
form). The cut is elementary cylinder geometry (a line meets a cylinder: the quadratic in `s`);
the template follows public fabrication documentation for tube notching and saddle templates
(unwrap the station against the circumference); the body follows FR2's half-space design
(Mäntylä's regularised difference). Nothing was copied.

**Checks.** `fmt`; `clippy -p scx-frames --all-targets -D warnings` (after the merge of main);
`nextest run -p scx-frames` (29 tests); `xtask lint`. scx-boolean and scx-ssi are called, not
changed, so no difftest or wasm run.

**Open.**

- scx-ssi refuses cylinder/cylinder pairs whose curve crosses a cylinder's seam
  ("a span ... could not be certified", "neither proved apart nor loop-free"). It meets a coped
  body: a mate tilted out of the tube's seam plane (any tilt toward the section's `y`), a hollow
  tube's bore at most obliques (seam at radius `r - wall`). The cope query, template and refusals are unaffected. Fix in scx-ssi
  (needs its difftest), or rotate the swept section's seam away from the cut.
- The cut as a `CurveFn` / NURBS (for drawings and exports), with breaks where mates take over.
- `trim::extent` ignores a cope's depth (it reports the square plane).
- Mates whose axis does not pass through the end (offset copes) are refused as `OffAxis`.
- FR2's open lineage question for `Framed.faces` holds for copes too.
## FE6a as built (11-30)

Branch `fe6a`, in `scx-features` (own modules `cut`, `hole`, `pocket`, `extrude_cut`,
`extrude_to_next`; new edges to scx-make and scx-planar, both below it in layers.txt).

**Built.**
- `hole(&Brep, &Hole, &mut Cx) -> Result<Featured<NoItems>, FeatureError<CutCause>>`.
  `Hole { at: Frame, shape: Shape, depth: Depth }`; `Shape::{Simple, Counterbore,
  Countersink}`, `Depth::{Blind, Through}`. One revolved tool (profile of radius against
  height, revolved by `scx_make::revolve`) and one `scx_boolean::boolean` subtraction, then
  `exit` with `Contacts::Refused`. `Hole` is a `Params` record (`Feature::Hole`), with
  `Canonical` round trip.
- `pocket(&Brep, &Pocket { profile: &Region, plane: Frame, depth }, cx)`: the profile
  extruded `0..depth` along the plane's z and subtracted. Profile holes stay as islands.
- `extrude_cut(&Brep, &ExtrudeCut { profile, plane, extent: Extent }, cx)`;
  `Extent::{Blind, Symmetric, Both { forward, backward }, Through, ThroughBoth}`. A cut that
  parts the body gives one result of two solids.
- `extrude_to_next(&UpTo { profile, plane, reach }, stops: &[&Brep], cx)`: the profile
  extruded to `reach`, `boolean_all` Subtract of the stops, then the piece reached from the
  start cap, with every section edge its wall pieces border proved `Behind` or `Along` by
  FE2's `side`. Returns the extrusion alone as a `Featured` (unite it with what it joins).
- `CutCause` (shared by the three cuts: `Size { what: Quantity, value }`, `Order`, `Frame`,
  `Unbounded`, `Make`, `Boolean`, `Misses`) and `UpToCause` (`Reach`, `NoStops`, `Make`,
  `Boolean`, `NothingWithin`, `StartCovered`, `PartlyClear`, `PartialShadow(EdgeId)`,
  `SideUndecided(EdgeId)`, `Build`, `Exhausted`); both implement `Caused`, kinds fixed per
  variant. `to_next.rs`'s private `without` became `pub(crate)` over `Document` and returns
  `Option` (no behaviour change).

**Decisions (proposed coordinator rulings).**
1. *Cuts are a tool body and one subtraction; the tool starts where the truth says.* A hole's
   tool is carried behind its datum plane to start outside the body, continuing its first
   wall (cylinder or cone), so a tilted or curved entry surface is cut to the surface, not to
   a flat cap (a first version that started on the datum plane left a wedge on a 30-degree
   entry and failed its closed form by 6 of 24000). A pocket and an extrude cut start exactly
   on the sketch plane: a sketch plane inside the body is a real start, and the coplanar case
   (plane on the entry face) passed the Boolean as a touching face in every test.
   - Against the lead: the cone grows with the lead (radius `rc + lead tan(half)`), so a very
     large body gives a large cone. It cuts nothing outside the body, and the lead is the
     body's box along the axis, not its diagonal.
2. *A cut that removes nothing is `Misses`, not the body back.* For: a misplaced frame is
   the commonest error and a silent no-op hides it. Against: a pattern over a region where
   some instances miss must filter. Open: a buried tool (wholly inside) is a cavity and is
   not refused.
3. *`extrude_to_next` does not call `to_next`; it uses `side`.* `to_next` takes a walls
   sheet and returns a sheet, and scx-make has no extrude-sheet constructor. For the solid
   the Boolean builds the end from the stop's own surface (a curved stop gives a curved end,
   closed form checked). The ray-sense decision `to_next` makes is kept: the same `side`
   proof on the section edges of the result, with the same `PartialShadow` refusal. The
   far cap reached by the start piece is `PartlyClear`. A Boolean alone is not enough: with a
   half-width stop and a full stop behind it, the connected result wraps behind the first
   stop and only the side proof sees it (test `a_stop_that_covers_only_part...`).
   - Against: one Boolean on an extrusion `reach` long, where `to_next` imprints only the
     walls. Measured: 164 work units for a slab stop; no `to_next` call is made.
4. *`reach` is the caller's.* The extrusion's far cap must lie beyond every stop; no default
   is chosen from the stops. A stop beyond `reach` is `NothingWithin`.
5. *One cause enum for the three cuts, one for the up-to.* The step names the feature; the
   causes are the same refusals.
6. *`pocket` is `extrude_cut` with a blind end* with its own `Feature` tag and the depth as
   its one end condition. Kept because the plan lists both and a memo key names the feature.

**Sources.** The pin has no hole, pocket or cut feature (86 §3.1); the pin's `O/stop.rs`
for the up-to semantics and FE2's side proof; `scx_make::{revolve, extrude}` and
`scx_boolean::{boolean, boolean_all}`. Hole kinds (simple, counterbore, countersink with an
included angle, blind or through, flat floor) are the standard drilled-hole vocabulary of
engineering drawing practice (ISO 286 / ASME B18 hole callouts name diameters and depths
the same way) and of commercial CAD hole features, taken from general knowledge with no
text copied. The extrusion end conditions (blind, symmetric, both, through) follow the same
vocabulary. No other kernel's feature code was read.

**Truths and tests.**
- `tests/cuts.rs`, 13 tests. Volumes of a 40 x 30 x 20 block less: a blind and a through
  cylinder (`pi r^2 d`); a counterbore, blind and through; a countersink as a frustum over a
  cylinder (right angle blind, 60 degrees through); an oblique through hole at 30 degrees
  (`pi r^2 t / cos`); a coaxial through hole in a cylinder body (`pi (R^2 - r^2) h`); a
  rectangular pocket, a round pocket equal to the blind hole of its size, a pocket with an
  island; every `Extent` from a slot (blind, symmetric half outside, both, through, through
  both); a cut across the whole body gives two solids of the right volume. Refusals each by
  cause: zero, negative, NaN diameter; infinite depth; counterbore not wider or not
  shallower; angle 0, pi, negative, NaN; cone deeper than the blind depth; a hole and a
  cut that miss; a pocket facing out; a profile at another resolution. Hole parameters
  round trip and give distinct keys. Every result is the same twice and leaves its input
  unchanged.
- `tests/up_to.rs`, 9 tests. Slab stop (`16 x 20`); nearest of two in either order; a stop
  behind the profile ignored; the base among the stops; a drum stop (`4 (40 - (a sqrt(64 -
  a^2) + 64 asin(a/8)))` with `a = 2`); a sloped stop (`16 x 12`); a ring profile (`48 x 20`);
  the result united with base and lid (`1000 + 4000 + 320`); refusals `PartlyClear`,
  `NothingWithin` (beside, and beyond reach), `PartialShadow`.
- No difftest: the pin has no comparable function.

**Work.** Existing paths: none change (`without`'s signature only). New code, 4-case sample
(optimised dev profile): simple blind hole 24 Boolean work units, 2.4 ms; counterbore 26,
2.7 ms; countersink through 59, 2.7 ms; `extrude_to_next` slab stop 164 (Boolean plus
side pieces), 1.9 ms. Measured with a throwaway timer, not committed.

**Open.** A drill-point bottom (conical floor) for blind holes; threads and tapped holes as
data, not geometry. A `Params` record for the profile-bearing features (needs a `Region`
record in scx-record). `extrude_to_next` for an extension of a surface is still FE2's
`to_next` only. A buried tool (a cavity) is not refused. A merge-with-the-stops option for
`extrude_to_next` (the caller unites today).
## CD2 as built (11-30)

`scx_cadir::read(model, gaps, cx) -> Result<Read, ModelError>`: each body, each region in one
pass (R22), into a closed solid or a sheet through the shared finishing step
(`scx_step::assemble`), checked as the STEP build checks its bodies (`scx_check`, import scope).

### What landed

- `scx-step/src/carriers.rs` (new, public): `curve(entity, &Curve)` and
  `surface(entity, &Surface, &mut Recognize)`, the STEP build's own Part 42 carrier conversion
  behind a front-end-neutral facade (errors mapped by `NotMade::at`, which `build.rs` now uses
  too). `Recognize` became a public struct; `Recognition::new` added (the type is
  non-exhaustive). The STEP path does the same work in the same order: none added.
- `scx-cadir`: `key` (`Kind`, `key(kind, index) -> u64`, `entity`, `Model::id_of`), `cause`
  (`ModelError::{Unit, Tolerance}`, `Cause` with 14 typed variants, `PlacementFault`), `index`
  (one hash per id per kind; a repeated id resolves to `Ambiguous`, never to the first),
  `carrier` (placed carriers resolved to rigid copies, memoized, iterative, cycles caught by a
  busy mark; base carriers scaled to millimetres and checked finite), `read` (the reader).
  `Body` gained `name` and `placement`; `Region.shells`' doc says first outer, rest voids.
- Per body: a wire body is refused (`Cause::Wire`); a body placement must be rigid and is given
  back in millimetres, not applied. Per region: ownership and once-only checks on every region,
  shell, face, loop and coedge; a fault refuses the face it is in (`Refusal { face, cause }`),
  and a region with a face refused is a sheet of the rest. Wire edges and free vertices of a
  shell come back as `unread`. Each face, edge and vertex comes back keyed by its `u64` key.
- `Gaps::Closing` mirrors STEP's `build_closing_gaps`: when the build is unfinished, not
  orientable, waiting on a pcurve fit, or a sheet with open edges, the faces are rebuilt one
  shell per face with the allowance as join distance and sewn (`sew`), reusing phase 1's
  decisions (no second read).

### Decisions (JUDGED)

- **One carrier conversion, STEP's (G1).** For: STEP parity is structural; ~700 lines not
  duplicated; one place to fix a carrier. Against: cadir's front end speaks Part 42 vocabulary
  (it builds `scx_p21::part42::geom` values) and gains edges to p21, curve, surface, num and
  check. Rejected G2 (a cadir copy of `geom.rs`): two conversions drift. Adversarial: "the
  facade makes scx-step's internals public API" — only two functions and `Recognize`, whose
  fields were already the build's inputs; the rest stays crate-private.
- **Caps become ownership and once-only checks.** The pin's `MAX_*` caps bound work on hostile
  input; here every entity is visited at most once per owner and refused on a second listing
  (`Twice`) or a foreign owner (`Owner`), so the work is linear in the model with no number to
  tune. Placed chains are followed iteratively (100 000 deep in a test). Adversarial: "a model
  of 10⁹ faces is still read" — yes, linearly; the caller bounds its input size, as for STEP.
- **Rigid within 64 ε, no snapping.** Columns square and of one length within 64 ε (the pin's
  `SIMILARITY`), determinant positive, scale 1 within 64 ε; otherwise `NotSimilar`, `Mirrored`
  or `Scales`. The matrix is used as given; nothing is rounded to an exact rotation.
- **Uncertainty:** the region's largest face tolerance, else the model's, in mm when > 0, else
  absent; the allowance is `assemble::allowance` of it, as STEP.
- **Collapsed edges** (an edge with no curve) join their vertices by union-find (lower index
  kept, so the result does not depend on face order) when within the allowance, recorded as
  `Joined`; farther apart the face is refused (`Collapsed`). A loop of only collapsed edges is a
  point bound. The pin's lesson, kept.
- **`General` bodies** are solids when every edge is used exactly twice, else sheets.
- **An assembler failure refuses the region** (`Cause::Build`), with no retry (R22).

### Sources

The pin's `solidcore-cadir` (`lib.rs`: caps, `SIMILARITY`, collapsed-edge join, region
tolerance, wire bodies skipped) for lessons only; cadmpeg-ir 0.6.12 `topology.rs` (Apache-2.0)
for CADIR's shell and region conventions; ISO 10303-42 via scx-step's conversion; OCCT's
`ShapeFix_Wire::FixSmall` documentation for the treatment of degenerate (collapsed) edges as a
vertex merge within tolerance; Tarjan's union-find with path compression.

### Tests and work counts

- `scx-cadir/tests/read.rs` (15, new): unit cube 8/12/6, volume 1, solid, clean; same cube in
  inches is 25.4³; `General` cube is a solid; body placement given back in mm and each bad
  placement its fault; a seamed cylinder πr²h under the identity and a turned, translated
  placement (all carriers `Placed`); a cone stays a cone (frustum closed form, nothing
  recognized); a dangling surface refuses one face and leaves a five-face sheet; nine hostile
  references each their own cause; a face listed twice; bad unit and tolerance refuse the
  model; wire body and placement cycle; 100 000-deep placed chain; split tetrahedron joined at
  gaps 0 and 1e-9 (volume 1/6) and refused at 0.5; a cube read here, written to STEP and read
  back, every face `same_content`; `Closing` leaves a closed cube unchanged and sews an open one.
- Timing (release, main box, throwaway harness not committed): an n×n-faceted box reads in
  0.81 ms (6 faces), 64 ms (384), 150 ms (1 536), 517 ms (6 144): ~100 µs per face, linear.
  STEP import of the same bodies: 0.62, 34, 143, 492 ms; the reader costs what the STEP build
  costs, the finishing step and check dominating both. The pin's `read_bodies` on cadmpeg's
  unit cube: 0.22 ms (it does not run the import check). The converter's copy, measured as a
  deep clone (the `CadIr` cube 7.6 µs, the `Model` cube 7.7 µs; 6.3 ms at 6 144 faces), is 3.5 %
  of the pin's read and ~1 % of ours.
- Work added to the STEP path: none (the same mapping through `NotMade::at`).
- Checks: fmt clean; `clippy -p scx-cadir -p scx-step --all-targets -D warnings` clean;
  nextest scx-cadir plus scx-step lib, analytic, nurbs, synthetic, assemble, write: 114 passed;
  `xtask lint`: passed. Difftest and wasm not run (neither covers these crates).

### Open

- Not read: an edge's `Bounded` interval (the curve between its vertices is used), edge and
  vertex tolerances, NURBS `periodic` flags (the knots are taken as written).
- A failed finishing step refuses the whole region; a per-face fallback would be a second
  decision on the same entities, against R22.
- Angular tolerance is still absent from `Model`.

## FE6c as built (11-30)

Branch `fe6c`, in `scx-features` (own module `toothed`; new edge to scx-teeth, below it in layers.txt).

**Built.** `gear(&Gear { teeth: Teeth::{External(&RackCut), Internal(&InternalGear)}, fill, frame, width, within }, cx)`
returning `ToothedBody { body: Featured<NoItems>, bound, teeth, segments }`. **Unified with FE4 (after merging
FE4):** FE4 also landed a public `spline_body(&Spline, cx)` over TE8's numbers; FE6c's own outline-level
`spline_body`/`SplineBody` were removed, so there is one public spline-body name and signature (FE4's). The
shared piece is the crate-private `toothed::solid(outline, Fill, frame, [width, within], cx)`: FE4's
`spline_body` builds its shaft (`Fill::Within`) and hub (`Fill::Around`) through it and `gear` through
`toothed`, which adds the size checks, the `CurvedPieces` refusal and the contract. FE4's cut path keeps its
own `loop_of`/`region`/`tool` (its tool is a ring, not a body). One construction: `scx_teeth::section::outline_loop`
(every tooth turned by the exact turn), a `Region` with the `Fill` (`Within { bore }`: the loop, a bore as a hole;
`Around { outer }`: a circle with the loop as its hole), `scx_make::extrude` from 0 to `width`, then `exit` with
`Contacts::Refused`. Typed `ToothedCause`: `Size { what: Measure, value }` (Params), `CurvedPieces { count }`
(Unsupported, Params), `Teeth`, `View`, `Make`. `gear` has no pin source.

**Decisions (proposed rulings).**
1. *Fill is independent of the outline.* For: the outline says which way the teeth point, not which side is
   material (a hub's outline filled `Within` is the broach plug; an external outline `Around` is a shaft-shaped
   hole). Against: a caller can pass a mismatched pair; the planar layer refuses a bore or rim that meets the
   outline (`Make`). Accepted.
2. *Involute outlines are refused, not approximated.* `scx_make::extrude` makes lines, arcs and circles only; the
   involute flank and root fillet are cubic spans of `Piece::draw`. On the coordinator's note (MK18 is adding
   curved walls) the body is refused as `CurvedPieces` before anything is drawn. For: no tapers or chord
   approximations. Against: gears are not buildable until MK18. A working cubic-wall extrusion was built and
   measured here (a Bezier rim edge per span, a wall on `Surface::Procedural` extrusion, line pcurves in the unit
   square; closed-form areas by Green's integral matched) and then removed, so MK18 owns the one implementation.
3. *No `Params` record.* The outline is not a plain record; as for FE6a's profile features, a record needs the
   outline's own record first.

**Sources.** 79 §5 (TE3, TE4, TE9) and the `scx_teeth` API; 86 FE4/FE6a as built; no other kernel read.

**Truths and tests** (4 unit tests in `src/toothed.rs` through `toothed`, which FE4's body shares via `solid`, and 1 integration test in `tests/toothed.rs`; FE4's own tests pass unchanged). Straight spline with root rounds and round tips, plain and
tilted frames, with and without a bore: volume = (exact Green area - bore) x width to the mass error; faces =
`2 + teeth x segments (+1)`, so the teeth are read back from the faces, planes and cylinders counted by the
outline's lines and arcs. A serration filled `Within`, and a straight hub filled `Around` a rim (`pi R^2` less the
opening). Refusals by cause and stage (width, aim, bore, rim sizes; a bore or rim meeting the outline). Involute
external and internal gears refused as `CurvedPieces` with the tooth's curve count. Every result the same twice.

**Work.** No existing path changes. New: a 6-tooth straight spline body 0.15 s in the test run (debug-optimised).

**Open.** Involute gear and spline bodies **wait on MK18**: when `extrude` takes cubic spans, remove the
`CurvedPieces` check and add the involute truth (volume against a polygon of `Outline::points` within the two
bounds; tooth count from faces; internal gear around a rim); a first try showed two runs of the same involute body
not `same_content`, to be checked with MK18's walls. Helical gears (a sweep of the outline) and a `Params`
record.

## CD3 as built (11-30)

`scx_cadir::write(&Brep, cx) -> Result<Written, WriteError>`: a body into the neutral `Model`, in
millimetres, the inverse of `read`. `Written` carries the model, the faces, edges and vertices
written with their ids, and `approximations`.

### What landed

- `scx-cadir/src/write.rs` (+ `write/carrier.rs`, `write/error.rs`). Topology follows STEP's
  writer: a solid region is a `Solid` body (outer shell first, voids after, told apart by
  `scx_mass::volume_sign`); sheets are one `Sheet` body; faces are written with normals out of
  the material and loops counter-clockwise about them; a pole's collapsed edge is left out and a
  loop of nothing else is a `Boundary::Vertex`. Edges are `EdgeCarrier::Bounded` (the interval
  the edge runs, which the reader does not yet read). Edge, vertex and face accuracies become the
  model's per-entity tolerances; the model tolerance is the body's resolution.
- `scx_step::carriers::{to_part42_curve, to_part42_surface}`: the STEP writer's own conversion
  made public (reversed conics, a cone that narrows, and whether the face's normal agrees with
  the carrier's), so the model's carriers are written exactly as a STEP file's are.
- `scx_surface::Generator` and `Revolution::generator`, `Extrusion::generator`: read access to
  a procedural surface's generator curve. Additive.
- `WriteError` (6 typed causes, kind and name): `Curve`, `Surface`, `Unbounded`, `NoOuterShell`,
  `Sign`, `Dangling`.

### Decisions (JUDGED)

- **Exact where the model has the definition (Q5).** A revolution or extrusion whose generator
  is a line, a circle, an ellipse with square semi-diameters or a NURBS curve is written as
  `Revolution` / `Extrusion` with its profile curve: zero deviation. For: no approximation to
  certify, the reader gets a procedural kind back. Against: a reader that lacks them gets nothing
  usable; the reader here converts both through STEP's `geom` so the same recognitions apply.
  Adversarial: "write every procedural surface as a net, one rule": loses exactness for the
  common case and adds a bound that is then nonzero for no reason.
- **Every other procedural surface as its net, bound recorded, not 16 samples.** A sweep, blend,
  offset, in-volume, draft wall, or a conic generator not in square axes is
  `Procedural::net()`, which `Procedural::bound()` certifies against the definition at the same
  parameters (rounding included). It is recorded per surface in `Approximation { face, of, bound,
  within_aim }` and added to the tolerance of each face on it when above the model's tolerance, so
  a reader that sews with tolerances sees it. An infinite bound (unproven blend) is
  `WriteError::Unbounded`, not written. For: a certified number the application can display and
  a reader can honour. Against: the net's uv is the definition's, but a reader that re-fits
  pcurves does so on the net; the bound is on the surface, not on pcurves.
- **Bounded intervals always written.** For: a reader that reads them (not ours yet) gets exact
  trims. Against: redundant with vertices for ours.
- **Ids are counters** (`b0`, `f3`, ...), deterministic in the body's order.

### Sources

STEP writer (`scx-step/src/write`) for orientation and edge conventions; cadmpeg-ir 0.6.12 shapes
(Apache-2.0) for the shell/region layout; ISO 10303-42 for the carriers. The pin's `write_body`
(`D/write.rs`) for lessons only (it samples procedural surfaces; here the net is certified).

### Tests and work counts

`scx-cadir/tests/write.rs` (4): box (8/12/6, volume 24), cylinder pi r^2 h, sphere 4/3 pi r^3 and
frustum closed forms (each read, write, read with equal counts and volume to 1e-9); cavity (one
region, two shells, volume 216 - 8); screw (procedural walls as nets, finite bound within the
resolution recorded, read-back volume within 1e-6). Existing 19 cadir tests and 42 step tests
pass. Work added to existing paths: none (a re-exported function, additive accessors). New code
cost: linear in the body's entities; the screw case (net clones) dominates its 9 s test, which is
the screw build itself.

### Open

- No test builds a revolution or extrusion face by the exact path (no constructor in scx-make
  yields one outside screw); the arm is exercised only by `Generator` mapping, not a round trip.
- Pcurves are not written (the model has none); the reader refits.
- A conic generator with non-square conjugate diameters is written as its net, not normalised
  to principal axes.
- Wire bodies are written as a `Wire` body but not round-tripped (the reader refuses them).
## FE4 as built (11-30)

Branch `fe4` (seed `9b85c52d`). `scx-features` gains `shaft_spline` and `spline_body` (`shaft_spline.rs`) and the parameter record `Spline` (`spline_record.rs`); `scx-teeth` gains two public additions (`SplinePlan::{shaft, hub}`, `asked_major_radius`). Sources: the pin's `O/shaft_spline.rs`, `cmd/shaft_spline.rs` and `eval_shaft_spline.rs` (reference and lessons), TE6/TE8 as built (79 §37-38), FE6a's cut shape (one tool body, one subtraction, then `exit`); no other kernel's code, no new paper.

**This is a clean sub-step, not the whole row.** The straight-sided and serrated kinds are built end to end; involute teeth are refused with the named cause `Unbuilt::InvoluteWalls`; master spline, cutter and the spline's own chamfers are refused as `Unbuilt::{Master, Cutter, Chamfer}`.

**API.**
- `shaft_spline(body, &Spline, Place, cx) -> Result<(Featured<NoItems>, Fit), FeatureError<SplineCause>>`; `Place::{Shaft(Seat), Bore(Seat)}` (replaces `bore`/`outside`/`back`/`at_end`: the seat's `SeatFrame` carries the end and `Inward`); `Seat { face: RoundFace, frame: SeatFrame }` from TE8's `seat_frame`. On a shaft the tool is a ring (outer circle just past the shaft) with the shaft's outline as its hole, so it removes exactly the tooth spaces; in a bore it is the hub's opening as a plug. One `extrude`, one subtraction. The tool starts `tool_margin(depth)` before the free end and ends at the length (no margin at the far end: the teeth never run past the face).
- `Fit::{Exact, Adjusted { asked: Option<f64>, used }}`: where the numbers leave the size out or give the shaft's own to a few places (`same_size`), the shaft's radius is used and the feature says so. Another size is `SizeMismatch` (the pin turned the shaft down or built it up first; that is a separate feature step, not a hidden one).
- `spline_body(&Spline, cx) -> SplineBody { shaft, hub }`: the outline extruded along +z from 0 to the length; the hub is its outside circle with the opening as a hole. `Changes::made`, then `exit`.
- `Spline { numbers: SplineNumbers }` is the canonical record (R24): TE8's tagged numbers written as tags and `f64`s, an absent number written as absent. `pin_record(numbers)` writes `PIN_DEDENDUM = 0.85` into an involute record that omits the dedendum, the coordinator's note on TE8's 0.9; a record of this crate is never run through it.
- `SplineCause::{Plan(PlanError), Outline(ViewError), Unbuilt(..), TooLong, SizeMismatch, BoreTooWide, NoPart, Frame, Cut(CutCause)}`; `PlanError::change()` still names the number.

**Finding (the reason involute is not built).** An involute outline is cubic spans plus arcs and lines. `scx_make::extrude` refuses cubics (`Unsupported::Segment`); `scx_taper::extrude`'s general path takes cubics but refuses the corner between a flank and a tip arc (`Seam`). Trying the straight case there (a draft of 0 moves no joint, so a seam is the vertical through the corner) removes the `Seam` and then gives `Undecided` from `walls_apart`, which has no proof for walls that meet only along that vertical. I reverted the experiment. The fix belongs in `scx-taper` (a zero-draft seam and its apart certificate) or in `scx-make` (NURBS walls for cubic spans); it is the one item that unblocks involute here.

**Decisions (proposed for ruling).**
1. *Reuse the plan's exact outlines in the feature (`SplinePlan::{shaft, hub}`).* For: no second construction of an outline, so the cut and the plan cannot disagree. Against: the plan struct grows by two `Outline`s (clone of one tooth's pieces). Alternative: rebuild from numbers in the feature (a second planning call, doubling cost).
2. *Refuse another size than the shaft's own (`SizeMismatch`) instead of turning the shaft.* For: a feature that changes the part's diameter silently is the pin's surprise; the caller can make that cut first. Against: the pin's one-step workflow needs two features.
3. *Defaults live in TE8; the pin's 0.85 is written only at the record boundary (`pin_record`).* For: one place for the standard (0.9), old designs keep their root. Against: a caller who forgets `pin_record` gets 0.9 for an old record.
4. *Unbuilt parts are named refusals, not ignored.* For: no silent drop of master spline, cutter or chamfers. Against: the feature is partial.

**Tests** (`tests/shaft_spline.rs`, 10): cut volume `length (pi r^2 - outline area)` on a shaft and in a bore (the area is the planar layer's, independent of the Boolean); the size left out gives `Adjusted` and the same volume; `SizeMismatch`, `TooLong`, `BoreTooWide`, the named `Unbuilt` causes, the plan's refusal naming a number; bodies are `length x area` (shaft) and `length (pi od^2/4 - hub opening area)` (hub); same twice; `pin_record`; record round trip and canonical bytes for a straight and an involute record with a master spline, cutter and chamfer. The pin's 13 inventory rows (all planning helpers or numbers: `plan`, `fit_to_shaft_within`, `module_for_major_radius`, seat, chamfer and section helpers) are TE6/TE8's tests already; the feature rows are the cut and body truths above. No test removed or weakened.

**Work.** No existing path does more work: `SplinePlan` moves two outlines it already built into the struct, and `asked_major_radius` was private. New code: the cut of a 6-tooth straight spline on a 30 mm shaft runs in about 10 ms in the test (tool extrude plus one subtraction, optimized dev profile; throwaway timing from the test run, not committed).

**Checks.** `cargo fmt`; `cargo clippy -p scx-features -p scx-teeth --all-targets -- -D warnings` clean; `cargo nextest run -p scx-features -p scx-teeth`: 158 passed; `cargo run -q -p xtask -- lint`: passed. scx-num/algo/nurbs untouched (no wasm check); difftest not touched (scx-teeth's compared planning is unchanged).

**Open.** Involute walls (above); master spline (needs a pair's replaced period as a loop, not only `Body`); cutter-ended spaces (`cutter_section` swept about the cutter axis); the spline's own chamfers (`chamfer_section` tools); turning the shaft to size; runs through an end chamfer or round the part already has; the UI's pick and measure helpers; a difftest entry.
## FE6b as built (11-30)

### Built

- `scx_features::pattern(body, &Pattern, cx) -> Result<Featured<Skip>, FeatureError<PatternCause>>`.
  A `Pattern` is a `Seed` and a `Layout`. All the instances' tools go into ONE `boolean_all`:
  - a cut subtracts their balanced union from the body;
  - a boss (`Op::Join`) unites the tools in one `boolean_all` Union, then makes one union with the body, so the changes stay against the input body.
- Seeds:
  - `Seed::Hole`, `Seed::Pocket` and `Seed::ExtrudeCut` reuse FE6a's tool builders. The frame or plane is mapped per instance.
  - `Seed::Tool { body, op }` takes any tool body, copied by `Draft::transform`.
- Layouts:
  - `Linear { step, count }`.
  - `Grid { steps, counts }`, indexed `i + counts[0]·j`.
  - `Circular { origin, axis, count, spacing }`. `Spacing::Fill` is a full turn; `Step(angle)` is a fixed angle.
  - `Path { start, legs, count, spacing, orient }` over `Leg::Line` and `Leg::Arc`, placed by arc length.
    - `Fill` on a closed path gives L/n; on an open path it gives L/(n−1).
    - `Orient::Fixed` only translates.
    - `Orient::Follow` turns by the rotation-minimising frame. It is exact on lines (no turn) and arcs (about the arc axis). At a corner it takes the least turn between the two tangents, and a corner instance takes the leg after it.
- `Layout::maps` returns the placements (instance 0 is the identity) so a caller can show them.
- FE6a's `hole`, `pocket` and `extrude_cut` are each split into a crate-private `tool` builder plus the same single `subtract`. There is no behaviour change; FE6a's cut and up-to tests pass unchanged.
- Typed causes:
  - `PatternCause { Count, Step, Axis, Spacing, Leg{leg, fault: LegFault}, PastEnd, Map, Coincident{first, second}, Instance{instance, cause: CutCause}, Transform, Unbounded, Boolean, Misses }`, where `LegFault` is `Short`, `Axis`, `Angle`, `OffPlane` or `Reverses`.
  - The report's skipped items are `Skip::Clear`.
  - Layout and coincidence faults are refused at `Stage::Params`, an instance tool at `Stage::Tool`, and a Boolean at `Stage::Boolean`.

### Decision: instances are a set (proposed ruling)

The result is the body less (or united with) the union of the instances.
- **Overlap.** Overlapping or touching instances are united first. That is no error.
- **Misses.** An instance that misses the body changes nothing, which is no error.
  - A cut instance whose box is clear of the body's box is left out of the Boolean. It is reported as `Skipped { item: index, round: 0, cause: Skip::Clear }`.
  - Boss instances are never left out: a floating boss is its own solid, visible as a region.
  - A pattern that changes nothing at all is refused as `Misses`, which extends FE6a's ruling that an empty cut is `Misses`.
- **Coincident placements** (two maps that agree on three probes within the zone) are refused at Params with the first such pair. A repeated circle such as `Step(2π/3)` with count 4 is a layout error, not a silent double cut.
- **Contacts:** `Contacts::Refused`, as for FE6a.

For:
- It is what a user means by a pattern. The result is independent of instance order and of the grouping inside `boolean_all`.
- Overlap costs nothing extra.
- A miss never fails a pattern that cuts elsewhere, so a row running off an edge just works (4.5 holes; test).
- The skip by box is exact as far as it goes (clear boxes cannot touch) and is free.
- Refusing coincident maps catches the one layout mistake whose result would look right but whose changes would name a face twice.

Against:
- Misses whose box overlaps the body's box (a hole in the gap of a U) are not named; they change nothing and are not reported.
  - Naming them exactly needs either `scx_boolean::merge`'s cell membership (1.4-2.3× the work, per its docs) or one interference test per instance.
- Refusing at Contacts refuses instances that touch one another only along an edge (two holes tangent along a line).
- The coincidence sweep is O(n log n + pairs within the zone along x). It is not a hash, so a pathological column of instances costs O(n²) probe comparisons. Each comparison is cheap next to a Boolean.

Adversarial check:
- *"Skipping clear instances changes the result."* It does not: a tool clear of the body's box cannot remove material, and the test with one instance off the edge matches the closed form.
- *"Bosses should be skipped too."* No. A boss that floats is real material the user asked for. Dropping it would silently change the volume. The test with 5 bosses keeps the fifth as a third region.
- *"One Boolean hides which instance failed."* Partly true. A tool that cannot be made is named by its index (`Instance`, `Transform`, `Map`). A Boolean failure is the Boolean's, as for any one-shot n-ary Boolean.
  - Retrying instance by instance would be a second decision on the same entities (against R22).
  - Doing so would also forfeit the cost win below.

Sources:
- 86 §3.4-3.5 and the FE1/FE6a rulings.
- The docs of `scx-boolean` `nary.rs` (balanced tree) and `merge.rs` (cell membership, its cost).
- The public documentation of commercial CAD patterns. Linear, circular and curve-driven patterns are common, and some systems skip failed instances rather than failing the whole feature. Multi-tool Boolean entry points are a kernel norm. This was general knowledge only; no text was copied.
- Rotation-minimising frames (Wang, Jüttler, Zheng and Liu 2008). They are exact for lines and circular arcs, so no double reflection is needed here.
- The pin has no pattern feature, so there is no difftest row.

### Work: one `boolean_all` against N sequential Booleans

Throwaway harness (not committed), debug build on the build box. The body is a 100×100×20 block.
- Holes: a grid of N through holes, ⌀4 at a 10 mm pitch.
- Bosses: a grid of 4×4×3 blocks.

The sequential runs apply `hole` N times, or a one-instance join N times, to the growing body. Work is the Boolean's budget units (`report.work`). Both results have the same volume and face count.

| case | pattern work | sequential work | ratio | pattern time | sequential time |
|---|---|---|---|---|---|
| 4 holes | 146 | 176 | 0.83 | 2.8 ms | 4.7 ms |
| 16 holes | 602 | 896 | 0.67 | 8.2 ms | 38 ms |
| 64 holes | 2 570 | 6 656 | 0.39 | 40 ms | 638 ms |
| 4 bosses | 449 | 464 | 0.97 | 2.2 ms | 4.1 ms |
| 16 bosses | 1 877 | 2 240 | 0.84 | 8.9 ms | 38 ms |

- The pattern's work is about 40 units per hole, roughly linear in N. The sequential work per step grows with the body (104 per hole at N = 64).
- Time follows the same shape, from 1.7× faster at N = 4 to 16× faster at N = 64.
- Making the tools is not in `report.work`; it is the same N tool builds on both sides.
- Work added to existing paths: none. FE6a's three functions call the same tool and the same single subtraction as before.

### Tests

`crates/scx-features/tests/pattern.rs` has 15 tests. Every one runs the pattern twice and asserts the same body, changes and report, and that the input is unchanged.

Closed forms:
- 4 holes in a row remove 4πr²·20, with 6 + 4·(faces per hole) faces.
- A 4×3 grid of pockets.
- A Fill circle of 6 holes.
- Two overlapping holes remove two discs less the lens.
- A row off the edge removes 4.5 holes and gives `skipped == [(5, Clear)]`.
- A pattern that misses everywhere is `Misses`.
- `Step(2π/3)` with count 4 is `Coincident{0, 3}`.
- 4 and 5 bosses: V + n·48, with 2 and then 3 regions.
- A tool slot copied round an axis.

Layout geometry:
- Line plus arc: points and tangents by arc length, `Fixed` and `Follow`, maps rigid.
- A corner takes the least turn.
- Holes along a path cut 4 cylinders.

Refusals and causes:
- Every layout refusal gives its own cause.
- Cause kinds and names.
- A pattern of one equals `hole` (same content, same changes).

### Checks

- fmt clean.
- `cargo clippy -p scx-features --all-targets -- -D warnings` clean.
- nextest of `scx-features` binaries pattern, cuts and up_to: 37 passed.
- `xtask lint`: passed.
- Difftest and wasm not run (no pin equivalent; scx-num, algo and nurbs untouched).

### Open

- Name misses inside the body's box. Options are a face-box prefilter plus `scx_bodyq::classify_point` on one interior point per tool, or `merge` cells when exact naming is wanted.
- A `Params` record for `Pattern`. It needs a `Region` record for pocket and extrude-cut seeds.
- Explicit placement lists (`Layout::Maps`) and per-instance skips chosen by the user.
- Charge tool making to the budget.
- `Contacts::Radial` for instances that touch along an edge.

## IS3 as built (11-30)

**What was built.** `scx_import_sc::open` (new `open.rs`), with a dependency edge to
`scx-stitch` (below the crate in `layers.txt`).

- `open(&Brep, Trust, &mut Cx) -> Result<Opened, OpenError>`. `Trust::{Exact, Heal}`.
- `Opened { body, index, changes, report, stitched, forms, stored, fitted }`. `index` is a
  `RecordIndex` (IS2's `Index`, with `face_of`, `edge_of`, `vertex_of` and `site_of`, so it reads
  back both ways). `changes` maps the build's ids through a stitch and is empty when nothing was
  sewn. `report` holds the raises, their `AccuracyRaised` warnings and the work charged.
- `OpenError { site: Option<Site>, cause: OpenCause::{Build, Finish, Stitch} }`, with computed
  `kind()` and `name()`.
- `build::build_as(.., Layout::{Record, Sheets}, ..)`. `build` is `Layout::Record`. `Sheets`
  builds every shell as an open sheet, so a heal can hand the faces to the stitch. For this the
  record check gained `validate_sheets`, which skips only the check of where shells sit among
  their regions. The topology check now takes a `regions` flag.
- To free the name, IS1b's `record::open` / `OpenError` are renamed `record::read` /
  `ReadError`.

**Flow.**

1. Build as recorded, then finish.
2. Under `Exact`, any failure is refused, with the record site of the entity the kernel names.
3. Under `Heal`:
   - A geometry failure that a measured raise answers is raised, and the draft is finished
     again.
   - A structure failure (a shell its regions misplace, faces turned against their neighbours,
     an open edge in a closed shell) is built again as sheets. Each sheet is settled the same
     way, then sewn with `Want::Solid` if the record has a bounded solid region, otherwise
     `Want::Sheets`.
   - Anything else is refused.

**Rulings** (proposed, for review). Each has a For, an Against and an adversarial check.

1. *Tolerances: a recorded tolerance past the zone is a stated accuracy of half of it.* This
   applies to vertex and edge tolerances. A tolerance within the zone (plus 1e-6 of it for
   rounding) states nothing. The body tolerance has no kernel field and is not carried.
   - For: the record's tolerance is SMLib's gap diameter, and the kernel's `Accuracy` is a
     radius about the exact entity, so half is the same claim. `Basis::Stated` says the producer
     claimed it, as scx-step does for a file's uncertainty. The finish then checks the claim
     instead of trusting it.
   - Against: a producer that writes a loose tolerance everywhere gets loose entities everywhere,
     with nothing measured. Half assumes the diameter reading. If SMLib meant radius, every
     claim is half what it should be, and such records fail `Exact` where the pin opened them.
   - Check: a vertex with tolerance 1e-3 under a 1e-6 zone opens with a stated accuracy of
     5e-4 (`a_tolerance_past_the_zone_is_a_stated_accuracy_of_half_of_it`). Over the corpus,
     the one record the IS2 baseline refused as `pcurve OffSurface` (`fillets/851-fillet-top-front..`
     b27) opens. The other outcome changes have pole causes (ruling 2).
2. *Poles become the kernel's collapsed edges at pole joints.* On a sphere, cone or horn torus,
   where a loop passes a pole (its pcurve jumps along the pole's line with no edge, as the pin
   writes it), the build inserts a collapsed edge at the pole vertex. This is scx-step's
   `pole_joint` / `PcurveWriteError::PoleNeedsEdge`. The retry stops after as many inserts as
   the loop has joints. A vertex loop at a pole that an edge loop of the face passes through is
   that joint's collapsed edge, so it is folded in. A vertex loop at a pole that no loop passes
   would need a seam the record does not have, and is refused as `BuildCause::PoleVertexLoop`
   (Unsupported).
   - For: this is the kernel's single form for a pole (IS2's Open), produced the way the STEP
     reader already produces it, so no second rule exists.
   - Against: a pole is found by distance (within the vertex's accuracy or the zone), not by
     the record saying so. A vertex near but not at a pole on a very small sphere could be
     taken as one.
   - Check: a cone whose loop jumps along its apex opens `Exact` with 3 edges (seam, circle and
     the inserted collapsed edge) and the volume `pi/3` to 1e-9
     (`an_apex_the_record_passes_with_no_edge_is_a_collapsed_edge`). The corpus has no vertex
     loops at all, so the refusal is reached by no recorded body. Against the IS2 baseline
     (work counts), 10 of its 11 `pcurve Winds` refusals open (drill tips and countersinks are
     cone apexes; sphere fillets pass sphere poles), as do its 2 `pcurve Fit` refusals.
3. *A heal raises by measure, once per entity, else stitches; nothing is repaired (Q14).*
   - A curve or use end off its vertex raises the vertex to the measured gap.
   - A pcurve off its edge raises that use's bound, which is what the check compares against,
     not the edge's accuracy. The raise is reported on the face.
   - All raises are `Basis::Measured`, as scx-stitch raises what it merges.
   - The kernel reports one sample at a time, so a re-raise is allowed while the measured gap
     grows, at most 16 times per entity. The `Raise` keeps the first `before` and the last
     `after`. An entity found off again by no more than its raise is refused.
   - Structure failures go to the stitch (86 §7.5). Loop orientation, pcurve shape (`LoopOpen`,
     `Winds`) and backward sheet faces are refused.
   - For: every raise is a measured number, so a heal never claims more than it found. One
     path (stitch) handles topology, as review-86 asked.
   - Against, and the adversarial check: R22 says one decision per entity in one pass with no
     rounds. The re-raise loop is rounds, bounded at 16 but still rounds. The fix is a measure
     in scx-brep that returns an entity's worst gap over all its samples, so the raise is one
     pass (Open). Bounded and deterministic (the order is the kernel's check order) is the
     reason it is accepted for now. A second objection: a raised use bound makes the face
     looser for later operations. That is the honest state of the record, and the warning
     names it.
   - Check: a vertex 1e-4 off its edges is refused `Exact` and raised once under `Heal`, to a
     measured accuracy of at least 1e-4. A face turned against its neighbours is refused
     `Exact` (`ShellRegions { closed: false }`) and under `Heal` is stitched into a solid with
     the tetrahedron's volume. In the corpus, `fillets/851` b27 has a pcurve 1.37e-5 off its
     edge against a 1e-5 bound. It is refused `Exact` and opens under `Heal` with one raise.
4. *`Changes` are the stitch's.* The build creates entities with record positions as ids
   (R21). Only a stitch merges or turns anything, and its `Changes` are returned. A raise
   changes no id.
5. *The pin's 10 corpus rows* (`solidcore-record/tests/kernel_cases_corpus.rs`): only row 3's
   record half is ported. It is the difftest `t_open_corpus`: for every distinct corpus record,
   the pin's serde and `validate_built` pass, and scx's tree → `from_value` → `validate` gives
   the same verdict, twice. Result: 1248 inputs, 1248 agree, 0 mismatches, 11.6 s.
   - The other nine check the rig's own data and the test's own checkers: replay identity, no
     duplicate entries, analytic volume scalars and intervals, rig-status handling, skipped
     comparisons, manifest file names, refusal markers, final references. scx neither owns nor
     reads that data, so they stay with the corpus and are not ported, on purpose: Open if the
     corpus moves here.
   - Opening each record (rather than only validating it) is `scx-difftest`'s example
     `open_count`, a measuring tool rather than a test, because of its run time (below).

**Corpus** (`open_count`: every distinct body record of the pin's kernel-cases corpus, opened
`Exact`, then `Heal` if refused):

| outcome | records |
|---|---|
| opened `Exact` | 1232 |
| refused `Exact`, opened `Heal` with one measured raise (pcurve off edge) | 1 |
| refused by both: backward sheet face (Unsupported) | 5 |
| refused by both: pcurve `LoopOpen` | 6 |
| refused by both: pcurve `Winds` | 2 |
| refused by both: loop orientation | 2 |
| total | 1248 |

The pin's `to_kernel` opens all of these. The 15 refusals are the kernel's stricter checks
(orientation, pcurve shape) or IS2's Unsupported (backward sheet faces). Each is a correct
refusal of a record whose geometry the kernel cannot verify, not a wrong body. Repair is Q14.

**Work counts** (light slot on the build host under load near 38; release; throwaway timers
only, nothing committed).

- Opening against the pin's `to_kernel(trusted)`, on the 1232 records both open: scx 528.7 s
  against the pin's 1.006 s.
  - Seven fillet G2-corner records take 60–100 s each (`9-fillet-corner-r5..`,
    `every-box-corner..`, the two `report-fillet-g2-corner..`, ladder `07-fillets/015` and
    `019`). Three more take 2.9–4.4 s (a thickened spline revolve, a G1 patch, a vase).
  - The other 1222 records take 8.25 s, about 6.8 ms each against the pin's 0.8 ms.
  - The slow records are IS2's fitted-pcurve path, not IS3. A throwaway timer put 72–77 s of
    one record in a single `Draft::fitted_loops` call on one spline face, with 138,848 budget
    units charged. Budget does not follow time there (scx work over the corpus: 21,432,001).
    The pin reads the record's pcurves and fits nothing. Filed as a bug below.
- Before/after on the build path: IS2's build + finish at the seed (`db9f8d51`), same corpus,
  host and lane, with a throwaway line per record. It hit a 25-minute cap after 905 of the 1248
  records, stuck on ladder `07-fillets/015`, which IS3 opens in 100 s.
  - Outcomes on those 905: the baseline opened 885 and refused 20 (11 `pcurve Winds`, 5
    `LoopOpen`, 2 `Fit`, 1 `OffSurface`, 1 `PcurveOffEdge`). IS3 opens at least 13 of these
    20 exactly and heals 1. Outside `fillets/` (checked directory by directory), IS3 refuses
    only records the baseline also refused. IS3 has one `LoopOpen` refusal not yet located by
    name, which may be a `fillets/` record the baseline opened (Open).
  - Added work: the two `Fit` records (`9-fillet-corner-r5..`, `every-box-corner..`) were
    refused in 1.2–1.9 s and now open in 86–98 s. This is IS2's slow fit, now reached rather
    than failed. Both `report-fillet-g2-corner..` records already took 84 s in the baseline.
    So the slow fit predates IS3.
  - Fast records (under 2 s): the baseline took 12.8 ms each (900 records, 11.55 s; median
    0.16 ms). IS3 took 6.8 ms each. The host load differed between the runs, so this shows no
    slowdown from the new checks (the stated-accuracy pass, the pole search per analytic face,
    the regions flag), not a speedup.

**Tests.**

- 7 in `tests/open.rs`:
  - an exact record at both trusts;
  - a stated tolerance;
  - a vertex raise;
  - a turned face stitched;
  - a build refusal with its site;
  - determinism (opening twice gives the same body);
  - the cone's apex collapsed edge.
- 87 in the crate in all. The difftest `t_open_corpus` is new.
- The pin rows map as in ruling 5.

**Bugs found.**

- Slow fit (IS2, `scx-brep`): `Draft::fitted_loops` takes 60–100 s on the seven fillet
  G2-corner patches, and its budget charge does not track that time. The pin uses the record's
  pcurves there. Either give those uses the record's pcurve (as IS2 does where the edge has no
  form), or make the fitter's charge follow its iterations.
- The raise target: `PcurveOffEdge` is checked against the use's bound, not the edge's
  accuracy. A heal that raises the edge does nothing. Found and fixed here.
- None in the pin.

**Checks** (after merging main):
- `cargo fmt --check`: clean.
- `cargo clippy -p scx-import-sc -p scx-difftest --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-import-sc`: 87 passed.
- Difftest `open_corpus` and the `t_fillets` row, which also builds through `build`: 2 passed.
  `open_corpus` reported 1248 inputs, 1248 exact, 0 mismatches, 0 nondeterministic.
- `xtask lint`: passed, with 42 crates in layer order and 1367 headers.
- The wasm check was not run, because `scx-num`, `scx-algo` and `scx-nurbs` are untouched.

**Sources.**

- scx-step `assemble.rs` (`pole_joint`, `PoleNeedsEdge`), for poles.
- scx-stitch (`sew`, `Want`, raises with `AccuracyRaised`).
- scx-brep `check/geometry.rs`, for what is sampled and against which bound.
- The pin's `solidcore-convert` `to_kernel` and its healer, for the comparison and for what
  the pin repairs that scx refuses.
- The pin's `kernel_cases_corpus.rs`, for the 10 rows.
- No other kernel reads this record.

**Open.**

- A worst-gap measure in scx-brep, so a heal raises each entity once (R22) instead of
  re-raising while the gap grows.
- The slow fit above.
- The 15 refused corpus records. Backward sheet faces are IS2's Unsupported. Loop orientation
  and pcurve shape would be repair (Q14).
- A vertex loop at a pole that no loop passes (refused; none in the corpus).
- The body tolerance (no kernel field).
- The nine corpus rows that check the rig's own data, if the corpus moves here.
- Name IS3's sixth `LoopOpen` refusal and confirm it is not one the IS2 baseline opened.
- `Index` lookups are linear scans, which is fine for the 1–2 lookups an error needs. A map
  would be needed if callers walk a whole body through it.

## IS3b as built (11-30)

IS3's bug: seven fillet G2-corner records took 60-100 s each to open, against the pin's
1.1 s for the whole corpus, and the budget charge did not track that time (about 140k units
for 90 s).

**Cause (callgrind, one record).** 95 % of the time was in `nurbs_invert::invert`, called
by the pcurve fit's `InverseSource::foot` and by `seen_off`. Each call cut the face's Bezier
patches (`patches`, 22 %) and built a piece per patch (`Piece::new`, 70 %) before the tree
search began. The G2-corner face has about 123 x 125 cubic spans, so each call did about
15k patch setups and charged none of them. The fit asks once per sample, and `seen_off`
asks 64 times per call. The circle edges on these faces carry a `nurbs` form, so IS2's
`givens` passes them over and they are fitted with no given pcurve.

**Built.**

- `nurbs_invert`: `invert_in` takes the patches already cut, and `invert` cuts them and
  calls it. The search (`nearest`) and `farther_than` charge one unit per patch for the
  pieces they build, so the charge now grows with the face.
- `InverseSource::foot` tries Newton from the walk's warm start first (`local_foot`) and
  takes its foot when the foot is within `tol` of the curve's point. Elsewhere, and at the
  first sample, it runs the global search, with the face's patches cut once per source
  (`OnceLock`).
- `seen_off` does the same along its 65 points: Newton from the last point's foot, and the
  global search only for a point Newton does not settle within `within`.
- `open_count --records` prints one line per record (outcome, time, work, content hash).
  This is a measuring aid in an example; it adds no counter.

**Decisions.**

1. Local first, then global. For: it is the idiom the span certificate already uses
   (`certificate::span`: `local_foot`, then `farther_than`, then `invert`). Newton from a
   nearby start is the standard point inversion (Piegl-Tiller §6.1; Ma and Hewitt 2003 use
   subdivision only to find the start). The fit's uv only seeds the fit, and every fitted
   pcurve is certified against its edge span by span (`EdgeGap`). In `seen_off`, a point of
   the face within `within` proves the nearest is within `within`, so the answer is the same
   by construction. Against: a Newton foot within `tol` need not be the global nearest
   where the face comes back within `tol` of itself, so the seed uv can be on the other
   sheet. Adversarial check: such a seed is a point of the face on the curve to the
   resolution. If it jumps sheets, the walk's continuity or the certificate refuses the fit,
   and no record changed outcome (1232/1/15 before and after). The only change is in the
   last bits of the uv seeds, because Newton's foot replaces the global search's polish.
2. One unit per patch, not per Bernstein product. For: it counts the work that dominated,
   it uses the existing unit, and it is deterministic. Against: a patch's cost grows with
   its degree, and the unit ignores that. Adversarial check: the corpus is cubic. A
   finer unit would only rescale the charge. It can be added if higher-degree faces show
   the same gap.
3. The patches are cached per source and per `seen_off` call, not on the surface. For: no
   shared state on `Surface`, and no change to its API. Against: two sources on one face
   cut it twice. Adversarial check: after the fix, the cut runs once or a few times per
   edge, and the G2 records spend under 3 s in all.

**Work counts (corpus, `open_count --records`, release, the main box).**

| | before | after |
|---|---|---|
| outcomes | 1232 exact, 1 heal (851 b27, raised), 15 refused | same |
| scx open, total | 502.7 s | 20.6 s |
| pin `to_kernel`, total | 1.1 s | 1.7 s (load noise) |
| scx work charged | 21,432,001 | 8,246,201 |
| records under 2 s, summed | 12.76 s | 8.50 s |

The seven slow records: time before -> after (work before -> after).

| record | before | after |
|---|---|---|
| 9-fillet-corner b8 | 88.0 s (138,848) | 2.68 s (279,288) |
| every-box-corner b8 | 86.4 s (148,999) | 3.07 s (298,202) |
| report-g2 outside-setback b21 | 63.8 s (96,589) | 2.20 s (206,673) |
| report-g2 b18 | 62.8 s (96,071) | 1.43 s (206,408) |
| ladder 07/015 b8 | 83.0 s (139,174) | 1.16 s (278,640) |
| ladder 07/019 b18 | 95.8 s (135,590) | 1.21 s (294,361) |
| 4879 thickened revolve b9 | 2.86 s (569,829) | 0.40 s (209,733) |

Other records also fell: the torus saddle g1 patch went from 5.24 s to 0.10 s, and the g1
patch g3 from 2.20 s to 0.09 s. The G2 records' work rose, because the patch setups are now
charged. The charge now runs at about 100-250k units a second on these records, close to
the corpus mean of 400k a second, where before it was 1.6k a second. A caller's finite
budget now ends a runaway fit in proportion to its time. `open`'s default budget is still
unlimited.

**Hashes.** 39 bodies changed content hash: 38 opened records, plus the 851 b27 heal. Every
one has uv fitted on a NURBS face. The cause is decision 1: different last bits in the uv
seeds give different fitted pcurve poles. All 39 open with the same outcome, and every other
body is unchanged. A few small records got slower in time while their work fell to about a
third: 11991 chamfer went from 13.8 to 31.7 ms, and 1207 from 25 to 53 ms. The summed time
of the records under 2 s fell, and the before run shared the machine with a lane build, so
this is not settled (Open).

**Tests.** A new truth test in `tests/nurbs_invert.rs`,
`the_charge_counts_every_patch_of_the_face`. On a bicubic of 30 x 30 spans, warm-started at
its foot, the work charged is at least the 900 patches, and a budget one short of the work
used refuses. The existing budget, stop and determinism tests pass unchanged. No tests were
removed.

**Bugs.** The bug fixed here. None found beyond it.

**Sources.** Callgrind profiles of every-box-corner b8 before and after each step.
`certificate::span`'s local-then-global idiom. Piegl and Tiller, *The NURBS Book*, §6.1
(point inversion by Newton from a start). Ma and Hewitt, "Point inversion and projection
for NURBS curve and surface" (CAGD 2003), for subdivision as the start finder. The pin was
used only for the corpus timing comparison. It has no comparable split.

**Open.**

- The per-record gap left: 20.6 s over 1232 records is about 17 ms a record, against the
  pin's 1.4 ms. Most of it is in the vase (2.6 s, work 0, not in the fit) and the G2
  records. The rest was not profiled this round.
- Some fast records are slower in time (above). Re-time them on a quiet machine.
- `gap::nurbs::PcurveOnNurbs::over` is uncharged. It was not hot here.
- The vase record (`shell/4567` b2) takes 2.6 s with no work charged, so its time is spent
  outside every budgeted search.

## IS4 as built (11-30)

**What was built.** The difftest read the pin's records into `scx-import-sc`'s value tree with
three hand-written converters (`t_open_corpus`, `t_fillets`, the `open_count` example), each its own
walk over serde's JSON. They are replaced by one, `tests/diff/pin_record.rs::tree`: the pin's own
`SCBREP05` value writer (`solidcore_record::native::write_value`) writes the record, and
`scx_import_sc::decode_value` with `Limits::FORMAT` reads it. The pin side (serde, `validate_built`,
`to_kernel`, the pin runs of `t_fillets`) is untouched. `tree` now returns `Result<Value, String>`,
so a refusal names its cause (the old `Option` said only "not a tree"). The example includes the
module by `#[path]`.

**Lines.** 86 deleted, 34 added: 52 net removed (the three converters, about 28 lines each, against
the 17-line shared one and its `mod` and `use` lines).

**Verdicts.** Full `cargo test -p scx-difftest --test diff -- --nocapture` on the branch's seed and on
the change: 556 passed, 1 ignored both times; the 553 `test ... ok/ignored` lines and the 522
`difftest <group>: N inputs, ... mismatches, ... nondeterministic` summary lines are identical
(sorted and diffed). `open_corpus`: 1248 inputs, 1248 exact, 0 mismatches both times. Besides, a
throwaway timer checked the old and new trees equal on all 1248 distinct corpus records.

**Decode time** (1248 records, release, throwaway timer, three rounds, shared host):
old walk 0.53, 0.57, 0.53 s; new write-then-decode 0.40, 0.49, 0.46 s. It is not slower, even
though it writes bytes first. No work is added to a library path (difftest only).

**Checks.** `cargo fmt --check` and `cargo clippy -p scx-difftest --all-targets -- -D warnings`
clean.

**Decisions.** Writing through the pin's writer (rather than a scx serialiser of JSON) keeps the
pin side as the producer of the bytes, so scx's decoder reads what the pin would save. For: the
decoder's caps and canonical-form checks now apply to the corpus as well. Against: a record the
pin's writer refuses (a float over 1e12) never reaches scx; none of the corpus does. Proposed 04
row in the hand-back.

**Open.** None.

## ST11a inventory (11-30)

First pass of the scx half of ST11 (row ST11a). Method: for each row of 01 §1.3 (pin crates, kernel
areas, `solidcore-ops` modules), the home crate was read from `crates/` at the seed (d9177b39), the
public entry point from the crate's `lib.rs` exports, and the covering tests from `crates/<home>/tests`
and the difftest groups in `crates/scx-difftest/tests/diff`. Nothing was built or run: "tested" means a
test file or difftest group for the row exists, not that it passed on this pass (ST11 re-runs them).
Names that the port changed on purpose (idiom, 04) were searched under both names; a sub-part marked
"not found" had no hit under either. Status: **PT** ported+tested, **PU** ported, untested, **PA**
partial, **NP** not ported. A row that is NP by an accepted design choice (cells, no Kernel, no
tolerances) says "by design" and is not a gap.

Plan rows named below are in docs/research/72-86. "none" means `grep -rlw` over docs found no row
(proposed rows IN1-IN7 follow the tables; IN1-IN8 were unused in docs when named).

### Pin crates

| Row | Home | Entry point | Tests / benches | St | Reason, plan row |
|---|---|---|---|---|---|
| `solidcore` | split by area | see area table | see area table | PA | gaps listed in the area table |
| `solidcore-ops` | split by module | see module table | see module table | PA | gaps listed in the module table |
| `solidcore-record` | `scx-record`, `scx-fates`, `scx-import-sc` | `scx_record::{body::encode,decode,read_text,write_text}`, `scx_fates::History`, `scx_import_sc::open` | scx-record tests (roundtrip, corrupt, body, geometry, blend); scx-fates (history, record, roles); scx-import-sc (open, record, build, native, fuzz); difftest `pin_record`, `t_open_corpus` | PT | metadata is the application's (86 §1.2) |
| `solidcore-convert` | none | none | none | NP | by design: the stored form is the `Brep` (01 §1.3) |
| `solidcore-step`, `step-export` | `scx-step` over `scx-p21` | `scx_step::{read,import,build,write}` (`ProductTree`, `assemble`) | scx-step (analytic, nurbs, assemble, write, products, tp_step); scx-p21 (grammar, round_trip, part42_*); difftest `t_p21` | PT | |
| `solidcore-cadir` | `scx-cadir` | `scx_cadir::{read,write}` | scx-cadir tests (model, read, write) | PT | application half of ST11 covers the converter (86 §8) |
| `solidcore-tess`, `nurbs-grid-mesh` | `scx-tess` | `scx_tess::{tessellate,tessellate_faces,wireframe}`, `TessSpec` | scx-tess (face, curved, wire, truth, tp_src_e) | PT | the 2 tess `weld_symbol` rows are application (86 §1.2); `nurbs-grid-mesh`'s grid mesher is `cdt` + `curved`, no separate crate |
| `ssi`, `solidcore-ssi` | `scx-ssi` | `scx_ssi::analytic::*`, `scx_ssi::general::intersect` | scx-ssi (quadrics, coaxial, tangent, march, plane_sections, pole_trace, survey, corpus); difftest `t_ssi`, `t_ssi_coaxial` | PT | |
| `goldens` | `scx-difftest`, `scx-testkit` corpus | cases only | difftest 56 modules | PT | golden files not carried, by design |
| `diagnostics` | `Cx`, `Budget`/`Stop` | `scx_brep::op::Cx`, `scx_num::budget` | scx-num budget tests; scx-brep op tests | PT | by design replaced by the trace sink (6.3); trace-sink consumers are not inventoried here |
| `xtask` | `xtask/` | `cargo xtask fast`, `lint` | the gate itself | PT | |

### Kernel areas

| Row | Home | Entry point | Tests / benches | St | Reason, plan row |
|---|---|---|---|---|---|
| `math`, `limits` | `scx-num` | `scx_num::{fmath,math,limits,consts}` | scx-num fmath*, properties; difftest `t_math`, `t_vector`; bench `num`, `num_ic` | PT | |
| `geom` | `scx-num`, `scx-algo`, `scx-surface`, `scx-brep` | `scx_num::{tol,expansion,transform,extent*}`, `scx_algo::{polynomial,global_solve,krawczyk,hash_table,point_set,pseudo_box}`, `scx_surface::{trough,axial}` | scx-num, scx-algo truth tests; difftest `t_tol`, `t_gsolve`, `t_kraw`, `t_hash`, `t_pset`, `t_pbox`; scx-surface `facing_trough`, `axial_section` | PA | `grid`/`SmGrid`, `paper_gaps`, `SmTools`, `SmRelation`, `plane_departures` not built; no task row (04 11-30 TP-geom-d). IN1 |
| `nurbs` | `scx-nurbs`, `scx-nurbs-surface`, `scx-curve`, `scx-surface` | `NurbsCurve`, `NurbsSurface`, `scx_nurbs_surface::iges`, `scx_surface::certificate`, `gordon`/`n_sided` in `scx_make::patch` | scx-nurbs, scx-nurbs-surface tests; difftest `t_nurbs`, `t_nurbs_surface*` (incl. iges) | PT | `gordon`/`n_sided` homed in scx-make `patch` (not scx-surface as 01 says): 01 §1.3 to correct |
| `eval` | per kind | `Curve::point/jet`, `Surface::eval`, `scx_hlr::outline`, `scx_brep::pcurve`, `scx_bodyq::recognize::stacks` | scx-curve, scx-surface `eval_tp`; scx-hlr `outline`; scx-bodyq `recognize` | PA | `label` (to scx-record): no label module found. IN2: replaced, labels are kinds in `scx_import_sc::build` |
| `curve` | `scx-curve`, `scx-surface`, `scx-planar` | `scx_curve::{Line,Circle,Ellipse,Parabola,Hyperbola,Curve}`, `scx_surface::{AnyCurve,CurveOnSurface,project_curve,drop_curve}`, `scx_nurbs_surface::iso` | scx-curve (kinds_tp, closest_tp, arcs_tp); scx-surface (curves_on_surfaces, project, any_curve); difftest `t_curve`, `t_curve_query`, `t_open_conic` | PA | `tangent_field`, `geodesic_offset`, an `AnyCurve` arm for `iso_curve`/`projected_curve` not found (any_curve.rs says they "join as arms when built"); `conic_projection`, `spline_projection` not found, `fit_projection` only as a curve-fit test; PL6 is crossings only. IN3 |
| `surface` | `scx-surface`, `scx-bodyq` | `Surface`, `Procedural`, `VolumeMap` (bend, unbend, twist), `InVolume`, `scx_surface::recognize`, `scx_bodyq::{face_surface,mid_sheet,mid_joint,cylinder_wall,side}` | scx-surface (volume_exact, drop_truth, recognize, validity_truth, tp_src_e_volume); scx-bodyq (face_surface, joint, wall); difftest `t_surface`, `t_pcurve` | PT | `surface_point_solve` has no module of its own; its job is `Surface::closest`/`invert` (tests `invert`, `nurbs_invert`); `surface_cache`, `trim_srf_cache` by design (cells) |
| `intersect` | `scx-ssi`, `scx-surface`, `scx-bodyq`, `scx-curve`, `scx-hlr`, `scx-make` | `scx_ssi::general`, `scx_surface::{intersect_curve,drop_curve}`, `scx_bodyq::{classify_point,rays}`, `scx_hlr::silhouette` | scx-ssi; scx-surface `intersect`, `intersect_nurbs`; scx-bodyq `classify`, `ray_hits`, `ray_edges`; scx-hlr `silhouettes`; difftest `t_curve_surface` | PA | `topology_solver` not found; `views` (to scx-make) not found. IN4: `topology_solver` is the pin's internal solver (replaced by scx-ssi and the Boolean), `views` has no app caller |
| `topology` | `scx-brep`, `scx-check`, `scx-bodyq`, `scx-boolean`, `scx-local`, `scx-hlr`, `scx-record` | `Brep`, `Draft`, `Changes`, `scx_check::check`, `scx_boolean::*`, `scx_local::extend_sheet` | scx-brep (bodies, finish, heal, transform, pcurve); scx-check (contract, structure, pin_validation); difftest `t_bodies`, `t_pcurve`, `t_pcurve_write` | PA | `ShellRayWorld`, `VertexSector`, `vertex/corner` not found as such (ray and corner reads are in `rays`, `near`, `on`); projection onto a body not found; `LazyBrep` and `brep_cache` by design. IN4: the named reads are covered or replaced; curve onto a body (IN10) is missing |
| `query` | `scx-bodyq`, `scx-brep`, `scx-tess`, `scx-surface` | `scx_bodyq::{tight,pick,classify_point,contact,continuity}`, `scx_surface::gap`, `scx_brep` cells | scx-bodyq (tight_box, pick, classify, contact, continuity, curvature); scx-surface `gap_truth`, `gap_curves_tp` | PT | `poly` has no counterpart (`scx_bodyq::geom` polylines); `LazyBrep` by design |
| `mass` | `scx-mass`, `scx-algo` | `scx_mass::{mass,area,volume,face_area,edge_length,faceted_volume}`, `scx_algo::ode` | scx-mass (truth, enclosure, memo, faces, far, rounding); difftest `t_mass`, `t_ode`, `odes` | PT | |
| `boolean` | `scx-boolean` | `boolean`, `boolean_all`, `combine`, `section`, `split`, `trim`, `imprint`, `interference` | scx-boolean 37 test files (algebra, ops_cases, tp_kernel_*, crossed_cylinders); difftest `t_bodies` | PT | `operand_tolerances` by design; algebra tests are slow (10-40 min) |
| `blend` | `scx-blend`, `scx-make`, `scx-local`, `scx-surface`, `scx-weld` | `scx_blend::blend`/`blend_with`, `trace`, `plan_overflow`, `scx_make::sheet_blend`, `scx_surface::blend`, `scx_local::remove_faces` | scx-blend 28 test files; scx-surface `blend_exact`, `blend_tp`; difftest `t_fillets` | PA | analytic blends built; NURBS-support blend cases and BL rows beyond the built set are the 80 plan's later waves (80 BL1-BL27); `hcr`/SmHCR not ported by design (74 Q3) |
| `offset` | `scx-offset`, `scx-algo` | `offset_faces`, `offset_surface`, `shell`, `thicken`, `certified_offset_net`, `outline_touch` | scx-offset 12 test files; difftest `t_offset` | PT | |
| `sweep`, `primitive` | `scx-make`, `scx-boolean`, `scx-taper` | `extrude`, `revolve`, `loft`, `sweep`, `block`, `cylinder`, `cone`, `sphere`, `torus`, `polyhedron`, `screw`, `scx_taper::extrude` | scx-make 40 test files; scx-taper (extrude, general); difftest `t_taper`, `t_bodies` | PT | |
| `heal` | `scx-stitch`, `scx-brep`, `scx-bodyq`, `scx-repair` | `stitch`, `sew`, `rebase`, `scx_repair::{heal,repair,patch_holes,rebuild_analytic}` | scx-stitch 8, scx-repair 10 test files | PA | `face_props` (to scx-bodyq) not found; the SMLib healer is deliberately not ported (75 R3), `tolerance_defects` is `scx_repair::heal`/`Sliver` (RP1-RP4). IN5: `face_props` is the healer's cache, not ported with it |
| `prism` | `scx-planar`, `scx-make`, `scx-bodyq`, `scx-frames` | `Region`, `profiles`, `loop_circle`, `loop_ellipse`, `scx_make::prism`, `scx_bodyq::recognize::prism`, `scx_frames::{member,gusset}` | scx-planar (profiles, recognition, arc_conversion, fit); scx-make `prism`; scx-bodyq `recognize`; scx-frames | PT | |
| `cell_grid` | `scx-planar` | none | none | NP | no module. NOT replaced by `find_profiles` (79 SK3d finds regions; the pin's grid is a lattice planner); a gap, IN6 corrected: row IN11 |
| `develop` | `scx-sheetmetal` | `Sheet`, `develop`, `fold`, `BendRule`, `offset_contour` | scx-sheetmetal (develop, fold, chart, contour, slit, bead); difftest `t_sheet` | PT | |
| `hlr` | `scx-hlr` | `prepare`, `trace_silhouettes`, `Visibility`, `outline`, `View` | scx-hlr (visibility, drawings, silhouettes, freeform, outline, pin_cases) | PT | |
| `teeth` | `scx-teeth` | `gear`, `pair`, `outline::{external,hub}`, `shaft_spline`, `involute`, `seat` | scx-teeth (gear, involute, outline, pair, seat, series, straight, views) | PT | |
| `weld_symbol` | `scx-weld` | `contour_mark`, `v_groove_height`, `WeldContour` | scx-weld `symbol` | PT | |
| `mesh_reconstruction`, `mesh_reduce` | `scx-mesh` | `reconstruct`, `reduce`, `faceted`, `extrusion`, `revolution`, `parts`, `mixed`, STL | scx-mesh 11 test files; difftest `t_mesh` | PT | |
| `kernel` (`fixes`) | none | none | none | NP | by design: no switches (6.3) |
| `error` | each crate's `*Error` | per crate | per crate | PT | |
| `profile.rs` | trace sink | `Cx` | none | NP | by design: the trace sink (6.3) |

### `solidcore-ops` modules

| Row | Home | Entry point | Tests / benches | St | Reason, plan row |
|---|---|---|---|---|---|
| `affine` | `scx-num` | `scx_num::transform` | scx-num `frame_map_truth`; difftest `t_transform` | PT | |
| `bspline`, `curve`, `curve_fit`, `curve_knots` | `scx-nurbs` | `NurbsCurve`, `fit::*`, `KnotVector`, `KnotRemoval` | scx-nurbs (curve_tp, edit_tp, fit_tp, eval_tp); difftest `t_nurbs` | PT | |
| `surface_cvs`, `network` | `scx-nurbs-surface`, `scx-make` | `Net`, `NurbsSurface::edit`, `scx_make::patch::gordon` | scx-nurbs-surface `truth_tb2`; scx-make `gordon`, `gordon_truth`; difftest `t_nurbs_surface_edit` | PT | `network` lands in scx-make `patch`, not scx-nurbs-surface (01 to correct, with the nurbs row above) |
| `curve_plane`, `curve_gap`, `axial_section`, `facing_trough`, `vertex_meet` | `scx-surface` | `axial_section`, `facing_trough`, `points_meet`, `scx_surface::gap` | scx-surface `axial_section`, `facing_trough`, `vertex_meet`, `gap_truth`, `gap_curves_tp` | PA | `curve_plane` not found. IN3 |
| `profile`, `cell_grid`, `paper_gaps`, `conic_projection`, `spline_projection`, `fit_projection`, 2-D `prism` | `scx-planar` | `Region`, `profiles`, `fit_path`, `boolean`, `crossings`, `offset`, `find_profiles` | scx-planar (profiles, fit, region_boolean, crossings, offset, recognition) | PA | `cell_grid` (IN6, row IN11), `paper_gaps` (IN1), `conic_projection`, `spline_projection` (IN3) not found; `fit_projection` is `fit_path`? unconfirmed |
| `constraint`, `sketch_arc` | `scx-sketch` | `System`, `Constraint`, `solve`, `motion`, `arc` | scx-sketch 7 test files | PT | |
| `body`, `provenance`, `history`, `point_identity`, `pcurve` | `scx-brep` | `Brep` (copy, transform), `Changes`, `carry`, `pcurve::*` | scx-brep (bodies, transform, pcurve, touched); difftest `t_pcurve`, `t_pcurve_write` | PA | `point_identity` not found (no hit under either name); it is `ordered_nearby_points`, which the app's sketch calls: IN4, row IN9 |
| `measure` (mass part) | `scx-mass` | `mass`, `area`, `volume` | scx-mass | PT | |
| `measure`, `contact`, `continuity`, `pick`, `query`, `tangent`, `face_pair`, `face_surface`, `round_face`, `cap`, `mid_sheet`, `mid_joint`, `cylinder_wall`, `joint_turn`, `hole_stacks`, recognition half of `prism` | `scx-bodyq` | modules of the same names (`contact`, `continuity`, `pick`, `pick_at`, `tangent`, `face_pair`, `face_surface`, `round_face`, `cap`, `mid_sheet`, `mid_joint`, `cylinder_wall`, `joint`, `recognize::stacks`) | scx-bodyq 39 test files, one per module | PT | |
| `check`, `finish_proved` | `scx-check`, `scx-brep` | `scx_check::check`, `faces_cross`, `Brep::finish`, `ContractProof` | scx-check (contract, structure, gaps, never_writes); scx-brep `finish` | PT | |
| `file`, `blend_definition`, `label`, `record_check`, `order` | `scx-record`, `scx-import-sc` | `scx_record::body::{encode,decode}`, `scx_import_sc::{open,read}`, `validate` | scx-record (blend, body, roundtrip); scx-import-sc (record, validate, record_fuzz) | PA | `label` and `record_check` have no module under those names: the checks live in `scx_import_sc::record::validate`; labels become kinds in `build` (IN2: covered). `order` gone by design |
| `stitch` | `scx-stitch` | `stitch`, `sew`, `rebase` | scx-stitch | PT | |
| `heal` | `scx-repair` | `heal`, `repair`, `patch_holes` | scx-repair | PT | |
| `boolean`, `split`, `trim` | `scx-boolean` | `boolean`, `split`, `trim`, planar sheet Booleans in `planar` | scx-boolean `ops_cases`, `split`, `trim`, `tp_kernel_*` | PT | |
| `sweep`, `surface`, `blend_surface`, extrusion half of `prism` | `scx-make` | `sweep`, `patch::{coons,n_sided}`, `section_blend`, `extrude` | scx-make `sweep*`, `patch*`, `extrude`, `prism` | PT | |
| `blend` | `scx-blend` | `blend`, `blend_with`, `trace`, `Chain` | scx-blend 28 test files | PA | see `blend` area row: NURBS-support later waves |
| `untrim`, `extend`, `dome` | `scx-local` | `untrim`, `extend_sheet`, `dome` | scx-local (untrim, extend, dome, tp_kernel_untrim) | PT | |
| `offset` | `scx-offset` | `offset_faces`, `shell`, `thicken` | scx-offset | PT | |
| `develop` | `scx-sheetmetal` | `develop`, `fold` | scx-sheetmetal | PT | |
| faceting calls of `measure` and `hlr` | `scx-tess` | `tessellate`, `wireframe` | scx-tess | PT | |
| `hlr`, `outline` | `scx-hlr` | `trace_silhouettes`, `Visibility`, `outline` | scx-hlr | PT | |
| `mesh`, `faceted` | `scx-mesh` | `reconstruct`, `reduce`, `faceted` | scx-mesh | PT | |
| `step_assembly` | `scx-step` | `ProductTree`, `PlacedBody`, `assemble` | scx-step `assemble`, `products` | PT | |
| `dxf` | `scx-dxf` | `read`, `write`, `FileModel` | scx-dxf (corpus, entities, tokens, write) | PT | |
| `stop` (extrude to next), `shaft_spline` | `scx-features` | `extrude_to_next`, `to_next`, `shaft_spline` | scx-features (to_next, up_to, shaft_spline) | PT | |
| `frame_member`, `frame_gusset`, `frame_trim`, `tube_cope`, `section_corners` | `scx-frames` | `member`, `gusset`, `trim`, `cope`, `corners` | scx-frames 5 test files (one per module) | PT | |
| `bead` | `scx-weld` | `bead`, `beads` | scx-weld `bead`, `beads` | PT | |
| `test_corpus` | `scx-testkit` | `corpus` | scx-testkit `corpus.rs`, `pin_layout.rs` | PT | |
| `session`, `cancel`, `fuel`, `error` | `Cx`, `Settings`, `Budget`/`Stop`, each crate's error | `scx_brep::op::{Cx,Settings}`, `scx_num::budget` | scx-brep op; every crate's `Stop` and budget tests | PT | `session` gone by design |

Extra crates present but not in 01 §1.3: `scx-deform` (tests jacobian, truth, wrap) and `scx-taper`
(counted above), `scx-bench`, `scx-features`, `scx-fates`, `scx-import-sc`. None is a gap.

### Counts

Counted from the three tables with the St column (a row of `solidcore` and `solidcore-ops` counts as
PA; rows that are NP by design are included in NP and listed).

65 rows: ported+tested (PT) 47, ported untested (PU) 0, partial (PA) 14, not ported (NP) 4 (all by design except `cell_grid`, which IN6 found is a real gap: `solidcore-convert`, `cell_grid`, `kernel` (`fixes`), `profile.rs`).

### Gaps and proposed rows

Gaps with an existing plan row: blend NURBS-support waves (80 BL rows); SMLib healer and `tolerance_defects`
(75 RP1-RP4, the healer not ported on purpose); SmHCR (74 Q3, each caller has a row); conic and spline
crossings (74 PL6) for drawings only.

Gaps with no plan row (all found by name search over the crates and `grep -rlw` over docs; the first
needs only a decision):

- IN1: `geom` leftovers: `SmGrid`/`grid`, `paper_gaps`, `SmTools`, `SmRelation`, `plane_departures`, the
  contact-tolerance helpers (04 11-30 TP-geom-d: "wait on two modules with no task row"). Row: decide per
  item whether it is needed (callers: `paper_gaps` is `scx-planar` per 01 §1.3) or recorded as replaced; build the needed ones.
- IN2: `label` (pin `eval/label`, to `scx-record`) and `record_check`: confirm whether `scx_import_sc::record::validate`
  covers `record_check` and whether labels are carried; if not, a row in `scx-record`.
  **Result 11-30: covered, no row** (`validate` is the structure half, `build` plus `Draft::finish` the
  geometry and agreement half; labels become kinds; 86 "IN2-IN7 as built").
- IN3: curve-on-surface and projection family: `tangent_field`, `geodesic_offset`, `AnyCurve` arms for iso
  and projected curves, `curve_plane`, `conic_projection`, `spline_projection` (planar), `fit_projection`. Row: list the
  callers in the app corpus (ST11 application half) and build only those, else mark replaced.
- IN4: body-query leftovers: `topology_solver`, `ShellRayWorld`/`VertexSector`/`vertex/corner` as named
  reads, projection of a curve onto a body, `views` (to `scx-make`), `point_identity`. Row: confirm each is covered
  by `rays`/`near`/`on`/`scx_hlr::project` or build it.
  **Result 11-30: five replaced (topology_solver, ShellRayWorld, VertexSector, vertex corner, views as no
  caller), two missing: `point_identity` (app caller: the sketch's link rebuild; row IN9) and the face-trimmed
  projection of a curve onto a body (no app caller found; row IN10, deferred).**
- IN5: `face_props` (to `scx-bodyq`): confirm it is replaced by `scx_bodyq::reads`/`scx_brep` cell reads, or build.
  **Result 11-30: not a read; it is the SMLib healer's per-face cache, not ported on purpose (75 R3, RP0). Its
  one read half (loop containment, point in face) is `scx_brep` boundary tree and `scx_bodyq::reads`. No row.**
- IN6: `cell_grid` (to `scx-planar`): record that `find_profiles` over the Boolean arrangement replaces it (a decision row, no code).
  **Result 11-30: the premise is wrong. `cell_grid` is a lattice planner (hexagon, square, triangle, circle,
  polygon cells over a field, three clip modes), not a profile finder; `find_profiles` replaces none of it.
  Build row IN11 (scx-planar).**
- IN7: 01 §1.3 corrections: `gordon`, `n_sided` and `network` are in `scx-make::patch`, not
  `scx-surface`/`scx-nurbs-surface`; the `diagnostics` and `profile.rs` rows name `Cx`/`Budget`.
  **Result 11-30: done in 01 (seven corrections, listed in 86 "IN2-IN7 as built").**

**Caveat.** "Not found" was a name search, not a read of every module: IN2 to IN5 are most likely
renamed or folded into other reads, and ST11 (the step gate) should settle each by a one-line pointer
or a row. No library code was changed and nothing was built.

## IN2-IN7 as built (11-30)

Confirmation pass, read only (no library code, nothing built or run). Sources: the pin's
`solidcore-ops/src/{record_check,label,point_identity,cell_grid}.rs`, `solidcore/src/{eval/label,
heal/face_props,query/point_identity,cell_grid,intersect/{views,topology_solver},topology/{shell,
api_projection,vertex/corner}}`, and the app side (`kernel-api`, `kernel`, `smlib`, `sketch`, `engine`)
for callers; the scx crates named below. New row ids IN9-IN11 were unused in docs (`grep -rlw`). IN8 stays
reserved. The ST11a "not found" claims for IN2 to IN5 were name searches; each is now read.

**IN2: covered, no row.** The pin's `record_check` is four things: `Brep::validate` (structure), the
geometric records of every edge and face (`eval::check`: frames unit and perpendicular to 1e-8, planes that
span two directions, placed revolutions), `agreement` (curves meet their vertices, pcurves lift onto edges and
continue, loops enclose area and turn the right way) and `faces_facing_apart`. `scx_import_sc::record::validate`
is the first (counts, geometry numbers, intervals against natural ranges, references, loops, regions, shells,
use lists, canonical order, blends: typed causes, in the pin's order). The second is the checked
constructors of `scx_import_sc::build` (`Frame::from_axes`, `plane`, each kind's `new`: `B::Frame`,
`DegeneratePlane`, `Surface`). The third is `Draft::finish` (pcurve against edge, edge ends against vertices,
loops) and `scx_check::contract` plus `gaps` (edge on its faces, use follows edge; the pin's `AREA_SAMPLES`
sampling is a certified bound here). The fourth is the radial order of fins in `scx_check::radial`/`structure`
(a face's two uses in two shells facing opposite ways is also a `StructureCause`). Labels: a record's surface and
curve labels are not kept as a table; each becomes the kernel kind it names (`Kept::Exact`, its NURBS form
proved by sampling and dropped), or the form is the geometry with a reason (`Kept::Form(Why)`), and a ball patch,
placed revolution or blend keeps its record in `Built::stored`. `label`'s three reads are: natural ranges
(`validate/geometry.rs`: `curve_natural`, `parameter_natural`, `OutsideDomain`, `PastATurn`), the edge interval on
its circle (the kernel curve's own parameter), and `form_turns` (the `natural(f, make)` sense choice in
`build/geom.rs`). 01 had both under `scx-record`; they live in `scx-import-sc` (01 corrected).

**IN3** is not in this task (a separate row).

**IN4: five of seven replaced, two missing.**
- `topology_solver` (8,000 lines): the pin's engine, used by the Boolean's topology intersector, offsets and
  `ShellRayWorld`; not a body read. Replaced by `scx-ssi` (surface pairs), `scx-boolean` (the intersector) and
  `scx_bodyq::rays` (shell rays); its silhouette-accuracy tests are `scx-hlr` truths (81 sorted them). 01 corrected.
- `ShellRayWorld`: the trait through which `shell_ray_sector` reaches geometry: covered by
  `classify_point` step 2 (`rays`) and `sides_along`/`side_at_touch` (72 §3.5 BQ2).
- `VertexSector` (`SmFace::FindVertexSector`, a Boolean helper): covered by `side_at_touch`/`sides_along` and the
  Boolean's own seeds; no public read wanted.
- `vertex/corner`: not a query but `SmVertex::AssertValid` test 1 (vertex against the corner its faces define).
  Replaced by `scx_check::gaps` (edge ends against vertices, edges on faces) and `Draft::finish`; a vertex that
  both passes is within the stated allowances of the faces through the edges. The three-surface corner solve is
  not ported (the vertex is a ball, 09 §3). No row.
- `views` (`curves_from_views`, the pin's `curve::two_view`): extrude two curves along two directions and
  intersect. Not built; `scx_ssi::general::intersect` of two extrusions would do it. No caller in the app (not in
  `kernel-api`, `smlib`, `kernel`): no row; 01 now says "not built, no caller".
- `point_identity` (`ordered_nearby_points`): MISSING, and the app calls it: `sketch/src/link.rs:1511` and
  `link_rebuild.rs:246` decide which of two point lists is the same point set moved a little (sketch link rebuild).
  Row **IN9**. It takes 2-D points, so 01's home `scx-brep` is wrong; home `scx-planar`.
- Projection of a curve onto a body (`project_curve_onto_brep`, ops `sweep::project_curves`: a curve projected
  along a direction onto one face, cut by the face's trims): MISSING. `scx_surface::project_curve` is the
  surface-level closed form (75 SF1) and says the trim cut "is where `scx-bodyq` projects a curve onto a body",
  which is not built. The only app route is `smlib::sweeps::project_curves`, which nothing in `kernel` or the
  engine calls, so no caller needs it now. Row **IN10**, deferred until a caller appears (decision: build vs wait,
  recommendation: wait; it is a closed-form cut by `Brep` boundary trees plus `intersect_curve`, so it is cheap
  when wanted). `scx_hlr::project` is the plane image of a curve for views, not this.

**IN5: replaced.** `face_props` is `SmFaceProps`/`SmLoopProps`: the SMLib healer's cached per-face and per-loop
values (stages 1 to 3, seam problems, loop containment tree, classification record), read only by `heal_data`
and `topology::face::p4`. The healer is not ported on purpose (75 R3: it widens tolerances; RP0), so its cache is
not either; its reads exist as `scx_brep` boundary trees (point in face, loop winding) and `scx_bodyq::reads`
(`face_uv`, `face_contains`, `faces_at`). 01's `face_props` to `scx-bodyq` was wrong (corrected).

**IN6: the premise is wrong; `cell_grid` is not replaced.** ST11a recorded that `find_profiles` replaces it. It
does not. The pin's `cell_grid` (929 lines plus `exact`, `free`, `lattice`, `region`, `snap`: 6,069 lines with
2,873 of tests) fills a sketch field (outer loops, keep-outs nested by depth) with cells of one shape (hexagon,
square, triangle, circle, polygon on a dot grid) at a size and web, anchored and rotated, with three clip modes:
`Whole` (only cells inside), `Free` (cell cap field exactly) and `Snap` (field edges move onto lattice lines,
partial cells cut along their own chords); it returns each cell's closed loops, the whole and partial counts and
the open area. `find_profiles` (79 SK3d) turns a set of curves into regions; it computes no lattice, no cells and
no clip. The app uses it (`engine/src/cmd/cell_grid.rs`, `kernel-api::CellGrid`: `plan_cell_grid`, `cell_regions`,
`default_cell_grid`). What `find_profiles` does give is the reading of the field (the nested `Region`s) and the
Boolean for `Free` clipping. Options: (a) record it as replaced (wrong, loses a shipped feature); (b) build
`scx_planar::cell_grid` on `Region` and `boolean`; (c) leave it to the app. Recommendation: **(b), row IN11**,
because the pin itself defines it as geometry any client uses, and the Boolean it needs is already ours. The
design: the lattice by integer indices (centre = anchor + R(angle)(i h, i p/2 + j p), no accumulation), the cell
counts by field box with a budget (not a `MAX_CELLS` constant), `Whole` by `Region::classify`/boolean, `Free` by
`boolean(cell, field, Intersect)`, `Snap` only for the three tilings, the pin's `exact` flatten-to-1e-4 replaced
by exact conic distance where `scx_planar` has it. Truth tests: cell areas against closed forms (hexagon
`(3 sqrt 3 / 2) r^2`), the open area equal to the field area minus the web strips, every cell inside the field and
clear of every keep-out, determinism of the lattice under translation by a lattice vector.

**IN7: 01 §1.3 corrections made** (this branch, `docs/01-architecture.md`): (1) `gordon`, `n_sided` live in
`scx_make::patch` (with `coons`), not `scx-surface`; (2) `network` (the Gordon surface) is `scx_make::patch::gordon`,
`scx-nurbs-surface` keeps `surface_cvs`; (3) `topology_solver` is not a `scx-bodyq` unit; (4) `views` is not built
and has no caller; (5) `face_props` is not ported; (6) `label` and `record_check` are in `scx-import-sc`, not
`scx-record`; (7) `point_identity` is 2-D (`scx-planar`, row IN9), not `scx-brep`. The `scx-bodyq` crate-table row
and the topology row no longer list the topology solver, vertex corners or projection onto a body, and the
`cell_grid` row says not yet built. The `diagnostics` and `profile.rs` rows already say `Cx` and the trace sink
(`scx_brep::op::{Cx, Settings, Trace}` exist); no change. Not confirmed here and left as 01 has them: the
`curve` row's `tangent_field`, `geodesic_offset`, `conic_projection` homes (IN3) and `paper_gaps` (IN1).

**Proposed build rows** (ids unused in docs):

| ID | Home | Task | Size | Needs | Model |
|---|---|---|---|---|---|
| IN9 | planar | `ordered_nearby_points` as `scx_planar::point_identity`: ordered 2-D points that moved a little are the same set (each new point uniquely nearest its old one within `within * (1 + max |p|)`), sorted-axis candidate search, work from `Budget`, typed errors; truth: permutations are not identity, ambiguous matches refused, translation-invariant | S | — | Sonnet |
| IN10 | bodyq | Curve projected along a direction onto one face of a body, cut by the face's trims (`scx_surface::project_curve`, `intersect_curve`, the boundary tree). DEFERRED: no app caller | M | a caller | Sonnet |
| IN11 | planar | `scx_planar::cell_grid`: lattice cell planner (shapes, dot grids, `Whole`/`Free`/`Snap`), on `Region` and `boolean` (IN6) | M | — | Opus |
| IN12 | planar | `cell_grid` Free and Snap speed: 1.4-2x the pin on the 30k-cell case (one general Boolean per boundary cell, about 50 µs); a convex-cell clip for line-only fields, the Boolean only where a boundary is curved; Snap refit of arcs | IN11 | — | Sonnet |

Open: the pin's `cell_grid` tests (2,873 lines) are sorted N by 04 TP-small-b "because scx-planar has no task
row"; IN11 gives them one. IN3 and IN1 are separate rows.

## IN11 and IN9 as built (11-30)

**Built.** `scx_planar::cell_grid` (IN11) and `scx_planar::point_identity` (IN9), new modules; one
crate-internal constructor `Region::proved` (below); a difftest `t_cell_grid` against the pin. No existing
path changed: no work is added to any caller of `Region`, `boolean` or `contact`.

API (IN11):
- `Lattice::new(shape: CellShape, size: f64, web: f64, angle: f64, anchor: Point2) -> Result<Lattice, CellGridError>`,
  with `CellShape::{Hexagon, Square, Triangle, Circle { grid }, Polygon { sides, grid }}` and
  `DotGrid::{Square, Hexagonal}`; getters `pitch`, `is_tiling`, `cell_area` (closed forms `n a^2 tan(pi/n)`,
  `pi a^2`), `centre(i, j)`, `polygon(i, j) -> Option<Vec<Point2>>`, `cell(i, j) -> Vec<Segment>`.
- `plan(field: &[Region], lattice: &Lattice, clips: Clips, res: Resolution, budget: &mut Budget, stop: &Stop)
  -> Result<Plan, CellGridError>`. `Clips { field: Clip, keepout: Clip }`, `Clip::{Whole { margin }, Free,
  Snap { inset }}`. `Plan { cells: Vec<Cell>, notes: Vec<Note> }` with `whole()`, `partial()` (Exact + Free),
  `fallback()`, `count(kind)`, `open_area()`. `Cell { i, j, kind: CellKind::{Whole, Exact, Fallback, Free},
  centre, regions: Vec<Region>, area }`. `Note::{NotSnapped { region, in_loop, why: SnapRefusal::{Curved,
  Collapses, Flips, NotRegion} }, SnapActsAsWhole}`.
- `CellGridError::{Size, Web, Sides, Angle, Anchor, Margin, Inset, SizeUnderResolution, Resolution, Cell,
  Classify, Boolean, Exhausted, Stopped}`, each with `kind()` and `name()`.

API (IN9): `ordered_nearby_points(old: &[Point2], new: &[Point2], within: f64, budget: &mut Budget) ->
Result<Identity, PointIdentityError>`, `Identity::{Same, Moved { index }, Ambiguous { index, rival }}`,
`PointIdentityError::{Lengths, Within, NotFinite, Exhausted}`.

**Decisions** (each with an adversarial check).
1. *The field is `&[Region]`, not loose loops.* The pin takes `&[Loop2]` and sorts outer loops from holes by
   orientation. For: `Region` already proves closure, simplicity and nesting, so the planner never meets an
   open or crossing loop and the holes are the keep-outs by construction. Against: a caller with loops must
   build regions first. Check: the app's sketch already finds regions (`find_profiles`), so it holds them.
2. *Lattice cells are closed forms of `(i, j)`; the budget replaces `MAX_CELLS`.* The index range is
   estimated from the field's box and charged up front, so an oversized field is refused before any work.
   For: deterministic, no fixed cap. Against: the estimate over-counts a thin diagonal field. Check: the
   charge is the box's cell count, at most a constant times the cells a dense field gets.
3. *Boundary contact is certified (`contact` at the resolution), not flattened.* The pin flattens curves to
   1e-4 mm. For: arcs, ellipses and cubics are tested on their own curves, and a margin is exact (the
   contact tolerance is the margin). Against: `contact` costs more than a polygon test. Check: a box-tree
   pre-test skips every cell whose box no boundary box comes near (below), so only boundary cells pay.
4. *Circle cells are true circles.* The pin uses 64-gons internally. Both agree on every circle case of the
   difftest to 1e-6 (the pin reports the exact circle area).
5. *Polygon pitch is exact.* The pitch is the least lattice spacing at which the nearest neighbours are one web
   apart: the convex hull of the cell's difference body, bisected along each grid vector. **The pin looks
   wrong** (`bug:polygon-cell-pitch`) for an odd number of sides: it spaces by `width + web`, which leaves the nearest neighbours more than
   a web apart. Truth test `polygon_cells_keep_exactly_the_web_to_their_nearest_neighbours_on_both_grids`
   (n = 3..12, both grids) proves the gap is the web; squares on the square grid and hexagons on the
   hexagonal grid come out at `size + web`, as the tilings do. The pin is conservative (fewer cells), never
   unsafe.
6. *Snap: exact cells come from one Boolean with the snapped field.* That equals the union of the cell's
   tiles the pin builds. *Fallback* is the largest single-line piece clear of the boundary.
7. *Snap does not refit arcs.* A loop with any curve stays as drawn (`Note::NotSnapped { why: Curved }`) and
   cells it reaches fall back. The pin refits arc ends onto lattice lines. Open below. On the difftest's round
   keep-out both sides still agree on every count and area.
8. *A whole cell's region is built without re-checking every cell.* The first cell of each outline (up and down
   triangles; one for the other shapes) goes through `Region::new`; the rest use `Region::proved`
   (`pub(crate)`), since each is that outline moved by a lattice vector. For: `Region::new` cost ~15 us a
   cell, more than the rest of planning a whole cell (Whole on 30k hexagons fell from 360-860 ms to 11-16
   ms). Against: an unchecked constructor in `region.rs`. Check: translation keeps closure exact (shared
   endpoints are moved by the same operation), keeps orientation, and changes lengths by rounding only;
   the checked cell lies in the same field box as the others, so its rounding is of the same order; a test
   asserts every whole cell's region equals the fully checked one.
9. *IN9 truth over pin.* (a) A rival whose distance overflows is farther than any finite move: not a rival
   (the pin answers "not the same"). (b) An allowance that overflows (a point near `f64::MAX`) allows every
   finite move, so an unmoved point there is `Same` (the pin refuses it). (c) No 20,000-point cap: the sort
   is `O(n log n)` and the budget bounds the rival search (one unit per rival examined, the pin's own charge,
   so its 20,000 / 19,999 budget boundary holds unchanged).

**Work counts.** Existing paths: none added (`Region::proved` is new and used only by `cell_grid`).
Timing, 1000 x 1000 mm field, hexagons size 5 web 1.2 (about 30k cells; scx / pin, throwaway timers, test
profile, one run): Whole 0: 10.9 / 18.0 ms; Whole 0.37 rad: 16.0 / 26.8 ms; Free 0: 40.3 / 19.8 ms; Free
0.37: 51.2 / 29.3 ms; Snap 0: 48.3 / 34.4 ms; Snap 0.37: 43.2 / 32.3 ms. Counts and areas equal in all six.
Before the box-tree pre-test and `Region::proved` the same runs took 360-1640 ms. Free and Snap cost about
50 us per boundary cell (one `boolean` each), 1.4-2x the pin; see Open.

**Pin agreement** (`t_cell_grid`, 240 inputs: rectangle, the pin's ALIGNED field, a square hole, a round
hole, a triangle; hexagon, square, triangle, circles on both grids, 6-, 8- and 5-gons; Whole, Free, Snap;
angle 0 and 0.37): 218 equal counts with areas within 1e-6, 22 pin defects (all the 5-gon cases: decision 5),
0 mismatches. The pin's `partial` includes fallback cells; ours does not, so it is compared with
`partial() + fallback()`.

**Tests.** `crates/scx-planar/tests/cell_grid.rs`, 25: closed-form cell areas; the web gap for the tilings
and for polygons n = 3..12 on both grids; the pin's ALIGNED field (11 whole, 12 partial, area
`A (11 + 6*5/6 + 4*5/12 + 2/2)`, and the same from a slightly larger field); Whole equals brute force over
corners for four shapes (and every whole region equals the checked one); a field on square-cell sides keeps
every cell under all clips; inset 1 drops one ring, `(n-2)(m-2)`; the diagonal `x + y = k p` gives
`k(k+1)/2` whole and `k+1` halves; Free area equals an independent Sutherland-Hodgman clip, cell by cell; a
circle cell under a half-plane has the closed-form segment area; a keep-out inside a cell leaves a hole of
exact area; a round keep-out drops exactly the cells within its radius under Whole and falls back to 5/6,
1/2 or 1/6 pieces under Snap; a margin drops exactly the cells nearer than it; a one-cell triangle field;
a stepped edge snaps away; a sliver collapses; circles under Snap act as Whole with a note; lattice-vector
translation and rotation with the field; empty and tiny fields; budget refusal and Stop; parameter errors;
a cubic edge under Whole and the Boolean's `GeneralCurve` refusal under Free; determinism.
`crates/scx-planar/tests/point_identity.rs`, 7: the pin's three tests ported (20k points, swaps,
coincident points, the 1e3 and 1e5 offsets at budget 20,000 / 19,999, overflow cases with the truth-over-pin
answers of decision 9), the exact 4/3 threshold, the first moved point named, translation invariance, and
each error cause. No tests removed.

**Bugs found.** None in existing code. In the pin: the odd-polygon pitch (decision 5) and the two IN9
overflow answers (decision 9).

**Checks.** fmt clean; `cargo clippy -p scx-planar --all-targets -- -D warnings` clean; nextest
`binary(cell_grid)|binary(point_identity)`: 32 passed; difftest `t_cell_grid`: 240 inputs, 218 exact, 22 pin
defects, 0 mismatches; `xtask lint` (tail in the hand-back).

**Open.** (1) Snap of loops with arcs: refit arc ends onto lattice lines as the pin does, or keep them as
drawn (now). (2) Free and Snap boundary cells cost one general `boolean` each (about 50 us); a convex-cell
clip for line-only fields would bring them under the pin. (3) Free over an ellipse or cubic edge is refused
by the Boolean (`GeneralCurve`); Whole and the fallback handle them.

**Sources.** The pin's `solidcore/src/cell_grid/{lattice,snap,exact,free,region}.rs` and its tests, and
`query/point_identity.rs` (read only). Red Blob Games, "Hexagonal Grids" (lattice and axial coordinates);
Sutherland and Hodgman, "Reentrant polygon clipping" (CACM 1974), for the independent clip in the tests;
Ericson, *Real-Time Collision Detection* (2005), ch. 5 and 9, for the distance between convex polygons
and the Minkowski difference behind the exact polygon pitch. The pin's lattice formulas are kept for the
tilings (they are the closed forms); its pitch is replaced for polygons (decision 5).

## IN12 as built (11-30)

**Built.** `cell_grid` Free and Snap (`Exact`) cells no longer run a general `boolean` when one straight
field edge is the only thing reaching a polygon cell. API unchanged; no new public items.

- `Planner::one_line` finds the boundary edges within 8 resolutions of the cell. It applies only when exactly
  one reaches the cell, it is a line, both its ends lie beyond that distance from the cell (so it runs
  past the cell), and every corner is either within half a resolution of its line or more than 8 resolutions
  from it. `trim_by_line` then answers All (the cell is on the field's side: kept whole), Nothing, or the
  cell cut by the line (Sutherland-Hodgman on a convex polygon, counter-clockwise kept, so the piece is
  convex and its corners are at least 8 resolutions apart or are original corners). The piece is built with
  `Region::proved`. Anything else (a circle cell, a curved edge near, two or more edges, a field corner, a
  corner in the band between 0.5 and 8 resolutions from the line) takes the Boolean as before.
- `hits` (the boundary test, also used by Snap's fallback) skips a line edge whose gap to a convex polygon
  probe exceeds twice the tolerance, and counts it reached when the gap is within half the tolerance; only
  the band between goes to `contact`. This took Snap on a rotated field (every boundary cell falls back and tries
  about 20 pieces) from 31.8 to 19.4 ms.

**Decisions** (each with an adversarial check).
1. *One line, not a general convex clip of several edges.* For: it is the case of every straight boundary
   cell; a corner of the field has two edges and a reflex corner is not convex. Against: the four corner
   cells (and cells with a second edge) still pay a Boolean. Check: counted below, 2-4 per plan; two-edge
   convex corners would add ~100 lines for 4 cells.
2. *The 0.5 / 8 resolution bands.* Inside half a resolution the Boolean also treats a corner as on the
   line, outside 8 the side is not in doubt; between them the Boolean's tolerance decides, so it is asked.
   Against: a rare cell pays a Boolean. Check: test `an_edge_a_few_resolutions_from_a_cell_corner_is_still_cut_to_the_exact_area`
   sweeps the edge from -3e-6 to 3e-5 mm around a corner.
3. *`Region::proved` for the piece.* The piece is a convex polygon cut from a valid convex cell by one line;
   closure is exact (shared points) and orientation is kept. Check: a test rebuilds every trimmed region with
   `Region::new` and compares areas.

**Work counts** (throwaway timers and a counter in a scratch copy, 1000 x 1000 mm field, hexagons 5 / 1.2,
about 30k cells; min of 7 runs; same host, test profile; before then after; Booleans per plan):
Free 0: 29.9 to 8.4 ms (601 to 4); Free 0.37: 38.0 to 12.1 (669 to 2); Snap 0: 24.8 to 8.1 (508 to 4);
Snap 0.37: 31.3 to 19.4 (0 Booleans, 420 fallbacks; the gain is in `hits`); Whole 0: 8.3 to 7.8 and
0.37: 11.8 to 11.4 (unchanged, host noise). The pin (86's figures, other session): Free 19.8 / 29.3,
Snap 34.4 / 32.3. So Free is 2.4-3.5x and Snap 4x faster than the pin, Whole stays ahead too. The
cost added to a cell that is not a boundary cell is none. A boundary cell's tests add one gap per near
edge (about 6 segment-point distances).
Results: every non-whole cell's kind, area (1e-9) and vertices (2e-7, after rotating the start vertex)
match the pre-change plan for all six cases (2198 cells).

**Tests.** Two added to `tests/cell_grid.rs` (27 in all): a slanted triangular field under Free and Snap on
three shapes (areas against an independent convex clip; every trimmed region re-accepted by `Region::new`)
and the corner band sweep above. None removed. Difftest `t_cell_grid`: result in the hand-back.

**Open.** Convex corners (two edges meeting inside a cell) and Snap's refit of arcs. A circle cell under
Free still takes the Boolean (its trim is a circular segment, not a polygon).

**Sources.** The pin's `free.rs`/`exact.rs` (read only) for what the Boolean path does; Sutherland and
Hodgman 1974; Ericson, *Real-Time Collision Detection* (2005), ch. 5 (segment-polygon distance).


## IN4 as built (12-02)

**Built.** Rows IN4 and IN5, read again under the logic-level rule (12-02): every body-query read the
pin has is mapped to the scx read that covers it, and the two it had no scx home for are ported.
IN10 (curve onto a body), deferred 11-30 for want of a caller, is built here.

- `scx_bodyq::project_curve_onto_body(body, faces, curve, extent, along, budget, stop) ->
  Result<Vec<OnFace>, BodyqError>`: each face's surface takes the curve's image by
  `scx_surface::project_curve` (exact for the kinds it answers), and the image is cut to the face.
  `OnFace { face, curve, extent, from: Option<Extent1d>, basis }`. The cut is the pin's
  `create_curves_by_trimming`: the image read at `STEPS = 20` even steps (the pin's 20), each point
  placed against the face (its foot within coincidence and `Inside` or `Near` its loops, the pin's
  `Face` or `Edge`), each change of side bisected until the two points are within coincidence, the
  runs whose middle is on the face kept and the degenerate ones (ends and middle within coincidence)
  skipped. Every run is `Basis::Sampled { owed: Owed::ProjectTrim }` (new kind, record tag 14): a run
  shorter than a step that enters and leaves between two samples is not seen. A face whose surface
  the direction runs along, whose image is a point or a segment, or whose axis the curve lies on takes
  no image (`Along`, `Flattened`, `OnAxis`); a pair with no closed form is
  `BodyqUnsupported::NeedsFitter { face, curve, surface }` (new variant). Nothing landing is an empty
  answer (the pin's `NoProjectedCurves`).
- `scx_surface::project_curve` onto a cylinder now refuses a direction along the axis as `Along` for
  every curve kind, before `NeedsFitter` (it gave `NeedsFitter` for a non-line, and for a line not
  parallel to the axis): a projection line along the axis lies on the wall or misses it, whatever
  the curve. Only `scx-bodyq` calls it; two assertions added to `a_ruling_projects_across_a_cylinder_to_its_two_hits` (below).
- `scx_ssi::views::curves_from_views(a, a_dir, b, b_dir, res, budget, stop) ->
  Result<Vec<Branch>, ViewsError>`: the pin's `intersect::views`. Each NURBS curve extruded both ways
  by `REACH_MARGIN · D / sin θ` (the pin's bound) as the exact tensor product of the curve and a
  degree-1 run, the two intersected by `general::intersect` with `within` the resolution's
  `approx` (the pin's `approx_tol3d`). The branches come back with their certificates (the pin copied
  each as a B-spline; the branches are B-splines already). `ViewsError::{Direction, Parallel, NoSize,
  DoNotMeet, Extrusion, Ssi}`.

**Map** (pin fn -> scx fn):

- `topology/api_projection.rs`:
  - `project_curve_onto_brep` -> `scx_bodyq::project_curve_onto_body` (whole; `NoBrepGiven`,
    `NoCurveGiven` cannot be written, `NoProjectedCurves` is the empty answer).
  - `topology/brep/p1.rs::create_parallel_projection_curves` (its face loop and `subset_faces`) ->
    `project_curve_onto_body`'s face loop and `faces` (whole).
  - `surface/surface/p7.rs::create_parallel_projection_curves` (per surface) ->
    `scx_surface::project_curve` (partial: closed forms for plane, cylinder line, cone generator; the
    rest `NeedsFitter`, step 5).
  - `topology/face/p2.rs::create_curves_by_trimming` -> `scx_bodyq::project` `trim` (whole, Sampled
    `ProjectTrim`).
  - `project_brep_onto_plane`, `visible_curves`, `source_ref`, `owner_reaches_edge` ->
    `scx_hlr::project` (replaced by scx design, 81).
  - `create_silhouette_curves` -> `scx_hlr` silhouettes (replaced by scx design).
  - `project_curve_onto_surface` -> `scx_surface::drop_curve` (partial: closed forms; others
    `NeedsFitter`).
  - `plane_projection`, `crv_on_surf_plane_projection` -> `scx_surface::project_curve` onto a plane
    (whole: every kind exact).
  - `unit_normal`, `box_and_length`, `curve_zone_tol_3d` -> `UnitVec3` and the resolution's zone
    (replaced by scx design: no per-call tolerance).
- `intersect/views.rs`: `curves_from_views` -> `scx_ssi::views::curves_from_views` (whole);
  `views_do_not_meet` -> `ViewsError::DoNotMeet` (whole); `union` -> `Extent3d::hull` (duplicate of
  it); `both_ways` -> `views::both_ways` (whole, exact net in place of `create_extrude`); `spline`
  -> none (replaced: branches are B-splines).
- `intersect/topology_solver/{p1,p2,projected_bound,projected_metric,projected_residual}.rs`
  (`GlobalSolver` and its projected residual, bound and metric) -> `scx_ssi` (surface pairs),
  `scx_boolean` (the topology intersector) and `scx_bodyq::rays` (shell rays) (replaced by scx design,
  86 IN2-IN7); `silhouette_accuracy_tests.rs` -> `scx-hlr` silhouette truths.
- `topology/shell.rs::ShellRayWorld` (`shell_ray_sector`, `class_entity`) and
  `query/brep.rs`'s impl for `BrepQuery` -> `scx_bodyq::classify_point` step 2 (`rays`) and
  `sides_along`/`side_at_touch` (replaced by scx design: no trait between the ray and the body).
- `SmFace::FindVertexSector` (`boolean/topology_intersector/p1.rs`, `topology/brep/p9.rs`) ->
  `scx_bodyq::{side_at_touch, sides_along}` (replaced by scx design).
- `topology/vertex/corner.rs`: `null`, `vertexuse_face`, `face_surface`, `vertex_scaled_zero`,
  `brep_xsect_tol_3d`, `xsect_tol_3d_of_brep` -> none (helpers of the test below; the coincidence is
  `scx_num::units::coincident`); `is_within_xsect_tol_3d_of_faces`, `gap_point_normal`,
  `has_parallel_faces`, `calc_corner_from_faces`, `is_on_face_corner`, `assert_test_vertex1` ->
  `scx_check::gaps` (vertex against edge ends, edges on faces) and `Draft::finish` (replaced by scx
  design: the vertex is a ball, 09 §3; no three-surface corner solve).
- `query/point_identity.rs::ordered_nearby_points` -> `scx_planar::point_identity::ordered_nearby_points`
  (whole, IN9).
- IN5, `heal/face_props.rs` (`FaceProps`, `LoopProps`, `Looptree`, `SeamProblem`, `ClassifyLoopsOut`,
  the `set_props*` stages, `is_point3d_on_pole`, `has_problems`): the SMLib healer's per-face cache,
  not ported with the healer (75 R3) -> its reads are `scx_brep` boundary trees (`contains_uv`, loop
  winding) and `scx_bodyq::{face_uv, face_contains, faces_at}` (replaced by scx design).

**Decisions** (each with its adversarial check).
1. *The trim samples, as the pin does, rather than intersecting the image with the face's edges.*
   For: the pin's logic, one path for every surface kind the projection answers, and `face_foot`
   already places a point against the loops. Against: an exact cut (the image against each edge
   curve in uv) is certifiable on planes with lines and arcs (`scx_planar::crossings`, as
   `scx-boolean`'s imprint does). Check: that region builder is `pub(crate)` in `scx-boolean`, which
   `scx-bodyq` may not use; a second copy would be a second path for the same cut. Recorded as Owed,
   certification later from the ledger (12-01 parity first).
2. *`Along` on a cylinder before `NeedsFitter`.* For: whatever the curve, a projection line along
   the axis meets the wall nowhere or everywhere, so the honest answer is the refusal the line already
   had; a body's walls are skipped, as the pin's degenerate images are. Against: it changes an
   existing path. Check: its only caller is the new function; a test pins it.
3. *Views return the branches, not B-spline copies.* For: the branches carry what was proved and are
   B-splines already. Against: a caller that wants only curves maps `branch.curve`. Check: no caller
   yet; the pin's four tests read the curves.

**Tests.** `scx-bodyq/tests/project_onto_body.rs` (6, new): a line over a holed plate lands in two
runs on each cap and on no wall; a circle wider than the plate lands in four arcs between the closed-form
angles `acos(5/6)` and `asin(5/6)`; a circle inside lands whole and `faces` keeps the other cap out; a
line beside the plate lands nowhere; a line along a cylinder lands in two rulings at `±sqrt(r² - y²)`
cut to its height; a circle onto a wall is `NeedsFitter` naming the wall. The pin's
`null_and_zero_inputs` and `each_missing_argument_names_its_cause` test arguments the types cannot
omit; `an_owned_conic_without_nurb_projects_the_nurb_of_its_owner` tests a NURBS copy scx does not
keep: none ported, on purpose. `scx-ssi/tests/views.rs` (4, new): the pin's four tests, each meeting
point checked against Bernstein's form of both views to `2 tol (1 + slope)`. `scx-surface/tests/project.rs`:
`a_ruling_projects_across_a_cylinder_to_its_two_hits` extended on purpose (a circle and a slanted line along a cylinder's axis are `Along`). No test removed.

**Work counts.** No existing caller's work changes: the new functions have no caller yet, and the
`project_curve` change only moves a refusal earlier (one dot product per call, no case answered
before is answered differently but the two now `Along`).

**Open.** The trim's `ProjectTrim` proof (an exact cut on planes by `scx_planar::crossings` when a
shared region builder exists outside `scx-boolean`); `project_curve`'s NURBS and slanted cases (step
5's fitter); a caller (ops `sweep::project_curves`).


## IN1 as built (12-02)

IN1 decided each `geom` leftover as needed (built) or replaced (named, and mapped in
`88-data/pin_fn_ledger.tsv`, 35 rows moved). Sources: the pin only. One item was needed: **`paper_gaps`**, now
`scx_planar::paper_gaps`. No item needed a new algorithm.

| Item | Decision | By what |
|---|---|---|
| `paper_gaps` (`cut`, `extend`, `centre_cross`, `projected_endpoints_are_distinct`, `straight_length`) | **Needed**: the app's drawing centre marks (`drawing_centre_mark`), break lines (`drawing_break`, `cut`), centre lines and the scene's stroke length call the ops wrappers | `scx_planar::paper_gaps::{cut, extend, centre_cross, projected_ends_apart}`; `straight_length` is `Point2::distance` |
| `SmGrid` / `geom::grid` | **Replaced** (rows already mapped by PI4: `Grid::new` ported to `scx_check::clearance::Grid::new`, the voxel grid of surface and hierarchy elements to the spatial indices) | `scx_check::clearance::Grid`, `scx_num` indices |
| `SmTools` (`geom::tools`) | **Replaced**: `find_edge`, `find_face` (pin caller `query::api_queries`) by `scx_bodyq::pick_at`, which returns every entity within an aperture and does not stop at a tie; `find_first_point_within_tol_to_pnt`, `find_first_vertex_within_tol_to_pnt` (callers `trimming_tools`, `brep` p7) by point identification on certified incidence; `find_coincident_edge`, `find_edge_proved_along` (callers boolean merge, blend insertion, brep p7) by the certified edge identification of the stitch's edge stage; the private curve helpers by `scx_curve` and `scx_surface::gap` | `scx_bodyq::pick_at`, `scx_stitch::points::identify`, `scx_stitch` edge stage (`curve_curve_gap`), `scx_boolean::imprint_curves` |
| `SmRelation` (`geom::tol::Relation`) | **Replaced**: a skip-pairs container of three pin callers (boolean merge p3, offset merge, sweep store); each scx caller holds its pairs in a `BTreeSet` of typed ids (`scx_boolean::classify`'s coincident faces) | std `BTreeSet`/`BTreeMap` |
| `plane_departures` and `plane_height` | **Replaced** (rows already `ported` by PI4) | `scx_surface::axial::axial_section` |

### `paper_gaps`

The cut of a paper stroke around crossing lines and convex text boxes by the parameter-interval method (Liang and Barsky;
Cyrus and Beck: the pin's own citation), the stroke extension, the centre-mark strokes and the projected-ends test,
whole, with typed errors (`PaperError`, in the order the pin checks) in place of `InvalidInput`, `Point2`/`Point3` in
place of arrays, and `Option` of `centre_cross` as an error. The decisions use the pin's absolute and angular
tolerances (`EPS = 1e-9`, `ANGLE_EPS = 16 EPSILON`): a `Cut` carries `Basis::Sampled { owed: Owed::PaperGaps }`.
**New Owed `PaperGaps`: record tag 23** (the coordinator's number; main's highest at this branch was 17, the tags 18 to
22 are other builders'). Owed: the cuts' parameters as certified intervals. Pin source `geom::paper_gaps::cut`.

Tests (`tests/paper_gaps.rs`, 9, closed forms): a crossing line cuts `2 margin` (pieces `[0, 3.5]` and `[4.5, 10]` with
their distances); a box cuts its interval widened by the margin, either way round, and a stroke inside a box has nothing
left; a diamond and an oblique chord (cut where the stroke meets `|x - 5| + |y| = 2`); a collinear line cuts its overlap
and a parallel one apart nothing; overlapping cuts merge and the pieces add up to the length less the cuts; the errors by
cause (coordinates, margin, degenerate strokes and lines, a bow tie and a flat box); an extension reaches `overshoot` past
both ends along the stroke (`(0,0)-(3,4)` by 5 gives `(-3,-4)` and `(6,8)`); the centre mark's strokes; a line along the
view direction projects to a point.

### Pin function map

- `geom::paper_gaps::{cut, extend, centre_cross, projected_endpoints_are_distinct, cross, valid}` -> `paper_gaps::{cut, extend, centre_cross, projected_ends_apart}` (whole)
- `geom::paper_gaps::{straight_length, bad}` -> `Point2::distance`, `PaperError` (replaced)
- `solidcore_ops::paper_gaps::*` -> the same (the wrappers over the geom functions)
- `geom::tools::*` -> replaced or not needed per the table; the ledger rows name each
- `geom::tol::Relation::*`, `Cardinality::code` -> std sets and maps held by the caller (replaced)

### Open

- Certify `PaperGaps`: decide each crossing and box entry on intervals.
- The pin's `Cardinality::from_code` row (a duplicate of another from_code) is left as the PI2 scan has it.

## IN4b as built (12-02)

**What landed.** `scx_bodyq::project_curve_onto_body` now picks one path per face and image piece:

- *Exact cut* (new). When the image's uv curve on the face (`scx_surface::pcurve_of`) is a line,
  circle or ellipse, and every boundary pcurve of the face is a line, circle, ellipse or an angle line
  at one height (a rim of a surface of revolution, straight in the NURBS-compatible uv), the cuts are
  the certified crossings (`scx_planar::crossings`) of the image with each boundary curve in uv.
  Conics go in as rational quadratic pieces of at most a quarter turn, `apex = C + (P(m) - C)/cos h`
  and middle weight `cos h`; a piece's own parameter maps back to the angle by
  `m + 2 atan((2s - 1) tan(h/2))`. Each meet is cut at the middle of its proved bracket; overlaps are
  cut at both ends. Between two cuts the image does not cross the boundary, so one point in each run's
  middle (`face_foot`, as before) says whether it is on the face. Boundary pieces whose control-point
  box is more than the zone from the image piece's are skipped. The runs are Certified under the new
  `Claim::CutAtBoundary` (record `ClaimKind` tag 7, `cut_at_boundary`; brep content word 7), method
  Bernstein, bounded by the widest bracket's chord in mm. This covers planes with line and arc edges
  and cylinder (or cone, sphere, torus) faces whose image is a ruling or a parallel and whose edges are
  rulings, seams and rims.
- *Sampled trim* (IN4's, unchanged logic, split into `sampled_cuts` and `keep`). Taken when either
  side has no closed form in uv (a NURBS image or edge, an angle line that climbs, an `OnChart` or
  `AngleWave` pcurve), or when the crossings refuse a pair (`Undecided`, `Pending`, `Degenerate`).
  Still owes `ProjectTrim`.
- *Fitter* (new, in place of the `NeedsFitter` refusal). The pin's
  `create_parallel_projection_curves` fallback: the curve as a NURBS curve over its extent (a line as
  degree 1, a circle or ellipse as quarter-turn rational pieces knotted at their angles, a NURBS curve
  as is), swept both ways along the direction by `scx_ssi::views::both_ways` (now public) to
  `2 * max_distance(curve box, face box)`, the pin's `4 * max_distance` moved back by half; met with
  the face's surface over its uv extent by `scx_ssi::general::intersect`; each branch cut by the
  sampled trim. `from` comes from the branch's pcurve on the sweep (u is the source parameter, through
  the quarter-turn map for a conic). New Owed `ProjectFit` (record tag 25, pin method
  `surface::surface::create_parallel_projection_curves`; `surface::` added to the prefix test).
  Touch points and coincident regions of sweep and surface give no run. A parabola or hyperbola still
  refuses as `NeedsFitter` (no NURBS form here yet); the intersector's refusals surface as the new
  `BodyqUnsupported::Fitter { face, cause }`.

**Pin fn -> scx fn.** `surface::Surface::create_parallel_projection_curves_in` (p7.rs) ->
`project.rs::fit`; `BSplineSurface::create_linear_sweep` + translate -> `scx_ssi::views::both_ways`;
`do_intersection` -> `scx_ssi::general::intersect`; `face2::create_curves_by_trimming` ->
`exact_cuts` (closed forms) or `sampled_cuts` + `keep`; the curve's NURBS copy -> `nurbs_of`.

**Decisions** (each with its adversarial check).
1. *Crossings against each boundary pcurve, not a region builder.* For: `scx_planar::crossings` is
   public and certified; the side of each run is still read by `face_foot`, so no second
   classification path exists. Against: IN4's note expected a shared region builder. Check: the
   region builder decides containment, which `face_foot` already does; only the cut places were
   uncertified, and those are what the crossings give.
2. *Undecided crossings fall back to sampling, per piece.* For: the answer stays total; the basis says
   which path ran. Against: two paths for one face kind. Check: the choice is fixed by the inputs
   (kinds, then the crossings' own verdict), and the fallback's basis is Sampled, so no Certified run
   rests on samples.
3. *The fitter's branches are trimmed by sampling.* For: a traced NURBS branch has no closed-form uv
   image to cross. Against: a NURBS uv pcurve could go to the crossings as Bézier pieces once `Pending`
   Bézier pairs land. Open.

**Tests.** `scx-bodyq/tests/project_onto_body.rs` (6): `a_circle_onto_a_wall_needs_the_fitter`
replaced on purpose by `a_circle_onto_a_wall_lands_on_both_sides_by_the_fitter` (it proved the
refusal, which is gone): a radius-1 circle projected along `-x` onto a radius-3 wall lands on the near
and far sides, every point with `x² + y² = 9` and `(y, z)` on the circle to 1e-3, each run's start at
the source point of its `from`, and the runs' `from` totalling `2π` on each side.
`a_line_over_a_holed_plate_lands_in_two_runs_on_each_cap` now asserts the Certified
`CutAtBoundary` basis (was Sampled `ProjectTrim`); `a_line_along_a_cylinder_lands_in_two_rulings_cut_to_its_height`
asserts it too. Other expectations unchanged. No test removed.

**Work counts** (side-channel counters, not committed: points placed against a face by `face_foot`,
and certified crossing calls; time per call in release over 500 calls on one build server, before
and after in one session).

| test | before: placed | after: placed + crossings | before µs/call | after µs/call |
|---|---|---|---|---|
| holed plate, line | 188 | 10 + 12 | 506 | 31 |
| wider circle, plate cap | 174 | 12 + 8 | 26 | 38 to 41 |
| circle inside the cap (all faces; one face) | 44; 22 | 8 + 0; 4 + 0 | 6.2; 2.9 | 6.4; 3.1 |
| line beside the plate | 44 | 2 + 0 | 2.4 | 1.3 |
| line onto a cylinder, rulings | 112 | 6 + 4 | 118 | 8.8 |
| circle onto a wall | refused | 88 placed (fitter, sampled trim) | refused | 10 177 |

The crossings' refinement first narrows a root by `F`'s sign at each bracket's middle (the
coefficient bounds' de Casteljau value in plain floating point, widened by a rounding bound, so a
sign is taken only when certified), builds the piece on the bracket reached once by blossoms, and
leaves the last two levels and the settling of the root's place to the halving as before; the
polynomials are fixed-size arrays, so halving allocates nothing. The wider circle's halvings went
from about 160 to 32 per projection (8 crossing calls), 184 to about 40 µs.

**Against.** The wider circle (a circle image crossing a plate's rim) is about 1.5 times the old
sampled route's time (38 to 41 µs against 26). Accepted: a certified cut replaces a sampled one, and
the other cases are 2 to 16 times faster. About two thirds of the remaining time is outside the
crossings (the projection itself and its trigonometry). `scx_features::project_onto_face` (PT41)
calls this function, so the change reaches real work.

**Open.** Cut the projection and trigonometry part of a circle image's time; `ProjectTrim` stays
owed for the sampled fallback and `ProjectFit` for the fitter's trim; NURBS uv curves (the fitter's
branches, NURBS faces' edges) to the crossings as Bézier pieces when `Pending` Bézier pairs land; a
NURBS form for parabolas and hyperbolas.

## IN4c as built (12-02)

**Goal.** IN4b's Open: bring the wider circle (a circle image crossing a plate's rim) back to the old
sampled route's time or below, on one certified route.

**Correction to IN4b's Against.** A frame-pointer profile puts about three quarters of that case's
time inside `scx_planar::crossings`, not outside it; the projection and its trigonometry were about
an eighth. The cuts below are where the time was.

**Changes.**
1. *A point value is one de Casteljau evaluation.* `sign_at` took `F`'s value at a bracket's middle
   through `blossoms`, which builds all `n` blossoms, twice; `value_at` runs the one triangle in plain
   floating point (same steps, same `steps_error` bound).
2. *The narrowing runs to the resolution.* `Job::narrow` stopped two levels (`MARGIN`) short and left
   them to the halving, which halves seven polynomials per level. It now runs while the estimated
   diameter exceeds the resolution; the halving still takes any level the estimate missed and settles
   the root's place. Both decide a middle by its certified sign, so they pick the same side. `MARGIN`
   is gone.
3. *No cuts at the image's piece joints.* `exact_cuts` pushed each quarter piece's ends as cuts. The
   pieces join on the image itself, so a joint cuts nothing; each one cost an `atan`/`tan` and a
   `face_foot` placement for a window that `keep` merged back. Only the extent's ends and the
   crossings are cuts now.

**Counts** (main box, one P-core pinned, release; instructions per call from `perf stat` user
instructions over 10 000 calls, two runs agreeing within 0.3% except the 15 k cases within 2.5%; µs is
the best of 15 × 500 calls on a quiet box).

| case | old sampled route: instr, µs | IN4b (main bc2c45ab): instr, µs | IN4c: instr, µs |
|---|---|---|---|
| holed plate, line | 9 428 000, 464 | 420 100, 21.0 | 417 300, 21.7 |
| wider circle, plate cap | 472 400, 23.1 | 584 300, 28.9 | 372 300, 18.4 |
| circle inside (all faces) | 112 400, 5.2 | 79 500, 4.3 | 48 900, 2.8 |
| circle inside (one face) | 56 400, 2.7 | 39 800, 2.2 | 24 600, 1.5 |
| line beside the plate | 47 600, 2.1 | 15 800, 0.9 | 14 200, 0.9 |
| line onto a cylinder, rulings | 1 993 400, 107 | 101 700, 5.8 | 100 200, 6.3 |
| circle onto a wall (fitter) | refused | 153 280 000, 9 435 | 153 283 000, 9 420 |

No case does more work: every instruction count is at or below IN4b's (the fitter's +0.002% is
noise). The holed plate's and rulings' µs differ by more than 1% in that pass, but interleaved
repeats of both builds (5 each, a loaded box) overlap: holed plate 64.0 to 68.4 against 64.9 to 66.8,
rulings 17.4 to 18.0 against 16.8 to 18.2. On a second machine the same ratios put the wider circle at about
25 µs against the old route's 26.

**Against.** The narrowing now carries the last levels by plain-float point values where the halving
had carried them by halved interval polynomials; a middle whose sign is not certified still goes to
the halving, so no decision rests on an uncertified sign.

**Open.** The halving itself (seven interval polynomials per level) and `restrict`'s O(n³) blossoms
remain the largest costs inside the crossings; a cheaper restrict (f's triangle once, then the `b`
steps) is the next cut if a case needs it.




## IN3 as built (12-02)

Row IN3 (the curve-on-surface and projection family). Per the owner's 12-02 rules the port takes
the whole family, not only the parts that app-corpus code calls. It is a logic-level port in scx
idiom and is truth-tested against closed forms. Five modules landed; the sketch-level spline and fit
projection is Open.

**Built.**
- `curve_plane` is PT43's `scx_curve::plane_of`, which reached main while IN3 was in flight. IN3's own
  port of it was dropped at the merge in favour of main's, with its 6 tests.
- `scx_surface::geodesic_offset` (the pin's `curve::geodesic_offset`): the pin's marching and
  fitting method. The result is `Basis::Sampled { owed: Owed::GeodesicOffset }`, because the pin's
  stations are sampled and the bound is uncertified.
  - New `Owed` kind and record tag `geodesic_offset` = 44 (the coordinator's number; main's highest at the merge was `path_skin` = 37, and 38 to 43 are other builders').
  - Typed `GeodesicOffsetError`.
- `scx_surface::IsoCurve` (the pin's `iso_curve`): a surface's constant-parameter curve, with exact
  jets.
  - It joins `AnyCurve` as `OnSurface` with a line uv (`IsoCurve::on_surface`), not as a new arm.
  - A NURBS iso curve is bit-identical to `NurbsSurface::iso`.
- `scx_surface::TangentField` (the pin's `tangent_field`): the cosine-blended cross tangent taken
  into the tangent plane, with `create`'s end checks.
  - The derivative is the exact chain rule. The pin takes a 1e-8 forward difference.
- `scx_curve::ProjectedCurve` and `Projection` (the pin's `projected_curve`): parallel, perspective
  and "rotation" images, checked and made unit when they are built.
  - Perspective derivatives are exact to any order (quotient-rule recurrence). The pin projects
    each derivative from the already projected point, which is not the derivative (truth over pin).
  - A point in the eye's plane has no image (`None`), where the pin divides by zero.
- `scx_planar::sketch_projection` (the pin's `conic_projection` core): `plane_relation`,
  `project_points`, `projection_scale`, `project_ellipse`, `line_or_point`, `coalesce_linear` and
  `circle_plane`, using the pin's fixed sketch tolerances as named consts.

**Pin function map.**

| pin | scx | status |
|---|---|---|
| `curve_plane` (ops), `plane_of` | `scx_curve::plane_of` | ported by PT43 (IN3's copy dropped) |
| `geodesic_offset` (whole module) | `scx_surface::geodesic_offset` | ported, Sampled |
| `iso_curve::{new, evaluate, evaluate_point, natural_interval, knots}` | `IsoCurve::{new, jet, point, domain, knots}` | ported |
| `iso_curve` as a curve kind | `IsoCurve::on_surface` (`AnyCurve::OnSurface`) | replaced: no arm |
| `tangent_field::{new, create, end_tangents}` | `TangentField::{new, create}` | ported |
| `tangent_field::{evaluate_point, field_point}` | `TangentField::value` | ported |
| `tangent_field::{evaluate, field_evaluate}` | `TangentField::jet` | ported, exact derivative |
| `TangentFieldCurve`, `TangentDirType`, equality, I/O | none | replaced: only `Interpolate` exists upstream; no curve kind or database in scx |
| `projected_curve::{new, set_canonical, make_ortho_normal}` | `ProjectedCurve::new`, `Projection::{parallel, perspective, rotation}` | ported |
| `projected_curve::{evaluate, evaluate_point}` | `ProjectedCurve::{jet, point}` | ported; perspective derivatives corrected |
| `projected_curve` passed-along queries (interval, knots, trim, reverse, continuities) | the base curve's own (`ProjectedCurve::curve`) | replaced |
| `projected_curve::{transform, approx_eq, copy, read_from_db}`, `OwnsCurve`, `Unknown` kind | none | Open (transform); replaced (rest) |
| `conic_projection::{plane_relation, project_points, projection_scale, project_ellipse, line_or_point, coalesce_linear, circle_plane}` | `scx_planar::*` (same names) | ported |
| `conic_projection::{classify_control, classify_control_at_plane, project_control_between, classify_pieces, one_arc_chain, project_arcs}` | none | Open |
| `spline_projection` (whole module), `fit_projection` (whole module), ops `conic_projection` wrappers | none | Open |

**Tests.**
- scx-curve `projected` (4).
- scx-surface `geodesic_offset` (4), `iso_curve` (3) and `tangent_field` (3).
- scx-planar `sketch_projection` (4).
- All are closed forms: lines, circles and their ellipses, latitudes, the cosine blend, eye rays,
  finite differences for exact derivatives, and refusals.

**Shared paths.** One shared path changed: `Owed` gained `GeodesicOffset` (`ALL` is now 28) and
`scx-record` gained tag 44. This was checked across the workspace (counts in the hand-back) and by
`cargo xtask sampled-ledger`. Everything else is new modules.

**Against.**
- Perspective derivatives and the tangent-field derivative now differ from the pin's values.
  They are exact where the pin's are not.
- Sketch projection keeps the pin's fixed tolerances in a crate that otherwise has none.
- The pin's "rotation" projection is an orthogonal projection onto the axis's plane, not a rotation.
  It is kept as the pin's formula and flagged.

**Open.**
- The control-spline classifier and arc chain from `conic_projection`.
- `spline_projection` and `fit_projection`: about 1900 lines coupled to the pin's prism `PlanarSpline`
  and `PlanarPiece`. They need `scx_planar::spline` pieces as their input.
- `ProjectedCurve` transform.
- Whether "rotation" should be a true rotation.
- `TangentField` has no AnyCurve arm, because nothing in scx makes one yet (upstream makes it only
  as a corner-blend temporary).

## Crate name (12-02)

`scx-weld` was renamed `scx-weld-features` and back on 12-02: by Brett's later ruling of that day, a feature crate takes its family's name with no "features" suffix (research 89).
