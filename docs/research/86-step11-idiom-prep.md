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
| emboss and wrap | `A/kernel/src/emboss*` | geometry in core (§9 Q3), composition in `scx_features` | FE5a, FE5b |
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
- **Emboss (FE5).** Wrapping a planar curve onto a cylinder is geometry and goes to core (§9 Q3,
  recommended `scx-make`); FE5b composes it with a Boolean.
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
| FE5b | features + core | Build the wrap in its home, compose emboss in features; 18 inventory rows | L | FE5a, FE1 | per FE5a | Opus |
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
FE1 → FE2 → FE6a ; FE1 → FE4 (and TE6, TE8) ; FE1 → FE6b, FE6c ; FE5a → FE5b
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

**Waits on:** FE4 on 79's TE6 and TE8; CD1 on the Q2 and Q7 rulings; FE5b on FE5a's ruling.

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
  alternative. 01 §1.3 does not list emboss (it is application code).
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
