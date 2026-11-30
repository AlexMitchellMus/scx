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
| 11-30 | Proposed 11-30, for owner review (settled by CD0) | **CADIR through a neutral model in scx**, the converter from `cadmpeg-ir` in the application; no new `layers.txt` group (CD0 study) | R20. Against: duplicated types | 86 §6, CD0 study |

## 12. What this note did not do

- It did not build or run anything, or count work; the counts are line and pattern counts.
- It did not plan `scx-rebuild` (85) or RB6 itself (84).
- It did not read the application beyond the files 01 and the inventory name.
- It moves the two offset-ribbon inventory rows to 80's OF rows without editing 81-data.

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
