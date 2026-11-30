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

## 14. FE2 as built (11-30)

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
