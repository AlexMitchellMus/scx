# 84 - Reuse across rebuilds: what the architecture guarantees

Written for solidcorex, 2026-11-30 (task RB1). A design note: no kernel code changes.

**The question (owner).** A CAD document rebuild re-evaluates the history from the start. Every
operation makes new records, so the caches attached to records (geometry, face and body cells,
01 §3.1-3.4) start empty on every pass. What should the architecture guarantee so that work from
earlier passes can be reused, even when the history changed upstream?

Trust: READ for the call-site audit (base `bc46fe76`), MEASURED for the probe (§2, release build,
one throwaway example not committed, timers and `Scratch::len` read from outside, no repo
counters), JUDGED for the proposals. Sources: 01 §3, §6; 04 rows 11-27 (work counts, CX1, MA5,
BW2) and 11-30 (SK-arch); research 47 (proof share), 51 (content validation cost); the public
documentation of rustc's incremental compilation (red-green marking with 128-bit fingerprints) and
of Salsa (MIT/Apache-2.0; "backdating", where a recomputed value equal to the old one keeps its
dependents valid); Mokhov, Mitchell and Peyton Jones, *Build systems à la carte* (ICFP 2018: early
cutoff, verifying traces versus constructive traces). The pin has no memo of this kind (its proof
cost and repeats are what research 47 measured), so it offers lessons, not a design.

## 1. What exists today (READ)

`scx_brep::op::Scratch` is a `BTreeMap<(TypeId, u64), Box<dyn Any + Send + Sync>>` with `get`,
`insert`, `len` and `is_empty`. The caller owns it and passes `&mut Scratch` in `Cx`. Nothing
stops a caller keeping one `Scratch` for the life of a document. It has no `remove`, no `clear`,
no size accounting and **no eviction**: it grows until it is dropped.

### 1.1 Every call site

| Crate, file | Role | Verifies full input on a hit? |
|---|---|---|
| `scx-mass` `memo.rs` (`volume`, `area`, `face_area`, `mass` through `body.rs`) | reads and writes: one entry per face integral, keyed by `mix` of the face's record bits (set, accuracy, grown box, surface with sense, every use's pcurve, interval, bound, and a bounded use's edge curve and vertices) | **yes**: the entry keeps `bits: Vec<u8>` and a hit needs `e.bits == bits`; a collision only replaces the entry |
| `scx-bodyq` `tight.rs` (`tight_box`, `tight_body_box`, and `recognize/prism.rs` through it) | reads and writes: an `EdgeEntry` per edge and a `FaceEntry` per face | **yes**: the entry keeps the input (`EdgeIn` curve and interval or point; `FaceIn` margin, surface, every use's sense, geometry and edge input) and the tolerance bits, and a hit needs both equal (an `Arc` payload compares by pointer first) |
| `scx-mass` `edge.rs` (`edge_length`) | takes `&mut Scratch` and ignores it (`let _ = scratch`) | n/a |
| `scx-step` `write.rs`, `write/validation.rs` | forwards `cx.scratch` to `scx_mass::mass` for the validation properties | through `scx-mass` |
| `scx-boolean` `nary.rs`, `scx-repair` `repair.rs`, `scx-mesh` `parts.rs` | forward `cx.scratch` to nested operations | through the callee |
| `scx-check` `contract` | takes `&Cx`, so it **cannot** write the scratch; proofs are never memoized | n/a |
| `scx-make`, `scx-repair` `sew.rs` | `Scratch::new()` in tests only | n/a |
| `scx-tess` `FaceScratch`, `scx-algo` `bernstein.rs` | unrelated local buffers that share the word | n/a |

So the brief's list of users is wider than the code: **two modules memoize** (mass face integrals
and tight boxes); the rest forward or ignore the scratch. Both memos store the full input and
compare it, both charge the recorded work on a hit (04, 11-27), and both keep only finished
answers. Neither produces warnings, so "replay warnings" has no user yet. **No 64-bit collision
can return a wrong answer today.** That holds by convention, though: `Scratch::get` hands back
whatever sits under the key, and a third user that forgets the compare would be unsound.

One more check on what each key leaves out. Mass leaves out ids and sides (applied after, outside
the memo), which is right: a face a Boolean keeps or renumbers hits. Tight boxes read the body's
resolution only through the margin and the tolerance, and both are in the entry, and
`Face::side_of_cell` reads the face record alone (`Boundary::of(rec)`). Neither memo reads a
`Settings` field. Neither key holds a code version, so a `Scratch` must never outlive the process
(it is not serializable today, which is correct).

## 2. Measurements (MEASURED)

A seven-step history on a block: four corner holes, a boss, a pocket, a bore through the boss
(7 Booleans; 81 faces over the 7 step results). After each step the probe runs `mass` (`MassSpec`
at relative accuracy 1e-9), `tight_body_box` and `scx_check::contract`. A mass `Scratch` and a
tight-box `Scratch` are kept across five passes; "new" is the growth of `Scratch::len` (a miss
inserts; a hit inserts nothing). The Booleans and the contract get a fresh scratch each time (they
do not memoize). Release build, single runs after a warm-up pass; times vary about
±2% between runs.

| Pass | Mass entries new / kept | Tight entries new / kept | Mass ms | Tight ms | Boolean ms | Contract ms | Mass work units |
|---|---:|---:|---:|---:|---:|---:|---:|
| A, cold | 28 / 28 | 70 / 70 | 32.2 | 0.56 | 1.40 | 7.49 | 839,521 |
| B, same history | 0 / 28 | 0 / 70 | 0.14 | 0.07 | 1.36 | 7.39 | 839,521 |
| C, hole 1 radius 4 to 5 (step 1 of 7) | 12 / 40 | 15 / 85 | 26.4 | 0.17 | 1.39 | 7.65 | 861,858 |
| D, bore radius 6 to 7 (step 7 of 7) | 3 / 43 | 6 / 91 | 6.6 | 0.15 | 1.36 | 7.37 | 838,744 |
| E, block length 120 to 125 (step 0) | 18 / 61 | 34 / 125 | 26.2 | 0.26 | 1.39 | 7.42 | 834,817 |
| C, D, E each cold (fresh scratch) | 28 | 70 | 32.0 to 32.8 | 0.56 | 1.40 | 7.4 to 7.7 | as above |

What it shows:

- **Within one pass** the mass memo already hits 53 of 81 lookups: a face no later step touches
  keeps its bits, so every step after the first re-reads it.
- **Across passes**, a kept scratch makes an unchanged history 230 times cheaper in mass and 8
  times in tight boxes. After an upstream change (C, E) it still hits most lookups (C: 12 misses of
  81), but saves only 18-20% of mass time. INFERRED: the faces that change are the expensive ones:
  the block's top and bottom faces hold every hole's loop, so any hole edit makes them new faces.
  A memo per loop or per use term (the integral is a boundary sum, Green in uv) would hit there
  (follow-up RB8).
- **Work counts are independent of warmth in practice**: pass B charges 839,521 units exactly as
  pass A, and each warm pass equals its cold rerun.
- **Proofs are not reused at all.** The contract costs 5.3 times the Boolean on this model and is
  the same on every pass. Of the Booleans themselves, an operation memo keyed by input content hits
  7 of 7 in pass B, 6 of 7 in D (the unchanged prefix: 1.11 ms of Boolean and 5.47 ms of contract
  saved), and **0 of 7 in C and E**: every step after a change sees a new input.
- **Content identity is cheap.** Writing every face's surface and pcurves with the record writer and
  folding them with `mix` takes 0.035 ms for all 7 results (81 faces, about 0.43 µs a face): 2.5%
  of the Booleans, 0.4% of Boolean plus contract.

## 3. The five proposals

### 3.1 A persistent `Scratch`

**Proposal.** The architecture guarantees that a `Scratch` kept across rebuilds is sound and
bounded:

1. *A hit is the recompute.* A memo returns the bits, the report (warnings, skips, raises) and the
   work the recompute would give. Every entry holds its full input and a hit compares it; the
   64-bit key only finds candidates. This moves from convention to type: a
   `Scratch::memo(input, fill)` entry point that stores `input: K` (with `K: Eq`) and compares it
   itself, so a new user cannot skip the compare. Both current users fit it.
2. *Eviction is blind to results.* Because of (1), dropping any entry at any time changes only
   speed, never an answer or a work count. So the policy can be chosen for memory alone. To keep
   timings reproducible (benchmarks, the performance gate), it is deterministic anyway: each entry
   carries its size in bytes and the pass it was last used in; `Scratch::end_pass()` advances the
   pass; entries unused for `k` passes go, and past a byte cap the oldest pass goes first, ties in
   key order. Never wall-clock LRU.

- **For:** the probe's 230-times saving on an unchanged history and the 18-80% savings after an
  upstream change come for free to any app that keeps its scratch. Soundness is already true at
  both call sites; the typed entry makes it hold for new ones. Eviction needs no proof of
  correctness beyond (1).
- **Against:** stored inputs cost memory, roughly the face's record bits per entry, and a tight
  entry keeps its `Arc` payloads alive. `get` must take `&mut self` (or the entry its pass in a
  `Cell`) to note last use. Memory is now bounded by a cap, not by the scratch's short life.
- **Adversarial check.** *Can a hit still differ from a recompute?* Only if the stored input misses
  something the fill reads. Both audits in §1.1 found the read set complete; a cheap guard is the
  01 §3.3 test that runs every tier-1 test with a fresh and a warmed scratch, extended to "warmed
  by a different history" (pass C's shape). *Can eviction change a verdict?* A budget that runs
  out: a hit charges the recorded work at once, the recompute charges it as it goes; both end
  `Exhausted` (MA5's rule), so no. *Does a stale entry survive a code change?* Only if a scratch
  were saved to disk; the guarantee says it never is.

### 3.2 Operation-level memos

**Proposal.** A whole operation (a Boolean, a blend) may be memoized by the caller, keyed by its
kind, its parameters, the `Document`, the `Settings` and its input bodies' content. Content
identity: a hash cell per face and per edge, a pure function of the record (01 §3.2 rule 2), and
a body cell that combines them in id order with the body's topology and ids (the result's ids
depend on the inputs' ids, so they are part of the key here, unlike §3.1's geometry keys). A hit
compares the stored input bodies with the new ones: `Arc::ptr_eq` per record first (records kept
by sharing are equal at once), field equality otherwise. The hash width affects only how often a
compare fails, never soundness, so 64 bits is enough.

- **For:** measured cost about 0.43 µs a face to fill the hash cells once per record, and the
  compare costs about the same as the hash. 01 §3.2 rule 6 forbids validation by content for cells
  because it costs 13-34 times a plain read on every read; here it runs once per operation call and
  costs well under 1% of the Boolean and its proof. It is early cutoff in the build-system sense:
  when an edited step gives the same body as before, every later step hits.
- **Against:** it reuses only the unchanged prefix of a history (0 of 7 hits after an upstream
  edit in the probe), which an app that caches per feature already skips. Entries hold whole input
  and output bodies (cheap `Arc` clones, but they keep every record alive). Hashing on a miss is
  added work on every operation, about 2.5% of a small analytic Boolean.
- **Adversarial check.** *Why not trust a 128-bit fingerprint, as rustc does?* rustc's answer is a
  compile that can be redone; a kernel's wrong body silently corrupts a design. The compare is
  cheap enough to make the guarantee absolute. *Where does it live?* Not in each operation crate:
  the feature layer (`scx-features`, 01 §1.1) calls operations and proves results, so it holds the
  key's parts. The kernel's part is the hash cells and the guarantee that equal content plus equal
  `Document` and `Settings` gives the same `Done` to the bit (already 01 §8).

### 3.3 Previous-answer hints

**Proposal.** None qualify now, and the architecture does not take hidden hints. A value from a
previous pass enters a result only as an explicit input stored in the document (the sketch's
start values under SK-arch, a chosen branch), so the answer stays a function of the call's inputs
and a warm and a cold rebuild run the same computation.

- **For:** two rules a hint breaks, found in checking the brief's idea of "check the previous
  answer first, accept only when certified":
  1. *The last bits.* A certified root (Krawczyk proves a unique root in a box) is a set; the
     returned `f64` comes from where the polish started. Newton from the hint and Newton from the
     cold path's start converge to the same root but can stop one or two ulps apart. Results must
     be bit-identical (01 §8). A hint is admissible only for a solver whose answer is defined
     without a start: the correctly rounded value of the unique root in a region fixed by the
     inputs, or a closed form (which needs no hint).
  2. *The work count.* A hit on a memo charges the work its fill recorded (04, 11-27). A hint on a
     changed input has no recorded cold work, so the hinted solve charges less than the cold one,
     and the budget's stop point (and `Report::work`) would depend on the previous pass.
- **Against:** interactive speed for local re-solves (a blend's stations, SSI seeds, point
  inversions) is left on the table, and research 73 shows the survey, not the march, is most of
  SSI's cost, so seeds would save little there anyway.
- **Which ops were checked.** The sketch solver (`solve` takes start values): the start is a
  document input, its answer depends on it by design, so it is not a hint. The blend's
  `Blend::station_from` (Newton from a seed, then Krawczyk): used inside one trace, where the seed
  is the previous station of the same call; across passes it would break rule 1. The SSI march
  seeds (proved by the survey): the survey is the cost, so a hint saves the cheap part. Point
  inversion on analytic surfaces is closed form. Bracket hints for 1-D roots (`local_solve1d`,
  Bernstein bisection) break rule 2 even where they meet rule 1.
- **Adversarial check.** *Could a hint path charge the cold path's work?* Only by doing the cold
  work, which removes the gain. *Could the budget rule change instead?* It could (report the work
  done, not the cold-equivalent), but then "budget N" would mean different things on warm and cold
  rebuilds, which 11-27 ruled out on purpose. Reopen only with a solver that meets both rules.

### 3.4 Interning payloads and cells across rebuilds

**Proposal.** A caller-owned interner, kept beside the `Scratch`, lets a rebuilt body take an
equal earlier payload or earlier cells. Two levels:

1. *Payloads.* A new `Arc<NurbsSurface<3>>`, `Arc<NurbsCurve<_>>` or `Arc<Procedural>` whose content
   equals one the interner holds is replaced by the held `Arc`, so cells inside the payload (01
   §3.1's geometry cells, not built yet: no payload holds a `OnceLock` today) survive, and every
   memo that compares `Arc`s by pointer (the tight box's fast path) hits without reading points.
2. *Face cells.* The face cells built today (`boundary`, `surface_box`) read the surface and the
   pcurves only, never ids. The interner keys them by that content and seeds a new record with the
   held values, the way `Draft::edit_face` already seeds a kept loop's cells
   (`FaceCells::seeded`). The record itself is not reused (its ids may differ), so helper data
   keyed by `Weak<FaceRecord>` (meshes) does not survive this way; a tessellation memo keyed by the
   same content would.

- **For:** results cannot change, because a cell is a pure function of what it is keyed by (01
  §3.2 rule 5). It reaches past an upstream change: in pass C every face whose surface and pcurves
  are unchanged keeps its boundary tree and surface box.
- **Against:** it needs the content hash of §3.2 per payload (measured cost of the same order as
  saving the record) and a full compare on a candidate, the content validation rule 6 forbids for
  cells. Here it is once per new record, not per read. Cells now held in `Box` must move to `Arc`
  to be shared. Memory needs the same cap as the scratch.
- **Adversarial check.** *Does sharing a payload `Arc` across bodies leak state?* Payloads are
  immutable and cells fill once with equal bits on any path (rule 5), so no. *Is the interner
  ambient state (C9, 01 §3.3 option c)?* No: it is a value the caller owns and passes, like the
  scratch. *Where does the swap happen?* Not inside `finish` (that would put the interner in every
  operation's signature); a separate call on a finished body (`adopt`) that returns a body sharing
  the interner's payloads and seeds, called by the feature layer after each step.

### 3.5 What the document and feature API must expose

C9 stands: no session object. What the app keeps between passes is plain values it owns:

1. **The `Scratch`**, unchanged in type, kept by the app across passes and handed in through `Cx`
   each call. Added: `end_pass()`, a byte cap, and `len`/`bytes` for the app to show or trim.
2. **The interner** of §3.4, as a value of its own, and `adopt` on finished bodies.
3. **Hash cells** on face, edge and body records, read-only and public, so a feature layer can key
   operation memos (§3.2) without a kernel change.
4. **`contract` takes `&mut` scratch access** so proofs can be memoized per edge and per shell
   (today it takes `&Cx`). Proofs are 38% of app regeneration (research 47) and 5.3 times the
   Boolean in the probe, and research 47 found 22.6% of the proof work repeats identical inputs
   within one pass.
5. **Stable inputs for anything that steers a result**: sketch start values, branch choices and
   seeds are document data, so a rebuild reproduces them; nothing reads a previous pass implicitly.

- **For:** each item is an addition; no operation signature changes but `contract`'s.
- **Against:** the app must remember to keep and pass the scratch and to call `end_pass`; a
  forgetful app gets correct, slower rebuilds, never wrong ones.

## 4. Proposed 04 row

| 11-30 | Ruled 11-30 (coordinator), for review | RB1: reuse across rebuilds is guaranteed by caller-owned values, not by a session. (1) A memo hit is the recompute: every entry holds its full input and a hit compares it (the 64-bit key only finds candidates), returns the same bits and report, and charges the recorded work; `Scratch` enforces the compare by type. (2) Eviction is blind to results: any entry may go at any time; the policy (passes since last use, then a byte cap, ties in key order) is deterministic so timings reproduce; a scratch never outlives the process. (3) Content identity is a pure hash cell per face, edge and body; it only finds candidates and never accepts one. (4) Operation memos belong to the feature layer, keyed by kind, parameters, `Document`, `Settings` and input content, verified by record comparison on a hit. (5) No hidden previous-answer hints: a value from an earlier pass steers a result only as a document input (sketch starts, branch choices), because a hint changes last bits and work counts; reopen only for a solver whose answer and work are start-independent. (6) A caller-owned interner may give a rebuilt body an equal earlier payload `Arc` or seed its face cells; results cannot change because cells are pure. (7) `contract` gains scratch access so proofs can be memoized. Not built now. Accepted. | For: both current memos (scx-mass face integrals, scx-bodyq tight boxes) already compare full inputs, so persistence is sound today; a kept scratch makes an unchanged rebuild's mass 230x cheaper and still hits 85% of lookups after an upstream edit; content hashing costs 0.43 µs a face (0.4% of Boolean plus proof); work counts measured identical warm and cold. Against: only two modules memoize, and after an upstream edit the faces that change carry most of the work (18-20% mass saving); operation memos reuse only the unchanged prefix (0 of 7 after an upstream edit); memory needs a cap; hints are given up. Open: per-loop mass terms (RB8); which proofs to key per edge versus per shell; the cap's default; cells from `Box` to `Arc`. | 84 |

## 5. Follow-up build tasks

| Task | What | Size | Depends on |
|---|---|---|---|
| RB2 | `Scratch::memo(input, fill)`: stores `K: Eq` input, compares it, charges recorded work, replays the report; port `scx-mass` `memo.rs` and `scx-bodyq` `tight.rs`; drop the unused `edge_length` parameter or use it | S | none |
| RB3 | Entry sizes, `end_pass`, byte cap, deterministic eviction; the fresh/warmed test extended to "warmed by another history" | S-M | RB2 |
| RB4 | `contract` with scratch access; memoize per-edge certificates (CF2c) and shell signs by content; before/after on the probe and the algebra suite | M | RB2 |
| RB5 | Hash cells: face (surface and pcurves), edge (curve and interval), body (combined with topology and ids); cost table on app-sized bodies | M | none |
| RB6 | Operation memo in the feature layer with record comparison on a hit | S | RB5, `scx-features` |
| RB7 | Interner: payload `Arc` substitution and face-cell seeding (`adopt`); cells to `Arc` | M | RB5 |
| RB8 | Research then build: mass memo per use term (Green boundary terms about the face's reference), so a face with one changed loop reuses the rest | M | RB2 |
| RB9 | A rebuild-reuse benchmark: the probe's history and app designs replayed with edits at the start, middle and end, reporting hits and time per pass | S | RB3 |

No row here adds work to an existing path. RB5 and RB6 will (the hash on a miss), and each must
carry its own before/after counts when built.

## 6. RB2-RB4, RB9 as built (11-30)

Four commits on one branch, each with identical results and work counts to the one before it.
Every count below is read from outside the libraries (`Scratch::len`, `Scratch::bytes`, the
mass budget's `used`, and for `tight_body_box` and `contract` the smallest budget limit under
which the call still succeeds, found by bisection). No counter was added to a library.

### 6.1 What landed

- **RB9, the rebuild benchmark** (`crates/scx-bench/benches/common/rebuild_history.rs`): the
  §2 history (a block, four holes, a boss, a pocket, a bore: seven Booleans) over five passes
  (A cold, B unchanged, C/D/E an edit at step 1, 7 and 0). Each pass runs `mass`,
  `tight_body_box` and `contract` after every step on one kept `Scratch`. It is shared by the
  example `examples/rebuild_reuse.rs` (`-- --work` adds the searched work) and the ignored test
  `tests/rebuild.rs`, which asserts that answers (mass to the bit, the tight box, the verdict)
  and every module's work equal a cold rebuild's on every pass. `Work::Fresh` searches the cold
  work on a fresh scratch per probe and `Work::Kept` on the kept one, so the test compares
  what a cold call does against what a hit charges.
- **RB2, typed memo** (`scx-brep` `op.rs`): `Scratch::memo(key, input) -> Memo::{Hit, Miss}`.
  The entry stores the full input `K: PartialEq`, and a hit needs `input == stored`; the
  64-bit key only picks the candidate. A `Hit` gives up its value only through
  `Hit::charge(|work| ...)`, so the caller's budget is charged the recorded work before the
  answer is used, and a budget stops on a hit where the recompute would. `Miss::keep(scratch,
  value, work)` is a second call because a fill may itself read the scratch. Entries are keyed
  by `(TypeId, key)`, so two memos can never read each other's entries. `scx-mass`
  face integrals (`memo.rs`) and `scx-bodyq` tight boxes (`tight.rs`) were ported, and the
  `edge_length` parameter that no fill read was dropped. The face-integral key now goes
  through the same API with no change in bits.
- **RB3, eviction** (`op.rs`): `Limits { idle_passes, byte_cap }`, by default 8 passes and
  256 MiB. `Scratch::end_pass() -> Trimmed` first drops entries unused for `idle_passes`
  passes, then drops the least recently used, ordered by `(last pass, key, type name)`, until
  the bytes are under the cap. Sizes come from a `Weigh` trait: the entry's size plus the
  input's and value's heap bytes, with an `Arc` shared with the body counted as its pointer.
  Eviction runs only in `end_pass` and never during a call, so what a call sees is fixed for
  the whole pass. The order reads no result.
- **RB4, contract proof memo** (`scx-mass` `sign_memo.rs`): `contract(body, &mut Cx, ..)`
  takes the context mutably and passes `cx.scratch` to `outward` and `volume_sign`, which
  memoize each shell's certified sign (`net_volume_sign`, which `contract` uses since main
  added it, shares the memo). The input is whether procedural faces are read as nets, then the
  record bits of the shell's weighted faces in face-id order: per face the weight and surface; per use the sense, the pcurve and
  interval (or point), the edge's slot by first appearance, the edge's box as the body grows
  it, the edge's shape, and the end vertices' points. Ids are left out, so a shell that a
  Boolean keeps or renumbers still hits. Work is the budget's `used` across the certificate,
  and a hit charges it through the mass meter. `volume_sign`, `outward` and
  `ShellGuard::check` take a `&mut Scratch`. Library callers outside a `Cx` (Boolean pinch
  nesting, STEP read and write, stitch orient) pass a fresh scratch for now, which behaves as
  before.

### 6.2 Measurements (release)

Kept scratch, then the changed passes rerun on a fresh scratch. Faces total 81 in every pass.
Work: mass in budget units; tight / contract in searched budget limits.

| Pass | Mass new | Tight new | Contract new | Kept | Kept bytes | Mass work | Tight / contract work | Mass ms | Tight ms | Contract ms |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A cold | 28 | 70 | 7 | 105 | 165459 | 839521 | 16108 / 36077 | 41.6 | 0.73 | 10.10 |
| B same history | 0 | 0 | 0 | 105 | 165459 | 839521 | 16108 / 36077 | 0.16 | 0.086 | 0.16 |
| C hole 1 (step 1) | 12 | 15 | 7 | 139 | 295308 | 861858 | 16108 / 37165 | 33.9 | 0.22 | 10.36 |
| D bore (step 7) | 3 | 6 | 1 | 149 | 323988 | 838744 | 16108 / 35693 | 8.3 | 0.18 | 2.68 |
| E block (step 0) | 18 | 34 | 7 | 208 | 467344 | 834817 | 16108 / 35633 | 32.8 | 0.33 | 9.85 |
| C cold | 28 | 70 | 7 | 105 | 165459 | 861858 | 16108 / 37165 | 41.3 | 0.71 | 10.20 |
| D cold | 28 | 70 | 7 | 105 | 165459 | 838744 | 16108 / 35693 | 41.5 | 0.74 | 10.18 |
| E cold | 28 | 70 | 7 | 105 | 165459 | 834817 | 16108 / 35633 | 43.1 | 0.79 | 10.41 |

- **Work counts:** every mass, tight and contract work number equals the RB9 baseline (before
  RB2) on every pass, warm and cold. The mass and tight entry counts are unchanged too (RB9
  baseline: A 28/70, B 0/0, C 12/15, D 3/6, E 18/34).
- **RB4 saving:** an unchanged rebuild's contract goes from 9.3 ms (RB3, same machine) to
  0.16 ms, which is 58x. An edit at the last step (D) certifies one shell instead of seven:
  2.7 ms against 10.2 ms cold. Edits at steps 0 and 1 change every later shell, so they save
  nothing, because a shell's sign is all-or-nothing (Open: RB4b).
- **Added work on the existing path:** every `volume_sign` call now writes the shell's bits
  and looks them up, even on a fresh scratch. Cold contract time, base (RB3) against RB4,
  interleaved in two quiet rounds: base 9.60-9.99 ms, RB4 9.48-10.06 ms. The difference is
  within noise (under 2%). Memory: about 13.6 KB per kept shell sign (95 KB for the seven).
- **Kept bytes** (RB3 sizes): 70 KB after pass A before RB4, 165 KB with signs. That is far
  below the 256 MiB default cap.

### 6.3 Tests

- `scx-brep` `op.rs` unit test `end_pass_drops_idle_then_least_recent_in_key_order`.
- `scx-bench/tests/rebuild.rs` (ignored, release, 3.6 s):
  - `a_kept_scratch_changes_speed_only`: answers and every module's work warm equal cold;
    pass B adds no entry.
  - `every_byte_cap_changes_speed_only`: caps 0, full/8, full/2 and unbounded; the same
    equalities, and the bytes stay under the cap after `end_pass`.
- `scx-check/tests/contract.rs` `kept_signs_give_the_cold_verdict_and_work` (tier 1, over all
  `outward` cases): run twice on one kept scratch. The contract verdict and `outward`'s answer
  and budget use equal a cold run; round 2 adds no entry; a limit one below the work gives
  `Exhausted` on a hit as cold.
- About 40 test files changed mechanically for the new signatures (`&mut cx`, a scratch
  argument to `volume_sign` and `outward`). No test was removed and no assertion was relaxed.
- Checks:
  - nextest on scx-brep, mass, check, bodyq, stitch, step and bench: 930 passed, 11 skipped;
  - scx-boolean filtered to nest, pinch, contact, whole, nary and algebra: 62 passed;
  - difftest `t_mass`: 1 passed; `t_slice`: 4 passed;
  - clippy `--all-targets -D warnings` on the touched crates: clean;
  - fmt clean.

### 6.4 Choices (proposed rulings, for review)

1. **The memo API takes the input by value and compares with `PartialEq`, not `Eq`.**
   - For: inputs hold `f64` bits from geometry; a NaN input simply never hits, which is
     still sound because a miss recomputes.
   - Against: a NaN-bearing input is recomputed every time.
   - Adversarial: could a type's `PartialEq` compare less than its bits (for example, treat
     `-0.0 == 0.0`)? The sign memo compares raw record bytes and the face memo compares
     bit-cast words, so neither can. A future memo's input must compare bits (proposed
     as part of this ruling).
2. **The memo does not replay reports**, which differs from the 84 §5 text.
   - For: no current fill emits a report, so replaying would be dead code.
   - Against: a future fill that reports must add it.
   - Adversarial: a fill that reports could have its report dropped on a hit without anyone
     noticing. None of the three fills (face integral, tight box, shell sign) emits a report
     today. A report-emitting fill must replay the report or stay outside the memo.
3. **Eviction runs only in `end_pass`, ordered by (last pass, key, type name).**
   - For: a call's hits are fixed for the pass, so timings reproduce across runs and
     machines, and the policy reads no result.
   - Against: within one long pass memory can grow past the cap until `end_pass`.
   - Adversarial: could the type name differ between builds and change which entries
     go? Only among equal (pass, key) pairs, which are in different memos. That changes
     speed only, and the cap test shows results and work stay the same at every cap.
4. **The sign memo keys the whole shell, not per face or edge.**
   - For: the enclosure engine is global. It shares a `z0` from the body box and balances
     strips across faces, so a per-face part would not be the recompute.
   - Against: an upstream edit invalidates every later shell (C and E save nothing in the
     contract).
   - Adversarial: does anything outside the faces' bits steer the sign? The body box comes
     from the edge boxes (in the input), and the resolution comes through the boxes. The
     tier-1 test runs every `outward` case warm against cold, and the bench compares
     verdicts on all 35 steps.
5. **Library callers outside a `Cx` pass a fresh scratch.**
   - For: the signature is honest now, with no behaviour change.
   - Against: Boolean nesting and STEP do not reuse signs yet.
   - Adversarial: does the fresh scratch add work? Only the bits write, measured above as
     within noise.

Sources consulted: §1-§5 of this note and the RB1 ruling; `scx-mass` `enclose.rs` (which
inputs the certificate reads); `scx-record` writers; the RB9 baseline runs.

### 6.5 Open

- RB4b: per-face enclosure parts, so that an upstream edit reuses unchanged faces. This needs
  a decomposition of the global strip balance.
- The per-edge radial `along` certificate (CF2c) is not memoized; it was not on the bench's
  path.
- Pass a caller scratch through Boolean nesting (pinch), STEP read and write, and stitch
  orient.
- RB3b: deep weighing of payloads shared by `Arc` (now counted as pointers).
- The cap's default (256 MiB) is a guess; app-sized histories should set it.
