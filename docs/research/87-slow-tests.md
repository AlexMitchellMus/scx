# 87 - The slowest tests: where the time goes, and faster algorithms that stay certified

Status: research, 12-01. No code changed. Proposes rows `QK1`-`QK9` for review.

**Scope.** The slowest tests of the 12-01 gate, except the difftest booleans corpus (BO23i
works on it) and `t_fillets`. One representative case per multi-case test. Threading and
looser tolerances are out of scope.

**Labels.** MEASURED: counted by a sampling profiler or by local counters (never committed).
READ: read in the code. JUDGED: an estimate argued here.

## 0. How the numbers were made (MEASURED)

- A release build of origin/main 03388467 with line tables and frame pointers. Each test ran
  alone on one core under a sampling profiler (499 Hz, frame-pointer call graphs). Inclusive
  shares are per function, de-duplicated per sample. Times under the profiler are about 0.9x
  the gate's times.
- A second build carried local counters printed to stderr: every certified curve inversion
  (spans built, heap pops, time, and the curve and query bits, to find repeats); every
  general SSI pair; every volume enclosure (start cells, end cells, settle, bounds); every sign
  memo hit or miss; and the times of `move_faces`, `boolean`, `check`, `contract` and
  `volume`. Counters ran on four tests: poles, cone, drum and torus.
- Percentages below are of the test's samples. "Gate s" is the 12-01 gate time.

## 1. Summary table

| Test | Gate s | Top cost centre (inclusive %) | Cause | Fix (row) | Est. gain | Risk |
|---|---|---|---|---|---|---|
| api_cases `…poles_cuts_its_cap` and `_whole` | 126 + 122 | `scx_check::contract` → certified volume sign 98.5% (Taylor products, `cos_sin_at` 36%, sphere chart 20%) | The cap's sphere face is integrated in the sphere's own chart; its trim circle runs near the pole, so cells never get narrow. 42 enclosures: 26 need 20k-104k cells, 8 stop at the 131 072-cell cap. The two twins do the same work. | Re-chart the sphere face about its trim circle's axis and use the closed-form rectangle (QK2); run the twins once (QK6) | ~240 s (both twins to ~2 s each) | Low: same surface, exact chart map; the closed form is already tested |
| move_faces `…cone_seam_widened_builds` | 120 | `nurbs_invert::invert` 68% (interval blossoms 38%) | 96 inversions, 61.5 s. Each builds interval hulls for every span of its curve: up to 601 612 spans; 26.5 M spans built in all, 150 heap pops. 72 of 96 calls repeat an earlier (curve, point). `check` 15 s and `volume` 6.8 s also scale with those spans. | Span-box index plus lazy hulls (QK1); memo per plan (QK1); find why the curves have 10^5 spans (QK3) | ~80 s | Low: same branch and bound, same answer |
| move_faces `…drums_are_refused` (overlap) | 116 | `invert` 68% (blossoms 39%), volume 18% | Same as cone | QK1, QK3 | ~75 s | Low |
| seam_step torus | 113 | `check` 44% (`pcurve_edge_gap`), test `vol()` 39% (Gauss-Kronrod over torus jets), `invert` 14% | 72 inversions on curves up to 59 130 spans, 64 repeats. `check` takes 8-14 s and `vol()` 6-8 s per step, both linear in trim spans. | QK3 (fewer spans), QK1 | ~60 s | Low |
| seam_step turned | 96 | `invert` 63% (blossoms 36%), volume 20% | Same as cone | QK1, QK3 | ~55 s | Low |
| seam_step kept drum | 68 | (not profiled; same `moved` and `vol` path) | JUDGED same as turned | QK1, QK3 | ~35 s | Low |
| seam_step offset | 50 | (not profiled) | JUDGED same | QK1, QK3 | ~25 s | Low |
| hole_rim round | 92 | blend build 34% (`to_nurbs_across` 25%, `system_series` 21%), contract 31%, check 27% | The rolling-ball net is built in interval de Boor per station; the enclosure and the gap check pay per knot of the traced rim | QK4 for contract; QK8 (blend net) | ~30 s | Medium for QK8 |
| hole_rim chamfer | 75 | (not profiled; same path) | JUDGED as round | QK4, QK8 | ~25 s | Medium |
| ellipse_rim round | 63 | contract 44% (refine 41%), blend build 36%, check 16% | As round, and the enclosure refines (not set-up bound) | QK2 (where the faces are analytic), QK8 | ~20 s | Medium |
| drum radial through-holes | 76 | contract 65%, of which set-up (`enclose::build`) 63%; volume 25% | Each enclosure starts at 16 564 cells: set-up columns end at the traced trims' knots, capped at `SETUP_COLUMNS` (16 384). Refining adds only 80 cells. The sign needs only width 1e4 against 5e4. | Start coarse and refine by width (QK4) | ~40 s | Low: the refinement already certifies; only the start changes |
| ec3_matrix lofted neck shell | 66 | `approximate` 99.7%: per-cell certificate `over_box` 79% (interval partials of the offset) | Each halving round re-certifies every cell of the new fit, with second partials of an offset (third of the loft) | Rank by sampled bound, certify once at the end (QK7) | ~30 s | Medium |
| shell_seam drum | 59 | `invert` 56% (blossoms 31%), volume 21% | Same as cone, through `scx-offset`'s replace | QK1, QK3 | ~30 s | Low |
| algebra `…::part_2` | ~50 | contract 57% (set-up 23%, refine 33%), test volume 20%, area 19% | Same enclosure costs on many small bodies; under the profiler this shard took 9.7 s, so most of the gate's 50 s is contention | QK2, QK4 | ~5 s | Low |
| difftest `t_slice` | 76 | the pin's own classify 92% (`certified_line::search`) | The pin is run on every case at every gate; scx is 7% | Record the pin's answers per case and pin commit (QK5) | ~65 s | Low: the pin is locked |
| difftest `t_offset_replay` | 75 | the pin's shell offset 91% (`trim_deviation_bound`) | Same | QK5 | ~65 s | Low |
| difftest nurbs elevate | 64-65 | testkit oracle `elevate_line` 99.6%: exact rationals, `gcd` 56%, 128-bit division 23% | The exact oracle reduces every sum by gcd; it computes `p + 1` blossoms of `O(p^2)` each per new point | Fraction-free oracle with one denominator per row (QK9) | ~40 s | Low: still exact |
| difftest `poly_from_roots` | 45-49 | testkit `poly_root_bound` 54%, `real_roots` 33%; malloc and free 45% self | Big-integer temporaries allocated per operation | Small-size integers on the stack, reuse buffers (QK9) | ~20 s | Low |

Gains are for one gate run and are JUDGED from the measured shares; each row's builder
measures before and after.

## 2. Shared causes

### 2.1 Curve inversion builds every span (MEASURED; READ)

`scx_curve::nurbs_invert::invert` is a certified branch and bound (77 RY4). Before the search
it builds, for every knot span the domain meets, the interval Bezier controls of
`D = w (P - q)` by blossoming (`hull::controls`), and only then pushes the pieces into a heap.
The search itself is short: in the cone test, 96 calls popped 150 pieces in all, but built
26 470 980 spans. The work is linear in the curve's spans, and the answer needs a handful.

It is also repeated. In `Replace::plan`, the same edge curve is inverted at the same vertex
point from `edge`, `vertex` (`nearest_piece`), `hit_contact` and the turn test: 72 of 96 calls
in cone and 64 of 72 in torus repeat an earlier (curve bits, point bits) pair.

This is the top cost in five tests: cone 68%, overlap 68%, turned 63%, shell_seam 56% and
torus 14%.

### 2.2 Trims with 10^5 spans (MEASURED)

The curves inverted in cone have 159 992 to 601 612 spans; in torus, up to 59 130. SSI's
march caps a step's turn at 0.06 rad (`THETA_MAX`) and sizes its Hermite span to a fraction
of the coincidence. That gives hundreds of steps a loop at the sizes of these parts (READ,
JUDGED), not 10^5, and the general SSI calls take under 0.7 s each. A local backtrace
(MEASURED) shows the first such curve is an SSI piece that `Replace::plan` received
(`NewCurve::Pieces`, inverted from `vertex` → `nearest_piece`). Its knots come in pairs:
Hermite spans. So the SSI hands back 10^5-span pieces, but the step rule above does not
explain that count. Which stage adds the spans is §6 Q1. Every consumer is linear in spans:

- inversion (§2.1);
- `scx_check::gaps` → `pcurve_edge_gap`: 15 s per check in cone, 8-14 s in torus;
- Gauss-Kronrod volume (`face::attempt` per piece): 6.8 s per call in cone, 6-8 s in torus;
- enclosure set-up columns (§2.4).

Each test here builds one or two holes, so the span count, not the feature count, is what
grows.

### 2.3 Volume sign near a sphere's pole (MEASURED)

In poles, `contract` is 83.6 s of the test's 85 s; the Boolean is 76 ms and the volume
1.2 s. The cap shell's volume is about 2.1, and a firm sign needs `lo >= 4 width`, a width of
about 0.47. Starting from 10-79 cells, 26 of the 42 enclosures need 20k-104k cells to get
there, and 8 stop at the cell cap. The time goes into Taylor products at order 8, sine and
cosine series, and the sphere chart's angle and length.

The cap's trim is a circle on the sphere, not on an iso-`v` line of the sphere's chart. So
`closed::rect`, which needs an iso-`v` trim, does not apply. The cells run along a trim whose
`u(t)` turns fast near the pole, and the widest-first refinement keeps splitting there.

The memo (`sign_memo`, research 84 RB4) misses all 42: each placement's shell is new.

### 2.4 Enclosure set-up from trim knots (MEASURED)

In drum, each of the two enclosures starts at 16 510-16 564 cells. Set-up ends a column at
the trim's knots, up to `SETUP_COLUMNS = CELL_BUDGET / 8`, and the traced trims of eight
radial holes reach that cap. Refining adds 80 cells. The volume is about -4.7e4 and the width
at the end is about 1e4, so the sign was decided long before. Set-up is 63% of the test.

### 2.5 The pin dominates two difftests (MEASURED)

`t_slice` spends 92% of its samples in the pin's own point classification, and
`t_offset_replay` 91% in the pin's shell offset. The pin is a fixed commit. Its answers for a
given case never change.

### 2.6 Repeated work by test design (READ)

- The poles test has a lenient and a strict (`_whole`) twin. Both run all 14 placements ×
  3 operations, and both expect lists are empty: about 120 s of gate time is a second copy.
- `moved` in `move_faces` and `seam_step` runs `move_faces` twice to check byte
  determinism. That is kept: it is the check. QK1 makes each run cheap.
- The sign memo and face memo live in the call's `Scratch`, so they do not carry between the
  two runs. They should not: carrying them would hide a non-deterministic fill.

## 3. Proposals

### QK1 - Inversion: a span-box index, lazy hulls and a plan memo

**What.**

1. Per curve, once (cached by the curve's bits in the `Scratch`, as `memo` does for faces):
   a flat bounding-volume hierarchy over the spans' control-point boxes. With positive
   weights, the curve lies in the convex hull of each span's control points, so the box is a
   certified enclosure. Round it outward.
2. Per query: walk the hierarchy best-first by box distance. Blossom the interval controls
   (`hull::controls`) only for spans whose box distance is below the incumbent. Push those
   into the existing heap.
3. In `Replace::plan`, memoise `invert_within` by (curve bits, point bits, domain).

**Why it is correct.** The search keeps its certificate. A span dropped by its box is no
nearer than its box, and its box encloses it. The heap, the gap `eps` and Newton's polish are
unchanged. The memo returns the identical `Inversion` for identical inputs.

**Determinism.** The hierarchy is built in span order with a fixed split rule. The heap's
tie-break stays the sequence number. The foot can differ only where two spans are within
`eps` of each other, and then both answers are certified within `eps`. That is "truth over
pin": validate against truth.

**Gain.** Spans built per call fall from `n` to about `log n` plus the spans the search
visits. JUDGED: cone 61.5 s to under 1 s of inversion (about 75 s of gate time). Overlap,
turned and shell_seam are similar; torus about 15 s. In all, about 230 s.

**Risk.** Low. Research 66 §6 (BVH) and §7 catalogue the pieces. Charge the budget per node
visited, so a budget run out still ends with an error.

### QK2 - Volume enclosure: re-chart a sphere (and kin) about its trim circle

**What.** For a face on a sphere, cylinder, cone or torus whose loops are circles about one
axis, integrate the face in that surface rewritten with its axis along the circles' axis. For
a sphere, any circle qualifies. The trims become iso-`v` lines, so every cell is
`closed::rect` with no remainder. Where only some trims are circles, the rest keep the
Taylor cells.

**Why it is correct.** The flux of `(0, 0, z - z0)` through a face does not depend on the
chart. The new chart is the same point set with the same normal, an exact rigid change of
frame. The pcurves map exactly: a circle in a sphere is an iso-`v` line of the frame whose
axis is the circle's axis. `closed::rect` is already enclosed in `Ivl` and tested against
quadrature at rotated frames.

**Gain.** Poles: about 83 s of each twin's 85 s go to cells that QK2 replaces with a few
rectangles. JUDGED about 120 s off each twin, about 240 s with QK6. Algebra and ellipse_rim
gain where their faces are analytic.

**Risk.** Low to medium. The frame must be built with rounding accounted for: the axis comes
from a circle's normal, and its error must widen the closed form's interval (as the trims'
gap strips do now). If it cannot be bounded, the cell path stays as the fallback.

**General form.** For trims that are not circles on an analytic face, take the inner `s`
integral in closed form (the `G_i(v)` of `closed`, evaluated at `v(t)`). That leaves a 1-D
Taylor model in `t` per column: cells fall from `N^2` to `N`. This is the larger change.

### QK3 - Trim span counts

**What.** Find where the SSI's pieces get 10^5-10^6 spans in these moves (§6 Q1). Then refit
them to the trace's own tolerance with the fewest spans (degree 3 or 5 Hermite with a
certified bound), or carry the analytic form where one exists.

**Why it is correct.** The certified distance of the refit to the true curve is part of the
edge's recorded bound, as the trace's is today.

**Gain.** Every consumer in §2.2 is linear in spans. With QK1 done, the gap check and
Gauss-Kronrod remain: cone check 15 s and volume 7 s per call, torus 8-14 s and 6-8 s. JUDGED
a factor of 10-100 on those, about 60 s on torus and 20 s on cone.

**Risk.** Medium. The edge bounds change, so the goldens of tests that read them change, and
each must be truth-checked.

### QK4 - Enclosure set-up: start coarse, refine by width

**What.** Start the set-up with columns at break lines and at most a fixed small number of
trim knots per piece (for example 8), taking a cell across a knot at the trim's continuity
order, as the module already does past `SETUP_COLUMNS`. Then let the widest-first refinement
split where width is.

**Why it is correct.** Unchanged: every cell's enclosure is rigorous at any size, and the
result is the intersection of rigorous sums. Only the start changes, and the refinement order
is still a total order.

**Gain.** Drum: set-up is 63% and the sign needed only width 1e4 against 5e4. JUDGED about
40 s. Hole_rim round and chamfer, and algebra set-up (23%), also gain.

**Risk.** Low. A shell that needs a fine enclosure now reaches it by refinement rather than
by set-up. Check the cell cap is not reached on the existing tests.

### QK5 - Record the pin's answers in difftests

**What.** For `t_slice` and `t_offset_replay`, store the pin's outputs per case, keyed by
the pin commit and the case's input bits. A case runs the pin only when its key misses. A
regeneration script refreshes the table when the pin moves.

**Why it is correct.** The pin is locked, and its outputs are a function of the commit and
the input. scx's side and the truth checks are unchanged.

**Gain.** About 90% of each: about 130 s together.

**Risk.** Low. A stale table must fail loudly: the key includes the commit.

### QK6 - Run the poles twins once

**What.** One test runs the 42 cases and checks both the lenient and the strict reading of
each result. Or one twin is removed if the other already proves its expectation.

**Gain.** About 120 s, or about 2 s after QK2.

**Risk.** None to correctness. The PR names the removed test and what it proved.

### QK7 - Surface approximation: rank cheaply, certify at the end

**What.** In `scx_surface::approximate`, drive the halving search by a sampled rank (f64
distances at each cell's sample grid). Certify with the interval Taylor model only once the
sampled search says within aim. If a cell fails its certificate, resume the search from the
certified ranks.

**Why it is correct.** The output's per-cell bound is still the certified one. A fit is
returned as `Within` only if its certificates say so.

**Determinism.** The sequence of fits depends on the sampled ranks, which are deterministic.
The knots may differ from today's, within aim (truth over pin).

**Gain.** Each round's certificate today is 79% of the neck test. With geometric growth, the
last round is about half the total. JUDGED about 2x on the neck shell (about 30 s), more
where many rounds run.

**Risk.** Medium. The module's note that "the aim only decides where it stops" must be
re-argued for the sampled ranks.

### QK8 - Blend net: reuse the station system (not measured in depth)

`to_nurbs_across` → `system_series`, `feet_series` and interval de Boor are 25% of round and
24% of ellipse_rim. The profile suggests one de Boor evaluation per station per foot. Caching
the feet's spans per rail curve (one evaluation per station, shared across the system's
derivatives) is likely a 2x on that share. A builder profiles before committing to it.

### QK9 - Exact testkit oracles without per-operation normalisation

**What.**

- `elevate_line`: carry each row with one common denominator and normalise once per output
  point.
- `poly_root_bound` and `real_roots`: keep small integers inline (no heap below 128 bits) and
  reuse the temporaries of the Sturm and Descartes steps.

**Why it is correct.** It is still exact. The result is compared after reduction.

**Gain.** `gcd` plus 128-bit division is 79% self in elevate, and malloc plus free is 45%
in roots. JUDGED 2-3x: about 40 s and 20 s.

**Risk.** Low.

## 4. Rejected or deferred (JUDGED)

- **Interval Newton or Krawczyk in place of bisection in inversion.** The search already
  pops only 1.6 pieces a call. The cost is building pieces, not searching them.
- **Taylor models in place of plain intervals in the enclosure.** It already is a Taylor
  model (`Ser` over `Ivl`). What is slow is the chart, not the arithmetic.
- **Carrying the sign memo between the determinism runs.** It would hide a non-deterministic
  fill (§2.6).
- **Closed-form SSI for perpendicular cylinder/cylinder and torus/cylinder.** The general SSI
  takes 0.3 s in drum (32 pairs) and under 0.7 s a pair in cone and torus. It is not where the
  time goes, but what it returns is (§2.2). A closed form for these pairs would also cure
  QK3, so QK3's builder weighs it against fixing the span count.

## 5. Proposed builder rows, largest gain first

| Row | What | Est. gate gain | Size | Depends on |
|---|---|---|---|---|
| QK2 | Volume enclosure re-charts a sphere, cylinder, cone or torus face about its trim circles' axis; closed-form cells | ~240 s (with QK6) | M | - |
| QK1 | Certified curve inversion: span-box hierarchy cached per curve, lazy blossoms, plan memo | ~230 s | M | - |
| QK5 | Difftest pin answers recorded per case and pin commit (`t_slice`, `t_offset_replay`) | ~130 s | S | - |
| QK6 | Poles twins run once | ~120 s (2 s after QK2) | XS | - |
| QK3 | Find and refit the 10^5-span trims in move and offset | ~80 s | M | QK1 to measure |
| QK9 | Testkit exact oracles: one denominator per row, inline small integers | ~60 s | S | - |
| QK4 | Enclosure set-up starts coarse; refinement places the cells | ~50 s | S | - |
| QK7 | Surface approximation ranks by samples and certifies at the end | ~30 s | M | - |
| QK8 | Blend net: feet spans shared per station (profile first) | ~20 s | S | - |

Each builder measures before and after (instructions and wall on one core) and checks no
other test slows (the corpus counts).

## 6. Open questions

- **Q1.** Which step makes the 160k-600k-span curves that `Replace::plan` inverts in cone and
  overlap? They are SSI pieces (`NewCurve::Pieces`) with paired knots, but the march's step
  rule does not explain the count (§2.2). The candidates are the general method's assembly of
  branches (`general::traced`, `pieces`) and a certify-and-split pass that halves spans to
  meet the coincidence. QK3's builder answers this first.
- **Q2.** Should QK2's frame change live in `enclose`, or should the Boolean record the cap's
  sphere with the cut's axis? The second helps every later consumer, but changes records.

## QK1 as built (12-01)

Branch `qk1`. Certified curve inversion now builds only the pieces its search reaches, and a
replacement's plan keeps the feet it has found.

- **Span tree** (`scx_nurbs::span_tree`). Each NURBS curve holds, built on first use and
  shared by its clones (`OnceLock<Arc<_>>`, not part of equality or `Debug`), a tree over its
  non-empty spans: each span's box is the box of its `p + 1` control points, which holds the
  span's piece because the weights are positive (convex hull); each node's box is the union of
  its halves' (leaves of up to 8 spans, split at the middle span, so the tree depends only on
  the curve).
- **Lazy pieces** (`scx_curve::nurbs_invert`). The search keeps two heaps: the tree's nodes
  and spans by a rounded-down bound of the squared distance from the query to their box, and
  the built pieces by their bound as before. Before a piece is taken, every box whose bound is
  not above the piece's is opened (a node into its halves, a span into its piece, whose bound
  is the greater of its own and its box's: both hold). So pieces are taken in the order the
  eager search would take them with those bounds, whatever the tree's shape, and the result is
  deterministic. A box whose bound reaches the best found is dropped. The seed is the nearest
  end of a span's part of the range, found by the same tree, and the gap's scale is the box of
  the spans in the range. Each node or span opened costs one unit of the budget, as a piece
  taken does; on these curves that is far fewer units than before, so a budget is spent less
  often (more certain, never less).
- **Plan memo** (`scx_local::feet`). `Work` carries the feet found on NURBS curves during one
  plan, keyed by the curve (shared allocation or equal), the point's bits and the domain's
  bits; the search is deterministic, so a repeat returns the same foot, bit for bit. Only
  answers are kept: a search stopped or out of budget runs again.

**Counts** (instructions:u, one pinned core, main 8e8db9d0 against the branch, twice each;
both runs of each agreed to 1e-7; wall from the same runs):

| Test | Main instr | Branch instr | Main s | Branch s |
|---|---|---|---|---|
| move_faces `a_hole_across_a_cone_seam_widened_builds` | 2.009e12 | 5.472e11 (-73%) | 213, 228 | 85, 45 |
| move_faces `drilled_holes_widened_until_they_overlap_on_a_drum_are_refused` | 1.730e12 | 5.320e11 (-69%) | 192, 140 | 83, 41 |
| seam_step `a_hole_turned_across_a_drum_s_seam` | 1.294e12 | 4.879e11 (-62%) | 107, 140 | 64, 54 |
| shell_seam `a_drum_drilled_short_of_its_seam_shells_closed` | 9.538e11 | 3.896e11 (-59%) | 114, 83 | 41, 36 |

The walls are from a loaded host; the instruction counts are the measure. What remains in
these tests is the other consumers that are linear in the trims' spans (§2.2: the gap check,
the volume quadrature, the enclosure set-up), which QK3 addresses at the source.

**Checks.** All four tests pass. Unit tests: the tree's leaves cover every span once and
every box holds its curve's samples; a clone shares the tree and equality ignores it; the
existing inversion tests (certified gaps, budgets, domains, rational curves) pass unchanged.

**Corpus (one pinned run each, instructions:u).** `t_booleans` 11 707 433 617 336 on main,
11 707 379 022 980 on the branch (-0.0005 %); `t_fillets` 6 349 807 483 191 on main,
6 329 717 709 669 on the branch (-0.32 %). Both pass and neither gets dearer. Walls were 1060 s
to 1322 s and 755 s to 555 s, but the host was loaded, so the counts are the measure.

## QK3 as found (12-01): where the 10^5-span trims come from (§6 Q1)

**Answer (MEASURED).** Not the march. The trims in cone are made by the **field path**
(`scx_ssi::general::field`, SM6a): one side (the cone or cylinder) has an implicit form, so
the zero set of `f(x(s, t))` is traced over the NURBS side's net cells. Local counters on
the cone test (8e8db9d0, never committed) saw no branch from `march::certify` at all, and
6 176 graph-cell arcs of more than 200 vertices each, 12.8 M vertices in all; the largest
arcs have 4 093 vertices across one cell of side 1/64. Each vertex becomes a span: the
cubic branch keeps every vertex (module docs, "Cubic branches"), so a trim crossing a few
hundred cells has 10^5-10^6 spans.

**Why so many vertices (READ, MEASURED).** `zeros.rs` (`ArcOut` for a graph cell) spaces an
arc's vertices so that the chord's sag `k h^2 / 8` stays within half the bar, with
`k = |phi2| h_tau j_tau + lead^2 d2`. The bar is capped at the coincidence
(`bar.min(tol)`, here 1.25e-6 mm: `TRACE_ASK` 0.25 of the approximation tolerance). In every
one of the 6 176 arcs the second term dominates: `lead^2 d2 = 84` against `0.065` for the
zero set's own bend, where `d2` (about 199) is the bound of the net surface's second
derivatives over the whole net piece (`derivative_bounds`), taken term by term. So the count
is `len sqrt(k / (4 bar))`: set by a coincidence-sized bar and a piece-wide surface bound,
and kept whole after the cubic upgrade, where a cubic span's own error is `O(h^4)`, not the
chord's `O(h^2)`.

**Fix (not built: no certified fix fits the time box).** Two candidates, either of which
must keep the certificate:

1. *Cubic spacing after the upgrade.* Once the branch is cubic, merge runs of spans while a
   merged span's certificate holds: each merged span re-proved against both surfaces (the
   march's `residual` and Krawczyk tests in `march/certify.rs` are the template), never
   inferred from the chords. The cubic's error bound `h^4 max|C''''| / 384` against the bar
   suggests about 20x fewer spans at these sizes (JUDGED).
2. *Tighter `d2` per cell.* Bound the surface's second derivative over the cell (or the
   arc's box) rather than the whole net piece, and along the arc's direction rather than
   term by term (`along`, BO29, already does this for the field side). This shrinks `k` and
   so the vertex count by `sqrt` of the ratio (JUDGED), with no new proof (the bound is still a bound).

(2) is the smaller change and is certified by construction; (1) is the larger gain. Both
change results' bits (fewer vertices), so each needs the difftest and the corpus counts.
Proposed as a row for review: **QK3a** (2), then **QK3b** (1) measured after it.
## QK2 as built (12-01)

**Where.** `scx-mass` `rechart` (new), called from `enclose`'s face preparation. That
answers Q2: the frame change lives in the enclosure, and records are unchanged. The face's
walk still runs, so its refusals stand and its perimeter still sizes the caps' bound. A
face the re-chart takes gets no cells or strips; its weighted value is added to the caps'
term.

**What.** It applies to a sphere face whose loops are arcs of circles about one axis through
its centre, plus collapsed edges and slits. A slit is an edge a loop runs both ways, as a
seam does. The new chart is the same sphere on the first circle's axes. `Frame::from_axes`
keeps their bits, so the chart is a rigid rotation of the parametrisation: the same point
set, the same normal, and the face still lies left of its loops. In it every arc is an
iso-latitude line. Arc t maps to longitude `alpha + zeta sigma t`, and the latitude is
`atan2(s h, rho)`.

By Green's theorem in the engine's convention, each arc adds `closed::rect_on` from a base
latitude to its own. The base is the pole the loops' net turn holds (+1 north, -1 south),
or any latitude when the turn is 0. Slits are skipped: their two runs cancel in any chart.
A face bounded only by slits is the whole sphere, a cap grown from pole to pole.
`closed::rect_on` is `closed::rect` on a given frame, the same enclosed primitive.

**Certified pad.** The pad is twice the sum of three terms:
- Between: the flux between the true surface and boundary and the charted ones. `d` bounds
  how far each circle lies from its latitude circle (centre, radius, axis tilt), plus
  `2 R eps` for the frame.
- Axes: the frame's defect from orthonormal, `eps`, over the swept domain.
- Gaps: a column for the arcs' longitudes not closing to whole turns.

Any other trim leaves the face to the old cells. That covers non-circle edges, circles off
the axis, a use without a pcurve, a loop of more than one turn, and every non-sphere face.

**Thin bodies.** A closed form's pad can be wider than a thin body's whole volume. An
example is `thin_lens::a_finer_resolution_builds_the_true_lens`, at 1e-7 and 1e-8, where
the pad left the sign undecided. So when the run with whole faces stops short of its
target, the cells alone run too, and the two true enclosures are intersected (`settle` in
`enclose`). The result is never less certain than the cells' alone. The cells' second run
is paid only in that case.

**Not done.** Cylinder, cone and torus faces are not covered. On a frame turned or tilted
from the axes, the made cap body is refused by the walk's strip boxes (`NoBox`) before the
re-chart is reached, with or without it. That is an existing limit of the walk, recorded in
the new test's doc.

**Numbers.** `api_cases::a_box_face_beside_a_spheres_poles_cuts_its_cap_whole`, pinned to
one core, instructions:u:

| | Run 1 | Run 2 |
|---|---|---|
| main 8e8db9d0 | 1.7292e12, 185.7 s | 1.7292e12, 183.7 s |
| qk2 | 2.5073e10, 5.0 s | 2.5077e10, 6.0 s |

Of the 129 faces the enclosure meets in this test, all 30 sphere faces now take the closed
form (debug count, not committed). The planes keep their cells.

**Tests.**
- `scx-mass` `enclosure::a_cap_cut_beside_the_poles_holds_its_closed_form` (new): cuts at
  offsets near 0, 1.5 and near r, against `pi h^2 (3r - h) / 3`.
- `enclosure::a_sphere_slit_along_its_seam_holds_its_closed_form` (new): the whole made
  sphere against `4 pi r^3 / 3`.
- `enclosure::the_budget_and_the_stop_flag_end_it` (changed): it now runs on a torus. A
  sphere's faces are taken whole and need no cells, so a zero budget no longer runs out on
  one. The pin's two budget cases it stands for still hold.
- `scx-testkit` `bodies::made::sphere_cap` (new builder): a sphere cut by a plane about the
  frame's y axis, with exact pcurves.

## QK6 as built (12-01)

Removed `api_cases::a_box_face_beside_a_spheres_poles_cuts_its_cap` on purpose. This was
the lenient twin (`poles_cases(false)`). It ran the 42 cases: 7 offsets, times 2 seam
placements, times union, intersect and subtract. It proved that every answer holds the
closed-form volume and that no refusal is seen, while letting method defects pass. The
strict twin, `a_box_face_beside_a_spheres_poles_cuts_its_cap_whole`, runs the same cases
with the same checks and also asserts that no defect is left. It proves everything the
lenient twin did. Its doc now says so.

## QK3a as built (12-01): the arc's own bend sets its vertex spacing (QK3 fix 2)

**Status: work in progress, not mergeable.** The spacing and certificate below are built
and hold the 1.25e-6 bar, and the four slow tests fall by 90 to 95 %. But the full
nextest of the six dependent crates fails 23 tests that pass on main (1803 of 1826
pass). The cause is not a broken certificate: main's trims were far more exact than the
bar, because the piece-wide bound overstated the bend by about 1 000 times. Its true sag
was about 5e-10 mm, not 6e-7. Downstream checks rely on that slack. Volume laws at 1e-9
relative (`algebra`, `recipes::the_tpipe_swapped_has_the_same_volume`) now miss by up to
4e-9. `traced_mass` stops at `CellCap`. `tilt_area` is refused `Uncertified`. `hole_rim`
fails `Undecided` and then `StepControl`. `ops_cases`'s balls with poles fail, and
`a_seam_cut_keeps_its_chords_bound_at_a_booleans_bar` assumes vertices under 1e-3 apart.
A local probe (never committed) tightened the spacing target to `bar / 32`. That cleared
17 of the failures, but 6 still failed, three of them new. `hole_rim` and the pole cases
also became slower than main. So a tighter target alone is not the fix.

**Built.** A graph square's arc (`zeros.rs`, `ArcOut`) is spaced by the smaller of two
certified bounds of its second derivative in space. The first is the old one,
`k_cell = |phi2| h_tau j_tau + lead^2 d2`, with `d2` the piece-wide bound of the net
surface's second partials. The second is new (`path_bend`). The arc's uv path lies in its
square. In the graph's order its uv velocity is `(h_sig, phi1 h_tau)` and its acceleration
`(0, phi2 h_tau)`, with `phi1` and `phi2` the interval slope and bend already computed for
the square. The surface's partials to order 2 are enclosed over the square's uv box
(`NurbsSurface::partials_over::<2>`, interval arithmetic, directed rounding). Then
`x'' = S_uu u'^2 + 2 S_uv u'v' + S_vv v'^2 + S_u u'' + S_v v''` is enclosed coordinate by
coordinate, and its norm's upper end is taken. The square of the chord image's own bend
(the first three terms alone) is bounded as well, and the larger of the two is used. Both
bounds hold, so `k = min(k_cell, k_own)` holds too. The vertex count can only fall, and
each step's sag `k step^2 / 8` stays within half the same bar (1.25e-6 mm here). Each cell
now carries its NURBS form (`Cell::net`, from `cell_bounds`, which `derivative_bounds`
wraps). Its uv box is the square mapped through the cell, widened by a few ulps and
clipped to the cell (`Cell::uv_box`).

With fewer vertices, the branch's certificate in `field.rs` had to tighten in the same
way. `on_n`, the net pcurve's chord against the surface, was `h^2 d2 / 8` from the
piece-wide `d2`. Its chords are now about 30 times longer, so that bound passed the bar.
The field side's halving (BO32b, `bend_over`) now also runs for the net side when `on_n` is
over the bar. It starts from the second-partial bounds over the box of the run's own uv,
each capped by `d2`. It halves the run over each half's own uv box and keeps the smaller
result. The box start matters for a run of one chord: an arc whose zero set is straight
gets a single chord across its cell (`offset_nurbs`'s prism wall), which cannot be halved.
The piece-wide `d2` put that chord's `on_n` at 1.3 mm. Over the chord's own box it is
1e-12 mm. `bend_over` takes the surface, its extent and which uv of a
vertex to read (`v.uv` or `v.q`). No tolerance or bar moved. `to_intersection` and `on_f`
are computed as before.

**Vertices per arc, main against the branch** (local probe on the four tests, never
committed; `n0` is the main count recomputed on the same arc, `n` the branch count):

| test | arcs | vertices main | vertices branch | mean per arc | median | p90 | max | arcs over 200 |
|---|---|---|---|---|---|---|---|---|
| cone | 3 088 | 9 455 836 | 342 187 | 3 062 -> 111 | 3 147 -> 101 | 4 747 -> 124 | 5 797 -> 1 657 | 3 088 -> 16 |
| overlap | 3 148 | 7 507 016 | 444 224 | 2 385 -> 141 | 2 427 -> 101 | 3 681 -> 126 | 5 385 -> 3 938 | 3 148 -> 76 |
| turned | 7 176 | 36 915 972 | 824 056 | 5 144 -> 115 | 5 287 -> 111 | 8 251 -> 135 | 9 108 -> 1 482 | 7 176 -> 8 |
| shell_seam | 8 200 | 13 599 228 | 425 644 | 1 658 -> 52 | 1 709 -> 49 | 2 515 -> 61 | 4 506 -> 1 482 | 8 200 -> 8 |

The arc counts here (3 088 on cone) are those traced on 675eb24d. QK3 as found counted
6 176 on 8e8db9d0, which is twice 3 088, so it likely counted each arc once per trace
attempt. In every branch on the four tests, `k_own` was finite and below `k_cell`. The
largest `on_n / bar` was 0.33 to 0.41 after the halving, and the largest `on_f / bar` was
0.003 to 0.16. No branch was refused for its certificate.

**Instructions:u** (one pinned core, `perf stat`, two runs each on main 675eb24d and on the
branch; every test passes on both):

| test | main, run 1 | main, run 2 | branch, run 1 | branch, run 2 | change |
|---|---|---|---|---|---|
| cone | 551 643 523 221 | 551 643 519 850 | 57 395 138 665 | 57 395 131 419 | -89.6 % |
| overlap | 539 872 887 047 | 539 872 901 477 | 31 407 103 754 | 31 407 100 703 | -94.2 % |
| turned | 495 410 977 097 | 495 410 976 189 | 28 502 272 185 | 28 502 274 318 | -94.2 % |
| shell_seam | 394 935 441 652 | 394 935 433 747 | 18 898 723 625 | 18 898 724 294 | -95.2 % |

**Corpus.** Main 675eb24d, instructions:u on one pinned core: t_booleans 1.1832e13,
t_fillets 6.593e12. The branch was not run, because the branch is not mergeable.

**Decisions.**

1. *The bound: interval partials over the arc's square, not a per-step subdivision.*
   For: one `partials_over` per arc (a few hundred interval products) against 10^3 to
   10^4 vertices it removes. It needs no new proof: it is an enclosure of `x''` over a box
   that holds the path. It is already a 30x tighter bound than the piece-wide `d2` (the
   lead^2 d2 term was 84 against 0.065 for the zero set's own bend). Against: a square
   with a large `phi1` still gets a loose bound, and the worst arcs (overlap's 3 938) keep
   that looseness. Subdividing the arc's σ range and bounding each piece would cut those
   further, but a step's σ is only known after the count is chosen, which turns spacing
   into a search. Adversarial check: is the box sure to hold the path? The arc's crossings
   are approximate roots, so the box is the whole square in σ and τ, not `[sa, sb]`. The
   square maps into the cell through `u_at`/`v_at` in floating point, so the box is
   widened by `4 eps (|x| + w)` and clipped to the cell, whose extent `partials_over`
   requires. If the enclosure fails (`None`), the old bound stands.
2. *Keep the old bound and take the minimum.* For: the count never rises over main's on
   any arc. Against: the `phi2 h_tau j_tau` and `lead^2 d2` terms are computed anyway
   (cheap). Kept.
3. *The net side's chords halved like the field side's.* For: it reuses BO32b's
   `bend_over` unchanged in kind (only generalized over the side), and it runs only when
   the old bound is over the bar. Without it, the old `on_n` bound passes the bar on
   chords about 30 times longer, and those branches are refused (`offset_nurbs`, the first
   full run). Against: one more `jet_bounds` per halving on those branches, a small cost next to the vertices removed. Adversarial check:
   the start `k` is the elementwise smaller of `d2` and the bounds over the run's uv box.
   Both hold over every chord of the run, because a uv chord lies in the box of its ends.
   Each half's `jet_bounds` is taken over the extent of the half's own uv
   points, which holds that half's chords (the uv chords are straight in uv and lie in
   the hull of their ends).
4. *QK3b (a certified merge of cubic spans): not done.* The vertex-linear work left on the
   cone is at most about a third of its 5.75e10 instructions. That share is at about
   5.4e4 instructions per vertex: the root per column, the cubic fit and the span
   enclosures (MEASURED by vertex count against instructions on main and branch). The
   rest is the surface partials, the mass quadrature and the curve hulls of other faces.
   The profile on the branch has `Ivl::mul` at 14 % self time, `PcurveField::over` (the
   gap check) at 8 %, mass Kronrod at 3 %, and `trace` at only 2.4 % inclusive. A merge to
   about 20x fewer spans would save at most about 30 % on cone, and less on the others.
   Every merged span would also need its own Krawczyk proof against both surfaces, which
   would eat into that. For: a large cut in spans for the downstream hulls and gap checks.
   Against: it is below or near the 20 % bar with the proof cost included, it does not fit
   the time box with a certified proof, and the 10 to 20x already gained removes the cause
   QK3 found. Left Open.

**The pin.** solidcore intersects a NURBS face with a cone or cylinder by SMLib's marcher
(research 73, R73), with step control by curvature, not by a field trace. It has no graph
squares and no such spacing rule. The field path and its spacing are our own (SM6a), so
there is no pin method to port. The fix keeps the field path's certificate (the reason it
was chosen over the march) and removes the piece-wide bound that made it 10 to 100 times
denser than the curve needs.

**Tests.** New:
`general::zeros::tests::an_arcs_own_bend_holds_for_its_sampled_second_derivative`. On a
rational, twisted biquadratic sheet it checks four quadratic uv paths. The bound holds
against the second derivative in space sampled by central differences (the truth), and is
never above the same bound over the whole sheet. The four tests above pass on the branch.
The full nextest of scx-ssi, scx-boolean, scx-make, scx-blend, scx-offset and scx-local:
1826 run, 1803 passed, 23 failed (listed above), 30 skipped. On main, the same failing
binaries all pass (136 of 136). Not run: the difftest, the bless and the branch corpus.

**Open.** (0) First decide how exact a trim must be beyond the bar. The volume laws and
the mass enclosure need trims about 1e-9 relative, which the 1.25e-6 bar does not
promise. One path: carry each branch's certified chord error into the mass and the
classifiers, so they widen by what the trim truly holds, not by an unstated slack. The
other path: set the spacing target from the downstream need (for example the mass
accuracy times the face size), stated as a rule, not inherited from a loose bound. Then
`hole_rim`'s `Undecided` and the pole cases need their own look: there, a sparser trim
changes which faces the classifier decides, and not only the volume. (a) Arcs in squares with a large slope `phi1` keep loose bounds (overlap's
largest is still 3 938 vertices). Splitting such a square's σ range in two, and bounding
each half, would tighten them. (b) QK3b as above, if a later profile shows the spans
dominate again. (c) `bend_over` cannot split a lone chord. A chord whose own box still bounds loosely
could be split at its uv midpoint, without any new vertex on the intersection.

## QK11 as built (12-02)

QK11 takes the pin out of `diff!`: a case is judged by the truth where one exists, and
reads the pin's recorded answer where none does. t_algo, the first suite moved, is all
truth now and needs no record.

**The two new forms** (`tests/diff/harness.rs`):
- `holds!(name, law, [shard = (i, n, "seed"),] |a: T, ..| body)` judges scx's result by a
  `Law` (a closed form, an invariant or a contract, `Err` with what is wrong). It uses the
  same seeded pool `diff!` drew for the name, runs twice (determinism), and builds no pin.
- `diff!(name, recorded, [pin_defect | truth_defect | better = f,] [shard = ..,] |..| x [, s])`
  reads the pin's answers from `tests/diff/<module>_pin.txt`. The module lists its recorded
  tests in `diff_recorder!(..)`, and `scx-pin-record` (QK10's recorder, which now builds the
  whole difftest from its `main.rs` with `cfg(scx_pin_recorder)`) writes the record with
  `cargo run -p scx-pin-record --example record -- <module>`. The judges are the live
  ones. `better` gets the pin's fingerprint (`Out`), not its typed value: a check that
  needs the typed value uses the truth instead.

**The record is compact.** Each row holds one 64-bit hash per 64 inputs scx answered
exactly as the pin did when recorded, and the pin's answer in full only where it differed.
A row's key hashes the argument types, the pin body's text, the shard and every input, so
editing one test re-records that test alone. The driver regions (the fingerprint and the
encoder in `harness.rs`, all of `facade.rs`) are in the header, so changing them re-records
the module.

| Record | Size | Rows | Inputs |
|---|---|---|---|
| `controls_pin.txt` (4 control tests) | 5.2 KB | 4 | 10,871 |
| t_algo | none (all truth) | 0 | 0 |

**t_algo, CPU** (the test binary alone, `t_algo::`, one thread, debug profile, main box):

| | Run 1 | Run 2 |
|---|---|---|
| main 89ee31a3 | 148.2 s user, 148.5 s wall | 166.1 s user, 210.5 s wall (box under load) |
| qk11 | 26.1 s user, 26.3 s wall | 41.2 s user, 41.7 s wall (box under load) |

Most of the cut is the pin's cubic and quartic no longer running. A further part is the
contract verdict cache, keyed by the bits of the polynomial and of the roots, which the
tolerance sweep repeats.

**Cases that changed kind** (none dropped; every test keeps its name and its inputs):

| Test | Was | Now |
|---|---|---|
| `poly_quadratic` | scx against the pin, within 1e-12 | the documented closed form (Graphics Gems I, the module docs), to the bit |
| `poly_cubic` | against the pin; where they disagreed, the contract on the exact roots (pin defect) | the contract on every input (the quadratic's closed form below the tolerance) |
| `poly_quartic` | as the cubic | as the cubic |
| `poly_roots_type` | `Roots::new()`'s fingerprint against the pin's | empty, length 0, equal to `Roots::default()` |
| `poly_from_roots_0..7` | the pin; the pin defect where they disagreed | each solver's law above, on every structured polynomial |

The pin defects `poly_cubic`, `poly_quartic` and `poly_from_roots`
(`bug:polynomial-roots-miscounted`), and `poly_check`'s
call to the pin's quadratic, were removed. This was on purpose: the laws now cover every
input those defects excused. The truth helpers (`exact_real_roots`, `poly_meets_contract`
and the rest) moved from `pin_defects.rs` to `t_algo.rs` unchanged.

**Decisions.**
1. **The quadratic is judged against its closed form, bit for bit.**
   - For: the quadratic states no accuracy bound, and the closed form is its specification.
     Each step is a single IEEE operation, so bit equality is the honest bar. The pin's
     quadratic is the same form, so the comparison with it already checked nothing more.
   - Against: the law transcribes the algorithm, so a flaw in the form itself (the
     cancellation in `sqrt(d) - p`) passes both sides.
   - Adversarial check: the module contract on degree 2 would catch that cancellation, but
     the quadratic does not promise it, and holding it to the contract would raise the
     bar past what it states. That is left to a quadratic contract row, if one is wanted.
2. **Recorded exact answers are kept as chunk hashes.**
   - For: about 100x smaller than full answers (rec_pin: 3,106 inputs in 49 hashes).
   - Against: an exact answer that later drifts within the tolerance fails until the
     record is re-run. That is stricter than the live harness, and the failure says how
     to fix it. Re-running keeps those inputs in full and judges them within the tolerance.
3. **One record per module, and the recorder builds the whole difftest.**
   - For: a converted module needs only its `diff_recorder!` line and one RECORDERS
     entry. The test binary and the recorder compile the same sources, so their inputs
     cannot drift apart.
   - Against: every difftest module is `pub` (needed by the recorder's glob import), and
     two `#[expect(dead_code)]` attributes became unfulfilled and were removed.
4. **The live forms stay for now.** `diff!` without `recorded`, and `facade::s`, remain
   until QK12 and QK13 move the remaining suites. They then go behind
   `cfg(scx_pin_recorder)` and the pin leaves the test binary's dependencies.

**What still reaches the pin from t_algo's build.** t_algo's own code, `Law`/`holds!` and
the recorded path use no solidcore. The binary still links it through the other modules
and through the facade's x side: `plain_ends`, and the error texts via `num_as_pin`. Those
two go with the facade split.

**Tests.** New controls: a law that holds; one that is broken (`inputs differ`); a
nondeterministic one; a recorded row scx matches; a moved exact answer (`no longer give
the pin's answers`); and a full recorded answer compared. There are also four recorded
end-to-end controls, `rec_pin`, `rec_defect`, `rec_truth` and `rec_better` on `max2`,
which exercise every judge through `controls_pin.txt`.

**Proposed 04 row.** QK11: a `diff!` case is judged by a law (`holds!`) where the truth
exists, and otherwise by the pin's recorded answer (`diff!(.., recorded, ..)`, one record
`<module>_pin.txt` per module, exact answers as one hash per 64 inputs, written by
`scx-pin-record`, which builds the whole difftest). t_algo is all truth:
- `poly_quadratic`: the closed form, to the bit;
- `poly_cubic`, `poly_quartic` and `poly_from_roots_0..7`: the contract on the exact roots;
- `poly_roots_type`: the empty default.

The pin defects `poly_cubic`, `poly_quartic` and `poly_from_roots` were removed on purpose,
since the laws cover every input they excused. t_algo's CPU went from 148 s to 26 s.

## QK12a as built (12-02)

Five difftest modules no longer call the pin in their regular build: `t_extent` (81 tests),
`t_vector` (69), `t_interval` (28), `t_tol` (26), `t_pbox` (15), 219 in all. Every pin call
is inside the `diff!` pin body (built only under `cfg(scx_pin_recorder)`) or in an item gated
by it; the pin's sentinels (`SM_UNDEF_DOUBLE`, `SM_USE_DEFAULT`, `SM_UNINIT_TOL`,
`SM_INFINITE_PARAMETER`) are literals in the test files. The facade (`plain_ends`) and
`pin_extent`, `pin_defects`, `pin_truths` still name the pin in other items; those are not
in the five files.

**Split.** 104 tests became `holds!` (truth, no pin); 115 are recorded `diff!`.

| Module | holds! | recorded |
|---|---|---|
| t_extent | 50 | 31 |
| t_vector | 37 | 32 |
| t_interval | 4 | 24 |
| t_tol | 12 | 14 |
| t_pbox | 1 | 14 |

**Truths used.**
- Total oracles of `pin_truths` (the 12 `truth_defect` tests: hulls, expansions and scaling
  of extents, `pe_set_min_max`, `scaled_zero_of_each`, `scaled_zero_n`): the oracle now
  judges every input, not only where scx and the pin disagreed.
- Correct rounding by `scx_testkit::mp`: `cbrt`, `acos`, `asin`, the cosine and sine of
  `Vec2::rotate`, and `zone_for_size`'s logarithm and power.
- The documented closed form, to the bit, for the 2- and 3-vector operations, products,
  lengths, distances, tolerances predicates, interval widening and bounds, and extent and
  box queries, set operations, containment and tolerance tests (corner enumeration for
  `max_distance_to_point`; the extent's axes for `PseudoBox::from_extent3d`).
- Bodies that used `m::e1`, `m::e2`, `m::e3` (which hide the pin's `INFINITE_PARAMETER`
  ends) now build from scx's own constructors, so the marker values are tested as ordinary
  numbers. The two `pin_unset` filters (`v3_predicates`, `v3_approx_eq`) are gone, so those
  tests now run on the sentinel vectors too.
- Laws found two documented behaviours the first draft missed: `Vec2 / d` leaves the vector
  when `|d|` is under a component's `EFF_ZERO` share, and `Vec3 /= d` likewise.

**Kept recorded, no truth stated.** Projections and angles of vectors (`angle_between`,
`signed_unit_angle`, `rotate_*`, `project_*`, `perspective_*`, `unitized_derivative*`,
`is_inside_sector`, `square_turn`); Taylor models, series, `interval_vector`, the interval
operators, ulp forms (their truth is a containment proof over exact intervals, not written
here); the tolerance-set tests through `TolR` (the pin's tolerance recipe); periodic
extents, `clip_line`, `intersect_line`, line hits; pseudo-box measures, evaluate, pair,
bounding, expand/union, projections (need an exact-geometry reference). Open: stated error
bounds for those from scx-side proofs.

**Tests changed on purpose.** `pin_defects::e3_pair` and `pb_point_queries` are now
`RecBetter` (they read the pin's recorded `Out`, not a typed pin result); `t_pset` keeps its
own `sparts` (it was imported from `t_pbox`). No test removed; none given a looser tolerance.
`v3_predicates` and `v3_approx_eq` lost the pin-sentinel filter (more inputs).

**Cost.** Test CPU for the five modules, one thread, debug build, user seconds, before
(live pin) -> after: t_extent 0.46 -> 0.59, t_vector 0.31 -> 0.79, t_interval 2.48 -> 2.86,
t_tol 0.04 -> 0.16, t_pbox 7.53 -> 7.19; total 10.82 -> 11.59. The laws cost a little more
than the pin side did (correct-rounding references, `Debug` comparison); the saving is the
build, not the run. Record bytes added: t_extent 24,456; t_vector 478,623; t_interval
17,913; t_tol 7,440; t_pbox 640,377; 1,168,809 in all.

Proposed 04 row: `| 12-02 | Ruled 12-02 (coordinator), for review | QK12a: t_extent, t_vector, t_interval, t_tol and t_pbox call no pin outside the recorder; 104 tests are truth (`holds!`), 115 recorded. Changed: pin_defects::e3_pair and pb_point_queries now read the recorded Out; t_pset's sparts moved local. Removed: none (the `pin_unset` filters only). Accepted. | For: solidcore leaves these modules' regular build. Against: records add 1.17 MB; the laws restate documented formulas, so are as strong as the docs. Open: truths for projections, angles, interval operators, pseudo-box measures. | 87 QK12a as built |`

## QK15 as built (12-02)

QK15 takes the pin out of t_surface, t_curve_surface and t_pcurve. Each test now holds scx to a
truth on every input, by `holds!` or `run_law`. None needed a record (0 record bytes), and no
tolerance moved.

- **t_surface** (`truth`): the five tests (`surface_point`, `surface_normal`, `surface_jet`,
  `surface_to_step`, `surface_from_step`) are judged against testkit's double-double analytic
  partials. These pass by the chain rule through scx's parameter map (research 63 D13): equal
  rational quadratic quarter arcs, with the cylinder's turn `2 pi r` long, the others' turn 1, and
  the sphere's latitude two arcs from `-pi/2`. Second derivatives at a break are taken from the
  spec's side, wrapping at a seam. The normal is the unit `S_u x S_v`, or the radial at a sphere's
  pole. `to_step` is the arc angle, and `from_step` its closed-form inverse at the radians scx is
  fed. The old pool and seeds are kept.
- **t_curve_surface** (`truth`): testkit T2's exact roots, judged on all 716 inputs. Before, the
  check (`pin_defects::curve_surface`) ran only where scx and the pin disagreed. Run on every
  input, it failed 33 of them, all in the truth and not in scx. It decided "inside the extents" by
  the pin's uv, which mapped a cylinder root at `u = 4 pi` onto `[0, 2 pi r]` and turned over a
  narrowing cone's frame. The truth now decides by the root's point (heights along the axis, the
  plane's square, a cone's near nappe), with the same margins: `1e-7` and `1e-9` for a crossing,
  and the tolerance for a tangent.
- **t_pcurve** (`truth`): the section's exact uv at each station (testkit's arc inverse), now on
  all 240 inputs. It was `pin_defects::oblique_pcurve`'s check.

Removed on purpose (each proved agreement with the pin, which the truths above now replace):
- t_surface's pin comparisons of point, normal, jet, to_step and from_step;
- the `surface_jet` pin-defect excuse, which covered 17 seam inputs (the truth now takes the
  side);
- t_curve_surface's and t_pcurve's pin modules `s`, with their `AGREE` tolerances.

t_surface's `s` module (`build`, `side`, `mirror`, `rows`, `jet`) stays, because t_offset and
`pin_defects::surface_jet` still use it. It is the only part of the three files that does not
compile with scx-difftest's solidcore deps removed. Gate it behind the recorder once those users
move off it.

CPU time (user, one thread, the test binary):

| Module | Before | After |
|---|---|---|
| t_surface | 0.04 s | 0.01 s |
| t_curve_surface | 1.79 s | 0.52 s |
| t_pcurve | 3.10 s | 0.01 s |

## QK16 as built (12-02)

QK16 fixes a red gate. Three recorded checks failed on the gate and passed for the recorder and
every builder: t_extent `pe_queries` (inputs 128-191), and t_vector `v3_normal_in_plane` (inputs
2432-2495) and `v3_derivative_of_cross_product`.

**Cause.** Rust leaves unspecified the sign and payload of a NaN that arithmetic makes, and
they move with codegen. The gate's build is incremental, which splits codegen units differently
from the recorder's non-incremental build. LLVM then propagates the other NaN operand in some
operations, so some NaN results flip sign. The harness's fingerprint (`Bits for f64`) hashed raw
bits, so each 64-input chunk holding such a NaN hashed differently. Three things ruled out other
causes:
- the host, libm and the input generator: every host passes with the recorder's build;
- an incremental build on a builder host reproduces the gate's mismatch counts exactly (64, 1280
  and 64 inputs, in the same chunks);
- the scx functions involved (`normal_in_plane`, `derivative_of_cross_product`, the periodic
  extent's `mid`) are plain arithmetic, with no libm and no data-dependent order.

**Fix (test harness only, no scx path changed).**
- Every NaN now fingerprints as one NaN (`f64::NAN`'s bits). A NaN's sign and payload are no part
  of any answer. `Tol::floats_agree` already treated any two NaNs as agreeing.
- Every other float stays bit-exact, `-0.0` included.
- The fingerprint lives in the pin-driver region, so the six harness-driven records are
  re-recorded: controls, t_extent, t_vector, t_interval, t_tol and t_pbox. The records hold no
  negative or payload NaN any more.
- No tolerance moved. No input was dropped. No check was loosened beyond NaN sign and payload.

Changed on purpose: the control `the_fingerprint_is_bit_exact` asserted that `NaN` and `-NaN`
fingerprint differently. It now asserts that they, and a payload NaN, fingerprint alike, as the
bits of `f64::NAN`, and it still asserts that `0.0` and `-0.0` differ. It guards the fix.

Checks:
- re-recorded on both builder hosts, and in an incremental build: the records are
  byte-identical every time;
- full scx-difftest, both builds, on both builder hosts: see the table;
- fmt, clippy (-p scx-difftest, all targets, -D warnings) and xtask lint are clean;
- scx-num is unchanged, so no wasm32 check or dependents' nextest was needed.

A cross-host, cross-build check outside the repo runs the full scx-difftest in both builds on
any host.

| Run | Build | Result |
|---|---|---|
| Builder host A | non-incremental (recorder) | records re-recorded; 566 run, 566 passed, 1 skipped |
| Builder host A | incremental | records byte-identical; 566 passed |
| Builder host B | non-incremental | records byte-identical; 566 passed |
| Builder host B | incremental | records byte-identical; 566 passed |
| Gate host | incremental (as the gate builds) | 566 passed (before the fix: 3 failed) |

For: one rule, in one place, makes every record independent of codegen. A NaN's bits were
never an answer. Against: a change in scx that only flips a NaN's sign goes unseen. Adversarial
check: no scx API documents a NaN's sign, Rust gives no guarantee to honour one, and a
NaN-versus-number change still fails.

Open:
- scx returns NaN from these APIs in degenerate cases (a zero normal, an empty extent's `mid`).
  Typed errors there would be more idiomatic (04 §1). That is a separate scx change with its own
  work counts.
- The gate's target builds incrementally and builders' targets don't. Building the gate
  non-incremental would match the recorder, but the fix above makes the records hold in both.

## QK3c as built (12-02): each trim states its accuracy, and the checks read it

**What.** QK3a left 23 dependent tests failing. QK3c makes the branch mergeable without
tightening the spacing: each traced trim now carries what its certificate states, and the
checks that assumed main's slack read that statement instead. Each real loss is fixed at its cause in code (4 to 6
below). No bar or tolerance moved.

**Carried (code).**

1. *The edge records its certificate* (`scx-boolean` `faceface.rs`, `imprint.rs`). A
   traced section keeps the intersector's `Certificate` (`Stated`: `to_intersection` and
   each side's `on_surface`, `Exact` as 0) through the join of arcs (the larger of the two).
   The edge is written with `accuracy` = a `Certified` record (`CurveToIntersection`,
   Krawczyk) of `to_intersection`. Each given pcurve's use is bound by its `on_surface`, or
   by the chart's gap where larger. Before, a traced edge carried no record, so every
   reader took it as exact.
2. *The exact pcurve records the gap it leaves* (`scx-brep` `pcurve.rs`, new
   `chart_gap`). An exact form's pcurve is the chart of the edge's curve. For a plane,
   cylinder, sphere or torus that chart is a nearest-point projection, so a curve within `d`
   of the true intersection has a pcurve within `d` of it. For a cone it is within
   `d hypot(1, slope)`. Others have no rule (`None`), and the use stays without a bound. The
   writer now records that bound on the edge's basis (`Certified` or `Unproven` become a
   `PcurveOnSurface` claim with no reads).
3. *Bounds are no longer dropped.* `Draft::write_pcurves`, its projecting twin and
   `build.rs`'s `apply_join` each set `u.bound = None` after writing. That dropped the
   records above on every joined traced edge, so scx-mass closed no strip and the trim
   gaps leaked into the volume. Each keeps the written bound now.
4. *A rim clip keeps its chord's bound* (`scx-ssi` `field.rs`, `Out::clip`). A branch
   clipped at the field side's extent took the clip point's bound as the ends' plus the sag,
   and the span then added the sag again. With QK3a's spacing the sag reaches half the bar,
   so the certificate passed the bar by 3e-11 (`tilt_area`, plane by torus, refused
   `Uncertified`). The clip now keeps the ends' bound plus its own distance from the chord,
   as the seam cut already did. `to_intersection` there fell from 5.00003e-6 to 3.16e-6.
5. *A closed section cut within rounding of a knot is cut at the knot*
   (`faceface.rs`, `turned`). In one roll case (delta -1e-6, frame 1, turn 0.1) the first
   cut lay 4.3e-15 past a knot at 8e-11. Moved on by the domain's length, the two knots
   rounded together, the joined knot vector passed the degree, and the Boolean failed
   `LooseSection`.

6. *A branch's free end takes the intersection's own direction* (`scx-ssi` `field.rs`,
   `end_tangent`). A free end's slope was the one-sided Bessel parabola's, `O(h^2)` from
   the curve's. `hole_rim`'s round and chamfer failed `Undecided`: the rim's quarters,
   traced on either side of the ellipse wall's smooth seams, met there in directions
   3.8e-9 apart at QK3a's spacing (4.1e-10 on main). That is past the chain test's
   rounding (1e-9), so the blend split the rim into runs. Each run then left across a
   seam whose crossing is a double root the square system cannot prove. Now a free end
   takes the cross product of the two sides' normals there, turned along the Bessel
   slope. It falls back to that slope where the normals are within 1e-3 of parallel or
   the two directions differ by more. Both quarters then read the same direction, the
   chain holds and the rim is one run, as on main. The certificate holds for any slopes
   (field.rs module docs), so no bound moves. The added work is two first-order jets per
   free end.

7. *A loop's joint is read by each direction's own speed away from a pole* (`scx-brep`
   `check/geometry.rs` `joint_off_pole`, used by `pcurve.rs`'s writer and `finish`'s
   closure check). A joint's uv gap was taken to 3-D by the surface's larger speed. On a
   cone that is the turn (379 per radian on difftest `1753-bowl-rim-cut-by-cylinder#6`),
   while the gap lay along the slant (speed 1.25): a 3-D gap of 2.3e-7 against a budget
   of 6e-5 was refused `LoopOpen`. Away from any pole the joint now also holds when each
   direction's gap times its own speed, summed, and the lifted points' distance both fall
   within the budget. Within the budget of a pole the larger-speed rule stays, so a pole's
   line is still crossed only by a pcurve along it. The budget is the same two ends'
   budgets; nothing is widened. The case, refused `Uncertified` on main and failing
   `imprint_loops` once QK3a's spacing certified it, now builds within truth and the pin.
   Added work: one surface point, on joints the old rule refused only.
8. *A Kronrod piece too narrow to halve is taken whole* (`scx-mass` `kronrod.rs`). On
   difftest `crashes/2992-join-disk-and-36-twisted-loft-blades#111` a traced trim crosses
   the twisted loft's C0 knot line `v = 16` one rounding past it, so an integral runs from
   the knot to `16 + 1 ulp`. Its nodes round onto its ends or past them, across the kink:
   the two rules disagree by the jump, the piece cannot be halved, and the step control
   gave up (`StepControl` on face 10). Volume and area then fell back to the 1e-3
   enclosure's midpoint, 3535840.9, 7e-4 off the pin. The piece is now taken whole, its
   estimate widened by twice its samples' size (it bounds the integral from either side of
   the break; a few times the larger side's integral over one ulp). Truth, independent of
   the pin: the certified estimate now converges, V = 3538232.809699738 within its stated
   error, against the pin's 3538232.809700852 (3e-13 relative) and inside the enclosure
   `[3220251.4, 3851430.4]` the fallback had reached; the area agrees to 1.6e-9. The
   body was right; its volume had been unproven, not wrong. Added work: none on a piece
   that halves; the case (177 s in a filtered run) builds `built pin` (was refused).
   Test: `kronrod::a_piece_too_narrow_to_halve_is_taken_whole` (a 1-ulp piece on a jump).
9. *A span through the far face with both ends outside it is kept* (`scx-ssi`
   `field.rs`, `crossed`). The output read each span of a traced chain as changing sides
   of the far face's extent at most once, so a span with both ends outside was dropped
   whole. On difftest `sweeps/4683-cut-mirrored-loft-with-tilted-last-section#6` the
   loft's bottom face (operand A face 4) meets the box's side plane `x = 91` (B face 2) in
   a straight line, one span from `y = -248` to past `y = 210`, both ends outside the
   plane face's `y` range `[90, 210]`: no branch came back, the neighbouring sections
   (A4 against B1 and B3) dangled on A's side, the imprint dropped them, A face 4 stayed
   whole, and classify seeded one component both In and Out (`classify_seeds`). A span
   whose ends' clamped feet lie on the extent's rim with no side in common now has its
   points tried at dyadic places (at most 63, coarsest first) for one inside; that vertex
   keeps the chord's ends' bound plus the sag, as `Out::clip`'s points do, and the run is
   clipped either side of it. The case, refused `Uncertified` on main, builds `built pin`
   (volume to 7e-16 of the pin). `BO40a`/`BO40b`'s refit does not touch it (no branch
   was loose; one was missing). Added work: one inversion per try, on such spans only.
   Test: `general::tests::a_span_through_the_far_face_with_both_ends_outside_is_kept`
   (fails without the change: no branch).

**Checks that now read the stated accuracy (tests).**

| test | asserted before | what it proved | asserts now | what it proves |
|---|---|---|---|---|
| `algebra` (every law's `same`) | volume and area to 1e-9 relative plus the Estimates' errors | two builds of one expression bound the same measures | the same, plus `stated_allowance`, one rule for every stated record (Certified or Sampled): per use, `w` = use bound + edge accuracy, area `w L`, volume `w L D / 3` (`D` the body's box diagonal); `BO40a`'s Sampled `sampled_allowance` (`2 a L`, `2/3 a L D` per edge) is the same rule at two uses of deviation `a` and folds into it | the same, to what the trims state; exact bodies unchanged (no record, no term) |
| `traced_mass` (`judge`) | enclosure refined to width 1e-6 x volume, settles `Reached` | the enclosure narrows to 1e-6 and holds the estimate | width 1e-6 x volume plus `stated`: the sum of (use bound + edge accuracy) x length x the body's size | the enclosure reaches what the trims state and holds the estimate |
| `field::a_seam_cut_keeps_its_chords_bound_at_a_booleans_bar` | every truth sample within 1e-3 of a vertex | no piece is missed, through vertex density | every truth sample within 2 x bar of the curve itself (16 chords per knot span) | no piece is missed, by distance to the curve, whatever the spacing |
| `ops_cases::a_ball_with_its_poles_on_a_plane_or_a_cone_is_cut` | `cone Subtract` refused `ssi_pair` | the refusal was named | no refusal; the cone case builds one valid solid within 1e-8 of the closed form | the case gained support |

The volume laws needed no change: with the bounds kept (3 above), scx-mass closes the
strips and the cylinder-by-cone volumes agree to rounding (139.37374743697757 against
139.37374743697737 on commutativity part 4).

**Sources.** A transversal intersection's tangent is the cross product of the two
surfaces' normals (Patrikalakis-Maekawa, *Shape Interrogation*, ch. 5); the march already
orients branches by it. The chart-gap rule is the nearest-point property of the four kinds' charts
(Hoschek-Lasser on offsets and projections; the closed forms in `scx-surface`). The double
count of a clip's sag mirrors the seam cut's fix already in `field.rs`. No other kernel's
code was read. The pin keeps no certificate on traced edges (SMLib fits to a tolerance), so
there is no pin method to port.

**Measurements** (`perf stat -e instructions:u`, one core, twice each, identical to 5
digits; main 510d5e12, branch at the merge of main before item 7, which runs only on a
refused joint).

| test | main | branch | note |
|---|---|---|---|
| `move_faces` cone seam widened | 551.64e9 | 58.31e9 | keeps 99.8% of QK3a's gain (57.4e9) |
| `move_faces` holes overlap on a drum | 539.85e9 | 33.03e9 | 99.7% (QK3a 31.4e9) |
| `seam_step` hole turned across a seam | 495.41e9 | 29.25e9 | 99.8% (QK3a 28.5e9) |
| `shell_seam` drum drilled short of seam | 394.93e9 | 18.78e9 | 100% (QK3a 18.9e9) |
| `api_cases` box face beside the poles | 25.4306e9 | 25.4307e9 | same |
| `ops_cases` ball's poles on a plane or cone | 5.32e9 | 32.41e9 | main refuses the cone case; the branch builds it |
| `ec3_matrix` pole on a cut rim | 243.90e9 | 67.05e9 | 3.6x fewer |
| `hole_rim` round on a traced rim | 1072.98e9 | 491.55e9 | passes on both; 2.2x fewer |

**Difftest.** 566 of 566 pass. `crashes/2992-join-disk-and-36-twisted-loft-blades#111` and
`sweeps/4683-cut-mirrored-loft-with-tilted-last-section#6`, both refused `Uncertified` on main
and QK3a, build `built pin` (8 and 9 above; `booleans_count.txt` moves both from
`unsupported ssi_pair`), and `tessellation/1753-bowl-rim-cut-by-cylinder#6` builds (7 above).

## QK12b as built (12-02)

**What changed.** These 19 difftest modules no longer call the pin in their regular build:
t_math, t_rest, t_curve, t_gutil, t_bern, t_nurbs, t_kraw, t_solve, t_open_conic,
t_nurbs_surface_edit, t_nurbs_surface_eval, t_curve_query, t_pset, t_ode,
t_nurbs_surface_enclose, t_nurbs_surface, t_hash, t_nurbs_surface_iges and t_rng. main.rs's
control `a_different_function_is_caught` also no longer calls the pin: its other function
is `f64::min` now, not the pin's `min2`. Every pin call is now in one of
two places:
- a `diff!` pin body;
- an item gated by `cfg(scx_pin_recorder)`.

Of the 265 tests (258 before; the surface elevate test is now 8 shards), 201 are recorded `diff!`. The other 64 are `holds!` laws, or plain tests
that need no pin.

**Truths used.**
- The rng (`rng_sequence`, `rng_default_seed`, `mix_one_word`): SplitMix64's published
  constants.
- Binomials and Bernstein values (`bern_binomial*`, `nurbs_binomial`, `nurbs_bernstein`):
  exact rationals, to A1.2's bound.
- `max2..min4` and `rad_to_deg`: the documented forms, to the bit.
- `unit_and_gamma` and `gamma_large`: Higham's gamma.
- `curve_circle_invert`: the distance from a circle in closed form.
- `nurbs_elevate_0..7`: the exact elevation of `scx_testkit::nurbs`, on every input. This
  was a pin defect (`nurbs_elevate`) that judged only the inputs where scx and the pin
  disagreed; the law (`pin_defects::nurbs_elevate_exact`) keeps its tolerance.
- `nurbs_surface_elevate_0..7` (one test before, now 8 shards of the same pool; the exact
  elevation costs about 49 s on one thread): the exact surface elevation, within the old defect's tolerance
  (`1e-12`, or `1e-11` from degree 9). scx's documented refusals are allowed: unclamped
  knots along the axis, and a degree past `MAX_DEGREE`.
- `nurbs_surface_transformed`: the exact affine image of the net, in rationals, rounded
  once, within `Tol::DEFAULT`.
- `ode1/2_clean`, `ode1/2_fail`, the quadrature runs and `ode_step`: `odes::pinf`, within
  `Tol::DEFAULT`. `odes::pinf` is the pin's own integrator source, read by the build
  script, with `fmath::powf` in its two step factors. It was the truth before only where
  the platform's `powf` moved the pin's steps; it is now the truth on every input, so
  `pin_truths::ode_powf` was removed. pinf's errors are a local enum (`pin_err.rs`, below).

**Tried and kept recorded: `nurbs_derivs`.** On every input, the exact-derivative law fails
on 8 of 4,464 inputs. On those 8, scx agrees with the pin within `Tol::DEFAULT`, but sits
past `1e-12·10^k` of the exact derivatives. One example: a degree-1 rational curve with
three knots within 2 ulps, weights near `1e-9`, and `u` among those knots. There, order 1
is 0.23 from the truth. So `nurbs_derivs` stays a recorded `diff!` with its pin defect.
Open: whether both kernels pick the wrong span there, or the truth's side convention
differs.

**The pin's error, locally.** `pin_err.rs` holds a pin-free `PinError`. It carries the
class, operation and text that the pin's `SolidError` would have; `Display`, `Debug` and the
facade's `Bits` form match the pin's strings. The pin's error and the mapping onto it are
gated by `cfg(scx_pin_recorder)`:
- `From<PinError> for SolidError`;
- `PinError::to_pin`;
- `odes::s`, `solvers::s`, and the `Fp::Pin` / `SErr::Pin` arms.

The rest of the change:
- The injected errors in t_ode, t_solve and t_kraw use `PinError`. t_kraw's two sides name
  their error type through a `Side` trait.
- Empty `odes::s` and `solvers::s` stubs, used outside the recorder, keep `facade.rs` (part
  of the driver hash) unedited.
- The re-recorded ode and solve records came out byte-identical; kraw's moved only in its
  rows' spec hashes.

**Tests changed on purpose.**
- `pin_defects::nurbs_point` and `nurbs_derivs` lose "and no further than the pin's". With
  no live pin there is nothing to compare; the bound against the truth is the test.
- `pin_defects::nurbs_surface_elevate`: a refusal on a disagreeing input is now an `Err`.
  The pin's answer, which once excused it, is no longer called.
- `t_nurbs_surface_enclose`: the pool is now every generated surface that scx builds.
  Before, it was those that both kernels built. Where the pin's `is_valid` refuses, the
  record holds `None` and the truth judges alone. This costs CPU: the module is about 15 s, up from 9.7 s.
- `ht_voxels` is recorded hash-only (coordinator ruling): there is no independent truth for
  the voxel order.
- The bodies that were mapped to the pin's shape (`pin_arc`, `TolR`, the kraw and solver
  logs) are unchanged; only their pin halves moved behind the cfg.

**Removed on purpose:**
- `pin_truths::ode_powf`, the TruthDefect wrapper: its truth now judges every input.
- `pin_defects::nurbs_elevate`: it became the law `nurbs_elevate_exact`.

No test was removed and no tolerance raised.

**Hash-only rows.** A row a Defect or Truth judge accepts stores only a 64-bit hash of the
pin's answer, and that costs twice:
- On such a row, an answer within tolerance of the pin's and an answer that differs cannot
  be told apart: any change of scx's answer reads as differing, and then the judge decides.
- A hash-only row must be re-recorded whenever scx's answer changes. That is a cost beyond
  the pin-move rule, which re-records only when the pin moves.

**Cost.** Test CPU in user seconds, test profile, load about 3 on 32 cores, live pin before. The summed wall time went from 119.9 s to 80.2 s. Slower than before: t_nurbs_surface_edit (57.5 s, its exact elevation law, though its wall time fell from 41.6 s to 24.5 s) and t_nurbs_surface_enclose (the widened pool).

| Module | Before | After |
|---|---|---|
| t_math | 1.03 | 1.26 |
| t_rest | 0.52 | 0.87 |
| t_curve | 0.06 | 0.09 |
| t_gutil | 0.31 | 0.63 |
| t_bern | 8.19 | 2.93 |
| t_nurbs | 276.44 | 211.09 |
| t_kraw | 0.76 | 0.49 |
| t_solve | 3.30 | 1.54 |
| t_open_conic | 0.01 | 0.02 |
| t_nurbs_surface_edit | 42.28 | 57.47 |
| t_nurbs_surface_eval | 2.40 | 1.41 |
| t_curve_query | 0.12 | 0.14 |
| t_pset | 0.66 | 0.35 |
| t_ode | 25.80 | 7.35 |
| t_nurbs_surface_enclose | 9.69 | 15.17 |
| t_rng | 0.00 | 0.00 |
| t_nurbs_surface | 0.18 | 0.16 |
| t_hash | 7.57 | 6.20 |
| t_nurbs_surface_iges | 0.06 | 0.07 |
| controls | 0.03 | 0.04 |
| **total** | **379.41** | **307.28** |

**Records.** Record bytes, 18 files, 6,497,336 in all, re-recorded once after QK16's
one-NaN fingerprint (driver `27e72b65a5993034`). That re-record shrank t_rest from
197,547 bytes, t_gutil from 538,985 and t_math from 1,466,620: rows that differed from
the pin only in a NaN's sign no longer store the full answer.

| Module | Bytes | Module | Bytes |
|---|---|---|---|
| t_math | 1,459,854 | t_pset | 277,198 |
| t_nurbs | 1,077,763 | t_open_conic | 109,814 |
| t_curve_query | 735,178 | t_rest | 58,523 |
| t_kraw | 676,235 | t_nurbs_surface | 27,510 |
| t_nurbs_surface_eval | 616,419 | t_nurbs_surface_edit | 25,369 |
| t_nurbs_surface_enclose | 480,955 | t_hash | 24,432 |
| t_gutil | 467,316 | t_bern | 15,735 |
| t_curve | 427,400 | t_nurbs_surface_iges | 15,288 |
| | | t_solve | 2,157 |
| | | t_ode | 190 |

The first draft was 10.5 MB. The laws above took 3.8 MB out:
- `nurbs_elevate`: 1.6 MB;
- `nurbs_surface_transformed`: 0.96 MB;
- `nurbs_surface_elevate`: 0.69 MB;
- `ode_step`: 0.61 MB.

The total is still over the 5 MB budget, and two files are over 1 MB:
- t_math 1.46 MB: `offset_quad` 0.43 MB, `frame_new` 0.21 MB, `tr_into_plane_frame`
  0.16 MB;
- t_nurbs 1.08 MB: `nurbs_derivs` 1.05 MB, whose truth fails as above.

Open, in order:
1. A truth for `curve_nurbs_jet`, 0.56 MB: the exact derivatives, which first needs the
   `nurbs_derivs` question answered.
2. Truths for `kz_krawczyk1..3`, 0.67 MB together.
3. A truth for `offset_quad`.
4. Failing those, store only the fields the comparison reads, which is a harness change
   (QK14).

**Flags.**
- `odes::pinf` is the pin's integrator source, which the build script reads from the pin
  checkout. The regular build still needs the pin's source tree for it, though not the
  pin crate.
- `berns::s` is pin source copied for the Bernstein root tests.

## QK14 as built (12-02)

QK14 is the last step of the slow-test work: scx-difftest builds and runs with no solidcore
crate in its dependencies, so the gate never compiles the pin, and no build of the workspace
needs the pin checkout at all. Only `scx-pin-record` and `scx-bench` link the pin, and both are
now their own workspaces. The recorder builds the difftest's sources with
`cfg(scx_pin_recorder)` and writes the records they read.

The branch merges QK12b, which was not on main when QK14 was built: QK12b moved the last
modules that called the pin, and QK14 removes what they left.

**The split.**
- `facade.rs`: scx's error fingerprint (`num_kind`, `num_text` and `Bits` for `NumError`) no
  longer goes through the pin's error type. Each time the recorder runs,
  `facade::check_err_encoding` checks the pin-free encoding against the pin's on every cause,
  so a record cannot drift from it silently. The pin side (`facade::s`, the pin types' `Bits`
  impls) builds only in the recorder.
- `harness.rs`: the pin's end-marker constants are plain numbers, checked against the pin's
  at compile time in the recorder (`PIN_INFINITE_PARAMETER_SQRT` was added). The live `diff!`
  forms (every arm without `recorded`) had no callers left after QK12b and were deleted, with
  the three runners only they called (`run_better`, `run_truth`, `run_defect_shard`).
- `berns.rs`: the pin's `bernstein_roots` (plain `f64` code) is now `berns::pinr`, built
  without the pin's crates from a derived copy, `tests/diff/pin_bernstein_roots.rs`. The root defects' checks
  (`pin_defects::bern_roots`, `bern_roots_known`, `bern_roots_shapes`) and t_bern's band test
  run it on the inputs where scx and the pin disagree; QK12b's `odes::pinf` does the same for
  the integrator, now from `tests/diff/pin_integrator.rs` (a one-line include change in
  odes.rs). The rest of `berns::s` is recorder-only.
- The two oracles' sources are derived copies (decision 1). Each names its pin file and
  commit, quotes the file's upstream record (which `cargo xtask headers` compares with the
  pin's) and lists its changes, which are the build script's old transformations exactly:
  the integrator without its docs, `use` lines, submodule and tests, with
  `scx_num::fmath::powf` in its two step factors and its two error constructors renamed; the
  Bernstein roots with their two helpers made public.
- `build.rs`: only names the pin (`SCX_PIN_COMMIT`) and declares the recorder's cfg. It runs
  no git and reads no pin file. The checkout's check (commit and clean tree) and the
  krawczyk source the recorder's facade includes move to `scx-pin-record/build.rs`. It no
  longer sets `cfg(scx_pin)` (the transitional name) or writes `pin_spatial` (no difftest
  source read it; the bench keeps its own copy).
- `scx-bench` and `scx-pin-record` leave the workspace (decision 4): the root manifest's
  `exclude`, each with its own `[workspace]`, lockfile (seeded from the root's, so every
  shared crate resolves to the same version), copies of the workspace's lints and dev
  profile. They build by `--manifest-path crates/scx-bench/Cargo.toml` (and the recorder's);
  the run lines in the docs, the bench and recorder comments and `pin_cache`'s re-record
  hint say so. `cargo xtask lint` keeps them in view without building them: `rustfmt --check`
  over their files, `layers` reads their manifests too (and now refuses a workspace member
  that depends on a pinned crate), a new check that their lints are the workspace's entry for
  entry (`own_workspace_lints`, with a unit test), and `headers` as before. CI's
  `bench-compile` job, which checks the pin out, runs clippy `-D warnings` on every target of
  both crates and the bench crate's lib tests (moved from `xtask fast`, which no longer
  builds the pin for them). The `tests` and `xplat` jobs no longer check the pin out; `lint`
  (the header records) and `difftest` (the tests read the pin's case files at run time:
  t_booleans, t_fillets, t_p21, t_slice7) still do. Without a checkout `headers` counts the
  derived files and skips the record comparison, saying so.
- The difftest's manifest loses solidcore, solidcore-ops, solidcore-convert, solidcore-step
  and solidcore-record. xtask's layer check now refuses a pinned crate in `scx-difftest`
  (`PIN_FREE`), with a unit test.

**Modules moved** (each test keeps its name and its inputs unless listed below):

| Module | Was | Now |
|---|---|---|
| t_ssi_coaxial | live pin comparison | recorded (`t_ssi_coaxial_pin.txt`, 25.6 KB) |
| t_cell_grid | live pin grid, counts and spec | recorded (`cell_grid_pin.txt`, 240 rows, 24.5 KB: the name, a hash of the field and the counts); keeps the `Polygon(5)` excuse and the determinism check |
| t_ssi | `s` built in the test binary | `s` is recorder-only; it already read `ssi_pin.txt` |
| t_offset | scx's point against the pin's | the offset's definition, `p + d n`, as a law (`holds!`) |
| t_pcurve_write | the pin's `exact_pcurves`, with a lift fallback | the lift check, within the zone, on every use; plus determinism and more than 1,000 inputs |
| t_transform | the pin's primitives under its `transform_matrix` and mirror | the moved block's corners against their images under the matrix |
| t_line_touch, t_mesh | scx's numbers next to the pin's | scx's numbers, against their own truths |
| t_extent `pe_values`, `pe_pair` | the pin's extent at period 0 as the NaN-period truth | scx's own period-0 extent; the period-0 answers are still compared with the pin's on their own rows |
| t_open_corpus | in the difftest | `scx-pin-record/tests/open_corpus.rs` (it writes the corpus record) |
| heal_count, open_count examples | in the difftest | `scx-pin-record/examples` |

**Removed on purpose.** Each of these compared scx with the pin and never judged scx beyond
the truth check that stays:
- t_offset's pin point comparison;
- t_line_touch's and t_mesh's pin columns (they were printed and never failed);
- t_pcurve_write's comparison with `exact_pcurves`;
- t_transform's pin primitives;
- t_surface's `s` module (QK15's residue);
- the dead `pin_defects` copies `curve_surface`, `oblique_pcurve` and `surface_jet`, with
  their truth helpers.

Not removed: the bench crate's three lib tests run in CI's `bench-compile` job instead of
`xtask fast`.

No tolerance was raised.

**Measurements.** Cold target directory, no compiler cache, one machine; "before" is main at
`fd582bdf` with the pin checkout, "after" is this branch with no pin directory beside the
worktree (the build ran and passed without it).

| Build | Before | After |
|---|---|---|
| `cargo clippy --workspace --all-targets -- -D warnings` | 61 s, 139 units, 5 solidcore | 16 s, 69 units, 0 solidcore |
| `cargo xtask fast` | 1,293 s, 15 solidcore | 985 s, 0 solidcore (it runs the tests too, so most of its time is theirs) |
| difftest test build (`cargo test -p scx-difftest --no-run`) | 285.5 s wall, 487.7 unit-s (pin 276.6) | 50.7 s wall, 220.4 unit-s (pin 0) |

"solidcore" counts the `Compiling`/`Checking solidcore*` lines in the build output. The
difftest build before was taken on main after QK12b, so the drop is QK14's alone. Without
the checkout `cargo xtask lint` also passes (headers skip the record comparison and say so).

**Decisions.**
1. **The two pin sources the tests run as oracles are derived copies in the repository.**
   - For: the integrator and the Bernstein roots are plain code whose answers the checks need
     typed, on inputs found at test time (where scx disagrees); a record holds only the
     fingerprint. As copies, the difftest builds with no pin checkout and no git, and the
     gate's build reads nothing outside the repository. Each copy is a derived file like any
     other port: its header names the pin file and commit, and `headers` checks the quoted
     record against the pin's.
   - Against: 974 lines of pin source now live in the repository, and a copy can drift from
     its file only if the pin moves, which it does not (the pin is fixed).
   - Adversarial check: gating the two oracles behind the recorder cfg would keep the source
     out, but the checks run them on inputs found at test time (where scx and the pin
     disagree), so records would hold verdicts that go stale whenever scx moves. Reading the
     checkout at build time, as before, fails the build without it.
2. **One cfg, `scx_pin_recorder`.** The transitional `scx_pin` (the pin linked into the test
   binary) is gone. Every pin-side item is behind the recorder's cfg.
   - For: there is one build with the pin and one without, so one name.
   - Against: an item that only the live harness needed, and which no recorder reads, is now
     dead in both builds. Such items were deleted, not gated.
3. **The error fingerprint is built without the pin, and checked against it at record time.**
   - For: scx's side of every comparison needs it, so the split needs it.
   - Against: two copies of the cause table could drift. `check_err_encoding` compares them on
     every cause each time the recorder runs, and fails the run on any difference.
4. **The bench and the recorder are their own workspaces.** Three ways were weighed to keep
   them out of `cargo clippy --workspace --all-targets` and `cargo xtask fast`.
   - Chosen, out of the workspace (`exclude`, each its own `[workspace]` and lockfile). For:
     no cargo command on the workspace can reach the pin, `--all-features` included, and no
     build needs the checkout. Against: about 80 lines of copied lints and profile in each
     manifest (the lints checked equal by `cargo xtask lint`; the profile is not checked); two
     more lockfiles, which can resolve a shared external crate to another version than the
     root's (seeded equal; `cargo update` in the root does not move them); their own
     `target/` directories; fmt runs as plain `rustfmt`, since `cargo fmt` loads the
     dependency graph; and the pin-side code is now type-checked only by CI's
     `bench-compile` job and on request, so a library change that breaks a bench or the
     recorder surfaces after the push, not in the gate (before QK14 the gate's lint covered
     the recorder).
   - An optional `pin` feature on both crates. Built first, and it kept the pin out of the
     compile (`clippy --workspace` 1 m 00 s to 20.5 s cold, zero solidcore crates). Against,
     and why it was replaced: cargo loads every member's path-dependency manifests, optional
     ones included, so every workspace build still fails without the checkout (shown on a
     two-crate workspace: `failed to read .../Cargo.toml`); `--all-features` would compile
     the pin; every pinned target needs `required-features`.
   - An xtask exclude (`--workspace --exclude ...`). Against: a plain `cargo clippy
     --workspace`, which CI's lint job runs, still compiles the pin, and the checkout is still
     needed. Rejected.
   - Adversarial check: a nested workspace for both (`crates/Cargo.toml`) would share one
     lockfile, but every other crate under `crates/` would find it as its root. A runtime
     check of the record against the pin is in the recorder already
     (`check_err_encoding`), so the gate loses no check of the pin's answers, only of the
     recorder's and the bench's code.

**Checks.** fmt; clippy `-D warnings` on the workspace and on both own-workspace crates (by
manifest, with the pin); `cargo xtask lint` with and without the checkout; the recorder
(`--all`) rerun on the merged tree, which changed only each record's driver hash and wrote
`t_ssi_coaxial_pin.txt`; scx-pin-record nextest 15/15; scx-difftest nextest 572 passed, 1 skipped (152 s), with the re-recorded records.

**Flags.**
- `odes.rs` (QK12b's) has a one-line change: its `include!` now names the derived copy.
- QK12b's t_ode and t_bern docs still say the build script reads the pin's source; they are
  QK12b's files and were left as they are.
- The difftest still reads the pin's case files at run time, so CI's difftest job keeps the
  pin checkout. Only the build is free of it.
- The recorder's and the bench's code is not type-checked by the gate any more (decision 4).

## QK17 as built (12-02)

**Goal.** A fresh clone of the scx repository, with no solidcore checkout anywhere, builds and
passes every test of the main workspace. QK14 removed the build-time dependency; what was left
were the tests' run-time reads of the pin's input files.

**Every reach found** (grep of `sc-wt`, `scx-pin`, `kernel_cases`, `include_str`/`include_bytes`,
`build.rs`, xtask, `.github`):
- `t_booleans.rs` (`corpus()`), `t_fillets.rs` (`corpus()`), `t_p21.rs` (`fixtures()`): real
  run-time reads in the main workspace. Now read the copy.
- `t_slice7.rs` (the `.smb` files): inside `pin_call!`, which runs only in the recorder, but its
  text is the record's key. The path is now a helper call, so the key changed and the one
  record was re-recorded.
- `xtask`: `pin`, `bodydiff`, `cov` and `movecheck` are pin tools and stay. `headers`
  compares the derivation records with the pin only when the checkout exists. `fast` and `lint`
  never call `pin()` (only `headers`, which skips cleanly without the pin), so they need no change.
- CI: the pin action served the lint job (derivation compare) and the difftest job (case files).
  Both dropped it. `bench-compile` keeps it (the bench crate and the recorder link the pin) and
  now also runs `cargo xtask headers` (the derivation compare moved there) and
  `cargo xtask sync-pin-cases --check`. Jobs with the pin action after QK17: bench-compile only.
- Outside the main workspace (own workspaces, they link the pin): `scx-pin-record`'s `build.rs`,
  `tests/open_corpus.rs`, `tests/tree.rs`, `examples/open_count.rs`, `examples/heal_count.rs`
  (these read the whole `kernel_cases`, not the copied subset), and `scx-bench`'s `build.rs`,
  `Cargo.toml` and `examples/step7_work.rs`. Unchanged.
- No other `include_str!`/`include_bytes!` reaches the pin.

**What was copied** (first at the pin 03e16c9ee7: 25,860,074 bytes, 1,237 files; re-synced 12-02 at the moved pin 0cd414fdb7: 25,987,941 bytes, 1,253 files, with `sync-pin-cases --pin <dir>`; the whole 38 MB `kernel_cases` is not copied).
Only what a test reads: the case files holding a `boolean` or `union_all` call (read by
`t_booleans`, which walks all 19 areas) or, directly in `fillets/`, a blend call (`t_fillets`),
and the `.bodies.json.gz` each names; no renders, manifest or READMEs. Per area, bytes: threads
8.65M, ladder 7.63M, booleans 4.10M, fillets 3.38M, sweeps 1.05M, crashes 0.43M, the
other eight 0.25M together. Also the 5 STEP fixtures `t_p21` reads (Discord-origin file left
out, 0.23 MB) and the 2 `.smb` bodies of the recorder's `t_slice7` call (0.17 MB). Layout under
`crates/scx-difftest/tests/data/pin-cases/`: `kernel_cases/<area>/...` (the pin's relative
paths), `step-fixtures/`, `ops-data/`, and `NOTICE`.

**Licence.** The files are solidcore kernel test data. solidcore/LICENSE is Apache-2.0 and the
repository root offers MIT OR Apache-2.0; LICENSE-BRAND names only the look crate, the icons
and the branding assets, and no directory of the copy has a licence of its own. `NOTICE` names
the source, the pin commit and the licence. Provenance: none of the copied case files is named
`issue_*`; the one group the owner may want out is `kernel_cases/ladder/` (82 cases from the
SolidCraft rig's generated ladder), kept in its own directory and named in the `NOTICE` for
one-step removal (delete it and take "ladder" out of `AREAS` in `t_booleans.rs`).

**One shared place.** `tests/diff/pin_cases.rs` (`dir`, `kernel_cases`, `step_fixtures`,
`ops_data`) is the only path to the data. The difftest and the recorder (which builds the same
`tests/diff/main.rs`) read the same copy, so a record and its inputs cannot differ. A pin move
changes this directory (and `PIN` in `build.rs` and xtask), nothing else.

**Pin-move step: `cargo xtask sync-pin-cases [--check]` (chosen) against a recorder example.**
For: it needs no solidcore build (the recorder compiles the whole pin), xtask already has the
pin checks (`pin_rev`) and a JSON reader, and CI can run `--check` cheaply. Against: xtask gains
the knowledge of which cases the tests use (a copy of the tests' rules: `boolean`/`union_all`
anywhere, blend calls in `fillets/` top level); a test that starts reading more would need this
list widened, and `--check` plus the tests failing on a missing file catch that.

**Proof.** A fresh clone of the branch in a directory with no `sc-wt` beside it: see the hand-back for the counts.

## QK17b as built (12-02)

**The hang.** `scx_blend::crease::crease` cuts each round's region at its two end vertices
(`end_cut`). When the end face at a vertex is not a plane, `end_cut` answers `NotPlane { face }`,
and the caller read the face "as a plane" and tried again, once per face, guarded by
`Flats::tried(face)`. `Flats::plane` records a face as read only for NURBS faces; for a cylinder
or a cone (here the 5 mm cove and round the edge ends on) it returns `Ok(None)` without
recording it, so `tried` stayed false and the loop asked again for ever. No budget was
charged in the loop, so neither the budget nor the stop ever fired. Found by a gdb stack
sample and a `perf` profile, both inside `crease`.

**The fix.** After the read, a face still not `tried` was never readable as NURBS; its refusal
stands (`RollWhy::NotPlane`, surfaced as `blend_unrolled NotPlane`, row BL16). No loop is left
there: the retry now happens at most once per NURBS face.

**Result.** Both calls end in under 0.2 s as `unsupported` (typed `NotPlane`), off `HANGS`
(now empty). The pin builds both (volume 14428.0124, the analytic truth): porting its
roll over a cylinder or cone end face is the open row (certification idea: the end cut
for a curved end face is the section of the round with that face's own surface, a trace, not
a plane). `fillets_count.txt` moves exactly those two lines. Checks: scx-blend 332 of 332,
difftest t_fillets and t_booleans pass, fmt and clippy clean. Work added: none (one extra
`tried` test on a path that previously never ended).
