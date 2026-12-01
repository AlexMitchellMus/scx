# 82 - Test loop time: where the time from an edit to a trusted result goes

Written for solidcorex, 2026-11-29 (task XT5). Measured on the branch at `fa8b447e`, after XT3's
profiles (opt 2, line tables only, dependencies at opt 3). Two Linux x86-64 build boxes, 32 and
24 hardware cores, both under heavy load from other builds (load 45 to 95) for every run, so
wall times are noisy and CPU seconds (user + sys) are the steadier number. Each case was run at
least twice and alternated between options. Trust: MEASURED unless marked; ranking JUDGED.

## 1. Summary

| Rank | Change | Saves | Cost and risk | State |
|---|---|---|---|---|
| 1 | Shard the `scx-boolean` algebra laws by case range (XT2's pattern) | gate test wall about 520 s to about 150-200 s (INFERRED; corrected in §7: at best the longest case, 397 s) | one file, test names change | **built** (XT6) |
| 2 | Link with mold when installed, else the default | half the CPU of every relink (wide edit 144 to 69 CPU s); no wall change under load | two small files, falls back by itself | **built** |
| 3 | Gate selection by reverse dependencies; docs-only changes skip tests | 19% of merges skip `scx-boolean` (about 500 s each, 95 s per gate on average); 5% skip all tests | xtask code; a missed edge means a missed failure | proposed |
| 4 | One integration-test binary per crate | CPU of a crate-local edit down about 7x; wall a little | 216 files moved; conflicts with every open branch | later, crate by crate |
| 5 | sccache for default members | none (§4) | - | rejected |
| 6 | Shared target directory | - | stale-build bugs (mtime) | rejected |

Builds through the build-machine scheduler were also surveyed; that part is machine-specific and
kept out of the repository.

## 2. Linker

Rust 1.100 on `x86_64-unknown-linux-gnu` already links with its bundled `rust-lld` (rustc passes
`-fuse-ld=lld` to `cc`), so the choice is lld against mold, not against GNU ld. Linker time was
taken with a wrapper around `cc`, summed over every link of a build.

| Case (links) | Box | lld CPU s (wall) | mold CPU s (wall) |
|---|---|---|---|
| s1: edit `scx-num`, build all default-member tests (247) | 32-core | 144.8, 144.1 (10.0, 10.5) | 70.1, 68.0 (12.1, 10.9) |
| s1 | 24-core, mean of 3 | 97 (20.2) | 48.4 (20) |
| s4: edit `scx-bodyq` src, build its tests (24) | 32-core | 13.3 (0.9) | 4.4 (0.9) |
| s4 | 24-core | 10.0 (1.25) | 3.7 (1.34) |
| s2: edit `scx-brep`, build one dependent crate's tests (5) | both | about 2 s wall either way | |

Variants on the 24-core box, s1: lld limited to one worker 63.6 CPU s (wall 19-21), four workers
88.9 (17-18); mold with one worker 39.3 (18.9). For s4, single-worker lld costs wall (2.6-3.0 s
against 1.25) for little CPU. Mold at its defaults is the best of these.

Mold halves the CPU of a relink, or cuts two thirds for a crate-local one, while the wall time
stays the same on loaded machines. The saving shows up as room for other builds running at the
same time.

**Built.** `.cargo/config.toml` sets the x86-64 Linux linker to `.cargo/link-x86_64-linux.sh`.
The script runs `cc "$@" -fuse-ld=mold` when `ld.mold` is on `PATH` and plain `cc "$@"`
otherwise, so a machine without mold (CI included) links exactly as before. `SCX_LINKER=default`
forces the default. Other targets (wasm32, aarch64, macOS, Windows) are untouched. Checked:
nextest on `scx-num` and `scx-bodyq` (603 passed), the `.comment` section reads `mold 2.40.4`
with mold and `LLD 23.1.5` with `SCX_LINKER=default` or no mold, the `wasm32-wasip1` tests of
`scx-num` pass under wasmtime (242), `wasm32-unknown-unknown` builds.

## 3. Test binaries

The workspace has 216 integration-test files, each its own binary, and 284 test binaries in all
(with difftest and bench). Every edit to a crate relinks each test binary of it and of its
dependents.

Prototype: `scx-bodyq`'s 23 test files moved under `tests/all/main.rs` as `#[path]` modules with
`autotests = false`. The test count stayed at 296 and nextest filters still work
(`binary(all) and test(/^betti::/)`).

| Edit | Separate (24 binaries) | One binary |
|---|---|---|
| bodyq src | 0.86 s wall, 12.7 CPU s (lld) / 4.4 (mold) | 0.71 s wall, 1.0-1.7 CPU s |
| one test file | (one binary) | 0.40 s wall, 0.7 CPU s |
| first build | | 3.4 s wall, 25 CPU s |

Listing is not a cost: `nextest list` over all 284 warm binaries takes 0.45 s. The gain is CPU,
not wall, and it overlaps with mold's. Moving 216 files at once would conflict with every open
branch, so convert a crate when someone is already reworking its tests.

## 4. sccache and target directories

| Build of all default-member tests, 32-core box | Wall s | CPU s | sccache |
|---|---|---|---|
| cold, incremental (default) | 84 | 2106 | 280 of 307 calls refused as incremental; 0 hits |
| cold, `CARGO_INCREMENTAL=0`, first worktree | 87 | about 1240 | 46 misses |
| same, second worktree | 87 | about 1240 | 15 hits of 48 (paths differ) |
| after an `scx-num` edit, incremental | 10 | 144 | |
| after an `scx-num` edit, `CARGO_INCREMENTAL=0` | 86.5 | 1266 | |

The default members have no third-party dependencies, so there is little for sccache to share,
and test executables are never cacheable. Turning incremental off to let sccache work costs
76 s on every edit. Keep sccache for the pin build of the difftest, where it does hit. A shared
target directory would save the 84 s cold build per worktree, but was already rejected for
stale-build bugs from mtime freshness checks across worktrees.

The default members also have no proc macros and no build scripts (only difftest and bench do).
Duplicate dependency versions (`syn` 2 and 3, `derive_more`, `serde`) come only from bench and
difftest dev-dependencies (criterion, gungraun) and are not on the edit loop.

## 5. The gate

`cargo xtask fast` from a fresh worktree on the 24-core box, under load: 677 s wall, 4993 CPU s.

| Stage | Wall s | Note |
|---|---|---|
| lint | 115 | clippy: default members 8, difftest 64 (cold pin check), bench 40; warm lint 14 |
| build test binaries | 38 | |
| nextest, 3601 tests in 249 binaries | 517 | equals the longest single test |
| doctests | about 7 | |

Test time totals 3415 s, and `scx-boolean` is 2368 s of it (69%). 3404 tests take under a
second each (182 s together). The wall time is set by the slowest few tests, all algebra laws:

| Test (`scx-boolean`, `algebra`) | s |
|---|---|
| `partition_and_inclusion_exclusion_in_volume` | 516 |
| `associativity_of_intersection` | 373 |
| `distributivity` | 241 |
| `de_morgan` | 197 |
| `rigid_motion` | 192 |
| `commutativity_of_intersection` | 186 |
| `commutativity_of_union`, `associativity_of_union` | 144, 143 |
| `determinism` | 88 |
| (`mass` `enclosure_widths_fall_to_the_floor`) | 72 |

Each law sweeps a list of cases (`cases_<law>()`), so it splits by case range the way XT2 split
the slow tests: `<law>_part_k` tests each sweep a slice. With slices under 60 s the longest test
falls from 516 s to about a minute, and the gate's test stage to about 150-200 s on an idle
pool (INFERRED: same CPU, shorter critical path). Speeding up classification, the cost inside
these sweeps, is separate work.

**Selection.** Over the 243 merges to main since 11-27, files changed per merge mapped to crates
and their reverse dependencies: 56 were workspace-wide (root files, xtask, CI), 11 changed only
docs. The selected set had median 29 of 31 crates (mean 22.1). 45 merges (19%) would not have run
`scx-boolean`, saving about 500 s each, 95 s per gate on average; the 11 docs-only merges (5%)
could skip tests. Caching results by a hash of the inputs saves the same, measured against the
last passing tree. Both need the dependency map to be right, and get most of their value only
after the algebra laws are sharded (otherwise every non-skipped gate still waits 516 s).

## 6. Not changed

Profiles (codegen units, debug info, opt levels) were set by XT3 and are left alone.
`split-debuginfo` has no effect with line tables only on Linux; not measured further.

## 7. XT6 as built (11-30)

Item 1 is built as strided parts (`docs/02-testing.md` 8.4), with the case set and verdicts
unchanged. Before and after, the same two distributivity cases fail on the base (`torus/sphere/turned`
`Defect(Build)` and `sphere/cyl/cone` `Defect(LooseSection)`), so they are not from this change; main has since listed both in `KNOWN` (`nurbsreach`, BO23c).

The estimate in §5 was wrong. Its 2368 s of `scx-boolean` test time summed wall times of tests
that each run eight threads. Measured alone on the 32-core box, the algebra binary takes 14,714
user CPU s (wall 1013 s), and its cases take about 11,300 s on their own threads. A case is
the unit of work, and 67 of 1,171 cases exceed 60 s, the longest 397 s. With parts, the binary's
wall is 566 s at the same CPU (14,232 s) and the longest test 526 s against 1013 s. A gate stage
below about 400 s needs cheaper cases, not more splitting.


## 8. FIX-main (11-30)

The gates from gate-16 on tested a stale tree, so four failures reached main unnoticed. Gate-28
on e5344a39 listed three tier-1 failures, and the CI-sampled algebra part 8 was the fourth. Each
was bisected over first-parent merges since 1a778027 and fixed in its own commit.

| Test | Cause (merge) | Fix |
|---|---|---|
| scx-repair `an_empty_piece_is_cut` | 5c094263 (CF2c) | code, scx-check radial |
| scx-repair `a_piece_wider_than_its_edge_reach_is_no_item` | 5c094263 (CF2c) | code, scx-check radial |
| scx-hlr `a_rational_cylinder_is_recognised_and_trimmed_by_its_nurbs_rims` | 3edb33ec (pf-proc) | code, scx-hlr trim |
| scx-boolean algebra `associativity_of_intersection::part_8` | 1f14cb5d (BO-tilt) | listed as known (`tiltarea`) |

**Radial order at C0 knots (44b696e6).** The CF2c certificate halves the edge's parameter range
until the tangent and the leaving directions are enclosed tightly enough. On a NURBS edge with a
knot of full multiplicity, the derivative jumps at the knot, so a piece straddling it never
narrows: the tangent box covers both spans and the run ends `Undecided(Precision)`. The
certificate now runs per stretch between such knots, so each piece reads one span (the hull
already takes `Above` at a piece's start and `Below` at its end). At each knot it compares the
one-sided jets. A pair whose order flips across a knot, with both sides certified, is reported
as `Swapped` at that knot. The repair edges also had a span of zero speed, the "empty piece".
A piece whose tangent enclosure is shorter than `SMALL` times the edge's mean speed is now excused,
like a tangent piece. For: this is the true structure (each span is smooth), and the cost falls.
Against: the knot check compares sides only. If three or more fins turn in the order inside one
knot, that turn is not seen. Open below.

**Past a domain end is off the face (472e13c3).** HLR `trim` keeps a silhouette piece when its
midpoint inverts onto the face. pf-proc's `within_domain` clips the inversion box to the domain
ends, so a point beyond an end inverts to a foot held on the rim, within `near` of it. On the
rational cylinder a sliver at z = -1e-5 below the rim was kept. A foot on a bounded domain end
whose offset is more tangential than normal (`2·across² < |off|²`) now counts as off the face.
For: a point off the end of a bounded surface is outside the face, and a point near the surface
is still decided by distance. Against: one more normal evaluation when the foot lies on an end.

**tiltarea (0869f3de).** Before BO-tilt, boxC/turned/torus was an `Unsupported(nurbs)` skip. Now
it runs. The two orders of the intersection agree in volume to 2e-10, but in area only to 4.6e-9
relative (28.329411277 against 28.329411145), past `REL` = 1e-9 and both estimates' errors. A
passing result did not regress. The case is newly reached, and one of its orders is slightly off.
Following the coordinator's instruction, the case is in `KNOWN` with the ignored `known_tiltarea`
test, which fails today and must pass once the orders agree. For: 14 branches were held on the
gate. Against: a real disagreement is skipped, not fixed.

**Work counts** (throwaway counters, not committed). Radial enclosures over 828 check runs in
the scx-check, scx-repair and scx-boolean (non-algebra) tests went from 27,044 to 26,978
(-0.2%). The knot markers add two one-sided jets per knot per pair, which is fewer than the
halvings they replace. HLR adds one normal evaluation only when a foot is on a domain end. The
algebra change adds no work.

**Tests.** New unit test `kinks_are_the_knots_of_full_multiplicity_inside`. In nextest, scx-check,
scx-hlr and scx-repair: 299 passed. `associativity_of_intersection::part_8` passes, and
`known_tiltarea` fails as expected when run with `--run-ignored`. Clippy is clean on scx-check,
scx-hlr and scx-boolean with `--all-targets -D warnings`. No test was deleted and no assertion
was weakened. The one case moved to `KNOWN` is listed above.

**Open.** Find which order of boxC/turned/torus is off and make them agree. Add a turns-once
check at a knot for edges with three or more fins. Check the other `uv_box` uses in hlr
`freeform.rs` and `visibility.rs`, which may hold a foot on a rim the same way.

## 9. TILT as built (11-30)

**Outcome: left in `KNOWN`.** The cause is found and measured against closed-form truth. The fix is a change to
the traced curve's form, too deep for this task. No code changed. `known_tiltarea` stays ignored, and the 1e-9
limit is untouched.

**Truth.** Each face of boxC ∩ turned ∩ torus that a boxC plane or the torus bounds has an area
computable to rounding. On a boxC plane parallel to the torus axis, a line along the plane meets the
torus where `(y - 5)^2` lies between `(5 ∓ w)^2 - g` (with `w = sqrt(r^2 - (z - 5)^2)` and `g` the plane's
squared offset from the axis), and it meets each block side where a linear function is 0 or 7. So the
chord length along the line is closed form. On the torus, a circle of constant `v` meets each plane where
`a cos u + b sin u = c`, which is also closed form. The outer integral is double-exponential (tanh-sinh)
quadrature over the pieces between the points where the active bound changes. Those points are found by a
scan and then bisected to rounding. Level-to-level change is at most 2e-14. The check: the two z = 4 faces,
whose boundaries are exact circles and lines, come out 0.0068820521455 and 0.8886752604508, matching the
kernel's areas to all 13 digits. (Plain-Python scripts, kept outside the repo.)

| face | truth | (A∩B)∩C | A∩(B∩C) |
|---|---|---|---|
| boxC x = 3 | 0.9093935947721 | 0.9093935613092 (−3.35e-8) | 0.9093935198839 (−7.49e-8) |
| boxC y = 4 | 2.9024763944704 | 2.9024763411528 (−5.33e-8) | 2.9024762556981 (−1.388e-7) |
| torus (both faces) | 10.9901290792480 | 10.9901290293461 (−4.99e-8) | 10.9901290246344 (−5.46e-8) |
| sum of errors | | −1.367e-7 | −2.684e-7 |

The other six faces have the same area to 13 digits in both orders. The difference between the sums,
1.317e-7, is the whole gap between the orders (28.329411277 against 28.329411145). **(A∩B)∩C is closer to
truth, but neither order is right to the law's own bar:** on these faces alone, (A∩B)∩C is 4.8e-9 relative
below truth. Every face on a traced boundary comes out below truth in both orders.

**Root cause: the field path's chords.** Every traced edge here is a degree-1 NURBS: 2,479 to 19,590 vertices
per edge. The field path places them at column roots (exact intersection points), with spacing set so the
certified chord sag `k h^2 / 8` stays within half the bar. The actual sag is far below that bound, at 1e-8 to 7e-8.
But a chord of a convex arc always lies on its inner side, so the error is one-signed. Each face
bounded by such a curve loses about `(2/3) · sag · length`, and so does the torus face across it. In
(A∩B)∩C, the boxC planes meet the untrimmed torus. In A∩(B∩C), they meet the torus face that turned has
already trimmed, so the net pieces, cells and vertex spacing differ. The two
boxC-plane curves have measured maximum deviations from the torus of 2.4e-8 and 2.8e-8 in the first order
(5,185 and 7,822 vertices), and 6.6e-8 and 6.8e-8 in the second (4,409 and 5,529). The edges both orders share
have the same deviation in both. The volume agrees to 2e-10 because moving an edge inside its two faces changes
the enclosed volume only to second order, while the area changes to first order.

It is not a tangent or near-tangent SSI, and not a trim. The area quadrature is right for the B-rep it is given:
its errors are 1e-11 to 4e-10, and it is exact to 13 digits on the exact faces.

**Options** (For / Against, adversarial check):

- *A. Cubic Hermite branches on the field path (proposed).* Keep the vertices and build each branch as a C1
  cubic, as the march path already does (73 §4.7): tangent `n_A × n_B` at each vertex, double inner knots,
  and pcurve velocities through each surface's Jacobian. For: at today's spacing, the deviation drops to about
  `kappa^3 h^4 / 384`, about 1e-16. Areas then match truth to rounding in either order, and the field path
  and the march path give one form. The certificate stays honest, with no new enclosure, by the triangle
  inequality: the chord's certified bound plus the exact `max |H - chord|` of each span's cubic, which is
  about the actual sag, 1e-8. A tighter alternative: the order-2 Peano constant of cubic Hermite is
  1/16 (computed here; a chord's is 1/8). So in the arc's graph parameter, the cubic lies within half the
  chord's own bound. Against: two normal evaluations per vertex, three times the control points, and
  degree-1 fast paths downstream that would need cubic versions or would cost much more: scx-boolean
  `faceface.rs` foot (the `degree() == 1` branch; otherwise `SAMPLES` per span over thousands of spans),
  scx-bodyq `tight.rs` `polyline_max`, and scx-hlr traced curves. It changes every field-path traced curve
  in the suite and in the difftest, so it needs its own task, gate and work counts. Thinning the vertices
  (the large perf gain) needs an order-4 bound and is a further step.
  Adversarial: does a cubic overshoot near a node or pole, where the tangent is poorly defined? There, the
  span falls back to its chord written as a cubic (tangents along the chord, magnitude equal to its
  length), which is exactly today's curve.
- *B. Tighten the bar.* For: a one-line change. Against: sag scales as `h^2`, so cutting the bias 70-fold
  (to get under 1e-9 relative here) costs about 8.5 times the vertices, which are already in the thousands.
  Rejected.
- *C. Make the vertex placement canonical (independent of the extent), so the orders agree.* For: the law
  passes. Against: both orders would still be about 5e-9 relative below truth, and it changes the
  survey's pieces. Truth over agreement. Rejected.
- *D. Count the boundary's sag bound in the area `Estimate`'s error.* For: honest about the model. Against:
  the bound (about 1e-6 per edge) would swamp the 1e-9 test for every traced case, which loosens it in
  effect. Rejected.

Sources: the march path's Hermite branches and certificate (73 §4.7, §24); de Boor, *A Practical Guide to
Splines*, on cubic Hermite interpolation error; Patrikalakis-Maekawa ch. 5 on how traced intersection curves
are represented. The pin's tracer was not needed to find the cause.

**Work counts.** None: no code path changed.

**Tests.** None changed or removed. The case stays in `KNOWN` (cause `tiltarea`), and `known_tiltarea` stays
ignored. The algebra suite and the difftest were not run, since nothing they cover changed.

**Open.** Option A, as its own task: field.rs `branch` (and the rim isocurve runs), plus cubic versions of
the downstream degree-1 fast paths, with before/after counts. Then take `tiltarea` out of `KNOWN`. A truth
test for this body (the closed forms above, in Rust) belongs in that task, as the measure of the fix.

## 10. TR-cubic as built (11-30)

**Outcome: built (option A of §9). `tiltarea` is out of `KNOWN`.** Field-path SSI branches
(`scx-ssi` `general/field.rs` `branch`, which also carries SM6b's `Contact::Tangent` branches and
the rim runs) are cubic B-splines through the same vertices. A span is a cubic Hermite where it can be
certified, and its chord (a triple knot) where it can't. Each order's face areas now match the closed
forms to about 9e-16 relative or better (they were 5e-8 to 1.4e-7 low), and the two orders agree.

**The curve.**
- **Slopes.** A vertex's slopes are Bessel's: the derivatives of the parabola through it and its
  two neighbours on the chord-length parameter (through it and the next two at a free end; across
  the join of a closed branch). In space this gives the unit tangent; in each side's uv it gives the
  pcurve velocity on the same parameter (de Boor ch. IV; Piegl-Tiller §9.3). Each span is scaled by
  `march::span_length`, the march path's Hermite magnitude (73 §4.7). No surface is evaluated. The
  first build took the tangent from the normals' cross product and the uv velocities from `J⁺ t`,
  two surface jets per vertex; that was most of the saddle's cost (perf below) and bought nothing the
  certificate needs.
- **Knots.** Between two cubic spans the vertex is a double knot (C1). Next to a chord it is a triple
  knot. The parameter stays chord-length-like and increasing.
- **The bound.** A cubic Hermite span's distance from its chord is at most
  `3 t (1 - t) max(|e1|, |e2|) <= 0.75 max(|e1|, |e2|)`. Here `e1`, `e2` are the inner controls'
  offsets from the chord's third points: Bernstein form, the `t^3` and `(1-t)^3` terms are on the
  chord. The same bound, in L1, holds for the pcurves.
- **The certificate.** The certificate is the chord certificate as before (vertex errors plus sag)
  plus `dev3`, the largest span's bound. The uv term adds the surface Lipschitz constant times the
  pcurves' bound.
- **When a span stays a chord.** A span is cubic only if:
  - `dev3 <= min(2 (sag + e), bar - (e + sag + 4 round))`;
  - every inner control is inside its side's extent.

  Otherwise it stays a chord. If the whole branch still exceeds the bar, it is rebuilt as all
  chords, which is exactly the former curve and bound.
- **Slivers.** A vertex within 64 ulps of the previous one (scaled by the point's size) is dropped. If
  it is the run's last vertex (a cut), it replaces the one before. Such a span is a few ulps long, and
  its tangent and derivative are rounding over its length: `fitted_pcurves`
  `equal_cylinders_with_offset_axes_meet_quadrature` met one, a 1.8e-15 first span, and its pcurve
  derivative's sign was noise, so the mass integral's step control failed (`Defect(StepControl)`).

**Downstream degree-1 fast paths.** Each keeps its fast path for true degree-1 curves and gains a
cubic-capable one:
- *scx-boolean `faceface.rs` foot.* Spans are now visited nearest-first, by an exact lower bound: the
  control-hull ball about the centroid through the farthest control point, less a rounding margin.
  `nurbs_foot` stops at the first window whose bound passes the best distance found. The answer is
  the same, because no later window can be nearer.
- *scx-bodyq `tight.rs`.* `hull_scan` caps each polynomial span by its control points' top. Spans
  whose cap is within `tol` of the best known value need no search, and only the loose ones are
  searched.
- *scx-mass.* `patch.rs` encloses an `OnChart` pcurve over one knot span through the 3-D curve's
  power form, by the new `scx-curve` `OnChart::jet_through`. On short traced spans the basis form's
  derivative bound is far wider. Its knot test is a binary search (`knot_inside`), not a scan of
  tens of thousands of knots. The first build also gave `enclose.rs` a strip cell per smooth run; it
  was dropped, because with the hull fixes below the base strip is no slower.
- *scx-hlr.* No change is needed. Its degree-1 curves are its own traced silhouettes (`freeform.rs`),
  not SSI branches, and nothing in it switches on an SSI branch's degree. A grep for `degree() == 1`
  also finds scx-make `loft/warp.rs`, which is unrelated.

**Decisions** (proposed rulings):
- *Slopes: Bessel everywhere, no surface jets.*
  - For: the slopes are within `O(h^2)` of the curve's and the span within `O(h^3)` of it. The
    certificate holds for any slopes, because it bounds the stored cubic against its chord. One
    rule serves Transversal and Tangent branches, poles and nodes. The tilt areas came out at
    9e-16 relative or better (the cross-product build gave 7e-12).
  - Against: the true tangent is available and is first order exact at a vertex.
  - Adversarial: a bad Bessel slope (a sharp turn between vertices) only makes `dev3` large, so the
    span falls back to its chord and stays certified. On the saddle, 3.79M spans are cubic and
    1.47M stay chords, where the rule above rejects the cubic.
- *Certificate: the 0.75 Bernstein constant, not an order-4 Hermite error bound.*
  - For: it is exact for the curve as stored, and needs no derivative bounds of the true curve.
  - Against: it is looser than `h^4/384 |f''''|`, so it cannot justify thinning vertices.
  - Adversarial: `dev3` is 1.3e-8 to 8.3e-8 against a bar of 5e-6, so it is never the limit here.
    Thinning is a later step.
- *Cubic versus chord, decided per span.*
  - For: a node, pole, or extent edge degrades only its own span.
  - Against: the knot vector mixes double and triple knots.
  - Adversarial: the mass and bodyq paths split at every knot, and they are tested on both kinds.

**Performance** (11-30 review; one idle host, base `dcad11dc` against the cubic branch). Budget
units are the SSI's own work counter. They are equal on both sides on every test, because the march
is unchanged. Time is in seconds, from throwaway timers.

| test | base wall | cubic wall | base boolean | cubic boolean | ratio (wall) |
|---|---|---|---|---|---|
| traced_mass torus | 19.21 | 20.17 | 0.33 | 0.12 | 1.05 |
| traced_mass sphere | 14.31 | 14.06 | 0.30 | 0.09 | 0.98 |
| traced_mass cone | 3.05 | 2.95 | 0.23 | 0.07 | 0.97 |
| crossed_cylinders traced_neighbours | 5.55 | 5.36 | 0.71 | 0.22 | 0.97 |
| fitted_pcurves offset axes | 5.54 | 5.16 | 0.93 | 0.27 | 0.93 |
| tilt_area | 16.36 | 20.29 | 14.87 | 18.37 | 1.24 |

SSI `intersect` on `local`:
- the saddle a hair off its plane: 1.75 s base against 2.08 s;
- the isolated contact: 0.70 s against 0.82 s.

The first build was 1.3-4x slower. These were the causes:
- *The saddle (2.1 to 4.5 s).* The cost was the fit, not the certificate (`jet_bounds`, 0.03 s)
  and not retries (none). Each of 5.26M vertices evaluated two surface jets for its cross-product
  tangent and uv velocities. The Bessel slopes above removed them. What remains is the cubic
  build's arithmetic and memory, about 12M control points, at about 70 ns a vertex (0.38 s of
  `Cubic::new`). The uv boxes for the certificate are now kept as running corners, not vectors.
- *Every traced Boolean's imprint and build.* The interval hull of a curve over a range, in
  `scx-curve` `hull.rs` and in `scx-nurbs` `NurbsCurve::point_over` and `jet_over`, went one
  span at a time: blossoms or interval derivatives per span. On a 10^4-span traced cubic over a
  whole-curve box, that is 10^4 interval evaluations per call. Now a run of whole spans is bounded
  at once:
  - the points by the control polygon's box (convex hull property);
  - the first derivative by the hodograph's control box, `p (P_{i+1} - P_i) / (u_{i+p+1} - u_{i+1})`
    (Piegl-Tiller §3.3, §2.3).

  Partial end spans stay exact per span. This is a change for every polynomial curve, including the
  base's degree-1 curves, and it is why the Booleans are now faster than base. A rational run, or
  one asking for a second derivative, keeps the per-span path.
- *Mass.* `curve_centred`'s knot scan, a linear pass over every knot per evaluation, is now a binary
  search.

Tilt stays at 1.24x. The evaluation count rose only 7% (1.06M Taylor evaluations against
0.99M), but each costs more: the shells' `volume_sign` evaluates torus patches through Taylor
series (`Ser`), and `Ser`'s product skips exact zero terms. A chord pcurve's series has two nonzero
terms, but a cubic's has four. That is the price of the true curve, and the tilt test is the only
one where most of the time is mass enclosure over long traced curves. The traced Booleans pay
nothing on the fit: the boolean core is about 3x faster than base on every traced test above.

Sources: the march path's Hermite branches (73 §4.7, §24); de Boor, *A Practical Guide to Splines*, chs.
IV and XII; Piegl-Tiller, *The NURBS Book*, §9.3 (local cubic interpolation, Bessel tangents) and §5.2
(knot multiplicity and continuity); Patrikalakis-Maekawa ch. 5 (traced intersection curves); interval
centred and power forms as in Neumaier, *Interval Methods for Systems of Equations*, ch. 2. The pin's
traced curves are degree 1. Its approach was not kept, for the reason in §9: the chord bias.

**Work counts.** Counted with throwaway instrumentation, not committed.
- **Vertices:** unchanged.
- **Control points:** about `2n − 1` against `n`, e.g. 5185 → 10372 and 19590 → 39182 on the
  tiltarea branches.
- **Deviation:** `dev3` is 1.3e-8 to 8.3e-8 against a bar of 5e-6.

Release nextest times, base (dcad11dc) against cubic:

| test | base | cubic |
|---|---|---|
| traced_mass a_post_through_a_torus | 28.7 s | 42.6 s |
| traced_mass sphere | 23.3 s | 29.4 s |
| traced_mass cone | 3.8 s | 16.3 s |
| crossed_cylinders the_traced_neighbours_meet_quadrature | 7.1 s | 23.5 s |
| tilt_area (new) | 25.1 s, fails | 41.1 s, passes |
| ssi local saddle | 2.1 s | 4.5 s |
| ssi an_isolated_contact | 0.88 s | 1.89 s |
| ssi torus_tangent | 0.32 s | 0.68 s |

The SSI march tests are about the same.

In tilt_area, the booleans take 30.3 s against 14.5 s. Nearly all of the added time is scx-mass area
integration over the denser control polygons:
- strip start cells: 3.80 s against 0.28 s;
- columns: 3.47 s against 2.40 s;
- walks: 0.38 s against 0.05 s.

The strip start cells cost about 160k per-run single-span evaluations, at about 23 µs each.

**Tests.**
- *Added:* scx-boolean `tests/tilt_area.rs` `tilt_area_faces_match_closed_form`. The §9 closed forms
  are in Rust: chords along plane lines (torus quartic roots isolated and bisected), arcs on torus
  circles, combinatorial breaks bisected, and tanh-sinh quadrature. Two scan resolutions must agree to
  1e-12, and both orders must match within 1e-9 relative.
- *Removed (on purpose):* `algebra.rs` `known_tiltarea`. It was an ignored test that ran the one KNOWN
  case to show it still failed. The case is now in the sweep and passes, so it is not needed. The
  `KNOWN` entry is removed too.
- *Changed:* `scx-ssi` `general/tests/field.rs` `holds()`. It asserted that every branch is degree 1
  and checked the vertices. It now asserts degree 3 and checks, at every distinct knot and span
  midpoint, that the point is within the bound of both surfaces and that the pcurves are within the
  certificate. This is stronger than before.

**Difftest.** No pin row moved: t_ssi, t_mass, t_curve, t_slice and t_bodies all pass.

**Open.**
- *Mass cost on cubic traced edges.* Ideas: cache each span's power form across a strip's start
  cells, or use one Taylor model across C1 knots.
- *Thinning vertices.* This needs an order-4 bound, and it would repay the cost above.
- *Accuracy limit.* The `tilt_area` test asks `RelAccuracy` 1e-10. Tighter accuracies meet scx-mass
  step-control limits.
- *Unchanged failure.* `march::every_branch_is_on_the_truth_and_covers_it` fails in release only
  (cylinders_perpendicular, 1.18e-6), on base and on this branch alike.

**Fix after the merge (11-30, branch `tr-cubic-fix`).** Two `scx-frames` cope tests failed on main
with `StepControl` in `scx-mass` (`a_coped_tube_loses_the_stock_inside_its_mate`,
`both_ends_coped_or_a_cope_and_a_mitre_are_one_boolean`). The cause was the cubic branch itself
(the run hulls and `patch.rs` were ruled out by reverting each), through `NurbsCurve::jet` and
`derivs`:
- A point's derivative was `Σ N'_i P_i` about the origin. On a traced span 1.3e-3 long, 60 mm from
  the origin, each term is about 1.4e5, so the derivative carried about 1e-11 of rounding noise.
- A chord's noise is the same at every point of its span, so the integration rules agreed. A
  cubic's noise varies from point to point, so the 1e-12 cope volume's step control halved to its
  piece limit on an `OnChart` pcurve.
- Now a polynomial point's derivatives are taken about the span's first control point, per
  coordinate, wherever the points spread less from it than they reach from zero. An interval of
  nonzero width already took them about that point. The basis derivatives sum to zero, so the value
  is unchanged in exact arithmetic, and each term is the points' spread over the gaps.
- The difftest's `curve_nurbs_jet` moved on 4 cases: a degree-2 curve just past a double knot,
  at two knot values, from each side. There the three local points share x = 1, so x' is exactly 0.
  We now give 0 where the pin gives -1.4e-16 and -2.0e-16. These are recorded as a pin defect, whose
  check holds every order to within 4 rounding units of the exact derivative. The 2-of-3206 tangent
  cases that the first version (always the first point) moved match the pin again under the
  per-coordinate rule.
- The point is unchanged bit for bit, and so is a rational curve.

## 11. XT8 as built (11-30)

Task: find the gate's unexpected slow-downs, fix them without changing any answer, and list the
slowest gate tests with their hot spots. Timings were taken one lane at a time; per-case cost is
thread CPU (`/proc/thread-self/schedstat`), profiles with `perf record -g` (dwarf stacks).

**The gate's long difftests are contention, not regressions.** Alone, one lane, `-j1`, `a1bccd09`
against `d3857836`: `poly_from_roots_0` 16.0 to 15.6 s, `_4` 15.0 to 13.0 s,
`nurbs_surface_elevate` 21.3 to 17.3 s, `ssi_section_by_plane` 9.0 to 8.5 s. The gate's 62-78 s per
`poly_from_roots` shard is eight shards and the algebra sharing the box.

**`t_offset_replay::offset_replay`** (new 11-30, not a slow-down) ran its 98 cases one after
another: scx 1.6 s of CPU, the pin 58 s, its largest case (`issue460-rounded-box-r3-shell-in-2-closed`)
25 s. Fixed: the cases run on a worker per core, as `t_fillets` does, and the lines are written in
case order. Alone on one host, back to back: 70.2 s before, 28.0 and 44.6 s after (host load
varied); the floor is the 25 s case. The output is unchanged: the test passes against the recorded
counts with no "changed" line.

**`t_fillets::fillets_corpus_progress`** (new 11-30) is faster than when it landed, not slower: the
scx side was 1,737 CPU s at `37d8a85f` and is 497 s now. Its wall is one case,
`14283-chamfer-tangent-bore-edges#3`, 75 s for an `unsupported` answer (234 s at `37d8a85f`). The time
is all in `scx-blend`'s trace march (`plan` to `trace::run`, `march`, `knot_at`), inside
`scx-surface`'s `blend/net.rs` `system_series` and `rail.rs` `rail_span` (Taylor series and interval
products). That crate is being edited (BL39, BL40b), so it is reported there, not changed.

**The algebra laws.** Per case, old `a1bccd09` against new `d3857836`: of 1,155 common cases,
CPU went 7,014 to 25,702 s, almost all in pairs with a torus, sphere or cone. Thread CPU swings
about 2x with host load (`volume-relations sphere/cone` measured 53-227 s on the same and nearby
commits), so only growth far past that is attributed:

- `rigid-motion difference torus/boxA` went 0.03 to 150-205 s with the same verdict
  (`skip:ssi_pair`). Bisected over 123 first-parent merges to `20fb0cac` (mr1f). Split by sub-change:
  reverting the `faceface` branch-point change leaves 140 s and dropping the gradient hull 211 s;
  working the pair in place (no `Local` move) gives 0.026 s. So mr1f's local frame lets a moved
  torus pair certify where it was refused at once before; the case then builds the earlier
  operations and checks their volumes before a later operation is refused as before. The profile:
  `scx-mass` `enclose` 70% (`Engine::series_part`, `patch::eval`, `Torus::eval` over Taylor series,
  `Arcs::cos_sin_at`), `widening_tiny` 6% self. The same holds for `difference boxA/torus` (0 to
  223 s) and `intersection boxA/torus` (0.1 to 218 s). The answer is reached further but the verdict
  is unchanged, so the added work is spent on a case that still skips. Reported to the SSI owners
  (MR1v), not changed here.
- `absorption-union turned/torus` (13 to 28-115 s, now `skip:nurbs`) spends its time in the same
  `scx-mass` torus enclosure (`tseries` mul and div 30% self).
- The rest of the growth is cases that newly pass (old `skip:mass_unsupported` or `skip:ssi_pair`, now
  `pass`), which is an accepted reason. The gate's test stage went from 516 s (§5) to 350 s.

**The slowest ten gate tests** (the gate at `8d759810`, under load), with the per-case hot spot:

| Test | Gate s | Hot spot |
|---|---|---|
| algebra `de_morgan_in_a_box::part_2` | 350 | `de-morgan sphere/torus` 657 CPU s, `turned/torus` 601; `scx-mass` torus enclosure |
| algebra `partition...::part_7` | 272 | torus and sphere pairs; mass enclosure |
| algebra `commutativity_of_intersection::part_2` | 265 | `turned/torus` 462 CPU s (now passes) |
| algebra `associativity_of_union::part_1`, `part_0` | 255, 247 | `sphere/turned/torus` 452, `cyl/sphere/torus` 428 |
| algebra `commutativity_of_union::part_3` | 187 | torus pairs |
| algebra `associativity_of_union::part_2` | 174 | `cyl/sphere/cone` 378 |
| algebra `rigid_motion::part_1` | 148 | `difference torus/boxA` 205 CPU s (mr1f local frame, above) |
| `scx-blend` `hole_rim` round | 133 | the blend trace march |
| `scx-boolean` `tilt_area_faces_match_closed_form` | 117 | traced Boolean plus mass |
| `t_fillets::fillets_corpus_progress` | 114 | `14283...#3` 75 s, blend trace march |

Not changed: no test's cases, verdicts or expectations.

### Follow-up rows (11-30)

| ID | Area | Task | From | Model |
|---|---|---|---|---|
| XT9 | mass, ssi | Rigid-motion torus/box algebra cases went 0.03 → ~200 s CPU at mr1f (20fb0cac) and still end `skip:ssi_pair`; the cause is its Local frame move, and ~70% of the time is scx-mass `enclose` on the torus (`Torus::eval` over tseries, `cos_sin_at`). The same enclosure dominates de_morgan part_2 (sphere/torus, 657 CPU s). Make the torus enclosure fast and exact (closed-form bounds), or refuse earlier where the later step refuses anyway; no answer may change for the worse | XT8 | Opus |
| XT10 | blend | t_fillets wall time is one case, 14283-chamfer-tangent-bore-edges#3: 75 s to answer unsupported, in the trace march (plan → trace::run → march → knot_at; blend/net.rs system_series, rail.rs rail_span). Refuse it early by a named cause or bound the march | XT8 | Opus |
| XT11 | difftest | Per-cause scoreboard: one script over every corpus `*_count.txt` that groups non-built outcomes (unsupported and named refusals) by cause, and for each cause says how many calls the pin builds (a gap) versus also fails (parity). Output a sorted table so the largest pin gaps lead the queue. Read-only over blessed files, no kernel change. | — | Sonnet |
| XT11b | difftest | t_booleans and t_fillets print the pin's category after scx's outcome, and fillets prints the cause (`Land::why()`) instead of `-`, in each count line; re-bless both; XT11's scoreboard then splits their 242 not-built calls into gaps and parity. No kernel change. | XT11 | Sonnet |

## 12. XT10 as built (11-30)

Task (§11 follow-up row `XT10`): `t_fillets`' wall was one case, `14283-chamfer-tangent-bore-edges#3`,
answering `unsupported` after a long trace march.

**The cause.** The case chamfers the two edges where a cylindrical bore meets a revolved cut, and each
edge ends where the two faces touch tangentially (the faces' directions into each other read
`|b·n| ≈ 4e-16` at `t = 87.13`, the edge's far end). Marching from the edge's middle toward that end,
the step was the contraction rule every time (`CONTRACTION / rate`). The knot's rate grew as the
inverse fourth power of the faces' angle off tangency: `rate · (1 + n0·n1)^2` held at 11.1-13.0 while
the rate went from 356 to 2,799 (and `1 + n0·n1` from 0.18 to 0.068). The march took 65,536 spans,
about 0.84 ms each (55 s alone), and covered t = 43.6 to 52.5 of the 43.6 to 92.0 leg. Then it stopped
with `trace_stalled`. With `h ≤ c·θ^4` and θ falling linearly toward the end, the spans `∫ dt / θ^4`
diverge, so no span cap or step rule reaches a tangent end. The cause is the singular system, not the
budget, and no faster rate bound (BL37's work) changes that: any power θ^-k with k ≥ 1 still
diverges.

**The fix: refusal by a named cause.** `trace::run`, on the marched path (after the closed forms
decline), reads the edge at both ends (`chain::read`). Where each face's direction into the edge lies
in the other's tangent plane (`|b1·n0|, |b0·n1| ≤ 1e-9`) and the faces run on into each other
(`b0·b1 ≤ 0`), the trace stops with `TraceError::TangentEnd { edge, t }` (`trace_tangent_end`,
`ErrorKind::Unsupported`). This is the first-order test `decide_sides` uses for `Smooth`, taken at
the end instead of the middle. A reading that fails at the end (no foot) is not taken as tangent, so
the march decides as before. Neither `rail.rs` nor the plan is touched, and the march loop is
unchanged.

Decision (proposed ruling). Refuse up front versus bound the march by Budget:
- For refusal: the condition is exact and cheap. The corpora's tangent ends read ≤ 4.2e-16 and the
  nearest other end 0.27, so 1e-9 has margin on both sides. It names the real cause. It also catches
  the legs that died some other way on the same singularity: eight more cases change from
  `trace_rail` to `trace_tangent_end`.
- For the Budget charge: charging spans to Budget would leave the answer `failed` (`Exhausted`),
  which ranks below `unsupported`, so it would make the answer worse.
- Against refusal: a leg whose rails leave their faces well before a tangent end would have been
  marched and might have built. None exists in either corpus (every built case is unchanged, below),
  and with the rate at θ^-4 even such a leg would march very long.
- Adversarial check: the pin builds this case (truth met) by running the chamfer out where the faces
  turn tangent. The better answer is that run-out, not a faster refusal. It is listed as Open
  (`BL52`).

**Outcomes.** `t_fillets`: the full outcome tables before and after differ in nine rows, all
`unsupported` both times, with the name changed only: `14283...#3` from `trace_stalled`, and from
`trace_rail` `16654-fillet-equal-tube-tee-pinched-at-the-sides-r2#12`,
`16654-fillet-tube-joint-through-its-cylinders-own-splits-r4#20`, `cov-junction-tee-equal-round#3`,
`cov-junction-y-junction-120-round#3`, `report-fillet-edge-tangent-at-one-end-into-cylinder#3`,
`report-peg-front-round-r1-5-then-concave-round-r3#3` and
`report-peg-front-round-then-concave-round-r2#3`. Every built row keeps its volume and work exactly.
`t_blend_replay`: no change. `fillets_count.txt` records categories only, so it needs no re-bless.

**Times** (one host, light lane, `e2bcba31` against this branch):

| Measure | Before | After |
|---|---|---|
| `14283...#3` scx, alone | 54.8 s | < 0.1 s |
| same, inside the full run | 63.9 s | < 0.1 s |
| the eight `trace_rail` → `trace_tangent_end` cases, sum inside the full run | 16.5 s | 0.3 s |
| `t_fillets` wall, alone | 70.1 s | 41.8 s |
| `t_fillets` wall, back to back (base then new) | 65.7 s | 44.7 s |
| `t_fillets` sum of scx per-case wall | 336 s | 210 s |
| `t_blend_replay` wall, alone | 0.56 s | 0.55 s |

`t_fillets`' wall is now set by built cases (`cov-fillet-exact-oblique-plane-cone-rim-r1-5#3` 21 s,
`cov-fillet-exact-cone-cylinder-sharing-a-ball-r1#3` 20 s, `cov-fillet-section-curvature-boss-root-r2#3`
20 s, all under the full run's contention). No unsupported or refused case is among the slowest ten.

**Added work** (side-channel timers, not committed): two edge readings per marched trace. In
`t_fillets` there were 797 checks costing 1.77 ms in all (at most 54 µs each) and 2,571 budget units.
In `t_blend_replay` there were 540 checks, 0.14 ms and 1,080 units. Built cases' recorded work (`w=`)
is unchanged in every row.

**Tests.** No test was added in `scx-blend`: building a body with a tangent edge end there needs a
Boolean of touching surfaces, which is outside this fix. The nine corpus rows above are the evidence,
and the count file keeps them `unsupported`. No test was removed or weakened.

**Checks.** fmt; clippy `-p scx-blend --all-targets -D warnings`; nextest `-p scx-blend`;
`xtask lint`; difftest `t_fillets` and `t_blend_replay` pass (no re-bless).

**Open.** `BL52`: build the run-out of a round or chamfer whose edge ends where its faces turn tangent
(the pin builds `14283...#3` to truth). The march would stop at a certified angle off tangency and
close the end with the faces' common tangent plane. This needs its own row, its own truth tests, and
a design that is not a march through the singularity.

## 13. XT9 as built (11-30)

**Cause.** The time in the far rigid-motion torus/box cases was not `Torus::eval` as such but how loose
the box jets of traced curves were. The volume enclosure (`scx-mass` `enclose`) takes a curve's jet over a
box of parameter from the interval evaluator. On a traced edge (a non-rational cubic with 8 to 18 knots
inside a cell), and on its NURBS pcurve or chart curve, that jet's first derivative was many times its
true variation, for example `x'` in `[-4.6, 2.7]` where the control hull gives a few tenths. Every strip
cell over such an edge took the coarse Lipschitz bound `|D| <= |D(tm)| + d1 |t - tm|`. There `d1` came
to 16 to 84, while the true `|D'|` is about 1e-9, so the bound shrank only linearly as cells split.
Strips were 33 of the total width of 36 in each sign run. The truth was about 1e-9 per cell (sampled gap
2.6e-10 to 5.7e-10).

**Fix.** Box jets of NURBS curves are now met with the control hulls of each order, which are
certified and never wider. This covers the 3-D edge and a chart's curve (`Curve::enclose_derivs_over`,
already used by the blend march) and NURBS pcurves (new `Curve2::enclose_derivs_over`, its 2-D twin).
Only `scx-mass` `patch` (`take2`, `take3`) changes how it reads them. Each order's hull is the same
whatever the jet order, so the memo's lower-order coefficients stay bit-for-bit truncations; its
existing test still passes.

Sources: Piegl and Tiller, *The NURBS Book* §3.3 (the derivative of a B-spline is a B-spline on its
hodograph control points, so the convex hull property bounds every order); Makino and Berz on Taylor
models (enclosures from the range bound of the highest term); and this crate's own `hull`, TR-cubic §10.
The pin's `boundary_properties` is an estimate, not an enclosure, so it has no counterpart here.

**Rejected.** I also tried reading a rational span about one of its own control points (a centring
of the rational quotient). It made no difference, because these edges are polynomial, so it was dropped.

**Work counts** (a 20-core build host, one light slot, alone, before and after back to back; the timers were
throwaway and none are committed):

| Measure | Before (1bdbef31) | After |
|---|---|---|
| `difference torus/boxA`, case wall time | 114-130 s | 81-97 s |
| the same, sign runs in the far op (4 per op) | 52-57k cells, 10-23 s each | 20.6-24.7k cells, 5.8-8.0 s each |
| the same, certified runs in `contract` (4) | 78-82k cells, 13-15 s each | 21.5-25.3k cells, 8.6-10.4 s each |
| the same, strip share of the sign-run width | 33 of 36 | 0.004 of 36 |
| algebra `rigid_motion::part_1` | 90.6 s | 70.0 s |
| algebra `partition...::part_7` | 117.4 s | 82.2 s |
| algebra `associativity_of_union::part_1` | 134.0 s | 89.2 s |
| algebra `associativity_of_union::part_0` | 120.1 s | 110.4 s |
| algebra `associativity_of_union::part_2` | 84.0 s | 55.1 s |
| algebra `commutativity_of_union::part_3` | 72.5 s | 67.9 s |
| algebra `de_morgan_in_a_box::part_2` | 0.19 s | 0.19 s |
| algebra `commutativity_of_intersection::part_2` | 0.13 s | 0.12 s |
| `scx-mass` lib tests (small bodies), 34 tests | 0.11 s | 0.11 s |

- **Verdicts.** Every part has the same verdicts: asserted, unsupported (with the same reasons) and
  failed counts are identical.
- **Certified enclosures.** These stay certified. The far torus shell's volume interval moves from
  `[-20.18, -16.15]` to `[-20.25, -16.20]`: a different cell split, the same width class.
- **Added work on non-NURBS curves:** none (one comparison).
- **Added work on NURBS curves:** one hull walk over the spans a box meets. That is under 1% of a cell
  and was lost in noise on the small-body tests.
- **Already fast at the seed.** de_morgan part_2 (350 s in §11) and commutativity_of_intersection
  part_2 were already fast at the seed: their torus cases are decided earlier on main since 8d759810.
- The blend rows of the slowest ten (hole_rim, tilt_area, t_fillets) do not use this path, so they were
  not re-timed.
- The full gate test stage was not run, because there was no quiet slot.

**Who asks.** The far op's keep-sign (`volume_sign` through `sign_memo`) runs four sign enclosures, and
`scx_check::contract` (`outward`) runs four certified ones.
- Each is bounded by `CELL_BUDGET` (131072 cells) and charged to `Budget` per cell.
- Nothing is unbounded or uncharged, and nothing was changed there.
- The same shells are recomputed between the op and the contract, but at different stopping rules
  (sign against 4x certified width). A per-face cache would share only the setup, about 2 s of the
  8 to 10 s of each run.

**Refusing earlier.** In these cases the plain op refuses at once (0.007 s, `ssi_pair`). The far op
succeeds and its contract passes, and the case skips because of the plain op. Refusing the far op
earlier would drop a check that passes, so there is no earlier refusal that is honest. The test still
builds both bodies.

**Decision (proposed ruling).** Meet box jets with control hulls rather than split strip cells at
every knot.
- For: certified, never wider, local to `patch`, no new knobs, and it also tightens span cells.
- Against: one hull walk per box jet on NURBS curves.
- Adversarial check: a hull over a box that crosses knots of lower continuity still holds every order
  up to the degree, because the hodograph is taken span by span. Past the degree, `derivatives`
  returns none and the evaluator's value is kept. The new truth test samples a traced pcurve of
  40 spans over boxes across many knots.

**Tests.** Added `scx-curve` `curve::tests::a_traced_pcurve_box_jet_meets_the_hulls`. It holds every
sampled point and derivative, is never wider than `jet_over` at any order, stays the same at each order
whatever `K`, and is at least 2x narrower in the first derivative over wide boxes. No test was changed
or removed.

**Checks** (after merging main): fmt clean; `clippy -p scx-curve -p scx-mass --all-targets -D warnings`
clean; `xtask lint` clean; nextest `scx-curve` and `scx-mass`, all passed (238 in scx-mass); difftest
`t_mass t_curve t_pcurve t_booleans`, 30 passed. scx-num, scx-algo and scx-nurbs are untouched, so wasm
was not needed.

**Open.**
- Span cells now carry the whole width: 13-17k cells with a sum of 36, the widest 0.048 at `dt` from
  8e-4 to 5e-3, not shrinking with `dt`.
- The likely cause is the order-`n+1` remainder over boxes across the pcurve's knots. Past the degree,
  no hull applies, and the evaluator's interval is kept.
- Splitting span cells at the pcurve's knots, or a remainder in the spline's own degree there, is the
  next step.
- The far case's `volume` and `area` estimates (Kronrod, about 7-8 s each) are a separate path.

## README3 as built (11-30)

`crates/scx-bench/examples/render_svg.rs` now times how long the kernel takes to build each README
scene, and the README captions carry the figure.

- What is timed: only the kernel calls of the modelling ops (`block`, `cylinder`, `revolve`, `boolean`,
  `blend`, `shell`), each wrapped in a small `timed` helper that logs label and duration on a
  thread-local. Edge and face selection, region setup, the contract check, the volume checks,
  tessellation and SVG writing are outside it. The scene total is the sum of its op times.
- Method: one warm-up build (its body is the one checked and drawn), then runs filling about 2 s,
  at least 5 and at most 501, made odd; the total is the median of the per-run sums, and each ops

## README3 as built (11-30)

`crates/scx-bench/examples/render_svg.rs` now times how long the kernel takes to build each README
scene, and the README captions carry the figure.

- What is timed: only the kernel calls of the modelling ops (`block`, `cylinder`, `revolve`, `boolean`,
  `blend`, `shell`), each wrapped in a small `timed` helper that logs label and duration on a
  thread-local. Edge and face selection, region setup, the contract check, the volume checks,
  tessellation and SVG writing are outside it. The scene total is the sum of its op times.
- Method: one warm-up build (its body is the one checked and drawn), then runs filling about 2 s,
  at least 5 and at most 501, made odd; the total is the median of the per-run sums, and each op's
  time is its median over the runs (the op sequence is the same every run, asserted). Release build,
  one thread. The example prints the per-scene table at the end.
- Result (two runs agreed to 1%; desktop-class CPU, nothing else on the lane):

| scene | build | ops | runs | slowest op (median, share) |
|---|---|---|---|---|
| rounded block | 1.36 ms | 2 | 501 | #2 blend 1.33 ms (98%) |
| bracket | 1.18 ms | 13 | 501 | #3 boolean 0.24 ms (20%) |
| tray | 1.51 ms | 3 | 501 | #3 shell 1.16 ms (77%) |
| housing | 3.7 ms | 23 | 501 | #5 blend 0.33 ms (9%) |
| pulley | 517 ms | 14 | 5 | #2 blend 515 ms (100%) |
| enclosure | 520 ms | 22 | 5 | #14 blend 516 ms (99%) |

- Geometry unchanged: the example was rerun into `docs/assets` and `git status` shows the six SVGs
  unmodified, so they are byte-identical to the committed ones.
- Flags (not fixed here): no scene takes over 1 s. Two scenes are one op: the pulley's single
  `blend` (the four chamfers on the revolved web, whose faces are cones and planes) takes 515 ms of
  517 ms, and the enclosure's `blend` #14 (the four foot chamfers on the boss cylinders' cone) 516 ms
  of 520 ms. Both are about 400x the cost of the rounded block's 12-edge blend. The tray's `shell` is
  77% of its scene, and the rounded block's blend 98% (it is one blend plus a block).
- Added work on existing paths: none (timing is outside the kernel; the example takes about 2 s of
  repeated builds per fast scene).
## GT84 as built (11-30)

Main failed three tests whose expectations were stale improvements. No library code changed.

- **Blend, found by probing.** At 5d00e42e (parent of LO14 merge cc2cdef9) both old tests pass; at cc2cdef9 both fail. LO14 (band closures for delete_faces) made `remove` succeed on a closed chain of turns and on a line-and-arc round.
- **Blend, proof before changing the tests.** The removal passes the checker (`Class::Solid` at `Scope::Import`), its volume equals the unrounded body to 1e-9 against a closed form (block 1000; extrusion 4 (50 + 25 pi/4)), and its face count equals the unrounded body's.
- **Ball corner kept.** The ball-corner chain (open, with a sphere) still refuses with Unsupported, so `not_yet` stays for it.
- **Boolean, found by probing.** The cylinder-seam test with the two refusals dropped fails at 49dbe5f0, b5b3b61a (BO30) and 1a8448f2, and passes at f3efef4d (BO29, cone SSI branch certificates). BO29 made the two solid-cylinder cuts build ("turned 0" and "turned 1.5707963267948966").
- **Boolean, proof.** The test's own check is the contract (Radial), one solid, and volume within 1e-8 of pi 50^2 40 less the ball inside radius 50. Both bodies pass it. The two roll's-end-edge refusals remain expected.

**Tests changed** (on purpose; each old expectation was a refusal that no longer happens):
- `scx-blend` `identify`: `the_four_top_rounds_of_a_block_are_one_closed_chain_of_turns` renamed `..._removed_back_to_the_block`; it now proves the removal.
- `scx-blend` `identify`: `a_tangent_line_and_arc_round_is_one_chain_of_two` renamed `..._removed_back_to_the_extrusion`; same.
- `scx-boolean` `ops_cases`: `a_ball_with_its_poles_on_a_cylinders_seam_is_cut` loses two expected refusals ("turned 0 Subtract: ssi_pair", "turned 1.5707963267948966 Subtract: ssi_pair"); the cases are proved by the test's own checks.

**Added work:** none (tests only).

## XT11 as built (11-30)

`python3 xtask/xt11_scoreboard.py [--top N]` reads every blessed `crates/scx-difftest/tests/diff/*_count.txt` (and cross-checks the row count of `sketch_replay_unsupported.txt`) and prints one row per corpus and cause for the calls scx does not build (unsupported, refused where the truth is a build, failed, input, differs, setback, and in the replays the not-replayed classes), split into pin-builds (a gap), pin-fails (parity) and pin-unknown, largest gap first, then a totals line per corpus (calls, built, not-built, the split, and calls with no cause recorded). It is read-only, runs in well under a second, never runs the pin and changes no kernel. Where the pin's outcome lives: `offset_replay_count.txt` records it per call (`pin=`); since XT11b the `booleans` and `fillets` count lines end with (booleans) or carry (fillets) `pin=<category>`, the pin's own landing, and `fillets` carries scx's cause in place of `-`; the five replays (`blend`, `defeature`, `sketch`, `step`, `cadir`) do not run the pin, so only their `refused` and `refused-by-name` rows count as pin-fails (the pin's own test expects the refusal) and every other not-built row reads pin unknown, never a guess. A pin `built` is a gap, `input` is unknown, anything else is parity (a pin `built` that misses a closed form is still counted as a build here). The five replays would need the same field to be resolved. No corpus has a call without a cause now.

## XT11b as built (11-30)

`t_booleans` ends each count line with `pin=<category>` and `t_fillets` writes `key outcome verdict pin=<category> <cause>` (the cause is scx's name for a call it does not build, `-` for a build); both count files are re-blessed and `xtask/xt11_scoreboard.py` reads the new fields. The gate reads only the first words of a line as before, so nothing is looser. No kernel change. Re-blessing on main picked up two booleans calls that had improved since the last bless (`crashes/2357-join-ring-of-90-cylinder-segments#270` failed build to built truth+pin, `ladder/06-threads/023-external-1-2-npt#6` failed classify_point to unsupported ssi_pair).
