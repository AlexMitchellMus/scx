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
