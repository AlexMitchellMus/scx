# 83 - Truth, not the pin: what only the difftest checks today

Written for solidcorex, 2026-11-30 (task TV1). Brett's direction: scx must be verified by its own
tests against the truth, not by agreement with solidcore. This note does three things:
- splits research 81's class C ("covered") into C-truth and C-pin;
- lists, crate by crate, the behaviours whose only check is the difftest;
- proposes the truth check that would replace each, as task rows TV2 to TV13, and drafts the rule
  for `docs/02-testing.md` (8.5).

Trust: MEASURED for counts, JUDGED for the families and their checks. The base is `af73d607`.

## 1. C split into C-truth and C-pin (MEASURED)

**Rule.** A C row is **C-pin** when its citation names only `scx-difftest` (a `tests/diff/*.rs`
file, or "difftest ..."). It is **C-truth** when it names an scx test outside the difftest, a truth
suite, a census, or a doc section. A test outside the difftest needs no pin to build. 21 rows cite
both kinds, and those are C-truth. `inventory.tsv`'s class column now holds `C-pin` or `C-truth`
in place of `C`.

A second axis matters as much: whether the citation is a **similarity guess**. These are
mechanical matches marked "nearest scx test; behaviour overlap unverified" (81 §2, rule 3). In
81's spot-check, 2 of 15 mechanical C rows held (81 §6).

| Area (81 §3) | C | C-pin named | C-pin guess | C-truth named | C-truth guess |
|---|---:|---:|---:|---:|---:|
| kernel src | 818 | 57 | 277 | 72 | 412 |
| solidcore-ops | 166 | 0 | 27 | 16 | 123 |
| kernel tests | 134 | 0 | 25 | 15 | 94 |
| app kernel | 107 | 0 | 4 | 14 | 89 |
| STEP | 33 | 0 | 0 | 0 | 33 |
| app smlib | 30 | 0 | 4 | 0 | 26 |
| tess | 23 | 0 | 0 | 0 | 23 |
| ssi crates | 9 | 0 | 5 | 0 | 4 |
| solidcore-record | 4 | 0 | 1 | 0 | 3 |
| **all** | **1324** | **57** | **343** | **117** | **807** |

So **C-pin is 400 rows and C-truth is 924**. The brief's figure of 784 rows citing a difftest
entry does not match the TSV: 421 rows mention a difftest at all, and 21 of those also cite a
test outside it. The likely source of 784 is 81's rule "C when a difftest entry exercises the
pin module", counted before the TP-surface-a and TP-make-a re-sorts.

Only 117 of the 924 C-truth rows (13%) name their counterpart with a verified overlap. The 807
guesses are "probably fine, about 1 in 5 a gap" (81 §4), and sorting them is TV12. At the switch,
C-pin must be empty and the C-truth guesses must be sorted.

## 2. Behaviours checked only against the pin (MEASURED, then JUDGED)

**By function.** The scx `pub fn`s defined in exactly one crate (names of four letters or more,
generic names such as `point`, `split` and `new` left out) that the difftest calls and that no test
outside the difftest names: 87 of 729. Every one is in scx-num (47 of 298) or scx-algo (35 of 119),
plus the testkit (4) and scx-bodyq (1, a harness helper). Crates with generic names (scx-nurbs,
scx-curve, scx-nurbs-surface, scx-p21) escape this count and are judged by family below.

- **scx-num, 47:** `apply_axis`, `are_equal_bounds`, `axis_along_own_axes`, `box_extent_along`,
  `cmax`, `coincidence_reach_3d`, `computed_mask`, `distance_to_plane`, `dot_error`, `fit_aspect`,
  `from_points`, `init_ext`, `is_zero_squared`, `map_to_1d`, `masked`, `max_boundary_dist`,
  `merge_computed`, `mid_poly`, `mirror_simple`, `offset_quad`, `orthonormal_frame`,
  `outward_ulp`, `parallelogram_point`, `perspective_project_point_to_plane`,
  `perspective_project_to_plane`, `plane_offset_square_to`, `poly_range`, `rad_to_deg`,
  `rect_of_aspect`, `rigid_plane_through`, `rotate_project_point_to_plane`,
  `rotate_project_to_plane`, `set_canonical`, `set_to_disp`, `set_to_origin`,
  `set_to_{x,y,z}_axis`, `sv_decompose`, `transform_vector`, `unit_error`, `unit_error_of`,
  `with_rem`, `within_contact_tol`, `z_interval`, `z_length`, `zone_reach_3d`.
- **scx-algo, 35:** the whole `geom` module (no test of its own): `best_fit_{line,plane,point}`,
  `intersect_{two,three}_planes`, `line_closest_point`, `line_line_closest_point`,
  `line_plane_intersect{,_uv}`, `line_point_distance`, `parallelogram_cross_vectors`,
  `point_project_to_plane`, `segment_point_angle_to_perp`, `segment_point_distance`,
  `triangle_area_squared`, `triangle_decomposition`. Also the pbox's `alignment_with`, `axis_map`,
  `point_sized`, `relative_zero`, `tight_pbox_about` and `with_interval`; Krawczyk's `inverse3`,
  `inverse4`, `solve4`, `plus_c_times` and `start_minus_y`; Bernstein's `min_coefficient`,
  `max_coefficient`, `mul_each` and `product_rounding`; the hash table's `init_size` and
  `map_indices_to_voxel_index`; `max3` and `variables`.
- **testkit, 4:** `frame_of`, `is_constructor`, `log2_approx`, `sqrt_floor_at`.

Tests outside the difftest are truth tests by design: they say "no answer is read from the pin".
The ports keep the pin's case and check it against geometry. `xplat_pin.rs` and `fmath_pin.rs`
pin scx's own bits across platforms, not solidcore's. None was found asserting a number copied
from the pin's output.

**Truth already inside the difftest.** The difftest also holds truth oracles that need the pin
only because they live in its crate:
- 27 `TruthDefect` entries: t_extent 14, t_math 6, t_tol 2, t_ode 1, harness 4;
- 110 `PinDefect` entries and 7 `Better` judges;
- the files `pin_truths.rs` and `pin_geom_truths.rs`;
- `t_nurbs_surface_enclose`'s exact partials.

Moving those into native tests is mechanical (TV13).

## 3. Families and their truth checks (JUDGED)

The 400 C-pin rows by the difftest file they cite, grouped into families:

| Family | Difftest files | C-pin rows | scx home | Independent truth check |
|---|---|---:|---|---|
| F1 vectors, frames, transforms, projections | t_vector, t_math, t_rest, pin_defects | 119 | scx-num | Exact rational oracle on dyadic inputs (`i128` or the testkit's rationals). Invariants: a frame is orthonormal, a projection is idempotent and lands on its plane, transform then inverse returns the input, mirroring twice is the identity, rigid maps keep distances. |
| F2 extents | t_extent, pin_extent | 35 | scx-num | Lattice laws (union and intersection associative, commutative, absorbing); containment of every sampled point; distances exact on dyadic boxes; the 14 extent `TruthDefect` oracles moved native. |
| F3 intervals, Taylor models, certified errors | t_interval, t_rest (`unit_error`, `dot_error`, `sv_decompose`) | 27 | scx-num | Enclosure: the exact rational value at seeded points lies inside, and the width is within the documented bound. `outward_ulp` against the IEEE bit layout. SVD: `U S V^T` reconstructs A within its bound, `U` and `V` orthogonal, singular values of matrices built from known ones. |
| F4 tolerances | t_tol | 19 | scx-num | The tolerance table of 01 and 04 as a test: each formula recomputed from its definition; monotone in model size; `within_*` consistent with `*_tol`. |
| F6 geometric utilities | t_gutil | 2 (20 functions) | scx-algo `geom` | Constructed truth: lines and planes through chosen rational points meet at the chosen point; closest points satisfy the orthogonality conditions exactly; a best fit to points exactly on a known plane, line or point returns it; triangle area from the exact cross product. |
| F7 pboxes and point sets | t_pbox, t_pset | 35 | scx-algo | Containment of every input point. A rotated rational cube's tight box is the cube. The basis stays orthonormal. `relative_zero` and `point_sized` from their definitions. |
| F8 solvers | t_kraw, t_solve, t_gsolve | 2 | scx-algo | Systems built from known roots: a Krawczyk box contains the exact root and proves uniqueness. The interval inverse holds the exact rational inverse. Brent and the diagonal solve hit roots chosen by construction. |
| F9 Bernstein arithmetic | t_bern, berns | 6 | scx-algo | An exact rational Bernstein oracle: product, derivative, subdivision and elevation identities, with the range enclosure containing sampled values. |
| F10 hash table, box tree, rng | t_hash, t_btree, t_rng | 3 | scx-algo, scx-num | Brute force: `find_pairs` and `boxes_in_box` equal an O(n²) scan; voxel indices round-trip; the rng against its published reference vectors. |
| F11 polynomial roots | t_algo | 13 | scx-algo | Already covered: `polynomial_truth.rs` (Sturm, 2^-100) and `properties.rs`. Audit, then re-cite as C-truth. |
| F12 ODE | t_ode | 6 | scx-algo | Closed-form ODEs (exponential decay, harmonic oscillator, logistic): the solution is within the certified bound. |
| F13 NURBS curves | t_nurbs | 49 | scx-nurbs | Exact conics as rational NURBS (points exactly on the circle); partition of unity; knot insertion, splitting and degree elevation keep the curve (evaluate before and after in exact rationals); derivatives against exact difference quotients of rational curves. 93 native tests to audit first. |
| F14 conic and line curves | t_curve, t_open_conic, t_curve_query | 40 | scx-curve | Parametric closed forms for point and jet; `point(invert(p)) = p` round trip; distance to a circle `abs(r - |p - c|)`; tangents exact. 90 native tests to audit first. |
| F15 NURBS surfaces | t_nurbs_surface* | 20 | scx-nurbs-surface | Exact rational sphere and torus patches; edits (swap, split, elevate, transform) keep the surface; the enclosure holds the exact partials (the oracle already written for the difftest, moved native); IGES round trip. |
| F16 surfaces, pcurves, SSI, projection | t_surface, t_pcurve, t_ssi, t_ssi_coaxial, t_offset, pin_quadric, pin_project, pin_geom_truths, t_curve_surface | 17 | scx-surface, scx-ssi | Quadric sections in closed form (scx-ssi's `coaxial.rs` and `quadrics.rs` already are); pcurve composition `S(p(t)) = C(t)`; an offset at exact distance. Mostly an audit. |
| F17 whole bodies | t_bodies, t_mass, t_transform, t_slice, t_slice7, t_sheet | 4 | scx-make, scx-mass, scx-boolean | Closed-form volume, area and moments (testkit T9), the algebra suite, contract checks; already native. Audit. |
| F18 Part 21 | t_p21 | 1 | scx-p21 | `parse(write(x)) == x`, the NIST census, the units table; already native. Audit. |
| (2 rows) | main.rs | 2 | scx-num | Folded into F3 (rounding of drift). |

## 4. Task rows (proposed)

Sizes: S is up to about 15 tests or one day of a builder, M up to about 40 tests, L more. Each
task:
- writes truth tests in the scx crate (no pin dependency) for its family;
- re-cites its C-pin rows in `inventory.tsv` as C-truth with the new test named (or G, D or N
  where the sort finds that);
- reports before and after counts of C-pin rows and of the §2 functions with no native test.

| Row | Families | Crate | C-pin rows | §2 functions | Size | Depends |
|---|---|---|---:|---:|---|---|
| TV2 | F1 vectors, frames, transforms, projections | scx-num | 119 | about 25 | M | - |
| TV3 | F2 extents and F7 pboxes, point sets | scx-num, scx-algo | 70 | about 12 | M | - |
| TV4 | F3 intervals, Taylor models, certified errors, SVD | scx-num | 29 | about 10 | M | - |
| TV5 | F4 tolerance table | scx-num | 19 | about 6 | S | - |
| TV6 | F6 geometric utilities (the untested `geom` module) | scx-algo | 2 | 20 | M | - |
| TV7 | F8 solvers and F12 ODE | scx-algo | 8 | 5 | S | - |
| TV8 | F9 Bernstein and F10 hash table, box tree, rng | scx-algo, scx-num | 9 | 6 | S | - |
| TV9 | F13 NURBS curves and F14 conic curves: audit the 183 native tests, then fill | scx-nurbs, scx-curve | 89 | (generic names) | M | - |
| TV10 | F15 NURBS surfaces, enclosure, IGES | scx-nurbs-surface | 20 | (generic names) | S | TV13 (the exact-partials oracle) |
| TV11 | F11, F16, F17, F18: audit and re-cite (mostly already native) | scx-algo, scx-surface, scx-ssi, scx-make, scx-mass, scx-p21 | 35 | - | S | - |
| TV12 | Sort the 807 C-truth guesses with 81 §6's procedure (read both tests) | all | (807 C-truth) | - | L, split by crate with the TP-* tasks | - |
| TV13 | Move the difftest's truth oracles (27 `TruthDefect`, `pin_truths`, `pin_geom_truths`, exact partials) into native tests | scx-num, scx-algo, scx-nurbs-surface | (feeds TV2-TV5, TV10) | - | S | - |

Total: 400 C-pin rows across TV2 to TV11. TV2 to TV8 and TV13 can start now and touch disjoint
files. TV9 and TV11 start with an audit, since most of their behaviour may already be checked
under generic names. TV12 is the large one and goes with each crate's TP task (81 §8).

## 5. The rule (draft for 02 section 8.5)

See `docs/02-testing.md` 8.5. In short:
- the difftest stays a smoke detector until the switch;
- a behaviour counts as verified only when a truth test checks it, and that test builds and runs
  without the pin;
- no inventory row may be C-pin at the switch.

Against the rule: the difftest catches regressions cheaply and broadly (463 entries), and some
pin behaviours have no short truth (the tolerance table is a definition, not a fact). Answer: the
definition becomes the test, recomputed from its documented formula, and the difftest keeps
running beside it until the switch, so nothing is lost meanwhile.

## 6. Open questions

1. Can the 784 in the brief be reproduced? The TSV at `af73d607` gives 421 rows mentioning a
   difftest (§1).
2. Does a PinDefect entry already count as truth? It checks scx against a property on the
   inputs where the pin is wrong, and only there. The draft says no until it moves (TV13).
3. Should `xplat_pin.rs` and `fmath_pin.rs` be renamed? They pin scx's own bits, not the pin's,
   and the name invites the wrong reading.
4. `Ivl` overflow gives a NaN end: `[MAX, MAX] * 3` is `[NaN, inf]`, because `round_down(inf)` is NaN
   (found by TV4, `scx-num/tests/truth_interval_tv4.rs`; already noted "found, not changed" in
   `tests/enclosure.rs`). A NaN end fails every predicate, so nothing is wrongly proved, but the
   honest enclosure is `[MAX, inf]`. A candidate small task, not now; the tests treat a NaN end as
   poison and check the other end. `Ivl::mid` of `[MAX, MAX]` also overflows to inf.

## 7. TV13 built 11-30

The difftest's truth oracles, judged one by one:

- **Moved (22 of 27 `TruthDefect`).** `crates/scx-num/tests/truth_oracles.rs` (18 tests) runs the
  t_extent 14, t_math 6 and t_tol 2 oracles on edge values (NaN, infinities, `±BIG_DOUBLE`, the
  `EFF_ZERO` and zone thresholds and an ulp either side, huge and tiny) and seeded draws, with no
  pin. Each oracle is the closed form `pin_truths.rs` already held (NaN-skipping extremes, the hull
  of the non-NaN values, a bound moved by a distance, the ordered image under a scale, `EFF_ZERO (1
  + m)`, the line-box crossing parameters, a NaN period as period 0). Each runs on every input,
  not only where the pin disagreed; all agree with scx. No number is read from the pin. The six
  max/min cases test `f64::max` and `f64::min` (scx has no function of its own for them): they
  state what every extent routine relies on, nothing more.
- **Kept in the difftest.** The `truth_defect` entries stay in `t_extent`, `t_math` and `t_tol`:
  they carve the pin's disagreeing inputs out of the pin comparison, so removing them would fail
  the smoke test. The oracle code in `pin_truths.rs` is therefore still used there; nothing was
  removed.
- **Left (1 `TruthDefect` family).** The ODE entries (`pin_truths::ode_powf`, every `t_ode` test):
  the truth is the pin's own integrator rebuilt with `fmath::powf`. That needs the pin; the closed
  forms are held by `t_ode`'s `truth_*` tests, to be ported with the ODE rows. The harness's
  remaining count of 4 are definitions, not entries.
- **`pin_geom_truths.rs` (5 tests): left.** They judge the pin's intersectors against the
  testkit's truths and assert known pin defects; they check no scx behaviour. The scx side is
  already native against the same truths: `scx-surface/tests/intersect.rs` (T2) and
  `scx-ssi/tests/plane_sections.rs`, `quadrics.rs`, `coaxial.rs` (T5).
- **Exact partials: already native.** `scx-nurbs-surface/src/enclose/tests.rs` holds every
  enclosure to the exact partials (`over_holds_the_exact_partials`, `piece_is_over_inside_a_span`,
  `regrouped_sums_hold_the_truth_and_lie_inside_the_pin_order`). `pin_defects::enclose_inside`
  keeps only its inside-the-pin half.
- **Inventory.** Of the 400 C-pin rows, 4 cite a moved oracle, all as a similarity guess (low). One
  is re-cited to C-truth (`a_box_across_a_knot_line_is_enclosed_piece_by_piece`, to the exact-partials
  tests above, med). The other three stay C-pin: `unbounded_ends_do_not_expand` (the pin's end
  marker, which scx does not have), `point_just_outside_the_sphere_pole...` and
  `a_scaled_body_is_measured_at_its_own_zone_tolerance` (a heal run) share a name with an oracle, not
  its behaviour. Open: these three need their own truth test (TV2 and TV7's families).

## 8. TV3b built 11-30

TV3's four ignored truth tests are now fixed in scx and run. None of the four functions has a
production caller: the only users are the difftest, the bench (`algo_geom.rs`, with its API
unchanged) and tests. So no caller's behaviour changes.

- **`Extent1d::inversion` of a point interval.**
  - The test is now `denom <= |numer| * EFF_ZERO` (it was `<`).
  - At the interval's own point (`0/0`) it answers no parameter, and the point is contained.
  - Off the point, where `|numer| * EFF_ZERO` underflows to 0, it also answers no parameter where
    upstream gave ±inf.
  - Carve-out: `pin_defects::e1_point_inversion`, for a point interval and a finite value.
- **`Extent2d::inversion`.**
  - Containment is tested first. Then only a coordinate outside by at most `tol` is snapped.
  - With a NaN `tol` nothing is snapped, so the degenerate-side test still refuses a point off it,
    as before and as the pin does.
  - Carve-outs: `e2_point_tol` and `e2_point_map_to_domain`, on the inputs that scx's own
    `is_point_on_boundary && !contains_point` picks. scx's answer must be `PointOutsideExtent`.
- **`PseudoBox::distance_to_point`.**
  - Exact on every basis. On a square basis it uses the coordinate gaps. On a skew basis it is a
    least-squares solve over the flats (faces, edges, vertices) that `p` is outside of: 26 held/free
    patterns, pruned to those holding a face `p` is past, each a 0-, 1- or 2-unknown solve, with
    the least feasible one kept.
  - It is 0 inside and NaN for a point that is not finite.
  - A distance whose square overflows is rescaled by exactly 2^-600. The difftest found that a
    point at `z = -1e300` gave inf.
  - Carve-out: `pb_point_queries` is a `better` rule. The harness gained a two-body `better` arm.
    Containment and classification must equal the pin's. The distance must lie between the
    largest face-plane distance (a lower bound) and a converged projected coordinate descent (an
    upper bound), and agree with the descent to 1e-7 relative.
- **`PointSet::tight_pbox`.**
  - The start box is turned about its third vector by rotating calipers over the convex hull of
    the points projected onto its base (Andrew's monotone chain). The result is kept when its base
    area is smaller.
  - Upstream's five fixed rotations and hull-edge turn are gone.
  - Carve-outs: `ps_set`, `ps_tight_about` and `ps_with_normal`. Where the plane-fit explanation
    does not hold, they hold scx to the truth: the type is the fit's, the centroid the mean, the
    box the hull, and the tight box holds every point, is about the given `z`, and has the least
    base area over every point-pair direction (brute force). `ps_with_normal` now applies where
    scx and the pin disagree (it was the lost-normal predicate only).
- **Tests.**
  - The weak/exact pair for the turned rectangle is merged into one exact test,
    `a_planar_rectangle_turned_in_its_plane_has_the_rectangle_as_its_tight_box`. Removing
    `a_planar_rectangle_turned_in_its_plane_is_held_by_a_tight_box_no_looser_than_the_axes` is on
    purpose: it proved that the box holds the points with a base between the rectangle's and the
    axis box's, and the merged test still asserts all of that before its exact area.
  - Added:
    - `a_tight_box_has_the_least_base_area_of_any_turn_about_its_normal` (planar and scattered sets
      against the brute force)
    - `distance_to_a_skew_box_is_the_nearest_of_its_surface_to_the_grid_spacing` (sandwiched by
      surface samples)
    - `a_distance_past_the_square_root_of_the_largest_float_does_not_overflow`
- **Cost.** Instruction counts by callgrind, per 1000 calls (per set for the tight box):

  | Case | Before | After |
  |---|---|---|
  | `Extent1d::inversion` | 15.0k | 15.0k |
  | `Extent2d::inversion` | 81.8k | 57.9k |
  | distance, square basis | 927k | 189k |
  | distance, skew basis | 928k | 2.10M |
  | tight box, rectangle | 13.9k | 4.4k |
  | tight box, planar 100 | 272k | 54.6k |
  | tight box, planar 10000 | 27.0M | 7.5M |
  | tight box, scattered 100 | 43.5k | 57.1k |
  | tight box, scattered 10000 | 3.5M | 7.5M |

  - The skew distance costs 2.3x: the exact answer needs up to 26 small solves where upstream did
    3 plane intersections.
  - On scattered sets the hull's sort dominates. Upstream's turns ran on a hull it had already
    sorted only for planar sets.
  - No production code calls either function.

Decisions (coordinator to review):

1. **Calipers for every set type, not only planar ones.**
   - For: one rule; the least area is the documented contract; it is exact where upstream's fixed
     turns are not.
   - Against: up to 2x the instructions on large scattered sets.
2. **The exact distance, not a bound.**
   - For: there are no callers whose contract a bound would satisfy; "distance" in the name; the
     truth test can be exact.
   - Against: 2.3x on a skew basis, though the square basis is 5x cheaper through the fast path.
3. **The square-basis fast path.**
   - For: most boxes are square, and its answer is the same closed form.
   - Against: a second path to test, covered by the truth tests on both bases.
