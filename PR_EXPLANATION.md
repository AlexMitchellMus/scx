# PR Explanation & Maintainer Ingestion Guide: G2/Mixed Fillet Corners, Structured Tessellation & Solver Speedups

- **Base commit:** `ea04dffb` (`Release 0.2.0, scx-cadir-model 0.1.1`)
- **Branch:** `fix/g2-fillet-corners-and-tess` (on `alexMitchellMus/scx`)
- **Note for maintainers:** This note is provided to assist SCX's review-and-ingestion workflow (not intended to be merged verbatim as a root markdown file). The branch decomposes cleanly into **five logically independent topics** that can be evaluated, adapted, or landed separately.

---

## High-Level Summary

Starting from real CAD user models (tilted-tower unions, stepped blocks, unequal-radius and mixed G1+G2 edges, and glossy metallic / draft-angle inspection), this branch addresses five gaps in G2 filleting and tessellation:

1. **Fusion-style `2n`-patch radial star G2 setback corners (`scx-blend`)** — replaces the inner-cap ring with `2n` rational Bézier quads meeting at a single `2n`-valent apex `C` with exact `C2` spoke compatibility, eliminates mixed-convexity recoil/undercut bumps via a bending-weighted non-recoil QP, and extends `Order2Fill::MinimumVariation` to unequal radii, mixed G1+G2 sections, 4+ edge stars, and curved faces.
2. **Zero-setback G2 rolling-ball corners (`scx-blend`)** — 3-patch symmetric degree-`(14, 14)` rational Bézier star on an equilateral triangle chart (`1×r` footprint, zero extra setback) for equal-radius convex and two-pass mixed-convexity 3-edge planar corners, including oblique dihedrals.
3. **G2, mixed G1+G2, and unequal-radius `3×2` corners & 2-edge mitre turns (`scx-blend`)** — routes G2/mixed/unequal `3×2` junctions through `CornerRoute::ThreeTwo` instead of leaving a sharp step, generalizes 2-edge mitre turns, and fixes an `O((1 - v)²)`-vs-`O((1 - v)³)` Coons recoil dip near the collapsed `fv0` vertex on smooth `3×2` patches.
4. **Structured boundary-aligned tessellation (`scx-tess`)** — adds watertight structured quad/zip/polar-fan meshers for rectangular procedural G2 blends, trimmed/mitred/oblique/split-rail straight extrusions, and collapsed-side (`3×2` pole) NURBS patches in both `display_mesh` and proved `tessellate` modes (`10×–80×` fewer triangles, `18–53 ms` viewport tessellation, zero diagonal shading smudges).
5. **Solver & numerical speedups (`scx-num`, `scx-algo`, `scx-nurbs-surface`, `scx-blend`)** — `2.5×–3.3×` speedup on radial star and rolling-ball solves via reusable `AffineFactor`, multi-RHS cache-blocked Householder QR (`least_squares_multi`), zero-alloc Bernstein subdivision, fast normal-double interval arithmetic, and sparse star caches.

---

## Topic 1: `2n`-Patch Radial Star G2 Setback Corners, Anti-Recoil QP, Mixed Sizes & Curved Faces

### Files
- `crates/scx-blend/src/planar_fill/star.rs` *(new)* — `2n`-patch radial star builder & sparse cache
- `crates/scx-blend/src/planar_fill/mvs.rs` — Unimodal MVS certification at `1.5×–2.5×`, bending-weighted non-recoil QP for mixed-convexity corners
- `crates/scx-blend/src/planar_fill/saddle.rs`, `sheet.rs`, `certify.rs`, `mod.rs` — Bernstein-certified fold-freedom & face-clearance proofs for radial stars and mixed reflex wings
- `crates/scx-blend/src/corner.rs`, `fill.rs`, `setback.rs` — routing for mixed G1+G2 and unequal-radius 3+ edge stars under `Order2Fill::MinimumVariation`, unasked balanced pullback retry ladder
- `crates/scx-blend/src/corner/curved.rs`, `corner/curved/general.rs`, `planar_fill/curved/fill.rs` — G2 and mixed G1+G2 corners touching curved faces (`curved_setbacks_with_smooth`, `curved_graph_smooth`, `CurvedInput::override_rows`)
- Tests: `crates/scx-blend/tests/g2_tower_setback.rs`, `g2_mixed_everything.rs`, `g2_corner_truth.rs`, `mixed_setback.rs`

### Mathematical & Design Invariants
- **Topology (`star.rs`):** For an `n`-edge corner, `2n` rational Bézier quads `Q_0 .. Q_{2n-1}` tile the canonical regular `2n`-gon `Ω_{2n}` around a single central `2n`-valent apex `C = (0, 0)`. Even quad `Q_{2m}` meets round `m`'s right half (`s ∈ [0.5, 1]`) and face `(m + 1) % n`'s first spring half; odd quad `Q_{2m+1}` meets that face's second spring half and round `(m + 1) % n`'s left half (`s ∈ [0, 0.5]`).
- **Exact continuity:** All `2n` radial spokes carry polynomial `C0`, `C1`, and `C2` compatibility constraints in every homogeneous channel `(w x, w y, w z, w)`, guaranteeing `C2` across every internal seam and at the `2n`-valent apex `C`. Boundary pullback jets on the outer 3 rows/columns match each round to exact `G2` and agree with the pinned symmetric quintic spring halves (`ALPHA_MIN_BEND = 5/16`, `ALPHA_FUSION = 16/25 * (√2 - 1)`, `ALPHA_TIGHT = 7/16`) at every rail corner.
- **Decoupled linear solve:** The scalar weight channel `W` is solved first (harmonic + bending energy on `Ω_{2n}`, keeping `W > 0`), decoupling `(w x, w y, w z)` into one shared spoke-continuity `AffineFactor` nullspace followed by minimum-norm QR / `dual_qp` enforcing exact face-plane contact.
- **Mixed-convexity anti-recoil (`mvs.rs`, `star.rs`):** On mixed-convexity corners (e.g., L-step / tower concave-meets-convex junctions), pure third-derivative MVS minimization allowed the saddle to overshoot into an undercut bump along the concave/convex transition wall (visible in Draft-angle inspection). Adding bending-energy regularization (`MIXED_W2 = 1.0, MIXED_W3 = 0.02`) plus linear non-recoil inequality constraints solved via `dual_qp` eliminates the undercut while keeping full `G2 <= 1e-6` certification (`Class::Solid`, `Contacts::Refused`, `0` owed).
- **Mixed G1+G2 & unequal radii (`corner.rs`, `fill.rs`, `star.rs`):**
  - `Order2Fill::Planar` behavior and explicit setback refusal (`g2_corner_truth::an_uncertified_minimum_variation_fill_refuses_and_is_not_replaced`, `fill::tests` 24/24) are intentionally preserved unchanged.
  - Under `Order2Fill::MinimumVariation`, `smooth_planar` / `smooth_mixed` allow constant-radius mixes of `Section::Circle` and `Section::Smooth` (with at least one smooth round) and unequal radii (`r = 2, 4, 6`, `1.5, 5, 8`, `4, 2, 1` Unimodal tower, 4-edge pyramids `[2, 3, 4, 5]`, acute 45° wedges, concave cavities, oblique 105° corners).
  - For mixed-convexity asymmetric corners whose unconstrained MVS surface dips slightly across a shared same-convexity floor/ceiling plane (e.g. `Fullness::Unimodal` `1:4:2` tower junction), `star.rs` projects minimum-energy half-space clearance constraints onto `ker(B)` via the same `dual_qp` solver, certifies `star_clear_of_faces` inside the candidate loop, and tries exact-G2 (`fc = 3`) candidates first on strongly asymmetric (`> 1.5:1`) convex corners.
  - When setback is unasked (default), `fill.rs::order2_fill` pre-balances strongly pinched pullbacks (`max_pb > 3 * min_pb`) and escalates through the balanced pullback ladder on all four tight-setback refusals (`MinimumVariationNotCertified | ReachesFace | NetTurnsBack | MayFold`).
- **Curved faces (`corner/curved.rs`, `planar_fill/curved/fill.rs`):** `curved_setbacks_with_smooth` + `curved_graph_smooth` + `CurvedInput::override_rows` allow G2 and mixed G1+G2 rounds to meet curved analytic faces (cylinders, etc.) with `Class::Solid` and `G1 <= 1.5e-8 rad` across all 18 seams.

---

## Topic 2: Zero-Setback G2 Rolling-Ball Corners

### Files
- `crates/scx-blend/src/g2_rolling.rs` *(new)*
- `crates/scx-blend/src/corner.rs`, `corner/saddle.rs`, `fill.rs`, `lib.rs`
- Tests: `crates/scx-blend/tests/g2_rolling_ball.rs`

### Mathematical & Design Invariants
- **Exact zero-setback footprint:** At a 3-edge equal-radius planar corner of planes `P_0, P_1, P_2`, the three straight G2 rounds stop at their rail crossings `X_0, X_1, X_2` (the exact rolling-sphere touch points `C_ball ∓ r n_m`, `1×r` footprint).
- **3-patch degree-`(14, 14)` star on the equilateral triangle chart `Δ(b_0, b_1, b_2)`:**
  - Each quad `Q_m(u, v)` maps `[0, 1]²` to one sub-quad `(X_m, M_m, C, M_{m-1})`.
  - Using the canonical bilinear chart weights `f(u) = 1.5 - 0.5 u` and `g(u) = 0.25 (1 - u)`, the cross-boundary first and second derivatives along each degree-7 rational half-section `H_m(s)` are constructed analytically so that:
    - `S_m(u, 0) = H_m(s)` (exact `C0`),
    - `S_{m,v}(u, 0)` lies in the round's exact tangent plane for all `u` (`G1`),
    - `S_{m,vv}(u, 0)` matches the round's exact second fundamental form for all `u` (`G2`, including oblique non-90° corners),
    - all corner mixed partials at `X_0, X_1, X_2` and spoke `C0/C1/C2` Taylor identities at `M_0, M_1, M_2` vanish identically to machine zero.
  - The remaining `11 × 11` interior control points per quad minimize harmonic energy for `W` (strictly positive) and third-derivative MVS energy for `(w x, w y, w z)` via one shared `AffineFactor` + `least_squares_multi` solve.
- **Mixed-convexity rolling (`corner.rs`, `corner/saddle.rs`):** Enables two-pass saddle rolling (`g2_mixed_rolls`) where two equal-radius G2 rounds of one convexity flank an odd round of opposite convexity square to them, including combinations with 2-edge G2 mitre turns (`five_edge_tower_mitre_turn_plus_mixed_g2_rolling_ball`).

---

## Topic 3: G2 / Mixed / Unequal `3×2` Mixed Corners & 2-Edge Mitre Turns (Plus `fv0` Tip Recoil Fix)

### Files
- `crates/scx-blend/src/corner.rs`, `turn.rs` — generalize `CornerRoute::ThreeTwo` and 2-edge mitre/side turns to G2+G2, G1+G2, and unequal-radius rounds
- `crates/scx-blend/src/mixed/three_two.rs`, `mixed/concave_nxn.rs` — `line_image` straight procedural cross ribs, `profile_contact_field`, `hermite_side0_field`, `pin_fill_with_fields`
- Tests: `crates/scx-blend/tests/g2_three_two.rs`

### Key Geometric Finding: Eliminating the `fv0` Tip Recoil on Smooth `3×2` Patches
On tilted-tower `3×2` corners (one convex slanted G2 round `rc` + one concave deck G2/G1 round `re` meeting one unblended sharp edge `Eu` at `fv0`), routing G2 rounds straight through `pin_fill` produced a visible `-7.21°` interior recoil dip (`-4.83°` on mixed G1+G2) about `0.4 mm` off `fv0`, while G1 circular `3×2` stayed clean (`+0.56°`).

Root-cause analysis traced this to two exact asymptotic mismatches when `rc` is a curvature-continuous (`G2`/`G3`) procedural round:
1. **Contact cross-tangent decay (`u = 1`, side 3):** Because `rc` has `κ = 0` at `fv0`, its distance off its side face `F_side` vanishes cubically (`d_side(v) = O((1 - v)³)` — `0.012 mm` at `v = 0.75`, `0.00017 mm` at `v = 0.90`), whereas `SmTangentField`'s cosine blend `(1 + cos(π v)) / 2` decays only quadratically (`O((1 - v)²)`). At `v = 0.75`, the contact cross-tangent exceeded the cubic Hermite monotonicity bound `3 · d_side(v)` by `~14×`, pulling the patch interior past `rc` (`y = 9.953 < 9.988`) before climbing back up.
2. **Cosine-vs-Hermite S-wave on side 0 (`v = 0`):** `SmTangentField` blends side 0 with `(1 + cos(π u)) / 2`, while the bicubic Coons tensor product `T_v(u, 0)` uses the cubic Hermite basis `H_0(u) = 1 - 3 u² + 2 u³`. Their `±0.0098` S-wave difference, multiplied by `v (1 - v)²` in `C_v - T`, leaked an `O((1 - v)²)` ripple (`±0.0003 mm`) into `v = 0.85–0.90`, exceeding `d_side(0.90) = 0.00017 mm` and causing a residual `-0.38°` to `-0.84°` dip.

**Fix (`fill_three_two` in `three_two.rs`, shared by both first-pass and second-pass `3×2` corners):**
- **`profile_contact_field` (side 3):** Computes the exact non-rational piecewise-Bézier clearance `s(v) = ((d_1(v) - d_0(v)) · n_side) / h_0`, smooths the start slope with `g(v) = 1 + k · v (1 - v)²` (`k = (-s'(0)).clamp(0, 3)` so `w(0) = 1, w'(0) = 0, w(1) = 0, w'(1) = 0`), and scales the projected `F_ext` tangent field in degree 3.
- **`hermite_side0_field` (side 0):** Blends `t_0` and `t_1` using `H_0(u), H_1(u)` projected into `T(re)` via exact `jet::<2>` Weingarten derivatives, making `C_v - T` cancel identically in the `n_side` direction.
- **Straight procedural cross ribs (`rib_from`):** Uses `line_image` when both rails of a `Surface::Procedural` round are proved lines (matching `pin_rib` on cylinders; tightens `EdgeId(38)` G1 to `0.0004°` and `EdgeId(42)` G1 to `0.0008°`).
- **G1 parity untouched:** Only activates when `rc` (`on[2]`) is `Surface::Procedural(_)`; SolidCore G1 `3×2` pin parity (`corner::a_three_two_mixed_corner_is_the_pin_s_three_sided_patch`) is bit-for-bit unchanged.

**Measured improvement on tilted tower (`g2_three_two::tilted_tower_all_variants`):**
- `tower_G2_eq_2`: `worst_nz` `-7.21° → +0.00°` (`+0.00001`), 3×2 seam `G1 <= 0.0008°`, `G0 <= 3.37e-7 mm`
- `tower_G2_uneq_2_3.5`: `worst_nz` `+0.00°` (`+0.00001`), 3×2 seam `G1 <= 0.0005°`, `G0 <= 2.01e-7 mm`
- `tower_mixed_G1_G2`: `worst_nz` `-4.83° → -0.15°` (`3 µm` from floor), 3×2 seam `G1 <= 0.36°`, `G0 <= 3.99e-7 mm`

---

## Topic 4: Structured Tessellation for Procedural Blends, Trimmed Straight Extrusions & Collapsed-Side NURBS Patches

### Files
- `crates/scx-tess/src/curved.rs`, `face.rs`, `grid.rs`
- Tests: `crates/scx-tess/tests/g2_blend_tess.rs` *(new)*, `poles.rs`

### Problem & Approach
1. **`structured_quad` (4-use rectangular procedural G2 blends):** The generic Delaunay/subdivision mesher produced irregular diagonals and thin slivers along curved G2 fillets, causing visible shading smudges on low-roughness metallic and zebra displays. Emitting a boundary-aligned UV quad grid (split consistently along diagonals) gives uniform normals and minimal triangle counts.
2. **`structured_extrusion` (trimmed, mitred, oblique, `3×2`-trimmed, and split-rail straight blends with `uses >= 5`):** Straight procedural blends trimmed by mitre turns, `3×2` ribs, or split rails previously fell back to unstructured subdivision, emitting `4,238–5,146` triangles per face with `8.6°–10°` normal deviation (`1,440 ms` for a tilted tower). `structured_extrusion` detects zero-cross-curvature extrusion surfaces along the rail direction, aligns UV columns with the arc-length profile stations, and zips watertightly to arbitrary trimmed rail/end polylines.
   - Tilted-tower long G2 blend faces drop from **`4,238–5,146 tris` → `59–74 tris`** (`17.5 ms` total `display_mesh` for the entire tilted tower, `1,508` total triangles).
3. **`structured_collapsed_nurbs` (collapsed-side / 3-sided pole NURBS faces such as `3×2` corners):** The generic mesher spent up to `~15 s` and emitted `38,751` triangles with `89.5°` normal flips near the degenerate `v = 1` pole. `structured_collapsed_nurbs` builds a watertight polar-fan grid converging cleanly onto the collapsed apex vertex (`103–459 tris`, `1–53 ms`).
4. Both `structured_extrusion` and `structured_collapsed_nurbs` are enabled in both sampled `display_mesh` and proved `tessellate` paths (`face.rs`), respecting exact edge polyline vertex IDs (watertight, zero T-junctions).

---

## Topic 5: Numerical & Solver Speedups

### Files
- `crates/scx-num/src/interval.rs` — fast normal-double path for `Ivl::new`, `Mul::mul`, and `times_point`
- `crates/scx-num/src/dense.rs` — `AffineFactor` (reusable complete-pivoting elimination + nullspace basis across multiple RHS), `least_squares_multi` (single Householder QR for multiple RHS), `16×16` cache-blocked column packing and 4-column reflector application
- `crates/scx-algo/src/bernstein.rs` — immediate corner/min fast check + zero-allocation flat recursive subdivision for `Bernstein2::nonneg`
- `crates/scx-nurbs-surface/src/enclose.rs`, `seconds.rs` — reusable scratch buffers and reduced per-piece allocations
- `crates/scx-blend/src/planar_fill/certify.rs`, `star.rs`, `g2_rolling.rs`, `mixed/tangent_sides.rs` — early-exit certification, sparse `StarCache` with precomputed boundary jets, single-factorization `solve_star`, cached support normals across refinement passes
- Bench/test: `crates/scx-blend/tests/g2_perf_bench.rs` *(new)*

### Measured Timings (Release / Optimized Test Profile)
- 8-star `cube40` G2 blend: **`9.4 s → 2.3 s`** (`~4×` faster)
- Tower convex / mixed G2 setback star solves: **`1.4 s → 0.38–0.42 s`** (`~3.3×` faster)
- Tilted-tower `display_mesh` (`chord = 0.01 mm, angle = 10°`):
  - `tilted_g2`: **`17.5 ms`** (`1,508 tris`)
  - `tilted_uneq_g2`: **`23.1 ms`** (`1,786 tris`)
  - `tilted_mixed_g1_g2`: **`12.7 ms`** (`1,804 tris`)
  - `tilted_g1`: **`53.0 ms`** (vs `~15 s` prior to `structured_collapsed_nurbs`)

---

## Verification Commands & Results

All of the following pass on this branch (`4f3afa4b`):

```sh
# 1. Full scx-tess suite (28 test binaries / 472 tests, including g2_blend_tess & poles)
cargo test -p scx-tess

# 2. All new & regression G2 / mixed / 3x2 / rolling-ball / setback / turn tests (38/38 pass)
cargo test -p scx-blend --test all -- \
  three_two g2_three_two g2_mixed_everything g2_tower_setback \
  g2_corner_truth g2_rolling_ball g2_turn_mitre \
  a_three_two_mixed_corner_is_the_pin_s_three_sided_patch

# 3. Existing planar_fill unit parity tests (24/24 pass)
cargo test -p scx-blend --lib planar_fill::tests

# 4. Formatting
cargo fmt --all --check
```

---

## Known Caveats & Notes for Upstream Ingestion

1. **`clippy::indexing_slicing`:** `scx-num/src/dense.rs`, `scx-blend/src/mixed/three_two.rs`, and `scx-blend/src/mixed/concave_nxn.rs` pass strict workspace clippy with zero errors/warnings. The larger new prototype modules (`scx-blend/src/planar_fill/star.rs`, `scx-blend/src/g2_rolling.rs`, `scx-blend/src/fill.rs`, `scx-blend/src/corner.rs`, and the new structured meshers in `scx-tess/src/curved.rs`) currently use direct slice indexing (`a[i]`) and will need mechanical `.get()`/`.get_mut()` conversion to satisfy SCX's workspace `-D clippy::indexing-slicing` lint on landing.
2. **Proof / `Owed` accounting:**
   - Planar MVS radial stars (`star.rs`) and zero-setback G2 rolling-ball corners (`g2_rolling.rs`) run full Bernstein-certified fold-freedom and containment proofs (`0` owed, `Contacts::Refused`, `G2 <= 1e-6`).
   - `3×2` mixed corners continue to emit `Owed::MixedCorner` / `Owed::ThreeTwoRib` (same contract as existing `mixed/three_two.rs`).
   - Curved-face G2/mixed corners (`curved_graph_smooth`) currently achieve `G1 <= 1.5e-8 rad` (`Class::Solid`); exact `G2` curved-face radial stars remain future work.
3. **Commit history:** Contains merge commits from parallel feature branches (`wt/3x2`, `wt/perf`, `wt/mixed`); if ingesting by topic rather than as a whole, the file map per topic above gives exact boundaries with minimal overlap.
