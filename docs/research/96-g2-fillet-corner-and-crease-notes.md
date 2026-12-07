# Session Notes: G2 Fillet Sections, Convex Corners, Oblique Multi-Edge Crease Trims, and Non-Mirrored Convex Turns

- **Branch**: `fix/g2-section-and-corner` (originally based on `505e2b33c`, rebased onto `1f11b097c`)
- **Crates touched**: `scx-surface`, `scx-blend`, `scx-ssi`, `scx-boolean`
- **Context**: Diagnosed and fixed a series of visual continuity, corner-fill, and B-Rep failure cases surfaced while testing G2 and mitred circular fillets on box and rotated-box boolean-intersection solids in NodeCraft.

---

## 1. Fair G2 Fillet Cross-Section (`4701f879f`)

### Problem
Standard G2 fillet cross-sections with default fullness exhibited flat/pinched curvature transitions when inspected under zebra striping on planar-support box edges.

### Root Cause & Fix
Added `Fullness::Fair` in `scx-surface` (`blend.rs`, `blend/section.rs`, `blend/net.rs`, `blend/net/smooth.rs`, `procedural/blend.rs`), implementing a closed-form degree-5 polynomial G2 section curve with zero endpoint curvature and monotone curvature progression into the apex, without rational weight distortion.

---

## 2. Planar G2 Setback Corner Fill Continuity (`273d361ef`, `a2961c130`, `7dc0284b0`)

### Problem
On a 3-edge G2 box corner (all three edges meeting at a convex 90° vertex), zebra stripes revealed:
1. Inflections / S-bends along the setback spring curves where the corner patch met the planar faces.
2. Flattened or pinched corner domes and visible ridge discontinuities across the 3-way symmetry seams.

### How We Worked It Out
1. **Spring curves (`273d361ef`, `scx-blend/src/planar_fill.rs`)**: Constrained planar G2 setback spring curves to convex quintic half-curves so they stay strictly convex with zero end curvature at the planar rails and smooth tangent/curvature continuity into the corner boundary.
2. **Dome fullness & ridge momentum (`a2961c130`, `scx-blend/src/planar_fill.rs`)**: Preserved corner dome fullness and matched the ridge momentum across the interior seam curves so reflections flow cleanly across the 3-way patch join rather than kinking.
3. **Uniform rail step & inscribed spherical apex (`7dc0284b0`, `scx-blend/src/planar_fill.rs`)**: For strictly convex G2 corners, aligned the rail parametrization step uniformly and placed the corner apex on the inscribed sphere of the setback rails, eliminating the remaining zebra singularity/pinching at the 3-way pole.

---

## 3. Explicit Mitre Turn on Two Gⁿ Rounds (`5252eaa97`)

### Problem
Asking for `TurnChoice::Mitre` on two G2 rounds meeting at a 2-edge box corner fell back to setback/refusal instead of building a clean mitre.

### Fix
In `scx-blend/src/corner.rs`, routed `CornerEvent::Turn(TurnKind::Mitre)` with explicit `TurnChoice::Mitre` on two `Section::Smooth { .. }` rounds whose side rails meet at one point (`turn::closes`) directly to `CornerRoute::Built(event)` so `turn::net_mitre` intersects the two NURBS nets cleanly.

---

## 4. Colliding Two-Edge Oblique G2 Fillet on a Shared Plane (`361779972`, `6dfd185f3`, `aa6cb3931`)

### Problem
Intersecting two 40×40×40 boxes (one rotated `rx = -44.41°, ry = 46.90°, rz = -35.58°`) and applying a G2 fillet to two non-adjacent edges that share a planar face succeeded for each edge individually, but failed when filleted together in one operation.

### How We Worked It Out (Three Layered Root Causes)
Tracing the failure revealed that when both edges are filleted simultaneously, their G2 sheets overflow / enter the crease-trim boolean pipeline (`B \ W_1 \ W_2`), exposing three distinct issues across `scx-blend`, `scx-ssi`, and `scx-boolean`:

1. **`scx-blend/src/crease.rs` (`aa6cb3931`)**:
   - `cut_rounds()` previously refused *any* `Taper::Net` when `rounds.len() > 1`, conflating varying-radius laws with constant-size G2 nets.
   - Added `Taper::varies()` so constant-size G2 nets are allowed in multi-round crease trims, and added the three `crease_net` stand-off corners (`0.05 * size`) to `heights()` so `apart()` accurately bounds the actual subtracted solid.

2. **`scx-ssi/src/general/{loops,march,mod,sampled}.rs` (`361779972`)**:
   - Intersecting a constant-size G2 NURBS fillet sheet with its tangent planar support face produces a **degree-5 (order-3) flat tangent contact** along the rail (`f = 0, df = 0, d²f = 0`).
   - In `Survey::confined()` (`loops.rs`), the box subdivision could not isolate a clean critical point inside shallow rim-touching boxes, leaving unresolved boxes. Added `CriticalKind::FlatEnd` with adaptive box halving (shallow box `depth <= tol` with zero critical points in non-empty `shell(&lens.start, &u)`) and `edges_with()` to settle unresolved rim-edge boxes within `edge_reach`.
   - In `mod.rs` and `march.rs`, converted `CriticalKind::FlatEnd` into `TouchEnd` (`err = c.reach().max(found.floor())`), stepped `touch_ahead` down to `2.0 * t.err` so intermediate seeds are consumed and `certify`'s `2 * e` node-gap bound holds, and handled rim exits inside `touch_within`.
   - In `sampled.rs`, added a pre-Newton tangent guard in `onto()` when surface normals are within `NEAR_PARALLEL`, used `NEAR_PARALLEL` in `sample_deviation()`, and guarded `chordless` with `!short` in `hermite_spans()`.

3. **`scx-boolean/src/faceface.rs` (`6dfd185f3`)**:
   - After SSI succeeded, the boolean produced a short curved sliver (`<= 10 * zone`) with both endpoints held on one boundary edge.
   - *Abandoned approach*: Filtering degenerate digon slivers only in `imprint.rs` caused a topological mismatch (`BooleanDefect::Seeds`) between operand A and operand B.
   - *Root-cause fix*: Added `sliver_on_edge()` alongside `line_on_line()` in `faceface.rs` so both operands consistently classify short boundary-held curved slivers as `Verdict::Along` at the shared source of truth.

Result: The oblique 2-edge G2 fillet now succeeds cleanly in a single operation (14 faces: 12 intersection planes + 2 G2 fillet faces).

---

## 5. Non-Mirrored Convex Turns in Crease Trim (`3cead9d2c`)

### Problem
Intersecting two 40×40×40 boxes (one rotated `rx = 25.13°, ry = 23.72°, rz = 0°`) and applying a circular `R = 2.0 mm` mitred fillet to two adjacent edges sharing `x = 20` (one 90° edge, one ~111.4° oblique edge, with `Overflow::Leaves` at the far end of the oblique edge) failed with:
> `the overflow is not built: the rounds at the vertex are not mirror images in their mitre (row BL16)` (`RollWhy::NotMirror`)

### How We Worked It Out
- At the turn vertex, the two edges share one planar face `T` (`x = 20`), with unequal wall angles (90° vs ~111.4°), so their sections are not mirror images across the angle bisector through the vertex (`mitre()` returns `NotMirror`).
- `uneven()` only handles **reflex** corners on `T` (`n.dot(top) < -tol`), where the two wall cuts leave a gap that must be filled by `Gap` / `with_gaps()`. At a **convex** corner on `T`, `n.dot(top) > tol` on both walls, so `uneven()` returned `None`.
- *Why cutting at the shifted axis-intersection plane `M = (Q, ±m)` is insufficient*: While two equal-radius cylinders sharing `T` do have coplanar axes meeting at `Q` and share the exact ellipse `C_1 ∩ C_2 ⊂ M`, the shallower wall's tangency point on `M` stops before the deeper cylinder reaches its own wall — cutting `W_1` and `W_2` on `M` would leave a planar step face on `M` inside the body.
- *Clean geometric invariant*: At a 3-edge convex turn of two convex rounds sharing one planar face `T`, both non-shared wall planes `W_1` and `W_2` bound the convex trihedral corner of the body, so every point of the body near `at` lies on the material side of both `W_1` and `W_2`. Cutting `r`'s subtracted region on `o`'s wall plane `(at, n_2)` and `o`'s region on `r`'s wall plane `(at, n_1)` (keeping the material side) ensures `B \ W_1 \ W_2 = B \ (W_1 ∪ W_2)` is order-independent and intersects the two cylinders cleanly along their exact mitre ellipse, with the deeper cylinder continuing smoothly out through the shallower wall — zero gaps and zero step faces.
- Implemented `convex_turn()` and `Cut::wall` in `scx-blend/src/crease.rs`, refused for concave fills (`fill`), and recognized as order-independent in `apart()`.

Result: The oblique 2-edge circular mitre fillet now succeeds cleanly with 14 faces (12 planes + 2 `R = 2.0 mm` cylinders) and full edge manifoldness.

---

## 6. Rebase onto `main` (`1f11b097c`) — `touch_vert` API Adaptation

Between `505e2b33c` and `1f11b097c`, upstream `scx-ssi` changed `touch_vert()` in `crates/scx-ssi/src/general/march.rs` from returning `(Vert, usize)` to returning `(Vert, State)`, moving `self.made_node(&at, NodeKind::Crossing)` to the caller (so `touch_beside` can inspect the vertex before creating the node). Updated the `touch_within` rim-exit call site in `march.rs` to match the new `(v, at)` signature and call `self.made_node(&at, NodeKind::Crossing)`.

