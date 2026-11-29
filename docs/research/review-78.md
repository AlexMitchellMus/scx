# Review of 78 (step 8 idiom prep: local, mesh, sheet metal, taper)

Adversarial review of `docs/research/78-step8-idiom-prep.md` at commit 98aa0a2e, written
2026-11-29. Checked against 04 (§1 owner decisions, §3 rulings), 01 (crate rows 105-108, the
layer rule at 01:72, the added-edge paragraph after the crate table, step row 01:1357), 75
(template and task ids), 80 on branch d80 (the step 9-10 blend and offset plan), 05 (what is
built), `layers.txt`, and the pin (read with grep, sed and wc only). Pin paths use 78's
prefixes (`K/`, `O/`, `D/`, `MR/`, `IO/`, `A/`).

**Counts:** 4 blocking, 14 should-fix, 7 minor.

## What was verified and holds

- Sizes: `feature_executive.rs` 3,297, `fillet_removal.rs` 2,379, `local_operation.rs` 4,183,
  `dome.rs` 845, `trim_extend.rs` 973, `offset_faces.rs` 2,086, `draft.rs` 1,910, `taper.rs`
  892 + `taper_walls.rs` 2,522 = 3,414, `ruled.rs` 402; the local kernel group sums to 18,286
  and the ops group to 2,789; the app group (`delete_face` 1,283, `surface_extend` 713,
  `surface_untrim` 312, `dome` 26) to 2,334; `MR/` 4,562; `K/mesh_reduce*` 2,738; `D/` with
  `K/develop.rs` 10,457; `IO/threemf.rs` 2,098; `MR/tests.rs` has 29 tests.
- Line claims sampled and correct: `taper.rs:573, :790` (`Err(_) => {}`), `ruled.rs:230` (the
  squared-against-linear unit bug), `draft.rs:1087` (`THROUGH_POINTS = 17`), `MR/mod.rs:208`
  (the weld epsilon), `MR/mod.rs:617-620` (volume acceptance), `MR/mod.rs:166` (16 axes),
  `feature_executive.rs:2976` (xor failure becomes the primary face), `:706` (snapshot),
  `D/chart.rs:35` (`ROLL_K = 0.5`), `D/layout.rs:2907-2911` (`panel_across` returns 0.0 for
  curved panels), `D/bead.rs:42, :53` (crease band), `fillet_removal.rs:1173`,
  `identify_fillet.rs:508`, `O/trim.rs:862`, `K/mesh_reduce.rs:1-7`, `IO/lib.rs:1199-1203`,
  `local_operation.rs:613` (`catch_unwind`).
- Built rows, from 05: BO11 (`boolean_all`), BO12 (`merge`/`select`), BO14 (`section`), BO17
  (`planar`), MK5 (sweep walls), MK14 (`prism`, `sheet`), MK15 (analytic faces), MK15b (NURBS
  faces by iso regions), BR11 (merge faces, join edges, `heal`) are all built. FT5, FT6, PK2 and
  SM6b are not, as 78 says. `Draft::remove_face` is at `scx-brep/src/draft.rs:407` and `heal` at
  `draft/heal.rs:875`. Neither `scx-surface` nor `scx-nurbs-surface` has an `extend`.
  `scx-num` has no `orient3d`; `scx-tess`'s CDT is `pub(crate)` only.
- But several of those built rows do less than 78 relies on (findings 5, 6, 7).

## Findings

### Blocking

**1. LO6 and 80's BL19 own the same functions in the same crate, with different shapes and
different inputs.** (blocking)

- Evidence: 78 §6 LO6: "`fillets(&Brep)`: chains of cylinder, cone and torus faces tangent to
  both neighbours by exact predicates and recorded blend sections; `remove_fillets` = LO5 over a
  chain". 80 §6b.2 and row BL19 (d80, `80-step9-10-idiom-prep.md:666-673, :881`):
  `scx_local::blend::identify(&Brep, FaceId) -> Option<Identified>` ("stored definition first,
  then BL4 with a certificate") and `remove(&Brep, chain) -> Done<Removed>`. Both put them in
  `scx-local`; both claim the first fillet-removal truth tests (78 §7.1 LO6; 80 §7 BL19).
- LO6 reads "recorded blend sections", but the record is `Definition::Blend`, which is 80's BL1
  in `scx-surface`, step 9. LO6 cannot read it in step 8. 78 Q4's "faces built by scx's own
  blends carry their section record" also depends on 04 §6 (#13789, whether records store
  definitions exactly), which 80 Q4 names and 78 does not.
- 04 row of 11-27 (04:112) says old-section-only recognition and removal are "rewritten against
  stored blend definitions". 78 Q4 replaces that with "reads exact kinds" without citing or
  amending that row.
- Fix: one owner, one shape. LO6 builds `scx_local::fillets` and `remove_fillets` for exact
  analytic rounds (cylinder, cone, torus, sphere: finding 13) in step 8. BL19 is rewritten in 80
  as "LO6 widened": the `Definition::Blend` route and BL4's certificate are added to the same
  entry, after BL1. Pick one signature. `Option<Identified>` loses why a face is not a fillet;
  78's `NotAFillet { face }` refusal or a typed `NotRecognised { why }` is the house style (R14).
  Cite 04:112 in the 04 row and say that step 8 covers the analytic subset of it.

**2. R11 and LO3 make each operation run the result contract; 04 rules that operations do not.**
(blocking)

- Evidence: 78 §1.2 R11: "The pin's before/after `standing` comparison becomes the result
  contract on the output ... A construction that cannot meet it is a typed `Defect` naming the
  stage". LO3: "BR11's heal on touched faces, the result contract". 04 row of 11-27 (04:106):
  the contract "is applied where a result leaves the kernel ... Operations do not call it; tests
  prove every operation result". `scx-check` is not among the edges 78 proposes for `scx-local`.
- Fix: either say that local operations do not run the contract (tests and the edge do, as 04
  rules) and that `Defect` here means a stage's own exact postcondition (for example "the new
  edges do not close a loop"), or propose an amendment to 04:106 with its reason and the
  `scx-local → scx-check` edge. Do not leave both.

**3. R13's "two-sided closed-form distance bound" is closed form on one side only, and the
reduction's "measured two-sided deviation" is a lower bound labelled as an accuracy.** (blocking)

- Evidence: 78 §3.6: "Every form is accepted by a two-sided distance bound in closed form: from
  each vertex to the nearest face, and from each face to the mesh. For lines, arcs, planes and
  cylinders against a polyline or a triangle, each distance has a closed form." The vertex-to-
  body side is closed form. The face-to-mesh side is a supremum over a continuous face of a
  minimum over triangles (a one-sided Hausdorff distance). That has no closed form; it needs a
  certified subdivision of the face against the box tree, and its cost is not linear in
  vertices as §9 claims ("The proof is linear in vertices with the box tree").
- Reduction: §3.6 says `Reduced.deviation` is "a two-sided distance from the removed vertices
  to the result". Q11 says the same quantity is "a box-tree query per vertex". The distance from
  removed vertices to the result is one-sided and a lower bound on the Hausdorff distance: the
  result's triangles can leave the original surface by more between those vertices. Reporting it
  as the accuracy breaks R10 (proof or `Unproven`). ME7's truth test ("the reported deviation
  bounds an independent brute-force distance") can only catch this if the brute force is an
  exact Hausdorff, not a sample.
- Fix: in R13 and the 04 row, say the vertex side is closed form and the face side is a
  certified branch and bound (the same machinery as FT4's gap bound, 04:344), with its own work
  count in §7.2. For ME7, report a certified upper bound (both one-sided Hausdorff distances,
  by branch and bound over the box tree) or report nothing and mark the output `Unproven`; never
  report a lower bound as `deviation`.

**4. The 04 rows and §6.2 state three different edge lists for the same crates, and some edges
cannot exist as written.** (blocking: LY3 is the first task and every other row's legality
rests on it)

- Evidence: LY3 row: "local (adds surface, ssi; drops nothing) ... mesh (adds planar, boolean
  through make)". §6.2: local "depends on make and mass; surface, ssi and boolean are legal
  through the layer order and are stated". 04 row 5: "local → make, mass, surface, ssi, boolean,
  bodyq; mesh → make, tess, mass, algo". Task rows add local → brep (LO2), local →
  nurbs-surface (LO9), mesh → planar (via MK14 regions), mesh → num (`orient3d`).
- "Boolean through make" is not a Cargo dependency: ME5 calls BO11 and LO5 calls BO12 directly,
  which needs `scx-boolean` in each crate's own `[dependencies]` (01:72: "Depends on lists
  direct dependencies only").
- 01's paragraph after the crate table says the four named edges "are the ones added to the
  ruled graph (04 §1, 11-27)". 78 adds about a dozen more and does not amend that sentence.
- Fix: one table of direct edges per crate, used verbatim in LY3, §6.2, the 04 row and 01. Amend
  01's added-edge paragraph to list the new edges, each with the capability that needs it.

### Should-fix

**5. TA2's seams do not come from MK5.** (should-fix)

- Evidence: 78 §5.5 "Mitre conics between walls. MK5's mitre conics exist"; TA2 needs "MK5
  (built)". MK5 as built (05; `scx-make/src/sweep/walls.rs:21-26`) mitres the section at a
  corner of the path between two lines, giving lines and principal-axis ellipses, and leaves
  "corners next to arcs `Unsupported`". A tapered extrusion's seams are the meets of adjacent
  drafted walls: plane-plane lines, and plane-cone conics at a non-tangent line-arc corner, with
  pcurves on the cone (the pin uses rational quartic pcurves, `taper_walls.rs`).
- Fix: TA2 needs the analytic plane-cone section (`scx-ssi/src/analytic/section.rs:285`,
  built) and exact pcurves of conics on cones (say where they come from; if not built, a row).
  Drop the MK5 dependency.

**6. TA4's break-through check rests on BO14, which sections by a plane only.** (should-fix)

- Evidence: 78 §5.6 "'Breaks through a hole' is decided by BO14's exact section of the new wall
  with the hole's faces". 05, BO14 as built: "by a plane ... curved surfaces ... typed
  `Unsupported`". A drafted cone wall is a curved cutting surface. Also `section` cuts by the
  whole unbounded surface; the question is whether the bounded new face meets the hole's faces,
  which is a face-face intersection, not a body section.
- Fix: TA4 uses the face-face intersection (`scx-boolean`'s body-body and face-face
  intersection, or the SSI plus a trim) for planes now and cones once that pair is supported;
  name the missing piece for cones as `Unsupported` until built. Move TA4 out of "waits on
  built step-7 rows only".

**7. The taper sign claim is false, and the proposed sign convention silently flips the pin's.**
(should-fix)

- Evidence: 04 row 4: "The angle is signed (the pin's `abs` is not ported)"; §9 "a signed taper
  angle where the pin drops the sign"; the row's why: "Removes ... the sign loss". The pin keeps
  the sign: `taper.rs:358-362` picks the offset side from `draft_angle_deg < 0.0`, and the doc
  at `taper.rs:180-183` says "only the sign picks the side (positive inward, negative outward)".
  The `abs` at :365 only makes the distance positive. The real defect is the one the doc names:
  90° to 180° is not the outward taper (`DOC-5`).
- 78 §5.6 says `Taper { angle }` is "signed: positive opens outward", the opposite of the pin.
- Fix: correct the row and §9. State the convention and that it differs from the pin, and record
  the difference in the difftest. Name the real gain (the angle's range is one rule, `DOC-5`
  removed, one limit in place of ops' `PI/2 − 1e-6` and the app's `FRAC_PI_2 − 1e-3`).

**8. The `scx-taper → scx-local` edge moves taper to layer 10, which 78 does not say.**
(should-fix)

- Evidence: 01:72: "The layer is the longest path from `scx-num`". `scx-local` is layer 9 (it
  depends on `scx-make`, layer 8), so a taper that depends on local is layer 10. Q2 frames it as
  "two layer-9 crates depending on each other blurs the layer" and LY3 says "taper after local
  in layer 9". There is no cycle: local needs nothing from taper, `scx-blend` (layer 10) needs
  local and repair, and `scx-offset` (layer 11) needs blend and taper, so offset stays 11.
- The cost is real though: tapered extrusion (make and planar only) would wait on, and pull in,
  the local core and everything under it, because face draft and tapered extrusion share a name
  and nothing else. 04 §1 (11-26) asks for crates that follow real dependencies.
- Fix: put the face draft in `scx-local` (Q2's own alternative) and keep `scx-taper` for the
  tapered extrusion. If the edge is kept, say taper is layer 10, update 01's table and step row
  01:1357, and give the reason beyond the name.

**9. `scx-sheetmetal` keeps a `make` dependency that nothing uses.** (should-fix)

- Evidence: §4.5: "No Booleans, SSI, stitching or NURBS surfaces ... Everything can start now";
  Q8 leaves the folded solid out. §6.2 still says "Depends on make, planar and algo", copying
  01:107. Nothing in SH1-SH7 calls `scx-make`.
- Fix: depend on planar, algo and num only. That puts `scx-sheetmetal` at about layer 3, beside
  `scx-planar`, not layer 9. Users of develop then do not pull the Boolean. Amend 01 and LY3.

**10. LO4's `Motion::Offset` duplicates 80's OF2, and "move with reblend" has no owner.**
(should-fix)

- Evidence: 78 LO4 "offsets in closed form" in `scx-local`; 80 OF2 (d80 `:884`) "Offset faces by
  kind: closed form for analytic kinds" in `scx-offset`. 80's OF3 executive ("edge meets by
  `scx-ssi`, gap closes ... cells selected in BO12's merge") is the same algorithm as 78's LO3
  and LO5 core, built again in another crate. 78 Q1's remedy says "or to use `scx-offset`'s
  move", but 80 has no move entry: OF6 reblends after an offset, not after a translation or
  rotation, which is what the pin's `offset_faces` move does (`offset_faces.rs:1488`).
- Fix: put the per-kind offset surface in `scx-surface` (both plans call it). State in 78 and 80
  which crate owns the extend-intersect-close core and that the other calls it. Add a row in 80
  for move (translate, rotate) with reblend over LO4, or drop the remedy text from Q1.

**11. R12's gap predicate is the hard part of the critical path and is not specified; Q3's
second branch is the pin's patch method under another name.** (should-fix)

- Evidence: §2.6 "Whether the gap closes is decided by a predicate before building: the
  extended neighbours' meets bound a region." For more than a planar boss, the extended
  neighbours make an arrangement with several candidate regions; deciding which closes the gap
  is the cell selection the pin's patches and xor do (`feature_executive.rs:2960-2980, :2547`).
  Q3's branch ("the same pipeline builds the healed region through BO12's merge and select")
  makes faces from extended surfaces and merges them: that is patch-and-merge, now exact. 05
  records `boolean_all` as 5 to 600 times cheaper than merge today.
- §2.6's "the pin's per-strategy paths are not ported: the defeature's patch-and-xor" and the
  04 row's "None of the pin's xor-patch defeature" therefore overstate the difference.
- Fix: state the predicate (for example: the gap's boundary edges each lie on exactly two
  extended neighbours, their meets form one closed loop set, and that set bounds one cell of the
  neighbours' arrangement not containing other faces). Say plainly that Q3's branch is the pin's
  patch method made exact (exact faces, BO12 selection by membership, no point classification),
  which is a real gain. Add a "change if" to the 04 row: if LO10's corpus count shows more
  refusals than the pin's cascade heals, revisit.

**12. Perf traps are listed but replaced only by budgets, which do not change the complexity.**
(should-fix)

- Evidence: §3.4 lists O(V·S) side tests capped at 32M (`MR/mod.rs:549-564`) and O(L²)
  `certify_nesting`; §4.4 lists all-pairs `crossings` and O(P²) `most_material`; §5.4 lists 64 ×
  100 steps. ME4 and SH4 answer with "budgets in place of the caps". A budget stops a quadratic
  loop sooner; it does not make it fast. 04 §1 (11-27): fastest correct. `MR/mod.rs:73`
  (`MAX_TRIANGLES = 50_000`) is what keeps the pin's quadratic paths affordable; R6 turning caps
  into budgets removes that guard.
- Fix: ME4 finds side-vertex/segment pairs and nesting candidates with `scx-algo`'s box tree;
  SH4 finds crossing pairs the same way (as `scx-planar` already does, its `Cargo.toml` comment);
  SH3 keeps panel areas once (`most_material`). Add these to §7.2's counts as before-and-after
  pair counts, and say whether `MAX_TRIANGLES` is kept as a refusal (§3.6 says yes; R6 suggests
  no).

**13. LO6's kinds omit the sphere, and its truth test names the wrong corner.** (should-fix)

- Evidence: LO6 "chains of cylinder, cone and torus faces"; §7.1 "a torus corner between three
  fillets". Three equal-radius edge rounds at a box corner meet in a spherical patch, not a torus;
  a torus is the round along a circular edge (a boss's base). Removing a box corner's rounds
  means removing the sphere too, so a `fillets` that cannot see spheres cannot pass its own
  "box restored" test with more than one round.
- Fix: add `Sphere` corner faces to the chain (as a vertex blend joining chains) and make the
  tests "a box corner with three rounds and a sphere: removing all restores the box; a boss's base
  torus round: removing it restores the cylinder-on-plane".

**14. The weld at the document resolution will refuse ordinary STL.** (should-fix)

- Evidence: §3.6 `weld(soup, doc)` "grid at the resolution"; ME1 "weld at the resolution
  (sorted grid, deterministic)". The pin welds at `(size*1e-7).min(tol*0.01).max(1e-9)`
  (`MR/mod.rs:208`, repeated at :394, `curves.rs:445`, `parts.rs:131`) and the 3MF welder adds
  fold cancelling and T-junction passes (`IO/threemf.rs:134-269`). Files from other writers often
  have shared vertices that differ by more than a typical resolution; welding only at the
  resolution turns those into `Refused(OpenEdge)`, which the pin reconstructs. A grid weld also
  needs a stated rule for points within the distance in neighbouring cells and for chains, or it
  is neither order-independent nor transitive.
- Fix: weld exactly (bit-equal f32 positions) by default, and offer a stated weld distance as a
  request like `Fit` (at least the resolution, R13's reasoning), with the neighbour-cell and chain
  rule written down (for example: union-find over pairs within the distance, then refuse a
  cluster whose diameter exceeds twice the distance). Say whether T-junction repair is ported or
  refused.

**15. 3MF as planned regresses the pin, and its fuzzing has no legal home.** (should-fix)

- Evidence: Q7 and 04 row 6: "a stored-zip writer and a 3MF-core XML subset". The pin writes
  deflated entries (`IO/threemf.rs:540`, `CompressionMethod::Deflated`) and reads the Production
  extension's `p:path` parts, components and transforms (`IO/threemf.rs:9-10, :832-838`), which
  slicer files use. A core-only reader refuses files the pin reads; stored writes make larger
  files. Truth over pin (04 §1, 11-27) allows a change that is equally or more correct, not a
  narrower reader. The pin's app also uses three crates for this (`crates/io/Cargo.toml`: `zip`,
  `quick-xml`, `flate2`), so the size estimate ("about 400 lines" for inflate) covers a small part:
  CRC-32, the central directory, inflate, a deflate writer (fixed Huffman is enough), and an XML
  reader with namespaces, entities and attribute escapes.
- "Fuzzing in the testkit": `[testkit]` in `layers.txt` has no external list, so cargo-fuzz's
  `libfuzzer-sys` is not allowed anywhere today.
- By 04 §1 (11-26: split by real dependencies), a zip, inflate and XML reader has no geometric
  dependency; folding it into `scx-mesh` makes every reconstruction user carry it. `scx-p21` and
  `scx-step` set the precedent: the file syntax is its own crate.
- Fix: a separate crate (`scx-3mf`, with the container and XML, above `scx-mesh` for `TriMesh`),
  reading deflate and the Production extension as the pin does, and writing deflate. Propose a
  `[fuzz]` class in `layers.txt` (like `[bench-external]`) or say the fuzzing is a std-only
  generator in the testkit. ME9 is off step 8's "done when" (STL gives the round trip), so it
  need not gate the step.

**16. Task id LY3 is taken twice.** (should-fix)

- Evidence: 78 LY3 (layers for the four step-8 crates) and 80 LY3 (d80 `:861`, `scx-blend` and
  `scx-offset`). Both are proposed; whichever lands second must be renumbered, and 05 will name
  both.
- Fix: 78 keeps LY3 (its step comes first); 80's becomes LY4. Say so in both notes.

**17. ME2's coplanar join can drift, and off-plane vertices need recorded accuracy.**
(should-fix)

- Evidence: §3.6 "A triangle joins a face when its vertices are coplanar within coincidence".
  If the test is pairwise between neighbours, a fine tessellation of a gentle curve chains into
  one "planar" face (the pin uses one plane per region at `COPLANAR=1e-7`, `faceted.rs:25`). Each
  mesh vertex kept on a face whose plane it misses by up to coincidence must carry its measured
  accuracy (04 §1, 11-26: measured accuracy recorded per edge and vertex where worse).
- Fix: one plane per face (fitted or from the seed triangle), every vertex tested against that
  plane, and the worst distance recorded on the vertex and its edges.

**18. LO7 rebuilds kept holes that a Draft can keep.** (should-fix)

- Evidence: LO7 "kept holes rebuilt with exact pcurves on analytic surfaces ... NURBS holes FT5".
  The pin rebuilds holes because it works on a mapped copy (`O/untrim.rs:113-119, :270-281`).
  In one Draft from `&Brep`, the kept inner loops keep their edges and pcurves unchanged; only the
  outer loop is replaced, by the natural domain's boundary, whose edges are iso lines (exact on
  every kind, MK15 and MK15b).
- Fix: drop the hole rebuild and the FT5 wait; LO7 is then fully startable on analytic and NURBS
  faces. (It also removes a pcurve-fitting step from the work counts.)

### Minor

**19. `IO/threemf.rs:1049` is misdescribed.** §3.2: "an XML error ends reading and returns a
partial model as success". That line is in the `_rels/.rels` scan; on an XML error the root part
name stays the default `3D/3dmodel.model` (:1034). It is a swallow, but not a partial model. Fix
the text.

**20. `faceted_volume` belongs in `scx-mass`.** ME3 reads a `&Brep` and sums planar faces; it
needs nothing from meshes. `scx-mass` already has the signed volume (01:83). By real
dependencies it goes there, and `scx-mesh` calls it. Also "exact polygonal sum" is a floating sum
in a fixed order, not exact; say "closed form".

**21. The pin already has an exact `orient3d` to port.** ME1 adds "Shewchuk's adaptive method"
as new; the pin's reduction has `orient3` and `orient3_exact` on expansions
(`K/mesh_reduce/collision.rs:470, :497`) with tests (:799, :937). Port it next to `orient2d` in
`scx-num/src/predicates.rs` and keep its tests.

**22. TA1's scope and root method.** TA2 refuses walls that meet before the full height except
the named closings (apex, ridge), so TA1 needs the first event and those closings, not a general
offset with split events. Quadratic event heights have closed forms; research 71's certified
roots fit better than Krawczyk. Say which.

**23. LO9 should cite MK15b.** The dome's cap face is a NURBS face; its outline edges are iso
lines (exact) and its top is a pole. MK15b (built) makes NURBS faces by iso regions; say whether
its uv box takes a pole edge, or add that to LO9.

**24. 01's line counts are replaced but not its holds column.** §0 says the table replaces 01's
counts. 01:105 (local) should also gain "move faces' boundary"; 01:106 (mesh) "accepted by a
distance proof"; 01:108 (taper) "tapered extrusion" (and face draft, per Q2). §6.2 lists these;
make LY3 cite §6.2 so the builder edits all four columns.

**25. §6.1's "startable once a step-8 row lands" mixes LO8's line and arc case with its PK2 and
FT5 wait.** LO8's spline edges belong in "waits on step 5" only; the line and arc part waits on
LO1 alone. The table row says that; the list does not.

## Verdicts on the proposed 04 rows

| Row | Verdict | Reason |
|---|---|---|
| 1. Local operations are one rebuild (R11, R12) | **amend** | Drop "the result contract replaces the standing compare" or amend 04:106 (finding 2). State Q3's branch as the pin's patch method made exact, not "not ported" (11). Fillet identification: analytic kinds incl. sphere in step 8, stored definitions via BL19 after BL1, one API (1, 13); cite 04:112. Add a "change if" on LO10's refusal count. Name who owns the shared core with 80's OF3 (10). |
| 2. Mesh reconstruction by distance proof (R13, R14) | **amend** | The face-to-mesh side is a certified branch and bound, not closed form, with its own count (3). Reduction reports a certified upper bound or nothing (3). Add the weld rule (14) and the box-tree pair finding (12). |
| 3. Sheet metal keeps the typed core (R15) | **accept, with one amendment** | Sound and close to the pin. Amend: `scx-sheetmetal` depends on planar, algo and num, not make (9); crossings found by the box tree (12). |
| 4. Taper builds exactly | **amend** | Remove the false sign-loss claim and state the convention (7). Seams from the SSI's plane-cone section, not MK5 (5). Break-through by face-face intersection; cones `Unsupported` until that pair exists (6). |
| 5. Layers (LY3) | **amend** | One table of direct edges (4). Face draft in `scx-local`, no `taper → local` edge; if kept, taper is layer 10 (8). Sheet metal down to about layer 3 (9). Amend 01's added-edge paragraph (4). Keep LY3; 80's becomes LY4 (16). |
| 6. 3MF in `scx-mesh` within std-only libraries | **reject as written** | It narrows what the pin reads and writes (15), puts a container and XML parser in a geometry crate against 04 §1's split rule, and names fuzzing that `layers.txt` does not allow. Replace with: a separate `scx-3mf` crate at parity with the pin (deflate both ways, Production extension), a ruling on a fuzz crate class, not gating step 8. |

## Recommended answers to the open questions

- **Q1 (reblend):** agree that `scx-local::move_faces` does not reblend and refuses
  `TouchesBlend`. But 80 must add the move-with-reblend composition (translate and rotate, not
  only offset) to `scx-offset`, or the remedy text names an entry nobody plans (10). This matches
  80's OF6 placement.
- **Q2 (face draft home):** in `scx-local`, as a module beside the core it calls. No
  `taper → local` edge; `scx-taper` is the tapered extrusion only (8).
- **Q3 (heal crossing other faces):** accept the predicate-chosen BO12 branch, described honestly
  as the exact form of the pin's patch method; write the predicate down before LO5 starts; count
  how often the corpus takes it and its merge cost against `boolean_all` (11).
- **Q4 (port identify_fillet?):** do not port the iso-curve fits. Step 8 recognises exact analytic
  rounds (cylinder, cone, torus, sphere) by predicate. Stored-definition recognition and BL4's
  certificate join the same entry in step 9 through BL19 (1, 13).
- **Q5 (fit deviation a tolerance?):** no; accept as written. It bounds a distance between two
  objects and never widens coincidence, like the tessellation chord (04:206).
- **Q6 (widen reconstruction?):** accept: planes and cylinders in step 8; cones, spheres and tori
  a later row.
- **Q7 (3MF):** a separate crate at parity with the pin, written std-only, after a ruling on a
  fuzz crate class; not in `scx-mesh`, not gating step 8 (15).
- **Q8 (sheet from a body, folded solid):** accept; amend 01's wording in LY3, and drop the make
  dependency (9).
- **Q9 (roll K):** accept `RollNeutral { k }` defaulting to 0.5 with the DIN 6935 reason;
  results unchanged by default.
- **Q10 (2-D curves):** accept; keep them in `scx-sheetmetal` until a second caller.
- **Q11 (reduction deviation):** report a certified upper bound (both one-sided Hausdorff
  distances), as a typed option if it costs more than the reduction; never the removed-vertex
  distance alone, which is a lower bound (3).
- **Q12 (`largest_clear_angle`):** accept: a certified lower bound in the refusal's remedy, or
  dropped if it costs more than the draft.
