# 85. Shared rebuild helpers (`scx-rebuild`): deferred idea

Status: recorded 11-30 for a later revisit. Deferred by the owner on 11-30: finish the existing scx
work first. Nothing here is scheduled. When it is picked up, the first step is the design study RB10
(below), not code.

## 1. The question

Should scx provide helpers for building a feature timeline, so several CAD programs can share them
instead of each writing its own? The helpers in question are a dependency graph, parallel evaluation
and edit caching. The programs include SolidCraft and SurfaceCraft.

## 2. What already exists, or is being built (research 84)

- **Reuse of the prefix before an edit point** is the app timeline's job. Kernel determinism and
  immutable `Arc` bodies make it exact.
- **RB5** (merged 11-30): `Brep::content_hash` and `Brep::same_content`, plus the same pair on
  finished faces and edges.
  - An app can compare a rerun operation's output with its previous output. If they are equal, it
    keeps the old body, and downstream features whose inputs are otherwise unchanged keep theirs. This
    is early cutoff.
  - The hash only finds candidates; a full word compare decides. A hit is therefore bit-identical.
- **RB1–RB4, RB9:** memos that persist across rebuilds, evicted on rules that ignore what results
  contain.
- **RB6–RB8** are still queued: the operation memo in the feature layer, the interner, and per-use mass
  terms.

## 3. The proposal (working name `scx-rebuild`): a thin, opt-in crate

**In scx:**

- **Operation graph:** stable node ids. An edit marks downstream nodes dirty, and evaluation runs in
  dependency order. The crate is generic over a node trait and knows no app concepts.
- **Memo:** a node is skipped when its parameters and inputs compare equal. Propagation stops when its
  output is unchanged (`same_content`). Old results are kept or dropped by RB1's retention rules: last
  use and a size cap, never what they contain.
- **Deterministic parallel evaluation:** independent nodes run at the same time. Results, errors and
  work counts are identical to sequential evaluation, the same guarantee SK-arch gives sketch
  components. Two rules make that hold:
  - the error reported is the first in topological order;
  - each node is charged its own budget.
- **Lineage passthrough:** each operation's `Changes` (which output faces came from which input faces)
  are carried along, so an app can re-find a referenced edge after an upstream edit.

**Left in each app:**

- Feature definitions, parameters, UI, document format and undo.
- Naming policy: which entity an ambiguous reference means after an upstream edit. scx supplies lineage
  and geometric matching; choosing among the candidates is a product decision.

## 4. For and against

**For:**

- Several apps would otherwise each write this.
- Whether reuse is correct rests on kernel guarantees: determinism, content equality and budgets. That
  is easiest to keep right next to the kernel.
- A deterministic parallel scheduler is subtle; it is worth writing once.

**Against:**

- A generic graph may not fit every app's document model.
- SolidCraft already has a document layer, so adopting the crate means a switch-over.
- Mitigation: design against SolidCraft's actual timeline, and keep the crate generic over a node trait.

## 5. When revisited: RB10 design study

1. Read SolidCraft's document and timeline layer: how features, references and rebuilds work today.
2. Read the incremental and parallel build literature, for example salsa (red-green early cutoff) and
   "Build systems à la carte" (Mokhov, Mitchell, Peyton Jones). Read only permissively licensed code.
3. Propose the node trait, the memo key, the scheduler and the error and budget rules.
4. Run an adversarial review, then record proposed 04 rows.

Prerequisites: RB2–RB4 and RB9 merged; RB6 at least designed.

## 6. Related open item

Geometric equivalence ("the same shape built differently") is not covered. RB5 is exact content
identity only. A geometric comparison would let a rebuild with one-ulp drift, or a renumbered body,
still hit. It was offered 11-30 and is not scheduled.

## 7. Parallel span certificates (deferred 11-30)

The 11-30 gist review found no task for running span and gap certificates in parallel. 66 §15 sets the rule:
compute in parallel, commit serially, reduce in a fixed order so results are bit-equal at any thread count.
The `&Brep` and draft types are already `Send + Sync`. When revisited, measure which certificate batches
(the finish, the check, blend station proofs) are large enough to gain, then write rows. Deferred so the
existing scx work completes first.

## Native operations for external suites (12-02)

**Question.** What would a shared "case builder" helper crate have to hold to run BRepBench
(604 cases in 23 categories) and the CAD acid tests (11 tests, 72 stages)? Whatever such a
crate would hold beyond plain calls is a sign that scx lacks something natively, so each item
is placed in a kernel crate (or named missing) instead of being left in test glue.

**Sources.** BRepBench's SPEC and case files, its pin and OCCT runners (their helper modules
show what each kernel needed beyond its API, and the pin runner's list of workarounds names
what the pin lacked); the acid tests' TESTS.md and their pin harness; scx's own glue for both
(`scx-bench` examples `acid` and `bbench`, `benches/common/*_cases.rs`), and the public APIs
of the scx crates on main. Case counts come from a keyword pass over each case's text plus
the pin runner's calls for it, so they are rough (a case is counted once per operation it
uses; the operations overlap). Acid counts are stages.

**Status key.** N: native, one call. C: a few native calls, named. G: glue that belongs in a
kernel crate. M: a capability scx lacks. "pin" says whether the pin has it.

### Table

| # | Operation | BRepBench cases | Acid stages | scx today | Where it lands | Hours |
|---|---|---|---|---|---|---|
| 1 | Block, cylinder, cone, sphere, torus at a placement | 309 / 431 / 121 / 174 / 190 | 40 | N: `scx_make::{block, cylinder, cone, sphere, torus}` on a `scx_num::Frame` | - | - |
| 2 | Primitive along any axis (only origin and direction given) | 179 | 6 | G: every runner writes `frame(o, z, x)` and picks an x by hand | `scx-num`: `Frame::along(origin, z)` choosing a stable x (documented rule) | 1 |
| 3 | Ellipsoid, elliptic cylinder | 11 | 0 | C: sphere or cylinder, then `Draft::transform` with a non-uniform `Affine` (refit to exact NURBS) | stays C; an exact quadric constructor in `scx-make` only if a case needs the analytic surface (pin: none) | (4) |
| 4 | Boolean, two bodies and n-ary | 471 | 35 | N: `scx_boolean::{boolean, boolean_all}` | - | - |
| 5 | Split by a plane, keeping both | 30 | 4 | N: `scx_boolean::split` with `Tool::Surface` | - | - |
| 6 | Cut by a half-space (keep one side of a plane) | 58 | 2 | G: runners build a block "beyond" the body and subtract it | `scx-boolean`: `Tool::HalfSpace(Plane)` in `split`/`trim`, keeping the named side; no sized block | 2 |
| 7 | Rigid move and rotation of a finished body | 12 | 3 | C: `edit` + `Draft::transform(&Affine, &Document)` + `finish` | `scx-brep`: `Brep::transformed(&Affine, &Document) -> Result<Brep, _>` | 1 |
| 8 | Mirror copy | 6 | 2 | C: as 7 with `Affine::reflection`, then `boolean` | same helper as 7 | (in 7) |
| 9 | Uniform and non-uniform scale | 22 (3 non-uniform) | 1 | C: as 7 with `Affine::uniform_scaling` or a general map | same helper as 7 | (in 7) |
| 10 | Linear, grid, circular and path patterns | 32 | 6 | N: `scx_features::pattern` with `Layout::{Linear, Grid, Circular, Path}`; a pattern of a pattern (acid-8) is C, two calls | - | - |
| 11 | Hole, pocket, boss, cut-extrude | (in 4) | 12 | N: `scx_features::{hole, pocket, extrude_cut}` | - | - |
| 12 | Extrude and revolve a region | 101 / 135 | 10 | N: `scx_make::{extrude, revolve}` | - | - |
| 13 | Extrude or hole up to a face | 36 | 0 | N: `scx_features::{extrude_to_next, to_next}` | - | - |
| 14 | Revolve up to a face; revolve of a profile across its axis | 2 | 0 | M (pin: neither) | `scx-features`: an `UpTo` end for the turned feature; across the axis refused by name until built | 6 |
| 15 | Profile shapes: rectangle, polygon, slot, rounded rectangle, disc, arc chain | 319 + 107 | 4 | G: every runner has its own `rect`, `polygon`, `slot`, `l_outline` over `Segment` | `scx-planar`: a `shapes` module returning `Region` (see proposals) | 4 |
| 16 | Open spline through points | 55 | 0 | N: `scx_nurbs::fit::interpolate` (end conditions) | - | - |
| 17 | Closed C2 spline through points, chord-length (acid-2 outline) | 3 | 1 | M (pin: built in the harness) | `scx-nurbs` `fit`: `interpolate_periodic`, chord-length parameters by default | 4 |
| 18 | NURBS and patch sheets, solids from nets | 53 | 0 | N: `scx_make::{nurbs_sheet, nurbs_solid, coons, gordon, n_sided}` | - | - |
| 19 | Sheets from polygons, sewing | 69 | 0 | N: `scx_make::{sheet, polyhedron}`, `scx_stitch` | - | - |
| 20 | Sweep along a path, mitred corners | 30 | 0 | N: `scx_make::sweep` (corner section in the bisecting plane) | - | - |
| 21 | Helix and thread | 25 | 1 | N: `scx_make::screw` | - | - |
| 22 | Loft: ruled, to a point, guided, two rails | 14 | 1 | N: `scx_make::{ruled, loft, loft_to_point, loft_guided, loft_rails}` | - | - |
| 23 | Loft along four guides; corner paired with a side or arc | 5 | 0 | M (pin: neither) | `scx-make` `loft`: guide count from the input, a typed pairing | 8 |
| 24 | Swept volume of a solid, sliding or turning | 69 | 0 | N: `scx_make::sweep_solid` with `Motion::{Translate, Turn}` (planar and quadric routes) | - | - |
| 25 | Swept volume of a solid on a screw (hobbing, cut threads, cnc cutters) | 33 (+5 cnc) | 0 | M: `Motion::Screw` refused as `SweepSolidUnsupported::Screw` (pin: no sweep of a solid at all) | `scx-make` `sweep_solid`: the screw route (envelope of a helicoidal motion) | 24 |
| 26 | Draft about a neutral plane | 18 | 3 | N: `scx_local::draft_faces` (planar, cylinder, cone) | - | - |
| 27 | Draft that breaks through a neighbour | 2 | 1 | M: refused by name | `scx-local` draft: re-trim against the neighbour as `move_faces` does | 8 |
| 28 | Shell open or closed, offset with join | 76 / 125 | 8 | N: `scx_offset::{shell, offset_faces}` with `Join::Round` | - | - |
| 29 | Shell, offset and thicken refusals (CO10b/c causes) | about 90 | 0 | M: named refusals, filed as CO11-CO21 | `scx-offset`, per those rows | (rows) |
| 30 | Thicken a sheet | 24 | 0 | N: `scx_offset::thicken` | - | - |
| 31 | Thicken with rounded edges, or a closed sheet | 3 | 0 | M (pin: neither) | `scx-offset` `thicken`: `Join::Round` at the free edges; a closed sheet as a two-sided shell | 6 |
| 32 | Fillet: one edge, a tangent chain, a loop | 267 | 9 | N: `scx_blend::{Chain::new, blend}` | - | - |
| 33 | Chamfer, equal and two-distance | 58 | 1 | N: `scx_blend` `Chamfer` | - | - |
| 34 | Flat chamfer corner; variable chamfer | 4 | 0 | M (pin: neither) | `scx-blend`: a corner rule and a law on `Chamfer` as `EdgeLaw` has | 8 |
| 35 | Conic or elliptic-section round; varying rolling-ball round | 5 | 0 | M: refused as `blend_rolling_ball_law` (pin: no conic blend) | `scx-blend`: section kinds beside the circle | 16 |
| 36 | Move faces, delete faces, delete rounds | 84 | 0 | N: `scx_local::{move_faces, delete_faces, blend::remove}` | - | - |
| 37 | Select edges or faces by geometry: through a point, nearest, at a height, the rim loop, the tangent chain, all faces of one surface | 371 | 25 | G: primitives are N (`scx_bodyq::{pick_at, face_chain, faces_on_one_surface}`, `scx_blend::Chain`), but every runner wraps them in its own `at`, `edges_through`, `edges_at_height`, `faces_nearest`, with its own aperture and tie rule | new crate `scx-select` (see proposals) | 10 |
| 38 | Validity and closedness | 604 | 72 | N: `scx_check::contract` | - | - |
| 39 | Volume, area, centroid | 604 | 72 | N: `scx_mass::{volume, area, mass}` | - | - |
| 40 | Inside/outside probes | 0 | 60 | N: `scx_bodyq::classify_point` | - | - |
| 41 | Body count | 0 | 72 | C today: count the shells that bound a region of the `Brep` | `scx-bodyq`: a native census (solids, shells, faces, edges, vertices), see proposal 5 | 2 |
| 42 | Interference and contact of two bodies | 0 | 1 | N: `scx_bodyq::contact` | - | - |
| 43 | STEP write; STEP read of a reference | 604 / 8 | 0 | N: `scx_step` write and read | - | - |
| 44 | Mesh and STL (BRepBench's fallback grade) | 604 | 0 | N: `scx_tess::tessellate`, `scx_mesh::stl::write` | - | - |
| 45 | Named stages, reuse of a stage, measure and grade | runner | runner | G: split three ways (proposal 5) | stages: `scx-features` and `scx-fates`; measure: `scx-bodyq` report; grade: each runner | 6 |
| 46 | Assembly joints, gear motion (acid-11) | 0 | 2 | out of scope: no kernel operation | runner says `lacks:` by name | - |

**Counts.** N 26, C 5, G 5, M 9 rows; row 46 is out of scope. Every operation a case uses has
a native or composed path except the M rows; the G rows are code each runner writes again,
which is the sign they belong in a crate. By cases, the G rows touch far more than the M rows:
selection (371 BRepBench cases, 25 acid stages) and profile shapes (about 400) against the
screw swept volume (about 38) and the other M rows (2 to 5 cases each, apart from the
filed offset refusals).

### Crate proposals

**1. `scx-select`, a new crate: selection by geometry.** Scope: typed queries that name the
edges and faces a feature acts on, from geometry alone. A `Query` is a value
(`Through(Point3)`, `Nearest(Point3)`, `AtHeight { axis, value }`, `OnSurface(FaceId)`,
`Loop { face, side }`, `TangentChain(EdgeId)`, `Kind(SurfaceKind)`, combinators `And`, `Or`,
`Not`), and `select(&Brep, &Query, Tolerance) -> Result<Selection, SelectError>` gives the
entities in a stated order. `SelectError` names `Empty`, `Ambiguous { candidates }` (two at
the same distance) and `NotATangentChain`, so a case never takes "the first hit" silently. It
builds on `scx-bodyq` (`pick_at`, `face_chain`, `faces_on_one_surface`, `classify_point`) and
`scx-blend::Chain`, and adds no geometry of its own.
- *For.* 371 of 604 BRepBench cases and 25 acid stages pick something, and every runner (the
  pin's, OCCT's, scx's two) rewrites the same predicates with its own aperture and tie rule.
  Selection is what a feature tree replays against a changed body, so a typed query that
  refuses an ambiguous pick is a kernel concern, not a test one. A crate keeps `scx-bodyq`
  (point and pair queries) from growing a query language, and lets a caller depend on
  selection without blending.
- *Against.* It could be a `select` module in `scx-bodyq`, which already owns `pick_at`; a
  new crate is one more manifest and one more public surface to keep stable.
- *Adversarial check.* Is this just test convenience? No: the ambiguity refusal is behaviour
  the glue gets wrong today (`at()` takes the first hit inside a 1e-6 aperture, so a pick on
  a shared edge depends on face order). Would a module do? Yes if only point picks were
  needed; the tangent-chain and loop queries need `scx-blend`, which `scx-bodyq` must not
  depend on, so the crate boundary is the dependency boundary. Verdict: crate.

**2. Profile shapes: a `shapes` module in `scx-planar`, not a crate.** Scope: functions that
return a `Region` (or `Loop2`): `rectangle(centre, size)`, `rounded_rectangle(.., radius)`,
`polygon(&[Point2])`, `regular_polygon(centre, r, n)`, `slot(a, b, width)`, `disc(centre,
r)`, `arc_chain(&[ArcStep])` (lines and tangent arcs), and `spline_outline(&[Point2])` once
row 17 exists. Each returns `Result<Region, ShapeError>` naming the degenerate input (zero
size, radius too big for the corner, self-crossing outline).
- *For.* About 400 BRepBench cases and 4 acid stages draw one of these, and four runners
  each carry their own. They are planar constructions over `Segment` and `Region::new`, which
  is what `scx-planar` already owns; the checks (a corner radius that fits, a non-crossing
  outline) are planar geometry.
- *Against.* A separate `scx-sketch` crate would leave room for constraints later.
- *Adversarial check.* Does it need a crate to avoid a cycle or to hide a mechanism? No: it
  depends only on `scx-planar` types. A constraint solver, if ever wanted, is a different
  scope and can be its own crate then; naming one now would be a crate with five functions.
  Verdict: module.

**3. `Brep::transformed` in `scx-brep`, and `Frame::along` in `scx-num`.** Rows 2 and 7-9 are
one call each wrapped in an edit session; the wrapper is the same in every runner. Both go
beside the types they act on. *Against:* the edit session exists so a caller can batch many
changes; a one-shot method hides that. *Check:* the method is three lines over public calls,
so the mechanism stays exposed; it is a convenience the docs point at, not a replacement.
For `Frame::along` the chosen x must be documented and stable (the smallest component of z
picks the world axis), since seam placement follows it and a later change would move seams.

**4. `Tool::HalfSpace` in `scx-boolean`.** A half-space cut is a split keeping one side. The
glue's sized block "beyond" the body is a guess at the body's extent that fails silently if
the block is too small. *Against:* `split` plus dropping a piece already does it. *Check:* the
split route needs the caller to tell the pieces apart by a probe, which is selection again;
a typed side (`Keep::Below(Plane)`) removes the probe. Small enough to take.

**5. The case builder's residue is library behaviour, not test infrastructure (revised 12-02,
owner's review).** The first draft put naming stages, reusing a stage, measuring and grading in
a `case` module of `scx-testkit`. That was wrong. If two outside suites and our own tests all
need a behaviour, an application needs it too, and `scx-testkit` is the wrong home: it holds
truth references for tests (exact arithmetic, seeded generators), and no library or runner
should depend on a test oracle. The residue splits three ways:
- *Measure* (volume, area, centroid, validity, shell and solid census, probes): a body report
  any caller can ask for, the same one an application's properties panel shows. The parts are
  native (`scx_mass`, `scx_check::contract`, `scx_bodyq::classify_point`); the census is
  added to `scx-bodyq` (row 41) with a one-call report beside it.
- *Stages* (a named result, an earlier result reused by a later step): a sequence of
  operations whose intermediate bodies keep their identity. That is what `scx-features`
  (features compose core operations) and `scx-fates` (history across a chain of edits)
  already are. Any part a runner still needs is a missed feature or fates API, to be built
  there.
- *Grade* (a suite's manifest, its tolerances, refused ranked above wrong, its output
  format): specific to one suite, so it lives in that suite's runner, outside the kernel.
*For:* every piece lands where an application would look for it; a runner is then thin glue
over public API, which is the test that the API is complete. *Against:* a census and a report
are a small addition to `scx-bodyq`'s scope (point and region queries). *Check:* if a runner
ever holds geometry or topology logic, that is a missed G row; move it to its owning crate.
Verdict: no `case` module and no new crate. A census and report in `scx-bodyq`, stage gaps in
`scx-features`/`scx-fates`, grading per runner.

**M rows land in their owning crates** (table column); none needs a new crate. The screw
swept volume (row 25) is the only large one, and it is the one most of BRepBench's swept
category waits on.

### Order (cases unlocked per builder-hour)

1. `Brep::transformed` and `Frame::along` (rows 2, 7-9): 2 h; touch about 210 cases and 12
   acid stages (no new capability, removes glue from all of them).
2. `Tool::HalfSpace` (row 6): 2 h; about 58 cases, 2 stages.
3. `scx-planar::shapes` (row 15): 4 h; about 400 cases, 4 stages.
4. `scx-select` (row 37): 10 h; 371 cases, 25 stages; first new crate.
5. Periodic chord-length interpolation (row 17): 4 h; 1 acid stage (acid-2, which every later
   acid-2 stage builds on) and about 3 cases.
6. `scx-bodyq` census and body report (rows 41, 45): 2 h; every stage and case is measured
   with it. Stage gaps in `scx-features`/`scx-fates` are found and filed when a runner is built.
7. Revolve up to a face (row 14): 6 h; 2 cases.
8. Thicken with rounded edges or a closed sheet (row 31): 6 h; 3 cases.
9. Draft break-through (row 27): 8 h; 2 cases, 1 acid stage (acid-7).
10. Flat chamfer corner and variable chamfer (row 34): 8 h; 4 cases.
11. Four-guide loft and corner pairing (row 23): 8 h; 5 cases.
12. Conic and varying rolling-ball rounds (row 35): 16 h; 5 cases.
13. Screw swept volume (row 25): 24 h; about 38 cases. The largest single unlock, but the
    costliest per case; take it when the swept category is the next score to move.

The offset, shell and thicken refusals (row 29) are already filed as CO11-CO21 and keep their
own order there. Items 1-4 are about 18 h and remove almost all of the glue a case builder
would hold; with item 6, a runner for either suite is thin glue over public API plus that
suite's own grading.

## Planar regions touching each other at a point (deferred 12-05)

Two separate profile regions that meet only at a point (two squares corner to corner) extrude to
one solid touching itself along a line, the same four-fin form PF1155 builds for a pinched region.
The pin refuses this (`RegionsTouch`), so it is beyond parity. Ruled 12-05 with PF1155: recorded
here, not as a row. When revisited: reuse PF1155's pinched type and shared touch predicate, and
build through the same writer.
