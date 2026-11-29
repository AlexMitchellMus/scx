# Review of 79 (Layer 4: `scx-sketch`, `scx-teeth`, `scx-dxf`)

Adversarial review of `docs/research/79-layer4-sketch-teeth-dxf.md` at 7177c0ed. It is checked
against 04 §1, 01 (crate rows, layer graph, step 5), 75 (the template), 05, `crates/scx-planar`,
`crates/scx-num` and the pin.

Pin paths are relative to the pin checkout:

- `K/` = `solidcore/crates/solidcore/src`
- `O/` = `solidcore/crates/solidcore-ops/src`
- `crates/io`, `crates/sketch`, `crates/engine` = the application crates at the pin root

Every file:line below was read at the pin with grep, sed or wc. Nothing was built and nothing
was downloaded.

Counts: **4 blocking, 14 should-fix, 7 minor.**

## 1. Findings

### Blocking

**1. The move of `round_face`, `seat` and `shaft_spline` planning to `scx-features` is wrong on
three counts (Q5, TE7, 04 row 2).**

- *Already ported.* `round_face` is already in `crates/scx-bodyq/src/round_face.rs`. That file
  holds `SeatFrame`, `into_seat`, `extent_in`, `past_end`, `whole_band` and `grow_block`. It was
  built by BW11 (74 §34), and 01:229 assigns `round_face` to `scx-bodyq`. 79 §3.6 ("What is
  already here") does not mention it. TE7 would assign a second home to a module that already
  has one.
- *They do not read bodies.* 04 row 2 justifies the move with "They read bodies". The pin's own
  module docs say otherwise:
  - `K/teeth/round_face.rs`: "The body itself is not read here. A caller that holds it
    (`solidcore-ops`) answers probes".
  - `K/teeth/seat.rs`: "A round face is plain numbers ([`RoundFace`])".
  - `K/teeth/shaft_spline.rs`: the planning half "knows numbers and outlines, not a body, a
    command or a cut".
- *`scx-features` computes no geometry.* 01:128 defines it as feature compositions that
  "compute no geometry itself". Yet the planning and seat code computes geometry: sections,
  seat frames and gaps. Moving the planning there breaks the 01 row that 79 is amending.
  (Corrected during the 79 revision: `O/shaft_spline.rs`'s `cutter_section`, `space_section`,
  `off_cylinder` and similar entries are thin wrappers that call `kernel::seat` and
  `kernel::section`, e.g. :159, :182, :216. The geometry is in the kernel `teeth` module, so
  the conclusion stands.)

*Fix.*

- The seat and round-face geometry stays in `scx-bodyq`, where it already is.
- `shaft_spline` planning stays in `scx-teeth`. That is numbers to a plan, the defaults, and the
  2-D sections.
- `scx-features` only composes the cut (`O/shaft_spline.rs`'s body-touching half, 01:245).
- TE7 becomes: "01: `scx-teeth` row unchanged except the line count; note that `round_face` is
  in `scx-bodyq`". Then recount the "~6,900 lines" with `shaft_spline` included.

**2. The case for evaluating `inv` and `u - atan u` "without cancellation" is wrong for `f64`,
and the series as proposed is not certified (§3.3, R6, TE1, 04 row 1).**

The f64 cancellation does not reach any output:

- `K/teeth/involute.rs:42` computes `inv(a) = a.tan() - a`.
- `base()` limits the pressure angle to [1°, 50°], so a ≥ 0.01745 rad.
- At those angles `tan a - a` loses about log10(3/a²) ≈ 4 digits *relative to inv*. Its
  *absolute* error stays about eps·a.
- `inv` is only ever summed with `s/(2r)`, which is O(pi/z): `half_angle` at `involute.rs:544`
  and `half_at_base` at `involute.rs:1017`. So that absolute error is absorbed below the rounding
  of the sum.
- No output coordinate moves beyond rounding.
- 79's example "a = 1e-3 loses 6 digits" lies outside the pin's domain. So does TE1's test at "a
  from 1e-8".
- The same holds for `roll - roll.atan()` (`involute.rs:91-98`) and for `HubFlank::point`
  (`involute.rs:932-935`): the result is added to `half_at_base`.

The series is not certified as written:

- The atan series `u³/3 - u⁵/5 + …` alternates, so the first omitted term bounds it for |u| < 1.
  That part is fine.
- The tan series `a³/3 + 2a⁵/15 + 17a⁷/315 + …` has positive coefficients, so it does not
  alternate. Truncating it needs an explicit tail bound, for example from the Bernoulli-number
  form with |a| < pi/2. 79 gives none, and "a threshold chosen by a written rounding bound" names
  no bound.

The real value lies elsewhere: interval tightness.

- Over `Ivl`, `tan a - a` and `u - atan u` suffer dependency blow-up. Near the base circle
  (u → 0) the enclosure width is O(w), not O(u²w).
- That widening is what makes a Krawczyk join (TE2) or a separation proof slow to converge.
- So the series earns its place in the generic `T: Trig` evaluator, not in `f64` accuracy.
- Over `Ivl` the choice between series and closed form must be made from `ends()`. Either branch
  is sound, so the choice affects tightness only, never soundness.

*Fix.*

- Restate row 1 and §3.3 as "tight enclosures near the base circle", not "without cancellation".
- Keep `fmath` `tan - a` for `f64` constants.
- Use the alternating atan series (and a tan-series form with a written tail bound) in the
  generic evaluator, with the branch decided from `ends()`.
- Drop R6's `better` label for these two quantities. The f64 outputs agree with the pin to
  rounding, so there is nothing for a difftest to call better.
- TE1's `inv` test runs over [1°, 50°], plus whatever wider domain Q-row decisions admit.

**3. Five "start-now" tasks (dependency "—") need work that does not exist (§5).**

- **SK1** says `Grad<N>` implements `Ring` and `Trig`. But `Trig: Ranged`
  (`scx-num/src/trig.rs`), and `Ranged` requires `ends`, `clip`, `join`, `undefined` and `gap`.
  Those mean nothing for a forward dual.
  - Either `scx-num` first splits `Trig` from `Ranged` (an `scx-num` API change, which touches
    the `Ivl`, `Jet2` and `f64` impls and every `T: Trig` caller), or `Grad` fakes `Ranged`.
  - The split is a prerequisite task and is not listed.
- **SK2** says "move `scx-num/src/math.rs:1089-1290` into `scx-sketch`". Two problems:
  - Part of it is already done. `three_point_circle_2d` is already exact (expansions, one
    rounding, sweep `2 atan2(|a×b|, -(a·b))`, no `asin`). It is recorded as
    `pin_defects::three_point_circle_2d` in `scx-difftest`.
  - The move breaks layering. `crates/scx-algo/tests/xplat_pin.rs` calls `circumcentre_2d` and
    `three_point_circle_2d`. `scx-algo` sits above `scx-planar` and below the new crate, so it
    cannot dev-depend on `scx-sketch` (layers.txt: no upward edges, dev included).
- **DX3** ports `K/prism/arc_conversion.rs`. That file imports `profile::{Loop2, Seg2,
  MAX_BEZIER_DEGREE}` and `recognition::{conic_ellipse, loop_circle, loop_ellipse, …}`. 01
  assigns loop recognition to `scx-planar`, but there is none in the repo. DX3 depends on a
  recognition-and-profile port that no task lists.
- **DX2** needs two things that do not exist:
  - an elliptical arc type: `scx-planar` has `Segment` = Line / Arc / Circle and `Curve2` = Line /
    Conic / Bezier, and no `EllipseArc2`;
  - degree-argument trig: DXF ARCs store angles in degrees and no endpoints, and `fmath` has no
    `sind`/`cosd`.

  Without exact quadrant values, `ARC 0..90` does not end exactly on its neighbour LINE.
  `Region::new` decides closure on the exact points given, so the loop does not close.
- **DX1** asks for "a fuzz target from testkit generators (01:1288)". There is no fuzz harness
  in the repo, and `[external]` in layers.txt is empty, so cargo-fuzz or libfuzzer cannot be
  added without an owner decision.

*Fix.*

- Add a prerequisite row for each gap:
  - the `Trig`/`Ranged` split (or a narrower `Elem` trait that `Grad` implements);
  - a decision to keep the `_2d` helpers in `scx-num` and re-export them;
  - the recognition and profile port;
  - `EllipseArc2` plus degree trig in `fmath`, with exact multiples of 90°;
  - a fuzz-harness decision, or a seeded-random property test instead.
- Mark SK1, SK2, DX1, DX2 and DX3 as blocked on those rows.

**4. TE2's equation `g(phi)` is undefined on part of its domain, and the exact pieces have no
consumer that accepts them (TE2, 04 row 1).**

- `g(phi) = angle(F(phi)) - half(|F(phi)|)` uses `half_angle`, which is `None` below the base
  circle (`K/teeth/involute.rs:544`). The fillet `F(phi)` passes below the base circle exactly
  in the undercut cases that TE2 targets.
  - The pin copes by scanning a predicate with `STEPS = 4096`, bisecting 200 times, and checking
    closure to `1e-9*(1+r)` (`involute.rs:558-588`).
  - A Krawczyk on `g` over `Ivl` meets an undefined `g` on any box that straddles `r = rb`.
  - Formulate it instead as the 2×2 system `fillet(phi) = flank(v)`: both curves are defined
    everywhere on their parameter boxes, and Krawczyk applies.
- The exact pieces have nowhere to go.
  - `scx-planar`'s `Region` and `Segment` take lines, arcs and circles only.
  - Research 77 plans `scx-surface` `Procedural` with a NURBS net (an extrusion of a NURBS
    generator).
  - So a gear body carries a fitted flank whatever `scx-teeth` stores.
  - Row 1 says "exact" without saying where exactness stops or who takes a `CurveFn<2>`. Without
    a consumer the "views with bounds" are the only thing any caller can use, and the row's
    claim is hollow.

*Fix.*

- TE2: Krawczyk on `fillet(phi) - flank(v) = 0` in (phi, v). Prove `NoJoin` by excluding every
  box.
- Row 1: add "exact in 2-D; bodies take the `nurbs` view with its recorded bound (77) until a
  procedural 2-D curve is accepted by `scx-planar`".

### Should-fix

**5. The degeneracy claim about `point_on_line` is false, and a NaN path is missed (§2.2).**

- 79 §2.6 proposes "the unnormalised cross product scaled by `|b-a|` once, so it stays defined
  … as `|b-a|` goes to 0 (the residual then measures distance to `a`)". That is false.
  - The unnormalised cross product `(p-a)×(b-a)` goes to 0 as `b → a`, whatever `p` is. The
    residual vanishes, so the constraint is satisfied by any point, rather than measuring
    distance to `a`.
  - The pin's form, `(p-a)×d / max(|d|, 1e-12)` (`K/eval/constraint.rs:259-264`), has no limit
    either: its value depends on the direction from which b approaches a.
- `circumcenter` and `circumradius` have no guard. `point_on_circle`'s doc says "collinear
  circle points yield nonfinite residuals, which the caller's solver rejects". That is a NaN
  residual path that 79's "no NaN residuals" ruling must name.
- `O/constraint.rs:22` returns `vec![T::num(f64::NAN)]` for malformed operands. SK1 cites this
  one.

*Fix.* List both cases as typed `Degenerate`. Coincident line points have no residual limit, so
that case is a refusal of the constraint, not a value.

**6. "Transliterated with pin epsilons" overstates what is in `scx-num` (§2.5).**

- `three_point_circle_2d` is already exact. It is recorded as a pin defect
  (`scx-difftest` `pin_defects`).
- Only the other `_2d` helpers keep the pin's `1e-9`/`1e-12`/`1e-6` (verified at `K/math.rs:1143`,
  `:1170`, `:1177`, `:1197`, `:1209`, `:1233`, `:1269`, `:1286`; the `asin` clamp at `:1237`).

*Fix.* Say which helpers remain, and build SK2 on the existing exact one.

**7. Replacing `bound.rs` with `Trig` over `Ivl` changes what the proof rests on (§3.7).**

- `K/teeth/bound.rs` encloses sin, cos and atan with its own rounded series, which is proved.
  Platform functions only nominate points.
- `scx-num/src/trig.rs` says `Ivl` soundness "rests on fmath's accuracy, which is measured, not
  proved".
- Research 70 carries proofs for `fmath`'s correct rounding. Either `trig.rs`'s sentence is
  stale or the `Ivl` impl does not use those proofs.

*Fix.* Settle which one is true before TE1 drops `bound.rs`. If `Ivl` is only measured, the
replacement weakens the fillet-separation proof, and 79 must say so.

**8. DXF loop assembly is missing (§4).**

- `crates/engine/src/cmd/sketch_import.rs` joins ends within a `tolerance` (default 1e-4 mm,
  clamped to 1e-9..10). It also runs Douglas-Peucker `simplify`, scaling and placement.
- Real DXF files do not close exactly, and `Region::new` needs exact joints. So "the reader
  refuses nothing valid" leaves every caller to rebuild end-joining.
- Under 04 "library exposes all mechanisms", that is a mechanism, and it belongs in the library.

*Fix.* Add a join step, in `scx-planar` or `scx-dxf`, with the gap as an explicit input
(resolution-based by default) and each join reported. Treat simplify the same way, as an option.

**9. Two different `bulge_arc` functions are conflated (DX3).**

- `K/prism/arc_conversion.rs:1152` refuses `b.abs() > 1.0`. That is a writer-side helper (used
  at `:836`, `:1221` and in `dxf_out.rs:429`). A bulge above 1 (more than 180°) is valid DXF.
- The reader's helper is `crates/io/src/sketch2d.rs:65`. It handles any bulge, turns
  `|b| < 1e-12` into a line, and returns `None` for chords shorter than `1e-12`.

*Fix.*

- DX2 takes the reader's semantics, with no refusal above 1.
- The `1e-12` line cut-off becomes "exactly zero gives a line".
- A degenerate chord becomes a typed refusal.
- DX3's helper stays writer-side.

**10. Elevation and thickness are not addressed (§4.2, row 5).**

- The application refuses group codes 30 (elevation) and 39 (thickness): tests at
  `crates/io/src/dxf.rs:2430` and `:2855`. OCS defaults are at `:826`.
- Row 5 says "refuses nothing valid" but does not say what becomes of these.

*Fix.* Return elevation as a z offset and thickness as an attribute (an extrusion request), and
never refuse either.

**11. Text encoding is not mentioned.**

Files before R2007 are code-page encoded (`$DWGCODEPAGE`). Layer, block and text names are not
UTF-8. A zero-copy tokenizer that hands out `&str` will either refuse valid files or corrupt
their names.

*Fix.* Tokens are bytes. Decode names by the header's code page, or return them raw with the
code page.

**12. `$INSUNITS` code 4 is listed as a failing default, but it is correct (§4.2).**

- `crates/io/src/dxf.rs:69-78` maps 1 → 25.4, 2 → 304.8, 5 → 10, 6 → 1000, and everything else
  → 1.0.
- Code 4 is millimetres, so 1.0 is right. The defect is the *other* codes (0, 3, 7–20) silently
  becoming mm.

*Fix.* Correct the list. Q10's `Unitless` answer stands.

**13. Q1's port list for the solver is incomplete (§2.1, SK3).**

- `crates/sketch/src` also holds:
  - `decompose.rs` (1103 lines), `loci.rs` (1393) and `construct.rs` (351): constructive
    elimination before LM;
  - `profiles.rs` (3704): finding loops in a sketch.
- `solver.rs`'s module doc says "small steps preferred" and uses exact elimination through
  `pinned`. Least motion is a solver mechanism, not UI policy.
- SK3 as one row covers about 10k lines.

*Fix.* If Q1 is yes, split SK3:

1. LM core with exact Jacobians;
2. decomposition and constructive elimination;
3. least-motion objective;
4. profile and loop finding (which may belong in `scx-planar`).

**14. There is no capability ledger like 75 §1.3.**

Without one, pin functionality goes unmapped. Examples:

- `O/dxf/import.rs`'s `scale_point`, `collapsed_coordinate` and `ellipse_support`;
- the ops `shaft_spline` pub functions (finding 1);
- `K/teeth/outline.rs`'s `Piece::Spline { degree, knots, control }` variant (`:31` onward);
- the application's `crates/sketch/src/offset.rs` (475 lines).

*Fix.* Add the ledger table: pub item, pin location, scx home or "dropped because".

**15. Code derived from the application needs a licence rule.**

- The application workspace is "MIT OR Apache-2.0". Its root also carries `LICENSE-BRAND` and
  `THIRD-PARTY-LICENSES`.
- SK3, DX1, DX2 and DX4 port from `crates/sketch` and `crates/io`, not from the kernel.
- 06 covers derivation headers for files from solidcore only.

*Fix.* Add a 06 line for application-derived files: header naming the source path, Apache-2.0
chosen from the dual licence. Also confirm that no file ported is under `LICENSE-BRAND`.

**16. The corpus licence risks are understated (§4.7, row 7).**

- *ezdxf and `dxf` crate test files.* A project's licence covers files the project wrote. Test
  directories often hold user-submitted or vendor-produced drawings of unknown origin.
  Provenance must be checked per file, not per repository.
- *FreeCAD and LibreCAD output.* "Files we write are ours" holds for geometry, but exporters can
  embed header and template content from bundled resources: style tables, linetype and hatch
  definitions copied from GPL template files.
  - Check each exporter's output for template-sourced sections, or strip to the entity section.
  - Installing those packages is a system-package install and needs approval first.
- *"NIST or other public-domain sets".* No such DXF set is named. Do not plan on it.
- *The 50-digit reference for TE1.* No source or tool is named. It needs one, with a licence.

*Fix.* Amend row 7: provenance recorded per file, exporter output checked for template content,
and no tooling installed without approval.

**17. The pressure-angle domain is a refusal that needs an argument.**

- `TeethRefusal::OutOfRange { low, high }` carries the pin's [1°, 50°] (`base()`) and its
  `MAX_TEETH = 2000`, `MAX_CURVE_POINTS = 50,000` and `MAX_OUTLINE_POINTS = 8e6`
  (`K/teeth/teeth.rs:165-172`).
- Under 04 "valid input never refused", work caps belong on the Budget, not in refusals.
- The angle limits must be justified as geometric (for example, a tooth that does not exist),
  not as habit.

*Fix.* Move the counts to the Budget. Keep only geometric refusals, each with the cause that
makes it so.

**18. 01's dependency rows disagree with the code.**

- 01 says `scx-planar` depends on `curve`. In fact `crates/scx-planar` depends on `scx-algo` and
  `scx-num` only.
- 79's dependency columns ("teeth → num, nurbs, planar"; "dxf → num, planar, nurbs") are fine
  under layers.txt.
- But if TE7 amends 01 anyway, it should fix the `scx-planar` row in the same edit.

### Minor

19. R1 credits the orientation and in-circle predicates to `scx-planar`. They live in
    `scx-num/src/predicates.rs`.
20. §3.7 and SK1 write `UnitVec3<T>`, but `UnitVec2`/`UnitVec3` are not generic (`UnitVec3(Vec3)`).
    Only `Vec2<T>`, `Point2<T>`, `Vec3<T>` and `Point3<T>` are generic.
21. `plane_reversed` (`K/eval/constraint.rs:288-292`) is `f64`-only, not generic as §2.1 implies.
22. `Piece::Curve { points }` is at `K/teeth/outline.rs:59`, not `:32`. The enum starts at `:31`.
23. The application sketch count is 51,159 `.rs` lines by `find … | xargs wc -l`. 79 gives
    51,908. Say how it was counted.
24. §2.4 says per-constraint seeding "is what `AS/wire_dual.rs` does". That file only re-exports
    the kernel `Dual`. The seeding is in `crates/sketch/src/wire_solve.rs:797-839`.
25. `plane_angle_residual` returns a `Vec` whose length depends on the branch (switch at
    `pi/2 - 1e-9`). That is the deeper defect behind "has one shape". Name it.
## 2. Verdicts on the proposed 04 rows

1. **Tooth flanks and fillets are exact.** *Amend.*
   - Drop "without cancellation" as an `f64` claim; the motive is enclosure tightness
     (finding 2).
   - State that exactness is 2-D and that bodies take the bounded `nurbs` view (finding 4).
2. **`scx-teeth` is outlines only.** *Reject as written.*
   - `round_face`/`seat` are already in `scx-bodyq`, and they read no body.
   - `shaft_spline` planning computes geometry, which `scx-features` must not (finding 1).
   - The `fit.rs`/`bspline.rs` → `scx-nurbs` part is acceptable as its own row. The `bound.rs`
     part is acceptable only once finding 7 is settled.
3. **Sketch residuals are written once over `Trig`.** *Amend.*
   - It needs the `Trig`/`Ranged` split or a narrower trait (finding 3).
   - Degenerate rows (coincident line points, collinear circle points) become typed refusals
     with no value (finding 5).
4. **Sketch arc arithmetic returns typed refusals.** *Amend.*
   - Keep the helpers in `scx-num` (or re-export them), since `scx-algo`'s xplat test uses them.
   - Build on the already exact `three_point_circle_2d`.
   - The refusal bands are decided by `orient2d` (finding 3, finding 6).
5. **The DXF reader refuses nothing valid.** *Amend.* Add:
   - elevation and thickness (finding 10);
   - code-page names (finding 11);
   - bulge above 1 (finding 9);
   - degree trig with exact quadrants and an elliptical arc type (finding 3);
   - the join step as a library mechanism (finding 8);
   - the correct `$INSUNITS` table (finding 12).

   Reading binary DXF is fine.
6. **Arc conversion lives in `scx-planar`.** *Accept with amendment.* It depends on the
   recognition-and-profile port (finding 3). Keep the writer-side `bulge_arc` distinct from the
   reader's (finding 9).
7. **The DXF corpus.** *Accept with amendment.*
   - Record provenance per file, not per repository.
   - Check exporter output for template content.
   - Install no tool without approval.
   - Name a source for the 50-digit reference (finding 16).

## 3. Recommended answers to the open questions

- **Q1 (solver in `scx-sketch`).** Yes. 04 "library exposes all mechanisms", and the application
  switches once at the end, so the solver must exist in the library.
  - Port it as separately gated rows (finding 13), keeping the residual library usable alone.
  - Include constructive decomposition and least motion; they are mechanisms.
- **Q2 (gradient width).** `Grad<const N>` with N per constraint family (the largest
  `point_on_circle`-type row), not the pin's global 18.
  - The pin's `Dual::var` silently ignores i ≥ N (`K/eval/constraint.rs:57-61`). Make that a
    compile-time or typed error.
  - Measure the cost before choosing a sparse seeded form.
- **Q3 (`weight`'s dropped derivative).** Agree: freeze the weight as a constant of the
  iteration and say so. Do not differentiate through `max`.
- **Q4 (gears).** Yes, in scope as a later row. 04 says the library exposes what CAD software
  needs, and spur and internal involute gears are standard CAD features.
  - The truths are textbook closed forms (base radius, contact ratio, `z_min`).
  - Helical gears come from `scx-features` sweeps over the same outline.
  - Gears must not block the spline port.
- **Q5 (planning to `scx-features`).** No (finding 1). Seat geometry is already in `scx-bodyq`;
  planning stays in `scx-teeth`; `scx-features` composes.
- **Q6 (standard defaults).** Agree: `InvoluteRack::standard` in `scx-teeth`. Cite the standard
  and its edition in the doc comment, and replace the repeated literals at
  `K/teeth/shaft_spline.rs:699-730` with that one source.
- **Q7 (binary DXF).** Agree: read it, at low priority after ASCII. The tokenizer works on bytes
  (finding 11), so it shares the entity layer.
- **Q8 (OCS other than ±z).** Agree: `Unsupported` carrying the raw entity and the normal, with
  the arbitrary-axis transform as a later row. Elevation and thickness are separate and never
  refused (finding 10).
- **Q9 (TEXT, MTEXT, HATCH, DIMENSION).** Agree: return them raw, not dropped. HATCH boundary
  loops are geometry and are worth parsing early.
- **Q10 (unknown `$INSUNITS`).** Agree: `Unitless`, with the full code table mapped. Code 4 is
  mm and correct in the pin; the defect is the other codes defaulting to mm (finding 12).
- **Q11 (external corpus files).** Agree: generated recipes first. External files only with
  provenance recorded per file and exporter template content checked (finding 16).
