# Review of 80: steps 9 and 10 idiom prep (adversarial)

Reviewed: `docs/research/80-step9-10-idiom-prep.md` at 24b22b8c. Checked against 04 (§1, §3, the
11-27 blend rows 112-116, the 11-28 corner order, rows 87 and 92-94), 01 (crate rows, step rows 9
and 10, the layer graph), research 61, 73, 75 and 76, and 05. The pin claims were sampled at pin
03e16c9e with grep and wc only. Pin paths: `K/` = `solidcore/crates/solidcore/src`, `O/` =
`solidcore-ops/src`, `FE/` = `K/blend/fillet_executive`, `OX/` = `O/offset` executive, as in 80.

Counts: **6 blocking, 14 should-fix, 7 minor.**

## Findings

### Blocking

**1. OF1's identity is false for most sections the plan carries (blocking).**
Evidence: 80 §7 OF1: "the offset of a blend definition is the blend of the offset supports, with
size r ± d and the same `Section` (pin `procedural_blend/offset.rs:40`, `:201-208`)". The pin
file's own header (`K/surface/procedural_blend/offset.rs`, module doc) limits the identity to
order 1 (circle) with one constant radius, and to the exact classes: "A section of order 2 and up,
or a radius law, has no such identity and is not built here; nor is a round on a B-spline face".
Those cases offset as the offset surface of the blend. The offset of a G2 Smooth section is not a
Smooth section of size r ± d (the normal offset of a non-circular curve is not a scaled copy), and
the same holds for Conic and Chord, and for a law.
Fix: restrict OF1 to `Section::Circle` with constant size on non-B-spline supports, plus BL4's
exact rounds. Every other blend offsets as `Definition::Offset` of the blend (PK2). An offset of
G2-joined faces keeps G2, so the step-10 gate is still reachable by that path. Amend §6g and OF6
to choose reblend or the exact offset by case, and state which one the gate measures.

**2. The `OnceLock<StationCache>` memo (R15, §2.7, BL1, 04 row 2) cannot do what it is for
(blocking).**
Evidence: 80 §2.7 l.389 `stations: OnceLock<StationCache>,`; §2.5 l.357: the memo "exists because
the same station is asked for again within one step. A per-definition `OnceLock` ...". A
`OnceLock` is written once; a cache of recent stations is written on every miss. Making it work
needs a `Mutex`/`RwLock` inside the definition, which brings back interior mutability and lock
contention on a shared `Arc<Definition>` across parallel callers (the hazard R15 is meant to
remove). Also `Definition` derives `Clone, PartialEq` (`crates/scx-surface/src/procedural.rs:565`):
a cache field would be compared and cloned with the geometry.
Fix: pick one, and say which in the 04 row. (a) The cache is owned by the caller:
`station_in(&self, t, &mut StationCache)`, local to one trace, dropped with it. (b) A `OnceLock`
holding a precomputed station table built once from the definition (only if the table is a pure
function of the definition and its size is bounded). In either case, implement `PartialEq` by hand
so it ignores any cache, and count station solves before and after on the corpus.

**3. BL3a is already done; it is on the "can start now" list and on the critical path
(blocking).**
Evidence: 80 §7 BL3a "Port `fillet_section`'s intervals, series and Taylor models (`interval.rs`,
`series.rs`, `tay.rs`, `feet_tm.rs`...) to `scx-num`"; §7.1 "Can start now: LY3, BL1, BL2 and
BL3a"; "BL3 waits on BL1, BL2 and BL3a". 05 records "Interval arithmetic into scx-num" done 11-26,
and `crates/scx-num/src/` already has `interval.rs`, `series.rs` and `taylor_model.rs`, moved from
the pin's `fillet_section`. A builder given BL3a would write a second `Ivl` (one truth per
concept). The rest is not layer-0: `fillet_section/tay.rs` (590 lines: the thumbweight's area
integral and its implicit series along s) and `feet_tm.rs` (743 lines: feet over a piece, used by
the certificate) are section- and certificate-specific, and 04 row 87 keeps such code out of
`scx-num`.
Fix: drop BL3a. Fold `tay.rs` into BL2 and `feet_tm.rs` into BL3, in `scx-surface`. Remove BL3a
from the graph, the waits and the 04 row 2 text ("the certificate's numerics go to `scx-num`").

**4. The old-class corners are not routed through the Setback, against the 11-27 ruling
(blocking).**
Evidence: 04 row 113 (11-27): "Every vertex the old corner classes handled goes through the new
system. The Setback gains a last step, one N-sided hole fill, which returns success with
`Unproven` ... `Unsupported` ... only where even that is not built." 80's proposed 04 row 1: "A
class not built yet is `Unsupported::Corner { event, sub }` ... the step-9 gate", and BL14 says only
"Setback G1, then G2, with MK11's n-sided fill; G1 certified". Missing:
- The 13 reasons `classify_setback` returns `None` (61 F11: unequal radii, chord or variable
  rounds, B-spline faces, a curved edge between planes, mixed kinds, G2 beside a curved face, and
  others). Each is a corner the pin builds today with the old NxN patch. No task extends the
  Setback to them, and no task adds the N-sided last step.
- F4 (`FE/session.rs:2504`): a chamfer corner the chamfer event declines (an edge not straight, a
  face not a plane, a width not constant) "stays the pinned 3x3 one". 80 calls this "the session
  retry" (l.143, l.495). It is an old-class route, not a retry, and needs a home.
- F14 (four or more non-coplanar chamfers become bilinear patches; three chamfers of both
  convexities are refused) and the generalised chamfer (#2345, #2348; 61 §0.7 new work).
- MK11 cannot give a certified G1 fill: 04 MK11 has G0 sides proved and inner joins `Within` or
  `Unproven`, with G1 inner curves open (sphere octant 18% off). BL14's "G1 certified" has no
  certificate to stand on.
- `K/blend/blend_setback` is 12,334 lines (certify, qp, spring, scale, saddle, curved). BL14 is
  one row for it, and F15 is not addressed: the setback-scale search is "monotonicity checked, not
  proved" (`K/blend/blend_setback/scale.rs:255`, `:322`, `:339`, `:526`).
Fix: split BL14 into (a) the Setback geometry and scale search with a proved bracket (or an
`Unproven` result that says it is not proved); (b) the G1 fill and its certificate, waiting on an
MK11 G1 row; (c) G2; (d) the last-step N-sided fill returning `Unproven`; (e) one row per F11
`None` reason, or a stated grouping. Add a chamfer-corner row for F4, F14 and #2345. Amend 04 row
1 so `Unsupported` is the answer only where the N-sided fill is not built either.

**5. The critical path ignores unbuilt step-5 and step-7 work (blocking).**
Evidence: 80 §7.1 "Critical path for step 9: BL1 → BL3 → BL6 → BL7 → BL8 → BL9 → BL14"; BL7
"from `scx-ssi`, with certified roots"; BL16 overflow from `Leave` records; BL9 Turn Mitre (76 Q3
asks whether it needs the marcher). Research 73 and 75 list the general SSI march (SM7), its
output (SM8), the Boolean stage (SM9) and tracing (SM6b) as not built. BL8 trims supports "with
exact pcurves where the kind gives one"; on NURBS supports it needs the pcurve fitter (FT5, FT6)
and point-in-face reads. None of these appear in Needs.
Fix: split BL7, BL8, BL9 and BL16 into "analytic supports now" and "NURBS supports after SM7/SM8,
SM6b, FT5/FT6", as OF2 already does, and list those rows in the waits. Redraw the critical path
with them.

**6. The step-9 gate is a sample, not a proof, and is reachable with nothing built (blocking).**
Evidence: BL18 "the fillets corpus (326 cases) in the difftest, judged by outcome, with each corner
class built or `Unsupported` by name: the step-9 gate", waiting only on BL9. At BL9 every class
but step 1 is `Unsupported`, so the gate passes. 76 found 26 cases reach no corner code and the
Setback under-replayed, so the corpus does not exercise what BL14 builds. 01 step 9 "Done when"
also requires "results that move from the pin are checked against the truth", which "judged by
outcome" does not do.
Fix: (a) BL18 is the gate only after BL10-BL17; at BL9 it is a progress count. (b) `classify` is
total by an exhaustive `match` with no catch-all refusal arm; its completeness is argued from the
event definitions, not from the corpus. (c) Add the re-captured G2 cases (76 Q1, Q6) and the
goldens with models before the gate. (d) Moved results are checked against an independent truth
(closed form, contact order by certificate), named per class in §8.

### Should-fix

**7. The flag list is wrong.**
Evidence: §1.1 l.151 "The default of each flag is the fixed path." The pin's `UpstreamFixes`
default (`K/kernel.rs` near 1076) is "all off by default (upstream behaviour)"; the app preset is
`all()`. Of the flags §1.1 reads as live, six are retired and appear only in doc comments:
`fillet_cliff_overflow`, `fillet_refuse_rails_leaving_faces` (and the `fillet_refuse_*` in the
`NoRoom` doc), `fillet_mitre_concave_face_corners` (`topology.rs:32` "formerly"),
`fillet_removal_takes_ring_fillets` (`fillet_removal.rs:40` "formerly"),
`offset_resolve_crossing_loops` (`crossing_loops.rs:20` "until that flag was retired"). The 11
live flag files in `K/kernel/fixes` include `offset_extension_from_base` (6 sites in
`K/surface/offset_surface.rs`), which 80 omits. The live site counts are inflated:
`fillet_trace_reaches_rails` 5 non-test sites (80: 13), `fillet_knife_edge_rounds` 4 (80: 6),
`fillet_chamfer_cone_on_arc` 2 (80: 4), `fillet_exact_round_classes` 2 (`p4.rs:504`,
`fillet_geom/p3.rs:1319`; 80: 8).
Fix: correct the list from `K/kernel/fixes`, add `offset_extension_from_base` to OF2/OF7, and
state that the difftest runs the pin with `UpstreamFixes::all()` (the app preset), since the
default is the upstream path.

**8. The crossing-loops claim is false.** §6d.2 l.746: "behind a flag. Without it,
self-intersecting offsets are left open." The flag is retired and the resolve always runs
(`crossing_loops.rs:20`). Fix: restate as "always on in the pin"; OF3's "always resolved (no flag)"
is then a port, not a change.

**9. BL5 and 04 row 3 merge size with shape.** `scx-make`'s `FilletSection { Radius(Length),
Chord(Length), Curvature(Length) }` (`crates/scx-make/src/sheet_blend/fillet.rs:38`): its `Chord`
is a circle sized by its chord width (r = chord/(2cos(θ/2))), not `Section::Chord` (the straight
order-0 section). Moving it "onto `Section`" maps a circle to a chamfer. Fix: map to
`(Size, Section)`: `Radius` → `(Size::Radius, Circle)`, `Chord` → `(Size::ChordWidth, Circle)`
(a new size variant), `Curvature` → `(Size::Radius, Smooth{G2, ..})`. Then "one section type from
request to record" holds.

**10. The equal-area `LazyLock` table is neither pure in α nor exact.** BL2 "the equal-area root
table in a `LazyLock` (pure in α)". The pin's `ThumbweightMemo` (`fillet_section/section.rs:383`)
is a `BTreeMap<(usize, u64), f64>` keyed by (order, exact bits of the parameter); a hit equals a
fresh solve. A table indexed by α alone drops the order, and a table between knots interpolates,
which changes results. Fix: either the table is a seed and each value is refined and certified,
or keep the exact solve with a memo local to the call. Count solves before and after.

**11. `NetScope` is misdescribed and its replacement underspecified.** §1.1 l.174 and 04 row 2
treat it as a `to_nurbs` tolerance. In the pin (`K/kernel.rs` `blend_net_tolerance`, near 1364;
`FE/session/finish.rs:912`, `:1000`), the scope makes a blend evaluate as its certified net for
every surface evaluation where the bound is within tolerance, not just in `to_nurbs`. Removing it
changes which evaluator every downstream read uses. Fix: the face's surface is the certified net
with its per-span bound (04 row 93); the definition is carried as its record. Say which one
SSI, tessellation and measure read, explicitly, and count evaluations before and after.

**12. Pin capabilities missing from the task table.** Each is in the pin and has no row:
- full rounds (rails that meet: `K/blend/fillet_geom/p1.rs:2518`, `law_radii.rs`) and law-curve
  intersection, both in 01's `scx-blend` row;
- separated ends (`separated_end_passes`, 1,226 lines; 76 Q4, undecided);
- the whole-length tangent roll-over (`fillet_tangent_rollover`, 76 Q5), distinct from the corner
  roll-over in BL15;
- fit modes exact, reduce and taper and their fit retries (61 F16: G2 builds only with exact);
- `K/blend/fillet_classification.rs` (262 lines);
- ledger gaps in `O/blend.rs`: `without_splits_at_picks` (2285, uses a copy), `edge_faces_along`
  and `edge_faces_along_ordered` (2592, 2600), `session_refusal` (569), `failure` and
  `session_failure` (1616, 1633), and the `Refusal` enum (433: `TooLarge`, `SetbackTooShort`,
  `NoRoom`, `CornerUnsupported`, the first two carrying the largest size that works); in
  `O/offset.rs`: `outline_touch` (136) and `refuse_draft_closing_wall` (81);
- the exact-round ops front's fallback to the sessions (76 front 2), which is a fallback R11
  removes and needs a row;
- the not-ported list of 04 row 112 (Eiffel, secant, Linear/Circular, 4x3/3x2/Nx2/NxN) is not
  named in §7 as dropped. Name it so no builder ports it by accident.
Fix: add rows, or name each as dropped with the 04 row that drops it.

**13. The G2 re-capture is placed too late.** 04 (11-28 corner order) says re-capture the G2 cases
before the Setback is designed, and design the Setback interface with step 1. 80 designs the
interface in BL9 but re-captures in BL14. Fix: a row before BL9: re-capture the G2 cases (76 Q1,
Q6) and read `blend_setback_open`, feeding BL9's interface.

**14. Q4 is misframed; BL20 should not wait on it.** 01's `scx-record` row already gives "exact
procedural records". #13789 (04 §6) is about pin records and what import (`scx-import-sc`) reads.
Fix: BL20 depends on BL1 only. Q4 shrinks to "does `scx-import-sc` recover a definition from a
pin record".

**15. §6g contradicts Q5.** §6g l.839 "its size adjusted by the offset"; Q5 "this note keeps the
recorded size". Fix: one rule, stated once (see Q5 below).

**16. A sample-recognised face must not trigger remove-and-reblend.** 04 row 5 proposal: "one not
identified exactly is put back `Unproven` with a warning". If recognition rests on samples, the
removal itself (and the regrown neighbours) are built on a guess. Fix: only a stored definition
or a certificate admits a face to reblend; any other face offsets as an ordinary face.

**17. `Join::Round` design gaps.** §6f, OF4.
- An inward offset of a solid is an erosion (subtract the swept tubes and balls), not a union.
- The Steiner volume truth (§6f.2, l.826) holds for convex bodies only; a concave edge breaks it.
- For `offset_faces` on a subset of faces, the meaning of a rounded join at the boundary of the
  subset is not defined.
- `boolean_all` over O(F + E + V) pieces is a perf trap 80 notes (§10) but does not measure.
Fix: define erosion for d < 0; restrict the Steiner truth to convex blocks and add a concave case
with an independent truth; define the subset boundary; measure, or place tubes and balls locally
at the gaps and finish with one merge.

**18. Tasks too large to review.** BL8 covers `FE/` and `fillet_geom` (about 85,000 pin lines),
BL6 the three solvers (about 38,000), BL9 about 21,700. Fix: split by module with one truth set
each, as 75's template does.

**19. A trivial truth for BL16.** "Two orders give the same bits" holds by construction once the
plan sorts the order. Fix: assert against an independent truth (closed-form volume or area of the
overflowed result).

**20. Setback G2's bound is measured.** l.597 "`Unproven` with the measured curvature jump as its
bound". A measured jump is a sample. Fix: a certified bound, or say plainly the value is a sample
and not a bound.

### Minor

**21. Line numbers.** `OVERFLOW_GOES_FIRST` is at `O/blend.rs:1207` (80: 1206); `chain_alone` at
1470 (80: 1465). `overflow_first` is defined at 1316 and called at 2136; the cited 1984-2021 is
only the `may_go_first` setup. 04 row 1's "removes `O/blend.rs:1984-2095`" should name the
roll-over block 2030-2080 (which accepts only after `proved_as_given`) and `overflow_first`.

**22. `classify_setback` path.** It is `K/blend/blend_corner/setback.rs:1192`, not
`blend_setback/setback.rs`. Its signature takes `b: &mut Brep`, so the pin's classifier mutates;
say so in §5.3, since BL9's classifier takes `&Brep`.

**23. `round_face` is not a blend caller.** §4.1 l.482 names `round_face` as calling the fillet
session, and §0 counts `O/round_face.rs` (418) among blend ops. It is `solidcore::teeth::round_face`
(seat probes) and has no blend reference. Move it out of the step-9 counts.

**24. `ignored_unless_defect` has 4 live call sites** (`OX/p2.rs:903`, `:920`, `:1072`, `:1334`),
not nine (l.753).

**25. The pipe fallback.** `OX/p1.rs:1608-1650`: the comment says "the faces it makes are not
used", yet the pipe is built into the offset B-rep. State both, since removing it changes the
output on those cases.

**26. `offset_faces` takes one distance in the pin** (`O/offset.rs`, `distance: f64`). 80's
per-face distance is new work; mark it new.

**27. BL6 edges.** BL6 reads point-in-face; add `bodyq` to its edges.

## Verdicts on the proposed 04 rows

1. **Step 9 and 10 plan: amend.** Add the 11-27 routing (F11 `None` cases, F4 and F14 through the
   Setback, last-step N-sided fill `Unproven`; `Unsupported` only where that is not built), the
   classifier totality argument (finding 6), the corrected flag facts (finding 7), and the line
   fix of finding 21.
2. **`Definition::Blend` in `scx-surface`: amend.** The home is right (01). Drop BL3a and "the
   certificate's numerics go to `scx-num`"; replace the `OnceLock` station memo with a
   caller-owned cache (finding 2); fix the `LazyLock` table (finding 10); state that a face carries
   its certified net and the definition as record (finding 11).
3. **`FilletSection` moves onto `Section`: reject as written.** It maps a chord-sized circle to a
   chamfer. Re-propose as a move onto `(Size, Section)` with a chord-width size (finding 9).
4. **`Join::Round` as a named mode: amend.** Accept "never a fallback" and the removal of the
   pipe. Add erosion for inward offsets, the subset-boundary meaning, the convex limit of the
   Steiner truth, and a perf plan (finding 17).
5. **Reblend carries the `Section`: amend.** The exact identity is for the circle and exact
   classes only, the rest is the exact offset (finding 1); never remove a face recognised from
   samples alone (finding 16); the Q4 dependency is already answered for `scx-record` (finding
   14); state one size rule (finding 15).
6. **Removal never writes a grown face without a bound: accept.** It follows 04 rows 93 and 94.
7. **`Thicken` enum and budget instead of caps: accept.** Note that `Both` offsets its two sides
   with opposite signs, so OF1's `Collapses` case is reachable from `In` and `Both`.

## Recommended answers to the open questions

- **Q1.** `scx-surface`, as 01 already places procedural definitions there. No new crate; the
  growth is real but split by module, and BL3a's removal trims it.
- **Q2.** One `classify`, one plan type in a corner module of `scx-blend`, with its own
  `CornerError`. Builders share the plan; they do not share fallbacks.
- **Q3.** `Unsupported` is not allowed here by 04 row 113 once the N-sided fill exists: route the
  three-edge cap through the Setback's last step (`Unproven`). Where all three supports are planes,
  a closed-form cap is the exact answer and should come first.
- **Q4.** Yes for `scx-record` (01). Whether import recovers definitions from pin records stays
  the owner's open question (#13789). BL20 does not wait.
- **Q5.** Keep the recorded size when only one support moves. When both supports move by the same
  d and the section is a constant circle (or an exact class), use the exact offset (OF1 restricted).
  Otherwise reblend at the recorded size.
- **Q6.** An enum, as 80 proposes.
- **Q7.** Classify from the plan plus the trace's `Leave` records. A miss is `Unsupported` by name
  and counted; the classifier is extended, never backed by a second pass.
- **Q8.** `Join` is required, with no `Default`.
