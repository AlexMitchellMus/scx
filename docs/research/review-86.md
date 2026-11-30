# Review of 86 (step-11 idiom prep), adversarial pass, 11-30

Reviewed the first draft of `research/86-step11-idiom-prep.md` against 01 §1.2, §1.3, §10.2,
§11.2, 04 (11-27 rows on `scx-import-sc` and the result contract), 84, 85, and the pin files 86
cites. Four blocking findings, ten should-fix. Each names the fix applied in 86's revision.

## Blocking

- **B1. To Next by connected component is wrong (§3.6, FE2).** The draft keeps "the connected
  component of the walls' arrangement that contains the start edge". A wall that passes beside a
  body, or is cut by a body that does not span it, stays connected past the cut, so the component
  includes material beyond the first hit. That is why the pin checks each kept piece against
  every cut edge. *Fix:* the kept region is the set of wall points whose generator from the start
  meets no body first. On the imprinted wall, each piece is classified by the side of each cut
  edge it borders: the sign of the edge use's in-face normal against the extrusion direction.
  That sign is proved constant along the edge by an interval bound; at a root (the generator
  tangent to the cut) the edge is split at the certified root. One proof per cut edge replaces
  seven samples.
- **B2. FA2 adds a `scx-fates → scx-make` edge that 01 does not give (01 §1.2: fates depends on
  brep and record).** *Fix:* `Roles` is built from plain ids (`Roles::walls(&[Vec<FaceId>], caps)`).
  The caller that holds the maker's map (scx-features, or the application) fills it. No make edge.
- **B3. IS3 heals through `scx-repair`, an edge 01 and 04 (11-27) do not give (`scx-stitch`,
  `scx-record`).** *Fix:* IS3 heals through scx-stitch only (gaps, orientation, merges). What
  stitching cannot heal is refused with a typed cause. Whether to add the repair edge is a new
  open question (Q14), framed as an amendment to the 11-27 row.
- **B4. ST11 cannot run as written.** "The application's design corpus rebuilt through the
  helpers" needs the feature tree, which Q6 leaves to the application. So scx cannot run the gate
  alone. *Fix:* ST11 has two halves. The scx half opens every corpus body through IS3 with
  structure checks passing, and records opening cost against the pin's `to_kernel`. The
  application half reports its own rebuild run against solidcorex. ST11 also lists every 01 §1.3
  row with its home and test status, including the not-ported rows with reasons.

## Should fix

- **S1. Id gap.** FE3 was folded into FE2 without saying so. *Fix:* the table says so.
- **S2. Wrong cope truth.** Perpendicular equal tubes do not meet in a "Steinmetz curve". Their
  outside cylinders meet in two planar ellipses at 45°, and that is the closed form to test.
  *Fix:* replaced.
- **S3. Weld symbol truths cite standards not freely readable.** *Fix:* the truths are geometric
  invariants (mirror symmetry of two-sided symbols, placement on the reference line, closed
  outlines). Standards are background only.
- **S4. Pattern truth by `same_content` is too strong.** An n-ary result and n sequential unions
  can number entities differently. *Fix:* the truths are volume n × instance when instances are
  disjoint, face counts, and determinism of the n-ary call itself.
- **S5. IS1 is undersized.** It has to rebuild by hand the record schema the pin derives with
  serde: `R/brep*.rs`, about 3,600 non-test lines. *Fix:* IS1 is split. IS1a is the value-tree
  decoder (S). IS1b maps schema-4 records into plain data (M).
- **S6. WE1's blend edge.** If the bead is analytic faces through scx-make, the
  `scx-weld → scx-blend` edge is unused. 01 gives weld a dependency on blend. *Fix:* WE1 takes
  make. The blend edge is added only if Q10 chooses a stored definition. 01's dependency is a
  ceiling, not an obligation.
- **S7. No added-work watch on opening.** Opening is an existing application path. *Fix:* IS3
  and ST11 record work per body for opening, against the pin's `to_kernel` on the same corpus.
- **S8. §10 relies on "Boolean cells on sheets".** That reliance is gone after B1. *Fix:* §10
  now names the actual risk, the interval sign proof on curved walls.
- **S9. R24 omits `Document` and `Settings`.** 84's RB1 key includes them. *Fix:* R24 says they
  come in through `Cx` and are part of the key.
- **S10. The `[adapter-external]` group is a layers policy change.** *Fix:* stated as part of Q2,
  the owner's question.

## Checked and not a finding

- The ledger covers every 01 §1.3 entry that names a step-11 crate: record history, record
  opening, cadir, weld_bead, weld_symbol, prism members and gussets, the ops stop, shaft_spline,
  frame_*, tube_cope, section_corners and bead. `feature_executive` is scx-local's (80 §12).
- `layers.txt` order: appending the six crates after `scx-step` makes every planned edge point
  to an earlier crate.
- Nothing plans a graph, scheduler or timeline (85).
