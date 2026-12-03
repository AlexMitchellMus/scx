# 13. Slower than solidcore, accepted on purpose

Cases that scx answers correctly but at more than about 1.5 times the cost of the pinned
solidcore, and that were merged anyway because the answer was worth more than the wait. Each is
here so that it can be made faster later. An entry is removed when its cases are back under 1.5
times.

This is not a list of every slow case. A case that is over the limit and has no entry here was
not accepted, and is a fault to report.

Each entry gives:

- the cases, with solidcore's cost, scx's cost and the ratio, in instructions executed, the
  commits compared and how to measure them again;
- where the time goes, by stage;
- what has been tried and why it did not work;
- the ideas left, marked as estimates;
- the follow-up row.

## Entries

### A chain of chamfers beside a window's chamfer, and one on a slot's wall (PF106, 2026-12-03)

scx dcab22c85 (main 8ec5c962a merged) against solidcore 08ddd4cd09. Instructions of the one blend call, user mode, one
run on one core. To measure again: run the fillets difftest
(`t_fillets::fillets_corpus_progress`) with `SCX_FILLETS_ONLY=18823` on one core and count the
instructions round the call of `scx_blend::blend_with`. For solidcore, do the same round the call
in `pin_run`, through the recorder (`record --all fillets`).

| Case (call 3) | solidcore | scx | Ratio |
|---|---|---|---|
| `18823-chain-and-wall-window-s1p65-top5p1-d0p4-bands-apart` | 1.070G | 5.032G | 4.70 |
| `18823-chain-and-wall-window-s1p65-top5p15-d0p4-bands-apart` | 1.053G | 5.037G | 4.78 |
| `18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart` | 1.076G | 4.803G | 4.46 |
| `18823-chain-and-wall-window-s1p75-top5p05-d0p4-bands-apart` | 1.065G | 5.036G | 4.73 |
| `18823-chain-and-wall-window-s1p75-top5p15-d0p376-bands-apart` | 1.048G | 4.406G | 4.20 |
| `18823-chain-and-wall-window-s1p75-top5p2-d0p3557-bands-apart` | 1.081G | 4.674G | 4.32 |
| `18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart` | 1.061G | 5.038G | 4.75 |
| `18823-chain-and-wall-window-s1p85-top4p95-d0p4-bands-apart` | 1.052G | 5.040G | 4.79 |
| `18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart` | 1.042G | 4.722G | 4.53 |
| `18823-chain-and-wall-window-s1p9-top4p95-d0p4-bands-apart` | 1.024G | 5.044G | 4.93 |

On main these ten were refused, at 0.074G.

`18823-chamfer-slot-wall-edge-running-on-into-a-round` takes the same path and **was already over
the limit on main**: 4.573G against solidcore's 0.554G, 8.3 times. It is now 4.194G, 7.6 times. It
is listed here because it is slow for the same reasons, not because it slowed down.

**When it runs.** Only after the ordinary blend has refused with `RollWhy::NotLine`, for one convex chain
that runs off a face every one of its links borders. Other blends do not pay for it. The work is capped:
16 rounds of refinement, 1200 stations, 9 readings an interval (and 16 more about the largest), and the
call's shared `Budget`. The ratio to solidcore has no cap of its own, and a case that ends in a refusal
can cost as much as one that builds.

**Where the time goes**, in millions of instructions, on `s1p65-top5p1-d0p4` (5031):

| Stage | Instructions | Share |
|---|---|---|
| the Boolean that takes the solid under the sheet off the body | 2213 | 44% |
| the sheet: 14 lofts (179), its sections (314), the distances from it (785), the closer readings (114) | 1393 | 28% |
| the room check of the result | 526 | 10% |
| the chain's trace past its face | 478 | 10% |
| the cut of the loft by its end planes | 162 | 3% |
| the other chain's chamfer | 149 | 3% |
| the first sections, and the early check | 33 | 1% |

Of the trace past the face, 382 is one link (edge 29, on the cylinder and the wall), which takes 102
certified spans. Its neighbours take 10 and 12. The cause is not known.

**Tried, and why it did not work:**
- Splitting the body by the sheet alone in place of the Boolean, after solidcore's trim. A single
  ruled sheet does not divide these bodies: at the chain's inner end the corner is concave and
  material goes on behind it, so the piece taken off needs an end face where the body has none.
  The split refused all ten (`DoesNotDivide`), and the refusal alone cost 1.64 to 1.87G. About half
  of that was the crossings; nearly all the rest was the volume signs that order nested shells.
- Two things that did help and are in: sections that are only read against are solved without their
  proof, and each distance starts from the last one's foot.

**Ideas left.** None has been tried. The figures are the most each could save, from the table above, and
are estimates:
- Find why the one link takes 102 spans: about 0.33G, if it cost what its neighbours do (40 to 50M).
- Skip the room check for pairs the Boolean has already met completely: under 0.5G. It has to be shown
  that the Boolean covers such a pair, and the sheet against itself stays checked.
- Open the solid under the sheet to its chord wall and end caps, and split the body by that in place of
  the Boolean. Its cost is not known; the sheet alone, which refuses, cost 1.64 to 1.87G against the
  Boolean's 2.2G.

The first two leave the ten at about 4x. Reaching 1.5x needs the Boolean and the sheet replaced by
something much cheaper, as in solidcore, which trims at the creases without a Boolean.

**Follow-up:** PF851, for the ten rows and the slot.

### The first read of two blend bodies (PF729, 2026-12-03)

Reading a record proves each certified span of a blend face's net again. Instructions of the read, best
of three, against solidcore 08ddd4cd09's first read of the same body:

| Body | Ratio | Note |
|---|---|---|
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 7.7 | 26.1G; 35.6G before PF729 |
| `1207-fillet-bar-top-edge-after-boss-arc-round#3` | 1.9 | writing plus reading is no dearer than before PF729 |

Over the 29 bodies where solidcore has a surface to prove, the first reads together cost 0.32 times
its own. Solidcore also remembers its proofs within a session, so its repeat reads cost 2M to 42M;
scx proves them again each time. How to measure again is in research 88, "PF729 as built".

**Where the time goes.** In proving the spans. It has not been split by stage.

**Ideas left** (estimates, not measured): remember a proof by the record's bytes; the cheaper enclosure
planned as PF755 step 2.

**Follow-up:** PF890.
