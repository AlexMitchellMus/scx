# 96. Outside PR #1: G2 fillets, convex turns and corner fills, as judged

Status: 12-06/12-07. Source: pull request #1 ("Fix/g2 section and corner", by `@AlexMitchellMus`),
head `da99b7ed9` on main `1f11b097c`, eleven commits in `scx-surface`, `scx-blend`, `scx-ssi`
and `scx-boolean`. The author found these cases in NodeCraft (G2 and mitred rounds on boxes and
on a box intersected with a turned copy of itself) and wrote session notes. This page keeps what
held up when checked, and records why the rest was not taken. Builder pr1-salvage. Pin: 303f928276.

Each change was judged by whether it gives a more correct result, not by whether the pin builds
it. The checks were against closed forms, the pin, and `scx_bodyq::continuity` (G2 proved to a
micron, a micro-radian and a curvature jump of 1e-6 per mm).

## 1. Taken

**Convex non-mirrored turns in the crease trim (row PF1959, research 88 "PF1959 as built").**
The author's invariant is right. At a convex turn of two convex rounds on one shared face, both
other walls `W1`, `W2` bound the body near the vertex. So cutting each round's region on the
other round's wall plane, keeping the material side, makes `B \ R1 \ R2 = B \ (R1 ∪ R2)` in
either order. The rounds then run on to where their sheets cross, with no gap and no step face.
The author also explained why the shifted plane through the axes' crossing fails: the shallower
wall's tangency stops short, which would leave a planar step. Rebuilt with:
- one decision up front in `end_cut` (mirror, else convex wall cut, else reflex `crossed` or
  `uneven`), where the PR tried them in an `or_else` chain;
- one wall test shared with `uneven` and `crossed`, where the PR had three copies.

On the author's body (the 40 cube intersected with itself turned `Rx 25.13°, Ry 23.72°`), all
60 turns build at `r = 2`. Main had built 8. In 18 of the 60 the pin drops one round (docs/12
`pin-mitre-drops-a-round`). The PR's version and ours give the same 60 volumes.

**An explicit mitre on two smooth-section rounds (row PF1971).** Main ignored `TurnChoice::Mitre`
when both rounds had a G2 section and built a setback fill. It now builds the mitre that was
asked for, through the existing net-mitre route. On the 40 block's top turn at `r = 2`:
- the mitre removes `2 A (40 - s)` = 67.913292240 to 1e-9 (`A` is the section's area, equal to
  the circle's; `s` is its centroid's distance from the wall);
- its four rails are proved G2;
- the pin refuses this turn (`NotSolid`, Mitre or Auto).

## 2. Not taken, and why

| Change | Why not |
|---|---|
| `Taper::varies` and the stand-off corners in `heights` (crease trim of several G2 nets) | No case changes. On the author's second body (`Rx -44.41°, Ry 46.90°, Rz -35.58°`, G2 `r = 2`), the 66 pairs of edges that share one face and no vertex give identical results on main and the PR head. Both build the pin's 36 (to 1.1e-10 relative), every rail proved G2 (curvature jump at most 4.3e-10). Both refuse the other 30, as the pin does. |
| `scx-ssi` `FlatEnd` critical points and the near-parallel refit guard | Also no case changes on that body. It adds a sampled guard with no `Owed` tag. A case that needs it should first get a typed refusal and a row. |
| `faceface.rs` `sliver_on_edge` | Also no case changes. It is a fallback after `line_on_line` with a `10 * zone` threshold and no proof that the piece lies along the edge. |
| `planar_fill` spring curves, dome fullness and ridge momentum, inscribed-sphere apex | Not measurably better, and it breaks tests. On the cube's G2 corner, saddle points in the convex fill (Gaussian curvature below 0 on a 21 x 21 grid of each fill face) fall from 414 to 249 of 2646, but the deepest saddle grows from -0.38 to -0.95 per mm^2. Seams are G2 both ways. It changes the order-2 corner away from the pin's volume (`order2_corner`). It fails three more existing tests (`mixed_setback`, and two `planar_fill` unit tests on the equal-curvature step and on the budget and stop). It does not fix the two-edge fill's G1 seam (PF1969). The constants (`0.1875`, the quintic blend weights, the step's `/ 5`) are not derived. |
| `planar_fill` revisions 9015f0901 (rolling-ball saddle apex at 45 degrees, step-consistent springs) and 76615bcbb (rail steps linear in v, degree at least 6, apex at 30 degrees) | Checked 12-07 (ledger-blend-55) with the PR head's `planar_fill.rs` on main. Both fail the same 8 tests: the 4 above, plus `order2_corner`'s placed-and-mirrored, concave and every-net-turns-back tests and `g2_corner_truth`'s certified setback pick. Deepest saddle on the cube's G2 corner at `r = 2`, main -0.38 per mm^2: -0.95 (9015f0901), -0.25 (76615bcbb). On the mixed step corner (`mixed_setback`), main -5.6: -27.4, then -0.89. The step's volume leaves the pin's 8997.306466: 8997.862735, then 8995.613977. PF1969's seam jump stays 3.351 per mm. The constants are still not derived: the 45 and 30 degree apex points, `/ 5`, the `0.5 (a + b)` radius, the minimum degree and the gates. |
| `Fullness::Fair` (a quintic G2 section with handle `3/8`) | A new section kind with no pin counterpart, and no case it fixes. The claim of monotone curvature from 10 to 170 degrees is not proved, and above G2 it falls back to an underived weight `0.4`. If a fairer section is wanted, it is a feature row with a derivation. |

## 3. Found on the way

- `pin-mitre-drops-a-round` (docs/12): the pin returns one round of an asked mitred pair, with
  no error.
- PF1965: two unequal-radius turns still refused at the far end's cap. Same cause as PF1966
  (the run-on region's Boolean met the oblique tee, renamed `Cap`); built since PF1966.
- PF1966: five unequal-radius turns refused in the crease Boolean's cylinder pair.
- PF1969: main's G2 setback fill at a two-edge turn is G1 at one seam (curvature jump 1.53 per
  mm). The PR does not change it.
