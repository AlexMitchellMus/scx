# 89. Feature crates: the split of scx-features, and the planned families

Date 12-02. Row FS1. Trust: the split is built (MEASURED by the workspace's own checks); the FC row
sizes are about, file lines with inline tests, measured on the SolidCraft tree at `fcad8075` (the
owner's plan); the homes are JUDGED.

## 1. Rulings this note carries out

The owner's plan for feature crates (12-02), rulings R1 to R4, with the later naming ruling of the
same day:

- **R1.** A feature family is its own crate. `scx-features` was one crate for every family, so a
  user of gears took the plastic, surfacing and path features and all their dependencies.
- **R2.** A family depends on core crates only, never on another family.
- **R3.** No shared frame crate. Each family carries the frame it needs (stage, cause, step
  name, the exit that proves a result).
- **R4.** Planned families and ports are rows here (FC1 to FC12), not code now.
- **Naming.** A family crate takes its family's name, with no "features" suffix. So
  `scx-weld-features` is `scx-weld` again, and the generic `scx-features` is gone.

07 §10 states the conventions that follow from them.

## 2. What moved (FS1 as built)

Every move is a `git mv`, so history follows. No result changes and no test is removed; tests
moved with their features.

| From | To | What | Lines (src / tests) |
|---|---|---|---|
| `scx-features` | `scx-prismatic` | cut, hole, pocket, extrude-cut, extrude to next, side, pattern; the frame | 2,794 / 2,573 |
| `scx-features` | `scx-gears` | toothed bodies, shaft splines, the spline record | 1,822 / 520 |
| `scx-features` | `scx-plastic` | emboss (flat and wrapped), lip | 2,471 / 1,078 |
| `scx-features` | `scx-surfacing` | fair, fill, bridge | 1,842 / 1,756 |
| `scx-features` | `scx-paths` | space and point paths, path sweep, helix, project | 2,536 / 1,803 |
| `scx-planar` | `scx-drawing` | `line_family` (hatch lines), `paper_gaps` (breaks, centre marks) | 3,494 / 997 |
| `scx-weld-features` | `scx-weld` | the rename back | - |

`scx-fabrication` (dogbone, finger joint) was built on its own frame by row PT1200 and joins the
family list. `scx-sheetmetal`, `scx-frames` and `scx-weld` were already family crates.

**Decisions made in the split.**

1. **Canonical bytes.** `scx-prismatic` keeps the header `SCXF` and the codes of the features it
   still owns (ToNext 0, Hole 3, Pocket 4, ExtrudeCut 5, Pattern 6), so its bytes are unchanged.
   Codes 1, 2 and 7 to 11 are retired, not reused. `scx-gears` takes its own header `SCXG`
   (ShaftSpline 0, Gear 1, SplineBody 2). Before the headers changed, a search found no stored
   bytes outside the crate's own tests: `scx-difftest` and the SolidCraft consumers did not use
   `scx-features` records. `spline_record` behaves as before.
2. **One header per crate.** `cargo xtask layers` scans each member's sources for
   `Magic::new(*b"....")` and refuses a header owned by two crates (three today: `SCXF`,
   `SCXG` and `SCFB`; comment lines are skipped).
3. **The one cross-family edge.** `shaft_spline` called the prismatic cut. It now subtracts through
   `scx-boolean` itself, with the same kinds and names on its causes (`Make`, `Boolean`,
   `Misses`), so `scx-gears` takes no `scx-prismatic` edge.
4. **Frames.** Each family keeps a trimmed copy of the frame it uses (R3): `scx-gears` the error,
   exit and parameters; `scx-plastic` and `scx-surfacing` an error with their own `Feature` and
   `Stage` and `exit_since`; `scx-paths` only the `Caused` trait.
5. **The layers rule.** `layers.txt` lists the families under `[family]`. `cargo xtask layers`
   refuses a family depending on another family (any dependency table) and a family entry that is
   not a library. Two xtask tests cover the edge rule and the header rule.
6. **One test expectation changed.** `scx-prismatic`'s `tests/frame.rs` counts the tags it owns:
   5, not 12. The other 7 moved with their features.

**Open.**

- **`cell_grid` stays in `scx-planar`.** It builds regions through planar's crate-private
  `Region::proved` and uses the private certified contact (`Shape`, `contact`) and winding area.
  Moving it means making an unchecked region constructor public, or validating each cell again (a
  cost, and maybe a result change), so it is not a mechanical move. `scx-cellgrid` is created by
  FC5 with a narrow public entry from `scx-planar` designed for it.
- **`scx-stitch` under `scx-gears`.** `cargo tree -p scx-gears -e normal` shows none of
  `scx-sheetmetal`, `scx-blend`, `scx-offset`, `scx-mesh`, `scx-deform`, `scx-local` or
  `scx-repair`. `scx-stitch` remains, through the core crate `scx-make` (its revolved and solid
  sweeps call `stitch` and `join_lines`). This is a core edge, not a family edge.
- **Outside scx.** The brep-bench runner (`kernels/scx`) uses `scx-features` for
  `feature/post_up_to_dome` and `feature/pad_down_to_cylinder`; it repins onto `scx-prismatic`.

## 3. Planned families and ports (FC1 to FC12)

Source: SolidCraft `main` at `fcad8075` (re-pin when a builder starts a row), `crates/<source>/src`.
Port, do not copy: scx's idiom, `Basis::Sampled { owed }` where a proof is missing, SolidCraft's
tests kept as the parity cases.

| Row | Home | Source | Covers | Size | Notes |
|---|---|---|---|---|---|
| FC1 | `scx-fabrication` | `features-fabrication` | tab and slot, finger joints, dogbones, plate contact, machinability | about 5.7k | dogbone and finger joint built (PT1200); the rest not started |
| FC2 | `scx-cams` (new) | `features-cam` | multi-stage radial lift cam kinematics, the exact roller-follower profile | about 0.5k | plain-value profile maths; its own crate so gear users do not take it, and the reverse |
| FC3 | `scx-drawing` | `features-drawing` | section reach (cutting prism, hatch anchor, faces on cutting planes, jogs), stroke runs (round joins), centre marks | about 1.3k | paper gaps and line families already moved here |
| FC4 | `scx-prismatic` (or `scx-holes` if it grows) | `features-holes` | entry rise, bore copies, board drilling | about 3.5k with hole stacks and spacing | stacks and spacing reads are in `scx-bodyq`; check parity |
| FC5 | `scx-cellgrid` (new) | `features-cell-grid` | Voronoi, free, snapped and lattice cells, exact cells | about 5.1k | rectangular grids are ported, in `scx-planar` (§2 Open) |
| FC6 | `scx-mesh` | `mesh-fit` | scan alignment and frames, curves and caps of fitted parts | about 4.0k | B-rep from mesh is in `scx-mesh`; diff by function |
| FC7 | `scx-sheetmetal` | `develop` | perforation, layout, routing, blanks, flat views | crate about 11.7k; measure the gap | most of `develop` is ported (bend, fold, relief, corner tail, bead, hermite) |
| FC8 | `scx-plastic` | `features-plastic` | dome feature entry, chain, strip, flat helpers | crate about 5.6k; measure the gap | the dome operation is in `scx-local` |
| FC9 | `scx-threads` (new) | `solidcore-ops/src/threads.rs` and the app's `Threads` family (29 methods in `kernel-api`) | modelled and cosmetic threads | to measure | no scx home today; may split into modelled and cosmetic |
| FC10 | `scx-gears` / `scx-teeth` | `features-shaft-spline` | parity check: outline, fit, straight, master, seat, bound, round face | about 11.2k | names differ; diff by function before staffing |
| FC11 | `scx-frames` | `features-frames` | parity check: prism and sweep members, tube copes | about 2.8k | appears covered; diff by function |
| FC12 | `scx-weld` | `features-weld` | parity check: beads, symbol marks | about 1.9k | `symbol.rs` exists; diff by function |

Order: FC10 to FC12 first (parity checks, cheap), then by app use as research 88 §1.6 orders rows.

Research 88 rows that now sit in family crates: PT27 (lip) and PT38 (emboss) in `scx-plastic`;
PT31 (fair), PT32 (fill) and PT37 (bridge) in `scx-surfacing`; PT41 (point path, helix) in
`scx-paths`.
