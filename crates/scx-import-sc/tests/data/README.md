# Vendored test input

## `issue_17016_six_section_loft_boss.brep` (Apache-2.0)

A body file (`SCBREP05`) saved by SolidCraft 0.44.1: the pre-fillet body of solidcore's public
issue #17016 (six superellipse sections lofted and joined to a radius-6 cylinder; 16 faces).
Used by `tests/native.rs` to check that a real file reads and writes back byte for byte.

- Origin: the pinned solidcore, `solidcore/crates/solidcore-ops/tests/data/`, commit
  `03e16c9ee766de5b9b1ced845e5149d62ff493b8` (where its test
  `a_cylinder_foot_round_rolls_across_the_reported_six_section_loft` reads it).
- Licence: Apache-2.0, solidcore's licence. Copied unchanged (88,108 bytes).

## `thread_rod_m10_one_turn.brep`, `thread_rod_m10_one_turn_fine.brep` (Apache-2.0)

Two body files (`SCBREP05`) written for solidcorex's PF1270 by the pinned solidcore (08ddd4cd09),
the way SolidCraft saves a body (`Body::to_record`, then `native::encode`): a cylinder of radius
5 and height 20 with one turn of a V groove subtracted, the groove `screw_sweep` of the triangle
(4.25, 0, 2), (5.5, 0, 1.28), (5.5, 0, 2.72) about the z axis at pitch 1.5. The first at
SolidCraft's thread tolerance (pitch / 10^4), the second at 1e-6. Used by
`tests/sweep_threads.rs`, against the pin's volumes of the read body and of three Booleans.
