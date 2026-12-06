# 93. Pin-shaped ports: where scx copied solidcore's approach

Status: started 12-06. This is a list to revisit after the SolidCraft swap. Nothing here is
scheduled.

For parity, scx sometimes ports solidcore's method as it stands, when a method designed for scx
would take longer. This doc lists those places, so they can be redone in scx's design later.

Other catalogues already cover the debts that show up in results. This doc does not repeat them;
it points to them:

- **Sampled results** carry an `Owed` code (`crates/scx-num/src/cert/owed.rs`). Each is in the
  ledger with the pin method and the proof still owed.
- **Retries** carry `Owed::PinRetry` or `Owed::ScxRetry`, each with an RD row.
- **Slow-downs** go in `13-slower-than-solidcore.md`.
- **Wrong in solidcore too** goes in `12-solidcore-bugs.md`.

This doc adds what those miss: ports that are exact, or certified, or simply working, but shaped
like solidcore. They are not shaped like scx (see `01-architecture.md` and `07-conventions.md`).

## How entries get here

- **Builders:** every slice report has a `pin-shape:` line. It is `none`, or one line per place
  where the slice ported the pin's approach and an scx-idiom design was considered and deferred.
  That line says what was ported, what the scx-idiom version would be, and what it would gain.
- **The coordinator:** checks the line at vetting and adds the entry below.
- **The ledger:** the row's `note` column starts with `pin-shape:` and points here.

## Entries

| # | Area | Ported as the pin does | scx-idiom alternative | Gain | Refs |
|---|---|---|---|---|---|
| PS1 | blend | `fillet_two_distances` on a cylinder rim: a conic-section blend fitted as a net (pin `prepare_conics_along`) | an exact revolved-conic surface class | 48x op cost (SD32); exactness | PF1391, NC3-1, SD32 |
| PS2 | hlr | spline edges and traced silhouettes imaged as chords, crossings found on chords plus one 16-sub-chord refinement (pin `screen_samples`) | certified Bezier crossings on the exact image (`scx_planar` Bezier pairs, PF1378 2b/2c) | retires `Owed::SplineChords` | PF1462 |
| PS3 | planar | a near-tangent touch inside a joint's reach read as the joint's end (`boolean::at_end_near`), standing in for the pin's 1e-3 sampling and `merge_nearby_endpoints` | certified tangency clustering in `cross.rs` (a lens narrower than the resolution decided as one touch) | one rule instead of a special case | PF1464, PL1-4 |
| PS4 | planar | near-tangent turns at a vertex ordered by the pin's angle rule (`first_turn` / `leave_same_way`), its fixed 1e-3 scaled to the zone | turn order from certified curvature comparison | no threshold | PF1441, PL1-2 |
| PS5 | surfaces | `Definition::Offset` and `DraftWall` faces stripped to raw NURBS before `replace_faces` (5 sites: `scx-offset` meets, read_nets, thicken; `scx-local` motion, draft/wall), as the pin keeps nets | procedural faces through the general SSI and `replace_faces`, with a C1 net certificate | the PF1107 12.7x offset-sheet cost; exactness | architecture gist 12-06 (credit: brett19's analysis gist), SD rows for PF1107/PF1116 |
| PS6 | curves | offset, intersection and helix edges fitted to `Curve::Nurbs` up front, as the pin does | a procedural 3D curve kind with a lazy certified net | per-edge fitting cost (PF1107); several `Owed` fit kinds | same gist |
| PS7 | step | a procedural face exported as its stored net with no gap test (pin `as_form`) | exact STEP forms (`OFFSET_SURFACE`, revolution, extrusion) where one exists | lossless exchange | PF1477, `Owed::ExportNetGap` |
| PS8 | tess | a face every method refuses filled leniently (pin `stats.rs` lenient) | a certified fallback mesh, or a typed hole the app can show | retires `Owed::LenientFill` | PF1475 |

Pending (decided when the slice lands):

- **PF1465** (thicken loft-sheet creases): if the pin's march is ported, the alternative is a
  crease-guided meet, solved in the plane normal to the crease at each station.

## Backfill

Ports landed before 12-06 are being tagged from the `04-decisions.md` For/Against rows, the 88
sections and the ledger notes. The backfill is not finished, so this list is incomplete.
