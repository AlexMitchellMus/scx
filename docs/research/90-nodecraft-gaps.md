# 90. NodeCraft's review of scx: tasks taken on

Status: recorded 12-03, queued behind the port work. Items are staffed after the port work is done, or
earlier when a builder is free. Nothing here goes ahead of slow-downs, the pin move or finishing the port
(docs/04 §1 priority order).

## 1. Source

NodeCraft, a node-graph CAD app that uses solidcore today, reviewed scx at `8189ffe` (12-02) for what it
would need before switching. This doc records what the review found, as checked against scx main
`09ba07a0` (12-03), and the tasks scx takes on.

Already out of date when checked:
- Tessellation of parabola and hyperbola edges has landed (PT5b).
- A proved angle bound on NURBS and procedural faces has landed. Three tessellator refusals remain (N2).

Left with NodeCraft:
- the persistent-naming scheme itself (scx supplies `Roles`, `Changes` and, after N6, joined histories);
- a bridge from its own STEP path to `scx-cadir`;
- running `scx_check::contract` once in its wrapper on what it keeps;
- one `Document` per graph. Refusing a body from another document (`OtherDocument`) is by design.
  Changing that would need a tolerance per node, which goes against tolerances as data.

Settled 12-03:
- NodeCraft may be named in scx's docs.
- Apps follow scx to Rust 1.100, so there is no MSRV task.

## 2. Tasks

| # | Task | Kind | Size | Queue |
|---|---|---|---|---|
| N1 | Booleans read NURBS and procedural faces wherever the operands meet (`BooleanUnsupported::Nurbs`) | Parity: solidcore does these | Large, Opus | Already port work (boolean and ssi areas). Rank it within the boolean area by the refused-as-NURBS count. |
| N2 | Tessellator: the three remaining refusals: a NURBS edge whose speed may vanish; a pole whose turn is unproved under an angle bound; a C0 crease crossed between samples | Fix row | Built (12-03), see 88 PF515 as built | PF515 |
| N3 | Every maker takes `Cx` (stop flag and work budget): `extrude`, `revolve`, `sweep`, `scx_taper::extrude`, the primitives, and any other maker that takes only `&Document` | Idiom: one signature per op | Medium, mechanical, Sonnet | PF516 |
| N4a | One `Featured`: it is defined four times (scx-prismatic, scx-gears, scx-plastic, scx-surfacing), and the prismatic copy already differs. Move it to scx-check beside `Proved`; the family crates re-export it. | One implementation per behaviour | Small, Sonnet | PF517 |
| N4b | One trait, `Outcome`, in scx-brep: `body() -> &Brep`, `changes() -> Changes` (for `Made`, "everything is new"), `into_body()`. Implemented by `Done`, `Made`, `Featured`, `Blended`, `Sides`, `Removal` and the other result wrappers. Each family keeps its typed records. | API | Short design pass, then mechanical | PF518 |
| N5 | Error `Display` text has no `{:?}` output and is worded at the level of the operation. Entity ids stay as typed fields, and the user-facing wording stays the app's. | Idiom sweep | Built (12-03), see 88 PF519 as built | PF519 |
| N6 | Joining histories at a Boolean, with each change tagged by the operand it came from. The Boolean already knows both operands' ids, so the join belongs in the kernel. | Design note first | Design | After N4b |
| N7 | A memo that sibling evaluations can share | Deferred | — | Planned separately |

## 3. Why a trait rather than one result struct (N4)

`Done<C>` (body, changes, report) is already the common shape. `Blended`, `Sides` and `Removal` are each a
`Done` plus typed extras, and `Featured` is a `Done` after its proof.

A single struct for every result would break two rulings:
- `Made` has no `Changes` on purpose, because a new body has no inputs (research 72 S6). A single struct
  would force it to carry a `Changes` that says nothing.
- Each family's typed records (roles, regions, open edges) would move behind a generic slot.

A trait gives an app one adapter and keeps the types honest. N3 and N4 should land before any app
switches: both get harder as the API grows.

N4a is built: see research 88, "PF517 as built (12-03)".

N4b is built: see research 88, "PF518 as built (12-03)".

N2 is built: see research 88, "PF515 as built (12-03)".
