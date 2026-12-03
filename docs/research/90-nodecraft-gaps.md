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
| N1 | Booleans read NURBS and procedural faces wherever the operands meet (`BooleanUnsupported::Nurbs`) | Parity: solidcore does these | Large, Opus | Already port work (boolean and ssi areas). Rank it within the boolean area by the refused-as-NURBS count. A line in a flat patch, the NURBS edge foot and a coplanar neighbour built (12-03), see 88 N1a as built. |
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

N2 is built: see research 88, "PF515 as built (12-03)".

N4a is built: see research 88, "PF517 as built (12-03)".

N4b is built: see research 88, "PF518 as built (12-03)".

## 4. N6 design: joining histories at a Boolean (PF595, 12-03)

**What the Boolean already gives.** A Boolean's `Done.changes` is an edit of `a`. An entity of `a` keeps its
id, or is named in origins as `Face(f)`, `Edge(e)` or `Vertex(v)`. An entity of `b` is named as
`Operand(1, ·)`, or listed as a `Coincidence` from operand 1. An intersection edge names the faces it lies on.
This is the pin's whole Boolean history: `boolean_tagged` tags the operands 0 and 1, and the result reads
(operand, index) sets per face and edge. It is already ported and tested: `issue_1462_boolean_attributes`
in `scx-boolean/src/tests/whole.rs`. The pin has nothing that composes histories across a graph. An app
of the pin re-tags each call's operands.

**What is missing.** A node graph keeps one history per node, back to the graph's sources. `Changes::then`
composes a chain, but a Boolean node has two chains. `then` reads `b`'s entities only as `Operand(1, id)`
in `b`'s own ids. A made body's history (`Changes::made`) names every entity `Free`, so composing from it
loses which source an entity came from.

**API** (scx-brep, beside `then`):
- `Changes::of_operand(body, k) -> Changes`. This is `body` as operand `k` of a history that starts from
  nothing. Every live entity is created, and each one's origin is itself in operand `k`. It is the source
  for a graph's leaf node: a maker, a loader, or any body the app treats as given.
- `ha.join(hb, boolean, &body, b) -> Changes`. `ha` is operand A's history: an edit of the body A
  started from. `boolean` is the Boolean's `changes`: A edited, with B as operand 1, giving `body`. `hb` is
  B's history. The result is one history of `body` from A's start, with B's origins read through `hb`:
  - B's entity `e` stands for its origins in `hb`.
  - The operands of both `ha` and `hb` keep their numbers, as in `then`. An entity of B's start body
    (kept by `hb`, or named by it as a part or an offset) becomes `Operand(b, ·)`.
  - B's `Free` entities stay `Free`. An `Offset(g)` in `hb` is read as coming from `g`, because there is
    no "offset of an operand's entity" origin.
  - A coincidence from operand 1 is read through `hb` in the same way. When it lies on an entity that is
    new in the joined history, it joins that entity's origins: both operands' tags, as the pin's
    `coincident` rule gives. When it lies on an entity of A's start body, it stays a `Coincidence`, one
    for each operand entity of the same kind that it stands for.
- An app numbers its sources once across the graph and starts each leaf with `of_operand(&leaf, k)`. A
  leaf's start body is empty, so `b` is read only for a history that has a start body. No remap function
  is needed. Two leaves: `of_operand(&a, 0).join(&of_operand(&b, 1), done.changes, &done.body, 1)` gives
  every result entity as created, tagged `Operand(0, ·)` or `Operand(1, ·)`.
- A chain, `(A ∪ B) − C`, joins at each Boolean: `h1 = of_operand(a, 0).join(&of_operand(b, 1), d1.changes,
  &d1.body, 1)`, then `h2 = h1.join(&of_operand(c, 2), d2.changes, &d2.body, 2)`. Every face of the result
  is tagged by the leaf it came from (0, 1 or 2), in that leaf's ids. A linear edit between Booleans
  composes with `then`. The tags are in the leaves' ids, so `carry` takes the app's per-leaf tables.
- What is new is told apart from what is carried by the kind of its origins. A carried entity names an
  operand entity of its own kind: `Operand(k, Face(·))` for a face, and `Operand(k, Edge(·))` for an
  edge. An edge born where the operands meet names no edge. Its origins are the face of each operand that
  it lies on, so it carries both tags without being a piece of either. A Boolean never makes a face from
  nothing: every face is a piece of an operand face, so each face carries an operand's face tag. A face
  whose lineage holds both operands is a coplanar overlap, where one operand's face lies on the other's.
- A Boolean of one `&Brep` with itself runs no stage and reports A's changes only (BO20), so the join carries
  A's tags alone.
- No `into_parts`: `Done`'s fields are public, so `let Done { body, changes, .. } = done` already gives
  both owned.

**Cost.** Nothing on the Boolean path changes. `join` is a function on `Changes` that runs only when an app
calls it. It costs one `then` plus a pass over `hb` and over the Boolean's operand-1 origins. A Boolean
that nobody joins does the same work as on main.

**Deferred.** PF680: an n-ary join for `boolean_all` and the tool lists of `split_faces` and `imprint`
(operands 1..n, each with a history), if NodeCraft asks for it.
