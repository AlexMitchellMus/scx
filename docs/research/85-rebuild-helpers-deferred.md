# 85. Shared rebuild helpers (`scx-rebuild`): deferred idea

Status: recorded 11-30 for a later revisit. Deferred by the owner on 11-30: finish the existing scx
work first. Nothing here is scheduled. When it is picked up, the first step is the design study RB10
(below), not code.

## 1. The question

Should scx provide helpers for building a feature timeline, so several CAD programs can share them
instead of each writing its own? The helpers in question are a dependency graph, parallel evaluation
and edit caching. The programs include SolidCraft and SurfaceCraft.

## 2. What already exists, or is being built (research 84)

- **Reuse of the prefix before an edit point** is the app timeline's job. Kernel determinism and
  immutable `Arc` bodies make it exact.
- **RB5** (merged 11-30): `Brep::content_hash` and `Brep::same_content`, plus the same pair on
  finished faces and edges.
  - An app can compare a rerun operation's output with its previous output. If they are equal, it
    keeps the old body, and downstream features whose inputs are otherwise unchanged keep theirs. This
    is early cutoff.
  - The hash only finds candidates; a full word compare decides. A hit is therefore bit-identical.
- **RB1–RB4, RB9:** memos that persist across rebuilds, evicted on rules that ignore what results
  contain.
- **RB6–RB8** are still queued: the operation memo in the feature layer, the interner, and per-use mass
  terms.

## 3. The proposal (working name `scx-rebuild`): a thin, opt-in crate

**In scx:**

- **Operation graph:** stable node ids. An edit marks downstream nodes dirty, and evaluation runs in
  dependency order. The crate is generic over a node trait and knows no app concepts.
- **Memo:** a node is skipped when its parameters and inputs compare equal. Propagation stops when its
  output is unchanged (`same_content`). Old results are kept or dropped by RB1's retention rules: last
  use and a size cap, never what they contain.
- **Deterministic parallel evaluation:** independent nodes run at the same time. Results, errors and
  work counts are identical to sequential evaluation, the same guarantee SK-arch gives sketch
  components. Two rules make that hold:
  - the error reported is the first in topological order;
  - each node is charged its own budget.
- **Lineage passthrough:** each operation's `Changes` (which output faces came from which input faces)
  are carried along, so an app can re-find a referenced edge after an upstream edit.

**Left in each app:**

- Feature definitions, parameters, UI, document format and undo.
- Naming policy: which entity an ambiguous reference means after an upstream edit. scx supplies lineage
  and geometric matching; choosing among the candidates is a product decision.

## 4. For and against

**For:**

- Several apps would otherwise each write this.
- Whether reuse is correct rests on kernel guarantees: determinism, content equality and budgets. That
  is easiest to keep right next to the kernel.
- A deterministic parallel scheduler is subtle; it is worth writing once.

**Against:**

- A generic graph may not fit every app's document model.
- SolidCraft already has a document layer, so adopting the crate means a switch-over.
- Mitigation: design against SolidCraft's actual timeline, and keep the crate generic over a node trait.

## 5. When revisited: RB10 design study

1. Read SolidCraft's document and timeline layer: how features, references and rebuilds work today.
2. Read the incremental and parallel build literature, for example salsa (red-green early cutoff) and
   "Build systems à la carte" (Mokhov, Mitchell, Peyton Jones). Read only permissively licensed code.
3. Propose the node trait, the memo key, the scheduler and the error and budget rules.
4. Run an adversarial review, then record proposed 04 rows.

Prerequisites: RB2–RB4 and RB9 merged; RB6 at least designed.

## 6. Related open item

Geometric equivalence ("the same shape built differently") is not covered. RB5 is exact content
identity only. A geometric comparison would let a rebuild with one-ulp drift, or a renumbered body,
still hit. It was offered 11-30 and is not scheduled.

## 7. Parallel span certificates (deferred 11-30)

The 11-30 gist review found no task for running span and gap certificates in parallel. 66 §15 sets the rule:
compute in parallel, commit serially, reduce in a fixed order so results are bit-equal at any thread count.
The `&Brep` and draft types are already `Send + Sync`. When revisited, measure which certificate batches
(the finish, the check, blend station proofs) are large enough to gain, then write rows. Deferred so the
existing scx work completes first.
