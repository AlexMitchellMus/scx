# Crease Trim Refusal: Rail Does Not End on End Face (`RollWhy::Cap`, row BL16)

## Error

```text
invalid input: blend (not yet supported): the overflow is not built: a rail does not end on the end face at the vertex (row BL16)
```

Maps to `RollWhy::Cap { vertex }` in `crates/scx-blend/src/overflow.rs` (raised from `crates/scx-blend/src/crease.rs` when an overflowing round's rail misses or runs past its planar end face at a vertex and `crease_end` / `line_cap` / run-on checks refuse the cap).

## Reproduction

1. Create two 40 × 40 × 40 mm axis-aligned boxes centered at the origin (`solid` and `solid-copy1`).
2. Rotate `solid` in world space by `rx = 0.0°`, `ry = 49.3461521149458°`, `rz = -40.889684781257°` (`x = y = z = 0`).
3. Boolean **intersect** `solid-copy1` (A) and rotated `solid` (B).
4. Apply a circular fillet (default radius / continuity `""`) to 4 edges of the intersection solid:
   - `edge:18` — center `[7.411879388586637, -20.0, 8.928281507109965]`
   - `edge:15` — center `[-13.074387484922656, -15.1347593480285, 20.0]`
   - `edge:29` — center `[-20.0, 5.424549739833854, 10.32939473224906]`
   - `edge:17` — center `[-5.600924122468499, 4.849907961387645, 20.0]`

### NodeCraft Graph JSON

```json
{
  "nodes": [
    {
      "id": "solid",
      "type": "solid",
      "values": { "primitiveType": "box" }
    },
    {
      "id": "solid-copy1",
      "type": "solid",
      "values": { "primitiveType": "box" }
    },
    {
      "id": "translate",
      "type": "translate",
      "values": {
        "rx": 0.0,
        "ry": 49.3461521149458,
        "rz": -40.889684781257,
        "space": "world",
        "x": 0.0,
        "y": 0.0,
        "z": 0.0
      }
    },
    {
      "id": "boolean",
      "type": "boolean",
      "values": { "mode": "intersect" }
    },
    {
      "id": "fillet",
      "type": "fillet",
      "values": {
        "continuity": "",
        "edges": [
          { "center": [7.411879388586637, -20.0, 8.928281507109965], "id": "edge:18" },
          { "center": [-13.074387484922656, -15.1347593480285, 20.0], "id": "edge:15" },
          { "center": [-20.0, 5.424549739833854, 10.32939473224906], "id": "edge:29" },
          { "center": [-5.600924122468499, 4.849907961387645, 20.0], "id": "edge:17" }
        ]
      }
    }
  ],
  "connections": [
    { "from": "solid-copy1", "to": "boolean", "in": "a", "out": "shape" },
    { "from": "solid", "to": "translate", "in": "shape", "out": "shape" },
    { "from": "translate", "to": "boolean", "in": "b", "out": "shape" },
    { "from": "boolean", "to": "fillet", "in": "shape", "out": "shape" }
  ]
}
```

## Where to Look

- `crates/scx-blend/src/crease.rs`: `RollWhy::Cap` sites at `cut_rounds` (`beyond` / `convex_edges_at` check on `cut.past`), `prepare` / `take` (`ran_on` / `ran_past`), `line_cap` / `crease_end`.
- `crates/scx-blend/src/overflow.rs`: `RollWhy::Cap`.
