# Bodies the mesher's boundary tests read

Bodies in `scx-record`'s text form, each made by scx from a case of solidcore's public fillet
corpus (`kernel_cases/fillets`, Apache-2.0). `tests/boundary.rs` says what is in each.

| File | Case |
|---|---|
| `break_beside_end_vertex.txt` | 12060-chamfer-closed-shoulder-at-tangent-seam |
| `corner_cut_by_both_faces.txt` | chamfer-slot-back-wall-across-a-rounded-groove-0-4 |
| `rail_touches_a_straight_edge.txt` | 23835-cylinder-boss-round-touches-floor-round, as built before rails were split where they touch |
| `rails_touch_at_a_seam.txt` | 23835-two-boss-rounds-touch-at-a-seam |
| `strips_rounds_leave_between.txt` | 477-fillet-cube-corner-rounds-as-wide-as-faces-reduce-fit |

`strip_at_a_near_straight_corner.txt` is the concave round of scx's own
`blends_join_at_a_near_straight_corner_only_within_the_vertex_check`, its corner 0.005 degrees
off straight.
