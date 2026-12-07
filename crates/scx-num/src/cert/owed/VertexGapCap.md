A plane face that caps the gap left at a vertex whose faces' new surfaces do not meet
in one point (row `PT16c`, the pin's `offset_executive::step_gaps::cap_vertex_gaps`
and `cap_gap_polygon`): each face's loop is closed at the vertex by a straight segment
between its edges' new ends, and the segments' polygon is filled by its Newell plane.
Each straight side's distance from its face's surface is bounded over its whole length
(the pin's `chord_on_surface`, by the certified gap). Owed: a bound that the polygon's
corners lie on the cap plane (they are measured there in floating point only).
