A curve against a surface, the certified search ended with no answer, and the operation went on as
if it had found no crossing (row PF9162). Read in two places: whether an edge of the end face
crosses the end of a blend (`scx_blend::end_fits`), which would be an overflow there, and whether an
edge of a face moved parallel to itself closes on the way (`scx_local::replace`, `came_back`), which
would be refused. At a blend's end the search of one edge also ends at a cap of its own, 2048 units
of work, and owes the same there. A crossing that is found acts as it always did; a stop, and the
caller's budget spent, are passed on. The same in every mode.
Owed: the crossing decided. At the blend's end, the edge proved farther than the reach from the
section but for a stretch beside their ends; at the moved face, the corner's curve proved clear of
the face, or its crossings proved, over the stretch the corner runs and not the whole curve.
