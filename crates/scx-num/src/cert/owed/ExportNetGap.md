A procedural (blend, sweep) face written to STEP as its stored NURBS net where the net is
not proved within the body's resolution over the face: its net's bound is past the zone,
or the face's uv box reaches past the net's domain (row `PF1477`, the pin's
`solidcore_step::write::topology::as_form`, which writes a blend, sweep or ball face's
stored NURBS form with no gap test). The gap, where known, is listed in
`Written::accuracies` against the face's `ADVANCED_FACE`. Owed: a bound, within the
resolution the file's context states, on the distance between the net and the face's
definition over the face's region.
