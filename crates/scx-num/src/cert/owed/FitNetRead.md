A procedural face asked in an offset, or beside an asked face, whose net is a fit of its
definition (a sweep along a path, a screw's approximation, a surface in a volume, an offset, a
draft wall), read as that net for the face-by-face join (row `PF1050`, `scx_offset`
`read_nets`; the pin's `replace_implicit_offsets` takes every B-spline base, its subclasses
included). The net is certified within `Procedural::bound` of the definition, so the result's
face on it (the moved face's offset, or a kept neighbour left on the net) is within that bound
of what the caller made, not on it. Owed: the result's faces proved within the resolution of
the definition (the net's bound under the zone, or the face offset by the definition's own
offset and its edges certified on it), then recorded Certified. A revolution's or extrusion's
closed-form net, a screw with no approximation and a blend's exact net owe nothing: a kept
face of those is put back on its own surface.
A procedural split tool with no exact NURBS image (a sweep, a surface in a volume, an
offset, a draft wall), written on its fitted net for `scx_boolean::split` and `split_faces`
(row `PF1455`, `iso_tool::sheet`; the pin's `solidcore_ops::split::cut_face` intersects the
tool as its net). The cuts lie within `Procedural::bound` of the tool, not on it. Owed: the
cuts certified on the definition. Recorded on the result where it fires.
