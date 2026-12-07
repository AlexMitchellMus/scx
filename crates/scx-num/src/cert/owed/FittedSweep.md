A sheet thickened on a procedural surface with no exact net of its own and no exact route to
one (a path or screw sweep, an in-volume surface, a drafted wall, a placed or flipped offset;
row `PF716` slice 2, `scx_offset::thicken`, `Read::sweep`): the proof that the swept sheet
`S + s N` is one to one runs on the surface's fitted net, certified within its recorded bound
of the definition and within the resolution's approximation tolerance, not on the surface
itself. The net's points are within that bound of the surface's, but its normals are not
bounded against the surface's, so the proof says nothing exact of the true sweep. The pin
builds the thickened body from the offset faces and checks their pairs on the built body
(`OffsetExecutive::shell_brep`), reading a procedural surface by its approximating net.
Owed: the one-to-one proof on the definition itself (an interval jet of `S + s N` from
`Procedural::eval` over cells, as `crate::sweep` does on a net), or a bound on the net's
normal against the definition's carried into the proof's separation tests.
