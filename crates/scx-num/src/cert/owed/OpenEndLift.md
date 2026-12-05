The 3D curve of a round's open end on free edges on no one plane (row `BCE5-1`, the pin's
`calc_fillet_end_with_lookup`, `fillet_geom/p6.rs`), on a procedural round whose net has no
exact form: the pin's uv conic or Hermite lifted as the cubic fit of its image (`scx_blend`
`open_end::lift`, `fit_within` through its end points, half the approximation tolerance).
The fit's same-parameter distance is certified against the net's NURBS form over the curve's
box, with the net's bound added, not against the round itself. Owed: the rib's gap from the
round itself proved (`scx_surface::pcurve_edge_gap` as a span certificate, as `scx_offset`'s
rim images are), then recorded Certified. On a plane the image is exact, and on an analytic
round or an exact net the fit is certified against the exact form; neither owes anything.
