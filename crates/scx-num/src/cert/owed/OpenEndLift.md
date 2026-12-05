The 3D curve of a round's open end on free edges on no one plane (row `BCE5-1`, the pin's
`calc_fillet_end_with_lookup`, `fillet_geom/p6.rs`): the pin's uv conic or Hermite on a round
that is not a plane, lifted as the cubic fit of its image (`scx_blend` `open_end::lift`,
`fit_within` through its end points, half the approximation tolerance). The fit's
same-parameter distance is certified against the round's NURBS form over the curve's box
(exact for an analytic round; a procedural round's net, its bound added), not against the
round itself, as the pin's `LiftCurve` fits to a tenth of its approximation tolerance. Owed:
the rib's gap from the round itself proved (`scx_surface::pcurve_edge_gap` as a span
certificate, as `scx_offset`'s rim images are), then recorded Certified. A plane round's
image is exact and owes nothing.
