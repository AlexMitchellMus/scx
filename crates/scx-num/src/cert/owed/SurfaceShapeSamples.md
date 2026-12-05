A NURBS surface recognised as a surface of revolution, an extrusion or a ruled surface
(`scx_nurbs_surface::NurbsSurface::shape`, the pin's `srf_nurb::Surface::surface_type`,
`N_SrfType`) from its iso curves at `2p + 1` stations per span, each read by
`scx_nurbs::NurbsCurve::shape`. Owed: a bound on the surface's distance from the
recognised kind between the stations, and on each iso curve's from its line or circle
(`ShapeSamples`).
