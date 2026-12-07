A side of a STEP spline surface closed in one parameter taken as a pole from samples (the
pin's `assembly::seams::spline_axis_in`, #26121): the certified enclosure of the side
(`NurbsSurface::iso_reach`: the control row of a whole clamped side, else the hull of each
Bezier piece) is open, because a hull reaches past the ball while the side itself may lie
inside it, so seven points at the side's eighths are read against the reach
`1e-9 (1 + |p|)`. The edges built to that pole (the seam to it, a meridian of a slit) owe it.
Owed: a certified enclosure that decides, for example the side's Bezier pieces subdivided
until their hulls lie inside the ball or a point of the side is certified outside it.
