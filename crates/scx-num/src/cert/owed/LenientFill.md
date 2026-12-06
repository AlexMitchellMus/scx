A face of a display plan whose boundary crosses itself in (u, v) after the edges are mended,
filled leniently: the triangulation leaves out each boundary side that crosses one already
kept, and keeps the triangles on the inside by first-come parity (row `PF1475`, the pin's
`solidcore_tess::mesher::plan_or_fill` with `Fill::lenient`). The face is named in
`PlanStats::lenient` with the refusal it had first, so the defect upstream (its pcurves or
seams) is still reported. Owed: the face's triangles are not proved to cover its region,
nor to stay within it, where the sides left out run; the display has no hole there.
