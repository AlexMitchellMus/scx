A torus's contour drawn by hidden lines as chords between its exact closed-form points (row
`PF1506`, the pin's `hlr/surface.rs` `Rev::silhouette`, reached through `rev_silhouette`, whose
polylines carry a sampled deviation): each chord is halved until the contour's part lies within
1e-7 of the scene's size of it, but that distance is measured at the chord's middle only (the
contour's image is the spine ellipse's image offset by the minor radius, which is not rational
and has no control hull), and the drawing's piercings by other bodies' faces are found along the
chords. Owed: a certified bound on each chord's sag over its whole part (from the offset
curve's curvature over the part), and the crossings and piercings of the exact contour,
certified complete, in place of chords and one refinement.
