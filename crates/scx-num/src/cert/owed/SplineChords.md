A NURBS edge or traced silhouette drawn by hidden lines as chords between its exact points
(row `PF1462`, the pin's `hlr.rs` `screen_samples` and the sub-chord refinement of its
crossing search): each chord is halved until the curve's part lies within 1e-7 of the scene's
size of it, a bound proved by the part's Bézier control hull, and two chords that miss but lie
within their bounds of each other are crossed again as 16 finer chords each. Owed: the
crossings of the exact rational image with the other curves, certified complete (the planar
widening of rational Bézier crossings), in place of chords and one refinement, which can miss
two crossings closer together than a finer chord's bound.
