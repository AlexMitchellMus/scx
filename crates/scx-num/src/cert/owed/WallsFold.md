Whether the ruled walls between two loft sections in parallel planes fold through themselves
(`scx_make::loft` matching, `folds::walls_fold` and `folds::unfolded_start`, row PF2087; the
pin's `loft_sections::folds::walls_fold` and `unfolded_start`, #27055): the angle between the
wall's normals at its two ends, signed about its line, is read at 32 samples a piece (at most
4096 a run), a fold where a sample is within 1e-9 of half a turn or two in a row lie either
side of it; a smooth section's start is chosen on a grid of at most 2048 starts by the worst
sampled angle. A fold between two samples that comes back before the next is not seen, and the
chosen start's worst angle is a sampled one. Owed: the end-normal angle bounded over each piece
(an enclosure of `A' x D` against `B' x D` along each span pair that proves it stays off half a
turn), so a loft is refused exactly where its walls fold and a start is proved free of folds.
