A face that curves tighter than the centre's offset off it somewhere along the edge (row
`PF1292`, the pin's `ball_is_regular`, refused `TooTight`; `scx_blend::trace::ball_regular`):
the focal margin `1 - d k` (`k` the face's largest curvature toward the centre) read in `f64`
at the 32 stations of the pin's scan, or at the golden-section least of that margin between
them, and the size named by bisecting the radius at the worst station and minimizing it along
the edge. A ball the scan finds regular is not claimed regular by it (the trace proves its own
run); only the refusal, and the size it names, is sampled.
Owed: the curvature enclosed at that station (a lower bound on `k` with `1 - d k` below
`-FOCAL`), and the named size enclosed.
