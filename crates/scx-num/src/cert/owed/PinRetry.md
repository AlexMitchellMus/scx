A pin catch-and-retry ported as written for parity (Brett 12-05; coord parity-debt RD rows):
after one method fails or refuses, the pin tries again another way (a wider tolerance, another
method), and scx follows it rather than choosing the route up front. Each site names what is
retried, on which refusal, the pin function and its RD row. The first site is
`scx_boolean::faceface::runs_along` (RD1): a curved piece read along an open boundary edge
whose paired path is not proved within the coincidence is proved again within the ball of an
end vertex of the edge (the pin's `tail_gap_within_vertex_ball` after
`curve_piece_runs_along_edge`, in `classify_edge_interval`, #18065); it changes no verdict
(the piece is read along the edge either way) and only certifies more pieces. The kind's pin
method is that first site's; every other site names its own. Owed: a geometric decider that
chooses the route up front, so that no second try is needed (or the retry kept, with a
For/Against, after parity).
