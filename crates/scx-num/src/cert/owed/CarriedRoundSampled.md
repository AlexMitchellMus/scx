Where a flat weld bead's leg runs past its flat face onto the round the face runs on into
(`scx_weld::carry`, pin #27217 and T201; the pin's `blend::weld_bead::round_toe` and
`carried_toe`), and the round face's trim is not one `band_held` reads in closed form (an edge
other than a line along the round's axis or a circle square to it, or such a circle inside the
joint's length): that the round's face holds the band of its surface from the flat face's end
to the toe all along the joint is read at the pin's stations only (`ROUND_STEPS`, 8 steps of
the arc at each of the 33 roots along the joint, by `face_contains`). A trim of the round's face
that cuts into the band between stations is not seen. The round's radius, centre and the toe on
it are closed forms either way. Owed: each such trim curve's meetings with the band in certified
form (an enclosure of the trim against the band's lines and arcs), so the band is proved inside
the face.
