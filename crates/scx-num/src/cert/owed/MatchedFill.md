The matched fill (`scx_make::fill_matched`, row PF1704; the pin's SolidCraft geometry
`fill_matched::fill_matched`, its checks in `achieved`): one bicubic height field over the
hole's plane, least-squares fitted to the neighbours' position, tangent plane and normal
curvature across the loop. It is accepted when, at the loop's stations (16 to 4096 per
side, fitted and halfway checks), it lies within the tolerance of the loop, its normal within
the angle tolerance of each G1/G2 neighbour's (clear of clashing corners) and its normal
curvature across the loop within the curvature tolerance of each G2 neighbour's (clear of the
15% corner fades). Nothing between stations is proved. Owed: enclosures of the angle and the
curvature difference along every side, over whole spans of the height field and the
neighbour (the gap is already certified by the pcurve writer).
