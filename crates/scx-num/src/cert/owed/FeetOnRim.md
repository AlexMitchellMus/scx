Whether an edge a ball's foot could roll on over is sharp all along (row `PF11637`; `scx_blend`'s
`by_radius::Reader::rolls_on`): a chamfer by a ball's radius is read as the chamfer of the equal
distance only where the foot stays on its face. Past a sharp edge the two are one plane, past a smooth
one they are not. Both modes ask first for proof: over each piece of the edge nearer than the distance
the faces' normals are enclosed, and stand off running straight on by more than half a degree. A piece
that is not proved so keeps the ball under `Proofs::Prove` and `Proofs::Defer`. Under `Proofs::Sample`
the edge is read at its middle and a tenth from either end, and taken for sharp where it is at all
three: an edge that is smooth on a stretch between them is not seen, and the chamfer stands off the
ball's there. The pin has no chamfer by a radius, so the pin method is `none`. A decision site (class
`decision`): recorded `Basis::Decided` on the chamfer's face.
Twin: scx-blend::chamfer_by_radius::a_joint_no_enclosure_tells_sharp_keeps_the_ball_or_owes_it
Owed: the enclosure of the faces' normals along the whole of the edge that is so near. A re-run under
`Proofs::Prove` keeps the ball wherever that does not show the edge sharp.
