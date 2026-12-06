The far edge of a free ruled strip off a body's edge chain (row `KC-23`,
`scx_surfacing::ruled`; the pin's SolidCraft kernel `surface_ruled::far_curves`): where the
rulings turn freely along the edge (a normal turning along a free-form face, a tangent
continuing a face round a free-form curve) their ends lie on an offset curve with no exact
NURBS form, and the strip's far edge is the pin's weighted least-squares curve on the edge's
own knots and weights instead: closeness to the rulings' ends at the Greville abscissae,
fairness, end tangents along the chord, and matched first and second derivatives at smooth
shared joints. The strip is exactly the ruled surface between the edge and that curve. Owed:
a certified bound of the distance from the fitted curve to the rulings' ends over the whole
edge (not only at the fit's samples), or the exact image of the edge where the rulings make
one (an affine map is already taken exactly).
