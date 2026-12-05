Two NURBS patches the general method refuses, traced by the field path against an
implicit form fitted to one of them (row PT600, the pin's `patches::algebraic` with
`intersect_bodies`): the polynomial of least degree, up to 10, whose composition with
every Bézier cell of the patch is zero to `1e-11` of its terms' scale, found as the null
vector of the composition matrix. The field path then traces the other patch against it as
against an analytic kind's form, with the distance of the form's zero set from the patch
taken as the fit's residual over the least gradient at a grid of the patch's points.
Owed: an enclosure of that distance over the patch (the composition in interval
arithmetic and a lower bound of the gradient near it), and a proof that no other sheet of
the zero set lies within reach of the other patch, so that every zero traced is on the
fitted patch (PF1108).
