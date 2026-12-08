Where two NURBS patches stand on opposite sides of the plane of a rim each has in it
(`scx_ssi` general `plane::boundary_plane`, the pin's `do_boundary_plane_test`, which takes
whatever `global_curve_intersect` answers for the two rims), the rims' meetings as
`scx_curve::Curve::meetings` finds them where neither `Curve::proved_places`,
`Curve::one_run` nor `Curve::one_touch` proves them to be all, and its stretches do not
cover both rims whole: a touch or a small-angle crossing of two general rims. Owed: every
meeting of the two rims enclosed (each proved alone in its place), so no other is missed.
Where an overlap was not proved along too, its `MeetingOverlapSampled` is shadowed by this
kind on the result: certifying this one re-checks the overlaps' bound as well.
