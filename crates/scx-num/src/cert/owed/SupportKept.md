An end face cuts the section where a blend's foot changes support, and the blend was not built as the
sheet of both supports (`scx-blend`'s `crease_sheet/cut_seam.rs`, #2724). Either it was built on one of
the two up to that face: as far as samples of the sections show, the supports are not told apart there
within the approximation (`Parting::Close`). Or the sheet was refused and another route built it: the
sections, at samples, are on the body's surface at the faces made or beside them (`foot_changed`).
In every proof mode. The pin has no such reading.
Owed: a bound, over the whole stretch from the change to the end face, of how far the two supports, or the sections and the body, are apart.
Twin: scx-blend::rim_foot_past_corner::a_change_its_supports_are_not_told_apart_at_owes_the_bound
