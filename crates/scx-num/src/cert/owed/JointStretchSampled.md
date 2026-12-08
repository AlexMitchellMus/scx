Where an edge that is not a line in a planar face's plane lies on another part's face
(`scx_weld::stretch::stretches_on`, row PF2162; the pin's `blend::weld_bead::stretches_on`,
#27265): the edge is read at 65 evenly spaced stations, each stretch's end placed between a
station on the face and the next one off it by 48 halvings and pulled back by twice the zone.
A gap in the face between two stations is not seen, and a stretch shorter than a station's
step may be missed. Owed: the edge's meetings with the face's boundary in certified form (an
enclosure of the edge against each trim that proves every crossing, as the closed-form route
does for a line in a plane), so every stretch is found and each end is placed within a proved
bracket.
