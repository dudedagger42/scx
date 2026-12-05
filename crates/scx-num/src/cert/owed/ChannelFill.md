A channel fill whose concave face is sized by the pin's closed-form arc clearance
(row `PT34`, `prism::fill::arc_clearance`): each side of the section is grown towards
the arcs by twice the near-miss tolerance and the first touch of the pencil of arcs
is solved in closed form, but the verdict is decided at that tolerance, not at a
proved bound. Owed: the clearance as an interval-certified distance between the arc
and each side, so the depth margin is a proved gap.
