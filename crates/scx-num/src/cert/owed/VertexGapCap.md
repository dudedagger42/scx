A plane face that caps the gap left at a vertex whose faces' new surfaces do not meet
in one point (row `PT16c`, the pin's `offset_executive::step_gaps::cap_vertex_gaps`
and `cap_gap_polygon`): each face's loop is closed at the vertex by a straight segment
between its edges' new ends, measured on the face's new surface at sample points only,
and the segments' polygon is filled by its Newell plane. Owed: a bound that each
straight side lies on its face's surface over its whole length (a ruling, or a
plane's own line), and that the polygon's corners lie on the cap plane.
