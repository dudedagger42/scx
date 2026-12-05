The extension margin a kept face's surface is continued by round a replacement
(`scx_local`'s local reach, the pin's `reach::local_extension_reach` and `corner`), whose meetings are read at
`MARGIN_STATIONS` stations per edge and at the vertices by Newton's method on tangent planes
(beside a new plane, cylinder, cone or sphere both its move and its meeting with the kept face
over the edge's normal sections are certified, `scx_local::replace::reach::bound` and `net`;
a meeting not proved there, a new NURBS or torus surface, and every vertex are read at the
stations),
and the length across a side of the continued box (`scx_surface::extend_by_margin`, the pin's
`shortest_across`), read at stations of the box (`scx_surface::MARGIN_BASIS`). They size the
continuation only: every section cut on the continued surface is certified, and a margin short
of a meeting between stations is the gap refusal, not a wrong body. Owed: the interval bound of
the reach at each corner and beside a new NURBS or torus surface (the pin's `reach.rs`, `reach/net.rs`,
`reach/quadric.rs`), and the lower bound of the length across from the control rows.
