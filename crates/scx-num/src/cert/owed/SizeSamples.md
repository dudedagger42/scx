A surface's size constants for a mesher, chord heights and turning angles in the u, v and
diagonal directions (`scx_nurbs_surface::NurbsSurface::net_constants` and
`scx_nurbs_surface::constants::surf_constants`, the pin's `nurbs_srf::compute_net_constants`
and `compute_surf_constants`), estimated from the control polygons with five evaluations
along each domain diagonal, or from a 5 x 5 grid of evaluations. The mesher's chord accuracy
rests on them. Owed: a certified bound on the surface's chord height and turning angle over
the domain in each direction, from the Bernstein enclosures of its pieces.
