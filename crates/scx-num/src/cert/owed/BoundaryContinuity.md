A loft's G1 or G2 against the faces beside its first and last curve (row `PT37c`, the
pin's `network::network_surface` with an `EndCondition`, `scx_make::loft_curves_across`):
the curves are exact, but the derivatives across (the face's frame and second form at
each point) are fitted by cubics checked at quarter points within `1e-4` of their size,
so the continuity holds at those samples, not everywhere. Owed: a bound on the angle
between the surface's and the face's normals (and on their normal curvatures across)
along the whole edge.
