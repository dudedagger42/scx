Two NURBS patches taken for one surface over a region (row PF694, the pin's
`base_coincidence_check` for a partial overlap): where a side of one lies on the other
over a stretch, the two have one point, one tangent plane and one second fundamental form
at the stretch's middle, within the pin's `check_shape_match` limits, and lie on one side
of it. The region is what both faces cover, bounded by their own edges: steps over each
patch from that middle are read against the other, and patches that part inside both are
refused. The rest of the pair is searched in the pieces that points of each show apart, as
at [`Owed::BoundaryCurve`], whose debt the pair has too. Owed: a bound of the distance
between the patches over the whole region, and that they do not meet away from it and the
curves found.
