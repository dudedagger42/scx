A face proved to lie on another face's surface by the pin's drop grid (row `PT65b`,
the pin's `surface::surface::p3::Surface::cover_coincident_surface_inner`, used by
`scx_stitch::merge_faces` for faces that are not both planes): the region's middle,
its corners and a 6 x 6 grid of its points are each dropped onto the surface by the
certified nearest-point search and found within the tolerance. Owed: a bound of the
distance between the two surfaces over the whole region (between the samples), so
the face is proved to move by at most the tolerance.
