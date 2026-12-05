Two NURBS patches met along their own sides (row PF693, the pin's
`find_boundary_start_points_under` with `add_boundary_curve`): a range of one patch's side
that lies on the other patch is a curve of the intersection. The distance of that curve
from both patches is a bound, recorded as computed. What else the patches have in common
is read as the pin reads it: where the curve is coincident (the normals and curvatures
agree at its middle, `compute_curve_type`) nothing more is looked for, otherwise the
rest is searched in the pieces of the patches that do not meet a curve already found.
Where the sides only cross the other patch, the curves are marched from those points
first, as the pin traces from its boundary start points (`SurfaceIntersector`'s
`trace_curve` loop in `p5`), and the rest is searched away from them alike.
Owed: that the patches do not meet away from the curves found by more than the
resolution, beside a curve and, at a coincident one, anywhere.
