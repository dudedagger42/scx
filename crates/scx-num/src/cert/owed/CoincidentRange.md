A curve lying on a NURBS surface over a stretch, the stretch found as the pin's
`coincident_drop` finds it (rows `BO23m`, PF694). The curve is broken where it meets the
sides of the patch and the surface's creases and at its own corners, as
`boundary_start_points` breaks it. Each piece is walked from its middle's foot, a station
on where its foot clamped into the patch is within the resolution, and where a piece
leaves the surface between two breaks is placed by halving. Two things can be missed: a
parting from the surface between two stations, and a meeting with a side that the search
for meetings (`scx_curve::Curve::meetings`) did not find. Owed: a certified bound of the
curve's distance from the surface over each stretch (`scx_nurbs::deviation` over the
patch's iso curves or a certified foot), and of its distance from zero off them.
