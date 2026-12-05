A NURBS surface that `scx_surface::recognize` does not prove a plane, sphere, cylinder,
cone or torus, recognised instead as a general surface of revolution, an extrusion or a
ruled surface between two curves, or given the free-form verdict (`scx_surface::surface_shape`,
the pin's `srf_nurb::Surface::surface_type`, `N_SrfType`), from its iso curves at `2p + 1`
stations per span, each read by `scx_nurbs::NurbsCurve::shape`. Owed: a bound on the
surface's distance from the recognised kind between the stations, and on each iso curve's
from its line or circle (`ShapeSamples`). The analytic kinds owe nothing: their deviation
is proved.
