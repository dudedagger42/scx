A curve offset along a surface by the pin's geodesics (row `IN3`, the pin's
`curve::geodesic_offset`): each station's geodesic integrated by Runge-Kutta until two
step counts settle, the ends interpolated by a cubic, and the cubic measured against
shot geodesics at its span middles only. Owed: a certified bound of each geodesic's
end (an enclosure of the integration) and of the cubic between the stations.
