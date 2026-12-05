A seam the STEP reader adds to a closed face where a loop's use has no pcurve whose
crossings of an iso line have a closed form (row `PF121`, the pin's `assembly::seams`
`spline_axis_in` and its `winding`, `SAMPLES` = 16; `scx_step`'s seam pass). On a NURBS
face a use with no closed-form pcurve is lifted as the polyline through the feet of 16
samples, each foot moved by whole periods next to the last, and from that polyline the
reader decides which loops wind, which iso line the seam takes and where a rim crosses
it (the crossing itself bisected on the feet); a closed-form pcurve that is not a line
or a conic in uv (a NURBS or chart pcurve on an analytic face) has its crossings read
at 16 samples too. Between two samples a pcurve could travel half a period or cross the
line twice unseen. Recorded on the seam edge. Owed: an enclosure of each such use's
pcurve between samples (its travel per step under half a period, and each bracketed
crossing the only one there), as the lines and conics have from their turns.
