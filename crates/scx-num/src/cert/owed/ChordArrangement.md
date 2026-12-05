A region Boolean whose operands have an ellipse arc or a cubic (`scx_planar::boolean`,
row PF1037; the pin's chording of such curves in `prism::profile::flat_pieces`): each
such curve is cut as chords (24 to a cubic, 96 to an ellipse's turn), the arrangement
runs on the chords, and each stretch of a result's loop on chords of one curve is put
back as the exact curve between where Newton finds it meets its neighbours. Owed: a
bound of each curve's distance from its chords (the flatness of each span, as
`scx_nurbs::deviation` gives for a curve), so that every crossing and touch of the exact
curves, and no other, is one the chords show.
