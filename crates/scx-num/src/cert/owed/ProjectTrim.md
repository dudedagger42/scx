A projected curve's pieces on a face (row `IN4`, the pin's
`topology::face::create_curves_by_trimming` under `project_curve_onto_brep`): the
image on the face's surface is exact, and where it enters and leaves the face is found
by classifying points of it against the face's loops at sample steps and bisecting each
change of side to the coincidence. Owed: a bound that no run of the image shorter than
a step enters or leaves the face between two samples on the same side.
