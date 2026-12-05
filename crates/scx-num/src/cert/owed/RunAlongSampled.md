A piece of a section, or of an operand edge lying on a face, read as running along one of the
face's boundary edges (the Boolean's stage 4, `scx_boolean::faceface::judge`) where the
certificate does not close. The piece is within the coincidence of the edge at every sample
(seven at most, by halving), and its ends are held on the edge or beside it, but the paired
path between the piece and the edge's stretch between its end feet
(`scx_curve::Curve::proved_along`, the pin's `curve_piece_runs_along_edge`) is not proved
within the edge's coincidence. The pin then classifies the interval by its midpoint against
the face (`classify_face_interval`), which reads a piece that close on the boundary. A bow
past the coincidence between the samples is what can be missed. Owed: a certified bound of
the piece's distance from the edge over its whole length (a finer paired path, or the edge's
accuracy raised to a proved gap as the pin's `tail_gap_within_vertex_ball` does at a vertex).
