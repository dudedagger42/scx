A paper stroke cut around crossings and boxes (row `IN1`, the pin's
`geom::paper_gaps::cut`): the parameter bounds are intersected and the excluded
intervals complemented in `f64` with the pin's absolute and angular tolerances
(`1e-9` mm, `16 EPSILON`), so a crossing or a parallel stroke within them is decided
by the tolerance, not a proof. Owed: the cuts' parameters as certified intervals.
