A NURBS face read as a round by the pin's fillet test (the pin's
`blend::identify_fillet`, `scx_local::blend` module `nurbs`): its ribs, the iso curves
across its rails, are read only at the knots, and each is taken for an arc, a line or
an end interpolant by ten samples. Owed: the whole face enclosed about the round, a
bound of its distance from the circular section's sweep (or the interpolant's) over
every rib, not only those at the knots.
