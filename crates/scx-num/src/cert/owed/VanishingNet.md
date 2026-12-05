A round's net up to the start of its closing piece at a vanishing end (research 80
`BL52d`) on a support with no closed form, a NURBS or procedural face (row PF840,
`Ctx::vanishes_on_a_net` in scx-blend geom.rs, chosen from the run and its supports
before the net is built): fitted by the pin's sampled fit (`blend::fillet_solver`,
`test_span_accuracy`), each span's distance from the exact sections read at its sample
points and the span halved while over. Toward the end the supports turn tangent, the
station system turns singular, and the span's series widen faster than its length
narrows, so the certified net stops at the bisection floor over hundreds of spans (383
of 4139 on the concave-first peg at r 2, after about 2 s), and on a net support no rail
has a closed form to stand in for the net's bound: nothing bounds the net near the
vanishing end. Owed: a bound of the net near the
end that does not go through the station system's inverse there, as the closing
piece's backward bound does past it.
