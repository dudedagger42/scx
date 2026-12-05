A round cut by the side face of a turn whose side rails reach the sharp edge apart
(row `BL64a`, the pin's `FilletXSideFace`), where that face is curved: the cut is the
pin's march of the round and the face (`blend::fillet_geom`'s
`calc_fillet_int_side_face`), each step's chord kept within the tolerance of both at
its middle. Owed: a certified bound of the marched cut from the two exact surfaces
(a Krawczyk box per station and a span bound between them, as [`Owed::RibTrace`]).
