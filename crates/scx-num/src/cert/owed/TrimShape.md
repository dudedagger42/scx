A UV trim whose image is slow or turns sharply where test 11 or 13 of the pin's
curve check samples it (row `R10K1`, the pin's `nurbs::b_spline_curve::p3`
`assert_valid`, `scx_check`'s trim pass): the minima of the trim's speed and of its
mapped radius are found at samples, and only the samples below the tolerance are
passed to the certified image bound (`scx_surface::certify_image`). Owed: the minima
enclosed over the whole trim, and the zero-speed stretches at a tangent end certified
(the pin's `stretch_clears_on_surface`).
