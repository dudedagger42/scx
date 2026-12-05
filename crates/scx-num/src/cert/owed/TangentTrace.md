A curve along which two surfaces touch, traced by the pin's tangent curve pass
(`find_tangent_curves` and its tracer `tangent_tracer`, here
`scx_ssi::general::tangent`), for a pair the general intersector refuses at a valley:
contact points (the surfaces meet with parallel normals) solved by Levenberg-Marquardt
from the survey's valleys, marched along the curve, and spans refined until the cubic
Hermite's middle is within half the coincidence of a contact solved there. The rest of
the pair is the survey's, away from the pieces the curves run through. Owed: an
enclosure of each span's distance from both surfaces (not its middle alone), a proof
that the curve is the whole contact (no second curve, crossing or touch within the band
where the surfaces are within the coincidence, which the survey of the rest leaves
out), and that the curve ends on the rim where the trace stopped.
