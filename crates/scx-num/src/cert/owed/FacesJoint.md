A weld bead between two faces, of one part or two, along a curve where they meet
(row `LP3-A`, the pin's `FootBlend::of_faces`, `scx_weld::beads`): the joint is read on
both faces, each face's side of it and the inside corner at 11 stations, then built as
[`Owed::FootNet`]'s net. Owed: what `FootNet` owes, and the pin's proof that each toe's
strip lies on its face between the stations (`toes_on_bodies`) and that the rise keeps
its sign between them (`prove_rise`).
