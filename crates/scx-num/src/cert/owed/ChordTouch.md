A chord of an ellipse arc or a cubic crossing a line or arc again, taken for a touch
at the chord's end (row `PT26d`, the pin's `chord_crossing_from_sampling`, sketch
`profiles.rs`, used by `scx_planar::find_profiles`): one end of the chord lies on the
line or circle, and the curve between the chord's ends is read at 15 points and found
nowhere beyond it on the far side by more than the resolution, so the crossings away
from that end are dropped. Owed: a bound of the curve's side of the line or circle
between the samples.
