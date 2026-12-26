# Faults found in our own drawings by following the current

Found on 24 December 2026 by `python order/nets.py` and mended on the drawing. No check of overlap, order or thread had seen them. Nothing has been built.

| Fault | What it would have done | Mended by |
|---|---|---|
| The main fuse's circuit was open: leads, blades and fuse did not meet | The leg is dead | Fuse with two tabs screwed on brass blocks, lead ends soldered in cups (`v2/battery.py`) |
| The pack's minus lead ended 0.33 mm short of the nickel strip | The leg is dead | Lead reaches the strip |
| Two front sensing tabs touched the can of the very cell whose plus end they tap | A cell shorted through a thin tab: heat, fire | Foot of the tab narrower, 0.7 mm from the can |
| A nut on the protection board bridged two cell taps | Two taps shorted through the balance wires | Smaller collar and shorter pin feet, 0.4 mm apart |
| Nothing joined the two boards of the knee node | No charging, no power key | Two pin rows of four between the boards (`v2/boards.py`) |

Smaller breaks mended in the same pass: two sensing wires that missed their solder bead, and plugs of the pack's board drawn without contacts.

Still open: no leads or plugs are drawn for the two fans, no wires to the four warmth beads, none on the two capacitors, and no conductors in the power key's film. `python order/nets.py` lists every circuit that waits.
