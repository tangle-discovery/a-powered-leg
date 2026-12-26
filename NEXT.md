# For whoever carries on

The leg in `v2/` is a drawing with sums. Nothing has been built, worn or tested. What is wrong with it stands first in `README.md`; here is what to do about it, and how to work on it.

## What is open

One line each, worst first within each group. What the drawing cannot do today stands in `making/limits.json`; this is what to do.

**The leg as a whole**

- Order: 54 moves were refused and 1,218 could not be judged (`order/PROOF.md` names each refusal). Begin with the covers' foam strips (declare the press, or cut them back), then the air ducts past the frame, then the plugs at the main board. When a shape refuses, change the shape, not the test.
- Strength: the two windows of the ankle's bar in the side frames hold 0.48 and 0.51 of what they must (`python analysis/leg2/frame_final.py`, about 16 minutes on 32 processors). Solve them with a bar that only presses, on two meshes, then make the frame thicker there.
- Strength: a second mesh for the eleven places where only one point is over the limit; they stand by name in `making/limits.json`.
- Strength: the load on each screw is not known, because the joints were glued in the sum.
- Air: close the blind cracks one cell wide in the mesh, then solve with at least 4 cells across every slot; both programs first on a long slot against the exact 96/Re (`analysis/air/slot.py` has the short one).
- Air: count leaks thinner than 0.5 mm by formula, also those behind the fans, with their sizes from the covers.
- Heat: after the air, one full run (`analysis/leg2/full_farm.sh COMMIT`). Two forecasts were written down beforehand: `forecast.json`, `forecast_second.json`. Until then no wearer's weight, no minutes, no temperature.
- Heat: the drives' own limits (72, 74 and 77 degrees at the frame's sensor) must be set again from that run.
- Bench first: one knee drive through a stride at 1.2 m/s. Our sum says 8.4 joules, a published knee took 14.3.
- Walk: one counted test on trips never seen, with the rule written beforehand, 36 of 40 (`walker/README.md`). `walker/named.sh` is ready and has never run.
- Walk: teach it with the leg as drawn: the shin with its drives weighs 4.78 kg, it learned with 4.39; the ankle's front stop gives 164 Nm a degree, it learned with 348.
- Walk: with the battery gone and the foot struck he fell 7 times in 12 with the brake and 0 in 12 without. Nobody knows why.
- Walk: five ankle and bearing mistakes were given to it harsher than the drawing shows; count them again.
- Fire: a wall between the cells. Ten stand 1.1 mm apart, and nothing stops a fire.

**Drives**

- Knee drive: the next larger ball bearing (SKF 7000 ACD/P4A, 4,210 N along the shaft instead of 2,789); it needs 4 mm in the neck and 2 in length.
- Both drives: ask SKF, with our loads, whether the balls of 71900 ACD/P4A run over the shoulder's edge, and what life that leaves.
- Program: hold the knee's pull to 1,850 N, test the brake at each switch-on, find two changed motor leads, hold the current back on stairs. None of it is written.
- Motor: the winding without overlap is built (40 cubic millimetres of coil stand in the iron today) and not put in.
- Motor: flat ribbons instead of round leads; the drives' half is ready, the loom's is not.
- Mistakes: nobody knows what the angle chip, the rod eye, a rubbing washer and the stator's leads bear, so the page shows no outcome for them.

**Knee, ankle, foot, socket**

- Load cell: solve it on two meshes; only a formula says that it holds.
- Knee: head and socket wall have no strength answer (`making/knee_fe.py head`, `making/knee_fe.py wall`); the stop arch has one, on one mesh, with a single point over the limit.
- Ankle: the cross bar's walking, stumble and proof cases on the finer mesh (`analysis/leg2/bar_fe.py`); the bridge stands 1.03 times below yield in the proof load.
- Ankle: solve the titanium block; it was summed by hand (`analysis/leg2/ankle_fe.py`, case upper).
- Foot: the upper blade at its clamp has no final stress; it grows with every finer mesh.
- Foot: try it in a real shoe, on paper first.
- Play: nobody has added up how loose knee and ankle are when every part is at its limit.
- Another body: the sizes that would have to move are in `v2/layout.py`. No program draws the leg for somebody else.

**Boards, battery, cables**

- Main board: one soldered leg has no way, SEL_AIR to the air pressure sensor (`python v2/track.py main all rip 32 5 warm` goes on from here).
- Boards: no board maker's program has checked the copper, nothing is simulated, no program is written. What the programs must do is in `analysis/leg2/states.json`.
- Battery: choose the main fuse. It must break what ten cells give into a short, at 42 V direct current.
- Boards: plugs of one size look alike; a sensor's plug fits a fan's socket and gets 12 volts.
- Boards: the brake coil's circuit has 8 mm of track only 0.48 mm wide on an inner layer.
- Boards: four leads enter the cooling plate's steps when the loom's list holds them.
- Cables: the ankle motor's plug cuts the right frame by 108 cubic millimetres while the drive is swung back for fitting (`python v2/loom_tipped.py`). A flatter plug, or one put on after the swing.
- Cables: the trunk's two six-pole plugs stand in five-pole sockets. Draw a five-pole plug and take the sixth wire out, with its row in the nets.
- Cables: 26 places still touch more than they may, none of them a wire in frame, tray or duct (`python v2/loom_lines.py --all`); the largest are around the ankle motor's plug.
- Cables: count the wires' travel again with knee and ankle bending; `v2/loom_bend.py` still reads the ways from before the last move.
- Rebuild: 3 of 25 steps fail from an empty folder: cables, rooms, checks. The cables are the cause to mend first.
- Cables: `v2/loom.py` run anew does not draw the committed cables; they are its drawing of 24 December, moved by `v2/loom_shift.py`. Let it take the centre lines as input.
- Cables: the leads of the fans, of two warmth sensors and of the capacitors, and the feed of the main board's fuse, are not drawn as pieces.
- Covers: 0.9 square centimetres of openings are left before the fans (0.2 wanted), and the way over the main board is 1.46 wide (3.0 wanted): `python analysis/air/ways.py --quick`.
- Covers: two foam pads stand in the rooms kept free for cable trunk and hand release, by 114 and 764 cubic millimetres (`python making/rooms.py`).
- Covers: the soft layer on the inner guard is not drawn.
- Threads: fourteen screws have too little wall or grip and no written reason (`python making/thread_wall.py`).
- Makers: 483 kinds are bought, and for 310 of them no maker is chosen. `parts.csv` says in `maker_note` which property decides. Open the maker's sheet, see that it gives the drawn size, then write maker, number and link into `order/` or `making/makers.json`.

**Pictures and person**

- The hero is too evenly grey: 1.1 % of its points are dark, 0.8 to 51 % in six photographs of worn legs. Try one small hard light and less fill.
- No blind judge has looked since the second round, which called it a rendering.
- Four kinds of cover screws have no socket, the release strap is a plain box, the front shell has a soft kink at height 250 to 280.
- The ground floor's grain is too weak, and behind the upper window it is dark.
- The sleeve's folds are drawn, not solved; the stiffness of his cotton was chosen by eye.
- The page's man has clothes that follow the bones, a lumpy cap, and older boots than the pictures: bake him again (`blender -b -P person/light.py`) and look at his five poses.
- In the computed fall his soles go up to 10 mm into the floor.
- The walk film once more with the mended shirt (`person/film.sh walker/motion/powered-walk.json`, a machine with graphics cards, about half an hour); in the one here light specks are painted over (`person/specks.py`).
- A film of the stumble: `person/film.sh` with `walker/motion/powered-trip.json`; the page has a place for one film only.

**The page and its reasons**

- About 2,600 sentences that say why something is so have no proof and are not on the page; each comes back by itself with a proof in `making/why/` (`python making/why.py --open 20` names the first).
- 87 of 97 building mistakes are not offered, because nobody has proven what they do. Eleven of the boards' tell what programs do that are not written yet.
- For many steps the page does not know whether the piece can go in, and says so.
- Eight pages behind the sizes in the material views could not be opened; those sizes stand as assumed.
- It was never tried on a real phone.
- The man on the page walks on two sound legs. Put the powered walk there once it has passed its test.

**Only a bench can settle:** friction and wear of the brake's lining, life of the motors' leads where they bend, the blades beyond a million steps, rubber in frost, noise, sweat on the motors' screws, the grip of the socket.

## See it in five minutes

    . ~/shop/env.sh
    python v2/meshes.py unpack                            # the finished solids, from v2/mesh to ~/v2/out: nothing has to be drawn
    v2/peek.sh all look.png quarter                       # a quick grey look. Views: side left front back quarter top under cut
    v2/peek.sh knee,kdrive cut.png cut 0,0,430,260        # two sections, cut along the middle, round one point
    renders/make.sh draft open                            # a real picture, small; it needs Blender (./setup.sh figure)

## Work on it

- **One owner for each section.** A section is `v2/<name>.py` (shape), `v2/out/<name>.json` (list), `v2/mesh/<name>.npz` (packed solids) and `order/<name>.json` (what each kind does, how it is made, in which step it arrives). The four are committed together, or they disagree.
- `v2/layout.py` belongs to one person. Two mistakes in it were found only by swinging both drives through their whole travel; do that after any change: `python order/prove.py --moving`.
- `v2/BUILDERS.md`: rules for shapes. `order/CONTRACT.md`: how a record is written. `order/PROOF.md`: what each refusal asks of you. `v2/LOOK.md`, `v2/FAULTS.md`: what real legs look like, and what still looks false on ours.
- After a change of shape, in this order: `python v2/check.py SECTION`, `python order/prove.py SECTION`, `python order/nets.py`, `python making/parts.py --at HEAD` once it is committed, `python analysis/leg2/mass.py` for the weight, then the page. `analysis/leg2/chain.sh COMMIT` is meant to do air, heat, minutes and stairs in one go; it never ran to its end on the leg as drawn.
- `python making/one_commit.py` says whether pictures, page, parts list, weights, order and walk speak of the same leg. Run it before you publish anything.
- A drawing of one section needs up to 3 GB of memory. The proof of the whole order, the air and the training of the walker need a large machine. The scripts called `farm.sh` show how we ran them; they call a program of ours, `farm`, that takes a folder to a rented machine and brings the results home. It is not in here: put your own in its place.
