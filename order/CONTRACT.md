# The one record

The leg in `v2/` is the only leg. Pictures, page, solids, parts list, weights and build order all come from the files named here. Nothing here has been built.

## Files and owners
- `v2/<module>.py`: the solids. `v2/out/<module>.json`: the kinds and the place of every piece. `v2/mesh/<module>.npz`: packed meshes. One owner each.
- `order/<module>.json`: the record of that module, same owner. Shape:

```
{"kinds": {"<id>": {                      # one row for every id in v2/out/<module>.json, no others
    "does": "", "without": "",            # what it does; what goes wrong without it, where, when, and what the wearer feels
    "made": ["raw stock", "...", "inspection"],   # at least: stock, shaping, treatment if any, finish, inspection with the tool used. A bought part says "bought" first, then how its maker makes it
    "size": {"from": "published|measured|computed|assumed", "note": "", "link": ""},   # a link only if you opened it and it says so
    "mass_g": null}},                     # only where density x volume is wrong (a bought part with a printed weight), with the reason in size.note
 "steps": [{"id": "kdrive.030", "bench": "knee drive",      # bench: name of a subassembly, or "leg"
    "add": ["kdrive/rotor_cup", "kdrive/screw_m2[0:4]", "bench:brake"],   # module/id = all its pieces; [i], [i:j] = some; bench:x = a finished subassembly
    "along": [0,0,1],                     # the way it travels IN, leg coordinates. Leave out only if "way" says why
    "way": "straight|turns|bent|poured|soldered|wound|laid",   # anything but straight and turns is judged by reason, not by the test: "because" is then required
    "because": "", "tool": {"name": "hex key 3", "d": 3.5, "l": 60, "at": "head|part", "along": [0,0,-1]},   # d, l: the room it needs, mm
    "hand": "what the hand holds and from where", "torque_Nm": null, "why": "why now and not later", "source": "link opened, or 'a workshop could'"}],
 "fits": [{"a": "kdrive/pin", "b": "kdrive/plate", "kind": "press|thread|weld|solder|glue|moulded|soft", "max_mm3": 1.2, "why": ""}]}   # every overlap over 0.5 mm3 that is real. An overlap that is a mistake is redrawn, never written here
```
- Every piece arrives in exactly one step. Every bench ends in the leg. Owners order steps inside their module; `order/main.json` (lead) orders the finished benches.
- `order/prove.py` belongs to the prover, who draws nothing and writes no step. Nobody else edits it. A shape that refuses is changed, not the test.
- `v2/pairs.py`: every pair of pieces in the leg. Zero undeclared overlaps, zero pairs not reached, nothing that touches nothing.

## Rules
1. Read `v2/BUILDERS.md` rules 1 to 5, 9 and 10 (its clock times are over), `v2/layout.py`, `v2/kit.py`, your module's first lines, and your lines in `NEXT.md` and `v2/pairs.py`'s output (`~/v2/log/p2.txt`, `pairs.json`).
2. You edit only your own files. If a neighbour must move, say exactly what and by how much to the lead; the lead decides changes to `layout.py`.
3. The box: 16 GB and 8 processors for everybody. Heavy work goes through `python v2/slot.py geo|check|look|render <command>`: `geo` is for CAD builds only; sweeps, proofs and strength runs take `check`, with at most 3 processes, on a snapshot of the meshes, and are stopped by their owner once the shapes they test are out of date. Checks and scripts finish in about a minute, or are split into independent parts, unless a reliable answer needs longer (say so). Never stop a process you did not start.
4. Do not add parts to raise a count. Drop what you cannot make true.
5. A published fact carries a link you opened. Else it is computed (name the script) or assumed.
6. Commit your own files often, at least every half hour: `flock ~/v2/git.lock git commit -m "..." -- <your paths>` after `git add` of the same paths. Never `git add -A`. After a rebuild: `python v2/meshes.py pack <module>` and commit the mesh with its script.
7. Everything is public: no home paths, names, emails, accounts or addresses, in files or messages. Never print the environment.
8. Report in few lines: what is true now, the command that shows it, what is still false.

## The leg's main bench: proposal of the lead, to be proven or changed
Lay the right side frame (-y) flat, inside face up; everything between the frames comes down onto it along -y; the left frame (+y) closes it. Joint axes and drive pins all run along y, so shafts and pins go in along y too.

| # | finished bench | goes in | owner |
|---|---|---|---|
| 1 | `frame right`: bushes, inserts, `shelf_top`; `ankle sensor`,  needle cups of the ankle pressed into its ear; NOT on it: `arch_knee`, any knee bearing, `knee_cap`, `knee_shim`, `knee_seal`, `ring_mid`, `bridge_calf`, `bridge_rear`. `ring_low` and `arch_ankle` leave the machine | first on the leg bench | frame, knee, ankle |
| 1a | knee angle sensor and its screws; then bench `knee stop bar` (knee/stop_arch, one piece of titanium, with bumpers, flexion plates and hard stop, built in the open) onto the ledges and dowels of the right frame; then the frame's two flush screws, which only clamp | -y | knee, frame |
| 2 | `ankle block` without its shaft, held by a jig pin | -y | ankle |
| 2b | (moved to 8c: the stop bridge no longer arrives here) | | |
| 3 | `ankle drive` with `ankle spring`; its motor, sensor and load cell plugs already mated, tails tied back | -y, trunnion pin into its bush | adrive, spring, loom |
| 4 | `knee drive` with `brake` and push tube; motor, sensor and brake plugs already mated | -y, trunnion pin into its bush | kdrive, loom |
| 4a | set the `drive cradle` (a tool, not a part of the leg) under the push tube near station 205, then swing the knee drive 6 degrees back on its trunnion | turned by hand; clearance swept | kdrive |
| 5 | `knee head`: head, shaft, key, spacers, pyramid, magnet carrier; no ball bearings, shaft nuts or end caps | -y | knee |
| 5a | swing the knee drive forward: its eye enters between the cheeks from behind | turned by hand; clearance swept | kdrive, knee |
| 5b | `bridge_calf` from behind on a slant (`bridge_rear` moved to 8c2), along (+0.71,-0.71,0); `ring_mid`, one front piece, along -y | slant; -y | frame |
| 6 | right trunk, short ankle loom, drive tails led out; ankle angle plug; knee angle plug | laid | loom |
| 8 | `frame left` with `left loom` (brake sheath and release lever; the left trunk and the earth strap leave the machine) already clipped to it; closes on shafts, trunnions and cross members; then its screws, all from outside, into the cross members | -y | frame, loom |
| 8a | from outside, right along +y, left along -y: knee lip seals, knee bearings whole, shim, shaft nut and its lock plate (3.7 times what reaches the left nut, computed; without the plate 0.4), frame's cap and seal, end cap | +y and -y | knee, frame |
| 8b | the ankle shaft slides in along y through both needle cups and the block, then what clamps it | y | ankle, frame |
| 8c | `stop bridge` with the helper spring from the front, foot of the ankle turned toes-down, under the ledges between two pads of the frames; then its four M5 from outside. The same way out is how a worn spring is changed | -x, to be shown on the solids | ankle, frame |
| 8c2 | the ankle drive, which has hung 14 degrees back since it arrived, swings its eye into the fork; fork pin; then `bridge_rear` straight in from behind (+x) with its four screws | swing; +x, to be shown | drives, ankle, frame |
| 8d | take the `drive cradle` out through the open front or back: once the left bush holds the second trunnion pin, or after step 9 if the eye must still be carried. OPEN: its way out is not tested | front or back | kdrive |
| 9 | the eye pins | y | knee, ankle |
| 9a | `boards rear`: tray with the main board only. The tray wraps the ankle motor, so it can never come along -y | from the front, -x, screws driven from the front | boards |
| 9b | `knee node`, arms within the opening, sockets facing forward, nothing mated on its bench. OPEN: depth to the covers' switch board | from the front, -x | boards |
| 10 | all plugs of the main board, facing forward | from the front | loom |
| 11 | `ankle stage`, then `knee stage`: one bought drive board each (moteus n1, 46 x 46 mm, public layout), four screws each. OPEN: lying across the leg the ankle stage is 2.5 mm a side too wide for the opening at z 164; place in front of the frame's edge under test | from the front, -x | boards |
| 12 | the two stages' phase studs, power, CAN and motor sensor plugs; the knee node's three plugs; charge plugs, thigh cable, brake release | from the front | loom |
| 13 | `foot` onto the clamp face | +z | foot |
| 14 | covers rear, gaiter | from behind, bent | covers |
| 15 | `battery`, blind connector at its foot | from the front, -x | battery |
| 16 | covers front, knee shroud | from the front, -x | covers |
| 17 | `socket` onto the pyramid | -z | socket |
| 18 | the thigh cable's plug into the socket's load cell connector | by hand, along (-.707,.707,0) | loom |

Room for the boards, agreed: in front of x = 8 nothing of the frame reaches further in than its own front edge (half opening 20.0 at z 152, 22.2 at 182, 25.0 at 206, 27.5 at 230, 30.0 at 254, 31.7 at 272, 35.0 at z 440 to 470); cover lugs there are shortened or become cross straps screwed on after step 12. Boards, spreader and node arms stay 0.4 mm a side inside that opening. `ring_mid`: web (see the swing below for its x) stays z 276.5 to 285.8, front shelf z 282.2 to 285.8; boards keep below z 276.2 for x under 8 and below 281.9 in front. Two grooves in `ring_mid` for the pack's rails: y +-28.4, z 283.2 to 286, 4.2 wide, open to the front. The battery plug mates along x. The knee drive swings 6.1 degrees back and 5.8 forward over knee 0 to 120 (computed from the layout's pivots); what stands near it keeps 1 mm from its solids over that whole swing (the pivots fix it, so no extra degrees are added; play in pins and bushes is counted in the 1 mm). OPEN: past about 112 degrees of knee bend the drive's neck meets the battery case; target 120, at least 115. Below its trunnion the drive then moves FORWARD: at z 276 to 286 its can and leads reach x 1.2, so `ring_mid`'s web starts at x 2.5 or further forward, and the tongue for the battery socket keeps the same rule.

Tools that stand in the leg for a while (`drive cradle`, any spacer jig) are solids too: drawn under "tools" in the order file of the agent in charge of the part, with a shape and place, swept in and out like a part, and shown to be gone at the end.

Room at the ankle, working shape: helper spring of about 21 discs 31.5 x 16.3 x 2 in front of the joint, lever 18, centre line from (16, z 104) to about (4, z 158); by two separate hand sums 24 Nm where it engages, now 2 degrees toes-down (its curve to be redone from there). It pushes on the stop bridge, x -12 to 16, z 157 to 168: 5.6 kN walking, about 10 kN on the stop, half into each frame. Boards keep clear of it. Toes-down stop: a lip of the ankle drive's housing, about 3 mm thick, with a polyurethane ring, meets before nut or screw tip; about 3 kN from outside by hand sum. OPEN: the motor running into it with its rotor at speed. Something must still tie the two frames together below the stop bridge: OPEN.

The ankle, decided 24 Dec (analysis/leg2/ankle.py, all computed): ball screw SKF SD 10 x 4 with its 28 mm nut; helper spring of 21 discs engaged from 2 degrees toes-down to 20 toes-up; no series spring; both motors in delta; 20 degrees each way. As the heat paths stand it carries 65 kg for an hour of level walking at 1.25 m/s in a 30 C room, and 100 kg is not reached. GOAL: 80 kg for that hour, by getting the heat out: windings potted, ankle and knee housings in real contact with the frames, covers joined to the frames, vents where the air solver shows they work. When a motor gets hot the leg does not stop: push-off fades and the ankle stays a spring; the page says so.

Several finishes on one part: optional array `<id>:m` (one number per triangle) in the mesh file and `"mats": [...]` beside `"mat"` in the list. A reader that ignores it sees plain `mat`.

Bench names above are the ones to use. A better sequence is welcome: say why to the lead.

## Two rules learned the hard way

- **Measure a gap against every section, never against a list picked by hand.** A gap of 1.80 mm was reported for the rear bridge while its feet cut the push tube by 33 mm3: the script had loaded one section and the tube belongs to another. A gap counts only when the tool loads all twelve sections and prints how many pieces it looked at (`v2/pairs.py`, `order/prove.py --moving`, or a script that reads them the same way).
- **Compare each built solid with the size in its name.** Stored shapes have been reused three times (ankle shaft, cover shells, disc springs). A build stops when a solid's measured size and its row differ. Last line of every build script: `import sizes; sizes.check("<section>")` (`v2/sizes.py`).
- **A place is free only when it is free in motion.** Any new part is tried against all twelve sections with the knee from 0 to 120 degrees (its drive tilts 6 degrees each way) and the ankle from -21 to 21 with its drive, before it is proposed. A blower was placed twice looking at the straight leg only; the knee drive swings through that place at 55 degrees.

## Soft pieces and seals (24 December, afternoon)

- Soft is declared in `order/soft.json`, by kind and with a reason. What is not listed is stiff, whatever it is made of.
- Rubber that seals or presses is drawn in its squeezed shape. Its row gives the free size, the groove or gap, the squeeze in mm and per cent, and who says so (a maker's sheet, an O-ring handbook). A drawn overlap that nobody declares is refused. A seal without these figures "may seal nothing" and is listed as such.
- Things that hold by a hook, a spring or a clip (latches, circlips, keyholes, quarter turns) stand at least 0.5 mm behind their keeper on the solids, and the row says which way the spring pushes.
- A threaded hole has metal all round it: `python making/thread_wall.py <section>` ends without a flag that has no written reason.
- The knee's hard end is 112 degrees; the floor is `layout.FLOOR_Z`; the leg is a left leg.
- Strength: the highest stress of a solved part is always reported, never set aside. Refine the mesh there until it is clear whether it settles (real) or keeps growing (a sharp corner of the model: draw the true fillet and solve again). A real one is judged twice: once at the stumble, and for five million steps at the stairs. The knee's crank pin would have been passed as "a tiny spot"; its grease hole had a safety of 0.72 on stairs.
- Grease holes, grooves, cross holes and thread ends never sit where a pin or shaft bends most, unless the peak at the edge is solved and settled and leaves 1.5 or better, at the stumble and for five million steps. A hand sum is not enough there.
- Current must be able to flow: no commit that touches a conductor without `python order/nets.py --gate` (every circuit of `order/nets.json` followed over the drawn solids, breaks and shorts). The word "closed" only when no row waits.
- Air must be able to flow: every change of a wall, floor, lip or opening is looked at by the air's section count before it is committed. Air before the fans may leak through 0.2 cm2 in all.
- What moves at every step and is a wire bends no tighter than ten times its thickness, unless a maker's sheet for moving use says otherwise; six times is for what is bent once at assembly.
- A check that ended without its last line was killed, not clean.
